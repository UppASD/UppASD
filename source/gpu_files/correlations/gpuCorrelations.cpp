
#include "c_headers.hpp"
#include "tensor.hpp"
#include "real_type.h"
#include "gpuStructures.hpp"
#include <numeric>
#include <cstdio>
#include <cstdlib>
#include <fortranData.hpp>

#include "gpu_wrappers.h"

#include <correlation_kernels.hpp>
#include "gpuCorrelations.hpp"
#include "../gpuTestHooks.hpp"
#include "gpuParallelizationHelper.hpp"

namespace {
// Effective projection mode. Mirrors the Fortran path: static projected
// correlations are sampled only when the base static S(q) is (do_sc C/Y), and
// dynamic ones only when the base S(q,w) is (do_sc Q/Y). 'T' (S(q,t) only) is
// sampled as dynamic. Returns 'C', 'Q', 'Y' or 'N'.
char effectiveProjMode(char p, char sc) {
    const bool stat = (p == 'C' || p == 'Y') && (sc == 'C' || sc == 'Y');
    const bool dyn  = (p == 'Q' || p == 'T' || p == 'Y') && (sc == 'Q' || sc == 'Y');
    if (stat && dyn) return 'Y';
    if (stat) return 'C';
    if (dyn) return 'Q';
    return 'N';
}

template <index_t dim, typename TA, typename TB>
bool sameExtents(const Tensor<TA, dim>& a, const GpuTensor<TB, dim>& b) {
    if (a.data() == nullptr) return false;
    for (index_t d = 0; d < dim; ++d)
        if (a.extent(d) != b.extent(d)) return false;
    return true;
}

template <index_t dim>
void copy_to_fortran(const Tensor<cpu_complex, dim>& source,
                     fortran_complex* destination) {
    // Nothing to do when the host tensor aliases the Fortran buffer
    if (destination == nullptr ||
        static_cast<const void*>(source.data()) == static_cast<const void*>(destination)) return;

    for (index_t i = 0; i < source.size(); ++i) {
        destination[i] = fortran_complex(source[i].real(), source[i].imag());
    }
}
}

// Constructor
GpuCorrelations::GpuCorrelations(const Flag Flags, const SimulationParameters SimParam, const deviceLattice& gpuLattice, const hostCorrelations& cpuCorrelations)
: emomM(gpuLattice.emomM)
, emom(gpuLattice.emom)
, mmom(gpuLattice.mmom)
, workStream(ParallelizationHelperInstance.getWorkStream())
, do_sc(Flags.do_sc)
, do_proj(effectiveProjMode(Flags.do_sc_proj, Flags.do_sc))
, do_projch(effectiveProjMode(Flags.do_sc_projch, Flags.do_sc))
, sc_step(SimParam.sc_step)
, sc_sep(SimParam.sc_sep)
, N(SimParam.N)
, M(SimParam.M)
, nq(SimParam.nq)
, sc_max_nstep(SimParam.sc_max_nstep)
, chunk_len(std::min<std::size_t>(64, SimParam.sc_max_nstep ? SimParam.sc_max_nstep : 1))
, sc_window_fun(SimParam.sc_window_fun)
, nw(SimParam.nw)
, NT(SimParam.NT)
, Nchmax(SimParam.Nchmax)
, delta_t(SimParam.delta_t)
, t_cur(0)
, t_cur_proj(0)
, t_cur_projch(0)
, nser(((Flags.do_sc == 'Q') || (Flags.do_sc == 'Y')) && FortranData::sc_nser && *FortranData::sc_nser > 1
       ? static_cast<unsigned int>(*FortranData::sc_nser) : 1)
, host_transform(FortranData::sc_transform && *FortranData::sc_transform == 'F')
, static_total(((Flags.do_sc == 'C') || (Flags.do_sc == 'Y')) && FortranData::sc_static_total &&
               *FortranData::sc_static_total == 'Y' && FortranData::m_k_tot)
, filterK(((Flags.do_sc == 'Q') || (Flags.do_sc == 'Y')) && FortranData::sc_filter && *FortranData::sc_filter > 0
          ? static_cast<unsigned int>(*FortranData::sc_filter) : 0)
, filterLh(0)
, nwc(0)
, filt_t0(0)
, filt_started(false)
, n_samples(0)
, maxThreads(256)
, maxBlocks(1024)//should be equal to current threads per block limit of GPU
, numThreads(maxThreads)
, blQ(N, M, nq, numThreads, maxBlocks)
, blW(N, M, nq, sc_max_nstep, nw, numThreads, maxBlocks)
, blQproj(N, M, nq, NT, numThreads, maxBlocks)
, blQprojch(N, M, nq, Nchmax, numThreads, maxBlocks)
, m_kt_host(nullptr)
, sc(do_sc, host_transform ? 1 : nw, nq, chunk_len, numThreads, blQ, nser)
, sc_proj(do_proj, host_transform ? 1 : nw, nq, chunk_len, NT, cpuCorrelations.atype, numThreads, blQproj, nser)
, sc_projch(do_projch, host_transform ? 1 : nw, nq, chunk_len, Nchmax, cpuCorrelations.achtype, numThreads, blQprojch, nser)

{
    isallocated = 0; 
    if(!initiate(Flags, SimParam, cpuCorrelations)) {  
      std::fprintf(stderr, "GpuCorrelations: correlations failed to initiate!\n");
      return;
   }
}

// Destructor
GpuCorrelations::~GpuCorrelations() {
    release();
}

// Mirror of the device allocations in initiate() below (assumes GPU correlations
// are active; the caller decides that with the same test CorrelationFactory uses,
// *FortranData::do_gpu_correlations == 'Y'). Keep in sync with initiate().
std::size_t GpuCorrelations::estimateBytes(const Flag& Flags, const SimulationParameters& SimParam) {
    std::size_t reals = 3                    // r_mid(3)
                      + 3 * SimParam.nq       // q(3,nq)
                      + 3 * SimParam.N;       // coord(3,N)
    std::size_t bytes = reals * sizeof(real);
    // M4: the dynamic path keeps only a (3,nq,chunk_len) qt chunk plus the
    // (3,nq,nw) qw accumulator on device; the sc_max_nstep-long series and the
    // oversized w_block scratch are gone (qt streamed to host, folded into qw).
    if((Flags.do_sc == 'Q') || (Flags.do_sc == 'Y')) {
        const std::size_t chunk = std::min<std::size_t>(64, SimParam.sc_max_nstep ? SimParam.sc_max_nstep : 1);
        const std::size_t ns = (FortranData::sc_nser && *FortranData::sc_nser > 1) ? *FortranData::sc_nser : 1;
        bytes += 3 * ns * SimParam.nq * chunk * sizeof(gpu_complex);      // qt(3*nser,nq,chunk_len)
        if (!(FortranData::sc_transform && *FortranData::sc_transform == 'F'))
            bytes += 3 * ns * SimParam.nq * SimParam.nw * sizeof(gpu_complex);// qw(3*nser,nq,nw)
        bytes += SimParam.nw * sizeof(real);                        // device w
    }
    // Partial-sum scratch q_block(3*x, nq) of the base path
    {
        const blocksQW bq(SimParam.N, SimParam.M, SimParam.nq, 256, 1024);
        bytes += 3ull * bq.x * SimParam.nq * sizeof(gpu_complex);
    }
    // Projected paths: q_block(3*x,nproj,nq), q(3,nproj,nq), qt chunk and qw
    auto projBytes = [&](char mode, std::size_t nproj) -> std::size_t {
        if (mode == 'N' || nproj == 0) return 0;
        const blocksQWproj bp(SimParam.N, SimParam.M, SimParam.nq, nproj, 256, 1024);
        std::size_t b = 3ull * bp.blocksNum * nproj * SimParam.nq * sizeof(gpu_complex);
        b += SimParam.N * sizeof(int);                                      // aproj
        if (mode == 'C' || mode == 'Y') b += 3ull * nproj * SimParam.nq * sizeof(gpu_complex);
        if (mode == 'Q' || mode == 'Y') {
            const std::size_t chunk = std::min<std::size_t>(64, SimParam.sc_max_nstep ? SimParam.sc_max_nstep : 1);
            const std::size_t ns = (FortranData::sc_nser && *FortranData::sc_nser > 1) ? *FortranData::sc_nser : 1;
            b += 3ull * ns * nproj * SimParam.nq * (chunk + SimParam.nw) * sizeof(gpu_complex);
        }
        return b;
    };
    // Total equal-time S(q): one-ensemble amplitude and the (9,nq) sums
    if (((Flags.do_sc == 'C') || (Flags.do_sc == 'Y')) && FortranData::sc_static_total && *FortranData::sc_static_total == 'Y')
        bytes += SimParam.nq * (3 * sizeof(gpu_complex) + 9 * sizeof(real));
    // Filter accumulators (3,N,M) per pending sample
    if (((Flags.do_sc == 'Q') || (Flags.do_sc == 'Y')) && FortranData::sc_filter && *FortranData::sc_filter > 0)
        bytes += static_cast<std::size_t>(*FortranData::sc_filter) * 3 * SimParam.N * SimParam.M * sizeof(real);
    bytes += projBytes(effectiveProjMode(Flags.do_sc_proj, Flags.do_sc), SimParam.NT);
    bytes += projBytes(effectiveProjMode(Flags.do_sc_projch, Flags.do_sc), SimParam.Nchmax);
    return bytes;
}

// Initiator
bool GpuCorrelations::initiate(const Flag Flags, const SimulationParameters SimParam, const hostCorrelations& cpuCorrelations) {
    // Assert that we're not already initialized
    //release();

    // Parameters
    if(Flags.do_gpu_correlations){

        threads = { numThreads, 1, 1 };

        r_mid.Allocate(static_cast <long int>(3));
        q.Allocate(static_cast <long int>(3), static_cast <long int>(nq));
        coord.Allocate(static_cast <long int>(3), static_cast <long int>(N));

        r_mid.copy_sync(cpuCorrelations.r_mid);
        q.copy_sync(cpuCorrelations.q);
        coord.copy_sync(cpuCorrelations.coord);


        if ((do_sc == 'Q') || (do_sc == 'Y')) {
            dt_cpu.AllocateHost(static_cast <long int>(sc_max_nstep));
            sc_step_arr_cpu.AllocateHost(static_cast <long int>(sc_max_nstep));
            // Pinned host memory is not initialized: give every slot the constant
            // sampling interval used on the GPU path.
            for (index_t i = 0; i < dt_cpu.extent(0); ++i) dt_cpu(i) = delta_t * sc_step;
            for (index_t i = 0; i < sc_step_arr_cpu.extent(0); ++i) sc_step_arr_cpu(i) = static_cast<real>(sc_step);
            w.Allocate(static_cast <long int>(nw));
            w.copy_sync(cpuCorrelations.w);
            // Frequencies the chunk DFT computes (set_needed_frequencies), 0-based
            std::vector<int> idx;
            if (FortranData::sc_nwc && FortranData::sc_w_idx && *FortranData::sc_nwc > 0)
                for (int k = 0; k < *FortranData::sc_nwc; ++k) idx.push_back(FortranData::sc_w_idx[k] - 1);
            else
                for (std::size_t k = 0; k < nw; ++k) idx.push_back(static_cast<int>(k));
            nwc = static_cast<unsigned int>(idx.size());
            widx.Allocate(static_cast<long int>(nwc));
            GPU_MEMCPY(widx.data(), idx.data(), nwc * sizeof(int), GPU_MEMCPY_HOST_TO_DEVICE);
            // M4: destination for streamed S(q,t) chunks (host m_kt owned by Fortran).
            m_kt_host = const_cast<cpu_complex*>(cpuCorrelations.m_kt.data());
            // Same for the projected S(q,t) chunks, when the host buffers exist
            // with the expected (3, nproj, nq, sc_max_nstep) layout.
            auto hostQt = [&](const Tensor<cpu_complex, 4>& h, std::size_t nproj) -> cpu_complex* {
                if (h.data() == nullptr) return nullptr;
                if (static_cast<std::size_t>(h.extent(0)) != 3 * nser || static_cast<std::size_t>(h.extent(1)) != nproj ||
                    static_cast<std::size_t>(h.extent(2)) != nq || static_cast<std::size_t>(h.extent(3)) != sc_max_nstep)
                    return nullptr;
                return const_cast<cpu_complex*>(h.data());
            };
            if (do_proj == 'Q' || do_proj == 'Y') sc_proj.host_qt = hostQt(cpuCorrelations.m_kt_proj, NT);
            if (do_projch == 'Q' || do_projch == 'Y') sc_projch.host_qt = hostQt(cpuCorrelations.m_kt_projch, Nchmax);
        }

        if (static_total) {
            q_ens.Allocate(static_cast<long int>(3), static_cast<long int>(nq));
            stot.Allocate(static_cast<long int>(9), static_cast<long int>(nq));
            stot.zeros();
        }

        if (filterK > 0) {
            // Same weights as filter_setup (correlation_filter.f90): a box of length
            // sc_step convolved K times, built from integer counts, unit sum
            filterLh = filterK * (sc_step - 1) + 1;
            std::vector<double> h(filterLh, 0.0);
            for (std::size_t i = 0; i < sc_step; ++i) h[i] = 1.0;
            for (unsigned int k = 2; k <= filterK; ++k) {
                std::vector<double> t(filterLh, 0.0);
                for (std::size_t j = 0; j <= (k - 1) * (sc_step - 1); ++j)
                    for (std::size_t i = 0; i < sc_step; ++i) t[j + i] += h[j];
                h.swap(t);
            }
            const double hsum = std::accumulate(h.begin(), h.end(), 0.0);
            filt_h.resize(filterLh);
            for (std::size_t i = 0; i < filterLh; ++i) filt_h[i] = static_cast<real>(h[i] / hsum);
            for (unsigned int k = 0; k < filterK; ++k) {
                filt_acc[k].Allocate(static_cast<long int>(3), static_cast<long int>(N), static_cast<long int>(M));
                filt_acc[k].zeros();
            }
        }

        isallocated = 1;
    }

    // All initialized?
    if (GPU_STREAM_SYNC(workStream) != GPU_SUCCESS) {
        release();
        return false;
    }

    return true;
}

void GpuCorrelations::release() {
    if (isallocated) {
        r_mid.Free();
        coord.Free();
        q.Free();
        if ((do_sc == 'Q') || (do_sc == 'Y')) {
            w.Free();
            widx.Free();
            dt_cpu.FreeHost();
            sc_step_arr_cpu.FreeHost();
        }
        sc.free(do_sc);
        sc_proj.free(do_proj);
        sc_projch.free(do_projch);
        for (unsigned int k = 0; k < filterK; ++k) filt_acc[k].Free();
        if (static_total) {
            q_ens.Free();
            stot.Free();
        }

        isallocated = 0;
    }

}

void GpuCorrelations::measure(std::size_t mstep){
    filterStep(mstep);
    measure_SC(mstep);
    // GPUSqProjSum writes every q_block entry that the final sums read, so the
    // scratch needs no clearing between samples.
    if((do_proj == 'C')||(do_proj == 'Q')||(do_proj == 'Y')){
        measure_SC_proj(mstep, sc_proj, blQproj, do_proj, t_cur_proj);
    }

    if((do_projch == 'C')||(do_projch == 'Q')||(do_projch == 'Y')){
        measure_SC_proj(mstep, sc_projch, blQprojch, do_projch, t_cur_projch);
    }
}

void GpuCorrelations::flushCorrelations(hostCorrelations& cpuCorrelations, std::size_t mstep) {
    // The host consumes correlation buffers below.  All sampling kernels use
    // workStream, so this is the only phase-boundary wait they require.
    GPU_STREAM_SYNC(workStream);
    flush_SC(mstep, cpuCorrelations);
    if((do_proj == 'C')||(do_proj == 'Q')||(do_proj == 'Y')){
        flush_SC_proj('p', cpuCorrelations, sc_proj, do_proj, t_cur_proj);

    }

    if((do_projch == 'C')||(do_projch == 'Q')||(do_projch == 'Y')){
        flush_SC_proj('c', cpuCorrelations, sc_projch, do_projch, t_cur_projch);
        
    }
    
    // Total equal-time S(q): copy the (9,nq) sums into the Fortran m_k_tot(3,3,nq)
    if (static_total) {
        GPU_STREAM_SYNC(workStream);
        std::vector<real> host(9 * nq);
        GPU_MEMCPY(host.data(), stot.data(), host.size() * sizeof(real), GPU_MEMCPY_DEVICE_TO_HOST);
        for (std::size_t i = 0; i < host.size(); ++i) FortranData::m_k_tot[i] = static_cast<fortran_real>(host[i]);
    }

    // Publish sampling info to Fortran (CRITICAL: updates sc_nsamp and sc_tidx)
    publishSamplingInfo(cpuCorrelations);

}


void GpuCorrelations::measure_SC(std::size_t mstep) {
    const bool static_step = (do_sc == 'C' || do_sc == 'Y') && mstep > 0 && ((mstep - 1) % sc_sep) == 0;
    const bool dyn_step = (do_sc == 'Q' || do_sc == 'Y') && (mstep % sc_step) == 0 &&
                          t_cur < static_cast<unsigned int>(sc_max_nstep) && filterReady(mstep);
    if (static_step && gpuTestHooks().traceStaticSq) std::printf("GPU_TEST_STATIC_SQ_STEP %zu\n", mstep);

    if (dyn_step) {
        // Record metadata for the time-domain sample (mirrors Fortran)
        if (t_cur < static_cast<unsigned int>(dt_cpu.extent(0))) dt_cpu(int(t_cur)) = delta_t * sc_step;
        if (t_cur < static_cast<unsigned int>(sc_step_arr_cpu.extent(0)))
            sc_step_arr_cpu(int(t_cur)) = static_cast<real>(sc_step);
    }
    // Kernels write to qt(:,:, t_cur % chunk_len); chunks are streamed to host
    const unsigned int slot = static_cast<unsigned int>(t_cur % chunk_len);

    switch (do_sc) {
    case 'C':
        if (static_step) {
            launchSqSum(emomM);
            GPUSqFinalSum_stat <<<nq, maxBlocks, 0, workStream>>> (sc.q_block, sc.q, blQ.x);
            sampleStaticTotal();
            n_samples++;
        }
        break;

    case 'Q':
        if (dyn_step) {
            sampleDynamic(dynamicInput(mstep), slot);
            advanceChunk();
        }
        break;

    case 'Y':
        // A single transform serves both samples (both_flag 2) unless the dynamic
        // sample has its own input (filter) or is split per ensemble.
        if (dyn_step && static_step && filterK == 0 && nser == 1) {
            launchSqSum(emomM);
            GPUSqFinalSum_both <<<nq, maxBlocks, 0, workStream>>> (sc.q_block, sc.q, sc.qt, blQ.x, slot, 2, 0);
            sampleStaticTotal();
            n_samples++;
            advanceChunk();
            break;
        }
        if (dyn_step) {
            sampleDynamic(dynamicInput(mstep), slot);
            advanceChunk();
        }
        if (static_step) {
            launchSqSum(emomM);
            GPUSqFinalSum_both <<<nq, maxBlocks, 0, workStream>>> (sc.q_block, sc.q, sc.qt, blQ.x, slot, 0, 0);
            sampleStaticTotal();
            n_samples++;
        }
        break;
    }
}

// Dynamic sample into time slot `slot` of qt: one series, or one per ensemble
// (component block 3*ens) for incoherent ensemble averaging.
void GpuCorrelations::sampleDynamic(const GpuTensor<real, 3>& spin, unsigned int slot) {
    for (unsigned int s = 0; s < nser; ++s) {
        launchSqSum(spin, nser == 1 ? -1 : static_cast<int>(s));
        if (do_sc == 'Q')
            GPUSqFinalSum_dyn <<<nq, maxBlocks, 0, workStream>>> (sc.q_block, sc.qt, blQ.x, slot, 3 * s);
        else
            GPUSqFinalSum_both <<<nq, maxBlocks, 0, workStream>>> (sc.q_block, sc.q, sc.qt, blQ.x, slot, 1, 3 * s);
    }
}

// Total equal-time S(q): add Re m_a(q) conjg(m_b(q)) of every ensemble
void GpuCorrelations::sampleStaticTotal() {
    if (!static_total) return;
    const unsigned int blocks = (9 * static_cast<unsigned int>(nq) + numThreads - 1) / numThreads;
    for (unsigned int m = 0; m < M; ++m) {
        launchSqSum(emomM, static_cast<int>(m));
        GPU_MEMSET_ASYNC(q_ens.data(), 0, q_ens.size() * sizeof(gpu_complex), workStream);
        GPUSqFinalSum_stat <<<nq, maxBlocks, 0, workStream>>> (sc.q_block, q_ens, blQ.x);
        GPUStaticTotalAccum <<<blocks, numThreads, 0, workStream>>> (q_ens, stot, static_cast<unsigned int>(nq));
    }
}

// Advance the time index; when the device chunk is full, fold it into qw,
// stream it to host and recycle it (the final-sum kernels accumulate with +=).
void GpuCorrelations::advanceChunk() {
    t_cur++;
    if ((t_cur % chunk_len) == 0) {
        const unsigned int base = t_cur - static_cast<unsigned int>(chunk_len);
        accumulateChunkToQw(base, static_cast<unsigned int>(chunk_len));
        streamChunkToHost(base, static_cast<unsigned int>(chunk_len));
        sc.qt.zeros();
    }
}

// Add the moments of step mstep to every pending filtered sample whose window
// [t_n - L + 1, t_n] contains mstep (t_n = n*sc_step); the accumulator is
// overwritten at the first step of its window.
void GpuCorrelations::filterStep(std::size_t mstep) {
    if (filterK == 0) return;
    if (!filt_started) {
        filt_t0 = mstep;
        filt_started = true;
    }
    const std::size_t nel = 3 * N * M;
    const unsigned int blocks = static_cast<unsigned int>(std::min<std::size_t>((nel + numThreads - 1) / numThreads, 65535));
    for (std::size_t n = (mstep + sc_step - 1) / sc_step; n <= (mstep + filterLh - 1) / sc_step; ++n) {
        const std::size_t t_n = n * sc_step;
        const std::size_t ik = t_n - mstep;
        GPUFilterAccum <<<blocks, numThreads, 0, workStream>>> (
            emomM.data(), filt_acc[n % filterK].data(), nel, filt_h[ik], ik == filterLh - 1 ? 1 : 0);
    }
}

// Sampling step whose filter window lies inside the run (always true unfiltered)
bool GpuCorrelations::filterReady(std::size_t mstep) const {
    if (filterK == 0) return true;
    return (mstep % sc_step) == 0 && mstep + 1 >= filt_t0 + filterLh;
}

const GpuTensor<real, 3>& GpuCorrelations::dynamicInput(std::size_t mstep) const {
    return filterK == 0 ? emomM : filt_acc[(mstep / sc_step) % filterK];
}

void GpuCorrelations::launchSqSum(const GpuTensor<real, 3>& spin, int ens) {
    // One ensemble: 3*N tasks starting at ensemble ens
    const int tasks = ens < 0 ? static_cast<int>(blQ.tasks) : static_cast<int>(3 * N);
    const unsigned int mOff = ens < 0 ? 0u : static_cast<unsigned int>(ens);
    forEachQBatch(nq, [&](unsigned int qOff, unsigned int nb) {
        const dim3 b(blQ.x, nb, 1);
        GPUSqSum <<<b, threads, 0, workStream>>> (spin, coord, q, r_mid, sc.q_block, tasks, N, qOff, mOff);
    });
}

// kind: 0 = static only, 1 = dynamic only (slot), 2 = both kernels with both_flag
void GpuCorrelations::launchSqProj(const GpuTensor<real, 3>& spin, SC_proj& scp, const blocksQWproj& blQp, int kind,
                                   unsigned int slot, unsigned int flag, int ens) {
    const int tasks = ens < 0 ? static_cast<int>(blQp.tasks) : static_cast<int>(3 * N);
    const unsigned int mOff = ens < 0 ? 0u : static_cast<unsigned int>(ens);
    const unsigned int cOff = 3u * mOff;
    forEachQBatch(nq, [&](unsigned int qOff, unsigned int nb) {
        const dim3 bs(blQp.x, blQp.y, nb);
        const dim3 bf(blQp.blocksFin.x, nb, 1);
        GPUSqProjSum <<<bs, threads, 0, workStream>>> (spin, coord, q, r_mid, scp.aproj, scp.q_block, tasks, N, qOff, mOff);
        if (kind == 0)
            GPUSqProjFinalSum_stat <<<bf, maxBlocks, 0, workStream>>> (scp.q_block, scp.q, blQp.x, qOff);
        else if (kind == 1)
            GPUSqProjFinalSum_dyn <<<bf, maxBlocks, 0, workStream>>> (scp.q_block, scp.qt, blQp.x, slot, qOff, cOff);
        else
            GPUSqProjFinalSum_both <<<bf, maxBlocks, 0, workStream>>> (scp.q_block, scp.q, scp.qt, blQp.x, slot, flag, qOff, cOff);
    });
}

// Projected sampling. The sample conditions are those of measure_SC, so the
// projected samples line up with the base ones; the sample count (n_samples)
// and the time bookkeeping (dt_cpu, sc_step_arr_cpu) are kept by measure_SC only.
void GpuCorrelations::measure_SC_proj(std::size_t mstep, SC_proj& scp, const blocksQWproj& blQp, char sc_type, unsigned int& t_cur_local) {

    const bool static_step = (sc_type == 'C' || sc_type == 'Y') && mstep > 0 && ((mstep - 1) % sc_sep) == 0;
    const bool dyn_step = (sc_type == 'Q' || sc_type == 'Y') && ((mstep % sc_step) == 0) &&
                          t_cur_local < static_cast<unsigned int>(sc_max_nstep) && filterReady(mstep);
    const unsigned int slot = static_cast<unsigned int>(t_cur_local % chunk_len);

    switch (sc_type) {
    case 'C':
        if (static_step) launchSqProj(emomM, scp, blQp, 0, 0, 0);
        break;

    case 'Q':
        if (dyn_step) {
            for (unsigned int s = 0; s < nser; ++s)
                launchSqProj(dynamicInput(mstep), scp, blQp, 1, slot, 0, nser == 1 ? -1 : static_cast<int>(s));
            advanceProjChunk(scp, t_cur_local);
        }
        break;

    case 'Y':
        if (dyn_step && static_step && filterK == 0 && nser == 1) {
            launchSqProj(emomM, scp, blQp, 2, slot, 2);
            advanceProjChunk(scp, t_cur_local);
            break;
        }
        if (dyn_step) {
            for (unsigned int s = 0; s < nser; ++s)
                launchSqProj(dynamicInput(mstep), scp, blQp, 2, slot, 1, nser == 1 ? -1 : static_cast<int>(s));
            advanceProjChunk(scp, t_cur_local);
        }
        if (static_step) launchSqProj(emomM, scp, blQp, 2, slot, 0);
        break;
    }
}

// Advance the projected time index; when the device chunk is full, fold it into
// qw, stream it to the host S(q,t) buffer and recycle it.
void GpuCorrelations::advanceProjChunk(SC_proj& scp, unsigned int& t_cur_local) {
    t_cur_local++;
    if ((t_cur_local % chunk_len) == 0) {
        const unsigned int base = t_cur_local - static_cast<unsigned int>(chunk_len);
        accumulateProjChunk(scp, base, static_cast<unsigned int>(chunk_len));
        streamProjChunk(scp, base, static_cast<unsigned int>(chunk_len));
        scp.qt.zeros();   // the final-sum kernels accumulate with +=
    }
}

void GpuCorrelations::accumulateProjChunk(SC_proj& scp, unsigned int base, unsigned int count) {
    if (count == 0 || host_transform) return;
    const std::size_t nelem = static_cast<std::size_t>(scp.qt.extent(0)) * scp.qt.extent(1) * scp.qt.extent(2);
    const std::size_t total = nelem * nwc;
    const std::size_t want = (total + numThreads - 1) / numThreads;
    const unsigned int blocks = static_cast<unsigned int>(std::min<std::size_t>(want, std::size_t(1) << 24));
    const real dt_sample = delta_t * static_cast<real>(sc_step);
    GPUSwChunkAccumFlat <<<blocks, numThreads, 0, workStream>>> (
        scp.qt.data(), scp.qw.data(), w.data(), nelem, nwc, widx.data(),
        count, base, dt_sample, static_cast<int>(sc_max_nstep), static_cast<int>(sc_window_fun));
}

void GpuCorrelations::streamProjChunk(SC_proj& scp, unsigned int base, unsigned int count) {
    if (scp.host_qt == nullptr || count == 0) return;
    GPU_STREAM_SYNC(workStream);
    const std::size_t nelem = static_cast<std::size_t>(scp.qt.extent(0)) * scp.qt.extent(1) * scp.qt.extent(2);
    GPU_MEMCPY(scp.host_qt + static_cast<std::size_t>(base) * nelem,
               scp.qt.data(),
               static_cast<std::size_t>(count) * nelem * sizeof(gpu_complex),
               GPU_MEMCPY_DEVICE_TO_HOST);
}


// M4: copy `count` freshly-sampled S(q,t) slices from the device qt chunk into the
// host m_kt buffer at time offset `base`. Column-major layout makes a run of
// consecutive time slices contiguous, so this is a single D2H memcpy.
void GpuCorrelations::streamChunkToHost(unsigned int base, unsigned int count) {
    if (m_kt_host == nullptr || count == 0) return;
    GPU_STREAM_SYNC(workStream);   // the chunk's sample kernels run on workStream
    const std::size_t elems = static_cast<std::size_t>(count) * 3 * nser * nq;
    GPU_MEMCPY(m_kt_host + static_cast<std::size_t>(base) * 3 * nser * nq,
               sc.qt.data(),
               elems * sizeof(gpu_complex),
               GPU_MEMCPY_DEVICE_TO_HOST);
}

// M4: fold the current device qt chunk (slots 0..count-1, global time base..base+count-1)
// into the device frequency accumulator qw via the windowed DFT. dt is constant on the
// GPU path (delta_t*sc_step), matching the dt_cpu values the reference transform used.
void GpuCorrelations::accumulateChunkToQw(unsigned int base, unsigned int count) {
    if (count == 0 || host_transform) return;
    if (nser > 1) {
        // Several series per q: the flat kernel handles any element layout
        const std::size_t nelem = 3 * nser * nq;
        const std::size_t want = (nelem * nwc + numThreads - 1) / numThreads;
        const unsigned int blocks = static_cast<unsigned int>(std::min<std::size_t>(want, std::size_t(1) << 24));
        GPUSwChunkAccumFlat <<<blocks, numThreads, 0, workStream>>> (
            sc.qt.data(), sc.qw.data(), w.data(), nelem, nwc, widx.data(), count, base,
            delta_t * static_cast<real>(sc_step), static_cast<int>(sc_max_nstep), static_cast<int>(sc_window_fun));
        return;
    }
    const unsigned int total  = static_cast<unsigned int>(3 * nq * nwc);
    const unsigned int blocks = (total + numThreads - 1) / numThreads;
    const real dt_sample = delta_t * static_cast<real>(sc_step);
    GPUSwChunkAccum <<<blocks, numThreads, 0, workStream>>> (
        sc.qt, sc.qw, w, count, base, dt_sample,
        static_cast<int>(sc_max_nstep), static_cast<int>(sc_window_fun),
        static_cast<unsigned int>(nq), nwc, widx.data());
}

void GpuCorrelations::flush_SC(std::size_t mstep, hostCorrelations& cpuCorrelations) {
    switch (do_sc) {
    case 'C': {
        cpuCorrelations.m_k.copy_sync(sc.q);
        break;
    }

    case 'Q': {
        // M4: qt chunks were folded into device qw during sampling and streamed to
        // host m_kt. Fold the final partial chunk, then copy qw -> host m_kw.
        unsigned int partial = static_cast<unsigned int>(t_cur % chunk_len);
        if (partial > 0) {
            unsigned int base = t_cur - partial;
            accumulateChunkToQw(base, partial);
            streamChunkToHost(base, partial);
        }
        GPU_STREAM_SYNC(workStream);
        if (!host_transform) cpuCorrelations.m_kw.copy_sync(sc.qw);
        break;
    }

    case 'Y': {
        // Transfer static S(q)
        cpuCorrelations.m_k.copy_sync(sc.q);

        // Dynamic S(q,t): fold final chunk into qw and stream to host m_kt, then m_kw.
        unsigned int partial = static_cast<unsigned int>(t_cur % chunk_len);
        if (partial > 0) {
            unsigned int base = t_cur - partial;
            accumulateChunkToQw(base, partial);
            streamChunkToHost(base, partial);
        }
        GPU_STREAM_SYNC(workStream);
        if (!host_transform) cpuCorrelations.m_kw.copy_sync(sc.qw);
        break;
    }
    
    default: {
        // Case C: S(q) static correlations only
        cpuCorrelations.m_k.copy_sync(sc.q);
        break;
    }
    }  // end switch
    
}

void GpuCorrelations::flush_SC_proj(char p, hostCorrelations& cpuCorrelations, SC_proj& scp, char sc_type, unsigned int t_cur_local) {
    Tensor<cpu_complex, 3>& host_q  = (p == 'p') ? cpuCorrelations.m_k_proj  : cpuCorrelations.m_k_projch;
    Tensor<cpu_complex, 4>& host_qw = (p == 'p') ? cpuCorrelations.m_kw_proj : cpuCorrelations.m_kw_projch;

    if (sc_type == 'Q' || sc_type == 'Y') {
        // Fold and stream the final partial chunk, then transfer S(q,w)
        const unsigned int partial = static_cast<unsigned int>(t_cur_local % chunk_len);
        if (partial > 0) {
            const unsigned int base = t_cur_local - partial;
            accumulateProjChunk(scp, base, partial);
            streamProjChunk(scp, base, partial);
        }
        GPU_STREAM_SYNC(workStream);
        if (sameExtents(host_qw, scp.qw)) host_qw.copy_sync(scp.qw);
    }

    if (sc_type == 'C' || sc_type == 'Y') {
        if (sameExtents(host_q, scp.q)) host_q.copy_sync(scp.q);
    }
}

void GpuCorrelations::recordSample() {
    // Record current time and step size when a sample is taken
    if (n_samples < static_cast<std::size_t>(dt_cpu.extent(0))) {
        dt_cpu(int(n_samples)) = delta_t;
    }
    // Track which step this sample corresponds to
    if (t_cur < static_cast<unsigned int>(sc_step_arr_cpu.extent(0))) {
        sc_step_arr_cpu(int(t_cur)) = static_cast<real>(sc_step);
    }
    t_cur++;
    n_samples++;
}

void GpuCorrelations::publishSamplingInfo(hostCorrelations& cpuCorrelations) {
    // Correlation accumulators are device-precision buffers; publish them to
    // the double-precision Fortran-owned complex arrays explicitly.
    copy_to_fortran(cpuCorrelations.m_k, FortranData::m_k);
    copy_to_fortran(cpuCorrelations.m_kt, FortranData::m_kt);
    copy_to_fortran(cpuCorrelations.m_kw, FortranData::m_kw);
    copy_to_fortran(cpuCorrelations.m_k_proj, FortranData::m_k_proj);
    copy_to_fortran(cpuCorrelations.m_kt_proj, FortranData::m_kt_proj);
    copy_to_fortran(cpuCorrelations.m_kw_proj, FortranData::m_kw_proj);
    copy_to_fortran(cpuCorrelations.m_k_projch, FortranData::m_k_projch);
    copy_to_fortran(cpuCorrelations.m_kt_projch, FortranData::m_kt_projch);
    copy_to_fortran(cpuCorrelations.m_kw_projch, FortranData::m_kw_projch);

    // Copy the recorded delta_t values back to Fortran's deltat_corr array
    if (FortranData::deltat_corr != nullptr && dt_cpu.extent(0) > 0) {
        std::size_t n_copy = std::min(static_cast<std::size_t>(dt_cpu.extent(0)), static_cast<std::size_t>(t_cur));
        for (std::size_t i = 0; i < n_copy; i++) {
            FortranData::deltat_corr[i] = dt_cpu(int(i));
        }
    }
    
    // Copy the recorded sc_step values back to Fortran's scstep_arr array
    if (FortranData::scstep_arr != nullptr && sc_step_arr_cpu.extent(0) > 0) {
        std::size_t n_copy = std::min(static_cast<std::size_t>(sc_step_arr_cpu.extent(0)), static_cast<std::size_t>(t_cur));
        for (std::size_t i = 0; i < n_copy; i++) {
            FortranData::scstep_arr[i] = sc_step_arr_cpu(int(i));
        }
    }
    
    // Update cpuCorrelations with the sample count and time index
    // GPU does NOT normalize - Fortran will handle normalization using sc_nsamp
    cpuCorrelations.sc_nsamp = static_cast<int>(n_samples);
    cpuCorrelations.sc_tidx = static_cast<int>(t_cur);
    
    // Write sample count and time index back to Fortran through FortranData pointers
    if (FortranData::sc_nsamp_ptr != nullptr) {
        *FortranData::sc_nsamp_ptr = static_cast<int>(n_samples);
    }
    if (FortranData::sc_tidx_ptr != nullptr) {
        *FortranData::sc_tidx_ptr = static_cast<int>(t_cur);
    }
}
