#pragma once


#include "c_headers.hpp"
#include "tensor.hpp"
#include "real_type.h"
#include "gpuStructures.hpp"
#include <numeric>
#include "gpu_wrappers.h"
#include "correlation.hpp"
#include "correlation_types.h"
#include <array>
#include <vector>


//#include <complex>

class GpuCorrelations : public Correlation{
private:
   unsigned int isallocated;

    const GpuTensor<real, 3>& emomM;
    const GpuTensor<real, 3>& emom;
    const GpuTensor<real, 2>& mmom;
    GPU_STREAM_T workStream;

    const std::size_t N;
    const std::size_t M;
    const std::size_t nq;
    //std::size_t tidx;
    const std::size_t sc_step;
    const std::size_t sc_sep;

    std::size_t n_samples;
    const char do_sc;
    const char do_proj;
    const char do_projch;
    const std::size_t sc_max_nstep;
    const std::size_t chunk_len;   // M4: device qt holds only this many time slices
    const std::size_t sc_window_fun;
    const std::size_t nw;

    const std::size_t Nchmax;
    const std::size_t NT;

    std::size_t both_flag;
    real delta_t;

    unsigned int  t_cur;
    unsigned int  t_cur_proj;
    unsigned int  t_cur_projch;

    // Independent dynamic series per q: 1, or one per ensemble (sc_ensemble I)
    unsigned int nser;
    // sc_transform F: S(q,w) is computed on the host by FFT from the streamed S(q,t),
    // so the device chunk DFT and the (…,nw) spectrum are not needed
    bool host_transform;
    // Total equal-time S(q) = <|m_l(q)|^2> (sc_static_total)
    bool static_total;
    GpuTensor<gpu_complex, 2> q_ens;   // (3,nq) amplitude of one ensemble
    GpuTensor<real, 2> stot;           // (9,nq) sum of Re m_a conjg(m_b)

    // Anti-aliasing filter for dynamic sampling (sc_filter, see correlation_filter.f90)
    unsigned int filterK;                         // filter order, 0 = instantaneous samples
    std::size_t filterLh;                         // window length K*(sc_step-1)+1
    std::vector<real> filt_h;                     // window weights
    std::array<GpuTensor<real, 3>, 4> filt_acc;   // pending filtered samples (3,N,M)
    std::size_t filt_t0;                          // first step seen
    bool filt_started;

    unsigned int maxThreads;
    unsigned int maxBlocks;
    unsigned int numThreads;


    blocksQW blQ;
    blocksQW blW;
    blocksQWproj blQproj;
    blocksQWproj blQprojch;
    dim3 threads;

    GpuTensor<real, 1> r_mid;
    GpuTensor<real, 2> q;
    GpuTensor<real, 2> coord;
    GpuTensor<real, 1> w;
    GpuTensor<int, 1> widx;   // frequencies computed by the chunk DFT (0-based)
    unsigned int nwc;         // their number
    Tensor<real, 1> dt_cpu;
    Tensor<real, 1> sc_step_arr_cpu;  // Host buffer for sc_step array bookkeeping

    // M4: destination for streamed S(q,t) chunks (host m_kt, size 3*nq*sc_max_nstep).
    // Captured from cpuCorrelations.m_kt in initiate(); the device qt chunk is copied
    // here every chunk_len samples so the device never stores the full series.
    cpu_complex* m_kt_host;

    SC_proj sc_proj;
    SC_proj sc_projch;
    SC sc;

public:
    // Constructor
    GpuCorrelations(const Flag Flags, const SimulationParameters SimParam, const deviceLattice& gpuLattice, const hostCorrelations& cpuCorrelations);
    // Destructor
    ~GpuCorrelations() override;;

    // Initiator
    bool initiate(const Flag Flags, const SimulationParameters SimParam, const hostCorrelations& cpuCorrelations);
    // Projected device bytes; mirror the allocations in initiate(). Device-side
    // arrays only (the large m_k/m_kt/m_kw spectra live host-side).
    static std::size_t estimateBytes(const Flag& Flags, const SimulationParameters& SimParam);
    // Releaser
    void release();
    // Measurements
    void measure(std::size_t mstep) override;
    void flushCorrelations(hostCorrelations& cpuCorrelations, std::size_t mstep) override;
    void recordSample();
    void publishSamplingInfo(hostCorrelations& cpuCorrelations);

private:
    void measure_SC(std::size_t mstep);
    void measure_SC_proj(std::size_t mstep, SC_proj& scp, const blocksQWproj& blQp, char sc_type, unsigned int& t_cur_local);
    // Kernel launches, batched over q to respect the y/z grid limit
    // ens < 0: all ensembles summed; otherwise ensemble ens only
    void launchSqSum(const GpuTensor<real, 3>& spin, int ens = -1);
    void launchSqProj(const GpuTensor<real, 3>& spin, SC_proj& scp, const blocksQWproj& blQp, int kind, unsigned int slot,
                      unsigned int flag, int ens = -1);
    void sampleDynamic(const GpuTensor<real, 3>& spin, unsigned int slot);
    void sampleStaticTotal();
    void advanceChunk();

    // Anti-aliasing filter
    void filterStep(std::size_t mstep);
    bool filterReady(std::size_t mstep) const;
    const GpuTensor<real, 3>& dynamicInput(std::size_t mstep) const;

    void flush_SC(std::size_t mstep, hostCorrelations& cpuCorrelations);
    void flush_SC_proj(char p, hostCorrelations& cpuCorrelations, SC_proj& scp, char sc_type, unsigned int t_cur_local);

    // M4 helpers (base S(q,t) chunked path)
    void streamChunkToHost(unsigned int base, unsigned int count);   // device qt chunk -> host m_kt
    void accumulateChunkToQw(unsigned int base, unsigned int count); // fold qt chunk into device qw

    // Projected S(q,t) chunked path (same scheme as M4)
    void advanceProjChunk(SC_proj& scp, unsigned int& t_cur_local);
    void accumulateProjChunk(SC_proj& scp, unsigned int base, unsigned int count);
    void streamProjChunk(SC_proj& scp, unsigned int base, unsigned int count);

};
