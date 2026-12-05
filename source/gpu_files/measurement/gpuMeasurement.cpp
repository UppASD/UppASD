#include "gpuMeasurement.hpp"
#include "../gpuTestHooks.hpp"
#include "c_helper.h"
#include "stopwatchPool.hpp"
#include "gpuParallelizationHelper.hpp"
#include <cstdlib>
#include <iostream>
#include "gpu_wrappers.h"

#include "measurementQueue.hpp"
#include <stdexcept>
#include <vector>
#include <limits>
using ParallelizationHelper = GpuParallelizationHelper;
namespace mm = kernels::measurement;

namespace {
void requireFortranPointer(const void* pointer, const char* name)
{
    if (pointer == nullptr)
        throw std::runtime_error(std::string("GPU measurement requires initialized Fortran array: ") + name);
}

std::size_t checkedProduct(std::size_t a, std::size_t b, const char* what)
{
    if(a != 0 && b > std::numeric_limits<std::size_t>::max() / a)
        throw std::runtime_error(std::string("GPU measurement memory estimate overflow: ") + what);
    return a * b;
}

std::size_t checkedSum(std::size_t total, std::size_t add, const char* what)
{
    if(add > std::numeric_limits<std::size_t>::max() - total)
        throw std::runtime_error(std::string("GPU measurement memory estimate overflow: ") + what);
    return total + add;
}

std::size_t blocksFor(std::size_t items, std::size_t threads)
{
    return items / threads + static_cast<std::size_t>(items % threads != 0);
}

template<typename T>
void addElements(std::size_t& total, std::size_t count, const char* what)
{
    total = checkedSum(total, checkedProduct(count, sizeof(T), what), what);
}
}

std::size_t GpuMeasurement::estimateBytes(std::size_t N, std::size_t M)
{
    if(!FortranData::do_cuda_measurements || *FortranData::do_cuda_measurements != 'Y') return 0;
    if(!FortranData::do_avrg || !FortranData::do_cumu || !FortranData::do_ene ||
       !FortranData::do_autocorr || !FortranData::do_skyno || !FortranData::NA ||
       !FortranData::Nchmax || !FortranData::avrg_buff || !FortranData::cumu_buff ||
       !FortranData::ene_buff || !FortranData::skyno_buff || !FortranData::nspinwait || !FortranData::ac_buff ||
       !FortranData::do_avrg_proj || !FortranData::do_avrg_projch || !FortranData::do_cumu_proj) {
        throw std::runtime_error("GPU measurement preflight requires initialized Fortran measurement controls");
    }

    const bool avrg = *FortranData::do_avrg == 'Y';
    const bool cumu = *FortranData::do_cumu == 'Y';
    const int doEne = static_cast<int>(*FortranData::do_ene);
    const char avrgProj = *FortranData::do_avrg_proj;
    const char cumuProj = *FortranData::do_cumu_proj;
    const bool avrgProjCh = *FortranData::do_avrg_projch == 'Y';
    const std::size_t NA = *FortranData::NA;
    const std::size_t Nchmax = *FortranData::Nchmax;
    const std::size_t mavgBlocks = blocksFor(M, 256);
    const std::size_t eneBlocks = std::min(blocksFor(M, 256), std::size_t{1024});
    std::size_t total = 0;

    if(avrg) {
        addElements<AverageMagnetizationData>(total, *FortranData::avrg_buff, "average buffer");
        addElements<kernels::measurement::AvgMPart>(total, mavgBlocks, "average partial buffer");
        const std::size_t projection = avrgProj == 'Y' ? 0 : (avrgProj == 'A' ? NA : 0);
        addElements<AverageMagnetizationData>(total, checkedProduct(projection, *FortranData::avrg_buff, "average projection buffer"), "average projection buffer");
        addElements<kernels::measurement::AvgMPart>(total, projection, "average projection partial buffer");
        if(avrgProjCh) {
            addElements<AverageMagnetizationData>(total, checkedProduct(Nchmax, *FortranData::avrg_buff, "average chemistry buffer"), "average chemistry buffer");
            // The constructor currently leaves this launch geometry at its
            // default one block; retain that exact allocation contract here.
            addElements<kernels::measurement::AvgMPart>(total, Nchmax, "average chemistry partial buffer");
            addElements<int>(total, N, "average chemistry atom map");
        }
    }

    if(cumu) {
        addElements<BinderCumulantData>(total, 1, "cumulant buffer");
        if(doEne == 0) addElements<kernels::measurement::BinderPart>(total, blocksFor(M, 32), "cumulant partial buffer");
        else addElements<kernels::measurement::BinderEnePart>(total, checkedProduct(eneBlocks, std::size_t{3}, "energy cumulant partial buffer"), "energy cumulant partial buffer");
        const std::size_t projection = cumuProj == 'Y' ? 0 : (cumuProj == 'A' ? NA : 0);
        addElements<BinderCumulantData>(total, projection, "cumulant projection buffer");
        addElements<kernels::measurement::BinderPart>(total, projection, "cumulant projection partial buffer");
    }

    if(avrg || cumu) {
        addElements<real>(total, checkedProduct(std::size_t{3}, M, "ensemble sums"), "ensemble sums");
        addElements<real>(total, checkedProduct(checkedProduct(blocksFor(N, 256), std::size_t{3}, "ensemble sum partial blocks"), M, "ensemble sum partials"), "ensemble sum partials");
        if(avrgProj == 'Y' || cumuProj == 'Y') addElements<int>(total, N, "type projection atom map");
        if(avrgProj == 'A' || cumuProj == 'A') {
            addElements<real>(total, checkedProduct(checkedProduct(std::size_t{3}, NA, "basis sums"), M, "basis sums"), "basis sums");
            // The current constructor's default dim3 is one block for this
            // projection path, so this deliberately mirrors its allocation.
            addElements<real>(total, checkedProduct(checkedProduct(checkedProduct(std::size_t{3}, NA, "basis partials"), M, "basis partials"), std::size_t{1}, "basis partials"), "basis partials");
        }
    }

    switch(skyrmionMethodFromFlag(*FortranData::do_skyno)) {
    case SkyrmionMethod::BruteForce:
        requireFortranPointer(FortranData::dxyz_vec, "dxyz_vec");
        requireFortranPointer(FortranData::dxyz_atom, "dxyz_atom");
        requireFortranPointer(FortranData::dxyz_list, "dxyz_list");
        addElements<SkyrmionNumberData>(total, *FortranData::skyno_buff, "skyrmion buffer");
        // NX/NY/NZ/NT are currently hard-coded to zero in GpuMeasurement,
        // so only its per-atom staging is resident in this path.
        addElements<real>(total, checkedProduct(checkedProduct(std::size_t{3}, std::size_t{26}, "skyrmion vectors"), N, "skyrmion vectors"), "skyrmion vectors");
        addElements<int>(total, checkedProduct(std::size_t{26}, N, "skyrmion atoms"), "skyrmion atoms");
        addElements<int>(total, N, "skyrmion list");
        addElements<real>(total, checkedProduct(checkedProduct(std::size_t{9}, N, "skyrmion gradients"), M, "skyrmion gradients"), "skyrmion gradients");
        addElements<kernels::measurement::SumPart>(total, 128, "skyrmion partial buffer");
        break;
    case SkyrmionMethod::Triangulation: {
        requireFortranPointer(FortranData::N1, "N1");
        requireFortranPointer(FortranData::N2, "N2");
        requireFortranPointer(FortranData::N3, "N3");
        requireFortranPointer(FortranData::NT, "NT");
        if (*FortranData::N1 == 0 || *FortranData::N2 == 0 || *FortranData::N3 == 0 || *FortranData::NT == 0 ||
            checkedProduct(checkedProduct(*FortranData::N1, *FortranData::N2, "triangulation skyrmion grid"),
                           checkedProduct(*FortranData::N3, *FortranData::NT, "triangulation skyrmion grid"),
                           "triangulation skyrmion grid") != N) {
            throw std::runtime_error("GPU triangulation skyrmion grid does not match the atom count");
        }
        addElements<SkyrmionNumberData>(total, *FortranData::skyno_buff, "skyrmion buffer");
        const std::size_t gridSize = checkedProduct(
            checkedProduct(*FortranData::N1, *FortranData::N2, "skyrmion grid"),
            checkedProduct(*FortranData::N3, *FortranData::NT, "skyrmion grid"),
            "skyrmion grid");
        const std::size_t triangleCount = checkedProduct(std::size_t{2}, gridSize, "skyrmion triangles");
        addElements<uint>(total, checkedProduct(std::size_t{3}, triangleCount, "skyrmion triangle indices"),
                          "skyrmion triangle indices");
        addElements<kernels::measurement::SumPart>(total, blocksFor(
                     triangleCount, 128),
                     "skyrmion partial buffer");
        break;
    }
    case SkyrmionMethod::None:
        break;
    }

    if(doEne > 0) {
        addElements<EnergyData>(total, *FortranData::ene_buff, "energy buffer");
        addElements<kernels::measurement::EnePart>(total, checkedProduct(eneBlocks, std::size_t{kernels::measurement::N_ENERGY_TYPES}, "energy partial buffer"), "energy partial buffer");
    }
    if(*FortranData::do_autocorr == 'Y') {
        const std::size_t nspinwait = *FortranData::nspinwait;
        const std::size_t acBuff = *FortranData::ac_buff;
        addElements<real>(total, checkedProduct(checkedProduct(checkedProduct(std::size_t{3}, N, "autocorrelation spins"), M, "autocorrelation spins"), nspinwait, "autocorrelation spins"), "autocorrelation spins");
        addElements<real>(total, checkedProduct(blocksFor(checkedProduct(checkedProduct(std::size_t{3}, N, "autocorrelation tasks"), M, "autocorrelation tasks"), 256), nspinwait, "autocorrelation blocks"), "autocorrelation blocks");
        addElements<real>(total, checkedProduct(nspinwait, acBuff, "autocorrelation buffer"), "autocorrelation buffer");
    }
    return total;
}

GpuMeasurement::GpuMeasurement(const deviceLattice& gpuLattice,
                                const deviceEnergies& gpuEnergies,
                                 Tensor<real, 3>& f_emomM, 
                                 Tensor<real, 3>& f_emom,
                                 Tensor<real, 2>& f_mmom,
                                 Tensor<real, 3>& f_beff,
                                 const GpuTensor<real, 3>* thermalField,
                                 MeasurementQueue& mq,
                                 bool p_do_jtensor,
                                 bool alwaysCopy
                               )
: gpuLattice(gpuLattice)
, gpuEnergies(gpuEnergies)
, do_gpu_measurements(*FortranData::do_cuda_measurements)
, mqueue(mq)
, N(gpuLattice.emomM.extent(1))
, M(gpuLattice.emomM.extent(2))
, NX(FortranData::N1 ? *FortranData::N1 : 0)
, NY(FortranData::N2 ? *FortranData::N2 : 0)
, NZ(FortranData::N3 ? *FortranData::N3 : 0)
, NT(FortranData::NT ? *FortranData::NT : 0)
, NA(*FortranData::NA)
, Nchmax(*FortranData::Nchmax)
//, NX(128) // TODO: dont hardcode these values, needs to be imported from Fortran
//, NY(128)
//, NZ(1)
//, NT(1)
, do_jtensor(p_do_jtensor)
, measurementWriter(do_jtensor)
, cpuMeas(gpuLattice.emomM, gpuLattice.emom, gpuLattice.mmom, gpuLattice.beff, thermalField,
          f_emomM, f_emom, f_mmom, f_beff, mq)
, workStream( ParallelizationHelperInstance.getWorkStream() )
, stopwatch(GlobalStopwatchPool::get("Gpu measurement"), workStream)
, do_avrg(*FortranData::do_avrg == 'Y')
, do_avrg_proj(*FortranData::do_avrg_proj)
, do_avrg_projch(*FortranData::do_avrg_projch == 'Y')
, do_cumu_proj(*FortranData::do_cumu_proj)
, do_cumu_projch(0)
, mavg_kernel_threads(256)
, mavg_kernel_blocks(mm::ceil_div(M, mavg_kernel_threads.x))
, do_cumu(*FortranData::do_cumu == 'Y')
, cumu_kernel_threads(32)
, cumu_kernel_blocks(mm::ceil_div(M, cumu_kernel_threads.x))
, cumu_ene_maxBlocks(1024)
, cumu_ene_maxThreads(256)
, cumu_ene_kernel_threads(cumu_ene_maxThreads)
, cumu_ene_kernel_blocks(std::min(((M + cumu_ene_maxThreads - 1) / cumu_ene_maxThreads), cumu_ene_maxBlocks), 3, 1)
, sumOverAtoms_kernel_threads(256, 1)
, sumOverAtoms_kernel_blocks(mm::ceil_div(N, sumOverAtoms_kernel_threads.x), 3 * M)
, do_autocorr((*FortranData::do_autocorr=='Y') ? true : false)
, nspinwait(*FortranData::nspinwait)
, n0spinwait(0)
, ac_buff(*FortranData::ac_buff)
, ac_step(*FortranData::ac_step)
, sw_next(0)
, ac_maxThreads(256)
, ac_maxBlocks(1024)
, ac_count(0)
, do_skyno(skyrmionMethodFromFlag(*FortranData::do_skyno))
, nsimp(2 * NX * NY * NZ * NT)
, skyno_kernel_threads(128, 1)
, skyno_kernel_blocks(skyrmionKernelNumBlocks(do_skyno, N, M, nsimp, skyno_kernel_threads.x))
, do_ene(*FortranData::do_ene)
, ene_step(*FortranData::ene_step)
, ene_buff(*FortranData::ene_buff)
, ene_types(kernels::measurement::N_ENERGY_TYPES)
, mub(*FortranData::mub)
, mry(*FortranData::mry)
, fcinv(mub / mry)
{
    
    isAllocated = false;
    if (do_avrg)
    {
        assert(*FortranData::avrg_step > 0 && *FortranData::avrg_buff > 0);

        mavg_buff_gpu.Allocate(*FortranData::avrg_buff);
        mavg_buff_gpu.zeros();

        mavg_buff_cpu.AllocateHost(*FortranData::avrg_buff);
        mavg_buff_cpu.zeros();

        mavg_partial_buff.Allocate(mavg_kernel_blocks.x);

        mavg_iter.AllocateHost(*FortranData::avrg_buff);
        mavg_iter.zeros();
        if((do_avrg_proj=='Y')){
            mavg_proj_kernel_blocks = {1,1,1};
            mavg_proj_buff_gpu.Allocate(NT, *FortranData::avrg_buff);
            mavg_proj_buff_gpu.zeros();
            mavg_proj_buff_cpu.AllocateHost(NT, *FortranData::avrg_buff);
            mavg_proj_buff_cpu.zeros();
            mavg_proj_partial_buff.Allocate(mavg_proj_kernel_blocks.x, NT);
            mavg_proj_partial_buff.zeros();
        }
        else if((do_avrg_proj=='A')){
            mavg_proj_kernel_blocks = {1,1,1};
            mavg_proj_buff_gpu.Allocate(NA, *FortranData::avrg_buff);
            mavg_proj_buff_gpu.zeros();
            mavg_proj_buff_cpu.AllocateHost(NA, *FortranData::avrg_buff);
            mavg_proj_buff_cpu.zeros();
            mavg_proj_partial_buff.Allocate(mavg_proj_kernel_blocks.x, NA);
            mavg_proj_partial_buff.zeros();

        }
        if((do_avrg_projch=='Y')){
            mavg_projch_buff_gpu.Allocate(Nchmax, *FortranData::avrg_buff);
            mavg_projch_buff_gpu.zeros();
            mavg_projch_buff_cpu.AllocateHost(Nchmax, *FortranData::avrg_buff);
            mavg_projch_buff_cpu.zeros();
            mavg_projch_partial_buff.Allocate(mavg_projch_kernel_blocks.x, Nchmax);
            mavg_projch_partial_buff.zeros();
        }

        std::cout << "AverageMagnetization observable added" << std::endl;
    }

    if (do_cumu)
    {
        assert(*FortranData::cumu_step > 0 && *FortranData::cumu_buff > 0);

        cumu_buff_gpu.Allocate(1);
        cumu_buff_gpu.zeros();

        cumu_buff_cpu.AllocateHost(1);
        cumu_buff_cpu.zeros();

        if (do_ene==0) cumu_partial_buff.Allocate(cumu_kernel_blocks.x);
        // binderCumulantEnergy_partial writes one entry per block over the full
        // 2D grid (block_parts[blockIdx.y * gridDim.x + blockIdx.x]) and the
        // finalize kernel reads block_parts[t * nblocks + tid] for all
        // N_BINDER_TYPES rows, so size this by the launch geometry rather than
        // by the x-extent alone.
        else cumu_ene_partial_buff.Allocate(cumu_ene_kernel_blocks.x * cumu_ene_kernel_blocks.y);

        if(do_cumu_proj == 'Y'){
            cumu_proj_kernel_blocks = {1,1,1};

            cumu_proj_buff_gpu.Allocate(NT);
            cumu_proj_buff_gpu.zeros();

            cumu_proj_buff_cpu.AllocateHost(NT);
            cumu_proj_buff_cpu.zeros();

            cumu_proj_partial_buff.Allocate(cumu_proj_kernel_blocks.x, NT);
            cumu_proj_partial_buff.zeros();
        }
        else if(do_cumu_proj == 'A'){
            cumu_proj_kernel_blocks = {1,1,1};

            cumu_proj_buff_gpu.Allocate(NA);
            cumu_proj_buff_gpu.zeros();

            cumu_proj_buff_cpu.AllocateHost(NA);
            cumu_proj_buff_cpu.zeros();

            cumu_proj_partial_buff.Allocate(cumu_proj_kernel_blocks.x, NA);
            cumu_proj_partial_buff.zeros();

        }
        
        if(do_cumu_projch){

            cumu_projch_kernel_blocks = {1,1,1};

            cumu_projch_buff_gpu.Allocate(NT);
            cumu_projch_buff_gpu.zeros();

            cumu_projch_buff_cpu.AllocateHost(NT);
            cumu_projch_buff_cpu.zeros();

            cumu_projch_partial_buff.Allocate(cumu_projch_kernel_blocks.x, NT);
            cumu_projch_partial_buff.zeros();
        }

        std::cout << "BinderCumulant observable added" << std::endl;
    }

    if (do_avrg || do_cumu)
    {
        emomMEnsembleSums.Allocate(3, M);
        emomMEnsembleSums.zeros();

        emomMEnsembleSums_partial.Allocate(sumOverAtoms_kernel_blocks.x, 3, M);
        emomMEnsembleSums_partial.zeros();

        if((do_avrg_proj=='Y')||(do_cumu_proj == 'Y')){
            emomMEnsembleNTSums.Allocate(3, NT, M);
            emomMEnsembleNTSums.zeros();
            emomMEnsembleNTSums_partial.Allocate(sumOverAtoms_NT_kernel_blocks.x, 3, NT, M);
            emomMEnsembleNTSums_partial.zeros();
            atype_gpu.Allocate(N);
            requireFortranPointer(FortranData::lattice_atype, "atype");
            atype_cpu.set(FortranData::lattice_atype, static_cast<long int>(N));
            atype_gpu.copy_sync(atype_cpu);

        }
        if((do_avrg_proj=='A')||(do_cumu_proj=='A')){
            emomMEnsembleNASums.Allocate(3, NA, M);
            emomMEnsembleNASums.zeros();
            emomMEnsembleNASums_partial.Allocate(sumOverAtoms_NA_kernel_blocks.x, 3, NA, M);
            emomMEnsembleNASums_partial.zeros();
        }
        if((do_avrg_projch=='Y')||(do_cumu_projch=='Y')){
            emomMEnsembleNCSums.Allocate(3, Nchmax, M);
            emomMEnsembleNCSums.zeros();
            emomMEnsembleNCSums_partial.Allocate(sumOverAtoms_NC_kernel_blocks.x, 3, Nchmax, M);
            emomMEnsembleNCSums_partial.zeros();
            achem_ch_gpu.Allocate(N);
            requireFortranPointer(FortranData::achem_ch, "achem_ch");
            achem_ch_cpu.set(FortranData::achem_ch, static_cast<long int>(N));
            achem_ch_gpu.copy_sync(achem_ch_cpu);
            
        }
    }

    if (do_skyno == SkyrmionMethod::BruteForce || do_skyno == SkyrmionMethod::Triangulation)
    {
        assert(*FortranData::skyno_step > 0 && *FortranData::skyno_buff > 0);

        skyno_buff_gpu.Allocate(*FortranData::skyno_buff + 1);
        skyno_buff_gpu.zeros();

        skyno_buff_cpu.AllocateHost(*FortranData::skyno_buff + 1);
        skyno_buff_cpu.zeros();

        skyno_iter.AllocateHost(*FortranData::skyno_buff);
        skyno_iter.zeros();

        std::cout << "SkyrmionNumber observable added" << std::endl;
    }

    if (do_skyno == SkyrmionMethod::BruteForce)
    {
        requireFortranPointer(FortranData::dxyz_vec, "dxyz_vec");
        requireFortranPointer(FortranData::dxyz_atom, "dxyz_atom");
        requireFortranPointer(FortranData::dxyz_list, "dxyz_list");
        Tensor<real, 3> dxyz_vec_fortran(FortranData::dxyz_vec, 3, 26, N);
        dxyz_vec.Allocate(3, 26, N);
        dxyz_vec.copy_sync(dxyz_vec_fortran);

        Tensor<int, 2> dxyz_atom_fortran(FortranData::dxyz_atom, 26, N);
        dxyz_atom.Allocate(26, N);
        dxyz_atom.copy_sync(dxyz_atom_fortran);

        Tensor<int, 1> dxyz_list_fortran(FortranData::dxyz_list, N);
        dxyz_list.Allocate(N);
        dxyz_list.copy_sync(dxyz_list_fortran);

        grad_mom.Allocate(3, 3, N, M);
        grad_mom.zeros();

        skyno_partial_buff.Allocate(skyno_kernel_threads.x * skyno_kernel_threads.y);
    }

    if (do_skyno == SkyrmionMethod::Triangulation)
    {
        if (nsimp == 0)
            throw std::invalid_argument("NX, NY, NZ and NT needs to be set from Fortran. Currently only works with hard coded values.");

        simp.Allocate(3, nsimp);
        skyno_partial_buff.Allocate(skyno_kernel_blocks.x);

        const uint pairs = nsimp / 2;
        const uint threads = 256;
        const uint blocks = mm::ceil_div(pairs, threads);

        mm::delaunay_tri_tri<<<blocks, threads, 0, workStream>>>(NX, NY, NZ, NT, simp);
    }

    if (do_ene>0)
    {

        assert(*FortranData::ene_step > 0 && *FortranData::ene_buff > 0);

        ene_maxBlocks = 1024;
        ene_maxThreads = 256;
        ene_kernel_threads = ene_maxThreads;
        ene_kernel_blocks =  dim3(std::min(((M + ene_maxThreads - 1) / ene_maxThreads), ene_maxBlocks), ene_types, 1);
        energy_buff_gpu.Allocate(*FortranData::ene_buff);
        energy_buff_cpu.AllocateHost(*FortranData::ene_buff);
        energy_buff_gpu.zeros();
        energy_buff_cpu.zeros();
        energy_iter.AllocateHost(*FortranData::ene_buff);
        energy_iter.zeros();
        energy_partial_buff.Allocate(ene_kernel_blocks.x, ene_types);

        printf("WARNING: DO NOT USE BIG_GRID WITH GPU CALCULATIONS OF ENERGY\n");
    }
    if (do_autocorr){
        sw_threads = 256;
        sw_tasks = 3*N*M;
        sw_blocks = (sw_tasks + sw_threads - 1)/sw_threads;
        indxb_ac.set(FortranData::indxb_ac, ac_buff);
        //spinwait_cpu.set (FortranData::spinwait, 3, N, nspinwait);
        spinwaittable_cpu.set(FortranData::spinwaittable, nspinwait);
        spinwait_gpu.Allocate(3, N, M, nspinwait);
        spinwait_gpu.zeros();
        fill_spinwait<<<sw_blocks, sw_threads, 0, workStream>>>(spinwait_gpu, gpuLattice.emom, sw_tasks, 0);
        
        sw_curIdx = 0;
        printf("\n do_ac = %c, swtt size = %ld\n ", do_autocorr,
               static_cast<long>(spinwaittable_cpu.extent(0)));
        sw_next = spinwaittable_cpu(0);
        sw_curr = 0;

        ac_tasksX = 3 * N * M;
        ac_threadsX = ac_maxThreads;
        ac_blocksX =  std::min(((ac_tasksX + ac_threadsX - 1) / ac_threadsX), ac_maxBlocks);
        ac_threads = {ac_threadsX, 1, 1};

        ac_block_gpu.Allocate(ac_blocksX, nspinwait);
        ac_block_gpu.zeros();

        autocorr_buff_gpu.Allocate(nspinwait, ac_buff);
        autocorr_buff_gpu.zeros();

        autocorr_buff_cpu.AllocateHost(nspinwait, ac_buff);
        autocorr_buff_cpu.zeros(); 
        
        indxb_ac.AllocateHost(ac_buff);
        indxb_ac.zeros();
    }


    isAllocated = true;
    stopwatch.add("constructor");
}

void GpuMeasurement::release(){
    if(!isAllocated)
        return;

    if (do_avrg)
    {
        mavg_buff_gpu.Free();
        mavg_buff_cpu.FreeHost();
        mavg_partial_buff.Free();
        mavg_iter.FreeHost();
        if((do_avrg_proj=='Y')||(do_avrg_proj=='A')){
            mavg_proj_buff_gpu.Free();
            mavg_proj_buff_cpu.FreeHost();
            mavg_proj_partial_buff.Free();
        }
        if((do_avrg_projch=='Y')){
            mavg_projch_buff_gpu.Free();
            mavg_projch_buff_cpu.FreeHost();
            mavg_projch_partial_buff.Free();
        }
    }

    if (do_cumu)
    {
        cumu_buff_gpu.Free();
        cumu_buff_cpu.FreeHost();
        if (do_ene==0) cumu_partial_buff.Free();
        else cumu_ene_partial_buff.Free();

        if((do_cumu_proj == 'Y')||(do_cumu_proj == 'A')){
            cumu_proj_buff_gpu.Free();
            cumu_proj_buff_cpu.FreeHost();
            cumu_proj_partial_buff.Free();
        }

        if(do_cumu_projch){
            cumu_projch_buff_gpu.Free();
            cumu_projch_buff_cpu.FreeHost();
            cumu_projch_partial_buff.Free();
        }

    }

    if (do_avrg || do_cumu)
    {
        emomMEnsembleSums.Free();
        emomMEnsembleSums_partial.Free();

        if((do_avrg_proj=='Y')||(do_cumu_proj == 'Y')){
            emomMEnsembleNTSums.Free();
            emomMEnsembleNTSums_partial.Free();
            atype_gpu.Free();
        }
        if((do_avrg_proj=='A')||(do_cumu_proj=='A')){
            emomMEnsembleNASums.Free();
            emomMEnsembleNASums_partial.Free();
        }
        if((do_avrg_projch=='Y')||(do_cumu_projch=='Y')){
            emomMEnsembleNCSums.Free();
            emomMEnsembleNCSums_partial.Free();
            achem_ch_gpu.Free();          
        }     
    }

    if (do_skyno == SkyrmionMethod::BruteForce || do_skyno == SkyrmionMethod::Triangulation)
    {
        skyno_buff_gpu.Free();
        skyno_buff_cpu.FreeHost();
        skyno_iter.FreeHost();
        skyno_partial_buff.Free();
    }

    if (do_skyno == SkyrmionMethod::BruteForce)
    {
        dxyz_vec.Free();
        dxyz_atom.Free();
        dxyz_list.Free();
        grad_mom.Free();
    }

    if (do_skyno == SkyrmionMethod::Triangulation)
    {
        simp.Free();
    }

    if (do_ene>0)
    {
        energy_buff_gpu.Free();
        energy_partial_buff.Free();
        energy_buff_cpu.FreeHost();
        energy_iter.FreeHost();
    }
      
    if (do_autocorr)
    {
        spinwait_gpu.Free();
        ac_block_gpu.Free();
        autocorr_buff_gpu.Free();
        autocorr_buff_cpu.FreeHost();
        indxb_ac.FreeHost();
    }

    isAllocated = false;
}

GpuMeasurement::~GpuMeasurement()
{
    release();
}


void GpuMeasurement::measure(std::size_t mstep)
{
    cpuMeas.measure(mstep);

    --mstep; // this is because the simulation loop begins at 1 because of Fortran indexing

    const bool avrg = timeToMeasure(MeasurementType::AverageMagnetization, mstep);
    const bool cumu = timeToMeasure(MeasurementType::BinderCumulant, mstep);
    const bool energy = timeToMeasure(MeasurementType::Energy, mstep);
    const bool autocorr = timeToMeasure(MeasurementType::Autocorrelation, mstep);

    if (avrg || cumu)
    {
        calculateEmomMSum();
        stopwatch.add("sum reduction of emomM for shared use");
    }

    if (avrg)
    {
        measureAverageMagnetization(mstep);
        stopwatch.add("average magnetization");
    }

    if (energy)
    {
        measureEnergy(mstep);
        stopwatch.add("energy");
    }

    if (cumu)
    {
        measureBinderCumulant(mstep);
        stopwatch.add("binder cumulant");
    }

    if (timeToMeasure(MeasurementType::SkyrmionNumber, mstep))
    {
        measureSkyrmionNumber(mstep);
        stopwatch.add("skyrmion number");
    }
    if(autocorr){
        measureAutocorrelation(mstep);
        stopwatch.add("autocorelation");

    }//0 - exch, 1 - ani, 2 - dm, 3 - tensor, 4 - external, 5 - total

    

}


void GpuMeasurement::finalize(std::size_t mstep)
{
    --mstep; // this is because the simulation loop begins at 1 because of Fortran indexing

    if (do_avrg || do_cumu)
    {
        calculateEmomMSum();
        stopwatch.add("sum reduction of emomM for shared use");
    }

    if (do_avrg)
    {
        measureAverageMagnetization(mstep);
        stopwatch.add("average magnetization");

        if (mavg_count > 0)
            saveToFile(MeasurementType::AverageMagnetization);
    }

    if (do_gpu_measurements && (do_ene==1))
    {
        // The final state has already gone through hamCalc.heisge(..., true)
        // and measureEnergy in SDmphase.  Flushing must only drain a partial
        // buffer; sampling again can duplicate an iteration after its energy
        // buffer was reset and is not tied to a fresh Hamiltonian evaluation.
        if (energy_count > 0)
            saveToFile(MeasurementType::Energy);
        stopwatch.add("energy");
    }

    if (do_cumu)
    {
        measureBinderCumulant(mstep);
        stopwatch.add("binder cumulant");

        if (cumu_count > 0)
            saveToFile(MeasurementType::BinderCumulant);
    }

    if (do_skyno != SkyrmionMethod::None)
    {
        measureSkyrmionNumber(mstep);
        stopwatch.add("skyrmion number");

        if (skyno_count > 0)
            saveToFile(MeasurementType::SkyrmionNumber);
    }

    if (do_autocorr)
    {
        if (ac_count > 0)
            saveToFile(MeasurementType::Autocorrelation);
    }

    cpuMeas.flushMeasurements(mstep + 1, &mqueue);

}


void GpuMeasurement::measureAverageMagnetization(std::size_t mstep)
{
    const size_t smem = mm::nwarps(mavg_kernel_threads) * sizeof(real);

    mm::averageMagnetization_partial<<<mavg_kernel_blocks, mavg_kernel_threads, smem, workStream>>>(
            emomMEnsembleSums, N, M, mavg_partial_buff.data()
    );


    mm::averageMagnetization_finalize<<<1, mavg_kernel_threads, smem, workStream>>>(
            mavg_partial_buff.data(), mavg_kernel_blocks.x, M, mavg_buff_gpu.data()[mavg_count]
    );

    fill_index(mavg_iter, mstep, mavg_count);
    mavg_count++;

    if (mavg_count >= *FortranData::avrg_buff)
    {
        saveToFile(MeasurementType::AverageMagnetization);
    }
}


void GpuMeasurement::measureBinderCumulant(std::size_t mstep)
{
    if ((do_ene==0))
    {
        const size_t smem = mm::nwarps(cumu_kernel_threads) * sizeof(real);

        mm::binderCumulantNoEnergy_partial<<<cumu_kernel_blocks, cumu_kernel_threads, smem, workStream>>>(
                emomMEnsembleSums, N, M, cumu_partial_buff.data()
        );

        mm::binderCumulantNoEnergy_finalize<<<1, cumu_kernel_threads, smem, workStream>>>(
                cumu_partial_buff.data(),
                cumu_kernel_blocks.x,
                N,
                M,
                *FortranData::temperature,
                *FortranData::mub,
                *FortranData::k_bolt,
                *cumu_buff_gpu.data()
        );
    }
    else
    {
        //throw std::invalid_argument("Not yet implemented.");

        mm::binderCumulantEnergy_partial<<<cumu_ene_kernel_blocks, cumu_ene_kernel_threads, 0, workStream>>>(
                emomMEnsembleSums, gpuEnergies.energyM, N, M, cumu_ene_partial_buff.data()
        );

        mm::binderCumulantEnergy_finalize<<<1, cumu_ene_maxBlocks, 0, workStream>>>(
                                                                        cumu_ene_partial_buff.data(),
                                                                        cumu_ene_kernel_blocks.x,
                                                                        N,
                                                                        M,
                                                                        *FortranData::temperature,
                                                                        *FortranData::mub,
                                                                        *FortranData::k_bolt,
                                                                        *FortranData::mry,
                                                                        *cumu_buff_gpu.data()
                                                                    );
    }


    if ((cumu_count++ % *FortranData::cumu_buff) == 0)
    {
        saveToFile(MeasurementType::BinderCumulant);
    }

}

void GpuMeasurement::measureSkyrmionNumber(std::size_t mstep)
{
    const size_t stats_index = *FortranData::skyno_buff;

    if (do_skyno == SkyrmionMethod::BruteForce)
    {
        mm::grad_moments<<<skyno_kernel_blocks, skyno_kernel_threads, 0, workStream>>>(
                gpuLattice.emom, dxyz_vec, dxyz_atom, dxyz_list, grad_mom
        );


        size_t smem = mm::nwarps(skyno_kernel_threads) * sizeof(real);
        mm::pontryagin_no_partial<<<skyno_kernel_blocks, skyno_kernel_threads, smem, workStream>>>(
                gpuLattice.emom, grad_mom, skyno_partial_buff.data()
        );

        smem = skyno_kernel_threads.x * sizeof(real);
        mm::pontryagin_no_finalize<<<1, skyno_kernel_threads, smem, workStream>>>(
                skyno_partial_buff.data(), skyno_kernel_blocks.x, M, NA,
                skyno_buff_gpu.data()[stats_index], skyno_buff_gpu.data()[skyno_count]
        );
    }

    else if (do_skyno == SkyrmionMethod::Triangulation)
    {
        size_t smem = mm::nwarps(skyno_kernel_threads) * sizeof(real);
        mm::pontryagin_tri_partial<<<skyno_kernel_blocks, skyno_kernel_threads, smem, workStream>>>(
                gpuLattice.emom, simp, skyno_partial_buff.data()
        );

        smem = skyno_kernel_threads.x * sizeof(real);
        mm::pontryagin_tri_finalize<<<1, skyno_kernel_threads, smem, workStream>>>(
                skyno_partial_buff.data(), skyno_kernel_blocks.x, NA, M,
                skyno_buff_gpu.data()[stats_index], skyno_buff_gpu.data()[skyno_count]
        );
    }

    fill_index(skyno_iter, mstep, skyno_count);
    skyno_count++;

    if (skyno_count >= *FortranData::skyno_buff)
    {
        saveToFile(MeasurementType::SkyrmionNumber);
    }
}


void GpuMeasurement::measureEnergy(size_t mstep)
{
    // copy from gpuLattice to energy gpu buffer,
    // all the calculations for energy is done together with hamiltonian calculations
    //GPU_MEMCPY(energy_buff_gpu.data()+energy_count, gpuLattice.energy.data(),
           // 1 * sizeof(EnergyData), GPU_MEMCPY_DEVICE_TO_DEVICE);
           
           
    mm::averageEnergy_partial<<<ene_kernel_blocks, ene_kernel_threads, 0, workStream>>>(gpuEnergies.energyM, M, energy_partial_buff.data());

    mm::averageEnergy_final<<<1, ene_maxBlocks, 0, workStream>>>(
            energy_partial_buff.data(), ene_kernel_blocks.x, M, fcinv, energy_buff_gpu.data()[energy_count]);

    // Acceptance-only measurement trace. It is deliberately guarded because
    // production field/energy evaluation must not acquire a host sync.
    if(gpuTestHooks().traceDipEnergy) {
        GPU_STREAM_SYNC(workStream);
        std::vector<kernels::measurement::EnePart> partial(energy_partial_buff.size());
        EnergyData trace{};
        GPU_MEMCPY(partial.data(), energy_partial_buff.data(), partial.size() * sizeof(partial[0]),
                   GPU_MEMCPY_DEVICE_TO_HOST);
        GPU_MEMCPY(&trace, energy_buff_gpu.data() + energy_count, sizeof(trace), GPU_MEMCPY_DEVICE_TO_HOST);
        for(unsigned int column = 0; column < ene_types; ++column)
            std::printf("GPU_TEST_MEAS_PARTIAL column=%u sum=%.17e\n", column,
                        static_cast<double>(partial[column * ene_kernel_blocks.x].sum[column]));
        std::printf("GPU_TEST_MEAS_FINAL total=%.17e dip=%.17e\n",
                    static_cast<double>(trace.total), static_cast<double>(trace.Dip));
    }

   //printf("ene_step = %i, mstep = %i, ene_buff = %i, ene_ext = %i, ene_count = %i\n", 
    //ene_step, mstep, ene_buff,  energy_buff_gpu.extent(0), energy_count);
    
    fill_index(energy_iter, mstep, energy_count);
    energy_count++;

    if ((energy_count % *FortranData::ene_buff) == 0)
    {
        saveToFile(MeasurementType::Energy);
    }
}

void GpuMeasurement::measureAutocorrelation(std::size_t mstep)
{
 
   // printf("sw_next = %i, mstep = %i\n", sw_next, mstep);

    if (((mstep % ac_step) == 0)||(mstep == sw_curr)){
        // Evaluate every waiting time; not-yet-sampled slots remain zero, as on CPU.
        ac_blocks = {ac_blocksX, nspinwait, 1};
        real norm = 1/(static_cast<real>(gpuLattice.emom.extent(1)*gpuLattice.emom.extent(2)));
        //printf("cur swIdx = %i,  max sw = %i\n\n", sw_curIdx, nspinwait);
        //if (mstep == sw_curr) printf("HERE!\n");


        calc_autocorr_block<<<ac_blocks, ac_threads, 0, workStream>>>(ac_block_gpu, spinwait_gpu, gpuLattice.emom);
        calc_autocorr_final<<<nspinwait, ac_maxBlocks, 0, workStream>>>(ac_block_gpu, autocorr_buff_gpu, norm, ac_count, ac_blocksX);
    

        fill_index(indxb_ac, mstep + 1, ac_count);
        ac_count++;

        if (ac_count >= *FortranData::ac_buff)
        {
            saveToFile(MeasurementType::Autocorrelation);

        }
    }
   
}
   
void GpuMeasurement::updateAC(std::size_t mstep)
{
    if (!do_autocorr)
        return;

    // Slot j receives the state at spinwaitt(j), matching CPU autocorr_sample.
    while (sw_curIdx < nspinwait && mstep == spinwaittable_cpu(sw_curIdx)) {
        fill_spinwait<<<sw_blocks, sw_threads, 0, workStream>>>(spinwait_gpu, gpuLattice.emom, sw_tasks, sw_curIdx);
        sw_curr = static_cast<int>(mstep);
        ++sw_curIdx;
        if (sw_curIdx < nspinwait)
            sw_next = spinwaittable_cpu(sw_curIdx);
    }

}
   


void GpuMeasurement::calculateEmomMSum()
{
    size_t smem = mm::nwarps(sumOverAtoms_kernel_threads) * sizeof(real);
    mm::sumOverAtoms_partial<<<sumOverAtoms_kernel_blocks, sumOverAtoms_kernel_threads, smem, workStream>>>(
            gpuLattice.emomM,
            emomMEnsembleSums_partial
    );

    const dim3 threads = 256;
    const dim3 grid = 3 * M;
    // block_reduce_sum_1d only needs one slot per warp; the finalize kernel walks
    // the nblocks partials with a grid-stride loop, so shared memory must NOT scale
    // with the atom-block count (that overflows the 48 kB/block limit past ~1.5 M
    // atoms and the launch fails with cudaErrorInvalidValue). Match the partial launch.
    smem = mm::nwarps(threads) * sizeof(real);
    mm::sumOverAtoms_finalize<<<grid, threads, smem, workStream>>>(
            emomMEnsembleSums_partial,
            sumOverAtoms_kernel_blocks.x,
            emomMEnsembleSums
    );
}


void GpuMeasurement::saveToFile(MeasurementType mtype)
{
    // A host writer consumes these buffers.  Do not make unrelated streams
    // wait; all producers above are ordered on workStream.
    GPU_STREAM_SYNC(workStream);

    switch (mtype)
    {
    case MeasurementType::AverageMagnetization:
        mavg_buff_cpu.copy_sync(mavg_buff_gpu);

        measurementWriter.write(
                mavg_iter.data(),
                mavg_buff_cpu.data(),
                mavg_count
        );

        mavg_buff_gpu.zeros_async(workStream);
        mavg_buff_cpu.zeros();
        mavg_count = 0;
        mavg_iter.zeros();
    break;

    case MeasurementType::BinderCumulant:
        cumu_buff_cpu.copy_sync(cumu_buff_gpu);

        measurementWriter.write(
                &cumu_count, // TODO: in fortran the equiv to cumu_count is printed, but should it not be mstep?
                cumu_buff_cpu.data(),
                1
        );
    break;

    case MeasurementType::SkyrmionNumber:
        skyno_buff_cpu.copy_sync(skyno_buff_gpu);

        measurementWriter.write(
                skyno_iter.data(),
                skyno_buff_cpu.data(),
                skyno_count
        );

        // Keep the extra final slot: it holds cumulative Welford statistics.
        skyno_buff_cpu.zeros();
        skyno_iter.zeros();
        skyno_count = 0;
    break;

    case MeasurementType::Energy:
        energy_buff_cpu.copy_sync(energy_buff_gpu);
    if(gpuTestHooks().traceDipEnergy) {
            for(std::size_t sample = 0; sample < energy_count; ++sample)
                std::printf("GPU_TEST_MEAS_CPU sample=%zu total=%.17e dip=%.17e\n", sample,
                            static_cast<double>(energy_buff_cpu[sample].total),
                            static_cast<double>(energy_buff_cpu[sample].Dip));
        }

        measurementWriter.write(
            energy_iter.data(),
            energy_buff_cpu.data(),
            energy_count
        );
        measurementWriter.writeEnergyStd(
            energy_iter.data(),
            energy_buff_cpu.data(),
            energy_count
        );

        energy_buff_gpu.zeros_async(workStream);
        energy_buff_cpu.zeros();
        energy_iter.zeros();
        energy_count = 0;
        //printf("HERE!, ene count = %i", energy_count);
    
    break;
        
    case MeasurementType::Autocorrelation:
        autocorr_buff_cpu.copy_sync(autocorr_buff_gpu);

        for (size_t i = 0; i < ac_count; ++i)
        {
            AutocorrelationData row{
                .values = autocorr_buff_cpu.data() + i * nspinwait,
                .size   = nspinwait
            };
            
            measurementWriter.write(&indxb_ac[i], &row, 1);

        }
        autocorr_buff_gpu.zeros_async(workStream);
        autocorr_buff_cpu.zeros();
        indxb_ac.zeros();
        ac_count = 0;
  break;

  default:
      throw std::invalid_argument("Not yet implemented.");

    }
}


bool GpuMeasurement::timeToMeasure(MeasurementType mtype, size_t mstep) const
{
    switch (mtype)
    {
        case MeasurementType::AverageMagnetization:
            return do_avrg && ((mstep % *FortranData::avrg_step) == 0);

        case MeasurementType::BinderCumulant:
            return do_cumu && ((mstep % *FortranData::cumu_step) == 0);

        case MeasurementType::SkyrmionNumber:
            return do_skyno != SkyrmionMethod::None && ((mstep % *FortranData::skyno_step) == 0);
        
        case MeasurementType::Autocorrelation: {
            return (do_autocorr=='Y') && (((mstep % ac_step) == 0)||(mstep== sw_curr));//TODO
        }

        case MeasurementType::Energy:
            return do_gpu_measurements && (do_ene>0) && ((mstep % *FortranData::ene_step) == 0);

        default:
            throw std::invalid_argument("Not yet implemented.");
    }
}

dim3 GpuMeasurement::skyrmionKernelNumBlocks(SkyrmionMethod method, uint N, uint M, uint nsimp, uint kernel_threads)
{
    switch (method)
    {
        case SkyrmionMethod::BruteForce: return (mm::ceil_div(N, kernel_threads), M);
        case SkyrmionMethod::Triangulation: return mm::ceil_div(nsimp, kernel_threads);
        default: return 0;
    }
}

template<typename T>
inline void GpuMeasurement::fill_index(Vector<real>& iter, T step, size_t& count)
{
    if (*FortranData::real_time_measure == 'Y') {
        iter(count) = static_cast<real>(step) * (*FortranData::delta_t);
    }
    else {
        iter(count) = static_cast<real>(step);
    }
}
