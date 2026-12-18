#include "gpuMeasurement.hpp"
#include "c_helper.h"
#include "stopwatchPool.hpp"
#include "gpuParallelizationHelper.hpp"
#include <iostream>
#include "gpu_wrappers.h"

#include "measurementQueue.hpp"
using ParallelizationHelper = GpuParallelizationHelper;
namespace mm = kernels::measurement;

GpuMeasurement::GpuMeasurement(const deviceLattice& gpuLattice,
                                const deviceEnergies& gpuEnergies,
                                 Tensor<real, 3>& f_emomM, 
                                 Tensor<real, 3>& f_emom,
                                 Tensor<real, 2>& f_mmom,
                                 Tensor<real, 3>& f_beff,
                                 const hostProj& cpuProj,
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
, NX(*FortranData::N1)
, NY(*FortranData::N2)
, NZ(*FortranData::N3)
, NT(*FortranData::NT)
, NA(*FortranData::NA)
, Natom_full(*FortranData::Natom_full)
, Nchmax(*FortranData::Nchmax)
, do_jtensor(p_do_jtensor)
, measurementWriter(do_jtensor)
, cpuMeas(gpuLattice.emomM, gpuLattice.emom, gpuLattice.mmom, gpuLattice.beff, f_emomM, f_emom, f_mmom, f_beff, mq)
, workStream( ParallelizationHelperInstance.getWorkStream() )
, stopwatch(GlobalStopwatchPool::get("Gpu measurement"))
, do_avrg(*FortranData::do_avrg == 'Y')
, do_avrg_proj(*FortranData::do_avrg_proj)
, do_avrg_projch(*FortranData::do_avrg_projch)
, do_cumu_proj(*FortranData::do_cumu_proj)
, do_cumu_projch('N')
, do_ralloy(*FortranData::do_ralloy)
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
, sumOverAtomsProj_kernel_threads(256, 1, 1)
, sumOverAtoms_NT_kernel_blocks(mm::ceil_div(N, sumOverAtomsProj_kernel_threads.x),NT,M)
, sumOverAtoms_NA_kernel_blocks(mm::ceil_div(N, sumOverAtomsProj_kernel_threads.x),NA,M)
, sumOverAtoms_NC_kernel_blocks(mm::ceil_div(N, sumOverAtomsProj_kernel_threads.x),Nchmax,M)
, sumOverAtoms_reduce_kernel_threads(256, 1, 1)
, sumOverAtoms_NT_reduce_kernel_blocks(NT, M, 1)
, sumOverAtoms_NA_reduce_kernel_blocks(NA, M, 1)
, sumOverAtoms_NC_reduce_kernel_blocks(Nchmax, M, 1)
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
, nsimp(2 * NX * NY * NZ * NA)
, skyno_kernel_threads(128, 1)
, skyno_kernel_blocks(skyrmionKernelNumBlocks(do_skyno, N, M, nsimp, skyno_kernel_threads.x))
, do_ene(*FortranData::do_ene)
, ene_step(*FortranData::ene_step)
, ene_buff(*FortranData::ene_buff)
, ene_types(6)
, mub(9.274009994e-24)
, mry(2.179872325e-21)
, fcinv(mub / mry)
, energySums_kernel_threads(256, 1, 1)
, energySums_kernel_blocks(mm::ceil_div(N, energySums_kernel_threads.x), M, 1)

{
    
    isAllocated = false;

    if (do_avrg_proj == 'Y' || do_avrg_proj == 'A' || do_avrg_projch == 'Y'
        || do_cumu_proj == 'Y' || do_cumu_proj == 'A')
    {
        std::cout << "Warning: projected averages/cumulants are not yet computed on GPU, "
                  << "no projected output will be written" << std::endl;
    }

    const bool need_avrg_site = do_avrg && do_avrg_proj == 'A';
    const bool need_avrg_type = do_avrg && do_avrg_proj == 'Y';
    const bool need_avrg_chem = do_avrg && do_avrg_projch == 'Y';
    const bool need_cumu_type = do_cumu_proj == 'Y';
    const bool need_type_map = need_avrg_type || need_cumu_type;
    const bool need_asite_map = do_ralloy && need_avrg_site;
 
    const index_t nblocks = static_cast<index_t>(mm::ceil_div(N, sumOverAtomsProj_kernel_threads.x));


    if (need_type_map)
    {
        atype_gpu.Allocate(N);
        atype_gpu.copy_sync(cpuProj.atype);
    }
    if (need_asite_map)
    {
        asite_ch_gpu.Allocate(Natom_full);
        asite_ch_gpu.copy_sync(cpuProj.asite_ch);
    }

    if (need_avrg_chem)
    {
        achem_ch_gpu.Allocate(N);
        achem_ch_gpu.copy_sync(cpuProj.achem_ch);

        Tensor<uint, 1> chemical_counts;
        chemical_counts.AllocateHost(Nchmax);
        chemical_counts.zeros();

        for (uint atom = 0; atom < N; ++atom)
        {
            const int group = cpuProj.achem_ch(atom) - 1;
            if (group < 0 || group >= static_cast<int>(Nchmax))
                throw std::invalid_argument("Invalid chemical projection index.");
            ++chemical_counts(group);
        }

        Tensor<real, 1> chemical_concentrations_host;
        chemical_concentrations_host.AllocateHost(Nchmax);

        for (uint group = 0; group < Nchmax; ++group)
            chemical_concentrations_host(group) = static_cast<real>(chemical_counts(group)) / N;

        achem_conc_gpu.Allocate(Nchmax);
        achem_conc_gpu.copy_sync(chemical_concentrations_host);

        chemical_counts.FreeHost();
        chemical_concentrations_host.FreeHost();
    }

    if (need_cumu_type)
    {
        Tensor<int, 1> atype_counts_host;
        atype_counts_host.AllocateHost(NT);
        atype_counts_host.zeros();

        for (uint atom = 0; atom < N; ++atom)
        {
            const int group = cpuProj.atype(atom) - 1;
            if (group < 0 || group >= static_cast<int>(NT))
                throw std::invalid_argument("Invalid atom type projection index.");
            ++atype_counts_host(group);
        }

        atype_counts_gpu.Allocate(NT);
        atype_counts_gpu.copy_sync(atype_counts_host);
        atype_counts_host.FreeHost();
    }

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
            mavg_proj_kernel_threads = {256,1,1};
            mavg_proj_kernel_blocks = {mm::ceil_div(M, mavg_proj_kernel_threads.x),NT,1};
            mavg_proj_buff_gpu.Allocate(NT, *FortranData::avrg_buff);
            mavg_proj_buff_gpu.zeros();
            mavg_proj_buff_cpu.AllocateHost(NT, *FortranData::avrg_buff);
            mavg_proj_buff_cpu.zeros();
            mavg_proj_partial_buff.Allocate(mavg_proj_kernel_blocks.x, NT);
            mavg_proj_partial_buff.zeros();
        }
        else if((do_avrg_proj=='A')){
            mavg_proj_kernel_threads = {256,1,1};

            mavg_proj_kernel_blocks = {mm::ceil_div(M, mavg_proj_kernel_threads.x),NA,1};
            mavg_proj_buff_gpu.Allocate(NA, *FortranData::avrg_buff);
            mavg_proj_buff_gpu.zeros();
            mavg_proj_buff_cpu.AllocateHost(NA, *FortranData::avrg_buff);
            mavg_proj_buff_cpu.zeros();
            mavg_proj_partial_buff.Allocate(mavg_proj_kernel_blocks.x, NA);
            mavg_proj_partial_buff.zeros();

        }
        if((do_avrg_projch=='Y')){
            mavg_projch_kernel_threads = {256,1,1};

            mavg_projch_kernel_blocks = {mm::ceil_div(M, mavg_projch_kernel_threads.x),Nchmax,1};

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
        else cumu_ene_partial_buff.Allocate(cumu_ene_kernel_blocks.x * cumu_ene_kernel_blocks.y);


        std::cout << "BinderCumulant observable added" << std::endl;
    }

           if(do_cumu_proj == 'Y'){
            cumu_proj_kernel_threads = {256,1,1};

            cumu_proj_kernel_blocks = {mm::ceil_div(M, cumu_proj_kernel_threads.x),NT,1};

            cumu_proj_buff_gpu.Allocate(NT);
            cumu_proj_buff_gpu.zeros();

            cumu_proj_buff_cpu.AllocateHost(NT);
            cumu_proj_buff_cpu.zeros();

            cumu_proj_partial_buff.Allocate(cumu_proj_kernel_blocks.x, NT);
            cumu_proj_partial_buff.zeros();
        }
        else if(do_cumu_proj == 'A'){
            cumu_proj_kernel_threads = {256,1,1};

            cumu_proj_kernel_blocks = {mm::ceil_div(M, cumu_proj_kernel_threads.x),NA,1};

            cumu_proj_buff_gpu.Allocate(NA);
            cumu_proj_buff_gpu.zeros();

            cumu_proj_buff_cpu.AllocateHost(NA);
            cumu_proj_buff_cpu.zeros();

            cumu_proj_partial_buff.Allocate(cumu_proj_kernel_blocks.x, NA);
            cumu_proj_partial_buff.zeros();

        }
        
        if(do_cumu_projch == 'Y'){

            cumu_projch_kernel_threads = {256,1,1};
            cumu_projch_kernel_blocks = {mm::ceil_div(M, cumu_projch_kernel_threads.x),Nchmax,1};

            cumu_projch_buff_gpu.Allocate(Nchmax);
            cumu_projch_buff_gpu.zeros();

            cumu_projch_buff_cpu.AllocateHost(Nchmax);
            cumu_projch_buff_cpu.zeros();

            cumu_projch_partial_buff.Allocate(cumu_projch_kernel_blocks.x, Nchmax);
            cumu_projch_partial_buff.zeros();
        }

    if (do_avrg || do_cumu)
    {
        emomMEnsembleSums.Allocate(3, M);
        emomMEnsembleSums.zeros();

        emomMEnsembleSums_partial.Allocate(nblocks, 3, M);
        emomMEnsembleSums_partial.zeros();
    }


    if (need_avrg_site)
    {
        emomMEnsembleNASums.Allocate(3, NA, M);
        emomMEnsembleNASums.zeros();

        emomMEnsembleNASums_partial.Allocate(nblocks, 3, NA, M);
        emomMEnsembleNASums_partial.zeros();
    }


    if (need_type_map)
    {
        emomMEnsembleNTSums.Allocate(3, NT, M);
        emomMEnsembleNTSums.zeros();

        emomMEnsembleNTSums_partial.Allocate(nblocks, 3, NT, M);
        emomMEnsembleNTSums_partial.zeros();
    }

    if (need_avrg_chem)
    {
        emomMEnsembleNCSums.Allocate(4, Nchmax, M);
        emomMEnsembleNCSums.zeros();

        emomMEnsembleNCSums_partial.Allocate(nblocks, 4, Nchmax, M);
        emomMEnsembleNCSums_partial.zeros();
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
            throw std::invalid_argument("Triangulation requires N1, N2, N3 and NA > 0.");

        simp.Allocate(3, nsimp);
        skyno_partial_buff.Allocate(skyno_kernel_blocks.x);

        const uint pairs = nsimp / 2;
        const uint threads = 256;
        const uint blocks = mm::ceil_div(pairs, threads);

        mm::delaunay_tri_tri<<<blocks, threads, 0, workStream>>>(NX, NY, NZ, NA, simp);
        ASSERT_GPU_KERNEL("delaunay_tri_tri");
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


        energySums_partial.Allocate(energySums_kernel_blocks.x, 6, M);
        energySums_partial.zeros();


       // printf("WARNING: DO NOT USE BIG_GRID WITH GPU CALCULATIONS OF ENERGY\n");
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
        fill_spinwait<<<sw_blocks, sw_threads>>>(spinwait_gpu, gpuLattice.emom, sw_tasks, 0);
        ASSERT_GPU_KERNEL("fill_spinwait");

        sw_curIdx = 0;
        printf("\n do_ac = %c, swtt size = %i\n ", do_autocorr, spinwaittable_cpu.extent(0));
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

    }

    if((do_cumu_proj == 'Y')||(do_cumu_proj == 'A')){
        cumu_proj_buff_gpu.Free();
        cumu_proj_buff_cpu.FreeHost();
        cumu_proj_partial_buff.Free();
    }

    if(do_cumu_projch == 'Y'){
        cumu_projch_buff_gpu.Free();
        cumu_projch_buff_cpu.FreeHost();
        cumu_projch_partial_buff.Free();
    }

    const bool need_avrg_site = do_avrg && do_avrg_proj == 'A';
    const bool need_avrg_type = do_avrg && do_avrg_proj == 'Y';
    const bool need_avrg_chem = do_avrg && do_avrg_projch == 'Y';
    const bool need_cumu_type = do_cumu_proj == 'Y';

    const bool need_type_map = need_avrg_type || need_cumu_type;
    const bool need_asite_map = do_ralloy && need_avrg_site ;


    if (do_avrg || do_cumu)
    {
        emomMEnsembleSums.Free();
        emomMEnsembleSums_partial.Free();
    }

    if (need_avrg_site)
    {
        emomMEnsembleNASums.Free();
        emomMEnsembleNASums_partial.Free();
    }

    if (need_type_map)
    {
        emomMEnsembleNTSums.Free();
        emomMEnsembleNTSums_partial.Free();
        atype_gpu.Free();

    }

    if (need_avrg_chem)
    {
        emomMEnsembleNCSums.Free();
        emomMEnsembleNCSums_partial.Free();
        achem_ch_gpu.Free();
        achem_conc_gpu.Free();
    }

    if (need_asite_map){
        asite_ch_gpu.Free();
    }
    if (need_cumu_type){
     atype_counts_gpu.Free();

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
        energySums_partial.Free();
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

    const bool avrg = timeToMeasure(MeasurementSchedule::AverageMagnetization, mstep);
    const bool cumu = timeToMeasure(MeasurementSchedule::BinderCumulant, mstep);
    const bool energy = timeToMeasure(MeasurementSchedule::Energy, mstep);
    const bool autocorr = timeToMeasure(MeasurementSchedule::Autocorrelation, mstep);
    const bool avrg_proj = timeToMeasure(MeasurementSchedule::ProjectedAverageMagnetization, mstep);
    const bool avrg_projch = timeToMeasure(MeasurementSchedule::ChemicalProjectedAverageMagnetization, mstep);
    const bool cumu_proj = timeToMeasure(MeasurementSchedule::ProjectedBinderCumulant, mstep);


    const bool type_proj_avg = avrg_proj && do_avrg_proj == 'Y';
    const bool site_proj_avg = avrg_proj && do_avrg_proj == 'A';

    const bool type_proj_needed = type_proj_avg || cumu_proj;

    selectTotalSumOwner(avrg || cumu,avrg_proj,avrg_projch,cumu_proj);

    if (type_proj_needed)
    {
        const bool write_total = totalSumOwner == TotalSumOwner::TypeAverage || totalSumOwner == TotalSumOwner::TypeCumulant;

        calculateTypeProjSums(write_total);
        stopwatch.add("type-projected magnetization sums");
    }

    if (site_proj_avg)
    {
        const bool write_total = totalSumOwner == TotalSumOwner::SiteAverage;

        calculateSiteProjSums(write_total);
        stopwatch.add("site-projected magnetization sums");
    }

    if (avrg_projch)
    {
        const bool write_total = totalSumOwner == TotalSumOwner::ChemicalAverage;

        calculateProjchSums(write_total);
        stopwatch.add("chemical-projected magnetization sums");
    }

    if (totalSumOwner == TotalSumOwner::Legacy)
    {
        calculateEmomMSum();
        stopwatch.add("sum reduction of emomM for shared use");
    }

    if (do_ene > 0 && (energy || cumu))
    {
        calculateEnergySumsOverAtoms();
        stopwatch.add("sum reduction of energy contributions");
    }


    if (avrg_proj)
    {
        measureProjAverageMagnetization(mstep);
        stopwatch.add("projected average magnetization");
    }

    if (avrg_projch)
    {
        measureProjchAverageMagnetization(mstep);
        stopwatch.add("chemical projected average magnetization");
    }

    if (cumu_proj)
    {
        measureProjBinderCumulant(mstep);
        stopwatch.add("projected binder cumulant");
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

    if (timeToMeasure(MeasurementSchedule::SkyrmionNumber, mstep))
    {
        measureSkyrmionNumber(mstep);
        stopwatch.add("skyrmion number");
    }
    if(autocorr){
        measureAutocorrelation(mstep);
        stopwatch.add("autocorelation");

    }//0 - exch, 1 - ani, 2 - dm, 3 - tensor, 4 - external, 5 - total

    

    ASSERT_GPU(GPU_DEVICE_SYNCHRONIZE());

}


void GpuMeasurement::flushMeasurements(std::size_t mstep)
{
    --mstep; // this is because the simulation loop begins at 1 because of Fortran indexing

    const bool flush_avrg_proj = do_avrg && (do_avrg_proj == 'Y' || do_avrg_proj == 'A');
    const bool flush_avrg_projch = do_avrg && (do_avrg_projch == 'Y');

    selectTotalSumOwner(do_avrg || do_cumu,flush_avrg_proj,flush_avrg_projch,false);

    if (do_avrg || do_cumu)
    {
        calculateEmomMSum();
        stopwatch.add("sum reduction of emomM for shared use");
    }

    if (do_ene > 0 && ((do_gpu_measurements && (do_ene == 1)) || do_cumu))
    {
        calculateEnergySumsOverAtoms();
        stopwatch.add("sum reduction of energy contributions");
    }

    if (flush_avrg_proj)
    {
        if (do_avrg_proj == 'Y')
        {
            // TODO: final type-projected average accumulation
        }
        else if (do_avrg_proj == 'A')
        {
            // TODO: final site-projected average accumulation
        }
    }

    if (flush_avrg_projch)
    {
        // TODO: final chemical-projected average accumulation
    }

    if (do_avrg)
    {
        measureAverageMagnetization(mstep);
        stopwatch.add("average magnetization");

        if (mavg_count > 0)
            saveToFile(MeasurementType::AverageMagnetization);
    }

    if (do_gpu_measurements && (do_ene>0))
    {
        measureEnergy(mstep);
        stopwatch.add("energy");

        if (energy_count > 0)
            saveToFile(MeasurementType::Energy);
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

    cpuMeas.flushMeasurements(mstep + 1); 

    ASSERT_GPU(GPU_DEVICE_SYNCHRONIZE());
}


void GpuMeasurement::measureAverageMagnetization(std::size_t mstep)
{
    const size_t smem = mm::nwarps(mavg_kernel_threads) * sizeof(real);

    mm::averageMagnetization_partial<<<mavg_kernel_blocks, mavg_kernel_threads, smem, workStream>>>(
            emomMEnsembleSums, N, M, mavg_partial_buff.data()
    );
    ASSERT_GPU_KERNEL("averageMagnetization_partial");


    mm::averageMagnetization_finalize<<<1, mavg_kernel_threads, smem, workStream>>>(
            mavg_partial_buff.data(), mavg_kernel_blocks.x, M, mavg_buff_gpu.data()[mavg_count]
    );
    ASSERT_GPU_KERNEL("averageMagnetization_finalize");

    fill_index(mavg_iter, mstep, mavg_count);
    mavg_count++;

    if (mavg_count >= *FortranData::avrg_buff)
    {
        saveToFile(MeasurementType::AverageMagnetization);
    }
}

void GpuMeasurement::measureProjAverageMagnetization(size_t mstep)
{
    const size_t smem = mm::nwarps(mavg_proj_kernel_threads) * sizeof(real);
    const real normalization = static_cast<real>(NX) * NY * NZ;

    if (do_avrg_proj == 'Y')
    {
        mm::projectedAverageMagnetizationPartial<<<mavg_proj_kernel_blocks, mavg_proj_kernel_threads, smem, workStream>>>(emomMEnsembleNTSums,
                                        NT, M, normalization, mavg_proj_partial_buff);
        ASSERT_GPU_KERNEL("projectedAverageMagnetizationPartial_type");

        mm::projectedAverageMagnetizationFinalize<<<dim3(NT, 1, 1), mavg_proj_kernel_threads, smem, workStream>>>(mavg_proj_partial_buff,
                                        mavg_proj_kernel_blocks.x, NT, M, mavg_proj_buff_gpu, mavg_count);
        ASSERT_GPU_KERNEL("projectedAverageMagnetizationFinalize_type");
    }
    else if (do_avrg_proj == 'A')
    {
        mm::projectedAverageMagnetizationPartial<<<mavg_proj_kernel_blocks, mavg_proj_kernel_threads, smem, workStream>>>(emomMEnsembleNASums,
                                        NA, M, normalization, mavg_proj_partial_buff);
        ASSERT_GPU_KERNEL("projectedAverageMagnetizationPartial_site");

        mm::projectedAverageMagnetizationFinalize<<<dim3(NA, 1, 1), mavg_proj_kernel_threads, smem, workStream>>>(mavg_proj_partial_buff,
                                        mavg_proj_kernel_blocks.x, NA, M, mavg_proj_buff_gpu, mavg_count);
        ASSERT_GPU_KERNEL("projectedAverageMagnetizationFinalize_site");
    }
}

void GpuMeasurement::measureProjchAverageMagnetization(size_t mstep)
{
    const size_t smem = mm::nwarps(mavg_projch_kernel_threads) * sizeof(real);
    const real cellNormalization = static_cast<real>(NX) * NY * NZ;

    mm::projectedChemicalAverageMagnetizationPartial<<<mavg_projch_kernel_blocks, mavg_projch_kernel_threads, smem, workStream>>>(emomMEnsembleNCSums,
                                        achem_conc_gpu, Nchmax, M, cellNormalization, mavg_projch_partial_buff);
    ASSERT_GPU_KERNEL("projectedChemicalAverageMagnetizationPartial");

    mm::projectedChemicalAverageMagnetizationFinalize<<<dim3(Nchmax, 1, 1), mavg_projch_kernel_threads, smem, workStream>>>(mavg_projch_partial_buff,
                                        mavg_projch_kernel_blocks.x, Nchmax, M, mavg_projch_buff_gpu, mavg_count);
    ASSERT_GPU_KERNEL("projectedChemicalAverageMagnetizationFinalize");
}

void GpuMeasurement::measureProjBinderCumulant(size_t mstep)
{
    const size_t smem = mm::nwarps(cumu_proj_kernel_threads) * sizeof(real);

    mm::projectedBinderCumulantPartial<<<cumu_proj_kernel_blocks, cumu_proj_kernel_threads, smem, workStream>>>(emomMEnsembleNTSums,
                                        atype_counts_gpu, NT, M, cumu_proj_partial_buff);
    ASSERT_GPU_KERNEL("projectedBinderCumulantPartial");

    mm::projectedBinderCumulantFinalize<<<dim3(NT, 1, 1), cumu_proj_kernel_threads, smem, workStream>>>(cumu_proj_partial_buff,
                                        cumu_proj_kernel_blocks.x, atype_counts_gpu, NT, M, *FortranData::temperature,
                                        *FortranData::mub, *FortranData::k_bolt, cumu_proj_buff_gpu);
    ASSERT_GPU_KERNEL("projectedBinderCumulantFinalize");

    if ((cumu_proj_count++ % *FortranData::cumu_buff) == 0)
    {
        saveToFile(MeasurementType::ProjectedBinderCumulant);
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
        ASSERT_GPU_KERNEL("binderCumulantNoEnergy_partial");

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
        ASSERT_GPU_KERNEL("binderCumulantNoEnergy_finalize");
    }
    else
    {
        //throw std::invalid_argument("Not yet implemented.");

        mm::binderCumulantEnergy_partial<<<cumu_ene_kernel_blocks, cumu_ene_kernel_threads>>>(
                emomMEnsembleSums, gpuEnergies.energyM, N, M, cumu_ene_partial_buff.data()
        );
        ASSERT_GPU_KERNEL("binderCumulantEnergy_partial");

        mm::binderCumulantEnergy_finalize<<<1, cumu_ene_maxBlocks>>>(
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
                                                                    ASSERT_GPU_KERNEL("binderCumulantEnergy_finalize");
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
        ASSERT_GPU_KERNEL("grad_moments");


        size_t smem = mm::nwarps(skyno_kernel_threads) * sizeof(real);
        mm::pontryagin_no_partial<<<skyno_kernel_blocks, skyno_kernel_threads, smem, workStream>>>(
                gpuLattice.emomM, grad_mom, skyno_partial_buff.data()
        );
        ASSERT_GPU_KERNEL("pontryagin_no_partial");

        smem = skyno_kernel_threads.x * sizeof(real);
        mm::pontryagin_no_finalize<<<1, skyno_kernel_threads, smem, workStream>>>(
                skyno_partial_buff.data(), skyno_kernel_blocks.x, M, skyno_buff_gpu.data()[stats_index], skyno_buff_gpu.data()[skyno_count]
        );
        ASSERT_GPU_KERNEL("pontryagin_no_finalize");
    }

    else if (do_skyno == SkyrmionMethod::Triangulation)
    {
        size_t smem = mm::nwarps(skyno_kernel_threads) * sizeof(real);
        mm::pontryagin_tri_partial<<<skyno_kernel_blocks, skyno_kernel_threads, smem, workStream>>>(
                gpuLattice.emom, simp, skyno_partial_buff.data()
        );
        ASSERT_GPU_KERNEL("pontryagin_tri_partial");

        smem = skyno_kernel_threads.x * sizeof(real);
        mm::pontryagin_tri_finalize<<<1, skyno_kernel_threads, smem, workStream>>>(
                skyno_partial_buff.data(), skyno_kernel_blocks.x, NA, M, skyno_buff_gpu.data()[stats_index], skyno_buff_gpu.data()[skyno_count]
        );
        ASSERT_GPU_KERNEL("pontryagin_tri_finalize");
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
    ASSERT_GPU_KERNEL("averageEnergy_partial");

    mm::averageEnergy_final<<<1, ene_maxBlocks, 0, workStream>>>(
            energy_partial_buff.data(), ene_kernel_blocks.x, M, fcinv, energy_buff_gpu.data()[energy_count]);
            ASSERT_GPU_KERNEL("averageEnergy_final");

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
        // All waiting times are evaluated, unsampled ones give zero (as in the CPU buffer_autocorr)
        ac_blocks = {ac_blocksX, nspinwait, 1};
        real norm = 1/(static_cast<real>(gpuLattice.emom.extent(1)*gpuLattice.emom.extent(2)));
        //printf("cur swIdx = %i,  max sw = %i\n\n", sw_curIdx, nspinwait);
        //if (mstep == sw_curr) printf("HERE!\n");


        calc_autocorr_block<<<ac_blocks, ac_threads>>>(ac_block_gpu, spinwait_gpu, gpuLattice.emom);
        ASSERT_GPU_KERNEL("calc_autocorr_block");
        calc_autocorr_final<<<(sw_curIdx + 1), ac_maxBlocks>>>(ac_block_gpu, autocorr_buff_gpu, norm, ac_count, ac_blocksX);
        ASSERT_GPU_KERNEL("calc_autocorr_final");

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

    // Slot j holds the moments at the end of step spinwaitt(j), as in the CPU autocorr_sample
    while ((sw_curIdx < nspinwait) && (mstep == spinwaittable_cpu(sw_curIdx))){
        fill_spinwait<<<sw_blocks, sw_threads>>>(spinwait_gpu, gpuLattice.emom, sw_tasks, sw_curIdx);
        ASSERT_GPU_KERNEL("fill_spinwait");
        sw_curr = mstep;
        sw_curIdx++;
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
    ASSERT_GPU_KERNEL("sumOverAtoms_partial");

    smem = sumOverAtoms_kernel_blocks.x * sizeof(real);
    const dim3 threads = 256;
    const dim3 grid = 3 * M;
    mm::sumOverAtoms_finalize<<<grid, threads, smem, workStream>>>(
            emomMEnsembleSums_partial,
            sumOverAtoms_kernel_blocks.x,
            emomMEnsembleSums
    );
    ASSERT_GPU_KERNEL("sumOverAtoms_finalize");
}

void GpuMeasurement::calculateEnergySumsOverAtoms()
{
    size_t smem = mm::nwarps(energySums_kernel_threads) * sizeof(real);
    mm::sumEnergyOverAtoms_partial<<<energySums_kernel_blocks, energySums_kernel_threads, smem, workStream>>>(gpuEnergies.jij, gpuEnergies.dmi, gpuEnergies.ani,
                                                                                                                gpuEnergies.external, gpuEnergies.tensor, energySums_partial);
    ASSERT_GPU_KERNEL("sumEnergyOverAtoms_partial");

    const dim3 threads = 256;
    const dim3 grid = 6 * M;
    smem = mm::nwarps(threads) * sizeof(real);

    mm::sumEnergyOverAtoms_finalize<<<grid, threads, smem, workStream>>>(energySums_partial,energySums_kernel_blocks.x, N, gpuEnergies.energyM);
    ASSERT_GPU_KERNEL("sumEnergyOverAtoms_finalize");
}

void GpuMeasurement::calculateTypeProjSums(bool write_total)
{
    const size_t smem = mm::nwarps(sumOverAtomsProj_kernel_threads) * sizeof(real);

    mm::projectedSumsPartial<<<sumOverAtoms_NT_kernel_blocks, sumOverAtomsProj_kernel_threads,smem, workStream>>>(gpuLattice.emomM,
                                        atype_gpu,NT,3,mm::ProjectionMapMode::Mapped1Based, emomMEnsembleNTSums_partial);
                                        
    ASSERT_GPU_KERNEL("projectedSumsPartial_type");

    mm::projectedSumsFinalize<<<dim3(NT, M, 1),sumOverAtoms_reduce_kernel_threads,smem, workStream>>>(emomMEnsembleNTSums_partial,
                                                sumOverAtoms_NT_kernel_blocks.x, NT, M,3,emomMEnsembleNTSums);
    ASSERT_GPU_KERNEL("projectedSumsFinalize_type");

    if (write_total)
    {
        const dim3 grid(3, M, 1);
        const size_t total_smem =mm::nwarps(sumOverAtoms_reduce_kernel_threads) * sizeof(real);

        mm::sumProjectedGroupsToTotal<<<grid, sumOverAtoms_reduce_kernel_threads, total_smem, workStream>>>(emomMEnsembleNTSums, NT, emomMEnsembleSums);
        ASSERT_GPU_KERNEL("sumProjectedGroupsToTotal_type");
    }
}

void GpuMeasurement::calculateSiteProjSums(bool write_total)
{
    const size_t smem = mm::nwarps(sumOverAtomsProj_kernel_threads) * sizeof(real);

    const auto map_mode = do_ralloy ? mm::ProjectionMapMode::Mapped1Based: mm::ProjectionMapMode::SiteModulo;

    mm::projectedSumsPartial<<<sumOverAtoms_NA_kernel_blocks, sumOverAtomsProj_kernel_threads, smem, workStream>>>(gpuLattice.emomM,
                            asite_ch_gpu, NA, 3, map_mode, emomMEnsembleNASums_partial);
    ASSERT_GPU_KERNEL("projectedSumsPartial_site");

    mm::projectedSumsFinalize<<<sumOverAtoms_NA_reduce_kernel_blocks,sumOverAtoms_reduce_kernel_threads,smem,workStream >>>(emomMEnsembleNASums_partial,
                            sumOverAtoms_NA_kernel_blocks.x, NA, M, 3, emomMEnsembleNASums);
    ASSERT_GPU_KERNEL("projectedSumsFinalize_site");

    if (write_total)
    {
        const dim3 grid(3, M, 1);
        const size_t total_smem = mm::nwarps(sumOverAtoms_reduce_kernel_threads) * sizeof(real);

        mm::sumProjectedGroupsToTotal<<<grid, sumOverAtoms_reduce_kernel_threads, total_smem, workStream>>>(emomMEnsembleNASums,
                            NA, emomMEnsembleSums);
        ASSERT_GPU_KERNEL("sumProjectedGroupsToTotal_site");
    }
}

void GpuMeasurement::calculateProjchSums(bool write_total)
{
    const size_t smem = mm::nwarps(sumOverAtomsProj_kernel_threads) * sizeof(real);

    mm::projectedSumsPartial<<<sumOverAtoms_NC_kernel_blocks, sumOverAtomsProj_kernel_threads, smem, workStream>>>(gpuLattice.emomM,
                                        achem_ch_gpu, Nchmax, 4, mm::ProjectionMapMode::Mapped1Based, emomMEnsembleNCSums_partial);
    ASSERT_GPU_KERNEL("projectedSumsPartial_chemical");

    mm::projectedSumsFinalize<<<sumOverAtoms_NC_reduce_kernel_blocks, sumOverAtoms_reduce_kernel_threads, smem, workStream>>>(emomMEnsembleNCSums_partial,
                                        sumOverAtoms_NC_kernel_blocks.x, Nchmax, M, 4, emomMEnsembleNCSums);
    ASSERT_GPU_KERNEL("projectedSumsFinalize_chemical");

    if (write_total)
    {
        const dim3 grid(3, M, 1);
        const size_t total_smem = mm::nwarps(sumOverAtoms_reduce_kernel_threads) * sizeof(real);
        mm::sumProjectedGroupsToTotal<<<grid, sumOverAtoms_reduce_kernel_threads, total_smem, workStream>>>(emomMEnsembleNCSums, Nchmax, emomMEnsembleSums);
        ASSERT_GPU_KERNEL("sumProjectedGroupsToTotal_chemical");
    }
}

void GpuMeasurement::saveToFile(MeasurementType mtype)
{
    switch (mtype)
    {
    case MeasurementType::AverageMagnetization:
        mavg_buff_cpu.copy_sync(mavg_buff_gpu);

        measurementWriter.write(
                mavg_iter.data(),
                mavg_buff_cpu.data(),
                mavg_count
        );

        if (do_avrg_proj == 'Y' || do_avrg_proj == 'A')
        {
            mavg_proj_buff_cpu.copy_sync(mavg_proj_buff_gpu);

            const uint nGroups = (do_avrg_proj == 'Y') ? NT : NA;

            measurementWriter.writeProjected<real, AverageMagnetizationData, ProjectedAverageMagnetizationRow>(
                    mavg_iter.data(), mavg_proj_buff_cpu.data(), nGroups, mavg_count
            );
        }

        if (do_avrg_projch == 'Y')
        {
            mavg_projch_buff_cpu.copy_sync(mavg_projch_buff_gpu);

            measurementWriter.writeProjected<real, AverageMagnetizationProjChData, ChemicalProjectedAverageMagnetizationRow>(
                    mavg_iter.data(), mavg_projch_buff_cpu.data(), Nchmax, mavg_count
            );
        }

        mavg_buff_gpu.zeros();
        mavg_buff_cpu.zeros();
        if (do_avrg_proj == 'Y' || do_avrg_proj == 'A')
        {
            mavg_proj_buff_gpu.zeros();
            mavg_proj_buff_cpu.zeros();
        }

        if (do_avrg_projch == 'Y')
        {
            mavg_projch_buff_gpu.zeros();
            mavg_projch_buff_cpu.zeros();
        }
        mavg_count = 0;
        mavg_iter.zeros();
    break;

    case MeasurementType::BinderCumulant:
        cumu_buff_cpu.copy_sync(cumu_buff_gpu);

        measurementWriter.write(
                &cumu_count,
                cumu_buff_cpu.data(),
                1,
                true
        );
    break;

        case MeasurementType::ProjectedBinderCumulant:
        cumu_proj_buff_cpu.copy_sync(cumu_proj_buff_gpu);

        measurementWriter.writeProjected<size_t, BinderCumulantData, ProjectedBinderCumulantRow>(
                &cumu_proj_count, cumu_proj_buff_cpu.data(), NT, 1, true
        );
    break;

    case MeasurementType::SkyrmionNumber:
        skyno_buff_cpu.copy_sync(skyno_buff_gpu);

        measurementWriter.write(
                skyno_iter.data(),
                skyno_buff_cpu.data(),
                skyno_count
        );

        //skyno_buff_gpu.zeros();
        skyno_buff_cpu.zeros();
        skyno_iter.zeros();
        skyno_count = 0;
    break;

    case MeasurementType::Energy:
        energy_buff_cpu.copy_sync(energy_buff_gpu);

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

        energy_buff_gpu.zeros();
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
        autocorr_buff_gpu.zeros();
        autocorr_buff_cpu.zeros();
        indxb_ac.zeros();
        ac_count = 0;
  break;

  default:
      throw std::invalid_argument("Not yet implemented.");

    }
}


bool GpuMeasurement::timeToMeasure(MeasurementSchedule mtype, size_t mstep) const
{
    switch (mtype)
    {
        case MeasurementSchedule::AverageMagnetization:
            return do_avrg && ((mstep % *FortranData::avrg_step) == 0);

        case MeasurementSchedule::ProjectedAverageMagnetization:
            return do_avrg &&(do_avrg_proj == 'Y' || do_avrg_proj == 'A') &&(mstep % *FortranData::avrg_step == 0);

        case MeasurementSchedule::ChemicalProjectedAverageMagnetization:
            return do_avrg && do_avrg_projch == 'Y' &&(mstep % *FortranData::avrg_step == 0);

        case MeasurementSchedule::BinderCumulant:
            return do_cumu && ((mstep % *FortranData::cumu_step) == 0);

        case MeasurementSchedule::ProjectedBinderCumulant:
            return do_cumu_proj == 'Y' && (mstep % *FortranData::cumu_step == 0);

        case MeasurementSchedule::SkyrmionNumber:
            return do_skyno != SkyrmionMethod::None && ((mstep % *FortranData::skyno_step) == 0);
        
        case MeasurementSchedule::Autocorrelation: {
            return (do_autocorr) && (((mstep % ac_step) == 0)||(mstep== sw_curr));//TODO
        }

        case MeasurementSchedule::Energy:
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


void GpuMeasurement::selectTotalSumOwner(bool need_total,bool avrg_proj,bool avrg_projch,bool cumu_proj)
{
    totalSumOwner = TotalSumOwner::None;

    if (!need_total)
        return;

    if (avrg_proj)
    {
        totalSumOwner = (do_avrg_proj == 'Y') ? TotalSumOwner::TypeAverage: TotalSumOwner::SiteAverage;
    }

    else if (avrg_projch)
    {
        totalSumOwner = TotalSumOwner::ChemicalAverage;
    }

    else if (cumu_proj)
    {
        totalSumOwner = TotalSumOwner::TypeCumulant;
    }

    else
    {
        totalSumOwner = TotalSumOwner::Legacy;
    }
}