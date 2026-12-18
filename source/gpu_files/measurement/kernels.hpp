#pragma once

#include "tensor.hpp"
#include "real_type.h"
#include "measurementData.h"
#include "gpuStructures.hpp"
#include "gpu_wrappers.h"

#ifndef M_PI
#define M_PI (3.14159265358979323846)
#endif


//#include "device_launch_parameters.h"


namespace kernels::measurement
{

    // ---------------- helper partial structs (for two-phase kernels) ----------------
    struct AvgMPart   { real mx, my, mz, m, m2; };
    struct BinderPart { real s1, s2, s4;};
    struct SumPart    { real s; };
    constexpr int N_ENERGY_TYPES = 6;
    constexpr int N_BINDER_TYPES = 3;

    struct AvgMProjChPart
    {
        real mx, my, mz;
        real m, m2;
        real sum_magnitude;
    };

    enum EnergyType : int
    {
        EXCH   = 0,
        DM     = 1,
        ANI    = 2,
        EXT    = 3,
        TENSOR = 4,
        TOTAL  = 5,
    };

    struct EnePart
    {
        real sum[N_ENERGY_TYPES];
        real sum2[N_ENERGY_TYPES];
    };

    enum BinderEnergyType : int
    {
        MAGCUM    = 0,
        EXCHCUM   = 1,
        TOTALCUM  = 2
    };

    struct BinderEnePart
    {
        real sum[N_BINDER_TYPES];
        real sum2[N_BINDER_TYPES];
        real sum4[N_BINDER_TYPES];
    };

    enum class ProjectionMapMode : int
    {
        Mapped1Based,
        SiteModulo
    };



    // ----------------------------- kernels: declarations ----------------------------
    

    // Sum over atoms: out_tensor has shape (3, M).
    __global__ void sumOverAtoms_partial(const GpuTensor<real, 3> in_tensor,
                                         GpuTensor<real, 3> block_parts);
    __global__ void sumOverAtoms_finalize(const GpuTensor<real, 3> block_parts,
                                          uint nblocks,
                                          GpuTensor<real, 2> emomMEnsembleSums);

    //Sum over atoms - energy
    __global__ void sumEnergyOverAtoms_partial(const GpuTensor<real, 2> ene_jij, const GpuTensor<real, 2> ene_ani, const GpuTensor<real, 2> ene_dmi, 
                                            const GpuTensor<real, 2> ene_ten, const GpuTensor<real, 2> ene_ext, GpuTensor<real, 3> block_parts);
                                            
    __global__ void sumEnergyOverAtoms_finalize(const GpuTensor<real, 3> block_parts, uint nblocks, uint N, GpuTensor<real, 2> energyM);

    // Average magnetization over ensembles (two-phase)
    __global__ void averageMagnetization_partial(const GpuTensor<real, 2> emomMSum,
                                                 uint atoms,
                                                 uint ensembles,
                                                 AvgMPart* __restrict__ block_parts);

    __global__ void averageMagnetization_finalize(const AvgMPart* __restrict__ block_parts,
                                                  uint nblocks,
                                                  uint ensembles,
                                                  AverageMagnetizationData& out);

    // Binder cumulant (no energy) over ensembles (two-phase)
    __global__ void binderCumulantNoEnergy_partial(const GpuTensor<real, 2> emomMSum,
                                                   uint atoms,
                                                   uint ensembles,
                                                   BinderPart* __restrict__ block_parts);

    __global__ void binderCumulantNoEnergy_finalize(const BinderPart* __restrict__ block_parts,
                                                    uint nblocks,
                                                    uint atoms,
                                                    uint ensembles,
                                                    real temp,
                                                    real mub,
                                                    real k_bolt,
                                                    BinderCumulantData& d);

    // Binder cumulant (with energy) over ensembles (two-phase)
    __global__ void binderCumulantEnergy_partial(const GpuTensor<real, 2> emomMSum,
                                                   const GpuTensor<real, 2> energyM,
                                                   uint atoms,
                                                   uint ensembles,
                                                   BinderEnePart* __restrict__ block_parts);

    __global__ void binderCumulantEnergy_finalize(
                                                         const BinderEnePart* __restrict__ block_parts,
                                                         uint nblocks,
                                                         uint atoms,
                                                         uint ensembles,
                                                         real temp,
                                                         real mub,
                                                         real k_bolt,
                                                         real mry,
                                                         //real temprescale,
                                                         //real temprescalegrad,
                                                         BinderCumulantData& d);

    // Gradient of magnetization field
    __global__ void grad_moments(const GpuTensor<real, 3> emomM,
                                 const GpuTensor<real, 3> dxyz_vec,
                                 const GpuTensor<int, 2> dxyz_atom,
                                 const GpuTensor<int, 1> dxyz_list,
                                 GpuTensor<real, 4> grad_mom);

    // Pontryagin (brute force) over (atom, ensemble): two-phase reduce
    __global__ void pontryagin_no_partial(const GpuTensor<real, 3> emomM,
                                          const GpuTensor<real, 4> grad_mom,
                                          SumPart* __restrict__ block_parts);

    __global__ void pontryagin_no_finalize(const SumPart* __restrict__ block_parts,
                                           uint nblocks_total,
                                           uint ensembles,
                                           SkyrmionNumberData& stats,
                                           SkyrmionNumberData& d);

    // Delaunay triangulation (0-based vertex ids), simp has extents (3, nsimp)
    __global__ void delaunay_tri_tri(uint nx, uint ny, uint nz, uint nt,
                                     GpuTensor<uint, 2> simp);

    // Triangulation Pontryagin (sum over triangles × ensembles)
    // emom: (3, Natom, Mensemble)
    // simp: (3, nsimp) with 0-based vertex ids from delaunay_tri_tri
    __global__ void pontryagin_tri_partial(const GpuTensor<real, 3> emom,
                                           const GpuTensor<uint, 2> simp,
                                           SumPart* __restrict__ block_parts);

    __global__ void pontryagin_tri_finalize(const SumPart* __restrict__ block_parts,
                                            uint nblocks_total,
                                            uint Natom,
                                            uint ensembles,
                                            SkyrmionNumberData& stats,
                                            SkyrmionNumberData& d);

    __global__ void averageEnergy_partial(const GpuTensor<real, 2> energyM,
                                uint M,
                                EnePart* __restrict__ block_parts);

    __global__ void averageEnergy_final(const EnePart* __restrict__ block_parts,
                                        uint nblocks,
                                        uint M,
                                        real fcinv,
                                        EnergyData& ene);

    // Projected stuff.
__global__ void projectedSumsPartial(const GpuTensor<real, 3> emomM, const GpuVector<int> projectionMap, uint nGroups,
                                    uint nComponents, ProjectionMapMode mapMode,GpuTensor<real, 4> blockParts);

__global__ void projectedSumsFinalize(const GpuTensor<real, 4> blockParts, uint nBlocks,uint nGroups, uint ensembles,
                                    uint nComponents, GpuTensor<real, 3> projectedSums);

__global__ void sumProjectedGroupsToTotal(const GpuTensor<real, 3> projectedSums, uint nGroups, GpuTensor<real, 2> totalSums);

__global__ void projectedAverageMagnetizationPartial(const GpuTensor<real, 3> projectedSums, uint nGroups, uint ensembles,
                                    real normalization, GpuTensor<AvgMPart, 2> blockParts);

__global__ void projectedAverageMagnetizationFinalize(const GpuTensor<AvgMPart, 2> blockParts, uint nBlocks, uint nGroups,
                                    uint ensembles, GpuTensor<AverageMagnetizationData, 2> output, uint bufferIndex); 

__global__ void projectedChemicalAverageMagnetizationPartial(const GpuTensor<real, 3> projectedSums, const GpuVector<real> concentrations,
                                    uint nGroups, uint ensembles, real cellNormalization, GpuTensor<AvgMProjChPart, 2> blockParts);

__global__ void projectedChemicalAverageMagnetizationFinalize(const GpuTensor<AvgMProjChPart, 2> blockParts, uint nBlocks, uint nGroups,
                                    uint ensembles, GpuTensor<AverageMagnetizationProjChData, 2> output, uint bufferIndex);

__global__ void projectedBinderCumulantPartial(const GpuTensor<real, 3> projectedSums, const GpuVector<int> groupCounts,
                                    uint nGroups, uint ensembles, GpuTensor<BinderPart, 2> blockParts);

__global__ void projectedBinderCumulantFinalize(const GpuTensor<BinderPart, 2> blockParts, uint nBlocks, const GpuVector<int> groupCounts,
                                    uint nGroups, uint ensembles, real temp, real mub, real k_bolt, GpuVector<BinderCumulantData> cumulativeData);


// ----------------------------- small helpers (host) -----------------------------
    template<class T>
    inline uint ceil_div(T a, T b) { return (a + b - T(1)) / b; }


    inline uint nwarps(const dim3& threads)
    {
        return ceil_div((uint)threads.x * (uint)threads.y * (uint)threads.z, (uint)WARPSIZE);
    }




} // namespace kernels::measurement
