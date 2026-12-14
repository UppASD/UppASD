#pragma once

#include "c_headers.hpp"
#include "tensor.hpp"
#include "real_type.h"
#include <numeric>
#include "gpu_wrappers.h"

namespace cg = cooperative_groups;
#ifndef M_PI
#define M_PI (3.14159265358979323846)
#endif

// Optimized register-based warp reduction for raw real/imaginary components
// Modifies sum_re and sum_im in-place, avoiding complex object overhead
__inline__ __device__
void warpReduceSum(real &sum_re, real &sum_im)
{
    #pragma unroll
    for (int offset = GPU_WAVEFRONT_SIZE / 2; offset > 0; offset >>= 1)
    {
        sum_re += SHFL_DOWN(sum_re, offset);
        sum_im += SHFL_DOWN(sum_im, offset);
    }
}

// Complex multiply-accumulate: accumulate (a + bi) * (c + di) into (sum_re + sum_im*i)
// Result: sum_re' = a*c - b*d + sum_re, sum_im' = a*d + b*c + sum_im
__inline__ __device__
void complexMulAdd(real &sum_re, real &sum_im, real a_re, real a_im, real b_re, real b_im) {
    sum_re += a_re * b_re - a_im * b_im;
    sum_im += a_re * b_im + a_im * b_re;
}

// Complex scalar multiply-accumulate (for when imaginary part is zero)
// Accumulate (a + 0*i) * (c + d*i) = a*c + a*d*i
__inline__ __device__
void complexScalarMulAdd(real &sum_re, real &sum_im, real a, real c, real d) {
    sum_re += a * c;
    sum_im += a * d;
}

__device__ real sc_window_fac(int sc_window_fun, unsigned int step, unsigned int nstep);

template <size_t dim>
__global__ void setZero(GpuTensor<gpu_complex, dim> sc, unsigned int size) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < size) {
        sc[idx] = MAKE_GPU_COMPLEX(0, 0);
    }
}

__global__ void GPUSqSum(const GpuTensor<real, 3> spin, const GpuTensor<real, 2> coord, const GpuTensor<real, 2> q, const GpuTensor<real, 1> r_mid, GpuTensor<gpu_complex, 2> scblock, int tasks, unsigned int N, unsigned int qOffset, unsigned int mOffset);

__global__ void GPUSqFinalSum_stat(GpuTensor<gpu_complex, 2> scblock, GpuTensor<gpu_complex, 2> scsum, int numBlocks);

__global__ void GPUSqFinalSum_dyn(GpuTensor<gpu_complex, 2> scblock, GpuTensor<gpu_complex, 3> scsum, int numBlocks, unsigned int t_cur, unsigned int cOff);

__global__ void GPUSqFinalSum_both(GpuTensor<gpu_complex, 2> scblock, GpuTensor<gpu_complex, 2> scsum_q, GpuTensor<gpu_complex, 3> scsum_qt, int numBlocks, unsigned int t_cur, unsigned int both_flag, unsigned int cOff);

__global__ void GPUSwSum(const GpuTensor<gpu_complex, 3> sq, const GpuTensor<real, 1> dt, const GpuTensor<real, 1> w, GpuTensor<gpu_complex, 3> scblock, int tasks, unsigned int tSize, unsigned int nq, int sc_max_nstep, int sc_window_fun);

__global__ void GPUSwFinalSum(GpuTensor<gpu_complex, 3> scblock, GpuTensor<gpu_complex, 3> scsum, int numBlocks, int nq);

// M4: fold one chunk of `count` S(q,t) slices (device qt, local slots 0..count-1,
// global time base..base+count-1) into the frequency accumulator qw(3,nq,nw).
// One thread per (component, q, w); the windowed DFT is additive over time so
// successive chunks accumulate into qw. dt is constant (delta_t*sc_step) here.
__global__ void GPUSwChunkAccum(const GpuTensor<gpu_complex, 3> qt, GpuTensor<gpu_complex, 3> qw,
                                const GpuTensor<real, 1> w, unsigned int count, unsigned int base,
                                real dt_sample, int sc_max_nstep, int sc_window_fun,
                                unsigned int nq, unsigned int nwc, const int* __restrict__ widx);

// Total equal-time structure factor: stot(a+3b, q) += Re m_a(q) conjg(m_b(q))
__global__ void GPUStaticTotalAccum(const GpuTensor<gpu_complex, 2> m, GpuTensor<real, 2> stot, unsigned int nq);

// One step of the S(q,t) sampling filter: acc = weight*spin (overwrite) or acc += weight*spin
__global__ void GPUFilterAccum(const real* __restrict__ spin, real* __restrict__ acc,
                               std::size_t n, real weight, int overwrite);

// Flat-layout variant of GPUSwChunkAccum (used for the projected S(q,t) chunks)
__global__ void GPUSwChunkAccumFlat(const gpu_complex* __restrict__ qt, gpu_complex* __restrict__ qw,
                                    const real* __restrict__ w, std::size_t nelem, unsigned int nwc,
                                    const int* __restrict__ widx, unsigned int count, unsigned int base,
                                    real dt_sample, int sc_max_nstep, int sc_window_fun);

__global__ void GPUSqProjSum(const GpuTensor<real, 3> spin, const GpuTensor<real, 2> coord, const GpuTensor<real, 2> q, const GpuTensor<real, 1> r_mid, GpuVector<int>aproj, GpuTensor<gpu_complex, 3> scblock, int tasks, unsigned int N, unsigned int qOffset, unsigned int mOffset);

__global__ void GPUSqProjFinalSum_stat(GpuTensor<gpu_complex, 3> scblock, GpuTensor<gpu_complex, 3> scsum, int numBlocks, unsigned int qOffset);

__global__ void GPUSqProjFinalSum_dyn(GpuTensor<gpu_complex, 3> scblock, GpuTensor<gpu_complex, 4> scsum, int numBlocks, unsigned int t_cur, unsigned int qOffset, unsigned int cOff);

__global__ void GPUSqProjFinalSum_both(GpuTensor<gpu_complex, 3> scblock, GpuTensor<gpu_complex, 3> scsum_q, GpuTensor<gpu_complex, 4> scsum_qt, int numBlocks, unsigned int t_cur, unsigned int both_flag, unsigned int qOffset, unsigned int cOff);

__global__ void GPUSwProjSum(const GpuTensor<gpu_complex, 4> sq, const GpuTensor<real, 1> dt, const GpuTensor<real, 1> w, GpuTensor<gpu_complex, 4> scblock, unsigned int blokN, int tasks, unsigned int tSize, unsigned int nq, int sc_max_nstep, int sc_window_fun);

__global__ void GPUSwProjFinalSum(GpuTensor<gpu_complex, 4> scblock, GpuTensor<gpu_complex, 4> scsum, int numBlocks, int nq);
