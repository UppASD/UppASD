#pragma once


#include "c_headers.hpp"
#include "tensor.hpp"
#include "real_type.h"
#include <correlation_kernels.hpp>

// Largest grid extent usable in the y and z launch dimensions (CUDA and HIP).
// q-vectors are launched along y (or z) in batches of at most this size.
constexpr unsigned int kMaxGridYZ = 65535u;

// Upper bound on the total number of per-q partial-sum blocks. With many
// q-vectors (e.g. powder meshes) the per-q block count is reduced so that the
// partial-sum scratch q_block (3*x*nproj*nq complex) stays bounded; the sum
// kernels use grid-stride loops, so fewer blocks remain correct.
constexpr unsigned long long kMaxPartialBlocks = 1ull << 20;

inline unsigned int capBlocksPerQ(unsigned int x, unsigned long long nq_times_nproj) {
    if (nq_times_nproj == 0) return x;
    unsigned long long cap = kMaxPartialBlocks / nq_times_nproj;
    if (cap < 32ull) cap = 32ull;
    return (x > cap) ? static_cast<unsigned int>(cap) : x;
}

// Run launch(qOffset, nqBatch) over q in batches that fit a y/z grid dimension.
template <typename F>
inline void forEachQBatch(std::size_t nq, F&& launch) {
    for (std::size_t qOff = 0; qOff < nq; qOff += kMaxGridYZ) {
        const unsigned int nb = static_cast<unsigned int>(std::min<std::size_t>(kMaxGridYZ, nq - qOff));
        launch(static_cast<unsigned int>(qOff), nb);
    }
}

struct blocksQW{
    unsigned int tasks;
    unsigned int x;
    unsigned int y;
    unsigned int z;
    dim3 blocks;

    blocksQW(unsigned int N, unsigned int M, unsigned int nq, unsigned int numThreads, unsigned int maxBlocks){
        tasks = 3 * N * M;
        x = std::min(((tasks + numThreads - 1) / numThreads), maxBlocks);
        x = capBlocksPerQ(x, nq);
        y = nq;
        z = 1;
        blocks = {x, y, z};
    }

    blocksQW(unsigned int N, unsigned int M, unsigned int nq, unsigned int sc_max_nstep, unsigned int nw, unsigned int numThreads, unsigned int maxBlocks){
        tasks = 3 * sc_max_nstep;;
        x = std::min(((tasks + numThreads - 1) / numThreads), maxBlocks);
        y = nq ;
        z = nw;
        blocks = {x, y, z};
    }
};

struct blocksQWproj{
    unsigned int tasks;
    unsigned int x;
    unsigned int y;
    unsigned int z;
    unsigned int blocksNum;
    dim3 blocks;
    dim3 blocksFin;

    blocksQWproj(unsigned int N, unsigned int M, unsigned int nq, unsigned int nt, unsigned int numThreads, unsigned int maxBlocks){
        tasks = 3 * N * M;
        blocksNum =  std::min(((tasks + numThreads - 1) / numThreads), maxBlocks);
        blocksNum = capBlocksPerQ(blocksNum, static_cast<unsigned long long>(nq) * nt);
        x = blocksNum;
        y = nt;
        z = nq;
        blocks = {x, y, z};
        blocksFin = {nt, nq, 1};
    }

    blocksQWproj(unsigned int N, unsigned int M, unsigned int nq, unsigned int sc_max_nstep, unsigned int nw, unsigned int nt, unsigned int numThreads, unsigned int maxBlocks){
        tasks = 3 * sc_max_nstep;
        blocksNum = std::min(((tasks + numThreads - 1) / numThreads), maxBlocks);
        x = blocksNum * nt;
        y = nq;
        z = nw;
        blocks = {x, y, z};
        blocksFin = {nt, nq, nw};
    }
};




struct SC{
    GpuTensor<gpu_complex, 2> q_block;
    GpuTensor<gpu_complex, 2> q;
    GpuTensor<gpu_complex, 3> qt;   // rolling (3, nq, chunk_len) chunk of S(q,t)
    GpuTensor<gpu_complex, 3> qw;   // (3, nq, nw) frequency accumulator
    // M4: the sc_max_nstep-long qt buffer and the (oversized) w_block scratch are
    // gone. Each qt chunk is folded into qw on device (GPUSwChunkAccum) as it is
    // sampled, and also streamed to the host m_kt buffer for the sqt output; the
    // device now holds only the (3,nq,chunk_len) chunk plus the (3,nq,nw) spectrum.

    // nser: independent series per q (1, or Mensemble for incoherent ensembles),
    // stored as consecutive 3-component blocks of qt/qw
    SC(char do_sc, std::size_t p_nw, std::size_t p_nq, std::size_t p_chunk_len, unsigned int numThreads, blocksQW blq, std::size_t nser){

        long int bl;
        long int nw = static_cast <long int> (p_nw);
        long int nq = static_cast <long int> (p_nq);
        long int chunk_len = static_cast <long int>(p_chunk_len);


        q_block.Allocate(static_cast <long int>(3 * blq.x), nq);
        bl = (3 * nq + numThreads - 1) / numThreads;
        setZero<2> <<<bl, numThreads>>> (q_block, 3 * blq.x * nq);


        if ((do_sc == 'C') || (do_sc == 'Y')) {
            q.Allocate(3, nq);
            bl = (3 * nq + numThreads - 1) / numThreads;
            setZero<2> <<<bl, numThreads >>> (q, 3 * nq);
        }


        if ((do_sc == 'Q') || (do_sc == 'Y')) {
            qt.Allocate(static_cast<long int>(3 * nser), nq, chunk_len);
            qw.Allocate(static_cast<long int>(3 * nser), nq, nw);
            qt.zeros();
            qw.zeros();
        }
    }

    void free(char do_sc){
        q_block.Free();
            if ((do_sc == 'C') || (do_sc == 'Y')) {
                q.Free();
            }
            if ((do_sc == 'Q') || (do_sc == 'Y')) {
                qt.Free();
                qw.Free();
            }
    }


};

struct SC_proj{
    //Proj correlations
    GpuTensor<gpu_complex, 3> q_block;
    GpuTensor<gpu_complex, 3> q;
    GpuTensor<gpu_complex, 4> qt;   // rolling (3, nproj, nq, chunk_len) chunk of projected S(q,t)
    GpuTensor<gpu_complex, 4> qw;   // (3, nproj, nq, nw) frequency accumulator
    GpuVector<int> aproj;    
    // Host destination (3, nproj, nq, sc_max_nstep) for streamed S(q,t) chunks,
    // or nullptr if the host buffer is not allocated.
    cpu_complex* host_qt = nullptr;
    // As for the unprojected path (M4), the sc_max_nstep-long qt series and
    // the (3*blocks, nproj, nq, nw) w_block scratch are not stored on device:
    // each qt chunk is folded into qw (GPUSwChunkAccumFlat) and streamed to host.

    SC_proj(char do_sc, std::size_t p_nw, std::size_t p_nq, std::size_t p_chunk_len, std::size_t p_nproj, Vector<int>aproj_cpu, std::size_t numThreads, blocksQWproj blq, std::size_t nser){

        long int bl;
        long int nw = static_cast <long int> (p_nw);
        long int nq = static_cast <long int> (p_nq);
        long int chunk_len = static_cast <long int> (p_chunk_len);
        long int nproj = static_cast <long int> (p_nproj);

        // The partial-sum scratch is only needed when this projection is active
        if ((do_sc == 'C') || (do_sc == 'Q') || (do_sc == 'Y')) {
            q_block.Allocate(static_cast <long int>(3 * blq.blocksNum), nproj, nq);
            q_block.zeros();
        }
        aproj.Allocate(aproj_cpu.extent(0)); 
        //printf("\n EXTENTS: gpu = %i, cpu = %i\n", aproj.extent(0), aproj_cpu.extent(0));

        aproj.copy_sync(aproj_cpu);         

        if ((do_sc == 'C') || (do_sc == 'Y')) {
            q.Allocate(3, nproj, nq);           
            bl = (3 * nq * nproj + numThreads - 1) / numThreads;
            setZero<3> <<<bl, numThreads >>> (q, 3 * nproj * nq);
        }
        if ((do_sc == 'Q') || (do_sc == 'Y')) {
            qt.Allocate(static_cast<long int>(3 * nser), nproj, nq, chunk_len);
            qw.Allocate(static_cast<long int>(3 * nser), nproj, nq, nw);
            qt.zeros();
            qw.zeros();
        }
    }

        void free(char do_sc){
            q_block.Free();
            aproj.Free();
                if ((do_sc == 'C') || (do_sc == 'Y')) {
                    q.Free();
                }
                if ((do_sc == 'Q') || (do_sc == 'Y')) {
                    qt.Free();
                    qw.Free();
                }
        }
    
};

