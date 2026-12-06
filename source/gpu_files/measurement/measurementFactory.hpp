#pragma once

#include "c_headers.hpp"
#include "tensor.hpp"
#include "real_type.h"
#include "fortranData.hpp"
#include "gpuStructures.hpp"
#include "measurable.hpp"
#include "gpuMeasurement.hpp"
#include "fortranMeasurement.hpp"
#include "measurementQueue.hpp"
#include "c_helper.h"

#include <iostream>
#include <limits>
#include <stdexcept>

class MeasurementFactory
{
public:
    // could be moved to a .cu file, but the function was so short, so I implemented it
    // directly in the header
    static std::unique_ptr<Measurable> create(const deviceLattice& gpuLattice, hostLattice& cpuLattice, 
                                              const deviceEnergies& gpuEnergies, MeasurementQueue& mq,
                                              bool do_jtensor,
                                              const GpuTensor<real, 3>* thermalField = nullptr)
    {
        const auto* thermalSnapshot =
            thermalField && call_fortran_gpu_thermal_snapshot_requested() ? thermalField : nullptr;
        if (*FortranData::do_cuda_measurements == 'Y')
        {
            std::cout << "GpuMeasurement used" << std::endl;
            return std::make_unique<GpuMeasurement>(
                gpuLattice,
                gpuEnergies,
                cpuLattice.emomM,
                cpuLattice.emom,
                cpuLattice.mmom,
                cpuLattice.beff,
                thermalSnapshot,
                mq,
                do_jtensor
            );
        }
        else
        {
            std::cout << "FortranMeasurement used" << std::endl;
            return std::make_unique<FortranMeasurement>(
                gpuLattice.emomM,
                gpuLattice.emom,
                gpuLattice.mmom,
                gpuLattice.beff,
                thermalSnapshot,
                cpuLattice.emomM,
                cpuLattice.emom,
                cpuLattice.mmom,
                cpuLattice.beff,
                mq
            );
        }
    }

    static std::size_t thermalSnapshotStagingBytes(std::size_t N, std::size_t M, bool is_mc)
    {
        if(is_mc || !call_fortran_gpu_thermal_snapshot_requested()) return 0;
#if defined(USE_FAST_COPY)
        if(N > std::numeric_limits<std::size_t>::max() / 3 ||
           3 * N > std::numeric_limits<std::size_t>::max() / M ||
           3 * N * M > std::numeric_limits<std::size_t>::max() / sizeof(real)) {
            throw std::runtime_error("GPU thermal snapshot memory estimate overflow");
        }
        return 3 * N * M * sizeof(real);
#else
        return 0;
#endif
    }
};
