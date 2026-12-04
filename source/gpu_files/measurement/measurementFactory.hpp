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

#include <iostream>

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
                thermalField,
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
                thermalField,
                cpuLattice.emomM,
                cpuLattice.emom,
                cpuLattice.mmom,
                cpuLattice.beff,
                mq
            );
        }
    }
};
