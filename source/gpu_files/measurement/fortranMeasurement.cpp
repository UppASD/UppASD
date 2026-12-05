#include <pthread.h>
#include "fortranMeasurement.hpp"
#include "c_headers.hpp"
#include "c_helper.h"
#include "fortranData.hpp"
#include "real_type.h"
#include "stopwatch.hpp"
#include "stopwatchDeviceSync.hpp"
#include "stopwatchPool.hpp"
#include "tensor.hpp"
#include "gpuParallelizationHelper.hpp"
#if defined(HIP_V)
#include <hip/hip_runtime.h>
#elif defined(CUDA_V)
#include <cuda.h>
#endif
using ParallelizationHelper = GpuParallelizationHelper;

#ifdef NVPROF
#include <nvToolsExtCuda.h>
#endif

#include "measurementQueue.hpp"

// Constructor
FortranMeasurement::FortranMeasurement(const GpuTensor<real, 3>& p1, const GpuTensor<real, 3>& p2,
                                 const GpuTensor<real, 2>& p3, const GpuTensor<real, 3>& p4,
                                 const GpuTensor<real, 3>* pthermalField,
                                 Tensor<real, 3>& p5, Tensor<real, 3>& p6,
                                 Tensor<real, 2>& p7, Tensor<real, 3>& p8,
                                 MeasurementQueue& mq, bool p9, bool p10)
    : emomM(p1),
      emom(p2),
      mmom(p3),
      beff(p4),
      thermalField(pthermalField),
      fortran_emomM(p5),
      fortran_emom(p6),
      fortran_mmom(p7),
      fortran_beff(p8),
      measurementQueue(mq),
      fastCopy(p9),
      alwaysCopy(p10),
      stopwatch(GlobalStopwatchPool::get("Fortran measurement"), ParallelizationHelperInstance.getWorkStream()),
      parallel( ParallelizationHelperInstance) {
#ifdef NVPROF
   nvtxNameOsThread(pthread_self(), "MAIN_THREAD");
#endif

   if(fastCopy) {
      // Initate temporary
      unsigned int N = emomM.extent(1);
      unsigned int M = emomM.extent(2);


      tmp_emomM.Allocate(3, N, M);
      tmp_emom.Allocate(3, N, M);
      tmp_mmom.Allocate(N, M);
      tmp_beff.Allocate(3, N, M);
      if(thermalField) tmp_thermalField.Allocate(3, N, M);

      // Initiate pinned memory
      // pinned_emomM = pinned_emom = pinned_mmom = nullptr;

      pinned_emomM.AllocateHost(3, N, M);
      pinned_emom.AllocateHost(3, N, M);
      pinned_mmom.AllocateHost(N, M);
      pinned_beff.AllocateHost(3, N, M);
      if(thermalField) pinned_thermalField.AllocateHost(3, N, M);
      // cudaHostAlloc(&pinned_emomM, emomM.bytes(), cudaHostAllocDefault);
      // cudaHostAlloc(&pinned_emom, emom.bytes(), cudaHostAllocDefault);
      // cudaHostAlloc(&pinned_mmom, mmom.bytes(), cudaHostAllocDefault);
   }
   if(thermalField && !fastCopy) {
      host_thermalField.AllocateHost(3, emomM.extent(1), emomM.extent(2));
      host_thermalField.zeros();
   }
}

// Destructor
FortranMeasurement::~FortranMeasurement() {
   if(fastCopy) {
      // An outstanding fast-copy callback still reads the pinned buffers and
      // this object, so drain the copy stream before releasing them.
      GPU_STREAM_SYNC(parallel.getCopyStream());
      tmp_emomM.Free();
      tmp_emom.Free();
      tmp_mmom.Free();
      tmp_beff.Free();
      if(thermalField) tmp_thermalField.Free();

      pinned_emomM.FreeHost();
      pinned_emom.FreeHost();
      pinned_mmom.FreeHost();
      pinned_beff.FreeHost();
      if(thermalField) pinned_thermalField.FreeHost();
   }
}

// Callback
void FortranMeasurement::queue_callback(void* data) {
#ifdef NVPROF
   nvtxRangePush("queue_callback");
#endif
   queue_callback_data* d = (queue_callback_data*)data;
   d->me->queueMeasurement(d->step);
   delete d;
#ifdef NVPROF
   nvtxRangePop();
#endif
}

// Callback method
void FortranMeasurement::queueMeasurement(std::size_t mstep) {
   measurementQueue.push(mstep, pinned_emomM.data(), pinned_emom.data(), pinned_mmom.data(),
                         pinned_beff.data(), thermalField ? pinned_thermalField.data() : nullptr,
                         mmom.size(), MeasurementQueue::MeasurementType::Moment);
}

// Fast copy and measurement queueing (D -> D, D -> H (async), H -> H)
void FortranMeasurement::copyQueueFast(std::size_t mstep) {
   // Streams
   GPU_STREAM_T workStream = parallel.getWorkStream();
   GPU_STREAM_T copyStream = parallel.getCopyStream();

   // Timing
   stopwatch.skip(copyStream);

   // Create new events
   GpuEventPool::Event& workDone = eventPool.get();
   GpuEventPool::Event& copyDone = eventPool.get();
   GpuEventPool::Event& d2hDone = eventPool.get();

   // The copying must wait for the work stream to finish
   GPU_EVENT_RECORD(workDone.event(), workStream);
   GPU_STREAM_WAIT_EVENT(copyStream, workDone.event(), 0);

   // Async copy in copy stream (device -> temp. device)
   tmp_emomM.copy_async(emomM, copyStream);
   tmp_emom.copy_async(emom, copyStream);
   tmp_mmom.copy_async(mmom, copyStream);
   tmp_beff.copy_async(beff, copyStream);
   if(thermalField) tmp_thermalField.copy_async(*thermalField, copyStream);
   GPU_EVENT_RECORD(copyDone.event(), copyStream);
   stopwatch.add("fast - D2D", copyStream);

   // Then write to host in copy stream (asynchronously with work stream)

   pinned_emomM.copy_async(tmp_emomM, copyStream);
   pinned_emom.copy_async(tmp_emom, copyStream);
   pinned_mmom.copy_async(tmp_mmom, copyStream);
   pinned_beff.copy_async(tmp_beff, copyStream);
   if(thermalField) pinned_thermalField.copy_async(tmp_thermalField, copyStream);
   GPU_EVENT_RECORD(d2hDone.event(), copyStream);

   // Release the work stream after the D2D staging copy completes.
   GPU_STREAM_WAIT_EVENT(workStream, copyDone.event(), 0);
   copyDone.addDeactivateCallback(workStream);
   workDone.addDeactivateCallback(workStream);

   // Deactivate d2hDone and queue the consumer after the D2H transfers.
   d2hDone.addDeactivateCallback(copyStream);
   GPU_STREAM_ADD_CALLBACK(copyStream, queue_callback, new queue_callback_data(this, mstep));
}

// Slow copying (D -> H)
void FortranMeasurement::copyQueueSlow(std::size_t mstep) {
   // Timing
   stopwatch.skip(static_cast<GPU_STREAM_T>(0));

   // The D2H copies below run on the default stream. Under legacy default-stream
   // semantics that implicitly waits for workStream; with --default-stream
   // per-thread it does not, and we would copy moments the integrator has not
   // finished writing. Make the dependency explicit.
   GPU_STREAM_SYNC(parallel.getWorkStream());

   // Write directly to fortran
   // (this can't be done async, so it will block host until finished)
   fortran_emomM.copy_sync(emomM);
   fortran_mmom.copy_sync(mmom);
   fortran_emom.copy_sync(emom);
   fortran_beff.copy_sync(beff);
   if(thermalField) host_thermalField.copy_sync(*thermalField);


   // emomM.write(FortranData::emomM);
   // emom.write(FortranData::emom);
   // mmom.write(FortranData::mmom);
   stopwatch.add("slow - D2H copy", static_cast<GPU_STREAM_T>(0));

   // Queue measurement
   measurementQueue.push(mstep, fortran_emomM.data(), fortran_emom.data(), fortran_mmom.data(),
                         fortran_beff.data(), thermalField ? host_thermalField.data() : nullptr,
                         mmom.size(), MeasurementQueue::MeasurementType::Moment);
}

void FortranMeasurement::measure(std::size_t mstep) {
   // Copy required?
   bool copy = (alwaysCopy || call_fortran_do_measurements(mstep));

   if(copy) {
      // Copy and queue
      if(fastCopy) {
         copyQueueFast(mstep);
      } else {
         copyQueueSlow(mstep);
      }
   } else {
      // Push empty measurement
      measurementQueue.push(mstep);
   }
}

void FortranMeasurement::updateAC(std::size_t mstep) {
}

void FortranMeasurement::finalize(std::size_t mstep) {
   // Timing
   stopwatch.skip();

   // Wait out possible queue callbacks. The fast-copy consumer callback is
   // queued on the copy stream (after D2H), so both streams must be drained
   // before the pending measurements are flushed.
   GPU_STREAM_SYNC(parallel.getWorkStream());
   GPU_STREAM_SYNC(parallel.getCopyStream());

   measurementQueue.finish();

   // Print remaining measurements
   call_fortran_flush_measurements(mstep);
   stopwatch.add("measure");
}
