#pragma once

#include <cstdint>
#include <cstdlib>

inline bool gpuTestEnvironmentEnabled(const char* name) {
   const char* value = std::getenv(name);
   return value != nullptr && value[0] != '\0';
}

// Test-only environment switches are captured once, before GPU allocations or
// simulation loops begin. This keeps diagnostics and test seams out of the
// per-step getenv path.
struct GpuTestHooks {
   bool memSnapshot;
   bool disablePhaseSeedOffset;
   bool forceSparseFallback;
   bool traceDipEnergy;
   bool traceThermalField;
   bool traceMcSeed;
   bool traceStaticSq;
   bool reportDmiLayout;
   bool retainConvolutionMemory;
   bool skipBudget;
   bool hasFreeBytes;
   std::uint64_t freeBytes;

   GpuTestHooks()
       : memSnapshot(std::getenv("UPPASD_GPU_TEST_MEM_SNAPSHOT") != nullptr),
         disablePhaseSeedOffset(std::getenv("UPPASD_GPU_TEST_DISABLE_PHASE_SEED_OFFSET") != nullptr),
         forceSparseFallback(std::getenv("UPPASD_GPU_TEST_FORCE_SPARSE_FALLBACK") != nullptr),
         traceDipEnergy(std::getenv("UPPASD_GPU_TEST_TRACE_DIP_ENERGY") != nullptr),
         traceThermalField(std::getenv("UPPASD_GPU_TEST_TRACE_THERMAL_FIELD") != nullptr),
         traceMcSeed(std::getenv("UPPASD_GPU_TEST_TRACE_MC_SEED") != nullptr),
         traceStaticSq(std::getenv("UPPASD_GPU_TEST_TRACE_STATIC_SQ") != nullptr),
         reportDmiLayout(std::getenv("UPPASD_GPU_TEST_DMI_LAYOUT") != nullptr),
         retainConvolutionMemory(std::getenv("UPPASD_GPU_TEST_RETAIN_CONVOLUTION_MEMORY") != nullptr),
         skipBudget(gpuTestEnvironmentEnabled("UPPASD_GPU_SKIP_BUDGET")),
         hasFreeBytes(false), freeBytes(0) {
      if(const char* value = std::getenv("UPPASD_GPU_TEST_FREE_BYTES")) {
         char* end = nullptr;
         const unsigned long long parsed = std::strtoull(value, &end, 10);
         if(end != value && *end == '\0' && parsed > 0) {
            hasFreeBytes = true;
            freeBytes = static_cast<std::uint64_t>(parsed);
         }
      }
   }
};

inline const GpuTestHooks& gpuTestHooks() {
   static const GpuTestHooks hooks{};
   return hooks;
}

inline void initializeGpuTestHooks() {
   (void)gpuTestHooks();
}
