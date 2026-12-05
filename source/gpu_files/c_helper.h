// Functions that help c call fortran
// by turning off C++ name_mangeling as well
// as following fortran name mangeling
// Niklas also defined short name wrappers to easy readability

#ifndef __C_HELPER_H__
#define __C_HELPER_H__

#include "fortranData.hpp"

// Don't use C++ object naming
#ifdef __cplusplus
extern "C" {
#endif

// Fortran definition
extern void fortran_print_measurables(const int* obs_step, const int* obs_buff, void* indxb_obs,
                                      const char* obs_name, const char* obs_label, const int* obs_dim,
                                      const void* obs_buffer, const int* mstep);
extern void fortran_measure(const int* mstep);
extern void fortran_do_measurements(const int* mstep, int* do_copy);
extern void fortran_do_correlations(const int* mstep, int* do_copy);
extern void fortran_moment_update();
extern void fortran_flush_measurements(const int* mstep);
extern void fortran_validate_gpu_hamiltonian();
extern void fortran_gpu_thermal_snapshot_requested(int* snapshot_requested);
extern void fortran_print_correlations();
extern void fortran_measure_correlations(const fortran_real* emomM, const fortran_real* emom, const fortran_real* mmom, const int* mstep);
extern void fortran_measure_rest(const fortran_real* emomM, const fortran_real* emom, const fortran_real* mmom, const fortran_real* beff, const fortran_real* thermalField, const int* mstep);
extern void fortran_measure_moment(const fortran_real* emomM, const fortran_real* emom, const fortran_real* mmom, const fortran_real* beff, const fortran_real* thermalField, const int* mstep);
extern void fortran_calc_simulation_status_variables(fortran_real* mavg);
extern void fortran_fill_rngarray(fortran_real* ranv, const int* len);
extern void fortran_set_mstep(const int* mstep);
extern void fortran_get_mstep(int* mstep);

// Short name wrappers
inline void call_fortran_print_measurables(int obs_step, int obs_buff, void* indxb_obs,
                              const char* obs_name, const char* obs_label, int obs_dim,
                              const void* obs_buffer, int mstep) {
   ::fortran_print_measurables(&obs_step, &obs_buff, indxb_obs, obs_name, obs_label, &obs_dim, obs_buffer, &mstep);
}


inline void call_fortran_measure(int mstep) {
   ::fortran_measure(&mstep);
}

inline void call_fortran_moment_update() {
   ::fortran_moment_update();
}

inline void call_fortran_flush_measurements(int mstep) {
   ::fortran_flush_measurements(&mstep);
}

inline void call_fortran_print_correlations() {
   ::fortran_print_correlations();
}

inline void call_fortran_measure_correlations(const fortran_real* emomM, const fortran_real* emom, const fortran_real* mmom, int mstep) {
   ::fortran_measure_correlations(emomM, emom, mmom, &mstep);
}

inline void call_fortran_measure_rest(const fortran_real* emomM, const fortran_real* emom, const fortran_real* mmom, const fortran_real* beff, const fortran_real* thermalField, int mstep) {
   ::fortran_measure_rest(emomM, emom, mmom, beff, thermalField, &mstep);
}

inline void call_fortran_measure_moment(const fortran_real* emomM, const fortran_real* emom, const fortran_real* mmom, const fortran_real* beff, const fortran_real* thermalField, int mstep) {
   ::fortran_measure_moment(emomM, emom, mmom, beff, thermalField, &mstep);
}

inline bool call_fortran_gpu_thermal_snapshot_requested() {
   int requested = 0;
   ::fortran_gpu_thermal_snapshot_requested(&requested);
   return requested != 0;
}

// Checking if its time to copy data
inline int call_fortran_do_measurements(int mstep) {
   int do_copy = 0;
   ::fortran_do_measurements(&mstep, &do_copy);
   return do_copy;
}

// Checking if the current step is a spin-correlation sampling step. This is a
// different cadence (sc_step/sc_sep) than the measurement cadence above, so the
// correlation path must gate on this, not on call_fortran_do_measurements.
inline int call_fortran_do_correlations(int mstep) {
   int do_copy = 0;
   ::fortran_do_correlations(&mstep, &do_copy);
   return do_copy;
}

// RNG
inline void fill_rngarray(fortran_real* ranv, int len) {
   ::fortran_fill_rngarray(ranv, &len);
}

inline void export_mstep(int mstep) {
   ::fortran_set_mstep(&mstep);
}

inline int read_mstep() {
   int mstep = 0;
   ::fortran_get_mstep(&mstep);
   return mstep;
}

#ifdef __cplusplus
}
#endif

#endif
