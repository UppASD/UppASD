

#include "c_headers.hpp"
#include "c_helper.h"
//#include "cudaGPUErrchk.hpp"
#include "fortranData.hpp"
#include "real_type.h"
#include "stopwatch.hpp"
#include "stopwatchDeviceSync.hpp"
#include "stopwatchPool.hpp"
#include "gpuStructures.hpp"
#include "gpuSimulation.hpp"
#include "tensor.hpp"
#include "gpu_wrappers.h"
#include "gpuDepondtIntegrator.hpp"
#include "gpuLatticeConvolutionHamiltonian.hpp"
#include "gpuDipoleConvolution.hpp"
#include "gpuHamiltonianCalculations.hpp"
#include "gpuTestHooks.hpp"
#include "measurement/gpuMeasurement.hpp"
#include "measurement/measurementFactory.hpp"
#include "correlations/gpuCorrelations.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(HIP_V)
#include <hiprand/hiprand.h>
#elif defined(CUDA_V)
#include <curand.h>
#endif

//#include "gpuSDSimulation.hpp"
namespace {
// Host view of a Fortran-owned complex correlation array. With matching precision
// it aliases the Fortran buffer, so no host copy is made (these arrays can be
// tens of GB); otherwise set() stages a converted copy that is written back later.
template <index_t dim, typename... Ints>
void bindFortranComplex(Tensor<cpu_complex, dim>& t, fortran_complex* src, Ints... ext) {
    if constexpr (sizeof(cpu_complex) == sizeof(fortran_complex))
        t.set(reinterpret_cast<cpu_complex*>(src), ext...);
    else
        t.set(src, ext...);
}
}

GpuSimulation::GpuSimulation()
: maxThreads(256)
, maxBlocks(1024)
{
    isInitiated = false;
}

GpuSimulation::~GpuSimulation() {
    if(isInitiated && !isFreed) {release();}
}

void GpuSimulation::initiateConstants() {
    // Fail before allocating or copying device state if the active Hamiltonian
    // contains terms that the GPU field and energy kernels do not implement.
    fortran_validate_gpu_hamiltonian();

   //printf("HERE - 0\n");

    // Read the Fortran input once per GPU-simulation initialization.  The
    // instrumentation sites then only test this cached C++ boolean.
    Stopwatch::setTimingMode(FortranData::do_gpu_timings ? *FortranData::do_gpu_timings : 'N');

    SimParam.SDEalgh = *FortranData::SDEalgh;
    if(!(SimParam.SDEalgh == 1 || SimParam.SDEalgh == 4 || SimParam.SDEalgh == 5 || SimParam.SDEalgh == 11)) {
        std::fprintf(stderr, "Invalid SDEalgh!\n");
        std::exit(EXIT_FAILURE);
    }

    Flags.do_dm = static_cast<bool>(*FortranData::do_dm);
    Flags.do_jtensor = static_cast<bool>(*FortranData::do_jtensor);
    Flags.do_aniso = static_cast<bool>(*FortranData::do_aniso);

    Flags.do_sc = *FortranData::do_sc;
    // Must match the Fortran allocation gate (chelper.f90 FortranData_Initiate,
    // 'do_gpu_correlations==Y'): a plain static_cast<bool>(char) is non-zero for
    // ANY letter including 'N', so the correlation buffers would be wired up even
    // when Fortran allocated nothing, then read through null pointers and crash.
    Flags.do_gpu_correlations = (*FortranData::do_gpu_correlations == 'Y');
    Flags.do_sc_proj = *FortranData::do_sc_proj;
    Flags.do_sc_projch = *FortranData::do_sc_projch;
    Flags.do_ene = *FortranData::do_ene;
    Flags.do_gpu_measurements = ((*FortranData::do_cuda_measurements == 'Y')? true : false);
    //Flags.do_avrg = static_cast<bool>(*FortranData::do_avrg);
    //Flags.do_cumu = static_cast<bool>(*FortranData::do_cumu);

    SimParam.N = *FortranData::Natom;
    SimParam.NH  = *FortranData::nHam;
    SimParam.M = *FortranData::Mensemble;
    SimParam.mnn = *FortranData::max_no_neigh;
    SimParam.mnndm = *FortranData::max_no_dmneigh;
    SimParam.N1 = FortranData::N1 ? *FortranData::N1 : 0;
    SimParam.N2 = FortranData::N2 ? *FortranData::N2 : 0;
    SimParam.N3 = FortranData::N3 ? *FortranData::N3 : 0;
    SimParam.NA = FortranData::NA ? *FortranData::NA : 0;
    SimParam.do_gpu_convolution = FortranData::do_gpu_convolution && *FortranData::do_gpu_convolution == 'Y';
    SimParam.BC1 = FortranData::BC1 ? *FortranData::BC1 : '0';
    SimParam.BC2 = FortranData::BC2 ? *FortranData::BC2 : '0';
    SimParam.BC3 = FortranData::BC3 ? *FortranData::BC3 : '0';
    geometryC1.set(FortranData::C1, 3);
    geometryC2.set(FortranData::C2, 3);
    geometryC3.set(FortranData::C3, 3);
    geometryBas.set(FortranData::Bas, 3 * SimParam.NA);
    SimParam.C1 = geometryC1.data();
    SimParam.C2 = geometryC2.data();
    SimParam.C3 = geometryC3.data();
    SimParam.Bas = geometryBas.data();
    SimParam.alat = FortranData::alat ? static_cast<double>(*FortranData::alat) : 0.0;
    SimParam.gpu_dipole_tol = FortranData::gpu_dipole_tol ?
       static_cast<double>(*FortranData::gpu_dipole_tol) : 1.0e-10;
    SimParam.ipmcnphase = *FortranData::ipmcnphase;
    SimParam.ipnphase = FortranData::ipnphase ? *FortranData::ipnphase : 0;
    if(SimParam.ipmcnphase == 0) SimParam.ipmcnphase = 1;
    SimParam.mcnstep = *FortranData::mcnstep;
   // printf("cpp = %i, fortr = %i",  SimParam.ipnphase , *FortranData::ipnphase );
    // Constants 
    SimParam.stt = *FortranData::stt;
    // rstep is a signed Fortran integer, although the legacy bridge stores its
    // address as unsigned. Read its representation as signed before widening.
    std::int32_t signedRstep = 0;
    if (FortranData::rstep)
        std::memcpy(&signedRstep, FortranData::rstep, sizeof(signedRstep));
    SimParam.rstep = (signedRstep < 0) ? 0u : static_cast<std::size_t>(signedRstep);
    SimParam.nstep = *FortranData::nstep;

    SimParam.delta_t = *FortranData::delta_t;
    SimParam.gamma = *FortranData::gamma;
    SimParam.k_bolt = *FortranData::k_bolt;
    SimParam.mub = *FortranData::mub;
    SimParam.mry = *FortranData::mry;
    SimParam.Temp = *FortranData::Temp;
    SimParam.damping = *FortranData::damping;
    SimParam.mompar = *FortranData::mompar;
    SimParam.initexc = *FortranData::initexc;

    SimParam.binderc = FortranData::binderc;
    SimParam.mavg = FortranData::mavg;

    SimParam.sc_sep = *FortranData::sc_sep;
    SimParam.sc_step = *FortranData::sc_step;
    SimParam.sc_window_fun = *FortranData::sc_window_fun;
    SimParam.nq = *FortranData::nq;
    SimParam.nw = *FortranData::nw;
    SimParam.sc_max_nstep = *FortranData::sc_max_nstep;
    SimParam.NT = *FortranData::NT;
    SimParam.Nchmax= *FortranData::Nchmax;

    SimParam.ene_step = *FortranData::ene_step;
    SimParam.ene_buff = *FortranData::ene_buff;


   // SimParam.avrg_step = *FortranData::avrg_step;  
   // SimParam.avrg_buff = *FortranData::avrg_buff; 
    //SimParam.cumu_step = *FortranData::cumu_step; 
    //SimParam.cumu_buff = *FortranData::cumu_buff; 

 #if defined(CUDA_V)   
    switch(*FortranData::gpu_rng) {
    case 0: SimParam.rngType = CURAND_RNG_PSEUDO_DEFAULT; break;
    case 1: SimParam.rngType = CURAND_RNG_PSEUDO_XORWOW; break;
    case 2: SimParam.rngType = CURAND_RNG_PSEUDO_MRG32K3A; break;
    case 3: SimParam.rngType = CURAND_RNG_PSEUDO_MTGP32; break;
    default:
    std::fprintf(stderr, "Unknown gpu_rng %d\n", *FortranData::gpu_rng);
    std::exit(EXIT_FAILURE);
    break;
    }
 #elif defined(HIP_V)
switch(*FortranData::gpu_rng) {
    case 0: SimParam.rngType = HIPRAND_RNG_PSEUDO_DEFAULT; break;
    case 1: SimParam.rngType = HIPRAND_RNG_PSEUDO_XORWOW; break;
    case 2: SimParam.rngType = HIPRAND_RNG_PSEUDO_MRG32K3A; break;
    case 3: SimParam.rngType = HIPRAND_RNG_PSEUDO_MTGP32; break;
    default:
    std::fprintf(stderr, "Unknown gpu_rng %d\n", *FortranData::gpu_rng);
    std::exit(EXIT_FAILURE);
    break;
    }
#else
    #error "Either USE_CUDA or USE_HIP must be defined"
#endif

    SimParam.randomSeed = (unsigned long long)*FortranData::gpu_rng_seed;
   //printf("HERE - 1\n");

    
}

void GpuSimulation::initiate_fortran_cpu_matrices() {

    long int N = static_cast <long int>( SimParam.N);
    long int  NH = static_cast <long int>( SimParam.NH);
    long int  M = static_cast <long int>( SimParam.M);
   long int mnn = static_cast <long int>( SimParam.mnn);
    long int  mnndm = static_cast <long int>( SimParam.mnndm);
   long int ipnphase = static_cast <long int>( SimParam.ipnphase);
    long int ipmcnphase = static_cast <long int>( SimParam.ipmcnphase);
    long int nq = static_cast <long int>( SimParam.nq);
    long int nw= static_cast <long int>( SimParam.nw);
    long int NT= static_cast <long int>( SimParam.NT);
    long int Nchmax= static_cast <long int>( SimParam.Nchmax);


    // Constants initiated?
    if(N == 0 || M == 0 || NH == 0) {
        std::printf("GPUSimulation: constants not initiated!\n");
        std::exit(EXIT_FAILURE);
    }

    cpuHamiltonian.aHam.set(FortranData::aHam, N);                             
    cpuHamiltonian.ncoup.set(FortranData::ncoup, mnn, NH);           
    cpuHamiltonian.nlist.set(FortranData::nlist, mnn, N);
    cpuHamiltonian.nlistsize.set(FortranData::nlistsize, NH);

    if(Flags.do_dm != 0) {
        cpuHamiltonian.dmvect.set(FortranData::dmvect,  static_cast <long int>(3), mnndm, NH);    
        cpuHamiltonian.dmlist.set(FortranData::dmlist, mnndm, N);
        cpuHamiltonian.dmlistsize.set(FortranData::dmlistsize, NH);
        }
    if(Flags.do_jtensor != 0) {
        cpuHamiltonian.j_tensor.set(FortranData::j_tensor,  static_cast <long int>(3),  static_cast <long int>(3), mnn, NH);}
    if(Flags.do_aniso != 0) {
        cpuHamiltonian.kaniso.set(FortranData::kaniso,  static_cast <long int>(2), N);;
        cpuHamiltonian.eaniso.set(FortranData::eaniso,  static_cast <long int>(3), N);;
        cpuHamiltonian.taniso.set(FortranData::taniso, N);;
        cpuHamiltonian.sb.set(FortranData::sb, N);
    }
    cpuHamiltonian.extfield.set(FortranData::external_field,  static_cast <long int>(3), N, M);
    if(FortranData::gpu_dipole_mode && *FortranData::gpu_dipole_mode != 0 && FortranData::pme_num_macro &&
       *FortranData::pme_num_macro > 0 && FortranData::pme_cell_index && FortranData::pme_macro_nlistsize &&
       FortranData::pme_macro_center && FortranData::pme_macro_min_coord && FortranData::pme_macro_max_coord) {
        const std::size_t macroCount = *FortranData::pme_num_macro;
        std::vector<std::size_t> observedPopulation(macroCount, 0);
        for(long int atom = 0; atom < N; ++atom) {
            const unsigned int oneBasedCell = FortranData::pme_cell_index[atom];
            if(oneBasedCell == 0 || oneBasedCell > macroCount) {
                throw std::runtime_error("GPU macrocell map contains an out-of-range cell index");
            }
            ++observedPopulation[oneBasedCell - 1];
        }
        for(std::size_t cell = 0; cell < macroCount; ++cell) {
            if(observedPopulation[cell] != FortranData::pme_macro_nlistsize[cell]) {
                throw std::runtime_error("GPU macrocell map and macro_nlistsize disagree");
            }
        }
        cpuHamiltonian.macro_cell_index.set(FortranData::pme_cell_index, N);
        cpuHamiltonian.macro_nlistsize.set(FortranData::pme_macro_nlistsize, macroCount);
        cpuHamiltonian.macro_center.set(FortranData::pme_macro_center, 3, macroCount);
        cpuHamiltonian.macro_min_coord.set(FortranData::pme_macro_min_coord, 3, macroCount);
        cpuHamiltonian.macro_max_coord.set(FortranData::pme_macro_max_coord, 3, macroCount);
    }
    cpuLattice.beff.set(FortranData::beff,  static_cast <long int>(3), N, M);
    cpuLattice.b2eff.set(FortranData::b2eff,  static_cast <long int>(3), N, M);
    cpuLattice.emomM.set(FortranData::emomM,  static_cast <long int>(3), N, M);
    cpuLattice.emom.set(FortranData::emom,  static_cast <long int>(3), N, M);
    cpuLattice.emom2.set(FortranData::emom2,  static_cast <long int>(3), N, M);
    cpuLattice.mmom.set(FortranData::mmom, N, M);
    cpuLattice.mmom0.set(FortranData::mmom0, N, M);
    cpuLattice.mmom2.set(FortranData::mmom2, N, M);
    cpuLattice.mmomi.set(FortranData::mmomi, N, M);
    // btorque is allocated only for the spin-transfer-torque path.  In fp64
    // Tensor::set merely retained a null optional pointer; fp32 staging must
    // not dereference it while converting Fortran doubles to device storage.
    if(FortranData::btorque)
        cpuLattice.btorque.set(FortranData::btorque,  static_cast <long int>(3), N, M);
    cpuLattice.temperature.set(FortranData::temperature, N);
    cpuLattice.ipTemp.set(FortranData::ipTemp, ipmcnphase);
    cpuLattice.ipmcnstep.set(FortranData::ipmcnstep, ipmcnphase);
    if (ipnphase > 0) {
        cpuLattice.ipTemp_array.set(FortranData::ipTemp_array, N, ipnphase);
        cpuLattice.ipnstep.set(FortranData::ipnstep, ipnphase);
        cpuLattice.ipdelta_t.set(FortranData::ipdelta_t, ipnphase);
        cpuLattice.iplambda1.set(FortranData::iplambda1, ipnphase);
    }
    if(Flags.do_gpu_correlations){
        cpuCorrelations.r_mid.set(FortranData::r_mid, static_cast <long int>(3));
        cpuCorrelations.q.set(FortranData::q, static_cast <long int>(3), nq);
        cpuCorrelations.w.set(FortranData::w, nw);
        cpuCorrelations.coord.set(FortranData::coord, static_cast <long int>(3), N);

        // The Fortran side (chelper.f90:FortranData_Initiate) only allocates the
        // static buffer (m_k) for do_sc 'C'/'Y' and the dynamic buffers
        // (m_kt/m_kw) for do_sc 'Q'/'Y'.  The complex set() overload copies from
        // its source (cpu_complex != fortran_complex), so calling it on a buffer
        // that was never allocated reads through a null/unassociated Fortran
        // pointer and segfaults.  Gate each set() on the mode that allocated it.
        // Series per q of the dynamic arrays (one per ensemble for sc_ensemble I)
        const long int nser = (FortranData::sc_nser && *FortranData::sc_nser > 1) ? *FortranData::sc_nser : 1;
        const bool sc_static  = (Flags.do_sc == 'C') || (Flags.do_sc == 'Y');
        const bool sc_dynamic = (Flags.do_sc == 'Q') || (Flags.do_sc == 'Y');
        const bool host_transform = FortranData::sc_transform && *FortranData::sc_transform == 'F';
        if(sc_static)
            bindFortranComplex(cpuCorrelations.m_k, FortranData::m_k, static_cast <long int>(3), nq);
        if(sc_dynamic){
            bindFortranComplex(cpuCorrelations.m_kt, FortranData::m_kt, static_cast <long int>(3 * nser), static_cast <long int>(nq), static_cast <long int>(SimParam.sc_max_nstep));
            // With the host FFT the spectrum is formed on the Fortran side after the run
            if(!host_transform)
                bindFortranComplex(cpuCorrelations.m_kw, FortranData::m_kw, static_cast <long int>(3 * nser), nq, nw);
            cpuCorrelations.deltat_corr.set(FortranData::deltat_corr, static_cast <long int>(SimParam.sc_max_nstep + 1));
            cpuCorrelations.scstep_arr.set(FortranData::scstep_arr, static_cast <long int>(SimParam.sc_max_nstep + 1));
        }
        // Projected buffers follow the same static/dynamic split (chelper.f90):
        // m_k_proj for 'C'/'Y', m_kt_proj/m_kw_proj for 'Q'/'T'/'Y'.
        if((Flags.do_sc_proj=='C')||(Flags.do_sc_proj=='Q')||(Flags.do_sc_proj=='Y')||(Flags.do_sc_proj=='T')){
        cpuCorrelations.atype.set(FortranData::atype, N);
        if((Flags.do_sc_proj=='C')||(Flags.do_sc_proj=='Y'))
            bindFortranComplex(cpuCorrelations.m_k_proj, FortranData::m_k_proj, static_cast <long int>(3), NT, nq);
        // Dynamic projected buffers exist only when the base S(q,w) is sampled
        if(sc_dynamic && ((Flags.do_sc_proj=='Q')||(Flags.do_sc_proj=='T')||(Flags.do_sc_proj=='Y'))){
            bindFortranComplex(cpuCorrelations.m_kt_proj, FortranData::m_kt_proj, static_cast <long int>(3 * nser), NT, nq, static_cast <long int>(SimParam.sc_max_nstep));
            if(!host_transform)
                bindFortranComplex(cpuCorrelations.m_kw_proj, FortranData::m_kw_proj, static_cast <long int>(3 * nser), NT, nq, nw);
        }
        }
        if((Flags.do_sc_projch=='C')||(Flags.do_sc_projch=='Q')||(Flags.do_sc_projch=='Y')||(Flags.do_sc_projch=='T')){
        cpuCorrelations.achtype.set(FortranData::achtype, N);
        if((Flags.do_sc_projch=='C')||(Flags.do_sc_projch=='Y'))
            bindFortranComplex(cpuCorrelations.m_k_projch, FortranData::m_k_projch, static_cast <long int>(3), Nchmax, nq);
        // Dynamic projected buffers exist only when the base S(q,w) is sampled
        if(sc_dynamic && ((Flags.do_sc_projch=='Q')||(Flags.do_sc_projch=='T')||(Flags.do_sc_projch=='Y'))){
            bindFortranComplex(cpuCorrelations.m_kt_projch, FortranData::m_kt_projch, static_cast <long int>(3 * nser), Nchmax, nq, static_cast <long int>(SimParam.sc_max_nstep));
            if(!host_transform)
                bindFortranComplex(cpuCorrelations.m_kw_projch, FortranData::m_kw_projch, static_cast <long int>(3 * nser), Nchmax, nq, nw);
        }
        }

    }
  // printf("HERE - 2\n");

  //  if(FortranData::ipnstep == nullptr)printf("ITS EMPTY\n");

   /* if (Flags.do_mphase_now != 0){
        if (Flags.do_avrg !=0){
            cpuMeasurables.mavg_buff.set(FortranData::mavrg_buff, SimParam.avrg_buff);
            //cpuMeasurables.eavg_buff.set(FortranData::eavrg_buff, SimParam.avrg_buff);
        }
        if (Flags.do_cumu !=0){
            cpuMeasurables.mcumu_buff.set(FortranData::mcumu_buff, SimParam.avrg_buff);
            //cpuMeasurables.ecumu_buff.set(FortranData::ecumu_buff, SimParam.cumu_buff); 
        }
    }*/
        

    

}

// ----------------------------------------------------------------------------
// M1: upfront device-memory budget. Each helper below mirrors the Allocate
// calls in initiateMatrices; the integrator/thermfield/convolution/correlations
// expose their own estimateBytes() next to their allocations. The release()-time
// self-check (estimate vs TensorMemoryTracker peak) guards against drift.
// ----------------------------------------------------------------------------
namespace {

std::string formatBytes(std::size_t bytes) {
   char buf[64];
   const double b = static_cast<double>(bytes);
   if(bytes >= 1000000000ULL)   std::snprintf(buf, sizeof(buf), "%.3f GB", b / 1e9);
   else if(bytes >= 1000000ULL) std::snprintf(buf, sizeof(buf), "%.1f MB", b / 1e6);
   else if(bytes >= 1000ULL)    std::snprintf(buf, sizeof(buf), "%.1f kB", b / 1e3);
   else                         std::snprintf(buf, sizeof(buf), "%zu B", bytes);
   return std::string(buf);
}

struct BudgetLine { const char* name; std::size_t bytes; };

std::size_t hamiltonianBytes(const Flag& F, const SimulationParameters& P) {
   const std::size_t N = P.N, NH = P.NH, mnn = P.mnn, mnndm = P.mnndm, M = P.M;
   std::size_t b = N * sizeof(unsigned int);                 // aHam(N)
   if(F.do_jtensor) {
      b += NH * 3 * 3 * mnn * sizeof(real);                  // j_tensor(NH,3,3,mnn)
      b += mnn * N * sizeof(unsigned int);                   // nlist(mnn,N)
      b += NH * sizeof(unsigned int);                        // nlistsize(NH)
   } else {
      b += NH * mnn * sizeof(real);                          // ncoup(NH,mnn)
      b += N * mnn * sizeof(unsigned int);                   // nlist(N,mnn)
      b += NH * sizeof(unsigned int);                        // nlistsize(NH)
      if(F.do_dm) {
         b += 3 * mnndm * NH * sizeof(real);                 // dmvect(3,mnndm,NH)
         b += mnndm * N * sizeof(unsigned int);              // dmlist(mnndm,N)
         b += NH * sizeof(unsigned int);                     // dmlistsize(NH)
      }
   }
   if(F.do_aniso) {
      b += 2 * N * sizeof(real);                             // kaniso(2,N)
      b += 3 * N * sizeof(real);                             // eaniso(3,N)
      b += N * sizeof(unsigned int);                         // taniso(N)
      b += N * sizeof(real);                                 // sb(N)
   }
   b += 3 * N * M * sizeof(real);                            // extfield(3,N,M)
   // The map and geometry are created with the base matrices.  The macro
   // moment tensor itself belongs to the phase-local dipole operator and is
   // accounted together with its FFT allocations below.
   if(FortranData::gpu_dipole_mode && *FortranData::gpu_dipole_mode != 0 && FortranData::pme_num_macro) {
      const std::size_t macro = *FortranData::pme_num_macro;
      b += N * sizeof(unsigned int);                          // cell_index(N)
      b += macro * sizeof(unsigned int);                      // macro_nlistsize(Nmacro)
      b += 9 * macro * sizeof(real);                          // centre/min/max geometry
   }
   return b;
}

std::size_t convolutionSparseInputsBytes(const Flag& F, const SimulationParameters& P) {
   const std::size_t N = P.N, NH = P.NH, mnn = P.mnn, mnndm = P.mnndm;
   std::size_t b = F.do_jtensor ? NH * 3 * 3 * mnn * sizeof(real) : NH * mnn * sizeof(real);
   b += N * mnn * sizeof(unsigned int); // nlist
   b += NH * sizeof(unsigned int);      // nlistsize
   if(!F.do_jtensor && F.do_dm) {
      b += 3 * mnndm * NH * sizeof(real); // dmvect
      b += mnndm * N * sizeof(unsigned int); // dmlist
      b += NH * sizeof(unsigned int); // dmlistsize
   }
   return b;
}

void printConvolutionSparseInputs(const Flag& F, const SimulationParameters& P, bool is_mc) {
   if(is_mc) return;
   const std::size_t N = P.N, NH = P.NH, mnn = P.mnn, mnndm = P.mnndm;
   const auto print = [](const char* name, std::size_t bytes) {
      std::printf("Gpu:   sparse input %-34s %zu B\n", name, bytes);
   };
   print("nlist", N * mnn * sizeof(unsigned int));
   print("nlistsize", NH * sizeof(unsigned int));
   if(F.do_jtensor) {
      print("j_tensor", NH * 9 * mnn * sizeof(real));
   } else {
      print("ncoup", NH * mnn * sizeof(real));
      if(F.do_dm) {
         print("dmvect", 3 * mnndm * NH * sizeof(real));
         print("dmlist", mnndm * N * sizeof(unsigned int));
         print("dmlistsize", NH * sizeof(unsigned int));
      }
   }
}

std::size_t latticeBytes(const Flag& F, const SimulationParameters& P, bool is_mc) {
   const std::size_t nm3 = 3 * P.N * P.M, nm = P.N * P.M;
   std::size_t b = 5 * nm3 * sizeof(real);                   // beff,b2eff,emomM,emom,emom2
   b += 2 * nm * sizeof(real);                               // mmom,mmomi
   // M2: eneff aliases beff for SD without aniso; own buffer only for MC or aniso.
   if(is_mc || F.do_aniso != 0) b += nm3 * sizeof(real);     // eneff
   // M2: mmom0/mmom2 only for MC or mompar!=0.
   if(is_mc || P.mompar != 0)   b += 2 * nm * sizeof(real);  // mmom0, mmom2
   if(FortranData::btorque) b += nm3 * sizeof(real);         // btorque(3,N,M)
   return b;
}

std::size_t energiesBytes(const Flag& F, const SimulationParameters& P) {
   return (F.do_ene > 0 ? P.M * 7 : static_cast<std::size_t>(1)) * sizeof(real); // energyM
}

// Mirror of GpuHamiltonianCalculations::canUseLatticeConvolution parameter gates:
// convolution only activates for a reduced Hamiltonian (NH==NA) on a full
// Bravais grid, otherwise the run falls back to neighbour lists (no FFT arrays).
bool willUseConvolution(const SimulationParameters& P) {
   if(!P.do_gpu_convolution) return false;
   if(P.N1 == 0 || P.N2 == 0 || P.N3 == 0 || P.NA == 0) return false;
   if(P.N != P.N1 * P.N2 * P.N3 * P.NA) return false;
   if(P.NH != P.NA) return false;
   return true;
}

std::size_t cv6DipoleBytes(const SimulationParameters& P) {
   if(!FortranData::gpu_dipole_mode || *FortranData::gpu_dipole_mode == 0) return 0;
   const int mode = *FortranData::gpu_dipole_mode;
   if(mode != 1 && mode != 2) throw std::runtime_error("unknown GPU dipole mode before device allocation");
#if defined(HIP_V)
   // CUDA fp32 OPEN_FFT has its finite-oracle, production-E2E, and memcheck
   // evidence.  HIP has none on this project host, so keep that backend
   // explicitly closed until it satisfies the identical acceptance matrix.
   if(mode == 2 && sizeof(real) != sizeof(double)) {
      throw std::runtime_error("OPEN_FFT fp32 is enabled for accepted CUDA only; HIP fp32 requires its own oracle and sanitizer acceptance");
   }
#endif
   if(mode == 2 && P.gpu_dipole_tol != 1.0e-10) {
      throw std::runtime_error("OPEN_FFT rejects Ewald tolerance overrides before device allocation");
   }
   if(!FortranData::pme_num_macro || *FortranData::pme_num_macro == 0 || !FortranData::pme_macro_grid ||
      !FortranData::pme_macro_center || P.NA == 0 || P.M == 0) {
      throw std::runtime_error("GPU dipole mode was requested without a complete GPU macrocell layout");
   }
   GpuDipoleDescriptorInput input{};
   input.atomistic_grid = {P.N1, P.N2, P.N3};
   input.macro_grid = {static_cast<std::size_t>(FortranData::pme_macro_grid[0]),
                       static_cast<std::size_t>(FortranData::pme_macro_grid[1]),
                       static_cast<std::size_t>(FortranData::pme_macro_grid[2])};
   input.basis = static_cast<unsigned int>(P.NA);
   input.ensembles = static_cast<unsigned int>(P.M);
   input.boundaries = {{P.BC1, P.BC2, P.BC3}};
   input.c1 = P.C1;
   input.c2 = P.C2;
   input.c3 = P.C3;
   input.basis_offsets = P.Bas;
   // The preflight owns no device geometry; the same descriptor factory only
   // needs its shape/count contract here. Runtime supplies the device centres.
   input.macro_centers = nullptr;
   input.macro_count = *FortranData::pme_num_macro;
   input.alat = P.alat;
   input.tolerance = P.gpu_dipole_tol;
   GpuDipoleConvolutionDescriptor descriptor{};
   const bool descriptor_ok = mode == 1 ? makeEwald3dFftDipoleDescriptor(input, descriptor) :
                                          makeOpenFftDipoleDescriptor(input, descriptor);
   if(!descriptor_ok) {
      throw std::runtime_error(mode == 1 ? "GPU EWALD3D_FFT descriptor is invalid before device allocation" :
                                          "GPU OPEN_FFT descriptor is invalid before device allocation; it cannot fall back to periodic FFT");
   }
   const std::size_t convolution = GpuDipoleConvolution::estimateBytes(descriptor);
   const std::size_t macroCount = static_cast<std::size_t>(*FortranData::pme_num_macro);
   if(macroCount > std::numeric_limits<std::size_t>::max() / 3 / P.M ||
      3 * macroCount * P.M > std::numeric_limits<std::size_t>::max() / sizeof(real))
      throw std::runtime_error("GPU dipole macro-moment memory estimate overflowed");
   const std::size_t macroMoments = 3 * macroCount * P.M * sizeof(real);
   if(convolution == 0 || macroMoments > std::numeric_limits<std::size_t>::max() - convolution)
      throw std::runtime_error(mode == 1 ? "GPU EWALD3D_FFT memory estimate overflowed or failed" :
                                           "GPU OPEN_FFT memory estimate overflowed or failed");
   return convolution + macroMoments;
}

// Sum every device allocation the run will make, compare to free VRAM, and abort
// with a table before the first Allocate if it will not fit. Returns the total.
std::size_t computeAndCheckDeviceBudget(const Flag& F, const SimulationParameters& P, bool is_mc) {
   std::vector<BudgetLine> lines = {
      {"Hamiltonian (Jij/DM/aniso) + ext field", hamiltonianBytes(F, P)},
      {"Lattice streaming arrays",               latticeBytes(F, P, is_mc)},
      {"Depondt integrator + thermfield",        GpuDepondtIntegrator::estimateBytes(P)},
      {"Energy buffers",                         energiesBytes(F, P)},
      {"GPU measurement phase",                  GpuMeasurement::estimateBytes(P.N, P.M)},
      {"GPU thermal snapshot staging",            MeasurementFactory::thermalSnapshotStagingBytes(P.N, P.M, is_mc)},
      {"FFT convolution",                        willUseConvolution(P) ? GpuLatticeConvolutionHamiltonian::estimateBytes(P) : static_cast<std::size_t>(0)},
      {"CV6 dipole FFT, macro moments + staging", cv6DipoleBytes(P)},
      {"Correlations",                           (FortranData::do_gpu_correlations && *FortranData::do_gpu_correlations == 'Y') ? GpuCorrelations::estimateBytes(F, P) : static_cast<std::size_t>(0)},
   };
   std::size_t total = 0;
   for(const auto& l : lines) {
      if(l.bytes > std::numeric_limits<std::size_t>::max() - total) {
         throw std::runtime_error("GPU device-memory budget overflow");
      }
      total += l.bytes;
   }
   if(gpuTestHooks().memSnapshot ||
      (FortranData::gpu_dipole_mode && *FortranData::gpu_dipole_mode != 0) ||
      willUseConvolution(P)) {
      std::printf("Gpu: planned device tensor inventory (full-run preflight scope):\n");
      for(const auto& line : lines)
         std::printf("Gpu:   %-40s %zu B\n", line.name, line.bytes);
      if(willUseConvolution(P)) {
         const std::size_t cells = P.N1 * P.N2 * P.N3;
         const std::size_t spectral = (P.N1 / 2 + 1) * P.N2 * P.N3;
         const std::size_t fieldBatches = 3 * P.NA * P.M;
         const std::size_t kernelBatches = 9 * P.NA * P.NA;
         const auto printAllocation = [](const char* name, std::size_t bytes) {
            std::printf("Gpu:   convolution tensor %-28s %zu B\n", name, bytes);
         };
         printAllocation("field_real", cells * fieldBatches * sizeof(real));
         printAllocation("spin_fft", spectral * fieldBatches * sizeof(GpuFftComplex));
         printAllocation("field_fft", spectral * fieldBatches * sizeof(GpuFftComplex));
         printAllocation("kernel_fft", spectral * kernelBatches * sizeof(GpuFftComplex));
         printAllocation("kernel_real (setup only)", cells * kernelBatches * sizeof(real));
         printAllocation("geometry + interaction_rij",
                         (9 + 3 * P.NA + 3 * P.NA * P.mnn) * sizeof(real));
         const std::size_t staging = GpuLatticeConvolutionHamiltonian::estimateBytes(P) -
                                     GpuLatticeConvolutionHamiltonian::estimateSteadyBytes(P);
         const std::size_t sparse = is_mc ? 0 : convolutionSparseInputsBytes(F, P);
         printConvolutionSparseInputs(F, P, is_mc);
         std::printf("Gpu:   %-40s %zu B\n", "FFT convolution steady-state",
                     GpuLatticeConvolutionHamiltonian::estimateSteadyBytes(P));
         std::printf("Gpu:   %-40s %zu B\n", "releasable convolution staging", staging);
         std::printf("Gpu:   %-40s %zu B\n", "releasable SD sparse pair inputs", sparse);
         const std::size_t saved = staging + sparse;
         std::printf("Gpu:   %-40s %zu B\n", "projected steady-state total",
                     total >= saved ? total - saved : 0);
      }
      std::printf("Gpu:   %-40s %zu B\n", "TOTAL", total);
   }

   std::size_t freeB = 0, totalB = 0;
   const bool haveInfo = (GPU_MEM_GET_INFO(&freeB, &totalB) == GPU_SUCCESS);
   // Test-only deterministic preflight seam.  A real free-memory query is
   // inherently machine-dependent, so acceptance coverage can cap it and
   // prove that the rejection happens before the normal allocation phase.
   // It is intentionally opt-in and has no effect on normal evaluations.
   bool effectiveHaveInfo = haveInfo;
   const auto& testHooks = gpuTestHooks();
   if(testHooks.hasFreeBytes) {
         freeB = static_cast<std::size_t>(testHooks.freeBytes);
         totalB = std::max(totalB, freeB);
         effectiveHaveInfo = true;
   }
   const bool bypass = testHooks.skipBudget;
   const bool overBudget = effectiveHaveInfo && (static_cast<double>(total) > 0.90 * static_cast<double>(freeB));

   if(overBudget && !bypass) {
      std::sort(lines.begin(), lines.end(),
                [](const BudgetLine& a, const BudgetLine& b) { return a.bytes > b.bytes; });
      std::fflush(stdout);
      std::fprintf(stderr, "\n========================================================================\n");
      std::fprintf(stderr, " GPU MEMORY BUDGET: this run will not fit and would abort mid-allocation\n");
      std::fprintf(stderr, "------------------------------------------------------------------------\n");
      std::fprintf(stderr, " Projected device use: %s   (approximate estimate)\n", formatBytes(total).c_str());
      std::fprintf(stderr, " Free / total on GPU:  %.3f GB / %.3f GB\n",
                   static_cast<double>(freeB) / 1e9, static_cast<double>(totalB) / 1e9);
      std::fprintf(stderr, "------------------------------------------------------------------------\n");
      std::fprintf(stderr, " Top consumers:\n");
      for(const auto& l : lines) {
         if(l.bytes == 0) continue;
         std::fprintf(stderr, "   %-40s %s\n", l.name, formatBytes(l.bytes).c_str());
      }
      std::fprintf(stderr, "------------------------------------------------------------------------\n");
      std::fprintf(stderr, " To make it fit:\n");
      std::fprintf(stderr, "   * Rebuild in single precision to roughly halve real-valued arrays.\n");
      if(P.M > 1)
         std::fprintf(stderr, "   * Reduce Mensemble (now %zu); device memory scales with ensembles.\n", P.M);
      std::fprintf(stderr, "   * Reduce the system size (Natom now %zu).\n", P.N);
      std::fprintf(stderr, "   * Set UPPASD_GPU_SKIP_BUDGET=1 to bypass this check (estimate is\n");
      std::fprintf(stderr, "     approximate; the run may still run out).\n");
      std::fprintf(stderr, "========================================================================\n");
      std::fflush(stderr);
      std::exit(EXIT_FAILURE);
   }

   if(effectiveHaveInfo) {
      std::printf("Gpu: projected device use %s of %.3f GB free (%.3f GB total)%s\n",
                  formatBytes(total).c_str(),
                  static_cast<double>(freeB) / 1e9, static_cast<double>(totalB) / 1e9,
                  (overBudget && bypass) ? " [OVER BUDGET - bypassed via UPPASD_GPU_SKIP_BUDGET]" : "");
   } else {
      std::printf("Gpu: projected device use %s (free-memory query unavailable)\n",
                  formatBytes(total).c_str());
   }
   return total;
}

} // namespace

bool GpuSimulation::initiateMatrices(int is_mc) {
    initializeGpuTestHooks();
   runIsMC = (is_mc != 0);
   if(runIsMC && FortranData::gpu_dipole_mode && *FortranData::gpu_dipole_mode != 0) {
      throw std::runtime_error("GPU EWALD3D_FFT is not available with GPU Monte Carlo");
   }
   // Dimensions
   printf("Initiate matrices GPU -1 (is_mc=%d)\n", is_mc);
    long int N = static_cast <long int>( SimParam.N);
    long int NH = static_cast <long int>(SimParam.NH);
    long int M = static_cast <long int>( SimParam.M);
    long int mnn = static_cast <long int>( SimParam.mnn);
    long int mnndm = static_cast <long int>( SimParam.mnndm);

   // Constants initiated?
   if(N == 0 || M == 0 || NH == 0) {
      std::printf("GpuSimulation: constants not initiated!\n");
      std::exit(EXIT_FAILURE);
   }

   // initiate corresponding cpu matrices from Fortran
   initiate_fortran_cpu_matrices();

   // Initiated?
   if(isInitiated) {
      std::printf("GpuSimulation: attempted to initiate already initiated GpuSimulation!\n");
      std::exit(EXIT_FAILURE);
   }

   // Allocate
   // M1: project the full-run device footprint and abort here (before the first
   // Allocate) if it will not fit. Stored for the release()-time self-check.
   try {
      estimatedDeviceBytes = computeAndCheckDeviceBudget(Flags, SimParam, runIsMC);
   } catch(...) {
      throw;
   }



    gpuHamiltonian.aHam.Allocate(N);  
     if(Flags.do_jtensor != 0) {
        std::printf("\n GPU: jTensor has been initialized \n");
        gpuHamiltonian.j_tensor.Allocate(NH, static_cast <long int>(3), static_cast <long int>(3), mnn);
        gpuHamiltonian.nlist.Allocate(mnn, N);
        gpuHamiltonian.nlistsize.Allocate(NH);

    }
    else {
        
        gpuHamiltonian.ncoup.Allocate(NH, mnn);            
        gpuHamiltonian.nlist.Allocate(N, mnn);
        gpuHamiltonian.nlistsize.Allocate(NH);



        if(Flags.do_dm != 0) {
            gpuHamiltonian.dmvect.Allocate( static_cast <long int>(3), mnndm, NH);     
            gpuHamiltonian.dmlist.Allocate(mnndm, N);
            gpuHamiltonian.dmlistsize.Allocate(NH);

        }
    }


    if(Flags.do_aniso != 0) {
        gpuHamiltonian.kaniso.Allocate( static_cast <long int>(2), N);;
        gpuHamiltonian.eaniso.Allocate( static_cast <long int>(3), N);;
        gpuHamiltonian.taniso.Allocate(N);;
        gpuHamiltonian.sb.Allocate(N);

    }
    gpuHamiltonian.extfield.Allocate( static_cast <long int>(3), N, M);
    if(!cpuHamiltonian.macro_cell_index.empty()) {
        gpuHamiltonian.macro_cell_index.Allocate(N);
        gpuHamiltonian.macro_nlistsize.Allocate(cpuHamiltonian.macro_nlistsize.size());
        gpuHamiltonian.macro_center.Allocate(3, cpuHamiltonian.macro_nlistsize.size());
        gpuHamiltonian.macro_min_coord.Allocate(3, cpuHamiltonian.macro_nlistsize.size());
        gpuHamiltonian.macro_max_coord.Allocate(3, cpuHamiltonian.macro_nlistsize.size());
    }
    gpuLattice.beff.Allocate( static_cast <long int>(3), N, M);
    gpuLattice.b2eff.Allocate( static_cast <long int>(3), N, M);
    // M2: eneff is written by Heisge but read only by MC; for SD without aniso it
    // equals beff bit-for-bit, so alias it (no separate buffer) instead of allocating.
    eneffAliased = (!runIsMC && Flags.do_aniso == 0);
    if(eneffAliased) {
        gpuLattice.eneff = gpuLattice.beff;   // shallow: shares beff's device buffer
    } else {
        gpuLattice.eneff.Allocate( static_cast <long int>(3), N, M);
    }
    //gpuLattice.energy.Allocate(1);
    gpuLattice.emomM.Allocate( static_cast <long int>(3), N, M);
    gpuLattice.emom.Allocate( static_cast <long int>(3), N, M);
    gpuLattice.emom2.Allocate( static_cast <long int>(3), N, M);
    gpuLattice.mmom.Allocate(N, M);
    // M2: mmom0/mmom2 are used only by MC (moms) and the mompar!=0 MomentUpdater.
    const bool needMomExtra = runIsMC || (SimParam.mompar != 0);
    if(needMomExtra) {
        gpuLattice.mmom0.Allocate(N, M);
        gpuLattice.mmom2.Allocate(N, M);
    }
    gpuLattice.mmomi.Allocate(N, M);
    //gpuLattice.ipTemp_array.Allocate(N);

    if(!eneffAliased) gpuLattice.eneff.zeros();

    if(Flags.do_ene > 0) {
        //gpuEnergies.totalM.Allocate(M);
        //gpuEnergies.exchM.Allocate(M);
        //gpuEnergies.aniM.Allocate(M);
        //gpuEnergies.dmM.Allocate(M);
        //gpuEnergies.extM.Allocate(M);
        //gpuEnergies.tensorM.Allocate(M);
        gpuEnergies.energyM.Allocate(M, static_cast <long int>(7));

    }
    else{ 
        //gpuEnergies.totalM.Allocate(1);
        //gpuEnergies.exchM.Allocate(1);
        //gpuEnergies.aniM.Allocate(1);
        //gpuEnergies.dmM.Allocate(1);
        //gpuEnergies.extM.Allocate(1);
        //gpuEnergies.tensorM.Allocate(1);
        gpuEnergies.energyM.Allocate(1, 1);
    }

        //gpuEnergies.totalM.zeros();
       // gpuEnergies.exchM.zeros();
       // gpuEnergies.aniM.zeros();
        //gpuEnergies.dmM.zeros();
        //gpuEnergies.extM.zeros();
        //gpuEnergies.tensorM.zeros();
        gpuEnergies.energyM.zeros();



    //gpuLattice.temperature.initiate(N); //is initiated if we run SD or MC simulation inside corresponding classes where they are requires
    if(FortranData::btorque) {gpuLattice.btorque.Allocate(static_cast <long int>(3), N, M);}
    //e.Allocate( static_cast <long int>(3), N, M);} 

   /* if (Flags.do_mphase_now != 0){
        if (Flags.do_avrg !=0){
            gpuMeasurables.mavg_buff.Allocate(N, M);
            //gpuMeasurables.eavg_buff.Allocate(N, M);
        }
        if (Flags.do_cumu !=0){
            gpuMeasurables.mcumu_buff.Allocate(N, M);
            //gpuMeasurables.ecumu_buff.Allocate(N, M); 
        }
    }*/

   // Did we get the memory?
    if(gpuHasNoData()){
      release();
      // Check for error
      const char* err = GPU_GET_ERROR_STRING(GPU_GET_LAST_ERROR());
      std::fprintf(stderr, "Gpu: Failed to allocate memory: %s\n", err);
      return false;
   }

   // Flag that we're initiated
   isInitiated = true;
   isFreed = false;
   // Initiate data
   copyFromFortran();
   // Post-init report (V3 part 2): what initiateMatrices actually placed on device.
   {
      std::size_t freeB = 0, totalB = 0;
      const int64_t allocated = TensorMemoryTracker::current_device();
      if(GPU_MEM_GET_INFO(&freeB, &totalB) == GPU_SUCCESS)
         std::printf("Gpu: device base inventory after init: %lld B; %.3f GB free / %.3f GB total\n",
                     static_cast<long long>(allocated),
                     static_cast<double>(freeB) / 1e9, static_cast<double>(totalB) / 1e9);
   }
   return true;
}

bool GpuSimulation::gpuHasNoData(){
    bool check = (  gpuHamiltonian.aHam.empty() ||                             
                    (gpuHamiltonian.ncoup.empty() && (FortranData::j_tensor == nullptr))||            
                    gpuHamiltonian.nlist.empty() || 
                    gpuHamiltonian.nlistsize.empty() ||
                    (gpuHamiltonian.dmvect.empty() && (FortranData::dmvect != nullptr)) ||
                    (gpuHamiltonian.dmlist.empty() && (FortranData::dmlist != nullptr)) ||    
                    (gpuHamiltonian.dmlistsize.empty() && (FortranData::dmlistsize != nullptr)) ||    
                    (gpuHamiltonian.j_tensor.empty() && (FortranData::j_tensor != nullptr)) ||     
                    (gpuHamiltonian.kaniso.empty() && (FortranData::kaniso != nullptr)) ||     
                    (gpuHamiltonian.eaniso.empty() && (FortranData::eaniso != nullptr)) ||     
                    (gpuHamiltonian.taniso.empty() && (FortranData::taniso != nullptr)) ||     
                    (gpuHamiltonian.sb.empty() && (FortranData::sb != nullptr)) ||     
                    gpuHamiltonian.extfield.empty() || 
                    gpuLattice.beff.empty() || 
                    gpuLattice.b2eff.empty() ||
                    gpuLattice.eneff.empty() ||
                    //gpuLattice.energy.empty() ||
                    gpuLattice.emomM.empty() || 
                    gpuLattice.emom.empty() || 
                    gpuLattice.emom2.empty() || 
                    gpuLattice.mmom.empty() || 
                    (gpuLattice.mmom0.empty() && (runIsMC || SimParam.mompar != 0)) || 
                    (gpuLattice.mmom2.empty() && (runIsMC || SimParam.mompar != 0)) || 
                    gpuLattice.mmomi.empty() ||
                   // gpuLattice.ipTemp.empty()||
                    (gpuLattice.btorque.empty()&& (FortranData::btorque != nullptr)));
    //TODO: add measurables
    return check;
}

void GpuSimulation::release() {
    if(isInitiated && !isFreed)
    isInitiated = false;
    isFreed = true;
    gpuHamiltonian.neighbourListsPrepared = false;
    gpuHamiltonian.aHam.Free();
         
    if(!gpuHamiltonian.nlist.empty()) gpuHamiltonian.nlist.Free();
    if(!gpuHamiltonian.nlistsize.empty()) gpuHamiltonian.nlistsize.Free();

    gpuEnergies.energyM.Free();
    //gpuEnergies.totalM.Free();
    //gpuEnergies.extM.Free();
    //gpuEnergies.tensorM.Free();
    //gpuEnergies.exchM.Free();
    //gpuEnergies.dmM.Free();
    //gpuEnergies.aniM.Free();

    if(Flags.do_jtensor != 0) {
        if(!gpuHamiltonian.j_tensor.empty()) gpuHamiltonian.j_tensor.Free();
    }
    else {
        if(!gpuHamiltonian.ncoup.empty()) gpuHamiltonian.ncoup.Free();

        if(Flags.do_dm != 0) { 
            if(!gpuHamiltonian.dmvect.empty()) gpuHamiltonian.dmvect.Free();
            if(!gpuHamiltonian.dmlist.empty()) gpuHamiltonian.dmlist.Free();
            if(!gpuHamiltonian.dmlistsize.empty()) gpuHamiltonian.dmlistsize.Free();

        }
    }

    
    if(Flags.do_aniso != 0) {
        gpuHamiltonian.kaniso.Free();    
        gpuHamiltonian.eaniso.Free();     
        gpuHamiltonian.taniso.Free(); 
        gpuHamiltonian.sb.Free();

    }   
     
    gpuHamiltonian.extfield.Free();
    gpuHamiltonian.macro_cell_index.Free();
    gpuHamiltonian.macro_nlistsize.Free();
    gpuHamiltonian.macro_center.Free();
    gpuHamiltonian.macro_min_coord.Free();
    gpuHamiltonian.macro_max_coord.Free();
    gpuLattice.beff.Free();  
    gpuLattice.b2eff.Free();   
    if(eneffAliased) { gpuLattice.eneff = GpuTensor<real, 3>{}; eneffAliased = false; }
    else            { gpuLattice.eneff.Free(); }
    //gpuLattice.energy.Free();
    gpuLattice.emomM.Free();  
    gpuLattice.emom.Free();  
    gpuLattice.emom2.Free();   
    gpuLattice.mmom.Free();  
    if(!gpuLattice.mmom0.empty()) gpuLattice.mmom0.Free();
    if(!gpuLattice.mmom2.empty()) gpuLattice.mmom2.Free();
    gpuLattice.mmomi.Free();
   // gpuLattice.ipTemp.Free();
     if(FortranData::btorque) {gpuLattice.btorque.Free();  }

    

   // gpuMeasurables.mavg_buff.Free();  
   // gpuMeasurables.mcumu_buff.Free();  
  
    if(FortranData::gpu_dipole_mode && *FortranData::gpu_dipole_mode == 2) {
      std::printf("Gpu: OPEN_FFT release device inventory: %lld B.\n",
                  static_cast<long long>(TensorMemoryTracker::current_device()));
    }
    TensorMemoryTracker::printResults();
    // The tracker peak covers every phase-specific allocation made over the
    // process lifetime; print its scope explicitly rather than comparing it
    // to an unrelated single-component diagnostic.
    if(estimatedDeviceBytes > 0) {
      const int64_t peak = TensorMemoryTracker::peak_device();
      if(peak > 0) {
         const double est = static_cast<double>(estimatedDeviceBytes);
         const double pk  = static_cast<double>(peak);
         std::printf("Gpu: full-run planned device inventory %zu B vs TensorMemoryTracker process peak %lld B (estimate %+.1f%%).\n",
                     estimatedDeviceBytes, static_cast<long long>(peak), 100.0 * (est - pk) / pk);
      }
    }
    // TensorMemoryTracker::saveToFile();
    TensorDataMovementTracker::printResults();
}

void GpuSimulation::copyFromFortran() {
   if(isInitiated) {
   //printf("HERE - 5\n");

    gpuHamiltonian.neighbourListsPrepared = false;

    gpuHamiltonian.aHam.copy_sync(cpuHamiltonian.aHam);
    if(Flags.do_jtensor != 0) {
        cpuHamiltonian.j_tensor.tensor_exchange_copy_to(gpuHamiltonian.j_tensor);
        gpuHamiltonian.nlist.copy_sync(cpuHamiltonian.nlist);  
        gpuHamiltonian.nlistsize.copy_sync(cpuHamiltonian.nlistsize);         
    }
    else {
        cpuHamiltonian.ncoup.transposed_copy_to(gpuHamiltonian.ncoup);
        cpuHamiltonian.nlist.transposed_copy_to(gpuHamiltonian.nlist);
        gpuHamiltonian.nlistsize.copy_sync(cpuHamiltonian.nlistsize);
        if(Flags.do_dm != 0) {
            gpuHamiltonian.dmvect.copy_sync(cpuHamiltonian.dmvect);  
            gpuHamiltonian.dmlist.copy_sync(cpuHamiltonian.dmlist);     
            gpuHamiltonian.dmlistsize.copy_sync(cpuHamiltonian.dmlistsize);  }
    }

    if(Flags.do_aniso != 0) {
        gpuHamiltonian.kaniso.copy_sync(cpuHamiltonian.kaniso);    
        gpuHamiltonian.eaniso.copy_sync(cpuHamiltonian.eaniso);     
        gpuHamiltonian.taniso.copy_sync(cpuHamiltonian.taniso);  
        gpuHamiltonian.sb.copy_sync(cpuHamiltonian.sb);  }     
    gpuHamiltonian.extfield.copy_sync(cpuHamiltonian.extfield);
    if(!gpuHamiltonian.macro_cell_index.empty()) {
        gpuHamiltonian.macro_cell_index.copy_sync(cpuHamiltonian.macro_cell_index);
        gpuHamiltonian.macro_nlistsize.copy_sync(cpuHamiltonian.macro_nlistsize);
        gpuHamiltonian.macro_center.copy_sync(cpuHamiltonian.macro_center);
        gpuHamiltonian.macro_min_coord.copy_sync(cpuHamiltonian.macro_min_coord);
        gpuHamiltonian.macro_max_coord.copy_sync(cpuHamiltonian.macro_max_coord);
    }
   // printf("HERE - 6\n");
    gpuLattice.beff.copy_sync(cpuLattice.beff);  
    gpuLattice.b2eff.copy_sync(cpuLattice.b2eff);   
    gpuLattice.emomM.copy_sync(cpuLattice.emomM);
    //printf("HERE - 7\n");  
    gpuLattice.emom.copy_sync(cpuLattice.emom);  
    gpuLattice.emom2.copy_sync(cpuLattice.emom2);   
    gpuLattice.mmom.copy_sync(cpuLattice.mmom);    
    //printf("HERE - 8\n");  
    if(!gpuLattice.mmom0.empty()) gpuLattice.mmom0.copy_sync(cpuLattice.mmom0);
    if(!gpuLattice.mmom2.empty()) gpuLattice.mmom2.copy_sync(cpuLattice.mmom2);
    gpuLattice.mmomi.copy_sync(cpuLattice.mmomi);  
    //printf("HERE - 9\n");
   // gpuLattice.ipTemp.copy_sync(cpuLattice.ipTemp);
   // printf("HERE - 10\n");
    if(FortranData::btorque) {gpuLattice.btorque.copy_sync(cpuLattice.btorque); } 

   // gpuMeasurables.mavg_buff.copy_sync(cpuMeasurables.mavg_buff);  
   // gpuMeasurables.mcumu_buff.copy_sync(cpuMeasurables.mcumu_buff);
   }
}
void GpuSimulation::copyToFortran() {
   if(isInitiated) {
   // printf("COPIED\n");
    cpuLattice.beff.copy_sync(gpuLattice.beff);  
    cpuLattice.b2eff.copy_sync(gpuLattice.b2eff);   
    cpuLattice.emomM.copy_sync(gpuLattice.emomM);  
    cpuLattice.emom.copy_sync(gpuLattice.emom);  
    cpuLattice.emom2.copy_sync(gpuLattice.emom2);   
    cpuLattice.mmom.copy_sync(gpuLattice.mmom);  
    if(!gpuLattice.mmom0.empty()) cpuLattice.mmom0.copy_sync(gpuLattice.mmom0);
    if(!gpuLattice.mmom2.empty()) cpuLattice.mmom2.copy_sync(gpuLattice.mmom2);
    cpuLattice.mmomi.copy_sync(gpuLattice.mmomi);
    // cpuLattice owns precision-converted staging in SINGLE_PREC builds.
    // Convert results back into the double-precision Fortran buffers.
    cpuLattice.beff.copy_to(FortranData::beff);
    cpuLattice.b2eff.copy_to(FortranData::b2eff);
    cpuLattice.emomM.copy_to(FortranData::emomM);
    cpuLattice.emom.copy_to(FortranData::emom);
    cpuLattice.emom2.copy_to(FortranData::emom2);
    cpuLattice.mmom.copy_to(FortranData::mmom);
    if(!gpuLattice.mmom0.empty()) cpuLattice.mmom0.copy_to(FortranData::mmom0);
    if(!gpuLattice.mmom2.empty()) cpuLattice.mmom2.copy_to(FortranData::mmom2);
    cpuLattice.mmomi.copy_to(FortranData::mmomi);
    if(FortranData::btorque) {
        cpuLattice.btorque.copy_to(FortranData::btorque);
    }
   // gpuMeasurables.mavg_buff.copy_sync(cpuMeasurables.mavg_buff);
    //gpuMeasurables.mcumu_buff.copy_sync(cpuMeasurables.mcumu_buff);
   }
}


void GpuSimulation::gpuRunSimulation(const int whichsim, const int whichphase, const char bf){
printf("current type %i\n", whichsim);
    if(whichsim == 0){
        GpuSDSimulation GpuSD;
        if(whichphase == 0) {
            GpuSD.SDiphase(*this);
            copyToFortran();
        }
        else if(whichphase == 1) {
            // initiateMatrices() has just created this GPU session and copied the
            // current Fortran state.  Do not upload it again here: in particular,
            // the full neighbour list is immutable during a phase and can be very
            // large for long-ranged Hamiltonians.
            GpuSD.SDmphase(*this);
        }
        else {printf("Wrong phase! 0 - initial, 1 - measurement");}
    }
    else if(whichsim == 1){
         GpuMCSimulation GpuMC;//TODO

        if(whichphase == 0) {
            if(bf == 'Y') GpuMC.MCiphase_bf(*this);
            else GpuMC.MCiphase(*this);
            copyToFortran();
        }
        else if(whichphase == 1) {
            if(bf == 'Y') GpuMC.MCmphase_bf(*this);
            else GpuMC.MCmphase(*this);
        }
        else {printf("Wrong phase! 0 - initial, 1 - measurement");}
    }
    else {printf("Wrong simulation type! 0 - SD, 1 - MC; current type %i\n", whichsim);}
    //release();
}
