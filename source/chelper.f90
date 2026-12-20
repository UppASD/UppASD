!------------CHELPER-------------!
!> @author
!> Niklas Fejes
!>
!> @brief
!> Helper for c code
!--------------------------------!
module Chelper
   use iso_c_binding
   use InputData
   use SimulationData,   only : rstep, mstep, lambda1
   use MomentData,       only : emomM, emom, mmom, mmom0, mmom2, emom2, mmomi
   use ChemicalData,     only : asite_ch, achem_ch,atype_ch
   !use AutoCorrelation
   use AutoCorrelation
   use MicroWaveField,   only : mwffield
   use Constants,        only : gama, mub, k_bolt, mry
   use HamiltonianData,  only : ham

   use prn_averages,  only : avrg_buff, avrg_step, avrgm2cum, avrgm4cum, avrgmcum, &
        binderc, calc_and_print_cumulant, cumu_buff, cumu_step, do_avrg, do_cumu, do_cumu_proj, do_proj_avrg, do_projch_avrg, &
        mavg, mavg_buff, mavg2_buff, mavg4_buff, mavg_buff_proj, mavg2_buff_proj, &
        mavg4_buff_proj
   use prn_topology,     only : skyno, skyno_step, skyno_buff
   use Gradients,        only : dxyz_vec, dxyz_atom, dxyz_list
   use Energy,           only : eavg_buff, eavg2_buff, eavg4_buff, eavrg_step, eavrg_buff, calc_energy
   use prn_trajectories, only : do_tottraj, ntraj, tottraj_buff, tottraj_step, &
        traj_step, traj_buff, traj_atom, mmomb, mmomb_traj, emomb, emomb_traj
   !use Temperature,      only : temp_array, iptemp_array
   use Temperature
   use Spinicedata,      only : vert_ice_coord
   use Fielddata,        only : thermal_field, beff, beff1, beff3,  b2eff, external_field, time_external_field
   use Systemdata,       only : coord, atype

   use Measurements,     only : measure, do_measurements, flush_measurements, calc_mavrg
   use UpdateMoments,    only : moment_update

   use Correlation
   use Correlation_core
   use Correlation_Print
   use Correlation_type
   use Omegas
   use Qvectors
   use Correlation_utils
   use ChemicalData, only : achtype
   use MetaTypes
   use macrocells


   use prn_cudameasurements,   only :  print_observable, print_trajectory

   implicit none

   interface
      subroutine FortranData_setFlags(do_dm, do_jtensor, do_anisotropy, do_avrg, do_proj_avrg, do_projch_avrg, &
            do_cumu, do_cumu_proj, plotenergy, do_autocorr, do_tottraj, ntraj, do_gpu_measurements, skyno, &
            do_sc, do_gpu_correlations, do_gpu_timings, real_time_measure, do_sc_proj, do_sc_projch, do_ralloy) &
            bind(C, name="fortrandata_setflags_")
         import :: c_int, c_char
         integer(c_int), intent(inout) :: do_dm, do_jtensor, do_anisotropy
         character(c_char), intent(inout) :: do_avrg, do_proj_avrg, do_projch_avrg
         character(c_char), intent(inout) :: do_cumu, do_cumu_proj
         integer(c_int), intent(inout) :: plotenergy
         character(c_char), intent(inout) :: do_autocorr, do_tottraj
         integer(c_int), intent(inout) :: ntraj
         character(c_char), intent(inout) :: do_gpu_measurements, skyno, do_sc, do_gpu_correlations, do_gpu_timings
         character(c_char), intent(inout) :: real_time_measure, do_sc_proj, do_sc_projch
         integer(c_int), intent(inout) :: do_ralloy
      end subroutine FortranData_setFlags

      subroutine FortranData_setCorrOptions(sc_filter, nser, sc_static_total, sc_transform, nwc, w_idx, m_k_tot) &
            bind(C, name="fortrandata_setcorroptions_")
         import :: c_int, c_char, c_double
         integer(c_int), intent(inout) :: sc_filter, nser, nwc
         integer(c_int), intent(inout) :: w_idx(*)
         character(c_char), intent(inout) :: sc_static_total, sc_transform
         real(c_double), intent(inout) :: m_k_tot(*)
      end subroutine FortranData_setCorrOptions

      subroutine FortranData_setConstants(stt, SDEalgh, rstep, nstep, Natom, Mensemble, max_no_neigh, &
            delta_t, gamma, k_bolt, mub, mplambda1, binderc, mavg, mompar, initexc, max_no_dmneigh, nHam, &
            Temp, ipmcnphase, mcnstep, ipnphase, avrg_step, avrg_buff, cumu_step, cumu_buff, ene_step, ene_buff, &
            tottraj_step, tottraj_buff, skyno_step, skyno_buff, nq, sc_window_fun, nw, sc_sep, sc_step, &
            sc_max_nstep, nspinwait, ac_step, ac_buff, nt, Nchmax, mry, NA, Natom_full) &
            bind(C, name="fortrandata_setconstants_")
         import :: c_int, c_char, c_double
         character(c_char), intent(in) :: stt
         character(c_char), intent(inout) :: initexc
         integer(c_int), intent(inout) :: SDEalgh, rstep, nstep, Natom, Mensemble, max_no_neigh
         real(c_double), intent(inout) :: delta_t, gamma, k_bolt, mub, mplambda1, binderc, mavg
         integer(c_int), intent(inout) :: mompar, max_no_dmneigh, nHam
         real(c_double), intent(inout) :: Temp
         integer(c_int), intent(inout) :: ipmcnphase, mcnstep, ipnphase, avrg_step, avrg_buff, cumu_step, cumu_buff
         integer(c_int), intent(inout) :: ene_step, ene_buff, tottraj_step, tottraj_buff, skyno_step, skyno_buff
         integer(c_int), intent(inout) :: nq, sc_window_fun, nw, sc_sep, sc_step, sc_max_nstep, nspinwait
         integer(c_int), intent(inout) :: ac_step, ac_buff, nt, Nchmax, NA, Natom_full
         real(c_double), intent(inout) :: mry
      end subroutine FortranData_setConstants

      subroutine FortranData_setHamiltonian(ncoup, nlist, nlistsize, dmvect, dmlist, dmlistsize, kaniso, &
            eaniso, taniso, sb, j_tensor, aHam, external_field, btorque, Temp_array, ipTemp, ipmcnstep, &
            ipTemp_array, ipnstep, ipdelta_t, iplambda1) bind(C, name="fortrandata_sethamiltonian_")
         import :: c_int, c_double
         real(c_double), intent(inout) :: ncoup(*), dmvect(*), kaniso(*), eaniso(*), sb(*), j_tensor(*)
         integer(c_int), intent(inout) :: nlist(*), nlistsize(*), dmlist(*), dmlistsize(*), taniso(*), aHam(*)
         real(c_double), intent(inout) :: external_field(*), btorque(*), Temp_array(*), ipTemp(*)
         integer(c_int), intent(inout) :: ipmcnstep(*)
         real(c_double), intent(inout) :: ipTemp_array(*), ipdelta_t(*), iplambda1(*)
         integer(c_int), intent(inout) :: ipnstep(*)
      end subroutine FortranData_setHamiltonian

      subroutine FortranData_setLattice(beff, b2eff, emomM, emom, emom2, mmom, mmom0, mmom2, mmomi, &
            dxyz_vec, dxyz_atom, dxyz_list, atype) bind(C, name="fortrandata_setlattice_")
         import :: c_int, c_double
         real(c_double), intent(inout) :: beff(*), b2eff(*), emomM(*), emom(*), emom2(*)
         real(c_double), intent(inout) :: mmom(*), mmom0(*), mmom2(*), mmomi(*), dxyz_vec(*)
         integer(c_int), intent(inout) :: dxyz_atom(*), dxyz_list(*), atype(*)
      end subroutine FortranData_setLattice

      subroutine FortranData_setMeasurables(mavg_buff, mavg2_buff, mavg4_buff, mavg_buff_proj, mavg2_buff_proj, &
            mavg4_buff_proj, binderc, avrgmcum, avrgm2cum, avrgm4cum, eavg_buff, eavg2_buff, traj_step, &
            traj_buff, traj_atom, mmomb, mmomb_traj, emomb, emomb_traj, spinwaitt, spinwait, indxb_ac, &
            autocorr_buff, achem_ch, asite_ch) bind(C, name="fortrandata_setmeasurables_")
         import :: c_int, c_double
         real(c_double), intent(inout) :: mavg_buff(*), mavg2_buff(*), mavg4_buff(*), mavg_buff_proj(*)
         real(c_double), intent(inout) :: mavg2_buff_proj(*), mavg4_buff_proj(*)
         real(c_double), intent(inout) :: binderc, avrgmcum, avrgm2cum, avrgm4cum
         real(c_double), intent(inout) :: eavg_buff(*), eavg2_buff(*), mmomb(*), mmomb_traj(*), emomb(*)
         real(c_double), intent(inout) :: emomb_traj(*), spinwait(*), indxb_ac(*), autocorr_buff(*)
         integer(c_int), intent(inout) :: traj_step(*), traj_buff(*), traj_atom(*), spinwaitt(*), achem_ch(*), asite_ch(*)
      end subroutine FortranData_setMeasurables

      subroutine FortranData_setInputData(gpu_mode, gpu_rng, gpu_rng_seed) &
            bind(C, name="fortrandata_setinputdata_")
         import :: c_int
         integer(c_int), intent(inout) :: gpu_mode, gpu_rng, gpu_rng_seed
      end subroutine FortranData_setInputData

         subroutine FortranData_setCorrelations(q, r_mid, coord, w, m_k, m_kw, m_kt, deltat_corr, scstep_arr, sc_nsamp, sc_tidx,&
               atype, achtype, m_k_proj, m_k_projch, m_kt_proj, m_kt_projch, m_kw_proj, m_kw_projch) &
                bind(C, name="fortrandata_setcorrelations_")
         import :: c_double, c_int
         real(c_double)    :: q(*)
         real(c_double)    :: r_mid(*)
         real(c_double)    :: coord(*)
         real(c_double)    :: w(*)
         complex(c_double) :: m_k(*)
         complex(c_double) :: m_kw(*)
         complex(c_double) :: m_kt(*)
         complex(c_double) :: m_k_proj(*)
         complex(c_double) :: m_kw_proj(*)
         complex(c_double) :: m_kt_proj(*)
         complex(c_double) :: m_k_projch(*)
         complex(c_double) :: m_kw_projch(*)
         complex(c_double) :: m_kt_projch(*)
         real(c_double)    :: deltat_corr(*)
         real(c_double)    :: scstep_arr(*)
         integer(c_int), intent(inout) :: sc_nsamp
         integer(c_int), intent(inout) :: sc_tidx
         integer(c_int), intent(inout) :: atype(*)
         integer(c_int), intent(inout) :: achtype(*)
      end subroutine FortranData_setCorrelations

      subroutine FortranData_setGpuGeometry(N1, N2, N3, NA, BC1, BC2, BC3, C1, C2, C3, Bas, alat, do_gpu_convolution) &
               bind(C, name="fortrandata_setgpugeometry_")
         import :: c_int, c_char, c_double
         integer(c_int), intent(inout) :: N1
         integer(c_int), intent(inout) :: N2
         integer(c_int), intent(inout) :: N3
         integer(c_int), intent(inout) :: NA
         character(c_char), intent(inout) :: BC1
         character(c_char), intent(inout) :: BC2
         character(c_char), intent(inout) :: BC3
         real(c_double), intent(inout) :: C1(*)
         real(c_double), intent(inout) :: C2(*)
         real(c_double), intent(inout) :: C3(*)
         real(c_double), intent(inout) :: Bas(*)
         real(c_double), intent(inout) :: alat
         character(c_char), intent(inout) :: do_gpu_convolution
      end subroutine FortranData_setGpuGeometry

      subroutine FortranData_setGpuDipole(mode, surface, alpha, rcut, tol, mesh) &
               bind(C, name="fortrandata_setgpudipole_")
         import :: c_int, c_double
         integer(c_int), intent(inout) :: mode, surface
         real(c_double), intent(inout) :: alpha, rcut, tol
         integer(c_int), intent(inout) :: mesh(*)
      end subroutine FortranData_setGpuDipole

      subroutine FortranData_setMacrocell(do_dip, Num_macro, block_x, block_y, block_z, cell_index, macro_nlistsize, &
            macro_center, macro_min_coord, macro_max_coord) &
               bind(C, name="fortrandata_setmacrocell_")
         import :: c_int, c_double
         integer(c_int), intent(inout) :: do_dip, Num_macro, block_x, block_y, block_z
         integer(c_int), intent(inout) :: cell_index(*), macro_nlistsize(*)
         real(c_double), intent(inout) :: macro_center(*), macro_min_coord(*), macro_max_coord(*)
      end subroutine FortranData_setMacrocell

      subroutine FortranData_clearMacrocell() bind(C, name="fortrandata_clearmacell_")
      end subroutine FortranData_clearMacrocell

      subroutine FortranData_setPmeMacrocell(Num_macro, macro_grid, cell_index, macro_nlistsize, &
            macro_center, macro_min_coord, macro_max_coord) bind(C, name="fortrandata_setpmemacrocell_")
         import :: c_int, c_double
         integer(c_int), intent(inout) :: Num_macro, macro_grid(*)
         integer(c_int), intent(inout) :: cell_index(*), macro_nlistsize(*)
         real(c_double), intent(inout) :: macro_center(*), macro_min_coord(*), macro_max_coord(*)
      end subroutine FortranData_setPmeMacrocell

      subroutine FortranData_clearPmeMacrocell() bind(C, name="fortrandata_clearpmemacrocell_")
      end subroutine FortranData_clearPmeMacrocell

   end interface


   private

   public :: fortran_do_measurements,fortran_measure,fortran_measure_moment,        &
      fortran_moment_update,fortran_flush_measurements,FortranData_Initiate,        &
      fortran_calc_simulation_status_variables, fortran_print_measurables,          &
      fortran_print_correlations, fortran_measure_correlations,                     &
      fortran_measure_rest, fortran_do_correlations, fortran_validate_gpu_measurement_outputs, &
      fortran_gpu_thermal_snapshot_requested

contains

   ! Reject Hamiltonian terms which are currently omitted by GPU field/energy
   ! kernels. Called by the common GPU initializer for both SD and MC paths.
   subroutine fortran_validate_gpu_hamiltonian() bind(C, name="fortran_validate_gpu_hamiltonian")
      implicit none
      character(len=24), dimension(11) :: term_name
      logical, dimension(11) :: term_enabled
      character(len=256) :: refusal_list
      integer :: i

      ! Keep these entries aligned with the do_* fields audited in
      ! tests/gpu_regression/test_gpu_refusal_audit.py. GPU-supported flags are
      ! explicitly allowlisted there; all remaining CPU Hamiltonian terms are
      ! refused here before GPU setup.
      term_name = [character(len=24) :: 'PD', 'BQ', 'BIQDM', 'SA', 'CHIRALITY', &
         'RING', 'FOURX', 'LEGACY_DIP', 'CPU_EWALD', 'LSF', 'INDUCED_MOMENTS']
      term_enabled = [ham_inp%do_pd==1, ham_inp%do_bq==1, ham_inp%do_biqdm==1, &
         ham_inp%do_sa==1, ham_inp%do_chir==1, ham_inp%do_ring==1, &
         ham_inp%do_fourx==1, ham_inp%do_dip>0, ham_inp%do_ewald=='Y', &
         do_lsf=='Y', ind_mom_flag=='Y']
      refusal_list=''
      do i=1,size(term_name)
         if (term_enabled(i)) then
            if (len_trim(refusal_list)>0) refusal_list=trim(refusal_list)//', '
            refusal_list=trim(refusal_list)//trim(term_name(i))
         endif
      enddo
      if (len_trim(refusal_list)>0) then
         write(*,'(1x,3a)') 'ERROR: GPU runs do not support active Hamiltonian terms: ', &
            trim(refusal_list), '.'
         error stop 'Unsupported Hamiltonian term requested on GPU'
      endif
   end subroutine fortran_validate_gpu_hamiltonian

   ! Thermal-field and internal-field files still use arrays not fully
   ! represented in every GPU backend. Refuse them for every GPU mode; total
   ! field, torque, and Larmor outputs use per-step GPU snapshots instead.
   subroutine fortran_validate_gpu_measurement_outputs() bind(C, name="fortran_validate_gpu_measurement_outputs")
      use prn_fields, only : do_thermfield, do_prn_binteff
      implicit none

      if (do_gpu/='Y') return
      if (do_thermfield=='Y') then
         write(*,'(a)') 'ERROR: GPU runs do not support do_thermfield output.'
         error stop 'Unsupported GPU field-derived measurement output'
      endif
      if (do_prn_binteff=='Y') then
         write(*,'(a)') 'ERROR: GPU runs do not support do_prn_binteff output.'
         error stop 'Unsupported GPU field-derived measurement output'
      endif
   end subroutine fortran_validate_gpu_measurement_outputs

   subroutine fortran_gpu_thermal_snapshot_requested(snapshot_requested) &
         bind(C, name="fortran_gpu_thermal_snapshot_requested")
      use prn_fields, only : do_prn_beff, do_prn_torques, do_larmor_loc, do_larmor_dos
      implicit none
      integer(c_int), intent(out) :: snapshot_requested

      snapshot_requested=0
      if (do_prn_beff=='Y' .or. do_prn_torques=='Y' .or. &
            do_larmor_loc=='Y' .or. do_larmor_dos=='Y') snapshot_requested=1
   end subroutine fortran_gpu_thermal_snapshot_requested

   subroutine array_test(A,B,arr)
      implicit none
      integer, intent(in) :: A
      integer, intent(in) :: B
      real(dblprec), dimension(3,A,B), intent(out) :: arr
      integer :: i,j,c

      c=0
      do i=1,A
         do j=1,B
            arr(1,i,j) = c
            c=c+1
         end do
      end do

   end subroutine array_test

   !---------------------------------------------------------------------
   !> @brief
   !> Calculates and returns the magnetic average to C++ simulation.
   !> Needed so that the right mavrg and bindc is printed during simulation.
   !> Binderc is used as a pointer and is only updated if not already calculated
   !> elsewhere.
   !
   !> @author
   !> Thomas Nystrand
   !---------------------------------------------------------------------
   subroutine fortran_calc_simulation_status_variables(mavrg) bind(C,name='fortran_calc_simulation_status_variables')
      implicit none
      real(dblprec), intent(inout) :: mavrg
      call calc_mavrg(Natom, Mensemble, emomM, mavrg)
      if(do_cumu=='N') then
         call calc_and_print_cumulant(Natom,Mensemble,emomM,simid,Temp,1.0_dblprec, &
            0.0_dblprec,plotenergy,cumu_buff,.false.)
      endif
   end subroutine fortran_calc_simulation_status_variables

   ! Measurements with pre-set parameters
   subroutine fortran_measure(cmstep) bind(C, name="fortran_measure")
      implicit none
      integer(c_int), intent(in) :: cmstep !< Current simulation step

      integer :: cgk_flag
      cgk_flag=0

      call measure(Natom,Mensemble,NT,NA,nHam,N1,N2,N3,simid,cmstep,emom,emomM,mmom,&
         Nchmax,do_ralloy,Natom_full,asite_ch,achem_ch,atype,plotenergy,Temp,       &
         1.0_dblprec,0.0_dblprec,real_time_measure,delta_t,logsamp,ham%max_no_neigh,ham%nlist,  &
         ham%ncoup,ham%nlistsize,ham%aham,thermal_field,beff,beff1,beff3,coord,     &
         ham%ind_list_full,ham%ind_nlistsize,ham%ind_nlist,ham%max_no_neigh_ind,    &
         ham%sus_ind,do_mom_legacy,mode)

      ! Spin correlation
      ! Sample magnetic moments for correlation functions
      !call correlation_wrapper(Natom,Mensemble,coord,simid,emomM,cmstep,delta_t,  &
      !NT_meta,atype_meta,Nchmax,achtype,sc,do_sc,do_sr,cgk_flag)

   end subroutine fortran_measure

      ! Correlations on Fortran side
   subroutine fortran_measure_correlations(ext_emomM, ext_emom, ext_mmom, ext_mstep) &
         bind(C, name="fortran_measure_correlations")
      implicit none
      real(c_double), intent(in) :: ext_emom(*)
      real(c_double), intent(in) :: ext_emomM(*)
      real(c_double), intent(in) :: ext_mmom(*)
      integer(c_int), intent(in) :: ext_mstep

      integer :: cgk_flag
      cgk_flag=0

      ! Spin correlation
      ! Sample magnetic moments for correlation functions
         call correlation_wrapper(Natom,Mensemble,coord,simid,emomM,ext_mstep,delta_t,  &
         NT_meta,atype_meta,Nchmax,achtype,sc,do_sc,do_sr,cgk_flag)

   end subroutine fortran_measure_correlations


   ! Measurements with pre-set parameters
   subroutine fortran_measure_moment(ext_emomM, ext_emom, ext_mmom, ext_beff, ext_thermal_field, ext_mstep) &
         bind(C, name="fortran_measure_moment")
      implicit none
      type(c_ptr), value :: ext_emomM, ext_emom, ext_mmom, ext_beff, ext_thermal_field
      integer(c_int), intent(in) :: ext_mstep
      real(c_double), pointer :: f_emomM(:,:,:), f_emom(:,:,:), f_mmom(:,:), f_beff(:,:,:)
      real(c_double), pointer :: f_thermal_field(:,:,:)
      real(dblprec) ::  totene, totenergy 

      integer :: cgk_flag
      cgk_flag=0
      call c_f_pointer(ext_emomM, f_emomM, [3, Natom, Mensemble])
      call c_f_pointer(ext_emom, f_emom, [3, Natom, Mensemble])
      call c_f_pointer(ext_mmom, f_mmom, [Natom, Mensemble])
      call c_f_pointer(ext_beff, f_beff, [3, Natom, Mensemble])
      if (c_associated(ext_thermal_field)) then
         call c_f_pointer(ext_thermal_field, f_thermal_field, [3, Natom, Mensemble])
      else
         f_thermal_field => thermal_field
      endif
      
      call measure(Natom,Mensemble,NT,NA,nHam,N1,N2,N3,simid,ext_mstep,f_emom,    &
         f_emomM,f_mmom,Nchmax,do_ralloy,Natom_full,asite_ch,achem_ch,atype,    &
         plotenergy,Temp,1.0_dblprec,0.0_dblprec,real_time_measure,delta_t,logsamp,             &
         ham%max_no_neigh,ham%nlist,ham%ncoup,ham%nlistsize,ham%aham,f_thermal_field, &
         f_beff,beff1,beff3,coord,ham%ind_list_full,ham%ind_nlistsize,ham%ind_nlist,  &
         ham%max_no_neigh_ind,ham%sus_ind,do_mom_legacy,mode)

      ! GPU measurements own the energy reduction and totenergy writer.  In that
      ! mode do_dip intentionally remains zero on the Fortran side, so invoking
      ! the legacy calculator here would append a competing all-zero Dip/total
      ! row after the GPU writer has produced the physical result.
         if(plotenergy>0 .and. do_gpu_measurements /= 'Y') then
            if (mod(ext_mstep-1,ene_step)==0) then
               call calc_energy(nHam,ext_mstep,Natom,Nchmax, &
                  conf_num,Mensemble,Natom,Num_macro,1,         &
                  plotenergy,Temp,delta_t,do_lsf,        &
                  lsf_field,lsf_interpolate,real_time_measure,simid,cell_index,            &
                  macro_nlistsize,f_mmom,f_emom,f_emomM,emomM_macro,external_field,              &
                  time_external_field,totene,NA,N1,N2,N3)
            end if
         endif


      ! Spin correlation
      ! Sample magnetic moments for correlation functions
      !   call correlation_wrapper(Natom,Mensemble,coord,simid,emomM,ext_mstep,delta_t,  &
      !   NT_meta,atype_meta,Nchmax,achtype,sc,do_sc,do_sr,cgk_flag)

   end subroutine fortran_measure_moment

      ! Measurements not implemeted or not planned to be implementedon GPU
   subroutine fortran_measure_rest(ext_emomM, ext_emom, ext_mmom, ext_beff, ext_thermal_field, ext_mstep) &
         bind(C, name="fortran_measure_rest")
      use Math_functions, only : f_logstep
      use prn_trajectories, only : print_trajectories
      use Polarization,     only : print_pol
      use prn_fields,       only : print_fields
      use prn_averages,     only : print_projected_averages
      use Temperature

      implicit none
      type(c_ptr), value :: ext_emomM, ext_emom, ext_mmom, ext_beff, ext_thermal_field
      integer(c_int), intent(in) :: ext_mstep
      real(c_double), pointer :: f_emomM(:,:,:), f_emom(:,:,:), f_mmom(:,:), f_beff(:,:,:)
      real(c_double), pointer :: f_thermal_field(:,:,:)

      integer :: sstep
      call c_f_pointer(ext_emomM, f_emomM, [3, Natom, Mensemble])
      call c_f_pointer(ext_emom, f_emom, [3, Natom, Mensemble])
      call c_f_pointer(ext_mmom, f_mmom, [Natom, Mensemble])
      call c_f_pointer(ext_beff, f_beff, [3, Natom, Mensemble])
      if (c_associated(ext_thermal_field)) then
         call c_f_pointer(ext_thermal_field, f_thermal_field, [3, Natom, Mensemble])
      else
         f_thermal_field => thermal_field
      endif

      sstep = f_logstep(ext_mstep,logsamp)

      ! Projected measurements are accumulated on the host from the same
      ! snapshot used by the rest of the Fortran GPU measurement callback.
      if (do_gpu_measurements=='Y') then
         call print_projected_averages(NA,NT,N1,N2,N3,Natom,ext_mstep,sstep,Nchmax, &
            Mensemble,do_ralloy,Natom_full,atype,achem_ch,asite_ch,f_emomM,Temp, &
            delta_t,real_time_measure,simid)
      endif

      ! Sample spin temperature
      if (do_spintemp=='Y') then
         if(mod(ext_mstep,spintemp_step)==0) then
            call spintemperature(Natom,Mensemble,ext_mstep,1,simid,f_emomM,f_beff,1)
         end if
      endif

      call print_trajectories(Natom,sstep,ext_mstep,Mensemble,f_emom,f_mmom,delta_t,        &
         real_time_measure,simid,do_mom_legacy,mode)

      call print_pol(sstep,ext_mstep,Natom,Mensemble,ham%max_no_neigh,ham%nlist,ham%nlistsize,f_emomM,&
         delta_t,simid,real_time_measure)

      !if (do_autocorr=='Y') then
      !   if ( mod(sstep-1,ac_step)==0.or.any(spinwaitt==sstep-1)) then
      !      call buffer_autocorr(Natom,Mensemble,do_autocorr,ext_mstep,nspinwait,spinwait,ext_emom,&
      !         ext_emomM,bcount_ac,delta_t,real_time_measure)
      !      if (bcount_ac==ac_buff) then
      !         ! Write the autocorrelation buffer to file
      !         call prn_autocorr(Natom,simid,do_autocorr,nspinwait,real_time_measure)
      !         ! Reset statistics buffer
      !         bcount_ac=1
      !      else
      !         bcount_ac=bcount_ac+1
      !      endif
      !   endif
      !end if

      ! GPU measurements use this reduced Fortran callback for outputs which
      ! remain on the host.  Field output must consume the field snapshot passed
      ! by the measurement queue rather than the mutable global host buffer.
      call print_fields(ext_mstep,sstep,Natom,Mensemble,simid,real_time_measure,delta_t,&
         f_beff,f_thermal_field,beff1,beff3,f_emom)

   end subroutine fortran_measure_rest


   ! Do measurements with pre-set parameters
   subroutine fortran_do_measurements(cmstep, do_copy) bind(C, name="fortran_do_measurements")
      use Math_functions, only : f_logstep
      use prn_fields, only : do_prn_beff, beff_step, do_prn_torques, torques_step, &
         do_larmor_loc, do_larmor_dos, larm_step
      use Polarization, only : do_pol, pol_step
      implicit none
      integer(c_int), intent(in) :: cmstep !< Current simulation step
      integer(c_int), intent(out) :: do_copy !< Flag if copy or not
      integer :: sstep

      call do_measurements(cmstep,do_avrg,do_tottraj,avrg_step,ntraj,tottraj_step,  &
           traj_step,do_cumu,cumu_step,skyno,skyno_step,logsamp,do_copy,do_gpu_measurements)
      ! Projected averages/cumulants are host-computed in fortran_measure_rest,
      ! so include their independent sampling cadences in the queued snapshot.
      if (do_copy==0 .and. do_avrg=='Y' .and. &
            (do_proj_avrg=='Y'.or.do_proj_avrg=='A'.or.do_projch_avrg=='Y')) then
         if (avrg_step>0) then
            sstep=f_logstep(cmstep,logsamp)
            if (mod(sstep-1,avrg_step)==0) do_copy=1
         endif
      endif
      if (do_copy==0 .and. do_cumu_proj=='Y') then
         if (cumu_step>0) then
            sstep=f_logstep(cmstep,logsamp)
            if (mod(sstep,cumu_step)==0) do_copy=1
         endif
      endif
      ! Field output has an independent cadence. Include it in the snapshot
      ! decision so the queued Fortran writer never falls back to the stale
      ! host FortranData::beff buffer when fields are the only requested output.
      if (do_copy==0 .and. do_prn_beff=='Y') then
         sstep = f_logstep(cmstep,logsamp)
         if (mod(sstep-1,beff_step)==0) do_copy=1
      endif
      if (do_copy==0 .and. do_spintemp=='Y') then
         if (mod(cmstep,spintemp_step)==0) do_copy=1
      endif
      if (do_copy==0 .and. do_prn_torques=='Y') then
         sstep = f_logstep(cmstep,logsamp)
         if (mod(sstep-1,torques_step)==0) do_copy=1
      endif
      if (do_copy==0 .and. (do_larmor_loc=='Y'.or.do_larmor_dos=='Y')) then
         sstep = f_logstep(cmstep,logsamp)
         if (mod(sstep-1,larm_step)==0) do_copy=1
      endif
      if (do_copy==0 .and. do_pol=='Y') then
         sstep = f_logstep(cmstep,logsamp)
         if (mod(sstep-1,pol_step)==0) do_copy=1
      endif
   end subroutine fortran_do_measurements

   !---------------------------------------------------------------------
   !> @brief
   !> Report whether the current step is a spin-correlation sampling step.
   !> Mirrors the internal gating of correlation_wrapper (calc_gk2 for the
   !> static S(q), calc_gkt for the dynamic S(q,t)) so that FortranCorrelation
   !> hands emomM to the CPU sampler on exactly the steps it consumes it. The
   !> measurement cadence (fortran_do_measurements: avrg_step/cumu_step/...) does
   !> not in general coincide with the correlation cadence (sc_step/sc_sep), so
   !> the two paths must use separate gates.
   !---------------------------------------------------------------------
   subroutine fortran_do_correlations(cmstep, do_copy) bind(C, name="fortran_do_correlations")
      implicit none
      integer(c_int), intent(in)  :: cmstep  !< Current simulation step
      integer(c_int), intent(out) :: do_copy !< Flag if moment must be copied

      do_copy = 0
      ! Static S(q): sampled every sc_sep steps
      if (do_sc=='C'.or.do_sc=='Y') then
         if (sc%sc_sep>0) then
            if (mod(cmstep-1,sc%sc_sep)==0) do_copy = 1
         end if
      end if
      ! Dynamic S(q,t): sampled every sc_step steps (offset by 1, as in
      ! correlation_wrapper). correlation_wrapper self-limits on sc_max_nstep,
      ! so no sc_tidx guard is needed here (and it would race the async queue).
      if (do_sc=='Q'.or.do_sc=='T'.or.do_sc=='Y') then
         if (sc%sc_step>0) then
            if (mod(cmstep-1,sc%sc_step)==1) do_copy = 1
         end if
      end if
   end subroutine fortran_do_correlations



   ! Moment update with pre-set parameters
   subroutine fortran_moment_update() bind(C, name="fortran_moment_update")
      implicit none
      call moment_update(Natom,Mensemble,mmom,mmom0,mmom2,emom,emom2,emomM,mmomi,   &
         mompar,initexc)
   end subroutine fortran_moment_update



   ! Flush measurements with pre-set parameters
   subroutine fortran_flush_measurements(cmstep) bind(C, name="fortran_flush_measurements")
      implicit none
      integer(c_int), intent(in) :: cmstep !< Current simulation stepfind_rmid(rmid,coord,Natom)
      call flush_measurements(Natom,Mensemble,NT,NA,N1,N2,N3,simid,cmstep,emom,mmom,&
         Nchmax,atype,real_time_measure,mcnstep,ham%ind_list_full,do_mom_legacy,mode,do_gpu_measurements)
   end subroutine fortran_flush_measurements

      ! print GPU calculated correlations
   subroutine fortran_print_correlations() bind(C, name="fortran_print_correlations")
      implicit none
      integer ::cgk_flag
      cgk_flag = 2
      !type(corr_t), intent(inout) :: cc !< Derived type for correlation data
      if(do_sc=='C'.or.do_sc=='Y') then
         call print_gk(NT_meta, Nchmax, sc, sc, simid, sc%label)
      endif
     if(do_sc=='Q'.or.do_sc=='Y') then
         call print_gkw(NT_meta, Nchmax, sc, sc, simid, sc%label)
      endif
     if(do_sc=='T'.or.do_sc=='Y') then
         call print_gkt(NT_meta, Nchmax, sc, sc, simid, sc%label)

      endif
   end subroutine fortran_print_correlations

   subroutine fortran_set_mstep(value) bind(C, name="fortran_set_mstep")
      integer(c_int), intent(in) :: value
      mstep = value
   end subroutine fortran_set_mstep

   subroutine fortran_get_mstep(value) bind(C, name="fortran_get_mstep")
      integer(c_int), intent(out) :: value
      value = mstep
   end subroutine fortran_get_mstep



   ! Initiate pointers for C/C++ implementation
   !> Calls functions in fortrandata.cpp
   subroutine FortranData_Initiate(stt,btorque,cc, phase)
      
      implicit none
      character(len=1), intent(in) :: STT !< Treat spi p_sc_max_nstn transfer torque? (Y/N)
      character(len=1), intent(in) :: phase !< initial or measurement (I/M)
      type(corr_t), intent(inout) :: cc !< Derived type for correlation data
      real(dblprec), dimension(3,Natom, Mensemble), intent(inout) :: btorque !< Field from (m x dm/dr)
      integer :: zeroflag = 0
      
      !!!TODO: replace those with actual variables 
      integer :: ene_step = 100
      integer :: ene_buff = 100
      integer :: nwk   ! Frequencies held in the m_kw arrays passed to the GPU
      !character(len=1)::do_projch_avrg = 'Y'
      !character(len=1)::do_cumu_proj = 'Y'


      !if(cc%do_proj=='C'.or.cc%do_proj=='Y'.or.cc%do_proj=='T'.or.cc%do_proj=='Q'.or.cc%do_projch=='C'.or.cc%do_projch=='Y'.or.cc%do_projch=='Q'.or.cc%do_projch=='T') then
      !   print *, "Projections are not available in GPU correlations yet, please use do_gpu_correlations 0"
      !   return  
      !end if

      if(do_gpu_correlations=='Y'.and.phase=='M') then
         ! Calculate r_mid for GPU correlations, as it is needed for the correlation calculations and not calculated on the Fortran side otherwise

         if (do_sc=='Y' .or. do_sc=='C') then
            ! Initializing Fortran-side correlation arrays. Here for static correlation function
            cc%gk_flag=2
            allocate(cc%m_k(3,nq))
            cc%m_k=0.0_dblprec
            if(cc%do_proj=='C'.or.cc%do_proj=='Y') then
               allocate(cc%m_k_proj(3,NT_meta,nq))
               cc%m_k_proj=0.0_dblprec
            end if

            if(cc%do_projch=='C'.or.cc%do_projch=='Y') then
               allocate(cc%m_k_projch(3,Nchmax,nq))
               cc%m_k_projch=0.0_dblprec
            end if

            ! call find_rmid(r_mid,coord,Natom)
            ! Possible alternative: Call the Fortran routine with init flag = 0
            ! zeroflag = 0
            ! call calc_gk2(Natom, Mensemble, NT,atype,Nchmax,achtype, cc, coord, simid, emomM, zeroflag)
         end if

         ! Projected static correlations are needed whenever projected mode includes static terms,
         ! even if base do_sc='Q' and m_k itself is not allocated.
         if ((cc%do_proj=='C'.or.cc%do_proj=='Y') .and. (.not.allocated(cc%m_k_proj))) then
            allocate(cc%m_k_proj(3,NT_meta,nq))
            cc%m_k_proj=0.0_dblprec
         end if

         if ((cc%do_projch=='C'.or.cc%do_projch=='Y') .and. (.not.allocated(cc%m_k_projch))) then
            allocate(cc%m_k_projch(3,Nchmax,nq))
            cc%m_k_projch=0.0_dblprec
         end if
         if (do_sc=='Y' .or. do_sc=='Q') then
            ! Initializing Fortran-side correlation arrays. Here for dynamic correlation function
            cc%gkt_flag=2
            allocate(cc%m_kt(3*cc%nser,nq,cc%sc_max_nstep))
            cc%m_kt=0.0_dblprec
            call allocate_deltatcorr(.true.,cc)
            ! With the host FFT (sc_transform F) the spectra are formed from m_kt after
            ! the run (series_to_spectrum), so only placeholders are passed to the GPU
            nwk = cc%nw
            if (cc%sc_transform=='F') nwk = 1
            allocate(cc%m_kw(3*cc%nser,nq,nwk))
            cc%m_kw=0.0_dblprec
            if(cc%do_proj=='Q'.or.cc%do_proj=='T'.or.cc%do_proj=='Y') then
               allocate(cc%m_kt_proj(3*cc%nser,NT_meta,nq,cc%sc_max_nstep))
               cc%m_kt_proj=0.0_dblprec
               allocate(cc%m_kw_proj(3*cc%nser,NT_meta,nq,nwk))
               cc%m_kw_proj=0.0_dblprec
            end if

            if(cc%do_projch=='Q'.or.cc%do_projch=='T'.or.cc%do_projch=='Y') then
               allocate(cc%m_kt_projch(3*cc%nser,Nchmax,nq,cc%sc_max_nstep))
               cc%m_kt_projch=0.0_dblprec
               allocate(cc%m_kw_projch(3*cc%nser,Nchmax,nq,nwk))
               cc%m_kw_projch=0.0_dblprec
            end if

            ! Possible alternative: Call the Fortran routine with init flag = 0
            ! zeroflag = 0
            ! cc%gkt_flag=0
            ! call calc_gkt(Natom, Mensemble, NT,atype,Nchmax,achtype, cc, coord, emomM, zeroflag)
         end if
         call find_rmid(r_mid,coord,Natom)

      end if
     

      call FortranData_setFlags(ham_inp%do_dm, ham_inp%do_jtensor, ham_inp%do_anisotropy, &
           do_avrg, do_proj_avrg, do_projch_avrg, do_cumu, do_cumu_proj, plotenergy, do_autocorr, do_tottraj, ntraj, &
           do_gpu_measurements, skyno, do_sc, do_gpu_correlations, do_gpu_timings, real_time_measure, &
           cc%do_proj, cc%do_projch, do_ralloy)
      ! Total equal-time S(q) sums, filled by the GPU (a placeholder otherwise)
      if (.not.allocated(cc%m_k_tot)) then
         if (cc%sc_static_total=='Y' .and. (do_sc=='C'.or.do_sc=='Y')) then
            allocate(cc%m_k_tot(3,3,nq))
         else
            allocate(cc%m_k_tot(1,1,1))
         end if
         cc%m_k_tot=0.0_dblprec
      end if
      ! All frequencies unless set_needed_frequencies restricted them
      if (.not.allocated(cc%w_idx)) then
         cc%nwc = 0
         allocate(cc%w_idx(1))
         cc%w_idx = 0
      end if
      call FortranData_setCorrOptions(cc%sc_filter, cc%nser, cc%sc_static_total, cc%sc_transform, &
         cc%nwc, cc%w_idx, cc%m_k_tot)

      call FortranData_setConstants(stt,SDEalgh,rstep,nstep,Natom,Mensemble, &
         ham%max_no_neigh,delta_t,gama,k_bolt,mub,mplambda1,binderc,mavg,mompar, &
         initexc,ham%max_no_dmneigh,nHam, Temp, ipmcnphase, mcnstep, ipnphase, &
         avrg_step, avrg_buff, cumu_step, cumu_buff, ene_step, ene_buff, &
         tottraj_step, tottraj_buff, skyno_step, skyno_buff, nq, sc_window_fun, &
         cc%nw, cc%sc_sep, cc%sc_step, cc%sc_max_nstep, nspinwait, ac_step, ac_buff, &
         NT_meta, Nchmax, mry, NA, Natom_full)

      call FortranData_setGpuGeometry(N1, N2, N3, NA, BC1, BC2, BC3, C1, C2, C3, Bas, alat, do_gpu_convolution)

      select case(trim(gpu_dipole_mode))
      case('OFF')
         gpu_dipole_mode_id=0
      case('EWALD3D_FFT')
         gpu_dipole_mode_id=1
      case('OPEN_FFT')
         gpu_dipole_mode_id=2
      case('PME3D')
         error stop 'gpu_dipole_mode PME3D was renamed; use EWALD3D_FFT'
      case default
         error stop 'Invalid gpu_dipole_mode (OFF, EWALD3D_FFT, OPEN_FFT)'
      end select
      select case(trim(gpu_dipole_surface))
      case('TINFOIL')
         gpu_dipole_surface_id=0
      case('VACUUM_SPHERE')
         gpu_dipole_surface_id=1
      case default
         error stop 'Invalid gpu_dipole_surface (TINFOIL, VACUUM_SPHERE)'
      end select
      if(gpu_dipole_alpha < 0.0_dblprec .or. gpu_dipole_rcut < 0.0_dblprec .or. any(gpu_dipole_mesh < 0)) then
         error stop 'GPU dipole alpha, cutoff, and mesh must be non-negative (zero selects auto)'
      endif
      call FortranData_setGpuDipole(gpu_dipole_mode_id, gpu_dipole_surface_id, gpu_dipole_alpha, &
         gpu_dipole_rcut, gpu_dipole_tol, gpu_dipole_mesh)

      ! Macrocell arrays are allocated only when macro cells are requested.
      ! Do not pass an unallocated Fortran allocatable through the C ABI.
      if (Num_macro > 0) then
         call FortranData_setMacrocell(ham_inp%do_dip, Num_macro, block_size_x, block_size_y, block_size_z, &
            cell_index, macro_nlistsize, gpu_macro_center, gpu_macro_min_coord, gpu_macro_max_coord)
      else
         call FortranData_clearMacrocell()
      endif
      if (pme_Num_macro > 0) then
         call FortranData_setPmeMacrocell(pme_Num_macro, pme_macro_grid, pme_cell_index, pme_macro_nlistsize, &
            pme_macro_center, pme_macro_min_coord, pme_macro_max_coord)
      else
         call FortranData_clearPmeMacrocell()
      endif

      call FortranData_setHamiltonian(ham%ncoup,ham%nlist,ham%nlistsize, &
         ham%dm_vect,ham%dmlist,ham%dmlistsize, &
         ham%kaniso, ham%eaniso, ham%taniso, ham%sb, &
         ham%j_tens, ham%aHam, &
         external_field, btorque,Temp_array, &
          ipTemp, ipmcnstep, ipTemp_array, ipnstep, ipdelta_t, iplambda1)

      call FortranData_setLattice(beff, b2eff, emomM, emom, emom2, mmom, mmom0, mmom2, mmomi, &
         dxyz_vec, dxyz_atom, dxyz_list, atype)


      call FortranData_setMeasurables( &
           mavg_buff, mavg2_buff, mavg4_buff, &
           mavg_buff_proj, mavg2_buff_proj, mavg4_buff_proj, &
           binderc, avrgmcum, avrgm2cum, avrgm4cum, &
           eavg_buff, eavg2_buff, &
           traj_step, traj_buff, traj_atom, &
           mmomb, mmomb_traj, emomb, emomb_traj, &
           spinwaitt, spinwait, &
           indxb_ac, autocorr_buff, &
           achem_ch, asite_ch) !TODO: get rd of those once printed on CPU

      call FortranData_setCorrelations(q, r_mid, coord, cc%w, cc%m_k, cc%m_kw, cc%m_kt, cc%deltat_corr, &
          cc%scstep_arr, cc%sc_nsamp, cc%sc_tidx, atype_meta, achtype, cc%m_k_proj, cc%m_k_projch, &
          cc%m_kt_proj, cc%m_kt_projch, cc%m_kw_proj, cc%m_kw_projch)

      call FortranData_setInputData(gpu_mode, gpu_rng, gpu_rng_seed)

   end subroutine FortranData_Initiate

       ! Print measurables calculated in CUDA
   subroutine fortran_print_measurables(obs_step, obs_buff, indxb_obs, obs_name, &
        obs_label, obs_dim, obs_buffer, mstep) bind(C, name="fortran_print_measurables")
      implicit none
      integer(c_int), intent(in) :: obs_step, obs_buff, obs_dim, mstep
      type(c_ptr), value :: indxb_obs
      character(c_char), intent(in) :: obs_name(*), obs_label(*)
      type(c_ptr), value :: obs_buffer
      real(c_double), pointer :: f_indxb_obs(:)
      real(c_double), pointer :: f_obs_buffer(:,:,:)
      character(len=16) :: f_obs_name
      character(len=16), allocatable :: f_obs_label(:)
      integer :: i, j

      f_obs_name = ''
      do i = 1, len(f_obs_name)
         f_obs_name(i:i) = obs_name(i)
      end do

      allocate(f_obs_label(obs_dim))
      do i = 1, obs_dim
         f_obs_label(i) = ''
         do j = 1, len(f_obs_label(i))
            f_obs_label(i)(j:j) = obs_label((i - 1) * len(f_obs_label(i)) + j)
         end do
      end do

      call c_f_pointer(indxb_obs, f_indxb_obs, [obs_buff])
      call c_f_pointer(obs_buffer, f_obs_buffer, [obs_dim, obs_buff, Mensemble])
      call print_observable(simid, Mensemble, f_obs_name, obs_step, obs_buff, &
         obs_dim, f_indxb_obs, f_obs_buffer, f_obs_label, real_time_measure, delta_t, mstep)
   end subroutine fortran_print_measurables


end module Chelper


!   subroutine fortran_print_measurables(obs_step, obs_buff, indxb_obs, obs_name, &
!        obs_label, obs_dim, obs_buffer, mstep)
!      implicit none
!      integer, intent(in) :: obs_step, obs_buff, obs_dim
!      real(dblprec), dimension(obs_buff), intent(in) :: indxb_obs
!      real(dblprec), dimension(obs_dim, Natom, Mensemble), intent(in) :: obs_buffer
!      character(len=16), intent(in) :: obs_name !< Observable name
!      character(len=16), dimension(obs_dim) :: obs_label
!      integer, intent(in) :: mstep !< Current simulation step
!      call print_observable(simid, Mensemble, obs_name, obs_step, obs_buff, &
!      obs_dim, indxb_obs, obs_buffer, obs_label, real_time_measure, delta_t, mstep)
!   end subroutine fortran_print_measurables
