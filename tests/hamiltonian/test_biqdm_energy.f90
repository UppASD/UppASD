program test_biqdm_energy
   use Parameters, only : dblprec
   use Constants, only : mub
   use HamiltonianActions, only : effective_field_atom_with_terms, dzyaloshinskii_moriya_bq_field, &
      HAM_TERM_BIQDM, HAM_TERM_COUNT
   use HamiltonianData, only : ham
   use InputData, only : ham_inp
   use ApplyHamiltonian, only : heisge
   use MonteCarlo, only : calculate_efield, calculate_efield_tensor
   use montecarlo_common, only : calculate_energy
   implicit none

   integer, parameter :: natom=2, nensemble=1, max_neigh=1
   real(dblprec), parameter :: coupling=0.41_dblprec, fd_step=1.0d-6, tolerance=2.0d-9
   real(dblprec) :: moments(3,natom,nensemble), directions(3,natom,nensemble), magnitudes(natom,nensemble)
   real(dblprec) :: expected(3,natom), action_field(3), apply_field(3,natom,nensemble)
   real(dblprec) :: apply_internal(3,natom,nensemble), apply_external(3,natom,nensemble)
   real(dblprec) :: external_field(3,natom,nensemble), mc_field(3), tensor_field(3)
   real(dblprec) :: ncoup(max_neigh,natom), dm_vect(3,max_neigh,natom), pd_vect(6,max_neigh,natom)
   real(dblprec) :: biqdm_vect(1,max_neigh,natom), j_bq(max_neigh,natom)
   real(dblprec) :: eaniso(3,natom), kaniso(2,natom), sb(natom)
   real(dblprec) :: total_energy, eplus, eminus, atom_energy, beff(3), beff1(3), beff2(3)
   real(dblprec) :: trial(3,natom,nensemble), finite_difference(3,natom), term_fields(3,HAM_TERM_COUNT)
   real(dblprec) :: newmom(3), de, expected_de, emomM_macro(3,0,nensemble), macro_mag_trial, macro_trial(3)
   integer :: nlistsize(natom), nlist(max_neigh,natom), dmlistsize(natom), dmlist(max_neigh,natom)
   integer :: pdlistsize(natom), pdlist(max_neigh,natom), biqdmlistsize(natom), biqdmlist(max_neigh,natom)
   integer :: bqlistsize(natom), bqlist(max_neigh,natom), taniso(natom)
   integer :: cell_index(natom), macro_nlistsize(0), macro_atom_nlist(0,0), icell
   integer :: i, component, failures

   failures=0
   call initialize()
   moments(:,1,1)=(/0.7_dblprec,-0.2_dblprec,1.1_dblprec/)
   moments(:,2,1)=(/-0.4_dblprec,1.3_dblprec,0.6_dblprec/)
   magnitudes(:,1)=(/sqrt(sum(moments(:,1,1)**2)),sqrt(sum(moments(:,2,1)**2))/)
   directions(:,1,1)=moments(:,1,1)/magnitudes(1,1)
   directions(:,2,1)=moments(:,2,1)/magnitudes(2,1)
   external_field=0.0_dblprec

   do i=1,natom
      action_field=0.0_dblprec
      call dzyaloshinskii_moriya_bq_field(i,1,action_field,natom,nensemble,moments)
      expected(:,i)=field_oracle(moments(:,i,1),moments(:,3-i,1),coupling)
      call check_vector(action_field,expected(:,i),'HamiltonianActions BIQDM field')
      mc_field=0.0_dblprec
      call calculate_efield(natom,nensemble,1,0,0,1,0,0,0,0,moments,directions,'N',i, &
         external_field(:,i,1),'N',1,mc_field,'N',0)
      call check_vector(mc_field,expected(:,i),'MonteCarlo calculate_efield BIQDM field')
      tensor_field=0.0_dblprec
      call calculate_efield_tensor(natom,nensemble,1,0,moments,'N',i,external_field(:,i,1), &
         1,tensor_field,0,0)
      call check_vector(tensor_field,expected(:,i),'MonteCarlo calculate_efield_tensor BIQDM field')
   end do

   call heisge(natom,nensemble,max_neigh,ncoup,nlist,nlistsize,0,max_neigh,dm_vect,dmlist,dmlistsize, &
      0,max_neigh,pd_vect,pdlist,pdlistsize,1,max_neigh,biqdm_vect,biqdmlist,biqdmlistsize, &
      0,max_neigh,j_bq,bqlist,bqlistsize,taniso,eaniso,kaniso,sb,apply_field,apply_internal,apply_external, &
      moments,directions,external_field,0)
   do i=1,natom
      call check_vector(apply_internal(:,i,1),expected(:,i),'ApplyHamiltonian heisge BIQDM field')
   end do

   total_energy=production_energy(moments,finite_difference)
   call check(abs(total_energy-(-coupling*sum(cross(moments(:,1,1),moments(:,2,1))**2))) <= &
      tolerance,'canonical BIQDM energy uses the reciprocal-pair -F |m_i x m_j|^2 convention')
   do i=1,natom
      do component=1,3
         trial=moments
         trial(component,i,1)=trial(component,i,1)+fd_step
         eplus=production_energy(trial)
         trial=moments
         trial(component,i,1)=trial(component,i,1)-fd_step
         eminus=production_energy(trial)
         finite_difference(component,i)=-(eplus-eminus)/(2.0_dblprec*fd_step)
      end do
   end do
   call check(maxval(abs(finite_difference-expected)) <= tolerance*max(1.0_dblprec,maxval(abs(expected))), &
      'finite-difference BIQDM energy gradient matches the production field')

   newmom=(/0.2_dblprec,-0.9_dblprec,0.3_dblprec/)
   newmom=newmom/sqrt(sum(newmom**2))
   expected_de=-coupling*(sum(cross(magnitudes(1,1)*newmom,moments(:,2,1))**2)- &
      sum(cross(moments(:,1,1),moments(:,2,1))**2))*mub
   call calculate_energy(natom,nensemble,natom,1,0,0,1,0,0,0,0,moments,directions,magnitudes, &
      1,newmom,external_field(:,1,1),de,1,'N',0,0,0,cell_index,macro_nlistsize,macro_atom_nlist, &
      emomM_macro,icell,macro_mag_trial,macro_trial,'N',0,0)
   call check(abs(de-expected_de) <= tolerance*mub,'Monte Carlo BIQDM flip delta matches total energy change')

   call clear_hamiltonian()
   if (failures /= 0) error stop 'BIQDM-ENERGY failed'
   write(*,'(a,es12.4)') 'BIQDM-ENERGY passed; maximum finite-difference error = ', &
      maxval(abs(finite_difference-expected))

contains

   subroutine initialize()
      ham_inp%do_jtensor=0
      ham_inp%exc_inter='N'
      ham_inp%do_dm=0
      ham_inp%do_sa=0
      ham_inp%do_pd=0
      ham_inp%do_biqdm=1
      ham_inp%do_bq=0
      ham_inp%do_ring=0
      ham_inp%do_chir=0
      ham_inp%do_anisotropy=0
      ham_inp%mult_axis='N'
      allocate(ham%aHam(natom),ham%nlistsize(natom),ham%nlist(max_neigh,natom),ham%ncoup(max_neigh,natom,1))
      allocate(ham%biqdmlistsize(natom),ham%biqdmlist(max_neigh,natom),ham%biqdm_vect(1,max_neigh,natom))
      ham%aHam=(/1,2/)
      ham%nlistsize=0
      ham%nlist=1
      ham%ncoup=0.0_dblprec
      ham%biqdmlistsize=1
      ham%biqdmlist(:,1)=(/2/)
      ham%biqdmlist(:,2)=(/1/)
      ham%biqdm_vect=coupling
      nlistsize=0
      nlist=1
      ncoup=0.0_dblprec
      dmlistsize=0
      dmlist=1
      dm_vect=0.0_dblprec
      pdlistsize=0
      pdlist=1
      pd_vect=0.0_dblprec
      biqdmlistsize=ham%biqdmlistsize
      biqdmlist=ham%biqdmlist
      biqdm_vect=ham%biqdm_vect
      bqlistsize=0
      bqlist=1
      j_bq=0.0_dblprec
      taniso=0
      eaniso=0.0_dblprec
      kaniso=0.0_dblprec
      sb=0.0_dblprec
      cell_index=1
   end subroutine initialize

   function production_energy(spins,field_out) result(energy)
      real(dblprec), intent(in) :: spins(3,natom,nensemble)
      real(dblprec), intent(out), optional :: field_out(3,natom)
      real(dblprec) :: energy, atom_energy, beff(3), beff1(3), beff2(3)
      real(dblprec) :: mmom(natom,nensemble), zero_field(3,natom,nensemble), term_fields(3,HAM_TERM_COUNT)
      integer :: atom
      energy=0.0_dblprec
      mmom=1.0_dblprec
      zero_field=0.0_dblprec
      if (present(field_out)) field_out=0.0_dblprec
      do atom=1,natom
         beff=0.0_dblprec
         call effective_field_atom_with_terms(atom,1,natom,nensemble,spins,mmom,zero_field,zero_field, &
            beff,beff1,beff2,atom_energy,.true.,term_fields=term_fields)
         energy=energy+atom_energy
         if (present(field_out)) field_out(:,atom)=term_fields(:,HAM_TERM_BIQDM)
      end do
   end function production_energy

   pure function field_oracle(a,b,f) result(value)
      real(dblprec), intent(in) :: a(3),b(3),f
      real(dblprec) :: value(3)
      value=2.0_dblprec*f*cross(b,cross(a,b))
   end function field_oracle

   pure function cross(a,b) result(value)
      real(dblprec), intent(in) :: a(3),b(3)
      real(dblprec) :: value(3)
      value=(/a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)/)
   end function cross

   subroutine clear_hamiltonian()
      deallocate(ham%aHam,ham%nlistsize,ham%nlist,ham%ncoup,ham%biqdmlistsize,ham%biqdmlist,ham%biqdm_vect)
   end subroutine clear_hamiltonian

   subroutine check(condition,label)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: label
      if (.not.condition) then
         write(*,'(a)') 'FAILED: '//trim(label)
         failures=failures+1
      endif
   end subroutine check

   subroutine check_vector(actual,expected_value,label)
      real(dblprec), intent(in) :: actual(3),expected_value(3)
      character(len=*), intent(in) :: label
      if (maxval(abs(actual-expected_value)) > tolerance*max(1.0_dblprec,maxval(abs(expected_value)))) then
         write(*,'(a,3(1x,es16.8))') trim(label)//' actual:',actual
         write(*,'(a,3(1x,es16.8))') 'expected:',expected_value
         failures=failures+1
      endif
   end subroutine check_vector

end program test_biqdm_energy
