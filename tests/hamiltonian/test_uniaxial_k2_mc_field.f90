program test_uniaxial_k2_mc_field
   use Parameters, only : dblprec
   use HamiltonianActions, only : effective_field_atom_with_terms, canonical_onsite_energy, &
      HAM_TERM_ANISOTROPY, HAM_TERM_COUNT
   use HamiltonianData, only : ham
   use InputData, only : ham_inp
   use MonteCarlo, only : calculate_efield, calculate_efield_tensor
   implicit none

   integer, parameter :: natom=1, nensemble=1, max_neigh=1
   real(dblprec), parameter :: fd_step=1.0d-6, tolerance=2.0d-9
   real(dblprec) :: spins(3,natom,nensemble), directions(3,natom,nensemble), magnitudes(natom,nensemble)
   real(dblprec) :: external_field(3,natom,nensemble), time_field(3,natom,nensemble)
   real(dblprec) :: field(3), field1(3), field2(3), energy, terms(3,HAM_TERM_COUNT)
   real(dblprec) :: mc_field(3), tensor_field(3), expected(3), expected_fd(3), trial(3), eplus, eminus
   integer :: i, component, failures

   failures=0
   call initialize()
   spins(:,1,1)=(/0.37_dblprec,-0.28_dblprec,0.83_dblprec/)
   directions=spins
   magnitudes=1.0_dblprec
   external_field=0.0_dblprec
   time_field=0.0_dblprec
   expected=-2.0_dblprec*sum(spins(:,1,1)*ham%eaniso(:,1))* &
      (ham%kaniso(1,1)+2.0_dblprec*ham%kaniso(2,1)*(1.0_dblprec-sum(spins(:,1,1)*ham%eaniso(:,1))**2))* &
      ham%eaniso(:,1)

   field=0.0_dblprec
   call effective_field_atom_with_terms(1,1,natom,nensemble,spins,magnitudes,external_field,time_field, &
      field,field1,field2,energy,.true.,term_fields=terms)
   call check_vector(terms(:,HAM_TERM_ANISOTROPY),expected,'canonical production Hamiltonian field')

   mc_field=0.0_dblprec
   call calculate_efield(natom,nensemble,1,0,0,0,0,0,0,0,spins,directions,'N',1,external_field(:,1,1), &
      'N',1,mc_field,'N',1)
   call check_vector(mc_field,expected,'MonteCarlo heat-bath calculate_efield field')

   tensor_field=0.0_dblprec
   call calculate_efield_tensor(natom,nensemble,0,0,spins,'N',1,external_field(:,1,1),1,tensor_field,0,1)
   call check_vector(tensor_field,expected,'MonteCarlo tensor heat-bath field')

   do component=1,3
      trial=spins(:,1,1)
      trial(component)=trial(component)+fd_step
      eplus=canonical_onsite_energy(1,trial,ham_inp%mult_axis)
      trial=spins(:,1,1)
      trial(component)=trial(component)-fd_step
      eminus=canonical_onsite_energy(1,trial,ham_inp%mult_axis)
      expected_fd(component)=-(eplus-eminus)/(2.0_dblprec*fd_step)
   end do
   call check_vector(expected_fd,expected,'finite-difference K1/K2 energy derivative')

   call check_cubic_type(2)
   call check_cubic_type(7)

   call clear_hamiltonian()
   if (failures /= 0) error stop 'Uniaxial K2 MC field parity failed'
   write(*,'(a)') 'Uniaxial K2 MC field parity passed'

contains

   subroutine check_cubic_type(anisotropy_type)
      integer, intent(in) :: anisotropy_type
      real(dblprec) :: finite_difference(3), plus_energy, minus_energy
      integer :: axis

      ham%taniso(1)=anisotropy_type
      ham%sb(1)=0.63_dblprec
      ham_inp%mult_axis='Y'
      expected=0.0_dblprec
      do axis=1,3
         trial=spins(:,1,1)
         trial(axis)=trial(axis)+fd_step
         plus_energy=canonical_onsite_energy(1,trial,ham_inp%mult_axis)
         trial=spins(:,1,1)
         trial(axis)=trial(axis)-fd_step
         minus_energy=canonical_onsite_energy(1,trial,ham_inp%mult_axis)
         finite_difference(axis)=-(plus_energy-minus_energy)/(2.0_dblprec*fd_step)
      end do

      field=0.0_dblprec
      call effective_field_atom_with_terms(1,1,natom,nensemble,spins,magnitudes,external_field,time_field, &
         field,field1,field2,energy,.true.,term_fields=terms)
      call check_vector(terms(:,HAM_TERM_ANISOTROPY),finite_difference,'production cubic K2 field')

      mc_field=0.0_dblprec
      call calculate_efield(natom,nensemble,1,0,0,0,0,0,0,0,spins,directions,'Y',1,external_field(:,1,1), &
         'N',1,mc_field,'N',1)
      call check_vector(mc_field,finite_difference,'MonteCarlo cubic K2 heat-bath field')

      tensor_field=0.0_dblprec
      call calculate_efield_tensor(natom,nensemble,0,0,spins,'Y',1,external_field(:,1,1),1,tensor_field,0,1)
      call check_vector(tensor_field,finite_difference,'MonteCarlo cubic K2 tensor field')
   end subroutine check_cubic_type

   subroutine initialize()
      ham_inp%do_jtensor=0
      ham_inp%exc_inter='N'
      ham_inp%do_dm=0
      ham_inp%do_sa=0
      ham_inp%do_pd=0
      ham_inp%do_biqdm=0
      ham_inp%do_bq=0
      ham_inp%do_ring=0
      ham_inp%do_chir=0
      ham_inp%do_anisotropy=1
      ham_inp%mult_axis='N'
      allocate(ham%aHam(natom),ham%nlistsize(natom),ham%nlist(max_neigh,natom),ham%ncoup(max_neigh,natom,1))
      allocate(ham%taniso(natom),ham%eaniso(3,natom),ham%kaniso(2,natom),ham%sb(natom))
      allocate(ham%taniso_diff(natom),ham%eaniso_diff(3,natom),ham%kaniso_diff(2,natom),ham%sb_diff(natom))
      ham%aHam=1
      ham%nlistsize=0
      ham%nlist=1
      ham%ncoup=0.0_dblprec
      ham%taniso=1
      ham%eaniso(:,1)=(/0.2_dblprec,0.7_dblprec,-0.5_dblprec/)
      ham%eaniso(:,1)=ham%eaniso(:,1)/sqrt(sum(ham%eaniso(:,1)**2))
      ham%kaniso(:,1)=(/0.31_dblprec,-0.27_dblprec/)
      ham%sb=0.0_dblprec
      ham%taniso_diff=0
      ham%eaniso_diff=0.0_dblprec
      ham%kaniso_diff=0.0_dblprec
      ham%sb_diff=0.0_dblprec
   end subroutine initialize

   subroutine clear_hamiltonian()
      deallocate(ham%aHam,ham%nlistsize,ham%nlist,ham%ncoup,ham%taniso,ham%eaniso,ham%kaniso,ham%sb, &
         ham%taniso_diff,ham%eaniso_diff,ham%kaniso_diff,ham%sb_diff)
   end subroutine clear_hamiltonian

   subroutine check_vector(actual,expected_value,label)
      real(dblprec), intent(in) :: actual(3),expected_value(3)
      character(len=*), intent(in) :: label
      if (maxval(abs(actual-expected_value)) > tolerance*max(1.0_dblprec,maxval(abs(expected_value)))) then
         write(*,'(a,3(1x,es16.8))') trim(label)//' actual:',actual
         write(*,'(a,3(1x,es16.8))') 'expected:',expected_value
         failures=failures+1
      endif
   end subroutine check_vector

end program test_uniaxial_k2_mc_field
