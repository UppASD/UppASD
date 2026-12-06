program test_chirality_energy
   use Parameters, only : dblprec
   use HamiltonianActions, only : effective_field_atom_with_terms, HAM_TERM_CHIRALITY, HAM_TERM_COUNT
   use HamiltonianData, only : ham
   use InputData, only : ham_inp
   implicit none

   integer, parameter :: natom=3, nensemble=1
   real(dblprec), parameter :: fd_step=1.0d-6, tolerance=2.0d-9
   real(dblprec) :: moments(3,natom,nensemble), field(3,natom), gradient(3,natom)
   real(dblprec) :: trial(3,natom,nensemble), eplus, eminus, energy
   integer :: i, component, failures

   failures=0
   call setup_hamiltonian()
   moments(:,1,1)=(/0.7_dblprec,-0.2_dblprec,1.1_dblprec/)
   moments(:,2,1)=(/-0.4_dblprec,1.3_dblprec,0.6_dblprec/)
   moments(:,3,1)=(/1.2_dblprec,0.5_dblprec,-0.8_dblprec/)

   energy=production_energy(moments,field)
   do i=1,natom
      do component=1,3
         trial=moments
         trial(component,i,1)=trial(component,i,1)+fd_step
         eplus=production_energy(trial)
         trial=moments
         trial(component,i,1)=trial(component,i,1)-fd_step
         eminus=production_energy(trial)
         gradient(component,i)=-(eplus-eminus)/(2.0_dblprec*fd_step)
      end do
   end do

   call check(maxval(abs(gradient-field)) <= tolerance*max(1.0_dblprec,maxval(abs(field))), &
      'finite-difference energy gradient matches the production chirality field')

   call clear_hamiltonian()
   if (failures /= 0) error stop 'CHIRALITY-ENERGY failed'
   write(*,'(a,es12.4)') 'CHIRALITY-ENERGY passed; maximum field error = ',maxval(abs(gradient-field))

contains

   subroutine setup_hamiltonian()
      ham_inp%do_jtensor=0
      ham_inp%exc_inter='N'
      ham_inp%do_dm=0
      ham_inp%do_sa=0
      ham_inp%do_pd=0
      ham_inp%do_biqdm=0
      ham_inp%do_bq=0
      ham_inp%do_ring=0
      ham_inp%do_chir=1
      ham_inp%do_anisotropy=0
      ham_inp%mult_axis='N'
      allocate(ham%aHam(natom),ham%nlistsize(natom),ham%nlist(0,natom),ham%ncoup(0,natom,1), &
         ham%chirlistsize(natom),ham%chirlist(2,1,natom),ham%chir_coup(1,natom))
      ham%aHam=1
      ham%nlistsize=0
      ham%chirlistsize=1
      ! ip=(i+1), im=(i-1), with periodic wraparound.
      ham%chirlist(:,1,1)=(/2,3/)
      ham%chirlist(:,1,2)=(/3,1/)
      ham%chirlist(:,1,3)=(/1,2/)
      ham%chir_coup=0.73_dblprec
   end subroutine setup_hamiltonian

   function production_energy(spins,field_out) result(total_energy)
      real(dblprec), intent(in) :: spins(3,natom,nensemble)
      real(dblprec), intent(out), optional :: field_out(3,natom)
      real(dblprec) :: total_energy, atom_energy, beff(3), beff1(3), beff2(3)
      real(dblprec) :: mmom(natom,nensemble), external_field(3,natom,nensemble)
      real(dblprec) :: time_external_field(3,natom,nensemble), term_fields(3,HAM_TERM_COUNT)
      integer :: atom

      total_energy=0.0_dblprec
      mmom=1.0_dblprec
      external_field=0.0_dblprec
      time_external_field=0.0_dblprec
      if (present(field_out)) field_out=0.0_dblprec
      do atom=1,natom
         beff=0.0_dblprec
         call effective_field_atom_with_terms(atom,1,natom,nensemble,spins,mmom,external_field, &
            time_external_field,beff,beff1,beff2,atom_energy,.true.,term_fields=term_fields)
         total_energy=total_energy+atom_energy
         if (present(field_out)) field_out(:,atom)=term_fields(:,HAM_TERM_CHIRALITY)
      end do
   end function production_energy

   subroutine clear_hamiltonian()
      deallocate(ham%aHam,ham%nlistsize,ham%nlist,ham%ncoup,ham%chirlistsize,ham%chirlist,ham%chir_coup)
   end subroutine clear_hamiltonian

   subroutine check(condition,label)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: label
      if (.not.condition) then
         write(*,'(a)') 'FAILED: '//trim(label)
         failures=failures+1
      endif
   end subroutine check

end program test_chirality_energy
