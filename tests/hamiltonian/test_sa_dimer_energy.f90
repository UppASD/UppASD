! SA-DIMER-ENERGY: independent two-spin oracle for the MC energy delta.
program test_sa_dimer_energy
   use Parameters, only : dblprec
   use Constants, only : mub
   use HamiltonianData, only : ham
   use montecarlo_common, only : calculate_energy
   implicit none

   integer, parameter :: natom=2, ensembles=1, max_neigh=2
   real(dblprec), parameter :: tolerance=1.0d-13
   real(dblprec) :: emom(3,natom,ensembles), emomM(3,natom,ensembles)
   real(dblprec) :: mmom(natom,ensembles), sa_vect(3,max_neigh,natom)
   real(dblprec) :: newmom(3), extfield(3), trialmom(3), expected, actual, de
   real(dblprec) :: emomM_macro(3,0,ensembles), macro_mag_trial, macro_trial(3)
   integer :: cell_index(natom), macro_nlistsize(0), macro_atom_nlist(0,0), icell
   integer :: failures, j

   failures = 0
   allocate(ham%aHam(natom), ham%nlistsize(natom), ham%salistsize(natom))
   allocate(ham%salist(max_neigh,natom), ham%sa_vect(3,max_neigh,natom))
   ham%aHam = 1
   ham%nlistsize = 0
   ham%salistsize = (/2,0/)
   ham%salist = 2

   mmom(:,1) = (/2.0_dblprec,3.0_dblprec/)
   emom(:,1,1) = (/1.0_dblprec,2.0_dblprec,3.0_dblprec/)/sqrt(14.0_dblprec)
   emom(:,2,1) = (/-2.0_dblprec,1.0_dblprec,2.0_dblprec/)/3.0_dblprec
   emomM(:,1,1) = mmom(1,1)*emom(:,1,1)
   emomM(:,2,1) = mmom(2,1)*emom(:,2,1)

   ! Two directed SA entries on this dimer make the old per-neighbour sign
   ! toggle observable. Non-unit moments also catch use of emom instead of emomM.
   sa_vect(:,1,1) = (/0.7_dblprec,-0.4_dblprec,1.3_dblprec/)
   sa_vect(:,2,1) = (/-0.2_dblprec,0.9_dblprec,0.5_dblprec/)
   sa_vect(:,:,2) = 0.0_dblprec
   ham%sa_vect = sa_vect
   newmom = (/0.0_dblprec,0.0_dblprec,1.0_dblprec/)
   trialmom = mmom(1,1)*newmom
   extfield = 0.0_dblprec
   expected = 0.0_dblprec
   do j=1,ham%salistsize(1)
      expected = expected + sa_energy(trialmom,emomM(:,2,1),sa_vect(:,j,1)) &
         - sa_energy(emomM(:,1,1),emomM(:,2,1),sa_vect(:,j,1))
   end do
   expected = mub*expected

   call calculate_energy(Natom=natom,Mensemble=ensembles,nHam=natom,conf_num=1, &
      do_dm=0,do_pd=0,do_biqdm=0,do_bq=0,do_ring=0,do_chir=0,do_sa=1, &
      emomM=emomM,emom=emom,mmom=mmom,iflip=1,newmom=newmom,extfield=extfield, &
      de=de,k=1,mult_axis='N',do_dip=0,Num_macro=0,max_num_atom_macro_cell=max_neigh, &
      cell_index=cell_index,macro_nlistsize=macro_nlistsize,macro_atom_nlist=macro_atom_nlist, &
      emomM_macro=emomM_macro,icell=icell,macro_mag_trial=macro_mag_trial, &
      macro_trial=macro_trial,exc_inter='N',do_anisotropy=0,do_jtensor=0)
   actual = de
   if (abs(actual-expected) > tolerance*mub) then
      write(*,'(a,2(1x,es24.16))') 'SA dimer expected/actual:',expected,actual
      failures = failures + 1
   endif

   deallocate(ham%aHam,ham%nlistsize,ham%salistsize,ham%salist,ham%sa_vect)
   if (failures /= 0) error stop 'SA-DIMER-ENERGY failed'
   write(*,'(a)') 'SA-DIMER-ENERGY passed'

contains

   pure function sa_energy(moment,neighbor,coupling) result(energy)
      real(dblprec), intent(in) :: moment(3), neighbor(3), coupling(3)
      real(dblprec) :: energy
      energy = -(coupling(1)*(moment(2)*neighbor(3)+moment(3)*neighbor(2)) &
               + coupling(2)*(moment(3)*neighbor(1)+moment(1)*neighbor(3)) &
               + coupling(3)*(moment(1)*neighbor(2)+moment(2)*neighbor(1)))
   end function sa_energy

end program test_sa_dimer_energy
