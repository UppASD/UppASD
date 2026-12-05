program test_cpu_mc_dipole_delta
   use Parameters, only : dblprec
   use Constants, only : mub
   use HamiltonianData, only : ham
   use MonteCarlo_common, only : calculate_energy
   use macrocells, only : cell_index, macro_nlistsize, macro_atom_nlist, emomM_macro, Num_macro, &
      max_num_atom_macro_cell
   implicit none

   integer, parameter :: n=6,nflip=24
   real(dblprec), allocatable :: emom(:,:,:),mom(:,:,:),mmom(:,:),field(:,:,:)
   real(dblprec) :: q(3,3,n,n),qmacro(3,3),trial(3),before,after,de,de_explicit,delta,norm
   real(dblprec) :: macro_moments(3,2),macro_fields(3,2),random_values(3)
   integer, allocatable :: seed(:)
   integer :: i,flip,do_dip,mc_mode,icell,seed_size
   real(dblprec) :: sweep_field(3,n,1), max_dip3_error

   mub=1.0_dblprec
   call random_seed(size=seed_size)
   allocate(seed(seed_size))
   seed=[(104729+i,i=1,seed_size)]
   call random_seed(put=seed)
   allocate(emom(3,n,1),mom(3,n,1),mmom(n,1),field(3,n,1))
   allocate(ham%aham(n),ham%nlistsize(1),ham%nlist(0,n),ham%ncoup(0,1,1))
   allocate(ham%Qdip(3,3,n,n),ham%Qdip_macro(3,3,2,2))
   allocate(cell_index(n),macro_nlistsize(2),macro_atom_nlist(2,n),emomM_macro(3,2,1))
   ham%aham=1
   ham%nlistsize=0
   ham%nlist=0
   ham%ncoup=0.0_dblprec
   Num_macro=2
   max_num_atom_macro_cell=n
   cell_index(1:n/2)=1
   cell_index(n/2+1:n)=2
   macro_nlistsize=n/2
   macro_atom_nlist=0
   macro_atom_nlist(1,1:n/2)=[(i,i=1,n/2)]
   macro_atom_nlist(2,1:n/2)=[(i,i=n/2+1,n)]

   call make_pair_kernel(q)
   call make_macro_kernel(qmacro)
   ham%Qdip=q
   ham%Qdip_macro=0.0_dblprec
   ham%Qdip_macro(:,:,2,1)=qmacro
   ham%Qdip_macro(:,:,1,2)=transpose(qmacro)

   do i=1,n
      call random_number(random_values)
      mom(:,i,1)=2.0_dblprec*random_values-1.0_dblprec
      mom(:,i,1)=mom(:,i,1)/norm2(mom(:,i,1))
      mmom(i,1)=0.7_dblprec+0.13_dblprec*i
      emom(:,i,1)=mom(:,i,1)
      mom(:,i,1)=mom(:,i,1)*mmom(i,1)
   end do

   max_dip3_error=0.0_dblprec
   do do_dip=1,3
      do mc_mode=1,2
         ! A sweep starts with one field snapshot. For 1/2 the live Q sums
         ! are recomputed after every accepted flip; for 3 the FFT snapshot
         ! is intentionally held for the sweep (documented approximation).
         call update_dipole_field(do_dip,mom,q,qmacro,sweep_field,macro_moments,macro_fields)
         emomM_macro(:,:,1)=macro_moments
         do flip=1,nflip
            i=modulo(flip*5+do_dip,n)+1
            call random_number(random_values)
            trial=2.0_dblprec*random_values-1.0_dblprec
            trial=trial/norm2(trial)
            trial=trial*mmom(i,1)
            before=total_energy(do_dip,mom,q,qmacro)
            after=total_energy_after(do_dip,mom,q,qmacro,i,trial)
            delta=after-before
            call update_dipole_field(do_dip,mom,q,qmacro,field,macro_moments,macro_fields)
            emomM_macro(:,:,1)=macro_moments
            if(mc_mode==1) then
               call calculate_energy(n,1,1,1,0,0,0,0,0,0,0,mom,emom,mmom,i,trial/mmom(i,1), &
                  [0.0_dblprec,0.0_dblprec,0.0_dblprec],de,1,'N',do_dip,Num_macro, &
                  max_num_atom_macro_cell,cell_index,macro_nlistsize,macro_atom_nlist, &
                  emomM_macro,icell,norm,macro_fields(:,1),'N',0,0)
            else
               if(do_dip==3) then
                  de=-dot_product(trial-mom(:,i,1),sweep_field(:,i,1))
               else
                  de=-dot_product(trial-mom(:,i,1),field(:,i,1))
               endif
            endif
            if(do_dip<3) then
               if(abs(de-delta)>2.0e-11_dblprec*max(1.0_dblprec,abs(delta))) then
                  write(*,'(a,3i4,3es22.12)') 'FAIL live dipole MC delta: ',do_dip,mc_mode,flip,de,delta,de-delta
                  error stop 1
               endif
            else
               max_dip3_error=max(max_dip3_error,abs(de-delta))
            endif
            ! Force this trial to be accepted so later checks exercise the
            ! post-acceptance moments within the same sweep.
            mom(:,i,1)=trial
            emom(:,i,1)=trial/mmom(i,1)
         end do
      end do
   end do
   write(*,'(a,es12.4)') 'PASS do_dip=1/2 sequence-of-flips deltas; do_dip=3 max stale-field error=',max_dip3_error

contains

   subroutine make_pair_kernel(kernel)
      real(dblprec), intent(out) :: kernel(3,3,n,n)
      real(dblprec) :: value
      integer :: i,j,mu,nu
      kernel=0.0_dblprec
      do i=1,n
         do j=i+1,n
            do mu=1,3
               do nu=1,3
                  value=0.03_dblprec*sin(real(7*i+11*j+3*mu+nu,dblprec))
                  kernel(nu,mu,j,i)=value
                  kernel(mu,nu,i,j)=value
               end do
            end do
         end do
      end do
   end subroutine make_pair_kernel

   subroutine make_macro_kernel(kernel)
      real(dblprec), intent(out) :: kernel(3,3)
      kernel=reshape([0.11_dblprec,0.02_dblprec,-0.01_dblprec, &
                      0.02_dblprec,0.07_dblprec,0.03_dblprec, &
                     -0.01_dblprec,0.03_dblprec,0.09_dblprec],[3,3])
   end subroutine make_macro_kernel

   subroutine update_dipole_field(path,spins,kernel,macro_kernel,result,macros,macro_b)
      integer, intent(in) :: path
      real(dblprec), intent(in) :: spins(3,n,1),kernel(3,3,n,n),macro_kernel(3,3)
      real(dblprec), intent(out) :: result(3,n,1),macros(3,2),macro_b(3,2)
      integer :: target,source,site,cell,mu,nu
      real(dblprec) :: cell_kernel(3,3)
      result=0.0_dblprec
      if(path==2) then
         macros(:,1)=sum(spins(:,1:n/2,1),dim=2)
         macros(:,2)=sum(spins(:,n/2+1:n,1),dim=2)
      do cell=1,2
            source=3-cell
            if(cell==1) then
               cell_kernel=macro_kernel
            else
               cell_kernel=transpose(macro_kernel)
            endif
            macro_b(:,cell)=matmul(cell_kernel,macros(:,source))
            do site=1,n
               if(cell_index(site)==cell) result(:,site,1)=macro_b(:,cell)
            enddo
         enddo
      else
         do target=1,n
            do source=1,n
               do mu=1,3
                  do nu=1,3
                     result(mu,target,1)=result(mu,target,1)+kernel(nu,mu,source,target)*spins(nu,source,1)
                  enddo
               enddo
            enddo
         enddo
         macros=0.0_dblprec
         macro_b=0.0_dblprec
      endif
   end subroutine update_dipole_field

   real(dblprec) function total_energy(path,spins,kernel,macro_kernel)
      integer, intent(in) :: path
      real(dblprec), intent(in) :: spins(3,n,1),kernel(3,3,n,n),macro_kernel(3,3)
      real(dblprec) :: local_field(3,n,1),macros(3,2),macro_b(3,2)
      call update_dipole_field(path,spins,kernel,macro_kernel,local_field,macros,macro_b)
      total_energy=-0.5_dblprec*sum(spins*local_field)
   end function total_energy

   real(dblprec) function total_energy_after(path,spins,kernel,macro_kernel,site,replacement)
      integer, intent(in) :: path,site
      real(dblprec), intent(in) :: spins(3,n,1),kernel(3,3,n,n),macro_kernel(3,3),replacement(3)
      real(dblprec) :: changed(3,n,1),local_field(3,n,1),macros(3,2),macro_b(3,2)
      changed=spins
      changed(:,site,1)=replacement
      call update_dipole_field(path,changed,kernel,macro_kernel,local_field,macros,macro_b)
      total_energy_after=-0.5_dblprec*sum(changed*local_field)
   end function total_energy_after

end program test_cpu_mc_dipole_delta
