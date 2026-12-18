!------------------------------------------------------------------------------------
!> @brief Anti-aliasing filter for the sampling of S(q,t) (sc_filter)
!> @details
!> Without filtering, S(q,t) is sampled as instantaneous snapshots every sc_step
!> time steps, so every precession frequency above the Nyquist frequency folds
!> back into the sampled range. With sc_filter = K > 0 each dynamic sample is
!> instead a weighted average of the moments over the preceding
!> L = K*(sc_step-1)+1 time steps, with weights h given by a box of length
!> sc_step convolved with itself K times (normalized to unit sum). Since the
!> spatial Fourier transform is linear, filtering the moments in real space is
!> the same as filtering m(q,t), at O(Natom) cost per step.
!>
!> The amplitude response is H(w) = [sin(w R dt/2) / (R sin(w dt/2))]^K with
!> R = sc_step. Its zeros sit at multiples of the sampling frequency, where the
!> frequencies that would alias onto low energies are. The passband droop is
!> divided out of the spectra afterwards (sc_filter_correct).
!>
!> At most K output windows overlap, so K accumulators of shape
!> (3,Natom,Mensemble) are kept; an accumulator is overwritten at the first
!> step of its window, so nothing grows with the run length.
!------------------------------------------------------------------------------------
module Correlation_filter
   use Parameters
   use Profiling
   use Correlation_type
   !
   implicit none

   private

   public :: filter_setup, filter_accumulate, filter_ready, filter_slot, filter_correct

contains

   !---------------------------------------------------------------------------------
   !> @brief Build the filter weights and report its response on the written range
   !---------------------------------------------------------------------------------
   subroutine filter_setup(cc, delta_t)
      use Constants, only : pi, hbar_mev
      use Omegas, only : sc_nw_print
      implicit none
      type(corr_t), intent(inout) :: cc
      real(dblprec), intent(in) :: delta_t   !< Time step of the dynamics (s)

      integer :: R, K, Lh, ik, j, nwp, i_stat
      real(dblprec), dimension(:), allocatable :: tmp
      real(dblprec) :: fs, leak, droop

      if (cc%sc_filter<=0) return
      if (cc%sc_filter>4) then
         write(*,'(1x,a)') 'ERROR: sc_filter must be between 0 and 4'
         stop
      end if
      if (cc%sc_local_axis_mix>0.0_dblprec) then
         write(*,'(1x,a)') 'ERROR: sc_filter cannot be combined with a moving local axis (sc_local_axis_mix>0)'
         stop
      end if

      R = cc%sc_step
      K = cc%sc_filter
      Lh = K*(R-1)+1
      cc%filt_dt = delta_t

      ! h = box * box * ... (K times), built from integer counts and normalized
      ! once, so that the GPU construction gives identical weights
      allocate(tmp(Lh))
      if (allocated(cc%filt_h)) deallocate(cc%filt_h)
      allocate(cc%filt_h(0:Lh-1),stat=i_stat)
      call memocc(i_stat,product(shape(cc%filt_h))*kind(cc%filt_h),'filt_h','filter_setup')
      cc%filt_h = 0.0_dblprec
      cc%filt_h(0:R-1) = 1.0_dblprec
      do ik=2,K
         tmp = 0.0_dblprec
         do j=0,(ik-1)*(R-1)
            tmp(j+1:j+R) = tmp(j+1:j+R) + cc%filt_h(j)
         end do
         cc%filt_h(0:Lh-1) = tmp(1:Lh)
      end do
      cc%filt_h = cc%filt_h/sum(cc%filt_h)
      deallocate(tmp)

      ! Response on the written frequency range
      fs = 2.0_dblprec*pi/(R*delta_t)
      nwp = sc_nw_print(cc%nw, cc%w)
      leak = 0.0_dblprec
      do j=2,nwp
         leak = max(leak, response2(cc, fs-cc%w(j))/response2(cc, cc%w(j)))
      end do
      droop = response2(cc, cc%w(nwp))
      write(*,'(1x,a,i2,a,i8,a,es10.3,a)') 'S(q,t) anti-aliasing filter: order ',K,', window ',Lh, &
         ' steps (',Lh*delta_t,' s)'
      write(*,'(1x,a,f10.3,a,es10.3,a,es10.3)') '  up to ',hbar_mev*cc%w(nwp),' meV: |H|^2 droop ',droop, &
         ', worst alias leakage ',leak
      if (cc%sc_filter_correct=='Y') write(*,'(1x,a)') '  the droop is divided out of the spectra'
   end subroutine filter_setup

   !---------------------------------------------------------------------------------
   !> @brief |H(w)|^2 of the filter for angular frequency w (rad/s)
   !---------------------------------------------------------------------------------
   real(dblprec) function response2(cc, w)
      implicit none
      type(corr_t), intent(in) :: cc
      real(dblprec), intent(in) :: w
      real(dblprec) :: x, den
      x = 0.5_dblprec*w*cc%filt_dt
      den = cc%sc_step*sin(x)
      if (abs(den)<1.0e-300_dblprec) then
         response2 = 1.0_dblprec
      else
         response2 = (sin(cc%sc_step*x)/den)**(2*cc%sc_filter)
      end if
   end function response2

   !---------------------------------------------------------------------------------
   !> @brief True if mstep is a sampling step whose filter window lies inside the run
   !---------------------------------------------------------------------------------
   logical function filter_ready(cc, mstep)
      implicit none
      type(corr_t), intent(in) :: cc
      integer, intent(in) :: mstep
      filter_ready = .true.
      if (cc%sc_filter<=0) return
      filter_ready = mod(mstep,cc%sc_step)==0 .and. &
         mstep-(cc%sc_filter*(cc%sc_step-1)+1)+1 >= cc%filt_t0
   end function filter_ready

   !---------------------------------------------------------------------------------
   !> @brief Accumulator holding the sample that ends at step t_n (a multiple of sc_step)
   !---------------------------------------------------------------------------------
   integer function filter_slot(cc, t_n)
      implicit none
      type(corr_t), intent(in) :: cc
      integer, intent(in) :: t_n
      filter_slot = mod(t_n/cc%sc_step, cc%sc_filter) + 1
   end function filter_slot

   !---------------------------------------------------------------------------------
   !> @brief Add the moments of step mstep to every pending filtered sample
   !---------------------------------------------------------------------------------
   subroutine filter_accumulate(cc, Natom, Mensemble, SA, mstep, delta_t)
      implicit none
      type(corr_t), intent(inout) :: cc
      integer, intent(in) :: Natom, Mensemble, mstep
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: SA
      real(dblprec), intent(in) :: delta_t

      integer :: R, Lh, n, t_n, ik, islot, i_stat

      R = cc%sc_step
      Lh = cc%sc_filter*(R-1)+1
      if (.not.allocated(cc%filt_acc)) then
         allocate(cc%filt_acc(3,Natom,Mensemble,cc%sc_filter),stat=i_stat)
         call memocc(i_stat,product(shape(cc%filt_acc))*kind(cc%filt_acc),'filt_acc','filter_accumulate')
         cc%filt_acc = 0.0_dblprec
         cc%filt_t0 = mstep
      end if
      if (abs(delta_t-cc%filt_dt) > 1.0e-12_dblprec*cc%filt_dt) then
         write(*,'(1x,a)') 'ERROR: sc_filter requires a constant time step'
         stop
      end if

      ! Samples t_n = n*R whose window [t_n-Lh+1, t_n] contains mstep
      do n=(mstep+R-1)/R, (mstep+Lh-1)/R
         t_n = n*R
         ik = t_n-mstep
         islot = filter_slot(cc, t_n)
         if (ik==Lh-1) then
            cc%filt_acc(:,:,:,islot) = cc%filt_h(ik)*SA
         else
            cc%filt_acc(:,:,:,islot) = cc%filt_acc(:,:,:,islot) + cc%filt_h(ik)*SA
         end if
      end do
   end subroutine filter_accumulate

   !---------------------------------------------------------------------------------
   !> @brief Divide the filter droop out of the S(q,w) amplitudes
   !> @details Each amplitude slice j is divided by |H(w)|, where w is the signed
   !> frequency of slice j (slices above the Nyquist index hold negative w).
   !---------------------------------------------------------------------------------
   subroutine filter_correct(cc)
      use Constants, only : pi
      implicit none
      type(corr_t), intent(inout) :: cc

      integer :: j
      real(dblprec) :: fs, w, hinv

      if (cc%sc_filter<=0 .or. cc%sc_filter_correct/='Y') return
      fs = 2.0_dblprec*pi/(cc%sc_step*cc%filt_dt)
      do j=1,cc%nw
         w = cc%w(j)
         if (w>0.5_dblprec*fs) w = fs-w
         hinv = 1.0_dblprec/sqrt(response2(cc, w))
         if (allocated(cc%m_kw)) cc%m_kw(:,:,j) = cc%m_kw(:,:,j)*hinv
         if (allocated(cc%m_kw_proj)) cc%m_kw_proj(:,:,:,j) = cc%m_kw_proj(:,:,:,j)*hinv
         if (allocated(cc%m_kw_projch)) cc%m_kw_projch(:,:,:,j) = cc%m_kw_projch(:,:,:,j)*hinv
      end do
   end subroutine filter_correct

end module Correlation_filter
