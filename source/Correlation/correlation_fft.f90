!------------------------------------------------------------------------------------
!> @brief FFT version of the S(q,t) -> S(q,w) transform (sc_transform F)
!> @details
!> The direct transform (corr_kernel_time) evaluates, for every element e,
!>    kw(e,j) = sum_{t=0}^{L-1} exp(+i w_j t dt) win(t) kt(e,t),   w_j = 2 pi j/(nw dt),
!> with L = sc_max_nstep >= nw. Since exp(+i w_j t dt) only depends on t mod nw,
!> the windowed series is folded to length nw and the sum becomes a backward
!> (exp(+i...)) DFT of length nw, computed here in O(nw log nw):
!> radix-2 for powers of two, Bluestein's algorithm (via radix-2 convolutions)
!> for any other length. Requires a uniform frequency mesh and time step.
!------------------------------------------------------------------------------------
module Correlation_fft
   use Parameters
   use Constants, only : pi
   !
   implicit none

   private

   public :: fft_time_transform, fft_time_transform_inplace

   !> Precomputed data for a backward DFT of length n
   type fft_plan_t
      integer :: n = 0, m = 0                              !< length, Bluestein FFT length (0: radix-2)
      complex(dblprec), dimension(:), allocatable :: chirp !< exp(+i pi k^2/n)
      complex(dblprec), dimension(:), allocatable :: bfft  !< FFT of the conjugate chirp kernel
   end type fft_plan_t

contains

   !---------------------------------------------------------------------------------
   !> @brief kw(e,:) = folded, windowed backward DFT of kt(e,:) for all elements
   !---------------------------------------------------------------------------------
   subroutine fft_time_transform(nelem, nw, nt, win, kt, kw)
      implicit none
      integer, intent(in) :: nelem, nw, nt
      real(dblprec), dimension(nt), intent(in) :: win          !< window per time step
      complex(dblprec), dimension(nelem,nt), intent(in) :: kt
      complex(dblprec), dimension(nelem,nw), intent(out) :: kw

      integer, parameter :: nb = 16   ! elements per block (contiguous reads of kt)
      integer :: e0, ne, k, t, r
      type(fft_plan_t) :: plan
      complex(dblprec), dimension(:,:), allocatable :: buf

      call plan_setup(plan, nw)

      !$omp parallel do default(shared) private(e0,ne,k,t,r,buf) schedule(dynamic)
      do e0=1,nelem,nb
         ne = min(nb, nelem-e0+1)
         allocate(buf(nw,ne))
         buf = (0.0_dblprec,0.0_dblprec)
         ! Fold the windowed series modulo nw
         do t=1,nt
            r = mod(t-1,nw)+1
            do k=1,ne
               buf(r,k) = buf(r,k) + win(t)*kt(e0+k-1,t)
            end do
         end do
         do k=1,ne
            call fft_backward(plan, buf(:,k))
         end do
         do r=1,nw
            kw(e0:e0+ne-1,r) = buf(r,1:ne)
         end do
         deallocate(buf)
      end do
      !$omp end parallel do
   end subroutine fft_time_transform

   !---------------------------------------------------------------------------------
   !> @brief In-place variant (nw <= nt): the transform of a(e,1:nt) is stored in
   !> a(e,1:nw); a(e,nw+1:nt) is zeroed
   !---------------------------------------------------------------------------------
   subroutine fft_time_transform_inplace(nelem, nw, nt, win, a)
      implicit none
      integer, intent(in) :: nelem, nw, nt
      real(dblprec), dimension(nt), intent(in) :: win
      complex(dblprec), dimension(nelem,nt), intent(inout) :: a

      integer, parameter :: nb = 16
      integer :: e0, ne, k, t, r
      type(fft_plan_t) :: plan
      complex(dblprec), dimension(:,:), allocatable :: buf

      call plan_setup(plan, nw)

      !$omp parallel do default(shared) private(e0,ne,k,t,r,buf) schedule(dynamic)
      do e0=1,nelem,nb
         ne = min(nb, nelem-e0+1)
         allocate(buf(nw,ne))
         buf = (0.0_dblprec,0.0_dblprec)
         ! Fold the windowed series modulo nw, as fft_time_transform
         do t=1,nt
            r = mod(t-1,nw)+1
            do k=1,ne
               buf(r,k) = buf(r,k) + win(t)*a(e0+k-1,t)
            end do
         end do
         do k=1,ne
            call fft_backward(plan, buf(:,k))
         end do
         do r=1,nw
            a(e0:e0+ne-1,r) = buf(r,1:ne)
         end do
         a(e0:e0+ne-1,nw+1:nt) = (0.0_dblprec,0.0_dblprec)
         deallocate(buf)
      end do
      !$omp end parallel do
   end subroutine fft_time_transform_inplace

   !---------------------------------------------------------------------------------
   !> @brief Prepare a backward DFT of length n
   !---------------------------------------------------------------------------------
   subroutine plan_setup(plan, n)
      implicit none
      type(fft_plan_t), intent(inout) :: plan
      integer, intent(in) :: n
      integer :: k
      integer(8) :: k2

      plan%n = n
      plan%m = 0
      if (iand(n, n-1) == 0) return
      ! Bluestein: y_j = c_j sum_k (x_k c_k) conjg(c_{j-k}), c_k = exp(+i pi k^2/n),
      ! as a circular convolution of length m >= 2n-1 (a power of two)
      plan%m = 1
      do while (plan%m < 2*n-1)
         plan%m = 2*plan%m
      end do
      allocate(plan%chirp(0:n-1), plan%bfft(0:plan%m-1))
      do k=0,n-1
         k2 = mod(int(k,8)*int(k,8), 2_8*n)   ! exact phase k^2 mod 2n
         plan%chirp(k) = exp(cmplx(0.0_dblprec, pi*real(k2,dblprec)/n, dblprec))
      end do
      plan%bfft = (0.0_dblprec,0.0_dblprec)
      plan%bfft(0:n-1) = conjg(plan%chirp)
      plan%bfft(plan%m-n+1:plan%m-1) = conjg(plan%chirp(n-1:1:-1))
      call fft_radix2(plan%bfft, -1)
   end subroutine plan_setup

   !---------------------------------------------------------------------------------
   !> @brief In-place backward DFT, x_j <- sum_k x_k exp(+2 pi i jk/n)
   !---------------------------------------------------------------------------------
   subroutine fft_backward(plan, x)
      implicit none
      type(fft_plan_t), intent(in) :: plan
      complex(dblprec), dimension(0:plan%n-1), intent(inout) :: x
      complex(dblprec), dimension(:), allocatable :: a
      integer :: n

      n = plan%n
      if (plan%m == 0) then
         call fft_radix2(x, +1)
         return
      end if
      allocate(a(0:plan%m-1))
      a = (0.0_dblprec,0.0_dblprec)
      a(0:n-1) = x*plan%chirp
      call fft_radix2(a, -1)
      a = a*plan%bfft
      call fft_radix2(a, +1)
      x = plan%chirp*a(0:n-1)/plan%m
      deallocate(a)
   end subroutine fft_backward

   !---------------------------------------------------------------------------------
   !> @brief In-place iterative radix-2 DFT of a power-of-two length, sign of the
   !> exponent given by isign (+1 backward, -1 forward), unnormalized
   !---------------------------------------------------------------------------------
   subroutine fft_radix2(x, isign)
      implicit none
      complex(dblprec), dimension(0:), intent(inout) :: x
      integer, intent(in) :: isign
      integer :: n, i, j, k, len, half
      complex(dblprec) :: w, u, v

      n = size(x)
      ! Bit-reversal permutation
      j = 0
      do i=1,n-1
         k = n/2
         do while (iand(j,k) /= 0)
            j = ieor(j,k)
            k = k/2
         end do
         j = ior(j,k)
         if (i < j) then
            u = x(i); x(i) = x(j); x(j) = u
         end if
      end do
      ! Butterflies
      len = 2
      do while (len <= n)
         half = len/2
         do k=0,half-1
            w = exp(cmplx(0.0_dblprec, isign*2.0_dblprec*pi*k/len, dblprec))
            do i=0,n-1,len
               u = x(i+k)
               v = x(i+k+half)*w
               x(i+k) = u+v
               x(i+k+half) = u-v
            end do
         end do
         len = 2*len
      end do
   end subroutine fft_radix2

end module Correlation_fft
