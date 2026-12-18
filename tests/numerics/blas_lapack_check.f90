! Host BLAS/LAPACK acceptance test.
!
! Calls the routines UppASD uses (xGEMM, xGESV, xSYEV, xGEEV, xHEEV, xPOTRF) through
! whatever BLAS/LAPACK the build resolved and compares against analytically known
! results.  All integer arguments are *default* INTEGER: this is the LP64 interface
! UppASD is written against, so an ILP64 library (64-bit integer arguments) produces
! garbage dimensions here and fails.  Exit status 0 = pass, 1 = numerical failure.
!
! It is compiled twice: at configure time (try_run) to qualify a candidate library, and
! as the `blas-lapack-numerics` ctest of the real build.
program blas_lapack_check
   implicit none
   integer, parameter :: dp = kind(1.0d0), sp = kind(1.0)
   integer :: nfail
   nfail = 0

   call check_dgemm()
   call check_dgesv()
   call check_dsyev()
   call check_dgeev()
   call check_zgemm()
   call check_zheev()
   call check_zpotrf()
   call check_sgemm()
   call check_ssyev()

   if (nfail == 0) then
      write (*, '(a)') 'BLAS_LAPACK_CHECK PASS'
   else
      write (*, '(a,i0,a)') 'BLAS_LAPACK_CHECK FAIL (', nfail, ' check(s))'
      stop 1
   end if

contains

   subroutine report(name, err, tol)
      character(*), intent(in) :: name
      real(dp), intent(in) :: err, tol
      if (.not. (err <= tol)) then      ! also catches NaN
         write (*, '(a,a,es10.3,a,es8.1)') 'FAIL ', name, err, ' > tol ', tol
         nfail = nfail + 1
      else
         write (*, '(a,a,es10.3)') 'ok   ', name, err
      end if
   end subroutine report

   subroutine check_dgemm()
      ! [1 2;3 4]*[5 6;7 8] = [19 22;43 50]
      real(dp) :: a(2, 2), b(2, 2), c(2, 2), ref(2, 2)
      a = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [2, 2], order=[2, 1])
      b = reshape([5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp], [2, 2], order=[2, 1])
      ref = reshape([19.0_dp, 22.0_dp, 43.0_dp, 50.0_dp], [2, 2], order=[2, 1])
      c = -99.0_dp
      call dgemm('N', 'N', 2, 2, 2, 1.0_dp, a, 2, b, 2, 0.0_dp, c, 2)
      call report('dgemm', maxval(abs(c - ref)), 1.0e-13_dp)
   end subroutine check_dgemm

   subroutine check_dgesv()
      ! [3 2;1 2] x = [7;5]  ->  x = [1;2]
      real(dp) :: a(2, 2), b(2, 1)
      integer :: ipiv(2), info
      a = reshape([3.0_dp, 2.0_dp, 1.0_dp, 2.0_dp], [2, 2], order=[2, 1])
      b(:, 1) = [7.0_dp, 5.0_dp]
      call dgesv(2, 1, a, 2, ipiv, b, 2, info)
      if (info /= 0) then
         call report('dgesv(info)', 1.0_dp, 0.0_dp)
      else
         call report('dgesv', maxval(abs(b(:, 1) - [1.0_dp, 2.0_dp])), 1.0e-13_dp)
      end if
   end subroutine check_dgesv

   subroutine check_dsyev()
      ! 1D Laplacian, eigenvalues 2 - sqrt(2), 2, 2 + sqrt(2)
      real(dp) :: a(3, 3), w(3), work(64), ref(3)
      integer :: info
      a = 0.0_dp
      a(1, 1) = 2.0_dp; a(2, 2) = 2.0_dp; a(3, 3) = 2.0_dp
      a(1, 2) = -1.0_dp; a(2, 1) = -1.0_dp; a(2, 3) = -1.0_dp; a(3, 2) = -1.0_dp
      ref = [2.0_dp - sqrt(2.0_dp), 2.0_dp, 2.0_dp + sqrt(2.0_dp)]
      call dsyev('V', 'U', 3, a, 3, w, work, 64, info)
      if (info /= 0) then
         call report('dsyev(info)', 1.0_dp, 0.0_dp)
      else
         call report('dsyev', maxval(abs(w - ref)), 1.0e-13_dp)
         ! eigenvectors are orthonormal
         call report('dsyev(vectors)', maxval(abs(matmul(transpose(a), a) - eye3())), 1.0e-13_dp)
      end if
   end subroutine check_dsyev

   function eye3() result(e)
      real(dp) :: e(3, 3)
      integer :: i
      e = 0.0_dp
      do i = 1, 3
         e(i, i) = 1.0_dp
      end do
   end function eye3

   subroutine check_dgeev()
      ! rotation by 90 degrees: eigenvalues +-i
      real(dp) :: a(2, 2), wr(2), wi(2), vl(1, 1), vr(2, 2), work(64)
      integer :: info
      a = reshape([0.0_dp, -1.0_dp, 1.0_dp, 0.0_dp], [2, 2], order=[2, 1])
      call dgeev('N', 'N', 2, a, 2, wr, wi, vl, 1, vr, 2, work, 64, info)
      if (info /= 0) then
         call report('dgeev(info)', 1.0_dp, 0.0_dp)
      else
         call report('dgeev', max(maxval(abs(wr)), abs(maxval(abs(wi)) - 1.0_dp)), 1.0e-13_dp)
      end if
   end subroutine check_dgeev

   subroutine check_zgemm()
      ! [1+i 0;0 2] * [1-i 0;0 3i] = [2 0;0 6i]
      complex(dp) :: a(2, 2), b(2, 2), c(2, 2), ref(2, 2)
      a = (0.0_dp, 0.0_dp); b = a; ref = a
      a(1, 1) = (1.0_dp, 1.0_dp); a(2, 2) = (2.0_dp, 0.0_dp)
      b(1, 1) = (1.0_dp, -1.0_dp); b(2, 2) = (0.0_dp, 3.0_dp)
      ref(1, 1) = (2.0_dp, 0.0_dp); ref(2, 2) = (0.0_dp, 6.0_dp)
      c = (-99.0_dp, 0.0_dp)
      call zgemm('N', 'N', 2, 2, 2, (1.0_dp, 0.0_dp), a, 2, b, 2, (0.0_dp, 0.0_dp), c, 2)
      call report('zgemm', maxval(abs(c - ref)), 1.0e-13_dp)
   end subroutine check_zgemm

   subroutine check_zheev()
      ! [2 i;-i 2] has eigenvalues 1 and 3
      complex(dp) :: a(2, 2), work(64)
      real(dp) :: w(2), rwork(16)
      integer :: info
      a(1, 1) = (2.0_dp, 0.0_dp); a(1, 2) = (0.0_dp, 1.0_dp)
      a(2, 1) = (0.0_dp, -1.0_dp); a(2, 2) = (2.0_dp, 0.0_dp)
      call zheev('V', 'U', 2, a, 2, w, work, 64, rwork, info)
      if (info /= 0) then
         call report('zheev(info)', 1.0_dp, 0.0_dp)
      else
         call report('zheev', maxval(abs(w - [1.0_dp, 3.0_dp])), 1.0e-13_dp)
      end if
   end subroutine check_zheev

   subroutine check_zpotrf()
      ! A = [2 -i;i 2] = L L^H with L11 = sqrt(2), L21 = i/sqrt(2), L22 = sqrt(3/2)
      complex(dp) :: a(2, 2)
      integer :: info
      real(dp) :: err
      a(1, 1) = (2.0_dp, 0.0_dp); a(2, 1) = (0.0_dp, 1.0_dp)
      a(1, 2) = (0.0_dp, -1.0_dp); a(2, 2) = (2.0_dp, 0.0_dp)
      call zpotrf('L', 2, a, 2, info)
      if (info /= 0) then
         call report('zpotrf(info)', 1.0_dp, 0.0_dp)
      else
         err = max(abs(a(1, 1) - sqrt(2.0_dp)), &
                   abs(a(2, 1) - cmplx(0.0_dp, 1.0_dp/sqrt(2.0_dp), dp)), &
                   abs(a(2, 2) - sqrt(1.5_dp)))
         call report('zpotrf', err, 1.0e-13_dp)
      end if
   end subroutine check_zpotrf

   subroutine check_sgemm()
      real(sp) :: a(2, 2), b(2, 2), c(2, 2), ref(2, 2)
      a = reshape([1.0_sp, 2.0_sp, 3.0_sp, 4.0_sp], [2, 2], order=[2, 1])
      b = reshape([5.0_sp, 6.0_sp, 7.0_sp, 8.0_sp], [2, 2], order=[2, 1])
      ref = reshape([19.0_sp, 22.0_sp, 43.0_sp, 50.0_sp], [2, 2], order=[2, 1])
      c = -99.0_sp
      call sgemm('N', 'N', 2, 2, 2, 1.0_sp, a, 2, b, 2, 0.0_sp, c, 2)
      call report('sgemm', real(maxval(abs(c - ref)), dp), 1.0e-5_dp)
   end subroutine check_sgemm

   subroutine check_ssyev()
      real(sp) :: a(2, 2), w(2), work(64)
      integer :: info
      a = reshape([2.0_sp, 1.0_sp, 1.0_sp, 2.0_sp], [2, 2])
      call ssyev('N', 'U', 2, a, 2, w, work, 64, info)
      if (info /= 0) then
         call report('ssyev(info)', 1.0_dp, 0.0_dp)
      else
         call report('ssyev', real(maxval(abs(w - [1.0_sp, 3.0_sp])), dp), 1.0e-5_dp)
      end if
   end subroutine check_ssyev

end program blas_lapack_check
