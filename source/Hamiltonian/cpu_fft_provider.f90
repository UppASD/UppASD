!-------------------------------------------------------------------------------
! MODULE: CPUFFTProvider
!> @brief Minimal provider boundary for CPU real-to-complex FFTs.
!>
!> The convolution reference owns the data layout and spectral algebra.  This
!> module owns the provider-specific plan handles and calls, keeping FFTW (and
!> a future MKL provider) out of the convolution and Hamiltonian modules.
!-------------------------------------------------------------------------------
module CPUFFTProvider

   ! fftw3.f03 refers to the complete ISO_C_BINDING namespace, not only the
   ! symbols used by the small provider entry points below.
   use, intrinsic :: iso_c_binding

   implicit none
   private

   include 'fftw3.f03'

   type, public :: cpu_fft_plan_t
      type(C_PTR) :: handle=C_NULL_PTR
   end type cpu_fft_plan_t

   logical :: thread_configuration_read=.false.
   integer :: configured_threads=1
   ! Set when UPPASD_FFT_THREADS asked for threads that cannot be provided.  The provider
   ! never does I/O itself: its query functions are called from inside caller write
   ! statements, and a nested write deadlocks libgfortran's I/O lock.
   character(len=128) :: thread_note=''

   public :: cpu_fft_plan_many_r2c
   public :: cpu_fft_plan_many_c2r
   public :: cpu_fft_execute_r2c
   public :: cpu_fft_execute_c2r
   public :: cpu_fft_plan_destroy
   public :: cpu_fft_provider_name
   public :: cpu_fft_provider_threads
   public :: cpu_fft_provider_thread_note

contains

   pure function cpu_fft_provider_name() result(name)
      character(len=32) :: name

      name='FFTW'
   end function cpu_fft_provider_name


   integer function cpu_fft_provider_threads()
      call configure_fft_threads()
      cpu_fft_provider_threads=configured_threads
   end function cpu_fft_provider_threads


   ! Non-empty when a requested FFT thread count could not be honoured.
   function cpu_fft_provider_thread_note() result(note)
      character(len=128) :: note

      call configure_fft_threads()
      note=thread_note
   end function cpu_fft_provider_thread_note

   logical function cpu_fft_plan_many_r2c(plan,n1,n2,n3,howmany,real_data,complex_data)
      type(cpu_fft_plan_t), intent(inout) :: plan
      integer, intent(in) :: n1,n2,n3,howmany
      real(C_DOUBLE), intent(inout), target :: real_data(:)
      complex(C_DOUBLE_COMPLEX), intent(inout), target :: complex_data(:)
      integer(C_INT) :: n(3), inembed(3), onembed(3)

      call cpu_fft_plan_destroy(plan)
      cpu_fft_plan_many_r2c=.false.
      if (n1 < 1 .or. n2 < 1 .or. n3 < 1 .or. howmany < 1) return
      call configure_fft_threads()

      ! FFTW's C dimensions are reversed so the Fortran first dimension is
      ! the contiguous x/cell dimension.  This matches the UppASD cell map:
      ! cell = x + n1*(y + n2*z).
      n=(/int(n3,C_INT),int(n2,C_INT),int(n1,C_INT)/)
      inembed=n
      onembed=(/int(n3,C_INT),int(n2,C_INT),int(n1/2+1,C_INT)/)
      plan%handle=fftw_plan_many_dft_r2c(3,n,int(howmany,C_INT),real_data, &
         inembed,1,int(n1*n2*n3,C_INT),complex_data,onembed,1, &
         int((n1/2+1)*n2*n3,C_INT),FFTW_ESTIMATE)
      cpu_fft_plan_many_r2c=c_associated(plan%handle)
   end function cpu_fft_plan_many_r2c


   logical function cpu_fft_plan_many_c2r(plan,n1,n2,n3,howmany,complex_data,real_data)
      type(cpu_fft_plan_t), intent(inout) :: plan
      integer, intent(in) :: n1,n2,n3,howmany
      complex(C_DOUBLE_COMPLEX), intent(inout), target :: complex_data(:)
      real(C_DOUBLE), intent(inout), target :: real_data(:)
      integer(C_INT) :: n(3), inembed(3), onembed(3)

      call cpu_fft_plan_destroy(plan)
      cpu_fft_plan_many_c2r=.false.
      if (n1 < 1 .or. n2 < 1 .or. n3 < 1 .or. howmany < 1) return
      call configure_fft_threads()

      n=(/int(n3,C_INT),int(n2,C_INT),int(n1,C_INT)/)
      inembed=(/int(n3,C_INT),int(n2,C_INT),int(n1/2+1,C_INT)/)
      onembed=n
      plan%handle=fftw_plan_many_dft_c2r(3,n,int(howmany,C_INT),complex_data, &
         inembed,1,int((n1/2+1)*n2*n3,C_INT),real_data,onembed,1, &
         int(n1*n2*n3,C_INT),FFTW_ESTIMATE)
      cpu_fft_plan_many_c2r=c_associated(plan%handle)
   end function cpu_fft_plan_many_c2r


   subroutine cpu_fft_execute_r2c(plan,real_data,complex_data)
      type(cpu_fft_plan_t), intent(in) :: plan
      real(C_DOUBLE), intent(inout), target :: real_data(:)
      complex(C_DOUBLE_COMPLEX), intent(inout), target :: complex_data(:)

      call fftw_execute_dft_r2c(plan%handle,real_data,complex_data)
   end subroutine cpu_fft_execute_r2c


   subroutine cpu_fft_execute_c2r(plan,complex_data,real_data)
      type(cpu_fft_plan_t), intent(in) :: plan
      complex(C_DOUBLE_COMPLEX), intent(inout), target :: complex_data(:)
      real(C_DOUBLE), intent(inout), target :: real_data(:)

      call fftw_execute_dft_c2r(plan%handle,complex_data,real_data)
   end subroutine cpu_fft_execute_c2r


   subroutine cpu_fft_plan_destroy(plan)
      type(cpu_fft_plan_t), intent(inout) :: plan

      if (c_associated(plan%handle)) call fftw_destroy_plan(plan%handle)
      plan%handle=C_NULL_PTR
   end subroutine cpu_fft_plan_destroy


   subroutine configure_fft_threads()
      character(len=32) :: env_value
      integer :: env_status, read_status, requested
#ifdef UPPASD_FFTW_THREADS
      integer(C_INT) :: init_status
#endif

      if (thread_configuration_read) return
      configured_threads=1
      env_value=''
      call get_environment_variable('UPPASD_FFT_THREADS',env_value,status=env_status)
      if (env_status == 0) then
         read(env_value,*,iostat=read_status) requested
         if (read_status == 0 .and. requested > 0) configured_threads=requested
      endif
#ifdef UPPASD_FFTW_THREADS
      init_status=fftw_init_threads()
      if (init_status /= 0_C_INT) then
         call fftw_plan_with_nthreads(int(configured_threads,C_INT))
      else
         if (configured_threads > 1) thread_note='UPPASD_FFT_THREADS ignored: fftw_init_threads failed'
         configured_threads=1
      endif
#else
      ! A serial-only FFTW installation is still a valid provider. Keeping
      ! the reported count at one makes the thread ownership explicit.
      if (configured_threads > 1) thread_note= &
         'UPPASD_FFT_THREADS ignored: this build has no threaded FFTW library (libfftw3_threads/libfftw3_omp)'
      configured_threads=1
#endif
      thread_configuration_read=.true.
   end subroutine configure_fft_threads

end module CPUFFTProvider
