!-------------------------------------------------------------------------------
! MODULE: AUTOCORRELATION
!> Routines for performing autocorrelation sampling
!! @todo Consider averaging over multiple ensembles
!> @authors
!> Johan Hellsvik, Anders Bergman
!> @copyright
!> GNU Public License.
!-------------------------------------------------------------------------------
module AutoCorrelation
   use Parameters
   use Profiling
   !
   implicit none
   !
   !From input
   integer :: nspinwait
   integer, dimension(:), allocatable :: spinwaitt
   character(len=35) :: twfile                  !< File name for autocorrelation waiting times
   character(len=1) :: do_autocorr              !< Perform autocorrelation (Y/N)
   ! Printing definitions
   integer :: ac_step !< Interval for sampling average magnetization
   integer :: ac_buff !< Buffer size for average magnetization
   character(len=1) :: ac_logsamp !< Sample autocorrelation at logarithmically spaced lags t-t_w for each waiting time (Y/N)
   integer :: ac_logpts   !< Number of lag points per decade when ac_logsamp=Y
   !Derived (ac_logsamp=Y): sorted, unique steps at which the autocorrelation is sampled,
   !expressed in the same convention as spinwaitt, i.e. sampled when mstep-1 == ac_tsamp(i)
   integer :: ac_nsamp
   !Set by the GPU driver (chelper) when the autocorrelation is sampled and written by the
   !GPU measurement code; the Fortran side must then neither sample nor print it, since the
   !host copies of the moments are stale and both would write autocorr.simid.out
   logical :: ac_on_device = .false.
   integer, dimension(:), allocatable :: ac_tsamp
   !From simulation
   integer :: n0spinwait
   real(dblprec), dimension(:,:,:), allocatable :: spinwait !< Data for autocorrelation analysis
   !
   real(dblprec), dimension(:,:,:), allocatable   :: autocorr_buff        !< Buffer for average magnetizations
   real(dblprec), dimension(:), allocatable       :: indxb_ac       !< Step counter forautocorrelation
   integer :: bcount_ac    !< Counter of buffer for autocorrelation
   !
   public

contains

   !> Allocates the array spinwait that hold sampled moments for different waiting times
   subroutine allocate_autocorr(Natom,Mensemble)

      !.. Implicit declarations
      implicit none

      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble !< Number of ensembles

      !.. Local scalars
      integer :: i_stat

      ! Allocate spin_ arrays

      allocate(spinwait(3,Natom,nspinwait),stat=i_stat)
      call memocc(i_stat,product(shape(spinwait))*kind(spinwait),'spinwait','autocorr_allocate')
      if (do_autocorr=='Y') then
         allocate(autocorr_buff(nspinwait,ac_buff,Mensemble),stat=i_stat)
         call memocc(i_stat,product(shape(autocorr_buff))*kind(autocorr_buff),'autocorr_buff','autocorr_allocate')
         autocorr_buff=0.0_dblprec
         allocate(indxb_ac(ac_buff),stat=i_stat)
         call memocc(i_stat,product(shape(indxb_ac))*kind(indxb_ac),'indxb_ac','autocorr_allocate')
         indxb_ac=0
      end if
      bcount_ac=1

      if (do_autocorr=='Y' .and. ac_logsamp=='Y') call setup_ac_logsamp()

     !   i_all=-product(shape(autocorr_buff))*kind(autocorr_buff)
     !   deallocate(autocorr_buff,stat=i_stat)
     !   call memocc(i_stat,i_all,'autocorr_buff','prn_autocorr')

   end subroutine allocate_autocorr


   !> Initializes the array spinwait for sampling moments during different waiting times
   subroutine autocorr_init(Natom, Mensemble, simid, rstep, initmag, emom)

      !.. Implicit declarations
      implicit none

      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble !< Number of ensembles
      character(len=8), intent(in) :: simid !< Name of simulation
      integer, intent(in) :: rstep !< Starting simulation step
      integer, intent(in) :: initmag !< Mode of initialization of magnetic moments (1-4)
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: emom   !< Current unit moment vector

      !.. Local scalars
      character(len=30) :: filn
      integer :: i,j

      ! If new simulation, reset arrays
      if(initmag==1.or.initmag==2.or.initmag==3.or.initmag==5.or.initmag==4) then
         j=1
         write (filn,'(''spin.'',a,''.'',i1,''.out'')') trim(simid), j
         !open(ofileno, file=filn, status="new")
         open(ofileno, file=filn)
         do i=1,Natom
            spinwait(1:3,i,1) = emom(1:3,i,1)
            write(ofileno,10001) emom(1:3,i,1)
            do j=2,nspinwait
               spinwait(1,i,j)=0.0_dblprec
               spinwait(2,i,j)=0.0_dblprec
               spinwait(3,i,j)=0.0_dblprec
            end do
         enddo
         close(ofileno)
         n0spinwait = 1
      else
         ! else continue from last waiting time
         i=1
         do
            if(spinwaitt(i).ge.rstep) exit
            if(i.gt.nspinwait) exit
            i=i+1
         end do
         n0spinwait = i-1
         write(*,*) "n0spinwait ", n0spinwait
         do j=1,n0spinwait
            if (j.lt.10) then
               write (filn,'(''spin.'',a,''.'',i1,''.out'')') trim(simid), j
            else
               write (filn,'(''spin.'',a,''.'',i2,''.out'')') trim(simid), j
            end if
            open(ofileno, file=filn, status="old")
            do i=1,Natom
               read(ofileno,10001) spinwait(1:3,i,j)
            enddo
            close(ofileno)
         end do
         do j=n0spinwait+1,nspinwait
            do i=1,Natom
               spinwait(1,i,j)=0.0_dblprec
               spinwait(2,i,j)=0.0_dblprec
               spinwait(3,i,j)=0.0_dblprec
            end do
         end do
      end if
      10001 format (3es16.8)
   end subroutine autocorr_init


   !> Samples the magnetic moments for given waiting times
   subroutine autocorr_sample(Natom, Mensemble, simid, mstep, emom)

      !.. Implicit declarations
      implicit none

      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble !< Number of ensembles
      character(len=8), intent(in) :: simid !< Name of simulation
      integer, intent(in) :: mstep !< Current simulation step
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: emom   !< Current unit moment vector

      !.. Local scalars
      character(len=30) :: filn
      integer :: i,j

      ! Loop over waiting times
      do j=n0spinwait,nspinwait
         if(mstep.eq.spinwaitt(j)) then
            if (j.lt.10) then
               write (filn,'(''spin.'',a,''.'',i1,''.out'')') trim(simid), j
            else
               write (filn,'(''spin.'',a,''.'',i2,''.out'')') trim(simid), j
            end if

            !open(ofileno, file=filn, status="new")
            open(ofileno, file=filn)
            do i=1,Natom
               spinwait(1:3,i,j) = emom(1:3,i,1)
               write(ofileno,10001) emom(1:3,i,1)
            enddo
            close(ofileno)
         end if
      end do
      10001 format (3es16.8)
   end subroutine autocorr_sample

   !---------------------------------------------------------------------------------
   ! SUBROUTINE: setup_ac_logsamp
   !> Build the list of sampling steps for logarithmic autocorrelation sampling.
   !> For every waiting time t_w the lags tau = 0 and tau = nint(10**(k/ac_logpts)),
   !> k=0,1,2,..., are generated, giving ac_logpts points per decade in t-t_w
   !> (dense, i.e. every step, for the lowest lags where 10**(k/P) rounds to the
   !> same integer). The union over all waiting times of t_w+tau is stored, sorted
   !> and without duplicates, in ac_tsamp. At every such step the correlation with
   !> all waiting times is computed, so the autocorr.simid.out format is unchanged.
   !---------------------------------------------------------------------------------
   subroutine setup_ac_logsamp()

      implicit none

      integer, parameter :: tau_max = 1000000000 !< Upper bound on lags (~ huge(int)/2)
      integer :: ntau, nall, k, j, i, n, tau, tmp, i_stat
      integer, dimension(:), allocatable :: taus, tall

      if (ac_logpts<1) then
         write(*,*) 'ERROR: ac_logpts must be >= 1, got ', ac_logpts
         stop
      end if

      ! Lag grid, common to all waiting times
      allocate(taus(10*ac_logpts+2))
      ntau = 1
      taus(1) = 0
      k = 0
      do
         tau = nint(10.0_dblprec**(real(k,dblprec)/real(ac_logpts,dblprec)))
         if (tau > tau_max) exit
         if (tau > taus(ntau)) then
            if (ntau == size(taus)) call grow(taus)
            ntau = ntau + 1
            taus(ntau) = tau
         end if
         k = k + 1
      end do

      ! Union over waiting times of t_w + tau (avoid integer overflow)
      allocate(tall(ntau*nspinwait))
      nall = 0
      do j=1,nspinwait
         do i=1,ntau
            if (taus(i) > huge(tau) - spinwaitt(j)) exit
            nall = nall + 1
            tall(nall) = spinwaitt(j) + taus(i)
         end do
      end do

      ! Sort (insertion sort; nall is at most a few thousand)
      do i=2,nall
         tmp = tall(i)
         j = i - 1
         do while (j>=1)
            if (tall(j)<=tmp) exit
            tall(j+1) = tall(j)
            j = j - 1
         end do
         tall(j+1) = tmp
      end do

      ! Remove duplicates
      n = 0
      do i=1,nall
         if (n==0) then
            n = 1
            tall(n) = tall(i)
         else if (tall(i) /= tall(n)) then
            n = n + 1
            tall(n) = tall(i)
         end if
      end do

      ac_nsamp = n
      allocate(ac_tsamp(ac_nsamp),stat=i_stat)
      call memocc(i_stat,product(shape(ac_tsamp))*kind(ac_tsamp),'ac_tsamp','setup_ac_logsamp')
      ac_tsamp(1:ac_nsamp) = tall(1:ac_nsamp)

      deallocate(taus,tall)

   contains

      subroutine grow(a)
         integer, dimension(:), allocatable, intent(inout) :: a
         integer, dimension(:), allocatable :: b
         allocate(b(2*size(a)))
         b(1:size(a)) = a
         call move_alloc(b,a)
      end subroutine grow

   end subroutine setup_ac_logsamp

   !---------------------------------------------------------------------------------
   ! FUNCTION: ac_sample_now
   !> Decide whether the autocorrelation should be sampled at simulation step mstep.
   !> ac_logsamp=N: linear sampling every ac_step (in sstep, i.e. on the logsamp grid
   !>               if logsamp=Y) plus the steps directly following each waiting time.
   !> ac_logsamp=Y: sample when mstep-1 is in ac_tsamp (binary search; stateless,
   !>               hence also correct after a restart). logsamp is ignored.
   !---------------------------------------------------------------------------------
   logical function ac_sample_now(mstep,sstep)

      implicit none

      integer, intent(in) :: mstep !< Current simulation step
      integer, intent(in) :: sstep !< Current (possibly logarithmic) sampling step

      integer :: lo, hi, mid, t

      if (ac_logsamp=='Y') then
         ac_sample_now = .false.
         t = mstep - 1
         lo = 1
         hi = ac_nsamp
         do while (lo<=hi)
            mid = (lo+hi)/2
            if (ac_tsamp(mid)==t) then
               ac_sample_now = .true.
               return
            else if (ac_tsamp(mid)<t) then
               lo = mid + 1
            else
               hi = mid - 1
            end if
         end do
      else
         ac_sample_now = mod(sstep-1,ac_step)==0 .or. any(spinwaitt==sstep-1)
      end if

   end function ac_sample_now

   !---------------------------------------------------------------------------------
   ! SUBROUTINE: buffer_autocorr
   !> Buffer average magnetization
   !---------------------------------------------------------------------------------
   subroutine buffer_autocorr(Natom,Mensemble,do_autocorr,mstep,nspinwait,spinwait,emom,&
      emomM,bcount_ac,delta_t,real_time_measure)
      !

      !.. Implicit declarations
      implicit none
      !
      integer, intent(in) :: mstep !< Current simulation step
      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble   !< Number of ensembles
      integer, intent(in) :: nspinwait   !< Number of waiting times for autocorrelatio
      integer, intent(in) :: bcount_ac !< Counter of buffer for averages
      real(dblprec), intent(in) :: delta_t               !< Current time step (used for real time measurements)
      character(len=1), intent(in) :: do_autocorr        !< Perform autocorrelation (Y/N)
      character(len=1), intent(in) :: real_time_measure  !< Real time measurement flag
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: emom   !< Current unit moment vector
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: emomM  !< Current magnetic moment vector
      real(dblprec), dimension(:,:,:), intent(in) :: spinwait !< Data for autocorrelation analysis

      !.. Scalar variables
      integer :: i,j,k, i_stat, i_all
      !real(dblprec) :: tm

      !.. Local arrays
      real(dblprec), dimension(3,Mensemble) ::  m
      real(dblprec), dimension(:), allocatable :: autocorr

      !.. Executable statements
      if(do_autocorr=='Y') then
         allocate(autocorr(nspinwait),stat=i_stat)
         call memocc(i_stat,product(shape(autocorr))*kind(autocorr),'autocorr','buffer_autocorr')
         autocorr=0.0_dblprec

         !.. Sum over moments
         do i=1, Natom
            !do k=1,Mensemble
            !   m(:,k) = m(:,k) + emomM(:,i,k)
            !end do
            !Autocorr only over sample 1
            do j=1, nspinwait
               autocorr(j) = autocorr(j)+spinwait(1,i,j)*emom(1,i,1)+&
                  spinwait(2,i,j)*emom(2,i,1)+spinwait(3,i,j)*emom(3,i,1)
            end do
         end do

         !do i=1, Natom
         !   do k=1,Mensemble
         !      m(:,k) = m(:,k) + emomM(:,i,k)
         !   end do
         !end do

         do j=1, nspinwait
            autocorr_buff(j,bcount_ac,1) = autocorr(j)
         end do

         i_all=-product(shape(autocorr))*kind(autocorr)
         deallocate(autocorr,stat=i_stat)
         call memocc(i_stat,i_all,'autocorr','buffer_ac')

         if (real_time_measure=='Y') then
            indxb_ac(bcount_ac)=mstep*delta_t
         else
            indxb_ac(bcount_ac)=mstep
         endif

      end if

   end subroutine buffer_autocorr

   !---------------------------------------------------------------------------------
   ! SUBROUTINE: prn_autocorr
   !> Print autocorrelation data
   !---------------------------------------------------------------------------------
   subroutine prn_autocorr(Natom, simid, do_autocorr, nspinwait,real_time_measure)

      !.. Implicit declarations
      implicit none

      integer, intent(in) :: Natom     !< Number of atoms in system
      integer, intent(in) :: nspinwait !< Number of waiting times for autocorrelation
      character(len=8), intent(in) :: simid       !< Name of simulation
      character(len=1), intent(in) :: do_autocorr !< Perform autocorrelation (Y/N)
      character(len=1), intent(in) :: real_time_measure !< Real time measurement flag
      integer :: i,j, i_all, i_stat
      real(dblprec), dimension(:), allocatable :: autocorr
      character(len=30) :: filn4

      !.. Executable statements
      if(do_autocorr=='Y') then

         allocate(autocorr(nspinwait),stat=i_stat)
         call memocc(i_stat,product(shape(autocorr))*kind(autocorr),'autocorr','prn_autocorr')

         write (filn4,'(''autocorr.'',a,''.out'')') trim(simid)
         open(ofileno, file=filn4, position="append")

         do i=1, bcount_ac
            do j=1, nspinwait
               autocorr(j) = autocorr_buff(j,i,1)/Natom
            end do
            if (real_time_measure=='Y') then
               write (ofileno,10005) indxb_ac(i), autocorr(1:nspinwait)
            else
               write (ofileno,10004) int(indxb_ac(i)), autocorr(1:nspinwait)
            endif
         end do

         i_all=-product(shape(autocorr))*kind(autocorr)
         deallocate(autocorr,stat=i_stat)
         call memocc(i_stat,i_all,'autocorr','prn_autocorr')


         close(ofileno)
      end if

      return

      write(*,*) 'Eror writing the autocorrelation file'
      10004 format (i8,300es16.8)
      10005 format (es16.8,300es16.8)

   end subroutine prn_autocorr

   !> Reads the waiting times for autocorrelation measurements
   subroutine read_tw(twfile)
      !
      !
      implicit none
      !
      character(LEN=30), intent(in) :: twfile !< Name of input file
      !
      integer :: iw
      integer :: jw, twtmp
      integer :: i_stat

      open(ifileno, file=adjustl(twfile))
      !read (ifileno,'(10x,i10)') nspinwait
      read (ifileno,*) nspinwait

      allocate(spinwaitt(nspinwait),stat=i_stat)
      call memocc(i_stat,product(shape(spinwaitt))*kind(spinwaitt),'spinwaitt','read_tw')
      do iw=1,nspinwait
         read (ifileno,*) spinwaitt(iw)
      enddo

      ! Sort waiting times in ascending order
      do iw=2,nspinwait
         twtmp = spinwaitt(iw)
         jw = iw - 1
         do while (jw>=1 .and. spinwaitt(jw)>twtmp)
            spinwaitt(jw+1) = spinwaitt(jw)
            jw = jw - 1
         end do
         spinwaitt(jw+1) = twtmp
      end do

      ! Ensure that waiting time iteration nubers are larger than 0
      if (spinwaitt(1) < 0) then
         write(*,*) 'ERROR: Invalid waiting time iteration number: ', spinwaitt(1)
         stop
      else if (spinwaitt(1) == 0) then
         spinwaitt(:) = spinwaitt(:) + 1
      end if

      close(ifileno)
   end subroutine read_tw

   subroutine read_parameters_autocorr(ifile)
      use FileParser

      implicit none

      ! ... Formal Arguments ...
      integer, intent(in) :: ifile   !< File to read from
      !
      ! ... Local Variables ...
      character(len=50) :: keyword, cache
      integer :: rd_len, i_err, i_errb
      logical :: comment

      do
         10     continue
         ! Read file character for character until first whitespace
         keyword=""
         call bytereader(keyword,rd_len,ifile,i_errb)

         ! converting Capital letters
         call caps2small(keyword)

         ! check for comment markers (currently % and #)
         comment=(scan(trim(keyword),'%')==1).or.(scan(trim(keyword),'#')==1).or.&
            (scan(trim(keyword),'*')==1).or.(scan(trim(keyword),'=')==1.or.&
            (scan(trim(keyword),'!')==1))

         if (comment) then
            read(ifile,*)
         else
            ! Parse keyword
            keyword=trim(keyword)
            select case(keyword)

            case('do_autocorr')
               read(ifile,*,iostat=i_err) do_autocorr
               if(i_err/=0) write(*,*) 'ERROR: Reading ',trim(keyword),' data',i_err

            case('ac_buff')
               read(ifile,*,iostat=i_err) ac_buff
               if(i_err/=0) write(*,*) 'ERROR: Reading ',trim(keyword),' data',i_err

            case('ac_step')
               read(ifile,*,iostat=i_err) ac_step
               if(i_err/=0) write(*,*) 'ERROR: Reading ',trim(keyword),' data',i_err

            case('ac_logsamp')
               read(ifile,*,iostat=i_err) ac_logsamp
               if(i_err/=0) write(*,*) 'ERROR: Reading ',trim(keyword),' data',i_err

            case('ac_logpts')
               read(ifile,*,iostat=i_err) ac_logpts
               if(i_err/=0) write(*,*) 'ERROR: Reading ',trim(keyword),' data',i_err

            case('acfile')
               read(ifile,'(a)',iostat=i_err) cache
               if(i_err/=0) write(*,*) 'ERROR: Reading ',trim(keyword),' data',i_err
               twfile=trim(adjustl(cache))
            end select
         end if

         ! End of file
         if (i_errb==20) goto 20
         ! End of row
         if (i_errb==10) goto 10
      end do

      20  continue

      rewind(ifile)
      return
   end subroutine read_parameters_autocorr


end module AutoCorrelation
