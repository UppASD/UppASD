 module Correlation_Print
   use Parameters
   use Profiling
   use Correlation_type
   use Correlation_utils
   use Correlation_kernels
   use Correlation_powder
   use Qvectors
   use Omegas
   !
   implicit none

   private

   public :: print_gkw, print_gkt, print_gk, print_gr

contains

   subroutine print_gkw(NT,Nchmax, cc, dc, simid, label)

      use Constants
      !
      implicit none
      !
      integer, intent(in) :: NT           !< Number of types of atoms
      integer, intent(in) :: Nchmax       !< Number of chemical types

      type(corr_t), intent(inout) :: cc !< Derived type for correlation data
      type(corr_t), intent(inout) :: dc !< Derived type for correlation data

      character(len=8), intent(in) :: simid !< Name of simulation
      character(len=2), intent(in) :: label

      !
      integer  :: iw, iq, i_stat, i_all
      integer :: ia,ib, it, jt
      character(len=64) :: filn
      complex(dblprec)  :: i
      real(dblprec), dimension(3,3) :: unit3
      real(dblprec) :: qnorm, qnorm2, polfac
      real(dblprec) :: dyn_norm
      logical :: write_perq
      !
      !
      complex(dblprec), dimension(:,:,:),     allocatable :: c_kw                ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:,:,:), allocatable :: c_kw_proj           ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:,:,:), allocatable :: c_kw_projch         ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:,:),   allocatable :: c_kw_tens           ! Correlation for G(k,w)

      complex(dblprec), dimension(:,:),       allocatable :: sqwintensity        ! Intensity for G(k,w)
      ! Heap buffer for one projected pair, avoids large stack copy-in temporaries
      ! when passing non-contiguous sections to explicit-shape writer arguments
      complex(dblprec), dimension(:,:,:),     allocatable :: c_buf

      i=(0.0_dblprec,1.0_dblprec)


      ! Allocate arrays

      allocate(c_kw(3,nq,cc%nw),stat=i_stat)
      call memocc(i_stat,product(shape(c_kw))*kind(c_kw),'c_kw','print_gkw')
      c_kw=0.0_dblprec

      ! Cross-correlations need the same ensemble series in both quantities
      if (cc%nser/=dc%nser) then
         write(*,'(1x,3a)') 'WARNING: print_gkw: ',trim(label),': different sc_ensemble modes, skipped'
         return
      end if

      call combine_corr_scalar(nq, 3, cc%nw, cc%nser, cc%m_kw, dc%m_kw, c_kw)

      dyn_norm = (0.5_dblprec*(cc%sc_tidx-1))*(0.5_dblprec*(dc%sc_tidx-1))
      c_kw = c_kw / dyn_norm

      ! Per-q S(q,w) files are skipped when only powder output is requested
      write_perq = (cc%sc_powder/='O')

      ! Powder (|Q|-shell) average of S(q,w)
      if (powder_enabled(cc)) then
         write (filn,'(a,''qw_powder.'',a,''.out'')') trim(label),trim(simid)
         call powder_write(cc, cc%m_kw, dc%m_kw, dyn_norm, sc_nw_print(cc%nw,cc%w), filn, cc%w, cc%nser)
      end if

      if(cc%do_proj=='Q'.or.cc%do_proj=='Y') then

         ! Allocate arrays
         allocate(c_kw_proj(3,nt,nt,nq,cc%nw),stat=i_stat)
         call memocc(i_stat,product(shape(c_kw_proj))*kind(c_kw_proj),'c_kw_proj','print_gkw')
         c_kw_proj=0.0_dblprec

         call combine_corr_proj_scalar(nt, nq, 3, cc%nw, cc%nser, cc%m_kw_proj, cc%m_kw_proj, c_kw_proj)

         c_kw_proj = c_kw_proj / (0.5_dblprec*(cc%sc_tidx-1)) / (0.5_dblprec*(dc%sc_tidx-1))

         ! Write S(q,w)
         do it=1,nt
            do jt=1,nt
               if (powder_enabled(cc)) then
                  write (filn,'(a,''qw_proj_powder.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call powder_write(cc, cc%m_kw_proj(:,it,:,:), cc%m_kw_proj(:,jt,:,:), dyn_norm, &
                     sc_nw_print(cc%nw,cc%w), filn, cc%w, cc%nser)
               end if
               if (.not.write_perq) cycle
               c_buf = c_kw_proj(:,it,jt,:,:)
               write (filn,'(a,''qw_proj.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
               call corr_write_abscorr(nq,cc%nw,3,filn,c_buf,cc%w)
               if(cc%do_sc_list=='Y') then
                  write (filn,'(a,''qw_proj_l.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_abscorr_list(nq,cc%nw,3,filn,c_buf,cc%w)
               end if
               if(cc%do_sc_complex=='Y') then
                  write (filn,'(''c'',a,''qw_proj.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_compcorr(nq,cc%nw,3,filn,c_buf,cc%w)
                  if(cc%do_sc_list=='Y') then
                     write (filn,'(''c'',a,''qw_proj_l.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                     call corr_write_compcorr_list(nq,cc%nw,3,filn,c_buf,cc%w)
                  end if
               end if
            end do
         end do

         i_all=-product(shape(c_kw_proj))*kind(c_kw_proj)
         deallocate(c_kw_proj,stat=i_stat)
         call memocc(i_stat,i_all,'c_kw_proj','print_gkw')

      end if

      if(cc%do_projch=='Q'.or.cc%do_projch=='Y') then

         ! Allocate arrays
         allocate(c_kw_projch(3,Nchmax,Nchmax,nq,cc%nw),stat=i_stat)
         call memocc(i_stat,product(shape(c_kw_projch))*kind(c_kw_projch),'c_kw_projch','print_gkw')
         c_kw_projch=0.0_dblprec

         call combine_corr_proj_scalar(Nchmax, nq, 3, cc%nw, dc%nser, dc%m_kw_projch, dc%m_kw_projch, c_kw_projch)

         c_kw_projch = c_kw_projch / (0.5_dblprec*(cc%sc_tidx-1)) / (0.5_dblprec*(dc%sc_tidx-1))

         ! Write S(q,w)
         do it=1,nchmax
            do jt=1,nchmax
               if (powder_enabled(cc)) then
                  write (filn,'(a,''qw_projch_powder.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call powder_write(cc, dc%m_kw_projch(:,it,:,:), dc%m_kw_projch(:,jt,:,:), dyn_norm, &
                     sc_nw_print(cc%nw,cc%w), filn, cc%w, dc%nser)
               end if
               if (.not.write_perq) cycle
               c_buf = c_kw_projch(:,it,jt,:,:)
               write (filn,'(a,''qw_projch.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
               call corr_write_abscorr(nq,cc%nw,3,filn,c_buf,cc%w)
               if(cc%do_sc_list=='Y') then
                  write (filn,'(a,''qw_projch_l.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_abscorr_list(nq,cc%nw,3,filn,c_buf,cc%w)
               end if
               if(cc%do_sc_complex=='Y') then
                  write (filn,'(''c'',a,''qw_projch_l.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_compcorr(nq,cc%nw,3,filn,c_buf,cc%w)
                  if(cc%do_sc_list=='Y') then
                     write (filn,'(''c'',a,''qw_projch_list.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                     call corr_write_compcorr_list(nq,cc%nw,3,filn,c_buf,cc%w)
                  end if
               end if
            end do
         end do

         i_all=-product(shape(c_kw_projch))*kind(c_kw_projch)
         deallocate(c_kw_projch,stat=i_stat)
         call memocc(i_stat,i_all,'c_kw_projch','print_gkw')

      end if

      if(cc%do_sc_dosonly/="Y" .and. write_perq) then

         ! Write S(q,w)
         write (filn,'(a,''qw.'',a,''.out'')') trim(label),trim(simid)
         call corr_write_abscorr(nq,cc%nw,3,filn,c_kw,cc%w)
         if(cc%do_sc_list=='Y') then
            write (filn,'(a,''qw_l.'',a,''.out'')') trim(label),trim(simid)
            call corr_write_abscorr_list(nq,cc%nw,3,filn,c_kw,cc%w)
         end if

         ! Write S(q,w) decomposed in real and imaginary parts
         if(cc%do_sc_complex=='Y') then
            write (filn,'(''c'',a,''qw.'',a,''.out'')') trim(label),trim(simid)
            call corr_write_compcorr(nq,cc%nw,3,filn,c_kw,cc%w)
            if(cc%do_sc_list=='Y') then
               write (filn,'(''c'',a,''qw_l.'',a,''.out'')') trim(label),trim(simid)
               call corr_write_compcorr_list(nq,cc%nw,3,filn,c_kw,cc%w)
            end if
         end if

         ! Write the elements of tensorial S(q,w)
         if(cc%do_sc_tens=='Y') then

            ! Allocate the tensorial S(q,w)
            allocate(c_kw_tens(3,3,nq,cc%nw),stat=i_stat)
            call memocc(i_stat,product(shape(c_kw_tens))*kind(c_kw_tens),'c_kw_tens','print_gkw')
            c_kw_tens=0.0_dblprec

            call combine_corr_tensor(nq, 3, cc%nw, cc%nser, cc%m_kw, dc%m_kw, c_kw_tens)
            ! Same normalization as the scalar S(q,w) above
            c_kw_tens = c_kw_tens / dyn_norm


            ! Write absolute values of the elements of tensorial S(q,w)
            write (filn,'(a,''qwtensa.'',a,''.out'')') trim(label),trim(simid)
            call corr_write_abscorr(nq,cc%nw,9,filn,c_kw_tens,cc%w)

            ! Write the real values of the elements of tensorial S(q,w)
            write (filn,'(a,''qwtensr.'',a,''.out'')') trim(label),trim(simid)
            call corr_write_recorr(nq,cc%nw,9,filn,c_kw_tens,cc%w)

            ! Write the imaginary values of the elements of tensorial S(q,w)
            ! Optionally write instead on polar notation, c.f. csqw.
            write (filn,'(a,''qwtensi.'',a,''.out'')') trim(label),trim(simid)
            call corr_write_aicorr(nq,cc%nw,9,filn,c_kw_tens,cc%w)

            ! Calculate the scattering intensity from the tensorial S(q,w)
            ! Write its real, imaginary, and absolute value to file.
            allocate(sqwintensity(nq,cc%nw),stat=i_stat)
            call memocc(i_stat,product(shape(sqwintensity))*kind(sqwintensity),'sqwintensity','print_gkw')
            sqwintensity=0.0_dblprec


            ! 
            unit3 = 0.0_dblprec
            unit3(1,1) = 1.0_dblprec;  unit3(2,2) = 1.0_dblprec; unit3(3,3) = 1.0_dblprec
            do iq=1,Nq
               qnorm = norm2(q(1:3,iq))
               qnorm2 = qnorm**2+1.0e-12_dblprec
               do iw=1,sc_nw_print(cc%nw,cc%w)
                  do ia=1,3
                     do ib=1,3
                        polfac = unit3(ia,ib) - q(ia,iq) * q(ib,iq) / qnorm2
                        sqwintensity(iq,iw) = sqwintensity(iq,iw) + polfac * c_kw_tens(ia,ib,iq,iw)
                     end do
                  end do
               end do
            end do

            write (filn,'(a,''qwintensity.'',a,''.out'')') trim(label),trim(simid)
            open(ofileno, file=filn)
            write (ofileno,'(a)') &
               "#    iq    q_x       q_y       q_x          iw       Re(Int(S))      Im(Int(S))      |Int(S)|   "
            do iq=1,Nq
               do iw=1,sc_nw_print(cc%nw,cc%w)
                  write (ofileno,10005) iq,q(1,iq), q(2,iq),q(3,iq),iw, real(sqwintensity(iq,iw)), &
                     aimag(sqwintensity(iq,iw)), abs(sqwintensity(iq,iw))
               end do
            end do
            close(ofileno)
            !
            i_all=-product(shape(c_kw_tens))*kind(c_kw_tens)
            deallocate(c_kw_tens,stat=i_stat)
            call memocc(i_stat,i_all,'c_kw_tens','print_gkw')
            !

         end if

      end if

      ! Calculate and print DOS
      write (filn,'(a,''wdos.'',a,''.out'')') trim(label),trim(simid)
      call extract_dos(nq,cc%nw,3,cc%w,c_kw,filn)

      if (cc%do_sc_tens=='Y' .and. allocated(sqwintensity)) then
         write (filn,'(a,''wdos_int.'',a,''.out'')') trim(label),trim(simid)
         call extract_dos(nq,cc%nw,1,cc%w,sqwintensity,filn)
      end if


      if (cc%do_sc_tens=='Y' .and. allocated(sqwintensity)) then
         i_all=-product(shape(sqwintensity))*kind(sqwintensity)
         deallocate(sqwintensity,stat=i_stat)
         call memocc(i_stat,i_all,'sqwintensity','print_gkw')
      end if

      i_all=-product(shape(c_kw))*kind(c_kw)
      deallocate(c_kw,stat=i_stat)
      call memocc(i_stat,i_all,'c_kw','print_gkw')
      !

      10005 format (i7,3f10.6,2x,i7,2x,9es16.8)
      !
   end subroutine print_gkw

   subroutine print_gkt(NT, Nchmax, cc, dc, simid, label)

      use Constants
      !
      implicit none
      !
      integer, intent(in) :: NT           !< Number of types of atoms
      integer, intent(in) :: Nchmax       !< Number of chemical types

      type(corr_t), intent(inout) :: cc !< Derived type for correlation data
      type(corr_t), intent(inout) :: dc !< Derived type for correlation data

      character(len=8), intent(in) :: simid !< Name of simulation
      character(len=2), intent(in) :: label

      !
      integer  :: i_stat, i_all
      integer :: it, jt
      character(len=64) :: filn
      complex(dblprec)  :: i
      !
      !
      complex(dblprec), dimension(:,:,:),     allocatable :: c_kt                ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:,:,:), allocatable :: c_kt_proj           ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:,:,:), allocatable :: c_kt_projch         ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:),     allocatable :: c_buf               ! Heap buffer for one projected pair


      i=(0.0_dblprec,1.0_dblprec)



      ! Allocate arrays

      allocate(c_kt(3,nq,cc%sc_max_nstep),stat=i_stat)
      call memocc(i_stat,product(shape(c_kt))*kind(c_kt),'c_kt','print_gkt')
      c_kt=0.0_dblprec

      call combine_corr_scalar(nq, 3, cc%sc_max_nstep, cc%nser, cc%m_kt, dc%m_kt, c_kt)
      c_kt = c_kt / (0.5_dblprec*(cc%sc_tidx-1))  / (0.5_dblprec*(dc%sc_tidx-1))

      ! Write S(q,t)
      write (filn,'(a,''qt.'',a,''.out'')') trim(label),trim(simid)
      call corr_write_abscorr(nq,cc%sc_max_nstep,3,filn,c_kt)

      ! Write S(q,w) decomposed in real and imaginary parts
      if(cc%do_sc_complex=='Y') then
         write (filn,'(''c'',a,''qt.'',a,''.out'')') trim(label),trim(simid)
         call corr_write_compcorr(nq,cc%sc_max_nstep,3,filn,c_kt)
      end if


      i_all=-product(shape(c_kt))*kind(c_kt)
      deallocate(c_kt,stat=i_stat)
      call memocc(i_stat,i_all,'c_kt','print_gkt')
      !

      if(cc%do_proj=='T'.or.cc%do_proj=='Y') then

         ! Allocate arrays
         allocate(c_kt_proj(3,nt,nt,nq,cc%sc_max_nstep),stat=i_stat)
         call memocc(i_stat,product(shape(c_kt_proj))*kind(c_kt_proj),'c_kt_proj','print_gkt')
         c_kt_proj=0.0_dblprec

         call combine_corr_proj_scalar(nt, nq, 3, cc%sc_max_nstep, cc%nser, cc%m_kt_proj, cc%m_kt_proj, c_kt_proj)

         c_kt_proj = c_kt_proj / (0.5_dblprec*(cc%sc_tidx-1)) / (0.5_dblprec*(dc%sc_tidx-1))

         ! Write S(q,w)
         do it=1,nt
            do jt=1,nt
               c_buf = c_kt_proj(:,it,jt,:,:)
               write (filn,'(a,''qt_proj.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
               call corr_write_abscorr(nq,cc%sc_max_nstep,3,filn,c_buf)
               if(cc%do_sc_complex=='Y') then
                  write (filn,'(''c'',a,''qt_proj.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_compcorr(nq,cc%sc_max_nstep,3,filn,c_buf)
               end if
            end do
         end do

         i_all=-product(shape(c_kt_proj))*kind(c_kt_proj)
         deallocate(c_kt_proj,stat=i_stat)
         call memocc(i_stat,i_all,'c_kt_proj','print_gkt')

      end if

      if(cc%do_projch=='T'.or.cc%do_projch=='Y') then

         ! Allocate arrays
         allocate(c_kt_projch(3,Nchmax,Nchmax,nq,cc%sc_max_nstep),stat=i_stat)
         call memocc(i_stat,product(shape(c_kt_projch))*kind(c_kt_projch),'c_kt_projch','print_gkt')
         c_kt_projch=0.0_dblprec

         call combine_corr_proj_scalar(Nchmax, nq, 3, cc%sc_max_nstep, dc%nser, dc%m_kt_projch, dc%m_kt_projch, c_kt_projch)

         c_kt_projch = c_kt_projch / (0.5_dblprec*(cc%sc_tidx-1)) / (0.5_dblprec*(dc%sc_tidx-1))

         ! Write S(q,t)
         do it=1,nchmax
            do jt=1,nchmax
               c_buf = c_kt_projch(:,it,jt,:,:)
               write (filn,'(a,''qt_projch.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
               call corr_write_abscorr(nq,cc%sc_max_nstep,3,filn,c_buf)
               if(cc%do_sc_complex=='Y') then
                  write (filn,'(''c'',a,''qt_projch.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_compcorr(nq,cc%sc_max_nstep,3,filn,c_buf)
               end if
            end do
         end do

         i_all=-product(shape(c_kt_projch))*kind(c_kt_projch)
         deallocate(c_kt_projch,stat=i_stat)
         call memocc(i_stat,i_all,'c_kt_projch','print_gkt')

      end if


      return

      !
   end subroutine print_gkt

   subroutine print_gk(NT, Nchmax, cc, dc, simid, label)

      use Constants
      !
      implicit none
      !
      integer, intent(in) :: NT           !< Number of types of atoms
      integer, intent(in) :: Nchmax       !< Number of chemical types

      type(corr_t), intent(inout) :: cc !< Derived type for correlation data
      type(corr_t), intent(inout) :: dc !< Derived type for correlation data

      character(len=8), intent(in) :: simid !< Name of simulation
      character(len=2), intent(in) :: label

      !
      integer  :: iq, iw, i_stat, i_all
      integer :: ia,ib, it, jt
      character(len=64) :: filn
      complex(dblprec)  :: i
      real(dblprec), dimension(3,3) :: unit3
      real(dblprec) :: qnorm, qnorm2, polfac
      real(dblprec) :: static_norm_cc, static_norm_dc
      !
      !
      complex(dblprec), dimension(:,:),     allocatable :: c_k                ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:,:), allocatable :: c_k_proj           ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:,:), allocatable :: c_k_projch         ! Correlation for G(k,w)
      complex(dblprec), dimension(:,:,:),   allocatable :: c_k_tens           ! Correlation for G(k,w)

      complex(dblprec), dimension(:),   allocatable :: sqintensity

      i=(0.0_dblprec,1.0_dblprec)

      ! m_k contains sums of atom-normalized Fourier amplitudes over all
      ! static samples and ensembles.  The reported static structure factor
      ! is therefore normalized by (number of samples * number of ensembles)^2.
      static_norm_cc=1.0_dblprec
      static_norm_dc=1.0_dblprec

      ! Allocate arrays

      allocate(c_k(3,nq),stat=i_stat)
      call memocc(i_stat,product(shape(c_k))*kind(c_k),'c_k','print_gk')
      c_k=0.0_dblprec

      ! AB here
      call combine_corr_scalar(nq, 3, 1, 1, cc%m_k, dc%m_k, c_k)
      
      ! Guard against division by zero when using GPU correlations
      if (cc%sc_nsamp <= 0 .or. cc%sc_nensemble <= 0 .or. &
         dc%sc_nsamp <= 0 .or. dc%sc_nensemble <= 0) then
         write(*,*) 'WARNING: static sample count invalid in print_gk: cc=', cc%sc_nsamp, cc%sc_nensemble, &
            ' dc=', dc%sc_nsamp, dc%sc_nensemble
         write(*,*) 'Setting c_k to zero to avoid NaN'
         c_k = (0.0_dblprec, 0.0_dblprec)
      else
         static_norm_cc=real(cc%sc_nsamp,dblprec)*real(cc%sc_nensemble,dblprec)
         static_norm_dc=real(dc%sc_nsamp,dblprec)*real(dc%sc_nensemble,dblprec)
         c_k = c_k / static_norm_cc / static_norm_dc
      end if

      ! Write S(q)
      write (filn,'(a,''q.'',a,''.out'')') trim(label),trim(simid)
      call corr_write_signcorr(nq,1,3,filn,c_k)

      ! Powder (|Q|-shell) average of the static S(q)
      if (powder_enabled(cc) .and. allocated(cc%m_k) .and. cc%sc_nsamp>0 .and. cc%sc_nensemble>0) then
         write (filn,'(a,''q_powder.'',a,''.out'')') trim(label),trim(simid)
         call powder_write(cc, reshape(cc%m_k,[3,nq,1]), reshape(dc%m_k,[3,nq,1]), &
            static_norm_cc*static_norm_dc, 1, filn)
      end if

      ! Total equal-time structure factor <|m(q)|^2> (sq above is the elastic |<m(q)>|^2)
      if (cc%sc_static_total=='Y' .and. allocated(cc%m_k_tot) .and. cc%sc_nsamp>0 .and. cc%sc_nensemble>0) then
         write (filn,'(a,''q_total.'',a,''.out'')') trim(label),trim(simid)
         call write_static_total(filn, cc%m_k_tot, static_norm_cc)
         if (powder_enabled(cc)) then
            write (filn,'(a,''q_total_powder.'',a,''.out'')') trim(label),trim(simid)
            call powder_write_tensor(cc, cc%m_k_tot, static_norm_cc, filn)
         end if
      end if
      ! Write S(q,w) decomposed in real and imaginary parts
      if(cc%do_sc_complex=='Y') then
         write (filn,'(''c'',a,''q.'',a,''.out'')') trim(label),trim(simid)
         call corr_write_compcorr(nq,1,3,filn,c_k)
      end if

      if(cc%do_proj=='C'.or.cc%do_proj=='Y') then

         ! Allocate arrays
         allocate(c_k_proj(3,nt,nt,nq),stat=i_stat)
         call memocc(i_stat,product(shape(c_k_proj))*kind(c_k_proj),'c_k_proj','print_gk')
         c_k_proj=0.0_dblprec

         call combine_corr_proj_scalar(nt, nq, 3, 1, 1, cc%m_k_proj, cc%m_k_proj, c_k_proj)
         
         if (cc%sc_nsamp <= 0 .or. cc%sc_nensemble <= 0 .or. &
            dc%sc_nsamp <= 0 .or. dc%sc_nensemble <= 0) then
            write(*,*) 'WARNING: static sample count invalid in print_gk (proj): cc=', cc%sc_nsamp, cc%sc_nensemble, &
               ' dc=', dc%sc_nsamp, dc%sc_nensemble
            c_k_proj = (0.0_dblprec, 0.0_dblprec)
         else
            c_k_proj = c_k_proj / static_norm_cc / static_norm_dc
         end if

         ! Write S(q)
         do it=1,nt
            do jt=1,nt
               write (filn,'(a,''q_proj.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
               call corr_write_signcorr(nq,1,3,filn,c_k_proj(:,it,jt,:))
               if (powder_enabled(cc) .and. cc%sc_nsamp>0 .and. cc%sc_nensemble>0) then
                  write (filn,'(a,''q_proj_powder.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call powder_write(cc, reshape(cc%m_k_proj(:,it,:),[3,nq,1]), reshape(cc%m_k_proj(:,jt,:),[3,nq,1]), &
                     static_norm_cc*static_norm_dc, 1, filn)
               end if
               if(cc%do_sc_complex=='Y') then
                  write (filn,'(''c'',a,''q_proj.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_compcorr(nq,1,3,filn,c_k_proj(:,it,jt,:))
               end if
            end do
         end do

         i_all=-product(shape(c_k_proj))*kind(c_k_proj)
         deallocate(c_k_proj,stat=i_stat)
         call memocc(i_stat,i_all,'c_k_proj','print_gkw')

      end if

      if((cc%do_projch=='C'.or.cc%do_projch=='Y') .and. allocated(cc%m_k_projch)) then

         ! Allocate arrays
         allocate(c_k_projch(3,Nchmax,Nchmax,nq),stat=i_stat)
         call memocc(i_stat,product(shape(c_k_projch))*kind(c_k_projch),'c_k_projch','print_gk')
         c_k_projch=0.0_dblprec

         call combine_corr_proj_scalar(Nchmax, nq, 3, 1, 1, dc%m_k_projch, dc%m_k_projch, c_k_projch)
         
         if (cc%sc_nsamp <= 0 .or. cc%sc_nensemble <= 0 .or. &
            dc%sc_nsamp <= 0 .or. dc%sc_nensemble <= 0) then
            write(*,*) 'WARNING: static sample count invalid in print_gk (projch): cc=', cc%sc_nsamp, cc%sc_nensemble, &
               ' dc=', dc%sc_nsamp, dc%sc_nensemble
            c_k_projch = (0.0_dblprec, 0.0_dblprec)
         else
            c_k_projch = c_k_projch / static_norm_cc / static_norm_dc
         end if

         ! Write S(q,w)
         do it=1,nchmax
            do jt=1,nchmax
               write (filn,'(a,''q_projch.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
               call corr_write_signcorr(nq,1,3,filn,c_k_projch(:,it,jt,:))
               if(cc%do_sc_complex=='Y') then
                  write (filn,'(''c'',a,''q_projch.'',i0,''.'',i0,''.'',a,''.out'')') trim(label),it,jt,trim(simid)
                  call corr_write_compcorr(nq,1,3,filn,c_k_projch(:,it,jt,:))
               end if
            end do
         end do

         i_all=-product(shape(c_k_projch))*kind(c_k_projch)
         deallocate(c_k_projch,stat=i_stat)
         call memocc(i_stat,i_all,'c_k_projch','print_gkw')

      end if


      ! Write the elements of tensorial S(q,w)
      if(cc%do_sc_tens=='Y') then

         ! Allocate the tensorial S(q,w)
         allocate(c_k_tens(3,3,nq),stat=i_stat)
         call memocc(i_stat,product(shape(c_k_tens))*kind(c_k_tens),'c_k_tens','print_gk')
         c_k_tens=0.0_dblprec

         call combine_corr_tensor(nq, 3, 1, 1, cc%m_k, dc%m_k, c_k_tens)
         if (cc%sc_nsamp <= 0 .or. cc%sc_nensemble <= 0 .or. &
            dc%sc_nsamp <= 0 .or. dc%sc_nensemble <= 0) then
            write(*,*) 'WARNING: static sample count invalid in print_gk (tensor): cc=', cc%sc_nsamp, cc%sc_nensemble, &
               ' dc=', dc%sc_nsamp, dc%sc_nensemble
            c_k_tens = (0.0_dblprec, 0.0_dblprec)
         else
            c_k_tens = c_k_tens / static_norm_cc / static_norm_dc
         end if


         ! Write absolute values of the elements of tensorial S(q,w)
         write (filn,'(a,''qtensa.'',a,''.out'')') trim(label),trim(simid)
         call corr_write_abscorr(nq,1,9,filn,c_k_tens)

         ! Write the real values of the elements of tensorial S(q,w)
         write (filn,'(a,''qtensr.'',a,''.out'')') trim(label),trim(simid)
         call corr_write_recorr(nq,1,9,filn,c_k_tens)

         ! Write the imaginary values of the elements of tensorial S(q,w)
         ! Optionally write instead on polar notation, c.f. csqw.
         write (filn,'(a,''qtensi.'',a,''.out'')') trim(label),trim(simid)
         call corr_write_aicorr(nq,1,9,filn,c_k_tens)

         ! Calculate the scattering intensity from the tensorial S(q,w)
         ! Write its real, imaginary, and absolute value to file.
         allocate(sqintensity(nq),stat=i_stat)
         call memocc(i_stat,product(shape(sqintensity))*kind(sqintensity),'sqintensity','print_gk')
         sqintensity=0.0_dblprec


         ! 
         unit3 = 0.0_dblprec
         unit3(1,1) = 1.0_dblprec;  unit3(2,2) = 1.0_dblprec; unit3(3,3) = 1.0_dblprec
         do iq=1,Nq
            qnorm = norm2(q(1:3,iq))
            qnorm2 = qnorm**2+1.0e-12_dblprec
            do ia=1,3
               do ib=1,3
                  polfac = unit3(ia,ib) - q(ia,iq) * q(ib,iq) / qnorm2
                  sqintensity(iq) = sqintensity(iq) + polfac * c_k_tens(ia,ib,iq)
               end do
            end do
         end do

         write (filn,'(a,''qintensity.'',a,''.out'')') trim(label),trim(simid)
         open(ofileno, file=filn)
         iw=1
          write (ofileno,'(a)') &
         " #   iq    q_x        q_y      q_x          qw      Re(Int(S))      Im(Int(S))        |Int(S)|"
         do iq=1,Nq
            write (ofileno,10005) iq,q(1,iq), q(2,iq),q(3,iq),iw, real(sqintensity(iq)), &
               aimag(sqintensity(iq)), abs(sqintensity(iq))
         end do
         close(ofileno)
         !
         i_all=-product(shape(c_k_tens))*kind(c_k_tens)
         deallocate(c_k_tens,stat=i_stat)
         call memocc(i_stat,i_all,'c_k_tens','print_gk')
         !

      end if


      if (cc%do_sc_tens=='Y') then
         i_all=-product(shape(sqintensity))*kind(sqintensity)
         deallocate(sqintensity,stat=i_stat)
         call memocc(i_stat,i_all,'sqintensity','print_gk')
      end if

      i_all=-product(shape(c_k))*kind(c_k)
      deallocate(c_k,stat=i_stat)
      call memocc(i_stat,i_all,'c_k','print_gk')
      !

      10005 format (i7,3f10.6,2x,i7,2x,9es16.8)
      !
   end subroutine print_gk

   subroutine print_gr(Natom, NT, Nchmax, cc, coord, simid)

      use Constants
      !
      implicit none
      !
      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: NT           !< Number of atom types
      integer, intent(in) :: Nchmax       !< Number of chemical types

      type(corr_t), intent(inout) :: cc !< Derived type for correlation data

      real(dblprec), dimension(3,Natom), intent(in) :: coord !< Coordinates of atoms
      character(len=8), intent(in) :: simid !< Name of simulation

      !
      integer  :: iq, r, i_all, i_stat
      integer :: l, nrbin, ibin, jbin
      character(len=64) :: filn
      complex(dblprec)  :: i, epowqr, iqfac
      real(dblprec), dimension(3) :: cl
      complex(dblprec), dimension(3) :: cl_step, s0, sp
      real(dblprec) :: qdr, k_min, qfac, static_norm, radius, radial_eps, tmp_radius
      !
      !
      complex(dblprec), dimension(:,:),     allocatable :: c_r                ! Correlation for G(k,w)
      real(dblprec), dimension(:), allocatable :: radial_r
      real(dblprec), dimension(:), allocatable :: radial_count
      complex(dblprec), dimension(:,:), allocatable :: radial_corr
      complex(dblprec), dimension(3) :: tmp_corr

      !-- local 
      qfac=2._dblprec*pi
      iqfac=-2._dblprec*pi*(0.0_dblprec,1.0_dblprec)
      i=(0.0_dblprec,1.0_dblprec)

      if (cc%sc_nsamp > 0 .and. cc%sc_nensemble > 0) then
         static_norm=(real(cc%sc_nsamp,dblprec)*real(cc%sc_nensemble,dblprec))**2
      else
         static_norm=1.0_dblprec
      end if

      ! Calculate the correlation length following the Katzgraber recipe
      s0=cc%m_k(:,qmin(1))*conjg(cc%m_k(:,qmin(1)))
      sp=cc%m_k(:,qmin(2))*conjg(cc%m_k(:,qmin(2)))
      k_min=sqrt(q(1,qmin(2))**2+q(2,qmin(2))**2+q(3,qmin(2))**2)
      cl_step = (s0/sp-1.0_dblprec)/4.0_dblprec/sin((qfac*k_min/2.0_dblprec))**2
      cl=real(sqrt(cl_step))
      write(*,'(2x,a20,2x,f11.5,2x,f11.5,2x,g15.5)')'Correlation lengths:',cl(1),cl(2),cl(3)

      ! Transform G(k) to G(r).  Use the same normalized S(q) as print_gk;
      ! applying a q-window here would change the FM limit and is not part of
      ! the static inverse transform.

      allocate(c_r(3,Natom),stat=i_stat)
      call memocc(i_stat,product(shape(c_r))*kind(c_r),'c_r','print_gr')
      c_r=0.0_dblprec

      !$omp parallel do default(shared) private(r,iq,qdr,epowqr) schedule(static)
      do r=1,Natom
         do iq=1,nq
            qdr=q(1,iq)*(coord(1,r)-r_mid(1))+q(2,iq)*(coord(2,r)-r_mid(2))+q(3,iq)*(coord(3,r)-r_mid(3))
            epowqr=exp(-iqfac*qdr)
            if (cc%sc_nsamp > 0 .and. cc%sc_nensemble > 0) then
               c_r(:,r)=c_r(:,r)+epowqr*cc%m_k(:,iq)*conjg(cc%m_k(:,iq))/static_norm
            end if
         end do
      end do
      !$omp end parallel do

      ! Write G(r)
      !r_mid=0.0_dblprec
      write (filn,'(a,''r.'',a,''.out'')') trim(cc%label),trim(simid)
      open(ofileno,file=filn,status='replace')
      write (ofileno,'(a)') &
      "#       ir     r_x        r_y        r_z       Re(S(r)_xx)      Re(S(r)_yy)       Re(S(r)_zz)       ||S_diag||_2          Tr(S)    "
      do r=1,Natom
         write(ofileno,'(i10,3f10.4,5f18.8)') r,(coord(l,r)-r_mid(l),l=1,3),((real(c_r(l,r))),l=1,3),&
            sqrt(real(sum(conjg(c_r(:,r))*c_r(:,r)))),real(sum(c_r(:,r)))
      end do
      close(ofileno)

      ! Write G(|r|)
      write (filn,'(a,''ra.'',a,''.out'')') trim(cc%label),trim(simid)
      open(ofileno,file=filn,status='replace')
      write (ofileno,'(a)') &
      "#        |r|                Re(S(r)_xx)      Re(S(r)_yy)       Re(S(r)_zz)       ||S_diag||_2          Tr(S)      "

      ! Radially average the real-space correlation over all sites at the
      ! same radius.  The unbinned r.* file remains available above.
      radial_eps=1.0e-10_dblprec
      nrbin=0
      allocate(radial_r(Natom),radial_count(Natom),radial_corr(3,Natom))
      radial_r=0.0_dblprec
      radial_count=0.0_dblprec
      radial_corr=0.0_dblprec

      do r=1,Natom
         radius=norm2(coord(:,r)-r_mid)
         ibin=0
         do jbin=1,nrbin
            if (abs(radial_r(jbin)-radius)<=radial_eps*max(1.0_dblprec,abs(radius),abs(radial_r(jbin)))) then
               ibin=jbin
               exit
            end if
         end do
         if (ibin==0) then
            nrbin=nrbin+1
            ibin=nrbin
            radial_r(ibin)=radius
         end if
         radial_corr(:,ibin)=radial_corr(:,ibin)+c_r(:,r)
         radial_count(ibin)=radial_count(ibin)+1.0_dblprec
      end do

      do ibin=1,nrbin
         radial_corr(:,ibin)=radial_corr(:,ibin)/radial_count(ibin)
      end do

      ! Keep the radial output ordered by distance.
      do ibin=1,nrbin-1
         jbin=minloc(radial_r(ibin:nrbin),1)+ibin-1
         if (jbin/=ibin) then
            tmp_radius=radial_r(ibin)
            radial_r(ibin)=radial_r(jbin)
            radial_r(jbin)=tmp_radius
            tmp_radius=radial_count(ibin)
            radial_count(ibin)=radial_count(jbin)
            radial_count(jbin)=tmp_radius
            tmp_corr=radial_corr(:,ibin)
            radial_corr(:,ibin)=radial_corr(:,jbin)
            radial_corr(:,jbin)=tmp_corr
         end if
      end do

      do ibin=1,nrbin
         write(ofileno,'(f18.8,3x,3f18.8,2x,2f18.8)') radial_r(ibin), real(radial_corr(:,ibin)), &
            sqrt(real(sum(conjg(radial_corr(:,ibin))*radial_corr(:,ibin)))),real(sum(radial_corr(:,ibin)))
      end do
      close(ofileno)

      ! The projected Fourier amplitudes are still available here because they
      ! are deallocated by calc_gk2 only after both print_gk and print_gr have
      ! returned.  Transform each projected pair separately to keep the peak
      ! memory use independent of NT**2*Natom.
      if ((cc%do_proj=='C'.or.cc%do_proj=='Y') .and. allocated(cc%m_k_proj)) then
         call print_gr_projected(Natom, NT, cc%m_k_proj, cc, coord, simid, 'proj')
      end if

      if ((cc%do_projch=='C'.or.cc%do_projch=='Y') .and. allocated(cc%m_k_projch)) then
         call print_gr_projected(Natom, Nchmax, cc%m_k_projch, cc, coord, simid, 'projch')
      end if

      deallocate(radial_r,radial_count,radial_corr)

      ! Deallocate arrays
      i_all=-product(shape(c_r))*kind(c_r)
      deallocate(c_r,stat=i_stat)
      call memocc(i_stat,i_all,'corr_r','print_gr')

      return

   end subroutine print_gr

   subroutine print_gr_projected(Natom, nproj, m_k_proj, cc, coord, simid, suffix)

      use Constants
      !
      implicit none
      !
      integer, intent(in) :: Natom
      integer, intent(in) :: nproj
      complex(dblprec), dimension(3,nproj,nq), intent(in) :: m_k_proj
      type(corr_t), intent(in) :: cc
      real(dblprec), dimension(3,Natom), intent(in) :: coord
      character(len=8), intent(in) :: simid
      character(len=*), intent(in) :: suffix

      integer :: iq, r, it, jt, i_stat, i_all
      integer :: l, nrbin, ibin, jbin
      character(len=256) :: filn
      complex(dblprec) :: epowqr, iqfac
      real(dblprec) :: qdr, static_norm, radius, radial_eps, tmp_radius
      logical :: have_static
      complex(dblprec), dimension(:,:), allocatable :: c_r
      real(dblprec), dimension(:), allocatable :: radial_r, radial_count
      complex(dblprec), dimension(:,:), allocatable :: radial_corr
      complex(dblprec), dimension(3) :: tmp_corr

      iqfac=-2._dblprec*pi*(0.0_dblprec,1.0_dblprec)
      have_static=(cc%sc_nsamp > 0 .and. cc%sc_nensemble > 0)
      if (have_static) then
         static_norm=(real(cc%sc_nsamp,dblprec)*real(cc%sc_nensemble,dblprec))**2
      else
         static_norm=1.0_dblprec
      end if

      allocate(c_r(3,Natom),stat=i_stat)
      call memocc(i_stat,product(shape(c_r))*kind(c_r),'c_r_proj','print_gr_projected')

      allocate(radial_r(Natom),radial_count(Natom),radial_corr(3,Natom),stat=i_stat)
      call memocc(i_stat,(product(shape(radial_r))+product(shape(radial_count))+ &
         product(shape(radial_corr)))*kind(radial_r),'radial_proj','print_gr_projected')

      do it=1,nproj
         do jt=1,nproj
            c_r=0.0_dblprec

            !$omp parallel do default(shared) private(r,iq,qdr,epowqr) schedule(static)
            do r=1,Natom
               do iq=1,nq
                  if (have_static) then
                     qdr=q(1,iq)*(coord(1,r)-r_mid(1))+q(2,iq)*(coord(2,r)-r_mid(2))+ &
                        q(3,iq)*(coord(3,r)-r_mid(3))
                     epowqr=exp(-iqfac*qdr)
                     c_r(:,r)=c_r(:,r)+epowqr*m_k_proj(:,it,iq)*conjg(m_k_proj(:,jt,iq))/static_norm
                  end if
               end do
            end do
            !$omp end parallel do

            write (filn,'(a,''r_'',a,''.'',i0,''.'',i0,''.'',a,''.out'')') &
               trim(cc%label),trim(suffix),it,jt,trim(simid)
            open(ofileno,file=filn,status='replace')
            write (ofileno,'(a)') &
               "#       ir     r_x        r_y        r_z       Re(S_ab(r)_xx)  Re(S_ab(r)_yy)  Re(S_ab(r)_zz)  ||S_ab,diag||_2      Tr(S_ab)"
            do r=1,Natom
               write(ofileno,'(i10,3f10.4,5f18.8)') r,(coord(l,r)-r_mid(l),l=1,3),real(c_r(:,r)), &
                  sqrt(real(sum(conjg(c_r(:,r))*c_r(:,r)))),real(sum(c_r(:,r)))
            end do
            close(ofileno)

            write (filn,'(a,''ra_'',a,''.'',i0,''.'',i0,''.'',a,''.out'')') &
               trim(cc%label),trim(suffix),it,jt,trim(simid)
            open(ofileno,file=filn,status='replace')
            write (ofileno,'(a)') &
               "#        |r|          Re(S_ab(r)_xx)  Re(S_ab(r)_yy)  Re(S_ab(r)_zz)  ||S_ab,diag||_2      Tr(S_ab)"

            radial_eps=1.0e-10_dblprec
            nrbin=0
            radial_r=0.0_dblprec
            radial_count=0.0_dblprec
            radial_corr=0.0_dblprec

            do r=1,Natom
               radius=norm2(coord(:,r)-r_mid)
               ibin=0
               do jbin=1,nrbin
                  if (abs(radial_r(jbin)-radius)<=radial_eps*max(1.0_dblprec,abs(radius), &
                     abs(radial_r(jbin)))) then
                     ibin=jbin
                     exit
                  end if
               end do
               if (ibin==0) then
                  nrbin=nrbin+1
                  ibin=nrbin
                  radial_r(ibin)=radius
               end if
               radial_corr(:,ibin)=radial_corr(:,ibin)+c_r(:,r)
               radial_count(ibin)=radial_count(ibin)+1.0_dblprec
            end do

            do ibin=1,nrbin
               radial_corr(:,ibin)=radial_corr(:,ibin)/radial_count(ibin)
            end do

            do ibin=1,nrbin-1
               jbin=minloc(radial_r(ibin:nrbin),1)+ibin-1
               if (jbin/=ibin) then
                  tmp_radius=radial_r(ibin)
                  radial_r(ibin)=radial_r(jbin)
                  radial_r(jbin)=tmp_radius
                  tmp_radius=radial_count(ibin)
                  radial_count(ibin)=radial_count(jbin)
                  radial_count(jbin)=tmp_radius
                  tmp_corr=radial_corr(:,ibin)
                  radial_corr(:,ibin)=radial_corr(:,jbin)
                  radial_corr(:,jbin)=tmp_corr
               end if
            end do

            do ibin=1,nrbin
               write(ofileno,'(f18.8,3x,3f18.8,2x,2f18.8)') radial_r(ibin),real(radial_corr(:,ibin)), &
                  sqrt(real(sum(conjg(radial_corr(:,ibin))*radial_corr(:,ibin)))), &
                  real(sum(radial_corr(:,ibin)))
            end do
            close(ofileno)
         end do
      end do

      i_all=-product(shape(radial_corr))*kind(radial_corr)
      deallocate(radial_corr,stat=i_stat)
      call memocc(i_stat,i_all,'radial_corr_proj','print_gr_projected')
      i_all=-(product(shape(radial_r))+product(shape(radial_count)))*kind(radial_r)
      deallocate(radial_r,radial_count,stat=i_stat)
      call memocc(i_stat,i_all,'radial_r_proj','print_gr_projected')
      i_all=-product(shape(c_r))*kind(c_r)
      deallocate(c_r,stat=i_stat)
      call memocc(i_stat,i_all,'c_r_proj','print_gr_projected')

   end subroutine print_gr_projected

   !---------------------------------------------------------------------------------
   !> @brief Write the total equal-time structure factor <|m(q)|^2> per q-point
   !---------------------------------------------------------------------------------
   subroutine write_static_total(filn, st, norm)
      implicit none
      character(len=*), intent(in) :: filn
      real(dblprec), dimension(3,3,nq), intent(in) :: st  !< Sum of Re m^a conjg(m^b)
      real(dblprec), intent(in) :: norm                    !< Number of samples * ensembles
      integer :: iq, a
      open(ofileno, file=filn, status='replace')
      write(ofileno,'(a)') '# Total equal-time structure factor <|m(q)|^2> (incl. diffuse part)'
      write(ofileno,'(a)') '#    iq    q_x        q_y        q_z            S_xx            S_yy            S_zz           Tr(S)'
      do iq=1,nq
         write(ofileno,'(i7,3f10.6,2x,4es16.8)') iq, q(:,iq), (st(a,a,iq)/norm, a=1,3), &
            (st(1,1,iq)+st(2,2,iq)+st(3,3,iq))/norm
      end do
      close(ofileno)
   end subroutine write_static_total

   subroutine corr_write_abscorr(nq,nw,nelem,filn,corr_out,w_arr)
      !
      implicit none

      integer, intent(in) :: nq
      integer, intent(in) :: nw
      integer, intent(in) :: nelem
      character(len=*), intent(in) :: filn
      complex(dblprec), dimension(nelem,nq,nw) :: corr_out
      real(dblprec), dimension(nw), intent(in), optional :: w_arr

      integer :: iq, iw, nw_out

      nw_out = sc_nw_print(nw, w_arr)
      open(ofileno, file=filn)
      if (print_real_w .and. present(w_arr))  then
         if (nelem==9) then
            write (ofileno,'(a,a)') &
               "#    iq    q_x        q_y      q_x             w(Hz)            |S_xx|           |S_xy|          |S_xz|",&
               "         |S_yx|            |yy|          |S_yz|         |S_zx|          |S_zy|          |S_zz|         |S|"
         else
            write (ofileno,'(a)') &
               "#    iq    q_x        q_y      q_x             w(Hz)             |S_xx|          |S_yy|          |S_zz|         |S|      "
         end if
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10015) iq,q(1,iq), q(2,iq),q(3,iq),w_arr(iw), &
                  abs(corr_out(:,iq,iw)),abs(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec)
            end do
         end do
      else
         if (nelem==9) then
            write (ofileno,'(a,a)') &
               "#    iq    q_x        q_y      q_x         qw         |S_xx|           |S_xy|          |S_xz|",&
               "         |S_yx|            |yy|          |S_yz|         |S_zx|          |S_zy|          |S_zz|         |S|"
         else
            write (ofileno,'(a)') &
               "#    iq    q_x        q_y      q_x        qw           |S_xx|          |S_yy|          |S_zz|         |S|      "
         end if
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10005) iq,q(1,iq), q(2,iq),q(3,iq),iw, &
                  abs(corr_out(:,iq,iw)),abs(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec)
            end do
         end do
      end if
      close(ofileno)

      10005 format (i7,3f10.6,2x,i7,2x,17es16.8)
      10015 format (i7,3f10.6,2x,es16.8,2x,17es16.8)

   end subroutine corr_write_abscorr

   subroutine corr_write_signcorr(nq,nw,nelem,filn,corr_out,w_arr)
      !
      implicit none

      integer, intent(in) :: nq
      integer, intent(in) :: nw
      integer, intent(in) :: nelem
      character(len=*), intent(in) :: filn
      complex(dblprec), dimension(nelem,nq,nw) :: corr_out
      real(dblprec), dimension(nw), intent(in), optional :: w_arr

      integer :: iq, iw, nw_out

      nw_out = sc_nw_print(nw, w_arr)
      open(ofileno, file=filn)
      if (print_real_w .and. present(w_arr))  then
         write (ofileno,'(a)') &
            "#    iq    q_x        q_y        q_z            w(Hz)           Re(S_xx)        Re(S_yy)        Re(S_zz)       ||S_diag||_2          Tr(S)"
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10015) iq,q(1,iq), q(2,iq),q(3,iq),w_arr(iw), &
                  real(corr_out(:,iq,iw)),abs(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec), &
                  real(sum(corr_out(:,iq,iw)))
            end do
         end do
      else
         write (ofileno,'(a)') &
            "#    iq    q_x        q_y        q_z        qw       Re(S_xx)        Re(S_yy)        Re(S_zz)       ||S_diag||_2          Tr(S)"
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10005) iq,q(1,iq), q(2,iq),q(3,iq),iw, &
                  real(corr_out(:,iq,iw)),abs(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec), &
                  real(sum(corr_out(:,iq,iw)))
            end do
         end do
      end if
      close(ofileno)

      10005 format (i7,3f10.6,2x,i7,2x,17es16.8)
      10015 format (i7,3f10.6,2x,es16.8,2x,17es16.8)

   end subroutine corr_write_signcorr

   subroutine corr_write_abscorr_list(nq,nw,nelem,filn,corr_out,w_arr)
      !
      implicit none

      integer, intent(in) :: nq
      integer, intent(in) :: nw
      integer, intent(in) :: nelem
      character(len=*), intent(in) :: filn
      complex(dblprec), dimension(nelem,nq,nw) :: corr_out
      real(dblprec), dimension(nw), intent(in), optional :: w_arr

      integer :: iq
      integer, dimension(nelem) :: iidx

      open(ofileno, file=filn)
      write (ofileno,'(a)') &
         "#    iq    q_x        q_y      q_x          |S(q)|"
      do iq=1,Nq
         iidx=maxloc(abs(corr_out(:,iq,1:nw/2+1)),2)
         write (ofileno,10006) iq,q(1,iq), q(2,iq),q(3,iq),iidx
      end do
      close(ofileno)

      10006 format (i7,3f10.6,2x,12i6)

   end subroutine corr_write_abscorr_list

   subroutine corr_write_recorr(nq,nw,nelem,filn,corr_out,w_arr)
      !
      implicit none

      integer, intent(in) :: nq
      integer, intent(in) :: nw
      integer, intent(in) :: nelem
      character(len=*), intent(in) :: filn
      complex(dblprec), dimension(nelem,nq,nw) :: corr_out
      real(dblprec), dimension(nw), intent(in), optional :: w_arr

      integer :: iq, iw, nw_out

      nw_out = sc_nw_print(nw, w_arr)
      open(ofileno, file=filn)
      if (print_real_w .and. present(w_arr))  then
         if (nelem==9) then
            write (ofileno,'(a,a)') &
               "#    iq    q_x        q_y      q_x             w(Hz)           Re(S_xx)        Re(S_xy)        Re(S_xz)",&
               "       Re(S_yx)        Re(S_yy)        Re(S_yz)       Re(S_zx)        Re(S_zy)        Re(S_zz)         |S|"
         else
            write (ofileno,'(a)') &
               "#    iq    q_x        q_y      q_x             w(Hz)           Re(S_xx)        Re(S_yy)        Re(S_zz)         |S|      "
         end if
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10015) iq,q(1,iq), q(2,iq),q(3,iq),w_arr(iw), &
                  real(corr_out(:,iq,iw)),real(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec)
            end do
         end do
      else
         if (nelem==9) then
            write (ofileno,'(a,a)') &
               "#    iq    q_x        q_y      q_x          qw       Re(S_xx)        Re(S_xy)        Re(S_xz)",&
               "       Re(S_yx)        Re(S_yy)        Re(S_yz)       Re(S_zx)        Re(S_zy)        Re(S_zz)         |S|"
         else
            write (ofileno,'(a)') &
               "#    iq    q_x        q_y      q_x          qw       Re(S_xx)        Re(S_yy)        Re(S_zz)         |S|      "
         end if
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10005) iq,q(1,iq), q(2,iq),q(3,iq),iw, &
                  real(corr_out(:,iq,iw)),real(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec)
            end do
         end do
      end if
      close(ofileno)

      10005 format (i7,3f10.6,2x,i7,2x,17es16.8)
      10015 format (i7,3f10.6,2x,es16.8,2x,17es16.8)

   end subroutine corr_write_recorr

   subroutine corr_write_aicorr(nq,nw,nelem,filn,corr_out,w_arr)
      !
      implicit none

      integer, intent(in) :: nq
      integer, intent(in) :: nw
      integer, intent(in) :: nelem
      character(len=*), intent(in) :: filn
      complex(dblprec), dimension(nelem,nq,nw) :: corr_out
      real(dblprec), dimension(nw), intent(in), optional :: w_arr

      integer :: iq, iw, nw_out

      nw_out = sc_nw_print(nw, w_arr)
      open(ofileno, file=filn)
      if (print_real_w .and. present(w_arr))  then
         if (nelem==9) then
            write (ofileno,'(a,a)') &
               "#    iq    q_x        q_y      q_x            w(Hz)         Im(S_xx)        Im(S_xy)        Im(S_xz)",&
               "       Im(S_yx)        Im(S_yy)        Im(S_yz)       Im(S_zx)        Im(S_zy)        Im(S_zz)         |S|"
         else
            write (ofileno,'(a)') &
               "#    iq    q_x        q_y      q_x            w(Hz)         Im(S_xx)        Im(S_yy)        Im(S_zz)         |S|      "
         end if
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10015) iq,q(1,iq), q(2,iq),q(3,iq),w_arr(iw), &
                  aimag(corr_out(:,iq,iw))!,real(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec)
            end do
         end do
      else
         if (nelem==9) then
            write (ofileno,'(a,a)') &
               "#    iq    q_x        q_y      q_x          iw       Im(S_xx)        Im(S_xy)        Im(S_xz)",&
               "       Im(S_yx)        Im(S_yy)        Im(S_yz)       Im(S_zx)        Im(S_zy)        Im(S_zz)         |S|"
         else
            write (ofileno,'(a)') &
               "#    iq    q_x        q_y      q_x          iw       Im(S_xx)        Im(S_yy)        Im(S_zz)         |S|      "
         end if
         do iq=1,Nq
            do iw=1,nw_out
               write (ofileno,10005) iq,q(1,iq), q(2,iq),q(3,iq),iw, &
                  aimag(corr_out(:,iq,iw))!,real(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec)
            end do
         end do
      end if
      close(ofileno)

      10005 format (i7,3f10.6,2x,i7,2x,17es16.8)
      10015 format (i7,3f10.6,2x,es16.8,2x,17es16.8)

   end subroutine corr_write_aicorr

   subroutine corr_write_compcorr(nq,nw,nelem,filn,corr_out,w_arr)
      !
      implicit none

      integer, intent(in) :: nq
      integer, intent(in) :: nw
      integer, intent(in) :: nelem
      character(len=*), intent(in) :: filn
      complex(dblprec), dimension(nelem,nq,nw) :: corr_out
      real(dblprec), dimension(nw), intent(in), optional :: w_arr

      integer :: iq, iw, nw_out



      nw_out = sc_nw_print(nw, w_arr)
      open(ofileno, file=filn)
      do iq=1,Nq
         do iw=1,nw_out
            write (ofileno,10005) iq,q(1,iq), q(2,iq),q(3,iq),iw, &
               abs(corr_out(1,iq,iw)),atan2(aimag(corr_out(1,iq,iw)),real(corr_out(1,iq,iw))), &
               abs(corr_out(2,iq,iw)),atan2(aimag(corr_out(2,iq,iw)),real(corr_out(2,iq,iw))), &
               abs(corr_out(3,iq,iw)),atan2(aimag(corr_out(3,iq,iw)),real(corr_out(3,iq,iw))), &
               abs(sum(conjg(corr_out(:,iq,iw))*corr_out(:,iq,iw))**0.5_dblprec)
         end do
      end do
      close(ofileno)

      10005 format (i7,3f10.6,2x,i7,2x,17es16.8)

   end subroutine corr_write_compcorr

   subroutine corr_write_compcorr_list(nq,nw,nelem,filn,corr_out,w_arr)
      !
      implicit none

      integer, intent(in) :: nq
      integer, intent(in) :: nw
      integer, intent(in) :: nelem
      character(len=*), intent(in) :: filn
      complex(dblprec), dimension(nelem,nq,nw) :: corr_out
      real(dblprec), dimension(nw), intent(in), optional :: w_arr

      integer :: iq
      integer, dimension(nelem) :: iidx



      open(ofileno, file=filn)
      do iq=1,Nq
         iidx=maxloc(abs(corr_out(:,iq,1:nw/2+1)),2)
         write (ofileno,10006) iq,q(1,iq), q(2,iq),q(3,iq), &
               iidx(1), abs(corr_out(1,iq,iidx(1))),atan2(aimag(corr_out(1,iq,iidx(1))),real(corr_out(1,iq,iidx(1)))), &
               iidx(2), abs(corr_out(2,iq,iidx(2))),atan2(aimag(corr_out(2,iq,iidx(2))),real(corr_out(2,iq,iidx(2)))), &
               iidx(3), abs(corr_out(3,iq,iidx(3))),atan2(aimag(corr_out(3,iq,iidx(3))),real(corr_out(3,iq,iidx(3))))
      end do
      close(ofileno)

      10006 format (i6,3f10.6,2x,i6,2es16.8,1x,i6,2es16.8,1x,i6,2es16.8)

   end subroutine corr_write_compcorr_list



end module Correlation_Print
