!------------------------------------------------------------------------------------
!> @brief Data and routines for calculate connected spin correlation function \f$ \mathbf{S}\left(\mathbf{r},t\right)\f$
!> and Fourier transforms \f$\mathbf{S}\left(\mathbf{q},\omega\right)\f$
!> @details
!> In this routine magnon disperion relations, magnon density of states, etc. are calculated from the
!> time and spatially displaced correlation function \f$ C^k \left(\mathbf{r}-\mathbf{r'},t\right)\f$ which is defined as
!> \f$ C^k (\mathbf{r}-\mathbf{r'},t) = \langle m^k_{\mathbf{r}}(t) m^k_{\mathbf{r'}}(0) \rangle - \langle m^k_{\mathbf{r}}(t) \rangle \langle m^k_{\mathbf{r'}}(0) \rangle\f$.
!> Using this one can then calculate the dynamical structure factor \f$ \mathbf{S}\left(\mathbf{q},\omega\right)\f$, via a Fourier transforms
!> of the correlation function
!> \f$ S^k(\mathbf{q},\omega) = \frac{1}{\sqrt{2\pi}N} \sum_{\mathbf{r},\mathbf{r'}} e^{i\mathbf{q}\cdot(\mathbf{r}-\mathbf{r'})} \int_{-\infty}^{\infty} e^{i\omega t} C^k (\mathbf{r}-\mathbf{r'},t) dt\f$
!> @author
!> A. Bergman, L. Bergqvist, J. Hellsvik, J. Chico
!> @todo Automatic generation of q-points for do_sc="Y"
!------------------------------------------------------------------------------------
module Correlation_core
   use Parameters
   use Profiling
   use Correlation_type
   use Correlation_utils
   use Correlation_print
   use Correlation_kernels
   use Correlation_filter
   use Correlation_fft
   use Qvectors
   use Omegas
   !
   implicit none
   !
contains

   !---------------------------------------------------------------------------------
   ! SUBROUTINE: calc_gk2
   !> @brief Calculate \f$\mathbf{S}\left(\mathbf{q},t\right)\f$ for obtaining \f$\mathbf{S}\left(\mathbf{q},\omega\right)\f$ after FT
   !> @details For static correlations, each Fourier amplitude is normalized by
   !> the number of atoms.  The accumulated amplitude is divided by the total
   !> number of static samples and ensembles before it is squared.  With this
   !> per-atom convention, a unit ferromagnet has Tr(S(q=0))=1 and
   !> Tr(S(r))=1 for every lattice displacement when the q mesh is complete.
   !---------------------------------------------------------------------------------
   subroutine calc_gk2(Natom, Mensemble, NT,atype,Nchmax,achtype, cc, coord, simid, SA, flag)
      !
      use Constants
      use InputData, only : do_ralloy
      use Math_functions, only : gramms
      !
      implicit none
      !
      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble !< Number of ensembles
      integer, intent(in) :: NT           !< Number of types of atoms
      integer, dimension(Natom), intent(in) :: atype        !< Type of atom
      integer, intent(in) :: Nchmax       !< Number of chemical types
      integer, dimension(Natom), intent(in) :: achtype      !< Chemistry of atom

      type(corr_t), intent(inout) :: cc !< Derived type for correlation data
      real(dblprec), dimension(3,Natom), intent(in) :: coord !< Coordinates of atoms
      character(len=8), intent(in) :: simid !< Name of simulation
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: SA     !< First vector to correlate
      integer, intent(inout) :: flag  !< Setup, sample, or print
      !
      integer ::  l, i_stat, i_all
      complex(dblprec) :: i, iqfac
      real(dblprec) :: nainv, mavg_norm, win_fac
      real(dblprec), dimension(3) :: SA_avrg
      real(dblprec) :: qfac
      !
      !

      i=(0.0_dblprec,1.0_dblprec)

      if(cc%gk_flag==0) then

         ! First call, allocate and clear arrays
         cc%sc_nensemble=Mensemble
         allocate(cc%m_k(3,nq),stat=i_stat)
         call memocc(i_stat,product(shape(cc%m_k))*kind(cc%m_k),'m_k','calc_gk2')
         cc%m_k=0.0_dblprec

         if(cc%do_proj=='C'.or.cc%do_proj=='Y') then
            allocate(cc%m_k_proj(3,nt,nq),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_k_proj))*kind(cc%m_k_proj),'m_k_proj','calc_gk2')
            cc%m_k_proj=0.0_dblprec
         end if

         if((cc%do_projch=='C'.or.cc%do_projch=='Y') .and. do_ralloy /= 0 .and. Nchmax > 0) then
            allocate(cc%m_k_projch(3,Nchmax,nq),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_k_projch))*kind(cc%m_k_projch),'m_k_projch','calc_gk2')
            cc%m_k_projch=0.0_dblprec
         else if (cc%do_projch=='C'.or.cc%do_projch=='Y') then
            write(*,*) 'WARNING: chemical static projection disabled: random-alloy data not enabled.'
         end if

         if (cc%do_sc_local_axis=='Y'.or.cc%do_sc_local_axis=='B') then

            call calc_mavrg_vec(Natom,Mensemble,SA,SA_avrg,cc%SA_axis)
            cc%mavg_local_axis=SA

            call find_local_rotmat(Natom*Mensemble,SA,cc%mavg_local_rotmat)

         else

            call calc_mavrg_vec(Natom,Mensemble,SA,SA_avrg,cc%SA_axis)

            do l=1,Mensemble
               !SA_axis(:,l)=SA_axis(:,l)/Natom
               mavg_norm=sum(cc%SA_axis(:,l)*cc%SA_axis(:,l))**0.5_dblprec
               if(mavg_norm>1.0d-2) then
                  cc%SA_axis(:,l)=cc%SA_axis(:,l)/mavg_norm
               else
                  cc%SA_axis(:,l)=(/0.0_dblprec,0.0_dblprec,1.0_dblprec/)
               end if

            end do

            !call gramms(cc%SA_axis,cc%mort_axis,Mensemble)

         end if
         !
         call find_rmid(r_mid,coord,Natom)

         cc%gk_flag=1
         cc%sc_nsamp=0
         flag=1

      end if

      nainv=1.0_dblprec/Natom
      qfac=2.0_dblprec*pi

      ! Calculate g(k) for the current iteration and add to G(k,t)
      if (cc%gk_flag==1.and.flag<2) then

         iqfac=i*qfac

         ! Project measurable to local axis if supposed to
         call project_local_axis(Natom,Mensemble,cc,SA)

         win_fac=1.0_dblprec*nainv
         call corr_kernel_single(Natom,Mensemble,1,nq,coord,r_mid,iqfac,win_fac,cc%m_loc,cc%m_k(1:3,1:nq))

         ! Total equal-time structure factor <|m_l(q)|^2>, per sample and ensemble
         if (cc%sc_static_total=='Y') call static_total_accumulate(Natom,Mensemble,coord,iqfac,win_fac,cc)


         if(cc%do_proj=='C'.or.cc%do_proj=='Y') then
            call corr_kernel_proj(Natom,NT,Mensemble,1,nq,coord,r_mid,atype,iqfac,win_fac,cc%m_loc,cc%m_k_proj(:,:,1:nq))
         end if

         if((cc%do_projch=='C'.or.cc%do_projch=='Y') .and. allocated(cc%m_k_projch)) then
            call corr_kernel_proj(Natom,Nchmax,Mensemble,1,nq,coord,r_mid,achtype,iqfac,win_fac,cc%m_loc,cc%m_k_projch(:,:,1:nq))
         end if

         cc%sc_nsamp=cc%sc_nsamp +  1

      end if

      ! Final operations, transform and print
      if (flag==2) then

         if (flag==2) cc%gk_flag=2

         call print_gk(NT, Nchmax, cc, cc, simid, cc%label)

         call print_gr(Natom, NT, Nchmax, cc, coord, simid)

         if (allocated(cc%m_k_tot)) then
            i_all=-product(shape(cc%m_k_tot))*kind(cc%m_k_tot)
            deallocate(cc%m_k_tot,stat=i_stat)
            call memocc(i_stat,i_all,'m_k_tot','calc_gk2')
         end if

         i_all=-product(shape(cc%m_k))*kind(cc%m_k)
         deallocate(cc%m_k,stat=i_stat)
         call memocc(i_stat,i_all,'m_k','calc_gk2')

         if(cc%do_proj=='C'.or.cc%do_proj=='Y') then
            i_all=-product(shape(cc%m_k_proj))*kind(cc%m_k_proj)
            deallocate(cc%m_k_proj,stat=i_stat)
            call memocc(i_stat,i_all,'m_k_proj','calc_gk2')
         end if

         if((cc%do_projch=='C'.or.cc%do_projch=='Y') .and. allocated(cc%m_k_projch)) then
            i_all=-product(shape(cc%m_k_projch))*kind(cc%m_k_projch)
            deallocate(cc%m_k_projch,stat=i_stat)
            call memocc(i_stat,i_all,'m_k_projch','calc_gk2')
         end if

      end if

      if (flag==3) then
         !call deallocate_gk(cc)
      end if

      return
      !
      !
   end subroutine calc_gk2

   !---------------------------------------------------------------------------------
   !> @brief S(q,t) -> S(q,w) for nelem components per q: FFT (sc_transform F) on a
   !> uniform mesh, otherwise the direct windowed sum
   !---------------------------------------------------------------------------------
   subroutine corr_transform(nelem,cc,kt,kw)
      implicit none
      integer, intent(in) :: nelem
      type(corr_t), intent(in) :: cc
      complex(dblprec), dimension(nelem*nq,cc%sc_max_nstep), intent(in) :: kt
      complex(dblprec), dimension(nelem*nq,cc%nw), intent(out) :: kw
      integer :: t
      real(dblprec), dimension(cc%sc_max_nstep) :: win

      if (cc%sc_transform=='F' .and. uniform_mesh(cc)) then
         do t=1,cc%sc_max_nstep
            win(t)=sc_window_fac(sc_window_fun,t,cc%sc_max_nstep)
         end do
         call fft_time_transform(nelem*nq,cc%nw,cc%sc_max_nstep,win,kt,kw)
      else
         if (cc%sc_transform=='F') write(*,'(1x,a)') &
            'WARNING: sc_transform F needs a uniform time step; using the direct transform'
         call corr_kernel_time(nq,cc%nw,nelem,cc,cc%dt,sc_window_fun,kt,kw)
      end if
   end subroutine corr_transform

   !> True if w_j = (j-1)*dww and, when known, the sampled time steps are equal
   logical function uniform_mesh(cc)
      use Constants, only : pi
      implicit none
      type(corr_t), intent(in) :: cc
      integer :: j
      real(dblprec) :: dww
      uniform_mesh = cc%nw>1
      if (.not.uniform_mesh) return
      dww = cc%w(2)-cc%w(1)
      do j=1,cc%nw
         if (abs(cc%w(j)-(j-1)*dww) > 1.0e-9_dblprec*j*dww) uniform_mesh = .false.
      end do
      if (allocated(cc%dt) .and. cc%sc_tidx>0) then
         do j=1,cc%sc_tidx
            if (abs(cc%dt(j)-cc%dt(1)) > 1.0e-12_dblprec*cc%dt(1)) uniform_mesh = .false.
         end do
         if (abs(dww*cc%nw*cc%dt(1)-2.0_dblprec*pi) > 1.0e-9_dblprec) uniform_mesh = .false.
      end if
   end function uniform_mesh

   !---------------------------------------------------------------------------------
   !> @brief Frequencies the direct S(q,t)->S(q,w) transform must compute
   !> @details Only with sc_print_emax: the outputs then read j = 1..sc_nw_print;
   !> do_sc_list also reads nw/2+1, and the sc_qhalf powder average the mirrored
   !> indices nw+2-j. swdos is normalized and summed over the computed range.
   !> Without sc_print_emax swdos reads the whole mesh, so nothing is skipped. The
   !> resolution convolutions (do_conv) read neighbours across the whole mesh and
   !> the FFT computes all frequencies anyway, so those keep the full set too.
   !---------------------------------------------------------------------------------
   subroutine set_needed_frequencies(cc)
      implicit none
      type(corr_t), intent(inout) :: cc
      logical, dimension(:), allocatable :: need
      integer :: j, nwp, i_stat, i_all

      if (allocated(cc%w_idx)) then
         i_all=-product(shape(cc%w_idx))*kind(cc%w_idx)
         deallocate(cc%w_idx,stat=i_stat)
         call memocc(i_stat,i_all,'w_idx','set_needed_frequencies')
      end if
      cc%nwc = cc%nw
      if (sc_print_emax<=0.0_dblprec .or. do_conv/='N' .or. cc%sc_transform=='F' .or. cc%nw<2) return

      allocate(need(cc%nw))
      need = .false.
      nwp = sc_nw_print(cc%nw,cc%w)
      need(1:nwp) = .true.
      if (cc%do_sc_list=='Y') need(1:min(cc%nw,cc%nw/2+1)) = .true.
      if (allocated(q_mult)) then
         if (any(q_mult>1)) then
            do j=2,nwp
               need(cc%nw+2-j) = .true.
            end do
         end if
      end if
      cc%nwc = count(need)
      allocate(cc%w_idx(cc%nwc),stat=i_stat)
      call memocc(i_stat,product(shape(cc%w_idx))*kind(cc%w_idx),'w_idx','set_needed_frequencies')
      cc%w_idx = pack([(j,j=1,cc%nw)], need)
      deallocate(need)
      if (cc%nwc<cc%nw) write(*,'(1x,a,i8,a,i8,a)') 'S(q,w): computing ',cc%nwc,' of ',cc%nw, &
         ' frequencies (the others are not written)'
   end subroutine set_needed_frequencies

   !---------------------------------------------------------------------------------
   !> @brief GPU path with sc_transform F: compute m_kw (and projections) on the host
   !> from the streamed m_kt
   !---------------------------------------------------------------------------------
   subroutine transform_from_kt(cc)
      implicit none
      type(corr_t), intent(inout) :: cc
      if (cc%sc_transform=='F') call series_to_spectrum(cc)
   end subroutine transform_from_kt

   !---------------------------------------------------------------------------------
   !> @brief S(q,t) -> S(q,w) for the total and projected series of cc
   !> @details If S(q,t) is not read afterwards and the FFT is used, each series is
   !> transformed in place and its storage becomes the spectrum, so a series and its
   !> spectrum never coexist. The spectrum then keeps the sc_max_nstep >= nw columns
   !> of the series; only 1:nw are used. Otherwise the spectrum is allocated next to
   !> the series.
   !---------------------------------------------------------------------------------
   subroutine series_to_spectrum(cc)
      implicit none
      type(corr_t), intent(inout) :: cc
      integer :: t, nt, i_stat, i_all
      logical :: inplace
      real(dblprec), dimension(:), allocatable :: win

      nt = cc%sc_max_nstep
      inplace = cc%sc_transform=='F' .and. .not.cc%keep_series .and. cc%nw<=nt
      if (inplace) inplace = uniform_mesh(cc)
      allocate(win(nt))
      do t=1,nt
         win(t)=sc_window_fac(sc_window_fun,t,nt)
      end do

      if (allocated(cc%m_kt)) then
         if (allocated(cc%m_kw)) then
            i_all=-product(shape(cc%m_kw))*kind(cc%m_kw)
            deallocate(cc%m_kw,stat=i_stat)
            call memocc(i_stat,i_all,'cc%m_kw','series_to_spectrum')
         end if
         if (inplace) then
            call fft_time_transform_inplace(size(cc%m_kt,1)*nq,cc%nw,nt,win,cc%m_kt)
            call move_alloc(cc%m_kt,cc%m_kw)
         else
            allocate(cc%m_kw(size(cc%m_kt,1),nq,cc%nw),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_kw))*kind(cc%m_kw),'cc%m_kw','series_to_spectrum')
            cc%m_kw=0.0_dblprec
            call corr_transform(size(cc%m_kt,1),cc,cc%m_kt,cc%m_kw)
         end if
      end if

      if (allocated(cc%m_kt_proj) .and. (cc%do_proj=='Q'.or.cc%do_proj=='Y')) then
         if (allocated(cc%m_kw_proj)) then
            i_all=-product(shape(cc%m_kw_proj))*kind(cc%m_kw_proj)
            deallocate(cc%m_kw_proj,stat=i_stat)
            call memocc(i_stat,i_all,'cc%m_kw_proj','series_to_spectrum')
         end if
         if (inplace) then
            call fft_time_transform_inplace(size(cc%m_kt_proj,1)*size(cc%m_kt_proj,2)*nq,cc%nw,nt,win,cc%m_kt_proj)
            call move_alloc(cc%m_kt_proj,cc%m_kw_proj)
         else
            allocate(cc%m_kw_proj(size(cc%m_kt_proj,1),size(cc%m_kt_proj,2),nq,cc%nw),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_kw_proj))*kind(cc%m_kw_proj),'cc%m_kw_proj','series_to_spectrum')
            cc%m_kw_proj=0.0_dblprec
            call corr_transform(size(cc%m_kt_proj,1)*size(cc%m_kt_proj,2),cc,cc%m_kt_proj,cc%m_kw_proj)
         end if
      end if

      if (allocated(cc%m_kt_projch) .and. (cc%do_projch=='Q'.or.cc%do_projch=='Y')) then
         if (allocated(cc%m_kw_projch)) then
            i_all=-product(shape(cc%m_kw_projch))*kind(cc%m_kw_projch)
            deallocate(cc%m_kw_projch,stat=i_stat)
            call memocc(i_stat,i_all,'cc%m_kw_projch','series_to_spectrum')
         end if
         if (inplace) then
            call fft_time_transform_inplace(size(cc%m_kt_projch,1)*size(cc%m_kt_projch,2)*nq,cc%nw,nt,win,cc%m_kt_projch)
            call move_alloc(cc%m_kt_projch,cc%m_kw_projch)
         else
            allocate(cc%m_kw_projch(size(cc%m_kt_projch,1),size(cc%m_kt_projch,2),nq,cc%nw),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_kw_projch))*kind(cc%m_kw_projch),'cc%m_kw_projch','series_to_spectrum')
            cc%m_kw_projch=0.0_dblprec
            call corr_transform(size(cc%m_kt_projch,1)*size(cc%m_kt_projch,2),cc,cc%m_kt_projch,cc%m_kw_projch)
         end if
      end if
      deallocate(win)
   end subroutine series_to_spectrum

   !---------------------------------------------------------------------------------
   !> @brief Accumulate Re m_l^a(q) conjg(m_l^b(q)) of every ensemble l for the total
   !> equal-time structure factor (sc_static_total). cc%m_loc holds the sample.
   !---------------------------------------------------------------------------------
   subroutine static_total_accumulate(Natom,Mensemble,coord,iqfac,win_fac,cc)
      implicit none
      integer, intent(in) :: Natom, Mensemble
      real(dblprec), dimension(3,Natom), intent(in) :: coord
      complex(dblprec), intent(in) :: iqfac
      real(dblprec), intent(in) :: win_fac
      type(corr_t), intent(inout) :: cc

      integer :: iq, l, a, b, i_stat
      complex(dblprec), dimension(:,:), allocatable :: mt

      if (.not.allocated(cc%m_k_tot)) then
         allocate(cc%m_k_tot(3,3,nq),stat=i_stat)
         call memocc(i_stat,product(shape(cc%m_k_tot))*kind(cc%m_k_tot),'m_k_tot','static_total_accumulate')
         cc%m_k_tot = 0.0_dblprec
      end if
      allocate(mt(3*Mensemble,nq))
      mt = 0.0_dblprec
      call corr_kernel_single(Natom,Mensemble,Mensemble,nq,coord,r_mid,iqfac,win_fac,cc%m_loc,mt)
      !$omp parallel do default(shared) private(iq,l,a,b)
      do iq=1,nq
         do l=1,Mensemble
            do b=1,3
               do a=1,3
                  cc%m_k_tot(a,b,iq) = cc%m_k_tot(a,b,iq) + real(mt(3*(l-1)+a,iq)*conjg(mt(3*(l-1)+b,iq)),dblprec)
               end do
            end do
         end do
      end do
      !$omp end parallel do
      deallocate(mt)
   end subroutine static_total_accumulate

   !---------------------------------------------------------------------------------
   ! SUBROUTINE: calc_gkt
   !> @brief Calculate \f$\mathbf{S}\left(\mathbf{q},t\right)\f$ for obtaining \f$\mathbf{S}\left(\mathbf{q},\omega\right)\f$ after FT
   !---------------------------------------------------------------------------------
   subroutine calc_gkt(Natom, Mensemble, NT,atype,Nchmax,achtype, cc, coord, SA, flag)
      !
      use Constants
      use Math_functions, only : gramms
      !
      implicit none
      !
      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble !< Number of ensembles
      integer, intent(in) :: NT           !< Number of types of atoms
      integer, dimension(Natom), intent(in) :: atype        !< Type of atom
      integer, intent(in) :: Nchmax       !< Number of chemical types
      integer, dimension(Natom), intent(in) :: achtype      !< Chemistry of atom

      type(corr_t), intent(inout) :: cc !< Derived type for correlation data
      real(dblprec), dimension(3,Natom), intent(in) :: coord !< Coordinates of atoms
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: SA     !< First vector to correlate
      integer, intent(inout) :: flag  !< Setup, sample, or print
      !
      integer ::  l, i_stat
      complex(dblprec) :: i, iqfac
      real(dblprec) :: nainv, mavg_norm, win_fac
      real(dblprec), dimension(3) :: SA_avrg
      real(dblprec) :: qfac
      !
      !

      i=(0.0_dblprec,1.0_dblprec)

      if(cc%gkt_flag==0) then

         ! First call, allocate and clear arrays
         allocate(cc%m_kt(3*cc%nser,nq,cc%sc_max_nstep),stat=i_stat)
         call memocc(i_stat,product(shape(cc%m_kt))*kind(cc%m_kt),'cc%m_kt','calc_gkt')
         cc%m_kt=0.0_dblprec

         if(cc%do_proj=='Q'.or.cc%do_proj=='T'.or.cc%do_proj=='Y') then
            allocate(cc%m_kt_proj(3*cc%nser,nt,nq,cc%sc_max_nstep),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_kt_proj))*kind(cc%m_kt_proj),'cc%m_kt_proj','calc_gkt')
            cc%m_kt_proj=0.0_dblprec
         end if

         if(cc%do_projch=='Q'.or.cc%do_projch=='T'.or.cc%do_projch=='Y') then
            allocate(cc%m_kt_projch(3*cc%nser,Nchmax,nq,cc%sc_max_nstep),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_kt_projch))*kind(cc%m_kt_projch),'cc%m_kt_projch','calc_gkt')
            cc%m_kt_projch=0.0_dblprec
         end if


         !call allocate_corr(Natom,Mensemble, cc)

         if (cc%do_sc_local_axis=='Y'.or.cc%do_sc_local_axis=='B') then

            call calc_mavrg_vec(Natom,Mensemble,SA,SA_avrg,cc%SA_axis)
            cc%mavg_local_axis=SA

            call find_local_rotmat(Natom*Mensemble,SA,cc%mavg_local_rotmat)

         else

            call calc_mavrg_vec(Natom,Mensemble,SA,SA_avrg,cc%SA_axis)

            do l=1,Mensemble
               !SA_axis(:,l)=SA_axis(:,l)/Natom
               mavg_norm=sum(cc%SA_axis(:,l)*cc%SA_axis(:,l))**0.5_dblprec
               if(mavg_norm>1.0d-2) then
                  cc%SA_axis(:,l)=cc%SA_axis(:,l)/mavg_norm
               else
                  cc%SA_axis(:,l)=(/0.0_dblprec,0.0_dblprec,1.0_dblprec/)
               end if

            end do


         end if
         !

         cc%gkt_flag=1
         cc%sc_samp_done=0
         flag=1

      end if

      nainv=1.0_dblprec/Natom
      qfac=2.0_dblprec*pi

      ! Calculate g(k) for the current iteration and add to G(k,t)
      if (cc%gkt_flag==1.and.flag<2) then

         iqfac=i*qfac

         ! Project measurable to local axis if supposed to
         call project_local_axis(Natom,Mensemble,cc,SA)

         win_fac=1.0_dblprec*nainv
         call corr_kernel_single(Natom,Mensemble,cc%nser,nq,coord,r_mid,iqfac,win_fac,cc%m_loc,cc%m_kt(:,:,cc%sc_tidx))

         if(cc%do_proj=='Q'.or.cc%do_proj=='T'.or.cc%do_proj=='Y') then
            call corr_kernel_proj(Natom,NT,Mensemble,cc%nser,nq,coord,r_mid,atype,iqfac,win_fac,cc%m_loc,cc%m_kt_proj(:,:,:,cc%sc_tidx))
         end if

         if(cc%do_projch=='Q'.or.cc%do_projch=='T'.or.cc%do_projch=='Y') then
            call corr_kernel_proj(Natom,Nchmax,Mensemble,cc%nser,nq,coord,r_mid,achtype,iqfac,win_fac, &
                     cc%m_loc,cc%m_kt_projch(:,:,1:nq,cc%sc_tidx))
         end if

      end if

      ! Final operations, transform and print
      if (flag==2) then

         if (flag==2) cc%gkt_flag=2

         call calc_gkw(NT, Nchmax, cc)

      end if

      !!!if (flag==3) then

      !!!   call print_gkw(Natom, Mensemble,NT,atype,Nchmax,achtype, cc, coord, simid, cc%label)

      !!!end if

      !!!if (flag==4) then

      !!!   call print_gkt(Natom, Mensemble,NT,atype,Nchmax,achtype, cc, coord, simid, cc%label)

      !!!end if

      !!!if (flag==-1) then

      !!!   call deallocate_gkw(cc)

      !!!end if

      return
      !
      !
   end subroutine calc_gkt

subroutine calc_gkw(NT, Nchmax, cc)

      use Constants
      use Math_functions, only : gramms
      !
      implicit none
      !
      integer, intent(in) :: NT           !< Number of types of atoms
      integer, intent(in) :: Nchmax       !< Number of chemical types

      type(corr_t), intent(inout) :: cc !< Derived type for correlation data

      !
      integer  :: i_stat, j
      complex(dblprec)  :: i
      !
      !

      i=(0.0_dblprec,1.0_dblprec)


         !print *,'-------------------------------------------------------------', label


         if(.not.allocated(cc%m_kt)) then
            allocate(cc%m_kt(3*cc%nser,nq,cc%sc_max_nstep),stat=i_stat)
            call memocc(i_stat,product(shape(cc%m_kt))*kind(cc%m_kt),'cc%m_kt','calc_gkw')
            cc%m_kt=0.0_dblprec
         end if
         allocate(cc%dt(cc%sc_max_nstep),stat=i_stat)
         call memocc(i_stat,product(shape(cc%dt))*kind(cc%dt),'cc%dt','calc_gkw')

         allocate(cc%time(cc%sc_max_nstep),stat=i_stat)
         call memocc(i_stat,product(shape(cc%time))*kind(cc%time),'cc%time','calc_gkw')

         ! Fill time arrays
         do j=1,cc%sc_max_nstep
            cc%dt(j) = cc%scstep_arr(j)*cc%deltat_corr(j)
         end do
         cc%time(1)=0.0_dblprec
         do j=2,cc%sc_max_nstep
            cc%time(j)=cc%time(j-1)+cc%dt(j)
         end do

         call calc_sqt_conv(3*cc%nser,cc,cc%dt,cc%m_kt)
         if(cc%do_proj=='Q'.or.cc%do_proj=='Y') call calc_sqt_conv(3*cc%nser*nt,cc,cc%dt,cc%m_kt_proj)
         if(cc%do_projch=='Q'.or.cc%do_projch=='Y') call calc_sqt_conv(3*cc%nser*Nchmax,cc,cc%dt,cc%m_kt_projch)

         call series_to_spectrum(cc)

         ! Remove the sampling-filter droop, then apply the optional resolution convolutions
         call filter_correct(cc)
         call calc_sqw_conv(3*cc%nser,cc%nw,cc%m_kw)
         if (allocated(cc%m_kw_proj)) call calc_sqw_conv(3*cc%nser*nt,cc%nw,cc%m_kw_proj)
         if (allocated(cc%m_kw_projch)) call calc_sqw_conv(3*cc%nser*Nchmax,cc%nw,cc%m_kw_projch)

         !
      !
   end subroutine calc_gkw

   !---------------------------------------------------------------------------------
   ! SUBROUTINE: calc_sr
   !> @brief Perform only spatial correlation in real space to be able to deal with non periodic systems
   !---------------------------------------------------------------------------------
   subroutine calc_sr(Natom, Mensemble, cc, simid, emomM, cr_flag)
      !

      implicit none
      !
      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble !< Number of ensembles
      type(corr_t) :: cc !< Correlation struct
      character(len=8), intent(in) :: simid !< Name of simulation
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: emomM  !< Current magnetic moment vector
      integer, intent(inout) :: cr_flag  !< Allocate or deallocate (1/-1)
      !
      integer :: iatom,r,l,i_stat,i_all, c_idx
      character(len=30) :: filn
      integer :: nrbin, ibin, jbin
      real(dblprec) :: radius, radial_eps, tmp_radius, tmp_weight
      real(dblprec), allocatable :: radial_r(:), radial_weight(:)
      real(dblprec), allocatable :: radial_corr(:,:)

      if(cr_flag==0) then
         ! First call, allocate and clear arrays
         
         !!! Create neighbour list for truncated S(r) correlations
         !!call f_get_nnlist(Natom,coord,cc%cr_list,cc%cr_vect,cc%cr_nnmax,1,cc%cr_cut)
         !!! Identify identical r-vectors and create look-up table
         !!call f_get_nnhist(Natom,cc%cr_list,cc%cr_vect,cc%cr_nnmax,cc%cr_nhist,cc%cr_uniq_vect,cc%cr_lut,1)
        
         allocate(cc%corr_sr(3,cc%cr_nhist),stat=i_stat)
         call memocc(i_stat,product(shape(cc%corr_sr))*kind(cc%corr_sr),'cc%corr_sr','calc_sr')

         allocate(cc%cr_hist(cc%cr_nhist),stat=i_stat)
         call memocc(i_stat,product(shape(cc%cr_hist))*kind(cc%cr_hist),'cc%cr_hist','calc_sr')

         cc%corr_sr=0.0_dblprec
         cc%cr_hist=0.0_dblprec
         cr_flag=1
         cc%sc_samp_done_sr=0
      
      end if

      if (cr_flag==1) then
         ! Calculate s(k) for the current iteration and add to average of G(k)

         !!! if (cc%do_connected=='Y') then
         !!!    !$omp parallel do default(shared) private(iatom,l) schedule(static)
         !!!    do l=1,Mensemble
         !!!       do iatom=1,Natom
         !!!          connected(1,iatom)=connected(1,iatom)+emomM(1,iatom,l)
         !!!          connected(2,iatom)=connected(2,iatom)+emomM(2,iatom,l)
         !!!          connected(3,iatom)=connected(3,iatom)+emomM(3,iatom,l)
         !!!       enddo
         !!!    enddo
         !!!    !$omp end parallel do
         !!! else
         !!!    connected(:,:)=0.0_dblprec
         !!! endif

         !!!$omp parallel do default(shared) private(r,iatom,l,c_idx) schedule(static)
         do l=1,Mensemble
            do iatom=1,Natom
               !do r=1,Natom
               do r=1,cc%cr_list(1,iatom)
                  c_idx = cc%cr_lut(r,iatom)
                  cc%corr_sr(:,c_idx) = cc%corr_sr(:,c_idx) + emomM(:,iatom,l) * emomM(:,cc%cr_list(r+1,iatom),l)  
                  cc%cr_hist(c_idx) = cc%cr_hist(c_idx) + 1.0_dblprec
                  !cc%corr_sr(1,iatom)=cc%corr_sr(1,iatom)+emomM(1,iatom,l)*emomM(1,r,l)*nainv-connected(1,iatom)*connected(1,r)/Mensemble
                  !cc%corr_sr(2,iatom)=cc%corr_sr(2,iatom)+emomM(2,iatom,l)*emomM(2,r,l)*nainv-connected(2,iatom)*connected(2,r)/Mensemble
                  !cc%corr_sr(3,iatom)=cc%corr_sr(3,iatom)+emomM(3,iatom,l)*emomM(3,r,l)*nainv-connected(3,iatom)*connected(3,r)/Mensemble
               end do
            enddo
         end do
         !!!$omp end parallel do

         cc%sc_samp_done_sr=cc%sc_samp_done_sr+1
      end if

      if (cr_flag==2) then
         ! Finish sampling.  Each displacement is normalized by the number of
         ! pairs that contributed to that displacement.  This gives a true
         ! conditional pair average, independent of boundary multiplicities.
         do r=1,cc%cr_nhist
            if (cc%cr_hist(r)>0.0_dblprec) then
               cc%corr_sr(:,r)=cc%corr_sr(:,r)/cc%cr_hist(r)
            else
               cc%corr_sr(:,r)=0.0_dblprec
            end if
         end do

         ! Write G(r)
         write (filn,'(''dir_sr.'',a,''.out'')') trim(simid)
         open(ofileno,file=filn,status='replace')
         write(ofileno,'(a)') '#       ir     r_x        r_y        r_z              S_xx              S_yy              S_zz       ||S_diag||_2          Tr(S)'
         do r=1,cc%cr_nhist
            write(ofileno,'(i10,3f10.4,5f18.8)') r,cc%cr_uniq_vect(:,r),cc%corr_sr(:,r),&
               norm2(cc%corr_sr(:,r)),sum(cc%corr_sr(:,r))
         end do
         !do r=1,Natom
         !   write(ofileno,'(i10,3f10.4,5f18.8)') r,(coord(l,r),l=1,3),(((cc%corr_sr(l,r))),l=1,3),&
         !      sqrt(cc%corr_sr(1,r)**2+cc%corr_sr(2,r)**2+cc%corr_sr(3,r)**2),cc%corr_sr(1,r)+cc%corr_sr(2,r)+cc%corr_sr(3,r)
         !end do
         close(ofileno)

         ! Write G(|r|)
         write (filn,'(''dir_sra.'',a,''.out'')') trim(simid)
         open(ofileno,file=filn,status='replace')
         write(ofileno,'(a)') '# |r|              S_xx              S_yy              S_zz             |S_diag|          Tr(S)'

         ! Radially average the vector-resolved correlation.  The pair count
         ! is used as the weight so that this is an average over pairs, not an
         ! unweighted average over displacement labels.
         radial_eps=1.0e-10_dblprec
         nrbin=0
         allocate(radial_r(cc%cr_nhist),radial_weight(cc%cr_nhist),radial_corr(3,cc%cr_nhist))
         radial_r=0.0_dblprec
         radial_weight=0.0_dblprec
         radial_corr=0.0_dblprec

         do r=1,cc%cr_nhist
            if (cc%cr_hist(r)<=0.0_dblprec) cycle
            radius=norm2(cc%cr_uniq_vect(:,r))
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
            radial_corr(:,ibin)=radial_corr(:,ibin)+cc%cr_hist(r)*cc%corr_sr(:,r)
            radial_weight(ibin)=radial_weight(ibin)+cc%cr_hist(r)
         end do

         do ibin=1,nrbin
            radial_corr(:,ibin)=radial_corr(:,ibin)/radial_weight(ibin)
         end do

         ! Keep the radial output ordered by distance.
         do ibin=1,nrbin-1
            jbin=minloc(radial_r(ibin:nrbin),1)+ibin-1
            if (jbin/=ibin) then
               tmp_radius=radial_r(ibin)
               radial_r(ibin)=radial_r(jbin)
               radial_r(jbin)=tmp_radius
               tmp_weight=radial_weight(ibin)
               radial_weight(ibin)=radial_weight(jbin)
               radial_weight(jbin)=tmp_weight
               tmp_radius=radial_corr(1,ibin)
               radial_corr(1,ibin)=radial_corr(1,jbin)
               radial_corr(1,jbin)=tmp_radius
               tmp_radius=radial_corr(2,ibin)
               radial_corr(2,ibin)=radial_corr(2,jbin)
               radial_corr(2,jbin)=tmp_radius
               tmp_radius=radial_corr(3,ibin)
               radial_corr(3,ibin)=radial_corr(3,jbin)
               radial_corr(3,jbin)=tmp_radius
            end if
         end do

         do ibin=1,nrbin
            write(ofileno,'(f18.8,3x,3f18.8,2x,2f18.8)') radial_r(ibin),radial_corr(:,ibin), &
               norm2(radial_corr(:,ibin)),sum(radial_corr(:,ibin))
         end do
         close(ofileno)

         deallocate(radial_r,radial_weight,radial_corr)

         ! Deallocate arrays
         i_all=-product(shape(cc%corr_sr))*kind(cc%corr_sr)
         deallocate(cc%corr_sr,stat=i_stat)
         call memocc(i_stat,i_all,'cc%corr_sr','calc_sr')

         i_all=-product(shape(cc%cr_hist))*kind(cc%cr_hist)
         deallocate(cc%cr_hist,stat=i_stat)
         call memocc(i_stat,i_all,'cc%cr_hist','calc_sr')
      end if
      return

   end subroutine calc_sr



   !---------------------------------------------------------------------------------
   ! SUBROUTINE: calc_srt
   !> @brief Perform direct real-space correlation in real space and time
   !---------------------------------------------------------------------------------
   subroutine calc_srt(Natom, Mensemble, cc, coord, simid, emomM, cr_flag)
      !
      implicit none
      !
      integer, intent(in) :: Natom !< Number of atoms in system
      integer, intent(in) :: Mensemble !< Number of ensembles
      type(corr_t) :: cc !< Correlation struct
      real(dblprec), dimension(3,Natom), intent(in) :: coord !< Coordinates of atoms
      character(len=8), intent(in) :: simid !< Name of simulation
      real(dblprec), dimension(3,Natom,Mensemble), intent(in) :: emomM  !< Current magnetic moment vector
      integer, intent(inout) :: cr_flag  !< Allocate or deallocate (1/-1)
      !
      integer :: iatom,r,l,i_stat,i_all, jatom
      character(len=30) :: filn
      real(dblprec), dimension(3,Natom) :: connected
      real(dblprec) :: nainv
      real(dblprec) :: r_max

      if(cr_flag==0) then
         ! First call, allocate and clear arrays

         ! Start by making look-up tables for correlation measurements

         r_max = 3.0_dblprec

!        hit = 0 

         do iatom=1,Natom
!           dist_arr=0.0_dblprec
            do jatom=1,Natom
!              dist_arr(jatom) = norm2(coord(:,iatom) - coord(:,jatom))
            end do
         end do

         allocate(cc%corr_srt(3,Natom),stat=i_stat)
         call memocc(i_stat,product(shape(cc%corr_sr))*kind(cc%corr_sr),'corr_sr','calc_sr')
         cc%corr_sr=0.0_dblprec
         cr_flag=1
         cc%sc_samp_done_sr=0
      end if

      nainv=1.0_dblprec/Natom

      if (cr_flag==1) then
         ! Calculate s(k) for the current iteration and add to average of G(k)

         if (cc%do_connected=='Y') then
            !$omp parallel do default(shared) private(iatom,l) schedule(static)
            do l=1,Mensemble
               do iatom=1,Natom
                  connected(1,iatom)=connected(1,iatom)+emomM(1,iatom,l)
                  connected(2,iatom)=connected(2,iatom)+emomM(2,iatom,l)
                  connected(3,iatom)=connected(3,iatom)+emomM(3,iatom,l)
               enddo
            enddo
            !$omp end parallel do
         else
            connected(:,:)=0.0_dblprec
         endif

         !$omp parallel do default(shared) private(r,iatom,l) schedule(static)
         do l=1,Mensemble
            do iatom=1,Natom
               do r=1,Natom
                  cc%corr_sr(1,iatom)= &
                     cc%corr_sr(1,iatom)+emomM(1,iatom,l)*emomM(1,r,l)*nainv-connected(1,iatom)*connected(1,r)/Mensemble
                  cc%corr_sr(2,iatom)= &
                     cc%corr_sr(2,iatom)+emomM(2,iatom,l)*emomM(2,r,l)*nainv-connected(2,iatom)*connected(2,r)/Mensemble
                  cc%corr_sr(3,iatom)= &
                     cc%corr_sr(3,iatom)+emomM(3,iatom,l)*emomM(3,r,l)*nainv-connected(3,iatom)*connected(3,r)/Mensemble
               end do
            enddo
         end do
         !$omp end parallel do

         cc%sc_samp_done_sr=cc%sc_samp_done_sr+1
      end if

      if (cr_flag==2) then
         ! Finish sampling and write S(q)
         cc%corr_sr=cc%corr_sr/(cc%sc_samp_done_sr*Mensemble)

         ! Write G(r)
         write (filn,'(''dir_sr.'',a,''.out'')') trim(simid)
         open(ofileno,file=filn,status='replace')
         do r=1,Natom
            write(ofileno,'(i10,3f10.4,5f18.8)') r,(coord(l,r),l=1,3),(((cc%corr_sr(l,r))),l=1,3),&
               sqrt(cc%corr_sr(1,r)**2+cc%corr_sr(2,r)**2+cc%corr_sr(3,r)**2),cc%corr_sr(1,r)+cc%corr_sr(2,r)+cc%corr_sr(3,r)
         end do
         close(ofileno)

         ! Write G(|r|)
         write (filn,'(''dir_sra.'',a,''.out'')') trim(simid)
         open(ofileno,file=filn,status='replace')
         do r=1,Natom
            write(ofileno,'(7f18.8)') sqrt((coord(1,r)-coord(1,1))**2+(coord(2,r)-coord(2,1))**2+(coord(3,r)-coord(3,1))**2),&
               (((cc%corr_sr(l,r))),l=1,3),&
               sqrt(cc%corr_sr(1,r)**2+cc%corr_sr(2,r)**2+cc%corr_sr(3,r)**2),cc%corr_sr(1,r)+cc%corr_sr(2,r)+cc%corr_sr(3,r)
         end do
         close(ofileno)

         ! Deallocate arrays
         i_all=-product(shape(cc%corr_sr))*kind(cc%corr_sr)
         deallocate(cc%corr_sr,stat=i_stat)
         call memocc(i_stat,i_all,'cc%corr_sr','calc_sr')
      end if
      return

   end subroutine calc_srt


end module Correlation_core
