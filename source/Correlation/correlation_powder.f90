!------------------------------------------------------------------------------------
!> @brief Powder (|Q|-shell) averaging of the static and dynamic structure factors
!> @details
!> The per-q structure factor is first formed for every individual q-vector,
!> \f$ S^{\alpha\beta}(\mathbf{q},\omega) \propto m^\alpha(\mathbf{q},\omega)\,
!> \overline{m^\beta(\mathbf{q},\omega)} \f$, and only then averaged over all
!> q-vectors that fall in the same |Q| shell. Averaging amplitudes before
!> squaring would let different q-vectors interfere and is therefore avoided:
!> a powder average is an incoherent average of intensities.
!>
!> For every (|Q|-bin, omega) the following shell averages are written:
!>  - the diagonal components S_xx, S_yy, S_zz and their trace,
!>  - the neutron (unpolarized) intensity
!>    \f$ S_\perp = \sum_{\alpha\beta}(\delta_{\alpha\beta}-\hat{q}_\alpha\hat{q}_\beta)
!>    \mathrm{Re}\,S^{\alpha\beta}(\mathbf{q},\omega) \f$,
!>    where the full tensor (including off-diagonal terms) is used and the
!>    projection is applied per q before binning. At q=0, where the direction is
!>    undefined, the orientational average (2/3) Tr S is used.
!>
!> For sublattice-projected correlations (i,j) the real part of
!> \f$ m_i^\alpha \overline{m_j^\beta} \f$ is binned, so that the sum over all
!> (i,j) pairs reproduces the total powder S(|Q|,omega).
!>
!> No magnetic form factor, Debye-Waller factor, k_f/k_i factor, detailed
!> balance or instrumental resolution is applied; these belong to the
!> comparison with a particular experiment.
!> @author Anders Bergman
!------------------------------------------------------------------------------------
module Correlation_powder
   use Parameters
   use Profiling
   use Correlation_type
   use Qvectors
   use Omegas
   !
   implicit none

   private

   public :: powder_enabled, powder_write, powder_write_tensor

contains

   !---------------------------------------------------------------------------------
   !> @brief True if powder output is requested for this correlation
   !---------------------------------------------------------------------------------
   logical function powder_enabled(cc)
      implicit none
      type(corr_t), intent(in) :: cc
      powder_enabled = (cc%sc_powder=='Y' .or. cc%sc_powder=='O')
   end function powder_enabled

   !---------------------------------------------------------------------------------
   !> @brief Bin the per-q structure factor in |Q| shells and write it to file
   !> @param[in] ma,mb  Fourier amplitudes, shape (3*nser,nq,nw); series (ensemble) l
   !>                   occupies components 3(l-1)+1:3l. S^ab = <ma^a conjg(mb^b)>,
   !>                   averaged over the series
   !> @param[in] norm   Normalization factor; S is divided by norm
   !> @param[in] nw_out Number of frequencies to write (1 for static data)
   !> @param[in] w_arr  Frequencies (rad/s); absent for static data
   !> @param[in] nser   Number of series per q (default 1)
   !> @details With sc_qhalf, a listed q also stands for -q. Since
   !> m(-q,w)=conjg(m(q,-w)), Re S(-q,w) = Re S(q,-w), and -w is stored at the
   !> aliased index nw+2-j of the uniform frequency mesh.
   !---------------------------------------------------------------------------------
   subroutine powder_write(cc, ma, mb, norm, nw_out, filn, w_arr, nser)
      implicit none
      type(corr_t), intent(in) :: cc
      complex(dblprec), dimension(:,:,:), intent(in) :: ma
      complex(dblprec), dimension(:,:,:), intent(in) :: mb
      real(dblprec), intent(in) :: norm
      integer, intent(in) :: nw_out
      character(len=*), intent(in) :: filn
      real(dblprec), dimension(:), intent(in), optional :: w_arr
      integer, intent(in), optional :: nser

      integer :: iq, iw, ibin, nbin, i_stat, i_all, nwo, ns, nwt, iwneg, l
      integer, dimension(:), allocatable :: qbin, bincount
      real(dblprec), dimension(:,:,:), allocatable :: sbin
      real(dblprec), dimension(3,3) :: pf
      real(dblprec), dimension(5) :: sterm
      real(dblprec) :: dqbin, dww, invnorm
      logical :: mirror

      invnorm = 1.0_dblprec/norm
      ns = 1
      if (present(nser)) ns = nser
      if (size(ma,1)/=3*ns .or. size(mb,1)/=3*ns .or. size(ma,2)/=nq .or. size(mb,2)/=nq) then
         write(*,'(1x,a)') 'WARNING: powder_write: amplitude array does not match the q-mesh, skipping '//trim(filn)
         return
      end if
      nwt = size(ma,3)
      nwo = max(1,min(nw_out,nwt))

      ! -q contributions (sc_qhalf) come from the negative frequencies of q
      mirror = .false.
      if (allocated(q_mult)) mirror = any(q_mult>1)
      if (mirror .and. present(w_arr) .and. nwt>1) then
         dww = w_arr(2)-w_arr(1)
         do iw=2,nwo
            if (abs(w_arr(iw)+w_arr(nwt+2-iw)-nwt*dww) > 1.0e-6_dblprec*nwt*dww) then
               write(*,'(1x,a)') 'ERROR: sc_qhalf requires a uniform frequency mesh (constant time step).'
               stop
            end if
         end do
      end if

      call powder_bins(cc, qbin, bincount, nbin, dqbin)
      allocate(sbin(5,0:nbin,nwo),stat=i_stat)
      call memocc(i_stat,product(shape(sbin))*kind(sbin),'sbin','powder_write')
      sbin = 0.0_dblprec

      !$omp parallel do default(shared) private(iw,iwneg,iq,l,pf,sterm,ibin) schedule(static)
      do iw=1,nwo
         iwneg = 1
         if (iw>1) iwneg = nwt+2-iw
         do iq=1,nq
            ibin = qbin(iq)
            pf = polarization(iq)
            do l=1,ns
               sterm = amp_terms(l,iq,iw,pf)
               ! Static -q, or dynamic -q at the mirrored frequency
               if (qpm_mult(iq)==2) then
                  if (present(w_arr)) then
                     sterm = sterm + amp_terms(l,iq,iwneg,pf)
                  else
                     sterm = 2.0_dblprec*sterm
                  end if
               end if
               sbin(:,ibin,iw) = sbin(:,ibin,iw) + sterm*invnorm/ns
            end do
         end do
      end do
      !$omp end parallel do

      call powder_output(filn, dqbin, nbin, bincount, sbin, mirror, w_arr)

      i_all=-product(shape(sbin))*kind(sbin)
      deallocate(sbin,stat=i_stat)
      call memocc(i_stat,i_all,'sbin','powder_write')
      call powder_free(qbin, bincount)

   contains

      !> S_xx, S_yy, S_zz, Tr(S), S_perp of series l at q-point iq and frequency index jw
      function amp_terms(l,iq,jw,pf) result(st)
         integer, intent(in) :: l, iq, jw
         real(dblprec), dimension(3,3), intent(in) :: pf
         real(dblprec), dimension(5) :: st
         real(dblprec), dimension(3,3) :: sab
         integer :: a, b, o
         o = 3*(l-1)
         do b=1,3
            do a=1,3
               sab(a,b) = real(ma(o+a,iq,jw)*conjg(mb(o+b,iq,jw)),dblprec)
            end do
         end do
         st = tensor_terms(sab,pf)
      end function amp_terms

   end subroutine powder_write

   !---------------------------------------------------------------------------------
   !> @brief Bin a static per-q tensor Re S^ab(q) (3,3,nq) in |Q| shells and write it
   !---------------------------------------------------------------------------------
   subroutine powder_write_tensor(cc, st, norm, filn)
      implicit none
      type(corr_t), intent(in) :: cc
      real(dblprec), dimension(3,3,nq), intent(in) :: st
      real(dblprec), intent(in) :: norm
      character(len=*), intent(in) :: filn

      integer :: iq, nbin, i_stat, i_all
      integer, dimension(:), allocatable :: qbin, bincount
      real(dblprec), dimension(:,:,:), allocatable :: sbin
      real(dblprec) :: dqbin
      logical :: mirror

      mirror = .false.
      if (allocated(q_mult)) mirror = any(q_mult>1)
      call powder_bins(cc, qbin, bincount, nbin, dqbin)
      allocate(sbin(5,0:nbin,1),stat=i_stat)
      call memocc(i_stat,product(shape(sbin))*kind(sbin),'sbin','powder_write_tensor')
      sbin = 0.0_dblprec
      ! Re S(-q) = Re S(q) for the static tensor, so -q only adds weight
      do iq=1,nq
         sbin(:,qbin(iq),1) = sbin(:,qbin(iq),1) + qpm_mult(iq)*tensor_terms(st(:,:,iq),polarization(iq))/norm
      end do

      call powder_output(filn, dqbin, nbin, bincount, sbin, mirror)

      i_all=-product(shape(sbin))*kind(sbin)
      deallocate(sbin,stat=i_stat)
      call memocc(i_stat,i_all,'sbin','powder_write_tensor')
      call powder_free(qbin, bincount)
   end subroutine powder_write_tensor

   !---------------------------------------------------------------------------------
   !> @brief |Q| bin of every q-point (bins centred at ibin*dq, ibin=0,1,...; q=0 has
   !> its own bin) and the number of q-vectors per bin, counting +-q pairs twice
   !---------------------------------------------------------------------------------
   subroutine powder_bins(cc, qbin, bincount, nbin, dqbin)
      implicit none
      type(corr_t), intent(in) :: cc
      integer, dimension(:), allocatable, intent(out) :: qbin, bincount
      integer, intent(out) :: nbin
      real(dblprec), intent(out) :: dqbin
      integer :: iq, i_stat

      if (cc%sc_powder_dq>0.0_dblprec) then
         dqbin = cc%sc_powder_dq
      else if (q_dq_auto>0.0_dblprec) then
         dqbin = q_dq_auto
      else
         dqbin = 0.02_dblprec
      end if
      allocate(qbin(nq),stat=i_stat)
      call memocc(i_stat,product(shape(qbin))*kind(qbin),'qbin','powder_bins')
      do iq=1,nq
         qbin(iq) = nint(q_scale*norm2(q(:,iq))/dqbin)
      end do
      nbin = maxval(qbin)
      allocate(bincount(0:nbin),stat=i_stat)
      call memocc(i_stat,product(shape(bincount))*kind(bincount),'bincount','powder_bins')
      bincount = 0
      do iq=1,nq
         bincount(qbin(iq)) = bincount(qbin(iq)) + qpm_mult(iq)
      end do
   end subroutine powder_bins

   subroutine powder_free(qbin, bincount)
      implicit none
      integer, dimension(:), allocatable, intent(inout) :: qbin, bincount
      integer :: i_stat, i_all
      i_all=-product(shape(bincount))*kind(bincount)
      deallocate(bincount,stat=i_stat)
      call memocc(i_stat,i_all,'bincount','powder_free')
      i_all=-product(shape(qbin))*kind(qbin)
      deallocate(qbin,stat=i_stat)
      call memocc(i_stat,i_all,'qbin','powder_free')
   end subroutine powder_free

   !---------------------------------------------------------------------------------
   !> @brief Polarization factor (delta_ab - qhat_a qhat_b); orientational average
   !> (2/3) delta_ab at q=0
   !---------------------------------------------------------------------------------
   function polarization(iq) result(pf)
      implicit none
      integer, intent(in) :: iq
      real(dblprec), dimension(3,3) :: pf
      real(dblprec), dimension(3) :: qhat
      real(dblprec) :: qn
      integer :: a, b
      qn = norm2(q(:,iq))
      if (qn>1.0e-10_dblprec) then
         qhat = q(:,iq)/qn
         do b=1,3
            do a=1,3
               pf(a,b) = -qhat(a)*qhat(b)
            end do
            pf(b,b) = pf(b,b) + 1.0_dblprec
         end do
      else
         pf = 0.0_dblprec
         do a=1,3
            pf(a,a) = 2.0_dblprec/3.0_dblprec
         end do
      end if
   end function polarization

   !> S_xx, S_yy, S_zz, Tr(S) and S_perp = sum_ab pf_ab S_ab of a real tensor S_ab
   pure function tensor_terms(sab, pf) result(st)
      implicit none
      real(dblprec), dimension(3,3), intent(in) :: sab, pf
      real(dblprec), dimension(5) :: st
      st(1) = sab(1,1)
      st(2) = sab(2,2)
      st(3) = sab(3,3)
      st(4) = sab(1,1)+sab(2,2)+sab(3,3)
      st(5) = sum(pf*sab)
   end function tensor_terms

   !---------------------------------------------------------------------------------
   !> @brief Write the bin averages sbin(:,ibin,iw)/bincount(ibin)
   !---------------------------------------------------------------------------------
   subroutine powder_output(filn, dqbin, nbin, bincount, sbin, mirror, w_arr)
      use Constants, only : hbar_mev
      implicit none
      character(len=*), intent(in) :: filn
      real(dblprec), intent(in) :: dqbin
      integer, intent(in) :: nbin
      integer, dimension(0:nbin), intent(in) :: bincount
      real(dblprec), dimension(:,0:,:), intent(in) :: sbin
      logical, intent(in) :: mirror
      real(dblprec), dimension(:), intent(in), optional :: w_arr
      integer :: ibin, iw, nwo

      nwo = size(sbin,3)
      open(ofileno, file=filn, status='replace')
      write(ofileno,'(a,a,a,es14.6,a,i0)') '# Powder (|Q|-shell) average. |Q| unit: ',trim(q_unit_label), &
         '  bin width: ',dqbin,'  nq: ',sum(bincount)
      if (mirror) write(ofileno,'(a)') '# q-mesh halved (+-q): -q taken from the mirrored frequency of q'
      if (present(w_arr)) then
         write(ofileno,'(a)') '#      |Q|          E(meV)     n_q           S_xx            S_yy            S_zz'// &
            '           Tr(S)          S_perp'
      else
         write(ofileno,'(a)') '#      |Q|     n_q           S_xx            S_yy            S_zz           Tr(S)'// &
            '          S_perp'
      end if
      do ibin=0,nbin
         if (bincount(ibin)==0) cycle
         if (present(w_arr)) then
            do iw=1,nwo
               write(ofileno,10010) ibin*dqbin, hbar_mev*w_arr(iw), bincount(ibin), &
                  sbin(:,ibin,iw)/bincount(ibin)
            end do
            ! Blank line between |Q| blocks for gnuplot pm3d/splot
            if (nwo>1) write(ofileno,*)
         else
            write(ofileno,10011) ibin*dqbin, bincount(ibin), sbin(:,ibin,1)/bincount(ibin)
         end if
      end do
      close(ofileno)

      10010 format (f12.6,2x,f12.6,2x,i7,2x,5es16.8)
      10011 format (f12.6,2x,i7,2x,5es16.8)
   end subroutine powder_output

end module Correlation_powder
