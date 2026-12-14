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

   public :: powder_enabled, powder_write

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
   !> @param[in] ma,mb  Fourier amplitudes, shape (3,nq*nser,nw). S^ab = ma^a conjg(mb^b),
   !>                   summed over the nser series (ensembles) of each q
   !> @param[in] norm   Normalization factor; S is divided by norm
   !> @param[in] nw_out Number of frequencies to write (1 for static data)
   !> @param[in] w_arr  Frequencies (rad/s); absent for static data
   !> @param[in] nser   Number of independent series per q (default 1)
   !> @details With sc_qhalf, a listed q also stands for -q. Since
   !> m(-q,w)=conjg(m(q,-w)), Re S(-q,w) = Re S(q,-w), and -w is stored at the
   !> aliased index nw+2-j of the uniform frequency mesh.
   !---------------------------------------------------------------------------------
   subroutine powder_write(cc, ma, mb, norm, nw_out, filn, w_arr, nser)
      use Constants, only : hbar_mev
      implicit none
      type(corr_t), intent(in) :: cc
      complex(dblprec), dimension(:,:,:), intent(in) :: ma
      complex(dblprec), dimension(:,:,:), intent(in) :: mb
      real(dblprec), intent(in) :: norm
      integer, intent(in) :: nw_out
      character(len=*), intent(in) :: filn
      real(dblprec), dimension(:), intent(in), optional :: w_arr
      integer, intent(in), optional :: nser

      integer :: iq, iw, ia, ib, ibin, nbin, i_stat, i_all, nwo, ns, nwt, iwneg, l, iqs
      integer, dimension(:), allocatable :: qbin, bincount
      real(dblprec), dimension(:,:,:), allocatable :: sbin
      real(dblprec), dimension(3) :: qhat
      real(dblprec), dimension(3,3) :: polfac
      real(dblprec) :: dqbin, qabs, qn, invnorm, dww
      real(dblprec), dimension(5) :: sterm
      logical :: mirror

      ns = 1
      if (present(nser)) ns = nser
      if (size(ma,2)/=nq*ns .or. size(mb,2)/=nq*ns) then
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

      ! Bin width
      if (cc%sc_powder_dq>0.0_dblprec) then
         dqbin = cc%sc_powder_dq
      else if (q_dq_auto>0.0_dblprec) then
         dqbin = q_dq_auto
      else
         dqbin = 0.02_dblprec
      end if

      ! Assign q-vectors to bins centred at ibin*dq, ibin=0,1,... so that q=0
      ! (Bragg/uniform mode) occupies its own bin.
      allocate(qbin(nq),stat=i_stat)
      call memocc(i_stat,product(shape(qbin))*kind(qbin),'qbin','powder_write')
      nbin = 0
      do iq=1,nq
         qabs = q_scale*norm2(q(:,iq))
         qbin(iq) = nint(qabs/dqbin)
         nbin = max(nbin,qbin(iq))
      end do

      allocate(bincount(0:nbin),stat=i_stat)
      call memocc(i_stat,product(shape(bincount))*kind(bincount),'bincount','powder_write')
      allocate(sbin(5,0:nbin,nwo),stat=i_stat)
      call memocc(i_stat,product(shape(sbin))*kind(sbin),'sbin','powder_write')
      bincount = 0
      sbin = 0.0_dblprec
      invnorm = 1.0_dblprec/norm

      do iq=1,nq
         bincount(qbin(iq)) = bincount(qbin(iq)) + qpm_mult(iq)
      end do

      !$omp parallel do default(shared) private(iw,iwneg,iq,iqs,l,ia,ib,qn,qhat,polfac,sterm,ibin) schedule(static)
      do iw=1,nwo
         iwneg = 1
         if (iw>1) iwneg = nwt+2-iw
         do iq=1,nq
            ibin = qbin(iq)
            qn = norm2(q(:,iq))
            ! Polarization factor (delta_ab - qhat_a qhat_b), orientational average at q=0
            if (qn>1.0e-10_dblprec) then
               qhat = q(:,iq)/qn
               do ib=1,3
                  do ia=1,3
                     polfac(ia,ib) = -qhat(ia)*qhat(ib)
                  end do
                  polfac(ib,ib) = polfac(ib,ib) + 1.0_dblprec
               end do
            else
               polfac = 0.0_dblprec
               do ia=1,3
                  polfac(ia,ia) = 2.0_dblprec/3.0_dblprec
               end do
            end if
            do l=1,ns
               iqs = iq+nq*(l-1)
               sterm = qterm(iqs,iw,polfac)
               ! Static -q, or dynamic -q at the mirrored frequency
               if (qpm_mult(iq)==2) then
                  if (present(w_arr)) then
                     sterm = sterm + qterm(iqs,iwneg,polfac)
                  else
                     sterm = 2.0_dblprec*sterm
                  end if
               end if
               sbin(:,ibin,iw) = sbin(:,ibin,iw) + sterm*invnorm/ns
            end do
         end do
      end do
      !$omp end parallel do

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

      i_all=-product(shape(sbin))*kind(sbin)
      deallocate(sbin,stat=i_stat)
      call memocc(i_stat,i_all,'sbin','powder_write')
      i_all=-product(shape(bincount))*kind(bincount)
      deallocate(bincount,stat=i_stat)
      call memocc(i_stat,i_all,'bincount','powder_write')
      i_all=-product(shape(qbin))*kind(qbin)
      deallocate(qbin,stat=i_stat)
      call memocc(i_stat,i_all,'qbin','powder_write')

      10010 format (f12.6,2x,f12.6,2x,i7,2x,5es16.8)
      10011 format (f12.6,2x,i7,2x,5es16.8)

   contains

      !> S_xx, S_yy, S_zz, Tr(S), S_perp of series iqs at frequency index jw
      function qterm(iqs,jw,pf) result(st)
         integer, intent(in) :: iqs, jw
         real(dblprec), dimension(3,3), intent(in) :: pf
         real(dblprec), dimension(5) :: st
         integer :: a, b
         real(dblprec) :: sab
         st = 0.0_dblprec
         do b=1,3
            do a=1,3
               sab = real(ma(a,iqs,jw)*conjg(mb(b,iqs,jw)),dblprec)
               st(5) = st(5) + pf(a,b)*sab
               if (a==b) st(a) = sab
            end do
         end do
         st(4) = sum(st(1:3))
      end function qterm

   end subroutine powder_write

end module Correlation_powder
