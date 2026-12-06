program test_skyrmion_unit_vectors
   use Parameters, only : dblprec
   use Constants, only : pi
   use Topology, only : pontryagin_no, proj_pontryagin_no
   implicit none

   integer, parameter :: natom=1, nensemble=1, ntype=1
   real(dblprec), parameter :: tolerance=1.0d-14
   real(dblprec) :: emom(3,natom,nensemble), emomM(3,natom,nensemble)
   real(dblprec) :: grad(3,3,natom,nensemble), proj_grad(3,3,natom,nensemble,ntype)
   real(dblprec) :: q_unit, q_projected, q_scaled, q_proj(ntype)
   integer :: atype(natom)

   emom(:,1,1)=(/1.0_dblprec,0.0_dblprec,0.0_dblprec/)
   emomM(:,1,1)=3.0_dblprec*emom(:,1,1)
   grad=0.0_dblprec
   grad(2,1,1,1)=1.0_dblprec
   grad(3,2,1,1)=1.0_dblprec
   proj_grad=0.0_dblprec
   proj_grad(2,1,1,1,1)=1.0_dblprec
   proj_grad(3,2,1,1,1)=1.0_dblprec
   atype=1

   q_unit=pontryagin_no(natom,nensemble,emom,grad)
   q_scaled=pontryagin_no(natom,nensemble,emomM,3.0_dblprec*grad)
   q_proj=proj_pontryagin_no(ntype,natom,nensemble,atype,emom,proj_grad)
   q_projected=q_proj(1)

   if (abs(q_unit-1.0_dblprec/pi)>tolerance) error stop 'unit-vector skyrmion integrand mismatch'
   if (abs(q_projected-q_unit)>tolerance) error stop 'projected unit-vector skyrmion mismatch'
   if (abs(q_scaled-27.0_dblprec*q_unit)>tolerance) error stop 'scaled-vector control mismatch'
   write(*,'(a,3(1x,es12.4))') 'SKYRMION-UNIT passed; unit/projected/scaled:',q_unit,q_projected,q_scaled
end program test_skyrmion_unit_vectors
