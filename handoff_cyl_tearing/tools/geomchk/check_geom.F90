! Debug check of the quadratic cylindrical mapping (volume, int r^2 dV, wall radius)
PROGRAM check_geom
USE oft_base
USE oft_mesh_type, ONLY: cell_is_curved
USE oft_tet_quadrature, ONLY: oft_quad_type
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
IMPLICIT NONE
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_quad_type) :: quad
INTEGER(i4) :: i,m,ncurved,j,k,kk,nstruct,jmax
INTEGER(i4), PARAMETER :: cnr(3,8) = RESHAPE((/0,0,0, 1,0,0, 1,1,0, 0,1,0, 0,0,1, 1,0,1, 1,1,1, 0,1,1/),(/3,8/))
REAL(r8) :: jmin,jratio,jmn,jmx,f(4),vr(3,8),w,q(3),qc(3),perr,perr_rel,rc
REAL(r8) :: v,gop(3,4),gops(3,3),pt(3),vol,r2int,rr,werr,area,L,pi_l
CALL oft_init
CALL multigrid_construct(mg_mesh)
L = 2.d0*pi*5.d0/9.d0
!---Volume and int r^2 dV
CALL mg_mesh%mesh%quad_rule(8,quad)
vol=0.d0; r2int=0.d0; ncurved=0
DO i=1,mg_mesh%mesh%nc
  IF(cell_is_curved(mg_mesh%mesh,i))ncurved=ncurved+1
  DO m=1,quad%np
    CALL mg_mesh%mesh%jacobian(i,quad%pts(:,m),gop,v)
    pt = mg_mesh%mesh%log2phys(i,quad%pts(:,m))
    vol = vol + v*quad%wts(m)
    r2int = r2int + SUM(pt(1:2)**2)*v*quad%wts(m)
  END DO
END DO
CALL quad%delete
!---Wall: area and max deviation of |r| from 1
CALL mg_mesh%smesh%quad_rule(8,quad)
area=0.d0; werr=0.d0
DO i=1,mg_mesh%smesh%nc
  DO m=1,quad%np
    CALL mg_mesh%smesh%jacobian(i,quad%pts(:,m),gops,v)
    pt = mg_mesh%smesh%log2phys(i,quad%pts(:,m))
    area = area + v*quad%wts(m)
    werr = MAX(werr,ABS(SQRT(SUM(pt(1:2)**2))-1.d0))
  END DO
END DO
CALL quad%delete
!---Interior check: compare mapping with exact polar map (trilinear in r,theta,z) on ring cells
perr=0.d0; perr_rel=0.d0; nstruct=0; jmax=0
DO i=1,mg_mesh%mesh%nc
  DO j=1,8
    pt=mg_mesh%mesh%r(:,mg_mesh%mesh%lc(j,i))
    vr(1,j)=SQRT(SUM(pt(1:2)**2)); vr(2,j)=ATAN2(pt(2),pt(1)); vr(3,j)=pt(3)
  END DO
  IF(MINVAL(vr(1,:))<0.0799d0)CYCLE
  nstruct=nstruct+1
  DO j=2,8
    IF(vr(2,j)-vr(2,1)>pi)vr(2,j)=vr(2,j)-2.d0*pi
    IF(vr(2,j)-vr(2,1)<-pi)vr(2,j)=vr(2,j)+2.d0*pi
  END DO
  DO j=0,4; DO k=0,4; DO kk=0,4
    f=0.d0; f(1:3)=(/j,k,kk/)/4.d0
    pt=mg_mesh%mesh%log2phys(i,f)
    q=0.d0
    DO m=1,8
      w=PRODUCT(cnr(:,m)*f(1:3)+(1-cnr(:,m))*(1.d0-f(1:3)))
      q=q+w*vr(:,m)
    END DO
    qc=(/q(1)*COS(q(2)),q(1)*SIN(q(2)),q(3)/)
    IF(SQRT(SUM((pt-qc)**2))>perr)THEN
      perr=SQRT(SUM((pt-qc)**2)); rc=q(1)
    END IF
    perr_rel=MAX(perr_rel,SQRT(SUM((pt-qc)**2))/(MAXVAL(vr(1,:))-MINVAL(vr(1,:))))
  END DO; END DO; END DO
END DO
WRITE(*,'(A,I6,A,ES10.2,A,F6.3,A,ES10.2)')'Ring cells = ',nstruct,', max |x - x_polar| = ',perr,' (at r=',rc,'), max err/dr_cell = ',perr_rel
!---Full-cell Jacobian check (all cells, 6^3 logical points including the faces)
jmin=1.d99; jratio=0.d0
DO i=1,mg_mesh%mesh%nc
  jmn=1.d99; jmx=-1.d99
  DO j=0,5; DO k=0,5; DO kk=0,5
    f=0.d0; f(1:3)=(/j,k,kk/)/5.d0
    CALL mg_mesh%mesh%jacobian(i,f,gop,v)
    jmn=MIN(jmn,v); jmx=MAX(jmx,v)
  END DO; END DO; END DO
  pt=0.d0
  DO j=1,8
    pt(1)=pt(1)+SQRT(SUM(mg_mesh%mesh%r(1:2,mg_mesh%mesh%lc(j,i))**2))/8.d0
  END DO
  IF(jmn/ABS(jmx)<jmin)THEN
    jmin=jmn/ABS(jmx); rc=pt(1)
  END IF
  jratio=MAX(jratio,jmx/jmn)
END DO
WRITE(*,'(A,ES10.2,A,F6.3,A,ES10.2)')'min detJ/max detJ (per cell) = ',jmin,' (cell r=',rc,'), max detJ ratio = ',jratio
pi_l = pi*L
OPEN(NEWUNIT=m,FILE='ho_pts.dat',FORM='UNFORMATTED',ACCESS='STREAM')
WRITE(m)mg_mesh%mesh%r,mg_mesh%mesh%ho_info%r
CLOSE(m)
WRITE(*,'(A,I2,A,I6,A,I6)')'grid order = ',mg_mesh%mesh%order,', curved cells = ',ncurved,' of ',mg_mesh%mesh%nc
WRITE(*,'(A,ES14.6,A,ES10.2)')'Volume      = ',vol,'  rel err = ',vol/pi_l-1.d0
WRITE(*,'(A,ES14.6,A,ES10.2)')'int r^2 dV  = ',r2int,'  rel err = ',r2int/(pi_l/2.d0)-1.d0
WRITE(*,'(A,ES14.6,A,ES10.2)')'Wall area   = ',area,'  rel err = ',area/(2.d0*pi_l)-1.d0
WRITE(*,'(A,ES10.2)')'max ||r|-1| on wall quad pts = ',werr
CALL oft_finalize
END PROGRAM check_geom
