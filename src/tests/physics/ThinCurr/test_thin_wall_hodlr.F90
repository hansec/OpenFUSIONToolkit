!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_thin_wall_hodlr.F90
!
!> Regression test for products with HODLR inductance matrices and their block-Jacobi preconditioners on the GPU
!!
!! Uses a synthetic matrix with leaf blocks of very different sizes, off-diagonal blocks of low to full rank and
!! uncompressed ones, holes and V-coils, with or without a junction map. Preconditioners are applied directly
!! to random vectors, as errors in them only change the number of iterations of a solver. Results on the GPU are
!! compared to the CPU code, and the number of failed and of all checks is written for test_ThinCurr_gpu.py.
!!
!! @date December 2026
!! @ingroup testing
!------------------------------------------------------------------------------
PROGRAM test_thin_wall_hodlr
USE oft_base
USE oft_device, ONLY: oft_dev_stats, oft_dev_get
USE oft_la_base, ONLY: oft_vector, oft_cvector, oft_matrix
USE oft_native_la, ONLY: oft_native_vector, oft_native_matrix
USE oft_deriv_matrices, ONLY: oft_sum_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver
USE oft_trimesh_type, ONLY: oft_trimesh
USE thin_wall, ONLY: tw_type, tw_junctions, tw_nelems_exp
USE thin_wall_hodlr_dev, ONLY: tw_block_prod, tw_block_vals, tw_dev_vec
USE thin_wall_hodlr, ONLY: oft_tw_hodlr_op, oft_tw_hodlr_rbjpre, oft_tw_hodlr_bjpre, tw_hodlr_Lapply_multi
USE thin_wall_solvers, ONLY: frequency_response
IMPLICIT NONE
INTEGER(i4), PARAMETER :: nleaf = 5 ! Leaf blocks
INTEGER(i4), PARAMETER :: leaf_size(nleaf) = [150,64,65,1,130] ! Around multiples of the width of a tile (64)
INTEGER(i4), PARAMETER :: ranks(10) = [1,10,64,1,0,70,3,1,0,1] ! Rank of each off-diagonal block (0: not compressed)
INTEGER(i4), PARAMETER :: nholes = 2, nvcoils = 1, nvec = 11
INTEGER(i4) :: nfail = 0, ncheck = 0
INTEGER(i4) :: ierr,io_unit
INTEGER(i8) :: nbytes_start
TYPE(tw_type), TARGET :: tw
TYPE(oft_tw_hodlr_op), TARGET :: op
LOGICAL :: junction = .FALSE.
NAMELIST/test_hodlr_options/junction
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_hodlr_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "test_hodlr_options"','test_thin_wall_hodlr',__FILE__)
IF(.NOT.oft_env%use_gpu)CALL oft_abort('Test requires "use_gpu"','test_thin_wall_hodlr',__FILE__)
CALL build_model
nbytes_start=oft_dev_stats%bytes_alloc
CALL test_matrix_on_cpu
CALL test_products
CALL test_real_pre
CALL test_complex_pre
CALL test_long_sums
CALL test_products ! Blocks are still the same
CALL check_true(oft_dev_stats%bytes_alloc>nbytes_start,'matrix uses GPU memory')
CALL op%delete()
CALL check_true(oft_dev_stats%bytes_alloc==nbytes_start,'matrix frees GPU memory')
OPEN(NEWUNIT=io_unit,FILE='thin_wall_hodlr.results')
WRITE(io_unit,'(2I8)')nfail,ncheck
CLOSE(io_unit)
CALL oft_finalize
CONTAINS
! Compare a result to its reference
SUBROUTINE check(val,ref,tol,msg)
COMPLEX(c8), INTENT(in) :: val(:),ref(:)
REAL(r8), INTENT(in) :: tol
CHARACTER(LEN=*), INTENT(in) :: msg
REAL(r8) :: err
ncheck=ncheck+1
err=SQRT(SUM(ABS(val-ref)**2)/SUM(ABS(ref)**2))
WRITE(*,'(2X,A,ES11.3)')msg,err
IF(err<=tol)RETURN ! Also fails for NaN
nfail=nfail+1
WRITE(*,'(2A)')'FAILED: ',msg
END SUBROUTINE check
! Check a condition
SUBROUTINE check_true(cond,msg)
LOGICAL, INTENT(in) :: cond
CHARACTER(LEN=*), INTENT(in) :: msg
ncheck=ncheck+1
IF(cond)RETURN
nfail=nfail+1
WRITE(*,'(2A)')'FAILED: ',msg
END SUBROUTINE check_true
! Values and storage of a matrix block
FUNCTION random_block(n,m,scale) RESULT(M_)
INTEGER(i4), INTENT(in) :: n,m
REAL(r8), INTENT(in) :: scale
REAL(r8), POINTER, CONTIGUOUS :: M_(:,:)
ALLOCATE(M_(n,m))
CALL RANDOM_NUMBER(M_)
M_=scale*(M_-0.5d0)
END FUNCTION random_block
! Set up blocks, resistance matrix, vertex positions, and junction map
SUBROUTINE build_model
INTEGER(i4) :: i,j,k,n,np,ne,nh
INTEGER(i4), ALLOCATABLE :: perm(:),leaf(:),col(:)
REAL(r8) :: tmp
REAL(r8), POINTER, CONTIGUOUS :: r(:,:)
TYPE(oft_native_matrix), POINTER :: Rmat
CALL RANDOM_SEED(SIZE=n)
CALL RANDOM_SEED(PUT=[(37*i,i=1,n)])
np=SUM(leaf_size)
nh=nholes+nvcoils
ne=np+nh
tw%np_active=np
tw%nholes=nholes
tw%n_vcoils=nvcoils
tw%nelems=ne
op%tw_obj=>tw
!---Vertices in random order
ALLOCATE(perm(np),leaf(ne),tw%lpmap_inv(np))
perm=[(i,i=1,np)]
DO i=np,2,-1
  CALL RANDOM_NUMBER(tmp)
  j=1+INT(tmp*i)
  k=perm(i)
  perm(i)=perm(j)
  perm(j)=k
END DO
tw%lpmap_inv=[(i,i=1,np)]
ALLOCATE(oft_trimesh::tw%mesh)
ALLOCATE(tw%mesh%r(3,np))
r=>random_block(3,np,1.d0)
tw%mesh%r=r
!---Leaf blocks, symmetric and diagonally dominant
op%nlevels=1
op%nblocks=nleaf
op%ndense=nleaf
op%nsparse=SIZE(ranks)
ALLOCATE(op%levels(1),op%dense_blocks(3,nleaf),op%sparse_blocks(3,op%nsparse),op%dense_mats(nleaf))
op%levels(1)%nblocks=nleaf
ALLOCATE(op%levels(1)%blocks(nleaf))
leaf=0
k=0
DO i=1,nleaf
  n=leaf_size(i)
  op%dense_blocks(:,i)=[1,i,i]
  op%levels(1)%blocks(i)%nelems=n
  ALLOCATE(op%levels(1)%blocks(i)%ielem(n))
  op%levels(1)%blocks(i)%ielem=perm(k+1:k+n)
  leaf(perm(k+1:k+n))=i
  op%dense_mats(i)%M=>random_block(n,n,1.d0)
  op%dense_mats(i)%M=op%dense_mats(i)%M+TRANSPOSE(op%dense_mats(i)%M)
  DO j=1,n
    op%dense_mats(i)%M(j,j)=REAL(n+j,r8)
  END DO
  k=k+n
END DO
!---Off-diagonal blocks, rows are elements of the second block
ALLOCATE(op%aca_U_mats(op%nsparse),op%aca_V_mats(op%nsparse),op%aca_dense(op%nsparse))
k=0
DO i=1,nleaf
  DO j=i+1,nleaf
    k=k+1
    op%sparse_blocks(:,k)=[1,i,j]
    IF(ranks(k)==0)THEN
      op%aca_dense(k)%M=>random_block(leaf_size(j),leaf_size(i),0.1d0)
    ELSE
      op%aca_U_mats(k)%M=>random_block(leaf_size(j),ranks(k),0.1d0)
      op%aca_V_mats(k)%M=>random_block(ranks(k),leaf_size(i),0.1d0)
    END IF
  END DO
END DO
!---Holes and V-coils
op%hole_Vcoil_mat%M=>random_block(ne,nh,0.1d0)
DO i=1,nh
  DO j=1,i
    op%hole_Vcoil_mat%M(np+j,i)=MERGE(20.d0,0.1d0,i==j)
    op%hole_Vcoil_mat%M(np+i,j)=op%hole_Vcoil_mat%M(np+j,i)
  END DO
END DO
!---Blocks for each thread
ALLOCATE(op%L_thread_ptr(2,oft_env%nthreads+1))
DO i=1,oft_env%nthreads+1
  op%L_thread_ptr(:,i)=1+((i-1)*[op%nsparse,op%ndense])/oft_env%nthreads
END DO
!---Resistance matrix (periodic, couples neighboring elements)
ALLOCATE(Rmat)
Rmat%nr=ne; Rmat%nrg=ne; Rmat%nc=ne; Rmat%ncg=ne
Rmat%nnz=3*ne
ALLOCATE(Rmat%kr(ne+1),Rmat%lc(3*ne),Rmat%M(3*ne))
DO i=1,ne
  Rmat%kr(i)=3*i-2
  Rmat%lc(3*i-2:3*i)=[MODULO(i-2,ne)+1,i,MODULO(i,ne)+1]
  Rmat%M(3*i-2:3*i)=[-1.d0,3.d0,-1.d0]
END DO
Rmat%kr(ne+1)=3*ne+1
tw%Rmat=>Rmat
!---Junction map: pairs of elements share an unknown (with either sign), one element depends on two unknowns, and one
!   on a hole
IF(junction)THEN
  ALLOCATE(tw%junc,col(ne))
  tw%junc%nelems_exp=ne
  tw%junc%Rmat_exp=>Rmat
  ALLOCATE(tw%junc%p_kr(ne+1),tw%junc%p_lc(ne+2),tw%junc%p_val(ne+2))
  tw%junc%p_val=1.d0
  k=0
  DO i=1,ne
    IF((i>40).AND.(i<=80))THEN
      col(i)=col(i-40)
    ELSE
      k=k+1
      col(i)=k
    END IF
  END DO
  tw%nelems=k
  k=0
  DO i=1,ne
    tw%junc%p_kr(i)=k+1
    k=k+1
    tw%junc%p_lc(k)=col(i)
    IF((i>40).AND.(i<=80).AND.(MOD(i,3)==0))tw%junc%p_val(k)=-1.d0
    IF((i==100).OR.(i==200))THEN
      k=k+1
      tw%junc%p_lc(k)=MERGE(col(150),col(np+1),i==100)
    END IF
  END DO
  tw%junc%p_kr(ne+1)=k+1
  CALL reduce_matrix(Rmat)
END IF
!---Vector
ALLOCATE(oft_native_vector::tw%Uloc)
SELECT TYPE(this=>tw%Uloc)
CLASS IS(oft_native_vector)
  this%n=tw%nelems; this%ng=tw%nelems
  this%nslice=this%n
  ALLOCATE(this%v(this%n),this%stitch_info)
  ALLOCATE(this%stitch_info%be(this%n))
  this%stitch_info%full=.TRUE.
  this%stitch_info%nbe=0
  this%stitch_info%be=.FALSE.
END SELECT
END SUBROUTINE build_model
! Set the resistance matrix of a model with junctions, P^T R P
SUBROUTINE reduce_matrix(Rmat)
TYPE(oft_native_matrix), INTENT(in) :: Rmat
INTEGER(i4) :: i,j,k,l,m,n
REAL(r8), ALLOCATABLE :: dense(:,:)
n=tw%nelems
ALLOCATE(dense(n,n))
dense=0.d0
ASSOCIATE(junc=>tw%junc)
DO i=1,Rmat%nr
  DO j=Rmat%kr(i),Rmat%kr(i+1)-1
    DO k=junc%p_kr(i),junc%p_kr(i+1)-1
      DO l=junc%p_kr(Rmat%lc(j)),junc%p_kr(Rmat%lc(j)+1)-1
        dense(junc%p_lc(k),junc%p_lc(l))=dense(junc%p_lc(k),junc%p_lc(l))+junc%p_val(k)*Rmat%M(j)*junc%p_val(l)
      END DO
    END DO
  END DO
END DO
END ASSOCIATE
ALLOCATE(tw%Rmat)
tw%Rmat%nr=n; tw%Rmat%nrg=n; tw%Rmat%nc=n; tw%Rmat%ncg=n
m=COUNT(dense/=0.d0)
tw%Rmat%nnz=m
ALLOCATE(tw%Rmat%kr(n+1),tw%Rmat%lc(m),tw%Rmat%M(m))
m=0
DO i=1,n
  tw%Rmat%kr(i)=m+1
  DO j=1,n
    IF(dense(i,j)==0.d0)CYCLE
    m=m+1
    tw%Rmat%lc(m)=j
    tw%Rmat%M(m)=dense(i,j)
  END DO
END DO
tw%Rmat%kr(n+1)=m+1
DEALLOCATE(dense)
END SUBROUTINE reduce_matrix
! Random source vector
FUNCTION random_vec() RESULT(vals)
COMPLEX(c8) :: vals(tw%nelems)
REAL(r8) :: tmp(tw%nelems,2)
CALL RANDOM_NUMBER(tmp)
vals=CMPLX(tmp(:,1)-0.5d0,tmp(:,2)-0.5d0,c8)
END FUNCTION random_vec
! Products with one vector, real or complex, and several vectors
SUBROUTINE test_products
INTEGER(i4) :: i,j,run
INTEGER(i8) :: nup,ndown
COMPLEX(c8) :: a(tw%nelems,nvec),b(tw%nelems,nvec,2),bc(tw%nelems,2)
REAL(r8) :: am(tw%nelems,nvec),bm(tw%nelems,nvec)
REAL(r8), POINTER :: rtmp(:)
COMPLEX(c8), POINTER :: ctmp(:)
CLASS(oft_vector), POINTER :: av,bv
CLASS(oft_cvector), POINTER :: ac,bc_vec
CLASS(oft_matrix), POINTER :: mat
mat=>op
DO j=1,nvec
  a(:,j)=random_vec()
END DO
DO run=1,2
  oft_env%use_gpu=(run==2)
  CALL tw%Uloc%new(av)
  CALL tw%Uloc%new(bv)
  CALL tw%Uloc%new(ac)
  CALL tw%Uloc%new(bc_vec)
  ALLOCATE(rtmp(tw%nelems),ctmp(tw%nelems))
  DO j=1,3
    rtmp=REAL(a(:,j),r8)
    CALL av%restore_local(rtmp)
    CALL mat%apply(av,bv)
    CALL bv%get_local(rtmp)
    b(:,j,run)=rtmp
  END DO
  ctmp=a(:,1)
  CALL ac%restore_local(ctmp)
  CALL mat%apply(ac,bc_vec)
  IF(run==2)THEN
    !---Vectors stay on the GPU
    CALL mat%apply(bc_vec,ac)
    nup=oft_dev_stats%nupload; ndown=oft_dev_stats%ndownload
    DO i=1,3
      CALL mat%apply(ac,bc_vec)
      CALL mat%apply(bc_vec,ac)
    END DO
    CALL check_true((nup==oft_dev_stats%nupload).AND.(ndown==oft_dev_stats%ndownload),'no transfers in products')
    ctmp=a(:,1)
    CALL ac%restore_local(ctmp)
    CALL mat%apply(ac,bc_vec)
  END IF
  CALL bc_vec%get_local(ctmp)
  bc(:,run)=ctmp
  am=REAL(a,r8)
  CALL tw_hodlr_Lapply_multi(op,nvec,am,bm)
  b(:,4:nvec,run)=bm(:,4:nvec)
  CALL check(CMPLX(bm(:,2),0.d0,c8),b(:,2,run),1.d-13,'several vectors, compared to one')
  CALL av%delete
  CALL bv%delete
  CALL ac%delete
  CALL bc_vec%delete
  DEALLOCATE(av,bv,ac,bc_vec,rtmp,ctmp)
END DO
DO j=1,nvec
  CALL check(b(:,j,2),b(:,j,1),1.d-13,'real product')
END DO
CALL check(bc(:,2),bc(:,1),1.d-13,'complex product')
CALL check(CMPLX(REAL(bc(:,2),r8),0.d0,c8),b(:,1,1),1.d-13,'real part of complex product')
!---Continue on the CPU with the packed blocks, as if there was not enough memory
am(:,1)=REAL(a(:,1),r8)
op%dev%failed=.TRUE.
CALL tw_hodlr_Lapply_multi(op,1,am(:,1:1),bm(:,1:1))
op%dev%failed=.FALSE.
CALL check(CMPLX(bm(:,1),0.d0,c8),b(:,1,1),1.d-13,'real product with packed blocks on the CPU')
END SUBROUTINE test_products
! Solvers with a matrix that does not fit in GPU memory: the preconditioners must not use the GPU either
SUBROUTINE test_matrix_on_cpu
INTEGER(i4) :: iopt,run,vec_size
INTEGER(i8) :: nup,ndown,nbytes
REAL(r8) :: driver(tw%nelems,2,2),rhs(tw%nelems)
COMPLEX(c8) :: u(tw%nelems,2)
REAL(r8), POINTER :: tmp(:),z_glob(:,:)
CHARACTER(LEN=50) :: msg
CLASS(oft_vector), POINTER :: uv,gv
CLASS(oft_solver), POINTER :: solver
TYPE(oft_sum_matrix), TARGET :: mat
TYPE(oft_tw_hodlr_rbjpre), TARGET :: pre
ALLOCATE(z_glob(tw%nelems,2))
CALL RANDOM_NUMBER(z_glob)
vec_size=oft_env%gpu_min_vec_size
oft_env%gpu_min_vec_size=100000 ! Default value, vectors only use the GPU in products and preconditioners
DO iopt=0,3
  op%pre_single=BTEST(iopt,0)
  op%pre_coarse=BTEST(iopt,1)
  WRITE(msg,'(A,2L2)')'matrix on the CPU (single, coarse)',op%pre_single,op%pre_coarse
  driver(:,1,1)=REAL(random_vec(),r8)
  driver(:,2,1)=REAL(random_vec(),r8)
  driver(:,:,2)=driver(:,:,1)
  rhs=REAL(random_vec(),r8)
  DO run=1,2
    oft_env%use_gpu=(run==2)
    op%dev%failed=(run==2)
    nup=oft_dev_stats%nupload; ndown=oft_dev_stats%ndownload; nbytes=oft_dev_stats%bytes_alloc
    !---Complex, the two-level preconditioner is not used
    IF(.NOT.op%pre_coarse)THEN
      CALL frequency_response(tw,.FALSE.,0,1.d0,driver(:,:,run),hodlr_op=op)
    END IF
    !---Real, same solver as for time-dependent runs
    CALL tw%Uloc%new(uv)
    CALL tw%Uloc%new(gv)
    mat%nr=tw%nelems; mat%nc=tw%nelems
    mat%nrg=tw%nelems; mat%ncg=tw%nelems
    mat%J=>op
    mat%K=>tw%Rmat
    mat%alam=2.d0
    CALL mat%assemble(uv)
    pre%mf_obj=>op
    pre%Rmat=>tw%Rmat
    IF(junction)pre%Rmat=>tw%junc%Rmat_exp
    pre%beta=mat%alam
    IF(op%pre_coarse)pre%z_glob=>z_glob
    CALL create_cg_solver(solver)
    solver%A=>mat
    solver%its=-2
    solver%atol=1.d-14
    solver%rtol=1.d-12
    solver%pre=>pre
    ALLOCATE(tmp(tw%nelems))
    tmp=rhs
    CALL gv%restore_local(tmp)
    CALL uv%set(0.d0)
    CALL solver%apply(uv,gv)
    CALL uv%get_local(tmp)
    u(:,run)=tmp
    CALL check_true(.NOT.(pre%dev%ready.OR.pre%dev%coarse_ready),TRIM(msg)//' keeps the preconditioner on the CPU')
    CALL check_true((nup==oft_dev_stats%nupload).AND.(ndown==oft_dev_stats%ndownload),TRIM(msg)//' without transfers')
    CALL check_true(nbytes==oft_dev_stats%bytes_alloc,TRIM(msg)//' uses no GPU memory')
    CALL pre%delete
    CALL solver%delete
    CALL uv%delete
    CALL gv%delete
    DEALLOCATE(solver,uv,gv,tmp)
  END DO
  IF(.NOT.op%pre_coarse)CALL check(CMPLX(driver(:,1,2),driver(:,2,2),c8),CMPLX(driver(:,1,1),driver(:,2,1),c8), &
    1.d-8,TRIM(msg)//' complex')
  CALL check(u(:,2),u(:,1),1.d-8,TRIM(msg)//' real')
END DO
op%pre_single=.FALSE.
op%pre_coarse=.FALSE.
op%dev%failed=.FALSE.
oft_env%gpu_min_vec_size=vec_size
DEALLOCATE(z_glob)
END SUBROUTINE test_matrix_on_cpu
! Blocks with so many columns that sums for rows and coefficients are divided more than once
SUBROUTINE test_long_sums
INTEGER(i4), PARAMETER :: n = 64**3+1, nr = 3, m = 2
INTEGER(i4) :: i,is,ix,ic
INTEGER(i8) :: nbytes
REAL(r8) :: ref(2*nr,m)
REAL(r8), POINTER, CONTIGUOUS :: v(:),ap(:),bp(:),bmat(:,:),cmat(:,:),amat(:,:)
TYPE(tw_block_prod) :: prod
TYPE(tw_block_vals) :: vals
TYPE(tw_dev_vec) :: a,b
nbytes=oft_dev_stats%bytes_alloc
oft_env%use_gpu=.TRUE.
bmat=>random_block(nr,n,1.d0)
cmat=>random_block(nr,nr,1.d0)
amat=>random_block(n,m,1.d0)
CALL a%setup(INT(n*m,i8))
CALL b%setup(INT(2*nr*m,i8))
ALLOCATE(vals%r8(nr*(n+nr)))
DO i=1,n
  vals%r8(nr*(i-1)+1:nr*i)=bmat(:,i)
END DO
DO i=1,nr
  vals%r8(nr*(n+i-1)+1:nr*(n+i))=cmat(:,i)
END DO
DO i=1,m
  a%v(n*(i-1)+1:n*i)=amat(:,i)
END DO
CALL vals%setup()
CALL a%to_device()
!---First rows: product with the long block, last rows: product of the small block with these
CALL prod%init(2*nr,2)
ix=prod%add_input([(i,i=1,n)])
ic=prod%add_coef(1,nr)
is=prod%add_block(1,nr,n,nr,1_i8,.FALSE.,ix,1)
CALL prod%add_output(is,nr,n,rows=[(i,i=1,nr)])
CALL prod%add_output(is,nr,n,ix=ic)
is=prod%add_block(2,nr,nr,nr,INT(nr*n+1,i8),.FALSE.,ic,1)
CALL prod%add_output(is,nr,nr,rows=[(nr+i,i=1,nr)])
CALL prod%finalize()
CALL check_true(prod%kpass(2)-prod%kpass(1)==2,'sums for coefficients divided twice')
CALL check_true(prod%kpass(4)-prod%kpass(3)==2,'sums for rows divided twice')
CALL oft_dev_get(vals%dev,v)
CALL a%get_r(ap)
CALL b%get_r(bp)
CALL prod%apply(v,m,n,ap,2*nr,bp,.FALSE.)
CALL b%to_host()
ref(1:nr,:)=MATMUL(bmat,amat)
ref(nr+1:2*nr,:)=MATMUL(cmat,ref(1:nr,:))
DO i=1,m
  CALL check(CMPLX(b%v(2*nr*(i-1)+1:2*nr*i),0.d0,c8),CMPLX(ref(:,i),0.d0,c8),1.d-11,'long sums')
END DO
CALL prod%delete()
CALL vals%delete()
CALL a%delete()
CALL b%delete()
CALL check_true(oft_dev_stats%bytes_alloc==nbytes,'long sums free GPU memory')
DEALLOCATE(bmat,cmat,amat)
END SUBROUTINE test_long_sums
! Preconditioners for real vectors
SUBROUTINE test_real_pre
INTEGER(i4) :: iopt,istep,run
INTEGER(i8) :: nup,ndown,nbytes
COMPLEX(c8) :: g(tw%nelems),u(tw%nelems,2),zero(tw%nelems)
REAL(r8), POINTER :: tmp(:)
REAL(r8), POINTER :: z_glob(:,:)
CHARACTER(LEN=40) :: msg
CLASS(oft_vector), POINTER :: uv,gv
TYPE(oft_tw_hodlr_rbjpre), TARGET :: pre(2)
ALLOCATE(z_glob(tw%nelems,2))
CALL RANDOM_NUMBER(z_glob)
DO iopt=0,3
  op%pre_single=BTEST(iopt,0)
  op%pre_coarse=BTEST(iopt,1)
  WRITE(msg,'(A,2L2)')'real preconditioner (single, coarse)',op%pre_single,op%pre_coarse
  oft_env%use_gpu=.TRUE.
  nbytes=oft_dev_stats%bytes_alloc
  !---Computed again with new coefficients in the third step, and with the same ones in the fourth. The last step
  !   continues on the CPU with blocks that were set up for the GPU, as if there was not enough memory
  DO istep=1,5
    g=REAL(random_vec(),r8)
    DO run=1,2
      oft_env%use_gpu=(run==2)
      pre(run)%mf_obj=>op
      pre(run)%Rmat=>tw%Rmat
      IF(junction)pre(run)%Rmat=>tw%junc%Rmat_exp
      pre(run)%alpha=1.d0
      pre(run)%beta=MERGE(2.d0,30.d0,istep<3)
      IF(op%pre_coarse)pre(run)%z_glob=>z_glob
      IF((istep==3).OR.(istep==4))pre(run)%refactor=.TRUE.
      pre(2)%dev%failed=(istep==5)
      CALL tw%Uloc%new(uv)
      CALL tw%Uloc%new(gv)
      ALLOCATE(tmp(tw%nelems))
      tmp=REAL(g,r8)
      CALL gv%restore_local(tmp)
      CALL pre(run)%apply(uv,gv)
      CALL uv%get_local(tmp)
      u(:,run)=tmp
      CALL gv%get_local(tmp)
      zero=tmp
      CALL check_true(ALL(ABS(zero)==0.d0),TRIM(msg)//' sets residual to zero')
      IF((run==2).AND.(istep<5))THEN
        CALL check_true(oft_dev_stats%bytes_alloc>nbytes,TRIM(msg)//' uses the GPU')
        !---Vectors stay on the GPU
        CALL gv%add(0.d0,1.d0,uv)
        CALL pre(run)%apply(uv,gv)
        nup=oft_dev_stats%nupload; ndown=oft_dev_stats%ndownload
        CALL gv%add(0.d0,1.d0,uv)
        CALL pre(run)%apply(uv,gv)
        CALL check_true((nup==oft_dev_stats%nupload).AND.(ndown==oft_dev_stats%ndownload),TRIM(msg)//' without transfers')
      END IF
      CALL uv%delete
      CALL gv%delete
      DEALLOCATE(uv,gv,tmp)
    END DO
    CALL check(u(:,2),u(:,1),MERGE(1.d-6,1.d-12,op%pre_single),TRIM(msg))
  END DO
  DO run=1,2
    oft_env%use_gpu=(run==2)
    CALL pre(run)%delete
  END DO
  CALL check_true(oft_dev_stats%bytes_alloc==nbytes,TRIM(msg)//' frees GPU memory')
END DO
op%pre_single=.FALSE.
op%pre_coarse=.FALSE.
DEALLOCATE(z_glob)
END SUBROUTINE test_real_pre
! Preconditioners for complex vectors
SUBROUTINE test_complex_pre
INTEGER(i4) :: iopt,istep,run
INTEGER(i8) :: nbytes
COMPLEX(c8) :: g(tw%nelems),u(tw%nelems,2)
COMPLEX(c8), POINTER :: tmp(:)
CHARACTER(LEN=40) :: msg
CLASS(oft_cvector), POINTER :: uv,gv
TYPE(oft_tw_hodlr_bjpre), TARGET :: pre(2)
DO iopt=0,1
  op%pre_single=BTEST(iopt,0)
  WRITE(msg,'(A,L2)')'complex preconditioner (single)',op%pre_single
  oft_env%use_gpu=.TRUE.
  nbytes=oft_dev_stats%bytes_alloc
  DO istep=1,3 ! Computed again with new coefficients in the last step
    g=random_vec()
    DO run=1,2
      oft_env%use_gpu=(run==2)
      pre(run)%mf_obj=>op
      pre(run)%Rmat=>tw%Rmat
      IF(junction)pre(run)%Rmat=>tw%junc%Rmat_exp
      pre(run)%alpha=(0.d0,1.d0)*MERGE(1.d0,3.d0,istep<3)
      pre(run)%beta=(2.d0,0.d0)
      IF(istep==3)pre(run)%refactor=.TRUE.
      CALL tw%Uloc%new(uv)
      CALL tw%Uloc%new(gv)
      ALLOCATE(tmp(tw%nelems))
      tmp=g
      CALL gv%restore_local(tmp)
      CALL pre(run)%apply(uv,gv)
      CALL uv%get_local(tmp)
      u(:,run)=tmp
      CALL gv%get_local(tmp)
      CALL check_true(ALL(ABS(tmp)==0.d0),TRIM(msg)//' sets residual to zero')
      IF(run==2)CALL check_true(oft_dev_stats%bytes_alloc>nbytes,TRIM(msg)//' uses the GPU')
      CALL uv%delete
      CALL gv%delete
      DEALLOCATE(uv,gv,tmp)
    END DO
    CALL check(u(:,2),u(:,1),MERGE(1.d-6,1.d-12,op%pre_single),TRIM(msg))
  END DO
  DO run=1,2
    oft_env%use_gpu=(run==2)
    CALL pre(run)%delete
  END DO
  CALL check_true(oft_dev_stats%bytes_alloc==nbytes,TRIM(msg)//' frees GPU memory')
END DO
op%pre_single=.FALSE.
END SUBROUTINE test_complex_pre
END PROGRAM test_thin_wall_hodlr
