!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Body template for @ref thin_wall_hodlr_dev::block_prod_apply "block_prod_apply", included by
! thin_wall_hodlr_dev.F90. Macros:
! - KV, KB: Types of block values and vectors
! - KGATHER, KTILES, KPARTIAL, KSUMS: Kernels for these types
!---------------------------------------------------------------------------------
CLASS(tw_block_prod), INTENT(inout) :: self !< Product
KV, POINTER, CONTIGUOUS, INTENT(in) :: vals(:) !< Block values (device)
INTEGER(i4), INTENT(in) :: m !< Number of vectors
INTEGER(i4), INTENT(in) :: na !< Leading dimension of `a`
KB, POINTER, CONTIGUOUS, INTENT(in) :: a(:) !< Source vectors (device) [na*m]
INTEGER(i4), INTENT(in) :: nb !< Leading dimension of `b`
KB, POINTER, CONTIGUOUS, INTENT(in) :: b(:) !< Result vectors (device) [nb*m]
LOGICAL, INTENT(in) :: add !< Add to result? (otherwise replace)
INTEGER(i4) :: is,ip
INTEGER(i4), POINTER, CONTIGUOUS :: ind(:),tile(:),stile(:),kcoef(:),lcoef(:),krow(:),lrow(:),kpart(:),lpart(:)
INTEGER(i8), POINTER, CONTIGUOUS :: toff(:)
REAL(r8), POINTER, CONTIGUOUS :: work(:)
KB, POINTER, CONTIGUOUS :: x(:),s(:)
CALL block_prod_work(self,m,STORAGE_SIZE(a)/64)
CALL self%ind%get(ind)
CALL self%tile%get(tile)
CALL self%stile%get(stile)
CALL self%kcoef%get(kcoef)
CALL self%lcoef%get(lcoef)
CALL self%krow%get(krow)
CALL self%lrow%get(lrow)
CALL self%kpart%get(kpart)
CALL self%lpart%get(lpart)
CALL oft_dev_to_device(self%dev_toff)
CALL oft_dev_get(self%dev_toff,toff)
CALL oft_dev_get(self%dev_x,work)
CALL C_F_POINTER(C_LOC(work),x,[INT(self%nx,i8)*m])
CALL oft_dev_get(self%dev_s,work)
CALL C_F_POINTER(C_LOC(work),s,[INT(self%nstot,i8)*m])
CALL KGATHER(self%ninput,na,self%nx,m,ind,a,x)
DO is=1,self%nstage
  CALL KTILES(self%kslot(is),self%kslot(is+1)-1,self%nstot,self%nt,SIZE(vals,KIND=i8),self%nx,m,toff,tile,stile,vals,x,s)
  DO ip=self%kpass(is),self%kpass(is+1)-1
    CALL KPARTIAL(self%ksum(ip),self%ksum(ip+1)-1,self%npart,SIZE(lpart),self%nstot,m,kpart,lpart,self%ns,s)
  END DO
  IF(self%kstage(is+1)>self%kstage(is))CALL KSUMS(self%kstage(is),self%kstage(is+1)-1,self%ncoef,SIZE(lcoef), &
    self%nstot,m,kcoef,lcoef,s,self%ninput,self%nx,.FALSE.,x)
END DO
DO ip=self%kpass(self%nstage+1),self%kpass(self%nstage+2)-1
  CALL KPARTIAL(self%ksum(ip),self%ksum(ip+1)-1,self%npart,SIZE(lpart),self%nstot,m,kpart,lpart,self%ns,s)
END DO
CALL KSUMS(1,self%nout,self%nout,SIZE(lrow),self%nstot,m,krow,lrow,s,0,nb,add,b)
