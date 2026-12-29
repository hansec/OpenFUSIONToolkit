!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Body template for scaled products of single-precision blocks with one double-precision vector, included by
! thin_wall_hodlr_dev.F90. Only for products with one stage. Macros:
! - KV: Single-precision type of block values
! - KB: Double-precision type of vectors
! - KTILES, KPARTIAL, KSCALES, KGATHER, KSUMS: Kernels for these types
!---------------------------------------------------------------------------------
CLASS(tw_block_prod), INTENT(inout) :: self !< Product (`finalize` must have been called with `scaled`)
KV, POINTER, CONTIGUOUS, INTENT(in) :: vals(:) !< Block values (device)
KB, POINTER, CONTIGUOUS, INTENT(in) :: a(:) !< Source vector (device)
KB, POINTER, CONTIGUOUS, INTENT(in) :: b(:) !< Result vector, replaced (device) [nout]
INTEGER(i4) :: ip,nchunk
INTEGER(i4), POINTER, CONTIGUOUS :: ind(:),tile(:),stile(:),krow(:),lrow(:),kpart(:),lpart(:),kchunk(:),kblock(:),blk(:),rblk(:)
INTEGER(i8), POINTER, CONTIGUOUS :: toff(:)
REAL(r8), POINTER, CONTIGUOUS :: work(:),scale(:),cmax(:)
KV, POINTER, CONTIGUOUS :: x(:),s(:)
CALL block_prod_work(self,1,1)
CALL self%ind%get(ind)
CALL self%tile%get(tile)
CALL self%stile%get(stile)
CALL self%krow%get(krow)
CALL self%lrow%get(lrow)
CALL self%kpart%get(kpart)
CALL self%lpart%get(lpart)
CALL self%kchunk%get(kchunk)
CALL self%kblock%get(kblock)
CALL self%blk%get(blk)
CALL self%rblk%get(rblk)
CALL oft_dev_to_device(self%dev_toff)
CALL oft_dev_get(self%dev_toff,toff)
CALL oft_dev_get(self%dev_x,work)
CALL C_F_POINTER(C_LOC(work),x,[self%nx])
CALL oft_dev_get(self%dev_s,work)
CALL C_F_POINTER(C_LOC(work),s,[self%nstot])
CALL oft_dev_get(self%dev_scale,work)
nchunk=SIZE(kchunk)-1
scale=>work(1:self%ngroup)
cmax=>work(self%ngroup+1:self%ngroup+nchunk)
CALL KSCALES(self%ninput,SIZE(a),nchunk,self%ngroup,ind,kchunk,kblock,a,cmax,scale)
CALL KGATHER(self%ninput,SIZE(a),self%nx,self%ngroup,ind,blk,scale,a,x)
CALL KTILES(1,self%ns,self%nstot,self%nt,SIZE(vals,KIND=i8),self%nx,1,toff,tile,stile,vals,x,s)
DO ip=1,SIZE(self%ksum)-1
  CALL KPARTIAL(self%ksum(ip),self%ksum(ip+1)-1,self%npart,SIZE(lpart),self%nstot,1,kpart,lpart,self%ns,s)
END DO
CALL KSUMS(self%nout,SIZE(lrow),self%nstot,self%ngroup,krow,lrow,rblk,scale,s,b)
