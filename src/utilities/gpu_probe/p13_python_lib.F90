!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! 4: offload from a shared library loaded by Python (as liboftpy). Called by p13_ctypes.py
MODULE p13_api
USE probe_bridge
IMPLICIT NONE
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: state => NULL() ! Persistent library data
CONTAINS
SUBROUTINE k_enter(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target enter data map(to: x)
END SUBROUTINE k_enter
SUBROUTINE k_exit(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
!$omp target exit data map(delete: x)
END SUBROUTINE k_exit
SUBROUTINE k_axpy(n,a,x,y)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a,x(n)
REAL(r8), INTENT(inout) :: y(n)
INTEGER(i4) :: i
!$omp target teams distribute parallel do map(to: x) map(tofrom: y)
DO i=1,n
  y(i)=y(i)+a*x(i)
END DO
END SUBROUTINE k_axpy
SUBROUTINE k_from(n,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(inout) :: x(n)
!$omp target update from(x)
END SUBROUTINE k_from
FUNCTION probe_on_device() RESULT(res) BIND(C,NAME='probe_on_device')
INTEGER(c_int) :: res
res=MERGE(1,0,runs_on_device())
END FUNCTION probe_on_device
! Library-owned state kept on the device between Python calls
SUBROUTINE probe_state_init(n) BIND(C,NAME='probe_state_init')
INTEGER(c_int), VALUE :: n
ALLOCATE(state(n)); state=0.d0
CALL k_enter(n,state)
END SUBROUTINE probe_state_init
SUBROUTINE probe_state_add(n,a,xp) BIND(C,NAME='probe_state_add')
INTEGER(c_int), VALUE :: n
REAL(c_double), VALUE :: a
TYPE(c_ptr), VALUE :: xp
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: x
CALL C_F_POINTER(xp,x,[n])
CALL k_axpy(n,a,x,state)
END SUBROUTINE probe_state_add
SUBROUTINE probe_state_get(n,xp) BIND(C,NAME='probe_state_get')
INTEGER(c_int), VALUE :: n
TYPE(c_ptr), VALUE :: xp
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: x
CALL C_F_POINTER(xp,x,[n])
CALL k_from(n,state)
x=state
END SUBROUTINE probe_state_get
SUBROUTINE probe_state_free(n) BIND(C,NAME='probe_state_free')
INTEGER(c_int), VALUE :: n
CALL k_exit(n,state)
DEALLOCATE(state)
END SUBROUTINE probe_state_free
FUNCTION probe_py_dgemv(n,ap,xp,yp) RESULT(ierr) BIND(C,NAME='probe_py_dgemv')
INTEGER(c_int), VALUE :: n
TYPE(c_ptr), VALUE :: ap,xp,yp
INTEGER(c_int) :: ierr
REAL(r8), POINTER, CONTIGUOUS :: a(:,:),x(:),y(:)
CALL C_F_POINTER(ap,a,[n,n]); CALL C_F_POINTER(xp,x,[n]); CALL C_F_POINTER(yp,y,[n])
CALL gpu_dgemv(n,a,x,y,ierr)
END FUNCTION probe_py_dgemv
END MODULE p13_api
