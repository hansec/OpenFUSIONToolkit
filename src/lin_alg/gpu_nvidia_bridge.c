/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* NVIDIA library interface for GPU offload: sparse products (cuSPARSE). Fortran interfaces are
* in gpu_lib.F90, which is the only caller.
*
* All arrays are device addresses, unless noted. Every function waits for completion before
* returning. Calls are serialized by the caller, as they share one set of library handles.
*----------------------------------------------------------------------------*/
#if defined(OFT_GPU_NVIDIA)
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <cuda_runtime.h>
#include <cusparse.h>

/* Return values, translated to messages by `gpu_lib_error` in gpu_lib.F90 */
#define INFO_OK 0
#define INFO_NO_MEMORY 2
#define INFO_FAILED 4

#define TRY(call) do { const int ierr_ = (call); if ( ierr_ != INFO_OK ) return ierr_; } while (0)

static int lib_device = -1; /* Device of the handles below */
static cusparseHandle_t h_sparse = NULL;

static int cuda_error(cudaError_t err, const char *what) {
    size_t avail = 0, total = 0;
    if ( err == cudaSuccess ) return INFO_OK;
    fprintf(stderr, "GPU library: %s failed: %s\n", what, cudaGetErrorString(err));
    if ( err != cudaErrorMemoryAllocation ) return INFO_FAILED;
    if ( cudaMemGetInfo(&avail, &total) == cudaSuccess ) {
        fprintf(stderr, "GPU library: %.2f GB free of %.2f GB\n", 1.e-9*(double)avail, 1.e-9*(double)total);
    }
    return INFO_NO_MEMORY;
}

static int sparse_error(cusparseStatus_t err, const char *what) {
    if ( err == CUSPARSE_STATUS_SUCCESS ) return INFO_OK;
    fprintf(stderr, "cuSPARSE: %s failed: %s\n", what, cusparseGetErrorString(err));
    return err == CUSPARSE_STATUS_ALLOC_FAILED || err == CUSPARSE_STATUS_INSUFFICIENT_RESOURCES ?
        INFO_NO_MEMORY : INFO_FAILED;
}

/* Wait for all library calls, which use the default stream of the device */
static int finish(const char *what) {
    return cuda_error(cudaStreamSynchronize(0), what);
}

/* Select the device (each thread has its own setting) and create the library handles */
static int setup(int device) {
    if ( lib_device >= 0 && device != lib_device ) {
        fprintf(stderr, "GPU library: called for GPU %d after GPU %d\n", device, lib_device);
        return INFO_FAILED;
    }
    TRY( cuda_error(cudaSetDevice(device), "device selection") );
    lib_device = device;
    return INFO_OK;
}

/*-----------------------------------------------------------------------------
* Sparse products
*----------------------------------------------------------------------------*/

/* Matrix and work space for products with vectors of one type */
typedef struct {
    int ready;               /* Analysis done? */
    cusparseSpMatDescr_t A;
    void *buffer;
} csr_op_t;

typedef struct {
    int nr, nc, nnz;
    int cmplx;               /* Complex matrix values? */
    const int *kr, *lc;
    const void *vals;
    csr_op_t op[2];          /* For real and complex vectors */
} csr_plan_t;

/* Create a plan for products with one CSR matrix (1-based indices). The device arrays must stay
*  in place while the plan is used. Values may change, the structure may not */
int oft_gpu_csr_create_c(void **handle, int device, int nr, int nc, int nnz, int cmplx,
                         const int *kr, const int *lc, const void *vals) {
    csr_plan_t *p = NULL;
    *handle = NULL;
    TRY( setup(device) );
    if ( !h_sparse ) TRY( sparse_error(cusparseCreate(&h_sparse), "setup") );
    p = (csr_plan_t *)calloc(1, sizeof(csr_plan_t));
    if ( !p ) return INFO_NO_MEMORY;
    p->nr = nr; p->nc = nc; p->nnz = nnz; p->cmplx = cmplx;
    p->kr = kr; p->lc = lc; p->vals = vals;
    *handle = p;
    return INFO_OK;
}

/* Product y = A*x. `cmplx_vec` selects complex vectors, required for complex matrices. The
*  analysis is done by the first product for each vector type */
int oft_gpu_csr_apply_c(void *handle, int device, int cmplx_vec, const void *x, void *y) {
    csr_plan_t *p = (csr_plan_t *)handle;
    csr_op_t *op = &p->op[cmplx_vec ? 1 : 0];
    const cudaDataType vtype = cmplx_vec ? CUDA_C_64F : CUDA_R_64F;
    const cusparseSpMVAlg_t alg = CUSPARSE_SPMV_ALG_DEFAULT;
    const double done[2] = {1.0, 0.0}, dzero[2] = {0.0, 0.0};
    cusparseConstDnVecDescr_t vx = NULL;
    cusparseDnVecDescr_t vy = NULL;
    size_t nbytes = 0;
    int ierr;
    TRY( setup(device) );
    ierr = sparse_error(cusparseCreateConstDnVec(&vx, p->nc, x, vtype), "source vector setup");
    if ( !ierr ) ierr = sparse_error(cusparseCreateDnVec(&vy, p->nr, y, vtype), "result vector setup");
    if ( !ierr && !op->ready ) {
        if ( !op->A ) ierr = sparse_error(cusparseCreateCsr(&op->A, p->nr, p->nc, p->nnz, (void *)p->kr,
            (void *)p->lc, (void *)p->vals, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ONE,
            p->cmplx ? CUDA_C_64F : CUDA_R_64F), "matrix setup");
        if ( !ierr ) ierr = sparse_error(cusparseSpMV_bufferSize(h_sparse, CUSPARSE_OPERATION_NON_TRANSPOSE,
            done, op->A, vx, dzero, vy, vtype, alg, &nbytes), "work space query");
        if ( !ierr && nbytes > 0 && !op->buffer )
            ierr = cuda_error(cudaMalloc(&op->buffer, nbytes), "work space allocation");
        if ( !ierr ) ierr = sparse_error(cusparseSpMV_preprocess(h_sparse, CUSPARSE_OPERATION_NON_TRANSPOSE,
            done, op->A, vx, dzero, vy, vtype, alg, op->buffer), "analysis");
        op->ready = !ierr;
    }
    if ( !ierr ) ierr = sparse_error(cusparseSpMV(h_sparse, CUSPARSE_OPERATION_NON_TRANSPOSE, done, op->A,
        vx, dzero, vy, vtype, alg, op->buffer), "product");
    if ( !ierr ) ierr = finish("sparse product");
    if ( vx ) cusparseDestroyDnVec(vx);
    if ( vy ) cusparseDestroyDnVec(vy);
    return ierr;
}

/* Free a plan. Call before the device arrays of the matrix are freed */
void oft_gpu_csr_free_c(void **handle) {
    csr_plan_t *p = (csr_plan_t *)*handle;
    int i;
    if ( !p ) return;
    (void)setup(lib_device);
    for ( i = 0; i < 2; i++ ) {
        if ( p->op[i].A ) cusparseDestroySpMat(p->op[i].A);
        if ( p->op[i].buffer ) cudaFree(p->op[i].buffer);
    }
    free(p);
    *handle = NULL;
}
#endif
