/*------------------------------------------------------------------------------
 * Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
 *
 * SPDX-License-Identifier: LGPL-3.0-only
 *------------------------------------------------------------------------------
 * C bridge to cuBLAS and cuSOLVER for the GPU probes. All array arguments are device
 * addresses. Every routine waits for completion before returning.
 *----------------------------------------------------------------------------*/
#include <stdlib.h>
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>

static cublasHandle_t blas = NULL;
static cusolverDnHandle_t dn = NULL;

static int setup(void)
{
  if (!blas && cublasCreate(&blas) != CUBLAS_STATUS_SUCCESS) return 1;
  if (!dn && cusolverDnCreate(&dn) != CUSOLVER_STATUS_SUCCESS) return 2;
  return 0;
}

static int wait_blas(void)
{
  cudaStream_t s;
  cublasGetStream(blas, &s);
  return cudaStreamSynchronize(s) == cudaSuccess ? 0 : 9;
}

int probe_dgemv(int n, const double *a, const double *x, double *y)
{
  double one = 1.0, zero = 0.0;
  int ierr = setup();
  if (ierr) return ierr;
  if (cublasDgemv(blas, CUBLAS_OP_N, n, n, &one, a, n, x, 1, &zero, y, 1) != CUBLAS_STATUS_SUCCESS) return 3;
  return wait_blas();
}

int probe_dgemm(int n, int m, const double *a, const double *x, double *y)
{
  double one = 1.0, zero = 0.0;
  int ierr = setup();
  if (ierr) return ierr;
  if (cublasDgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, n, m, n, &one, a, n, x, n, &zero, y, n) != CUBLAS_STATUS_SUCCESS) return 3;
  return wait_blas();
}

int probe_zgemv(int n, const cuDoubleComplex *a, const cuDoubleComplex *x, cuDoubleComplex *y)
{
  cuDoubleComplex one = {1.0, 0.0}, zero = {0.0, 0.0};
  int ierr = setup();
  if (ierr) return ierr;
  if (cublasZgemv(blas, CUBLAS_OP_N, n, n, &one, a, n, x, 1, &zero, y, 1) != CUBLAS_STATUS_SUCCESS) return 3;
  return wait_blas();
}

/* Cholesky factorization and inverse, lower triangle, overwriting a */
int probe_dpotri(int n, double *a)
{
  int ierr = setup(), info = 0, lw1 = 0, lw2 = 0;
  double *work = NULL;
  int *dinfo = NULL;
  if (ierr) return ierr;
  if (cusolverDnDpotrf_bufferSize(dn, CUBLAS_FILL_MODE_LOWER, n, a, n, &lw1) != CUSOLVER_STATUS_SUCCESS) return 3;
  if (cusolverDnDpotri_bufferSize(dn, CUBLAS_FILL_MODE_LOWER, n, a, n, &lw2) != CUSOLVER_STATUS_SUCCESS) return 4;
  if (lw2 > lw1) lw1 = lw2;
  if (cudaMalloc((void **)&work, sizeof(double)*(size_t)lw1) != cudaSuccess) return 5;
  if (cudaMalloc((void **)&dinfo, sizeof(int)) != cudaSuccess) { cudaFree(work); return 5; }
  if (cusolverDnDpotrf(dn, CUBLAS_FILL_MODE_LOWER, n, a, n, work, lw1, dinfo) != CUSOLVER_STATUS_SUCCESS) ierr = 6;
  if (!ierr && cusolverDnDpotri(dn, CUBLAS_FILL_MODE_LOWER, n, a, n, work, lw1, dinfo) != CUSOLVER_STATUS_SUCCESS) ierr = 7;
  cudaDeviceSynchronize();
  cudaMemcpy(&info, dinfo, sizeof(int), cudaMemcpyDeviceToHost);
  cudaFree(work); cudaFree(dinfo);
  return ierr ? ierr : (info ? 8 : 0);
}

/* LU factorization of a (overwritten) and solution of a*x=b, overwriting b */
int probe_dgesv(int n, double *a, double *b)
{
  int ierr = setup(), info = 0, lw = 0;
  double *work = NULL;
  int *ipiv = NULL, *dinfo = NULL;
  if (ierr) return ierr;
  if (cusolverDnDgetrf_bufferSize(dn, n, n, a, n, &lw) != CUSOLVER_STATUS_SUCCESS) return 3;
  if (cudaMalloc((void **)&work, sizeof(double)*(size_t)lw) != cudaSuccess) return 5;
  if (cudaMalloc((void **)&ipiv, sizeof(int)*(size_t)(n+1)) != cudaSuccess) { cudaFree(work); return 5; }
  dinfo = ipiv + n;
  if (cusolverDnDgetrf(dn, n, n, a, n, work, ipiv, dinfo) != CUSOLVER_STATUS_SUCCESS) ierr = 6;
  if (!ierr && cusolverDnDgetrs(dn, CUBLAS_OP_N, n, 1, a, n, ipiv, b, n, dinfo) != CUSOLVER_STATUS_SUCCESS) ierr = 7;
  cudaDeviceSynchronize();
  cudaMemcpy(&info, dinfo, sizeof(int), cudaMemcpyDeviceToHost);
  cudaFree(work); cudaFree(ipiv);
  return ierr ? ierr : (info ? 8 : 0);
}
