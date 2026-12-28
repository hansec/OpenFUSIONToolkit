/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* STRUMPACK sparse (multifrontal) LU solver interface for the Open FUSION Toolkit
*----------------------------------------------------------------------------*/
#ifdef HAVE_STRUMPACK
#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <memory>
#include <type_traits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "StrumpackSparseSolver.hpp"
#include "StrumpackSparseSolverMixedPrecision.hpp"
#ifdef HAVE_STRUMPACK_MPI
#include "StrumpackSparseSolverMPIDist.hpp"
#endif

using namespace strumpack;

/* Solver options used for a factorization */
struct options_t {
    int comp_type;
    int leaf_size;
    int max_rank;
    int min_sep_size;
    int verbose;
    int matching;
    double rel_tol;
    double abs_tol;
    bool operator==(const options_t& o) const {
        return comp_type == o.comp_type && leaf_size == o.leaf_size && max_rank == o.max_rank
            && min_sep_size == o.min_sep_size && verbose == o.verbose && matching == o.matching
            && rel_tol == o.rel_tol && abs_tol == o.abs_tol;
    }
};

/* Factorization and the matrix size/options it was computed with */
template<typename Scalar>
struct factors_t {
    std::unique_ptr<SparseSolver<Scalar,int>> sp;
    int n = 0;
    int nnz = 0;
    double a_scale = 1.0;
    std::vector<double> dr; /* Row equilibration factors (FP32 path) */
    std::vector<double> dc; /* Col equilibration factors (FP32 path) */
    options_t opts = {};
};

/* Convert compression type, returns false for invalid options */
static bool get_compression(const options_t& o, CompressionType& comp) {
    if ( o.comp_type == 0 || o.comp_type == -1 ) {
        comp = CompressionType::NONE;
    } else if ( o.comp_type == 1 ) {
        comp = CompressionType::HSS;
    } else if ( o.comp_type == 2 ) {
        comp = CompressionType::BLR;
    } else {
        std::cerr << "Invalid comp_type=" << o.comp_type << " passed to STRUMPACK interface" << std::endl;
        return false;
    }
    return true;
}

/* Apply options to a STRUMPACK solver */
template<typename Scalar>
static void apply_options(SPOptions<Scalar>& opts, const options_t& o, CompressionType comp) {
    opts.set_compression(comp);
    if ( o.rel_tol > 0.0 ) opts.set_compression_rel_tol(static_cast<Scalar>(o.rel_tol));
    if ( o.abs_tol > 0.0 ) opts.set_compression_abs_tol(static_cast<Scalar>(o.abs_tol));
    if ( o.leaf_size > 0 ) opts.set_compression_leaf_size(o.leaf_size);
    if ( o.max_rank > 0 ) {
        opts.HSS_options().set_max_rank(o.max_rank);
        opts.BLR_options().set_max_rank(o.max_rank);
    }
    if ( o.min_sep_size > 0 ) opts.set_compression_min_sep_size(o.min_sep_size);
    /* Disable row permutation (and scaling) from MC64 matching if requested */
    if ( o.matching == 0 ) opts.set_matching(MatchingJob::NONE);
    /* Single application of the (approximate) factorization, no outer iterative solver */
    opts.set_Krylov_solver(KrylovSolver::DIRECT);
}

/* Create a new solver in f and apply options, returns false for invalid options */
template<typename Scalar>
static bool setup_solver(factors_t<Scalar> *f, const options_t& o) {
    CompressionType comp;
    if ( !get_compression(o, comp) ) return false;
    f->sp.reset(new SparseSolver<Scalar,int>(o.verbose != 0));
    apply_options(f->sp->options(), o, comp);
    f->opts = o;
    return true;
}

/*
* Compute matching, scaling and fill-reducing ordering for a new matrix.
*
* STRUMPACK pads the (matching-permuted) matrix to a symmetric non-zero pattern by
* appending the missing entries inside an OpenMP critical section, so with multiple
* threads the order of each row depends on thread scheduling. The graph passed to
* METIS then differs between runs, giving a different ordering and pivot sequence on
* every factorization. For indefinite matrices that need off-diagonal pivoting this
* occasionally yields a much less accurate factorization. This step is (almost) all
* serial, so run it with a single thread to keep the ordering deterministic.
*/
template<typename Scalar>
static ReturnCode reorder_serial(SparseSolver<Scalar,int>& sp) {
#ifdef _OPENMP
    const int nthreads = omp_get_max_threads();
    omp_set_num_threads(1);
    ReturnCode ierr;
    try {
        ierr = sp.reorder();
    } catch (...) {
        omp_set_num_threads(nthreads);
        throw;
    }
    omp_set_num_threads(nthreads);
    return ierr;
#else
    return sp.reorder();
#endif
}

template<typename Scalar>
static void
strumpack_sparse_impl(int iopt, int n, int nnz, int nrhs,
                      double *values, int *colind, int *rowptr,
                      double *b, int ldb,
                      factors_t<Scalar> **f_factors,
                      int comp_type, double rel_tol, double abs_tol,
                      int leaf_size, int max_rank, int min_sep_size,
                      int verbose, int matching, int *info)
{
    const options_t o = {comp_type, leaf_size, max_rank, min_sep_size, verbose, matching, rel_tol, abs_tol};
    *info = 0;
    try {
        if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
            if ( !*f_factors ) *f_factors = new factors_t<Scalar>;
            factors_t<Scalar> *f = *f_factors;
            const bool full = ( iopt == 1 ) || !f->sp || !( f->opts == o );
            std::vector<Scalar> vals_cast;
            Scalar *vals_ptr = nullptr;
            if constexpr (std::is_same<Scalar, double>::value) {
                f->a_scale = 1.0;
                vals_ptr = values;
            } else {
                /* 4-pass FP64 Ruiz (row/col inf-norm) equilibration before FP32 cast */
                f->dr.assign(n, 1.0);
                f->dc.assign(n, 1.0);
                std::vector<double> rmax(n), cmax(n);
                for (int pass = 0; pass < 4; ++pass) {
                    std::fill(rmax.begin(), rmax.end(), 0.0);
                    std::fill(cmax.begin(), cmax.end(), 0.0);
                    for (int i = 0; i < n; ++i) {
                        const double ri = f->dr[i];
                        double rm = 0.0;
                        for (int p = rowptr[i]; p < rowptr[i+1]; ++p) {
                            const int j = colind[p];
                            const double v = std::abs(values[p]) * ri * f->dc[j];
                            if ( v > rm ) rm = v;
                            if ( v > cmax[j] ) cmax[j] = v;
                        }
                        rmax[i] = rm;
                    }
                    for (int i = 0; i < n; ++i) {
                        if ( rmax[i] > 0.0 ) f->dr[i] /= std::sqrt(rmax[i]);
                        if ( cmax[i] > 0.0 ) f->dc[i] /= std::sqrt(cmax[i]);
                    }
                }
                f->a_scale = 1.0;
                vals_cast.resize(nnz);
                #pragma omp parallel for
                for (int i = 0; i < n; ++i) {
                    const double ri = f->dr[i];
                    for (int p = rowptr[i]; p < rowptr[i+1]; ++p) {
                        vals_cast[p] = static_cast<Scalar>(values[p] * ri * f->dc[colind[p]]);
                    }
                }
                vals_ptr = vals_cast.data();
            }
            if ( full ) {
                if ( !setup_solver(f, o) ) {
                    f->sp.reset();
                    *info = -1;
                    return;
                }
                f->sp->set_csr_matrix(n, rowptr, colind, vals_ptr, false);
                f->n = n;
                f->nnz = nnz;
                ReturnCode ierr = reorder_serial(*f->sp);
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK reordering failed: " << ierr << std::endl;
                    f->sp.reset();
                    *info = 1;
                    return;
                }
            } else {
                /* STRUMPACK does not report a changed non-zero pattern, so check size here */
                if ( n != f->n || nnz != f->nnz ) {
                    std::cerr << "Matrix size changed on refactor in oft_strumpack_sparse_c()" << std::endl;
                    *info = -1;
                    return;
                }
                f->sp->update_matrix_values(n, rowptr, colind, vals_ptr, false);
            }
            ReturnCode ierr = f->sp->factor();
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK factorization failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 2 ) { /* Solve */
            factors_t<Scalar> *f = *f_factors;
            if ( !f || !f->sp ) {
                std::cerr << "Solve requested before factorization in oft_strumpack_sparse_c()" << std::endl;
                *info = -1;
                return;
            }
            if ( n != f->n ) {
                std::cerr << "Matrix size changed since factorization in oft_strumpack_sparse_c()" << std::endl;
                *info = -1;
                return;
            }
            if constexpr (std::is_same<Scalar, double>::value) {
                /* Solve the system A*X=B, overwriting B with X (RHS copy required) */
                std::vector<double> rhs(b, b + (size_t)ldb*nrhs);
                ReturnCode ierr = f->sp->solve(nrhs, rhs.data(), ldb, b, ldb);
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK solve failed: " << ierr << std::endl;
                    *info = 1;
                }
            } else {
                std::vector<double> b_scale(nrhs, 0.0);
                std::vector<Scalar> rhs_s((size_t)ldb*nrhs, static_cast<Scalar>(0));
                std::vector<Scalar> sol_s((size_t)ldb*nrhs, static_cast<Scalar>(0));
                for (int k = 0; k < nrhs; ++k) {
                    double bmax = 0.0;
                    const size_t off = (size_t)k * (size_t)ldb;
                    for (int i = 0; i < n; ++i) {
                        const double v = std::abs(b[off + i] * f->dr[i]);
                        if ( v > bmax ) bmax = v;
                    }
                    b_scale[k] = bmax;
                    if ( bmax > 0.0 ) {
                        const double inv_b = 1.0 / bmax;
                        for (int i = 0; i < n; ++i) {
                            rhs_s[off + i] = static_cast<Scalar>(b[off + i] * f->dr[i] * inv_b);
                        }
                    }
                }
                ReturnCode ierr = f->sp->solve(nrhs, rhs_s.data(), ldb, sol_s.data(), ldb);
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK solve failed: " << ierr << std::endl;
                    *info = 1;
                    return;
                }
                for (int k = 0; k < nrhs; ++k) {
                    const size_t off = (size_t)k * (size_t)ldb;
                    if ( b_scale[k] > 0.0 ) {
                        const double s = b_scale[k];
                        for (int i = 0; i < n; ++i) {
                            b[off + i] = static_cast<double>(sol_s[off + i]) * (s * f->dc[i]);
                        }
                    } else {
                        for (int i = 0; i < n; ++i) b[off + i] = 0.0;
                    }
                }
            }
        } else if ( iopt == 4 ) { /* Free storage */
            delete *f_factors;
            *f_factors = nullptr;
        } else {
            std::cerr << "Invalid iopt=" << iopt << " passed to oft_strumpack_sparse_c()" << std::endl;
            *info = -1;
        }
    } catch (std::exception& e) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: " << e.what() << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    } catch (...) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: unknown exception" << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    }
}

extern "C" void
oft_strumpack_sparse_c(int iopt, int n, int nnz, int nrhs,
                       double *values, int *colind, int *rowptr,
                       double *b, int ldb,
                       factors_t<double> **f_factors,
                       int comp_type, double rel_tol, double abs_tol,
                       int leaf_size, int max_rank, int min_sep_size,
                       int verbose, int matching, int *info)
{
    strumpack_sparse_impl<double>(iopt, n, nnz, nrhs, values, colind, rowptr, b, ldb,
                                  f_factors, comp_type, rel_tol, abs_tol,
                                  leaf_size, max_rank, min_sep_size, verbose, matching, info);
}

extern "C" void
oft_strumpack_sparse_s_c(int iopt, int n, int nnz, int nrhs,
                         double *values, int *colind, int *rowptr,
                         double *b, int ldb,
                         factors_t<float> **f_factors,
                         int comp_type, double rel_tol, double abs_tol,
                         int leaf_size, int max_rank, int min_sep_size,
                         int verbose, int matching, int *info)
{
    strumpack_sparse_impl<float>(iopt, n, nnz, nrhs, values, colind, rowptr, b, ldb,
                                 f_factors, comp_type, rel_tol, abs_tol,
                                 leaf_size, max_rank, min_sep_size, verbose, matching, info);
}

/* Mixed-precision (FP32 factors + FP64 GMRES-IR) factorization with FP64 Ruiz equilibration */
struct factors_mp_t {
    std::unique_ptr<SparseSolverMixedPrecision<float,double,int>> sp;
    int n = 0;
    int nnz = 0;
    std::vector<double> dr;
    std::vector<double> dc;
    options_t opts = {};
};

static ReturnCode reorder_serial_mp(SparseSolverMixedPrecision<float,double,int>& sp) {
#ifdef _OPENMP
    const int nthreads = omp_get_max_threads();
    omp_set_num_threads(1);
    ReturnCode ierr;
    try {
        ierr = sp.reorder();
    } catch (...) {
        omp_set_num_threads(nthreads);
        throw;
    }
    omp_set_num_threads(nthreads);
    return ierr;
#else
    return sp.reorder();
#endif
}

extern "C" void
oft_strumpack_sparse_mp_c(int iopt, int n, int nnz, int nrhs,
                          double *values, int *colind, int *rowptr,
                          double *b, int ldb,
                          factors_mp_t **f_factors,
                          int comp_type, double rel_tol, double abs_tol,
                          int leaf_size, int max_rank, int min_sep_size,
                          int verbose, int matching, int *info)
{
    const options_t o = {comp_type, leaf_size, max_rank, min_sep_size, verbose, matching, rel_tol, abs_tol};
    *info = 0;
    try {
        if ( iopt == 1 || iopt == 3 ) {
            if ( !*f_factors ) *f_factors = new factors_mp_t;
            factors_mp_t *f = *f_factors;
            const bool full = ( iopt == 1 ) || !f->sp || !( f->opts == o );
            /* 4-pass FP64 Ruiz (row/col inf-norm) equilibration prior to FP32 factorization */
            f->dr.assign(n, 1.0);
            f->dc.assign(n, 1.0);
            std::vector<double> rmax(n), cmax(n);
            for (int pass = 0; pass < 4; ++pass) {
                std::fill(rmax.begin(), rmax.end(), 0.0);
                std::fill(cmax.begin(), cmax.end(), 0.0);
                for (int i = 0; i < n; ++i) {
                    const double ri = f->dr[i];
                    double rm = 0.0;
                    for (int p = rowptr[i]; p < rowptr[i+1]; ++p) {
                        const int j = colind[p];
                        const double v = std::abs(values[p]) * ri * f->dc[j];
                        if ( v > rm ) rm = v;
                        if ( v > cmax[j] ) cmax[j] = v;
                    }
                    rmax[i] = rm;
                }
                for (int i = 0; i < n; ++i) {
                    if ( rmax[i] > 0.0 ) f->dr[i] /= std::sqrt(rmax[i]);
                    if ( cmax[i] > 0.0 ) f->dc[i] /= std::sqrt(cmax[i]);
                }
            }
            std::vector<double> vals_eq(nnz);
            #pragma omp parallel for
            for (int i = 0; i < n; ++i) {
                const double ri = f->dr[i];
                for (int p = rowptr[i]; p < rowptr[i+1]; ++p) {
                    vals_eq[p] = values[p] * ri * f->dc[colind[p]];
                }
            }
            CSRMatrix<double,int> Aeq(n, rowptr, colind, vals_eq.data(), false);
            if ( full ) {
                CompressionType comp;
                if ( !get_compression(o, comp) ) {
                    f->sp.reset();
                    *info = -1;
                    return;
                }
                f->sp.reset(new SparseSolverMixedPrecision<float,double,int>(o.verbose != 0));
                apply_options(f->sp->solver().options(), o, comp);
                f->sp->options().set_verbose(o.verbose != 0);
                f->sp->options().set_Krylov_solver(KrylovSolver::PREC_GMRES);
                f->sp->options().set_rel_tol(1e-6);
                f->sp->options().set_abs_tol(1e-12);
                f->sp->options().set_maxit(8);
                f->sp->options().set_gmres_restart(8);
                f->opts = o;
                f->sp->set_matrix(Aeq);
                f->n = n;
                f->nnz = nnz;
                ReturnCode ierr = reorder_serial_mp(*f->sp);
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK mixed-prec reordering failed: " << ierr << std::endl;
                    f->sp.reset();
                    *info = 1;
                    return;
                }
            } else {
                if ( n != f->n || nnz != f->nnz ) {
                    std::cerr << "Matrix size changed on refactor in oft_strumpack_sparse_mp_c()" << std::endl;
                    *info = -1;
                    return;
                }
                f->sp->update_matrix_values(Aeq);
            }
            ReturnCode ierr = f->sp->factor();
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK mixed-prec factorization failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 2 ) {
            factors_mp_t *f = *f_factors;
            if ( !f || !f->sp ) {
                std::cerr << "Solve requested before factorization in oft_strumpack_sparse_mp_c()" << std::endl;
                *info = -1;
                return;
            }
            if ( n != f->n ) {
                std::cerr << "Matrix size changed since factorization in oft_strumpack_sparse_mp_c()" << std::endl;
                *info = -1;
                return;
            }
            std::vector<double> rhs_eq((size_t)ldb*nrhs, 0.0);
            std::vector<double> sol_eq((size_t)ldb*nrhs, 0.0);
            for (int k = 0; k < nrhs; ++k) {
                const size_t off = (size_t)k * (size_t)ldb;
                for (int i = 0; i < n; ++i) rhs_eq[off + i] = b[off + i] * f->dr[i];
            }
            ReturnCode ierr = f->sp->solve(nrhs, rhs_eq.data(), ldb, sol_eq.data(), ldb);
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK mixed-prec solve failed: " << ierr << std::endl;
                *info = 1;
                return;
            }
            for (int k = 0; k < nrhs; ++k) {
                const size_t off = (size_t)k * (size_t)ldb;
                for (int i = 0; i < n; ++i) b[off + i] = sol_eq[off + i] * f->dc[i];
            }
        } else if ( iopt == 4 ) {
            delete *f_factors;
            *f_factors = nullptr;
        } else {
            std::cerr << "Invalid iopt=" << iopt << " passed to oft_strumpack_sparse_mp_c()" << std::endl;
            *info = -1;
        }
    } catch (std::exception& e) {
        std::cerr << "STRUMPACK mixed-prec operation (iopt=" << iopt << ") failed: " << e.what() << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    } catch (...) {
        std::cerr << "STRUMPACK mixed-prec operation (iopt=" << iopt << ") failed: unknown exception" << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    }
}

#ifdef HAVE_STRUMPACK_MPI
/* Distributed factorization, the stored (0-based) local graph and the options it was computed with */
template<typename Scalar>
struct factors_dist_t {
    std::unique_ptr<SparseSolverMPIDist<Scalar,int>> sp;
    MPI_Comm comm = MPI_COMM_NULL;
    int n = 0;
    double a_scale = 1.0;
    std::vector<int> rowptr;
    std::vector<int> colind;
    std::vector<int> dist;
    options_t opts = {};
};

template<typename Scalar>
static void
strumpack_dist_impl(int iopt, int n, int nnz_loc, int m_loc,
                    double *values, int *colind, int *rowptr, int *dist,
                    double *b, int *f_comm,
                    factors_dist_t<Scalar> **f_factors,
                    int comp_type, double rel_tol, double abs_tol,
                    int leaf_size, int max_rank, int min_sep_size,
                    int verbose, int matching, int *info)
{
    const options_t o = {comp_type, leaf_size, max_rank, min_sep_size, verbose, matching, rel_tol, abs_tol};
    *info = 0;
    try {
        if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
            if ( !*f_factors ) *f_factors = new factors_dist_t<Scalar>;
            factors_dist_t<Scalar> *f = *f_factors;
            if ( f->comm == MPI_COMM_NULL ) f->comm = MPI_Comm_f2c(*f_comm);
            int nprocs;
            MPI_Comm_size(f->comm, &nprocs);
            const bool full = ( iopt == 1 ) || !f->sp || !( f->opts == o );
            if ( iopt == 1 ) {
                /* Store 0-based copy of local graph and distribution */
                f->rowptr.resize(m_loc+1);
                for (int i = 0; i <= m_loc; ++i) f->rowptr[i] = rowptr[i] - 1;
                f->colind.resize(nnz_loc);
                for (int i = 0; i < nnz_loc; ++i) f->colind[i] = colind[i] - 1;
                f->dist.assign(dist, dist + nprocs + 1);
                f->n = n;
            } else if ( n != f->n || nnz_loc != (int)f->colind.size() || m_loc+1 != (int)f->rowptr.size() ) {
                std::cerr << "Matrix size changed on refactor in oft_strumpack_dist_c()" << std::endl;
                *info = -1;
                return;
            }
            std::vector<Scalar> vals_cast;
            Scalar *vals_ptr = nullptr;
            if constexpr (std::is_same<Scalar, double>::value) {
                f->a_scale = 1.0;
                vals_ptr = values;
            } else {
                double a_scale_loc = 0.0, a_scale = 0.0;
                #pragma omp parallel for reduction(max:a_scale_loc)
                for (int i = 0; i < nnz_loc; ++i) {
                    const double v = std::abs(values[i]);
                    if ( v > a_scale_loc ) a_scale_loc = v;
                }
                MPI_Allreduce(&a_scale_loc, &a_scale, 1, MPI_DOUBLE, MPI_MAX, f->comm);
                if ( a_scale <= 0.0 ) a_scale = 1.0;
                f->a_scale = a_scale;
                const double inv_scale = 1.0 / a_scale;
                vals_cast.resize(nnz_loc);
                #pragma omp parallel for
                for (int i = 0; i < nnz_loc; ++i) {
                    vals_cast[i] = static_cast<Scalar>(values[i] * inv_scale);
                }
                vals_ptr = vals_cast.data();
            }
            if ( full ) {
                CompressionType comp;
                if ( !get_compression(o, comp) ) {
                    f->sp.reset();
                    *info = -1;
                    return;
                }
                f->sp.reset(new SparseSolverMPIDist<Scalar,int>(f->comm, o.verbose != 0));
                apply_options(f->sp->options(), o, comp);
                f->opts = o;
                f->sp->set_distributed_csr_matrix(m_loc, f->rowptr.data(), f->colind.data(), vals_ptr,
                                                  f->dist.data(), false);
            } else {
                f->sp->update_matrix_values(m_loc, f->rowptr.data(), f->colind.data(), vals_ptr,
                                            f->dist.data(), false);
            }
            ReturnCode ierr = f->sp->factor();
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK factorization failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 2 ) { /* Solve */
            factors_dist_t<Scalar> *f = *f_factors;
            if ( !f || !f->sp ) {
                std::cerr << "Solve requested before factorization in oft_strumpack_dist_c()" << std::endl;
                *info = -1;
                return;
            }
            if constexpr (std::is_same<Scalar, double>::value) {
                /* Solve the system A*X=B, overwriting B with X (RHS copy required) */
                std::vector<double> rhs(b, b + m_loc);
                ReturnCode ierr = f->sp->solve(rhs.data(), b);
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK solve failed: " << ierr << std::endl;
                    *info = 1;
                }
            } else {
                double b_scale_loc = 0.0, b_scale = 0.0;
                for (int i = 0; i < m_loc; ++i) {
                    const double v = std::abs(b[i]);
                    if ( v > b_scale_loc ) b_scale_loc = v;
                }
                MPI_Allreduce(&b_scale_loc, &b_scale, 1, MPI_DOUBLE, MPI_MAX, f->comm);
                std::vector<Scalar> rhs_s(std::max(1, m_loc), static_cast<Scalar>(0));
                std::vector<Scalar> sol_s(std::max(1, m_loc), static_cast<Scalar>(0));
                if ( b_scale > 0.0 ) {
                    const double inv_b = 1.0 / b_scale;
                    for (int i = 0; i < m_loc; ++i) rhs_s[i] = static_cast<Scalar>(b[i] * inv_b);
                }
                ReturnCode ierr = f->sp->solve(rhs_s.data(), sol_s.data());
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK solve failed: " << ierr << std::endl;
                    *info = 1;
                    return;
                }
                if ( b_scale > 0.0 ) {
                    const double s = b_scale / f->a_scale;
                    for (int i = 0; i < m_loc; ++i) b[i] = static_cast<double>(sol_s[i]) * s;
                } else {
                    for (int i = 0; i < m_loc; ++i) b[i] = 0.0;
                }
            }
        } else if ( iopt == 4 ) { /* Free storage */
            delete *f_factors;
            *f_factors = nullptr;
        } else {
            std::cerr << "Invalid iopt=" << iopt << " passed to oft_strumpack_dist_c()" << std::endl;
            *info = -1;
        }
    } catch (std::exception& e) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: " << e.what() << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    } catch (...) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: unknown exception" << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    }
}

extern "C" void
oft_strumpack_dist_c(int iopt, int n, int nnz_loc, int m_loc,
                     double *values, int *colind, int *rowptr, int *dist,
                     double *b, int *f_comm,
                     factors_dist_t<double> **f_factors,
                     int comp_type, double rel_tol, double abs_tol,
                     int leaf_size, int max_rank, int min_sep_size,
                     int verbose, int matching, int *info)
{
    strumpack_dist_impl<double>(iopt, n, nnz_loc, m_loc, values, colind, rowptr, dist,
                                b, f_comm, f_factors, comp_type, rel_tol, abs_tol,
                                leaf_size, max_rank, min_sep_size, verbose, matching, info);
}

extern "C" void
oft_strumpack_dist_s_c(int iopt, int n, int nnz_loc, int m_loc,
                       double *values, int *colind, int *rowptr, int *dist,
                       double *b, int *f_comm,
                       factors_dist_t<float> **f_factors,
                       int comp_type, double rel_tol, double abs_tol,
                       int leaf_size, int max_rank, int min_sep_size,
                       int verbose, int matching, int *info)
{
    strumpack_dist_impl<float>(iopt, n, nnz_loc, m_loc, values, colind, rowptr, dist,
                               b, f_comm, f_factors, comp_type, rel_tol, abs_tol,
                               leaf_size, max_rank, min_sep_size, verbose, matching, info);
}
#endif
#endif
