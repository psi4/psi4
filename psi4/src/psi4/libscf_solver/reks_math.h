/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

#ifndef REKS_MATH_H
#define REKS_MATH_H

/// @file reks_math.h
/// @brief Pure math primitives for REKS(N,M): f(x) interpolant + derivatives,
/// symmetric and generalized (Lowdin) eigensolvers. All functions inline.

#include <vector>
#include <cmath>
#include <string>
#include <stdexcept>
#include "psi4/libqt/qt.h"
#include <algorithm>
#include <climits>
#include <utility>
#include <limits>

namespace psi {
namespace reks {

/// Interpolation parameter delta for the FON interpolant f(x). Process-wide.
inline double delta_interp = 0.4;

/// Numerical thresholds for FON optimization and convergence checks.
namespace constants {
constexpr double ENERGY_THRESHOLD = 1e-10;
constexpr double FON_THRESHOLD = 1e-10;

/// FON box-constraint slack: FON clamped to [eps, 2-eps]. 0.0 = full [0,2] box.
constexpr double FON_BOUNDARY_EPS = 0.0;
}  // namespace constants

/// Interpolant f(x) = x^(1 - (x+delta)/(2(1+delta))), x = n_p*n_q in [0,1].
inline double f_interp(double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;

    const double c = 0.5 / (1.0 + delta_interp);
    const double exponent = 1.0 - c * (x + delta_interp);

    return std::pow(x, exponent);
}

/// df/dx = f * (exponent/x - c*ln(x)) for x in (0,1); zero at boundaries.
inline double df_interp(double x) {
    if (x <= 1e-14) return 0.0;
    if (x >= 1.0) return 0.0;

    const double c = 0.5 / (1.0 + delta_interp);
    const double exponent = 1.0 - c * (x + delta_interp);
    const double f = std::pow(x, exponent);
    const double log_x = std::log(x);

    return f * (exponent / x - c * log_x);
}

/// d2f/dx2 = f * ((exp/x - c*ln x)^2 - exp/x^2 - 2c/x); zero at boundaries.
inline double d2f_interp(double x) {
    if (x <= 1e-14) return 0.0;
    if (x >= 1.0) return 0.0;

    const double c = 0.5 / (1.0 + delta_interp);
    const double exponent = 1.0 - c * (x + delta_interp);
    const double f = std::pow(x, exponent);
    const double log_x = std::log(x);

    const double term1 = exponent / x - c * log_x;
    const double term2 = -exponent / (x * x) - 2.0 * c / x;

    return f * (term1 * term1 + term2);
}

inline void lapack_diagonalize(const double* A, int n,
                               std::vector<double>& eigenvalues,
                               std::vector<double>& eigenvectors);

/// Diagonalize a real symmetric matrix that is block-diagonal up to a permutation.
/// Each block's eigenvectors, zero-padded outside the block, are eigenvectors of A, so
/// blocks solve independently at cost sum(b^3) instead of n^3. Partition comes from
/// structural zeros (entries the builder never writes); reading a computed near-zero as
/// coupled only merges blocks and stays correct. Output matches lapack_diagonalize:
/// eigenvalues ascending, eigenvectors[i*n + j] = i-th component of the j-th eigenvector.
inline void lapack_diagonalize_blocked(const double* A, int n,
                                       std::vector<double>& eigenvalues,
                                       std::vector<double>& eigenvectors) {
    eigenvalues.assign(n, 0.0);
    eigenvectors.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
    if (n == 0) return;

    // Union-find over the sparsity graph: A[i,j] != 0 unions rows/cols i, j into one block.
    std::vector<int> parent(n);
    for (int i = 0; i < n; ++i) parent[i] = i;
    auto find = [&parent](int x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (A[static_cast<size_t>(i) * n + j] != 0.0) {
                const int ri = find(i), rj = find(j);
                if (ri != rj) parent[ri] = rj;
            }

    std::vector<std::vector<int>> comps;
    std::vector<int> comp_of(n, -1);
    for (int i = 0; i < n; ++i) {
        const int r = find(i);
        if (comp_of[r] < 0) {
            comp_of[r] = static_cast<int>(comps.size());
            comps.emplace_back();
        }
        comps[comp_of[r]].push_back(i);
    }
    if (comps.size() == 1) {
        lapack_diagonalize(A, n, eigenvalues, eigenvectors);
        return;
    }

    // Solve each component, then order all eigenpairs by eigenvalue as LAPACK would.
    std::vector<std::pair<double, std::pair<int, int>>> order;  // (eigenvalue, (comp, local col))
    order.reserve(n);
    std::vector<std::vector<double>> c_evals(comps.size()), c_evecs(comps.size());
    std::vector<double> sub;
    for (size_t c = 0; c < comps.size(); ++c) {
        const std::vector<int>& idx = comps[c];
        const int b = static_cast<int>(idx.size());
        if (b == 1) {
            // 1x1 block: the entry is the eigenvalue, the eigenvector is 1.
            c_evals[c].assign(1, A[static_cast<size_t>(idx[0]) * n + idx[0]]);
            c_evecs[c].assign(1, 1.0);
            order.emplace_back(c_evals[c][0], std::make_pair(static_cast<int>(c), 0));
            continue;
        }
        sub.assign(static_cast<size_t>(b) * b, 0.0);
        for (int p = 0; p < b; ++p)
            for (int q = 0; q < b; ++q)
                sub[static_cast<size_t>(p) * b + q] =
                    A[static_cast<size_t>(idx[p]) * n + idx[q]];
        lapack_diagonalize(sub.data(), b, c_evals[c], c_evecs[c]);
        for (int q = 0; q < b; ++q)
            order.emplace_back(c_evals[c][q], std::make_pair(static_cast<int>(c), q));
    }
    // stable: ties keep deterministic (component, column) order.
    std::stable_sort(order.begin(), order.end(),
                     [](const auto& a, const auto& b) { return a.first < b.first; });

    for (int col = 0; col < n; ++col) {
        const int c = order[col].second.first;
        const int q = order[col].second.second;
        const std::vector<int>& idx = comps[c];
        const int b = static_cast<int>(idx.size());
        eigenvalues[col] = order[col].first;
        for (int p = 0; p < b; ++p)
            eigenvectors[static_cast<size_t>(idx[p]) * n + col] =
                c_evecs[c][static_cast<size_t>(p) * b + q];
    }
}

/// Diagonalize a real symmetric matrix via LAPACK C_DSYEVD (divide and conquer).
/// Eigenvalues ascending; eigenvectors[i*n + j] = i-th component of the j-th eigenvector.
/// Input A is not modified. Throws on LAPACK failure.
inline void lapack_diagonalize(const double* A, int n,
                               std::vector<double>& eigenvalues,
                               std::vector<double>& eigenvectors) {
    eigenvalues.assign(n, 0.0);
    eigenvectors.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
    if (n == 0) return;

    // C_DSYEVD overwrites its input; A is symmetric, so the row-major copy needs no transpose.
    std::vector<double> a(A, A + static_cast<size_t>(n) * static_cast<size_t>(n));

    // Divide and conquer needs 2n^2 + 6n + 1 doubles of workspace, and LAPACK takes lwork
    // as a 32-bit int: past n = 32768 the request cannot be expressed at all. QR iteration
    // asks for 3n - 1, so it is the driver that remains reachable there. The choice is
    // forced by the LP64 interface, not by a preference between the two.
    const long long lwork_dc = 1 + 6LL * n + 2LL * n * n;
    const bool use_divide_conquer = lwork_dc <= static_cast<long long>(INT_MAX);

    int info = 0;
    if (use_divide_conquer) {
        // lwork/liwork = -1 asks DSYEVD for its optimal workspace sizes.
        double wkopt = 0.0;
        int iwkopt = 0;
        C_DSYEVD('V', 'U', n, a.data(), n, eigenvalues.data(), &wkopt, -1, &iwkopt, -1);
        int lwork  = std::max(static_cast<int>(lwork_dc), static_cast<int>(wkopt));
        int liwork = std::max(3 + 5 * n, iwkopt);
        std::vector<double> work(lwork);
        std::vector<int>    iwork(liwork);
        info = C_DSYEVD('V', 'U', n, a.data(), n, eigenvalues.data(), work.data(), lwork,
                        iwork.data(), liwork);
        if (info != 0)
            throw std::runtime_error("reks::lapack_diagonalize: C_DSYEVD failed, info=" +
                                     std::to_string(info));
    } else {
        double wkopt = 0.0;
        C_DSYEV('V', 'U', n, a.data(), n, eigenvalues.data(), &wkopt, -1);
        int lwork = std::max(3 * n - 1, static_cast<int>(wkopt));
        std::vector<double> work(lwork);
        info = C_DSYEV('V', 'U', n, a.data(), n, eigenvalues.data(), work.data(), lwork);
        if (info != 0)
            throw std::runtime_error("reks::lapack_diagonalize: C_DSYEV failed, info=" +
                                     std::to_string(info));
    }

    // On exit a holds eigenvectors as column-major columns: a[j*n + i] = i-th comp of eigvec j.
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        double* const row_i = eigenvectors.data() + static_cast<size_t>(i) * n;
        const double* const col_i = a.data() + i;
        for (int j = 0; j < n; ++j) row_i[j] = col_i[static_cast<size_t>(j) * n];
    }
}

/// Bordered constrained-least-squares DIIS coefficients (Pulay equations).
///
/// Solves  min_c c^T G c  s.t.  1^T c = 1,  G the error-Gram (G_ij = <e_i,e_j>),
/// dense m x m as G[i*m + j], via the (m+1) x (m+1) bordered system solved by C_DGESV:
///     [  0  -1^T ] [ l ]   [ -1 ]
///     [ -1   G   ] [ c ] = [  0 ]
/// l the Lagrange multiplier. c is sized m and c_norm_sq set on every path; false (c all-zero)
/// if the system is singular or m <= 0. Throws on an illegal DGESV argument.
///
/// Ref: Pulay, Chem. Phys. Lett. 1980, 73, 393; J. Comput. Chem. 1982, 3, 556.
inline bool diis_bordered_coefficients(const double* G, int m,
                                       std::vector<double>& c, double& c_norm_sq) {
    c.assign(std::max(m, 0), 0.0);
    c_norm_sq = 0.0;
    if (m <= 0) return false;
    if (m == 1) {  // constraint forces c = [1]
        c[0] = 1.0;
        c_norm_sq = 1.0;
        return true;
    }
    const int dim = m + 1;
    std::vector<double> A(static_cast<size_t>(dim) * dim, 0.0);
    std::vector<double> rhs(dim, 0.0);
    std::vector<int> ipiv(dim);

    for (int i = 1; i <= m; ++i) {
        A[i] = -1.0;                                  // row 0
        A[static_cast<size_t>(i) * dim] = -1.0;       // col 0
    }
    rhs[0] = -1.0;
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
            A[static_cast<size_t>(i + 1) * dim + (j + 1)] = G[static_cast<size_t>(i) * m + j];

    int info = C_DGESV(dim, 1, A.data(), dim, ipiv.data(), rhs.data(), dim);
    if (info < 0)
        throw std::runtime_error("reks::diis_bordered_coefficients: C_DGESV illegal argument, "
                                 "info=" + std::to_string(info));
    if (info > 0) return false;

    for (int i = 0; i < m; ++i) {
        c[i] = rhs[i + 1];
        c_norm_sq += c[i] * c[i];
    }
    return true;
}

/// Pollock-Rebholz angle filter over a set of Pulay error vectors.
///
///   sigma_i = |orthogonal component of e_i vs span of newer survivors| / |e_i|
///           = sin(angle to that span); drop e_i when sigma_i < angle_tol (near-collinear).
///
/// Swept newest-first (largest seq); the newest vector is the anchor, always kept
/// (Pollock-Rebholz Thm 3.1 -> survivor Gram condition bounded). A vector whose norm
/// exceeds 1/sqrt(stale_delta) times the newest is dropped before the angle test
/// (Chupin stale-drop). survivors are returned in ascending physical-index order with
/// co-sorted sigmas (anchor sigma = +inf). Empty survivors signals a zero-norm anchor.
///
/// E: n row pointers, E[i] = e_i and err_size long; seq[i]: store sequence of slot i.
///
/// Ref: Pollock; Rebholz SIAM J. Sci. Comput. 2023, 45, A1571, Alg. 2.4 (angle filter);
///      Chupin et al. ESAIM M2AN 2021, 55, 2785, Alg. 4 (stale-drop).
inline void diis_angle_filter(const double* const* E, const long* seq, int n, int err_size,
                              double angle_tol, double stale_delta,
                              std::vector<int>& survivors, std::vector<double>& sigmas,
                              std::vector<double>& q_scratch) {
    survivors.clear();
    sigmas.clear();
    if (n <= 0) return;

    std::vector<int> ord(n);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [seq](int a, int b) { return seq[a] > seq[b]; });
    const int anchor = ord[0];

    // norm2[i] = |e_i|^2; enew2 is the anchor's, used by the stale-drop test below.
    std::vector<double> norm2(n);
    for (int i = 0; i < n; ++i) {
        const double* ei = E[i];
        norm2[i] = C_DDOT(err_size, const_cast<double*>(ei), 1, const_cast<double*>(ei), 1);
    }
    const double enew2 = norm2[anchor];

    // Orthonormal residuals of the kept vectors, n x err_size, sized once so the row pointers
    // taken below stay valid as n_q grows; only the first n_q rows are ever written.
    q_scratch.resize(static_cast<size_t>(n) * err_size);
    std::vector<double>& Q = q_scratch;
    int n_q = 0;
    std::vector<double> r(err_size);
    for (int idx : ord) {
        const double enorm = std::sqrt(norm2[idx]);
        if (idx == anchor && !(enorm > 0.0)) {
            survivors.clear();
            sigmas.clear();
            return;
        }
        if (idx != anchor && !(enorm > 0.0)) continue;
        if (!survivors.empty() && stale_delta * enorm * enorm >= enew2) continue;  // Chupin stale-drop

        const double* ei = E[idx];
        C_DCOPY(err_size, const_cast<double*>(ei), 1, r.data(), 1);
        // MODIFIED Gram-Schmidt: proj is taken against the running r after each
        // preceding subtraction. Batching this into two gemv calls would turn it into
        // classical GS, whose orthogonality loss is O(kappa^2) instead of O(kappa) --
        // and sigma, the small quantity this routine exists to measure, is exactly what
        // that destroys on the near-collinear sets that trigger the filter.
        for (int q = 0; q < n_q; ++q) {
            double* qk = Q.data() + static_cast<size_t>(q) * err_size;
            const double proj = C_DDOT(err_size, r.data(), 1, qk, 1);
            C_DAXPY(err_size, -proj, qk, 1, r.data(), 1);
        }
        // sqrt of the plain sum of squares, not C_DNRM2: the scaled recurrence returns
        // a slightly different value.
        const double rnorm = std::sqrt(C_DDOT(err_size, r.data(), 1, r.data(), 1));
        const double sigma = rnorm / enorm;

        const bool keep = survivors.empty()  // anchor: kept unconditionally (rnorm == enorm > 0)
                          || sigma >= angle_tol;
        if (keep) {
            // Element-wise divide, not a C_DSCAL by the reciprocal: that would add a rounding.
            double* qnew = Q.data() + static_cast<size_t>(n_q) * err_size;
            for (int k = 0; k < err_size; ++k) qnew[k] = r[k] / rnorm;
            ++n_q;
            sigmas.push_back(survivors.empty() ? std::numeric_limits<double>::infinity() : sigma);
            survivors.push_back(idx);
        }
    }

    // Co-sort (survivors, sigmas) to ascending physical index.
    std::vector<int> perm(survivors.size());
    for (size_t i = 0; i < perm.size(); ++i) perm[i] = static_cast<int>(i);
    std::sort(perm.begin(), perm.end(),
              [&](int a, int b) { return survivors[a] < survivors[b]; });
    std::vector<int> s2(survivors.size());
    std::vector<double> g2(sigmas.size());
    for (size_t i = 0; i < perm.size(); ++i) {
        s2[i] = survivors[perm[i]];
        g2[i] = sigmas[perm[i]];
    }
    survivors.swap(s2);
    sigmas.swap(g2);
}

/// Constrained-least-squares DIIS coefficients by NULL-SPACE elimination on the residual
/// matrix F (columns = error vectors), solved via SVD (C_DGELSS): the solve conditions on
/// cond(F).
///
/// Solves  min_c || F_w c ||_2  s.t.  1^T c = 1,  F_w = F diag(w),  by eliminating the
/// constraint:
///   c0 = e_anchor (unit at column anchor);  Z = orthonormal basis of {z : 1^T z = 0}
///   (a fixed Householder from the all-ones vector);  c = c0 + Z y with y from the unconstrained
///   LS  min_y || (F_w Z) y - (-F_w c0) ||_2.  delta > 0 ridges via [F_w Z; delta I] over
///   [-F_w c0; 0] (augmented-LS Tikhonov). Truncation drops singular values with
///   sigma_k/sigma_max < svd_rcond.
///   Z orthonormal => |y| = |c - c0|: ridge and rank truncation pull c toward c0.
///
///   Fcol: column-major es x m (Fcol[a*es + k] = component k of survivor column a).
///   weights: size m COLUMN scale of F.
///   anchor: local column index setting c0 = e_anchor.
///   c_out: size-m coefficients (survivor-indexed); c_norm_sq = |c|^2.
///
/// Ref: Pollock; Rebholz SIAM J. Sci. Comput. 2023, 45, A1571, Thm. 3.1;
///      Golub; Van Loan, Matrix Computations, constrained LS via null-space basis.
inline void diis_constrained_lstsq_svd(const double* Fcol, int es, int m,
                                       const double* weights, int anchor,
                                       double tikhonov_delta, double svd_rcond,
                                       std::vector<double>& c_out, double& c_norm_sq) {
    c_out.assign(m, 0.0);
    c_norm_sq = 0.0;
    if (m <= 0) return;
    if (m == 1) {  // single survivor: constraint forces c = [1].
        c_out[0] = 1.0;
        c_norm_sq = 1.0;
        return;
    }

    // Householder reflector mapping ones -> multiple of e1; its columns 1..m-1 form Z.
    const double alpha = std::sqrt(static_cast<double>(m));  // ||ones||
    std::vector<double> hv(m, 1.0);
    hv[0] = 1.0 + alpha;  // ones + sign(ones[0])*alpha*e1, sign = +1
    double vtv = 0.0;
    for (int i = 0; i < m; ++i) vtv += hv[i] * hv[i];
    auto Z = [&](int i, int t) {
        double e = (i == t + 1) ? 1.0 : 0.0;
        return e - 2.0 * hv[i] * hv[t + 1] / vtv;
    };

    const int ncol = m - 1;
    // Zt[t*m + a] = Z(a,t), independent of k; read in the A-build and c-reconstruction below.
    std::vector<double> Zt(static_cast<size_t>(m) * std::max(ncol, 0), 0.0);
    for (int t = 0; t < ncol; ++t)
        for (int a = 0; a < m; ++a) Zt[static_cast<size_t>(t) * m + a] = Z(a, t);

    const bool ridge = (tikhonov_delta > 0.0);
    const int la_m = ridge ? (es + ncol) : es;
    const int la_n = ncol;
    const int lda = la_m;
    const int ldb = std::max(la_m, la_n);

    // Zw[t*m + a] = weights[a] * Z(a,t); Zt itself stays unweighted for the
    // c reconstruction below.
    std::vector<double> Zw(static_cast<size_t>(m) * std::max(ncol, 0), 0.0);
    for (int t = 0; t < ncol; ++t)
        for (int a = 0; a < m; ++a)
            Zw[static_cast<size_t>(t) * m + a] = weights[a] * Zt[static_cast<size_t>(t) * m + a];

    // A = F_w Z, column-major la_m x ncol (bottom ncol rows = delta*I when ridged).
    // Row-major view: A(ncol x es, ld = lda) = Zw(ncol x m, ld = m) * Fcol(m x es, ld = es);
    // the column-major es x m Fcol buffer is that row-major m x es block byte for byte.
    // beta = 0 writes only the leading es entries of each row, so the ridge tail below
    // lands in storage the GEMM never touches.
    std::vector<double> A(static_cast<size_t>(lda) * la_n, 0.0);
    if (ncol > 0 && es > 0)
        C_DGEMM('N', 'N', ncol, es, m, 1.0, Zw.data(), m, const_cast<double*>(Fcol), es, 0.0,
                A.data(), lda);
    if (ridge)
        for (int t = 0; t < ncol; ++t) A[static_cast<size_t>(t) * lda + es + t] = tikhonov_delta;

    // rhs = -F_w c0 = -weights[anchor] * F[:,anchor]; ridge tail = 0.
    std::vector<double> b(ldb, 0.0);
    for (int k = 0; k < es; ++k)
        b[k] = -weights[anchor] * Fcol[static_cast<size_t>(anchor) * es + k];

    std::vector<double> s(std::min(la_m, la_n), 0.0);
    int rank = 0;

    double wkopt = 0.0;
    C_DGELSS(la_m, la_n, 1, A.data(), lda, b.data(), ldb, s.data(), svd_rcond, &rank, &wkopt, -1);
    int lwork = std::max(1, static_cast<int>(wkopt));
    std::vector<double> work(lwork);
    C_DGELSS(la_m, la_n, 1, A.data(), lda, b.data(), ldb, s.data(), svd_rcond, &rank, work.data(),
             lwork);

    // c = c0 + Z y,  y = b[0..ncol-1] (DGELSS solution, in place).
    for (int a = 0; a < m; ++a) {
        double val = (a == anchor) ? 1.0 : 0.0;
        for (int t = 0; t < ncol; ++t) val += Zt[static_cast<size_t>(t) * m + a] * b[t];
        c_out[a] = val;
        c_norm_sq += val * val;
    }
}

/// Solve H*c = E*S*c via rank-revealing Lowdin (canonical orthogonalization
/// with truncation of S-null modes).
///
/// Diagonalize S = U diag(s) U^T. Partition s_i into active (s_i > sigma) and
/// null (s_i <= sigma). Build X = U_active diag(1/sqrt(s_active)). Project
/// Hp = X^T H X (size na x na) and diagonalize Hp.
///
/// Output eigvecs: column j of eigenvectors[i*n+j] is the j-th eigvec.
/// First na entries: physical eigvals (sorted ascending); last n-na entries:
/// sentinel value (mu/sigma) with eigvec set to the S-null direction so
/// c^T S c ~ 0 marks them as non-physical via the standard Mulliken test.
///
/// H_in, S_in: row-major n*n symmetric (not destroyed). Outputs sized n / n*n.
/// s_eig, when non-null, supplies the S eigendecomposition instead of taking it here;
/// it must be the output of lapack_diagonalize(S_in, n, ...).
inline void generalized_diagonalize(double* H_in, double* S_in, int n,
                                     std::vector<double>& eigenvalues,
                                     std::vector<double>& eigenvectors,
                                     double sigma = 1e-10,
                                     double mu = 10.0,
                                     const std::pair<std::vector<double>,
                                                     std::vector<double>>* s_eig = nullptr) {
    std::vector<double> s_evals_own, s_evecs_own;  // s_evecs[i*n+k] = i-th comp of k-th S-eigvec
    if (!s_eig) lapack_diagonalize(S_in, n, s_evals_own, s_evecs_own);
    const std::vector<double>& s_evals = s_eig ? s_eig->first  : s_evals_own;
    const std::vector<double>& s_evecs = s_eig ? s_eig->second : s_evecs_own;

    // ascending: nulls at front, physicals at back.
    std::vector<int> active_idx;
    std::vector<int> null_idx;
    for (int k = 0; k < n; ++k) {
        if (s_evals[k] > sigma) active_idx.push_back(k);
        else                    null_idx.push_back(k);
    }
    const int na = static_cast<int>(active_idx.size());
    const int nn = static_cast<int>(null_idx.size());

    eigenvalues.assign(n, 0.0);
    eigenvectors.assign(static_cast<size_t>(n) * n, 0.0);

    if (na > 0) {
        // X[i, j_active] = U[i, active_idx[j_active]] * (1 / sqrt(s[active_idx[j_active]]))
        // The reciprocal is formed once per column: x * (1/y) and x / y differ in the last
        // ulp, and the SCF path downstream resolves that difference into iteration counts.
        std::vector<double> inv_sqrt_active(na);
        for (int ja = 0; ja < na; ++ja)
            inv_sqrt_active[ja] = 1.0 / std::sqrt(s_evals[active_idx[ja]]);

        std::vector<double> X(static_cast<size_t>(n) * na, 0.0);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            double* const x_row_i = X.data() + static_cast<size_t>(i) * na;
            const double* const u_row_i = s_evecs.data() + static_cast<size_t>(i) * n;
            for (int ja = 0; ja < na; ++ja)
                x_row_i[ja] = u_row_i[active_idx[ja]] * inv_sqrt_active[ja];
        }

        // tmp = H X   (n x na)
        std::vector<double> tmp(static_cast<size_t>(n) * na, 0.0);
        C_DGEMM('N', 'N', n, na, n, 1.0, H_in, n, X.data(), na, 0.0, tmp.data(), na);

        // Hp = X^T tmp   (na x na)
        std::vector<double> Hp(static_cast<size_t>(na) * na, 0.0);
        C_DGEMM('T', 'N', na, na, n, 1.0, X.data(), na, tmp.data(), na, 0.0, Hp.data(), na);

        // Symmetrize: FP noise can break exact symmetry. Load-bearing, not hygiene --
        // lapack_diagonalize hands this row-major buffer to a column-major C_DSYEV with
        // uplo='U', which physically reads the lower triangle.
#pragma omp parallel for schedule(guided)
        for (int i = 0; i < na; ++i) {
            double* const hp_row_i = Hp.data() + static_cast<size_t>(i) * na;
            for (int j = i + 1; j < na; ++j) {
                double& upper = hp_row_i[j];
                double& lower = Hp[static_cast<size_t>(j) * na + i];
                const double avg = 0.5 * (upper + lower);
                upper = lower = avg;
            }
        }

        std::vector<double> hp_evals, hp_evecs;
        lapack_diagonalize(Hp.data(), na, hp_evals, hp_evecs);

        // c = X cp; column j of eigenvectors is the j-th physical eigvec in n-dim.
        // ldc = n writes only the leading na entries of each row, so columns na..n-1
        // keep the zeros from the assign above and receive the null block below.
        for (int j = 0; j < na; ++j) eigenvalues[j] = hp_evals[j];
        C_DGEMM('N', 'N', n, na, na, 1.0, X.data(), na, hp_evecs.data(), na, 0.0,
                eigenvectors.data(), n);
    }

    // Null states: column = original S-null eigvec; eigval = sentinel mu/sigma.
    const double sentinel = mu / sigma;
    for (int kn = 0; kn < nn; ++kn) eigenvalues[na + kn] = sentinel;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        double* const row_i = eigenvectors.data() + static_cast<size_t>(i) * n;
        const double* const u_row_i = s_evecs.data() + static_cast<size_t>(i) * n;
        for (int kn = 0; kn < nn; ++kn) row_i[na + kn] = u_row_i[null_idx[kn]];
    }
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_MATH_H
