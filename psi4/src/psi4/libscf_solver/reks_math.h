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
#include <sstream>
#include <algorithm>
#include <utility>
#include <limits>

namespace psi {
namespace reks {

/// Interpolation parameter delta for the FON interpolant f(x). Process-wide.
inline double delta_interp = 0.4;

/// Numerical thresholds for FON optimization and convergence checks.
namespace constants {
constexpr double ENERGY_THRESHOLD = 1e-10;   ///< Energy comparison threshold
constexpr double FON_THRESHOLD = 1e-10;      ///< FON value threshold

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

/// Diagonalize a real symmetric matrix via LAPACK C_DSYEV.
/// Eigenvalues ascending; eigenvectors[i*n + j] = i-th component of the j-th eigenvector.
/// Input A is not modified. Throws on LAPACK failure.
inline void lapack_diagonalize(const double* A, int n,
                               std::vector<double>& eigenvalues,
                               std::vector<double>& eigenvectors) {
    eigenvalues.assign(n, 0.0);
    eigenvectors.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
    if (n == 0) return;

    // C_DSYEV overwrites its input; A is symmetric, so the row-major copy needs no transpose.
    std::vector<double> a(A, A + static_cast<size_t>(n) * static_cast<size_t>(n));
    int lwork = std::max(1, 3 * n);
    std::vector<double> work(lwork);
    int info = C_DSYEV('V', 'U', n, a.data(), n, eigenvalues.data(), work.data(), lwork);
    if (info != 0)
        throw std::runtime_error("reks::lapack_diagonalize: C_DSYEV failed, info=" +
                                 std::to_string(info));

    // On exit a holds eigenvectors as column-major columns: a[j*n + i] = i-th comp of eigvec j.
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            eigenvectors[static_cast<size_t>(i) * n + j] = a[static_cast<size_t>(j) * n + i];
}

/// Bordered-B constrained-least-squares DIIS coefficients (Pulay equations).
///
/// Solves  min_c c^T G c  s.t.  1^T c = 1,  G the error-Gram (G_ij = <e_i,e_j>),
/// via the (m+1) x (m+1) bordered linear system solved by C_DGESV:
///     [  0  -1^T ] [ c ]   [ -1 ]
///     [ -1   G   ] [ l ] = [  0 ]
/// Returns false if DGESV reports the system singular. At m == 1 the 2x2 border has
/// det = -1 (nonsingular for any G00), giving c = [1].
///
/// Ref: Pulay, Chem. Phys. Lett. 73, 393 (1980); J. Comput. Chem. 3, 556 (1982).
inline bool diis_bordered_coefficients(const double* G, int m,
                                       std::vector<double>& c, double& c_norm_sq) {
    if (m <= 0) return false;
    if (m == 1) {
        c.assign(1, 1.0);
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
    if (info != 0) return false;

    c.assign(m, 0.0);
    c_norm_sq = 0.0;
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
/// exceeds 1/sqrt(stale_delta) times the newest is dropped first (Chupin stale-drop).
/// survivors are returned in ascending physical-index order with co-sorted sigmas
/// (anchor sigma = +inf, so the caller's drop loop never removes it). Empty survivors
/// signals a pathological zero-norm anchor -> caller should take a plain step.
///
/// E: row-major n x err_size (E[i*err_size + k]); seq[i]: store sequence of slot i.
///
/// Ref: Pollock, Rebholz, SIAM J. Sci. Comput. 45, A1571 (2023) (angle filter, Alg 2.4);
///      Chupin, Dupuy, Legendre, Sere, ESAIM M2AN 55, 2785 (2021) (stale-drop, Alg 4);
///      Walker, Ni, SIAM J. Numer. Anal. 49, 1715 (2011) (depth reduction).
inline void diis_angle_filter(const double* E, const long* seq, int n, int err_size,
                              double angle_tol, double stale_delta,
                              std::vector<int>& survivors, std::vector<double>& sigmas) {
    survivors.clear();
    sigmas.clear();
    if (n <= 0) return;

    std::vector<int> ord(n);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [seq](int a, int b) { return seq[a] > seq[b]; });
    const int anchor = ord[0];

    auto norm2 = [&](int i) {
        const double* ei = E + static_cast<size_t>(i) * err_size;
        double s = 0.0;
        for (int k = 0; k < err_size; ++k) s += ei[k] * ei[k];
        return s;
    };
    const double enew2 = norm2(anchor);

    std::vector<std::vector<double>> Q;  // orthonormal residuals of kept vectors
    Q.reserve(n);
    for (int idx : ord) {
        const double enorm = std::sqrt(norm2(idx));
        if (idx == anchor && !(enorm > 0.0)) {
            survivors.clear();  // zero-norm anchor: signal plain step
            sigmas.clear();
            return;
        }
        if (idx != anchor && !(enorm > 0.0)) continue;                           // drop exact-zero
        if (!survivors.empty() && stale_delta * enorm * enorm >= enew2) continue;  // Chupin stale-drop

        const double* ei = E + static_cast<size_t>(idx) * err_size;
        std::vector<double> r(ei, ei + err_size);
        for (const auto& q : Q) {
            double proj = 0.0;
            for (int k = 0; k < err_size; ++k) proj += r[k] * q[k];
            for (int k = 0; k < err_size; ++k) r[k] -= proj * q[k];
        }
        double rnorm = 0.0;
        for (int k = 0; k < err_size; ++k) rnorm += r[k] * r[k];
        rnorm = std::sqrt(rnorm);
        const double sigma = rnorm / enorm;

        if (survivors.empty()) {  // anchor: keep unconditionally (rnorm == enorm > 0)
            for (double& v : r) v /= rnorm;
            Q.push_back(std::move(r));
            survivors.push_back(idx);
            sigmas.push_back(std::numeric_limits<double>::infinity());
        } else if (sigma >= angle_tol) {
            for (double& v : r) v /= rnorm;
            Q.push_back(std::move(r));
            survivors.push_back(idx);
            sigmas.push_back(sigma);
        }
        // else drop: near-collinear with a kept newer vector
    }

    // Co-sort (survivors, sigmas) by ascending physical index for Gram assembly.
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
/// matrix F (columns = error vectors), solved via SVD (C_DGELSS) so the system conditions on
/// cond(F), NOT cond(F)^2 (the Gram/bordered-B path would square it and lose all digits).
///
/// Solves  min_c || F diag(w) c ||_2  s.t.  1^T c = 1,  by eliminating the constraint:
///   c0 = e_anchor (unit at the newest-seq column);  Z = orthonormal basis of {z : 1^T z = 0}
///   (a fixed Householder from the all-ones vector);  c = c0 + Z y with y from the unconstrained
///   LS  min_y || (F_w Z) y - (-F_w c0) ||_2.  delta > 0 ridges via [F_w Z; delta I] over
///   [-F_w c0; 0] (augmented-LS Tikhonov). Truncation drops sigma_k/sigma_max < svd_rcond.
///
///   Fcol: column-major es x m (Fcol[a*es + k] = component k of survivor column a).
///   weights: size m COLUMN scale of F (shipped chain leaves weights = 1).
///   anchor: local column index of the newest-seq survivor (c0 = e_anchor).
///   c_out: size-m coefficients (survivor-indexed); c_norm_sq = |c|^2 (telemetry only).
///
/// Ref: Pollock, Rebholz, SIAM J. Sci. Comput. 45, A1571 (2023) Thm 3.1;
///      Golub, Van Loan, Matrix Computations, constrained LS via null-space basis.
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
    // Z(i, t) = e_{t+1}(i) - 2 hv[i] hv[t+1] / vtv,  t = 0..m-2.
    auto Z = [&](int i, int t) {
        double e = (i == t + 1) ? 1.0 : 0.0;
        return e - 2.0 * hv[i] * hv[t + 1] / vtv;
    };

    const int ncol = m - 1;
    const bool ridge = (tikhonov_delta > 0.0);
    const int la_m = ridge ? (es + ncol) : es;  // LAPACK rows
    const int la_n = ncol;                        // LAPACK cols
    const int lda = la_m;
    const int ldb = std::max(la_m, la_n);

    // A = (F diag(w)) Z, column-major, la_m x ncol (bottom ncol rows = delta*I when ridged).
    std::vector<double> A(static_cast<size_t>(lda) * la_n, 0.0);
    for (int t = 0; t < ncol; ++t) {
        double* col = A.data() + static_cast<size_t>(t) * lda;
        for (int k = 0; k < es; ++k) {
            double acc = 0.0;
            for (int a = 0; a < m; ++a)
                acc += weights[a] * Fcol[static_cast<size_t>(a) * es + k] * Z(a, t);
            col[k] = acc;
        }
        if (ridge) col[es + t] = tikhonov_delta;
    }

    // rhs = -(F diag(w)) c0 = -weights[anchor] * F[:,anchor]; ridge tail = 0.
    std::vector<double> b(ldb, 0.0);
    for (int k = 0; k < es; ++k)
        b[k] = -weights[anchor] * Fcol[static_cast<size_t>(anchor) * es + k];

    std::vector<double> s(std::min(la_m, la_n), 0.0);
    int rank = 0;

    // Workspace query, then solve.
    double wkopt = 0.0;
    C_DGELSS(la_m, la_n, 1, A.data(), lda, b.data(), ldb, s.data(), svd_rcond, &rank, &wkopt, -1);
    int lwork = std::max(1, static_cast<int>(wkopt));
    std::vector<double> work(lwork);
    C_DGELSS(la_m, la_n, 1, A.data(), lda, b.data(), ldb, s.data(), svd_rcond, &rank, work.data(),
             lwork);

    // c = c0 + Z y,  c0 = e_anchor,  y = b[0..ncol-1].
    for (int a = 0; a < m; ++a) {
        double val = (a == anchor) ? 1.0 : 0.0;
        for (int t = 0; t < ncol; ++t) val += Z(a, t) * b[t];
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
inline void generalized_diagonalize(double* H_in, double* S_in, int n,
                                     std::vector<double>& eigenvalues,
                                     std::vector<double>& eigenvectors,
                                     double sigma = 1e-10,
                                     double mu = 10.0) {
    std::vector<double> s_evals, s_evecs;  // s_evecs[i*n+k] = i-th comp of k-th S-eigvec
    lapack_diagonalize(S_in, n, s_evals, s_evecs);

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
    eigenvectors.assign(n * n, 0.0);

    if (na > 0) {
        // X[i, j_active] = U[i, active_idx[j_active]] / sqrt(s[active_idx[j_active]])
        std::vector<double> X(static_cast<size_t>(n) * na, 0.0);
        for (int ja = 0; ja < na; ++ja) {
            const int k = active_idx[ja];
            const double inv_sqrt = 1.0 / std::sqrt(s_evals[k]);
            for (int i = 0; i < n; ++i) X[i * na + ja] = s_evecs[i * n + k] * inv_sqrt;
        }

        // tmp[i, ja] = sum_k H[i, k] * X[k, ja]   (n x na)
        std::vector<double> tmp(static_cast<size_t>(n) * na, 0.0);
        for (int i = 0; i < n; ++i)
            for (int ja = 0; ja < na; ++ja) {
                double s_val = 0.0;
                for (int k = 0; k < n; ++k) s_val += H_in[i * n + k] * X[k * na + ja];
                tmp[i * na + ja] = s_val;
            }

        // Hp[ia, ja] = sum_i X[i, ia] * tmp[i, ja]   (na x na)
        std::vector<double> Hp(static_cast<size_t>(na) * na, 0.0);
        for (int ia = 0; ia < na; ++ia)
            for (int ja = 0; ja < na; ++ja) {
                double s_val = 0.0;
                for (int i = 0; i < n; ++i) s_val += X[i * na + ia] * tmp[i * na + ja];
                Hp[ia * na + ja] = s_val;
            }
        // Symmetrize: FP noise can break exact symmetry.
        for (int i = 0; i < na; ++i)
            for (int j = i + 1; j < na; ++j) {
                const double avg = 0.5 * (Hp[i * na + j] + Hp[j * na + i]);
                Hp[i * na + j] = Hp[j * na + i] = avg;
            }

        std::vector<double> hp_evals, hp_evecs;
        lapack_diagonalize(Hp.data(), na, hp_evals, hp_evecs);

        // c = X * cp; column j of phys_eigvec is j-th physical eigvec, components in n-dim.
        for (int j = 0; j < na; ++j) {
            eigenvalues[j] = hp_evals[j];
            for (int i = 0; i < n; ++i) {
                double s_val = 0.0;
                for (int k = 0; k < na; ++k) s_val += X[i * na + k] * hp_evecs[k * na + j];
                eigenvectors[i * n + j] = s_val;
            }
        }
    }

    // Null states: column = original S-null eigvec; eigval = sentinel mu/sigma.
    // c^T S c = s_null ~ 0 marks them non-physical.
    const double sentinel = mu / sigma;
    for (int kn = 0; kn < nn; ++kn) {
        const int j = na + kn;
        const int s_k = null_idx[kn];
        eigenvalues[j] = sentinel;
        for (int i = 0; i < n; ++i) eigenvectors[i * n + j] = s_evecs[i * n + s_k];
    }
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_MATH_H
