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

#ifndef REKS_DIIS_POLICIES_H
#define REKS_DIIS_POLICIES_H

#include "reks_math.h"
#include "reks_diis_config.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <vector>
#include <memory>
#include <algorithm>
#include <cmath>
#include <limits>

namespace psi {
namespace reks {

/// Read-only view of the DIIS history algebra. e_i = the Pulay error vector of slot i.
struct DiisView {
    int n = 0;
    int err_size = 0;
    const double* E = nullptr;    ///< n x err_size, row-major; row i = e_i
    const long*   seq = nullptr;  ///< store sequence per slot (larger = newer)
    const double* G = nullptr;    ///< n x n error-Gram, G[i*n + j] = <e_i, e_j>
};

/// The conditioned linear system: F = survivor residual matrix, column a = e_{survivors[a]},
/// column-scaled by weights.
struct ConditionedSystem {
    std::vector<int>    survivors;          ///< kept slots, ASCENDING physical order
    std::vector<double> weights;            ///< per-survivor column scale, INDEX-PARALLEL to survivors
    double tikhonov_delta = 0.0;            ///< ridge on the engaged SVD (0 = none)
    bool   engaged = false;                 ///< false = bypass, true = SVD-on-F
    double cond_before = 0.0;               ///< decision cond(E): raw-E SVD at entry
    double cond_gram = 0.0;                 ///< Gram-sqrt estimate (telemetry only, saturates ~1/sqrt(eps))
};

/// A chainable conditioning stage. MUST be the identity (return `in` unchanged) when its own
/// criterion is not tripped.
class IConditioningPolicy {
   public:
    virtual ~IConditioningPolicy() = default;
    virtual ConditionedSystem refine(const DiisView& v, ConditionedSystem in) const = 0;
    virtual int priority() const = 0;       ///< fixed chain slot (lower runs first)
    virtual const char* name() const = 0;
};

/// Pollock-Rebholz angle filter with folded Chupin stale-drop. Prunes near-collinear survivors
/// on the error subspace (MGS-on-E), co-pruning the matching weights.
class AngleFilterPolicy : public IConditioningPolicy {
   public:
    AngleFilterPolicy(double angle_tol, double stale_delta)
        : angle_tol_(angle_tol), stale_delta_(stale_delta) {}

    int priority() const override { return 20; }
    const char* name() const override { return "cond-angle"; }

    ConditionedSystem refine(const DiisView& v, ConditionedSystem in) const override {
        const int m = static_cast<int>(in.survivors.size());
        if (m <= 1) return in;

        // Compact E/seq over the current survivors so the filter composes with prior pruning.
        std::vector<double> subE(static_cast<size_t>(m) * v.err_size);
        std::vector<long> subSeq(m);
        for (int a = 0; a < m; ++a) {
            const int s = in.survivors[a];
            subSeq[a] = v.seq[s];
            std::copy(v.E + static_cast<size_t>(s) * v.err_size,
                      v.E + static_cast<size_t>(s + 1) * v.err_size,
                      subE.begin() + static_cast<size_t>(a) * v.err_size);
        }

        std::vector<int> kept_local;
        std::vector<double> sigmas;
        diis_angle_filter(subE.data(), subSeq.data(), m, v.err_size, angle_tol_, stale_delta_,
                          kept_local, sigmas);

        ConditionedSystem out = in;
        out.survivors.clear();
        out.weights.clear();
        for (int loc : kept_local) {  // ascending local order -> ascending physical order
            out.survivors.push_back(in.survivors[loc]);
            out.weights.push_back(in.weights[loc]);
        }
        return out;
    }

   private:
    double angle_tol_;
    double stale_delta_;
};

/// Sets the augmented-LS ridge delta = tikhonov_scale on the engaged SVD; scale <= 0 -> identity.
class TikhonovPolicy : public IConditioningPolicy {
   public:
    explicit TikhonovPolicy(double tikhonov_scale) : scale_(tikhonov_scale) {}

    int priority() const override { return 30; }
    const char* name() const override { return "cond-tikhonov"; }

    ConditionedSystem refine(const DiisView&, ConditionedSystem in) const override {
        if (scale_ > 0.0) in.tikhonov_delta = scale_;
        return in;
    }

   private:
    double scale_;
};

/// Composes the conditioning stages in ascending priority order behind the bypass short-circuit:
/// decision cond(E) <= kappa_bypass returns the identity system with no stage run; above it every
/// stage refines and the system comes back engaged.
class ConditioningChain {
   public:
    ConditioningChain() = default;
    ConditioningChain(double kappa_bypass, double svd_rcond, double coeff_norm_max)
        : kappa_bypass_(kappa_bypass), svd_rcond_(svd_rcond), coeff_norm_max_(coeff_norm_max) {}

    /// Insert a policy, keeping stages_ sorted ascending by priority().
    void add(std::shared_ptr<IConditioningPolicy> p) {
        auto it = std::upper_bound(stages_.begin(), stages_.end(), p,
                                   [](const std::shared_ptr<IConditioningPolicy>& a,
                                      const std::shared_ptr<IConditioningPolicy>& b) {
                                       return a->priority() < b->priority();
                                   });
        stages_.insert(it, std::move(p));
    }

    double svd_rcond() const { return svd_rcond_; }
    double coeff_norm_max() const { return coeff_norm_max_; }

    /// Gram-sqrt cond estimate, TELEMETRY ONLY: cond(A) = sqrt(lambda_max/lambda_min(G)) for
    /// G = A^T A squares the condition number, so the estimate saturates near 1/sqrt(eps) ~ 6.7e7.
    /// lambda_min <= 0 (roundoff) -> +inf, never NaN.
    static double cond_res(const double* G, int n) {
        if (n <= 0) return 0.0;
        std::vector<double> evals, evecs;
        lapack_diagonalize(G, n, evals, evecs);
        const double lmin = evals.front();
        const double lmax = evals.back();
        if (!(lmin > 0.0)) return std::numeric_limits<double>::infinity();
        return std::sqrt(lmax / lmin);
    }

    /// Decision cond(E): sigma_max/sigma_min from a values-only thin SVD (C_DGESDD) of the RAW,
    /// unweighted error matrix (es x n). The row-major n x es view IS the column-major es x n
    /// matrix, copied because DGESDD destroys its input. sigma_min <= 0 or an SVD failure ->
    /// +inf (engaged is the safe side), never NaN.
    static double cond_raw(const DiisView& v) {
        if (v.n <= 0 || v.err_size <= 0) return 0.0;
        const int m = v.err_size;
        const int n = v.n;
        std::vector<double> A(v.E, v.E + static_cast<size_t>(n) * m);
        const int k = std::min(m, n);
        std::vector<double> s(k, 0.0);
        std::vector<int> iwork(8 * k);
        double wkopt = 0.0;
        int info = C_DGESDD('N', m, n, A.data(), m, s.data(), nullptr, 1, nullptr, 1, &wkopt, -1,
                            iwork.data());
        if (info == 0) {
            const int lwork = std::max(1, static_cast<int>(wkopt));
            std::vector<double> work(lwork);
            info = C_DGESDD('N', m, n, A.data(), m, s.data(), nullptr, 1, nullptr, 1, work.data(),
                            lwork, iwork.data());
        }
        if (info != 0) return std::numeric_limits<double>::infinity();
        const double smax = s.front();
        const double smin = s.back();
        if (!(smin > 0.0)) return std::numeric_limits<double>::infinity();
        return smax / smin;
    }

    ConditionedSystem apply(const DiisView& v) const {
        ConditionedSystem s = identity_system(v);
        s.cond_before = cond_raw(v);
        s.cond_gram = cond_res(v.G, v.n);
        if (s.cond_before <= kappa_bypass_) {
            s.engaged = false;
            return s;
        }
        return run_stages(v);
    }

    /// Run the stages irrespective of the bypass short-circuit; the result is always engaged.
    ConditionedSystem apply_engaged(const DiisView& v) const { return run_stages(v); }

   private:
    ConditionedSystem run_stages(const DiisView& v) const {
        ConditionedSystem s = identity_system(v);
        s.cond_before = cond_raw(v);
        s.cond_gram = cond_res(v.G, v.n);
        for (const auto& st : stages_) s = st->refine(v, std::move(s));
        s.engaged = true;
        return s;
    }

    static ConditionedSystem identity_system(const DiisView& v) {
        ConditionedSystem s;
        s.survivors.resize(v.n);
        s.weights.assign(v.n, 1.0);
        for (int i = 0; i < v.n; ++i) s.survivors[i] = i;
        return s;
    }

    std::vector<std::shared_ptr<IConditioningPolicy>> stages_;
    double kappa_bypass_ = 1e9;
    double svd_rcond_ = 1e-8;
    double coeff_norm_max_ = 1e3;
};

inline ConditioningChain assemble_conditioning_chain(const DiisConfig& cfg) {
    ConditioningChain chain(cfg.kappa_bypass, cfg.svd_rcond, cfg.coeff_norm_max);
    if (cfg.cond_angle_filter)
        chain.add(std::make_shared<AngleFilterPolicy>(cfg.angle_tol, cfg.stale_delta));
    if (cfg.cond_tikhonov)
        chain.add(std::make_shared<TikhonovPolicy>(cfg.tikhonov_scale));
    return chain;
}

/// Self-check on a synthetic F = diag(sigma), sigma_i = 10^-i (i = 0..m-1), so cond(F) = 10^(m-1)
/// and the constrained min-residual solution has an exact closed form c_ref. Asserts (a) the cond
/// of the SOLVED matrix ~ cond(F), not cond(F)^2; (b) c == c_ref and sums to 1; (c) the
/// lambda_min <= 0 guard of cond_res returns inf, not NaN. Prints one PASS/FAIL line.
inline bool diis_b1_spec_selfcheck() {
    const int m = 9;              // cond(F) = 1e8
    const int es = m;
    std::vector<double> sigma(m);
    for (int i = 0; i < m; ++i) sigma[i] = std::pow(10.0, -static_cast<double>(i));
    const double cond_F = sigma.front() / sigma.back();

    // F column-major es x m: F[:,a] = sigma_a * e_a.
    std::vector<double> Fcol(static_cast<size_t>(m) * es, 0.0);
    for (int a = 0; a < m; ++a) Fcol[static_cast<size_t>(a) * es + a] = sigma[a];
    std::vector<double> weights(m, 1.0);

    // c_ref[i] = (1/sigma_i^2) / sum_j (1/sigma_j^2)   (exact diagonal-Gram solution)
    std::vector<double> c_ref(m);
    double zsum = 0.0;
    for (int i = 0; i < m; ++i) zsum += 1.0 / (sigma[i] * sigma[i]);
    for (int i = 0; i < m; ++i) c_ref[i] = (1.0 / (sigma[i] * sigma[i])) / zsum;

    // Anchor = column 0; does not change the (unique) constrained solution.
    std::vector<double> c;
    double c_norm_sq = 0.0;
    diis_constrained_lstsq_svd(Fcol.data(), es, m, weights.data(), 0, 0.0, 1e-12, c, c_norm_sq);

    double max_c_err = 0.0;
    for (int i = 0; i < m; ++i) max_c_err = std::max(max_c_err, std::abs(c[i] - c_ref[i]));
    double csum = 0.0;
    for (int i = 0; i < m; ++i) csum += c[i];

    // cond of the SOLVED matrix M = F diag(w) Z, rebuilt exactly as diis_constrained_lstsq_svd
    // forms it. Z = columns 1..m-1 of the Householder H = I - 2 h h^T / (h^T h), h = ones +
    // sqrt(m) e_0: an orthonormal basis of {z : 1^T z = 0}.
    const double alpha = std::sqrt(static_cast<double>(m));
    std::vector<double> hv(m, 1.0);
    hv[0] = 1.0 + alpha;
    double vtv = 0.0;
    for (int i = 0; i < m; ++i) vtv += hv[i] * hv[i];
    auto Z = [&](int i, int t) {
        double e = (i == t + 1) ? 1.0 : 0.0;
        return e - 2.0 * hv[i] * hv[t + 1] / vtv;
    };
    const int ncol = m - 1;
    std::vector<double> M(static_cast<size_t>(es) * ncol, 0.0);  // column-major es x ncol
    for (int t = 0; t < ncol; ++t)
        for (int k = 0; k < es; ++k) {
            double acc = 0.0;
            for (int a = 0; a < m; ++a) acc += weights[a] * Fcol[static_cast<size_t>(a) * es + k] * Z(a, t);
            M[static_cast<size_t>(t) * es + k] = acc;
        }
    std::vector<double> MtM(static_cast<size_t>(ncol) * ncol, 0.0);
    for (int a = 0; a < ncol; ++a)
        for (int b = 0; b < ncol; ++b) {
            double acc = 0.0;
            for (int k = 0; k < es; ++k)
                acc += M[static_cast<size_t>(a) * es + k] * M[static_cast<size_t>(b) * es + k];
            MtM[static_cast<size_t>(a) * ncol + b] = acc;
        }
    const double cond_M = ConditioningChain::cond_res(MtM.data(), ncol);

    // NaN guard: the Gram [[1,1],[1,1]] of a repeated column has a zero eigenvalue -> inf, not NaN.
    std::vector<double> Gsing(4, 0.0);
    Gsing[0] = Gsing[1] = Gsing[2] = Gsing[3] = 1.0;
    const double cond_sing = ConditioningChain::cond_res(Gsing.data(), 2);

    const bool ok_c = (max_c_err < 1e-4) && (std::abs(csum - 1.0) < 1e-10);
    const bool ok_cond = (cond_M < cond_F * 1e2) && (cond_M > cond_F * 1e-2);
    const bool ok_nan = std::isinf(cond_sing) && !std::isnan(cond_sing);
    const bool pass = ok_c && ok_cond && ok_nan;

    outfile->Printf(
        "  [DIIS-B1-SPEC] %s: cond(F)=%.3e cond(solved)=%.3e (cond(F)^2=%.3e) max|c-c_ref|=%.3e "
        "sum(c)=%.12f nan_guard=%s\n",
        pass ? "PASS" : "FAIL", cond_F, cond_M, cond_F * cond_F, max_c_err, csum,
        ok_nan ? "inf" : "BROKEN");
    return pass;
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_POLICIES_H
