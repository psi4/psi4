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
#include <string>

namespace psi {
namespace reks {

/// Read-only history-algebra view handed to conditioning policies. No energy, no gorb field:
/// an energy criterion in the solve is structurally unrepresentable.
struct DiisView {
    int n = 0;
    int err_size = 0;
    const double* E = nullptr;    ///< n x err_size, row-major residual matrix
    const long*   seq = nullptr;  ///< store sequence per slot
    const double* G = nullptr;    ///< n x n error-Gram
};

/// The conditioned linear system the chain hands back to the core.
///   engaged=false -> BYPASS: the core solves the full-Gram bordered_B (bit-identical to v22).
///   engaged=true  -> the core solves constrained_lstsq_svd on the survivor residual matrix F.
struct ConditionedSystem {
    std::vector<int>    survivors;          ///< kept slots, ASCENDING physical order
    std::vector<double> weights;            ///< per-survivor column scale, INDEX-PARALLEL to survivors
    double tikhonov_delta = 0.0;            ///< ridge on the engaged SVD (0 = none)
    bool   engaged = false;                 ///< false = bypass, true = SVD-on-F
    double cond_before = 0.0;               ///< cond(F) at entry (telemetry)
    double cond_after = 0.0;                ///< cond(F) of the survivor system (telemetry)
};

/// A chainable conditioning stage. MUST be the identity (return `in` unchanged) when its own
/// criterion is not tripped. Sees only DiisView (history algebra) -- never the trajectory.
class IConditioningPolicy {
   public:
    virtual ~IConditioningPolicy() = default;
    virtual ConditionedSystem refine(const DiisView& v, ConditionedSystem in) const = 0;
    virtual int priority() const = 0;       ///< fixed chain slot (lower runs first)
    virtual const char* name() const = 0;
};

/// Pollock-Rebholz angle filter with folded Chupin stale-drop [D4]. Prunes near-collinear
/// survivors on the error subspace (MGS-on-E), co-pruning the matching weights.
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

/// Tikhonov ridge on the engaged SVD small singular values (Hamilton-Pulay-type). Self-gating:
/// refine runs only on the engaged path, so delta is 0 whenever the system bypasses [D3]. Ships
/// NO fixed number: tikhonov_scale = 0 -> delta = 0 (identity); a calibrated scale > 0 sets the
/// augmented-LS ridge magnitude.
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

/// Axis-A conditioning chain. Composes policies in fixed priority order behind the load-bearing
/// bit-identity short-circuit: cond(F) <= kappa_bypass returns the identity system (bypass ->
/// full-Gram bordered_B, per-solve identical to v22); above it the stages run and the engaged
/// SVD-on-F solve conditions on cond(F), not cond(F)^2.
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
    double kappa_bypass() const { return kappa_bypass_; }
    double coeff_norm_max() const { return coeff_norm_max_; }

    /// cond(F) = sqrt(lambda_max/lambda_min(G)) via the non-destructive lapack_diagonalize on a
    /// COPY of G. lambda_min <= 0 (roundoff) -> inf (engaged, the safe direction), never NaN.
    static double cond_res(const double* G, int n) {
        if (n <= 0) return 0.0;
        std::vector<double> evals, evecs;
        lapack_diagonalize(G, n, evals, evecs);
        const double lmin = evals.front();
        const double lmax = evals.back();
        if (!(lmin > 0.0)) return std::numeric_limits<double>::infinity();
        return std::sqrt(lmax / lmin);
    }

    ConditionedSystem apply(const DiisView& v) const {
        ConditionedSystem s = identity_system(v);
        s.cond_before = cond_res(v.G, v.n);
        s.cond_after = s.cond_before;
        if (s.cond_before <= kappa_bypass_) {  // BYPASS: healthy Gram, bit-identical
            s.engaged = false;
            return s;
        }
        return run_stages(v);
    }

    /// Force the conditioning stages irrespective of the bypass short-circuit. The core's length
    /// filter calls this to condition a bypassed near-collinear solve whose coefficient norm
    /// exceeded the bound, so |c| is bounded on the pruned set independent of cond(F).
    ConditionedSystem apply_engaged(const DiisView& v) const { return run_stages(v); }

   private:
    ConditionedSystem run_stages(const DiisView& v) const {
        ConditionedSystem s = identity_system(v);
        s.cond_before = cond_res(v.G, v.n);
        s.cond_after = s.cond_before;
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

/// Build the Axis-A chain from the shared config, instantiating ONLY the enabled policies:
/// cond_angle_filter off -> no AngleFilterPolicy; cond_tikhonov off -> no TikhonovPolicy.
/// "Off" removes the policy from the chain, never a symptom-mask. Both are the identity on a
/// healthy Gram (the chain bypasses before any stage runs), so all-on preserves bit-identity.
inline ConditioningChain assemble_conditioning_chain(const DiisConfig& cfg) {
    ConditioningChain chain(cfg.kappa_bypass, cfg.svd_rcond, cfg.coeff_norm_max);
    if (cfg.cond_angle_filter)
        chain.add(std::make_shared<AngleFilterPolicy>(cfg.angle_tol, cfg.stale_delta));
    if (cfg.cond_tikhonov)
        chain.add(std::make_shared<TikhonovPolicy>(cfg.tikhonov_scale));
    return chain;
}

/// B1-SPEC self-check: on a synthetic ill-conditioned F (orthogonal columns, singular values
/// 10^0..10^-(m-1), so cond(F) = 10^(m-1) and the constrained min-residual solution is the exact
/// diagonal-Gram reference c_i proportional to 1/sigma_i^2), assert (a) the SOLVED system's
/// condition number ~ cond(F), NOT cond(F)^2; (b) the returned c matches the reference; (c) the
/// lambda_min <= 0 NaN-guard returns inf. Prints one PASS/FAIL line. Returns true on all-pass.
inline bool diis_b1_spec_selfcheck() {
    const int m = 9;              // cond(F) = 1e8
    const int es = m;             // F = diag(sigma), es = m
    std::vector<double> sigma(m);
    for (int i = 0; i < m; ++i) sigma[i] = std::pow(10.0, -static_cast<double>(i));
    const double cond_F = sigma.front() / sigma.back();  // 1e8

    // F column-major es x m: F[:,a] = sigma_a * e_a.
    std::vector<double> Fcol(static_cast<size_t>(m) * es, 0.0);
    for (int a = 0; a < m; ++a) Fcol[static_cast<size_t>(a) * es + a] = sigma[a];
    std::vector<double> weights(m, 1.0);

    // Exact reference: c_i = (1/sigma_i^2) / sum_j(1/sigma_j^2).
    std::vector<double> c_ref(m);
    double zsum = 0.0;
    for (int i = 0; i < m; ++i) zsum += 1.0 / (sigma[i] * sigma[i]);
    for (int i = 0; i < m; ++i) c_ref[i] = (1.0 / (sigma[i] * sigma[i])) / zsum;

    // Anchor = column 0 (newest); does not change the (unique) constrained solution.
    std::vector<double> c;
    double c_norm_sq = 0.0;
    diis_constrained_lstsq_svd(Fcol.data(), es, m, weights.data(), 0, 0.0, 1e-12, c, c_norm_sq);

    double max_c_err = 0.0;
    for (int i = 0; i < m; ++i) max_c_err = std::max(max_c_err, std::abs(c[i] - c_ref[i]));
    double csum = 0.0;
    for (int i = 0; i < m; ++i) csum += c[i];

    // cond of the SOLVED matrix M = F diag(w) Z, via its singular values (recompute exactly as
    // the solver forms M, then C_DGELSS returns s; here we cross-check through the Gram of M).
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
    // MtM (ncol x ncol) -> eigenvalues -> cond(M) = sqrt(lmax/lmin).
    std::vector<double> MtM(static_cast<size_t>(ncol) * ncol, 0.0);
    for (int a = 0; a < ncol; ++a)
        for (int b = 0; b < ncol; ++b) {
            double acc = 0.0;
            for (int k = 0; k < es; ++k)
                acc += M[static_cast<size_t>(a) * es + k] * M[static_cast<size_t>(b) * es + k];
            MtM[static_cast<size_t>(a) * ncol + b] = acc;
        }
    const double cond_M = ConditioningChain::cond_res(MtM.data(), ncol);

    // NaN guard: rank-deficient Gram (repeated column -> zero eigenvalue) -> inf, not NaN.
    std::vector<double> Gsing(4, 0.0);  // 2x2 with a zero eigenvalue: [[1,1],[1,1]]
    Gsing[0] = Gsing[1] = Gsing[2] = Gsing[3] = 1.0;
    const double cond_sing = ConditioningChain::cond_res(Gsing.data(), 2);

    const bool ok_c = (max_c_err < 1e-4) && (std::abs(csum - 1.0) < 1e-10);
    const bool ok_cond = (cond_M < cond_F * 1e2) && (cond_M > cond_F * 1e-2);  // ~cond(F), not ^2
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
