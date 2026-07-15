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

#ifndef REKS_DIIS_CORE_H
#define REKS_DIIS_CORE_H

#include "reks_math.h"
#include "reks_diis_policies.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <vector>
#include <utility>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>

namespace psi {
namespace reks {

/// Per-solve conditioning telemetry: env REKS_DIIS_CHAIN_TRACE != 0 prints a bypass/engaged line
/// per solve (measurement of the bypass/engaged partition), independent of the debug level.
inline bool diis_chain_trace() {
    static const bool v = [] {
        const char* e = std::getenv("REKS_DIIS_CHAIN_TRACE");
        return e && std::atoi(e) != 0;
    }();
    return v;
}

/// B1-SPEC self-check gate: env REKS_DIIS_B1_SELFCHECK != 0 runs the synthetic ill-conditioned
/// check once at the first chain solve.
inline bool diis_b1_selfcheck_enabled() {
    static const bool v = [] {
        const char* e = std::getenv("REKS_DIIS_B1_SELFCHECK");
        return e && std::atoi(e) != 0;
    }();
    return v;
}

/// @class DiisCore
/// @brief Payload-agnostic DIIS history + solve core shared by the CFM and ORBITAL engines.
///
/// Owns ONLY the error vector, store sequence, and coefficient per slot (NO payload -- the
/// payload SharedMatrix/kappa vector stays adapter-owned, keyed by the same physical slot and
/// evicted in lockstep with the {wrote,evicted} StoreResult). Provides the store ring buffer
/// (smallest-|q| eviction), the v22-order error Gram, the full-Gram bordered-B solve, and the
/// Axis-A ConditioningChain solve + combine-dispatch.
class DiisCore {
   public:
    /// Physical slots touched by the last store(): wrote = written slot; evicted = -1 unless a
    /// slot was overwritten (ring full), in which case evicted == wrote (in-place overwrite).
    struct StoreResult {
        int wrote = -1;
        int evicted = -1;
    };

    DiisCore() = default;
    DiisCore(int max_vectors, double e_max) : max_vectors_(max_vectors), e_max_(e_max) {}

    /// Append the error vector to the ring. Computes last_max_error_ and assigns a monotone
    /// sequence. When full, overwrites the smallest-|q| slot. Returns wrote/evicted slots so
    /// the adapter mirrors its payload.
    StoreResult store(const std::vector<double>& error) {
        last_max_error_ = 0.0;
        for (double e : error) {
            double ae = std::abs(e);
            if (ae > last_max_error_) last_max_error_ = ae;
        }
        err_size_ = static_cast<int>(error.size());

        Slot slot;
        slot.error = error;
        slot.q = 0.0;
        slot.seq = seq_counter_++;

        StoreResult sr;
        if (static_cast<int>(hist_.size()) < max_vectors_) {
            hist_.push_back(std::move(slot));
            sr.wrote = static_cast<int>(hist_.size()) - 1;
            sr.evicted = -1;
        } else {
            int min_idx = 0;
            double min_q = std::abs(hist_[0].q);
            for (int i = 1; i < static_cast<int>(hist_.size()); ++i) {
                double qi = std::abs(hist_[i].q);
                if (qi < min_q) {
                    min_q = qi;
                    min_idx = i;
                }
            }
            hist_[min_idx] = std::move(slot);
            sr.wrote = min_idx;
            sr.evicted = min_idx;
        }
        last_store_idx_ = sr.wrote;
        return sr;
    }

    /// Erase the most recently stored slot (target of the last store()). Returns the erased
    /// physical slot so the adapter mirrors its payload; -1 if nothing was tracked.
    int drop_newest() {
        int dropped = -1;
        if (last_store_idx_ >= 0 && last_store_idx_ < static_cast<int>(hist_.size())) {
            hist_.erase(hist_.begin() + last_store_idx_);
            dropped = last_store_idx_;
        }
        last_store_idx_ = -1;
        return dropped;
    }

    void reset() {
        hist_.clear();
        last_max_error_ = 0.0;
        last_c_norm_sq_ = 0.0;
        last_store_idx_ = -1;
    }

    int    count() const { return static_cast<int>(hist_.size()); }
    int    err_size() const { return err_size_; }
    double last_max_error() const { return last_max_error_; }
    double last_c_norm_sq() const { return last_c_norm_sq_; }

    std::vector<double> last_coefficients() const {
        std::vector<double> q;
        q.reserve(hist_.size());
        for (const auto& s : hist_) q.push_back(s.q);
        return q;
    }

    /// Full error-Gram G_ij = <e_i, e_j> (v22 accumulation order; bit-identical).
    std::vector<double> build_gram() const {
        const int n = count();
        const int es = err_size_;
        std::vector<double> G(static_cast<size_t>(n) * n, 0.0);
        for (int i = 0; i < n; ++i)
            for (int j = i; j < n; ++j) {
                double dot = 0.0;
                for (int k = 0; k < es; ++k) dot += hist_[i].error[k] * hist_[j].error[k];
                G[static_cast<size_t>(i) * n + j] = dot;
                G[static_cast<size_t>(j) * n + i] = dot;
            }
        return G;
    }

    /// Full-Gram bordered-B coefficients over all live slots (bypass path, Stage 3+).
    std::pair<std::vector<double>, double> bordered_B() const {
        std::vector<double> G = build_gram();
        std::vector<double> c;
        double c_norm_sq = 0.0;
        diis_bordered_coefficients(G.data(), count(), c, c_norm_sq);
        return {std::move(c), c_norm_sq};
    }

    /// Engaged solve: constrained least squares by null-space elimination on the survivor
    /// residual matrix F (SVD via C_DGELSS -> conditions on cond(F), not cond(F)^2). Returns the
    /// survivor-indexed coefficients (size = survivors.size()) and |c|^2.
    std::pair<std::vector<double>, double> constrained_lstsq_svd(
        const std::vector<int>& survivors, const std::vector<double>& weights,
        double tikhonov_delta, double svd_rcond) const {
        const int m = static_cast<int>(survivors.size());
        const int es = err_size_;
        std::vector<double> Fcol(static_cast<size_t>(m) * es);  // column-major, col a = survivor a
        int anchor = 0;
        long best_seq = (m > 0) ? hist_[survivors[0]].seq : 0;
        for (int a = 0; a < m; ++a) {
            const auto& e = hist_[survivors[a]].error;
            std::copy(e.begin(), e.end(), Fcol.begin() + static_cast<size_t>(a) * es);
            if (hist_[survivors[a]].seq > best_seq) {
                best_seq = hist_[survivors[a]].seq;
                anchor = a;
            }
        }
        std::vector<double> c;
        double c_norm_sq = 0.0;
        diis_constrained_lstsq_svd(Fcol.data(), es, m, weights.data(), anchor, tikhonov_delta,
                                   svd_rcond, c, c_norm_sq);
        return {std::move(c), c_norm_sq};
    }

    /// Solve through the Axis-A ConditioningChain, then dispatch the adapter-supplied combine.
    /// Healthy Gram (cond(F) <= kappa_bypass) BYPASSES to the full-Gram bordered_B (bit-identical
    /// to the bare v22 solve); an ill-conditioned Gram takes the SVD-on-F engaged solve. The
    /// scattered size-n coefficient vector is uniform across both paths, so combine never sees
    /// which path produced it. Returns a default-constructed payload (null/empty) when there are
    /// < 2 vectors, the error is outside the radius, or the angle filter collapses to a plain step.
    template <class CombineFn>
    auto extrapolate(const ConditioningChain& chain, const char* tag, CombineFn&& combine)
        -> decltype(combine(std::declval<const std::vector<double>&>())) {
        using Ret = decltype(combine(std::declval<const std::vector<double>&>()));
        if (diis_b1_selfcheck_enabled()) run_b1_selfcheck_once();

        const int n = count();
        if (n < 2) return Ret{};
        if (last_max_error_ > e_max_) return Ret{};

        const int es = err_size_;
        std::vector<double> G = build_gram();
        std::vector<long> seq(n);
        std::vector<double> E(static_cast<size_t>(n) * es);
        for (int i = 0; i < n; ++i) {
            seq[i] = hist_[i].seq;
            std::copy(hist_[i].error.begin(), hist_[i].error.end(),
                      E.begin() + static_cast<size_t>(i) * es);
        }

        DiisView view{n, es, E.data(), seq.data(), G.data()};
        ConditionedSystem sys = chain.apply(view);

        if (static_cast<int>(sys.survivors.size()) < 2) {  // angle filter collapsed -> plain step
            if (diis_chain_trace())
                outfile->Printf("  [%s-CHAIN] n=%d path=PLAIN condF=%.6e surv=%d\n", tag, n,
                                sys.cond_before, static_cast<int>(sys.survivors.size()));
            return Ret{};
        }

        std::vector<double> c(n, 0.0);
        double c_norm_sq = 0.0;
        if (!sys.engaged) {  // BYPASS: exact full-Gram bordered_B (bit-identical to v22)
            auto rb = bordered_B();
            c = std::move(rb.first);
            c_norm_sq = rb.second;

            // Pollock-Rebholz length criterion (Thm 3.1): a bypassed near-collinear Gram can return
            // an unbounded coefficient norm at healthy-looking cond(F). When |c|^2 exceeds the
            // bound, re-condition on the engaged angle-filter + SVD-on-F path -- the pruned
            // near-parallel set bounds |c| independent of cond(F). Inert while |c|^2 stays within
            // the bound (bit-identical bypass preserved).
            if (c_norm_sq > chain.coeff_norm_max()) {
                const double c2_bypass = c_norm_sq;
                ConditionedSystem esys = chain.apply_engaged(view);
                if (static_cast<int>(esys.survivors.size()) < 2) {  // subspace degenerate -> base map
                    if (diis_chain_trace())
                        outfile->Printf("  [%s-CHAIN] n=%d path=LENGTH-COLLAPSE condF=%.6e c2=%.6e\n",
                                        tag, n, esys.cond_before, c2_bypass);
                    return Ret{};
                }
                auto re = constrained_lstsq_svd(esys.survivors, esys.weights, esys.tikhonov_delta,
                                                chain.svd_rcond());
                std::fill(c.begin(), c.end(), 0.0);
                for (size_t a = 0; a < esys.survivors.size(); ++a) c[esys.survivors[a]] = re.first[a];
                c_norm_sq = re.second;
                sys = std::move(esys);
                if (diis_chain_trace())
                    outfile->Printf("  [%s-CHAIN] n=%d path=LENGTH-FILTER condF=%.6e c2 %.6e->%.6e "
                                    "surv=%d\n",
                                    tag, n, sys.cond_before, c2_bypass, c_norm_sq,
                                    static_cast<int>(sys.survivors.size()));
            }
        } else {             // ENGAGED: SVD-on-F, scatter survivor coeffs to full size-n
            auto re = constrained_lstsq_svd(sys.survivors, sys.weights, sys.tikhonov_delta,
                                            chain.svd_rcond());
            for (size_t a = 0; a < sys.survivors.size(); ++a) c[sys.survivors[a]] = re.first[a];
            c_norm_sq = re.second;
        }

        if (diis_chain_trace())
            outfile->Printf("  [%s-CHAIN] n=%d path=%s condF=%.6e surv=%d c2=%.6e\n", tag, n,
                            sys.engaged ? "ENGAGED" : "BYPASS", sys.cond_before,
                            static_cast<int>(sys.survivors.size()), c_norm_sq);

        last_c_norm_sq_ = c_norm_sq;
        for (int i = 0; i < n; ++i) hist_[i].q = c[i];
        return combine(c);
    }

   private:
    /// One-shot B1-SPEC self-check when REKS_DIIS_B1_SELFCHECK is set.
    static void run_b1_selfcheck_once() {
        static const bool done = [] { return diis_b1_spec_selfcheck(); }();
        (void)done;
    }

    struct Slot {
        std::vector<double> error;
        double q = 0.0;
        long   seq = 0;  ///< monotone store sequence (larger = newer); survives min-|q| eviction
    };

    int    max_vectors_ = 10;
    double e_max_ = 1e10;
    std::vector<Slot> hist_;
    long   seq_counter_ = 0;
    int    last_store_idx_ = -1;
    int    err_size_ = 0;
    double last_max_error_ = 0.0;
    double last_c_norm_sq_ = 0.0;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_CORE_H
