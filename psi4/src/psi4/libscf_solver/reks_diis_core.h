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

#include <vector>
#include <utility>
#include <cmath>
#include <cstddef>

namespace psi {
namespace reks {

/// @class DiisCore
/// @brief Payload-agnostic DIIS history and solve core.
///
/// Owns only the error vector, store sequence, and coefficient per slot. The payload is
/// owner-held, keyed by the same physical slot.
class DiisCore {
   public:
    /// Physical (not survivor-local) index written by the last store().
    struct StoreResult {
        int wrote = -1;
    };

    DiisCore() = default;
    explicit DiisCore(int max_vectors) : max_vectors_(max_vectors) {}

    /// Appends error to the ring, setting last_max_error_ = max_k |error[k]|. Once the ring holds
    /// max_vectors_ entries, overwrites the smallest-|q| slot. Precondition: every stored error
    /// has the same length; err_size_ is taken from the last store and indexes every slot.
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
        }
        last_store_idx_ = sr.wrote;
        return sr;
    }

    /// Erases the slot written by the last store(), shifting the slots above it down. Returns the
    /// erased index, or -1 if no store is tracked.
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
    double last_max_error() const { return last_max_error_; }
    double last_c_norm_sq() const { return last_c_norm_sq_; }

    std::vector<double> last_coefficients() const {
        std::vector<double> q;
        q.reserve(hist_.size());
        for (const auto& s : hist_) q.push_back(s.q);
        return q;
    }

    /// Full error-Gram G_ij = <e_i, e_j>; the accumulation order is fixed (bit-reproducibility).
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

    /// Bordered-B coefficients over all live slots, unpruned. False on a singular system.
    ///   min_c c^T G c  s.t.  1^T c = 1,  G = build_gram(); solved as the bordered
    ///   linear system in diis_bordered_coefficients (reks_math.h).
    bool bordered_B(std::vector<double>& c, double& c_norm_sq) const {
        const std::vector<double> G = build_gram();
        return diis_bordered_coefficients(G.data(), count(), c, c_norm_sq);
    }

    /// Constrained least squares over the survivor slots: their error vectors form the columns of
    /// the residual matrix F, anchored on the newest-seq survivor. Returns c indexed by survivor
    /// (size survivors.size()) and |c|^2.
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

    /// Solves for the coefficients through the ConditioningChain, then returns combine(c).
    ///   decision cond(E) <= kappa_bypass -> BYPASS: bordered_B over all slots, bit-identical to
    ///                                       the bare bordered solve.
    ///   otherwise                        -> ENGAGED: constrained_lstsq_svd on the survivors.
    /// The |c|^2 <= coeff_norm_max guard applies to EVERY solve. On a trip the ladder escalates,
    /// each rung strictly reducing the survivor set:
    ///   (a) engaged re-solve (angle-filter survivor pruning + ridge when configured) --
    ///       entered from a bypass trip; a solve that was already engaged skips to (b), a
    ///       repeat would be identical;
    ///   (b) transient removal of the oldest-seq SURVIVOR + re-solve, repeating down to m = 2
    ///       (hist_ is never modified);
    ///   (c) raw base map for this iteration (no extrapolation).
    /// A singular bypassed solve escalates through the same ladder from (a).
    /// c is size-n and slot-indexed on both paths, 0 on the slots the chain pruned. Returns a
    /// default-constructed payload (no extrapolation) when n < 2, the chain leaves < 2
    /// survivors, or ladder rung (c) fires.
    template <class CombineFn>
    auto extrapolate(const ConditioningChain& chain, CombineFn&& combine)
        -> decltype(combine(std::declval<const std::vector<double>&>())) {
        using Ret = decltype(combine(std::declval<const std::vector<double>&>()));

        const int n = count();
        if (n < 2) return Ret{};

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

        if (static_cast<int>(sys.survivors.size()) < 2) return Ret{};

        std::vector<double> c(n, 0.0);
        double c_norm_sq = 0.0;
        bool over_guard = false;
        if (!sys.engaged) {
            const bool solved = bordered_B(c, c_norm_sq);

            // Bypass is trusted only if DGESV solves the system and |c|^2 <= coeff_norm_max;
            // cond(E) <= kappa_bypass alone does not bound |c|.
            if (!solved || c_norm_sq > chain.coeff_norm_max()) {
                ConditionedSystem esys = chain.apply_engaged(view);
                if (static_cast<int>(esys.survivors.size()) < 2) return Ret{};
                auto re = constrained_lstsq_svd(esys.survivors, esys.weights, esys.tikhonov_delta,
                                                chain.svd_rcond());
                std::fill(c.begin(), c.end(), 0.0);
                for (size_t a = 0; a < esys.survivors.size(); ++a)
                    c[esys.survivors[a]] = re.first[a];
                c_norm_sq = re.second;
                sys = std::move(esys);
                over_guard = (c_norm_sq > chain.coeff_norm_max());
            }
        } else {
            // This engaged solve already is rung (a); a guard trip below enters the ladder at (b).
            auto re = constrained_lstsq_svd(sys.survivors, sys.weights, sys.tikhonov_delta,
                                            chain.svd_rcond());
            for (size_t a = 0; a < sys.survivors.size(); ++a) c[sys.survivors[a]] = re.first[a];
            c_norm_sq = re.second;
            over_guard = (c_norm_sq > chain.coeff_norm_max());
        }

        // Rung (b): transiently drop the oldest-seq survivor and re-solve, down to m = 2. The
        // drops are per-solve only -- hist_ keeps every slot.
        if (over_guard) {
            std::vector<int> surv = sys.survivors;
            std::vector<double> wts = sys.weights;
            while (c_norm_sq > chain.coeff_norm_max() && static_cast<int>(surv.size()) > 2) {
                int drop = 0;
                for (int a = 1; a < static_cast<int>(surv.size()); ++a)
                    if (seq[surv[a]] < seq[surv[drop]]) drop = a;
                surv.erase(surv.begin() + drop);
                wts.erase(wts.begin() + drop);
                auto re = constrained_lstsq_svd(surv, wts, sys.tikhonov_delta, chain.svd_rcond());
                std::fill(c.begin(), c.end(), 0.0);
                for (size_t a = 0; a < surv.size(); ++a) c[surv[a]] = re.first[a];
                c_norm_sq = re.second;
            }
            if (c_norm_sq > chain.coeff_norm_max()) {
                // Rung (c): no over-long solution is ever accepted -- raw base map this iteration.
                return Ret{};
            }
        }

        last_c_norm_sq_ = c_norm_sq;
        for (int i = 0; i < n; ++i) hist_[i].q = c[i];
        return combine(c);
    }

   private:
    struct Slot {
        std::vector<double> error;
        double q = 0.0;  ///< coefficient from the last extrapolate(), 0 until then
        long   seq = 0;  ///< store order (larger = newer); not the slot order once eviction starts
    };

    int    max_vectors_ = 10;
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
