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

namespace psi {
namespace reks {

/// True when REKS_DIIS_CHAIN_TRACE is set nonzero; read once, at the first call.
inline bool diis_chain_trace() {
    static const bool v = [] {
        const char* e = std::getenv("REKS_DIIS_CHAIN_TRACE");
        return e && std::atoi(e) != 0;
    }();
    return v;
}

/// True when REKS_DIIS_B1_SELFCHECK is set nonzero; read once, at the first call.
inline bool diis_b1_selfcheck_enabled() {
    static const bool v = [] {
        const char* e = std::getenv("REKS_DIIS_B1_SELFCHECK");
        return e && std::atoi(e) != 0;
    }();
    return v;
}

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
    DiisCore(int max_vectors, double e_max) : max_vectors_(max_vectors), e_max_(e_max) {}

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
    /// default-constructed payload (no extrapolation) when n < 2, max|e| > e_max_, the chain
    /// leaves < 2 survivors, or ladder rung (c) fires.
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

        if (static_cast<int>(sys.survivors.size()) < 2) {
            if (diis_chain_trace())
                outfile->Printf("  [%s-CHAIN] n=%d path=PLAIN condE=%.6e condG=%.6e surv=%d\n",
                                tag, n, sys.cond_before, sys.cond_gram,
                                static_cast<int>(sys.survivors.size()));
            return Ret{};
        }

        std::vector<double> c(n, 0.0);
        double c_norm_sq = 0.0;
        bool over_guard = false;
        if (!sys.engaged) {
            const bool solved = bordered_B(c, c_norm_sq);

            // Bypass is trusted only if DGESV solves the system and |c|^2 <= coeff_norm_max;
            // cond(E) <= kappa_bypass alone does not bound |c|.
            if (!solved || c_norm_sq > chain.coeff_norm_max()) {
                const char* why = solved ? "LENGTH" : "SINGULAR";
                const double c2_bypass = c_norm_sq;
                ConditionedSystem esys = chain.apply_engaged(view);
                if (static_cast<int>(esys.survivors.size()) < 2) {
                    if (diis_chain_trace())
                        outfile->Printf("  [%s-CHAIN] n=%d path=%s-COLLAPSE condE=%.6e "
                                        "condG=%.6e\n",
                                        tag, n, why, esys.cond_before, esys.cond_gram);
                    return Ret{};
                }
                auto re = constrained_lstsq_svd(esys.survivors, esys.weights, esys.tikhonov_delta,
                                                chain.svd_rcond());
                std::fill(c.begin(), c.end(), 0.0);
                for (size_t a = 0; a < esys.survivors.size(); ++a)
                    c[esys.survivors[a]] = re.first[a];
                c_norm_sq = re.second;
                sys = std::move(esys);
                if (diis_chain_trace()) {
                    // Singular carries no |c|^2 to report: c is all-zero, not a measured norm.
                    if (solved)
                        outfile->Printf("  [%s-CHAIN] n=%d path=%s-FILTER condE=%.6e condG=%.6e "
                                        "c2 %.6e->%.6e surv=%d\n",
                                        tag, n, why, sys.cond_before, sys.cond_gram, c2_bypass,
                                        c_norm_sq, static_cast<int>(sys.survivors.size()));
                    else
                        outfile->Printf("  [%s-CHAIN] n=%d path=%s-FILTER condE=%.6e condG=%.6e "
                                        "c2=%.6e surv=%d\n",
                                        tag, n, why, sys.cond_before, sys.cond_gram, c_norm_sq,
                                        static_cast<int>(sys.survivors.size()));
                }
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
                const long drop_seq = seq[surv[drop]];
                surv.erase(surv.begin() + drop);
                wts.erase(wts.begin() + drop);
                auto re = constrained_lstsq_svd(surv, wts, sys.tikhonov_delta, chain.svd_rcond());
                std::fill(c.begin(), c.end(), 0.0);
                for (size_t a = 0; a < surv.size(); ++a) c[surv[a]] = re.first[a];
                c_norm_sq = re.second;
                if (diis_chain_trace())
                    outfile->Printf("  [%s-CHAIN] n=%d path=LADDER drop_seq=%ld surv=%d "
                                    "c2=%.6e\n",
                                    tag, n, drop_seq, static_cast<int>(surv.size()), c_norm_sq);
            }
            if (c_norm_sq > chain.coeff_norm_max()) {
                // Rung (c): no over-long solution is ever accepted -- raw base map this iteration.
                if (diis_chain_trace())
                    outfile->Printf("  [%s-CHAIN] n=%d path=LADDER-BASE condE=%.6e condG=%.6e "
                                    "c2=%.6e surv=%d\n",
                                    tag, n, sys.cond_before, sys.cond_gram, c_norm_sq,
                                    static_cast<int>(surv.size()));
                return Ret{};
            }
            sys.survivors = std::move(surv);
            sys.weights = std::move(wts);
        }

        if (diis_chain_trace())
            outfile->Printf("  [%s-CHAIN] n=%d path=%s condE=%.6e condG=%.6e surv=%d c2=%.6e\n",
                            tag, n, sys.engaged ? "ENGAGED" : "BYPASS", sys.cond_before,
                            sys.cond_gram, static_cast<int>(sys.survivors.size()), c_norm_sq);

        last_c_norm_sq_ = c_norm_sq;
        for (int i = 0; i < n; ++i) hist_[i].q = c[i];
        return combine(c);
    }

   private:
    static void run_b1_selfcheck_once() {
        static const bool done = [] { return diis_b1_spec_selfcheck(); }();
        (void)done;
    }

    struct Slot {
        std::vector<double> error;
        double q = 0.0;  ///< coefficient from the last extrapolate(), 0 until then
        long   seq = 0;  ///< store order (larger = newer); not the slot order once eviction starts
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

/// Bordered-solve contract self-check: c is sized count() on every path, and a singular Gram is
/// reported rather than silently returning an unsized c.
///   healthy : n = 2..10 diagonally dominant errors -> solve succeeds, sum_i c_i = 1
///   singular: a bitwise-duplicated error vector makes two Gram rows bitwise equal, so LU
///             subtracts them to exact zeros and DGESV reports an exactly singular factor
///   guard+ladder: a near-collinear synthetic history whose unguarded constrained solution has
///             |c|^2 ~ 1.9e6 stays bounded by coeff_norm_max through the decision-engaged and
///             bypass-LENGTH entries (ladder drops the oldest survivor), the ladder floor falls
///             back to no-extrapolation, and hist_ survives every ladder transiently
///   +inf    : an exactly rank-deficient raw E forces decision cond(E) = +inf -> engaged
inline bool reks_diis_core_bordered_selfcheck() {
    const int es = 12;
    auto make_error = [es](int i) {
        std::vector<double> e(es, 0.0);
        for (int k = 0; k < es; ++k) e[k] = 0.01 * (i + 1) * (k + 1);
        e[i % es] += 1.0 + 0.1 * i;
        return e;
    };

    for (int n = 2; n <= 10; ++n) {
        DiisCore core(n, 1e30);
        for (int i = 0; i < n; ++i) core.store(make_error(i));
        std::vector<double> c;
        double c_norm_sq = -1.0;
        const bool solved = core.bordered_B(c, c_norm_sq);
        if (static_cast<int>(c.size()) != core.count()) return false;
        if (!solved || c_norm_sq < 0.0) return false;
        double sum = 0.0;
        for (double ci : c) sum += ci;
        if (std::abs(sum - 1.0) > 1e-8) return false;
    }

    {
        DiisCore core(4, 1e30);
        std::vector<double> dup(es, 0.0);
        dup[0] = 0.3; dup[1] = -0.2; dup[2] = 0.5;
        std::vector<double> other(es, 0.0);
        other[0] = 0.7; other[1] = 0.1; other[2] = -0.4;
        core.store(dup);
        core.store(other);
        core.store(dup);
        std::vector<double> c;
        double c_norm_sq = -1.0;
        const bool solved = core.bordered_B(c, c_norm_sq);
        if (static_cast<int>(c.size()) != core.count()) return false;
        if (solved) return false;
    }

    // Guard+ladder section: near-collinear synthetic history. Slots (store order):
    //   0: e_old = (1+d) u + mu v   (oldest seq; the affine near-cancellation partner)
    //   1: u                        (cancels e_old only with coefficients of scale 1/d)
    //   2: w                        (orthogonal spectator)
    // Unguarded constrained minimizer: c1 = -d A / mu^2, A = 1/(2 + d^2/mu^2), so
    // |c|^2 ~ 1.9e6; after dropping slot 0 the solution is c = (0.5, 0.5), |c|^2 = 0.5.
    {
        const double d = 1e-3, mu = 1e-4;
        auto make_hist = [es, d, mu](DiisCore& core) {
            std::vector<double> e_old(es, 0.0), eu(es, 0.0), ew(es, 0.0);
            e_old[0] = 1.0 + d;
            e_old[1] = mu;
            eu[0] = 1.0;
            ew[2] = 1.0;
            core.store(e_old);
            core.store(eu);
            core.store(ew);
        };
        DiisConfig cfg;
        cfg.angle_tol = 1e-5;   // keep the mu-separated near-collinear pair
        cfg.svd_rcond = 1e-12;  // no truncation: the guard, not rcond, must bound |c|
        bool combined = false;
        double cnorm = 0.0, csum = 0.0, c_slot0 = 0.0;
        int n_after = 0;
        auto run = [&](double kappa, double guard) {
            DiisConfig rcfg = cfg;
            rcfg.kappa_bypass = kappa;
            rcfg.coeff_norm_max = guard;
            ConditioningChain chain = assemble_conditioning_chain(rcfg);
            DiisCore core(10, 1e30);
            make_hist(core);
            combined = false;
            csum = 0.0;
            c_slot0 = 0.0;
            core.extrapolate(chain, "SELF", [&](const std::vector<double>& c) {
                combined = true;
                for (double ci : c) csum += ci;
                c_slot0 = c[0];
                return 1.0;
            });
            cnorm = core.last_c_norm_sq();
            n_after = core.count();
        };

        // Decision-engaged entry: cond(E) ~ 2e4 > kappa -> engaged solve trips -> ladder (b).
        run(1e2, 1e3);
        if (!combined || n_after != 3) return false;
        if (std::abs(csum - 1.0) > 1e-8) return false;
        if (!(cnorm <= 1e3) || std::abs(cnorm - 0.5) > 1e-6) return false;
        if (c_slot0 != 0.0) return false;  // transiently dropped slot: exact-zero coefficient

        // Bypass LENGTH entry: bordered solve trips -> rung (a) re-solve still over-long ->
        // ladder (b) -> same bounded solution.
        run(1e30, 1e3);
        if (!combined || n_after != 3) return false;
        if (std::abs(csum - 1.0) > 1e-8) return false;
        if (!(cnorm <= 1e3) || std::abs(cnorm - 0.5) > 1e-6) return false;
        if (c_slot0 != 0.0) return false;

        // Ladder floor: guard below the m = 2 minimum |c|^2 = 0.5 -> rung (c), no extrapolation,
        // history intact.
        run(1e2, 0.4);
        if (combined || n_after != 3) return false;
    }

    // Singular route: an exactly rank-deficient raw E (zero column) forces decision
    // cond(E) = +inf -> engaged, irrespective of kappa_bypass.
    {
        const int n = 2, esz = 4;
        std::vector<double> E(static_cast<size_t>(n) * esz, 0.0);
        E[0] = 0.3;
        E[1] = -0.2;
        E[2] = 0.5;  // row 0 nonzero; row 1 all zero
        std::vector<long> seq = {0, 1};
        std::vector<double> G(static_cast<size_t>(n) * n, 0.0);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double dot = 0.0;
                for (int k = 0; k < esz; ++k) dot += E[i * esz + k] * E[j * esz + k];
                G[static_cast<size_t>(i) * n + j] = dot;
            }
        DiisView view{n, esz, E.data(), seq.data(), G.data()};
        ConditioningChain chain = assemble_conditioning_chain(DiisConfig{});
        ConditionedSystem sys = chain.apply(view);
        if (!sys.engaged) return false;
        if (!std::isinf(sys.cond_before) || std::isnan(sys.cond_before)) return false;
    }

    return true;
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_CORE_H
