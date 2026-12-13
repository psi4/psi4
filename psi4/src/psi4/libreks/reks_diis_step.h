/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#ifndef REKS_DIIS_STEP_H
#define REKS_DIIS_STEP_H

#include "reks_cassette.h"
#include "reks_diis_config.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace psi {
namespace reks {

/// GVB-DIIS Newton step: h = -H_ii tables (CurvatureProvider), B = -h/2 + gamma (assemble_B),
/// denom = -max(|B|, B_floor) (DenominatorPolicy), step = A / denom (raw_step).

/// Index: AA i n_act - i(i+1)/2 + (j-i-1), CA c n_act + k, CV c n_virt + v', AV k n_virt + v', v' = v - first_virt;
/// occupations by local active slot, Fock diagonals by global MO.
enum class Block { AA, CA, CV, AV };

/// fn(idx, active[i], active[j]) over the active pairs i < j, idx in AA order.
template <class Fn>
inline void for_each_active_pair(const std::vector<int>& active, Fn&& fn) {
    const int n_act = static_cast<int>(active.size());
    int idx = 0;
    for (int i = 0; i < n_act; ++i)
        for (int j = i + 1; j < n_act; ++j) fn(idx++, active[i], active[j]);
}

/// Non-redundant rotations (p, q), p < q, over core [0, Ncore), the active MOs and virtual [first_virt, nmo),
/// first_virt = last active MO + 1.
struct RotationSpace {
    RotationSpace(const std::vector<int>& active_mo, int n_core, int n_mo)
        : active(active_mo),
          Ncore(n_core),
          nmo(n_mo),
          n_act(static_cast<int>(active_mo.size())),
          first_virt(n_act > 0 ? active_mo.back() + 1 : n_core),
          n_virt(n_mo - first_virt) {}

    const std::vector<int>& active;
    int Ncore, nmo, n_act, first_virt, n_virt;

    /// fn(idx, p, q) over the rotations of block b in their index order.
    template <class Fn>
    void for_each(Block b, Fn&& fn) const {
        switch (b) {
            case Block::AA:
                for_each_active_pair(active, fn);
                break;
            case Block::CA:
                for (int c = 0; c < Ncore; ++c)
                    for (int k = 0; k < n_act; ++k) fn(c * n_act + k, c, active[k]);
                break;
            case Block::CV:
                for (int c = 0; c < Ncore; ++c)
                    for (int v = first_virt; v < nmo; ++v) fn(c * n_virt + (v - first_virt), c, v);
                break;
            case Block::AV:
                for (int k = 0; k < n_act; ++k)
                    for (int v = first_virt; v < nmo; ++v) fn(k * n_virt + (v - first_virt), active[k], v);
                break;
        }
    }
};

/// A_pq = F_gen[q][p] - F_gen[p][q]; virtual rows of F_gen are zero, so A_pq = -F_gen[p][q] in CV, AV.
inline double rotation_force(Block b, double* const* F_gen, int p, int q) {
    return (b == Block::CV || b == Block::AV) ? -F_gen[p][q] : F_gen[q][p] - F_gen[p][q];
}

/// Pure-curvature inputs: excludes the additive gamma correction added in assemble_B.
struct CurvatureInputs {
    const std::vector<std::vector<double>>* F_MO_diag_a_L = nullptr;
    const std::vector<std::vector<double>>* F_MO_diag_b_L = nullptr;
    const std::vector<double>* C_L = nullptr;
    const studio::Cassette* sa_cassette = nullptr;
    const RotationSpace* rs = nullptr;
};

/// prepare() batch-fills all four block tables once per iteration; h() is a plain O(1) table read.
class CurvatureProvider {
   public:
    virtual ~CurvatureProvider() = default;

    /// Deterministic; must leave the four tables sized for the block layouts.
    virtual void prepare(const CurvatureInputs& in) = 0;

    double h(Block b, int idx) const {
        switch (b) {
            case Block::AA: return h_aa_[idx];
            case Block::CA: return h_ca_[idx];
            case Block::CV: return h_cv_[idx];
            default:        return h_av_[idx];
        }
    }

   protected:
    std::vector<double> h_aa_, h_ca_, h_cv_, h_av_;
};

/// h_pq = 2 sum_L C_L sum_s w_s (F_s[p] - F_s[q]), w_s = n_i - n_j (aa), 1 - n_k (ca), 1 (cv), n_k (av), via
/// T = 2 sum_L C_L (Fa + Fb), Q_k with w = 1 - n_k, R_k = T - Q_k: h_cv = T[c] - T[v], h_ca = Q_k[c] - Q_k[a_k].
class Composite1eProvider final : public CurvatureProvider {
   public:
    void prepare(const CurvatureInputs& in) override {
        const int n_act = in.rs->n_act;
        const int Ncore = in.rs->Ncore;
        const int nmo = in.rs->nmo;
        const int first_virt = in.rs->first_virt;
        const int n_virt = in.rs->n_virt;
        const auto& C_L = *in.C_L;
        const auto& sa_cassette = *in.sa_cassette;
        const auto& active_mo_indices = in.rs->active;

        h_aa_.assign(n_act * (n_act - 1) / 2, 0.0);
        h_ca_.assign(Ncore * n_act, 0.0);
        h_cv_.assign(Ncore * n_virt, 0.0);
        h_av_.assign(n_act * n_virt, 0.0);

        // T over all MOs; Q_k and R_k over the MOs their block reads (core + its own active
        // orbital for Q, virtuals + its own active orbital for R).
        const bool need_T = (Ncore > 0 && n_virt > 0);
        const bool need_Q = (Ncore > 0 && n_act > 0);
        const bool need_R = (n_virt > 0 && n_act > 0);
        std::vector<double> T(need_T ? nmo : 0, 0.0);
        std::vector<double> Q(need_Q ? static_cast<size_t>(n_act) * nmo : 0, 0.0);
        std::vector<double> R(need_R ? static_cast<size_t>(n_act) * nmo : 0, 0.0);

        for (int L : sa_cassette.microstates_active) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            const double* Fdiag_a = (*in.F_MO_diag_a_L)[L].data();
            const double* Fdiag_b = (*in.F_MO_diag_b_L)[L].data();
            const auto& m = sa_cassette.microstate(L);
            const double w = 2.0 * C_L[L];

            int idx_aa = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active_mo_indices[i];
                    int aj = active_mo_indices[j];
                    double d_na = m.alpha[i] - m.alpha[j];
                    double d_nb = m.beta[i] - m.beta[j];
                    double d_ea = Fdiag_a[ai] - Fdiag_a[aj];
                    double d_eb = Fdiag_b[ai] - Fdiag_b[aj];
                    h_aa_[idx_aa] += w * (d_na * d_ea + d_nb * d_eb);
                    ++idx_aa;
                }
            }

            // core (na=nb=1) minus virtual (na=nb=0) occupation diff is 1 on both spins,
            // absorbed into w.
            if (need_T)
                for (int p = 0; p < nmo; ++p) T[p] += w * (Fdiag_a[p] + Fdiag_b[p]);

            for (int k = 0; k < n_act; ++k) {
                const double na_k = m.alpha[k];
                const double nb_k = m.beta[k];
                if (need_Q) {
                    double* Qk = Q.data() + static_cast<size_t>(k) * nmo;
                    const double qa = w * (1.0 - na_k);
                    const double qb = w * (1.0 - nb_k);
                    for (int c = 0; c < Ncore; ++c) Qk[c] += qa * Fdiag_a[c] + qb * Fdiag_b[c];
                    const int a = active_mo_indices[k];
                    Qk[a] += qa * Fdiag_a[a] + qb * Fdiag_b[a];
                }
                if (need_R) {
                    double* Rk = R.data() + static_cast<size_t>(k) * nmo;
                    const double ra = w * na_k;
                    const double rb = w * nb_k;
                    for (int v = first_virt; v < nmo; ++v)
                        Rk[v] += ra * Fdiag_a[v] + rb * Fdiag_b[v];
                    const int a = active_mo_indices[k];
                    Rk[a] += ra * Fdiag_a[a] + rb * Fdiag_b[a];
                }
            }
        }

        for (int c = 0; c < Ncore; ++c)
            for (int k = 0; k < n_act; ++k) {
                const double* Qk = Q.data() + static_cast<size_t>(k) * nmo;
                h_ca_[c * n_act + k] = Qk[c] - Qk[active_mo_indices[k]];
            }

        for (int c = 0; c < Ncore; ++c)
            for (int v = first_virt; v < nmo; ++v)
                h_cv_[c * n_virt + (v - first_virt)] = T[c] - T[v];

        for (int k = 0; k < n_act; ++k) {
            const double* Rk = R.data() + static_cast<size_t>(k) * nmo;
            const double Ra = Rk[active_mo_indices[k]];
            for (int v = first_virt; v < nmo; ++v)
                h_av_[k * n_virt + (v - first_virt)] = Ra - Rk[v];
        }
    }
};

/// Additive B corrections. gamma_aa/gamma_ca may be null (no correction supplied).
struct BAssemblyInputs {
    const std::vector<double>* gamma_aa = nullptr;
    const std::vector<double>* gamma_ca = nullptr;
};

/// B = -h/2 plus the per-pair gamma correction; gamma enters unscaled.
inline double assemble_B(Block b, int idx, double h_diag, const BAssemblyInputs& corr) {
    const double B_1e = -h_diag / 2.0;
    switch (b) {
        case Block::AA: {
            const auto* g = corr.gamma_aa;
            double gamma = (g && idx < static_cast<int>(g->size())) ? (*g)[idx] : 0.0;
            return B_1e + gamma;
        }
        case Block::CA: {
            const auto* g = corr.gamma_ca;
            double gamma = (g && idx < static_cast<int>(g->size())) ? (*g)[idx] : 0.0;
            return B_1e + gamma;
        }
        default:
            return B_1e;
    }
}

/// denom = -max(|B|, B_floor): descent for either sign of B, |denom| >= B_floor.
class DenominatorPolicy {
   public:
    DenominatorPolicy() = default;
    explicit DenominatorPolicy(const DiisConfig& cfg) : b_floor_(cfg.B_floor) {}

    double shape(double B) const { return -std::max(std::abs(B), b_floor_); }
    /// True when shape() returns -b_floor_ instead of -|B| for this B.
    bool clamped(double B) const { return std::abs(B) < b_floor_; }

   private:
    double b_floor_ = DiisConfig{}.B_floor;
};

/// Newton step for one rotation.
inline double raw_step(double A, double denom) { return A / denom; }

/// One rotation of the Newton model: A = rotation_force, h curvature, B = assemble_B, x = raw_step(A, denom(B)).
struct RotationStep {
    double A, h, B, denom, x;
    bool clamped;  ///< denom = -B_floor
};

/// Newton model of one iterate over a RotationSpace: Composite1eProvider curvature, gamma corrections
/// (empty = none), DenominatorPolicy of the config.
class RotationNewton {
   public:
    RotationNewton(const RotationSpace& rs, double* const* F_gen,
                   const std::vector<std::vector<double>>& F_MO_diag_a_L,
                   const std::vector<std::vector<double>>& F_MO_diag_b_L,
                   const std::vector<double>& C_L, const studio::Cassette& sa_cassette,
                   const std::vector<double>& gamma_aa, const std::vector<double>& gamma_ca,
                   const DiisConfig& cfg)
        : F_gen_(F_gen), denom_policy_(cfg) {
        CurvatureInputs cin;
        cin.F_MO_diag_a_L = &F_MO_diag_a_L;
        cin.F_MO_diag_b_L = &F_MO_diag_b_L;
        cin.C_L = &C_L;
        cin.sa_cassette = &sa_cassette;
        cin.rs = &rs;
        curvature_.prepare(cin);
        corr_.gamma_aa = &gamma_aa;
        corr_.gamma_ca = &gamma_ca;
    }

    RotationStep step(Block b, int idx, int p, int q) const {
        RotationStep s;
        s.A = rotation_force(b, F_gen_, p, q);
        s.h = curvature_.h(b, idx);
        s.B = assemble_B(b, idx, s.h, corr_);
        s.denom = denom_policy_.shape(s.B);
        s.clamped = denom_policy_.clamped(s.B);
        s.x = raw_step(s.A, s.denom);
        return s;
    }

   private:
    double* const* F_gen_;
    Composite1eProvider curvature_;
    BAssemblyInputs corr_;
    DenominatorPolicy denom_policy_;
};

/// Per-block Frobenius norms of the orbital gradient.
struct GradientBlocks {
    double aa = 0.0;
    double ca = 0.0;
    double cv = 0.0;
    double av = 0.0;
};

/// |g_orb| over aa, ca, cv, av, g[p,q] = -2 (F_gen[p,q] - F_gen[q,p]) (virtual rows zero); frozen[i<j] drops
/// an aa pair, blocks (optional) gets the per-block norms.
inline double orbital_gradient_norm(double* const* Fg, const std::vector<int>& active_mo_indices,
                                    int Ncore, int nmo, const std::vector<char>& frozen,
                                    GradientBlocks* blocks) {
    const RotationSpace rs(active_mo_indices, Ncore, nmo);
    const int n_frozen = static_cast<int>(frozen.size());
    double norm_sq = 0.0;
    auto block_sq = [&](Block b) {
        double sq = 0.0;
        rs.for_each(b, [&](int idx, int p, int q) {
            if (b == Block::AA && idx < n_frozen && frozen[idx] != 0) return;
            const double g = 2.0 * rotation_force(b, Fg, p, q);
            norm_sq += g * g;
            sq += g * g;
        });
        return sq;
    };
    const double aa_sq = block_sq(Block::AA);
    const double ca_sq = block_sq(Block::CA);
    const double cv_sq = block_sq(Block::CV);
    const double av_sq = block_sq(Block::AV);
    if (blocks) {
        blocks->aa = std::sqrt(aa_sq);
        blocks->ca = std::sqrt(ca_sq);
        blocks->cv = std::sqrt(cv_sq);
        blocks->av = std::sqrt(av_sq);
    }
    return std::sqrt(norm_sq);
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_STEP_H
