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

#ifndef REKS_DIIS_STEP_H
#define REKS_DIIS_STEP_H

#include "reks_cassette.h"
#include "reks_diis_config.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace psi {
namespace reks {

/// GVB-DIIS Newton step for one rotation, built here in this order:
///   CurvatureProvider::prepare  -> per-block tables of h_ii
///   assemble_B                  -> B = -h/2 + gamma (+ ipr)
///   DenominatorPolicy::shape    -> denom = -max(|B|, B_floor)
///   raw_step                    -> A / denom
///
/// Tables hold h_ii = -H_ii, the negated frozen-Fock 1e orbital-Hessian diagonal,
/// so assemble_B yields B_1e = +H_ii/2.

/// Storage index layout, fixed for every Block-indexed table:
///   AA  i<j running pair counter, i outer:  idx = i*n_act - i*(i+1)/2 + (j-i-1)
///   CA  c*n_act + k
///   CV  c*n_virt + (v - first_virt)
///   AV  k*n_virt + (v - first_virt)
/// Occupations index LOCAL active slots (m.alpha[i]); Fock diagonals index
/// GLOBAL MOs (Fdiag_a[ai], Fdiag_b[ai]).
enum class Block { AA, CA, CV, AV };

/// Pure-curvature inputs: excludes the additive corrections (gamma, ipr)
/// added in assemble_B.
struct CurvatureInputs {
    const std::vector<std::vector<double>>* F_MO_diag_a_L = nullptr;
    const std::vector<std::vector<double>>* F_MO_diag_b_L = nullptr;
    const std::vector<double>* C_L = nullptr;
    const studio::Cassette* sa_cassette = nullptr;
    const std::vector<int>* active_mo_indices = nullptr;
    int Ncore = 0;
    int nmo = 0;
    int n_act = 0;
    int first_virt = 0;
    int n_virt = 0;
};

/// prepare() batch-fills all four block tables once per iteration; accessors are
/// plain O(1) table reads.
class CurvatureProvider {
   public:
    virtual ~CurvatureProvider() = default;

    /// Deterministic; must leave the four tables sized for the block layouts.
    virtual void prepare(const CurvatureInputs& in) = 0;

    double aa(int idx) const { return h_aa_[idx]; }
    double ca(int idx) const { return h_ca_[idx]; }
    double cv(int idx) const { return h_cv_[idx]; }
    double av(int idx) const { return h_av_[idx]; }

   protected:
    std::vector<double> h_aa_, h_ca_, h_cv_, h_av_;
};

/// Composite one-electron curvature: the SA-weighted microstate Fock-diagonal
/// model, tabulated in the negated convention h_ii = -H_ii.
///
///   h_aa[idx]  = 2 sum_L C_L [ (na_i-na_j)(Fa[ai]-Fa[aj]) + (nb_i-nb_j)(Fb[ai]-Fb[aj]) ]
///   h_ca[idx]  = 2 sum_L C_L [ (1-na_k)(Fa[c]-Fa[a])      + (1-nb_k)(Fb[c]-Fb[a])      ]
///   h_cv[idx]  = 2 sum_L C_L [ (Fa[c]-Fa[v])              + (Fb[c]-Fb[v])              ]
///   h_av[idx]  = 2 sum_L C_L [ na_k(Fa[a]-Fa[v])          + nb_k(Fb[a]-Fb[v])          ]
///
/// Accumulation order is microstate-outer, block-inner. Reordering changes the
/// floating-point result.
class Composite1eProvider final : public CurvatureProvider {
   public:
    void prepare(const CurvatureInputs& in) override {
        const int n_act = in.n_act;
        const int Ncore = in.Ncore;
        const int nmo = in.nmo;
        const int first_virt = in.first_virt;
        const int n_virt = in.n_virt;
        const auto& C_L = *in.C_L;
        const auto& sa_cassette = *in.sa_cassette;
        const auto& active_mo_indices = *in.active_mo_indices;

        h_aa_.assign(n_act * (n_act - 1) / 2, 0.0);
        h_ca_.assign(Ncore * n_act, 0.0);
        h_cv_.assign(Ncore * n_virt, 0.0);
        h_av_.assign(n_act * n_virt, 0.0);

        for (int L : sa_cassette.microstates_active) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            const double* Fdiag_a = (*in.F_MO_diag_a_L)[L].data();
            const double* Fdiag_b = (*in.F_MO_diag_b_L)[L].data();
            const auto& m = sa_cassette.microstate(L);

            int idx_aa = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active_mo_indices[i];
                    int aj = active_mo_indices[j];
                    int na_i = m.alpha[i];
                    int nb_i = m.beta[i];
                    int na_j = m.alpha[j];
                    int nb_j = m.beta[j];

                    double d_na = na_i - na_j;
                    double d_nb = nb_i - nb_j;
                    double d_ea = Fdiag_a[ai] - Fdiag_a[aj];
                    double d_eb = Fdiag_b[ai] - Fdiag_b[aj];

                    h_aa_[idx_aa] += 2.0 * C_L[L] * (d_na * d_ea + d_nb * d_eb);
                    ++idx_aa;
                }
            }

            int idx_ca = 0;
            for (int c = 0; c < Ncore; ++c) {
                for (int k = 0; k < n_act; ++k) {
                    int a = active_mo_indices[k];
                    int na_k = m.alpha[k];
                    int nb_k = m.beta[k];
                    double d_na = 1 - na_k;
                    double d_nb = 1 - nb_k;
                    double d_ea = Fdiag_a[c] - Fdiag_a[a];
                    double d_eb = Fdiag_b[c] - Fdiag_b[a];
                    h_ca_[idx_ca] += 2.0 * C_L[L] * (d_na * d_ea + d_nb * d_eb);
                    ++idx_ca;
                }
            }

            // c is core (na=nb=1), v is virtual (na=nb=0): the occupation
            // difference d_na = d_nb = 1 folds into the leading 2.0.
            int idx_cv = 0;
            for (int c = 0; c < Ncore; ++c) {
                for (int v = first_virt; v < nmo; ++v) {
                    double d_ea = Fdiag_a[c] - Fdiag_a[v];
                    double d_eb = Fdiag_b[c] - Fdiag_b[v];
                    h_cv_[idx_cv] += 2.0 * C_L[L] * (d_ea + d_eb);
                    ++idx_cv;
                }
            }

            int idx_av = 0;
            for (int k = 0; k < n_act; ++k) {
                int a = active_mo_indices[k];
                int na_k = m.alpha[k];
                int nb_k = m.beta[k];
                for (int v = first_virt; v < nmo; ++v) {
                    double d_ea = Fdiag_a[a] - Fdiag_a[v];
                    double d_eb = Fdiag_b[a] - Fdiag_b[v];
                    h_av_[idx_av] += 2.0 * C_L[L] * (na_k * d_ea + nb_k * d_eb);
                    ++idx_av;
                }
            }
        }
    }
};

/// Additive B corrections. gamma_aa/gamma_ca may be null (no correction
/// supplied); ipr_diag_aa is always length n_rot, zero-filled when IPR is off.
struct BAssemblyInputs {
    const std::vector<double>* gamma_aa = nullptr;
    const std::vector<double>* gamma_ca = nullptr;
    const std::vector<double>* ipr_diag_aa = nullptr;
};

/// B = -h/2 plus the per-pair additive corrections.
/// Association is left-to-right: ((B_1e + gamma) + ipr). Reordering changes the
/// floating-point result. AA adds ipr = -ipr_diag_aa/2; gamma enters unscaled.
inline double assemble_B(Block b, int idx, double h_diag, const BAssemblyInputs& corr) {
    const double B_1e = -h_diag / 2.0;
    switch (b) {
        case Block::AA: {
            const auto* g = corr.gamma_aa;
            const auto* p = corr.ipr_diag_aa;
            double gamma = (g && idx < static_cast<int>(g->size())) ? (*g)[idx] : 0.0;
            double ipr = (p && idx < static_cast<int>(p->size())) ? -0.5 * (*p)[idx] : 0.0;
            return B_1e + gamma + ipr;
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

/// denom = -max(|B|, B_floor).
///
/// -|B| gives a descent direction for either sign of B; B_floor bounds |denom|
/// below. clamped() counts the rotations shaped at the floor.
class DenominatorPolicy {
   public:
    DenominatorPolicy() = default;
    explicit DenominatorPolicy(const DiisConfig& cfg) : b_floor_(cfg.B_floor) {}

    double shape(double B) const { return -std::max(std::abs(B), b_floor_); }
    /// True when |B| is below the floor; counts the rotation as clamped.
    bool clamped(double B) const {
        const bool at_floor = std::abs(B) < b_floor_;
        if (at_floor) ++n_clamped_;
        return at_floor;
    }
    /// Rotations shaped at the floor since this policy was constructed.
    int n_clamped() const { return n_clamped_; }

   private:
    double b_floor_ = DiisConfig{}.B_floor;
    mutable int n_clamped_ = 0;
};

/// Newton step for one rotation.
inline double raw_step(double A, double denom) { return A / denom; }

/// Per-block Frobenius norms and max|g| of the orbital gradient, accumulated beside the
/// running total of orbital_gradient_norm().
struct GradientBlocks {
    double aa = 0.0;
    double ca = 0.0;
    double cv = 0.0;
    double av = 0.0;
    double max_abs = 0.0;
};

/// ||g_orb|| over the aa, ca, cv, av rotation blocks, g[p,q] = -2*(F_gen[p,q]-F_gen[q,p]).
/// F_gen has zero virtual rows, so the virtual blocks collapse to g_cv = -2 F_gen[c,v] and
/// g_av = -2 F_gen[a,v]. frozen flags aa pairs to exclude over the i<j packing and may be
/// shorter than it; empty measures every rotation. A non-null blocks receives the per-block
/// breakdown of the same pass; norm_sq is never re-derived from it.
inline double orbital_gradient_norm(double* const* Fg, const std::vector<int>& active_mo_indices,
                                    int Ncore, int nmo, const std::vector<char>& frozen,
                                    GradientBlocks* blocks) {
    const int n_act = static_cast<int>(active_mo_indices.size());
    const int first_virt = active_mo_indices.back() + 1;
    double norm_sq = 0.0;
    double aa_sq = 0.0, ca_sq = 0.0, cv_sq = 0.0, av_sq = 0.0, g_max = 0.0;

    int rot_idx = 0;
    for (int i = 0; i < n_act; ++i)
        for (int j = i + 1; j < n_act; ++j) {
            const bool is_frozen = rot_idx < static_cast<int>(frozen.size()) && frozen[rot_idx] != 0;
            ++rot_idx;
            if (is_frozen) continue;
            const int ai = active_mo_indices[i], aj = active_mo_indices[j];
            const double g = -2.0 * (Fg[ai][aj] - Fg[aj][ai]);
            norm_sq += g * g;
            aa_sq += g * g;
            g_max = std::max(g_max, std::abs(g));
        }
    for (int c = 0; c < Ncore; ++c)
        for (int ai : active_mo_indices) {
            const double g = -2.0 * (Fg[c][ai] - Fg[ai][c]);
            norm_sq += g * g;
            ca_sq += g * g;
            g_max = std::max(g_max, std::abs(g));
        }
    for (int c = 0; c < Ncore; ++c)
        for (int v = first_virt; v < nmo; ++v) {
            const double g = -2.0 * Fg[c][v];
            norm_sq += g * g;
            cv_sq += g * g;
            g_max = std::max(g_max, std::abs(g));
        }
    for (int ai : active_mo_indices)
        for (int v = first_virt; v < nmo; ++v) {
            const double g = -2.0 * Fg[ai][v];
            norm_sq += g * g;
            av_sq += g * g;
            g_max = std::max(g_max, std::abs(g));
        }
    if (blocks) {
        blocks->aa = std::sqrt(aa_sq);
        blocks->ca = std::sqrt(ca_sq);
        blocks->cv = std::sqrt(cv_sq);
        blocks->av = std::sqrt(av_sq);
        blocks->max_abs = g_max;
    }
    return std::sqrt(norm_sq);
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_STEP_H
