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

/// GVB-DIIS Newton step, in four stages:
///   1 curvature   CurvatureProvider::prepare  -> per-block tables of H_ii
///   2 assembly    assemble_B                  -> B = -H/2 + gamma (+ ipr)
///   3 denominator DenominatorPolicy::shape    -> denom = -max(|B|, B_floor)
///   4 raw step    raw_step                    -> A / denom
///
/// Sign convention: tables hold the TRUE curvature H_ii (positive = stable
/// direction); B = -H/2 is applied in stage 2.

/// Storage index layout, identical in both engines:
///   AA  i<j running pair counter, i outer:  idx = i*n_act - i*(i+1)/2 + (j-i-1)
///   CA  c*n_act + k
///   CV  c*n_virt + (v - first_virt)
///   AV  k*n_virt + (v - first_virt)
/// Occupations index LOCAL active slots (m.alpha[i]); Fock diagonals and F_gen
/// index GLOBAL MOs (Fdiag_a[ai], Fgen[ai][aj]).
enum class Block { AA, CA, CV, AV };

/// Pure-curvature inputs: excludes the additive corrections (gamma, ipr)
/// assembled in stage 2.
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

/// Stage 1. prepare() batch-fills all four block tables once per iteration;
/// accessors are plain O(1) table reads.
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
/// model.
///
///   H_aa[idx]  = 2 sum_L C_L [ (na_i-na_j)(Fa[ai]-Fa[aj]) + (nb_i-nb_j)(Fb[ai]-Fb[aj]) ]
///   H_ca[idx]  = 2 sum_L C_L [ (1-na_k)(Fa[c]-Fa[a])      + (1-nb_k)(Fb[c]-Fb[a])      ]
///   H_cv[idx]  = 2 sum_L C_L [ (Fa[c]-Fa[v])              + (Fb[c]-Fb[v])              ]
///   H_av[idx]  = 2 sum_L C_L [ na_k(Fa[a]-Fa[v])          + nb_k(Fb[a]-Fb[v])          ]
///
/// Accumulation order is a bit-identity contract: microstate-outer, block-inner.
/// Reordering changes floating-point results.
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

/// Stage 2 corrections, refreshed once per iteration. gamma_aa/gamma_ca may be
/// null (no correction supplied); ipr_diag_aa is always length n_rot, zero-filled
/// when IPR is off.
struct BAssemblyInputs {
    const std::vector<double>* gamma_aa = nullptr;
    const std::vector<double>* gamma_ca = nullptr;
    const std::vector<double>* ipr_diag_aa = nullptr;
};

/// Stage 2. B = -H/2 plus the per-pair additive corrections.
/// Association is left-to-right, ((B_1e + gamma) + ipr): a bit-identity contract.
/// IPR enters as -H_ipr/2 to match the B = -H_total/2 convention.
inline double assemble_B(Block b, int idx, double H_diag, const BAssemblyInputs& corr) {
    const double B_1e = -H_diag / 2.0;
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

/// Stage 3. Sole owner of the Newton-denominator floor.
///
///   denom = -max(|B|, B_floor)
///
/// The -|B| form keeps the Newton direction correct for either sign of B; the
/// floor bounds the step where the composite curvature model collapses.
/// floor() exposes B_floor unchanged so other adjudication logic reads the
/// same threshold instead of re-deriving one that could drift from it.
class DenominatorPolicy {
   public:
    DenominatorPolicy() = default;
    explicit DenominatorPolicy(const DiisConfig& cfg) : b_floor_(cfg.B_floor) {}

    double shape(double B) const { return -std::max(std::abs(B), b_floor_); }
    bool clamped(double B) const { return std::abs(B) < b_floor_; }
    double floor() const { return b_floor_; }

   private:
    double b_floor_ = DiisConfig{}.B_floor;
};

/// Stage 4. Last shared arithmetic; everything past this point is engine-owned.
inline double raw_step(double A, double denom) { return A / denom; }

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_STEP_H
