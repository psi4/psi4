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

#include "reks_director.h"

#include "reks_math.h"

#include <algorithm>
#include <cstddef>

namespace psi {
namespace reks {
namespace director {

void compute_weights(const arch::StudioRef&  studio,
                     const arch::Reel&       reel,
                     const arch::Cassette&   program,
                     const arch::SCFExtras&  hs,
                     std::vector<double>&    C_L) {
    const int n_micro_studio = studio.data->n_microstates;
    // Legacy storage adds the HS microstate slot only for n_orb > 2.
    // For REKS(2,2) HS reuses the existing |a,b| microstate (index 3),
    // so legacy n_microstates() == studio.data->n_microstates. For (4,4)+
    // the all-alpha determinant is appended, giving legacy +1. Mirrors
    // REKSGeneratedSpace::REKSGeneratedSpace (reks_active_space.cc:368-377).
    const bool hs_adds_slot =
        hs.hs_active && studio.data->n_active_orbitals > 2;
    const int n_micro_target = n_micro_studio + (hs_adds_slot ? 1 : 0);
    C_L.assign(static_cast<size_t>(n_micro_target), 0.0);

    std::vector<double> C_K(n_micro_studio);
    const int n_K = static_cast<int>(program.K_indices.size());
    for (int i = 0; i < n_K; ++i) {
        const int    K   = program.K_indices[i];
        const double w_K = program.K_weights[i];
        studio.fns->compute_C_L(K, reel.fon_state, C_K);
        for (int L = 0; L < n_micro_studio; ++L) C_L[L] += w_K * C_K[L];
    }
    if (hs.hs_active) {
        // HS overlay: legacy compute_weights_HS emits hs_weight at
        // hs_microstate_L (= n_sa_microstates() - 1). For REKS(2,2) this
        // is inside the Studio microstate range (HS reuses |a,b|); for
        // (4,4)+ it is the appended slot at the end.
        C_L[hs.hs_microstate_L] += hs.hs_weight;
    }
}

void compute_n_target_gradient(const arch::StudioRef&     studio,
                               const arch::Reel&          reel,
                               const arch::Cassette&      program,
                               const std::vector<double>& E_micro,
                               std::vector<double>&       grad) {
    const int n_micro_studio = studio.data->n_microstates;
    const int n_p            = studio.data->n_n_geminals;
    grad.assign(static_cast<size_t>(n_p), 0.0);

    std::vector<double> dC(n_micro_studio), d2C(n_micro_studio);
    std::vector<double> dC_acc(n_micro_studio);
    const int n_K = static_cast<int>(program.K_indices.size());
    for (int p = 0; p < n_p; ++p) {
        std::fill(dC_acc.begin(), dC_acc.end(), 0.0);
        for (int i = 0; i < n_K; ++i) {
            const int    K   = program.K_indices[i];
            const double w_K = program.K_weights[i];
            studio.fns->compute_n_weight_derivs(K, p, reel.fon_state, dC, d2C);
            for (int L = 0; L < n_micro_studio; ++L) dC_acc[L] += w_K * dC[L];
        }
        double g_p = 0.0;
        for (int L = 0; L < n_micro_studio; ++L) g_p += dC_acc[L] * E_micro[L];
        grad[p] = g_p;
    }
    // HS contributes zero to derivatives (HS microstate has no FON dep).
}

void compute_n_target_hessian(const arch::StudioRef&     studio,
                              const arch::Reel&          reel,
                              const arch::Cassette&      program,
                              const std::vector<double>& E_micro,
                              std::vector<double>&       H) {
    const int n_micro_studio = studio.data->n_microstates;
    const int n_p            = studio.data->n_n_geminals;
    H.assign(static_cast<size_t>(n_p) * static_cast<size_t>(n_p), 0.0);

    std::vector<double> dC(n_micro_studio), d2C(n_micro_studio);
    std::vector<double> d2C_acc(n_micro_studio);
    const int n_K = static_cast<int>(program.K_indices.size());

    // Diagonal H[p,p] = sum_L (d2 C_L / dn_p^2) * E_micro[L].
    for (int p = 0; p < n_p; ++p) {
        std::fill(d2C_acc.begin(), d2C_acc.end(), 0.0);
        for (int i = 0; i < n_K; ++i) {
            const int    K   = program.K_indices[i];
            const double w_K = program.K_weights[i];
            studio.fns->compute_n_weight_derivs(K, p, reel.fon_state, dC, d2C);
            for (int L = 0; L < n_micro_studio; ++L) d2C_acc[L] += w_K * d2C[L];
        }
        double H_pp = 0.0;
        for (int L = 0; L < n_micro_studio; ++L) H_pp += d2C_acc[L] * E_micro[L];
        H[p * n_p + p] = H_pp;
    }

    // Off-diagonal H[p,q] from mixed second derivatives.
    std::vector<double> d2C_mix(n_micro_studio);
    for (int p = 0; p < n_p; ++p) {
        for (int q = p + 1; q < n_p; ++q) {
            std::fill(d2C_acc.begin(), d2C_acc.end(), 0.0);
            for (int i = 0; i < n_K; ++i) {
                const int    K   = program.K_indices[i];
                const double w_K = program.K_weights[i];
                studio.fns->compute_n_mixed_weight_derivs(K, p, q,
                                                          reel.fon_state,
                                                          d2C_mix);
                for (int L = 0; L < n_micro_studio; ++L)
                    d2C_acc[L] += w_K * d2C_mix[L];
            }
            double H_pq = 0.0;
            for (int L = 0; L < n_micro_studio; ++L) H_pq += d2C_acc[L] * E_micro[L];
            H[p * n_p + q] = H_pq;
            H[q * n_p + p] = H_pq;
        }
    }
}

double compute_f_eff(const arch::StudioRef&    studio,
                     const arch::Cassette&     program,
                     const arch::SCFExtras&    hs,
                     const arch::FONSnapshot&  fons,
                     int                       orbital_idx) {
    const int n_micro = studio.data->n_microstates;
    const auto* microstates = studio.data->microstates;

    double f_eff = 0.0;
    std::vector<double> C_K(n_micro);
    const int n_K = static_cast<int>(program.K_indices.size());
    for (int i = 0; i < n_K; ++i) {
        const int    K   = program.K_indices[i];
        const double w_K = program.K_weights[i];
        studio.fns->compute_C_L(K, fons, C_K);
        double occ = 0.0;
        for (int L = 0; L < n_micro; ++L) {
            occ += C_K[L] * static_cast<double>(
                       microstates[L].alpha[orbital_idx] +
                       microstates[L].beta[orbital_idx]);
        }
        f_eff += w_K * occ;
    }
    if (hs.hs_active) {
        // HS config is a delta at hs_microstate_L (single high-spin microstate
        // with weight 1). For REKS(2,2)+HS, hs_microstate_L < n_microstates.
        // For (4,4)+ HS the slot is appended beyond studio.data->microstates;
        // that path is not Studio-enabled at this point.
        const int hs_L = hs.hs_microstate_L;
        f_eff += hs.hs_weight * static_cast<double>(
                     microstates[hs_L].alpha[orbital_idx] +
                     microstates[hs_L].beta[orbital_idx]);
    }
    return 0.5 * f_eff;
}

void assemble_F_reks_MO(const arch::StudioRef&             studio,
                        arch::Reel&                        reel,
                        const arch::Cassette&              program,
                        const arch::SCFExtras&             hs,
                        const std::vector<double>&         C_micro,
                        const std::vector<SharedMatrix>&   F_MO_alpha_sa,
                        const std::vector<SharedMatrix>&   F_MO_beta_sa,
                        const std::vector<int>&            active_mo,
                        int                                Ncore,
                        int                                N,
                        SharedMatrix                       F_reks_MO) {
    F_reks_MO->zero();
    reel.lagrangians.assign(
        static_cast<size_t>(studio.data->n_lagrangian_pairs), 0.0);

    const int n_active       = studio.data->n_active_orbitals;
    const int n_micro_studio = studio.data->n_microstates;
    const int n_pairs        = studio.data->n_lagrangian_pairs;
    double**  F              = F_reks_MO->pointer(0);

    // f_eff is independent of L (depends only on reel.fon_state); precompute.
    std::vector<double> f_eff(n_active);
    std::vector<int>    act(n_active);
    int last_active = 0;
    for (int i = 0; i < n_active; ++i) {
        act[i]   = active_mo[i];
        f_eff[i] = compute_f_eff(studio, program, hs, reel.fon_state, i);
        if (act[i] > last_active) last_active = act[i];
    }

    std::vector<int>    n_alpha(n_active), n_beta(n_active);
    std::vector<double> W_diag_a(n_active), W_diag_b(n_active);

    for (int L = 0; L < n_micro_studio; ++L) {
        const auto&   micro = studio.data->microstates[L];
        const double  Cl    = C_micro[L];
        double**      Fa    = F_MO_alpha_sa[L]->pointer(0);
        double**      Fb    = F_MO_beta_sa[L]->pointer(0);

        for (int i = 0; i < n_active; ++i) {
            n_alpha[i] = micro.alpha[i];
            n_beta[i]  = micro.beta[i];
            W_diag_a[i] = (f_eff[i] > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * n_alpha[i] / f_eff[i] : 0.0;
            W_diag_b[i] = (f_eff[i] > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * n_beta[i]  / f_eff[i] : 0.0;
        }
        const double Wc = 0.5 * Cl;

        // Core-core
        for (int i = 0; i < Ncore; ++i) {
            for (int j = i; j < Ncore; ++j) {
                F[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
            }
        }
        // Virtual-virtual
        for (int i = last_active + 1; i < N; ++i) {
            for (int j = i; j < N; ++j) {
                F[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
            }
        }
        // Core-virtual
        for (int i = 0; i < Ncore; ++i) {
            for (int j = last_active + 1; j < N; ++j) {
                F[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
            }
        }
        // Active diagonal
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            F[ai][ai] += W_diag_a[i] * Fa[ai][ai] + W_diag_b[i] * Fb[ai][ai];
        }
        // Core-active coupling
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            double omf = 1.0 - f_eff[i];
            double Wca_a = (omf > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * (1 - n_alpha[i]) / omf : 0.0;
            double Wca_b = (omf > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * (1 - n_beta[i])  / omf : 0.0;
            for (int c = 0; c < Ncore; ++c) {
                F[c][ai] += Wca_a * Fa[c][ai] + Wca_b * Fb[c][ai];
            }
        }
        // Active-virtual coupling
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            for (int v = last_active + 1; v < N; ++v) {
                F[ai][v] += W_diag_a[i] * Fa[ai][v] + W_diag_b[i] * Fb[ai][v];
            }
        }
        // Active-active coupling (all pairs i<j)
        for (int i = 0; i < n_active; ++i) {
            for (int j = i + 1; j < n_active; ++j) {
                int ai = act[i];
                int aj = act[j];
                int sign_ij = (f_eff[i] > f_eff[j]) ? 1
                              : ((f_eff[i] < f_eff[j]) ? -1 : 0);
                double Wij_a = Cl * (n_alpha[i] - n_alpha[j]) * sign_ij;
                double Wij_b = Cl * (n_beta[i]  - n_beta[j])  * sign_ij;
                F[ai][aj] += Wij_a * Fa[ai][aj] + Wij_b * Fb[ai][aj];
            }
        }

        // Accumulate Lagrange multipliers.
        for (int p = 0; p < n_pairs; ++p) {
            const auto& pr = studio.data->lagrangian_pairs[p];
            int ai = act[pr.orb_from];
            int aj = act[pr.orb_to];
            reel.lagrangians[p] +=
                Cl * (n_alpha[pr.orb_from] * Fa[ai][aj]
                    + n_beta [pr.orb_from] * Fb[ai][aj]);
        }
    }

    // Symmetrize upper -> lower.
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            F[j][i] = F[i][j];
        }
    }
}

}  // namespace director
}  // namespace reks
}  // namespace psi
