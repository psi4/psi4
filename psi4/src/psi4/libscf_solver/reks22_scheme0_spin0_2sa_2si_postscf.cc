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

/**
 * @file reks22_scheme0_spin0_2sa_2si_postscf.cc
 * @brief REKS(2,2) post-SCF: State Interaction Hamiltonian and SI output
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"

#include <cmath>
#include <string>

namespace psi {
namespace reks {

// ============================================================================
// Constructor (for standalone SI module usage)
// ============================================================================

REKS22_Scheme0_Spin0_2SA_2SI::REKS22_Scheme0_Spin0_2SA_2SI(double w_pps)
    : REKSGeneratedSpace(/*n_elec=*/2, /*n_orb=*/2, /*n_pairs=*/1,
                         /*n_micro=*/4, /*n_si=*/2, /*n_sa_micro=*/4,
                         /*n_sa_cfg=*/2, /*n_cfg=*/2, w_pps) {
    pairs_ = {GVBPair(0, 1, 1.0)};
    units_ = {{2, {0, 1}, 0, 1}};
    lagrangian_pairs_ = {{0, 1}};
    init_microstates();
    init_fon_solver_state();
}

// ============================================================================
// Microstates
// ============================================================================

void REKS22_Scheme0_Spin0_2SA_2SI::init_microstates() {
    microstates_.resize(4);

    // --- Closed-shell (L=0-1) ---
    microstates_[0] = Microstate({1, 0}, {1, 0});  // |a,a_|
    microstates_[1] = Microstate({0, 1}, {0, 1});  // |b,b_|

    // --- Open-shell (L=2-3) ---
    microstates_[2] = Microstate({1, 0}, {0, 1});  // |a,b_|
    microstates_[3] = Microstate({1, 1}, {0, 0});  // |a,b|
}

// ============================================================================
// Configuration Weights
// ============================================================================

void REKS22_Scheme0_Spin0_2SA_2SI::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS22_Scheme0_Spin0_2SA_2SI::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_b = pairs_[0].fon_q;
    const double f_interp_ab = f_interp(n0_a * n0_b);

    C_L[0] = 0.5 * n0_a;
    C_L[1] = 0.5 * n0_b;
    C_L[2] = -1.0 * f_interp_ab;
    C_L[3] = 1.0 * f_interp_ab;
}

void REKS22_Scheme0_Spin0_2SA_2SI::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    C_L[2] = 2.0;
    C_L[3] = -1.0;
}

// ============================================================================
// Weight Derivatives
// ============================================================================

void REKS22_Scheme0_Spin0_2SA_2SI::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS22_Scheme0_Spin0_2SA_2SI::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    if (pair_idx == 0) {
        const double n0_a = pairs_[0].fon_p;
        const double n0_b = pairs_[0].fon_q;
        const double fon_prod_ab = n0_a * n0_b;

        const double df_interp_ab = df_interp(fon_prod_ab);
        const double d2f_interp_ab = d2f_interp(fon_prod_ab);

        const double dx_dn_ab = n0_b - n0_a;
        const double d2x_dn2_ab = -2.0;
        const double df_dn_ab = df_interp_ab * dx_dn_ab;
        const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab + df_interp_ab * d2x_dn2_ab;

        dC_dfon[0] = 0.5;
        dC_dfon[1] = -0.5;
        dC_dfon[2] = -1.0 * df_dn_ab;
        dC_dfon[3] = 1.0 * df_dn_ab;
        d2C_dfon2[2] = -1.0 * d2f_dn2_ab;
        d2C_dfon2[3] = 1.0 * d2f_dn2_ab;
    }
}

void REKS22_Scheme0_Spin0_2SA_2SI::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS22_Scheme0_Spin0_2SA_2SI::compute_config_weight_mixed_derivs(int /*K*/, int /*pair_i*/, int /*pair_j*/,
    std::vector<double>& d2C_mixed) const {
    d2C_mixed.assign(n_microstates(), 0.0);
}

// ============================================================================
// Import SA state from SA module
// ============================================================================

void REKS22_Scheme0_Spin0_2SA_2SI::import_sa_state(const REKSActiveSpace& sa) {
    for (int i = 0; i < n_pairs_; ++i)
        pairs_[i].set_fon(sa.pair(i).fon_p);
    lagrangians_ = sa.get_lagrangians();
}

// ============================================================================
// State Interaction Hamiltonian
// ============================================================================

void REKS22_Scheme0_Spin0_2SA_2SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
    const std::vector<double>& /*E_micro*/,
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& lagrangians,
    const std::vector<int>& /*active_mo_indices*/,
    const std::vector<double>& /*active_eri*/) const {

    // REKS(2,2) off-diagonal SI: pure epsilon couplings, no Delta integrals
    double W_ab = lagrangians[0];

    // Get PPS FONs (pair-level: orbital determines source)
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[0].fon_q;

    // ========================================================================
    // H[0][1]: PPS1-OSS1 coupling
    // ========================================================================
    double H0_1 = std::sqrt(n0_a) * W_ab
                   - std::sqrt(n0_b) * W_ab;
    H[0 * n + 1] = H[1 * n + 0] = H0_1;
}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS22_Scheme0_Spin0_2SA_2SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS fractional occupation numbers
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[0].fon_q;
    // S[0][0]: PPS1
    double diag_0 = 0.5 * n0_a
                    + 0.5 * n0_b;
    S[0 * n + 0] = diag_0;
    // S[1][1]: OSS1
    S[1 * n + 1] = 1.0;
}

void REKS22_Scheme0_Spin0_2SA_2SI::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    double W_ab = lagrangians_[0];
    const auto& si = si_result;

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                    SI-SA-REKS State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    print_microstate_energies(E_micro);

    // Diagonal elements (from Hamiltonian diagonal)
    outfile->Printf("\n  Diagonal State Energies:\n");
    outfile->Printf("    E_PPS (Perfectly Paired Singlet)  = %20.12f Ha\n", si.hamiltonian[0]);
    outfile->Printf("    E_OSS (Open-Shell Singlet)        = %20.12f Ha\n", si.hamiltonian[3]);

    // Off-diagonal coupling
    outfile->Printf("\n  Off-diagonal Coupling:\n");
    outfile->Printf("    W_ab (Lagrange multiplier)         = %20.12f Ha\n", W_ab);
    outfile->Printf("    H_12 = W_ab*(sqrt(n0_a)-sqrt(n0_b))         = %20.12f Ha\n", si.hamiltonian[1]);

    // 2SI-2SA eigenvalues
    outfile->Printf("\n  2SI-2SA-REKS State Energies:\n");
    outfile->Printf("    %-20s %22s %14s %14s\n", "", "E (Ha)", "C_PPS", "C_OSS");
    outfile->Printf("    %s\n", std::string(70, '-').c_str());
    for (int i = 0; i < 2; ++i) {
        outfile->Printf("    SSR State S%d         %22.12f %14.8f %14.8f\n", i, si.energies[i],
                        si.coeffs[i * 2 + 0], si.coeffs[i * 2 + 1]);
    }

    // Excitation energy
    double excitation_eV = (si.energies[1] - si.energies[0]) * 27.211386;
    outfile->Printf("\n  S0 -> S1 Excitation Energy:\n");
    outfile->Printf("    Delta E = %20.12f Ha = %12.6f eV\n", si.energies[1] - si.energies[0], excitation_eV);

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks
}  // namespace psi
