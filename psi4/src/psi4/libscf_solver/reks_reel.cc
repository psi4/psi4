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

#include "reks_reel.h"

#include <string>

namespace psi {
namespace reks {
namespace studio {

void allocate_reel(Reel& reel,
                   Catalog catalog,
                   const Dimension& nsopi,
                   int nso,
                   int n_extra) {
    const int n_micro = catalog.data->n_microstates;
    const int n_micro_total = n_micro + n_extra;  // global-L extent of the calculation
    const int n_act   = catalog.data->n_active_orbitals;
    const int n_base  = 1 << n_act;  // 2^M base densities

    reel.fon_state.n_fons.assign(catalog.data->n_n_geminals, GeminalFON{1.0, 1.0});
    reel.fon_state.m_fons.assign(catalog.data->n_m_geminals, GeminalFON{1.0, 1.0});

    reel.E_L.assign(n_micro_total, 0.0);
    reel.C_L.assign(n_micro_total, 0.0);

    // Compact per-L MO Fock (diagonal + active rows): global-L pointer/array
    // vectors sized here, per-L contents allocated active-only by
    // allocate_active_matrices (inactive L stay empty/null).
    reel.F_MO_diag_a_L .assign(n_micro_total, std::vector<double>{});
    reel.F_MO_diag_b_L .assign(n_micro_total, std::vector<double>{});
    reel.F_MO_arows_a_L.assign(n_micro_total, SharedMatrix{});
    reel.F_MO_arows_b_L.assign(n_micro_total, SharedMatrix{});

    reel.F_alpha_AO_buffer = std::make_shared<Matrix>(
        "F_alpha_AO_buffer", nsopi, nsopi);
    reel.F_beta_AO_buffer = std::make_shared<Matrix>(
        "F_beta_AO_buffer", nsopi, nsopi);

    reel.F_acc_AO = std::make_shared<Matrix>("F_acc_AO", nsopi, nsopi);
    reel.F_acc_MO = std::make_shared<Matrix>("F_acc_MO", nso,   nso);

    reel.E_Fa_L      .assign(n_micro_total, 0.0);
    reel.E_Fb_L      .assign(n_micro_total, 0.0);
    reel.tr_D_Vxc_a_L.assign(n_micro_total, 0.0);
    reel.tr_D_Vxc_b_L.assign(n_micro_total, 0.0);

    // Per-microstate XC: full-size global-L pointer vectors (matrices are
    // make_shared'd active-only on first build_microstate_xc), and the scalar
    // XC energies. allocate_reel is the single sizing authority for all three.
    reel.V_xc_alpha_L.assign(n_micro_total, SharedMatrix{});
    reel.V_xc_beta_L .assign(n_micro_total, SharedMatrix{});
    reel.E_xc_L      .assign(n_micro_total, 0.0);

    reel.F_reks = std::make_shared<Matrix>("F_REKS (coupling)", nsopi, nsopi);
    // reel.F_reks_MO is lazy: nso x nso, created on first form_F.

    // Bitmask-indexed pointer vector stays full-size (2^M); only referenced
    // bitmasks are allocated by allocate_active_matrices, the rest stay null.
    reel.base_densities.assign(n_base, SharedMatrix{});

    reel.lagrangians.assign(catalog.data->n_lagrangian_pairs, 0.0);
    reel.lagrangians_frozen = false;

    reel.J_buffer    = std::make_shared<Matrix>("J_buffer",    nsopi, nsopi);
    reel.temp_buffer = std::make_shared<Matrix>("temp_buffer", nso,   nso);

    // JK cache (J_core/J_act/...) is allocated on the first build_sa_focks call.
}

void allocate_active_matrices(Reel&            reel,
                              const CallSheet&   plan,
                              const Dimension& nsopi,
                              int              n_active,
                              int              nso,
                              bool             needs_xc) {
    // Per-microstate matrices for the si_sa_active ceiling. Contents filled in
    // stages by the Crew (SA set each SCF iter, SI gap at the PostSCF boundary).
    for (int L : plan.si_sa_active) {
        // Compact MO Fock: full diagonal (length nso) + active rows (n_active x nso).
        if (!reel.F_MO_arows_a_L[L]) {
            reel.F_MO_diag_a_L[L].assign(nso, 0.0);
            reel.F_MO_diag_b_L[L].assign(nso, 0.0);
            reel.F_MO_arows_a_L[L] = std::make_shared<Matrix>(
                "F_MO_arows_a L=" + std::to_string(L), n_active, nso);
            reel.F_MO_arows_b_L[L] = std::make_shared<Matrix>(
                "F_MO_arows_b L=" + std::to_string(L), n_active, nso);
        }
        // XC potentials: only for DFT; HF leaves them null.
        if (needs_xc && !reel.V_xc_alpha_L[L]) {
            reel.V_xc_alpha_L[L] = std::make_shared<Matrix>(
                "V_xc_alpha L=" + std::to_string(L), nsopi, nsopi);
            reel.V_xc_beta_L[L]  = std::make_shared<Matrix>(
                "V_xc_beta L=" + std::to_string(L), nsopi, nsopi);
        }
    }

    // Base densities for every referenced bitmask, plus the core-only seed p=0
    // (allocated unconditionally: build_base_densities copies it into every
    // other pattern whether or not 0 is itself referenced).
    if (!reel.base_densities[0]) {
        reel.base_densities[0] =
            std::make_shared<Matrix>("D_base_0", nsopi, nsopi);
    }
    for (int p : plan.referenced_bitmask) {
        if (!reel.base_densities[p]) {
            reel.base_densities[p] = std::make_shared<Matrix>(
                "D_base_" + std::to_string(p), nsopi, nsopi);
        }
    }
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
