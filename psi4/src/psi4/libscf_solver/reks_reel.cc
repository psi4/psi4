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
    const int n_micro_total = n_micro + n_extra;
    const int n_act   = catalog.data->n_active_orbitals;
    const int n_base  = 1 << n_act;  // 2^M base densities

    // One geminal-FON layer per FON generation, all geminal slots default to
    // (1,1) (closed-shell). Generations >= n_generations stay empty.
    for (int gen = 0; gen < catalog.data->n_generations; ++gen)
        reel.fon_state.layers[gen].assign(catalog.data->n_geminals,
                                          GeminalFON{1.0, 1.0});

    reel.E_L.assign(n_micro_total, 0.0);
    reel.C_L.assign(n_micro_total, 0.0);

    // Outer global-L vectors only; per-L contents stay empty until active-only alloc.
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

    // Per-microstate XC: outer global-L vectors only; per-L MO arows/diag stay
    // null until active-only alloc.
    reel.Vxc_arows_a_L.assign(n_micro_total, SharedMatrix{});
    reel.Vxc_arows_b_L.assign(n_micro_total, SharedMatrix{});
    reel.Vxc_diag_a_L .assign(n_micro_total, std::vector<double>{});
    reel.Vxc_diag_b_L .assign(n_micro_total, std::vector<double>{});
    reel.E_xc_L       .assign(n_micro_total, 0.0);
    // Weighted-AO accumulators: single matrices, not per-L.
    reel.V_acc_xc_a = std::make_shared<Matrix>("V_acc_xc_a", nsopi, nsopi);
    reel.V_acc_xc_b = std::make_shared<Matrix>("V_acc_xc_b", nsopi, nsopi);

    reel.F_reks = std::make_shared<Matrix>("F_REKS (coupling)", nsopi, nsopi);
    // reel.F_reks_MO is lazy: not allocated here.

    // Full-size (2^M) bitmask-indexed pointer vector; contents stay null here.
    reel.base_densities.assign(n_base, SharedMatrix{});

    reel.lagrangians.assign(catalog.data->n_lagrangian_pairs, 0.0);
    reel.lagrangians_frozen = false;

    reel.J_buffer    = std::make_shared<Matrix>("J_buffer",    nsopi, nsopi);
    reel.temp_buffer = std::make_shared<Matrix>("temp_buffer", nso,   nso);

    // JK cache (J_core/J_act/...) is lazy: not allocated here.
}

void allocate_active_matrices(Reel&            reel,
                              const CallSheet&   plan,
                              const Dimension& nsopi,
                              int              n_active,
                              int              nso,
                              bool             needs_xc) {
    for (int L : plan.si_sa_active) {
        // MO Fock: full diagonal (length nso) + active rows (n_active x nso).
        if (!reel.F_MO_arows_a_L[L]) {
            reel.F_MO_diag_a_L[L].assign(nso, 0.0);
            reel.F_MO_diag_b_L[L].assign(nso, 0.0);
            reel.F_MO_arows_a_L[L] = std::make_shared<Matrix>(
                "F_MO_arows_a L=" + std::to_string(L), n_active, nso);
            reel.F_MO_arows_b_L[L] = std::make_shared<Matrix>(
                "F_MO_arows_b L=" + std::to_string(L), n_active, nso);
        }
        // XC MO arows/diag (grid-direct): only for DFT; HF leaves them null.
        if (needs_xc && !reel.Vxc_arows_a_L[L]) {
            reel.Vxc_arows_a_L[L] = std::make_shared<Matrix>(
                "Vxc_arows_a L=" + std::to_string(L), n_active, nso);
            reel.Vxc_arows_b_L[L] = std::make_shared<Matrix>(
                "Vxc_arows_b L=" + std::to_string(L), n_active, nso);
            reel.Vxc_diag_a_L[L].assign(nso, 0.0);
            reel.Vxc_diag_b_L[L].assign(nso, 0.0);
        }
    }

    // Base densities for every referenced bitmask, plus the core-only seed p=0
    // (allocated unconditionally: it seeds every other pattern, referenced or not).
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
