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
    reel.catalog = catalog;

    const int n_micro = catalog.data->n_microstates;
    const int n_micro_total = n_micro + n_extra;  // global-L extent of the calculation
    const int n_act   = catalog.data->n_active_orbitals;
    const int n_base  = 1 << n_act;  // 2^M base densities

    reel.fon_state.n_fons.assign(catalog.data->n_n_geminals, GeminalFON{1.0, 1.0});
    reel.fon_state.m_fons.assign(catalog.data->n_m_geminals, GeminalFON{1.0, 1.0});

    reel.E_L.assign(n_micro_total, 0.0);
    reel.C_L.assign(n_micro_total, 0.0);

    // Pointer vectors stay full-size (global L); the expensive per-microstate
    // Fock matrices are allocated active-only by allocate_active_matrices (SA
    // set, before SCF) and allocate_si_gap (SI-only gap, at the PostSCF entry).
    // Inactive entries stay null -- a stray full-range deref crashes (the null
    // contract).
    reel.F_MO_alpha_L.assign(n_micro_total, SharedMatrix{});
    reel.F_MO_beta_L .assign(n_micro_total, SharedMatrix{});

    reel.F_alpha_AO_buffer = std::make_shared<Matrix>(
        "F_alpha_AO_buffer", nsopi, nsopi);
    reel.F_beta_AO_buffer = std::make_shared<Matrix>(
        "F_beta_AO_buffer", nsopi, nsopi);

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
    reel.K_pat_a_buffer = std::make_shared<Matrix>("K_pat_a_buffer", nsopi, nsopi);
    reel.K_pat_b_buffer = std::make_shared<Matrix>("K_pat_b_buffer", nsopi, nsopi);

    // JK cache (J_core/J_act/...) is allocated on the first build_sa_focks call.
}

void allocate_active_matrices(Reel&            reel,
                              const CallSheet&   plan,
                              const Dimension& nsopi,
                              int              nso) {
    // SA live set: per-microstate Fock matrices rebuilt every SCF iteration.
    for (int L : plan.sa_active) {
        reel.F_MO_alpha_L[L] = std::make_shared<Matrix>(
            "F_alpha_MO L=" + std::to_string(L), nso, nso);
        reel.F_MO_beta_L[L] = std::make_shared<Matrix>(
            "F_beta_MO L=" + std::to_string(L), nso, nso);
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

void allocate_si_gap(Reel&          reel,
                     const CallSheet& plan,
                     int            nso) {
    // Gap = si_sa_active \ sa_active, iterated over plan.si_sa_active; an entry
    // already non-null is an SA microstate (allocated pre-SCF) -- skip it.
    for (int L : plan.si_sa_active) {
        if (reel.F_MO_alpha_L[L]) continue;  // shared with SA, reuse in place
        reel.F_MO_alpha_L[L] = std::make_shared<Matrix>(
            "F_alpha_MO L=" + std::to_string(L), nso, nso);
        reel.F_MO_beta_L[L] = std::make_shared<Matrix>(
            "F_beta_MO L=" + std::to_string(L), nso, nso);
    }
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
