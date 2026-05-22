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
namespace arch {

void allocate_reel(Reel& reel,
                   StudioRef studio,
                   const Dimension& nsopi,
                   int nso) {
    reel.studio = studio;

    const int n_micro = studio.data->n_microstates;
    const int n_act   = studio.data->n_active_orbitals;
    const int n_base  = 1 << n_act;  // 2^M base densities

    reel.fon_state.n_fons.assign(studio.data->n_n_geminals, GeminalFON{1.0, 1.0});
    reel.fon_state.m_fons.assign(studio.data->n_m_geminals, GeminalFON{1.0, 1.0});

    reel.E_micro.assign(n_micro, 0.0);
    reel.C_micro.assign(n_micro, 0.0);

    reel.F_MO_alpha.resize(n_micro);
    reel.F_MO_beta .resize(n_micro);
    for (int L = 0; L < n_micro; ++L) {
        reel.F_MO_alpha[L] = std::make_shared<Matrix>(
            "F_alpha_MO L=" + std::to_string(L), nso, nso);
        reel.F_MO_beta[L] = std::make_shared<Matrix>(
            "F_beta_MO L=" + std::to_string(L), nso, nso);
    }

    reel.F_alpha_AO_buffer = std::make_shared<Matrix>(
        "F_alpha_AO_buffer", nsopi, nsopi);
    reel.F_beta_AO_buffer = std::make_shared<Matrix>(
        "F_beta_AO_buffer", nsopi, nsopi);

    reel.E_Fa_per_L      .assign(n_micro, 0.0);
    reel.E_Fb_per_L      .assign(n_micro, 0.0);
    reel.tr_D_Vxc_a_per_L.assign(n_micro, 0.0);
    reel.tr_D_Vxc_b_per_L.assign(n_micro, 0.0);

    reel.F_reks = std::make_shared<Matrix>("F_REKS (coupling)", nsopi, nsopi);
    // reel.F_reks_MO is lazy: nso x nso, created on first form_F.

    reel.base_densities.resize(n_base);
    for (int p = 0; p < n_base; ++p) {
        reel.base_densities[p] = std::make_shared<Matrix>(
            "D_base_" + std::to_string(p), nsopi, nsopi);
    }

    reel.lagrangians.assign(studio.data->n_lagrangian_pairs, 0.0);
    reel.lagrangians_frozen = false;

    reel.J_work    = std::make_shared<Matrix>("J_work",    nsopi, nsopi);
    reel.Temp_work = std::make_shared<Matrix>("Temp_work", nso,   nso);

    // JK cache and active_eri are lazy: allocated on first build_sa_focks /
    // compute_active_mo_eri call in Phase 1.
}

}  // namespace arch
}  // namespace reks
}  // namespace psi
