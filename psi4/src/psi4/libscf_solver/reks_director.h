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

#pragma once

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"

#include <vector>

namespace psi {
namespace reks {
namespace director {

/// Aggregate per-K weights into the legacy-sized C_L vector. The SCFExtras
/// hs overlay adds an HS slot when active. Caller must populate reel.fon_state
/// before invocation (REKS::sync_fons_to_reel handles this in Phase 2).
void compute_weights(const arch::StudioRef&  studio,
                     const arch::Reel&       reel,
                     const arch::Cassette&   program,
                     const arch::SCFExtras&  hs,
                     std::vector<double>&    C_L);

/// n-FON gradient g[p] = sum_L (dC_L/dn_p) * E_micro[L] over program.K_indices.
/// HS contributes zero (HS FONs are constants by construction).
void compute_n_target_gradient(const arch::StudioRef&     studio,
                               const arch::Reel&          reel,
                               const arch::Cassette&      program,
                               const std::vector<double>& E_micro,
                               std::vector<double>&       grad);

/// n-FON Hessian: diagonal from compute_n_weight_derivs, off-diagonal from
/// compute_n_mixed_weight_derivs. Row-major n_p x n_p. HS contributes zero.
void compute_n_target_hessian(const arch::StudioRef&     studio,
                              const arch::Reel&          reel,
                              const arch::Cassette&      program,
                              const std::vector<double>& E_micro,
                              std::vector<double>&       H);

/// Effective FON for active orbital orbital_idx, exact from SA ensemble:
///   f_i = (1/2) * [ sum_K w_K * sum_L C_L^(K)(fons) * (alpha[i] + beta[i])
///                 + (hs.hs_active ? hs.hs_weight * (alpha + beta)@hs_L : 0) ]
/// Mirrors REKSActiveSpace::get_effective_fon (reks_active_space.h:443-464)
/// for the (2,2)+HS Studio case. Boundary (only on enabling (4,4)+ Studio):
/// requires hs.hs_microstate_L < studio.data->n_microstates when hs_active.
double compute_f_eff(const arch::StudioRef&    studio,
                     const arch::Cassette&     program,
                     const arch::SCFExtras&    hs,
                     const arch::FONSnapshot&  fons,
                     int                       orbital_idx);

/// Build coupling Fock F_reks_MO (zeroed, then upper-triangle accumulated,
/// then symmetrized) and accumulate Lagrangian multipliers in
/// reel.lagrangians. Byte-identical port of the per-L
/// REKSActiveSpace::fock_sa_to_macro body (reks_active_space.cc:522-622),
/// driven over L in [0, studio.data->n_microstates).
///
/// Pre:
///   reel.fon_state synced (REKS::sync_fons_to_reel).
///   F_MO_alpha_sa[L], F_MO_beta_sa[L] populated by REKS::build_sa_focks.
///   C_micro[L] populated by director::compute_weights;
///     size = studio.data->n_microstates + (HS adds slot ? 1 : 0).
/// Post:
///   F_reks_MO is symmetric, MO-basis coupling Fock.
///   reel.lagrangians resized to studio.data->n_lagrangian_pairs and filled.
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
                        SharedMatrix                       F_reks_MO);

}  // namespace director
}  // namespace reks
}  // namespace psi
