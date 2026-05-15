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

}  // namespace director
}  // namespace reks
}  // namespace psi
