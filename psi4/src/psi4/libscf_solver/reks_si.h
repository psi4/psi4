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

#include "reks_si_types.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"
#include "psi4/libmints/typedefs.h"

#include <vector>

namespace psi {
namespace reks { class ActiveEriTiles; }
namespace reks {
namespace si {

/// Fill the FON-independent delta pool. Returns a length-n_delta_specs() vector
/// (spec_cassette is any cassette of the run -- delta specs are variant-global)
/// with the entries listed in delta_keys computed from the converged orbitals
/// (K2b_Fock from the per-L active Fock rows, K2c_ERI from active_eri); all
/// other entries stay 0.0. delta_keys is the cassette-union of deltas_active, so
/// the single pool covers every cassette's off-diagonal reads. FON-independent:
/// the result is shared across all SI cassettes (deltas carry no FON weight).
std::vector<double> build_delta_pool(
                            const studio::Cassette&             spec_cassette,
                            const std::vector<int>&           delta_keys,
                            const std::vector<SharedMatrix>&  F_arows_a_L,
                            const std::vector<SharedMatrix>&  F_arows_b_L,
                            const std::vector<int>&           active_mo_indices,
                            const ActiveEriTiles&             active_eri);

/// Build the n x n SI Hamiltonian over si_cassette.K_indices via the cassette's
/// capability formulas. Diagonal H[i,i] = sum_L C_L(K_i) * E_L[L];
/// off-diagonal via compute_H_offdiag, reading the precomputed delta pool
/// (full-size n_delta_specs(); empty for variants without off-diagonal delta
/// integrals such as REKS(2,2)). B50 scaling fires when hf_exchange_fraction is
/// below 1. H is resized to n*n; n_out returns si_cassette.K_indices.size().
void build_hamiltonian(const studio::Reel&                 reel,
                            const studio::Cassette&             si_cassette,
                            const std::vector<double>&        E_L,
                            const std::vector<double>&        deltas,
                            const std::vector<double>&        lagrangians,
                            double                            hf_exchange_fraction,
                            std::vector<double>&              H,
                            int&                              n_out);

/// Build the n x n SI overlap over si_cassette.K_indices via per-pair
/// compute_S_overlap (mirrors build_hamiltonian). S is resized
/// to n*n; n_out returns si_cassette.K_indices.size().
void build_overlap(const studio::Reel&      reel,
                        const studio::Cassette&  si_cassette,
                        std::vector<double>&   S,
                        int&                   n_out);

/// Solve the n x n SI eigenproblem H c = E S c. Branches to standard LAPACK
/// diagonalization when S == I (off-diagonal magnitude below 1e-12) and to
/// regularized generalized diagonalization (Tikhonov + penalty) otherwise. Logs the
/// SI eigenvalue composition (|w_j| > 5%, w_j = c_j*(Sc)_j) using
/// si_cassette.si_config_name(K) when available, with si_cassette.K_indices
/// providing the j -> config index mapping (J selects K = si_cassette.K_indices[j]).
///
/// H and S are consumed; the returned SIResult retains copies in
/// .hamiltonian / .overlap.
reks::SIResult diagonalize(const studio::Cassette&  si_cassette,
                                          std::vector<double>    H,
                                          std::vector<double>    S,
                                          int                    n);

}  // namespace si
}  // namespace reks
}  // namespace psi
