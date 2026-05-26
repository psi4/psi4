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

namespace psi {
namespace reks {
namespace lab_tech {

// =============================================================================
// Display label helpers — algorithmic where possible, catalog-backed (read
// through the cassette) otherwise.
// =============================================================================

/// Letter for active-orbital index p (0-based): 'a' + p. Uniform across variants.
std::string orbital_label(int p);

/// Determinant string for catalog microstate L, e.g. "|a,b_|".
/// Reads alpha/beta bits via cassette.microstate(L) and uses orbital_label(p)
/// per active-orbital index. No-op (returns "") if L is out of range.
std::string microstate_label(const arch::Cassette& cassette, int L);

/// Catalog SI config display name for global config index K. Returns the
/// catalog name (cassette.si_config_name(K)) if available, else "cfg<K>".
std::string si_config_name(const arch::Cassette& cassette, int K);

/// Compound method label "<K>SI-<L>SA-REKS(N,M)", e.g. "18SI-3SA-REKS(4,4)".
/// Drops SI prefix when n_si == 0 or n_si == n_sa.
/// n_sa = SA configuration count (pool-specific), n_si = SI state count.
std::string method_label(const arch::Cassette& cassette, int n_sa, int n_si);


/// Per-state natural occupations + orbitals from the active-block 1-RDM.
/// For each adiabatic state k:
///   rho^(k) = sum_{I,J} c_I^(k) c_J^(k) rho_diab[I,J]
/// where sir.coeffs is row-major (c_I^(k) = coeffs[k*n_si + I]); the
/// matrix is then Jacobi-diagonalized and sorted with descending occupations.
///
/// Returns an empty result when sir.n_states < 1. Output uses the
/// StateNaturalOrbitals struct consumed by the print_state_natural /
/// register_natural_wfn_variables paths.
reks::StateNaturalOrbitals
naturals(const arch::Reel&      reel,
         const arch::Cassette&  edit_list,
         const reks::SIResult& sir);

/// Adiabatic SI eigenstate energies (S0..S_{n-1}), one per line.
/// No-op when sir.energies.empty().
void print_adiabatic_energies(const reks::SIResult& sir);

/// S0 -> Si excitation energies (Ha + eV). No-op when n_states < 2.
void print_excitation_energies(const reks::SIResult& sir);

/// Microstate energies sorted ascending. Labels via
/// lab_tech::microstate_label(cassette, studio_L_indices[k]) for k-th row.
/// E_micro is indexed by position (length = studio_L_indices.size()); the
/// caller passes the slice of E_micro_ aligned with studio_L_indices.
void print_microstate_energies(const arch::Cassette&      cassette,
                               const std::vector<int>&    studio_L_indices,
                               const std::vector<double>& E_micro);

/// Joint Lagrangian eps_pq + (pq|st) table over canonical orbital pairs.
/// Reads n_active_orbitals from the cassette; orbital letters via orbital_label(p).
/// `lagrangian_pairs` lists the pair indexing for `lagrangians`.
/// Empty `pair_eris` -> ERI columns omitted.
void print_lagrangian_eri_table(const arch::Cassette&               cassette,
                                const std::vector<arch::LagrangianPair>& lagrangian_pairs,
                                const std::vector<double>&          lagrangians,
                                const ActiveEriTiles&               pair_eris);

/// Print (nsi x nsi) row-major matrix `M`. Row/col labels via
/// si_config_name(cassette, K_indices[i]); if K_indices is empty,
/// labels are si_config_name(cassette, i) for i in [0..nsi).
void print_si_matrix(const arch::Cassette&      cassette,
                     const char*                title,
                     const std::vector<double>& M,
                     int                        nsi,
                     const std::vector<int>&    K_indices = {});

}  // namespace lab_tech
}  // namespace reks
}  // namespace psi
