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
#include "reks_fon_solver.h"

#include <memory>
#include <vector>

namespace psi {
namespace reks {

// ============================================================================
// FON objective builders. The per-evaluator helpers (n/m-geminal energy,
// gradient, hessian) are file-local in reks_objectives.cc -- only the objective
// builders below and the CI initializer are exposed, so callers cannot evaluate
// energy/gradient outside the snapshot-write protocol the builders enforce.
// ============================================================================

/// CI-based FON initialization (GVB-PP CI Hamiltonian over the SA microstates).
/// Units-free: every active n-geminal is a 2-electron GVB pair (no SOMO). Builds CS microstate
/// configurations, a per-pair coupling matrix from OS energy differences, the
/// N x N CI Hamiltonian (N = 2^U where U = active n-geminals), diagonalizes, and
/// reads per-orbital FON from the ground-state eigenvector. Returns a vector
/// sized sa_cassette.n_geminals_active.size() (entry i = FON of active geminal
/// sa_cassette.n_geminals_active[i]); diradical / weak-coupling / failure paths
/// return all-1.0.
std::vector<double> fon_init_from_ci(const studio::Catalog&     catalog,
                                     const studio::Cassette&      sa_cassette,
                                     const std::vector<double>& E_L,
                                     int debug_level, int iteration);

// ============================================================================
// FONObjective builders. Closure owns a shared FONSnapshot; callbacks write
// trial values into snap and dispatch via the free evaluators above. Reel is
// not touched by trial evaluations -- caller commits final FON via
// REKS::set_*_fon_vector (into reel_.fon_state) after solver.solve returns.
// ============================================================================

/// Multi-dim n-side objective. ndim = sa_cassette.n_geminals_active.size().
/// Closure writes trial x[i] into snap->n_fons[sa_cassette.n_geminals_active[i]].
/// Captures by reference: catalog, sa_cassette, E_L must outlive the objective.
FONObjective
build_n_geminal_objective(const studio::Catalog&             catalog,
                          const studio::Cassette&              sa_cassette,
                          std::shared_ptr<studio::FONSnapshot> snap,
                          const std::vector<double>&         E_L);

/// 1D m-side objective for one absolute m-template index g_abs.
/// Closure writes trial x[0] into snap->m_fons[g_abs].
/// Captures by reference: catalog, sa_cassette, E_L must outlive the objective.
FONObjective
build_m_geminal_objective(const studio::Catalog&             catalog,
                          const studio::Cassette&              sa_cassette,
                          int                                g_abs,
                          std::shared_ptr<studio::FONSnapshot> snap,
                          const std::vector<double>&         E_L);

}  // namespace reks
}  // namespace psi
