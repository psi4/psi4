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
// Free-function FON evaluators. Pure functions over
// (catalog, sa_cassette, fons, E_L). Backed by REKSGradientEngine statics for
// derivatives; energies assembled here directly via catalog.fns->compute_C_L.
// ============================================================================

/// E_SA(fons) = sum_K w_K * sum_L C_L^K(fons) * E_L[L].
/// K iterates sa_cassette.K_indices with weights sa_cassette.K_weights. Summation
/// order: accumulate C_L = sum_K w_K * C^K_L first, then dot with E_L.
/// `C_K_buf` and `C_L_buf` are caller-owned scratch vectors of size
/// catalog.data->n_microstates (resized if smaller).
double n_geminal_target_energy(const studio::Catalog&     catalog,
                               const studio::Cassette&      sa_cassette,
                               const studio::FONSnapshot&   fons,
                               const std::vector<double>& E_L,
                               std::vector<double>&       C_K_buf,
                               std::vector<double>&       C_L_buf);

/// dE_SA/dn_{g_i} for each i in [0, sa_cassette.n_geminals_active.size()).
/// Absolute n-template index g = sa_cassette.n_geminals_active[i].
std::vector<double>
n_geminal_target_gradient(const studio::Catalog&     catalog,
                          const studio::Cassette&      sa_cassette,
                          const studio::FONSnapshot&   fons,
                          const std::vector<double>& E_L);

/// d2E_SA/(dn_{g_i} dn_{g_j}) row-major N*N where
/// N = sa_cassette.n_geminals_active.size(). Off-diagonal via
/// catalog.fns->compute_n_mixed_weight_derivs.
std::vector<double>
n_geminal_target_hessian(const studio::Catalog&     catalog,
                         const studio::Cassette&      sa_cassette,
                         const studio::FONSnapshot&   fons,
                         const std::vector<double>& E_L);

/// 1D m-geminal target energy at absolute m-template index g_abs:
///   E = sum_K w_K * sum_L C_L^K(fons) * E_L[L].
/// Caller must have already written fons.m_fons[g_abs] before calling.
/// Per-K accumulation: E_K = sum_L C^K_L * E_L, then E += w_K * E_K.
/// `C_K_buf` is caller-owned scratch, sized to catalog.data->n_microstates.
double m_geminal_target_energy(const studio::Catalog&     catalog,
                               const studio::Cassette&      sa_cassette,
                               const studio::FONSnapshot&   fons,
                               const std::vector<double>& E_L,
                               std::vector<double>&       C_K_buf);

/// 1D dE/dm_{g_abs} and d2E/dm_{g_abs}^2 with inline per-(K, L) accumulation.
/// `dC_K_buf` / `d2C_K_buf` are caller-owned scratch vectors, sized to
/// catalog.data->n_microstates.
void m_geminal_target_grad_hess(const studio::Catalog&     catalog,
                                const studio::Cassette&      sa_cassette,
                                int                        g_abs,
                                const studio::FONSnapshot&   fons,
                                const std::vector<double>& E_L,
                                std::vector<double>&       dC_K_buf,
                                std::vector<double>&       d2C_K_buf,
                                double& dE_out, double& d2E_out);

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
