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

#include "psi4/libmints/dimension.h"

#include <memory>
#include <vector>

namespace psi {
class JK;
class SuperFunctional;
class RV;
class UV;

namespace reks {
namespace director {

/// Aggregate per-K weights into the studio-sized C_L vector. reel.fon_state
/// must be current; active_space->set_n_fon / set_m_fon write through to reel.
void compute_weights(const arch::Reel&       reel,
                     const arch::Cassette&   program,
                     std::vector<double>&    C_L);

/// n-FON gradient g[p] = sum_L (dC_L/dn_p) * E_micro[L] over program.K_indices.
/// HS contributes zero (HS FONs are constants by construction).
void compute_n_target_gradient(const arch::Reel&          reel,
                               const arch::Cassette&      program,
                               const std::vector<double>& E_micro,
                               std::vector<double>&       grad);

/// n-FON Hessian: diagonal from compute_n_weight_derivs, off-diagonal from
/// compute_n_mixed_weight_derivs. Row-major n_p x n_p. HS contributes zero.
void compute_n_target_hessian(const arch::Reel&          reel,
                              const arch::Cassette&      program,
                              const std::vector<double>& E_micro,
                              std::vector<double>&       H);

/// State-averaged energy scalar, summed over the SCF pool:
///   E_SA = sum_{L in program.microstates()} C_micro[L] * E_micro[L]
/// (C_micro produced by director::compute_weights). An inactive microstate
/// cannot contribute because it is not in the list.
double compute_E_SA(const arch::Cassette&      program,
                    const std::vector<double>& E_micro,
                    const std::vector<double>& C_micro);

/// Effective FON for active orbital orbital_idx, exact from SA ensemble:
///   f_i = (1/2) * sum_K w_K * sum_L C_L^(K)(fons) * (alpha[i] + beta[i])
double compute_f_eff(const arch::Cassette&     program,
                     const arch::FONSnapshot&  fons,
                     int                       orbital_idx);

/// Build the base density matrices indexed by occupation bitmask:
///   D_base[0]   = sum_{c<Ncore} c_c c_c^T  (core-only density; always built)
///   D_base[p]   = D_base[0] + sum_{i: p>>i & 1} c_act_i c_act_i^T
/// Only the bitmasks in `referenced_bitmasks` (the patterns the active pool's
/// microstates actually dereference) are built; the rest are left untouched and
/// are never read. Pattern 0 is always built since it seeds every other pattern.
/// Reads only Ca and the active-MO mapping; FON state is not consumed.
///
/// Pre:
///   reel.base_densities sized to 2^n_active_orbitals (allocate_reel).
///   referenced_bitmasks: the union of alpha/beta occupation bitmasks over the
///     run-wide active microstate set (RunPlan::referenced_bitmask).
///   active_mo: MO indices of the active orbitals (size = n_active).
///   Ca: SO-basis MO coefficients (only first Ncore + n_active columns read).
/// Post:
///   reel.base_densities[p] populated for p in referenced_bitmasks (and 0);
///   REKS::base_densities_ aliases reel.base_densities (set in
///   allocate_reks_matrices) so downstream readers (assemble_K_pattern,
///   compute_si, compute_sa_energies) see writes.
void build_base_densities(const arch::Cassette&   cassette,
                          const std::vector<int>& referenced_bitmasks,
                          arch::Reel&             reel,
                          int                     Ncore,
                          const std::vector<int>& active_mo,
                          const SharedMatrix&     Ca);

/// JK build + per-orbital cache + closed-shell HF/DFT DIIS G assembly. SCF-only.
/// Pushes [C_core?, c_act_0..N-1, C_occ] through jk, clones outputs into
/// reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act, aliases the closed-shell
/// HF DIIS slot (J_at_c_occ / K_at_c_occ / wK_at_c_occ), and writes
///   G_for_DIIS = 2 J_at_c_occ - alpha K_at_c_occ - beta wK_at_c_occ + Va_RV
/// (Va_RV = closed-shell RV potential of Da; added only when needs_xc).
///
/// The L-independent JK cache built here is the input for
/// director::build_microstate_xc (per-L UV XC) and
/// director::build_sa_focks_MO (per-L AO Fock assembly + AO->MO). SCF iter
/// calls this once per iteration; post-SCF reuses the cache from the last
/// SCF iter without re-invoking jk or RV.
///
/// Pre:
///   reel.base_densities populated by director::build_base_densities.
///   C_occ_cache: SO-basis occupied orbital block.
/// Post:
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated.
///   J_at_c_occ/K_at_c_occ/wK_at_c_occ aliased to jk's C_occ slot.
///   G_for_DIIS assembled.
///   xc_E_rv / vv10_E_rv populated when needs_xc, else 0.
///   Va_out populated with closed-shell V_a when needs_xc.
void build_jk_cache(
    const arch::Cassette&         cassette,
    arch::Reel&                   reel,
    int                           Ncore,
    const std::vector<int>&       active_mo,
    const SharedMatrix&           Ca,
    const SharedMatrix&           C_occ_cache,
    psi::JK&                      jk,
    psi::SuperFunctional&         functional,
    const SharedMatrix&           Da,
    SharedMatrix                  Va_out,
    const std::shared_ptr<psi::RV>&  rv_potential,
    SharedMatrix&                 J_at_c_occ,
    SharedMatrix&                 K_at_c_occ,
    SharedMatrix&                 wK_at_c_occ,
    SharedMatrix                  G_for_DIIS,
    double&                       xc_E_rv,
    double&                       vv10_E_rv);

/// Per-L UV XC pass for the SA microstate Fock pipeline. UV-XCs over the L
/// set cassette.microstates_to_build_F_MO using occupations derived from
/// studio.data->microstates, writing reel.V_xc_alpha_sa[L] / reel.V_xc_beta_sa[L]
/// / reel.E_xc_sa[L] for those L's. Caches reel.tr_D_Vxc_a/b_per_L[L] = D_a/b . V_xc.
/// L-independent closed-shell RV is handled by director::build_jk_cache (SCF-only).
///
/// Allocations of reel.V_xc_alpha_sa/V_xc_beta_sa/E_xc_sa/tr_D_Vxc_*_per_L
/// stay sized to studio.data->n_microstates (stable slot indexing); only the
/// cassette-listed slots are filled per call. Post-SCF calls reuse the SCF
/// JK cache and call this directly to fill missing L's.
///
/// Pre:
///   reel.base_densities populated by director::build_base_densities.
///   C_core_active_buffer: filled by REKS::fill_C_core_active() before call.
/// Post:
///   reel.V_xc_alpha_sa[L] / V_xc_beta_sa[L] / E_xc_sa[L] populated for L in
///     cassette.microstates_to_build_F_MO when needs_xc.
///   reel.tr_D_Vxc_a/b_per_L populated for cassette L's; zeroed (whole array)
///     when !needs_xc and not yet allocated.
void build_microstate_xc(
    arch::Reel&                   reel,
    const arch::Cassette&         cassette,
    int                           Ncore,
    psi::SuperFunctional&         functional,
    const std::shared_ptr<psi::UV>&  uv_potential,
    const SharedMatrix&           C_core_active_buffer,
    const Dimension&              nsopi);

/// Per-microstate AO Fock assembly + AO->MO transform for the SA pipeline.
/// For each L in cassette.microstates_to_build_F_MO:
///   - assembles F_AO = H + J_pattern + (hybrid)*K_pattern + (lrc)*wK_pattern + V_xc[L]
///   - caches reel.E_Fa/Fb_per_L[L] = D_a/b . F_AO
///   - transforms AO -> MO into reel.F_MO_alpha/beta[L]
/// The AO->MO transform reads reel.Ca_fock_transform; the caller is responsible
/// for setting reel.Ca_fock_transform (a clone of the Fock-basis Ca) once before
/// the call. Allocations stay sized to studio (stable slots); only
/// cassette-listed slots are written per call.
///
/// Pre:
///   reel.Ca_fock_transform = clone of the Fock-basis Ca (set by caller).
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated by
///     director::build_jk_cache.
///   reel.base_densities populated by director::build_base_densities.
///   reel.V_xc_alpha_sa / reel.V_xc_beta_sa populated for the cassette L's by
///     build_microstate_xc when functional.needs_xc().
/// Post:
///   reel.F_MO_alpha[L] / reel.F_MO_beta[L] populated for cassette L's.
///   reel.E_Fa_per_L[L] / reel.E_Fb_per_L[L] populated for cassette L's.
void build_sa_focks_MO(
    arch::Reel&                        reel,
    const arch::Cassette&              cassette,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    psi::JK&                           jk,
    const SharedMatrix&                H);

/// Post-SCF: fill the per-L Fock cache (reel.F_MO_*, reel.E_Fa/Fb_per_L,
/// reel.V_xc_*_sa, reel.E_xc_sa, reel.tr_D_Vxc_*_per_L) for every studio L not
/// already covered by `program`. The SCF loop only built these for the program
/// L set, but each edit_list's SI Hamiltonian reads SI L's outside it.
/// Synthesises a cassette over the missing L's and reuses
/// build_microstate_xc + build_sa_focks_MO. The JK / RV cache from the
/// last SCF iter is reused (no build_jk_cache call) since Ca / Da are unchanged.
///
/// Pre:
///   reel.Ca_fock_transform = SCF-snapshot Ca (set per SCF iter by the caller);
///     reused for AO->MO so SI L's share the program L's MO basis.
///   reel JK cache (J_core/J_act/...) valid from the last SCF iter.
/// Post:
///   reel Fock-cache slots filled for the gap run_microstates \ program
///   (the SI L's referenced by an edit_list but not built during SCF).
void fill_missing_si_focks(
    arch::Reel&                        reel,
    const arch::Cassette&              program,
    const std::vector<int>&            run_microstates,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    const std::shared_ptr<psi::UV>&    uv_potential,
    const SharedMatrix&                C_core_active_buffer,
    const Dimension&                   nsopi,
    psi::JK&                           jk,
    const SharedMatrix&                H);

/// Populate E_micro[Ls] for studio L's listed in cassette.microstates_to_build_F_MO
/// but NOT in program.microstates_to_build_F_MO. Reads cached per-L Fock scalars
/// (reel.E_Fa_per_L / E_Fb_per_L) and XC scalars (reel.tr_D_Vxc_a/b_per_L, reel.E_xc_sa)
/// populated by the SA Fock pipeline for all studio L's. No JK or XC compute calls.
///
/// The full Fock pipeline (director::build_microstate_xc +
/// director::build_sa_focks_MO) already builds F_AO/F_MO and computes
/// V_xc/E_xc/tr_D_Vxc for every L the cassette lists — occupation bitmasks are
/// taken from studio.data->microstates[L] directly. compute_sa_energies writes
/// E_micro[L] for the program (SA) pool; this function writes the remaining
/// SI portion (cassette \ program) using the same cached scalars.
///
/// Pre:
///   reel.E_Fa_per_L / .E_Fb_per_L / .tr_D_Vxc_a/b_per_L sized n_microstates and
///   populated for SI L's by director::build_sa_focks_MO + build_microstate_xc.
///   reel.E_xc_sa sized n_microstates when needs_xc.
///   base_densities indexed by occupation bitmask (size 2^M).
/// Post:
///   E_micro[Ls] written for Ls in cassette \ program.
void build_si_microstate_focks(const arch::Reel&                  reel,
                               const arch::Cassette&              cassette,
                               const arch::Cassette&              program,
                               const SharedMatrix&                H,
                               double                             nuclear_repulsion,
                               const std::vector<SharedMatrix>&   base_densities,
                               bool                               needs_xc,
                               std::vector<double>&               E_micro);

/// Build coupling Fock F_reks_MO (zeroed, then upper-triangle accumulated,
/// then symmetrized) and accumulate Lagrangian multipliers in
/// reel.lagrangians. Driven over the SCF pool program.microstates();
/// an inactive microstate cannot contribute because it is not in the list.
///
/// Pre:
///   reel.fon_state is current (set via active_space->set_n_fon / set_m_fon).
///   F_MO_alpha_sa[L], F_MO_beta_sa[L] populated by director::build_sa_focks_MO.
///   C_micro[L] populated by director::compute_weights; size = studio.data->n_microstates.
/// Post:
///   F_reks_MO is symmetric, MO-basis coupling Fock.
///   reel.lagrangians resized to studio.data->n_lagrangian_pairs and filled.
void assemble_F_reks_MO(arch::Reel&                        reel,
                        const arch::Cassette&              program,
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
