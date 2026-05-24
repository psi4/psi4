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

/// Aggregate per-K weights into the legacy-sized C_L vector. The SCFExtras
/// hs overlay adds an HS slot when active. reel.fon_state must be current;
/// active_space->set_n_fon / set_m_fon write through to reel.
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

/// State-averaged energy scalar:
///   E_SA = sum_L C_micro[L] * E_micro[L]
/// where C_micro already includes the HS overlay (added by
/// director::compute_weights). Mirrors the REKS::compute_E first loop
/// (reks.cc:6331-6335).
///
/// studio/reel/program/hs are accepted for symmetry with the other director
/// helpers; they are not consumed in the body. C_micro is required to have
/// the legacy-equivalent size (n_microstates + HS slot when n_orb>2).
double compute_E_SA(const arch::StudioRef&     studio,
                    const arch::Reel&          reel,
                    const arch::Cassette&      program,
                    const arch::SCFExtras&     hs,
                    const std::vector<double>& E_micro,
                    const std::vector<double>& C_micro);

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

/// Build the 2^M base density matrices indexed by occupation bitmask:
///   D_base[0]   = sum_{c<Ncore} c_c c_c^T  (core-only density)
///   D_base[p]   = D_base[0] + sum_{i: p>>i & 1} c_act_i c_act_i^T
/// Mirrors REKS::build_base_densities (reks.cc:2746-2799). Reads only Ca and
/// the active-MO mapping; FON state is not consumed.
///
/// Pre:
///   reel.base_densities sized to 2^studio.data->n_active_orbitals (allocate_reel).
///   active_mo: MO indices of the active orbitals (size = n_active).
///   Ca: SO-basis MO coefficients (only first Ncore + n_active columns read).
/// Post:
///   reel.base_densities[p] populated for p in [0, 2^M); REKS::base_densities_
///   aliases reel.base_densities (set in allocate_reks_matrices) so downstream
///   readers (assemble_K_pattern, compute_si, compute_sa_energies) see writes.
void build_base_densities(const arch::StudioRef&  studio,
                          arch::Reel&             reel,
                          int                     Ncore,
                          const std::vector<int>& active_mo,
                          const SharedMatrix&     Ca);

/// JK + XC pre-loop setup for the SA per-microstate Fock pipeline. Mirrors
/// the head of REKS::build_sa_focks (reks.cc:3197-3475): builds the JK batch
/// over [C_core?, c_act_0..N-1, C_occ], populates per-orbital JK cache in
/// reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act, fills the closed-shell
/// HF DIIS slot (J_at_c_occ, K_at_c_occ, wK_at_c_occ, plus mutates G_for_DIIS
/// in place: G = 2J - alpha K - beta wK + Va_RV), runs RV closed-shell XC
/// into Va_out and reads xc_E_rv / vv10_E_rv, then runs UV per-microstate XC
/// over the occupations derived from studio.data->microstates and writes
/// V_xc_alpha_sa[L] / V_xc_beta_sa[L] / E_xc_sa[L]. Finally caches
/// reel.tr_D_Vxc_a_per_L[L] / reel.tr_D_Vxc_b_per_L[L] = D_a/b . V_xc_a/b.
///
/// Pre:
///   reel.base_densities populated by director::build_base_densities.
///   C_occ_cache: SO-basis occupied orbital block (Ncore + n_active + ?).
///   C_core_active_buffer: filled by REKS::fill_C_core_active() before call.
/// Post:
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated (clones of
///     jk's internal buffers; legacy J_core_/K_core_/... are aliased by the
///     dispatch wrapper after this returns).
///   J_at_c_occ/K_at_c_occ/wK_at_c_occ aliased to jk's internal buffers at
///     the C_occ slot (caller assigns to HF::J_/K_/wK_).
///   G_for_DIIS = 2J - alpha K - beta wK (+ Va_out if needs_xc).
///   V_xc_alpha_sa[L] / V_xc_beta_sa[L] / E_xc_sa[L] populated for L in
///     [0, studio.data->n_microstates) when needs_xc, else untouched.
///   reel.tr_D_Vxc_a_per_L / reel.tr_D_Vxc_b_per_L populated; zeroed when
///     !needs_xc.
void build_microstate_focks_AO(
    const arch::StudioRef&        studio,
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
    const std::shared_ptr<psi::UV>&  uv_potential,
    const SharedMatrix&           C_core_active_buffer,
    const Dimension&              nsopi,
    std::vector<SharedMatrix>&    V_xc_alpha_sa,
    std::vector<SharedMatrix>&    V_xc_beta_sa,
    std::vector<double>&          E_xc_sa,
    SharedMatrix&                 J_at_c_occ,
    SharedMatrix&                 K_at_c_occ,
    SharedMatrix&                 wK_at_c_occ,
    SharedMatrix                  G_for_DIIS,
    double&                       xc_E_rv,
    double&                       vv10_E_rv);

/// Per-microstate AO Fock assembly + AO->MO transform for the SA pipeline.
/// Mirrors the L-loop body of REKS::build_sa_focks (reks.cc:3475-3553):
/// snapshots Ca into reel.Ca_fock_transform (and writes Ca_fock_transform_out
/// for legacy aliasing), then for each L in [0, studio.data->n_microstates)
/// builds the AO Fock into reel.F_alpha/beta_AO_buffer scratch:
///   F_AO = H + J_pattern[alpha_idx | beta_idx] - alpha K_pattern - beta wK_pattern (+ V_xc[L])
/// where J_pattern accumulates 2 * J_core (when Ncore>0) plus J_act[i] for
/// each active orbital i with bit i set in alpha_idx OR beta_idx, and
/// K_pattern / wK_pattern accumulate K_core + sum_{i in mask} K_act[i] etc.
/// Caches reel.E_Fa_per_L[L] = D_alpha . F_alpha_AO and
/// reel.E_Fb_per_L[L] = D_beta . F_beta_AO before the AO Fock is overwritten,
/// then transforms AO -> MO into reel.F_MO_alpha[L] and reel.F_MO_beta[L].
///
/// Pre:
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated by
///     director::build_microstate_focks_AO.
///   reel.base_densities populated by director::build_base_densities.
///   V_xc_alpha_sa / V_xc_beta_sa populated by build_microstate_focks_AO when
///     functional.needs_xc().
/// Post:
///   reel.Ca_fock_transform = Ca clone; Ca_fock_transform_out aliased same.
///   reel.F_MO_alpha[L] / reel.F_MO_beta[L] populated; legacy
///     F_MO_alpha_[L] / F_MO_beta_[L] aliased at allocate time.
///   reel.E_Fa_per_L[L] / reel.E_Fb_per_L[L] populated.
void build_sa_focks_MO(
    const arch::StudioRef&             studio,
    arch::Reel&                        reel,
    int                                Ncore,
    const std::vector<int>&            active_mo,
    const SharedMatrix&                Ca,
    SharedMatrix&                      Ca_fock_transform_out,
    psi::SuperFunctional&              functional,
    psi::JK&                           jk,
    const SharedMatrix&                H,
    const std::vector<SharedMatrix>&   V_xc_alpha_sa,
    const std::vector<SharedMatrix>&   V_xc_beta_sa);

/// Populate E_micro[Ls] for studio L's listed in cassette.microstates_to_build_F_MO
/// but NOT in program.microstates_to_build_F_MO. Reads cached per-L Fock scalars
/// (reel.E_Fa_per_L / E_Fb_per_L) and XC scalars (reel.tr_D_Vxc_a/b_per_L, E_xc_sa)
/// populated by the SA Fock pipeline for all studio L's. No JK or XC compute calls.
///
/// The full Fock pipeline (director::build_microstate_focks_AO +
/// director::build_sa_focks_MO) already builds F_AO/F_MO and computes
/// V_xc/E_xc/tr_D_Vxc for every L in [0, studio.data->n_microstates) — including
/// SI L's, since occupation bitmasks are taken from studio.data->microstates[L]
/// directly. compute_sa_energies writes E_micro[L] for the SA prefix only;
/// this function writes the remaining SI portion using the same cached scalars.
///
/// Pre:
///   reel.E_Fa_per_L / .E_Fb_per_L / .tr_D_Vxc_a/b_per_L sized n_microstates and
///   populated for SI L's by director::build_sa_focks_MO + build_microstate_focks_AO.
///   E_xc_sa sized n_microstates when needs_xc.
///   base_densities indexed by occupation bitmask (size 2^M).
/// Post:
///   E_micro[Ls] written for Ls in cassette \ program.
void build_si_microstate_focks(const arch::StudioRef&             studio,
                               const arch::Reel&                  reel,
                               const arch::Cassette&              cassette,
                               const arch::Cassette&              program,
                               const SharedMatrix&                H,
                               double                             nuclear_repulsion,
                               const std::vector<SharedMatrix>&   base_densities,
                               const std::vector<double>&         E_xc_sa,
                               bool                               needs_xc,
                               std::vector<double>&               E_micro);

/// Build coupling Fock F_reks_MO (zeroed, then upper-triangle accumulated,
/// then symmetrized) and accumulate Lagrangian multipliers in
/// reel.lagrangians. Byte-identical port of the per-L
/// REKSActiveSpace::fock_sa_to_macro body (reks_active_space.cc:522-622),
/// driven over L in [0, studio.data->n_microstates).
///
/// Pre:
///   reel.fon_state is current (set via active_space->set_n_fon / set_m_fon).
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
