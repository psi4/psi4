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
namespace scf {

/// Aggregate per-K weights into the catalog-sized C_L vector. reel.fon_state
/// must be current (host set_n_fon_vector / set_m_fon_vector write reel.fon_state).
void compute_weights(const studio::Reel&       reel,
                     const studio::Cassette&   sa_cassette,
                     std::vector<double>&    C_L);

/// State-averaged energy scalar, summed over the SCF pool:
///   E_SA = sum_{L in sa_cassette.microstates()} C_L[L] * E_L[L]
/// (C_L produced by scf::compute_weights). An inactive microstate
/// cannot contribute because it is not in the list.
double compute_E_SA(const studio::Cassette&      sa_cassette,
                    const std::vector<double>& E_L,
                    const std::vector<double>& C_L);

/// Effective FON for every active orbital, exact from the SA ensemble:
///   f_i = (1/2) * sum_K w_K * sum_L C_L^(K)(fons) * (alpha[i] + beta[i])
/// `f_eff` is resized to n_active_orbitals. C_L^(K) is evaluated once per config
/// and reused across orbitals.
void compute_all_f_eff(const studio::Cassette&     sa_cassette,
                       const studio::FONSnapshot&  fons,
                       std::vector<double>&        f_eff);

/// Per-microstate energy decomposition, returned in full so callers can both
/// store the total and report the breakdown.
struct MicrostateEnergy {
    double total;          // E_1e + E_2e + E_nuc (+ xc_correction)
    double E_1e;           // tr(Da H) + tr(Db H)
    double E_2e;           // 1/2 (E_Fa + E_Fb - E_1e)
    double xc_correction;  // E_xc[L] - 1/2 tr(D V_xc)[L]; 0 when apply_xc is false
};

/// Energy of microstate L from the cached Fock scalars (reel.E_Fa_L/E_Fb_L) and
/// base densities (reel.base_densities[alpha_idx/beta_idx]). xc_correction is
/// applied iff apply_xc; pass needs_xc && uv_potential present.
MicrostateEnergy microstate_energy(const studio::Reel& reel, int L,
                                   int alpha_idx, int beta_idx,
                                   const SharedMatrix& H, double E_nuc,
                                   bool apply_xc);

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
///     run-wide active microstate set (CallSheet::referenced_bitmask).
///   active_mo: MO indices of the active orbitals (size = n_active).
///   Ca: SO-basis MO coefficients (only first Ncore + n_active columns read).
/// Post:
///   reel.base_densities[p] populated for p in referenced_bitmasks (and 0);
///   downstream readers (build_sa_focks_MO, compute_si, compute_sa_energies)
///   read reel.base_densities directly.
void build_base_densities(const studio::Cassette&   cassette,
                          const std::vector<int>& referenced_bitmasks,
                          studio::Reel&             reel,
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
/// scf::build_microstate_xc (per-L UV XC) and
/// scf::build_sa_focks_MO (per-L AO Fock assembly + AO->MO). SCF iter
/// calls this once per iteration; post-SCF reuses the cache from the last
/// SCF iter without re-invoking jk or RV.
///
/// Pre:
///   reel.base_densities populated by scf::build_base_densities.
///   C_occ_cache: SO-basis occupied orbital block.
/// Post:
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated.
///   J_at_c_occ/K_at_c_occ/wK_at_c_occ aliased to jk's C_occ slot.
///   G_for_DIIS assembled.
///   vv10_E_rv populated when needs_xc, else 0.
///   Va_out populated with closed-shell V_a when needs_xc.
void build_jk_cache(
    const studio::Cassette&         cassette,
    studio::Reel&                   reel,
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
    double&                       vv10_E_rv);

/// Per-L UV XC pass for the SA microstate Fock pipeline. UV-XCs over the L
/// set cassette.microstates_active using occupations derived from
/// catalog.data->microstates, writing reel.V_xc_alpha_L[L] / reel.V_xc_beta_L[L]
/// / reel.E_xc_L[L] for those L's. Caches reel.tr_D_Vxc_a/b_L[L] = D_a/b . V_xc.
/// L-independent closed-shell RV is handled by scf::build_jk_cache (SCF-only).
///
/// Allocations of reel.V_xc_alpha_L/V_xc_beta_L/E_xc_L/tr_D_Vxc_*_L
/// stay sized to catalog.data->n_microstates (stable slot indexing); only the
/// cassette-listed slots are filled per call. Post-SCF calls reuse the SCF
/// JK cache and call this directly to fill missing L's.
///
/// Pre:
///   reel.base_densities populated by scf::build_base_densities.
///   C_core_active_buffer: filled by REKS::fill_C_core_active() before call.
/// `microstate_Ls` is the explicit work set (global catalog L), a subset of
/// `cassette`'s own pool; occupation is read via cassette.microstate(L), so the
/// owning cassette drives the build (the post-SCF gap passes each si_cassette its
/// own out-of-SCF-live-set L's).
/// Post:
///   reel.V_xc_alpha_L[L] / V_xc_beta_L[L] / E_xc_L[L] populated for L in
///     microstate_Ls when needs_xc.
///   reel.tr_D_Vxc_a/b_L populated for those L's; zeroed (whole array)
///     when !needs_xc and not yet allocated.
void build_microstate_xc(
    studio::Reel&                   reel,
    const studio::Cassette&         cassette,
    const std::vector<int>&         microstate_Ls,
    int                           Ncore,
    psi::SuperFunctional&         functional,
    const std::shared_ptr<psi::UV>&  uv_potential,
    const std::shared_ptr<psi::RV>&  rv_potential,
    const SharedMatrix&           C_core_active_buffer);

/// Which exchange terms enter the Fock and at what scale, read from the
/// functional + JK.
struct FockExchangePolicy {
    bool   apply_K  = false;   // is_x_hybrid && !reel.K_act.empty() && !wcombine
    double k_scale  = 0.0;     // functional.x_alpha()
    bool   apply_wK = false;   // is_x_lrc && !reel.wK_act.empty()
    double wk_scale = 0.0;     // wcombine ? 1.0 : functional.x_beta()
};
FockExchangePolicy fock_exchange_policy(const studio::Reel& reel,
                                        psi::SuperFunctional& functional,
                                        psi::JK& jk);

/// Add the Coulomb pattern to out: out += wJcore*J_core + sum_i wJ[i]*J_act[i].
/// J_core added only when Ncore>0 and present; wJ has length n_active.
void add_coulomb_pattern(SharedMatrix out, const studio::Reel& reel,
                         int Ncore, int n_active, double wJcore, const double* wJ);

/// Subtract the exchange pattern from out, per policy:
///   out -= k_scale *(wKcore*K_core  + sum_i wK[i]*K_act[i])   when pol.apply_K
///   out -= wk_scale*(wKcore*wK_core + sum_i wK[i]*wK_act[i])  when pol.apply_wK.
/// wK has length n_active; core terms added only when Ncore>0 and present.
void add_exchange_pattern(SharedMatrix out, const studio::Reel& reel,
                          int Ncore, int n_active,
                          const FockExchangePolicy& pol, double wKcore, const double* wK);

/// Per-microstate AO Fock assembly + compact AO->MO transform for the SA pipeline.
/// For each L in microstate_Ls:
///   - assembles F_AO = H + J_pattern + (hybrid)*K_pattern + (lrc)*wK_pattern + V_xc[L]
///   - caches reel.E_Fa/Fb_L[L] = D_a/b . F_AO
///   - extracts the compact MO Fock (full diagonal + active rows) into
///     reel.F_MO_diag_*_L[L] / reel.F_MO_arows_*_L[L].
/// Consumers read only the diagonal and active rows of F_MO; the off-diagonal
/// bulk (uniform-weight) is supplied separately by REKS::build_F_acc_MO, so it
/// is never materialized here. The transform reads reel.Ca_fock_transform; the
/// caller sets it (a clone of the Fock-basis Ca) once before the call.
/// `microstate_Ls` is the explicit work set (global catalog L); `cassette`
/// supplies catalog capabilities only. SI-gap microstates also need their active
/// rows (read by si::compute_studio_deltas), so the MO step runs for every L.
///
/// Pre:
///   reel.Ca_fock_transform = clone of the Fock-basis Ca (set by caller).
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated by
///     scf::build_jk_cache.
///   reel.base_densities populated by scf::build_base_densities.
///   reel.V_xc_alpha_L / reel.V_xc_beta_L populated for those L's by
///     build_microstate_xc when functional.needs_xc().
/// Post:
///   reel.E_Fa_L[L] / reel.E_Fb_L[L] populated for the L's.
///   reel.F_MO_diag_*_L[L] / reel.F_MO_arows_*_L[L] populated for the L's.
void build_sa_focks_MO(
    studio::Reel&                        reel,
    const studio::Cassette&              cassette,
    const std::vector<int>&              microstate_Ls,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    psi::JK&                           jk,
    const SharedMatrix&                H);

/// Post-SCF: fill the per-L Fock cache (reel.F_MO_*, reel.E_Fa/Fb_L,
/// reel.V_xc_*_L, reel.E_xc_L, reel.tr_D_Vxc_*_L) for the SI microstates the SCF
/// loop did not build. SCF built only the sa_cassette L set; each si_cassette's
/// SI Hamiltonian reads SI L's outside it. Iterates `si_cassettes`: for each, the
/// microstates not in the SCF live set (Cassette::active on sa_cassette) and not
/// yet built this pass are passed as the work set to build_microstate_xc +
/// build_sa_focks_MO, driven by that si_cassette's own pool (no out-of-pool
/// occupation reads). The JK / RV cache from the last SCF iter is reused (no
/// build_jk_cache call) since Ca / Da are unchanged.
///
/// Pre:
///   reel.Ca_fock_transform = SCF-snapshot Ca (set per SCF iter by the caller);
///     reused for AO->MO so SI L's share the sa_cassette L's MO basis.
///   reel JK cache (J_core/J_act/...) valid from the last SCF iter.
/// Post:
///   reel Fock-cache slots filled for each si_cassette's microstates that are not
///   in sa_cassette (the SI L's referenced by an si_cassette but not built during SCF).
void fill_missing_si_focks(
    studio::Reel&                          reel,
    const studio::Cassette&                sa_cassette,
    const std::vector<studio::Cassette>&   si_cassettes,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    const std::shared_ptr<psi::UV>&    uv_potential,
    const std::shared_ptr<psi::RV>&    rv_potential,
    const SharedMatrix&                C_core_active_buffer,
    psi::JK&                           jk,
    const SharedMatrix&                H);

/// Populate E_L[Ls] for catalog L's listed in cassette.microstates_active
/// but NOT in sa_cassette.microstates_active. Reads cached per-L Fock scalars
/// (reel.E_Fa_L / E_Fb_L) and XC scalars (reel.tr_D_Vxc_a/b_L, reel.E_xc_L)
/// populated by the SA Fock pipeline for all catalog L's. No JK or XC compute calls.
///
/// The full Fock pipeline (scf::build_microstate_xc +
/// scf::build_sa_focks_MO) already builds F_AO/F_MO and computes
/// V_xc/E_xc/tr_D_Vxc for every L the cassette lists -- occupation bitmasks are
/// taken from cassette.microstate(L). compute_sa_energies writes
/// E_L[L] for the sa_cassette (SA) pool; this function writes the remaining
/// SI portion (cassette \ sa_cassette) using the same cached scalars.
///
/// Pre:
///   reel.E_Fa_L / .E_Fb_L / .tr_D_Vxc_a/b_L sized n_total_microstates and
///   populated for SI L's by scf::build_sa_focks_MO + build_microstate_xc.
///   reel.E_xc_L sized n_total_microstates when needs_xc.
///   reel.base_densities indexed by occupation bitmask (size 2^M).
/// Post:
///   E_L[Ls] written for Ls in cassette \ sa_cassette.
void build_si_microstate_focks(const studio::Reel&                  reel,
                               const studio::Cassette&              cassette,
                               const studio::Cassette&              sa_cassette,
                               const SharedMatrix&                H,
                               double                             nuclear_repulsion,
                               bool                               needs_xc,
                               std::vector<double>&               E_L);

/// Build coupling Fock F_reks_MO (zeroed, then upper-triangle accumulated,
/// then symmetrized) and accumulate Lagrangian multipliers in
/// reel.lagrangians. Driven over the SCF pool sa_cassette.microstates();
/// an inactive microstate cannot contribute because it is not in the list.
///
/// Pre:
///   reel.fon_state is current (set via host set_n_fon_vector / set_m_fon_vector).
///   reel.F_MO_diag_*_L[L] / F_MO_arows_*_L[L] populated by scf::build_sa_focks_MO,
///   reel.F_acc_MO populated by REKS::build_F_acc_MO (supplies the uniform bulk).
///   C_L[L] populated by scf::compute_weights; size = catalog.data->n_microstates.
/// Post:
///   F_reks_MO is symmetric, MO-basis coupling Fock.
///   reel.lagrangians resized to catalog.data->n_lagrangian_pairs and filled.
void assemble_F_reks_MO(studio::Reel&                        reel,
                        const studio::Cassette&              sa_cassette,
                        const std::vector<double>&         C_L,
                        const std::vector<int>&            active_mo,
                        int                                Ncore,
                        int                                N,
                        SharedMatrix                       F_reks_MO);

}  // namespace scf
}  // namespace reks
}  // namespace psi
