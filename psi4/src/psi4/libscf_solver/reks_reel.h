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
#include "reks_cassette.h"  // CallSheet (active-only allocation)

#include "psi4/libmints/dimension.h"
#include "psi4/libmints/matrix.h"

#include <memory>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace studio {

struct Reel {
    // Orbitals (filled by REKS::form_C; aliased to HF Ca_/Cb_)
    SharedMatrix Ca;
    SharedMatrix Cb;
    SharedMatrix Ca_fock_transform;

    // FON state (global geminal g; KB-scale)
    FONSnapshot fon_state;

    // Per-microstate runtime
    std::vector<double>       E_L;
    std::vector<double>       C_L;

    // Compact per-microstate MO Fock: consumers read only the full diagonal and
    // the active rows of F_MO_*_L; the off-diagonal bulk is consumed only at a
    // uniform weight and comes from F_acc_MO (single transform of the C_L-weighted
    // AO Fock sum). Allocated active-only for the si_sa_active ceiling.
    //   F_MO_diag_*_L[L]  : length nmo (full MO diagonal).
    //   F_MO_arows_*_L[L] : n_active x nmo (active rows, all columns).
    std::vector<std::vector<double>> F_MO_diag_a_L;
    std::vector<std::vector<double>> F_MO_diag_b_L;
    std::vector<SharedMatrix>        F_MO_arows_a_L;
    std::vector<SharedMatrix>        F_MO_arows_b_L;

    // C_L-weighted accumulated MO Fock, Sum_L C_L (Fa_MO_L + Fb_MO_L). Supplies
    // the uniform-weight off-diagonal blocks (assemble_F_reks_MO bulk = 0.5x,
    // build_generalized_fock core rows = 1x). Rebuilt once per form_F.
    SharedMatrix F_acc_AO;   // reusable AO accumulator (nso x nso)
    SharedMatrix F_acc_MO;   // transform of F_acc_AO (nso x nso)

    // Reusable per-L AO Fock buffers
    SharedMatrix F_alpha_AO_buffer;
    SharedMatrix F_beta_AO_buffer;

    // Cached per-L scalars
    std::vector<double> E_Fa_L;
    std::vector<double> E_Fb_L;
    std::vector<double> tr_D_Vxc_a_L;
    std::vector<double> tr_D_Vxc_b_L;

    // Per-microstate XC (grid-direct). The full AO V_xc^L is never formed:
    // the kernel UV::compute_V_microstates_mo emits only the MO quantities the SCF
    // consumes -- active rows (n_active x nmo) + diagonal (nmo) of C^T V_xc^L C --
    // plus the energy and self-trace scalars. Allocated active-only when needs_xc.
    std::vector<SharedMatrix>        Vxc_arows_a_L;  // [L] n_active x nmo
    std::vector<SharedMatrix>        Vxc_arows_b_L;
    std::vector<std::vector<double>> Vxc_diag_a_L;   // [L] length nmo
    std::vector<std::vector<double>> Vxc_diag_b_L;
    std::vector<double>       E_xc_L;

    // E1 accumulators: the single C_L-weighted AO back-projection Sum_L C_L V_xc^L_{a,b},
    // built once per build_microstate_xc, consumed by build_F_acc_MO for the F_acc bulk.
    SharedMatrix V_acc_xc_a;  // nso x nso
    SharedMatrix V_acc_xc_b;

    // Coupling Fock
    SharedMatrix F_reks;
    SharedMatrix F_reks_MO;     // lazy: created on first form_F

    // Base densities (bitmask-indexed; size = 2^M)
    std::vector<SharedMatrix> base_densities;

    // JK cache (lazy alloc on first build_sa_focks)
    SharedMatrix              J_core;
    SharedMatrix              K_core;
    SharedMatrix              wK_core;
    std::vector<SharedMatrix> J_act;
    std::vector<SharedMatrix> K_act;
    std::vector<SharedMatrix> wK_act;

    // Lagrangians (size catalog.data->n_lagrangian_pairs)
    std::vector<double> lagrangians;

    // True after SCF; assemble_F_reks_MO must not run again.
    bool lagrangians_frozen = false;

    // Scratch
    SharedMatrix J_buffer;
    SharedMatrix temp_buffer;
    SharedMatrix C_core_buffer;              // build_jk_cache: Ncore cols of Ca (nso x Ncore)
    std::vector<SharedMatrix> c_act_buffer;  // build_jk_cache: one MO column each (nso x 1)

    // compute_pair_eris (GVB-DIIS): run-constant shapes, refilled from Ca each iter.
    SharedMatrix              pair_eri_C_ext;     // [core | active] cols (nso x M)
    SharedMatrix              pair_eri_T;         // contraction buffer J_k*C_ext (nso x M)

    // combined_step TRAH rotation: active-block rotation, run-constant shapes.
    SharedMatrix trah_K;           // antisymmetric K then exp(K_act) in place (n_act x n_act)
    SharedMatrix trah_Ca_act;      // gathered active columns of Ca (nso x n_act)
    SharedMatrix trah_Ca_act_rot;  // rotated active columns Ca_act * U (nso x n_act)
};

// n_extra extends every per-L runtime array to n_microstates + n_extra so the
// runtime SA extra determinants (global L >= n_microstates) get storage. The
// catalog-derived sizes (fon_state, base_densities = 2^M, lagrangians) are
// unchanged: an extra determinant's occupation bitmask is a valid M-orbital
// pattern already within 2^M.
void allocate_reel(Reel& reel,
                   Catalog catalog,
                   const Dimension& nsopi,
                   int nso,
                   int n_extra = 0);

/// Allocate the active-only per-microstate objects, keyed on the CallSheet, for
/// L in plan.si_sa_active (the run ceiling). Contents are filled in stages by the
/// Crew (SA set each SCF iter, SI gap at the PostSCF boundary):
///   - compact MO Fock (F_MO_diag_*_L length nso, F_MO_arows_*_L n_active x nso)
///   - V_xc_*_L (nsopi x nsopi) only when needs_xc (DFT); HF leaves them null
///   - base_densities[p] (nsopi x nsopi) for p in plan.referenced_bitmask and
///     for the core-only seed p=0 (always, since it seeds every pattern)
/// Inactive L and unreferenced bitmasks stay null. Indices stay global; no remap.
/// Called once at init after the CallSheet is built, before allocate_reel's
/// aliases are captured.
void allocate_active_matrices(Reel&            reel,
                              const CallSheet&   plan,
                              const Dimension& nsopi,
                              int              n_active,
                              int              nso,
                              bool             needs_xc);

}  // namespace studio
}  // namespace reks
}  // namespace psi
