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

#include "psi4/libmints/dimension.h"
#include "psi4/libmints/matrix.h"

#include <memory>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace studio {

struct Reel {
    /// Owned SCF-MO snapshot (clone/copy of Ca_).
    SharedMatrix Ca_fock_transform;

    /// One FONSnapshot per run sector, index = sector ordinal. Sized by the host
    /// from its declared-sector list; each entry's layer count follows that
    /// sector's n_generations.
    std::vector<FONSnapshot> fon_state;

    /// Per-microstate energy E_L[L] and weight C_L[L]; E_SA = sum_L C_L[L] E_L[L].
    std::vector<double>       E_L;
    std::vector<double>       C_L;

    /// Per-microstate MO Fock, stored as diagonal + active rows only. Sized lazily
    /// per-L to nmo at first Fock build.
    ///   F_MO_diag_*_L[L]  : length nmo (full MO diagonal).
    ///   F_MO_arows_*_L[L] : n_active x nmo (active rows, all columns).
    std::vector<std::vector<double>> F_MO_diag_a_L;
    std::vector<std::vector<double>> F_MO_diag_b_L;
    std::vector<SharedMatrix>        F_MO_arows_a_L;
    std::vector<SharedMatrix>        F_MO_arows_b_L;

    /// C_L-weighted accumulated AO Fock, Sum_L C_L (Fa_AO_L + Fb_AO_L).
    SharedMatrix F_acc_AO;   ///< AO accumulator (nso x nso)
    SharedMatrix F_acc_MO;   ///< C^T F_acc_AO C (nmo x nmo); sized lazily to nmo

    /// AO Fock buffers, reused each L.
    SharedMatrix F_alpha_AO_buffer;
    SharedMatrix F_beta_AO_buffer;

    /// Cached per-L scalars.
    ///   E_Fa_L/E_Fb_L    : tr(D_a.F_a) / tr(D_b.F_b), incl. tr(D.Vxc) when XC is active.
    ///   tr_D_Vxc_a_L/b_L : tr(D_a.Vxc_a) / tr(D_b.Vxc_b).
    std::vector<double> E_Fa_L;
    std::vector<double> E_Fb_L;
    std::vector<double> tr_D_Vxc_a_L;
    std::vector<double> tr_D_Vxc_b_L;

    /// Per-microstate XC (grid-direct): the MO quantities of C^T V_xc^L C, active
    /// rows + diagonal only; the full AO V_xc^L is never formed. Vxc_arows sized
    /// lazily per-L to nmo at first Fock build; Vxc_diag is move-assigned from the
    /// engine output.
    std::vector<SharedMatrix>        Vxc_arows_a_L;  ///< [L] n_active x nmo
    std::vector<SharedMatrix>        Vxc_arows_b_L;
    std::vector<std::vector<double>> Vxc_diag_a_L;   ///< [L] length nmo
    std::vector<std::vector<double>> Vxc_diag_b_L;
    std::vector<double>       E_xc_L;

    /// C_L-weighted AO back-projection Sum_L C_L V_xc^L_{a,b}.
    SharedMatrix V_acc_xc_a;  ///< nso x nso
    SharedMatrix V_acc_xc_b;

    /// Coupling Fock.
    SharedMatrix F_reks;      ///< AO (nso x nso)
    SharedMatrix F_reks_MO;   ///< MO (nmo x nmo); lazy: null until first use

    /// Base densities (bitmask-indexed; size = 2^M)
    std::vector<SharedMatrix> base_densities;

    /// JK cache (lazy: null until first build)
    SharedMatrix              J_core;
    SharedMatrix              K_core;
    SharedMatrix              wK_core;
    std::vector<SharedMatrix> J_act;
    std::vector<SharedMatrix> K_act;
    std::vector<SharedMatrix> wK_act;

    /// Lagrangians (size catalog.data->n_lagrangian_pairs)
    std::vector<double> lagrangians;

    /// True after SCF; assemble_F_reks_MO must not run again.
    bool lagrangians_frozen = false;

    /// Scratch
    SharedMatrix J_buffer;
    SharedMatrix temp_buffer;
    SharedMatrix C_core_buffer;              ///< Ncore cols of Ca (nso x Ncore)
    std::vector<SharedMatrix> c_act_buffer;  ///< one MO column each (nso x 1)

    /// Pair-ERI buffers: run-constant shapes, refilled from Ca each iter.
    SharedMatrix              pair_eri_C_ext;     ///< [core | active] cols (nso x M)
    SharedMatrix              pair_eri_T;         ///< contraction buffer J_k*C_ext (nso x M)

    /// TRAH active-block rotation: run-constant shapes.
    SharedMatrix trah_K;           ///< antisymmetric K then exp(K_act) in place (n_act x n_act)
    SharedMatrix trah_Ca_act;      ///< gathered active columns of Ca (nso x n_act)
    SharedMatrix trah_Ca_act_rot;  ///< rotated active columns Ca_act * U (nso x n_act)
};

/// n_extra extends every per-L runtime array to n_microstates + n_extra so the
/// runtime SA extra determinants (global L >= n_microstates) get storage. The
/// catalog-derived sizes (base_densities = 2^M, lagrangians) are unchanged: an
/// extra determinant's occupation bitmask is a valid M-orbital pattern already
/// within 2^M.
void allocate_reel(Reel& reel,
                   Catalog catalog,
                   const Dimension& nsopi,
                   int nso,
                   int n_extra = 0);

/// Allocate the AO base densities, keyed on the CallSheet:
///   base_densities[p] (nsopi x nsopi) for p in plan.referenced_bitmask and for
///   the core-only seed p=0 (always, since it seeds every pattern).
/// The MO-sized per-L objects (F_MO_diag/arows, Vxc_arows/diag) are sized lazily
/// at first Fock build (nmo is set only after form_Shalf), not here.
/// Unreferenced bitmasks stay null. Indices stay global; no remap.
/// Precondition: allocate_reel has run; the 2^M base_densities pointer table
/// this indexes into already exists.
void allocate_active_matrices(Reel&            reel,
                              const CallSheet&   plan,
                              const Dimension& nsopi);

}  // namespace studio
}  // namespace reks
}  // namespace psi
