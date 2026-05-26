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
    Catalog catalog;  // forward reference for sizes

    // Orbitals (filled by REKS::form_C; aliased to HF Ca_/Cb_)
    SharedMatrix Ca;
    SharedMatrix Cb;
    SharedMatrix Ca_fock_transform;

    // FON state (D1: lives in Reel for migrated variants)
    FONSnapshot fon_state;

    // Per-microstate runtime
    std::vector<double>       E_L;
    std::vector<double>       C_L;
    std::vector<SharedMatrix> F_MO_alpha_L;
    std::vector<SharedMatrix> F_MO_beta_L;

    // AO Focks (D2 from reel-storage-shape, already in v4)
    SharedMatrix F_alpha_AO_buffer;
    SharedMatrix F_beta_AO_buffer;

    // Cached per-L scalars
    std::vector<double> E_Fa_L;
    std::vector<double> E_Fb_L;
    std::vector<double> tr_D_Vxc_a_L;
    std::vector<double> tr_D_Vxc_b_L;

    // Per-microstate XC potentials/energies (catalog-indexed slots; only the
    // cassette L's are written per build_microstate_xc call).
    std::vector<SharedMatrix> V_xc_alpha_L;
    std::vector<SharedMatrix> V_xc_beta_L;
    std::vector<double>       E_xc_L;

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

    // [KKK] true after SCF; assemble_F_reks_MO must not run again.
    bool lagrangians_frozen = false;

    // Active MO ERI storage, built once per geometry; consumed by REKS-runtime
    // compute_deltas() before Catalog compute_H_offdiag call.
    std::shared_ptr<::psi::reks::ActiveEriTiles> active_eri;

    // Scratch
    SharedMatrix J_buffer;
    SharedMatrix temp_buffer;
};

void allocate_reel(Reel& reel,
                   Catalog catalog,
                   const Dimension& nsopi,
                   int nso);

/// Allocate the expensive per-microstate objects for the SCF live set, before
/// SCF (staged allocation):
///   - F_MO_alpha_L[L], F_MO_beta_L[L] (nso x nso) for L in plan.sa_active
///   - base_densities[p] (nsopi x nsopi) for p in plan.referenced_bitmask and
///     for the core-only seed p=0 (always, since it seeds every pattern)
/// Inactive L and unreferenced bitmasks stay null. Indices stay global; no remap.
/// Called once at init after the CallSheet is built, before allocate_reel's aliases
/// are captured by the host.
void allocate_active_matrices(Reel&            reel,
                              const CallSheet&   plan,
                              const Dimension& nsopi,
                              int              nso);

/// Allocate the SI-only Fock matrices at the SCF->PostSCF boundary: F_MO_alpha_L[L],
/// F_MO_beta_L[L] (nso x nso) for L in plan.si_sa_active that are NOT in
/// plan.sa_active (the gap). These need the converged SCF orbitals and so cannot
/// be filled earlier. base densities are not staged (referenced bitmasks span the
/// whole run and are allocated up front by allocate_active_matrices). The caller
/// must refresh any host-side alias of reel.F_MO_alpha_L/beta after this call.
void allocate_si_gap(Reel&          reel,
                     const CallSheet& plan,
                     int            nso);

/// RAII overlay for reel.fon_state. Replaces fon_state with the supplied
/// snapshot on construction and restores the previous one on destruction.
/// Non-copyable, non-movable: lifetime is tied to a single scope.
class FonStateScope {
    Reel& reel_;
    FONSnapshot saved_;

public:
    FonStateScope(Reel& r, const FONSnapshot& overlay)
        : reel_(r), saved_(r.fon_state) {
        reel_.fon_state = overlay;
    }

    FonStateScope(Reel& r, FONSnapshot&& overlay)
        : reel_(r), saved_(std::move(r.fon_state)) {
        reel_.fon_state = std::move(overlay);
    }

    ~FonStateScope() { reel_.fon_state = std::move(saved_); }

    FonStateScope(const FonStateScope&) = delete;
    FonStateScope& operator=(const FonStateScope&) = delete;
    FonStateScope(FonStateScope&&) = delete;
    FonStateScope& operator=(FonStateScope&&) = delete;
};

}  // namespace studio
}  // namespace reks
}  // namespace psi
