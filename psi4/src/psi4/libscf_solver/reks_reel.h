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

#include "psi4/libmints/dimension.h"
#include "psi4/libmints/matrix.h"

#include <memory>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace arch {

struct Reel {
    StudioRef studio;  // forward reference for sizes

    // Orbitals (filled by REKS::form_C; aliased to HF Ca_/Cb_)
    SharedMatrix Ca;
    SharedMatrix Cb;
    SharedMatrix Ca_fock_transform;

    // FON state (D1: lives in Reel for migrated variants)
    FONSnapshot fon_state;

    // Per-microstate runtime
    std::vector<double>       E_micro;
    std::vector<double>       C_micro;
    std::vector<SharedMatrix> F_MO_alpha;
    std::vector<SharedMatrix> F_MO_beta;

    // AO Focks (D2 from reel-storage-shape, already in v4)
    SharedMatrix F_alpha_AO_buffer;
    SharedMatrix F_beta_AO_buffer;

    // Cached per-L scalars
    std::vector<double> E_Fa_per_L;
    std::vector<double> E_Fb_per_L;
    std::vector<double> tr_D_Vxc_a_per_L;
    std::vector<double> tr_D_Vxc_b_per_L;

    // Per-microstate XC potentials/energies (studio-indexed slots; only the
    // cassette L's are written per build_microstate_xc call).
    std::vector<SharedMatrix> V_xc_alpha_sa;
    std::vector<SharedMatrix> V_xc_beta_sa;
    std::vector<double>       E_xc_sa;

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

    // Lagrangians (size studio.data->n_lagrangian_pairs)
    std::vector<double> lagrangians;

    // [KKK] true after SCF; assemble_F_reks_MO must not run again.
    bool lagrangians_frozen = false;

    // Active MO ERI storage, built once per geometry; consumed by REKS-runtime
    // compute_deltas() before Studio compute_H_offdiag call.
    std::shared_ptr<::psi::reks::ActiveEriTiles> active_eri;

    // Scratch
    SharedMatrix J_work;
    SharedMatrix Temp_work;
};

void allocate_reel(Reel& reel,
                   StudioRef studio,
                   const Dimension& nsopi,
                   int nso);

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

}  // namespace arch
}  // namespace reks
}  // namespace psi
