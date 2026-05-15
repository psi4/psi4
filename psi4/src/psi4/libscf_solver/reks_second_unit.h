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

#include <vector>

namespace psi {
namespace reks {
namespace second_unit {

/// Second-Unit-local clone of Reel.fon_state. Caller decides whether to
/// overwrite reel.fon_state with these for downstream Editor / Colorist
/// or keep them per-cassette for independence (view-final §3.3).
struct PostSCFState {
    std::vector<arch::GeminalFON> n_fons;
    std::vector<arch::GeminalFON> m_fons;
};

/// Per-cassette FON optimization (state-specific FON relaxation before
/// SI build).  Currently performs:
///   - Clone of reel_snapshot.fon_state into the returned PostSCFState.
///
/// For studio-active variants today (REKS(2,2) scheme=0 spin=0) all
/// geminals are scheme==0 and are SA-optimized in the SCF; the legacy
/// REKSActiveSpace::optimize_*_post_scf path early-returns on
/// (scheme == 0) (see reks_active_space.cc:1153, 1302) so the SCF-converged
/// FONs ARE the post-SCF answer. The clone matches that no-op behaviour.
///
/// For scheme>0 variants (REKS(4,4) scheme=1, REKS(6,6) extras) the legacy
/// optimize_*_post_scf path is still invoked from REKS::compute_si and
/// mutates active_space_ in-place.  Wiring those variants through Studio
/// requires Studio-pure geminal-energy derivatives and a primary-K lookup
/// emitted by SSR codegen; that is out of scope for risk5.
///
/// Per the architecture (view-final §3.3) optimize_fons must NOT write
/// back into reel.fon_state; the per-cassette PostSCFState is returned by
/// value.  Cheap: each vector is sized by studio.data->n_n_geminals /
/// n_m_geminals (<= 3 for REKS(6,6)).
PostSCFState optimize_fons(const arch::StudioRef& studio,
                           const arch::Reel&      reel_snapshot,
                           const arch::Cassette&  edit_list);

}  // namespace second_unit
}  // namespace reks
}  // namespace psi
