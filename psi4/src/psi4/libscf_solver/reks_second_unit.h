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

#include <vector>

namespace psi {
namespace reks {
namespace second_unit {

/// Per-edit-list FON output. Returned by value; caller writes it where needed.
struct PostSCFState {
    std::vector<arch::GeminalFON> n_fons;
    std::vector<arch::GeminalFON> m_fons;
};

/// State-specific FON relaxation for one edit_list.
/// Clones fons_initial, runs per-K-group N-dim NR (multistart corner-points,
/// outer Gauss-Seidel) on each scheme>0 n- and m-geminal that the cassette
/// reads, returns the result. fons_initial is not mutated.
/// E_micro: per-microstate energy vector in Studio basis.
/// debug_level: 0 = silent; >=1 prints per-K-group NR trace + per-outer delta.
PostSCFState optimize_fons(const arch::StudioRef&     studio,
                           const arch::Cassette&      edit_list,
                           const arch::FONSnapshot&   fons_initial,
                           const std::vector<double>& E_micro,
                           int                        debug_level = 0);

}  // namespace second_unit
}  // namespace reks
}  // namespace psi
