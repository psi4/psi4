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

#include "reks_second_unit.h"

namespace psi {
namespace reks {
namespace second_unit {

PostSCFState optimize_fons(const arch::StudioRef& studio,
                           const arch::Reel&      reel_snapshot,
                           const arch::Cassette&  edit_list) {
    (void)studio;
    (void)edit_list;

    PostSCFState out;
    out.n_fons = reel_snapshot.fon_state.n_fons;
    out.m_fons = reel_snapshot.fon_state.m_fons;
    return out;
}

}  // namespace second_unit
}  // namespace reks
}  // namespace psi
