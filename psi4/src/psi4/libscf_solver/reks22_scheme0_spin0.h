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

namespace psi {
namespace reks {
namespace arch {

// REKS(2,2) Scheme 0 Spin 0 Studio: covers 2SA/2SI/3SI subclasses with MAX
// dimensions (n_micro=4, n_cfg=3, n_n_geminals=1, n_m_geminals=1, n_lagr=1).
//
// Config K indices:
//   0 = PPS1 (Perfectly-Paired Singlet)
//   1 = OSS1 (Open-Shell Singlet)
//   2 = DES1 (Doubly-Excited Singlet, SI-only)
//
// Microstate L indices:
//   0 = |a,a_|  closed-shell orb 0
//   1 = |b,b_|  closed-shell orb 1
//   2 = |a,b_|  open-shell ms=0
//   3 = |a,b|   open-shell ms=+1

StudioRef make_studio_reks22_scheme0_spin0();

}  // namespace arch
}  // namespace reks
}  // namespace psi
