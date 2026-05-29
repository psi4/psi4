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
namespace studio {

// REKS(4,4) Scheme 1 Spin 0 Catalog: covers SA + SI subclasses with MAX
// dimensions (n_micro=37, n_cfg=18, n_n_geminals=4, n_m_geminals=4, n_lagr=6).
//
// Config K indices (def strings, catalog order):
//   0   PPS1         A[(core) Psi_0(a,c) * Psi_0(b,d) ]
//   1   OSS1         A[(core) Psi_1(a,c) * Psi_0(b,d) ]
//   2   OSS2         A[(core) Psi_0(a,c) * Psi_1(b,d) ]
//   3   PPS2         A[(core) Psi_0(a,d) * Psi_0(b,c) ]
//   4   OSS3         A[(core) Psi_1(a,d) * Psi_0(b,c) ]
//   5   OSS4         A[(core) Psi_0(a,d) * Psi_1(b,c) ]
//   6   DES1         A[(core) Psi_2(a,c) * Psi_0(b,d) ]
//   7   DES2         A[(core) Psi_0(a,c) * Psi_2(b,d) ]
//   8   DES3         A[(core) Psi_2(a,d) * Psi_0(b,c) ]
//   9   DES4         A[(core) Psi_0(a,d) * Psi_2(b,c) ]
//   10  OSS_DES1     A[(core) Psi_2(a,c) * Psi_1(b,d) ]
//   11  OSS_DES2     A[(core) Psi_1(a,c) * Psi_2(b,d) ]
//   12  OSS_DES3     A[(core) Psi_2(a,d) * Psi_1(b,c) ]
//   13  OSS_DES4     A[(core) Psi_1(a,d) * Psi_2(b,c) ]
//   14  DDES1        A[(core) Psi_2(a,c) * Psi_2(b,d) ]
//   15  DDES2        A[(core) Psi_2(a,d) * Psi_2(b,c) ]
//   16  DOSS_SPS1_0  A[(core) Psi_1(a,c) * Psi_1(b,d) ] <spin-projected>
//   17  DOSS_SPS1_1  A[(core) Psi_1(a,d) * Psi_1(b,c) ] <spin-projected>
//
// Microstate L indices:
//   0 = |a,a_,b,b_|  (CS)
//   1 = |a,a_,d,d_|  (CS)
//   2 = |b,b_,c,c_|  (CS)
//   3 = |c,c_,d,d_|  (CS)
//   4 = |a,a_,b,d_|  (OS)
//   5 = |a,a_,b,d|  (OS)
//   6 = |a,b,b_,c_|  (OS)
//   7 = |a,b,b_,c|  (OS)
//   8 = |a,b,c,d_|  (OS)
//   9 = |a,b,c_,d_|  (OS)
//   10 = |a,b,c_,d|  (OS)
//   11 = |a,b_,c,d|  (OS)
//   12 = |a,b_,c_,d_|  (OS)
//   13 = |a,b_,c_,d|  (OS)
//   14 = |a,c,d,d_|  (OS)
//   15 = |a,c_,d,d_|  (OS)
//   16 = |b,c,c_,d_|  (OS)
//   17 = |b,c,c_,d|  (OS)
//   18 = |a,a_,c,c_|  (CS)
//   19 = |b,b_,d,d_|  (CS)
//   20 = |a,a_,b,c_|  (OS)
//   21 = |a,a_,b,c|  (OS)
//   22 = |a,a_,c,d_|  (OS)
//   23 = |a,a_,c,d|  (OS)
//   24 = |a,b,b_,d_|  (OS)
//   25 = |a,b,b_,d|  (OS)
//   26 = |a,b,c,c_|  (OS)
//   27 = |a,b,d,d_|  (OS)
//   28 = |a,b_,c,c_|  (OS)
//   29 = |a,b_,c,d_|  (OS)
//   30 = |a,b_,d,d_|  (OS)
//   31 = |a,c,c_,d_|  (OS)
//   32 = |a,c,c_,d|  (OS)
//   33 = |b,b_,c,d_|  (OS)
//   34 = |b,b_,c,d|  (OS)
//   35 = |b,c,d,d_|  (OS)
//   36 = |b,c_,d,d_|  (OS)

Catalog make_studio_reks44_scheme1_spin0();

}  // namespace studio
}  // namespace reks
}  // namespace psi
