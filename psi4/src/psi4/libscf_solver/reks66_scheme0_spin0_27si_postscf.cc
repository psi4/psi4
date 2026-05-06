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

/**
 * @file reks66_scheme0_spin0_27si_postscf.cc
 * @brief REKS(6,6) post-SCF: inter-pair FON optimization, Delta integrals, SI Hamiltonian, SI output
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libmints/matrix.h"

#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS66_Scheme0_Spin0_27SI::REKS66_Scheme0_Spin0_27SI(double w_pps, bool include_hs)
    : REKSGeneratedSpace(/*n_elec=*/6, /*n_orb=*/6,
                         /*n_micro=*/351, /*n_si=*/27, /*n_sa_micro=*/68,
                         /*n_sa_cfg=*/4, /*n_cfg=*/27, w_pps, /*scheme=*/0, include_hs) {
    n_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{2, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{0, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{2, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/2, /*orbitals=*/{0, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/2, /*orbitals=*/{1, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/2, /*orbitals=*/{2, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/3, /*orbitals=*/{0, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/3, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/3, /*orbitals=*/{2, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/4, /*orbitals=*/{0, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/4, /*orbitals=*/{1, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/4, /*orbitals=*/{2, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/5, /*orbitals=*/{0, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/5, /*orbitals=*/{1, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/5, /*orbitals=*/{2, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    m_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{2, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{0, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{2, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/2, /*orbitals=*/{0, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/2, /*orbitals=*/{1, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/2, /*orbitals=*/{2, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/3, /*orbitals=*/{0, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/3, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/3, /*orbitals=*/{2, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/4, /*orbitals=*/{0, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/4, /*orbitals=*/{1, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/4, /*orbitals=*/{2, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/5, /*orbitals=*/{0, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/5, /*orbitals=*/{1, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/5, /*orbitals=*/{2, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    units_ = {{2, {0, 5}, 0, 1}, {2, {1, 4}, 1, 1}, {2, {2, 3}, 2, 1}};
    lagrangian_pairs_ = {{0, 5}, {1, 4}, {2, 3}, {0, 4}, {1, 5}, {0, 1}, {4, 5}, {0, 3}, {2, 5}, {0, 2}, {3, 5}, {1, 3}, {2, 4}, {1, 2}, {3, 4}};
    init_microstates();
    finalize_hs();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS66_Scheme0_Spin0_27SI::init_microstates() {
    microstates_.resize(n_microstates());

    // ========================================================================
    // SA microstates (L=0-67)
    // ========================================================================

    // --- Closed-shell (L=0-7) ---
    microstates_[0]   = Microstate({1, 1, 1, 0, 0, 0}, {1, 1, 1, 0, 0, 0}, "|a,a_,b,b_,c,c_|");
    microstates_[1]   = Microstate({1, 1, 0, 1, 0, 0}, {1, 1, 0, 1, 0, 0}, "|a,a_,b,b_,d,d_|");
    microstates_[2]   = Microstate({1, 0, 1, 0, 1, 0}, {1, 0, 1, 0, 1, 0}, "|a,a_,c,c_,e,e_|");
    microstates_[3]   = Microstate({1, 0, 0, 1, 1, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,d,d_,e,e_|");
    microstates_[4]   = Microstate({0, 1, 1, 0, 0, 1}, {0, 1, 1, 0, 0, 1}, "|b,b_,c,c_,f,f_|");
    microstates_[5]   = Microstate({0, 1, 0, 1, 0, 1}, {0, 1, 0, 1, 0, 1}, "|b,b_,d,d_,f,f_|");
    microstates_[6]   = Microstate({0, 0, 1, 0, 1, 1}, {0, 0, 1, 0, 1, 1}, "|c,c_,e,e_,f,f_|");
    microstates_[7]   = Microstate({0, 0, 0, 1, 1, 1}, {0, 0, 0, 1, 1, 1}, "|d,d_,e,e_,f,f_|");

    // --- (L=8-9) ---
    microstates_[8]   = Microstate({1, 1, 1, 0, 0, 0}, {1, 1, 0, 1, 0, 0}, "|a,a_,b,b_,c,d_|");
    microstates_[9]   = Microstate({1, 1, 1, 1, 0, 0}, {1, 1, 0, 0, 0, 0}, "|a,a_,b,b_,c,d|");

    // --- (L=10-11) ---
    microstates_[10]  = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 1, 0, 1, 0}, "|a,a_,b,c,c_,e_|");
    microstates_[11]  = Microstate({1, 1, 1, 0, 1, 0}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c,c_,e|");

    // --- (L=12-17) ---
    microstates_[12]  = Microstate({1, 1, 1, 1, 0, 0}, {1, 0, 0, 0, 1, 0}, "|a,a_,b,c,d,e_|");
    microstates_[13]  = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,b,c,d_,e_|");
    microstates_[14]  = Microstate({1, 1, 1, 0, 1, 0}, {1, 0, 0, 1, 0, 0}, "|a,a_,b,c,d_,e|");
    microstates_[15]  = Microstate({1, 1, 0, 1, 0, 0}, {1, 0, 1, 0, 1, 0}, "|a,a_,b,c_,d,e_|");
    microstates_[16]  = Microstate({1, 1, 0, 1, 1, 0}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c_,d,e|");
    microstates_[17]  = Microstate({1, 1, 0, 0, 0, 0}, {1, 0, 1, 1, 1, 0}, "|a,a_,b,c_,d_,e_|");

    // --- (L=18-19) ---
    microstates_[18]  = Microstate({1, 1, 0, 1, 0, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,b,d,d_,e_|");
    microstates_[19]  = Microstate({1, 1, 0, 1, 1, 0}, {1, 0, 0, 1, 0, 0}, "|a,a_,b,d,d_,e|");

    // --- (L=20-21) ---
    microstates_[20]  = Microstate({1, 0, 1, 1, 1, 0}, {1, 0, 0, 0, 1, 0}, "|a,a_,c,d,e,e_|");
    microstates_[21]  = Microstate({1, 0, 1, 0, 1, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,c,d_,e,e_|");

    // --- (L=22-23) ---
    microstates_[22]  = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 1, 0, 0, 1}, "|a,b,b_,c,c_,f_|");
    microstates_[23]  = Microstate({1, 1, 1, 0, 0, 1}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c,c_,f|");

    // --- (L=24-29) ---
    microstates_[24]  = Microstate({1, 1, 1, 1, 0, 0}, {0, 1, 0, 0, 0, 1}, "|a,b,b_,c,d,f_|");
    microstates_[25]  = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 0, 1, 0, 1}, "|a,b,b_,c,d_,f_|");
    microstates_[26]  = Microstate({1, 1, 1, 0, 0, 1}, {0, 1, 0, 1, 0, 0}, "|a,b,b_,c,d_,f|");
    microstates_[27]  = Microstate({1, 1, 0, 1, 0, 0}, {0, 1, 1, 0, 0, 1}, "|a,b,b_,c_,d,f_|");
    microstates_[28]  = Microstate({1, 1, 0, 1, 0, 1}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c_,d,f|");
    microstates_[29]  = Microstate({1, 1, 0, 0, 0, 0}, {0, 1, 1, 1, 0, 1}, "|a,b,b_,c_,d_,f_|");

    // --- (L=30-31) ---
    microstates_[30]  = Microstate({1, 1, 0, 1, 0, 0}, {0, 1, 0, 1, 0, 1}, "|a,b,b_,d,d_,f_|");
    microstates_[31]  = Microstate({1, 1, 0, 1, 0, 1}, {0, 1, 0, 1, 0, 0}, "|a,b,b_,d,d_,f|");

    // --- (L=32-34) ---
    microstates_[32]  = Microstate({1, 1, 1, 0, 1, 0}, {0, 0, 1, 0, 0, 1}, "|a,b,c,c_,e,f_|");
    microstates_[33]  = Microstate({1, 1, 1, 0, 0, 0}, {0, 0, 1, 0, 1, 1}, "|a,b,c,c_,e_,f_|");
    microstates_[34]  = Microstate({1, 1, 1, 0, 0, 1}, {0, 0, 1, 0, 1, 0}, "|a,b,c,c_,e_,f|");

    // --- (L=35-37) ---
    microstates_[35]  = Microstate({1, 1, 0, 1, 1, 0}, {0, 0, 0, 1, 0, 1}, "|a,b,d,d_,e,f_|");
    microstates_[36]  = Microstate({1, 1, 0, 1, 0, 0}, {0, 0, 0, 1, 1, 1}, "|a,b,d,d_,e_,f_|");
    microstates_[37]  = Microstate({1, 1, 0, 1, 0, 1}, {0, 0, 0, 1, 1, 0}, "|a,b,d,d_,e_,f|");

    // --- (L=38-40) ---
    microstates_[38]  = Microstate({1, 0, 1, 0, 1, 0}, {0, 1, 1, 0, 0, 1}, "|a,b_,c,c_,e,f_|");
    microstates_[39]  = Microstate({1, 0, 1, 0, 1, 1}, {0, 1, 1, 0, 0, 0}, "|a,b_,c,c_,e,f|");
    microstates_[40]  = Microstate({1, 0, 1, 0, 0, 0}, {0, 1, 1, 0, 1, 1}, "|a,b_,c,c_,e_,f_|");

    // --- (L=41-43) ---
    microstates_[41]  = Microstate({1, 0, 0, 1, 1, 0}, {0, 1, 0, 1, 0, 1}, "|a,b_,d,d_,e,f_|");
    microstates_[42]  = Microstate({1, 0, 0, 1, 1, 1}, {0, 1, 0, 1, 0, 0}, "|a,b_,d,d_,e,f|");
    microstates_[43]  = Microstate({1, 0, 0, 1, 0, 0}, {0, 1, 0, 1, 1, 1}, "|a,b_,d,d_,e_,f_|");

    // --- (L=44-45) ---
    microstates_[44]  = Microstate({1, 0, 1, 0, 1, 0}, {0, 0, 1, 0, 1, 1}, "|a,c,c_,e,e_,f_|");
    microstates_[45]  = Microstate({1, 0, 1, 0, 1, 1}, {0, 0, 1, 0, 1, 0}, "|a,c,c_,e,e_,f|");

    // --- (L=46-51) ---
    microstates_[46]  = Microstate({1, 0, 1, 1, 1, 0}, {0, 0, 0, 0, 1, 1}, "|a,c,d,e,e_,f_|");
    microstates_[47]  = Microstate({1, 0, 1, 0, 1, 0}, {0, 0, 0, 1, 1, 1}, "|a,c,d_,e,e_,f_|");
    microstates_[48]  = Microstate({1, 0, 1, 0, 1, 1}, {0, 0, 0, 1, 1, 0}, "|a,c,d_,e,e_,f|");
    microstates_[49]  = Microstate({1, 0, 0, 1, 1, 0}, {0, 0, 1, 0, 1, 1}, "|a,c_,d,e,e_,f_|");
    microstates_[50]  = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 1, 0, 1, 0}, "|a,c_,d,e,e_,f|");
    microstates_[51]  = Microstate({1, 0, 0, 0, 1, 0}, {0, 0, 1, 1, 1, 1}, "|a,c_,d_,e,e_,f_|");

    // --- (L=52-53) ---
    microstates_[52]  = Microstate({1, 0, 0, 1, 1, 0}, {0, 0, 0, 1, 1, 1}, "|a,d,d_,e,e_,f_|");
    microstates_[53]  = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 0, 1, 1, 0}, "|a,d,d_,e,e_,f|");

    // --- (L=54-55) ---
    microstates_[54]  = Microstate({0, 1, 1, 1, 0, 1}, {0, 1, 0, 0, 0, 1}, "|b,b_,c,d,f,f_|");
    microstates_[55]  = Microstate({0, 1, 1, 0, 0, 1}, {0, 1, 0, 1, 0, 1}, "|b,b_,c,d_,f,f_|");

    // --- (L=56-57) ---
    microstates_[56]  = Microstate({0, 1, 1, 0, 1, 1}, {0, 0, 1, 0, 0, 1}, "|b,c,c_,e,f,f_|");
    microstates_[57]  = Microstate({0, 1, 1, 0, 0, 1}, {0, 0, 1, 0, 1, 1}, "|b,c,c_,e_,f,f_|");

    // --- (L=58-63) ---
    microstates_[58]  = Microstate({0, 1, 1, 1, 0, 1}, {0, 0, 0, 0, 1, 1}, "|b,c,d,e_,f,f_|");
    microstates_[59]  = Microstate({0, 1, 1, 0, 1, 1}, {0, 0, 0, 1, 0, 1}, "|b,c,d_,e,f,f_|");
    microstates_[60]  = Microstate({0, 1, 1, 0, 0, 1}, {0, 0, 0, 1, 1, 1}, "|b,c,d_,e_,f,f_|");
    microstates_[61]  = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 1, 0, 0, 1}, "|b,c_,d,e,f,f_|");
    microstates_[62]  = Microstate({0, 1, 0, 1, 0, 1}, {0, 0, 1, 0, 1, 1}, "|b,c_,d,e_,f,f_|");
    microstates_[63]  = Microstate({0, 1, 0, 0, 0, 1}, {0, 0, 1, 1, 1, 1}, "|b,c_,d_,e_,f,f_|");

    // --- (L=64-65) ---
    microstates_[64]  = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 0, 1, 0, 1}, "|b,d,d_,e,f,f_|");
    microstates_[65]  = Microstate({0, 1, 0, 1, 0, 1}, {0, 0, 0, 1, 1, 1}, "|b,d,d_,e_,f,f_|");

    // --- (L=66-67) ---
    microstates_[66]  = Microstate({0, 0, 1, 1, 1, 1}, {0, 0, 0, 0, 1, 1}, "|c,d,e,e_,f,f_|");
    microstates_[67]  = Microstate({0, 0, 1, 0, 1, 1}, {0, 0, 0, 1, 1, 1}, "|c,d_,e,e_,f,f_|");

    // ========================================================================
    // SI microstates (si_base_ + 0..282)
    // ========================================================================

    microstates_[si_base_] = Microstate({1, 1, 1, 0, 0, 0}, {1, 1, 0, 0, 1, 0}, "|a,a_,b,b_,c,e_|");
    microstates_[si_base_ + 1] = Microstate({1, 1, 1, 0, 1, 0}, {1, 1, 0, 0, 0, 0}, "|a,a_,b,b_,c,e|");
    microstates_[si_base_ + 2] = Microstate({1, 1, 1, 0, 0, 0}, {1, 1, 0, 0, 0, 1}, "|a,a_,b,b_,c,f_|");
    microstates_[si_base_ + 3] = Microstate({1, 1, 1, 0, 0, 1}, {1, 1, 0, 0, 0, 0}, "|a,a_,b,b_,c,f|");
    microstates_[si_base_ + 4] = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 1, 1, 0, 0}, "|a,a_,b,c,c_,d_|");
    microstates_[si_base_ + 5] = Microstate({1, 1, 1, 1, 0, 0}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c,c_,d|");
    microstates_[si_base_ + 6] = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 1, 0, 0, 1}, "|a,a_,b,c,c_,f_|");
    microstates_[si_base_ + 7] = Microstate({1, 1, 1, 0, 0, 1}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c,c_,f|");
    microstates_[si_base_ + 8] = Microstate({1, 1, 1, 1, 0, 0}, {1, 0, 0, 0, 0, 1}, "|a,a_,b,c,d,f_|");
    microstates_[si_base_ + 9] = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 0, 1, 0, 1}, "|a,a_,b,c,d_,f_|");
    microstates_[si_base_ + 10] = Microstate({1, 1, 1, 0, 0, 1}, {1, 0, 0, 1, 0, 0}, "|a,a_,b,c,d_,f|");
    microstates_[si_base_ + 11] = Microstate({1, 1, 1, 0, 1, 0}, {1, 0, 0, 0, 0, 1}, "|a,a_,b,c,e,f_|");
    microstates_[si_base_ + 12] = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 0, 0, 1, 1}, "|a,a_,b,c,e_,f_|");
    microstates_[si_base_ + 13] = Microstate({1, 1, 1, 0, 0, 1}, {1, 0, 0, 0, 1, 0}, "|a,a_,b,c,e_,f|");
    microstates_[si_base_ + 14] = Microstate({1, 1, 0, 1, 0, 0}, {1, 0, 1, 0, 0, 1}, "|a,a_,b,c_,d,f_|");
    microstates_[si_base_ + 15] = Microstate({1, 1, 0, 1, 0, 1}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c_,d,f|");
    microstates_[si_base_ + 16] = Microstate({1, 1, 0, 0, 1, 0}, {1, 0, 1, 1, 0, 0}, "|a,a_,b,c_,d_,e|");
    microstates_[si_base_ + 17] = Microstate({1, 1, 0, 0, 0, 0}, {1, 0, 1, 1, 0, 1}, "|a,a_,b,c_,d_,f_|");
    microstates_[si_base_ + 18] = Microstate({1, 1, 0, 0, 0, 1}, {1, 0, 1, 1, 0, 0}, "|a,a_,b,c_,d_,f|");
    microstates_[si_base_ + 19] = Microstate({1, 1, 0, 0, 1, 0}, {1, 0, 1, 0, 0, 1}, "|a,a_,b,c_,e,f_|");
    microstates_[si_base_ + 20] = Microstate({1, 1, 0, 0, 1, 1}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c_,e,f|");
    microstates_[si_base_ + 21] = Microstate({1, 1, 0, 0, 0, 0}, {1, 0, 1, 0, 1, 1}, "|a,a_,b,c_,e_,f_|");
    microstates_[si_base_ + 22] = Microstate({1, 1, 0, 0, 0, 1}, {1, 0, 1, 0, 1, 0}, "|a,a_,b,c_,e_,f|");
    microstates_[si_base_ + 23] = Microstate({1, 1, 0, 1, 0, 0}, {1, 0, 0, 1, 0, 1}, "|a,a_,b,d,d_,f_|");
    microstates_[si_base_ + 24] = Microstate({1, 1, 0, 1, 0, 1}, {1, 0, 0, 1, 0, 0}, "|a,a_,b,d,d_,f|");
    microstates_[si_base_ + 25] = Microstate({1, 1, 0, 1, 1, 0}, {1, 0, 0, 0, 1, 0}, "|a,a_,b,d,e,e_|");
    microstates_[si_base_ + 26] = Microstate({1, 1, 0, 1, 1, 0}, {1, 0, 0, 0, 0, 1}, "|a,a_,b,d,e,f_|");
    microstates_[si_base_ + 27] = Microstate({1, 1, 0, 1, 0, 0}, {1, 0, 0, 0, 1, 1}, "|a,a_,b,d,e_,f_|");
    microstates_[si_base_ + 28] = Microstate({1, 1, 0, 1, 0, 1}, {1, 0, 0, 0, 1, 0}, "|a,a_,b,d,e_,f|");
    microstates_[si_base_ + 29] = Microstate({1, 1, 0, 1, 0, 1}, {1, 0, 0, 0, 0, 1}, "|a,a_,b,d,f,f_|");
    microstates_[si_base_ + 30] = Microstate({1, 1, 0, 0, 1, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,b,d_,e,e_|");
    microstates_[si_base_ + 31] = Microstate({1, 1, 0, 0, 1, 0}, {1, 0, 0, 1, 0, 1}, "|a,a_,b,d_,e,f_|");
    microstates_[si_base_ + 32] = Microstate({1, 1, 0, 0, 1, 1}, {1, 0, 0, 1, 0, 0}, "|a,a_,b,d_,e,f|");
    microstates_[si_base_ + 33] = Microstate({1, 1, 0, 0, 0, 0}, {1, 0, 0, 1, 1, 1}, "|a,a_,b,d_,e_,f_|");
    microstates_[si_base_ + 34] = Microstate({1, 1, 0, 0, 0, 1}, {1, 0, 0, 1, 1, 0}, "|a,a_,b,d_,e_,f|");
    microstates_[si_base_ + 35] = Microstate({1, 1, 0, 0, 0, 1}, {1, 0, 0, 1, 0, 1}, "|a,a_,b,d_,f,f_|");
    microstates_[si_base_ + 36] = Microstate({1, 1, 0, 0, 1, 0}, {1, 0, 0, 0, 1, 1}, "|a,a_,b,e,e_,f_|");
    microstates_[si_base_ + 37] = Microstate({1, 1, 0, 0, 1, 1}, {1, 0, 0, 0, 1, 0}, "|a,a_,b,e,e_,f|");
    microstates_[si_base_ + 38] = Microstate({1, 1, 0, 0, 1, 1}, {1, 0, 0, 0, 0, 1}, "|a,a_,b,e,f,f_|");
    microstates_[si_base_ + 39] = Microstate({1, 1, 0, 0, 0, 1}, {1, 0, 0, 0, 1, 1}, "|a,a_,b,e_,f,f_|");
    microstates_[si_base_ + 40] = Microstate({1, 0, 1, 1, 0, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,c,d,d_,e_|");
    microstates_[si_base_ + 41] = Microstate({1, 0, 1, 1, 1, 0}, {1, 0, 0, 1, 0, 0}, "|a,a_,c,d,d_,e|");
    microstates_[si_base_ + 42] = Microstate({1, 0, 1, 1, 0, 0}, {1, 0, 0, 1, 0, 1}, "|a,a_,c,d,d_,f_|");
    microstates_[si_base_ + 43] = Microstate({1, 0, 1, 1, 0, 1}, {1, 0, 0, 1, 0, 0}, "|a,a_,c,d,d_,f|");
    microstates_[si_base_ + 44] = Microstate({1, 0, 1, 1, 1, 0}, {1, 0, 0, 0, 0, 1}, "|a,a_,c,d,e,f_|");
    microstates_[si_base_ + 45] = Microstate({1, 0, 1, 1, 0, 0}, {1, 0, 0, 0, 1, 1}, "|a,a_,c,d,e_,f_|");
    microstates_[si_base_ + 46] = Microstate({1, 0, 1, 1, 0, 1}, {1, 0, 0, 0, 1, 0}, "|a,a_,c,d,e_,f|");
    microstates_[si_base_ + 47] = Microstate({1, 0, 1, 1, 0, 1}, {1, 0, 0, 0, 0, 1}, "|a,a_,c,d,f,f_|");
    microstates_[si_base_ + 48] = Microstate({1, 0, 1, 0, 1, 0}, {1, 0, 0, 1, 0, 1}, "|a,a_,c,d_,e,f_|");
    microstates_[si_base_ + 49] = Microstate({1, 0, 1, 0, 1, 1}, {1, 0, 0, 1, 0, 0}, "|a,a_,c,d_,e,f|");
    microstates_[si_base_ + 50] = Microstate({1, 0, 1, 0, 0, 0}, {1, 0, 0, 1, 1, 1}, "|a,a_,c,d_,e_,f_|");
    microstates_[si_base_ + 51] = Microstate({1, 0, 1, 0, 0, 1}, {1, 0, 0, 1, 1, 0}, "|a,a_,c,d_,e_,f|");
    microstates_[si_base_ + 52] = Microstate({1, 0, 1, 0, 0, 1}, {1, 0, 0, 1, 0, 1}, "|a,a_,c,d_,f,f_|");
    microstates_[si_base_ + 53] = Microstate({1, 0, 1, 0, 1, 0}, {1, 0, 0, 0, 1, 1}, "|a,a_,c,e,e_,f_|");
    microstates_[si_base_ + 54] = Microstate({1, 0, 1, 0, 1, 1}, {1, 0, 0, 0, 1, 0}, "|a,a_,c,e,e_,f|");
    microstates_[si_base_ + 55] = Microstate({1, 0, 1, 0, 1, 1}, {1, 0, 0, 0, 0, 1}, "|a,a_,c,e,f,f_|");
    microstates_[si_base_ + 56] = Microstate({1, 0, 1, 0, 0, 1}, {1, 0, 0, 0, 1, 1}, "|a,a_,c,e_,f,f_|");
    microstates_[si_base_ + 57] = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 1, 1, 0, 0}, "|a,b,b_,c,c_,d_|");
    microstates_[si_base_ + 58] = Microstate({1, 1, 1, 1, 0, 0}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c,c_,d|");
    microstates_[si_base_ + 59] = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 1, 0, 1, 0}, "|a,b,b_,c,c_,e_|");
    microstates_[si_base_ + 60] = Microstate({1, 1, 1, 0, 1, 0}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c,c_,e|");
    microstates_[si_base_ + 61] = Microstate({1, 1, 1, 1, 0, 0}, {0, 1, 0, 0, 1, 0}, "|a,b,b_,c,d,e_|");
    microstates_[si_base_ + 62] = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 0, 1, 1, 0}, "|a,b,b_,c,d_,e_|");
    microstates_[si_base_ + 63] = Microstate({1, 1, 1, 0, 1, 0}, {0, 1, 0, 1, 0, 0}, "|a,b,b_,c,d_,e|");
    microstates_[si_base_ + 64] = Microstate({1, 1, 1, 0, 1, 0}, {0, 1, 0, 0, 0, 1}, "|a,b,b_,c,e,f_|");
    microstates_[si_base_ + 65] = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 0, 0, 1, 1}, "|a,b,b_,c,e_,f_|");
    microstates_[si_base_ + 66] = Microstate({1, 1, 1, 0, 0, 1}, {0, 1, 0, 0, 1, 0}, "|a,b,b_,c,e_,f|");
    microstates_[si_base_ + 67] = Microstate({1, 1, 0, 1, 0, 0}, {0, 1, 1, 0, 1, 0}, "|a,b,b_,c_,d,e_|");
    microstates_[si_base_ + 68] = Microstate({1, 1, 0, 1, 1, 0}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c_,d,e|");
    microstates_[si_base_ + 69] = Microstate({1, 1, 0, 0, 0, 0}, {0, 1, 1, 1, 1, 0}, "|a,b,b_,c_,d_,e_|");
    microstates_[si_base_ + 70] = Microstate({1, 1, 0, 0, 1, 0}, {0, 1, 1, 1, 0, 0}, "|a,b,b_,c_,d_,e|");
    microstates_[si_base_ + 71] = Microstate({1, 1, 0, 0, 0, 1}, {0, 1, 1, 1, 0, 0}, "|a,b,b_,c_,d_,f|");
    microstates_[si_base_ + 72] = Microstate({1, 1, 0, 0, 1, 0}, {0, 1, 1, 0, 0, 1}, "|a,b,b_,c_,e,f_|");
    microstates_[si_base_ + 73] = Microstate({1, 1, 0, 0, 1, 1}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c_,e,f|");
    microstates_[si_base_ + 74] = Microstate({1, 1, 0, 0, 0, 0}, {0, 1, 1, 0, 1, 1}, "|a,b,b_,c_,e_,f_|");
    microstates_[si_base_ + 75] = Microstate({1, 1, 0, 0, 0, 1}, {0, 1, 1, 0, 1, 0}, "|a,b,b_,c_,e_,f|");
    microstates_[si_base_ + 76] = Microstate({1, 1, 0, 1, 0, 0}, {0, 1, 0, 1, 1, 0}, "|a,b,b_,d,d_,e_|");
    microstates_[si_base_ + 77] = Microstate({1, 1, 0, 1, 1, 0}, {0, 1, 0, 1, 0, 0}, "|a,b,b_,d,d_,e|");
    microstates_[si_base_ + 78] = Microstate({1, 1, 0, 1, 1, 0}, {0, 1, 0, 0, 1, 0}, "|a,b,b_,d,e,e_|");
    microstates_[si_base_ + 79] = Microstate({1, 1, 0, 1, 1, 0}, {0, 1, 0, 0, 0, 1}, "|a,b,b_,d,e,f_|");
    microstates_[si_base_ + 80] = Microstate({1, 1, 0, 1, 0, 0}, {0, 1, 0, 0, 1, 1}, "|a,b,b_,d,e_,f_|");
    microstates_[si_base_ + 81] = Microstate({1, 1, 0, 1, 0, 1}, {0, 1, 0, 0, 1, 0}, "|a,b,b_,d,e_,f|");
    microstates_[si_base_ + 82] = Microstate({1, 1, 0, 1, 0, 1}, {0, 1, 0, 0, 0, 1}, "|a,b,b_,d,f,f_|");
    microstates_[si_base_ + 83] = Microstate({1, 1, 0, 0, 1, 0}, {0, 1, 0, 1, 1, 0}, "|a,b,b_,d_,e,e_|");
    microstates_[si_base_ + 84] = Microstate({1, 1, 0, 0, 1, 0}, {0, 1, 0, 1, 0, 1}, "|a,b,b_,d_,e,f_|");
    microstates_[si_base_ + 85] = Microstate({1, 1, 0, 0, 1, 1}, {0, 1, 0, 1, 0, 0}, "|a,b,b_,d_,e,f|");
    microstates_[si_base_ + 86] = Microstate({1, 1, 0, 0, 0, 0}, {0, 1, 0, 1, 1, 1}, "|a,b,b_,d_,e_,f_|");
    microstates_[si_base_ + 87] = Microstate({1, 1, 0, 0, 0, 1}, {0, 1, 0, 1, 1, 0}, "|a,b,b_,d_,e_,f|");
    microstates_[si_base_ + 88] = Microstate({1, 1, 0, 0, 0, 1}, {0, 1, 0, 1, 0, 1}, "|a,b,b_,d_,f,f_|");
    microstates_[si_base_ + 89] = Microstate({1, 1, 0, 0, 1, 0}, {0, 1, 0, 0, 1, 1}, "|a,b,b_,e,e_,f_|");
    microstates_[si_base_ + 90] = Microstate({1, 1, 0, 0, 1, 1}, {0, 1, 0, 0, 1, 0}, "|a,b,b_,e,e_,f|");
    microstates_[si_base_ + 91] = Microstate({1, 1, 0, 0, 1, 1}, {0, 1, 0, 0, 0, 1}, "|a,b,b_,e,f,f_|");
    microstates_[si_base_ + 92] = Microstate({1, 1, 0, 0, 0, 1}, {0, 1, 0, 0, 1, 1}, "|a,b,b_,e_,f,f_|");
    microstates_[si_base_ + 93] = Microstate({1, 1, 1, 1, 0, 0}, {0, 0, 1, 0, 1, 0}, "|a,b,c,c_,d,e_|");
    microstates_[si_base_ + 94] = Microstate({1, 1, 1, 1, 0, 0}, {0, 0, 1, 0, 0, 1}, "|a,b,c,c_,d,f_|");
    microstates_[si_base_ + 95] = Microstate({1, 1, 1, 0, 0, 0}, {0, 0, 1, 1, 1, 0}, "|a,b,c,c_,d_,e_|");
    microstates_[si_base_ + 96] = Microstate({1, 1, 1, 0, 1, 0}, {0, 0, 1, 1, 0, 0}, "|a,b,c,c_,d_,e|");
    microstates_[si_base_ + 97] = Microstate({1, 1, 1, 0, 0, 0}, {0, 0, 1, 1, 0, 1}, "|a,b,c,c_,d_,f_|");
    microstates_[si_base_ + 98] = Microstate({1, 1, 1, 0, 0, 1}, {0, 0, 1, 1, 0, 0}, "|a,b,c,c_,d_,f|");
    microstates_[si_base_ + 99] = Microstate({1, 1, 1, 1, 0, 0}, {0, 0, 0, 1, 1, 0}, "|a,b,c,d,d_,e_|");
    microstates_[si_base_ + 100] = Microstate({1, 1, 1, 1, 0, 0}, {0, 0, 0, 1, 0, 1}, "|a,b,c,d,d_,f_|");
    microstates_[si_base_ + 101] = Microstate({1, 1, 1, 1, 0, 0}, {0, 0, 0, 0, 1, 1}, "|a,b,c,d,e_,f_|");
    microstates_[si_base_ + 102] = Microstate({1, 1, 1, 0, 1, 0}, {0, 0, 0, 1, 1, 0}, "|a,b,c,d_,e,e_|");
    microstates_[si_base_ + 103] = Microstate({1, 1, 1, 0, 1, 0}, {0, 0, 0, 1, 0, 1}, "|a,b,c,d_,e,f_|");
    microstates_[si_base_ + 104] = Microstate({1, 1, 1, 0, 0, 0}, {0, 0, 0, 1, 1, 1}, "|a,b,c,d_,e_,f_|");
    microstates_[si_base_ + 105] = Microstate({1, 1, 1, 0, 0, 1}, {0, 0, 0, 1, 1, 0}, "|a,b,c,d_,e_,f|");
    microstates_[si_base_ + 106] = Microstate({1, 1, 1, 0, 0, 1}, {0, 0, 0, 1, 0, 1}, "|a,b,c,d_,f,f_|");
    microstates_[si_base_ + 107] = Microstate({1, 1, 1, 0, 1, 0}, {0, 0, 0, 0, 1, 1}, "|a,b,c,e,e_,f_|");
    microstates_[si_base_ + 108] = Microstate({1, 1, 1, 0, 0, 1}, {0, 0, 0, 0, 1, 1}, "|a,b,c,e_,f,f_|");
    microstates_[si_base_ + 109] = Microstate({1, 1, 0, 1, 0, 0}, {0, 0, 1, 1, 1, 0}, "|a,b,c_,d,d_,e_|");
    microstates_[si_base_ + 110] = Microstate({1, 1, 0, 1, 1, 0}, {0, 0, 1, 1, 0, 0}, "|a,b,c_,d,d_,e|");
    microstates_[si_base_ + 111] = Microstate({1, 1, 0, 1, 0, 0}, {0, 0, 1, 1, 0, 1}, "|a,b,c_,d,d_,f_|");
    microstates_[si_base_ + 112] = Microstate({1, 1, 0, 1, 0, 1}, {0, 0, 1, 1, 0, 0}, "|a,b,c_,d,d_,f|");
    microstates_[si_base_ + 113] = Microstate({1, 1, 0, 1, 1, 0}, {0, 0, 1, 0, 1, 0}, "|a,b,c_,d,e,e_|");
    microstates_[si_base_ + 114] = Microstate({1, 1, 0, 1, 1, 0}, {0, 0, 1, 0, 0, 1}, "|a,b,c_,d,e,f_|");
    microstates_[si_base_ + 115] = Microstate({1, 1, 0, 1, 0, 0}, {0, 0, 1, 0, 1, 1}, "|a,b,c_,d,e_,f_|");
    microstates_[si_base_ + 116] = Microstate({1, 1, 0, 1, 0, 1}, {0, 0, 1, 0, 1, 0}, "|a,b,c_,d,e_,f|");
    microstates_[si_base_ + 117] = Microstate({1, 1, 0, 1, 0, 1}, {0, 0, 1, 0, 0, 1}, "|a,b,c_,d,f,f_|");
    microstates_[si_base_ + 118] = Microstate({1, 1, 0, 0, 1, 0}, {0, 0, 1, 1, 1, 0}, "|a,b,c_,d_,e,e_|");
    microstates_[si_base_ + 119] = Microstate({1, 1, 0, 0, 1, 0}, {0, 0, 1, 1, 0, 1}, "|a,b,c_,d_,e,f_|");
    microstates_[si_base_ + 120] = Microstate({1, 1, 0, 0, 1, 1}, {0, 0, 1, 1, 0, 0}, "|a,b,c_,d_,e,f|");
    microstates_[si_base_ + 121] = Microstate({1, 1, 0, 0, 0, 0}, {0, 0, 1, 1, 1, 1}, "|a,b,c_,d_,e_,f_|");
    microstates_[si_base_ + 122] = Microstate({1, 1, 0, 0, 0, 1}, {0, 0, 1, 1, 1, 0}, "|a,b,c_,d_,e_,f|");
    microstates_[si_base_ + 123] = Microstate({1, 1, 0, 0, 0, 1}, {0, 0, 1, 1, 0, 1}, "|a,b,c_,d_,f,f_|");
    microstates_[si_base_ + 124] = Microstate({1, 1, 0, 0, 1, 0}, {0, 0, 1, 0, 1, 1}, "|a,b,c_,e,e_,f_|");
    microstates_[si_base_ + 125] = Microstate({1, 1, 0, 0, 1, 1}, {0, 0, 1, 0, 1, 0}, "|a,b,c_,e,e_,f|");
    microstates_[si_base_ + 126] = Microstate({1, 1, 0, 0, 1, 1}, {0, 0, 1, 0, 0, 1}, "|a,b,c_,e,f,f_|");
    microstates_[si_base_ + 127] = Microstate({1, 1, 0, 0, 0, 1}, {0, 0, 1, 0, 1, 1}, "|a,b,c_,e_,f,f_|");
    microstates_[si_base_ + 128] = Microstate({1, 1, 0, 1, 1, 0}, {0, 0, 0, 0, 1, 1}, "|a,b,d,e,e_,f_|");
    microstates_[si_base_ + 129] = Microstate({1, 1, 0, 1, 0, 1}, {0, 0, 0, 0, 1, 1}, "|a,b,d,e_,f,f_|");
    microstates_[si_base_ + 130] = Microstate({1, 1, 0, 0, 1, 0}, {0, 0, 0, 1, 1, 1}, "|a,b,d_,e,e_,f_|");
    microstates_[si_base_ + 131] = Microstate({1, 1, 0, 0, 1, 1}, {0, 0, 0, 1, 1, 0}, "|a,b,d_,e,e_,f|");
    microstates_[si_base_ + 132] = Microstate({1, 1, 0, 0, 1, 1}, {0, 0, 0, 1, 0, 1}, "|a,b,d_,e,f,f_|");
    microstates_[si_base_ + 133] = Microstate({1, 1, 0, 0, 0, 1}, {0, 0, 0, 1, 1, 1}, "|a,b,d_,e_,f,f_|");
    microstates_[si_base_ + 134] = Microstate({1, 0, 1, 1, 0, 0}, {0, 1, 1, 0, 1, 0}, "|a,b_,c,c_,d,e_|");
    microstates_[si_base_ + 135] = Microstate({1, 0, 1, 1, 1, 0}, {0, 1, 1, 0, 0, 0}, "|a,b_,c,c_,d,e|");
    microstates_[si_base_ + 136] = Microstate({1, 0, 1, 1, 0, 0}, {0, 1, 1, 0, 0, 1}, "|a,b_,c,c_,d,f_|");
    microstates_[si_base_ + 137] = Microstate({1, 0, 1, 1, 0, 1}, {0, 1, 1, 0, 0, 0}, "|a,b_,c,c_,d,f|");
    microstates_[si_base_ + 138] = Microstate({1, 0, 1, 0, 0, 0}, {0, 1, 1, 1, 1, 0}, "|a,b_,c,c_,d_,e_|");
    microstates_[si_base_ + 139] = Microstate({1, 0, 1, 0, 1, 0}, {0, 1, 1, 1, 0, 0}, "|a,b_,c,c_,d_,e|");
    microstates_[si_base_ + 140] = Microstate({1, 0, 1, 0, 0, 0}, {0, 1, 1, 1, 0, 1}, "|a,b_,c,c_,d_,f_|");
    microstates_[si_base_ + 141] = Microstate({1, 0, 1, 0, 0, 1}, {0, 1, 1, 1, 0, 0}, "|a,b_,c,c_,d_,f|");
    microstates_[si_base_ + 142] = Microstate({1, 0, 1, 0, 0, 1}, {0, 1, 1, 0, 1, 0}, "|a,b_,c,c_,e_,f|");
    microstates_[si_base_ + 143] = Microstate({1, 0, 1, 1, 0, 0}, {0, 1, 0, 1, 1, 0}, "|a,b_,c,d,d_,e_|");
    microstates_[si_base_ + 144] = Microstate({1, 0, 1, 1, 1, 0}, {0, 1, 0, 1, 0, 0}, "|a,b_,c,d,d_,e|");
    microstates_[si_base_ + 145] = Microstate({1, 0, 1, 1, 0, 0}, {0, 1, 0, 1, 0, 1}, "|a,b_,c,d,d_,f_|");
    microstates_[si_base_ + 146] = Microstate({1, 0, 1, 1, 0, 1}, {0, 1, 0, 1, 0, 0}, "|a,b_,c,d,d_,f|");
    microstates_[si_base_ + 147] = Microstate({1, 0, 1, 1, 1, 0}, {0, 1, 0, 0, 1, 0}, "|a,b_,c,d,e,e_|");
    microstates_[si_base_ + 148] = Microstate({1, 0, 1, 1, 1, 0}, {0, 1, 0, 0, 0, 1}, "|a,b_,c,d,e,f_|");
    microstates_[si_base_ + 149] = Microstate({1, 0, 1, 1, 0, 0}, {0, 1, 0, 0, 1, 1}, "|a,b_,c,d,e_,f_|");
    microstates_[si_base_ + 150] = Microstate({1, 0, 1, 1, 0, 1}, {0, 1, 0, 0, 1, 0}, "|a,b_,c,d,e_,f|");
    microstates_[si_base_ + 151] = Microstate({1, 0, 1, 1, 0, 1}, {0, 1, 0, 0, 0, 1}, "|a,b_,c,d,f,f_|");
    microstates_[si_base_ + 152] = Microstate({1, 0, 1, 0, 1, 0}, {0, 1, 0, 1, 1, 0}, "|a,b_,c,d_,e,e_|");
    microstates_[si_base_ + 153] = Microstate({1, 0, 1, 0, 1, 0}, {0, 1, 0, 1, 0, 1}, "|a,b_,c,d_,e,f_|");
    microstates_[si_base_ + 154] = Microstate({1, 0, 1, 0, 1, 1}, {0, 1, 0, 1, 0, 0}, "|a,b_,c,d_,e,f|");
    microstates_[si_base_ + 155] = Microstate({1, 0, 1, 0, 0, 0}, {0, 1, 0, 1, 1, 1}, "|a,b_,c,d_,e_,f_|");
    microstates_[si_base_ + 156] = Microstate({1, 0, 1, 0, 0, 1}, {0, 1, 0, 1, 1, 0}, "|a,b_,c,d_,e_,f|");
    microstates_[si_base_ + 157] = Microstate({1, 0, 1, 0, 0, 1}, {0, 1, 0, 1, 0, 1}, "|a,b_,c,d_,f,f_|");
    microstates_[si_base_ + 158] = Microstate({1, 0, 1, 0, 1, 0}, {0, 1, 0, 0, 1, 1}, "|a,b_,c,e,e_,f_|");
    microstates_[si_base_ + 159] = Microstate({1, 0, 1, 0, 1, 1}, {0, 1, 0, 0, 1, 0}, "|a,b_,c,e,e_,f|");
    microstates_[si_base_ + 160] = Microstate({1, 0, 1, 0, 1, 1}, {0, 1, 0, 0, 0, 1}, "|a,b_,c,e,f,f_|");
    microstates_[si_base_ + 161] = Microstate({1, 0, 1, 0, 0, 1}, {0, 1, 0, 0, 1, 1}, "|a,b_,c,e_,f,f_|");
    microstates_[si_base_ + 162] = Microstate({1, 0, 0, 1, 0, 0}, {0, 1, 1, 1, 1, 0}, "|a,b_,c_,d,d_,e_|");
    microstates_[si_base_ + 163] = Microstate({1, 0, 0, 1, 1, 0}, {0, 1, 1, 1, 0, 0}, "|a,b_,c_,d,d_,e|");
    microstates_[si_base_ + 164] = Microstate({1, 0, 0, 1, 0, 0}, {0, 1, 1, 1, 0, 1}, "|a,b_,c_,d,d_,f_|");
    microstates_[si_base_ + 165] = Microstate({1, 0, 0, 1, 0, 1}, {0, 1, 1, 1, 0, 0}, "|a,b_,c_,d,d_,f|");
    microstates_[si_base_ + 166] = Microstate({1, 0, 0, 1, 1, 0}, {0, 1, 1, 0, 1, 0}, "|a,b_,c_,d,e,e_|");
    microstates_[si_base_ + 167] = Microstate({1, 0, 0, 1, 1, 0}, {0, 1, 1, 0, 0, 1}, "|a,b_,c_,d,e,f_|");
    microstates_[si_base_ + 168] = Microstate({1, 0, 0, 1, 1, 1}, {0, 1, 1, 0, 0, 0}, "|a,b_,c_,d,e,f|");
    microstates_[si_base_ + 169] = Microstate({1, 0, 0, 1, 0, 0}, {0, 1, 1, 0, 1, 1}, "|a,b_,c_,d,e_,f_|");
    microstates_[si_base_ + 170] = Microstate({1, 0, 0, 1, 0, 1}, {0, 1, 1, 0, 1, 0}, "|a,b_,c_,d,e_,f|");
    microstates_[si_base_ + 171] = Microstate({1, 0, 0, 1, 0, 1}, {0, 1, 1, 0, 0, 1}, "|a,b_,c_,d,f,f_|");
    microstates_[si_base_ + 172] = Microstate({1, 0, 0, 0, 1, 0}, {0, 1, 1, 1, 1, 0}, "|a,b_,c_,d_,e,e_|");
    microstates_[si_base_ + 173] = Microstate({1, 0, 0, 0, 1, 0}, {0, 1, 1, 1, 0, 1}, "|a,b_,c_,d_,e,f_|");
    microstates_[si_base_ + 174] = Microstate({1, 0, 0, 0, 1, 1}, {0, 1, 1, 1, 0, 0}, "|a,b_,c_,d_,e,f|");
    microstates_[si_base_ + 175] = Microstate({1, 0, 0, 0, 0, 1}, {0, 1, 1, 1, 1, 0}, "|a,b_,c_,d_,e_,f|");
    microstates_[si_base_ + 176] = Microstate({1, 0, 0, 0, 0, 1}, {0, 1, 1, 1, 0, 1}, "|a,b_,c_,d_,f,f_|");
    microstates_[si_base_ + 177] = Microstate({1, 0, 0, 0, 1, 0}, {0, 1, 1, 0, 1, 1}, "|a,b_,c_,e,e_,f_|");
    microstates_[si_base_ + 178] = Microstate({1, 0, 0, 0, 1, 1}, {0, 1, 1, 0, 1, 0}, "|a,b_,c_,e,e_,f|");
    microstates_[si_base_ + 179] = Microstate({1, 0, 0, 0, 1, 1}, {0, 1, 1, 0, 0, 1}, "|a,b_,c_,e,f,f_|");
    microstates_[si_base_ + 180] = Microstate({1, 0, 0, 0, 0, 1}, {0, 1, 1, 0, 1, 1}, "|a,b_,c_,e_,f,f_|");
    microstates_[si_base_ + 181] = Microstate({1, 0, 0, 1, 0, 1}, {0, 1, 0, 1, 1, 0}, "|a,b_,d,d_,e_,f|");
    microstates_[si_base_ + 182] = Microstate({1, 0, 0, 1, 1, 0}, {0, 1, 0, 0, 1, 1}, "|a,b_,d,e,e_,f_|");
    microstates_[si_base_ + 183] = Microstate({1, 0, 0, 1, 1, 1}, {0, 1, 0, 0, 1, 0}, "|a,b_,d,e,e_,f|");
    microstates_[si_base_ + 184] = Microstate({1, 0, 0, 1, 1, 1}, {0, 1, 0, 0, 0, 1}, "|a,b_,d,e,f,f_|");
    microstates_[si_base_ + 185] = Microstate({1, 0, 0, 1, 0, 1}, {0, 1, 0, 0, 1, 1}, "|a,b_,d,e_,f,f_|");
    microstates_[si_base_ + 186] = Microstate({1, 0, 0, 0, 1, 0}, {0, 1, 0, 1, 1, 1}, "|a,b_,d_,e,e_,f_|");
    microstates_[si_base_ + 187] = Microstate({1, 0, 0, 0, 1, 1}, {0, 1, 0, 1, 1, 0}, "|a,b_,d_,e,e_,f|");
    microstates_[si_base_ + 188] = Microstate({1, 0, 0, 0, 1, 1}, {0, 1, 0, 1, 0, 1}, "|a,b_,d_,e,f,f_|");
    microstates_[si_base_ + 189] = Microstate({1, 0, 0, 0, 0, 1}, {0, 1, 0, 1, 1, 1}, "|a,b_,d_,e_,f,f_|");
    microstates_[si_base_ + 190] = Microstate({1, 0, 1, 1, 0, 0}, {0, 0, 1, 1, 1, 0}, "|a,c,c_,d,d_,e_|");
    microstates_[si_base_ + 191] = Microstate({1, 0, 1, 1, 1, 0}, {0, 0, 1, 1, 0, 0}, "|a,c,c_,d,d_,e|");
    microstates_[si_base_ + 192] = Microstate({1, 0, 1, 1, 0, 0}, {0, 0, 1, 1, 0, 1}, "|a,c,c_,d,d_,f_|");
    microstates_[si_base_ + 193] = Microstate({1, 0, 1, 1, 0, 1}, {0, 0, 1, 1, 0, 0}, "|a,c,c_,d,d_,f|");
    microstates_[si_base_ + 194] = Microstate({1, 0, 1, 1, 1, 0}, {0, 0, 1, 0, 1, 0}, "|a,c,c_,d,e,e_|");
    microstates_[si_base_ + 195] = Microstate({1, 0, 1, 1, 1, 0}, {0, 0, 1, 0, 0, 1}, "|a,c,c_,d,e,f_|");
    microstates_[si_base_ + 196] = Microstate({1, 0, 1, 1, 0, 0}, {0, 0, 1, 0, 1, 1}, "|a,c,c_,d,e_,f_|");
    microstates_[si_base_ + 197] = Microstate({1, 0, 1, 1, 0, 1}, {0, 0, 1, 0, 1, 0}, "|a,c,c_,d,e_,f|");
    microstates_[si_base_ + 198] = Microstate({1, 0, 1, 1, 0, 1}, {0, 0, 1, 0, 0, 1}, "|a,c,c_,d,f,f_|");
    microstates_[si_base_ + 199] = Microstate({1, 0, 1, 0, 1, 0}, {0, 0, 1, 1, 1, 0}, "|a,c,c_,d_,e,e_|");
    microstates_[si_base_ + 200] = Microstate({1, 0, 1, 0, 1, 0}, {0, 0, 1, 1, 0, 1}, "|a,c,c_,d_,e,f_|");
    microstates_[si_base_ + 201] = Microstate({1, 0, 1, 0, 1, 1}, {0, 0, 1, 1, 0, 0}, "|a,c,c_,d_,e,f|");
    microstates_[si_base_ + 202] = Microstate({1, 0, 1, 0, 0, 0}, {0, 0, 1, 1, 1, 1}, "|a,c,c_,d_,e_,f_|");
    microstates_[si_base_ + 203] = Microstate({1, 0, 1, 0, 0, 1}, {0, 0, 1, 1, 1, 0}, "|a,c,c_,d_,e_,f|");
    microstates_[si_base_ + 204] = Microstate({1, 0, 1, 0, 0, 1}, {0, 0, 1, 1, 0, 1}, "|a,c,c_,d_,f,f_|");
    microstates_[si_base_ + 205] = Microstate({1, 0, 1, 0, 1, 1}, {0, 0, 1, 0, 0, 1}, "|a,c,c_,e,f,f_|");
    microstates_[si_base_ + 206] = Microstate({1, 0, 1, 0, 0, 1}, {0, 0, 1, 0, 1, 1}, "|a,c,c_,e_,f,f_|");
    microstates_[si_base_ + 207] = Microstate({1, 0, 1, 1, 1, 0}, {0, 0, 0, 1, 0, 1}, "|a,c,d,d_,e,f_|");
    microstates_[si_base_ + 208] = Microstate({1, 0, 1, 1, 0, 0}, {0, 0, 0, 1, 1, 1}, "|a,c,d,d_,e_,f_|");
    microstates_[si_base_ + 209] = Microstate({1, 0, 1, 1, 0, 1}, {0, 0, 0, 1, 1, 0}, "|a,c,d,d_,e_,f|");
    microstates_[si_base_ + 210] = Microstate({1, 0, 1, 1, 0, 1}, {0, 0, 0, 0, 1, 1}, "|a,c,d,e_,f,f_|");
    microstates_[si_base_ + 211] = Microstate({1, 0, 1, 0, 1, 1}, {0, 0, 0, 1, 0, 1}, "|a,c,d_,e,f,f_|");
    microstates_[si_base_ + 212] = Microstate({1, 0, 1, 0, 0, 1}, {0, 0, 0, 1, 1, 1}, "|a,c,d_,e_,f,f_|");
    microstates_[si_base_ + 213] = Microstate({1, 0, 0, 1, 1, 0}, {0, 0, 1, 1, 0, 1}, "|a,c_,d,d_,e,f_|");
    microstates_[si_base_ + 214] = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 1, 1, 0, 0}, "|a,c_,d,d_,e,f|");
    microstates_[si_base_ + 215] = Microstate({1, 0, 0, 1, 0, 0}, {0, 0, 1, 1, 1, 1}, "|a,c_,d,d_,e_,f_|");
    microstates_[si_base_ + 216] = Microstate({1, 0, 0, 1, 0, 1}, {0, 0, 1, 1, 1, 0}, "|a,c_,d,d_,e_,f|");
    microstates_[si_base_ + 217] = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 1, 0, 0, 1}, "|a,c_,d,e,f,f_|");
    microstates_[si_base_ + 218] = Microstate({1, 0, 0, 1, 0, 1}, {0, 0, 1, 0, 1, 1}, "|a,c_,d,e_,f,f_|");
    microstates_[si_base_ + 219] = Microstate({1, 0, 0, 0, 1, 1}, {0, 0, 1, 1, 1, 0}, "|a,c_,d_,e,e_,f|");
    microstates_[si_base_ + 220] = Microstate({1, 0, 0, 0, 1, 1}, {0, 0, 1, 1, 0, 1}, "|a,c_,d_,e,f,f_|");
    microstates_[si_base_ + 221] = Microstate({1, 0, 0, 0, 0, 1}, {0, 0, 1, 1, 1, 1}, "|a,c_,d_,e_,f,f_|");
    microstates_[si_base_ + 222] = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 0, 1, 0, 1}, "|a,d,d_,e,f,f_|");
    microstates_[si_base_ + 223] = Microstate({1, 0, 0, 1, 0, 1}, {0, 0, 0, 1, 1, 1}, "|a,d,d_,e_,f,f_|");
    microstates_[si_base_ + 224] = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 0, 0, 1, 1}, "|a,d,e,e_,f,f_|");
    microstates_[si_base_ + 225] = Microstate({1, 0, 0, 0, 1, 1}, {0, 0, 0, 1, 1, 1}, "|a,d_,e,e_,f,f_|");
    microstates_[si_base_ + 226] = Microstate({0, 1, 1, 1, 0, 0}, {0, 1, 0, 1, 1, 0}, "|b,b_,c,d,d_,e_|");
    microstates_[si_base_ + 227] = Microstate({0, 1, 1, 1, 1, 0}, {0, 1, 0, 1, 0, 0}, "|b,b_,c,d,d_,e|");
    microstates_[si_base_ + 228] = Microstate({0, 1, 1, 1, 0, 0}, {0, 1, 0, 1, 0, 1}, "|b,b_,c,d,d_,f_|");
    microstates_[si_base_ + 229] = Microstate({0, 1, 1, 1, 0, 1}, {0, 1, 0, 1, 0, 0}, "|b,b_,c,d,d_,f|");
    microstates_[si_base_ + 230] = Microstate({0, 1, 1, 1, 1, 0}, {0, 1, 0, 0, 1, 0}, "|b,b_,c,d,e,e_|");
    microstates_[si_base_ + 231] = Microstate({0, 1, 1, 1, 1, 0}, {0, 1, 0, 0, 0, 1}, "|b,b_,c,d,e,f_|");
    microstates_[si_base_ + 232] = Microstate({0, 1, 1, 1, 0, 0}, {0, 1, 0, 0, 1, 1}, "|b,b_,c,d,e_,f_|");
    microstates_[si_base_ + 233] = Microstate({0, 1, 1, 1, 0, 1}, {0, 1, 0, 0, 1, 0}, "|b,b_,c,d,e_,f|");
    microstates_[si_base_ + 234] = Microstate({0, 1, 1, 0, 1, 0}, {0, 1, 0, 1, 1, 0}, "|b,b_,c,d_,e,e_|");
    microstates_[si_base_ + 235] = Microstate({0, 1, 1, 0, 1, 0}, {0, 1, 0, 1, 0, 1}, "|b,b_,c,d_,e,f_|");
    microstates_[si_base_ + 236] = Microstate({0, 1, 1, 0, 1, 1}, {0, 1, 0, 1, 0, 0}, "|b,b_,c,d_,e,f|");
    microstates_[si_base_ + 237] = Microstate({0, 1, 1, 0, 0, 0}, {0, 1, 0, 1, 1, 1}, "|b,b_,c,d_,e_,f_|");
    microstates_[si_base_ + 238] = Microstate({0, 1, 1, 0, 0, 1}, {0, 1, 0, 1, 1, 0}, "|b,b_,c,d_,e_,f|");
    microstates_[si_base_ + 239] = Microstate({0, 1, 1, 0, 1, 0}, {0, 1, 0, 0, 1, 1}, "|b,b_,c,e,e_,f_|");
    microstates_[si_base_ + 240] = Microstate({0, 1, 1, 0, 1, 1}, {0, 1, 0, 0, 1, 0}, "|b,b_,c,e,e_,f|");
    microstates_[si_base_ + 241] = Microstate({0, 1, 1, 0, 1, 1}, {0, 1, 0, 0, 0, 1}, "|b,b_,c,e,f,f_|");
    microstates_[si_base_ + 242] = Microstate({0, 1, 1, 0, 0, 1}, {0, 1, 0, 0, 1, 1}, "|b,b_,c,e_,f,f_|");
    microstates_[si_base_ + 243] = Microstate({0, 1, 1, 1, 0, 0}, {0, 0, 1, 1, 1, 0}, "|b,c,c_,d,d_,e_|");
    microstates_[si_base_ + 244] = Microstate({0, 1, 1, 1, 1, 0}, {0, 0, 1, 1, 0, 0}, "|b,c,c_,d,d_,e|");
    microstates_[si_base_ + 245] = Microstate({0, 1, 1, 1, 0, 0}, {0, 0, 1, 1, 0, 1}, "|b,c,c_,d,d_,f_|");
    microstates_[si_base_ + 246] = Microstate({0, 1, 1, 1, 0, 1}, {0, 0, 1, 1, 0, 0}, "|b,c,c_,d,d_,f|");
    microstates_[si_base_ + 247] = Microstate({0, 1, 1, 1, 1, 0}, {0, 0, 1, 0, 1, 0}, "|b,c,c_,d,e,e_|");
    microstates_[si_base_ + 248] = Microstate({0, 1, 1, 1, 1, 0}, {0, 0, 1, 0, 0, 1}, "|b,c,c_,d,e,f_|");
    microstates_[si_base_ + 249] = Microstate({0, 1, 1, 1, 0, 0}, {0, 0, 1, 0, 1, 1}, "|b,c,c_,d,e_,f_|");
    microstates_[si_base_ + 250] = Microstate({0, 1, 1, 1, 0, 1}, {0, 0, 1, 0, 1, 0}, "|b,c,c_,d,e_,f|");
    microstates_[si_base_ + 251] = Microstate({0, 1, 1, 1, 0, 1}, {0, 0, 1, 0, 0, 1}, "|b,c,c_,d,f,f_|");
    microstates_[si_base_ + 252] = Microstate({0, 1, 1, 0, 1, 0}, {0, 0, 1, 1, 1, 0}, "|b,c,c_,d_,e,e_|");
    microstates_[si_base_ + 253] = Microstate({0, 1, 1, 0, 1, 0}, {0, 0, 1, 1, 0, 1}, "|b,c,c_,d_,e,f_|");
    microstates_[si_base_ + 254] = Microstate({0, 1, 1, 0, 1, 1}, {0, 0, 1, 1, 0, 0}, "|b,c,c_,d_,e,f|");
    microstates_[si_base_ + 255] = Microstate({0, 1, 1, 0, 0, 0}, {0, 0, 1, 1, 1, 1}, "|b,c,c_,d_,e_,f_|");
    microstates_[si_base_ + 256] = Microstate({0, 1, 1, 0, 0, 1}, {0, 0, 1, 1, 1, 0}, "|b,c,c_,d_,e_,f|");
    microstates_[si_base_ + 257] = Microstate({0, 1, 1, 0, 0, 1}, {0, 0, 1, 1, 0, 1}, "|b,c,c_,d_,f,f_|");
    microstates_[si_base_ + 258] = Microstate({0, 1, 1, 0, 1, 0}, {0, 0, 1, 0, 1, 1}, "|b,c,c_,e,e_,f_|");
    microstates_[si_base_ + 259] = Microstate({0, 1, 1, 0, 1, 1}, {0, 0, 1, 0, 1, 0}, "|b,c,c_,e,e_,f|");
    microstates_[si_base_ + 260] = Microstate({0, 1, 1, 1, 1, 0}, {0, 0, 0, 1, 0, 1}, "|b,c,d,d_,e,f_|");
    microstates_[si_base_ + 261] = Microstate({0, 1, 1, 1, 0, 0}, {0, 0, 0, 1, 1, 1}, "|b,c,d,d_,e_,f_|");
    microstates_[si_base_ + 262] = Microstate({0, 1, 1, 1, 0, 1}, {0, 0, 0, 1, 1, 0}, "|b,c,d,d_,e_,f|");
    microstates_[si_base_ + 263] = Microstate({0, 1, 1, 1, 1, 0}, {0, 0, 0, 0, 1, 1}, "|b,c,d,e,e_,f_|");
    microstates_[si_base_ + 264] = Microstate({0, 1, 1, 0, 1, 0}, {0, 0, 0, 1, 1, 1}, "|b,c,d_,e,e_,f_|");
    microstates_[si_base_ + 265] = Microstate({0, 1, 1, 0, 1, 1}, {0, 0, 0, 1, 1, 0}, "|b,c,d_,e,e_,f|");
    microstates_[si_base_ + 266] = Microstate({0, 1, 0, 1, 1, 0}, {0, 0, 1, 1, 0, 1}, "|b,c_,d,d_,e,f_|");
    microstates_[si_base_ + 267] = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 1, 1, 0, 0}, "|b,c_,d,d_,e,f|");
    microstates_[si_base_ + 268] = Microstate({0, 1, 0, 1, 0, 0}, {0, 0, 1, 1, 1, 1}, "|b,c_,d,d_,e_,f_|");
    microstates_[si_base_ + 269] = Microstate({0, 1, 0, 1, 0, 1}, {0, 0, 1, 1, 1, 0}, "|b,c_,d,d_,e_,f|");
    microstates_[si_base_ + 270] = Microstate({0, 1, 0, 1, 1, 0}, {0, 0, 1, 0, 1, 1}, "|b,c_,d,e,e_,f_|");
    microstates_[si_base_ + 271] = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 1, 0, 1, 0}, "|b,c_,d,e,e_,f|");
    microstates_[si_base_ + 272] = Microstate({0, 1, 0, 0, 1, 0}, {0, 0, 1, 1, 1, 1}, "|b,c_,d_,e,e_,f_|");
    microstates_[si_base_ + 273] = Microstate({0, 1, 0, 0, 1, 1}, {0, 0, 1, 1, 1, 0}, "|b,c_,d_,e,e_,f|");
    microstates_[si_base_ + 274] = Microstate({0, 1, 0, 0, 1, 1}, {0, 0, 1, 1, 0, 1}, "|b,c_,d_,e,f,f_|");
    microstates_[si_base_ + 275] = Microstate({0, 1, 0, 1, 1, 0}, {0, 0, 0, 1, 1, 1}, "|b,d,d_,e,e_,f_|");
    microstates_[si_base_ + 276] = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 0, 1, 1, 0}, "|b,d,d_,e,e_,f|");
    microstates_[si_base_ + 277] = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 0, 0, 1, 1}, "|b,d,e,e_,f,f_|");
    microstates_[si_base_ + 278] = Microstate({0, 1, 0, 0, 1, 1}, {0, 0, 0, 1, 1, 1}, "|b,d_,e,e_,f,f_|");
    microstates_[si_base_ + 279] = Microstate({0, 0, 1, 1, 1, 0}, {0, 0, 0, 1, 1, 1}, "|c,d,d_,e,e_,f_|");
    microstates_[si_base_ + 280] = Microstate({0, 0, 1, 1, 1, 1}, {0, 0, 0, 1, 1, 0}, "|c,d,d_,e,e_,f|");
    microstates_[si_base_ + 281] = Microstate({0, 0, 1, 1, 1, 1}, {0, 0, 0, 1, 0, 1}, "|c,d,d_,e,f,f_|");
    microstates_[si_base_ + 282] = Microstate({0, 0, 1, 1, 0, 1}, {0, 0, 0, 1, 1, 1}, "|c,d,d_,e_,f,f_|");
}

// --- Section 3: Configuration Weights ---

void REKS66_Scheme0_Spin0_27SI::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_OSS2(C_L); break;
        case 3: compute_weights_OSS3(C_L); break;
        case 4: compute_weights_OSS4(C_L); break;
        case 5: compute_weights_OSS5(C_L); break;
        case 6: compute_weights_OSS6(C_L); break;
        case 7: compute_weights_OSS7(C_L); break;
        case 8: compute_weights_OSS8(C_L); break;
        case 9: compute_weights_OSS9(C_L); break;
        case 10: compute_weights_OSS10(C_L); break;
        case 11: compute_weights_OSS11(C_L); break;
        case 12: compute_weights_OSS12(C_L); break;
        case 13: compute_weights_OSS13(C_L); break;
        case 14: compute_weights_OSS14(C_L); break;
        case 15: compute_weights_OSS15(C_L); break;
        case 16: compute_weights_OSS16(C_L); break;
        case 17: compute_weights_OSS17(C_L); break;
        case 18: compute_weights_OSS18(C_L); break;
        case 19: compute_weights_DES1(C_L); break;
        case 20: compute_weights_DES2(C_L); break;
        case 21: compute_weights_DES3(C_L); break;
        case 22: compute_weights_TOSS_SPS1_0(C_L); break;
        case 23: compute_weights_TOSS_SPS1_1(C_L); break;
        case 24: compute_weights_TOSS_SPS1_2(C_L); break;
        case 25: compute_weights_TOSS_SPS1_3(C_L); break;
        case 26: compute_weights_TOSS_SPS1_4(C_L); break;
        case 27: compute_weights_HS(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0] = 0.125 * n0_a * n0_b * n0_c;
    C_L[1] = 0.125 * n0_a * n0_b * n0_d;
    C_L[2] = 0.125 * n0_a * n0_c * n0_e;
    C_L[3] = 0.125 * n0_a * n0_d * n0_e;
    C_L[4] = 0.125 * n0_b * n0_c * n0_f;
    C_L[5] = 0.125 * n0_b * n0_d * n0_f;
    C_L[6] = 0.125 * n0_c * n0_e * n0_f;
    C_L[7] = 0.125 * n0_d * n0_e * n0_f;

    C_L[8]  = -0.25 * f_interp_cd * n0_a * n0_b;
    C_L[9]  = +0.25 * f_interp_cd * n0_a * n0_b;

    C_L[10] = -0.25 * f_interp_be * n0_a * n0_c;
    C_L[11] = +0.25 * f_interp_be * n0_a * n0_c;

    C_L[18] = -0.25 * f_interp_be * n0_a * n0_d;
    C_L[19] = +0.25 * f_interp_be * n0_a * n0_d;

    C_L[20] = +0.25 * f_interp_cd * n0_a * n0_e;
    C_L[21] = -0.25 * f_interp_cd * n0_a * n0_e;

    C_L[22] = -0.25 * f_interp_af * n0_b * n0_c;
    C_L[23] = +0.25 * f_interp_af * n0_b * n0_c;

    C_L[30] = -0.25 * f_interp_af * n0_b * n0_d;
    C_L[31] = +0.25 * f_interp_af * n0_b * n0_d;

    C_L[44] = -0.25 * f_interp_af * n0_c * n0_e;
    C_L[45] = +0.25 * f_interp_af * n0_c * n0_e;

    C_L[52] = -0.25 * f_interp_af * n0_d * n0_e;
    C_L[53] = +0.25 * f_interp_af * n0_d * n0_e;

    C_L[54] = +0.25 * f_interp_cd * n0_b * n0_f;
    C_L[55] = -0.25 * f_interp_cd * n0_b * n0_f;

    C_L[56] = +0.25 * f_interp_be * n0_c * n0_f;
    C_L[57] = -0.25 * f_interp_be * n0_c * n0_f;

    C_L[64] = +0.25 * f_interp_be * n0_d * n0_f;
    C_L[65] = -0.25 * f_interp_be * n0_d * n0_f;

    C_L[66] = +0.25 * f_interp_cd * n0_e * n0_f;
    C_L[67] = -0.25 * f_interp_cd * n0_e * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;

    const double f_interp_be = f_interp(m0_b * m0_e);
    const double f_interp_cd = f_interp(m0_c * m0_d);

    C_L[22] = 0.5 * m0_b * m0_c;
    C_L[23] = -0.25 * m0_b * m0_c;

    C_L[24] = 0.25 * f_interp_cd * m0_b;
    C_L[25] = -0.25 * f_interp_cd * m0_b;
    C_L[27] = -0.25 * f_interp_cd * m0_b;
    C_L[29] = 0.25 * f_interp_cd * m0_b;

    C_L[30] = 0.5 * m0_b * m0_d;
    C_L[31] = -0.25 * m0_b * m0_d;

    C_L[32] = 0.25 * f_interp_be * m0_c;
    C_L[33] = -0.25 * f_interp_be * m0_c;

    C_L[35] = 0.25 * f_interp_be * m0_d;
    C_L[36] = -0.25 * f_interp_be * m0_d;

    C_L[38] = -0.25 * f_interp_be * m0_c;
    C_L[40] = 0.25 * f_interp_be * m0_c;

    C_L[41] = -0.25 * f_interp_be * m0_d;
    C_L[43] = 0.25 * f_interp_be * m0_d;

    C_L[44] = 0.5 * m0_c * m0_e;
    C_L[45] = -0.25 * m0_c * m0_e;

    C_L[46] = 0.25 * f_interp_cd * m0_e;
    C_L[47] = -0.25 * f_interp_cd * m0_e;
    C_L[49] = -0.25 * f_interp_cd * m0_e;
    C_L[51] = 0.25 * f_interp_cd * m0_e;

    C_L[52] = 0.5 * m0_d * m0_e;
    C_L[53] = -0.25 * m0_d * m0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS2(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;

    const double f_interp_af = f_interp(m0_a * m0_f);
    const double f_interp_cd = f_interp(m0_c * m0_d);

    C_L[10] = 0.5 * m0_a * m0_c;
    C_L[11] = -0.25 * m0_a * m0_c;

    C_L[12] = 0.25 * f_interp_cd * m0_a;
    C_L[13] = -0.25 * f_interp_cd * m0_a;
    C_L[15] = -0.25 * f_interp_cd * m0_a;
    C_L[17] = 0.25 * f_interp_cd * m0_a;

    C_L[18] = 0.5 * m0_a * m0_d;
    C_L[19] = -0.25 * m0_a * m0_d;

    C_L[33] = -0.25 * f_interp_af * m0_c;
    C_L[34] = 0.25 * f_interp_af * m0_c;

    C_L[36] = -0.25 * f_interp_af * m0_d;
    C_L[37] = 0.25 * f_interp_af * m0_d;

    C_L[38] = -0.25 * f_interp_af * m0_c;
    C_L[39] = 0.25 * f_interp_af * m0_c;

    C_L[41] = -0.25 * f_interp_af * m0_d;
    C_L[42] = 0.25 * f_interp_af * m0_d;

    C_L[56] = -0.25 * m0_c * m0_f;
    C_L[57] = 0.5 * m0_c * m0_f;

    C_L[58] = 0.25 * f_interp_cd * m0_f;
    C_L[60] = -0.25 * f_interp_cd * m0_f;
    C_L[62] = -0.25 * f_interp_cd * m0_f;
    C_L[63] = 0.25 * f_interp_cd * m0_f;

    C_L[64] = -0.25 * m0_d * m0_f;
    C_L[65] = 0.5 * m0_d * m0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS3(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;

    const double f_interp_af = f_interp(m0_a * m0_f);
    const double f_interp_be = f_interp(m0_b * m0_e);

    C_L[8]  = 0.5 * m0_a * m0_b;
    C_L[9]  = -0.25 * m0_a * m0_b;

    C_L[13] = -0.25 * f_interp_be * m0_a;
    C_L[14] = 0.25 * f_interp_be * m0_a;
    C_L[15] = -0.25 * f_interp_be * m0_a;
    C_L[16] = 0.25 * f_interp_be * m0_a;

    C_L[20] = -0.25 * m0_a * m0_e;
    C_L[21] = 0.5 * m0_a * m0_e;

    C_L[25] = -0.25 * f_interp_af * m0_b;
    C_L[26] = 0.25 * f_interp_af * m0_b;
    C_L[27] = -0.25 * f_interp_af * m0_b;
    C_L[28] = 0.25 * f_interp_af * m0_b;

    C_L[47] = -0.25 * f_interp_af * m0_e;
    C_L[48] = 0.25 * f_interp_af * m0_e;
    C_L[49] = -0.25 * f_interp_af * m0_e;
    C_L[50] = 0.25 * f_interp_af * m0_e;

    C_L[54] = -0.25 * m0_b * m0_f;
    C_L[55] = 0.5 * m0_b * m0_f;

    C_L[59] = 0.25 * f_interp_be * m0_f;
    C_L[60] = -0.25 * f_interp_be * m0_f;
    C_L[61] = 0.25 * f_interp_be * m0_f;
    C_L[62] = -0.25 * f_interp_be * m0_f;

    C_L[66] = -0.25 * m0_e * m0_f;
    C_L[67] = 0.5 * m0_e * m0_f;
}

// --- Section 4: Weight Derivatives w.r.t. n-layer FONs (PPS only; OSS stubs are zero) ---

void REKS66_Scheme0_Spin0_27SI::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSS2(dC, d2C, pair_idx); break;
        case 3: compute_weight_derivs_OSS3(dC, d2C, pair_idx); break;
        case 27: compute_weight_derivs_HS(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;

    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    if (pair_idx == 0) {
        const double dx_dn_af = n0_f - n0_a;
        const double d2x_dn2_af = -2.0;
        const double df_dn_af = df_interp_af * dx_dn_af;
        const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

        dC_dfon[0] = 0.125 * n0_b * n0_c;
        dC_dfon[1] = 0.125 * n0_b * n0_d;
        dC_dfon[2] = 0.125 * n0_c * n0_e;
        dC_dfon[3] = 0.125 * n0_d * n0_e;
        dC_dfon[4] = -0.125 * n0_b * n0_c;
        dC_dfon[5] = -0.125 * n0_b * n0_d;
        dC_dfon[6] = -0.125 * n0_c * n0_e;
        dC_dfon[7] = -0.125 * n0_d * n0_e;

        dC_dfon[8] = -0.25 * f_interp_cd * n0_b;
        dC_dfon[9] = +0.25 * f_interp_cd * n0_b;

        dC_dfon[10] = -0.25 * f_interp_be * n0_c;
        dC_dfon[11] = +0.25 * f_interp_be * n0_c;

        dC_dfon[18] = -0.25 * f_interp_be * n0_d;
        dC_dfon[19] = +0.25 * f_interp_be * n0_d;

        dC_dfon[20] = +0.25 * f_interp_cd * n0_e;
        dC_dfon[21] = -0.25 * f_interp_cd * n0_e;

        dC_dfon[22] = -0.25 * df_dn_af * n0_b * n0_c;
        dC_dfon[23] = +0.25 * df_dn_af * n0_b * n0_c;
        d2C_dfon2[22] = -0.25 * d2f_dn2_af * n0_b * n0_c;
        d2C_dfon2[23] = +0.25 * d2f_dn2_af * n0_b * n0_c;

        dC_dfon[30] = -0.25 * df_dn_af * n0_b * n0_d;
        dC_dfon[31] = +0.25 * df_dn_af * n0_b * n0_d;
        d2C_dfon2[30] = -0.25 * d2f_dn2_af * n0_b * n0_d;
        d2C_dfon2[31] = +0.25 * d2f_dn2_af * n0_b * n0_d;

        dC_dfon[44] = -0.25 * df_dn_af * n0_c * n0_e;
        dC_dfon[45] = +0.25 * df_dn_af * n0_c * n0_e;
        d2C_dfon2[44] = -0.25 * d2f_dn2_af * n0_c * n0_e;
        d2C_dfon2[45] = +0.25 * d2f_dn2_af * n0_c * n0_e;

        dC_dfon[52] = -0.25 * df_dn_af * n0_d * n0_e;
        dC_dfon[53] = +0.25 * df_dn_af * n0_d * n0_e;
        d2C_dfon2[52] = -0.25 * d2f_dn2_af * n0_d * n0_e;
        d2C_dfon2[53] = +0.25 * d2f_dn2_af * n0_d * n0_e;

        dC_dfon[54] = -0.25 * f_interp_cd * n0_b;
        dC_dfon[55] = +0.25 * f_interp_cd * n0_b;

        dC_dfon[56] = -0.25 * f_interp_be * n0_c;
        dC_dfon[57] = +0.25 * f_interp_be * n0_c;

        dC_dfon[64] = -0.25 * f_interp_be * n0_d;
        dC_dfon[65] = +0.25 * f_interp_be * n0_d;

        dC_dfon[66] = -0.25 * f_interp_cd * n0_e;
        dC_dfon[67] = +0.25 * f_interp_cd * n0_e;

    } else if (pair_idx == 1) {
        const double dx_dn_be = n0_e - n0_b;
        const double d2x_dn2_be = -2.0;
        const double df_dn_be = df_interp_be * dx_dn_be;
        const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

        dC_dfon[0] = 0.125 * n0_a * n0_c;
        dC_dfon[1] = 0.125 * n0_a * n0_d;
        dC_dfon[2] = -0.125 * n0_a * n0_c;
        dC_dfon[3] = -0.125 * n0_a * n0_d;
        dC_dfon[4] = 0.125 * n0_c * n0_f;
        dC_dfon[5] = 0.125 * n0_d * n0_f;
        dC_dfon[6] = -0.125 * n0_c * n0_f;
        dC_dfon[7] = -0.125 * n0_d * n0_f;

        dC_dfon[8] = -0.25 * f_interp_cd * n0_a;
        dC_dfon[9] = +0.25 * f_interp_cd * n0_a;

        dC_dfon[10] = -0.25 * df_dn_be * n0_a * n0_c;
        dC_dfon[11] = +0.25 * df_dn_be * n0_a * n0_c;
        d2C_dfon2[10] = -0.25 * d2f_dn2_be * n0_a * n0_c;
        d2C_dfon2[11] = +0.25 * d2f_dn2_be * n0_a * n0_c;

        dC_dfon[18] = -0.25 * df_dn_be * n0_a * n0_d;
        dC_dfon[19] = +0.25 * df_dn_be * n0_a * n0_d;
        d2C_dfon2[18] = -0.25 * d2f_dn2_be * n0_a * n0_d;
        d2C_dfon2[19] = +0.25 * d2f_dn2_be * n0_a * n0_d;

        dC_dfon[20] = -0.25 * f_interp_cd * n0_a;
        dC_dfon[21] = +0.25 * f_interp_cd * n0_a;

        dC_dfon[22] = -0.25 * f_interp_af * n0_c;
        dC_dfon[23] = +0.25 * f_interp_af * n0_c;

        dC_dfon[30] = -0.25 * f_interp_af * n0_d;
        dC_dfon[31] = +0.25 * f_interp_af * n0_d;

        dC_dfon[44] = +0.25 * f_interp_af * n0_c;
        dC_dfon[45] = -0.25 * f_interp_af * n0_c;

        dC_dfon[52] = +0.25 * f_interp_af * n0_d;
        dC_dfon[53] = -0.25 * f_interp_af * n0_d;

        dC_dfon[54] = +0.25 * f_interp_cd * n0_f;
        dC_dfon[55] = -0.25 * f_interp_cd * n0_f;

        dC_dfon[56] = +0.25 * df_dn_be * n0_c * n0_f;
        dC_dfon[57] = -0.25 * df_dn_be * n0_c * n0_f;
        d2C_dfon2[56] = +0.25 * d2f_dn2_be * n0_c * n0_f;
        d2C_dfon2[57] = -0.25 * d2f_dn2_be * n0_c * n0_f;

        dC_dfon[64] = +0.25 * df_dn_be * n0_d * n0_f;
        dC_dfon[65] = -0.25 * df_dn_be * n0_d * n0_f;
        d2C_dfon2[64] = +0.25 * d2f_dn2_be * n0_d * n0_f;
        d2C_dfon2[65] = -0.25 * d2f_dn2_be * n0_d * n0_f;

        dC_dfon[66] = -0.25 * f_interp_cd * n0_f;
        dC_dfon[67] = +0.25 * f_interp_cd * n0_f;

    } else if (pair_idx == 2) {
        const double dx_dn_cd = n0_d - n0_c;
        const double d2x_dn2_cd = -2.0;
        const double df_dn_cd = df_interp_cd * dx_dn_cd;
        const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

        dC_dfon[0] = 0.125 * n0_a * n0_b;
        dC_dfon[1] = -0.125 * n0_a * n0_b;
        dC_dfon[2] = 0.125 * n0_a * n0_e;
        dC_dfon[3] = -0.125 * n0_a * n0_e;
        dC_dfon[4] = 0.125 * n0_b * n0_f;
        dC_dfon[5] = -0.125 * n0_b * n0_f;
        dC_dfon[6] = 0.125 * n0_e * n0_f;
        dC_dfon[7] = -0.125 * n0_e * n0_f;

        dC_dfon[8] = -0.25 * df_dn_cd * n0_a * n0_b;
        dC_dfon[9] = +0.25 * df_dn_cd * n0_a * n0_b;
        d2C_dfon2[8] = -0.25 * d2f_dn2_cd * n0_a * n0_b;
        d2C_dfon2[9] = +0.25 * d2f_dn2_cd * n0_a * n0_b;

        dC_dfon[10] = -0.25 * f_interp_be * n0_a;
        dC_dfon[11] = +0.25 * f_interp_be * n0_a;

        dC_dfon[18] = +0.25 * f_interp_be * n0_a;
        dC_dfon[19] = -0.25 * f_interp_be * n0_a;

        dC_dfon[20] = +0.25 * df_dn_cd * n0_a * n0_e;
        dC_dfon[21] = -0.25 * df_dn_cd * n0_a * n0_e;
        d2C_dfon2[20] = +0.25 * d2f_dn2_cd * n0_a * n0_e;
        d2C_dfon2[21] = -0.25 * d2f_dn2_cd * n0_a * n0_e;

        dC_dfon[22] = -0.25 * f_interp_af * n0_b;
        dC_dfon[23] = +0.25 * f_interp_af * n0_b;

        dC_dfon[30] = +0.25 * f_interp_af * n0_b;
        dC_dfon[31] = -0.25 * f_interp_af * n0_b;

        dC_dfon[44] = -0.25 * f_interp_af * n0_e;
        dC_dfon[45] = +0.25 * f_interp_af * n0_e;

        dC_dfon[52] = +0.25 * f_interp_af * n0_e;
        dC_dfon[53] = -0.25 * f_interp_af * n0_e;

        dC_dfon[54] = +0.25 * df_dn_cd * n0_b * n0_f;
        dC_dfon[55] = -0.25 * df_dn_cd * n0_b * n0_f;
        d2C_dfon2[54] = +0.25 * d2f_dn2_cd * n0_b * n0_f;
        d2C_dfon2[55] = -0.25 * d2f_dn2_cd * n0_b * n0_f;

        dC_dfon[56] = +0.25 * f_interp_be * n0_f;
        dC_dfon[57] = -0.25 * f_interp_be * n0_f;

        dC_dfon[64] = -0.25 * f_interp_be * n0_f;
        dC_dfon[65] = +0.25 * f_interp_be * n0_f;

        dC_dfon[66] = +0.25 * df_dn_cd * n0_e * n0_f;
        dC_dfon[67] = -0.25 * df_dn_cd * n0_e * n0_f;
        d2C_dfon2[66] = +0.25 * d2f_dn2_cd * n0_e * n0_f;
        d2C_dfon2[67] = -0.25 * d2f_dn2_cd * n0_e * n0_f;
    }
}

// OSS1: n-layer derivative is zero; m-layer derivative in OSS1_oss_fon().
void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// OSS2: n-layer derivative is zero; m-layer derivative in OSS2_oss_fon().
void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// OSS3: n-layer derivative is zero; m-layer derivative in OSS3_oss_fon().
void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS3(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// --- Section 5: Per-config FON derivatives (m-FON) ---

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS1_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_be = m0_b * m0_e;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_be = m0_e - m0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[22] = 0.5 * m0_c;
    dC_dfon[23] = -0.25 * m0_c;

    dC_dfon[24] = 0.25 * f_interp_cd;
    dC_dfon[25] = -0.25 * f_interp_cd;
    dC_dfon[27] = -0.25 * f_interp_cd;
    dC_dfon[29] = 0.25 * f_interp_cd;

    dC_dfon[30] = 0.5 * m0_d;
    dC_dfon[31] = -0.25 * m0_d;

    dC_dfon[32] = 0.25 * df_dn_be * m0_c;
    dC_dfon[33] = -0.25 * df_dn_be * m0_c;
    d2C_dfon2[32] = 0.25 * d2f_dn2_be * m0_c;
    d2C_dfon2[33] = -0.25 * d2f_dn2_be * m0_c;

    dC_dfon[35] = 0.25 * df_dn_be * m0_d;
    dC_dfon[36] = -0.25 * df_dn_be * m0_d;
    d2C_dfon2[35] = 0.25 * d2f_dn2_be * m0_d;
    d2C_dfon2[36] = -0.25 * d2f_dn2_be * m0_d;

    dC_dfon[38] = -0.25 * df_dn_be * m0_c;
    dC_dfon[40] = 0.25 * df_dn_be * m0_c;
    d2C_dfon2[38] = -0.25 * d2f_dn2_be * m0_c;
    d2C_dfon2[40] = 0.25 * d2f_dn2_be * m0_c;

    dC_dfon[41] = -0.25 * df_dn_be * m0_d;
    dC_dfon[43] = 0.25 * df_dn_be * m0_d;
    d2C_dfon2[41] = -0.25 * d2f_dn2_be * m0_d;
    d2C_dfon2[43] = 0.25 * d2f_dn2_be * m0_d;

    dC_dfon[44] = -0.5 * m0_c;
    dC_dfon[45] = 0.25 * m0_c;

    dC_dfon[46] = -0.25 * f_interp_cd;
    dC_dfon[47] = 0.25 * f_interp_cd;
    dC_dfon[49] = 0.25 * f_interp_cd;
    dC_dfon[51] = -0.25 * f_interp_cd;

    dC_dfon[52] = -0.5 * m0_d;
    dC_dfon[53] = 0.25 * m0_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS1_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_be = m0_b * m0_e;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = m0_d - m0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[22] = 0.5 * m0_b;
    dC_dfon[23] = -0.25 * m0_b;

    dC_dfon[24] = 0.25 * df_dn_cd * m0_b;
    dC_dfon[25] = -0.25 * df_dn_cd * m0_b;
    dC_dfon[27] = -0.25 * df_dn_cd * m0_b;
    dC_dfon[29] = 0.25 * df_dn_cd * m0_b;
    d2C_dfon2[24] = 0.25 * d2f_dn2_cd * m0_b;
    d2C_dfon2[25] = -0.25 * d2f_dn2_cd * m0_b;
    d2C_dfon2[27] = -0.25 * d2f_dn2_cd * m0_b;
    d2C_dfon2[29] = 0.25 * d2f_dn2_cd * m0_b;

    dC_dfon[30] = -0.5 * m0_b;
    dC_dfon[31] = 0.25 * m0_b;

    dC_dfon[32] = 0.25 * f_interp_be;
    dC_dfon[33] = -0.25 * f_interp_be;

    dC_dfon[35] = -0.25 * f_interp_be;
    dC_dfon[36] = 0.25 * f_interp_be;

    dC_dfon[38] = -0.25 * f_interp_be;
    dC_dfon[40] = 0.25 * f_interp_be;

    dC_dfon[41] = 0.25 * f_interp_be;
    dC_dfon[43] = -0.25 * f_interp_be;

    dC_dfon[44] = 0.5 * m0_e;
    dC_dfon[45] = -0.25 * m0_e;

    dC_dfon[46] = 0.25 * df_dn_cd * m0_e;
    dC_dfon[47] = -0.25 * df_dn_cd * m0_e;
    dC_dfon[49] = -0.25 * df_dn_cd * m0_e;
    dC_dfon[51] = 0.25 * df_dn_cd * m0_e;
    d2C_dfon2[46] = 0.25 * d2f_dn2_cd * m0_e;
    d2C_dfon2[47] = -0.25 * d2f_dn2_cd * m0_e;
    d2C_dfon2[49] = -0.25 * d2f_dn2_cd * m0_e;
    d2C_dfon2[51] = 0.25 * d2f_dn2_cd * m0_e;

    dC_dfon[52] = -0.5 * m0_e;
    dC_dfon[53] = 0.25 * m0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS2_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_af = m0_f - m0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[10] = 0.5 * m0_c;
    dC_dfon[11] = -0.25 * m0_c;

    dC_dfon[12] = 0.25 * f_interp_cd;
    dC_dfon[13] = -0.25 * f_interp_cd;
    dC_dfon[15] = -0.25 * f_interp_cd;
    dC_dfon[17] = 0.25 * f_interp_cd;

    dC_dfon[18] = 0.5 * m0_d;
    dC_dfon[19] = -0.25 * m0_d;

    dC_dfon[33] = -0.25 * df_dn_af * m0_c;
    dC_dfon[34] = 0.25 * df_dn_af * m0_c;
    d2C_dfon2[33] = -0.25 * d2f_dn2_af * m0_c;
    d2C_dfon2[34] = 0.25 * d2f_dn2_af * m0_c;

    dC_dfon[36] = -0.25 * df_dn_af * m0_d;
    dC_dfon[37] = 0.25 * df_dn_af * m0_d;
    d2C_dfon2[36] = -0.25 * d2f_dn2_af * m0_d;
    d2C_dfon2[37] = 0.25 * d2f_dn2_af * m0_d;

    dC_dfon[38] = -0.25 * df_dn_af * m0_c;
    dC_dfon[39] = 0.25 * df_dn_af * m0_c;
    d2C_dfon2[38] = -0.25 * d2f_dn2_af * m0_c;
    d2C_dfon2[39] = 0.25 * d2f_dn2_af * m0_c;

    dC_dfon[41] = -0.25 * df_dn_af * m0_d;
    dC_dfon[42] = 0.25 * df_dn_af * m0_d;
    d2C_dfon2[41] = -0.25 * d2f_dn2_af * m0_d;
    d2C_dfon2[42] = 0.25 * d2f_dn2_af * m0_d;

    dC_dfon[56] = 0.25 * m0_c;
    dC_dfon[57] = -0.5 * m0_c;

    dC_dfon[58] = -0.25 * f_interp_cd;
    dC_dfon[60] = 0.25 * f_interp_cd;
    dC_dfon[62] = 0.25 * f_interp_cd;
    dC_dfon[63] = -0.25 * f_interp_cd;

    dC_dfon[64] = 0.25 * m0_d;
    dC_dfon[65] = -0.5 * m0_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS2_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = m0_d - m0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[10] = 0.5 * m0_a;
    dC_dfon[11] = -0.25 * m0_a;

    dC_dfon[12] = 0.25 * df_dn_cd * m0_a;
    dC_dfon[13] = -0.25 * df_dn_cd * m0_a;
    dC_dfon[15] = -0.25 * df_dn_cd * m0_a;
    dC_dfon[17] = 0.25 * df_dn_cd * m0_a;
    d2C_dfon2[12] = 0.25 * d2f_dn2_cd * m0_a;
    d2C_dfon2[13] = -0.25 * d2f_dn2_cd * m0_a;
    d2C_dfon2[15] = -0.25 * d2f_dn2_cd * m0_a;
    d2C_dfon2[17] = 0.25 * d2f_dn2_cd * m0_a;

    dC_dfon[18] = -0.5 * m0_a;
    dC_dfon[19] = 0.25 * m0_a;

    dC_dfon[33] = -0.25 * f_interp_af;
    dC_dfon[34] = 0.25 * f_interp_af;

    dC_dfon[36] = 0.25 * f_interp_af;
    dC_dfon[37] = -0.25 * f_interp_af;

    dC_dfon[38] = -0.25 * f_interp_af;
    dC_dfon[39] = 0.25 * f_interp_af;

    dC_dfon[41] = 0.25 * f_interp_af;
    dC_dfon[42] = -0.25 * f_interp_af;

    dC_dfon[56] = -0.25 * m0_f;
    dC_dfon[57] = 0.5 * m0_f;

    dC_dfon[58] = 0.25 * df_dn_cd * m0_f;
    dC_dfon[60] = -0.25 * df_dn_cd * m0_f;
    dC_dfon[62] = -0.25 * df_dn_cd * m0_f;
    dC_dfon[63] = 0.25 * df_dn_cd * m0_f;
    d2C_dfon2[58] = 0.25 * d2f_dn2_cd * m0_f;
    d2C_dfon2[60] = -0.25 * d2f_dn2_cd * m0_f;
    d2C_dfon2[62] = -0.25 * d2f_dn2_cd * m0_f;
    d2C_dfon2[63] = 0.25 * d2f_dn2_cd * m0_f;

    dC_dfon[64] = 0.25 * m0_f;
    dC_dfon[65] = -0.5 * m0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS3_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_be = m0_b * m0_e;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);

    const double dx_dn_af = m0_f - m0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[8] = 0.5 * m0_b;
    dC_dfon[9] = -0.25 * m0_b;

    dC_dfon[13] = -0.25 * f_interp_be;
    dC_dfon[14] = 0.25 * f_interp_be;
    dC_dfon[15] = -0.25 * f_interp_be;
    dC_dfon[16] = 0.25 * f_interp_be;

    dC_dfon[20] = -0.25 * m0_e;
    dC_dfon[21] = 0.5 * m0_e;

    dC_dfon[25] = -0.25 * df_dn_af * m0_b;
    dC_dfon[26] = 0.25 * df_dn_af * m0_b;
    dC_dfon[27] = -0.25 * df_dn_af * m0_b;
    dC_dfon[28] = 0.25 * df_dn_af * m0_b;
    d2C_dfon2[25] = -0.25 * d2f_dn2_af * m0_b;
    d2C_dfon2[26] = 0.25 * d2f_dn2_af * m0_b;
    d2C_dfon2[27] = -0.25 * d2f_dn2_af * m0_b;
    d2C_dfon2[28] = 0.25 * d2f_dn2_af * m0_b;

    dC_dfon[47] = -0.25 * df_dn_af * m0_e;
    dC_dfon[48] = 0.25 * df_dn_af * m0_e;
    dC_dfon[49] = -0.25 * df_dn_af * m0_e;
    dC_dfon[50] = 0.25 * df_dn_af * m0_e;
    d2C_dfon2[47] = -0.25 * d2f_dn2_af * m0_e;
    d2C_dfon2[48] = 0.25 * d2f_dn2_af * m0_e;
    d2C_dfon2[49] = -0.25 * d2f_dn2_af * m0_e;
    d2C_dfon2[50] = 0.25 * d2f_dn2_af * m0_e;

    dC_dfon[54] = 0.25 * m0_b;
    dC_dfon[55] = -0.5 * m0_b;

    dC_dfon[59] = -0.25 * f_interp_be;
    dC_dfon[60] = 0.25 * f_interp_be;
    dC_dfon[61] = -0.25 * f_interp_be;
    dC_dfon[62] = 0.25 * f_interp_be;

    dC_dfon[66] = 0.25 * m0_e;
    dC_dfon[67] = -0.5 * m0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS3_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_be = m0_b * m0_e;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);

    const double dx_dn_be = m0_e - m0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[8] = 0.5 * m0_a;
    dC_dfon[9] = -0.25 * m0_a;

    dC_dfon[13] = -0.25 * df_dn_be * m0_a;
    dC_dfon[14] = 0.25 * df_dn_be * m0_a;
    dC_dfon[15] = -0.25 * df_dn_be * m0_a;
    dC_dfon[16] = 0.25 * df_dn_be * m0_a;
    d2C_dfon2[13] = -0.25 * d2f_dn2_be * m0_a;
    d2C_dfon2[14] = 0.25 * d2f_dn2_be * m0_a;
    d2C_dfon2[15] = -0.25 * d2f_dn2_be * m0_a;
    d2C_dfon2[16] = 0.25 * d2f_dn2_be * m0_a;

    dC_dfon[20] = 0.25 * m0_a;
    dC_dfon[21] = -0.5 * m0_a;

    dC_dfon[25] = -0.25 * f_interp_af;
    dC_dfon[26] = 0.25 * f_interp_af;
    dC_dfon[27] = -0.25 * f_interp_af;
    dC_dfon[28] = 0.25 * f_interp_af;

    dC_dfon[47] = 0.25 * f_interp_af;
    dC_dfon[48] = -0.25 * f_interp_af;
    dC_dfon[49] = 0.25 * f_interp_af;
    dC_dfon[50] = -0.25 * f_interp_af;

    dC_dfon[54] = -0.25 * m0_f;
    dC_dfon[55] = 0.5 * m0_f;

    dC_dfon[59] = 0.25 * df_dn_be * m0_f;
    dC_dfon[60] = -0.25 * df_dn_be * m0_f;
    dC_dfon[61] = 0.25 * df_dn_be * m0_f;
    dC_dfon[62] = -0.25 * df_dn_be * m0_f;
    d2C_dfon2[59] = 0.25 * d2f_dn2_be * m0_f;
    d2C_dfon2[60] = -0.25 * d2f_dn2_be * m0_f;
    d2C_dfon2[61] = 0.25 * d2f_dn2_be * m0_f;
    d2C_dfon2[62] = -0.25 * d2f_dn2_be * m0_f;

    dC_dfon[66] = 0.25 * m0_f;
    dC_dfon[67] = -0.5 * m0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS4_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;
    const double fon_prod_bd = m1_b * m1_d;
    const double fon_prod_ce = m1_c * m1_e;

    const double f_interp_bd = f_interp(fon_prod_bd);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_bd = m1_d - m1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd + df_interp_bd * d2x_dn2_bd;

    dC_dfon[22] = 0.5 * m1_c;
    dC_dfon[23] = -0.25 * m1_c;
    dC_dfon[52] = -0.5 * m1_e;
    dC_dfon[53] = 0.25 * m1_e;

    dC_dfon[si_base_ + 64] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 65] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 72] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 74] = 0.25 * f_interp_ce;

    dC_dfon[si_base_ + 89] = 0.5 * m1_e;
    dC_dfon[si_base_ + 90] = -0.25 * m1_e;

    dC_dfon[si_base_ + 94] = 0.25 * df_dn_bd * m1_c;
    dC_dfon[si_base_ + 97] = -0.25 * df_dn_bd * m1_c;
    d2C_dfon2[si_base_ + 94] = 0.25 * d2f_dn2_bd * m1_c;
    d2C_dfon2[si_base_ + 97] = -0.25 * d2f_dn2_bd * m1_c;

    dC_dfon[si_base_ + 128] = 0.25 * df_dn_bd * m1_e;
    dC_dfon[si_base_ + 130] = -0.25 * df_dn_bd * m1_e;
    d2C_dfon2[si_base_ + 128] = 0.25 * d2f_dn2_bd * m1_e;
    d2C_dfon2[si_base_ + 130] = -0.25 * d2f_dn2_bd * m1_e;

    dC_dfon[si_base_ + 136] = -0.25 * df_dn_bd * m1_c;
    dC_dfon[si_base_ + 140] = 0.25 * df_dn_bd * m1_c;
    d2C_dfon2[si_base_ + 136] = -0.25 * d2f_dn2_bd * m1_c;
    d2C_dfon2[si_base_ + 140] = 0.25 * d2f_dn2_bd * m1_c;

    dC_dfon[si_base_ + 182] = -0.25 * df_dn_bd * m1_e;
    dC_dfon[si_base_ + 186] = 0.25 * df_dn_bd * m1_e;
    d2C_dfon2[si_base_ + 182] = -0.25 * d2f_dn2_bd * m1_e;
    d2C_dfon2[si_base_ + 186] = 0.25 * d2f_dn2_bd * m1_e;

    dC_dfon[si_base_ + 192] = -0.5 * m1_c;
    dC_dfon[si_base_ + 193] = 0.25 * m1_c;

    dC_dfon[si_base_ + 207] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 208] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 213] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 215] = -0.25 * f_interp_ce;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS4_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;
    const double fon_prod_bd = m1_b * m1_d;
    const double fon_prod_ce = m1_c * m1_e;

    const double f_interp_bd = f_interp(fon_prod_bd);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_ce = m1_e - m1_c;
    const double d2x_dn2_ce = -2.0;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;
    const double d2f_dn2_ce = d2f_interp_ce * dx_dn_ce * dx_dn_ce + df_interp_ce * d2x_dn2_ce;

    dC_dfon[22] = 0.5 * m1_b;
    dC_dfon[23] = -0.25 * m1_b;
    dC_dfon[52] = -0.5 * m1_d;
    dC_dfon[53] = 0.25 * m1_d;

    dC_dfon[si_base_ + 64] = 0.25 * df_dn_ce * m1_b;
    dC_dfon[si_base_ + 65] = -0.25 * df_dn_ce * m1_b;
    dC_dfon[si_base_ + 72] = -0.25 * df_dn_ce * m1_b;
    dC_dfon[si_base_ + 74] = 0.25 * df_dn_ce * m1_b;
    d2C_dfon2[si_base_ + 64] = 0.25 * d2f_dn2_ce * m1_b;
    d2C_dfon2[si_base_ + 65] = -0.25 * d2f_dn2_ce * m1_b;
    d2C_dfon2[si_base_ + 72] = -0.25 * d2f_dn2_ce * m1_b;
    d2C_dfon2[si_base_ + 74] = 0.25 * d2f_dn2_ce * m1_b;

    dC_dfon[si_base_ + 89] = -0.5 * m1_b;
    dC_dfon[si_base_ + 90] = 0.25 * m1_b;

    dC_dfon[si_base_ + 94] = 0.25 * f_interp_bd;
    dC_dfon[si_base_ + 97] = -0.25 * f_interp_bd;

    dC_dfon[si_base_ + 128] = -0.25 * f_interp_bd;
    dC_dfon[si_base_ + 130] = 0.25 * f_interp_bd;

    dC_dfon[si_base_ + 136] = -0.25 * f_interp_bd;
    dC_dfon[si_base_ + 140] = 0.25 * f_interp_bd;

    dC_dfon[si_base_ + 182] = 0.25 * f_interp_bd;
    dC_dfon[si_base_ + 186] = -0.25 * f_interp_bd;

    dC_dfon[si_base_ + 192] = 0.5 * m1_d;
    dC_dfon[si_base_ + 193] = -0.25 * m1_d;

    dC_dfon[si_base_ + 207] = 0.25 * df_dn_ce * m1_d;
    dC_dfon[si_base_ + 208] = -0.25 * df_dn_ce * m1_d;
    dC_dfon[si_base_ + 213] = -0.25 * df_dn_ce * m1_d;
    dC_dfon[si_base_ + 215] = 0.25 * df_dn_ce * m1_d;
    d2C_dfon2[si_base_ + 207] = 0.25 * d2f_dn2_ce * m1_d;
    d2C_dfon2[si_base_ + 208] = -0.25 * d2f_dn2_ce * m1_d;
    d2C_dfon2[si_base_ + 213] = -0.25 * d2f_dn2_ce * m1_d;
    d2C_dfon2[si_base_ + 215] = 0.25 * d2f_dn2_ce * m1_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS5_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;
    const double fon_prod_af = m1_a * m1_f;
    const double fon_prod_ce = m1_c * m1_e;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_af = m1_f - m1_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[13] = -0.25 * f_interp_ce;
    dC_dfon[14] = 0.25 * f_interp_ce;
    dC_dfon[17] = 0.25 * f_interp_ce;

    dC_dfon[59] = -0.25 * f_interp_ce;
    dC_dfon[60] = 0.25 * f_interp_ce;
    dC_dfon[63] = -0.25 * f_interp_ce;

    dC_dfon[si_base_ + 4] = 0.5 * m1_c;
    dC_dfon[si_base_ + 5] = -0.25 * m1_c;

    dC_dfon[si_base_ + 16] = -0.25 * f_interp_ce;

    dC_dfon[si_base_ + 25] = -0.25 * m1_e;
    dC_dfon[si_base_ + 30] = 0.5 * m1_e;

    dC_dfon[si_base_ + 97] = -0.25 * df_dn_af * m1_c;
    dC_dfon[si_base_ + 98] = 0.25 * df_dn_af * m1_c;
    d2C_dfon2[si_base_ + 97] = -0.25 * d2f_dn2_af * m1_c;
    d2C_dfon2[si_base_ + 98] = 0.25 * d2f_dn2_af * m1_c;

    dC_dfon[si_base_ + 130] = -0.25 * df_dn_af * m1_e;
    dC_dfon[si_base_ + 131] = 0.25 * df_dn_af * m1_e;
    d2C_dfon2[si_base_ + 130] = -0.25 * d2f_dn2_af * m1_e;
    d2C_dfon2[si_base_ + 131] = 0.25 * d2f_dn2_af * m1_e;

    dC_dfon[si_base_ + 136] = -0.25 * df_dn_af * m1_c;
    dC_dfon[si_base_ + 137] = 0.25 * df_dn_af * m1_c;
    d2C_dfon2[si_base_ + 136] = -0.25 * d2f_dn2_af * m1_c;
    d2C_dfon2[si_base_ + 137] = 0.25 * d2f_dn2_af * m1_c;

    dC_dfon[si_base_ + 182] = -0.25 * df_dn_af * m1_e;
    dC_dfon[si_base_ + 183] = 0.25 * df_dn_af * m1_e;
    d2C_dfon2[si_base_ + 182] = -0.25 * d2f_dn2_af * m1_e;
    d2C_dfon2[si_base_ + 183] = 0.25 * d2f_dn2_af * m1_e;

    dC_dfon[si_base_ + 251] = 0.25 * m1_c;
    dC_dfon[si_base_ + 257] = -0.5 * m1_c;

    dC_dfon[si_base_ + 274] = 0.25 * f_interp_ce;

    dC_dfon[si_base_ + 277] = 0.25 * m1_e;
    dC_dfon[si_base_ + 278] = -0.5 * m1_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS5_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;
    const double fon_prod_af = m1_a * m1_f;
    const double fon_prod_ce = m1_c * m1_e;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_ce = m1_e - m1_c;
    const double d2x_dn2_ce = -2.0;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;
    const double d2f_dn2_ce = d2f_interp_ce * dx_dn_ce * dx_dn_ce + df_interp_ce * d2x_dn2_ce;

    dC_dfon[13] = -0.25 * df_dn_ce * m1_a;
    dC_dfon[14] = 0.25 * df_dn_ce * m1_a;
    dC_dfon[17] = 0.25 * df_dn_ce * m1_a;
    d2C_dfon2[13] = -0.25 * d2f_dn2_ce * m1_a;
    d2C_dfon2[14] = 0.25 * d2f_dn2_ce * m1_a;
    d2C_dfon2[17] = 0.25 * d2f_dn2_ce * m1_a;

    dC_dfon[59] = 0.25 * df_dn_ce * m1_f;
    dC_dfon[60] = -0.25 * df_dn_ce * m1_f;
    dC_dfon[63] = 0.25 * df_dn_ce * m1_f;
    d2C_dfon2[59] = 0.25 * d2f_dn2_ce * m1_f;
    d2C_dfon2[60] = -0.25 * d2f_dn2_ce * m1_f;
    d2C_dfon2[63] = 0.25 * d2f_dn2_ce * m1_f;

    dC_dfon[si_base_ + 4] = 0.5 * m1_a;
    dC_dfon[si_base_ + 5] = -0.25 * m1_a;

    dC_dfon[si_base_ + 16] = -0.25 * df_dn_ce * m1_a;
    d2C_dfon2[si_base_ + 16] = -0.25 * d2f_dn2_ce * m1_a;

    dC_dfon[si_base_ + 25] = 0.25 * m1_a;
    dC_dfon[si_base_ + 30] = -0.5 * m1_a;

    dC_dfon[si_base_ + 97] = -0.25 * f_interp_af;
    dC_dfon[si_base_ + 98] = 0.25 * f_interp_af;

    dC_dfon[si_base_ + 130] = 0.25 * f_interp_af;
    dC_dfon[si_base_ + 131] = -0.25 * f_interp_af;

    dC_dfon[si_base_ + 136] = -0.25 * f_interp_af;
    dC_dfon[si_base_ + 137] = 0.25 * f_interp_af;

    dC_dfon[si_base_ + 182] = 0.25 * f_interp_af;
    dC_dfon[si_base_ + 183] = -0.25 * f_interp_af;

    dC_dfon[si_base_ + 251] = -0.25 * m1_f;
    dC_dfon[si_base_ + 257] = 0.5 * m1_f;

    dC_dfon[si_base_ + 274] = -0.25 * df_dn_ce * m1_f;
    d2C_dfon2[si_base_ + 274] = -0.25 * d2f_dn2_ce * m1_f;

    dC_dfon[si_base_ + 277] = 0.25 * m1_f;
    dC_dfon[si_base_ + 278] = -0.5 * m1_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS6_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;
    const double fon_prod_af = m1_a * m1_f;
    const double fon_prod_bd = m1_b * m1_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    const double dx_dn_af = m1_f - m1_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[12] = 0.25 * f_interp_bd;
    dC_dfon[13] = -0.25 * f_interp_bd;
    dC_dfon[16] = 0.25 * f_interp_bd;

    dC_dfon[58] = -0.25 * f_interp_bd;
    dC_dfon[60] = 0.25 * f_interp_bd;
    dC_dfon[61] = -0.25 * f_interp_bd;

    dC_dfon[si_base_] = 0.5 * m1_b;
    dC_dfon[si_base_ + 1] = -0.25 * m1_b;

    dC_dfon[si_base_ + 16] = -0.25 * f_interp_bd;

    dC_dfon[si_base_ + 40] = 0.5 * m1_d;
    dC_dfon[si_base_ + 41] = -0.25 * m1_d;

    dC_dfon[si_base_ + 65] = -0.25 * df_dn_af * m1_b;
    dC_dfon[si_base_ + 66] = 0.25 * df_dn_af * m1_b;
    dC_dfon[si_base_ + 72] = -0.25 * df_dn_af * m1_b;
    dC_dfon[si_base_ + 73] = 0.25 * df_dn_af * m1_b;
    d2C_dfon2[si_base_ + 65] = -0.25 * d2f_dn2_af * m1_b;
    d2C_dfon2[si_base_ + 66] = 0.25 * d2f_dn2_af * m1_b;
    d2C_dfon2[si_base_ + 72] = -0.25 * d2f_dn2_af * m1_b;
    d2C_dfon2[si_base_ + 73] = 0.25 * d2f_dn2_af * m1_b;

    dC_dfon[si_base_ + 208] = -0.25 * df_dn_af * m1_d;
    dC_dfon[si_base_ + 209] = 0.25 * df_dn_af * m1_d;
    dC_dfon[si_base_ + 213] = -0.25 * df_dn_af * m1_d;
    dC_dfon[si_base_ + 214] = 0.25 * df_dn_af * m1_d;
    d2C_dfon2[si_base_ + 208] = -0.25 * d2f_dn2_af * m1_d;
    d2C_dfon2[si_base_ + 209] = 0.25 * d2f_dn2_af * m1_d;
    d2C_dfon2[si_base_ + 213] = -0.25 * d2f_dn2_af * m1_d;
    d2C_dfon2[si_base_ + 214] = 0.25 * d2f_dn2_af * m1_d;

    dC_dfon[si_base_ + 241] = 0.25 * m1_b;
    dC_dfon[si_base_ + 242] = -0.5 * m1_b;

    dC_dfon[si_base_ + 274] = 0.25 * f_interp_bd;

    dC_dfon[si_base_ + 281] = 0.25 * m1_d;
    dC_dfon[si_base_ + 282] = -0.5 * m1_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS6_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;
    const double fon_prod_af = m1_a * m1_f;
    const double fon_prod_bd = m1_b * m1_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    const double dx_dn_bd = m1_d - m1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd + df_interp_bd * d2x_dn2_bd;

    dC_dfon[12] = 0.25 * df_dn_bd * m1_a;
    dC_dfon[13] = -0.25 * df_dn_bd * m1_a;
    dC_dfon[16] = 0.25 * df_dn_bd * m1_a;
    d2C_dfon2[12] = 0.25 * d2f_dn2_bd * m1_a;
    d2C_dfon2[13] = -0.25 * d2f_dn2_bd * m1_a;
    d2C_dfon2[16] = 0.25 * d2f_dn2_bd * m1_a;

    dC_dfon[58] = 0.25 * df_dn_bd * m1_f;
    dC_dfon[60] = -0.25 * df_dn_bd * m1_f;
    dC_dfon[61] = 0.25 * df_dn_bd * m1_f;
    d2C_dfon2[58] = 0.25 * d2f_dn2_bd * m1_f;
    d2C_dfon2[60] = -0.25 * d2f_dn2_bd * m1_f;
    d2C_dfon2[61] = 0.25 * d2f_dn2_bd * m1_f;

    dC_dfon[si_base_] = 0.5 * m1_a;
    dC_dfon[si_base_ + 1] = -0.25 * m1_a;

    dC_dfon[si_base_ + 16] = -0.25 * df_dn_bd * m1_a;
    d2C_dfon2[si_base_ + 16] = -0.25 * d2f_dn2_bd * m1_a;

    dC_dfon[si_base_ + 40] = -0.5 * m1_a;
    dC_dfon[si_base_ + 41] = 0.25 * m1_a;

    dC_dfon[si_base_ + 65] = -0.25 * f_interp_af;
    dC_dfon[si_base_ + 66] = 0.25 * f_interp_af;
    dC_dfon[si_base_ + 72] = -0.25 * f_interp_af;
    dC_dfon[si_base_ + 73] = 0.25 * f_interp_af;

    dC_dfon[si_base_ + 208] = 0.25 * f_interp_af;
    dC_dfon[si_base_ + 209] = -0.25 * f_interp_af;
    dC_dfon[si_base_ + 213] = 0.25 * f_interp_af;
    dC_dfon[si_base_ + 214] = -0.25 * f_interp_af;

    dC_dfon[si_base_ + 241] = -0.25 * m1_f;
    dC_dfon[si_base_ + 242] = 0.5 * m1_f;

    dC_dfon[si_base_ + 274] = -0.25 * df_dn_bd * m1_f;
    d2C_dfon2[si_base_ + 274] = -0.25 * d2f_dn2_bd * m1_f;

    dC_dfon[si_base_ + 281] = 0.25 * m1_f;
    dC_dfon[si_base_ + 282] = -0.5 * m1_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS7_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;
    const double fon_prod_bf = m2_b * m2_f;
    const double fon_prod_cd = m2_c * m2_d;

    const double f_interp_bf = f_interp(fon_prod_bf);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_bf = m2_f - m2_b;
    const double d2x_dn2_bf = -2.0;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;
    const double d2f_dn2_bf = d2f_interp_bf * dx_dn_bf * dx_dn_bf + df_interp_bf * d2x_dn2_bf;

    dC_dfon[33] = -0.25 * df_dn_bf * m2_c;
    dC_dfon[34] = 0.25 * df_dn_bf * m2_c;
    d2C_dfon2[33] = -0.25 * d2f_dn2_bf * m2_c;
    d2C_dfon2[34] = 0.25 * d2f_dn2_bf * m2_c;

    dC_dfon[36] = -0.25 * df_dn_bf * m2_d;
    dC_dfon[37] = 0.25 * df_dn_bf * m2_d;
    d2C_dfon2[36] = -0.25 * d2f_dn2_bf * m2_d;
    d2C_dfon2[37] = 0.25 * d2f_dn2_bf * m2_d;

    dC_dfon[40] = 0.25 * df_dn_bf * m2_c;
    d2C_dfon2[40] = 0.25 * d2f_dn2_bf * m2_c;

    dC_dfon[43] = 0.25 * df_dn_bf * m2_d;
    d2C_dfon2[43] = 0.25 * d2f_dn2_bf * m2_d;

    dC_dfon[si_base_ + 59] = 0.5 * m2_c;
    dC_dfon[si_base_ + 60] = -0.25 * m2_c;

    dC_dfon[si_base_ + 61] = 0.25 * f_interp_cd;
    dC_dfon[si_base_ + 62] = -0.25 * f_interp_cd;
    dC_dfon[si_base_ + 67] = -0.25 * f_interp_cd;
    dC_dfon[si_base_ + 69] = 0.25 * f_interp_cd;

    dC_dfon[si_base_ + 76] = 0.5 * m2_d;
    dC_dfon[si_base_ + 77] = -0.25 * m2_d;

    dC_dfon[si_base_ + 142] = -0.25 * df_dn_bf * m2_c;
    d2C_dfon2[si_base_ + 142] = -0.25 * d2f_dn2_bf * m2_c;

    dC_dfon[si_base_ + 181] = -0.25 * df_dn_bf * m2_d;
    d2C_dfon2[si_base_ + 181] = -0.25 * d2f_dn2_bf * m2_d;

    dC_dfon[si_base_ + 205] = 0.25 * m2_c;
    dC_dfon[si_base_ + 206] = -0.5 * m2_c;

    dC_dfon[si_base_ + 210] = -0.25 * f_interp_cd;
    dC_dfon[si_base_ + 212] = 0.25 * f_interp_cd;
    dC_dfon[si_base_ + 218] = 0.25 * f_interp_cd;
    dC_dfon[si_base_ + 221] = -0.25 * f_interp_cd;

    dC_dfon[si_base_ + 222] = 0.25 * m2_d;
    dC_dfon[si_base_ + 223] = -0.5 * m2_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS7_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;
    const double fon_prod_bf = m2_b * m2_f;
    const double fon_prod_cd = m2_c * m2_d;

    const double f_interp_bf = f_interp(fon_prod_bf);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = m2_d - m2_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[33] = -0.25 * f_interp_bf;
    dC_dfon[34] = 0.25 * f_interp_bf;

    dC_dfon[36] = 0.25 * f_interp_bf;
    dC_dfon[37] = -0.25 * f_interp_bf;

    dC_dfon[40] = 0.25 * f_interp_bf;

    dC_dfon[43] = -0.25 * f_interp_bf;

    dC_dfon[si_base_ + 59] = 0.5 * m2_b;
    dC_dfon[si_base_ + 60] = -0.25 * m2_b;

    dC_dfon[si_base_ + 61] = 0.25 * df_dn_cd * m2_b;
    dC_dfon[si_base_ + 62] = -0.25 * df_dn_cd * m2_b;
    dC_dfon[si_base_ + 67] = -0.25 * df_dn_cd * m2_b;
    dC_dfon[si_base_ + 69] = 0.25 * df_dn_cd * m2_b;
    d2C_dfon2[si_base_ + 61] = 0.25 * d2f_dn2_cd * m2_b;
    d2C_dfon2[si_base_ + 62] = -0.25 * d2f_dn2_cd * m2_b;
    d2C_dfon2[si_base_ + 67] = -0.25 * d2f_dn2_cd * m2_b;
    d2C_dfon2[si_base_ + 69] = 0.25 * d2f_dn2_cd * m2_b;

    dC_dfon[si_base_ + 76] = -0.5 * m2_b;
    dC_dfon[si_base_ + 77] = 0.25 * m2_b;

    dC_dfon[si_base_ + 142] = -0.25 * f_interp_bf;

    dC_dfon[si_base_ + 181] = 0.25 * f_interp_bf;

    dC_dfon[si_base_ + 205] = -0.25 * m2_f;
    dC_dfon[si_base_ + 206] = 0.5 * m2_f;

    dC_dfon[si_base_ + 210] = 0.25 * df_dn_cd * m2_f;
    dC_dfon[si_base_ + 212] = -0.25 * df_dn_cd * m2_f;
    dC_dfon[si_base_ + 218] = -0.25 * df_dn_cd * m2_f;
    dC_dfon[si_base_ + 221] = 0.25 * df_dn_cd * m2_f;
    d2C_dfon2[si_base_ + 210] = 0.25 * d2f_dn2_cd * m2_f;
    d2C_dfon2[si_base_ + 212] = -0.25 * d2f_dn2_cd * m2_f;
    d2C_dfon2[si_base_ + 218] = -0.25 * d2f_dn2_cd * m2_f;
    d2C_dfon2[si_base_ + 221] = 0.25 * d2f_dn2_cd * m2_f;

    dC_dfon[si_base_ + 222] = 0.25 * m2_f;
    dC_dfon[si_base_ + 223] = -0.5 * m2_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS8_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;
    const double fon_prod_ae = m2_a * m2_e;
    const double fon_prod_cd = m2_c * m2_d;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_ae = m2_e - m2_a;
    const double d2x_dn2_ae = -2.0;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;
    const double d2f_dn2_ae = d2f_interp_ae * dx_dn_ae * dx_dn_ae + df_interp_ae * d2x_dn2_ae;

    dC_dfon[32] = 0.25 * df_dn_ae * m2_c;
    dC_dfon[33] = -0.25 * df_dn_ae * m2_c;
    d2C_dfon2[32] = 0.25 * d2f_dn2_ae * m2_c;
    d2C_dfon2[33] = -0.25 * d2f_dn2_ae * m2_c;

    dC_dfon[35] = 0.25 * df_dn_ae * m2_d;
    dC_dfon[36] = -0.25 * df_dn_ae * m2_d;
    d2C_dfon2[35] = 0.25 * d2f_dn2_ae * m2_d;
    d2C_dfon2[36] = -0.25 * d2f_dn2_ae * m2_d;

    dC_dfon[39] = 0.25 * df_dn_ae * m2_c;
    d2C_dfon2[39] = 0.25 * d2f_dn2_ae * m2_c;

    dC_dfon[42] = 0.25 * df_dn_ae * m2_d;
    d2C_dfon2[42] = 0.25 * d2f_dn2_ae * m2_d;

    dC_dfon[si_base_ + 6] = 0.5 * m2_c;
    dC_dfon[si_base_ + 7] = -0.25 * m2_c;

    dC_dfon[si_base_ + 8] = 0.25 * f_interp_cd;
    dC_dfon[si_base_ + 9] = -0.25 * f_interp_cd;
    dC_dfon[si_base_ + 14] = -0.25 * f_interp_cd;
    dC_dfon[si_base_ + 17] = 0.25 * f_interp_cd;

    dC_dfon[si_base_ + 23] = 0.5 * m2_d;
    dC_dfon[si_base_ + 24] = -0.25 * m2_d;

    dC_dfon[si_base_ + 142] = -0.25 * df_dn_ae * m2_c;
    d2C_dfon2[si_base_ + 142] = -0.25 * d2f_dn2_ae * m2_c;

    dC_dfon[si_base_ + 181] = -0.25 * df_dn_ae * m2_d;
    d2C_dfon2[si_base_ + 181] = -0.25 * d2f_dn2_ae * m2_d;

    dC_dfon[si_base_ + 258] = -0.5 * m2_c;
    dC_dfon[si_base_ + 259] = 0.25 * m2_c;

    dC_dfon[si_base_ + 263] = -0.25 * f_interp_cd;
    dC_dfon[si_base_ + 264] = 0.25 * f_interp_cd;
    dC_dfon[si_base_ + 270] = 0.25 * f_interp_cd;
    dC_dfon[si_base_ + 272] = -0.25 * f_interp_cd;

    dC_dfon[si_base_ + 275] = -0.5 * m2_d;
    dC_dfon[si_base_ + 276] = 0.25 * m2_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS8_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;
    const double fon_prod_ae = m2_a * m2_e;
    const double fon_prod_cd = m2_c * m2_d;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = m2_d - m2_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[32] = 0.25 * f_interp_ae;
    dC_dfon[33] = -0.25 * f_interp_ae;

    dC_dfon[35] = -0.25 * f_interp_ae;
    dC_dfon[36] = 0.25 * f_interp_ae;

    dC_dfon[39] = 0.25 * f_interp_ae;

    dC_dfon[42] = -0.25 * f_interp_ae;

    dC_dfon[si_base_ + 6] = 0.5 * m2_a;
    dC_dfon[si_base_ + 7] = -0.25 * m2_a;

    dC_dfon[si_base_ + 8] = 0.25 * df_dn_cd * m2_a;
    dC_dfon[si_base_ + 9] = -0.25 * df_dn_cd * m2_a;
    dC_dfon[si_base_ + 14] = -0.25 * df_dn_cd * m2_a;
    dC_dfon[si_base_ + 17] = 0.25 * df_dn_cd * m2_a;
    d2C_dfon2[si_base_ + 8] = 0.25 * d2f_dn2_cd * m2_a;
    d2C_dfon2[si_base_ + 9] = -0.25 * d2f_dn2_cd * m2_a;
    d2C_dfon2[si_base_ + 14] = -0.25 * d2f_dn2_cd * m2_a;
    d2C_dfon2[si_base_ + 17] = 0.25 * d2f_dn2_cd * m2_a;

    dC_dfon[si_base_ + 23] = -0.5 * m2_a;
    dC_dfon[si_base_ + 24] = 0.25 * m2_a;

    dC_dfon[si_base_ + 142] = -0.25 * f_interp_ae;

    dC_dfon[si_base_ + 181] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 258] = 0.5 * m2_e;
    dC_dfon[si_base_ + 259] = -0.25 * m2_e;

    dC_dfon[si_base_ + 263] = 0.25 * df_dn_cd * m2_e;
    dC_dfon[si_base_ + 264] = -0.25 * df_dn_cd * m2_e;
    dC_dfon[si_base_ + 270] = -0.25 * df_dn_cd * m2_e;
    dC_dfon[si_base_ + 272] = 0.25 * df_dn_cd * m2_e;
    d2C_dfon2[si_base_ + 263] = 0.25 * d2f_dn2_cd * m2_e;
    d2C_dfon2[si_base_ + 264] = -0.25 * d2f_dn2_cd * m2_e;
    d2C_dfon2[si_base_ + 270] = -0.25 * d2f_dn2_cd * m2_e;
    d2C_dfon2[si_base_ + 272] = 0.25 * d2f_dn2_cd * m2_e;

    dC_dfon[si_base_ + 275] = -0.5 * m2_e;
    dC_dfon[si_base_ + 276] = 0.25 * m2_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS9_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;
    const double fon_prod_ae = m2_a * m2_e;
    const double fon_prod_bf = m2_b * m2_f;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_bf = f_interp(fon_prod_bf);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);

    const double dx_dn_ae = m2_e - m2_a;
    const double d2x_dn2_ae = -2.0;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;
    const double d2f_dn2_ae = d2f_interp_ae * dx_dn_ae * dx_dn_ae + df_interp_ae * d2x_dn2_ae;

    dC_dfon[8]  = 0.5 * m2_b;
    dC_dfon[9]  = -0.25 * m2_b;
    dC_dfon[66] = 0.25 * m2_f;
    dC_dfon[67] = -0.5 * m2_f;

    dC_dfon[si_base_ + 9] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 10] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 14] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 15] = 0.25 * f_interp_bf;

    dC_dfon[si_base_ + 47] = -0.25 * m2_f;
    dC_dfon[si_base_ + 52] = 0.5 * m2_f;

    dC_dfon[si_base_ + 62] = -0.25 * df_dn_ae * m2_b;
    dC_dfon[si_base_ + 63] = 0.25 * df_dn_ae * m2_b;
    dC_dfon[si_base_ + 67] = -0.25 * df_dn_ae * m2_b;
    dC_dfon[si_base_ + 68] = 0.25 * df_dn_ae * m2_b;
    d2C_dfon2[si_base_ + 62] = -0.25 * d2f_dn2_ae * m2_b;
    d2C_dfon2[si_base_ + 63] = 0.25 * d2f_dn2_ae * m2_b;
    d2C_dfon2[si_base_ + 67] = -0.25 * d2f_dn2_ae * m2_b;
    d2C_dfon2[si_base_ + 68] = 0.25 * d2f_dn2_ae * m2_b;

    dC_dfon[si_base_ + 211] = 0.25 * df_dn_ae * m2_f;
    dC_dfon[si_base_ + 212] = -0.25 * df_dn_ae * m2_f;
    dC_dfon[si_base_ + 217] = 0.25 * df_dn_ae * m2_f;
    dC_dfon[si_base_ + 218] = -0.25 * df_dn_ae * m2_f;
    d2C_dfon2[si_base_ + 211] = 0.25 * d2f_dn2_ae * m2_f;
    d2C_dfon2[si_base_ + 212] = -0.25 * d2f_dn2_ae * m2_f;
    d2C_dfon2[si_base_ + 217] = 0.25 * d2f_dn2_ae * m2_f;
    d2C_dfon2[si_base_ + 218] = -0.25 * d2f_dn2_ae * m2_f;

    dC_dfon[si_base_ + 230] = 0.25 * m2_b;
    dC_dfon[si_base_ + 234] = -0.5 * m2_b;

    dC_dfon[si_base_ + 264] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 265] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 270] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 271] = -0.25 * f_interp_bf;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS9_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;
    const double fon_prod_ae = m2_a * m2_e;
    const double fon_prod_bf = m2_b * m2_f;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_bf = f_interp(fon_prod_bf);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);

    const double dx_dn_bf = m2_f - m2_b;
    const double d2x_dn2_bf = -2.0;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;
    const double d2f_dn2_bf = d2f_interp_bf * dx_dn_bf * dx_dn_bf + df_interp_bf * d2x_dn2_bf;

    dC_dfon[8]  = 0.5 * m2_a;
    dC_dfon[9]  = -0.25 * m2_a;
    dC_dfon[66] = 0.25 * m2_e;
    dC_dfon[67] = -0.5 * m2_e;

    dC_dfon[si_base_ + 9] = -0.25 * df_dn_bf * m2_a;
    dC_dfon[si_base_ + 10] = 0.25 * df_dn_bf * m2_a;
    dC_dfon[si_base_ + 14] = -0.25 * df_dn_bf * m2_a;
    dC_dfon[si_base_ + 15] = 0.25 * df_dn_bf * m2_a;
    d2C_dfon2[si_base_ + 9] = -0.25 * d2f_dn2_bf * m2_a;
    d2C_dfon2[si_base_ + 10] = 0.25 * d2f_dn2_bf * m2_a;
    d2C_dfon2[si_base_ + 14] = -0.25 * d2f_dn2_bf * m2_a;
    d2C_dfon2[si_base_ + 15] = 0.25 * d2f_dn2_bf * m2_a;

    dC_dfon[si_base_ + 47] = 0.25 * m2_a;
    dC_dfon[si_base_ + 52] = -0.5 * m2_a;

    dC_dfon[si_base_ + 62] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 63] = 0.25 * f_interp_ae;
    dC_dfon[si_base_ + 67] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 68] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 211] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 212] = 0.25 * f_interp_ae;
    dC_dfon[si_base_ + 217] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 218] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 230] = -0.25 * m2_e;
    dC_dfon[si_base_ + 234] = 0.5 * m2_e;

    dC_dfon[si_base_ + 264] = -0.25 * df_dn_bf * m2_e;
    dC_dfon[si_base_ + 265] = 0.25 * df_dn_bf * m2_e;
    dC_dfon[si_base_ + 270] = -0.25 * df_dn_bf * m2_e;
    dC_dfon[si_base_ + 271] = 0.25 * df_dn_bf * m2_e;
    d2C_dfon2[si_base_ + 264] = -0.25 * d2f_dn2_bf * m2_e;
    d2C_dfon2[si_base_ + 265] = 0.25 * d2f_dn2_bf * m2_e;
    d2C_dfon2[si_base_ + 270] = -0.25 * d2f_dn2_bf * m2_e;
    d2C_dfon2[si_base_ + 271] = 0.25 * d2f_dn2_bf * m2_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS10_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;
    const double fon_prod_bd = m3_b * m3_d;
    const double fon_prod_cf = m3_c * m3_f;

    const double f_interp_bd = f_interp(fon_prod_bd);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_bd = m3_d - m3_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd + df_interp_bd * d2x_dn2_bd;

    dC_dfon[si_base_ + 59] = 0.5 * m3_c;
    dC_dfon[si_base_ + 60] = -0.25 * m3_c;

    dC_dfon[si_base_ + 65] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 66] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 74] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 75] = -0.25 * f_interp_cf;

    dC_dfon[si_base_ + 91] = -0.25 * m3_f;
    dC_dfon[si_base_ + 92] = 0.5 * m3_f;

    dC_dfon[si_base_ + 93] = 0.25 * df_dn_bd * m3_c;
    dC_dfon[si_base_ + 95] = -0.25 * df_dn_bd * m3_c;
    d2C_dfon2[si_base_ + 93] = 0.25 * d2f_dn2_bd * m3_c;
    d2C_dfon2[si_base_ + 95] = -0.25 * d2f_dn2_bd * m3_c;

    dC_dfon[si_base_ + 129] = 0.25 * df_dn_bd * m3_f;
    dC_dfon[si_base_ + 133] = -0.25 * df_dn_bd * m3_f;
    d2C_dfon2[si_base_ + 129] = 0.25 * d2f_dn2_bd * m3_f;
    d2C_dfon2[si_base_ + 133] = -0.25 * d2f_dn2_bd * m3_f;

    dC_dfon[si_base_ + 134] = -0.25 * df_dn_bd * m3_c;
    dC_dfon[si_base_ + 138] = 0.25 * df_dn_bd * m3_c;
    d2C_dfon2[si_base_ + 134] = -0.25 * d2f_dn2_bd * m3_c;
    d2C_dfon2[si_base_ + 138] = 0.25 * d2f_dn2_bd * m3_c;

    dC_dfon[si_base_ + 185] = -0.25 * df_dn_bd * m3_f;
    dC_dfon[si_base_ + 189] = 0.25 * df_dn_bd * m3_f;
    d2C_dfon2[si_base_ + 185] = -0.25 * d2f_dn2_bd * m3_f;
    d2C_dfon2[si_base_ + 189] = 0.25 * d2f_dn2_bd * m3_f;

    dC_dfon[si_base_ + 190] = -0.5 * m3_c;
    dC_dfon[si_base_ + 191] = 0.25 * m3_c;

    dC_dfon[si_base_ + 208] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 209] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 215] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 216] = 0.25 * f_interp_cf;

    dC_dfon[si_base_ + 222] = 0.25 * m3_f;
    dC_dfon[si_base_ + 223] = -0.5 * m3_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS10_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;
    const double fon_prod_bd = m3_b * m3_d;
    const double fon_prod_cf = m3_c * m3_f;

    const double f_interp_bd = f_interp(fon_prod_bd);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_cf = m3_f - m3_c;
    const double d2x_dn2_cf = -2.0;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;
    const double d2f_dn2_cf = d2f_interp_cf * dx_dn_cf * dx_dn_cf + df_interp_cf * d2x_dn2_cf;

    dC_dfon[si_base_ + 59] = 0.5 * m3_b;
    dC_dfon[si_base_ + 60] = -0.25 * m3_b;

    dC_dfon[si_base_ + 65] = -0.25 * df_dn_cf * m3_b;
    dC_dfon[si_base_ + 66] = 0.25 * df_dn_cf * m3_b;
    dC_dfon[si_base_ + 74] = 0.25 * df_dn_cf * m3_b;
    dC_dfon[si_base_ + 75] = -0.25 * df_dn_cf * m3_b;
    d2C_dfon2[si_base_ + 65] = -0.25 * d2f_dn2_cf * m3_b;
    d2C_dfon2[si_base_ + 66] = 0.25 * d2f_dn2_cf * m3_b;
    d2C_dfon2[si_base_ + 74] = 0.25 * d2f_dn2_cf * m3_b;
    d2C_dfon2[si_base_ + 75] = -0.25 * d2f_dn2_cf * m3_b;

    dC_dfon[si_base_ + 91] = 0.25 * m3_b;
    dC_dfon[si_base_ + 92] = -0.5 * m3_b;

    dC_dfon[si_base_ + 93] = 0.25 * f_interp_bd;
    dC_dfon[si_base_ + 95] = -0.25 * f_interp_bd;

    dC_dfon[si_base_ + 129] = -0.25 * f_interp_bd;
    dC_dfon[si_base_ + 133] = 0.25 * f_interp_bd;

    dC_dfon[si_base_ + 134] = -0.25 * f_interp_bd;
    dC_dfon[si_base_ + 138] = 0.25 * f_interp_bd;

    dC_dfon[si_base_ + 185] = 0.25 * f_interp_bd;
    dC_dfon[si_base_ + 189] = -0.25 * f_interp_bd;

    dC_dfon[si_base_ + 190] = 0.5 * m3_d;
    dC_dfon[si_base_ + 191] = -0.25 * m3_d;

    dC_dfon[si_base_ + 208] = -0.25 * df_dn_cf * m3_d;
    dC_dfon[si_base_ + 209] = 0.25 * df_dn_cf * m3_d;
    dC_dfon[si_base_ + 215] = 0.25 * df_dn_cf * m3_d;
    dC_dfon[si_base_ + 216] = -0.25 * df_dn_cf * m3_d;
    d2C_dfon2[si_base_ + 208] = -0.25 * d2f_dn2_cf * m3_d;
    d2C_dfon2[si_base_ + 209] = 0.25 * d2f_dn2_cf * m3_d;
    d2C_dfon2[si_base_ + 215] = 0.25 * d2f_dn2_cf * m3_d;
    d2C_dfon2[si_base_ + 216] = -0.25 * d2f_dn2_cf * m3_d;

    dC_dfon[si_base_ + 222] = 0.25 * m3_d;
    dC_dfon[si_base_ + 223] = -0.5 * m3_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS11_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;
    const double fon_prod_ae = m3_a * m3_e;
    const double fon_prod_cf = m3_c * m3_f;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_ae = m3_e - m3_a;
    const double d2x_dn2_ae = -2.0;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;
    const double d2f_dn2_ae = d2f_interp_ae * dx_dn_ae * dx_dn_ae + df_interp_ae * d2x_dn2_ae;

    dC_dfon[si_base_ + 4] = 0.5 * m3_c;
    dC_dfon[si_base_ + 5] = -0.25 * m3_c;

    dC_dfon[si_base_ + 9] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 10] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 17] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 18] = -0.25 * f_interp_cf;

    dC_dfon[si_base_ + 29] = -0.25 * m3_f;
    dC_dfon[si_base_ + 35] = 0.5 * m3_f;

    dC_dfon[si_base_ + 95] = -0.25 * df_dn_ae * m3_c;
    dC_dfon[si_base_ + 96] = 0.25 * df_dn_ae * m3_c;
    d2C_dfon2[si_base_ + 95] = -0.25 * d2f_dn2_ae * m3_c;
    d2C_dfon2[si_base_ + 96] = 0.25 * d2f_dn2_ae * m3_c;

    dC_dfon[si_base_ + 132] = 0.25 * df_dn_ae * m3_f;
    dC_dfon[si_base_ + 133] = -0.25 * df_dn_ae * m3_f;
    d2C_dfon2[si_base_ + 132] = 0.25 * d2f_dn2_ae * m3_f;
    d2C_dfon2[si_base_ + 133] = -0.25 * d2f_dn2_ae * m3_f;

    dC_dfon[si_base_ + 134] = -0.25 * df_dn_ae * m3_c;
    dC_dfon[si_base_ + 135] = 0.25 * df_dn_ae * m3_c;
    d2C_dfon2[si_base_ + 134] = -0.25 * d2f_dn2_ae * m3_c;
    d2C_dfon2[si_base_ + 135] = 0.25 * d2f_dn2_ae * m3_c;

    dC_dfon[si_base_ + 184] = 0.25 * df_dn_ae * m3_f;
    dC_dfon[si_base_ + 185] = -0.25 * df_dn_ae * m3_f;
    d2C_dfon2[si_base_ + 184] = 0.25 * d2f_dn2_ae * m3_f;
    d2C_dfon2[si_base_ + 185] = -0.25 * d2f_dn2_ae * m3_f;

    dC_dfon[si_base_ + 247] = 0.25 * m3_c;
    dC_dfon[si_base_ + 252] = -0.5 * m3_c;

    dC_dfon[si_base_ + 264] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 265] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 272] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 273] = 0.25 * f_interp_cf;

    dC_dfon[si_base_ + 277] = 0.25 * m3_f;
    dC_dfon[si_base_ + 278] = -0.5 * m3_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS11_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;
    const double fon_prod_ae = m3_a * m3_e;
    const double fon_prod_cf = m3_c * m3_f;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_cf = m3_f - m3_c;
    const double d2x_dn2_cf = -2.0;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;
    const double d2f_dn2_cf = d2f_interp_cf * dx_dn_cf * dx_dn_cf + df_interp_cf * d2x_dn2_cf;

    dC_dfon[si_base_ + 4] = 0.5 * m3_a;
    dC_dfon[si_base_ + 5] = -0.25 * m3_a;

    dC_dfon[si_base_ + 9] = -0.25 * df_dn_cf * m3_a;
    dC_dfon[si_base_ + 10] = 0.25 * df_dn_cf * m3_a;
    dC_dfon[si_base_ + 17] = 0.25 * df_dn_cf * m3_a;
    dC_dfon[si_base_ + 18] = -0.25 * df_dn_cf * m3_a;
    d2C_dfon2[si_base_ + 9] = -0.25 * d2f_dn2_cf * m3_a;
    d2C_dfon2[si_base_ + 10] = 0.25 * d2f_dn2_cf * m3_a;
    d2C_dfon2[si_base_ + 17] = 0.25 * d2f_dn2_cf * m3_a;
    d2C_dfon2[si_base_ + 18] = -0.25 * d2f_dn2_cf * m3_a;

    dC_dfon[si_base_ + 29] = 0.25 * m3_a;
    dC_dfon[si_base_ + 35] = -0.5 * m3_a;

    dC_dfon[si_base_ + 95] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 96] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 132] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 133] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 134] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 135] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 184] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 185] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 247] = -0.25 * m3_e;
    dC_dfon[si_base_ + 252] = 0.5 * m3_e;

    dC_dfon[si_base_ + 264] = -0.25 * df_dn_cf * m3_e;
    dC_dfon[si_base_ + 265] = 0.25 * df_dn_cf * m3_e;
    dC_dfon[si_base_ + 272] = 0.25 * df_dn_cf * m3_e;
    dC_dfon[si_base_ + 273] = -0.25 * df_dn_cf * m3_e;
    d2C_dfon2[si_base_ + 264] = -0.25 * d2f_dn2_cf * m3_e;
    d2C_dfon2[si_base_ + 265] = 0.25 * d2f_dn2_cf * m3_e;
    d2C_dfon2[si_base_ + 272] = 0.25 * d2f_dn2_cf * m3_e;
    d2C_dfon2[si_base_ + 273] = -0.25 * d2f_dn2_cf * m3_e;

    dC_dfon[si_base_ + 277] = 0.25 * m3_e;
    dC_dfon[si_base_ + 278] = -0.5 * m3_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS12_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;
    const double fon_prod_ae = m3_a * m3_e;
    const double fon_prod_bd = m3_b * m3_d;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    const double dx_dn_ae = m3_e - m3_a;
    const double d2x_dn2_ae = -2.0;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;
    const double d2f_dn2_ae = d2f_interp_ae * dx_dn_ae * dx_dn_ae + df_interp_ae * d2x_dn2_ae;

    dC_dfon[si_base_ + 2] = 0.5 * m3_b;
    dC_dfon[si_base_ + 3] = -0.25 * m3_b;

    dC_dfon[si_base_ + 8] = 0.25 * f_interp_bd;
    dC_dfon[si_base_ + 9] = -0.25 * f_interp_bd;
    dC_dfon[si_base_ + 15] = 0.25 * f_interp_bd;
    dC_dfon[si_base_ + 18] = -0.25 * f_interp_bd;

    dC_dfon[si_base_ + 42] = 0.5 * m3_d;
    dC_dfon[si_base_ + 43] = -0.25 * m3_d;

    dC_dfon[si_base_ + 64] = 0.25 * df_dn_ae * m3_b;
    dC_dfon[si_base_ + 65] = -0.25 * df_dn_ae * m3_b;
    dC_dfon[si_base_ + 73] = 0.25 * df_dn_ae * m3_b;
    dC_dfon[si_base_ + 75] = -0.25 * df_dn_ae * m3_b;
    d2C_dfon2[si_base_ + 64] = 0.25 * d2f_dn2_ae * m3_b;
    d2C_dfon2[si_base_ + 65] = -0.25 * d2f_dn2_ae * m3_b;
    d2C_dfon2[si_base_ + 73] = 0.25 * d2f_dn2_ae * m3_b;
    d2C_dfon2[si_base_ + 75] = -0.25 * d2f_dn2_ae * m3_b;

    dC_dfon[si_base_ + 207] = 0.25 * df_dn_ae * m3_d;
    dC_dfon[si_base_ + 208] = -0.25 * df_dn_ae * m3_d;
    dC_dfon[si_base_ + 214] = 0.25 * df_dn_ae * m3_d;
    dC_dfon[si_base_ + 216] = -0.25 * df_dn_ae * m3_d;
    d2C_dfon2[si_base_ + 207] = 0.25 * d2f_dn2_ae * m3_d;
    d2C_dfon2[si_base_ + 208] = -0.25 * d2f_dn2_ae * m3_d;
    d2C_dfon2[si_base_ + 214] = 0.25 * d2f_dn2_ae * m3_d;
    d2C_dfon2[si_base_ + 216] = -0.25 * d2f_dn2_ae * m3_d;

    dC_dfon[si_base_ + 239] = -0.5 * m3_b;
    dC_dfon[si_base_ + 240] = 0.25 * m3_b;

    dC_dfon[si_base_ + 263] = -0.25 * f_interp_bd;
    dC_dfon[si_base_ + 264] = 0.25 * f_interp_bd;
    dC_dfon[si_base_ + 271] = -0.25 * f_interp_bd;
    dC_dfon[si_base_ + 273] = 0.25 * f_interp_bd;

    dC_dfon[si_base_ + 279] = -0.5 * m3_d;
    dC_dfon[si_base_ + 280] = 0.25 * m3_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS12_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;
    const double fon_prod_ae = m3_a * m3_e;
    const double fon_prod_bd = m3_b * m3_d;

    const double f_interp_ae = f_interp(fon_prod_ae);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double d2f_interp_ae = d2f_interp(fon_prod_ae);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    const double dx_dn_bd = m3_d - m3_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd + df_interp_bd * d2x_dn2_bd;

    dC_dfon[si_base_ + 2] = 0.5 * m3_a;
    dC_dfon[si_base_ + 3] = -0.25 * m3_a;

    dC_dfon[si_base_ + 8] = 0.25 * df_dn_bd * m3_a;
    dC_dfon[si_base_ + 9] = -0.25 * df_dn_bd * m3_a;
    dC_dfon[si_base_ + 15] = 0.25 * df_dn_bd * m3_a;
    dC_dfon[si_base_ + 18] = -0.25 * df_dn_bd * m3_a;
    d2C_dfon2[si_base_ + 8] = 0.25 * d2f_dn2_bd * m3_a;
    d2C_dfon2[si_base_ + 9] = -0.25 * d2f_dn2_bd * m3_a;
    d2C_dfon2[si_base_ + 15] = 0.25 * d2f_dn2_bd * m3_a;
    d2C_dfon2[si_base_ + 18] = -0.25 * d2f_dn2_bd * m3_a;

    dC_dfon[si_base_ + 42] = -0.5 * m3_a;
    dC_dfon[si_base_ + 43] = 0.25 * m3_a;

    dC_dfon[si_base_ + 64] = 0.25 * f_interp_ae;
    dC_dfon[si_base_ + 65] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 73] = 0.25 * f_interp_ae;
    dC_dfon[si_base_ + 75] = -0.25 * f_interp_ae;

    dC_dfon[si_base_ + 207] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 208] = 0.25 * f_interp_ae;
    dC_dfon[si_base_ + 214] = -0.25 * f_interp_ae;
    dC_dfon[si_base_ + 216] = 0.25 * f_interp_ae;

    dC_dfon[si_base_ + 239] = 0.5 * m3_e;
    dC_dfon[si_base_ + 240] = -0.25 * m3_e;

    dC_dfon[si_base_ + 263] = 0.25 * df_dn_bd * m3_e;
    dC_dfon[si_base_ + 264] = -0.25 * df_dn_bd * m3_e;
    dC_dfon[si_base_ + 271] = 0.25 * df_dn_bd * m3_e;
    dC_dfon[si_base_ + 273] = -0.25 * df_dn_bd * m3_e;
    d2C_dfon2[si_base_ + 263] = 0.25 * d2f_dn2_bd * m3_e;
    d2C_dfon2[si_base_ + 264] = -0.25 * d2f_dn2_bd * m3_e;
    d2C_dfon2[si_base_ + 271] = 0.25 * d2f_dn2_bd * m3_e;
    d2C_dfon2[si_base_ + 273] = -0.25 * d2f_dn2_bd * m3_e;

    dC_dfon[si_base_ + 279] = -0.5 * m3_e;
    dC_dfon[si_base_ + 280] = 0.25 * m3_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS13_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;
    const double fon_prod_bf = m4_b * m4_f;
    const double fon_prod_ce = m4_c * m4_e;

    const double f_interp_bf = f_interp(fon_prod_bf);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_bf = m4_f - m4_b;
    const double d2x_dn2_bf = -2.0;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;
    const double d2f_dn2_bf = d2f_interp_bf * dx_dn_bf * dx_dn_bf + df_interp_bf * d2x_dn2_bf;

    dC_dfon[si_base_ + 57] = 0.5 * m4_c;
    dC_dfon[si_base_ + 58] = -0.25 * m4_c;

    dC_dfon[si_base_ + 62] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 63] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 69] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 70] = -0.25 * f_interp_ce;

    dC_dfon[si_base_ + 78] = -0.25 * m4_e;
    dC_dfon[si_base_ + 83] = 0.5 * m4_e;

    dC_dfon[si_base_ + 97] = -0.25 * df_dn_bf * m4_c;
    dC_dfon[si_base_ + 98] = 0.25 * df_dn_bf * m4_c;
    d2C_dfon2[si_base_ + 97] = -0.25 * d2f_dn2_bf * m4_c;
    d2C_dfon2[si_base_ + 98] = 0.25 * d2f_dn2_bf * m4_c;

    dC_dfon[si_base_ + 130] = -0.25 * df_dn_bf * m4_e;
    dC_dfon[si_base_ + 131] = 0.25 * df_dn_bf * m4_e;
    d2C_dfon2[si_base_ + 130] = -0.25 * d2f_dn2_bf * m4_e;
    d2C_dfon2[si_base_ + 131] = 0.25 * d2f_dn2_bf * m4_e;

    dC_dfon[si_base_ + 140] = 0.25 * df_dn_bf * m4_c;
    dC_dfon[si_base_ + 141] = -0.25 * df_dn_bf * m4_c;
    d2C_dfon2[si_base_ + 140] = 0.25 * d2f_dn2_bf * m4_c;
    d2C_dfon2[si_base_ + 141] = -0.25 * d2f_dn2_bf * m4_c;

    dC_dfon[si_base_ + 186] = 0.25 * df_dn_bf * m4_e;
    dC_dfon[si_base_ + 187] = -0.25 * df_dn_bf * m4_e;
    d2C_dfon2[si_base_ + 186] = 0.25 * d2f_dn2_bf * m4_e;
    d2C_dfon2[si_base_ + 187] = -0.25 * d2f_dn2_bf * m4_e;

    dC_dfon[si_base_ + 198] = 0.25 * m4_c;
    dC_dfon[si_base_ + 204] = -0.5 * m4_c;

    dC_dfon[si_base_ + 211] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 212] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 220] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 221] = -0.25 * f_interp_ce;

    dC_dfon[si_base_ + 224] = 0.25 * m4_e;
    dC_dfon[si_base_ + 225] = -0.5 * m4_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS13_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;
    const double fon_prod_bf = m4_b * m4_f;
    const double fon_prod_ce = m4_c * m4_e;

    const double f_interp_bf = f_interp(fon_prod_bf);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_ce = m4_e - m4_c;
    const double d2x_dn2_ce = -2.0;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;
    const double d2f_dn2_ce = d2f_interp_ce * dx_dn_ce * dx_dn_ce + df_interp_ce * d2x_dn2_ce;

    dC_dfon[si_base_ + 57] = 0.5 * m4_b;
    dC_dfon[si_base_ + 58] = -0.25 * m4_b;

    dC_dfon[si_base_ + 62] = -0.25 * df_dn_ce * m4_b;
    dC_dfon[si_base_ + 63] = 0.25 * df_dn_ce * m4_b;
    dC_dfon[si_base_ + 69] = 0.25 * df_dn_ce * m4_b;
    dC_dfon[si_base_ + 70] = -0.25 * df_dn_ce * m4_b;
    d2C_dfon2[si_base_ + 62] = -0.25 * d2f_dn2_ce * m4_b;
    d2C_dfon2[si_base_ + 63] = 0.25 * d2f_dn2_ce * m4_b;
    d2C_dfon2[si_base_ + 69] = 0.25 * d2f_dn2_ce * m4_b;
    d2C_dfon2[si_base_ + 70] = -0.25 * d2f_dn2_ce * m4_b;

    dC_dfon[si_base_ + 78] = 0.25 * m4_b;
    dC_dfon[si_base_ + 83] = -0.5 * m4_b;

    dC_dfon[si_base_ + 97] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 98] = 0.25 * f_interp_bf;

    dC_dfon[si_base_ + 130] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 131] = -0.25 * f_interp_bf;

    dC_dfon[si_base_ + 140] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 141] = -0.25 * f_interp_bf;

    dC_dfon[si_base_ + 186] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 187] = 0.25 * f_interp_bf;

    dC_dfon[si_base_ + 198] = -0.25 * m4_f;
    dC_dfon[si_base_ + 204] = 0.5 * m4_f;

    dC_dfon[si_base_ + 211] = 0.25 * df_dn_ce * m4_f;
    dC_dfon[si_base_ + 212] = -0.25 * df_dn_ce * m4_f;
    dC_dfon[si_base_ + 220] = -0.25 * df_dn_ce * m4_f;
    dC_dfon[si_base_ + 221] = 0.25 * df_dn_ce * m4_f;
    d2C_dfon2[si_base_ + 211] = 0.25 * d2f_dn2_ce * m4_f;
    d2C_dfon2[si_base_ + 212] = -0.25 * d2f_dn2_ce * m4_f;
    d2C_dfon2[si_base_ + 220] = -0.25 * d2f_dn2_ce * m4_f;
    d2C_dfon2[si_base_ + 221] = 0.25 * d2f_dn2_ce * m4_f;

    dC_dfon[si_base_ + 224] = 0.25 * m4_f;
    dC_dfon[si_base_ + 225] = -0.5 * m4_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS14_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;
    const double fon_prod_ad = m4_a * m4_d;
    const double fon_prod_ce = m4_c * m4_e;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_ad = m4_d - m4_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[si_base_ + 6] = 0.5 * m4_c;
    dC_dfon[si_base_ + 7] = -0.25 * m4_c;

    dC_dfon[si_base_ + 11] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 12] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 19] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 21] = 0.25 * f_interp_ce;

    dC_dfon[si_base_ + 36] = 0.5 * m4_e;
    dC_dfon[si_base_ + 37] = -0.25 * m4_e;

    dC_dfon[si_base_ + 94] = 0.25 * df_dn_ad * m4_c;
    dC_dfon[si_base_ + 97] = -0.25 * df_dn_ad * m4_c;
    d2C_dfon2[si_base_ + 94] = 0.25 * d2f_dn2_ad * m4_c;
    d2C_dfon2[si_base_ + 97] = -0.25 * d2f_dn2_ad * m4_c;

    dC_dfon[si_base_ + 128] = 0.25 * df_dn_ad * m4_e;
    dC_dfon[si_base_ + 130] = -0.25 * df_dn_ad * m4_e;
    d2C_dfon2[si_base_ + 128] = 0.25 * d2f_dn2_ad * m4_e;
    d2C_dfon2[si_base_ + 130] = -0.25 * d2f_dn2_ad * m4_e;

    dC_dfon[si_base_ + 137] = 0.25 * df_dn_ad * m4_c;
    dC_dfon[si_base_ + 141] = -0.25 * df_dn_ad * m4_c;
    d2C_dfon2[si_base_ + 137] = 0.25 * d2f_dn2_ad * m4_c;
    d2C_dfon2[si_base_ + 141] = -0.25 * d2f_dn2_ad * m4_c;

    dC_dfon[si_base_ + 183] = 0.25 * df_dn_ad * m4_e;
    dC_dfon[si_base_ + 187] = -0.25 * df_dn_ad * m4_e;
    d2C_dfon2[si_base_ + 183] = 0.25 * d2f_dn2_ad * m4_e;
    d2C_dfon2[si_base_ + 187] = -0.25 * d2f_dn2_ad * m4_e;

    dC_dfon[si_base_ + 245] = -0.5 * m4_c;
    dC_dfon[si_base_ + 246] = 0.25 * m4_c;

    dC_dfon[si_base_ + 260] = -0.25 * f_interp_ce;
    dC_dfon[si_base_ + 261] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 266] = 0.25 * f_interp_ce;
    dC_dfon[si_base_ + 268] = -0.25 * f_interp_ce;

    dC_dfon[si_base_ + 275] = -0.5 * m4_e;
    dC_dfon[si_base_ + 276] = 0.25 * m4_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS14_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;
    const double fon_prod_ad = m4_a * m4_d;
    const double fon_prod_ce = m4_c * m4_e;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_ce = f_interp(fon_prod_ce);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_ce = df_interp(fon_prod_ce);
    const double d2f_interp_ce = d2f_interp(fon_prod_ce);

    const double dx_dn_ce = m4_e - m4_c;
    const double d2x_dn2_ce = -2.0;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;
    const double d2f_dn2_ce = d2f_interp_ce * dx_dn_ce * dx_dn_ce + df_interp_ce * d2x_dn2_ce;

    dC_dfon[si_base_ + 6] = 0.5 * m4_a;
    dC_dfon[si_base_ + 7] = -0.25 * m4_a;

    dC_dfon[si_base_ + 11] = 0.25 * df_dn_ce * m4_a;
    dC_dfon[si_base_ + 12] = -0.25 * df_dn_ce * m4_a;
    dC_dfon[si_base_ + 19] = -0.25 * df_dn_ce * m4_a;
    dC_dfon[si_base_ + 21] = 0.25 * df_dn_ce * m4_a;
    d2C_dfon2[si_base_ + 11] = 0.25 * d2f_dn2_ce * m4_a;
    d2C_dfon2[si_base_ + 12] = -0.25 * d2f_dn2_ce * m4_a;
    d2C_dfon2[si_base_ + 19] = -0.25 * d2f_dn2_ce * m4_a;
    d2C_dfon2[si_base_ + 21] = 0.25 * d2f_dn2_ce * m4_a;

    dC_dfon[si_base_ + 36] = -0.5 * m4_a;
    dC_dfon[si_base_ + 37] = 0.25 * m4_a;

    dC_dfon[si_base_ + 94] = 0.25 * f_interp_ad;
    dC_dfon[si_base_ + 97] = -0.25 * f_interp_ad;

    dC_dfon[si_base_ + 128] = -0.25 * f_interp_ad;
    dC_dfon[si_base_ + 130] = 0.25 * f_interp_ad;

    dC_dfon[si_base_ + 137] = 0.25 * f_interp_ad;
    dC_dfon[si_base_ + 141] = -0.25 * f_interp_ad;

    dC_dfon[si_base_ + 183] = -0.25 * f_interp_ad;
    dC_dfon[si_base_ + 187] = 0.25 * f_interp_ad;

    dC_dfon[si_base_ + 245] = 0.5 * m4_d;
    dC_dfon[si_base_ + 246] = -0.25 * m4_d;

    dC_dfon[si_base_ + 260] = 0.25 * df_dn_ce * m4_d;
    dC_dfon[si_base_ + 261] = -0.25 * df_dn_ce * m4_d;
    dC_dfon[si_base_ + 266] = -0.25 * df_dn_ce * m4_d;
    dC_dfon[si_base_ + 268] = 0.25 * df_dn_ce * m4_d;
    d2C_dfon2[si_base_ + 260] = 0.25 * d2f_dn2_ce * m4_d;
    d2C_dfon2[si_base_ + 261] = -0.25 * d2f_dn2_ce * m4_d;
    d2C_dfon2[si_base_ + 266] = -0.25 * d2f_dn2_ce * m4_d;
    d2C_dfon2[si_base_ + 268] = 0.25 * d2f_dn2_ce * m4_d;

    dC_dfon[si_base_ + 275] = -0.5 * m4_d;
    dC_dfon[si_base_ + 276] = 0.25 * m4_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS15_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;
    const double fon_prod_ad = m4_a * m4_d;
    const double fon_prod_bf = m4_b * m4_f;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bf = f_interp(fon_prod_bf);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);

    const double dx_dn_ad = m4_d - m4_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[si_base_] = 0.5 * m4_b;
    dC_dfon[si_base_ + 1] = -0.25 * m4_b;

    dC_dfon[si_base_ + 12] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 13] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 19] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 20] = 0.25 * f_interp_bf;

    dC_dfon[si_base_ + 55] = -0.25 * m4_f;
    dC_dfon[si_base_ + 56] = 0.5 * m4_f;

    dC_dfon[si_base_ + 61] = 0.25 * df_dn_ad * m4_b;
    dC_dfon[si_base_ + 62] = -0.25 * df_dn_ad * m4_b;
    dC_dfon[si_base_ + 68] = 0.25 * df_dn_ad * m4_b;
    dC_dfon[si_base_ + 70] = -0.25 * df_dn_ad * m4_b;
    d2C_dfon2[si_base_ + 61] = 0.25 * d2f_dn2_ad * m4_b;
    d2C_dfon2[si_base_ + 62] = -0.25 * d2f_dn2_ad * m4_b;
    d2C_dfon2[si_base_ + 68] = 0.25 * d2f_dn2_ad * m4_b;
    d2C_dfon2[si_base_ + 70] = -0.25 * d2f_dn2_ad * m4_b;

    dC_dfon[si_base_ + 210] = 0.25 * df_dn_ad * m4_f;
    dC_dfon[si_base_ + 212] = -0.25 * df_dn_ad * m4_f;
    dC_dfon[si_base_ + 217] = 0.25 * df_dn_ad * m4_f;
    dC_dfon[si_base_ + 220] = -0.25 * df_dn_ad * m4_f;
    d2C_dfon2[si_base_ + 210] = 0.25 * d2f_dn2_ad * m4_f;
    d2C_dfon2[si_base_ + 212] = -0.25 * d2f_dn2_ad * m4_f;
    d2C_dfon2[si_base_ + 217] = 0.25 * d2f_dn2_ad * m4_f;
    d2C_dfon2[si_base_ + 220] = -0.25 * d2f_dn2_ad * m4_f;

    dC_dfon[si_base_ + 226] = -0.5 * m4_b;
    dC_dfon[si_base_ + 227] = 0.25 * m4_b;

    dC_dfon[si_base_ + 261] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 262] = -0.25 * f_interp_bf;
    dC_dfon[si_base_ + 266] = 0.25 * f_interp_bf;
    dC_dfon[si_base_ + 267] = -0.25 * f_interp_bf;

    dC_dfon[si_base_ + 281] = 0.25 * m4_f;
    dC_dfon[si_base_ + 282] = -0.5 * m4_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS15_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;
    const double fon_prod_ad = m4_a * m4_d;
    const double fon_prod_bf = m4_b * m4_f;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bf = f_interp(fon_prod_bf);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double d2f_interp_bf = d2f_interp(fon_prod_bf);

    const double dx_dn_bf = m4_f - m4_b;
    const double d2x_dn2_bf = -2.0;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;
    const double d2f_dn2_bf = d2f_interp_bf * dx_dn_bf * dx_dn_bf + df_interp_bf * d2x_dn2_bf;

    dC_dfon[si_base_] = 0.5 * m4_a;
    dC_dfon[si_base_ + 1] = -0.25 * m4_a;

    dC_dfon[si_base_ + 12] = -0.25 * df_dn_bf * m4_a;
    dC_dfon[si_base_ + 13] = 0.25 * df_dn_bf * m4_a;
    dC_dfon[si_base_ + 19] = -0.25 * df_dn_bf * m4_a;
    dC_dfon[si_base_ + 20] = 0.25 * df_dn_bf * m4_a;
    d2C_dfon2[si_base_ + 12] = -0.25 * d2f_dn2_bf * m4_a;
    d2C_dfon2[si_base_ + 13] = 0.25 * d2f_dn2_bf * m4_a;
    d2C_dfon2[si_base_ + 19] = -0.25 * d2f_dn2_bf * m4_a;
    d2C_dfon2[si_base_ + 20] = 0.25 * d2f_dn2_bf * m4_a;

    dC_dfon[si_base_ + 55] = 0.25 * m4_a;
    dC_dfon[si_base_ + 56] = -0.5 * m4_a;

    dC_dfon[si_base_ + 61] = 0.25 * f_interp_ad;
    dC_dfon[si_base_ + 62] = -0.25 * f_interp_ad;
    dC_dfon[si_base_ + 68] = 0.25 * f_interp_ad;
    dC_dfon[si_base_ + 70] = -0.25 * f_interp_ad;

    dC_dfon[si_base_ + 210] = -0.25 * f_interp_ad;
    dC_dfon[si_base_ + 212] = 0.25 * f_interp_ad;
    dC_dfon[si_base_ + 217] = -0.25 * f_interp_ad;
    dC_dfon[si_base_ + 220] = 0.25 * f_interp_ad;

    dC_dfon[si_base_ + 226] = 0.5 * m4_d;
    dC_dfon[si_base_ + 227] = -0.25 * m4_d;

    dC_dfon[si_base_ + 261] = -0.25 * df_dn_bf * m4_d;
    dC_dfon[si_base_ + 262] = 0.25 * df_dn_bf * m4_d;
    dC_dfon[si_base_ + 266] = -0.25 * df_dn_bf * m4_d;
    dC_dfon[si_base_ + 267] = 0.25 * df_dn_bf * m4_d;
    d2C_dfon2[si_base_ + 261] = -0.25 * d2f_dn2_bf * m4_d;
    d2C_dfon2[si_base_ + 262] = 0.25 * d2f_dn2_bf * m4_d;
    d2C_dfon2[si_base_ + 266] = -0.25 * d2f_dn2_bf * m4_d;
    d2C_dfon2[si_base_ + 267] = 0.25 * d2f_dn2_bf * m4_d;

    dC_dfon[si_base_ + 281] = 0.25 * m4_d;
    dC_dfon[si_base_ + 282] = -0.5 * m4_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS16_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;
    const double fon_prod_be = m5_b * m5_e;
    const double fon_prod_cf = m5_c * m5_f;

    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_be = m5_e - m5_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[25] = -0.25 * f_interp_cf;
    dC_dfon[26] = 0.25 * f_interp_cf;
    dC_dfon[29] = 0.25 * f_interp_cf;

    dC_dfon[47] = 0.25 * f_interp_cf;
    dC_dfon[48] = -0.25 * f_interp_cf;
    dC_dfon[51] = -0.25 * f_interp_cf;

    dC_dfon[si_base_ + 57] = 0.5 * m5_c;
    dC_dfon[si_base_ + 58] = -0.25 * m5_c;

    dC_dfon[si_base_ + 71] = -0.25 * f_interp_cf;

    dC_dfon[si_base_ + 82] = -0.25 * m5_f;
    dC_dfon[si_base_ + 88] = 0.5 * m5_f;

    dC_dfon[si_base_ + 95] = -0.25 * df_dn_be * m5_c;
    dC_dfon[si_base_ + 96] = 0.25 * df_dn_be * m5_c;
    d2C_dfon2[si_base_ + 95] = -0.25 * d2f_dn2_be * m5_c;
    d2C_dfon2[si_base_ + 96] = 0.25 * d2f_dn2_be * m5_c;

    dC_dfon[si_base_ + 132] = 0.25 * df_dn_be * m5_f;
    dC_dfon[si_base_ + 133] = -0.25 * df_dn_be * m5_f;
    d2C_dfon2[si_base_ + 132] = 0.25 * d2f_dn2_be * m5_f;
    d2C_dfon2[si_base_ + 133] = -0.25 * d2f_dn2_be * m5_f;

    dC_dfon[si_base_ + 138] = 0.25 * df_dn_be * m5_c;
    dC_dfon[si_base_ + 139] = -0.25 * df_dn_be * m5_c;
    d2C_dfon2[si_base_ + 138] = 0.25 * d2f_dn2_be * m5_c;
    d2C_dfon2[si_base_ + 139] = -0.25 * d2f_dn2_be * m5_c;

    dC_dfon[si_base_ + 188] = -0.25 * df_dn_be * m5_f;
    dC_dfon[si_base_ + 189] = 0.25 * df_dn_be * m5_f;
    d2C_dfon2[si_base_ + 188] = -0.25 * d2f_dn2_be * m5_f;
    d2C_dfon2[si_base_ + 189] = 0.25 * d2f_dn2_be * m5_f;

    dC_dfon[si_base_ + 194] = 0.25 * m5_c;
    dC_dfon[si_base_ + 199] = -0.5 * m5_c;

    dC_dfon[si_base_ + 219] = 0.25 * f_interp_cf;

    dC_dfon[si_base_ + 224] = 0.25 * m5_f;
    dC_dfon[si_base_ + 225] = -0.5 * m5_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS16_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;
    const double fon_prod_be = m5_b * m5_e;
    const double fon_prod_cf = m5_c * m5_f;

    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_cf = m5_f - m5_c;
    const double d2x_dn2_cf = -2.0;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;
    const double d2f_dn2_cf = d2f_interp_cf * dx_dn_cf * dx_dn_cf + df_interp_cf * d2x_dn2_cf;

    dC_dfon[25] = -0.25 * df_dn_cf * m5_b;
    dC_dfon[26] = 0.25 * df_dn_cf * m5_b;
    dC_dfon[29] = 0.25 * df_dn_cf * m5_b;
    d2C_dfon2[25] = -0.25 * d2f_dn2_cf * m5_b;
    d2C_dfon2[26] = 0.25 * d2f_dn2_cf * m5_b;
    d2C_dfon2[29] = 0.25 * d2f_dn2_cf * m5_b;

    dC_dfon[47] = -0.25 * df_dn_cf * m5_e;
    dC_dfon[48] = 0.25 * df_dn_cf * m5_e;
    dC_dfon[51] = 0.25 * df_dn_cf * m5_e;
    d2C_dfon2[47] = -0.25 * d2f_dn2_cf * m5_e;
    d2C_dfon2[48] = 0.25 * d2f_dn2_cf * m5_e;
    d2C_dfon2[51] = 0.25 * d2f_dn2_cf * m5_e;

    dC_dfon[si_base_ + 57] = 0.5 * m5_b;
    dC_dfon[si_base_ + 58] = -0.25 * m5_b;

    dC_dfon[si_base_ + 71] = -0.25 * df_dn_cf * m5_b;
    d2C_dfon2[si_base_ + 71] = -0.25 * d2f_dn2_cf * m5_b;

    dC_dfon[si_base_ + 82] = 0.25 * m5_b;
    dC_dfon[si_base_ + 88] = -0.5 * m5_b;

    dC_dfon[si_base_ + 95] = -0.25 * f_interp_be;
    dC_dfon[si_base_ + 96] = 0.25 * f_interp_be;

    dC_dfon[si_base_ + 132] = -0.25 * f_interp_be;
    dC_dfon[si_base_ + 133] = 0.25 * f_interp_be;

    dC_dfon[si_base_ + 138] = 0.25 * f_interp_be;
    dC_dfon[si_base_ + 139] = -0.25 * f_interp_be;

    dC_dfon[si_base_ + 188] = 0.25 * f_interp_be;
    dC_dfon[si_base_ + 189] = -0.25 * f_interp_be;

    dC_dfon[si_base_ + 194] = -0.25 * m5_e;
    dC_dfon[si_base_ + 199] = 0.5 * m5_e;

    dC_dfon[si_base_ + 219] = -0.25 * df_dn_cf * m5_e;
    d2C_dfon2[si_base_ + 219] = -0.25 * d2f_dn2_cf * m5_e;

    dC_dfon[si_base_ + 224] = 0.25 * m5_e;
    dC_dfon[si_base_ + 225] = -0.5 * m5_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS17_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;
    const double fon_prod_ad = m5_a * m5_d;
    const double fon_prod_cf = m5_c * m5_f;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_ad = m5_d - m5_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[10] = 0.5 * m5_c;
    dC_dfon[11] = -0.25 * m5_c;
    dC_dfon[64] = 0.25 * m5_f;
    dC_dfon[65] = -0.5 * m5_f;

    dC_dfon[si_base_ + 12] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 13] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 21] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 22] = -0.25 * f_interp_cf;

    dC_dfon[si_base_ + 38] = -0.25 * m5_f;
    dC_dfon[si_base_ + 39] = 0.5 * m5_f;

    dC_dfon[si_base_ + 93] = 0.25 * df_dn_ad * m5_c;
    dC_dfon[si_base_ + 95] = -0.25 * df_dn_ad * m5_c;
    d2C_dfon2[si_base_ + 93] = 0.25 * d2f_dn2_ad * m5_c;
    d2C_dfon2[si_base_ + 95] = -0.25 * d2f_dn2_ad * m5_c;

    dC_dfon[si_base_ + 129] = 0.25 * df_dn_ad * m5_f;
    dC_dfon[si_base_ + 133] = -0.25 * df_dn_ad * m5_f;
    d2C_dfon2[si_base_ + 129] = 0.25 * d2f_dn2_ad * m5_f;
    d2C_dfon2[si_base_ + 133] = -0.25 * d2f_dn2_ad * m5_f;

    dC_dfon[si_base_ + 135] = 0.25 * df_dn_ad * m5_c;
    dC_dfon[si_base_ + 139] = -0.25 * df_dn_ad * m5_c;
    d2C_dfon2[si_base_ + 135] = 0.25 * d2f_dn2_ad * m5_c;
    d2C_dfon2[si_base_ + 139] = -0.25 * d2f_dn2_ad * m5_c;

    dC_dfon[si_base_ + 184] = 0.25 * df_dn_ad * m5_f;
    dC_dfon[si_base_ + 188] = -0.25 * df_dn_ad * m5_f;
    d2C_dfon2[si_base_ + 184] = 0.25 * d2f_dn2_ad * m5_f;
    d2C_dfon2[si_base_ + 188] = -0.25 * d2f_dn2_ad * m5_f;

    dC_dfon[si_base_ + 243] = -0.5 * m5_c;
    dC_dfon[si_base_ + 244] = 0.25 * m5_c;

    dC_dfon[si_base_ + 261] = 0.25 * f_interp_cf;
    dC_dfon[si_base_ + 262] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 268] = -0.25 * f_interp_cf;
    dC_dfon[si_base_ + 269] = 0.25 * f_interp_cf;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS17_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;
    const double fon_prod_ad = m5_a * m5_d;
    const double fon_prod_cf = m5_c * m5_f;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_cf = f_interp(fon_prod_cf);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_cf = df_interp(fon_prod_cf);
    const double d2f_interp_cf = d2f_interp(fon_prod_cf);

    const double dx_dn_cf = m5_f - m5_c;
    const double d2x_dn2_cf = -2.0;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;
    const double d2f_dn2_cf = d2f_interp_cf * dx_dn_cf * dx_dn_cf + df_interp_cf * d2x_dn2_cf;

    dC_dfon[10] = 0.5 * m5_a;
    dC_dfon[11] = -0.25 * m5_a;
    dC_dfon[64] = 0.25 * m5_d;
    dC_dfon[65] = -0.5 * m5_d;

    dC_dfon[si_base_ + 12] = -0.25 * df_dn_cf * m5_a;
    dC_dfon[si_base_ + 13] = 0.25 * df_dn_cf * m5_a;
    dC_dfon[si_base_ + 21] = 0.25 * df_dn_cf * m5_a;
    dC_dfon[si_base_ + 22] = -0.25 * df_dn_cf * m5_a;
    d2C_dfon2[si_base_ + 12] = -0.25 * d2f_dn2_cf * m5_a;
    d2C_dfon2[si_base_ + 13] = 0.25 * d2f_dn2_cf * m5_a;
    d2C_dfon2[si_base_ + 21] = 0.25 * d2f_dn2_cf * m5_a;
    d2C_dfon2[si_base_ + 22] = -0.25 * d2f_dn2_cf * m5_a;

    dC_dfon[si_base_ + 38] = 0.25 * m5_a;
    dC_dfon[si_base_ + 39] = -0.5 * m5_a;

    dC_dfon[si_base_ + 93] = 0.25 * f_interp_ad;
    dC_dfon[si_base_ + 95] = -0.25 * f_interp_ad;

    dC_dfon[si_base_ + 129] = -0.25 * f_interp_ad;
    dC_dfon[si_base_ + 133] = 0.25 * f_interp_ad;

    dC_dfon[si_base_ + 135] = 0.25 * f_interp_ad;
    dC_dfon[si_base_ + 139] = -0.25 * f_interp_ad;

    dC_dfon[si_base_ + 184] = -0.25 * f_interp_ad;
    dC_dfon[si_base_ + 188] = 0.25 * f_interp_ad;

    dC_dfon[si_base_ + 243] = 0.5 * m5_d;
    dC_dfon[si_base_ + 244] = -0.25 * m5_d;

    dC_dfon[si_base_ + 261] = -0.25 * df_dn_cf * m5_d;
    dC_dfon[si_base_ + 262] = 0.25 * df_dn_cf * m5_d;
    dC_dfon[si_base_ + 268] = 0.25 * df_dn_cf * m5_d;
    dC_dfon[si_base_ + 269] = -0.25 * df_dn_cf * m5_d;
    d2C_dfon2[si_base_ + 261] = -0.25 * d2f_dn2_cf * m5_d;
    d2C_dfon2[si_base_ + 262] = 0.25 * d2f_dn2_cf * m5_d;
    d2C_dfon2[si_base_ + 268] = 0.25 * d2f_dn2_cf * m5_d;
    d2C_dfon2[si_base_ + 269] = -0.25 * d2f_dn2_cf * m5_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS18_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;
    const double fon_prod_ad = m5_a * m5_d;
    const double fon_prod_be = m5_b * m5_e;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_be = f_interp(fon_prod_be);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);

    const double dx_dn_ad = m5_d - m5_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[24] = 0.25 * df_dn_ad * m5_b;
    dC_dfon[25] = -0.25 * df_dn_ad * m5_b;
    dC_dfon[28] = 0.25 * df_dn_ad * m5_b;
    d2C_dfon2[24] = 0.25 * d2f_dn2_ad * m5_b;
    d2C_dfon2[25] = -0.25 * d2f_dn2_ad * m5_b;
    d2C_dfon2[28] = 0.25 * d2f_dn2_ad * m5_b;

    dC_dfon[46] = 0.25 * df_dn_ad * m5_e;
    dC_dfon[47] = -0.25 * df_dn_ad * m5_e;
    dC_dfon[50] = 0.25 * df_dn_ad * m5_e;
    d2C_dfon2[46] = 0.25 * d2f_dn2_ad * m5_e;
    d2C_dfon2[47] = -0.25 * d2f_dn2_ad * m5_e;
    d2C_dfon2[50] = 0.25 * d2f_dn2_ad * m5_e;

    dC_dfon[si_base_ + 2] = 0.5 * m5_b;
    dC_dfon[si_base_ + 3] = -0.25 * m5_b;

    dC_dfon[si_base_ + 11] = 0.25 * f_interp_be;
    dC_dfon[si_base_ + 12] = -0.25 * f_interp_be;
    dC_dfon[si_base_ + 20] = 0.25 * f_interp_be;
    dC_dfon[si_base_ + 22] = -0.25 * f_interp_be;

    dC_dfon[si_base_ + 53] = 0.5 * m5_e;
    dC_dfon[si_base_ + 54] = -0.25 * m5_e;

    dC_dfon[si_base_ + 71] = -0.25 * df_dn_ad * m5_b;
    d2C_dfon2[si_base_ + 71] = -0.25 * d2f_dn2_ad * m5_b;

    dC_dfon[si_base_ + 219] = -0.25 * df_dn_ad * m5_e;
    d2C_dfon2[si_base_ + 219] = -0.25 * d2f_dn2_ad * m5_e;

    dC_dfon[si_base_ + 228] = -0.5 * m5_b;
    dC_dfon[si_base_ + 229] = 0.25 * m5_b;

    dC_dfon[si_base_ + 260] = -0.25 * f_interp_be;
    dC_dfon[si_base_ + 261] = 0.25 * f_interp_be;
    dC_dfon[si_base_ + 267] = -0.25 * f_interp_be;
    dC_dfon[si_base_ + 269] = 0.25 * f_interp_be;

    dC_dfon[si_base_ + 279] = -0.5 * m5_e;
    dC_dfon[si_base_ + 280] = 0.25 * m5_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS18_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;
    const double fon_prod_ad = m5_a * m5_d;
    const double fon_prod_be = m5_b * m5_e;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_be = f_interp(fon_prod_be);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);

    const double dx_dn_be = m5_e - m5_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[24] = 0.25 * f_interp_ad;
    dC_dfon[25] = -0.25 * f_interp_ad;
    dC_dfon[28] = 0.25 * f_interp_ad;

    dC_dfon[46] = -0.25 * f_interp_ad;
    dC_dfon[47] = 0.25 * f_interp_ad;
    dC_dfon[50] = -0.25 * f_interp_ad;

    dC_dfon[si_base_ + 2] = 0.5 * m5_a;
    dC_dfon[si_base_ + 3] = -0.25 * m5_a;

    dC_dfon[si_base_ + 11] = 0.25 * df_dn_be * m5_a;
    dC_dfon[si_base_ + 12] = -0.25 * df_dn_be * m5_a;
    dC_dfon[si_base_ + 20] = 0.25 * df_dn_be * m5_a;
    dC_dfon[si_base_ + 22] = -0.25 * df_dn_be * m5_a;
    d2C_dfon2[si_base_ + 11] = 0.25 * d2f_dn2_be * m5_a;
    d2C_dfon2[si_base_ + 12] = -0.25 * d2f_dn2_be * m5_a;
    d2C_dfon2[si_base_ + 20] = 0.25 * d2f_dn2_be * m5_a;
    d2C_dfon2[si_base_ + 22] = -0.25 * d2f_dn2_be * m5_a;

    dC_dfon[si_base_ + 53] = -0.5 * m5_a;
    dC_dfon[si_base_ + 54] = 0.25 * m5_a;

    dC_dfon[si_base_ + 71] = -0.25 * f_interp_ad;

    dC_dfon[si_base_ + 219] = 0.25 * f_interp_ad;

    dC_dfon[si_base_ + 228] = 0.5 * m5_d;
    dC_dfon[si_base_ + 229] = -0.25 * m5_d;

    dC_dfon[si_base_ + 260] = 0.25 * df_dn_be * m5_d;
    dC_dfon[si_base_ + 261] = -0.25 * df_dn_be * m5_d;
    dC_dfon[si_base_ + 267] = 0.25 * df_dn_be * m5_d;
    dC_dfon[si_base_ + 269] = -0.25 * df_dn_be * m5_d;
    d2C_dfon2[si_base_ + 260] = 0.25 * d2f_dn2_be * m5_d;
    d2C_dfon2[si_base_ + 261] = -0.25 * d2f_dn2_be * m5_d;
    d2C_dfon2[si_base_ + 267] = 0.25 * d2f_dn2_be * m5_d;
    d2C_dfon2[si_base_ + 269] = -0.25 * d2f_dn2_be * m5_d;

    dC_dfon[si_base_ + 279] = -0.5 * m5_d;
    dC_dfon[si_base_ + 280] = 0.25 * m5_d;
}

// --- Section 5: Per-config FON derivatives (n-FON) ---

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_PPS1_pps_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[0] = 0.125 * n0_b * n0_c;
    dC_dfon[1] = 0.125 * n0_b * n0_d;
    dC_dfon[2] = 0.125 * n0_c * n0_e;
    dC_dfon[3] = 0.125 * n0_d * n0_e;
    dC_dfon[4] = -0.125 * n0_b * n0_c;
    dC_dfon[5] = -0.125 * n0_b * n0_d;
    dC_dfon[6] = -0.125 * n0_c * n0_e;
    dC_dfon[7] = -0.125 * n0_d * n0_e;

    dC_dfon[8] = -0.25 * f_interp_cd * n0_b;
    dC_dfon[9] = 0.25 * f_interp_cd * n0_b;

    dC_dfon[10] = -0.25 * f_interp_be * n0_c;
    dC_dfon[11] = 0.25 * f_interp_be * n0_c;

    dC_dfon[18] = -0.25 * f_interp_be * n0_d;
    dC_dfon[19] = 0.25 * f_interp_be * n0_d;

    dC_dfon[20] = 0.25 * f_interp_cd * n0_e;
    dC_dfon[21] = -0.25 * f_interp_cd * n0_e;

    dC_dfon[22] = -0.25 * df_dn_af * n0_b * n0_c;
    dC_dfon[23] = 0.25 * df_dn_af * n0_b * n0_c;
    d2C_dfon2[22] = -0.25 * d2f_dn2_af * n0_b * n0_c;
    d2C_dfon2[23] = 0.25 * d2f_dn2_af * n0_b * n0_c;

    dC_dfon[30] = -0.25 * df_dn_af * n0_b * n0_d;
    dC_dfon[31] = 0.25 * df_dn_af * n0_b * n0_d;
    d2C_dfon2[30] = -0.25 * d2f_dn2_af * n0_b * n0_d;
    d2C_dfon2[31] = 0.25 * d2f_dn2_af * n0_b * n0_d;

    dC_dfon[44] = -0.25 * df_dn_af * n0_c * n0_e;
    dC_dfon[45] = 0.25 * df_dn_af * n0_c * n0_e;
    d2C_dfon2[44] = -0.25 * d2f_dn2_af * n0_c * n0_e;
    d2C_dfon2[45] = 0.25 * d2f_dn2_af * n0_c * n0_e;

    dC_dfon[52] = -0.25 * df_dn_af * n0_d * n0_e;
    dC_dfon[53] = 0.25 * df_dn_af * n0_d * n0_e;
    d2C_dfon2[52] = -0.25 * d2f_dn2_af * n0_d * n0_e;
    d2C_dfon2[53] = 0.25 * d2f_dn2_af * n0_d * n0_e;

    dC_dfon[54] = -0.25 * f_interp_cd * n0_b;
    dC_dfon[55] = 0.25 * f_interp_cd * n0_b;

    dC_dfon[56] = -0.25 * f_interp_be * n0_c;
    dC_dfon[57] = 0.25 * f_interp_be * n0_c;

    dC_dfon[64] = -0.25 * f_interp_be * n0_d;
    dC_dfon[65] = 0.25 * f_interp_be * n0_d;

    dC_dfon[66] = -0.25 * f_interp_cd * n0_e;
    dC_dfon[67] = 0.25 * f_interp_cd * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_PPS1_pps_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_be = n0_e - n0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[0] = 0.125 * n0_a * n0_c;
    dC_dfon[1] = 0.125 * n0_a * n0_d;
    dC_dfon[2] = -0.125 * n0_a * n0_c;
    dC_dfon[3] = -0.125 * n0_a * n0_d;
    dC_dfon[4] = 0.125 * n0_c * n0_f;
    dC_dfon[5] = 0.125 * n0_d * n0_f;
    dC_dfon[6] = -0.125 * n0_c * n0_f;
    dC_dfon[7] = -0.125 * n0_d * n0_f;

    dC_dfon[8] = -0.25 * f_interp_cd * n0_a;
    dC_dfon[9] = 0.25 * f_interp_cd * n0_a;

    dC_dfon[10] = -0.25 * df_dn_be * n0_a * n0_c;
    dC_dfon[11] = 0.25 * df_dn_be * n0_a * n0_c;
    d2C_dfon2[10] = -0.25 * d2f_dn2_be * n0_a * n0_c;
    d2C_dfon2[11] = 0.25 * d2f_dn2_be * n0_a * n0_c;

    dC_dfon[18] = -0.25 * df_dn_be * n0_a * n0_d;
    dC_dfon[19] = 0.25 * df_dn_be * n0_a * n0_d;
    d2C_dfon2[18] = -0.25 * d2f_dn2_be * n0_a * n0_d;
    d2C_dfon2[19] = 0.25 * d2f_dn2_be * n0_a * n0_d;

    dC_dfon[20] = -0.25 * f_interp_cd * n0_a;
    dC_dfon[21] = 0.25 * f_interp_cd * n0_a;

    dC_dfon[22] = -0.25 * f_interp_af * n0_c;
    dC_dfon[23] = 0.25 * f_interp_af * n0_c;

    dC_dfon[30] = -0.25 * f_interp_af * n0_d;
    dC_dfon[31] = 0.25 * f_interp_af * n0_d;

    dC_dfon[44] = 0.25 * f_interp_af * n0_c;
    dC_dfon[45] = -0.25 * f_interp_af * n0_c;

    dC_dfon[52] = 0.25 * f_interp_af * n0_d;
    dC_dfon[53] = -0.25 * f_interp_af * n0_d;

    dC_dfon[54] = 0.25 * f_interp_cd * n0_f;
    dC_dfon[55] = -0.25 * f_interp_cd * n0_f;

    dC_dfon[56] = 0.25 * df_dn_be * n0_c * n0_f;
    dC_dfon[57] = -0.25 * df_dn_be * n0_c * n0_f;
    d2C_dfon2[56] = 0.25 * d2f_dn2_be * n0_c * n0_f;
    d2C_dfon2[57] = -0.25 * d2f_dn2_be * n0_c * n0_f;

    dC_dfon[64] = 0.25 * df_dn_be * n0_d * n0_f;
    dC_dfon[65] = -0.25 * df_dn_be * n0_d * n0_f;
    d2C_dfon2[64] = 0.25 * d2f_dn2_be * n0_d * n0_f;
    d2C_dfon2[65] = -0.25 * d2f_dn2_be * n0_d * n0_f;

    dC_dfon[66] = -0.25 * f_interp_cd * n0_f;
    dC_dfon[67] = 0.25 * f_interp_cd * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_PPS1_pps_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = n0_d - n0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[0] = 0.125 * n0_a * n0_b;
    dC_dfon[1] = -0.125 * n0_a * n0_b;
    dC_dfon[2] = 0.125 * n0_a * n0_e;
    dC_dfon[3] = -0.125 * n0_a * n0_e;
    dC_dfon[4] = 0.125 * n0_b * n0_f;
    dC_dfon[5] = -0.125 * n0_b * n0_f;
    dC_dfon[6] = 0.125 * n0_e * n0_f;
    dC_dfon[7] = -0.125 * n0_e * n0_f;

    dC_dfon[8] = -0.25 * df_dn_cd * n0_a * n0_b;
    dC_dfon[9] = 0.25 * df_dn_cd * n0_a * n0_b;
    d2C_dfon2[8] = -0.25 * d2f_dn2_cd * n0_a * n0_b;
    d2C_dfon2[9] = 0.25 * d2f_dn2_cd * n0_a * n0_b;

    dC_dfon[10] = -0.25 * f_interp_be * n0_a;
    dC_dfon[11] = 0.25 * f_interp_be * n0_a;

    dC_dfon[18] = 0.25 * f_interp_be * n0_a;
    dC_dfon[19] = -0.25 * f_interp_be * n0_a;

    dC_dfon[20] = 0.25 * df_dn_cd * n0_a * n0_e;
    dC_dfon[21] = -0.25 * df_dn_cd * n0_a * n0_e;
    d2C_dfon2[20] = 0.25 * d2f_dn2_cd * n0_a * n0_e;
    d2C_dfon2[21] = -0.25 * d2f_dn2_cd * n0_a * n0_e;

    dC_dfon[22] = -0.25 * f_interp_af * n0_b;
    dC_dfon[23] = 0.25 * f_interp_af * n0_b;

    dC_dfon[30] = 0.25 * f_interp_af * n0_b;
    dC_dfon[31] = -0.25 * f_interp_af * n0_b;

    dC_dfon[44] = -0.25 * f_interp_af * n0_e;
    dC_dfon[45] = 0.25 * f_interp_af * n0_e;

    dC_dfon[52] = 0.25 * f_interp_af * n0_e;
    dC_dfon[53] = -0.25 * f_interp_af * n0_e;

    dC_dfon[54] = 0.25 * df_dn_cd * n0_b * n0_f;
    dC_dfon[55] = -0.25 * df_dn_cd * n0_b * n0_f;
    d2C_dfon2[54] = 0.25 * d2f_dn2_cd * n0_b * n0_f;
    d2C_dfon2[55] = -0.25 * d2f_dn2_cd * n0_b * n0_f;

    dC_dfon[56] = 0.25 * f_interp_be * n0_f;
    dC_dfon[57] = -0.25 * f_interp_be * n0_f;

    dC_dfon[64] = -0.25 * f_interp_be * n0_f;
    dC_dfon[65] = 0.25 * f_interp_be * n0_f;

    dC_dfon[66] = 0.25 * df_dn_cd * n0_e * n0_f;
    dC_dfon[67] = -0.25 * df_dn_cd * n0_e * n0_f;
    d2C_dfon2[66] = 0.25 * d2f_dn2_cd * n0_e * n0_f;
    d2C_dfon2[67] = -0.25 * d2f_dn2_cd * n0_e * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES1_pps_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[0] = -0.125 * n0_b * n0_c;
    dC_dfon[1] = -0.125 * n0_b * n0_d;
    dC_dfon[2] = -0.125 * n0_c * n0_e;
    dC_dfon[3] = -0.125 * n0_d * n0_e;
    dC_dfon[4] = 0.125 * n0_b * n0_c;
    dC_dfon[5] = 0.125 * n0_b * n0_d;
    dC_dfon[6] = 0.125 * n0_c * n0_e;
    dC_dfon[7] = 0.125 * n0_d * n0_e;

    dC_dfon[8] = 0.25 * f_interp_cd * n0_b;
    dC_dfon[9] = -0.25 * f_interp_cd * n0_b;

    dC_dfon[10] = 0.25 * f_interp_be * n0_c;
    dC_dfon[11] = -0.25 * f_interp_be * n0_c;

    dC_dfon[18] = 0.25 * f_interp_be * n0_d;
    dC_dfon[19] = -0.25 * f_interp_be * n0_d;

    dC_dfon[20] = -0.25 * f_interp_cd * n0_e;
    dC_dfon[21] = 0.25 * f_interp_cd * n0_e;

    dC_dfon[22] = 0.25 * df_dn_af * n0_b * n0_c;
    dC_dfon[23] = -0.25 * df_dn_af * n0_b * n0_c;
    d2C_dfon2[22] = 0.25 * d2f_dn2_af * n0_b * n0_c;
    d2C_dfon2[23] = -0.25 * d2f_dn2_af * n0_b * n0_c;

    dC_dfon[30] = 0.25 * df_dn_af * n0_b * n0_d;
    dC_dfon[31] = -0.25 * df_dn_af * n0_b * n0_d;
    d2C_dfon2[30] = 0.25 * d2f_dn2_af * n0_b * n0_d;
    d2C_dfon2[31] = -0.25 * d2f_dn2_af * n0_b * n0_d;

    dC_dfon[44] = 0.25 * df_dn_af * n0_c * n0_e;
    dC_dfon[45] = -0.25 * df_dn_af * n0_c * n0_e;
    d2C_dfon2[44] = 0.25 * d2f_dn2_af * n0_c * n0_e;
    d2C_dfon2[45] = -0.25 * d2f_dn2_af * n0_c * n0_e;

    dC_dfon[52] = 0.25 * df_dn_af * n0_d * n0_e;
    dC_dfon[53] = -0.25 * df_dn_af * n0_d * n0_e;
    d2C_dfon2[52] = 0.25 * d2f_dn2_af * n0_d * n0_e;
    d2C_dfon2[53] = -0.25 * d2f_dn2_af * n0_d * n0_e;

    dC_dfon[54] = 0.25 * f_interp_cd * n0_b;
    dC_dfon[55] = -0.25 * f_interp_cd * n0_b;

    dC_dfon[56] = 0.25 * f_interp_be * n0_c;
    dC_dfon[57] = -0.25 * f_interp_be * n0_c;

    dC_dfon[64] = 0.25 * f_interp_be * n0_d;
    dC_dfon[65] = -0.25 * f_interp_be * n0_d;

    dC_dfon[66] = 0.25 * f_interp_cd * n0_e;
    dC_dfon[67] = -0.25 * f_interp_cd * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES1_pps_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_be = n0_e - n0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[0] = 0.125 * n0_c * n0_f;
    dC_dfon[1] = 0.125 * n0_d * n0_f;
    dC_dfon[2] = -0.125 * n0_c * n0_f;
    dC_dfon[3] = -0.125 * n0_d * n0_f;
    dC_dfon[4] = 0.125 * n0_a * n0_c;
    dC_dfon[5] = 0.125 * n0_a * n0_d;
    dC_dfon[6] = -0.125 * n0_a * n0_c;
    dC_dfon[7] = -0.125 * n0_a * n0_d;

    dC_dfon[8] = -0.25 * f_interp_cd * n0_f;
    dC_dfon[9] = 0.25 * f_interp_cd * n0_f;

    dC_dfon[10] = -0.25 * df_dn_be * n0_c * n0_f;
    dC_dfon[11] = 0.25 * df_dn_be * n0_c * n0_f;
    d2C_dfon2[10] = -0.25 * d2f_dn2_be * n0_c * n0_f;
    d2C_dfon2[11] = 0.25 * d2f_dn2_be * n0_c * n0_f;

    dC_dfon[18] = -0.25 * df_dn_be * n0_d * n0_f;
    dC_dfon[19] = 0.25 * df_dn_be * n0_d * n0_f;
    d2C_dfon2[18] = -0.25 * d2f_dn2_be * n0_d * n0_f;
    d2C_dfon2[19] = 0.25 * d2f_dn2_be * n0_d * n0_f;

    dC_dfon[20] = -0.25 * f_interp_cd * n0_f;
    dC_dfon[21] = 0.25 * f_interp_cd * n0_f;

    dC_dfon[22] = 0.25 * f_interp_af * n0_c;
    dC_dfon[23] = -0.25 * f_interp_af * n0_c;

    dC_dfon[30] = 0.25 * f_interp_af * n0_d;
    dC_dfon[31] = -0.25 * f_interp_af * n0_d;

    dC_dfon[44] = -0.25 * f_interp_af * n0_c;
    dC_dfon[45] = 0.25 * f_interp_af * n0_c;

    dC_dfon[52] = -0.25 * f_interp_af * n0_d;
    dC_dfon[53] = 0.25 * f_interp_af * n0_d;

    dC_dfon[54] = 0.25 * f_interp_cd * n0_a;
    dC_dfon[55] = -0.25 * f_interp_cd * n0_a;

    dC_dfon[56] = 0.25 * df_dn_be * n0_a * n0_c;
    dC_dfon[57] = -0.25 * df_dn_be * n0_a * n0_c;
    d2C_dfon2[56] = 0.25 * d2f_dn2_be * n0_a * n0_c;
    d2C_dfon2[57] = -0.25 * d2f_dn2_be * n0_a * n0_c;

    dC_dfon[64] = 0.25 * df_dn_be * n0_a * n0_d;
    dC_dfon[65] = -0.25 * df_dn_be * n0_a * n0_d;
    d2C_dfon2[64] = 0.25 * d2f_dn2_be * n0_a * n0_d;
    d2C_dfon2[65] = -0.25 * d2f_dn2_be * n0_a * n0_d;

    dC_dfon[66] = -0.25 * f_interp_cd * n0_a;
    dC_dfon[67] = 0.25 * f_interp_cd * n0_a;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES1_pps_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = n0_d - n0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[0] = 0.125 * n0_b * n0_f;
    dC_dfon[1] = -0.125 * n0_b * n0_f;
    dC_dfon[2] = 0.125 * n0_e * n0_f;
    dC_dfon[3] = -0.125 * n0_e * n0_f;
    dC_dfon[4] = 0.125 * n0_a * n0_b;
    dC_dfon[5] = -0.125 * n0_a * n0_b;
    dC_dfon[6] = 0.125 * n0_a * n0_e;
    dC_dfon[7] = -0.125 * n0_a * n0_e;

    dC_dfon[8] = -0.25 * df_dn_cd * n0_b * n0_f;
    dC_dfon[9] = 0.25 * df_dn_cd * n0_b * n0_f;
    d2C_dfon2[8] = -0.25 * d2f_dn2_cd * n0_b * n0_f;
    d2C_dfon2[9] = 0.25 * d2f_dn2_cd * n0_b * n0_f;

    dC_dfon[10] = -0.25 * f_interp_be * n0_f;
    dC_dfon[11] = 0.25 * f_interp_be * n0_f;

    dC_dfon[18] = 0.25 * f_interp_be * n0_f;
    dC_dfon[19] = -0.25 * f_interp_be * n0_f;

    dC_dfon[20] = 0.25 * df_dn_cd * n0_e * n0_f;
    dC_dfon[21] = -0.25 * df_dn_cd * n0_e * n0_f;
    d2C_dfon2[20] = 0.25 * d2f_dn2_cd * n0_e * n0_f;
    d2C_dfon2[21] = -0.25 * d2f_dn2_cd * n0_e * n0_f;

    dC_dfon[22] = 0.25 * f_interp_af * n0_b;
    dC_dfon[23] = -0.25 * f_interp_af * n0_b;

    dC_dfon[30] = -0.25 * f_interp_af * n0_b;
    dC_dfon[31] = 0.25 * f_interp_af * n0_b;

    dC_dfon[44] = 0.25 * f_interp_af * n0_e;
    dC_dfon[45] = -0.25 * f_interp_af * n0_e;

    dC_dfon[52] = -0.25 * f_interp_af * n0_e;
    dC_dfon[53] = 0.25 * f_interp_af * n0_e;

    dC_dfon[54] = 0.25 * df_dn_cd * n0_a * n0_b;
    dC_dfon[55] = -0.25 * df_dn_cd * n0_a * n0_b;
    d2C_dfon2[54] = 0.25 * d2f_dn2_cd * n0_a * n0_b;
    d2C_dfon2[55] = -0.25 * d2f_dn2_cd * n0_a * n0_b;

    dC_dfon[56] = 0.25 * f_interp_be * n0_a;
    dC_dfon[57] = -0.25 * f_interp_be * n0_a;

    dC_dfon[64] = -0.25 * f_interp_be * n0_a;
    dC_dfon[65] = 0.25 * f_interp_be * n0_a;

    dC_dfon[66] = 0.25 * df_dn_cd * n0_a * n0_e;
    dC_dfon[67] = -0.25 * df_dn_cd * n0_a * n0_e;
    d2C_dfon2[66] = 0.25 * d2f_dn2_cd * n0_a * n0_e;
    d2C_dfon2[67] = -0.25 * d2f_dn2_cd * n0_a * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES2_pps_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[0] = 0.125 * n0_c * n0_e;
    dC_dfon[1] = 0.125 * n0_d * n0_e;
    dC_dfon[2] = 0.125 * n0_b * n0_c;
    dC_dfon[3] = 0.125 * n0_b * n0_d;
    dC_dfon[4] = -0.125 * n0_c * n0_e;
    dC_dfon[5] = -0.125 * n0_d * n0_e;
    dC_dfon[6] = -0.125 * n0_b * n0_c;
    dC_dfon[7] = -0.125 * n0_b * n0_d;

    dC_dfon[8] = -0.25 * f_interp_cd * n0_e;
    dC_dfon[9] = 0.25 * f_interp_cd * n0_e;

    dC_dfon[10] = 0.25 * f_interp_be * n0_c;
    dC_dfon[11] = -0.25 * f_interp_be * n0_c;

    dC_dfon[18] = 0.25 * f_interp_be * n0_d;
    dC_dfon[19] = -0.25 * f_interp_be * n0_d;

    dC_dfon[20] = 0.25 * f_interp_cd * n0_b;
    dC_dfon[21] = -0.25 * f_interp_cd * n0_b;

    dC_dfon[22] = -0.25 * df_dn_af * n0_c * n0_e;
    dC_dfon[23] = 0.25 * df_dn_af * n0_c * n0_e;
    d2C_dfon2[22] = -0.25 * d2f_dn2_af * n0_c * n0_e;
    d2C_dfon2[23] = 0.25 * d2f_dn2_af * n0_c * n0_e;

    dC_dfon[30] = -0.25 * df_dn_af * n0_d * n0_e;
    dC_dfon[31] = 0.25 * df_dn_af * n0_d * n0_e;
    d2C_dfon2[30] = -0.25 * d2f_dn2_af * n0_d * n0_e;
    d2C_dfon2[31] = 0.25 * d2f_dn2_af * n0_d * n0_e;

    dC_dfon[44] = -0.25 * df_dn_af * n0_b * n0_c;
    dC_dfon[45] = 0.25 * df_dn_af * n0_b * n0_c;
    d2C_dfon2[44] = -0.25 * d2f_dn2_af * n0_b * n0_c;
    d2C_dfon2[45] = 0.25 * d2f_dn2_af * n0_b * n0_c;

    dC_dfon[52] = -0.25 * df_dn_af * n0_b * n0_d;
    dC_dfon[53] = 0.25 * df_dn_af * n0_b * n0_d;
    d2C_dfon2[52] = -0.25 * d2f_dn2_af * n0_b * n0_d;
    d2C_dfon2[53] = 0.25 * d2f_dn2_af * n0_b * n0_d;

    dC_dfon[54] = -0.25 * f_interp_cd * n0_e;
    dC_dfon[55] = 0.25 * f_interp_cd * n0_e;

    dC_dfon[56] = 0.25 * f_interp_be * n0_c;
    dC_dfon[57] = -0.25 * f_interp_be * n0_c;

    dC_dfon[64] = 0.25 * f_interp_be * n0_d;
    dC_dfon[65] = -0.25 * f_interp_be * n0_d;

    dC_dfon[66] = -0.25 * f_interp_cd * n0_b;
    dC_dfon[67] = 0.25 * f_interp_cd * n0_b;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES2_pps_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_be = n0_e - n0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[0] = -0.125 * n0_a * n0_c;
    dC_dfon[1] = -0.125 * n0_a * n0_d;
    dC_dfon[2] = 0.125 * n0_a * n0_c;
    dC_dfon[3] = 0.125 * n0_a * n0_d;
    dC_dfon[4] = -0.125 * n0_c * n0_f;
    dC_dfon[5] = -0.125 * n0_d * n0_f;
    dC_dfon[6] = 0.125 * n0_c * n0_f;
    dC_dfon[7] = 0.125 * n0_d * n0_f;

    dC_dfon[8] = 0.25 * f_interp_cd * n0_a;
    dC_dfon[9] = -0.25 * f_interp_cd * n0_a;

    dC_dfon[10] = 0.25 * df_dn_be * n0_a * n0_c;
    dC_dfon[11] = -0.25 * df_dn_be * n0_a * n0_c;
    d2C_dfon2[10] = 0.25 * d2f_dn2_be * n0_a * n0_c;
    d2C_dfon2[11] = -0.25 * d2f_dn2_be * n0_a * n0_c;

    dC_dfon[18] = 0.25 * df_dn_be * n0_a * n0_d;
    dC_dfon[19] = -0.25 * df_dn_be * n0_a * n0_d;
    d2C_dfon2[18] = 0.25 * d2f_dn2_be * n0_a * n0_d;
    d2C_dfon2[19] = -0.25 * d2f_dn2_be * n0_a * n0_d;

    dC_dfon[20] = 0.25 * f_interp_cd * n0_a;
    dC_dfon[21] = -0.25 * f_interp_cd * n0_a;

    dC_dfon[22] = 0.25 * f_interp_af * n0_c;
    dC_dfon[23] = -0.25 * f_interp_af * n0_c;

    dC_dfon[30] = 0.25 * f_interp_af * n0_d;
    dC_dfon[31] = -0.25 * f_interp_af * n0_d;

    dC_dfon[44] = -0.25 * f_interp_af * n0_c;
    dC_dfon[45] = 0.25 * f_interp_af * n0_c;

    dC_dfon[52] = -0.25 * f_interp_af * n0_d;
    dC_dfon[53] = 0.25 * f_interp_af * n0_d;

    dC_dfon[54] = -0.25 * f_interp_cd * n0_f;
    dC_dfon[55] = 0.25 * f_interp_cd * n0_f;

    dC_dfon[56] = -0.25 * df_dn_be * n0_c * n0_f;
    dC_dfon[57] = 0.25 * df_dn_be * n0_c * n0_f;
    d2C_dfon2[56] = -0.25 * d2f_dn2_be * n0_c * n0_f;
    d2C_dfon2[57] = 0.25 * d2f_dn2_be * n0_c * n0_f;

    dC_dfon[64] = -0.25 * df_dn_be * n0_d * n0_f;
    dC_dfon[65] = 0.25 * df_dn_be * n0_d * n0_f;
    d2C_dfon2[64] = -0.25 * d2f_dn2_be * n0_d * n0_f;
    d2C_dfon2[65] = 0.25 * d2f_dn2_be * n0_d * n0_f;

    dC_dfon[66] = 0.25 * f_interp_cd * n0_f;
    dC_dfon[67] = -0.25 * f_interp_cd * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES2_pps_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = n0_d - n0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[0] = 0.125 * n0_a * n0_e;
    dC_dfon[1] = -0.125 * n0_a * n0_e;
    dC_dfon[2] = 0.125 * n0_a * n0_b;
    dC_dfon[3] = -0.125 * n0_a * n0_b;
    dC_dfon[4] = 0.125 * n0_e * n0_f;
    dC_dfon[5] = -0.125 * n0_e * n0_f;
    dC_dfon[6] = 0.125 * n0_b * n0_f;
    dC_dfon[7] = -0.125 * n0_b * n0_f;

    dC_dfon[8] = -0.25 * df_dn_cd * n0_a * n0_e;
    dC_dfon[9] = 0.25 * df_dn_cd * n0_a * n0_e;
    d2C_dfon2[8] = -0.25 * d2f_dn2_cd * n0_a * n0_e;
    d2C_dfon2[9] = 0.25 * d2f_dn2_cd * n0_a * n0_e;

    dC_dfon[10] = 0.25 * f_interp_be * n0_a;
    dC_dfon[11] = -0.25 * f_interp_be * n0_a;

    dC_dfon[18] = -0.25 * f_interp_be * n0_a;
    dC_dfon[19] = 0.25 * f_interp_be * n0_a;

    dC_dfon[20] = 0.25 * df_dn_cd * n0_a * n0_b;
    dC_dfon[21] = -0.25 * df_dn_cd * n0_a * n0_b;
    d2C_dfon2[20] = 0.25 * d2f_dn2_cd * n0_a * n0_b;
    d2C_dfon2[21] = -0.25 * d2f_dn2_cd * n0_a * n0_b;

    dC_dfon[22] = -0.25 * f_interp_af * n0_e;
    dC_dfon[23] = 0.25 * f_interp_af * n0_e;

    dC_dfon[30] = 0.25 * f_interp_af * n0_e;
    dC_dfon[31] = -0.25 * f_interp_af * n0_e;

    dC_dfon[44] = -0.25 * f_interp_af * n0_b;
    dC_dfon[45] = 0.25 * f_interp_af * n0_b;

    dC_dfon[52] = 0.25 * f_interp_af * n0_b;
    dC_dfon[53] = -0.25 * f_interp_af * n0_b;

    dC_dfon[54] = 0.25 * df_dn_cd * n0_e * n0_f;
    dC_dfon[55] = -0.25 * df_dn_cd * n0_e * n0_f;
    d2C_dfon2[54] = 0.25 * d2f_dn2_cd * n0_e * n0_f;
    d2C_dfon2[55] = -0.25 * d2f_dn2_cd * n0_e * n0_f;

    dC_dfon[56] = -0.25 * f_interp_be * n0_f;
    dC_dfon[57] = 0.25 * f_interp_be * n0_f;

    dC_dfon[64] = 0.25 * f_interp_be * n0_f;
    dC_dfon[65] = -0.25 * f_interp_be * n0_f;

    dC_dfon[66] = 0.25 * df_dn_cd * n0_b * n0_f;
    dC_dfon[67] = -0.25 * df_dn_cd * n0_b * n0_f;
    d2C_dfon2[66] = 0.25 * d2f_dn2_cd * n0_b * n0_f;
    d2C_dfon2[67] = -0.25 * d2f_dn2_cd * n0_b * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES3_pps_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[0] = 0.125 * n0_b * n0_d;
    dC_dfon[1] = 0.125 * n0_b * n0_c;
    dC_dfon[2] = 0.125 * n0_d * n0_e;
    dC_dfon[3] = 0.125 * n0_c * n0_e;
    dC_dfon[4] = -0.125 * n0_b * n0_d;
    dC_dfon[5] = -0.125 * n0_b * n0_c;
    dC_dfon[6] = -0.125 * n0_d * n0_e;
    dC_dfon[7] = -0.125 * n0_c * n0_e;

    dC_dfon[8] = 0.25 * f_interp_cd * n0_b;
    dC_dfon[9] = -0.25 * f_interp_cd * n0_b;

    dC_dfon[10] = -0.25 * f_interp_be * n0_d;
    dC_dfon[11] = 0.25 * f_interp_be * n0_d;

    dC_dfon[18] = -0.25 * f_interp_be * n0_c;
    dC_dfon[19] = 0.25 * f_interp_be * n0_c;

    dC_dfon[20] = -0.25 * f_interp_cd * n0_e;
    dC_dfon[21] = 0.25 * f_interp_cd * n0_e;

    dC_dfon[22] = -0.25 * df_dn_af * n0_b * n0_d;
    dC_dfon[23] = 0.25 * df_dn_af * n0_b * n0_d;
    d2C_dfon2[22] = -0.25 * d2f_dn2_af * n0_b * n0_d;
    d2C_dfon2[23] = 0.25 * d2f_dn2_af * n0_b * n0_d;

    dC_dfon[30] = -0.25 * df_dn_af * n0_b * n0_c;
    dC_dfon[31] = 0.25 * df_dn_af * n0_b * n0_c;
    d2C_dfon2[30] = -0.25 * d2f_dn2_af * n0_b * n0_c;
    d2C_dfon2[31] = 0.25 * d2f_dn2_af * n0_b * n0_c;

    dC_dfon[44] = -0.25 * df_dn_af * n0_d * n0_e;
    dC_dfon[45] = 0.25 * df_dn_af * n0_d * n0_e;
    d2C_dfon2[44] = -0.25 * d2f_dn2_af * n0_d * n0_e;
    d2C_dfon2[45] = 0.25 * d2f_dn2_af * n0_d * n0_e;

    dC_dfon[52] = -0.25 * df_dn_af * n0_c * n0_e;
    dC_dfon[53] = 0.25 * df_dn_af * n0_c * n0_e;
    d2C_dfon2[52] = -0.25 * d2f_dn2_af * n0_c * n0_e;
    d2C_dfon2[53] = 0.25 * d2f_dn2_af * n0_c * n0_e;

    dC_dfon[54] = 0.25 * f_interp_cd * n0_b;
    dC_dfon[55] = -0.25 * f_interp_cd * n0_b;

    dC_dfon[56] = -0.25 * f_interp_be * n0_d;
    dC_dfon[57] = 0.25 * f_interp_be * n0_d;

    dC_dfon[64] = -0.25 * f_interp_be * n0_c;
    dC_dfon[65] = 0.25 * f_interp_be * n0_c;

    dC_dfon[66] = 0.25 * f_interp_cd * n0_e;
    dC_dfon[67] = -0.25 * f_interp_cd * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES3_pps_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_be = n0_e - n0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[0] = 0.125 * n0_a * n0_d;
    dC_dfon[1] = 0.125 * n0_a * n0_c;
    dC_dfon[2] = -0.125 * n0_a * n0_d;
    dC_dfon[3] = -0.125 * n0_a * n0_c;
    dC_dfon[4] = 0.125 * n0_d * n0_f;
    dC_dfon[5] = 0.125 * n0_c * n0_f;
    dC_dfon[6] = -0.125 * n0_d * n0_f;
    dC_dfon[7] = -0.125 * n0_c * n0_f;

    dC_dfon[8] = 0.25 * f_interp_cd * n0_a;
    dC_dfon[9] = -0.25 * f_interp_cd * n0_a;

    dC_dfon[10] = -0.25 * df_dn_be * n0_a * n0_d;
    dC_dfon[11] = 0.25 * df_dn_be * n0_a * n0_d;
    d2C_dfon2[10] = -0.25 * d2f_dn2_be * n0_a * n0_d;
    d2C_dfon2[11] = 0.25 * d2f_dn2_be * n0_a * n0_d;

    dC_dfon[18] = -0.25 * df_dn_be * n0_a * n0_c;
    dC_dfon[19] = 0.25 * df_dn_be * n0_a * n0_c;
    d2C_dfon2[18] = -0.25 * d2f_dn2_be * n0_a * n0_c;
    d2C_dfon2[19] = 0.25 * d2f_dn2_be * n0_a * n0_c;

    dC_dfon[20] = 0.25 * f_interp_cd * n0_a;
    dC_dfon[21] = -0.25 * f_interp_cd * n0_a;

    dC_dfon[22] = -0.25 * f_interp_af * n0_d;
    dC_dfon[23] = 0.25 * f_interp_af * n0_d;

    dC_dfon[30] = -0.25 * f_interp_af * n0_c;
    dC_dfon[31] = 0.25 * f_interp_af * n0_c;

    dC_dfon[44] = 0.25 * f_interp_af * n0_d;
    dC_dfon[45] = -0.25 * f_interp_af * n0_d;

    dC_dfon[52] = 0.25 * f_interp_af * n0_c;
    dC_dfon[53] = -0.25 * f_interp_af * n0_c;

    dC_dfon[54] = -0.25 * f_interp_cd * n0_f;
    dC_dfon[55] = 0.25 * f_interp_cd * n0_f;

    dC_dfon[56] = 0.25 * df_dn_be * n0_d * n0_f;
    dC_dfon[57] = -0.25 * df_dn_be * n0_d * n0_f;
    d2C_dfon2[56] = 0.25 * d2f_dn2_be * n0_d * n0_f;
    d2C_dfon2[57] = -0.25 * d2f_dn2_be * n0_d * n0_f;

    dC_dfon[64] = 0.25 * df_dn_be * n0_c * n0_f;
    dC_dfon[65] = -0.25 * df_dn_be * n0_c * n0_f;
    d2C_dfon2[64] = 0.25 * d2f_dn2_be * n0_c * n0_f;
    d2C_dfon2[65] = -0.25 * d2f_dn2_be * n0_c * n0_f;

    dC_dfon[66] = 0.25 * f_interp_cd * n0_f;
    dC_dfon[67] = -0.25 * f_interp_cd * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES3_pps_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = n0_d - n0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[0] = -0.125 * n0_a * n0_b;
    dC_dfon[1] = 0.125 * n0_a * n0_b;
    dC_dfon[2] = -0.125 * n0_a * n0_e;
    dC_dfon[3] = 0.125 * n0_a * n0_e;
    dC_dfon[4] = -0.125 * n0_b * n0_f;
    dC_dfon[5] = 0.125 * n0_b * n0_f;
    dC_dfon[6] = -0.125 * n0_e * n0_f;
    dC_dfon[7] = 0.125 * n0_e * n0_f;

    dC_dfon[8] = 0.25 * df_dn_cd * n0_a * n0_b;
    dC_dfon[9] = -0.25 * df_dn_cd * n0_a * n0_b;
    d2C_dfon2[8] = 0.25 * d2f_dn2_cd * n0_a * n0_b;
    d2C_dfon2[9] = -0.25 * d2f_dn2_cd * n0_a * n0_b;

    dC_dfon[10] = 0.25 * f_interp_be * n0_a;
    dC_dfon[11] = -0.25 * f_interp_be * n0_a;

    dC_dfon[18] = -0.25 * f_interp_be * n0_a;
    dC_dfon[19] = 0.25 * f_interp_be * n0_a;

    dC_dfon[20] = -0.25 * df_dn_cd * n0_a * n0_e;
    dC_dfon[21] = 0.25 * df_dn_cd * n0_a * n0_e;
    d2C_dfon2[20] = -0.25 * d2f_dn2_cd * n0_a * n0_e;
    d2C_dfon2[21] = 0.25 * d2f_dn2_cd * n0_a * n0_e;

    dC_dfon[22] = 0.25 * f_interp_af * n0_b;
    dC_dfon[23] = -0.25 * f_interp_af * n0_b;

    dC_dfon[30] = -0.25 * f_interp_af * n0_b;
    dC_dfon[31] = 0.25 * f_interp_af * n0_b;

    dC_dfon[44] = 0.25 * f_interp_af * n0_e;
    dC_dfon[45] = -0.25 * f_interp_af * n0_e;

    dC_dfon[52] = -0.25 * f_interp_af * n0_e;
    dC_dfon[53] = 0.25 * f_interp_af * n0_e;

    dC_dfon[54] = -0.25 * df_dn_cd * n0_b * n0_f;
    dC_dfon[55] = 0.25 * df_dn_cd * n0_b * n0_f;
    d2C_dfon2[54] = -0.25 * d2f_dn2_cd * n0_b * n0_f;
    d2C_dfon2[55] = 0.25 * d2f_dn2_cd * n0_b * n0_f;

    dC_dfon[56] = -0.25 * f_interp_be * n0_f;
    dC_dfon[57] = 0.25 * f_interp_be * n0_f;

    dC_dfon[64] = 0.25 * f_interp_be * n0_f;
    dC_dfon[65] = -0.25 * f_interp_be * n0_f;

    dC_dfon[66] = -0.25 * df_dn_cd * n0_e * n0_f;
    dC_dfon[67] = 0.25 * df_dn_cd * n0_e * n0_f;
    d2C_dfon2[66] = -0.25 * d2f_dn2_cd * n0_e * n0_f;
    d2C_dfon2[67] = 0.25 * d2f_dn2_cd * n0_e * n0_f;
}

// --- Section 5b: Per-config FON mixed derivatives (m-FON) ---

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS1_oss_fon_mixed_be_cd(
    std::vector<double>& d2C_mixed) const {
    // OSS1 mixed derivative: d2C/(dm'_b * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_be = m0_b * m0_e;
    const double fon_prod_cd = m0_c * m0_d;
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_be = m0_e - m0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = m0_d - m0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[22] = 0.5;
    d2C_mixed[23] = -0.25;
    d2C_mixed[24] = 0.25 * df_dn_cd;
    d2C_mixed[25] = -0.25 * df_dn_cd;
    d2C_mixed[27] = -0.25 * df_dn_cd;
    d2C_mixed[29] = 0.25 * df_dn_cd;
    d2C_mixed[30] = -0.5;
    d2C_mixed[31] = 0.25;
    d2C_mixed[32] = 0.25 * df_dn_be;
    d2C_mixed[33] = -0.25 * df_dn_be;
    d2C_mixed[35] = -0.25 * df_dn_be;
    d2C_mixed[36] = 0.25 * df_dn_be;
    d2C_mixed[38] = -0.25 * df_dn_be;
    d2C_mixed[40] = 0.25 * df_dn_be;
    d2C_mixed[41] = 0.25 * df_dn_be;
    d2C_mixed[43] = -0.25 * df_dn_be;
    d2C_mixed[44] = -0.5;
    d2C_mixed[45] = 0.25;
    d2C_mixed[46] = -0.25 * df_dn_cd;
    d2C_mixed[47] = 0.25 * df_dn_cd;
    d2C_mixed[49] = 0.25 * df_dn_cd;
    d2C_mixed[51] = -0.25 * df_dn_cd;
    d2C_mixed[52] = 0.5;
    d2C_mixed[53] = -0.25;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS2_oss_fon_mixed_af_cd(
    std::vector<double>& d2C_mixed) const {
    // OSS2 mixed derivative: d2C/(dm'_a * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_cd = m0_c * m0_d;
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = m0_f - m0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_cd = m0_d - m0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[10] = 0.5;
    d2C_mixed[11] = -0.25;
    d2C_mixed[12] = 0.25 * df_dn_cd;
    d2C_mixed[13] = -0.25 * df_dn_cd;
    d2C_mixed[15] = -0.25 * df_dn_cd;
    d2C_mixed[17] = 0.25 * df_dn_cd;
    d2C_mixed[18] = -0.5;
    d2C_mixed[19] = 0.25;
    d2C_mixed[33] = -0.25 * df_dn_af;
    d2C_mixed[34] = 0.25 * df_dn_af;
    d2C_mixed[36] = 0.25 * df_dn_af;
    d2C_mixed[37] = -0.25 * df_dn_af;
    d2C_mixed[38] = -0.25 * df_dn_af;
    d2C_mixed[39] = 0.25 * df_dn_af;
    d2C_mixed[41] = 0.25 * df_dn_af;
    d2C_mixed[42] = -0.25 * df_dn_af;
    d2C_mixed[56] = 0.25;
    d2C_mixed[57] = -0.5;
    d2C_mixed[58] = -0.25 * df_dn_cd;
    d2C_mixed[60] = 0.25 * df_dn_cd;
    d2C_mixed[62] = 0.25 * df_dn_cd;
    d2C_mixed[63] = -0.25 * df_dn_cd;
    d2C_mixed[64] = -0.25;
    d2C_mixed[65] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS3_oss_fon_mixed_af_be(
    std::vector<double>& d2C_mixed) const {
    // OSS3 mixed derivative: d2C/(dm'_a * dm'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_be = m0_b * m0_e;
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);

    const double dx_dn_af = m0_f - m0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = m0_e - m0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    d2C_mixed[8] = 0.5;
    d2C_mixed[9] = -0.25;
    d2C_mixed[13] = -0.25 * df_dn_be;
    d2C_mixed[14] = 0.25 * df_dn_be;
    d2C_mixed[15] = -0.25 * df_dn_be;
    d2C_mixed[16] = 0.25 * df_dn_be;
    d2C_mixed[20] = 0.25;
    d2C_mixed[21] = -0.5;
    d2C_mixed[25] = -0.25 * df_dn_af;
    d2C_mixed[26] = 0.25 * df_dn_af;
    d2C_mixed[27] = -0.25 * df_dn_af;
    d2C_mixed[28] = 0.25 * df_dn_af;
    d2C_mixed[47] = 0.25 * df_dn_af;
    d2C_mixed[48] = -0.25 * df_dn_af;
    d2C_mixed[49] = 0.25 * df_dn_af;
    d2C_mixed[50] = -0.25 * df_dn_af;
    d2C_mixed[54] = 0.25;
    d2C_mixed[55] = -0.5;
    d2C_mixed[59] = -0.25 * df_dn_be;
    d2C_mixed[60] = 0.25 * df_dn_be;
    d2C_mixed[61] = -0.25 * df_dn_be;
    d2C_mixed[62] = 0.25 * df_dn_be;
    d2C_mixed[66] = -0.25;
    d2C_mixed[67] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS4_oss_fon_mixed_bd_ce(
    std::vector<double>& d2C_mixed) const {
    // OSS4 mixed derivative: d2C/(dm'_b * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;
    const double fon_prod_bd = m1_b * m1_d;
    const double fon_prod_ce = m1_c * m1_e;
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double df_interp_ce = df_interp(fon_prod_ce);

    const double dx_dn_bd = m1_d - m1_b;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;

    const double dx_dn_ce = m1_e - m1_c;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;

    d2C_mixed[22] = 0.5;
    d2C_mixed[23] = -0.25;
    d2C_mixed[52] = 0.5;
    d2C_mixed[53] = -0.25;
    d2C_mixed[si_base_ + 64] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 65] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 72] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 74] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 89] = -0.5;
    d2C_mixed[si_base_ + 90] = 0.25;
    d2C_mixed[si_base_ + 94] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 97] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 128] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 130] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 136] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 140] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 182] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 186] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 192] = -0.5;
    d2C_mixed[si_base_ + 193] = 0.25;
    d2C_mixed[si_base_ + 207] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 208] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 213] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 215] = -0.25 * df_dn_ce;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS5_oss_fon_mixed_af_ce(
    std::vector<double>& d2C_mixed) const {
    // OSS5 mixed derivative: d2C/(dm'_a * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;
    const double fon_prod_af = m1_a * m1_f;
    const double fon_prod_ce = m1_c * m1_e;
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_ce = df_interp(fon_prod_ce);

    const double dx_dn_af = m1_f - m1_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_ce = m1_e - m1_c;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;

    d2C_mixed[13] = -0.25 * df_dn_ce;
    d2C_mixed[14] = 0.25 * df_dn_ce;
    d2C_mixed[17] = 0.25 * df_dn_ce;
    d2C_mixed[59] = -0.25 * df_dn_ce;
    d2C_mixed[60] = 0.25 * df_dn_ce;
    d2C_mixed[63] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 4] = 0.5;
    d2C_mixed[si_base_ + 5] = -0.25;
    d2C_mixed[si_base_ + 16] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 25] = 0.25;
    d2C_mixed[si_base_ + 30] = -0.5;
    d2C_mixed[si_base_ + 97] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 98] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 130] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 131] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 136] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 137] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 182] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 183] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 251] = 0.25;
    d2C_mixed[si_base_ + 257] = -0.5;
    d2C_mixed[si_base_ + 274] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 277] = -0.25;
    d2C_mixed[si_base_ + 278] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS6_oss_fon_mixed_af_bd(
    std::vector<double>& d2C_mixed) const {
    // OSS6 mixed derivative: d2C/(dm'_a * dm'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;
    const double fon_prod_af = m1_a * m1_f;
    const double fon_prod_bd = m1_b * m1_d;
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_bd = df_interp(fon_prod_bd);

    const double dx_dn_af = m1_f - m1_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_bd = m1_d - m1_b;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;

    d2C_mixed[12] = 0.25 * df_dn_bd;
    d2C_mixed[13] = -0.25 * df_dn_bd;
    d2C_mixed[16] = 0.25 * df_dn_bd;
    d2C_mixed[58] = -0.25 * df_dn_bd;
    d2C_mixed[60] = 0.25 * df_dn_bd;
    d2C_mixed[61] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_] = 0.5;
    d2C_mixed[si_base_ + 1] = -0.25;
    d2C_mixed[si_base_ + 16] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 40] = -0.5;
    d2C_mixed[si_base_ + 41] = 0.25;
    d2C_mixed[si_base_ + 65] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 66] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 72] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 73] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 208] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 209] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 213] = 0.25 * df_dn_af;
    d2C_mixed[si_base_ + 214] = -0.25 * df_dn_af;
    d2C_mixed[si_base_ + 241] = 0.25;
    d2C_mixed[si_base_ + 242] = -0.5;
    d2C_mixed[si_base_ + 274] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 281] = -0.25;
    d2C_mixed[si_base_ + 282] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS7_oss_fon_mixed_bf_cd(
    std::vector<double>& d2C_mixed) const {
    // OSS7 mixed derivative: d2C/(dm'_b * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;
    const double fon_prod_bf = m2_b * m2_f;
    const double fon_prod_cd = m2_c * m2_d;
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_bf = m2_f - m2_b;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;

    const double dx_dn_cd = m2_d - m2_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[33] = -0.25 * df_dn_bf;
    d2C_mixed[34] = 0.25 * df_dn_bf;
    d2C_mixed[36] = 0.25 * df_dn_bf;
    d2C_mixed[37] = -0.25 * df_dn_bf;
    d2C_mixed[40] = 0.25 * df_dn_bf;
    d2C_mixed[43] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 59] = 0.5;
    d2C_mixed[si_base_ + 60] = -0.25;
    d2C_mixed[si_base_ + 61] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 62] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 67] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 69] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 76] = -0.5;
    d2C_mixed[si_base_ + 77] = 0.25;
    d2C_mixed[si_base_ + 142] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 181] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 205] = 0.25;
    d2C_mixed[si_base_ + 206] = -0.5;
    d2C_mixed[si_base_ + 210] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 212] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 218] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 221] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 222] = -0.25;
    d2C_mixed[si_base_ + 223] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS8_oss_fon_mixed_ae_cd(
    std::vector<double>& d2C_mixed) const {
    // OSS8 mixed derivative: d2C/(dm'_a * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;
    const double fon_prod_ae = m2_a * m2_e;
    const double fon_prod_cd = m2_c * m2_d;
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_ae = m2_e - m2_a;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;

    const double dx_dn_cd = m2_d - m2_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[32] = 0.25 * df_dn_ae;
    d2C_mixed[33] = -0.25 * df_dn_ae;
    d2C_mixed[35] = -0.25 * df_dn_ae;
    d2C_mixed[36] = 0.25 * df_dn_ae;
    d2C_mixed[39] = 0.25 * df_dn_ae;
    d2C_mixed[42] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 6] = 0.5;
    d2C_mixed[si_base_ + 7] = -0.25;
    d2C_mixed[si_base_ + 8] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 9] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 14] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 17] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 23] = -0.5;
    d2C_mixed[si_base_ + 24] = 0.25;
    d2C_mixed[si_base_ + 142] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 181] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 258] = -0.5;
    d2C_mixed[si_base_ + 259] = 0.25;
    d2C_mixed[si_base_ + 263] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 264] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 270] = 0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 272] = -0.25 * df_dn_cd;
    d2C_mixed[si_base_ + 275] = 0.5;
    d2C_mixed[si_base_ + 276] = -0.25;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS9_oss_fon_mixed_ae_bf(
    std::vector<double>& d2C_mixed) const {
    // OSS9 mixed derivative: d2C/(dm'_a * dm'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;
    const double fon_prod_ae = m2_a * m2_e;
    const double fon_prod_bf = m2_b * m2_f;
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double df_interp_bf = df_interp(fon_prod_bf);

    const double dx_dn_ae = m2_e - m2_a;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;

    const double dx_dn_bf = m2_f - m2_b;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;

    d2C_mixed[8] = 0.5;
    d2C_mixed[9] = -0.25;
    d2C_mixed[66] = -0.25;
    d2C_mixed[67] = 0.5;
    d2C_mixed[si_base_ + 9] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 10] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 14] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 15] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 47] = 0.25;
    d2C_mixed[si_base_ + 52] = -0.5;
    d2C_mixed[si_base_ + 62] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 63] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 67] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 68] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 211] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 212] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 217] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 218] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 230] = 0.25;
    d2C_mixed[si_base_ + 234] = -0.5;
    d2C_mixed[si_base_ + 264] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 265] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 270] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 271] = -0.25 * df_dn_bf;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS10_oss_fon_mixed_bd_cf(
    std::vector<double>& d2C_mixed) const {
    // OSS10 mixed derivative: d2C/(dm'_b * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;
    const double fon_prod_bd = m3_b * m3_d;
    const double fon_prod_cf = m3_c * m3_f;
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double df_interp_cf = df_interp(fon_prod_cf);

    const double dx_dn_bd = m3_d - m3_b;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;

    const double dx_dn_cf = m3_f - m3_c;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;

    d2C_mixed[si_base_ + 59] = 0.5;
    d2C_mixed[si_base_ + 60] = -0.25;
    d2C_mixed[si_base_ + 65] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 66] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 74] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 75] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 91] = 0.25;
    d2C_mixed[si_base_ + 92] = -0.5;
    d2C_mixed[si_base_ + 93] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 95] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 129] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 133] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 134] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 138] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 185] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 189] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 190] = -0.5;
    d2C_mixed[si_base_ + 191] = 0.25;
    d2C_mixed[si_base_ + 208] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 209] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 215] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 216] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 222] = -0.25;
    d2C_mixed[si_base_ + 223] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS11_oss_fon_mixed_ae_cf(
    std::vector<double>& d2C_mixed) const {
    // OSS11 mixed derivative: d2C/(dm'_a * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;
    const double fon_prod_ae = m3_a * m3_e;
    const double fon_prod_cf = m3_c * m3_f;
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double df_interp_cf = df_interp(fon_prod_cf);

    const double dx_dn_ae = m3_e - m3_a;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;

    const double dx_dn_cf = m3_f - m3_c;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;

    d2C_mixed[si_base_ + 4] = 0.5;
    d2C_mixed[si_base_ + 5] = -0.25;
    d2C_mixed[si_base_ + 9] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 10] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 17] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 18] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 29] = 0.25;
    d2C_mixed[si_base_ + 35] = -0.5;
    d2C_mixed[si_base_ + 95] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 96] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 132] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 133] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 134] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 135] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 184] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 185] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 247] = 0.25;
    d2C_mixed[si_base_ + 252] = -0.5;
    d2C_mixed[si_base_ + 264] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 265] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 272] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 273] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 277] = -0.25;
    d2C_mixed[si_base_ + 278] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS12_oss_fon_mixed_ae_bd(
    std::vector<double>& d2C_mixed) const {
    // OSS12 mixed derivative: d2C/(dm'_a * dm'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;
    const double fon_prod_ae = m3_a * m3_e;
    const double fon_prod_bd = m3_b * m3_d;
    const double df_interp_ae = df_interp(fon_prod_ae);
    const double df_interp_bd = df_interp(fon_prod_bd);

    const double dx_dn_ae = m3_e - m3_a;
    const double df_dn_ae = df_interp_ae * dx_dn_ae;

    const double dx_dn_bd = m3_d - m3_b;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;

    d2C_mixed[si_base_ + 2] = 0.5;
    d2C_mixed[si_base_ + 3] = -0.25;
    d2C_mixed[si_base_ + 8] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 9] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 15] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 18] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 42] = -0.5;
    d2C_mixed[si_base_ + 43] = 0.25;
    d2C_mixed[si_base_ + 64] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 65] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 73] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 75] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 207] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 208] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 214] = -0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 216] = 0.25 * df_dn_ae;
    d2C_mixed[si_base_ + 239] = -0.5;
    d2C_mixed[si_base_ + 240] = 0.25;
    d2C_mixed[si_base_ + 263] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 264] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 271] = -0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 273] = 0.25 * df_dn_bd;
    d2C_mixed[si_base_ + 279] = 0.5;
    d2C_mixed[si_base_ + 280] = -0.25;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS13_oss_fon_mixed_bf_ce(
    std::vector<double>& d2C_mixed) const {
    // OSS13 mixed derivative: d2C/(dm'_b * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;
    const double fon_prod_bf = m4_b * m4_f;
    const double fon_prod_ce = m4_c * m4_e;
    const double df_interp_bf = df_interp(fon_prod_bf);
    const double df_interp_ce = df_interp(fon_prod_ce);

    const double dx_dn_bf = m4_f - m4_b;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;

    const double dx_dn_ce = m4_e - m4_c;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;

    d2C_mixed[si_base_ + 57] = 0.5;
    d2C_mixed[si_base_ + 58] = -0.25;
    d2C_mixed[si_base_ + 62] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 63] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 69] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 70] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 78] = 0.25;
    d2C_mixed[si_base_ + 83] = -0.5;
    d2C_mixed[si_base_ + 97] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 98] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 130] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 131] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 140] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 141] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 186] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 187] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 198] = 0.25;
    d2C_mixed[si_base_ + 204] = -0.5;
    d2C_mixed[si_base_ + 211] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 212] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 220] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 221] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 224] = -0.25;
    d2C_mixed[si_base_ + 225] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS14_oss_fon_mixed_ad_ce(
    std::vector<double>& d2C_mixed) const {
    // OSS14 mixed derivative: d2C/(dm'_a * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;
    const double fon_prod_ad = m4_a * m4_d;
    const double fon_prod_ce = m4_c * m4_e;
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_ce = df_interp(fon_prod_ce);

    const double dx_dn_ad = m4_d - m4_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_ce = m4_e - m4_c;
    const double df_dn_ce = df_interp_ce * dx_dn_ce;

    d2C_mixed[si_base_ + 6] = 0.5;
    d2C_mixed[si_base_ + 7] = -0.25;
    d2C_mixed[si_base_ + 11] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 12] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 19] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 21] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 36] = -0.5;
    d2C_mixed[si_base_ + 37] = 0.25;
    d2C_mixed[si_base_ + 94] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 97] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 128] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 130] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 137] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 141] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 183] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 187] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 245] = -0.5;
    d2C_mixed[si_base_ + 246] = 0.25;
    d2C_mixed[si_base_ + 260] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 261] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 266] = 0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 268] = -0.25 * df_dn_ce;
    d2C_mixed[si_base_ + 275] = 0.5;
    d2C_mixed[si_base_ + 276] = -0.25;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS15_oss_fon_mixed_ad_bf(
    std::vector<double>& d2C_mixed) const {
    // OSS15 mixed derivative: d2C/(dm'_a * dm'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;
    const double fon_prod_ad = m4_a * m4_d;
    const double fon_prod_bf = m4_b * m4_f;
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_bf = df_interp(fon_prod_bf);

    const double dx_dn_ad = m4_d - m4_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_bf = m4_f - m4_b;
    const double df_dn_bf = df_interp_bf * dx_dn_bf;

    d2C_mixed[si_base_] = 0.5;
    d2C_mixed[si_base_ + 1] = -0.25;
    d2C_mixed[si_base_ + 12] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 13] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 19] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 20] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 55] = 0.25;
    d2C_mixed[si_base_ + 56] = -0.5;
    d2C_mixed[si_base_ + 61] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 62] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 68] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 70] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 210] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 212] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 217] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 220] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 226] = -0.5;
    d2C_mixed[si_base_ + 227] = 0.25;
    d2C_mixed[si_base_ + 261] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 262] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 266] = 0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 267] = -0.25 * df_dn_bf;
    d2C_mixed[si_base_ + 281] = -0.25;
    d2C_mixed[si_base_ + 282] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS16_oss_fon_mixed_be_cf(
    std::vector<double>& d2C_mixed) const {
    // OSS16 mixed derivative: d2C/(dm'_b * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;
    const double fon_prod_be = m5_b * m5_e;
    const double fon_prod_cf = m5_c * m5_f;
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cf = df_interp(fon_prod_cf);

    const double dx_dn_be = m5_e - m5_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cf = m5_f - m5_c;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;

    d2C_mixed[25] = -0.25 * df_dn_cf;
    d2C_mixed[26] = 0.25 * df_dn_cf;
    d2C_mixed[29] = 0.25 * df_dn_cf;
    d2C_mixed[47] = 0.25 * df_dn_cf;
    d2C_mixed[48] = -0.25 * df_dn_cf;
    d2C_mixed[51] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 57] = 0.5;
    d2C_mixed[si_base_ + 58] = -0.25;
    d2C_mixed[si_base_ + 71] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 82] = 0.25;
    d2C_mixed[si_base_ + 88] = -0.5;
    d2C_mixed[si_base_ + 95] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 96] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 132] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 133] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 138] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 139] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 188] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 189] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 194] = 0.25;
    d2C_mixed[si_base_ + 199] = -0.5;
    d2C_mixed[si_base_ + 219] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 224] = -0.25;
    d2C_mixed[si_base_ + 225] = 0.5;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS17_oss_fon_mixed_ad_cf(
    std::vector<double>& d2C_mixed) const {
    // OSS17 mixed derivative: d2C/(dm'_a * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;
    const double fon_prod_ad = m5_a * m5_d;
    const double fon_prod_cf = m5_c * m5_f;
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_cf = df_interp(fon_prod_cf);

    const double dx_dn_ad = m5_d - m5_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_cf = m5_f - m5_c;
    const double df_dn_cf = df_interp_cf * dx_dn_cf;

    d2C_mixed[10] = 0.5;
    d2C_mixed[11] = -0.25;
    d2C_mixed[64] = -0.25;
    d2C_mixed[65] = 0.5;
    d2C_mixed[si_base_ + 12] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 13] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 21] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 22] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 38] = 0.25;
    d2C_mixed[si_base_ + 39] = -0.5;
    d2C_mixed[si_base_ + 93] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 95] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 129] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 133] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 135] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 139] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 184] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 188] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 243] = -0.5;
    d2C_mixed[si_base_ + 244] = 0.25;
    d2C_mixed[si_base_ + 261] = 0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 262] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 268] = -0.25 * df_dn_cf;
    d2C_mixed[si_base_ + 269] = 0.25 * df_dn_cf;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_OSS18_oss_fon_mixed_ad_be(
    std::vector<double>& d2C_mixed) const {
    // OSS18 mixed derivative: d2C/(dm'_a * dm'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;
    const double fon_prod_ad = m5_a * m5_d;
    const double fon_prod_be = m5_b * m5_e;
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_be = df_interp(fon_prod_be);

    const double dx_dn_ad = m5_d - m5_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_be = m5_e - m5_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    d2C_mixed[24] = 0.25 * df_dn_ad;
    d2C_mixed[25] = -0.25 * df_dn_ad;
    d2C_mixed[28] = 0.25 * df_dn_ad;
    d2C_mixed[46] = -0.25 * df_dn_ad;
    d2C_mixed[47] = 0.25 * df_dn_ad;
    d2C_mixed[50] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 2] = 0.5;
    d2C_mixed[si_base_ + 3] = -0.25;
    d2C_mixed[si_base_ + 11] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 12] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 20] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 22] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 53] = -0.5;
    d2C_mixed[si_base_ + 54] = 0.25;
    d2C_mixed[si_base_ + 71] = -0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 219] = 0.25 * df_dn_ad;
    d2C_mixed[si_base_ + 228] = -0.5;
    d2C_mixed[si_base_ + 229] = 0.25;
    d2C_mixed[si_base_ + 260] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 261] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 267] = -0.25 * df_dn_be;
    d2C_mixed[si_base_ + 269] = 0.25 * df_dn_be;
    d2C_mixed[si_base_ + 279] = 0.5;
    d2C_mixed[si_base_ + 280] = -0.25;
}

// --- Section 5b: Per-config FON mixed derivatives (n-FON) ---

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_PPS1_pps_fon_mixed_af_be(
    std::vector<double>& d2C_mixed) const {
    // PPS1 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_c;
    d2C_mixed[1] = 0.125 * n0_d;
    d2C_mixed[2] = -0.125 * n0_c;
    d2C_mixed[3] = -0.125 * n0_d;
    d2C_mixed[4] = -0.125 * n0_c;
    d2C_mixed[5] = -0.125 * n0_d;
    d2C_mixed[6] = 0.125 * n0_c;
    d2C_mixed[7] = 0.125 * n0_d;
    d2C_mixed[8] = -0.25 * f_interp_cd;
    d2C_mixed[9] = 0.25 * f_interp_cd;
    d2C_mixed[10] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[11] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[18] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[19] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[20] = -0.25 * f_interp_cd;
    d2C_mixed[21] = 0.25 * f_interp_cd;
    d2C_mixed[22] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[23] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[30] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[31] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[44] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[45] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[52] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[53] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[54] = -0.25 * f_interp_cd;
    d2C_mixed[55] = 0.25 * f_interp_cd;
    d2C_mixed[56] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[57] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[64] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[65] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[66] = 0.25 * f_interp_cd;
    d2C_mixed[67] = -0.25 * f_interp_cd;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_PPS1_pps_fon_mixed_af_cd(
    std::vector<double>& d2C_mixed) const {
    // PPS1 mixed derivative: d2C/(dn'_a * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_b;
    d2C_mixed[1] = -0.125 * n0_b;
    d2C_mixed[2] = 0.125 * n0_e;
    d2C_mixed[3] = -0.125 * n0_e;
    d2C_mixed[4] = -0.125 * n0_b;
    d2C_mixed[5] = 0.125 * n0_b;
    d2C_mixed[6] = -0.125 * n0_e;
    d2C_mixed[7] = 0.125 * n0_e;
    d2C_mixed[8] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[9] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[10] = -0.25 * f_interp_be;
    d2C_mixed[11] = 0.25 * f_interp_be;
    d2C_mixed[18] = 0.25 * f_interp_be;
    d2C_mixed[19] = -0.25 * f_interp_be;
    d2C_mixed[20] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[21] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[22] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[23] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[30] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[31] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[44] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[45] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[52] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[53] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[54] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[55] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[56] = -0.25 * f_interp_be;
    d2C_mixed[57] = 0.25 * f_interp_be;
    d2C_mixed[64] = 0.25 * f_interp_be;
    d2C_mixed[65] = -0.25 * f_interp_be;
    d2C_mixed[66] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[67] = 0.25 * df_dn_cd * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_PPS1_pps_fon_mixed_be_cd(
    std::vector<double>& d2C_mixed) const {
    // PPS1 mixed derivative: d2C/(dn'_b * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_a;
    d2C_mixed[1] = -0.125 * n0_a;
    d2C_mixed[2] = -0.125 * n0_a;
    d2C_mixed[3] = 0.125 * n0_a;
    d2C_mixed[4] = 0.125 * n0_f;
    d2C_mixed[5] = -0.125 * n0_f;
    d2C_mixed[6] = -0.125 * n0_f;
    d2C_mixed[7] = 0.125 * n0_f;
    d2C_mixed[8] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[9] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[10] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[11] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[18] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[19] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[20] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[21] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[22] = -0.25 * f_interp_af;
    d2C_mixed[23] = 0.25 * f_interp_af;
    d2C_mixed[30] = 0.25 * f_interp_af;
    d2C_mixed[31] = -0.25 * f_interp_af;
    d2C_mixed[44] = 0.25 * f_interp_af;
    d2C_mixed[45] = -0.25 * f_interp_af;
    d2C_mixed[52] = -0.25 * f_interp_af;
    d2C_mixed[53] = 0.25 * f_interp_af;
    d2C_mixed[54] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[55] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[56] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[57] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[64] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[65] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[66] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[67] = 0.25 * df_dn_cd * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES1_pps_fon_mixed_af_be(
    std::vector<double>& d2C_mixed) const {
    // DES1 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = -0.125 * n0_c;
    d2C_mixed[1] = -0.125 * n0_d;
    d2C_mixed[2] = 0.125 * n0_c;
    d2C_mixed[3] = 0.125 * n0_d;
    d2C_mixed[4] = 0.125 * n0_c;
    d2C_mixed[5] = 0.125 * n0_d;
    d2C_mixed[6] = -0.125 * n0_c;
    d2C_mixed[7] = -0.125 * n0_d;
    d2C_mixed[8] = 0.25 * f_interp_cd;
    d2C_mixed[9] = -0.25 * f_interp_cd;
    d2C_mixed[10] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[11] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[18] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[19] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[20] = 0.25 * f_interp_cd;
    d2C_mixed[21] = -0.25 * f_interp_cd;
    d2C_mixed[22] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[23] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[30] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[31] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[44] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[45] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[52] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[53] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[54] = 0.25 * f_interp_cd;
    d2C_mixed[55] = -0.25 * f_interp_cd;
    d2C_mixed[56] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[57] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[64] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[65] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[66] = -0.25 * f_interp_cd;
    d2C_mixed[67] = 0.25 * f_interp_cd;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES1_pps_fon_mixed_af_cd(
    std::vector<double>& d2C_mixed) const {
    // DES1 mixed derivative: d2C/(dn'_a * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = -0.125 * n0_b;
    d2C_mixed[1] = 0.125 * n0_b;
    d2C_mixed[2] = -0.125 * n0_e;
    d2C_mixed[3] = 0.125 * n0_e;
    d2C_mixed[4] = 0.125 * n0_b;
    d2C_mixed[5] = -0.125 * n0_b;
    d2C_mixed[6] = 0.125 * n0_e;
    d2C_mixed[7] = -0.125 * n0_e;
    d2C_mixed[8] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[9] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[10] = 0.25 * f_interp_be;
    d2C_mixed[11] = -0.25 * f_interp_be;
    d2C_mixed[18] = -0.25 * f_interp_be;
    d2C_mixed[19] = 0.25 * f_interp_be;
    d2C_mixed[20] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[21] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[22] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[23] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[30] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[31] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[44] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[45] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[52] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[53] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[54] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[55] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[56] = 0.25 * f_interp_be;
    d2C_mixed[57] = -0.25 * f_interp_be;
    d2C_mixed[64] = -0.25 * f_interp_be;
    d2C_mixed[65] = 0.25 * f_interp_be;
    d2C_mixed[66] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[67] = -0.25 * df_dn_cd * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES1_pps_fon_mixed_be_cd(
    std::vector<double>& d2C_mixed) const {
    // DES1 mixed derivative: d2C/(dn'_b * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_f;
    d2C_mixed[1] = -0.125 * n0_f;
    d2C_mixed[2] = -0.125 * n0_f;
    d2C_mixed[3] = 0.125 * n0_f;
    d2C_mixed[4] = 0.125 * n0_a;
    d2C_mixed[5] = -0.125 * n0_a;
    d2C_mixed[6] = -0.125 * n0_a;
    d2C_mixed[7] = 0.125 * n0_a;
    d2C_mixed[8] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[9] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[10] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[11] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[18] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[19] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[20] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[21] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[22] = 0.25 * f_interp_af;
    d2C_mixed[23] = -0.25 * f_interp_af;
    d2C_mixed[30] = -0.25 * f_interp_af;
    d2C_mixed[31] = 0.25 * f_interp_af;
    d2C_mixed[44] = -0.25 * f_interp_af;
    d2C_mixed[45] = 0.25 * f_interp_af;
    d2C_mixed[52] = 0.25 * f_interp_af;
    d2C_mixed[53] = -0.25 * f_interp_af;
    d2C_mixed[54] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[55] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[56] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[57] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[64] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[65] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[66] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[67] = 0.25 * df_dn_cd * n0_a;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES2_pps_fon_mixed_af_be(
    std::vector<double>& d2C_mixed) const {
    // DES2 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = -0.125 * n0_c;
    d2C_mixed[1] = -0.125 * n0_d;
    d2C_mixed[2] = 0.125 * n0_c;
    d2C_mixed[3] = 0.125 * n0_d;
    d2C_mixed[4] = 0.125 * n0_c;
    d2C_mixed[5] = 0.125 * n0_d;
    d2C_mixed[6] = -0.125 * n0_c;
    d2C_mixed[7] = -0.125 * n0_d;
    d2C_mixed[8] = 0.25 * f_interp_cd;
    d2C_mixed[9] = -0.25 * f_interp_cd;
    d2C_mixed[10] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[11] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[18] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[19] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[20] = 0.25 * f_interp_cd;
    d2C_mixed[21] = -0.25 * f_interp_cd;
    d2C_mixed[22] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[23] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[30] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[31] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[44] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[45] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[52] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[53] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[54] = 0.25 * f_interp_cd;
    d2C_mixed[55] = -0.25 * f_interp_cd;
    d2C_mixed[56] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[57] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[64] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[65] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[66] = -0.25 * f_interp_cd;
    d2C_mixed[67] = 0.25 * f_interp_cd;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES2_pps_fon_mixed_af_cd(
    std::vector<double>& d2C_mixed) const {
    // DES2 mixed derivative: d2C/(dn'_a * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_e;
    d2C_mixed[1] = -0.125 * n0_e;
    d2C_mixed[2] = 0.125 * n0_b;
    d2C_mixed[3] = -0.125 * n0_b;
    d2C_mixed[4] = -0.125 * n0_e;
    d2C_mixed[5] = 0.125 * n0_e;
    d2C_mixed[6] = -0.125 * n0_b;
    d2C_mixed[7] = 0.125 * n0_b;
    d2C_mixed[8] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[9] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[10] = 0.25 * f_interp_be;
    d2C_mixed[11] = -0.25 * f_interp_be;
    d2C_mixed[18] = -0.25 * f_interp_be;
    d2C_mixed[19] = 0.25 * f_interp_be;
    d2C_mixed[20] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[21] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[22] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[23] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[30] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[31] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[44] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[45] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[52] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[53] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[54] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[55] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[56] = 0.25 * f_interp_be;
    d2C_mixed[57] = -0.25 * f_interp_be;
    d2C_mixed[64] = -0.25 * f_interp_be;
    d2C_mixed[65] = 0.25 * f_interp_be;
    d2C_mixed[66] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[67] = 0.25 * df_dn_cd * n0_b;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES2_pps_fon_mixed_be_cd(
    std::vector<double>& d2C_mixed) const {
    // DES2 mixed derivative: d2C/(dn'_b * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = -0.125 * n0_a;
    d2C_mixed[1] = 0.125 * n0_a;
    d2C_mixed[2] = 0.125 * n0_a;
    d2C_mixed[3] = -0.125 * n0_a;
    d2C_mixed[4] = -0.125 * n0_f;
    d2C_mixed[5] = 0.125 * n0_f;
    d2C_mixed[6] = 0.125 * n0_f;
    d2C_mixed[7] = -0.125 * n0_f;
    d2C_mixed[8] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[9] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[10] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[11] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[18] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[19] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[20] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[21] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[22] = 0.25 * f_interp_af;
    d2C_mixed[23] = -0.25 * f_interp_af;
    d2C_mixed[30] = -0.25 * f_interp_af;
    d2C_mixed[31] = 0.25 * f_interp_af;
    d2C_mixed[44] = -0.25 * f_interp_af;
    d2C_mixed[45] = 0.25 * f_interp_af;
    d2C_mixed[52] = 0.25 * f_interp_af;
    d2C_mixed[53] = -0.25 * f_interp_af;
    d2C_mixed[54] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[55] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[56] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[57] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[64] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[65] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[66] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[67] = -0.25 * df_dn_cd * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES3_pps_fon_mixed_af_be(
    std::vector<double>& d2C_mixed) const {
    // DES3 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_d;
    d2C_mixed[1] = 0.125 * n0_c;
    d2C_mixed[2] = -0.125 * n0_d;
    d2C_mixed[3] = -0.125 * n0_c;
    d2C_mixed[4] = -0.125 * n0_d;
    d2C_mixed[5] = -0.125 * n0_c;
    d2C_mixed[6] = 0.125 * n0_d;
    d2C_mixed[7] = 0.125 * n0_c;
    d2C_mixed[8] = 0.25 * f_interp_cd;
    d2C_mixed[9] = -0.25 * f_interp_cd;
    d2C_mixed[10] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[11] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[18] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[19] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[20] = 0.25 * f_interp_cd;
    d2C_mixed[21] = -0.25 * f_interp_cd;
    d2C_mixed[22] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[23] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[30] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[31] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[44] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[45] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[52] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[53] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[54] = 0.25 * f_interp_cd;
    d2C_mixed[55] = -0.25 * f_interp_cd;
    d2C_mixed[56] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[57] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[64] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[65] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[66] = -0.25 * f_interp_cd;
    d2C_mixed[67] = 0.25 * f_interp_cd;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES3_pps_fon_mixed_af_cd(
    std::vector<double>& d2C_mixed) const {
    // DES3 mixed derivative: d2C/(dn'_a * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = -0.125 * n0_b;
    d2C_mixed[1] = 0.125 * n0_b;
    d2C_mixed[2] = -0.125 * n0_e;
    d2C_mixed[3] = 0.125 * n0_e;
    d2C_mixed[4] = 0.125 * n0_b;
    d2C_mixed[5] = -0.125 * n0_b;
    d2C_mixed[6] = 0.125 * n0_e;
    d2C_mixed[7] = -0.125 * n0_e;
    d2C_mixed[8] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[9] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[10] = 0.25 * f_interp_be;
    d2C_mixed[11] = -0.25 * f_interp_be;
    d2C_mixed[18] = -0.25 * f_interp_be;
    d2C_mixed[19] = 0.25 * f_interp_be;
    d2C_mixed[20] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[21] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[22] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[23] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[30] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[31] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[44] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[45] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[52] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[53] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[54] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[55] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[56] = 0.25 * f_interp_be;
    d2C_mixed[57] = -0.25 * f_interp_be;
    d2C_mixed[64] = -0.25 * f_interp_be;
    d2C_mixed[65] = 0.25 * f_interp_be;
    d2C_mixed[66] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[67] = -0.25 * df_dn_cd * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weight_derivs_DES3_pps_fon_mixed_be_cd(
    std::vector<double>& d2C_mixed) const {
    // DES3 mixed derivative: d2C/(dn'_b * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = -0.125 * n0_a;
    d2C_mixed[1] = 0.125 * n0_a;
    d2C_mixed[2] = 0.125 * n0_a;
    d2C_mixed[3] = -0.125 * n0_a;
    d2C_mixed[4] = -0.125 * n0_f;
    d2C_mixed[5] = 0.125 * n0_f;
    d2C_mixed[6] = 0.125 * n0_f;
    d2C_mixed[7] = -0.125 * n0_f;
    d2C_mixed[8] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[9] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[10] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[11] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[18] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[19] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[20] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[21] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[22] = 0.25 * f_interp_af;
    d2C_mixed[23] = -0.25 * f_interp_af;
    d2C_mixed[30] = -0.25 * f_interp_af;
    d2C_mixed[31] = 0.25 * f_interp_af;
    d2C_mixed[44] = -0.25 * f_interp_af;
    d2C_mixed[45] = 0.25 * f_interp_af;
    d2C_mixed[52] = 0.25 * f_interp_af;
    d2C_mixed[53] = -0.25 * f_interp_af;
    d2C_mixed[54] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[55] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[56] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[57] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[64] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[65] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[66] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[67] = -0.25 * df_dn_cd * n0_f;
}

// ============================================================================
// Import SA state from SA module
// ============================================================================

void REKS66_Scheme0_Spin0_27SI::import_sa_state(const REKSActiveSpace& sa) {
    // Copy SA-owned geminal range [0, 3).
    for (int p = 0; p < 3; ++p) {
        n_geminals_[0 + p] = sa.n_geminal(p);
        m_geminals_[0 + p] = sa.m_geminal(p);
    }
    lagrangians_ = sa.get_lagrangians();
}

// ============================================================================
// SI-only Configuration Weights
// ============================================================================

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS4(std::vector<double>& C_L) const {
    // OSS4 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;

    const double f_interp_bd = f_interp(m1_b * m1_d);
    const double f_interp_ce = f_interp(m1_c * m1_e);

    C_L[22]  = 0.5 * m1_b * m1_c;
    C_L[23]  = -0.25 * m1_b * m1_c;
    C_L[52]  = 0.5 * m1_d * m1_e;
    C_L[53]  = -0.25 * m1_d * m1_e;

    C_L[si_base_ + 64] = +0.25 * f_interp_ce * m1_b;
    C_L[si_base_ + 65] = -0.25 * f_interp_ce * m1_b;
    C_L[si_base_ + 72] = -0.25 * f_interp_ce * m1_b;
    C_L[si_base_ + 74] = +0.25 * f_interp_ce * m1_b;

    C_L[si_base_ + 89] = 0.5 * m1_b * m1_e;
    C_L[si_base_ + 90] = -0.25 * m1_b * m1_e;

    C_L[si_base_ + 94] = +0.25 * f_interp_bd * m1_c;
    C_L[si_base_ + 97] = -0.25 * f_interp_bd * m1_c;

    C_L[si_base_ + 128] = +0.25 * f_interp_bd * m1_e;
    C_L[si_base_ + 130] = -0.25 * f_interp_bd * m1_e;

    C_L[si_base_ + 136] = -0.25 * f_interp_bd * m1_c;
    C_L[si_base_ + 140] = +0.25 * f_interp_bd * m1_c;

    C_L[si_base_ + 182] = -0.25 * f_interp_bd * m1_e;
    C_L[si_base_ + 186] = +0.25 * f_interp_bd * m1_e;

    C_L[si_base_ + 192] = 0.5 * m1_c * m1_d;
    C_L[si_base_ + 193] = -0.25 * m1_c * m1_d;

    C_L[si_base_ + 207] = +0.25 * f_interp_ce * m1_d;
    C_L[si_base_ + 208] = -0.25 * f_interp_ce * m1_d;
    C_L[si_base_ + 213] = -0.25 * f_interp_ce * m1_d;
    C_L[si_base_ + 215] = +0.25 * f_interp_ce * m1_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS5(std::vector<double>& C_L) const {
    // OSS5 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_c = m_geminals_[5].fon_p;
    const double m1_e = m_geminals_[5].fon_q;

    const double f_interp_af = f_interp(m1_a * m1_f);
    const double f_interp_ce = f_interp(m1_c * m1_e);

    C_L[13]  = -0.25 * f_interp_ce * m1_a;
    C_L[14]  = +0.25 * f_interp_ce * m1_a;
    C_L[17]  = +0.25 * f_interp_ce * m1_a;

    C_L[59]  = +0.25 * f_interp_ce * m1_f;
    C_L[60]  = -0.25 * f_interp_ce * m1_f;
    C_L[63]  = +0.25 * f_interp_ce * m1_f;

    C_L[si_base_ + 4] = 0.5 * m1_a * m1_c;
    C_L[si_base_ + 5] = -0.25 * m1_a * m1_c;

    C_L[si_base_ + 16] = -0.25 * f_interp_ce * m1_a;

    C_L[si_base_ + 25] = -0.25 * m1_a * m1_e;
    C_L[si_base_ + 30] = 0.5 * m1_a * m1_e;

    C_L[si_base_ + 97] = -0.25 * f_interp_af * m1_c;
    C_L[si_base_ + 98] = +0.25 * f_interp_af * m1_c;

    C_L[si_base_ + 130] = -0.25 * f_interp_af * m1_e;
    C_L[si_base_ + 131] = +0.25 * f_interp_af * m1_e;

    C_L[si_base_ + 136] = -0.25 * f_interp_af * m1_c;
    C_L[si_base_ + 137] = +0.25 * f_interp_af * m1_c;

    C_L[si_base_ + 182] = -0.25 * f_interp_af * m1_e;
    C_L[si_base_ + 183] = +0.25 * f_interp_af * m1_e;

    C_L[si_base_ + 251] = -0.25 * m1_c * m1_f;
    C_L[si_base_ + 257] = 0.5 * m1_c * m1_f;

    C_L[si_base_ + 274] = -0.25 * f_interp_ce * m1_f;

    C_L[si_base_ + 277] = -0.25 * m1_e * m1_f;
    C_L[si_base_ + 278] = 0.5 * m1_e * m1_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS6(std::vector<double>& C_L) const {
    // OSS6 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[3].fon_p;
    const double m1_f = m_geminals_[3].fon_q;
    const double m1_b = m_geminals_[4].fon_p;
    const double m1_d = m_geminals_[4].fon_q;

    const double f_interp_af = f_interp(m1_a * m1_f);
    const double f_interp_bd = f_interp(m1_b * m1_d);

    C_L[12]  = +0.25 * f_interp_bd * m1_a;
    C_L[13]  = -0.25 * f_interp_bd * m1_a;
    C_L[16]  = +0.25 * f_interp_bd * m1_a;

    C_L[58]  = +0.25 * f_interp_bd * m1_f;
    C_L[60]  = -0.25 * f_interp_bd * m1_f;
    C_L[61]  = +0.25 * f_interp_bd * m1_f;

    C_L[si_base_] = 0.5 * m1_a * m1_b;
    C_L[si_base_ + 1] = -0.25 * m1_a * m1_b;

    C_L[si_base_ + 16] = -0.25 * f_interp_bd * m1_a;

    C_L[si_base_ + 40] = 0.5 * m1_a * m1_d;
    C_L[si_base_ + 41] = -0.25 * m1_a * m1_d;

    C_L[si_base_ + 65] = -0.25 * f_interp_af * m1_b;
    C_L[si_base_ + 66] = +0.25 * f_interp_af * m1_b;
    C_L[si_base_ + 72] = -0.25 * f_interp_af * m1_b;
    C_L[si_base_ + 73] = +0.25 * f_interp_af * m1_b;

    C_L[si_base_ + 208] = -0.25 * f_interp_af * m1_d;
    C_L[si_base_ + 209] = +0.25 * f_interp_af * m1_d;
    C_L[si_base_ + 213] = -0.25 * f_interp_af * m1_d;
    C_L[si_base_ + 214] = +0.25 * f_interp_af * m1_d;

    C_L[si_base_ + 241] = -0.25 * m1_b * m1_f;
    C_L[si_base_ + 242] = 0.5 * m1_b * m1_f;

    C_L[si_base_ + 274] = -0.25 * f_interp_bd * m1_f;

    C_L[si_base_ + 281] = -0.25 * m1_d * m1_f;
    C_L[si_base_ + 282] = 0.5 * m1_d * m1_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS7(std::vector<double>& C_L) const {
    // OSS7 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;

    const double f_interp_bf = f_interp(m2_b * m2_f);
    const double f_interp_cd = f_interp(m2_c * m2_d);

    C_L[33]  = -0.25 * f_interp_bf * m2_c;
    C_L[34]  = +0.25 * f_interp_bf * m2_c;

    C_L[36]  = -0.25 * f_interp_bf * m2_d;
    C_L[37]  = +0.25 * f_interp_bf * m2_d;

    C_L[40]  = +0.25 * f_interp_bf * m2_c;

    C_L[43]  = +0.25 * f_interp_bf * m2_d;

    C_L[si_base_ + 59] = 0.5 * m2_b * m2_c;
    C_L[si_base_ + 60] = -0.25 * m2_b * m2_c;

    C_L[si_base_ + 61] = +0.25 * f_interp_cd * m2_b;
    C_L[si_base_ + 62] = -0.25 * f_interp_cd * m2_b;
    C_L[si_base_ + 67] = -0.25 * f_interp_cd * m2_b;
    C_L[si_base_ + 69] = +0.25 * f_interp_cd * m2_b;

    C_L[si_base_ + 76] = 0.5 * m2_b * m2_d;
    C_L[si_base_ + 77] = -0.25 * m2_b * m2_d;

    C_L[si_base_ + 142] = -0.25 * f_interp_bf * m2_c;

    C_L[si_base_ + 181] = -0.25 * f_interp_bf * m2_d;

    C_L[si_base_ + 205] = -0.25 * m2_c * m2_f;
    C_L[si_base_ + 206] = 0.5 * m2_c * m2_f;

    C_L[si_base_ + 210] = +0.25 * f_interp_cd * m2_f;
    C_L[si_base_ + 212] = -0.25 * f_interp_cd * m2_f;
    C_L[si_base_ + 218] = -0.25 * f_interp_cd * m2_f;
    C_L[si_base_ + 221] = +0.25 * f_interp_cd * m2_f;

    C_L[si_base_ + 222] = -0.25 * m2_d * m2_f;
    C_L[si_base_ + 223] = 0.5 * m2_d * m2_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS8(std::vector<double>& C_L) const {
    // OSS8 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_c = m_geminals_[8].fon_p;
    const double m2_d = m_geminals_[8].fon_q;

    const double f_interp_ae = f_interp(m2_a * m2_e);
    const double f_interp_cd = f_interp(m2_c * m2_d);

    C_L[32]  = +0.25 * f_interp_ae * m2_c;
    C_L[33]  = -0.25 * f_interp_ae * m2_c;

    C_L[35]  = +0.25 * f_interp_ae * m2_d;
    C_L[36]  = -0.25 * f_interp_ae * m2_d;

    C_L[39]  = +0.25 * f_interp_ae * m2_c;

    C_L[42]  = +0.25 * f_interp_ae * m2_d;

    C_L[si_base_ + 6] = 0.5 * m2_a * m2_c;
    C_L[si_base_ + 7] = -0.25 * m2_a * m2_c;

    C_L[si_base_ + 8] = +0.25 * f_interp_cd * m2_a;
    C_L[si_base_ + 9] = -0.25 * f_interp_cd * m2_a;
    C_L[si_base_ + 14] = -0.25 * f_interp_cd * m2_a;
    C_L[si_base_ + 17] = +0.25 * f_interp_cd * m2_a;

    C_L[si_base_ + 23] = 0.5 * m2_a * m2_d;
    C_L[si_base_ + 24] = -0.25 * m2_a * m2_d;

    C_L[si_base_ + 142] = -0.25 * f_interp_ae * m2_c;

    C_L[si_base_ + 181] = -0.25 * f_interp_ae * m2_d;

    C_L[si_base_ + 258] = 0.5 * m2_c * m2_e;
    C_L[si_base_ + 259] = -0.25 * m2_c * m2_e;

    C_L[si_base_ + 263] = +0.25 * f_interp_cd * m2_e;
    C_L[si_base_ + 264] = -0.25 * f_interp_cd * m2_e;
    C_L[si_base_ + 270] = -0.25 * f_interp_cd * m2_e;
    C_L[si_base_ + 272] = +0.25 * f_interp_cd * m2_e;

    C_L[si_base_ + 275] = 0.5 * m2_d * m2_e;
    C_L[si_base_ + 276] = -0.25 * m2_d * m2_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS9(std::vector<double>& C_L) const {
    // OSS9 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m2_a = m_geminals_[6].fon_p;
    const double m2_e = m_geminals_[6].fon_q;
    const double m2_b = m_geminals_[7].fon_p;
    const double m2_f = m_geminals_[7].fon_q;

    const double f_interp_ae = f_interp(m2_a * m2_e);
    const double f_interp_bf = f_interp(m2_b * m2_f);

    C_L[8]   = 0.5 * m2_a * m2_b;
    C_L[9]   = -0.25 * m2_a * m2_b;
    C_L[66]  = -0.25 * m2_e * m2_f;
    C_L[67]  = 0.5 * m2_e * m2_f;

    C_L[si_base_ + 9] = -0.25 * f_interp_bf * m2_a;
    C_L[si_base_ + 10] = +0.25 * f_interp_bf * m2_a;
    C_L[si_base_ + 14] = -0.25 * f_interp_bf * m2_a;
    C_L[si_base_ + 15] = +0.25 * f_interp_bf * m2_a;

    C_L[si_base_ + 47] = -0.25 * m2_a * m2_f;
    C_L[si_base_ + 52] = 0.5 * m2_a * m2_f;

    C_L[si_base_ + 62] = -0.25 * f_interp_ae * m2_b;
    C_L[si_base_ + 63] = +0.25 * f_interp_ae * m2_b;
    C_L[si_base_ + 67] = -0.25 * f_interp_ae * m2_b;
    C_L[si_base_ + 68] = +0.25 * f_interp_ae * m2_b;

    C_L[si_base_ + 211] = +0.25 * f_interp_ae * m2_f;
    C_L[si_base_ + 212] = -0.25 * f_interp_ae * m2_f;
    C_L[si_base_ + 217] = +0.25 * f_interp_ae * m2_f;
    C_L[si_base_ + 218] = -0.25 * f_interp_ae * m2_f;

    C_L[si_base_ + 230] = -0.25 * m2_b * m2_e;
    C_L[si_base_ + 234] = 0.5 * m2_b * m2_e;

    C_L[si_base_ + 264] = -0.25 * f_interp_bf * m2_e;
    C_L[si_base_ + 265] = +0.25 * f_interp_bf * m2_e;
    C_L[si_base_ + 270] = -0.25 * f_interp_bf * m2_e;
    C_L[si_base_ + 271] = +0.25 * f_interp_bf * m2_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS10(std::vector<double>& C_L) const {
    // OSS10 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;

    const double f_interp_bd = f_interp(m3_b * m3_d);
    const double f_interp_cf = f_interp(m3_c * m3_f);

    C_L[si_base_ + 59] = 0.5 * m3_b * m3_c;
    C_L[si_base_ + 60] = -0.25 * m3_b * m3_c;

    C_L[si_base_ + 65] = -0.25 * f_interp_cf * m3_b;
    C_L[si_base_ + 66] = +0.25 * f_interp_cf * m3_b;
    C_L[si_base_ + 74] = +0.25 * f_interp_cf * m3_b;
    C_L[si_base_ + 75] = -0.25 * f_interp_cf * m3_b;

    C_L[si_base_ + 91] = -0.25 * m3_b * m3_f;
    C_L[si_base_ + 92] = 0.5 * m3_b * m3_f;

    C_L[si_base_ + 93] = +0.25 * f_interp_bd * m3_c;
    C_L[si_base_ + 95] = -0.25 * f_interp_bd * m3_c;

    C_L[si_base_ + 129] = +0.25 * f_interp_bd * m3_f;
    C_L[si_base_ + 133] = -0.25 * f_interp_bd * m3_f;

    C_L[si_base_ + 134] = -0.25 * f_interp_bd * m3_c;
    C_L[si_base_ + 138] = +0.25 * f_interp_bd * m3_c;

    C_L[si_base_ + 185] = -0.25 * f_interp_bd * m3_f;
    C_L[si_base_ + 189] = +0.25 * f_interp_bd * m3_f;

    C_L[si_base_ + 190] = 0.5 * m3_c * m3_d;
    C_L[si_base_ + 191] = -0.25 * m3_c * m3_d;

    C_L[si_base_ + 208] = -0.25 * f_interp_cf * m3_d;
    C_L[si_base_ + 209] = +0.25 * f_interp_cf * m3_d;
    C_L[si_base_ + 215] = +0.25 * f_interp_cf * m3_d;
    C_L[si_base_ + 216] = -0.25 * f_interp_cf * m3_d;

    C_L[si_base_ + 222] = -0.25 * m3_d * m3_f;
    C_L[si_base_ + 223] = 0.5 * m3_d * m3_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS11(std::vector<double>& C_L) const {
    // OSS11 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_c = m_geminals_[11].fon_p;
    const double m3_f = m_geminals_[11].fon_q;

    const double f_interp_ae = f_interp(m3_a * m3_e);
    const double f_interp_cf = f_interp(m3_c * m3_f);

    C_L[si_base_ + 4] = 0.5 * m3_a * m3_c;
    C_L[si_base_ + 5] = -0.25 * m3_a * m3_c;

    C_L[si_base_ + 9] = -0.25 * f_interp_cf * m3_a;
    C_L[si_base_ + 10] = +0.25 * f_interp_cf * m3_a;
    C_L[si_base_ + 17] = +0.25 * f_interp_cf * m3_a;
    C_L[si_base_ + 18] = -0.25 * f_interp_cf * m3_a;

    C_L[si_base_ + 29] = -0.25 * m3_a * m3_f;
    C_L[si_base_ + 35] = 0.5 * m3_a * m3_f;

    C_L[si_base_ + 95] = -0.25 * f_interp_ae * m3_c;
    C_L[si_base_ + 96] = +0.25 * f_interp_ae * m3_c;

    C_L[si_base_ + 132] = +0.25 * f_interp_ae * m3_f;
    C_L[si_base_ + 133] = -0.25 * f_interp_ae * m3_f;

    C_L[si_base_ + 134] = -0.25 * f_interp_ae * m3_c;
    C_L[si_base_ + 135] = +0.25 * f_interp_ae * m3_c;

    C_L[si_base_ + 184] = +0.25 * f_interp_ae * m3_f;
    C_L[si_base_ + 185] = -0.25 * f_interp_ae * m3_f;

    C_L[si_base_ + 247] = -0.25 * m3_c * m3_e;
    C_L[si_base_ + 252] = 0.5 * m3_c * m3_e;

    C_L[si_base_ + 264] = -0.25 * f_interp_cf * m3_e;
    C_L[si_base_ + 265] = +0.25 * f_interp_cf * m3_e;
    C_L[si_base_ + 272] = +0.25 * f_interp_cf * m3_e;
    C_L[si_base_ + 273] = -0.25 * f_interp_cf * m3_e;

    C_L[si_base_ + 277] = -0.25 * m3_e * m3_f;
    C_L[si_base_ + 278] = 0.5 * m3_e * m3_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS12(std::vector<double>& C_L) const {
    // OSS12 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m3_a = m_geminals_[9].fon_p;
    const double m3_e = m_geminals_[9].fon_q;
    const double m3_b = m_geminals_[10].fon_p;
    const double m3_d = m_geminals_[10].fon_q;

    const double f_interp_ae = f_interp(m3_a * m3_e);
    const double f_interp_bd = f_interp(m3_b * m3_d);

    C_L[si_base_ + 2] = 0.5 * m3_a * m3_b;
    C_L[si_base_ + 3] = -0.25 * m3_a * m3_b;

    C_L[si_base_ + 8] = +0.25 * f_interp_bd * m3_a;
    C_L[si_base_ + 9] = -0.25 * f_interp_bd * m3_a;
    C_L[si_base_ + 15] = +0.25 * f_interp_bd * m3_a;
    C_L[si_base_ + 18] = -0.25 * f_interp_bd * m3_a;

    C_L[si_base_ + 42] = 0.5 * m3_a * m3_d;
    C_L[si_base_ + 43] = -0.25 * m3_a * m3_d;

    C_L[si_base_ + 64] = +0.25 * f_interp_ae * m3_b;
    C_L[si_base_ + 65] = -0.25 * f_interp_ae * m3_b;
    C_L[si_base_ + 73] = +0.25 * f_interp_ae * m3_b;
    C_L[si_base_ + 75] = -0.25 * f_interp_ae * m3_b;

    C_L[si_base_ + 207] = +0.25 * f_interp_ae * m3_d;
    C_L[si_base_ + 208] = -0.25 * f_interp_ae * m3_d;
    C_L[si_base_ + 214] = +0.25 * f_interp_ae * m3_d;
    C_L[si_base_ + 216] = -0.25 * f_interp_ae * m3_d;

    C_L[si_base_ + 239] = 0.5 * m3_b * m3_e;
    C_L[si_base_ + 240] = -0.25 * m3_b * m3_e;

    C_L[si_base_ + 263] = +0.25 * f_interp_bd * m3_e;
    C_L[si_base_ + 264] = -0.25 * f_interp_bd * m3_e;
    C_L[si_base_ + 271] = +0.25 * f_interp_bd * m3_e;
    C_L[si_base_ + 273] = -0.25 * f_interp_bd * m3_e;

    C_L[si_base_ + 279] = 0.5 * m3_d * m3_e;
    C_L[si_base_ + 280] = -0.25 * m3_d * m3_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS13(std::vector<double>& C_L) const {
    // OSS13 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;

    const double f_interp_bf = f_interp(m4_b * m4_f);
    const double f_interp_ce = f_interp(m4_c * m4_e);

    C_L[si_base_ + 57] = 0.5 * m4_b * m4_c;
    C_L[si_base_ + 58] = -0.25 * m4_b * m4_c;

    C_L[si_base_ + 62] = -0.25 * f_interp_ce * m4_b;
    C_L[si_base_ + 63] = +0.25 * f_interp_ce * m4_b;
    C_L[si_base_ + 69] = +0.25 * f_interp_ce * m4_b;
    C_L[si_base_ + 70] = -0.25 * f_interp_ce * m4_b;

    C_L[si_base_ + 78] = -0.25 * m4_b * m4_e;
    C_L[si_base_ + 83] = 0.5 * m4_b * m4_e;

    C_L[si_base_ + 97] = -0.25 * f_interp_bf * m4_c;
    C_L[si_base_ + 98] = +0.25 * f_interp_bf * m4_c;

    C_L[si_base_ + 130] = -0.25 * f_interp_bf * m4_e;
    C_L[si_base_ + 131] = +0.25 * f_interp_bf * m4_e;

    C_L[si_base_ + 140] = +0.25 * f_interp_bf * m4_c;
    C_L[si_base_ + 141] = -0.25 * f_interp_bf * m4_c;

    C_L[si_base_ + 186] = +0.25 * f_interp_bf * m4_e;
    C_L[si_base_ + 187] = -0.25 * f_interp_bf * m4_e;

    C_L[si_base_ + 198] = -0.25 * m4_c * m4_f;
    C_L[si_base_ + 204] = 0.5 * m4_c * m4_f;

    C_L[si_base_ + 211] = +0.25 * f_interp_ce * m4_f;
    C_L[si_base_ + 212] = -0.25 * f_interp_ce * m4_f;
    C_L[si_base_ + 220] = -0.25 * f_interp_ce * m4_f;
    C_L[si_base_ + 221] = +0.25 * f_interp_ce * m4_f;

    C_L[si_base_ + 224] = -0.25 * m4_e * m4_f;
    C_L[si_base_ + 225] = 0.5 * m4_e * m4_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS14(std::vector<double>& C_L) const {
    // OSS14 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_c = m_geminals_[14].fon_p;
    const double m4_e = m_geminals_[14].fon_q;

    const double f_interp_ad = f_interp(m4_a * m4_d);
    const double f_interp_ce = f_interp(m4_c * m4_e);

    C_L[si_base_ + 6] = 0.5 * m4_a * m4_c;
    C_L[si_base_ + 7] = -0.25 * m4_a * m4_c;

    C_L[si_base_ + 11] = +0.25 * f_interp_ce * m4_a;
    C_L[si_base_ + 12] = -0.25 * f_interp_ce * m4_a;
    C_L[si_base_ + 19] = -0.25 * f_interp_ce * m4_a;
    C_L[si_base_ + 21] = +0.25 * f_interp_ce * m4_a;

    C_L[si_base_ + 36] = 0.5 * m4_a * m4_e;
    C_L[si_base_ + 37] = -0.25 * m4_a * m4_e;

    C_L[si_base_ + 94] = +0.25 * f_interp_ad * m4_c;
    C_L[si_base_ + 97] = -0.25 * f_interp_ad * m4_c;

    C_L[si_base_ + 128] = +0.25 * f_interp_ad * m4_e;
    C_L[si_base_ + 130] = -0.25 * f_interp_ad * m4_e;

    C_L[si_base_ + 137] = +0.25 * f_interp_ad * m4_c;
    C_L[si_base_ + 141] = -0.25 * f_interp_ad * m4_c;

    C_L[si_base_ + 183] = +0.25 * f_interp_ad * m4_e;
    C_L[si_base_ + 187] = -0.25 * f_interp_ad * m4_e;

    C_L[si_base_ + 245] = 0.5 * m4_c * m4_d;
    C_L[si_base_ + 246] = -0.25 * m4_c * m4_d;

    C_L[si_base_ + 260] = +0.25 * f_interp_ce * m4_d;
    C_L[si_base_ + 261] = -0.25 * f_interp_ce * m4_d;
    C_L[si_base_ + 266] = -0.25 * f_interp_ce * m4_d;
    C_L[si_base_ + 268] = +0.25 * f_interp_ce * m4_d;

    C_L[si_base_ + 275] = 0.5 * m4_d * m4_e;
    C_L[si_base_ + 276] = -0.25 * m4_d * m4_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS15(std::vector<double>& C_L) const {
    // OSS15 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m4_a = m_geminals_[12].fon_p;
    const double m4_d = m_geminals_[12].fon_q;
    const double m4_b = m_geminals_[13].fon_p;
    const double m4_f = m_geminals_[13].fon_q;

    const double f_interp_ad = f_interp(m4_a * m4_d);
    const double f_interp_bf = f_interp(m4_b * m4_f);

    C_L[si_base_] = 0.5 * m4_a * m4_b;
    C_L[si_base_ + 1] = -0.25 * m4_a * m4_b;

    C_L[si_base_ + 12] = -0.25 * f_interp_bf * m4_a;
    C_L[si_base_ + 13] = +0.25 * f_interp_bf * m4_a;
    C_L[si_base_ + 19] = -0.25 * f_interp_bf * m4_a;
    C_L[si_base_ + 20] = +0.25 * f_interp_bf * m4_a;

    C_L[si_base_ + 55] = -0.25 * m4_a * m4_f;
    C_L[si_base_ + 56] = 0.5 * m4_a * m4_f;

    C_L[si_base_ + 61] = +0.25 * f_interp_ad * m4_b;
    C_L[si_base_ + 62] = -0.25 * f_interp_ad * m4_b;
    C_L[si_base_ + 68] = +0.25 * f_interp_ad * m4_b;
    C_L[si_base_ + 70] = -0.25 * f_interp_ad * m4_b;

    C_L[si_base_ + 210] = +0.25 * f_interp_ad * m4_f;
    C_L[si_base_ + 212] = -0.25 * f_interp_ad * m4_f;
    C_L[si_base_ + 217] = +0.25 * f_interp_ad * m4_f;
    C_L[si_base_ + 220] = -0.25 * f_interp_ad * m4_f;

    C_L[si_base_ + 226] = 0.5 * m4_b * m4_d;
    C_L[si_base_ + 227] = -0.25 * m4_b * m4_d;

    C_L[si_base_ + 261] = -0.25 * f_interp_bf * m4_d;
    C_L[si_base_ + 262] = +0.25 * f_interp_bf * m4_d;
    C_L[si_base_ + 266] = -0.25 * f_interp_bf * m4_d;
    C_L[si_base_ + 267] = +0.25 * f_interp_bf * m4_d;

    C_L[si_base_ + 281] = -0.25 * m4_d * m4_f;
    C_L[si_base_ + 282] = 0.5 * m4_d * m4_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS16(std::vector<double>& C_L) const {
    // OSS16 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;

    const double f_interp_be = f_interp(m5_b * m5_e);
    const double f_interp_cf = f_interp(m5_c * m5_f);

    C_L[25]  = -0.25 * f_interp_cf * m5_b;
    C_L[26]  = +0.25 * f_interp_cf * m5_b;
    C_L[29]  = +0.25 * f_interp_cf * m5_b;

    C_L[47]  = -0.25 * f_interp_cf * m5_e;
    C_L[48]  = +0.25 * f_interp_cf * m5_e;
    C_L[51]  = +0.25 * f_interp_cf * m5_e;

    C_L[si_base_ + 57] = 0.5 * m5_b * m5_c;
    C_L[si_base_ + 58] = -0.25 * m5_b * m5_c;

    C_L[si_base_ + 71] = -0.25 * f_interp_cf * m5_b;

    C_L[si_base_ + 82] = -0.25 * m5_b * m5_f;
    C_L[si_base_ + 88] = 0.5 * m5_b * m5_f;

    C_L[si_base_ + 95] = -0.25 * f_interp_be * m5_c;
    C_L[si_base_ + 96] = +0.25 * f_interp_be * m5_c;

    C_L[si_base_ + 132] = +0.25 * f_interp_be * m5_f;
    C_L[si_base_ + 133] = -0.25 * f_interp_be * m5_f;

    C_L[si_base_ + 138] = +0.25 * f_interp_be * m5_c;
    C_L[si_base_ + 139] = -0.25 * f_interp_be * m5_c;

    C_L[si_base_ + 188] = -0.25 * f_interp_be * m5_f;
    C_L[si_base_ + 189] = +0.25 * f_interp_be * m5_f;

    C_L[si_base_ + 194] = -0.25 * m5_c * m5_e;
    C_L[si_base_ + 199] = 0.5 * m5_c * m5_e;

    C_L[si_base_ + 219] = -0.25 * f_interp_cf * m5_e;

    C_L[si_base_ + 224] = -0.25 * m5_e * m5_f;
    C_L[si_base_ + 225] = 0.5 * m5_e * m5_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS17(std::vector<double>& C_L) const {
    // OSS17 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_c = m_geminals_[17].fon_p;
    const double m5_f = m_geminals_[17].fon_q;

    const double f_interp_ad = f_interp(m5_a * m5_d);
    const double f_interp_cf = f_interp(m5_c * m5_f);

    C_L[10]  = 0.5 * m5_a * m5_c;
    C_L[11]  = -0.25 * m5_a * m5_c;
    C_L[64]  = -0.25 * m5_d * m5_f;
    C_L[65]  = 0.5 * m5_d * m5_f;

    C_L[si_base_ + 12] = -0.25 * f_interp_cf * m5_a;
    C_L[si_base_ + 13] = +0.25 * f_interp_cf * m5_a;
    C_L[si_base_ + 21] = +0.25 * f_interp_cf * m5_a;
    C_L[si_base_ + 22] = -0.25 * f_interp_cf * m5_a;

    C_L[si_base_ + 38] = -0.25 * m5_a * m5_f;
    C_L[si_base_ + 39] = 0.5 * m5_a * m5_f;

    C_L[si_base_ + 93] = +0.25 * f_interp_ad * m5_c;
    C_L[si_base_ + 95] = -0.25 * f_interp_ad * m5_c;

    C_L[si_base_ + 129] = +0.25 * f_interp_ad * m5_f;
    C_L[si_base_ + 133] = -0.25 * f_interp_ad * m5_f;

    C_L[si_base_ + 135] = +0.25 * f_interp_ad * m5_c;
    C_L[si_base_ + 139] = -0.25 * f_interp_ad * m5_c;

    C_L[si_base_ + 184] = +0.25 * f_interp_ad * m5_f;
    C_L[si_base_ + 188] = -0.25 * f_interp_ad * m5_f;

    C_L[si_base_ + 243] = 0.5 * m5_c * m5_d;
    C_L[si_base_ + 244] = -0.25 * m5_c * m5_d;

    C_L[si_base_ + 261] = -0.25 * f_interp_cf * m5_d;
    C_L[si_base_ + 262] = +0.25 * f_interp_cf * m5_d;
    C_L[si_base_ + 268] = +0.25 * f_interp_cf * m5_d;
    C_L[si_base_ + 269] = -0.25 * f_interp_cf * m5_d;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_OSS18(std::vector<double>& C_L) const {
    // OSS18 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m5_a = m_geminals_[15].fon_p;
    const double m5_d = m_geminals_[15].fon_q;
    const double m5_b = m_geminals_[16].fon_p;
    const double m5_e = m_geminals_[16].fon_q;

    const double f_interp_ad = f_interp(m5_a * m5_d);
    const double f_interp_be = f_interp(m5_b * m5_e);

    C_L[24]  = +0.25 * f_interp_ad * m5_b;
    C_L[25]  = -0.25 * f_interp_ad * m5_b;
    C_L[28]  = +0.25 * f_interp_ad * m5_b;

    C_L[46]  = +0.25 * f_interp_ad * m5_e;
    C_L[47]  = -0.25 * f_interp_ad * m5_e;
    C_L[50]  = +0.25 * f_interp_ad * m5_e;

    C_L[si_base_ + 2] = 0.5 * m5_a * m5_b;
    C_L[si_base_ + 3] = -0.25 * m5_a * m5_b;

    C_L[si_base_ + 11] = +0.25 * f_interp_be * m5_a;
    C_L[si_base_ + 12] = -0.25 * f_interp_be * m5_a;
    C_L[si_base_ + 20] = +0.25 * f_interp_be * m5_a;
    C_L[si_base_ + 22] = -0.25 * f_interp_be * m5_a;

    C_L[si_base_ + 53] = 0.5 * m5_a * m5_e;
    C_L[si_base_ + 54] = -0.25 * m5_a * m5_e;

    C_L[si_base_ + 71] = -0.25 * f_interp_ad * m5_b;

    C_L[si_base_ + 219] = -0.25 * f_interp_ad * m5_e;

    C_L[si_base_ + 228] = 0.5 * m5_b * m5_d;
    C_L[si_base_ + 229] = -0.25 * m5_b * m5_d;

    C_L[si_base_ + 260] = +0.25 * f_interp_be * m5_d;
    C_L[si_base_ + 261] = -0.25 * f_interp_be * m5_d;
    C_L[si_base_ + 267] = +0.25 * f_interp_be * m5_d;
    C_L[si_base_ + 269] = -0.25 * f_interp_be * m5_d;

    C_L[si_base_ + 279] = 0.5 * m5_d * m5_e;
    C_L[si_base_ + 280] = -0.25 * m5_d * m5_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0]  = 0.125 * n0_b * n0_c * n0_f;
    C_L[1]  = 0.125 * n0_b * n0_d * n0_f;
    C_L[2]  = 0.125 * n0_c * n0_e * n0_f;
    C_L[3]  = 0.125 * n0_d * n0_e * n0_f;
    C_L[4]  = 0.125 * n0_a * n0_b * n0_c;
    C_L[5]  = 0.125 * n0_a * n0_b * n0_d;
    C_L[6]  = 0.125 * n0_a * n0_c * n0_e;
    C_L[7]  = 0.125 * n0_a * n0_d * n0_e;

    C_L[8]  = -0.25 * f_interp_cd * n0_b * n0_f;
    C_L[9]  = +0.25 * f_interp_cd * n0_b * n0_f;

    C_L[10] = -0.25 * f_interp_be * n0_c * n0_f;
    C_L[11] = +0.25 * f_interp_be * n0_c * n0_f;

    C_L[18] = -0.25 * f_interp_be * n0_d * n0_f;
    C_L[19] = +0.25 * f_interp_be * n0_d * n0_f;

    C_L[20] = +0.25 * f_interp_cd * n0_e * n0_f;
    C_L[21] = -0.25 * f_interp_cd * n0_e * n0_f;

    C_L[22] = +0.25 * f_interp_af * n0_b * n0_c;
    C_L[23] = -0.25 * f_interp_af * n0_b * n0_c;

    C_L[30] = +0.25 * f_interp_af * n0_b * n0_d;
    C_L[31] = -0.25 * f_interp_af * n0_b * n0_d;

    C_L[44] = +0.25 * f_interp_af * n0_c * n0_e;
    C_L[45] = -0.25 * f_interp_af * n0_c * n0_e;

    C_L[52] = +0.25 * f_interp_af * n0_d * n0_e;
    C_L[53] = -0.25 * f_interp_af * n0_d * n0_e;

    C_L[54] = +0.25 * f_interp_cd * n0_a * n0_b;
    C_L[55] = -0.25 * f_interp_cd * n0_a * n0_b;

    C_L[56] = +0.25 * f_interp_be * n0_a * n0_c;
    C_L[57] = -0.25 * f_interp_be * n0_a * n0_c;

    C_L[64] = +0.25 * f_interp_be * n0_a * n0_d;
    C_L[65] = -0.25 * f_interp_be * n0_a * n0_d;

    C_L[66] = +0.25 * f_interp_cd * n0_a * n0_e;
    C_L[67] = -0.25 * f_interp_cd * n0_a * n0_e;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_DES2(std::vector<double>& C_L) const {
    // DES2 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0]  = 0.125 * n0_a * n0_c * n0_e;
    C_L[1]  = 0.125 * n0_a * n0_d * n0_e;
    C_L[2]  = 0.125 * n0_a * n0_b * n0_c;
    C_L[3]  = 0.125 * n0_a * n0_b * n0_d;
    C_L[4]  = 0.125 * n0_c * n0_e * n0_f;
    C_L[5]  = 0.125 * n0_d * n0_e * n0_f;
    C_L[6]  = 0.125 * n0_b * n0_c * n0_f;
    C_L[7]  = 0.125 * n0_b * n0_d * n0_f;

    C_L[8]  = -0.25 * f_interp_cd * n0_a * n0_e;
    C_L[9]  = +0.25 * f_interp_cd * n0_a * n0_e;

    C_L[10] = +0.25 * f_interp_be * n0_a * n0_c;
    C_L[11] = -0.25 * f_interp_be * n0_a * n0_c;

    C_L[18] = +0.25 * f_interp_be * n0_a * n0_d;
    C_L[19] = -0.25 * f_interp_be * n0_a * n0_d;

    C_L[20] = +0.25 * f_interp_cd * n0_a * n0_b;
    C_L[21] = -0.25 * f_interp_cd * n0_a * n0_b;

    C_L[22] = -0.25 * f_interp_af * n0_c * n0_e;
    C_L[23] = +0.25 * f_interp_af * n0_c * n0_e;

    C_L[30] = -0.25 * f_interp_af * n0_d * n0_e;
    C_L[31] = +0.25 * f_interp_af * n0_d * n0_e;

    C_L[44] = -0.25 * f_interp_af * n0_b * n0_c;
    C_L[45] = +0.25 * f_interp_af * n0_b * n0_c;

    C_L[52] = -0.25 * f_interp_af * n0_b * n0_d;
    C_L[53] = +0.25 * f_interp_af * n0_b * n0_d;

    C_L[54] = +0.25 * f_interp_cd * n0_e * n0_f;
    C_L[55] = -0.25 * f_interp_cd * n0_e * n0_f;

    C_L[56] = -0.25 * f_interp_be * n0_c * n0_f;
    C_L[57] = +0.25 * f_interp_be * n0_c * n0_f;

    C_L[64] = -0.25 * f_interp_be * n0_d * n0_f;
    C_L[65] = +0.25 * f_interp_be * n0_d * n0_f;

    C_L[66] = +0.25 * f_interp_cd * n0_b * n0_f;
    C_L[67] = -0.25 * f_interp_cd * n0_b * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_DES3(std::vector<double>& C_L) const {
    // DES3 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0]  = 0.125 * n0_a * n0_b * n0_d;
    C_L[1]  = 0.125 * n0_a * n0_b * n0_c;
    C_L[2]  = 0.125 * n0_a * n0_d * n0_e;
    C_L[3]  = 0.125 * n0_a * n0_c * n0_e;
    C_L[4]  = 0.125 * n0_b * n0_d * n0_f;
    C_L[5]  = 0.125 * n0_b * n0_c * n0_f;
    C_L[6]  = 0.125 * n0_d * n0_e * n0_f;
    C_L[7]  = 0.125 * n0_c * n0_e * n0_f;

    C_L[8]  = +0.25 * f_interp_cd * n0_a * n0_b;
    C_L[9]  = -0.25 * f_interp_cd * n0_a * n0_b;

    C_L[10] = -0.25 * f_interp_be * n0_a * n0_d;
    C_L[11] = +0.25 * f_interp_be * n0_a * n0_d;

    C_L[18] = -0.25 * f_interp_be * n0_a * n0_c;
    C_L[19] = +0.25 * f_interp_be * n0_a * n0_c;

    C_L[20] = -0.25 * f_interp_cd * n0_a * n0_e;
    C_L[21] = +0.25 * f_interp_cd * n0_a * n0_e;

    C_L[22] = -0.25 * f_interp_af * n0_b * n0_d;
    C_L[23] = +0.25 * f_interp_af * n0_b * n0_d;

    C_L[30] = -0.25 * f_interp_af * n0_b * n0_c;
    C_L[31] = +0.25 * f_interp_af * n0_b * n0_c;

    C_L[44] = -0.25 * f_interp_af * n0_d * n0_e;
    C_L[45] = +0.25 * f_interp_af * n0_d * n0_e;

    C_L[52] = -0.25 * f_interp_af * n0_c * n0_e;
    C_L[53] = +0.25 * f_interp_af * n0_c * n0_e;

    C_L[54] = -0.25 * f_interp_cd * n0_b * n0_f;
    C_L[55] = +0.25 * f_interp_cd * n0_b * n0_f;

    C_L[56] = +0.25 * f_interp_be * n0_d * n0_f;
    C_L[57] = -0.25 * f_interp_be * n0_d * n0_f;

    C_L[64] = +0.25 * f_interp_be * n0_c * n0_f;
    C_L[65] = -0.25 * f_interp_be * n0_c * n0_f;

    C_L[66] = -0.25 * f_interp_cd * n0_e * n0_f;
    C_L[67] = +0.25 * f_interp_cd * n0_e * n0_f;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_TOSS_SPS1_0(std::vector<double>& C_L) const {
    // TOSS_SPS1_0 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[si_base_ + 101] = -0.25;
    C_L[si_base_ + 103] = -0.25;
    C_L[si_base_ + 104] = 1.0;
    C_L[si_base_ + 105] = -0.25;
    C_L[si_base_ + 114] = -0.25;
    C_L[si_base_ + 115] = 1.0;
    C_L[si_base_ + 116] = -0.25;
    C_L[si_base_ + 121] = -0.25;
    C_L[si_base_ + 148] = -0.25;
    C_L[si_base_ + 153] = 1.0;
    C_L[si_base_ + 154] = -0.25;
    C_L[si_base_ + 155] = -0.25;
    C_L[si_base_ + 167] = 1.0;
    C_L[si_base_ + 168] = -0.25;
    C_L[si_base_ + 169] = -0.25;
    C_L[si_base_ + 173] = -0.25;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_TOSS_SPS1_1(std::vector<double>& C_L) const {
    // TOSS_SPS1_1 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[si_base_ + 101] = -0.25;
    C_L[si_base_ + 103] = -0.25;
    C_L[si_base_ + 104] = 0.333333333333333;
    C_L[si_base_ + 105] = -0.083333333333333;
    C_L[si_base_ + 114] = -0.25;
    C_L[si_base_ + 115] = 0.333333333333333;
    C_L[si_base_ + 116] = -0.083333333333333;
    C_L[si_base_ + 119] = 1.333333333333332;
    C_L[si_base_ + 120] = -0.333333333333333;
    C_L[si_base_ + 121] = -0.25;
    C_L[si_base_ + 148] = -0.25;
    C_L[si_base_ + 149] = 1.333333333333332;
    C_L[si_base_ + 150] = -0.333333333333333;
    C_L[si_base_ + 153] = 0.333333333333333;
    C_L[si_base_ + 154] = -0.083333333333333;
    C_L[si_base_ + 155] = -0.25;
    C_L[si_base_ + 167] = 0.333333333333333;
    C_L[si_base_ + 168] = -0.083333333333333;
    C_L[si_base_ + 169] = -0.25;
    C_L[si_base_ + 173] = -0.25;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_TOSS_SPS1_2(std::vector<double>& C_L) const {
    // TOSS_SPS1_2 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[si_base_ + 101] = -0.083333333333333;
    C_L[si_base_ + 103] = -0.25;
    C_L[si_base_ + 104] = 0.333333333333333;
    C_L[si_base_ + 105] = -0.25;
    C_L[si_base_ + 114] = -0.25;
    C_L[si_base_ + 115] = 0.333333333333333;
    C_L[si_base_ + 116] = -0.25;
    C_L[si_base_ + 121] = -0.083333333333333;
    C_L[si_base_ + 148] = -0.083333333333333;
    C_L[si_base_ + 150] = -0.333333333333333;
    C_L[si_base_ + 153] = 0.333333333333333;
    C_L[si_base_ + 154] = -0.25;
    C_L[si_base_ + 155] = -0.25;
    C_L[si_base_ + 156] = 1.333333333333332;
    C_L[si_base_ + 167] = 0.333333333333333;
    C_L[si_base_ + 168] = -0.25;
    C_L[si_base_ + 169] = -0.25;
    C_L[si_base_ + 170] = 1.333333333333332;
    C_L[si_base_ + 173] = -0.083333333333333;
    C_L[si_base_ + 175] = -0.333333333333333;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_TOSS_SPS1_3(std::vector<double>& C_L) const {
    // TOSS_SPS1_3 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[si_base_ + 101] = -0.083333333333333;
    C_L[si_base_ + 103] = -0.138888888888889;
    C_L[si_base_ + 104] = 0.111111111111111;
    C_L[si_base_ + 105] = -0.305555555555555;
    C_L[si_base_ + 114] = -0.138888888888889;
    C_L[si_base_ + 115] = 0.111111111111111;
    C_L[si_base_ + 116] = -0.305555555555555;
    C_L[si_base_ + 119] = 0.444444444444443;
    C_L[si_base_ + 120] = -0.333333333333333;
    C_L[si_base_ + 121] = -0.305555555555555;
    C_L[si_base_ + 122] = 1.777777777777775;
    C_L[si_base_ + 148] = -0.305555555555555;
    C_L[si_base_ + 149] = 0.444444444444445;
    C_L[si_base_ + 150] = -0.222222222222222;
    C_L[si_base_ + 153] = 0.11111111111111;
    C_L[si_base_ + 154] = -0.083333333333333;
    C_L[si_base_ + 155] = -0.138888888888889;
    C_L[si_base_ + 156] = 0.444444444444443;
    C_L[si_base_ + 167] = 0.111111111111111;
    C_L[si_base_ + 168] = -0.083333333333333;
    C_L[si_base_ + 169] = -0.138888888888889;
    C_L[si_base_ + 170] = 0.444444444444445;
    C_L[si_base_ + 173] = -0.083333333333333;
    C_L[si_base_ + 175] = -0.333333333333333;
}

void REKS66_Scheme0_Spin0_27SI::compute_weights_TOSS_SPS1_4(std::vector<double>& C_L) const {
    // TOSS_SPS1_4 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[si_base_ + 101] = -0.333333333333333;
    C_L[si_base_ + 103] = -0.111111111111111;
    C_L[si_base_ + 104] = 0.222222222222222;
    C_L[si_base_ + 105] = -0.111111111111111;
    C_L[si_base_ + 114] = -0.111111111111111;
    C_L[si_base_ + 115] = 0.222222222222222;
    C_L[si_base_ + 116] = -0.111111111111111;
    C_L[si_base_ + 119] = 0.222222222222223;
    C_L[si_base_ + 120] = -0.333333333333333;
    C_L[si_base_ + 121] = -0.111111111111111;
    C_L[si_base_ + 122] = 0.22222222222222;
    C_L[si_base_ + 148] = -0.11111111111111;
    C_L[si_base_ + 149] = 0.222222222222222;
    C_L[si_base_ + 150] = -0.111111111111111;
    C_L[si_base_ + 153] = 0.22222222222222;
    C_L[si_base_ + 154] = -0.333333333333333;
    C_L[si_base_ + 155] = -0.111111111111111;
    C_L[si_base_ + 156] = 0.222222222222223;
    C_L[si_base_ + 167] = 0.222222222222221;
    C_L[si_base_ + 168] = -0.333333333333333;
    C_L[si_base_ + 169] = -0.111111111111111;
    C_L[si_base_ + 170] = 0.222222222222222;
    C_L[si_base_ + 173] = -0.333333333333333;
    C_L[si_base_ + 174] = 1.999999999999996;
    C_L[si_base_ + 175] = -0.333333333333333;
}

// --- Per-geminal m-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::MWeightContribution>
REKS66_Scheme0_Spin0_27SI::compute_m_weight_derivs(int g) const {
    std::vector<MWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                MWeightContribution c;
                c.config_K = 2;
                compute_weight_derivs_OSS2_oss_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 3;
                compute_weight_derivs_OSS3_oss_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 1: {
            {
                MWeightContribution c;
                c.config_K = 1;
                compute_weight_derivs_OSS1_oss_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 3;
                compute_weight_derivs_OSS3_oss_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 2: {
            {
                MWeightContribution c;
                c.config_K = 1;
                compute_weight_derivs_OSS1_oss_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 2;
                compute_weight_derivs_OSS2_oss_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 3: {
            {
                MWeightContribution c;
                c.config_K = 5;
                compute_weight_derivs_OSS5_oss_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 6;
                compute_weight_derivs_OSS6_oss_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 4: {
            {
                MWeightContribution c;
                c.config_K = 4;
                compute_weight_derivs_OSS4_oss_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 6;
                compute_weight_derivs_OSS6_oss_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 5: {
            {
                MWeightContribution c;
                c.config_K = 4;
                compute_weight_derivs_OSS4_oss_fon_ce(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 5;
                compute_weight_derivs_OSS5_oss_fon_ce(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 6: {
            {
                MWeightContribution c;
                c.config_K = 8;
                compute_weight_derivs_OSS8_oss_fon_ae(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 9;
                compute_weight_derivs_OSS9_oss_fon_ae(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 7: {
            {
                MWeightContribution c;
                c.config_K = 7;
                compute_weight_derivs_OSS7_oss_fon_bf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 9;
                compute_weight_derivs_OSS9_oss_fon_bf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 8: {
            {
                MWeightContribution c;
                c.config_K = 7;
                compute_weight_derivs_OSS7_oss_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 8;
                compute_weight_derivs_OSS8_oss_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 9: {
            {
                MWeightContribution c;
                c.config_K = 11;
                compute_weight_derivs_OSS11_oss_fon_ae(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 12;
                compute_weight_derivs_OSS12_oss_fon_ae(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 10: {
            {
                MWeightContribution c;
                c.config_K = 10;
                compute_weight_derivs_OSS10_oss_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 12;
                compute_weight_derivs_OSS12_oss_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 11: {
            {
                MWeightContribution c;
                c.config_K = 10;
                compute_weight_derivs_OSS10_oss_fon_cf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 11;
                compute_weight_derivs_OSS11_oss_fon_cf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 12: {
            {
                MWeightContribution c;
                c.config_K = 14;
                compute_weight_derivs_OSS14_oss_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 15;
                compute_weight_derivs_OSS15_oss_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 13: {
            {
                MWeightContribution c;
                c.config_K = 13;
                compute_weight_derivs_OSS13_oss_fon_bf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 15;
                compute_weight_derivs_OSS15_oss_fon_bf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 14: {
            {
                MWeightContribution c;
                c.config_K = 13;
                compute_weight_derivs_OSS13_oss_fon_ce(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 14;
                compute_weight_derivs_OSS14_oss_fon_ce(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 15: {
            {
                MWeightContribution c;
                c.config_K = 17;
                compute_weight_derivs_OSS17_oss_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 18;
                compute_weight_derivs_OSS18_oss_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 16: {
            {
                MWeightContribution c;
                c.config_K = 16;
                compute_weight_derivs_OSS16_oss_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 18;
                compute_weight_derivs_OSS18_oss_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 17: {
            {
                MWeightContribution c;
                c.config_K = 16;
                compute_weight_derivs_OSS16_oss_fon_cf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 17;
                compute_weight_derivs_OSS17_oss_fon_cf(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            return {};
    }
}

std::vector<REKSActiveSpace::MMixedContribution>
REKS66_Scheme0_Spin0_27SI::compute_m_mixed_weight_derivs(int g_i, int g_j) const {
    const int a = std::min(g_i, g_j);
    const int b = std::max(g_i, g_j);
    if (a == b) return {};
    std::vector<MMixedContribution> contribs;
    if (a == 0 && b == 1) {
        {
            MMixedContribution c;
            c.config_K = 3;
            compute_weight_derivs_OSS3_oss_fon_mixed_af_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 0 && b == 2) {
        {
            MMixedContribution c;
            c.config_K = 2;
            compute_weight_derivs_OSS2_oss_fon_mixed_af_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 1 && b == 2) {
        {
            MMixedContribution c;
            c.config_K = 1;
            compute_weight_derivs_OSS1_oss_fon_mixed_be_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 3 && b == 4) {
        {
            MMixedContribution c;
            c.config_K = 6;
            compute_weight_derivs_OSS6_oss_fon_mixed_af_bd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 3 && b == 5) {
        {
            MMixedContribution c;
            c.config_K = 5;
            compute_weight_derivs_OSS5_oss_fon_mixed_af_ce(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 4 && b == 5) {
        {
            MMixedContribution c;
            c.config_K = 4;
            compute_weight_derivs_OSS4_oss_fon_mixed_bd_ce(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 6 && b == 7) {
        {
            MMixedContribution c;
            c.config_K = 9;
            compute_weight_derivs_OSS9_oss_fon_mixed_ae_bf(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 6 && b == 8) {
        {
            MMixedContribution c;
            c.config_K = 8;
            compute_weight_derivs_OSS8_oss_fon_mixed_ae_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 7 && b == 8) {
        {
            MMixedContribution c;
            c.config_K = 7;
            compute_weight_derivs_OSS7_oss_fon_mixed_bf_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 9 && b == 10) {
        {
            MMixedContribution c;
            c.config_K = 12;
            compute_weight_derivs_OSS12_oss_fon_mixed_ae_bd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 9 && b == 11) {
        {
            MMixedContribution c;
            c.config_K = 11;
            compute_weight_derivs_OSS11_oss_fon_mixed_ae_cf(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 10 && b == 11) {
        {
            MMixedContribution c;
            c.config_K = 10;
            compute_weight_derivs_OSS10_oss_fon_mixed_bd_cf(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 12 && b == 13) {
        {
            MMixedContribution c;
            c.config_K = 15;
            compute_weight_derivs_OSS15_oss_fon_mixed_ad_bf(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 12 && b == 14) {
        {
            MMixedContribution c;
            c.config_K = 14;
            compute_weight_derivs_OSS14_oss_fon_mixed_ad_ce(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 13 && b == 14) {
        {
            MMixedContribution c;
            c.config_K = 13;
            compute_weight_derivs_OSS13_oss_fon_mixed_bf_ce(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 15 && b == 16) {
        {
            MMixedContribution c;
            c.config_K = 18;
            compute_weight_derivs_OSS18_oss_fon_mixed_ad_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 15 && b == 17) {
        {
            MMixedContribution c;
            c.config_K = 17;
            compute_weight_derivs_OSS17_oss_fon_mixed_ad_cf(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 16 && b == 17) {
        {
            MMixedContribution c;
            c.config_K = 16;
            compute_weight_derivs_OSS16_oss_fon_mixed_be_cf(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    return contribs;
}

void REKS66_Scheme0_Spin0_27SI::compute_m_geminal_energy_derivs(
    int g,
    const std::vector<double>& w_configs,
    const std::vector<double>& E_micro,
    double& dE_dfon,
    double& d2E_dfon2) const {

    dE_dfon   = 0.0;
    d2E_dfon2 = 0.0;

    for (const auto& c : compute_m_weight_derivs(g)) {
        const double w = w_configs[c.config_K];
        for (int L = 0; L < n_microstates(); ++L) {
            dE_dfon   += w * c.dC[L]  * E_micro[L];
            d2E_dfon2 += w * c.d2C[L] * E_micro[L];
        }
    }
}

// --- Per-geminal n-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::NWeightContribution>
REKS66_Scheme0_Spin0_27SI::compute_n_weight_derivs(int g) const {
    std::vector<NWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 19;
                compute_weight_derivs_DES1_pps_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 20;
                compute_weight_derivs_DES2_pps_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 21;
                compute_weight_derivs_DES3_pps_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 1: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 19;
                compute_weight_derivs_DES1_pps_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 20;
                compute_weight_derivs_DES2_pps_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 21;
                compute_weight_derivs_DES3_pps_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 2: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 19;
                compute_weight_derivs_DES1_pps_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 20;
                compute_weight_derivs_DES2_pps_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 21;
                compute_weight_derivs_DES3_pps_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            return {};
    }
}

std::vector<REKSActiveSpace::NMixedContribution>
REKS66_Scheme0_Spin0_27SI::compute_n_mixed_weight_derivs(int g_i, int g_j) const {
    const int a = std::min(g_i, g_j);
    const int b = std::max(g_i, g_j);
    if (a == b) return {};
    std::vector<NMixedContribution> contribs;
    if (a == 0 && b == 1) {
        {
            NMixedContribution c;
            c.config_K = 0;
            compute_weight_derivs_PPS1_pps_fon_mixed_af_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 19;
            compute_weight_derivs_DES1_pps_fon_mixed_af_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 20;
            compute_weight_derivs_DES2_pps_fon_mixed_af_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 21;
            compute_weight_derivs_DES3_pps_fon_mixed_af_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 0 && b == 2) {
        {
            NMixedContribution c;
            c.config_K = 0;
            compute_weight_derivs_PPS1_pps_fon_mixed_af_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 19;
            compute_weight_derivs_DES1_pps_fon_mixed_af_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 20;
            compute_weight_derivs_DES2_pps_fon_mixed_af_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 21;
            compute_weight_derivs_DES3_pps_fon_mixed_af_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 1 && b == 2) {
        {
            NMixedContribution c;
            c.config_K = 0;
            compute_weight_derivs_PPS1_pps_fon_mixed_be_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 19;
            compute_weight_derivs_DES1_pps_fon_mixed_be_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 20;
            compute_weight_derivs_DES2_pps_fon_mixed_be_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 21;
            compute_weight_derivs_DES3_pps_fon_mixed_be_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    return contribs;
}

void REKS66_Scheme0_Spin0_27SI::compute_n_geminal_energy_derivs(
    int g,
    const std::vector<double>& w_configs,
    const std::vector<double>& E_micro,
    double& dE_dfon,
    double& d2E_dfon2) const {

    dE_dfon   = 0.0;
    d2E_dfon2 = 0.0;

    for (const auto& c : compute_n_weight_derivs(g)) {
        const double w = w_configs[c.config_K];
        for (int L = 0; L < n_microstates(); ++L) {
            dE_dfon   += w * c.dC[L]  * E_micro[L];
            d2E_dfon2 += w * c.d2C[L] * E_micro[L];
        }
    }
}

// ============================================================================
// Full 27x27 SI Hamiltonian with Delta Integrals
// ============================================================================

namespace {

struct DeltaIntegrals {
    double ab_ac = 0.0;
    double ab_ad = 0.0;
    double ab_af = 0.0;
    double ab_bc = 0.0;
    double ab_bd = 0.0;
    double ab_be = 0.0;
    double ab_de = 0.0;
    double ab_df = 0.0;
    double ab_ef = 0.0;
    double ac_ae = 0.0;
    double ac_af = 0.0;
    double ac_bc = 0.0;
    double ac_cd = 0.0;
    double ac_ce = 0.0;
    double ac_de = 0.0;
    double ac_df = 0.0;
    double ac_ef = 0.0;
    double ad_ae = 0.0;
    double ad_af = 0.0;
    double ad_bd = 0.0;
    double ad_be = 0.0;
    double ad_bf = 0.0;
    double ad_cd = 0.0;
    double ad_ce = 0.0;
    double ad_cf = 0.0;
    double ad_de = 0.0;
    double ae_af = 0.0;
    double ae_bd = 0.0;
    double ae_be = 0.0;
    double ae_bf = 0.0;
    double ae_cd = 0.0;
    double ae_ce = 0.0;
    double ae_cf = 0.0;
    double ae_de = 0.0;
    double af_bd = 0.0;
    double af_be = 0.0;
    double af_bf = 0.0;
    double af_cd = 0.0;
    double af_ce = 0.0;
    double af_cf = 0.0;
    double af_df = 0.0;
    double af_ef = 0.0;
    double bc_be = 0.0;
    double bc_bf = 0.0;
    double bc_cd = 0.0;
    double bc_cf = 0.0;
    double bc_de = 0.0;
    double bc_df = 0.0;
    double bc_ef = 0.0;
    double bd_be = 0.0;
    double bd_bf = 0.0;
    double bd_cd = 0.0;
    double bd_ce = 0.0;
    double bd_cf = 0.0;
    double bd_df = 0.0;
    double be_bf = 0.0;
    double be_cd = 0.0;
    double be_ce = 0.0;
    double be_cf = 0.0;
    double be_de = 0.0;
    double be_ef = 0.0;
    double bf_cd = 0.0;
    double bf_ce = 0.0;
    double bf_cf = 0.0;
    double bf_df = 0.0;
    double cd_ce = 0.0;
    double cd_cf = 0.0;
    double cd_de = 0.0;
    double cd_df = 0.0;
    double ce_cf = 0.0;
    double ce_ef = 0.0;
    double cf_ef = 0.0;
    double de_df = 0.0;
    double de_ef = 0.0;
    double df_ef = 0.0;
};

DeltaIntegrals compute_deltas(
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri) {

    DeltaIntegrals delta;

    delta.ab_ac = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[22])(active_mo_indices[1], active_mo_indices[2]))
        + ((*F_beta_MO[23])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[23])(active_mo_indices[1], active_mo_indices[2])));
    // (b,a|c,a), L1=22, L2=23, common 'a' in alpha
    delta.ab_ad = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[22])(active_mo_indices[1], active_mo_indices[3]))
        + ((*F_beta_MO[23])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[23])(active_mo_indices[1], active_mo_indices[3])));
    // (b,a|d,a), L1=22, L2=23, common 'a' in alpha
    delta.ab_af = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[22])(active_mo_indices[1], active_mo_indices[5]))
        + ((*F_beta_MO[23])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[23])(active_mo_indices[1], active_mo_indices[5])));
    // (b,a|f,a), L1=22, L2=23, common 'a' in alpha
    delta.ab_bc = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[10])(active_mo_indices[0], active_mo_indices[2]))
        + ((*F_beta_MO[11])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[11])(active_mo_indices[0], active_mo_indices[2])));
    // (a,b|c,b), L1=10, L2=11, common 'b' in alpha
    delta.ab_bd = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[10])(active_mo_indices[0], active_mo_indices[3]))
        + ((*F_beta_MO[11])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[11])(active_mo_indices[0], active_mo_indices[3])));
    // (a,b|d,b), L1=10, L2=11, common 'b' in alpha
    delta.ab_be = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[10])(active_mo_indices[0], active_mo_indices[4]))
        + ((*F_beta_MO[11])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[11])(active_mo_indices[0], active_mo_indices[4])));
    // (a,b|e,b), L1=10, L2=11, common 'b' in alpha
    delta.ab_de = active_eri.at(0, 1, 3, 4);  // (a,b|d,e)
    delta.ab_df = active_eri.at(0, 1, 3, 5);  // (a,b|d,f)
    delta.ab_ef = active_eri.at(0, 1, 4, 5);  // (a,b|e,f)
    delta.ac_ae = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[22])(active_mo_indices[2], active_mo_indices[4]))
        + ((*F_beta_MO[23])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[23])(active_mo_indices[2], active_mo_indices[4])));
    // (c,a|e,a), L1=22, L2=23, common 'a' in alpha
    delta.ac_af = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[22])(active_mo_indices[2], active_mo_indices[5]))
        + ((*F_beta_MO[23])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[23])(active_mo_indices[2], active_mo_indices[5])));
    // (c,a|f,a), L1=22, L2=23, common 'a' in alpha
    delta.ac_bc = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[8])(active_mo_indices[0], active_mo_indices[1]))
        + ((*F_beta_MO[9])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[9])(active_mo_indices[0], active_mo_indices[1])));
    // (a,c|b,c), L1=8, L2=9, common 'c' in alpha
    delta.ac_cd = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[8])(active_mo_indices[0], active_mo_indices[3]))
        + ((*F_beta_MO[9])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[9])(active_mo_indices[0], active_mo_indices[3])));
    // (a,c|d,c), L1=8, L2=9, common 'c' in alpha
    delta.ac_ce = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[8])(active_mo_indices[0], active_mo_indices[4]))
        + ((*F_beta_MO[9])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[9])(active_mo_indices[0], active_mo_indices[4])));
    // (a,c|e,c), L1=8, L2=9, common 'c' in alpha
    delta.ac_de = active_eri.at(0, 2, 3, 4);  // (a,c|d,e)
    delta.ac_df = active_eri.at(0, 2, 3, 5);  // (a,c|d,f)
    delta.ac_ef = active_eri.at(0, 2, 4, 5);  // (a,c|e,f)
    delta.ad_ae = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[22])(active_mo_indices[3], active_mo_indices[4]))
        + ((*F_beta_MO[23])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[23])(active_mo_indices[3], active_mo_indices[4])));
    // (d,a|e,a), L1=22, L2=23, common 'a' in alpha
    delta.ad_af = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[22])(active_mo_indices[3], active_mo_indices[5]))
        + ((*F_beta_MO[23])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[23])(active_mo_indices[3], active_mo_indices[5])));
    // (d,a|f,a), L1=22, L2=23, common 'a' in alpha
    delta.ad_bd = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[8])(active_mo_indices[0], active_mo_indices[1]))
        + ((*F_beta_MO[9])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[9])(active_mo_indices[0], active_mo_indices[1])));
    // (a,d|b,d), L1=8, L2=9, common 'd' in beta
    delta.ad_be = active_eri.at(0, 3, 1, 4);  // (a,d|b,e)
    delta.ad_bf = active_eri.at(0, 3, 1, 5);  // (a,d|b,f)
    delta.ad_cd = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[8])(active_mo_indices[0], active_mo_indices[2]))
        + ((*F_beta_MO[9])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[9])(active_mo_indices[0], active_mo_indices[2])));
    // (a,d|c,d), L1=8, L2=9, common 'd' in beta
    delta.ad_ce = active_eri.at(0, 3, 2, 4);  // (a,d|c,e)
    delta.ad_cf = active_eri.at(0, 3, 2, 5);  // (a,d|c,f)
    delta.ad_de = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[8])(active_mo_indices[0], active_mo_indices[4]))
        + ((*F_beta_MO[9])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[9])(active_mo_indices[0], active_mo_indices[4])));
    // (a,d|e,d), L1=8, L2=9, common 'd' in beta
    delta.ae_af = 0.5 * (
        + ((*F_beta_MO[22])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[22])(active_mo_indices[4], active_mo_indices[5]))
        + ((*F_beta_MO[23])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[23])(active_mo_indices[4], active_mo_indices[5])));
    // (e,a|f,a), L1=22, L2=23, common 'a' in alpha
    delta.ae_bd = active_eri.at(0, 4, 1, 3);  // (a,e|b_,d_)
    delta.ae_be = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[10])(active_mo_indices[0], active_mo_indices[1]))
        + ((*F_beta_MO[11])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[11])(active_mo_indices[0], active_mo_indices[1])));
    // (a,e|b,e), L1=10, L2=11, common 'e' in beta
    delta.ae_bf = active_eri.at(0, 4, 1, 5);  // (a,e|b,f)
    delta.ae_cd = active_eri.at(0, 4, 2, 3);  // (a,e|c,d)
    delta.ae_ce = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[10])(active_mo_indices[0], active_mo_indices[2]))
        + ((*F_beta_MO[11])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[11])(active_mo_indices[0], active_mo_indices[2])));
    // (a,e|c,e), L1=10, L2=11, common 'e' in beta
    delta.ae_cf = active_eri.at(0, 4, 2, 5);  // (a,e|c,f)
    delta.ae_de = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[10])(active_mo_indices[0], active_mo_indices[3]))
        + ((*F_beta_MO[11])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[11])(active_mo_indices[0], active_mo_indices[3])));
    // (a,e|d,e), L1=10, L2=11, common 'e' in beta
    delta.af_bd = active_eri.at(0, 5, 1, 3);  // (a,f|b,d)
    delta.af_be = active_eri.at(0, 5, 1, 4);  // (a,f|b,e)
    delta.af_bf = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[22])(active_mo_indices[0], active_mo_indices[1]))
        + ((*F_beta_MO[23])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[23])(active_mo_indices[0], active_mo_indices[1])));
    // (a,f|b,f), L1=22, L2=23, common 'f' in beta
    delta.af_cd = active_eri.at(0, 5, 2, 3);  // (a,f|c,d)
    delta.af_ce = active_eri.at(0, 5, 2, 4);  // (a,f|c,e)
    delta.af_cf = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[22])(active_mo_indices[0], active_mo_indices[2]))
        + ((*F_beta_MO[23])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[23])(active_mo_indices[0], active_mo_indices[2])));
    // (a,f|c,f), L1=22, L2=23, common 'f' in beta
    delta.af_df = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[22])(active_mo_indices[0], active_mo_indices[3]))
        + ((*F_beta_MO[23])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[23])(active_mo_indices[0], active_mo_indices[3])));
    // (a,f|d,f), L1=22, L2=23, common 'f' in beta
    delta.af_ef = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[22])(active_mo_indices[0], active_mo_indices[4]))
        + ((*F_beta_MO[23])(active_mo_indices[0], active_mo_indices[4])
           - (*F_alpha_MO[23])(active_mo_indices[0], active_mo_indices[4])));
    // (a,f|e,f), L1=22, L2=23, common 'f' in beta
    delta.bc_be = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[10])(active_mo_indices[2], active_mo_indices[4]))
        + ((*F_beta_MO[11])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[11])(active_mo_indices[2], active_mo_indices[4])));
    // (c,b|e,b), L1=10, L2=11, common 'b' in alpha
    delta.bc_bf = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[10])(active_mo_indices[2], active_mo_indices[5]))
        + ((*F_beta_MO[11])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[11])(active_mo_indices[2], active_mo_indices[5])));
    // (c,b|f,b), L1=10, L2=11, common 'b' in alpha
    delta.bc_cd = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[8])(active_mo_indices[1], active_mo_indices[3]))
        + ((*F_beta_MO[9])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[9])(active_mo_indices[1], active_mo_indices[3])));
    // (b,c|d,c), L1=8, L2=9, common 'c' in alpha
    delta.bc_cf = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[8])(active_mo_indices[1], active_mo_indices[5]))
        + ((*F_beta_MO[9])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[9])(active_mo_indices[1], active_mo_indices[5])));
    // (b,c|f,c), L1=8, L2=9, common 'c' in alpha
    delta.bc_de = active_eri.at(1, 2, 3, 4);  // (b,c|d,e)
    delta.bc_df = active_eri.at(1, 2, 3, 5);  // (b,c|d,f)
    delta.bc_ef = active_eri.at(1, 2, 4, 5);  // (b,c|e,f)
    delta.bd_be = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[10])(active_mo_indices[3], active_mo_indices[4]))
        + ((*F_beta_MO[11])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[11])(active_mo_indices[3], active_mo_indices[4])));
    // (d,b|e,b), L1=10, L2=11, common 'b' in alpha
    delta.bd_bf = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[10])(active_mo_indices[3], active_mo_indices[5]))
        + ((*F_beta_MO[11])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[11])(active_mo_indices[3], active_mo_indices[5])));
    // (d,b|f,b), L1=10, L2=11, common 'b' in alpha
    delta.bd_cd = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[8])(active_mo_indices[1], active_mo_indices[2]))
        + ((*F_beta_MO[9])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[9])(active_mo_indices[1], active_mo_indices[2])));
    // (b,d|c,d), L1=8, L2=9, common 'd' in beta
    delta.bd_ce = active_eri.at(1, 3, 2, 4);  // (b,d|c,e)
    delta.bd_cf = active_eri.at(1, 3, 2, 5);  // (b,d|c,f)
    delta.bd_df = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[8])(active_mo_indices[1], active_mo_indices[5]))
        + ((*F_beta_MO[9])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[9])(active_mo_indices[1], active_mo_indices[5])));
    // (b,d|f,d), L1=8, L2=9, common 'd' in beta
    delta.be_bf = 0.5 * (
        + ((*F_beta_MO[10])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[10])(active_mo_indices[4], active_mo_indices[5]))
        + ((*F_beta_MO[11])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[11])(active_mo_indices[4], active_mo_indices[5])));
    // (e,b|f,b), L1=10, L2=11, common 'b' in alpha
    delta.be_cd = active_eri.at(1, 4, 2, 3);  // (b,e|c,d)
    delta.be_ce = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[10])(active_mo_indices[1], active_mo_indices[2]))
        + ((*F_beta_MO[11])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[11])(active_mo_indices[1], active_mo_indices[2])));
    // (b,e|c,e), L1=10, L2=11, common 'e' in beta
    delta.be_cf = active_eri.at(1, 4, 2, 5);  // (b,e|c,f)
    delta.be_de = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[10])(active_mo_indices[1], active_mo_indices[3]))
        + ((*F_beta_MO[11])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[11])(active_mo_indices[1], active_mo_indices[3])));
    // (b,e|d,e), L1=10, L2=11, common 'e' in beta
    delta.be_ef = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[10])(active_mo_indices[1], active_mo_indices[5]))
        + ((*F_beta_MO[11])(active_mo_indices[1], active_mo_indices[5])
           - (*F_alpha_MO[11])(active_mo_indices[1], active_mo_indices[5])));
    // (b,e|f,e), L1=10, L2=11, common 'e' in beta
    delta.bf_cd = active_eri.at(1, 5, 2, 3);  // (b,f|c,d)
    delta.bf_ce = active_eri.at(1, 5, 2, 4);  // (b,f|c_,e_)
    delta.bf_cf = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[22])(active_mo_indices[1], active_mo_indices[2]))
        + ((*F_beta_MO[23])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[23])(active_mo_indices[1], active_mo_indices[2])));
    // (b,f|c,f), L1=22, L2=23, common 'f' in beta
    delta.bf_df = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[22])(active_mo_indices[1], active_mo_indices[3]))
        + ((*F_beta_MO[23])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[23])(active_mo_indices[1], active_mo_indices[3])));
    // (b,f|d,f), L1=22, L2=23, common 'f' in beta
    delta.cd_ce = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[8])(active_mo_indices[3], active_mo_indices[4]))
        + ((*F_beta_MO[9])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[9])(active_mo_indices[3], active_mo_indices[4])));
    // (d,c|e,c), L1=8, L2=9, common 'c' in alpha
    delta.cd_cf = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[8])(active_mo_indices[3], active_mo_indices[5]))
        + ((*F_beta_MO[9])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[9])(active_mo_indices[3], active_mo_indices[5])));
    // (d,c|f,c), L1=8, L2=9, common 'c' in alpha
    delta.cd_de = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[8])(active_mo_indices[2], active_mo_indices[4]))
        + ((*F_beta_MO[9])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[9])(active_mo_indices[2], active_mo_indices[4])));
    // (c,d|e,d), L1=8, L2=9, common 'd' in beta
    delta.cd_df = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[8])(active_mo_indices[2], active_mo_indices[5]))
        + ((*F_beta_MO[9])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[9])(active_mo_indices[2], active_mo_indices[5])));
    // (c,d|f,d), L1=8, L2=9, common 'd' in beta
    delta.ce_cf = 0.5 * (
        + ((*F_beta_MO[8])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[8])(active_mo_indices[4], active_mo_indices[5]))
        + ((*F_beta_MO[9])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[9])(active_mo_indices[4], active_mo_indices[5])));
    // (e,c|f,c), L1=8, L2=9, common 'c' in alpha
    delta.ce_ef = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[10])(active_mo_indices[2], active_mo_indices[5]))
        + ((*F_beta_MO[11])(active_mo_indices[2], active_mo_indices[5])
           - (*F_alpha_MO[11])(active_mo_indices[2], active_mo_indices[5])));
    // (c,e|f,e), L1=10, L2=11, common 'e' in beta
    delta.cf_ef = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[22])(active_mo_indices[2], active_mo_indices[4]))
        + ((*F_beta_MO[23])(active_mo_indices[2], active_mo_indices[4])
           - (*F_alpha_MO[23])(active_mo_indices[2], active_mo_indices[4])));
    // (c,f|e,f), L1=22, L2=23, common 'f' in beta
    delta.de_df = 0.5 * (
        - ((*F_beta_MO[8])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[8])(active_mo_indices[4], active_mo_indices[5]))
        + ((*F_beta_MO[9])(active_mo_indices[4], active_mo_indices[5])
           - (*F_alpha_MO[9])(active_mo_indices[4], active_mo_indices[5])));
    // (e,d|f,d), L1=8, L2=9, common 'd' in beta
    delta.de_ef = 0.5 * (
        - ((*F_beta_MO[10])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[10])(active_mo_indices[3], active_mo_indices[5]))
        + ((*F_beta_MO[11])(active_mo_indices[3], active_mo_indices[5])
           - (*F_alpha_MO[11])(active_mo_indices[3], active_mo_indices[5])));
    // (d,e|f,e), L1=10, L2=11, common 'e' in beta
    delta.df_ef = 0.5 * (
        - ((*F_beta_MO[22])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[22])(active_mo_indices[3], active_mo_indices[4]))
        + ((*F_beta_MO[23])(active_mo_indices[3], active_mo_indices[4])
           - (*F_alpha_MO[23])(active_mo_indices[3], active_mo_indices[4])));
    // (d,f|e,f), L1=22, L2=23, common 'f' in beta

    return delta;
}

}  // anonymous namespace
void REKS66_Scheme0_Spin0_27SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri) const {

    // Unpack Lagrangians for readability (indices match get_lagrangian_pairs())
    double W_af = lagrangians[0];
    double W_be = lagrangians[1];
    double W_cd = lagrangians[2];
    double W_ae = lagrangians.size() > 3 ? lagrangians[3] : 0.0;
    double W_bf = lagrangians.size() > 4 ? lagrangians[4] : 0.0;
    double W_ab = lagrangians.size() > 5 ? lagrangians[5] : 0.0;
    double W_ef = lagrangians.size() > 6 ? lagrangians[6] : 0.0;
    double W_ad = lagrangians.size() > 7 ? lagrangians[7] : 0.0;
    double W_cf = lagrangians.size() > 8 ? lagrangians[8] : 0.0;
    double W_ac = lagrangians.size() > 9 ? lagrangians[9] : 0.0;
    double W_df = lagrangians.size() > 10 ? lagrangians[10] : 0.0;
    double W_bd = lagrangians.size() > 11 ? lagrangians[11] : 0.0;
    double W_ce = lagrangians.size() > 12 ? lagrangians[12] : 0.0;
    double W_bc = lagrangians.size() > 13 ? lagrangians[13] : 0.0;
    double W_de = lagrangians.size() > 14 ? lagrangians[14] : 0.0;

    // Compute Delta integrals
    auto delta = compute_deltas(F_alpha_MO, F_beta_MO, active_mo_indices, active_eri);

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[1].fon_p;
    double n0_c = n_geminals_[2].fon_p;
    double n0_d = n_geminals_[2].fon_q;
    double n0_e = n_geminals_[1].fon_q;
    double n0_f = n_geminals_[0].fon_q;

    // OSS-layer FONs, scheme 0 (main)
    double m0_a = m_geminals_[0].fon_p;
    double m0_b = m_geminals_[1].fon_p;
    double m0_c = m_geminals_[2].fon_p;
    double m0_d = m_geminals_[2].fon_q;
    double m0_e = m_geminals_[1].fon_q;
    double m0_f = m_geminals_[0].fon_q;

    // OSS-layer FONs, scheme 1 (inter-pair)
    double m1_a = m_geminals_[3].fon_p;
    double m1_b = m_geminals_[4].fon_p;
    double m1_c = m_geminals_[5].fon_p;
    double m1_d = m_geminals_[4].fon_q;
    double m1_e = m_geminals_[5].fon_q;
    double m1_f = m_geminals_[3].fon_q;

    // OSS-layer FONs, scheme 2 (inter-pair)
    double m2_a = m_geminals_[6].fon_p;
    double m2_b = m_geminals_[7].fon_p;
    double m2_c = m_geminals_[8].fon_p;
    double m2_d = m_geminals_[8].fon_q;
    double m2_e = m_geminals_[6].fon_q;
    double m2_f = m_geminals_[7].fon_q;

    // OSS-layer FONs, scheme 3 (inter-pair)
    double m3_a = m_geminals_[9].fon_p;
    double m3_b = m_geminals_[10].fon_p;
    double m3_c = m_geminals_[11].fon_p;
    double m3_d = m_geminals_[10].fon_q;
    double m3_e = m_geminals_[9].fon_q;
    double m3_f = m_geminals_[11].fon_q;

    // OSS-layer FONs, scheme 4 (inter-pair)
    double m4_a = m_geminals_[12].fon_p;
    double m4_b = m_geminals_[13].fon_p;
    double m4_c = m_geminals_[14].fon_p;
    double m4_d = m_geminals_[12].fon_q;
    double m4_e = m_geminals_[14].fon_q;
    double m4_f = m_geminals_[13].fon_q;

    // OSS-layer FONs, scheme 5 (inter-pair)
    double m5_a = m_geminals_[15].fon_p;
    double m5_b = m_geminals_[16].fon_p;
    double m5_c = m_geminals_[17].fon_p;
    double m5_d = m_geminals_[15].fon_q;
    double m5_e = m_geminals_[16].fon_q;
    double m5_f = m_geminals_[17].fon_q;

    // ========================================================================
    // H[0][1]: PPS1-OSS1 coupling
    // ========================================================================
    double H0_1 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[0 * n + 1] = H[1 * n + 0] = H0_1;

    // ========================================================================
    // H[0][2]: PPS1-OSS2 coupling
    // ========================================================================
    double H0_2 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[0 * n + 2] = H[2 * n + 0] = H0_2;

    // ========================================================================
    // H[0][3]: PPS1-OSS3 coupling
    // ========================================================================
    double H0_3 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[0 * n + 3] = H[3 * n + 0] = H0_3;

    // ========================================================================
    // H[0][4]: PPS1-OSS4 coupling
    // ========================================================================
    double H0_4 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   - 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[0 * n + 4] = H[4 * n + 0] = H0_4;

    // ========================================================================
    // H[0][5]: PPS1-OSS5 coupling
    // ========================================================================
    double H0_5 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bd
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_de
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_de
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_de;
    H[0 * n + 5] = H[5 * n + 0] = H0_5;

    // ========================================================================
    // H[0][6]: PPS1-OSS6 coupling
    // ========================================================================
    double H0_6 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_c) * W_ce
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_d * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_be
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_de
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_de
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_de;
    H[0 * n + 6] = H[6 * n + 0] = H0_6;

    // ========================================================================
    // H[0][7]: PPS1-OSS7 coupling
    // ========================================================================
    double H0_7 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * W_ae
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ae
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_ef;
    H[0 * n + 7] = H[7 * n + 0] = H0_7;

    // ========================================================================
    // H[0][8]: PPS1-OSS8 coupling
    // ========================================================================
    double H0_8 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * W_bf
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * W_bf
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_af
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_ef;
    H[0 * n + 8] = H[8 * n + 0] = H0_8;

    // ========================================================================
    // H[0][9]: PPS1-OSS9 coupling
    // ========================================================================
    double H0_9 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   - 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[0 * n + 9] = H[9 * n + 0] = H0_9;

    // ========================================================================
    // H[0][10]: PPS1-OSS10 coupling
    // ========================================================================
    double H0_10 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ae
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ad_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ad_de
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_ef;
    H[0 * n + 10] = H[10 * n + 0] = H0_10;

    // ========================================================================
    // H[0][11]: PPS1-OSS11 coupling
    // ========================================================================
    double H0_11 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bd
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * W_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bf_df
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bf_df;
    H[0 * n + 11] = H[11 * n + 0] = H0_11;

    // ========================================================================
    // H[0][12]: PPS1-OSS12 coupling
    // ========================================================================
    double H0_12 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cf
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_af
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_bf
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ce_ef
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.ce_ef;
    H[0 * n + 12] = H[12 * n + 0] = H0_12;

    // ========================================================================
    // H[0][13]: PPS1-OSS13 coupling
    // ========================================================================
    double H0_13 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ad
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ad
                   + 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_cd
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ae_de
                   - 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ae_de
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_df;
    H[0 * n + 13] = H[13 * n + 0] = H0_13;

    // ========================================================================
    // H[0][14]: PPS1-OSS14 coupling
    // ========================================================================
    double H0_14 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bf
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_af
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.bd_df
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.bd_df
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_ef;
    H[0 * n + 14] = H[14 * n + 0] = H0_14;

    // ========================================================================
    // H[0][15]: PPS1-OSS15 coupling
    // ========================================================================
    double H0_15 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_c) * W_ce
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_be
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_de
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.cf_ef
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.cf_ef;
    H[0 * n + 15] = H[15 * n + 0] = H0_15;

    // ========================================================================
    // H[0][16]: PPS1-OSS16 coupling
    // ========================================================================
    double H0_16 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ad
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * W_ad
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_df
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_df;
    H[0 * n + 16] = H[16 * n + 0] = H0_16;

    // ========================================================================
    // H[0][17]: PPS1-OSS17 coupling
    // ========================================================================
    double H0_17 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   - 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[0 * n + 17] = H[17 * n + 0] = H0_17;

    // ========================================================================
    // H[0][18]: PPS1-OSS18 coupling
    // ========================================================================
    double H0_18 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * W_cf
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_d * n0_f) * W_cf
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_af
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_df
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_df
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_df;
    H[0 * n + 18] = H[18 * n + 0] = H0_18;

    // H[0][19]: PPS1-DES1 = 0
    H[0 * n + 19] = H[19 * n + 0] = 0.0;

    // H[0][20]: PPS1-DES2 = 0
    H[0 * n + 20] = H[20 * n + 0] = 0.0;

    // H[0][21]: PPS1-DES3 = 0
    H[0 * n + 21] = H[21 * n + 0] = 0.0;

    // H[0][22]: PPS1-TOSS_SPS1_0 = 0
    H[0 * n + 22] = H[22 * n + 0] = 0.0;

    // H[0][23]: PPS1-TOSS_SPS1_1 = 0
    H[0 * n + 23] = H[23 * n + 0] = 0.0;

    // ========================================================================
    // H[1][2]: OSS1-OSS2 coupling
    // ========================================================================
    double H1_2 = -0.25 * m0_c * std::sqrt(m0_a * m0_b) * delta.ab_ef
                   - 0.25 * m0_d * std::sqrt(m0_a * m0_b) * delta.ab_ef
                   - 0.25 * m0_c * std::sqrt(m0_e * m0_f) * delta.ab_ef
                   - 0.25 * m0_d * std::sqrt(m0_e * m0_f) * delta.ab_ef
                   + 0.25 * m0_c * std::sqrt(m0_a * m0_e) * delta.ae_bf
                   + 0.25 * m0_d * std::sqrt(m0_a * m0_e) * delta.ae_bf
                   + 0.25 * m0_c * std::sqrt(m0_b * m0_f) * delta.ae_bf
                   + 0.25 * m0_d * std::sqrt(m0_b * m0_f) * delta.ae_bf
                   + 0.5 * m0_c * std::sqrt(m0_a * m0_b) * delta.af_be
                   + 0.5 * m0_d * std::sqrt(m0_a * m0_b) * delta.af_be
                   - 0.5 * m0_c * std::sqrt(m0_a * m0_e) * delta.af_be
                   - 0.5 * m0_d * std::sqrt(m0_a * m0_e) * delta.af_be
                   - 0.5 * m0_c * std::sqrt(m0_b * m0_f) * delta.af_be
                   - 0.5 * m0_d * std::sqrt(m0_b * m0_f) * delta.af_be
                   + 0.5 * m0_c * std::sqrt(m0_e * m0_f) * delta.af_be
                   + 0.5 * m0_d * std::sqrt(m0_e * m0_f) * delta.af_be;
    H[1 * n + 2] = H[2 * n + 1] = H1_2;

    // ========================================================================
    // H[1][3]: OSS1-OSS3 coupling
    // ========================================================================
    double H1_3 = -0.25 * m0_b * std::sqrt(m0_a * m0_c) * delta.ac_df
                   - 0.25 * m0_e * std::sqrt(m0_a * m0_c) * delta.ac_df
                   - 0.25 * m0_b * std::sqrt(m0_d * m0_f) * delta.ac_df
                   - 0.25 * m0_e * std::sqrt(m0_d * m0_f) * delta.ac_df
                   + 0.25 * m0_b * std::sqrt(m0_a * m0_d) * delta.ad_cf
                   + 0.25 * m0_e * std::sqrt(m0_a * m0_d) * delta.ad_cf
                   + 0.25 * m0_b * std::sqrt(m0_c * m0_f) * delta.ad_cf
                   + 0.25 * m0_e * std::sqrt(m0_c * m0_f) * delta.ad_cf
                   + 0.5 * m0_b * std::sqrt(m0_a * m0_c) * delta.af_cd
                   - 0.5 * m0_b * std::sqrt(m0_a * m0_d) * delta.af_cd
                   + 0.5 * m0_e * std::sqrt(m0_a * m0_c) * delta.af_cd
                   - 0.5 * m0_e * std::sqrt(m0_a * m0_d) * delta.af_cd
                   - 0.5 * m0_b * std::sqrt(m0_c * m0_f) * delta.af_cd
                   + 0.5 * m0_b * std::sqrt(m0_d * m0_f) * delta.af_cd
                   - 0.5 * m0_e * std::sqrt(m0_c * m0_f) * delta.af_cd
                   + 0.5 * m0_e * std::sqrt(m0_d * m0_f) * delta.af_cd;
    H[1 * n + 3] = H[3 * n + 1] = H1_3;

    // ========================================================================
    // H[1][4]: OSS1-OSS4 coupling
    // ========================================================================
    double H1_4 = 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c) * E_micro[22]
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c) * E_micro[23]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[24]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[25]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[27]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[29]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[32]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[33]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[35]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[36]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[38]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[40]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[41]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[43]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[46]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[47]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[49]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[51]
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[52]
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[53]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 100]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 107]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 111]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 124]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 128]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 130]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 136]
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 140]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 145]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 158]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 164]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 177]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 182]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 186]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 195]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 196]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 200]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 202]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 207]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 208]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 213]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 215]
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 64]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 65]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 72]
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 74]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 79]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 80]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 84]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[si_base_ + 86]
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 94]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[si_base_ + 97];
    H[1 * n + 4] = H[4 * n + 1] = H1_4;

    // ========================================================================
    // H[1][5]: OSS1-OSS5 coupling
    // ========================================================================
    double H1_5 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_c) * delta.ab_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_e * m1_f) * delta.ab_df
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_e) * delta.ad_bf
                   + 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_c) * delta.af_bd
                   - 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_f) * delta.af_bd
                   - 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_e) * delta.af_bd
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_e * m1_f) * delta.af_bd;
    H[1 * n + 5] = H[5 * n + 1] = H1_5;

    // ========================================================================
    // H[1][6]: OSS1-OSS6 coupling
    // ========================================================================
    double H1_6 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_d) * delta.ae_cf
                   + 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_b) * delta.af_ce
                   - 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_f) * delta.af_ce
                   - 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_d) * delta.af_ce
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_f) * delta.af_ce;
    H[1 * n + 6] = H[6 * n + 1] = H1_6;

    // ========================================================================
    // H[1][7]: OSS1-OSS7 coupling
    // ========================================================================
    double H1_7 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_b * m2_c) * W_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_b * m2_d) * W_ef
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_f) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_f) * W_ef
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_b * m2_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_b * m2_d) * delta.ae_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_f) * delta.ae_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_f) * delta.ae_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_c * m2_f) * delta.be_bf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_d * m2_f) * delta.be_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_b * m2_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_b * m2_d) * delta.be_bf;
    H[1 * n + 7] = H[7 * n + 1] = H1_7;

    // ========================================================================
    // H[1][8]: OSS1-OSS8 coupling
    // ========================================================================
    double H1_8 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_c) * W_ab
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_d) * W_ab
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_e) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_e) * W_ab
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_c * m2_e) * delta.ae_be
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_d * m2_e) * delta.ae_be
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_a * m2_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_a * m2_d) * delta.ae_be
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_c) * delta.af_bf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_d) * delta.af_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_e) * delta.af_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_e) * delta.af_bf;
    H[1 * n + 8] = H[8 * n + 1] = H1_8;

    // ========================================================================
    // H[1][9]: OSS1-OSS9 coupling
    // ========================================================================
    double H1_9 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_b) * delta.ac_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_e * m2_f) * delta.ac_df
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_b) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_e * m2_f) * delta.ad_cf
                   + 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_b) * delta.af_cd
                   - 0.5 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_b) * delta.af_cd
                   - 0.5 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_e * m2_f) * delta.af_cd
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_e * m2_f) * delta.af_cd;
    H[1 * n + 9] = H[9 * n + 1] = H1_9;

    // ========================================================================
    // H[1][10]: OSS1-OSS10 coupling
    // ========================================================================
    double H1_10 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_c) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_f) * W_ef
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_f) * delta.ae_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_d * m3_f) * delta.be_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_b * m3_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_c * m3_d) * delta.ce_cf
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_b * m3_f) * delta.de_df
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_c * m3_d) * delta.de_df;
    H[1 * n + 10] = H[10 * n + 1] = H1_10;

    // ========================================================================
    // H[1][11]: OSS1-OSS11 coupling
    // ========================================================================
    double H1_11 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_c) * delta.ab_df
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_f) * delta.ab_df
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_c * m3_e) * delta.ab_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_e * m3_f) * delta.ab_df
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_c * m3_e) * delta.ad_bf
                   + 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_c) * delta.af_bd
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_e * m3_f) * delta.af_bd;
    H[1 * n + 11] = H[11 * n + 1] = H1_11;

    // ========================================================================
    // H[1][12]: OSS1-OSS12 coupling
    // ========================================================================
    double H1_12 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_b) * W_ac
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_e) * W_ac
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_d) * delta.ab_bc
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_b * m3_e) * delta.ab_bc
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_b) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_d * m3_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_a * m3_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_b) * delta.af_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_e) * delta.af_cf;
    H[1 * n + 12] = H[12 * n + 1] = H1_12;

    // ========================================================================
    // H[1][13]: OSS1-OSS13 coupling
    // ========================================================================
    double H1_13 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_b * m4_c) * W_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_e * m4_f) * W_df
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_b * m4_c) * delta.ad_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_e * m4_f) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_c * m4_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_b * m4_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_e * m4_f) * delta.cd_cf
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_e) * delta.de_ef
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_c * m4_f) * delta.de_ef;
    H[1 * n + 13] = H[13 * n + 1] = H1_13;

    // ========================================================================
    // H[1][14]: OSS1-OSS14 coupling
    // ========================================================================
    double H1_14 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_c) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_e) * W_ab
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_c * m4_d) * delta.ac_bc
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_e) * delta.ac_bc
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_c * m4_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_a * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_d * m4_e) * delta.ae_be
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_c) * delta.af_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_e) * delta.af_bf;
    H[1 * n + 14] = H[14 * n + 1] = H1_14;

    // ========================================================================
    // H[1][15]: OSS1-OSS15 coupling
    // ========================================================================
    double H1_15 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_b) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_d) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_f) * delta.ac_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_d) * delta.ae_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_f) * delta.ae_cf
                   + 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_b) * delta.af_ce
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_f) * delta.af_ce;
    H[1 * n + 15] = H[15 * n + 1] = H1_15;

    // ========================================================================
    // H[1][16]: OSS1-OSS16 coupling
    // ========================================================================
    double H1_16 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_c) * W_df
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_f) * W_df
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_c * m5_e) * W_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_e * m5_f) * W_df
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_c) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_f) * delta.ad_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_c * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_e * m5_f) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_e * m5_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_c * m5_e) * delta.cd_cf;
    H[1 * n + 16] = H[16 * n + 1] = H1_16;

    // ========================================================================
    // H[1][17]: OSS1-OSS17 coupling
    // ========================================================================
    double H1_17 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_d * m5_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_c) * delta.ae_bf
                   + 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_c) * delta.af_be
                   - 0.5 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_d * m5_f) * delta.af_be
                   - 0.5 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_c) * delta.af_be
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_f) * delta.af_be;
    H[1 * n + 17] = H[17 * n + 1] = H1_17;

    // ========================================================================
    // H[1][18]: OSS1-OSS18 coupling
    // ========================================================================
    double H1_18 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_b) * W_ac
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_d) * W_ac
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_e) * W_ac
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_e) * W_ac
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_a * m5_b) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_d * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_a * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_b) * delta.af_cf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_d) * delta.af_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_e) * delta.af_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_e) * delta.af_cf;
    H[1 * n + 18] = H[18 * n + 1] = H1_18;

    // ========================================================================
    // H[1][19]: OSS1-DES1 coupling
    // ========================================================================
    double H1_19 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[1 * n + 19] = H[19 * n + 1] = H1_19;

    // ========================================================================
    // H[1][20]: OSS1-DES2 coupling
    // ========================================================================
    double H1_20 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_d * n0_e * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_b * n0_d * n0_f) * W_af;
    H[1 * n + 20] = H[20 * n + 1] = H1_20;

    // ========================================================================
    // H[1][21]: OSS1-DES3 coupling
    // ========================================================================
    double H1_21 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af;
    H[1 * n + 21] = H[21 * n + 1] = H1_21;

    // ========================================================================
    // H[1][22]: OSS1-TOSS_SPS1_0 coupling
    // ========================================================================
    double H1_22 = 0.5 * std::sqrt(m0_b * m0_d) * delta.bc_de
                   + 0.5 * std::sqrt(m0_c * m0_e) * delta.bc_de
                   - 0.5 * std::sqrt(m0_b * m0_c) * delta.bd_ce
                   - 0.5 * std::sqrt(m0_d * m0_e) * delta.bd_ce
                   + std::sqrt(m0_b * m0_c) * delta.be_cd
                   - std::sqrt(m0_b * m0_d) * delta.be_cd
                   - std::sqrt(m0_c * m0_e) * delta.be_cd
                   + std::sqrt(m0_d * m0_e) * delta.be_cd;
    H[1 * n + 22] = H[22 * n + 1] = H1_22;

    // ========================================================================
    // H[1][23]: OSS1-TOSS_SPS1_1 coupling
    // ========================================================================
    double H1_23 = (std::sqrt(3.0) / 2.0) * std::sqrt(m0_b * m0_d) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_c * m0_e) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_b * m0_c) * delta.bd_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_d * m0_e) * delta.bd_ce;
    H[1 * n + 23] = H[23 * n + 1] = H1_23;

    // H[1][24]: OSS1-TOSS_SPS1_2 = 0
    H[1 * n + 24] = H[24 * n + 1] = 0.0;

    // H[1][25]: OSS1-TOSS_SPS1_3 = 0
    H[1 * n + 25] = H[25 * n + 1] = 0.0;

    // H[1][26]: OSS1-TOSS_SPS1_4 = 0
    H[1 * n + 26] = H[26 * n + 1] = 0.0;

    // ========================================================================
    // H[2][3]: OSS2-OSS3 coupling
    // ========================================================================
    double H2_3 = -0.25 * m0_a * std::sqrt(m0_b * m0_c) * delta.bc_de
                   - 0.25 * m0_a * std::sqrt(m0_d * m0_e) * delta.bc_de
                   - 0.25 * m0_f * std::sqrt(m0_b * m0_c) * delta.bc_de
                   - 0.25 * m0_f * std::sqrt(m0_d * m0_e) * delta.bc_de
                   + 0.25 * m0_a * std::sqrt(m0_b * m0_d) * delta.bd_ce
                   + 0.25 * m0_a * std::sqrt(m0_c * m0_e) * delta.bd_ce
                   + 0.25 * m0_f * std::sqrt(m0_b * m0_d) * delta.bd_ce
                   + 0.25 * m0_f * std::sqrt(m0_c * m0_e) * delta.bd_ce
                   + 0.5 * m0_a * std::sqrt(m0_b * m0_c) * delta.be_cd
                   - 0.5 * m0_a * std::sqrt(m0_b * m0_d) * delta.be_cd
                   - 0.5 * m0_a * std::sqrt(m0_c * m0_e) * delta.be_cd
                   + 0.5 * m0_a * std::sqrt(m0_d * m0_e) * delta.be_cd
                   + 0.5 * m0_f * std::sqrt(m0_b * m0_c) * delta.be_cd
                   - 0.5 * m0_f * std::sqrt(m0_b * m0_d) * delta.be_cd
                   - 0.5 * m0_f * std::sqrt(m0_c * m0_e) * delta.be_cd
                   + 0.5 * m0_f * std::sqrt(m0_d * m0_e) * delta.be_cd;
    H[2 * n + 3] = H[3 * n + 2] = H2_3;

    // ========================================================================
    // H[2][4]: OSS2-OSS4 coupling
    // ========================================================================
    double H2_4 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_b * m1_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_e) * delta.ab_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_d * m1_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_c) * delta.ae_bf
                   + 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_b * m1_c) * delta.af_be
                   - 0.5 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_d * m1_e) * delta.af_be
                   - 0.5 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_c) * delta.af_be
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_e) * delta.af_be;
    H[2 * n + 4] = H[4 * n + 2] = H2_4;

    // ========================================================================
    // H[2][5]: OSS2-OSS5 coupling
    // ========================================================================
    double H2_5 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_c) * W_de
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_e) * W_de
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_c * m1_f) * W_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_e * m1_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_c) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_e) * delta.bd_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_c * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_e * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_e) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_e * m1_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_c * m1_f) * delta.cd_ce;
    H[2 * n + 5] = H[5 * n + 2] = H2_5;

    // ========================================================================
    // H[2][6]: OSS2-OSS6 coupling
    // ========================================================================
    double H2_6 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_b) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_d) * W_bc
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_d) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_d * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_b * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_b) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_d) * delta.be_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_f) * delta.be_ce;
    H[2 * n + 6] = H[6 * n + 2] = H2_6;

    // ========================================================================
    // H[2][7]: OSS2-OSS7 coupling
    // ========================================================================
    double H2_7 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_b * m2_c) * W_ab
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_b * m2_d) * W_ab
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_f) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_f) * W_ab
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_b * m2_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_b * m2_d) * delta.ae_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_f) * delta.ae_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_f) * delta.ae_be
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_c * m2_f) * delta.af_bf
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_d * m2_f) * delta.af_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_b * m2_c) * delta.af_bf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_b * m2_d) * delta.af_bf;
    H[2 * n + 7] = H[7 * n + 2] = H2_7;

    // ========================================================================
    // H[2][8]: OSS2-OSS8 coupling
    // ========================================================================
    double H2_8 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_c) * W_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_d) * W_ef
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_e) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_e) * W_ef
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_c * m2_e) * delta.ae_af
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_d * m2_e) * delta.ae_af
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_a * m2_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_a * m2_d) * delta.ae_af
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_d) * delta.be_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_e) * delta.be_bf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_e) * delta.be_bf;
    H[2 * n + 8] = H[8 * n + 2] = H2_8;

    // ========================================================================
    // H[2][9]: OSS2-OSS9 coupling
    // ========================================================================
    double H2_9 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_b) * delta.bc_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_e * m2_f) * delta.bc_de
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_b) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_e * m2_f) * delta.bd_ce
                   + 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_b) * delta.be_cd
                   - 0.5 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_b) * delta.be_cd
                   - 0.5 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_e * m2_f) * delta.be_cd
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_e * m2_f) * delta.be_cd;
    H[2 * n + 9] = H[9 * n + 2] = H2_9;

    // ========================================================================
    // H[2][10]: OSS2-OSS10 coupling
    // ========================================================================
    double H2_10 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_b * m3_c) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_f) * W_ab
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_c * m3_d) * delta.ac_bc
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_f) * delta.ac_bc
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_c * m3_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_b * m3_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_b * m3_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_f) * delta.ae_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_d * m3_f) * delta.af_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_c) * delta.af_bf;
    H[2 * n + 10] = H[10 * n + 2] = H2_10;

    // ========================================================================
    // H[2][11]: OSS2-OSS11 coupling
    // ========================================================================
    double H2_11 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_c) * W_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_e * m3_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_c * m3_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_a * m3_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_c) * delta.bd_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_e * m3_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_e * m3_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_f) * delta.df_ef
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_c * m3_e) * delta.df_ef;
    H[2 * n + 11] = H[11 * n + 2] = H2_11;

    // ========================================================================
    // H[2][12]: OSS2-OSS12 coupling
    // ========================================================================
    double H2_12 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_b) * delta.bc_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_d) * delta.bc_ef
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_e) * delta.bc_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_e) * delta.bc_ef
                   + 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_b) * delta.be_cf
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_e) * delta.be_cf
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_d) * delta.bf_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_e) * delta.bf_ce;
    H[2 * n + 12] = H[12 * n + 2] = H2_12;

    // ========================================================================
    // H[2][13]: OSS2-OSS13 coupling
    // ========================================================================
    double H2_13 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_b * m4_c) * delta.ab_de
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_b * m4_e) * delta.ab_de
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_c * m4_f) * delta.ab_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_e * m4_f) * delta.ab_de
                   + 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_b * m4_c) * delta.ad_be
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_e * m4_f) * delta.ad_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_b * m4_e) * delta.ae_bd
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_c * m4_f) * delta.ae_bd;
    H[2 * n + 13] = H[13 * n + 2] = H2_13;

    // ========================================================================
    // H[2][14]: OSS2-OSS14 coupling
    // ========================================================================
    double H2_14 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_c) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_e) * W_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_d * m4_e) * delta.ae_af
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_a * m4_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_e) * delta.be_bf
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_e) * delta.ce_cf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_c * m4_d) * delta.ce_cf
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_a * m4_e) * delta.de_df
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_c * m4_d) * delta.de_df;
    H[2 * n + 14] = H[14 * n + 2] = H2_14;

    // ========================================================================
    // H[2][15]: OSS2-OSS15 coupling
    // ========================================================================
    double H2_15 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_b) * W_bc
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_f) * W_bc
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_b * m4_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_a * m4_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_a * m4_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_d * m4_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_b) * delta.be_ce
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_b * m4_d) * delta.bf_cf;
    H[2 * n + 15] = H[15 * n + 2] = H2_15;

    // ========================================================================
    // H[2][16]: OSS2-OSS16 coupling
    // ========================================================================
    double H2_16 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_b * m5_c) * delta.ab_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_e * m5_f) * delta.ab_de
                   + 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_b * m5_c) * delta.ad_be
                   - 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_e) * delta.ad_be
                   - 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_b * m5_f) * delta.ad_be
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_e * m5_f) * delta.ad_be
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_e) * delta.ae_bd
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_b * m5_f) * delta.ae_bd;
    H[2 * n + 16] = H[16 * n + 2] = H2_16;

    // ========================================================================
    // H[2][17]: OSS2-OSS17 coupling
    // ========================================================================
    double H2_17 = 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c) * E_micro[10]
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c) * E_micro[11]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[12]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[13]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[15]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[17]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[33]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[34]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[36]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[37]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[38]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[39]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[41]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[42]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[58]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[60]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[62]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[63]
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[64]
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[65]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 108]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 109]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 127]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 129]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 12]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 133]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 135]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 139]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 13]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 144]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 160]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 163]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 179]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 184]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 188]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 21]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 22]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 249]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 250]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 255]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 256]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 261]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 262]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 268]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 269]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 27]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 28]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 33]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[si_base_ + 34]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 93]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 95]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[si_base_ + 99];
    H[2 * n + 17] = H[17 * n + 2] = H2_17;

    // ========================================================================
    // H[2][18]: OSS2-OSS18 coupling
    // ========================================================================
    double H2_18 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_b) * delta.bc_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_e) * delta.bc_ef
                   + 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_b) * delta.be_cf
                   - 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_e) * delta.be_cf
                   - 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_b * m5_d) * delta.be_cf
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_e) * delta.be_cf
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_e) * delta.bf_ce
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_b * m5_d) * delta.bf_ce;
    H[2 * n + 18] = H[18 * n + 2] = H2_18;

    // ========================================================================
    // H[2][19]: OSS2-DES1 coupling
    // ========================================================================
    double H2_19 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_d * n0_e * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_a * n0_d * n0_e) * W_be;
    H[2 * n + 19] = H[19 * n + 2] = H2_19;

    // ========================================================================
    // H[2][20]: OSS2-DES2 coupling
    // ========================================================================
    double H2_20 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[2 * n + 20] = H[20 * n + 2] = H2_20;

    // ========================================================================
    // H[2][21]: OSS2-DES3 coupling
    // ========================================================================
    double H2_21 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be;
    H[2 * n + 21] = H[21 * n + 2] = H2_21;

    // ========================================================================
    // H[2][22]: OSS2-TOSS_SPS1_0 coupling
    // ========================================================================
    double H2_22 = 0.5 * std::sqrt(m0_a * m0_d) * delta.ac_df
                   + 0.5 * std::sqrt(m0_c * m0_f) * delta.ac_df
                   - 0.5 * std::sqrt(m0_a * m0_c) * delta.ad_cf
                   - 0.5 * std::sqrt(m0_d * m0_f) * delta.ad_cf
                   + std::sqrt(m0_a * m0_c) * delta.af_cd
                   - std::sqrt(m0_a * m0_d) * delta.af_cd
                   - std::sqrt(m0_c * m0_f) * delta.af_cd
                   + std::sqrt(m0_d * m0_f) * delta.af_cd;
    H[2 * n + 22] = H[22 * n + 2] = H2_22;

    // H[2][23]: OSS2-TOSS_SPS1_1 = 0
    H[2 * n + 23] = H[23 * n + 2] = 0.0;

    // H[2][24]: OSS2-TOSS_SPS1_2 = 0
    H[2 * n + 24] = H[24 * n + 2] = 0.0;

    // ========================================================================
    // H[2][25]: OSS2-TOSS_SPS1_3 coupling
    // ========================================================================
    double H2_25 = -0.5 * std::sqrt(m0_a * m0_d) * delta.ac_df
                   - 0.5 * std::sqrt(m0_c * m0_f) * delta.ac_df
                   - 0.5 * std::sqrt(m0_a * m0_c) * delta.ad_cf
                   - 0.5 * std::sqrt(m0_d * m0_f) * delta.ad_cf;
    H[2 * n + 25] = H[25 * n + 2] = H2_25;

    // ========================================================================
    // H[2][26]: OSS2-TOSS_SPS1_4 coupling
    // ========================================================================
    double H2_26 = -0.707106781186546 * std::sqrt(m0_a * m0_d) * delta.ac_df
                   - 0.707106781186546 * std::sqrt(m0_c * m0_f) * delta.ac_df
                   - 0.707106781186546 * std::sqrt(m0_a * m0_c) * delta.ad_cf
                   - 0.707106781186546 * std::sqrt(m0_d * m0_f) * delta.ad_cf;
    H[2 * n + 26] = H[26 * n + 2] = H2_26;

    // ========================================================================
    // H[3][4]: OSS3-OSS4 coupling
    // ========================================================================
    double H3_4 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_b * m1_c) * delta.ac_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_e) * delta.ac_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_d * m1_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_c) * delta.ad_cf
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_b * m1_c) * delta.af_cd
                   - 0.5 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_d * m1_e) * delta.af_cd
                   - 0.5 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_c) * delta.af_cd
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_e) * delta.af_cd;
    H[3 * n + 4] = H[4 * n + 3] = H3_4;

    // ========================================================================
    // H[3][5]: OSS3-OSS5 coupling
    // ========================================================================
    double H3_5 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_c) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_e) * W_bc
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_c * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_e * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_c * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_e * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_e) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_c) * delta.be_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_e * m1_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_c * m1_f) * delta.be_ce;
    H[3 * n + 5] = H[5 * n + 3] = H3_5;

    // ========================================================================
    // H[3][6]: OSS3-OSS6 coupling
    // ========================================================================
    double H3_6 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_b) * W_de
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_d) * W_de
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_f) * W_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_d) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_b) * delta.bd_be
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_d * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_b * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_d) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_f) * delta.cd_ce;
    H[3 * n + 6] = H[6 * n + 3] = H3_6;

    // ========================================================================
    // H[3][7]: OSS3-OSS7 coupling
    // ========================================================================
    double H3_7 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_c) * delta.ac_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_f) * delta.ac_de
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_f) * delta.ad_ce
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_c) * delta.ae_cd
                   - 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_d) * delta.ae_cd
                   - 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_f) * delta.ae_cd
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_f) * delta.ae_cd;
    H[3 * n + 7] = H[7 * n + 3] = H3_7;

    // ========================================================================
    // H[3][8]: OSS3-OSS8 coupling
    // ========================================================================
    double H3_8 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_c) * delta.bc_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_e) * delta.bc_df
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_d) * delta.bd_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_e) * delta.bd_cf
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_c) * delta.bf_cd
                   - 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_d) * delta.bf_cd
                   - 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_e) * delta.bf_cd
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_e) * delta.bf_cd;
    H[3 * n + 8] = H[8 * n + 3] = H3_8;

    // ========================================================================
    // H[3][9]: OSS3-OSS9 coupling
    // ========================================================================
    double H3_9 = -0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[13]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[14]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[15]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[16]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[25]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[26]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[27]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[28]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[47]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[48]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[49]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[50]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[59]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[60]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[61]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[62]
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[66]
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[67]
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b) * E_micro[8]
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b) * E_micro[9]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 102]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 106]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 10]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 113]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 117]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 14]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 152]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 157]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 15]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 166]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 171]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 211]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 212]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 217]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 218]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 235]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 236]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 237]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 238]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 264]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 265]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 270]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 271]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 48]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 49]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 50]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 51]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 62]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 63]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 67]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[si_base_ + 68]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[si_base_ + 9];
    H[3 * n + 9] = H[9 * n + 3] = H3_9;

    // ========================================================================
    // H[3][10]: OSS3-OSS10 coupling
    // ========================================================================
    double H3_10 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_b * m3_c) * delta.ac_de
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_c * m3_d) * delta.ac_de
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_b * m3_f) * delta.ac_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_f) * delta.ac_de
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_c * m3_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_b * m3_f) * delta.ad_ce
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_b * m3_c) * delta.ae_cd
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_f) * delta.ae_cd;
    H[3 * n + 10] = H[10 * n + 3] = H3_10;

    // ========================================================================
    // H[3][11]: OSS3-OSS11 coupling
    // ========================================================================
    double H3_11 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_c) * W_bc
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_e * m3_f) * W_bc
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_c * m3_e) * delta.ab_ac
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_a * m3_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_e * m3_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_a * m3_c) * delta.be_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_e * m3_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_c * m3_e) * delta.bf_cf;
    H[3 * n + 11] = H[11 * n + 3] = H3_11;

    // ========================================================================
    // H[3][12]: OSS3-OSS12 coupling
    // ========================================================================
    double H3_12 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_b) * W_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_e) * W_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_d * m3_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_a * m3_b) * delta.ad_af
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_d) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_b * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_a * m3_d) * delta.de_ef
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_b * m3_e) * delta.de_ef;
    H[3 * n + 12] = H[12 * n + 3] = H3_12;

    // ========================================================================
    // H[3][13]: OSS3-OSS13 coupling
    // ========================================================================
    double H3_13 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_c) * W_ac
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_e * m4_f) * W_ac
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_b * m4_e) * delta.ab_bc
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_c * m4_f) * delta.ab_bc
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_e * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_c * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_e * m4_f) * delta.af_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_b * m4_c) * delta.af_cf;
    H[3 * n + 13] = H[13 * n + 3] = H3_13;

    // ========================================================================
    // H[3][14]: OSS3-OSS14 coupling
    // ========================================================================
    double H3_14 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_c) * delta.bc_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_e) * delta.bc_df
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_c * m4_d) * delta.bc_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_e) * delta.bc_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_c * m4_d) * delta.bd_cf
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_c) * delta.bf_cd
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_e) * delta.bf_cd;
    H[3 * n + 14] = H[14 * n + 3] = H3_14;

    // ========================================================================
    // H[3][15]: OSS3-OSS15 coupling
    // ========================================================================
    double H3_15 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_b) * W_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_a * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_b) * delta.bd_be
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_d * m4_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_f) * delta.df_ef
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_b * m4_d) * delta.df_ef;
    H[3 * n + 15] = H[15 * n + 3] = H3_15;

    // ========================================================================
    // H[3][16]: OSS3-OSS16 coupling
    // ========================================================================
    double H3_16 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_c) * W_ac
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_c * m5_e) * W_ac
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_f) * W_ac
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_e * m5_f) * W_ac
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_c * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_e * m5_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_f) * delta.af_cf
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_e * m5_f) * delta.af_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_c) * delta.af_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_c * m5_e) * delta.af_cf;
    H[3 * n + 16] = H[16 * n + 3] = H3_16;

    // ========================================================================
    // H[3][17]: OSS3-OSS17 coupling
    // ========================================================================
    double H3_17 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_c) * delta.bc_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_f) * delta.bc_de
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_c) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_d * m5_f) * delta.bd_ce
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_c) * delta.be_cd
                   - 0.5 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_c) * delta.be_cd
                   - 0.5 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_d * m5_f) * delta.be_cd
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_f) * delta.be_cd;
    H[3 * n + 17] = H[17 * n + 3] = H3_17;

    // ========================================================================
    // H[3][18]: OSS3-OSS18 coupling
    // ========================================================================
    double H3_18 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_b) * W_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_e) * W_df
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_d) * W_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_e) * W_df
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_d) * delta.ad_af
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_d * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_a * m5_b) * delta.ad_af
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_a * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_e) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_d) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_e) * delta.cd_cf;
    H[3 * n + 18] = H[18 * n + 3] = H3_18;

    // ========================================================================
    // H[3][19]: OSS3-DES1 coupling
    // ========================================================================
    double H3_19 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_a * n0_d * n0_e) * W_cd;
    H[3 * n + 19] = H[19 * n + 3] = H3_19;

    // ========================================================================
    // H[3][20]: OSS3-DES2 coupling
    // ========================================================================
    double H3_20 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd;
    H[3 * n + 20] = H[20 * n + 3] = H3_20;

    // ========================================================================
    // H[3][21]: OSS3-DES3 coupling
    // ========================================================================
    double H3_21 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[3 * n + 21] = H[21 * n + 3] = H3_21;

    // ========================================================================
    // H[3][22]: OSS3-TOSS_SPS1_0 coupling
    // ========================================================================
    double H3_22 = 0.5 * std::sqrt(m0_a * m0_e) * delta.ab_ef
                   + 0.5 * std::sqrt(m0_b * m0_f) * delta.ab_ef
                   - 0.5 * std::sqrt(m0_a * m0_b) * delta.ae_bf
                   - 0.5 * std::sqrt(m0_e * m0_f) * delta.ae_bf
                   + std::sqrt(m0_a * m0_b) * delta.af_be
                   - std::sqrt(m0_a * m0_e) * delta.af_be
                   - std::sqrt(m0_b * m0_f) * delta.af_be
                   + std::sqrt(m0_e * m0_f) * delta.af_be;
    H[3 * n + 22] = H[22 * n + 3] = H3_22;

    // H[3][23]: OSS3-TOSS_SPS1_1 = 0
    H[3 * n + 23] = H[23 * n + 3] = 0.0;

    // ========================================================================
    // H[3][24]: OSS3-TOSS_SPS1_2 coupling
    // ========================================================================
    double H3_24 = (std::sqrt(3.0) / 2.0) * std::sqrt(m0_a * m0_e) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_b * m0_f) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_a * m0_b) * delta.ae_bf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_e * m0_f) * delta.ae_bf;
    H[3 * n + 24] = H[24 * n + 3] = H3_24;

    // H[3][25]: OSS3-TOSS_SPS1_3 = 0
    H[3 * n + 25] = H[25 * n + 3] = 0.0;

    // H[3][26]: OSS3-TOSS_SPS1_4 = 0
    H[3 * n + 26] = H[26 * n + 3] = 0.0;

    // ========================================================================
    // H[4][5]: OSS4-OSS5 coupling
    // ========================================================================
    double H4_5 = -0.25 * m1_c * std::sqrt(m1_a * m1_b) * delta.ab_df
                   - 0.25 * m1_e * std::sqrt(m1_a * m1_b) * delta.ab_df
                   - 0.25 * m1_c * std::sqrt(m1_d * m1_f) * delta.ab_df
                   - 0.25 * m1_e * std::sqrt(m1_d * m1_f) * delta.ab_df
                   + 0.25 * m1_c * std::sqrt(m1_a * m1_d) * delta.ad_bf
                   + 0.25 * m1_e * std::sqrt(m1_a * m1_d) * delta.ad_bf
                   + 0.25 * m1_c * std::sqrt(m1_b * m1_f) * delta.ad_bf
                   + 0.25 * m1_e * std::sqrt(m1_b * m1_f) * delta.ad_bf
                   + 0.5 * m1_c * std::sqrt(m1_a * m1_b) * delta.af_bd
                   + 0.5 * m1_e * std::sqrt(m1_a * m1_b) * delta.af_bd
                   - 0.5 * m1_c * std::sqrt(m1_a * m1_d) * delta.af_bd
                   - 0.5 * m1_e * std::sqrt(m1_a * m1_d) * delta.af_bd
                   - 0.5 * m1_c * std::sqrt(m1_b * m1_f) * delta.af_bd
                   - 0.5 * m1_e * std::sqrt(m1_b * m1_f) * delta.af_bd
                   + 0.5 * m1_c * std::sqrt(m1_d * m1_f) * delta.af_bd
                   + 0.5 * m1_e * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[4 * n + 5] = H[5 * n + 4] = H4_5;

    // ========================================================================
    // H[4][6]: OSS4-OSS6 coupling
    // ========================================================================
    double H4_6 = -0.25 * m1_b * std::sqrt(m1_a * m1_c) * delta.ac_ef
                   - 0.25 * m1_d * std::sqrt(m1_a * m1_c) * delta.ac_ef
                   - 0.25 * m1_b * std::sqrt(m1_e * m1_f) * delta.ac_ef
                   - 0.25 * m1_d * std::sqrt(m1_e * m1_f) * delta.ac_ef
                   + 0.25 * m1_b * std::sqrt(m1_a * m1_e) * delta.ae_cf
                   + 0.25 * m1_d * std::sqrt(m1_a * m1_e) * delta.ae_cf
                   + 0.25 * m1_b * std::sqrt(m1_c * m1_f) * delta.ae_cf
                   + 0.25 * m1_d * std::sqrt(m1_c * m1_f) * delta.ae_cf
                   + 0.5 * m1_b * std::sqrt(m1_a * m1_c) * delta.af_ce
                   - 0.5 * m1_b * std::sqrt(m1_a * m1_e) * delta.af_ce
                   + 0.5 * m1_d * std::sqrt(m1_a * m1_c) * delta.af_ce
                   - 0.5 * m1_d * std::sqrt(m1_a * m1_e) * delta.af_ce
                   - 0.5 * m1_b * std::sqrt(m1_c * m1_f) * delta.af_ce
                   + 0.5 * m1_b * std::sqrt(m1_e * m1_f) * delta.af_ce
                   - 0.5 * m1_d * std::sqrt(m1_c * m1_f) * delta.af_ce
                   + 0.5 * m1_d * std::sqrt(m1_e * m1_f) * delta.af_ce;
    H[4 * n + 6] = H[6 * n + 4] = H4_6;

    // ========================================================================
    // H[4][7]: OSS4-OSS7 coupling
    // ========================================================================
    double H4_7 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_b * m2_c) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_f) * W_ef
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_b * m2_c) * delta.ae_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_f) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_c * m2_f) * delta.be_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_b * m2_d) * delta.be_bf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_c) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_d * m2_f) * delta.ce_cf
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_d) * delta.de_df
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_c * m2_f) * delta.de_df;
    H[4 * n + 7] = H[7 * n + 4] = H4_7;

    // ========================================================================
    // H[4][8]: OSS4-OSS8 coupling
    // ========================================================================
    double H4_8 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_c) * W_ab
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_e) * W_ab
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_c * m2_e) * delta.ac_bc
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_d) * delta.ac_bc
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_d * m2_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_c * m2_e) * delta.ae_be
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_a * m2_d) * delta.ae_be
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_c) * delta.af_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_e) * delta.af_bf;
    H[4 * n + 8] = H[8 * n + 4] = H4_8;

    // ========================================================================
    // H[4][9]: OSS4-OSS9 coupling
    // ========================================================================
    double H4_9 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_b) * delta.ac_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_e) * delta.ac_df
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_f) * delta.ac_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_e * m2_f) * delta.ac_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_f) * delta.ad_cf
                   + 0.5 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_b) * delta.af_cd
                   + 0.5 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_e * m2_f) * delta.af_cd;
    H[4 * n + 9] = H[9 * n + 4] = H4_9;

    // ========================================================================
    // H[4][10]: OSS4-OSS10 coupling
    // ========================================================================
    double H4_10 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_c) * W_ef
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_f) * W_ef
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_c * m3_d) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_f) * W_ef
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_c) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_f) * delta.ae_af
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_c * m3_d) * delta.ae_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_f) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_c) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_d * m3_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_c * m3_d) * delta.ce_cf;
    H[4 * n + 10] = H[10 * n + 4] = H4_10;

    // ========================================================================
    // H[4][11]: OSS4-OSS11 coupling
    // ========================================================================
    double H4_11 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_c) * delta.ab_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_e * m3_f) * delta.ab_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_e * m3_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_c) * delta.ad_bf
                   + 0.5 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_c) * delta.af_bd
                   - 0.5 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_e * m3_f) * delta.af_bd
                   - 0.5 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_c) * delta.af_bd
                   + 0.5 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_e * m3_f) * delta.af_bd;
    H[4 * n + 11] = H[11 * n + 4] = H4_11;

    // ========================================================================
    // H[4][12]: OSS4-OSS12 coupling
    // ========================================================================
    double H4_12 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_b) * W_ac
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_e) * W_ac
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_d) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_e) * W_ac
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_a * m3_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_d * m3_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_a * m3_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_b) * delta.af_cf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_e) * delta.af_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_d) * delta.af_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_e) * delta.af_cf;
    H[4 * n + 12] = H[12 * n + 4] = H4_12;

    // ========================================================================
    // H[4][13]: OSS4-OSS13 coupling
    // ========================================================================
    double H4_13 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_b * m4_c) * W_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_b * m4_e) * W_df
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_f) * W_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_e * m4_f) * W_df
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_b * m4_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_b * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_f) * delta.ad_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_e * m4_f) * delta.ad_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_c * m4_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_e * m4_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_b * m4_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_b * m4_e) * delta.bd_bf;
    H[4 * n + 13] = H[13 * n + 4] = H4_13;

    // ========================================================================
    // H[4][14]: OSS4-OSS14 coupling
    // ========================================================================
    double H4_14 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_c) * W_ab
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_e) * W_ab
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_d) * W_ab
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_e) * W_ab
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_c * m4_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_d * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_a * m4_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_a * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_c) * delta.af_bf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_e) * delta.af_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_d) * delta.af_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_e) * delta.af_bf;
    H[4 * n + 14] = H[14 * n + 4] = H4_14;

    // ========================================================================
    // H[4][15]: OSS4-OSS15 coupling
    // ========================================================================
    double H4_15 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_b) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_d * m4_f) * delta.ae_cf
                   + 0.5 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_b) * delta.af_ce
                   - 0.5 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_b) * delta.af_ce
                   - 0.5 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_d * m4_f) * delta.af_ce
                   + 0.5 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_f) * delta.af_ce;
    H[4 * n + 15] = H[15 * n + 4] = H4_15;

    // ========================================================================
    // H[4][16]: OSS4-OSS16 coupling
    // ========================================================================
    double H4_16 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_c) * W_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_e * m5_f) * W_df
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_e * m5_f) * delta.ad_af
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_e * m5_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_b * m5_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_c * m5_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_b * m5_f) * delta.de_ef
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_c * m5_e) * delta.de_ef;
    H[4 * n + 16] = H[16 * n + 4] = H4_16;

    // ========================================================================
    // H[4][17]: OSS4-OSS17 coupling
    // ========================================================================
    double H4_17 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_c) * delta.ab_ef
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_c * m5_d) * delta.ab_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_c * m5_d) * delta.ae_bf
                   + 0.5 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_c) * delta.af_be
                   + 0.5 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_f) * delta.af_be;
    H[4 * n + 17] = H[17 * n + 4] = H4_17;

    // ========================================================================
    // H[4][18]: OSS4-OSS18 coupling
    // ========================================================================
    double H4_18 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_b) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_e) * W_ac
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_e) * delta.ab_bc
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_b * m5_d) * delta.ab_bc
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_a * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_d * m5_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_b) * delta.af_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_e) * delta.af_cf;
    H[4 * n + 18] = H[18 * n + 4] = H4_18;

    // ========================================================================
    // H[4][19]: OSS4-DES1 coupling
    // ========================================================================
    double H4_19 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[4 * n + 19] = H[19 * n + 4] = H4_19;

    // ========================================================================
    // H[4][20]: OSS4-DES2 coupling
    // ========================================================================
    double H4_20 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   - 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_b * n0_d * n0_f) * W_af;
    H[4 * n + 20] = H[20 * n + 4] = H4_20;

    // ========================================================================
    // H[4][21]: OSS4-DES3 coupling
    // ========================================================================
    double H4_21 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   - 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af;
    H[4 * n + 21] = H[21 * n + 4] = H4_21;

    // ========================================================================
    // H[4][22]: OSS4-TOSS_SPS1_0 coupling
    // ========================================================================
    double H4_22 = 0.5 * std::sqrt(m1_b * m1_e) * delta.bc_de
                   + 0.5 * std::sqrt(m1_c * m1_d) * delta.bc_de
                   - 0.5 * std::sqrt(m1_b * m1_c) * delta.bd_ce
                   + 0.5 * std::sqrt(m1_b * m1_e) * delta.bd_ce
                   + 0.5 * std::sqrt(m1_c * m1_d) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_d * m1_e) * delta.bd_ce
                   + std::sqrt(m1_b * m1_c) * delta.be_cd
                   + std::sqrt(m1_d * m1_e) * delta.be_cd;
    H[4 * n + 22] = H[22 * n + 4] = H4_22;

    // ========================================================================
    // H[4][23]: OSS4-TOSS_SPS1_1 coupling
    // ========================================================================
    double H4_23 = (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b * m1_e) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_c * m1_d) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b * m1_c) * delta.bd_ce
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b * m1_e) * delta.bd_ce
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_c * m1_d) * delta.bd_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_d * m1_e) * delta.bd_ce;
    H[4 * n + 23] = H[23 * n + 4] = H4_23;

    // H[4][24]: OSS4-TOSS_SPS1_2 = 0
    H[4 * n + 24] = H[24 * n + 4] = 0.0;

    // H[4][25]: OSS4-TOSS_SPS1_3 = 0
    H[4 * n + 25] = H[25 * n + 4] = 0.0;

    // ========================================================================
    // H[5][6]: OSS5-OSS6 coupling
    // ========================================================================
    double H5_6 = -0.25 * m1_a * std::sqrt(m1_b * m1_c) * delta.bc_de
                   - 0.25 * m1_a * std::sqrt(m1_d * m1_e) * delta.bc_de
                   - 0.25 * m1_f * std::sqrt(m1_b * m1_c) * delta.bc_de
                   - 0.25 * m1_f * std::sqrt(m1_d * m1_e) * delta.bc_de
                   + 0.5 * m1_a * std::sqrt(m1_b * m1_c) * delta.bd_ce
                   - 0.5 * m1_a * std::sqrt(m1_b * m1_e) * delta.bd_ce
                   - 0.5 * m1_a * std::sqrt(m1_c * m1_d) * delta.bd_ce
                   + 0.5 * m1_a * std::sqrt(m1_d * m1_e) * delta.bd_ce
                   + 0.5 * m1_f * std::sqrt(m1_b * m1_c) * delta.bd_ce
                   - 0.5 * m1_f * std::sqrt(m1_b * m1_e) * delta.bd_ce
                   - 0.5 * m1_f * std::sqrt(m1_c * m1_d) * delta.bd_ce
                   + 0.5 * m1_f * std::sqrt(m1_d * m1_e) * delta.bd_ce
                   + 0.25 * m1_a * std::sqrt(m1_b * m1_e) * delta.be_cd
                   + 0.25 * m1_a * std::sqrt(m1_c * m1_d) * delta.be_cd
                   + 0.25 * m1_f * std::sqrt(m1_b * m1_e) * delta.be_cd
                   + 0.25 * m1_f * std::sqrt(m1_c * m1_d) * delta.be_cd;
    H[5 * n + 6] = H[6 * n + 5] = H5_6;

    // ========================================================================
    // H[5][7]: OSS5-OSS7 coupling
    // ========================================================================
    double H5_7 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_b * m2_c) * delta.ab_de
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_b * m2_d) * delta.ab_de
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_c * m2_f) * delta.ab_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_f) * delta.ab_de
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_b * m2_d) * delta.ad_be
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_c * m2_f) * delta.ad_be
                   + 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_b * m2_c) * delta.ae_bd
                   + 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_f) * delta.ae_bd;
    H[5 * n + 7] = H[7 * n + 5] = H5_7;

    // ========================================================================
    // H[5][8]: OSS5-OSS8 coupling
    // ========================================================================
    double H5_8 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_c) * W_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_e) * W_df
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_d * m2_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_a * m2_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_d) * delta.cd_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_c * m2_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_a * m2_d) * delta.de_ef
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_c * m2_e) * delta.de_ef;
    H[5 * n + 8] = H[8 * n + 5] = H5_8;

    // ========================================================================
    // H[5][9]: OSS5-OSS9 coupling
    // ========================================================================
    double H5_9 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_b) * W_bc
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_e * m2_f) * W_bc
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_b * m2_e) * delta.ab_ac
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_a * m2_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_e * m2_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_a * m2_b) * delta.be_ce
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_e * m2_f) * delta.be_ce
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_b * m2_e) * delta.bf_cf;
    H[5 * n + 9] = H[9 * n + 5] = H5_9;

    // ========================================================================
    // H[5][10]: OSS5-OSS10 coupling
    // ========================================================================
    double H5_10 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_b * m3_c) * delta.ab_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_f) * delta.ab_de
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_d) * delta.ad_be
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_b * m3_f) * delta.ad_be
                   + 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_b * m3_c) * delta.ae_bd
                   - 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_d) * delta.ae_bd
                   - 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_b * m3_f) * delta.ae_bd
                   + 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_f) * delta.ae_bd;
    H[5 * n + 10] = H[10 * n + 5] = H5_10;

    // ========================================================================
    // H[5][11]: OSS5-OSS11 coupling
    // ========================================================================
    double H5_11 = -0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[13]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[14]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[17]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[59]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[60]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[63]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 102]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 106]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 10]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 118]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 123]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[si_base_ + 130]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[si_base_ + 131]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 132]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 133]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 134]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 135]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[si_base_ + 136]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[si_base_ + 137]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 147]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 151]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 166]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[si_base_ + 16]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 171]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 17]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[si_base_ + 182]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[si_base_ + 183]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 184]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 185]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 18]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 253]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 254]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 255]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 256]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 264]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 265]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 272]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 273]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[si_base_ + 274]
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[si_base_ + 277]
                   + 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[si_base_ + 278]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 31]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 32]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 33]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 34]
                   + 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c) * E_micro[si_base_ + 5]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 95]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[si_base_ + 96]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[si_base_ + 97]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[si_base_ + 98]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[si_base_ + 9];
    H[5 * n + 11] = H[11 * n + 5] = H5_11;

    // ========================================================================
    // H[5][12]: OSS5-OSS12 coupling
    // ========================================================================
    double H5_12 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_b) * delta.bc_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_e) * delta.bc_df
                   + 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_b) * delta.bd_cf
                   - 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_d) * delta.bd_cf
                   - 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_b * m3_e) * delta.bd_cf
                   + 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_d) * delta.bf_cd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_b * m3_e) * delta.bf_cd;
    H[5 * n + 12] = H[12 * n + 5] = H5_12;

    // ========================================================================
    // H[5][13]: OSS5-OSS13 coupling
    // ========================================================================
    double H5_13 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_b * m4_c) * W_ab
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_b * m4_e) * W_ab
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_f) * W_ab
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_e * m4_f) * W_ab
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_b * m4_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_b * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_e * m4_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_c * m4_f) * delta.af_bf
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_e * m4_f) * delta.af_bf
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_b * m4_c) * delta.af_bf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_b * m4_e) * delta.af_bf;
    H[5 * n + 13] = H[13 * n + 5] = H5_13;

    // ========================================================================
    // H[5][14]: OSS5-OSS14 coupling
    // ========================================================================
    double H5_14 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_c) * W_df
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_e) * W_df
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_d) * W_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_e) * W_df
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_c * m4_d) * delta.ad_af
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_d * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_a * m4_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_a * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_d) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_e) * delta.bd_bf;
    H[5 * n + 14] = H[14 * n + 5] = H5_14;

    // ========================================================================
    // H[5][15]: OSS5-OSS15 coupling
    // ========================================================================
    double H5_15 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_b) * delta.bc_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_f) * delta.bc_de
                   + 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_b) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_b) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_d * m4_f) * delta.bd_ce
                   + 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_b) * delta.be_cd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_d * m4_f) * delta.be_cd;
    H[5 * n + 15] = H[15 * n + 5] = H5_15;

    // ========================================================================
    // H[5][16]: OSS5-OSS16 coupling
    // ========================================================================
    double H5_16 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_b * m5_c) * W_ab
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_e * m5_f) * W_ab
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_c * m5_e) * delta.ac_bc
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_f) * delta.ac_bc
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_b * m5_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_e * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_c * m5_e) * delta.ae_be
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_b * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_e * m5_f) * delta.af_bf
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_c) * delta.af_bf;
    H[5 * n + 16] = H[16 * n + 5] = H5_16;

    // ========================================================================
    // H[5][17]: OSS5-OSS17 coupling
    // ========================================================================
    double H5_17 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_c) * W_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_f) * W_de
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_c * m5_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_a * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_c) * delta.bd_be
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_d * m5_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_f) * delta.df_ef
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_c * m5_d) * delta.df_ef;
    H[5 * n + 17] = H[17 * n + 5] = H5_17;

    // ========================================================================
    // H[5][18]: OSS5-OSS18 coupling
    // ========================================================================
    double H5_18 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_b) * delta.bc_df
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_e) * delta.bc_df
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_d) * delta.bc_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_e) * delta.bc_df
                   + 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_b) * delta.bd_cf
                   + 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_e) * delta.bf_cd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_d) * delta.bf_cd;
    H[5 * n + 18] = H[18 * n + 5] = H5_18;

    // ========================================================================
    // H[5][19]: OSS5-DES1 coupling
    // ========================================================================
    double H5_19 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_a * n0_b * n0_c) * W_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_a * n0_d * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_de;
    H[5 * n + 19] = H[19 * n + 5] = H5_19;

    // ========================================================================
    // H[5][20]: OSS5-DES2 coupling
    // ========================================================================
    double H5_20 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_d) * W_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_de
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_de;
    H[5 * n + 20] = H[20 * n + 5] = H5_20;

    // ========================================================================
    // H[5][21]: OSS5-DES3 coupling
    // ========================================================================
    double H5_21 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_c * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_de
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_de;
    H[5 * n + 21] = H[21 * n + 5] = H5_21;

    // ========================================================================
    // H[5][22]: OSS5-TOSS_SPS1_0 coupling
    // ========================================================================
    double H5_22 = -0.25 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   - 0.25 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * delta.ae_cf
                   - 0.5 * std::sqrt(m1_a * m1_c) * delta.af_ce
                   + 0.5 * std::sqrt(m1_a * m1_e) * delta.af_ce
                   + 0.5 * std::sqrt(m1_c * m1_f) * delta.af_ce
                   - 0.5 * std::sqrt(m1_e * m1_f) * delta.af_ce;
    H[5 * n + 22] = H[22 * n + 5] = H5_22;

    // ========================================================================
    // H[5][23]: OSS5-TOSS_SPS1_1 coupling
    // ========================================================================
    double H5_23 = 0.433012701892219 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   + 0.433012701892219 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   - 0.433012701892219 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   - 0.433012701892219 * std::sqrt(m1_e * m1_f) * delta.ae_cf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_a * m1_c) * delta.af_ce
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_a * m1_e) * delta.af_ce
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_c * m1_f) * delta.af_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_e * m1_f) * delta.af_ce;
    H[5 * n + 23] = H[23 * n + 5] = H5_23;

    // ========================================================================
    // H[5][24]: OSS5-TOSS_SPS1_2 coupling
    // ========================================================================
    double H5_24 = -0.433012701892219 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   - 0.433012701892219 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   - 0.433012701892219 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   - 0.433012701892219 * std::sqrt(m1_e * m1_f) * delta.ae_cf;
    H[5 * n + 24] = H[24 * n + 5] = H5_24;

    // ========================================================================
    // H[5][25]: OSS5-TOSS_SPS1_3 coupling
    // ========================================================================
    double H5_25 = 0.749999999999999 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   + 0.749999999999999 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   + 0.75 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   + 0.75 * std::sqrt(m1_e * m1_f) * delta.ae_cf;
    H[5 * n + 25] = H[25 * n + 5] = H5_25;

    // H[5][26]: OSS5-TOSS_SPS1_4 = 0
    H[5 * n + 26] = H[26 * n + 5] = 0.0;

    // ========================================================================
    // H[6][7]: OSS6-OSS7 coupling
    // ========================================================================
    double H6_7 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_c) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_f) * W_ac
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_b * m2_d) * delta.ab_bc
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_c * m2_f) * delta.ab_bc
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_c * m2_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_d * m2_f) * delta.af_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_b * m2_c) * delta.af_cf;
    H[6 * n + 7] = H[7 * n + 6] = H6_7;

    // ========================================================================
    // H[6][8]: OSS6-OSS8 coupling
    // ========================================================================
    double H6_8 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_c) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_d) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_c * m2_e) * delta.bc_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_e) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_d) * delta.be_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_c * m2_e) * delta.be_cf
                   + 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_c) * delta.bf_ce
                   + 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_e) * delta.bf_ce;
    H[6 * n + 8] = H[8 * n + 6] = H6_8;

    // ========================================================================
    // H[6][9]: OSS6-OSS9 coupling
    // ========================================================================
    double H6_9 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_b) * W_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_e * m2_f) * W_de
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_a * m2_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_b) * delta.bd_be
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_e * m2_f) * delta.bd_be
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_e * m2_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_f) * delta.df_ef
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_b * m2_e) * delta.df_ef;
    H[6 * n + 9] = H[9 * n + 6] = H6_9;

    // ========================================================================
    // H[6][10]: OSS6-OSS10 coupling
    // ========================================================================
    double H6_10 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_c) * W_ac
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_c * m3_d) * W_ac
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_f) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_f) * W_ac
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_c * m3_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_f) * delta.af_cf
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_d * m3_f) * delta.af_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_c) * delta.af_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_c * m3_d) * delta.af_cf;
    H[6 * n + 10] = H[10 * n + 6] = H6_10;

    // ========================================================================
    // H[6][11]: OSS6-OSS11 coupling
    // ========================================================================
    double H6_11 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_c) * delta.bc_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_e * m3_f) * delta.bc_de
                   + 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_c) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_c) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_e * m3_f) * delta.bd_ce
                   + 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_e * m3_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_c) * delta.be_cd
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_e * m3_f) * delta.be_cd;
    H[6 * n + 11] = H[11 * n + 6] = H6_11;

    // ========================================================================
    // H[6][12]: OSS6-OSS12 coupling
    // ========================================================================
    double H6_12 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_b) * W_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_d) * W_ef
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_e) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_e) * W_ef
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_e) * delta.ae_af
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_d * m3_e) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_a * m3_b) * delta.ae_af
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_a * m3_d) * delta.ae_af
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_d) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_e) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_e) * delta.ce_cf;
    H[6 * n + 12] = H[12 * n + 6] = H6_12;

    // ========================================================================
    // H[6][13]: OSS6-OSS13 coupling
    // ========================================================================
    double H6_13 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_c) * delta.ac_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_e * m4_f) * delta.ac_de
                   + 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_c) * delta.ad_ce
                   - 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_e) * delta.ad_ce
                   - 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_c * m4_f) * delta.ad_ce
                   + 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_e * m4_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_e) * delta.ae_cd
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_c * m4_f) * delta.ae_cd;
    H[6 * n + 13] = H[13 * n + 6] = H6_13;

    // ========================================================================
    // H[6][14]: OSS6-OSS14 coupling
    // ========================================================================
    double H6_14 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_c) * delta.bc_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_e) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_e) * delta.be_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_c * m4_d) * delta.be_cf
                   + 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_c) * delta.bf_ce
                   - 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_e) * delta.bf_ce
                   - 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_c * m4_d) * delta.bf_ce
                   + 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_e) * delta.bf_ce;
    H[6 * n + 14] = H[14 * n + 6] = H6_14;

    // ========================================================================
    // H[6][15]: OSS6-OSS15 coupling
    // ========================================================================
    double H6_15 = 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[12]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[13]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[16]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[58]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[60]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[61]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 108]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 110]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 126]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 12]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 13]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 143]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 161]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 163]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[si_base_ + 16]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 179]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 19]
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b) * E_micro[si_base_ + 1]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[si_base_ + 208]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[si_base_ + 209]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 20]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 210]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 212]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[si_base_ + 213]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[si_base_ + 214]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 217]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 220]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 232]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 233]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 237]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 238]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 261]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 262]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 266]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 267]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[si_base_ + 274]
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[si_base_ + 281]
                   + 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[si_base_ + 282]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 45]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 46]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 50]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[si_base_ + 51]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 61]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 62]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[si_base_ + 65]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[si_base_ + 66]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 68]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 70]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[si_base_ + 72]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[si_base_ + 73]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[si_base_ + 99]
                   + 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b) * E_micro[si_base_];
    H[6 * n + 15] = H[15 * n + 6] = H6_15;

    // ========================================================================
    // H[6][16]: OSS6-OSS16 coupling
    // ========================================================================
    double H6_16 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_b * m5_c) * delta.ac_de
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_c * m5_e) * delta.ac_de
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_b * m5_f) * delta.ac_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_e * m5_f) * delta.ac_de
                   + 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_b * m5_c) * delta.ad_ce
                   + 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_e * m5_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_c * m5_e) * delta.ae_cd
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_b * m5_f) * delta.ae_cd;
    H[6 * n + 16] = H[16 * n + 6] = H6_16;

    // ========================================================================
    // H[6][17]: OSS6-OSS17 coupling
    // ========================================================================
    double H6_17 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_c) * W_bc
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_f) * W_bc
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_c * m5_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_a * m5_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_a * m5_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_d * m5_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_c) * delta.be_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_f) * delta.be_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_c * m5_d) * delta.bf_cf;
    H[6 * n + 17] = H[17 * n + 6] = H6_17;

    // ========================================================================
    // H[6][18]: OSS6-OSS18 coupling
    // ========================================================================
    double H6_18 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_b) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_e) * W_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_d * m5_e) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_a * m5_b) * delta.ae_af
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_e) * delta.be_bf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_b * m5_d) * delta.be_bf
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_e) * delta.ce_cf
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_a * m5_e) * delta.de_df
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_b * m5_d) * delta.de_df;
    H[6 * n + 18] = H[18 * n + 6] = H6_18;

    // ========================================================================
    // H[6][19]: OSS6-DES1 coupling
    // ========================================================================
    double H6_19 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_b * n0_c * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_d * n0_e * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_a * n0_b * n0_c) * W_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_de
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_de;
    H[6 * n + 19] = H[19 * n + 6] = H6_19;

    // ========================================================================
    // H[6][20]: OSS6-DES2 coupling
    // ========================================================================
    double H6_20 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_c * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_d) * W_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_de
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_de
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_de;
    H[6 * n + 20] = H[20 * n + 6] = H6_20;

    // ========================================================================
    // H[6][21]: OSS6-DES3 coupling
    // ========================================================================
    double H6_21 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_d) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_c * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_be
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_de
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_de
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_de;
    H[6 * n + 21] = H[21 * n + 6] = H6_21;

    // ========================================================================
    // H[6][22]: OSS6-TOSS_SPS1_0 coupling
    // ========================================================================
    double H6_22 = -0.25 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   - 0.25 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   + 0.25 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_d * m1_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m1_a * m1_b) * delta.af_bd
                   + 0.5 * std::sqrt(m1_a * m1_d) * delta.af_bd
                   + 0.5 * std::sqrt(m1_b * m1_f) * delta.af_bd
                   - 0.5 * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[6 * n + 22] = H[22 * n + 6] = H6_22;

    // ========================================================================
    // H[6][23]: OSS6-TOSS_SPS1_1 coupling
    // ========================================================================
    double H6_23 = 0.433012701892219 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   + 0.433012701892219 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   - 0.433012701892219 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   - 0.433012701892219 * std::sqrt(m1_d * m1_f) * delta.ad_bf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_a * m1_b) * delta.af_bd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_a * m1_d) * delta.af_bd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b * m1_f) * delta.af_bd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[6 * n + 23] = H[23 * n + 6] = H6_23;

    // ========================================================================
    // H[6][24]: OSS6-TOSS_SPS1_2 coupling
    // ========================================================================
    double H6_24 = -0.433012701892219 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   - 0.433012701892219 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   - 0.433012701892219 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   - 0.433012701892219 * std::sqrt(m1_d * m1_f) * delta.ad_bf;
    H[6 * n + 24] = H[24 * n + 6] = H6_24;

    // ========================================================================
    // H[6][25]: OSS6-TOSS_SPS1_3 coupling
    // ========================================================================
    double H6_25 = -0.25 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   - 0.25 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   - 0.249999999999999 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   - 0.249999999999999 * std::sqrt(m1_d * m1_f) * delta.ad_bf;
    H[6 * n + 25] = H[25 * n + 6] = H6_25;

    // ========================================================================
    // H[6][26]: OSS6-TOSS_SPS1_4 coupling
    // ========================================================================
    double H6_26 = 0.707106781186547 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   + 0.707106781186547 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   + 0.707106781186547 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   + 0.707106781186547 * std::sqrt(m1_d * m1_f) * delta.ad_bf;
    H[6 * n + 26] = H[26 * n + 6] = H6_26;

    // ========================================================================
    // H[7][8]: OSS7-OSS8 coupling
    // ========================================================================
    double H7_8 = -0.25 * m2_c * std::sqrt(m2_a * m2_b) * delta.ab_ef
                   - 0.25 * m2_d * std::sqrt(m2_a * m2_b) * delta.ab_ef
                   - 0.25 * m2_c * std::sqrt(m2_e * m2_f) * delta.ab_ef
                   - 0.25 * m2_d * std::sqrt(m2_e * m2_f) * delta.ab_ef
                   + 0.5 * m2_c * std::sqrt(m2_a * m2_b) * delta.ae_bf
                   + 0.5 * m2_d * std::sqrt(m2_a * m2_b) * delta.ae_bf
                   - 0.5 * m2_c * std::sqrt(m2_a * m2_f) * delta.ae_bf
                   - 0.5 * m2_d * std::sqrt(m2_a * m2_f) * delta.ae_bf
                   - 0.5 * m2_c * std::sqrt(m2_b * m2_e) * delta.ae_bf
                   - 0.5 * m2_d * std::sqrt(m2_b * m2_e) * delta.ae_bf
                   + 0.5 * m2_c * std::sqrt(m2_e * m2_f) * delta.ae_bf
                   + 0.5 * m2_d * std::sqrt(m2_e * m2_f) * delta.ae_bf
                   + 0.25 * m2_c * std::sqrt(m2_a * m2_f) * delta.af_be
                   + 0.25 * m2_d * std::sqrt(m2_a * m2_f) * delta.af_be
                   + 0.25 * m2_c * std::sqrt(m2_b * m2_e) * delta.af_be
                   + 0.25 * m2_d * std::sqrt(m2_b * m2_e) * delta.af_be;
    H[7 * n + 8] = H[8 * n + 7] = H7_8;

    // ========================================================================
    // H[7][9]: OSS7-OSS9 coupling
    // ========================================================================
    double H7_9 = -0.25 * m2_b * std::sqrt(m2_a * m2_c) * delta.ac_de
                   - 0.25 * m2_f * std::sqrt(m2_a * m2_c) * delta.ac_de
                   - 0.25 * m2_b * std::sqrt(m2_d * m2_e) * delta.ac_de
                   - 0.25 * m2_f * std::sqrt(m2_d * m2_e) * delta.ac_de
                   + 0.25 * m2_b * std::sqrt(m2_a * m2_d) * delta.ad_ce
                   + 0.25 * m2_f * std::sqrt(m2_a * m2_d) * delta.ad_ce
                   + 0.25 * m2_b * std::sqrt(m2_c * m2_e) * delta.ad_ce
                   + 0.25 * m2_f * std::sqrt(m2_c * m2_e) * delta.ad_ce
                   + 0.5 * m2_b * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   - 0.5 * m2_b * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   + 0.5 * m2_f * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   - 0.5 * m2_f * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   - 0.5 * m2_b * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   + 0.5 * m2_b * std::sqrt(m2_d * m2_e) * delta.ae_cd
                   - 0.5 * m2_f * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   + 0.5 * m2_f * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[7 * n + 9] = H[9 * n + 7] = H7_9;

    // ========================================================================
    // H[7][10]: OSS7-OSS10 coupling
    // ========================================================================
    double H7_10 = -0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[33]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[34]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[36]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[37]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[40]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[43]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 108]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 109]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 127]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 129]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 133]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 134]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 138]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[si_base_ + 142]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 143]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 161]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 162]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 180]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[si_base_ + 181]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 185]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 189]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 196]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 197]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 202]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 203]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 208]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 209]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[si_base_ + 210]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[si_base_ + 212]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 215]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 216]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[si_base_ + 218]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[si_base_ + 221]
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[si_base_ + 222]
                   + 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[si_base_ + 223]
                   + 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c) * E_micro[si_base_ + 59]
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c) * E_micro[si_base_ + 60]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[si_base_ + 61]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[si_base_ + 62]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 65]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 66]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[si_base_ + 67]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[si_base_ + 69]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 74]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 75]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 80]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 81]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 86]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[si_base_ + 87]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 93]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 95]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[si_base_ + 99];
    H[7 * n + 10] = H[10 * n + 7] = H7_10;

    // ========================================================================
    // H[7][11]: OSS7-OSS11 coupling
    // ========================================================================
    double H7_11 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_c) * delta.ab_de
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_e * m3_f) * delta.ab_de
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_e) * delta.ad_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_a * m3_f) * delta.ad_be
                   + 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_c) * delta.ae_bd
                   - 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_e) * delta.ae_bd
                   - 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_a * m3_f) * delta.ae_bd
                   + 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_e * m3_f) * delta.ae_bd;
    H[7 * n + 11] = H[11 * n + 7] = H7_11;

    // ========================================================================
    // H[7][12]: OSS7-OSS12 coupling
    // ========================================================================
    double H7_12 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_e) * delta.ac_ef
                   + 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_b) * delta.ae_cf
                   - 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_e) * delta.ae_cf
                   - 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_a * m3_d) * delta.ae_cf
                   + 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_e) * delta.af_ce
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_a * m3_d) * delta.af_ce;
    H[7 * n + 12] = H[12 * n + 7] = H7_12;

    // ========================================================================
    // H[7][13]: OSS7-OSS13 coupling
    // ========================================================================
    double H7_13 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_c) * W_de
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_e) * W_de
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_c * m4_f) * W_de
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_e * m4_f) * W_de
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_c * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_e * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_e) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_e * m4_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_c * m4_f) * delta.cd_ce;
    H[7 * n + 13] = H[13 * n + 7] = H7_13;

    // ========================================================================
    // H[7][14]: OSS7-OSS14 coupling
    // ========================================================================
    double H7_14 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_e) * delta.ab_ef
                   + 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_c) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_d * m4_e) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_c) * delta.ae_bf
                   + 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_d * m4_e) * delta.af_be
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_c) * delta.af_be;
    H[7 * n + 14] = H[14 * n + 7] = H7_14;

    // ========================================================================
    // H[7][15]: OSS7-OSS15 coupling
    // ========================================================================
    double H7_15 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_b) * W_ac
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_d) * W_ac
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_a * m4_b) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_d * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_a * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_f) * delta.ae_ce;
    H[7 * n + 15] = H[15 * n + 7] = H7_15;

    // ========================================================================
    // H[7][16]: OSS7-OSS16 coupling
    // ========================================================================
    double H7_16 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_b * m5_c) * W_de
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_e * m5_f) * W_de
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_b * m5_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_e * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_c * m5_e) * delta.bd_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_b * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_e * m5_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_f) * delta.df_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_c * m5_e) * delta.df_ef;
    H[7 * n + 16] = H[16 * n + 7] = H7_16;

    // ========================================================================
    // H[7][17]: OSS7-OSS17 coupling
    // ========================================================================
    double H7_17 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_c) * W_ab
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_f) * W_ab
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_c * m5_d) * delta.ac_bc
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_f) * delta.ac_bc
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_c * m5_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_a * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_c) * delta.ae_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_d * m5_f) * delta.af_bf
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_c) * delta.af_bf;
    H[7 * n + 17] = H[17 * n + 7] = H7_17;

    // ========================================================================
    // H[7][18]: OSS7-OSS18 coupling
    // ========================================================================
    double H7_18 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_b) * delta.ac_ef
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_d) * delta.ac_ef
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_e) * delta.ac_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_e) * delta.ac_ef
                   + 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_b) * delta.ae_cf
                   + 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_d) * delta.af_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_e) * delta.af_ce;
    H[7 * n + 18] = H[18 * n + 7] = H7_18;

    // ========================================================================
    // H[7][19]: OSS7-DES1 coupling
    // ========================================================================
    double H7_19 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_be
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_be
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_ef
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_ef;
    H[7 * n + 19] = H[19 * n + 7] = H7_19;

    // ========================================================================
    // H[7][20]: OSS7-DES2 coupling
    // ========================================================================
    double H7_20 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ae
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_be
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_ef
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_ef;
    H[7 * n + 20] = H[20 * n + 7] = H7_20;

    // ========================================================================
    // H[7][21]: OSS7-DES3 coupling
    // ========================================================================
    double H7_21 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ae
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_c) * W_ae
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_ef
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_ef;
    H[7 * n + 21] = H[21 * n + 7] = H7_21;

    // ========================================================================
    // H[7][22]: OSS7-TOSS_SPS1_0 coupling
    // ========================================================================
    double H7_22 = -0.25 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   - 0.25 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   + 0.25 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_d * m2_f) * delta.bd_cf
                   - 0.5 * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   + 0.5 * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   + 0.5 * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   - 0.5 * std::sqrt(m2_d * m2_f) * delta.bf_cd;
    H[7 * n + 22] = H[22 * n + 7] = H7_22;

    // ========================================================================
    // H[7][23]: OSS7-TOSS_SPS1_1 coupling
    // ========================================================================
    double H7_23 = -0.433012701892219 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   - 0.433012701892219 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   - 0.433012701892219 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   - 0.433012701892219 * std::sqrt(m2_d * m2_f) * delta.bd_cf;
    H[7 * n + 23] = H[23 * n + 7] = H7_23;

    // ========================================================================
    // H[7][24]: OSS7-TOSS_SPS1_2 coupling
    // ========================================================================
    double H7_24 = 0.433012701892219 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   + 0.433012701892219 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   - 0.433012701892219 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   - 0.433012701892219 * std::sqrt(m2_d * m2_f) * delta.bd_cf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_d * m2_f) * delta.bf_cd;
    H[7 * n + 24] = H[24 * n + 7] = H7_24;

    // ========================================================================
    // H[7][25]: OSS7-TOSS_SPS1_3 coupling
    // ========================================================================
    double H7_25 = 0.749999999999999 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   + 0.749999999999999 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   + 0.75 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   + 0.75 * std::sqrt(m2_d * m2_f) * delta.bd_cf;
    H[7 * n + 25] = H[25 * n + 7] = H7_25;

    // H[7][26]: OSS7-TOSS_SPS1_4 = 0
    H[7 * n + 26] = H[26 * n + 7] = 0.0;

    // ========================================================================
    // H[8][9]: OSS8-OSS9 coupling
    // ========================================================================
    double H8_9 = -0.25 * m2_a * std::sqrt(m2_b * m2_c) * delta.bc_df
                   - 0.25 * m2_a * std::sqrt(m2_d * m2_f) * delta.bc_df
                   - 0.25 * m2_e * std::sqrt(m2_b * m2_c) * delta.bc_df
                   - 0.25 * m2_e * std::sqrt(m2_d * m2_f) * delta.bc_df
                   + 0.25 * m2_a * std::sqrt(m2_b * m2_d) * delta.bd_cf
                   + 0.25 * m2_a * std::sqrt(m2_c * m2_f) * delta.bd_cf
                   + 0.25 * m2_e * std::sqrt(m2_b * m2_d) * delta.bd_cf
                   + 0.25 * m2_e * std::sqrt(m2_c * m2_f) * delta.bd_cf
                   + 0.5 * m2_a * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   - 0.5 * m2_a * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   - 0.5 * m2_a * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   + 0.5 * m2_a * std::sqrt(m2_d * m2_f) * delta.bf_cd
                   + 0.5 * m2_e * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   - 0.5 * m2_e * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   - 0.5 * m2_e * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   + 0.5 * m2_e * std::sqrt(m2_d * m2_f) * delta.bf_cd;
    H[8 * n + 9] = H[9 * n + 8] = H8_9;

    // ========================================================================
    // H[8][10]: OSS8-OSS10 coupling
    // ========================================================================
    double H8_10 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_b * m3_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_f) * delta.ab_ef
                   + 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_b * m3_c) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_d * m3_f) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_c) * delta.ae_bf
                   + 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_d * m3_f) * delta.af_be
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_c) * delta.af_be;
    H[8 * n + 10] = H[10 * n + 8] = H8_10;

    // ========================================================================
    // H[8][11]: OSS8-OSS11 coupling
    // ========================================================================
    double H8_11 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_c) * W_df
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_f) * W_df
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_c * m3_e) * W_df
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_e * m3_f) * W_df
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_c * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_e * m3_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_e * m3_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_c * m3_e) * delta.cd_cf;
    H[8 * n + 11] = H[11 * n + 8] = H8_11;

    // ========================================================================
    // H[8][12]: OSS8-OSS12 coupling
    // ========================================================================
    double H8_12 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_b) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_d) * W_bc
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_e) * W_bc
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_e) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_d) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_d * m3_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_b * m3_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_b) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_d) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_e) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_e) * delta.bf_cf;
    H[8 * n + 12] = H[12 * n + 8] = H8_12;

    // ========================================================================
    // H[8][13]: OSS8-OSS13 coupling
    // ========================================================================
    double H8_13 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_b * m4_c) * delta.ab_df
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_e * m4_f) * delta.ab_df
                   + 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_b * m4_c) * delta.ad_bf
                   - 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_b * m4_e) * delta.ad_bf
                   + 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_e * m4_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_f) * delta.af_bd
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_b * m4_e) * delta.af_bd;
    H[8 * n + 13] = H[13 * n + 8] = H8_13;

    // ========================================================================
    // H[8][14]: OSS8-OSS14 coupling
    // ========================================================================
    double H8_14 = 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[32]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[33]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[35]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[36]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[39]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[42]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 100]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 107]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 111]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 11]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 124]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 128]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 12]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 130]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 137]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 141]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[si_base_ + 142]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 146]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[si_base_ + 14]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 159]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 165]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 178]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[si_base_ + 17]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[si_base_ + 181]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 183]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 187]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 19]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 21]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 248]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 249]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 253]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 255]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 260]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 261]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[si_base_ + 263]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[si_base_ + 264]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 266]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 268]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 26]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[si_base_ + 270]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[si_base_ + 272]
                   + 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[si_base_ + 275]
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[si_base_ + 276]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 27]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 31]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[si_base_ + 33]
                   + 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c) * E_micro[si_base_ + 7]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[si_base_ + 8]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 94]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[si_base_ + 97]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[si_base_ + 9];
    H[8 * n + 14] = H[14 * n + 8] = H8_14;

    // ========================================================================
    // H[8][15]: OSS8-OSS15 coupling
    // ========================================================================
    double H8_15 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_b) * delta.bc_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_f) * delta.bc_ef
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_f) * delta.be_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_b * m4_d) * delta.be_cf
                   + 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_b) * delta.bf_ce
                   - 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_f) * delta.bf_ce
                   - 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_b * m4_d) * delta.bf_ce
                   + 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_f) * delta.bf_ce;
    H[8 * n + 15] = H[15 * n + 8] = H8_15;

    // ========================================================================
    // H[8][16]: OSS8-OSS16 coupling
    // ========================================================================
    double H8_16 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_b * m5_c) * delta.ab_df
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_b * m5_f) * delta.ab_df
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_c * m5_e) * delta.ab_df
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_e * m5_f) * delta.ab_df
                   + 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_b * m5_c) * delta.ad_bf
                   + 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_e * m5_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_b * m5_f) * delta.af_bd
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_c * m5_e) * delta.af_bd;
    H[8 * n + 16] = H[16 * n + 8] = H8_16;

    // ========================================================================
    // H[8][17]: OSS8-OSS17 coupling
    // ========================================================================
    double H8_17 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_c) * W_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_f) * W_ef
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_d * m5_f) * delta.ae_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_a * m5_c) * delta.ae_af
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_c) * delta.be_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_f) * delta.be_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_c * m5_d) * delta.ce_cf
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_a * m5_f) * delta.de_df
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_c * m5_d) * delta.de_df;
    H[8 * n + 17] = H[17 * n + 8] = H8_17;

    // ========================================================================
    // H[8][18]: OSS8-OSS18 coupling
    // ========================================================================
    double H8_18 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_b) * W_bc
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_e) * W_bc
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_b * m5_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_a * m5_e) * delta.ab_ac
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_a * m5_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_d * m5_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_e) * delta.be_ce
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_b * m5_d) * delta.be_ce
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_b) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_e) * delta.bf_cf;
    H[8 * n + 18] = H[18 * n + 8] = H8_18;

    // ========================================================================
    // H[8][19]: OSS8-DES1 coupling
    // ========================================================================
    double H8_19 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_c * n0_e) * W_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_d * n0_e) * W_bf
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_ef
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_ef
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_ef
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_ef;
    H[8 * n + 19] = H[19 * n + 8] = H8_19;

    // ========================================================================
    // H[8][20]: OSS8-DES2 coupling
    // ========================================================================
    double H8_20 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * W_bf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_b * n0_c * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_b * n0_d * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_af
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_af
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_ef
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_ef
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_ef;
    H[8 * n + 20] = H[20 * n + 8] = H8_20;

    // ========================================================================
    // H[8][21]: OSS8-DES3 coupling
    // ========================================================================
    double H8_21 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bf
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_c) * W_bf
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_af
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_ef
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_ef
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_ef;
    H[8 * n + 21] = H[21 * n + 8] = H8_21;

    // ========================================================================
    // H[8][22]: OSS8-TOSS_SPS1_0 coupling
    // ========================================================================
    double H8_22 = -0.25 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   - 0.25 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   + 0.25 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_d * m2_e) * delta.ad_ce
                   - 0.5 * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   + 0.5 * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   + 0.5 * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   - 0.5 * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[8 * n + 22] = H[22 * n + 8] = H8_22;

    // ========================================================================
    // H[8][23]: OSS8-TOSS_SPS1_1 coupling
    // ========================================================================
    double H8_23 = -0.433012701892219 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   - 0.433012701892219 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   - 0.433012701892219 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   - 0.433012701892219 * std::sqrt(m2_d * m2_e) * delta.ad_ce;
    H[8 * n + 23] = H[23 * n + 8] = H8_23;

    // ========================================================================
    // H[8][24]: OSS8-TOSS_SPS1_2 coupling
    // ========================================================================
    double H8_24 = 0.433012701892219 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   + 0.433012701892219 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   - 0.433012701892219 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   - 0.433012701892219 * std::sqrt(m2_d * m2_e) * delta.ad_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[8 * n + 24] = H[24 * n + 8] = H8_24;

    // ========================================================================
    // H[8][25]: OSS8-TOSS_SPS1_3 coupling
    // ========================================================================
    double H8_25 = -0.25 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   - 0.25 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   - 0.249999999999999 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   - 0.249999999999999 * std::sqrt(m2_d * m2_e) * delta.ad_ce;
    H[8 * n + 25] = H[25 * n + 8] = H8_25;

    // ========================================================================
    // H[8][26]: OSS8-TOSS_SPS1_4 coupling
    // ========================================================================
    double H8_26 = 0.707106781186547 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   + 0.707106781186547 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   + 0.707106781186547 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   + 0.707106781186547 * std::sqrt(m2_d * m2_e) * delta.ad_ce;
    H[8 * n + 26] = H[26 * n + 8] = H8_26;

    // ========================================================================
    // H[9][10]: OSS9-OSS10 coupling
    // ========================================================================
    double H9_10 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_b * m3_c) * delta.ac_de
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_f) * delta.ac_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_d * m3_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_c) * delta.ad_ce
                   + 0.5 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_b * m3_c) * delta.ae_cd
                   - 0.5 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_d * m3_f) * delta.ae_cd
                   - 0.5 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_c) * delta.ae_cd
                   + 0.5 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_f) * delta.ae_cd;
    H[9 * n + 10] = H[10 * n + 9] = H9_10;

    // ========================================================================
    // H[9][11]: OSS9-OSS11 coupling
    // ========================================================================
    double H9_11 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_c) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_f) * W_bc
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_c * m3_e) * W_bc
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_e * m3_f) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_c * m3_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_e * m3_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_c) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_e * m3_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_c * m3_e) * delta.bf_cf;
    H[9 * n + 11] = H[11 * n + 9] = H9_11;

    // ========================================================================
    // H[9][12]: OSS9-OSS12 coupling
    // ========================================================================
    double H9_12 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_b) * W_df
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_d) * W_df
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_e) * W_df
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_e) * W_df
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_d) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_b) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_d * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_b * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_d) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_e) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_e) * delta.cd_cf;
    H[9 * n + 12] = H[12 * n + 9] = H9_12;

    // ========================================================================
    // H[9][13]: OSS9-OSS13 coupling
    // ========================================================================
    double H9_13 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_c) * W_ac
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_c * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_e) * W_ac
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_e * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_c * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_e * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_e * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_c * m4_f) * delta.ae_ce;
    H[9 * n + 13] = H[13 * n + 9] = H9_13;

    // ========================================================================
    // H[9][14]: OSS9-OSS14 coupling
    // ========================================================================
    double H9_14 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_c) * delta.bc_df
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_e) * delta.bc_df
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_c) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_d * m4_e) * delta.bd_cf
                   + 0.5 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_c) * delta.bf_cd
                   - 0.5 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_c) * delta.bf_cd
                   - 0.5 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_d * m4_e) * delta.bf_cd
                   + 0.5 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_e) * delta.bf_cd;
    H[9 * n + 14] = H[14 * n + 9] = H9_14;

    // ========================================================================
    // H[9][15]: OSS9-OSS15 coupling
    // ========================================================================
    double H9_15 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_b) * W_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_f) * W_de
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_d) * W_de
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_f) * W_de
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_d * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_a * m4_b) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_a * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_d) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_f) * delta.cd_ce;
    H[9 * n + 15] = H[15 * n + 9] = H9_15;

    // ========================================================================
    // H[9][16]: OSS9-OSS16 coupling
    // ========================================================================
    double H9_16 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_c) * W_ac
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_e * m5_f) * W_ac
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_b * m5_f) * delta.ab_bc
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_c * m5_e) * delta.ab_bc
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_e * m5_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_e * m5_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_b * m5_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_f) * delta.af_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_c * m5_e) * delta.af_cf;
    H[9 * n + 16] = H[16 * n + 9] = H9_16;

    // ========================================================================
    // H[9][17]: OSS9-OSS17 coupling
    // ========================================================================
    double H9_17 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_c) * delta.bc_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_f) * delta.bc_de
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_c * m5_d) * delta.bc_de
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_f) * delta.bc_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_c * m5_d) * delta.bd_ce
                   + 0.5 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_c) * delta.be_cd
                   + 0.5 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_f) * delta.be_cd;
    H[9 * n + 17] = H[17 * n + 9] = H9_17;

    // ========================================================================
    // H[9][18]: OSS9-OSS18 coupling
    // ========================================================================
    double H9_18 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_b) * W_df
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_e) * W_df
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_d) * delta.ad_af
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_a * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_b) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_d * m5_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_e) * delta.de_ef
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_b * m5_d) * delta.de_ef;
    H[9 * n + 18] = H[18 * n + 9] = H9_18;

    // ========================================================================
    // H[9][19]: OSS9-DES1 coupling
    // ========================================================================
    double H9_19 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   - 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * W_cd;
    H[9 * n + 19] = H[19 * n + 9] = H9_19;

    // ========================================================================
    // H[9][20]: OSS9-DES2 coupling
    // ========================================================================
    double H9_20 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   - 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd;
    H[9 * n + 20] = H[20 * n + 9] = H9_20;

    // ========================================================================
    // H[9][21]: OSS9-DES3 coupling
    // ========================================================================
    double H9_21 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[9 * n + 21] = H[21 * n + 9] = H9_21;

    // ========================================================================
    // H[9][22]: OSS9-TOSS_SPS1_0 coupling
    // ========================================================================
    double H9_22 = 0.5 * std::sqrt(m2_a * m2_f) * delta.ab_ef
                   + 0.5 * std::sqrt(m2_b * m2_e) * delta.ab_ef
                   - 0.5 * std::sqrt(m2_a * m2_b) * delta.ae_bf
                   + 0.5 * std::sqrt(m2_a * m2_f) * delta.ae_bf
                   + 0.5 * std::sqrt(m2_b * m2_e) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_e * m2_f) * delta.ae_bf
                   + std::sqrt(m2_a * m2_b) * delta.af_be
                   + std::sqrt(m2_e * m2_f) * delta.af_be;
    H[9 * n + 22] = H[22 * n + 9] = H9_22;

    // H[9][23]: OSS9-TOSS_SPS1_1 = 0
    H[9 * n + 23] = H[23 * n + 9] = 0.0;

    // ========================================================================
    // H[9][24]: OSS9-TOSS_SPS1_2 coupling
    // ========================================================================
    double H9_24 = (std::sqrt(3.0) / 2.0) * std::sqrt(m2_a * m2_f) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_b * m2_e) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_a * m2_b) * delta.ae_bf
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m2_a * m2_f) * delta.ae_bf
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m2_b * m2_e) * delta.ae_bf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_e * m2_f) * delta.ae_bf;
    H[9 * n + 24] = H[24 * n + 9] = H9_24;

    // H[9][25]: OSS9-TOSS_SPS1_3 = 0
    H[9 * n + 25] = H[25 * n + 9] = 0.0;

    // H[9][26]: OSS9-TOSS_SPS1_4 = 0
    H[9 * n + 26] = H[26 * n + 9] = 0.0;

    // ========================================================================
    // H[10][11]: OSS10-OSS11 coupling
    // ========================================================================
    double H10_11 = -0.25 * m3_c * std::sqrt(m3_a * m3_b) * delta.ab_de
                   - 0.25 * m3_f * std::sqrt(m3_a * m3_b) * delta.ab_de
                   - 0.25 * m3_c * std::sqrt(m3_d * m3_e) * delta.ab_de
                   - 0.25 * m3_f * std::sqrt(m3_d * m3_e) * delta.ab_de
                   + 0.25 * m3_c * std::sqrt(m3_a * m3_d) * delta.ad_be
                   + 0.25 * m3_f * std::sqrt(m3_a * m3_d) * delta.ad_be
                   + 0.25 * m3_c * std::sqrt(m3_b * m3_e) * delta.ad_be
                   + 0.25 * m3_f * std::sqrt(m3_b * m3_e) * delta.ad_be
                   + 0.5 * m3_c * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   + 0.5 * m3_f * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   - 0.5 * m3_c * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   - 0.5 * m3_f * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   - 0.5 * m3_c * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   - 0.5 * m3_f * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   + 0.5 * m3_c * std::sqrt(m3_d * m3_e) * delta.ae_bd
                   + 0.5 * m3_f * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[10 * n + 11] = H[11 * n + 10] = H10_11;

    // ========================================================================
    // H[10][12]: OSS10-OSS12 coupling
    // ========================================================================
    double H10_12 = -0.25 * m3_b * std::sqrt(m3_a * m3_c) * delta.ac_ef
                   - 0.25 * m3_d * std::sqrt(m3_a * m3_c) * delta.ac_ef
                   - 0.25 * m3_b * std::sqrt(m3_e * m3_f) * delta.ac_ef
                   - 0.25 * m3_d * std::sqrt(m3_e * m3_f) * delta.ac_ef
                   + 0.5 * m3_b * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   - 0.5 * m3_b * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   + 0.5 * m3_d * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   - 0.5 * m3_d * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   - 0.5 * m3_b * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   + 0.5 * m3_b * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   - 0.5 * m3_d * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   + 0.5 * m3_d * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   + 0.25 * m3_b * std::sqrt(m3_a * m3_f) * delta.af_ce
                   + 0.25 * m3_d * std::sqrt(m3_a * m3_f) * delta.af_ce
                   + 0.25 * m3_b * std::sqrt(m3_c * m3_e) * delta.af_ce
                   + 0.25 * m3_d * std::sqrt(m3_c * m3_e) * delta.af_ce;
    H[10 * n + 12] = H[12 * n + 10] = H10_12;

    // ========================================================================
    // H[10][13]: OSS10-OSS13 coupling
    // ========================================================================
    double H10_13 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_c) * W_de
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_e * m4_f) * W_de
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_e * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_e * m4_f) * delta.bd_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_b * m4_c) * delta.bd_be
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_e) * delta.cd_ce
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_c * m4_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_b * m4_e) * delta.df_ef
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_c * m4_f) * delta.df_ef;
    H[10 * n + 13] = H[13 * n + 10] = H10_13;

    // ========================================================================
    // H[10][14]: OSS10-OSS14 coupling
    // ========================================================================
    double H10_14 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_c) * delta.ab_ef
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_e) * delta.ab_ef
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_c * m4_d) * delta.ab_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_e) * delta.ab_ef
                   + 0.5 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_c) * delta.ae_bf
                   + 0.5 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_e) * delta.af_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_c * m4_d) * delta.af_be;
    H[10 * n + 14] = H[14 * n + 10] = H10_14;

    // ========================================================================
    // H[10][15]: OSS10-OSS15 coupling
    // ========================================================================
    double H10_15 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_b) * W_ac
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_f) * W_ac
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_f) * delta.ab_bc
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_b * m4_d) * delta.ab_bc
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_a * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_b) * delta.af_cf
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_d * m4_f) * delta.af_cf;
    H[10 * n + 15] = H[15 * n + 10] = H10_15;

    // ========================================================================
    // H[10][16]: OSS10-OSS16 coupling
    // ========================================================================
    double H10_16 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_b * m5_c) * W_de
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_b * m5_f) * W_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_e) * W_de
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_e * m5_f) * W_de
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_b * m5_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_b * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_e * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_c * m5_e) * delta.bd_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_e * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_b * m5_c) * delta.bd_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_b * m5_f) * delta.bd_be;
    H[10 * n + 16] = H[16 * n + 10] = H10_16;

    // ========================================================================
    // H[10][17]: OSS10-OSS17 coupling
    // ========================================================================
    double H10_17 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_c) * W_ab
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_d) * W_ab
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_c * m5_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_d * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_a * m5_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_a * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_c) * delta.ae_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_d) * delta.ae_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_f) * delta.ae_be;
    H[10 * n + 17] = H[17 * n + 10] = H10_17;

    // ========================================================================
    // H[10][18]: OSS10-OSS18 coupling
    // ========================================================================
    double H10_18 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_e) * delta.ac_ef
                   + 0.5 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_b) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_b) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_d * m5_e) * delta.ae_cf
                   + 0.5 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_b) * delta.af_ce
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_d * m5_e) * delta.af_ce;
    H[10 * n + 18] = H[18 * n + 10] = H10_18;

    // ========================================================================
    // H[10][19]: OSS10-DES1 coupling
    // ========================================================================
    double H10_19 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_be
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ad_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.ad_de
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_ef;
    H[10 * n + 19] = H[19 * n + 10] = H10_19;

    // ========================================================================
    // H[10][20]: OSS10-DES2 coupling
    // ========================================================================
    double H10_20 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ae
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ad_de
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.ad_de
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_ef;
    H[10 * n + 20] = H[20 * n + 10] = H10_20;

    // ========================================================================
    // H[10][21]: OSS10-DES3 coupling
    // ========================================================================
    double H10_21 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_be
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ad_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ad_de
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_ef;
    H[10 * n + 21] = H[21 * n + 10] = H10_21;

    // ========================================================================
    // H[10][22]: OSS10-TOSS_SPS1_0 coupling
    // ========================================================================
    double H10_22 = -0.25 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   - 0.25 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   + 0.25 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   - 0.25 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   - 0.25 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_b * m3_c) * delta.bf_cd
                   - 0.5 * std::sqrt(m3_d * m3_f) * delta.bf_cd;
    H[10 * n + 22] = H[22 * n + 10] = H10_22;

    // ========================================================================
    // H[10][23]: OSS10-TOSS_SPS1_1 coupling
    // ========================================================================
    double H10_23 = -0.433012701892219 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   - 0.433012701892219 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   - 0.433012701892219 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   + 0.433012701892219 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   + 0.433012701892219 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   - 0.433012701892219 * std::sqrt(m3_d * m3_f) * delta.bd_cf;
    H[10 * n + 23] = H[23 * n + 10] = H10_23;

    // ========================================================================
    // H[10][24]: OSS10-TOSS_SPS1_2 coupling
    // ========================================================================
    double H10_24 = 0.433012701892219 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   + 0.433012701892219 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   - 0.433012701892219 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   + 0.433012701892219 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   + 0.433012701892219 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   - 0.433012701892219 * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m3_b * m3_c) * delta.bf_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m3_d * m3_f) * delta.bf_cd;
    H[10 * n + 24] = H[24 * n + 10] = H10_24;

    // ========================================================================
    // H[10][25]: OSS10-TOSS_SPS1_3 coupling
    // ========================================================================
    double H10_25 = 0.749999999999999 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   + 0.749999999999999 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   + 0.75 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   - 0.75 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   - 0.75 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   + 0.75 * std::sqrt(m3_d * m3_f) * delta.bd_cf;
    H[10 * n + 25] = H[25 * n + 10] = H10_25;

    // H[10][26]: OSS10-TOSS_SPS1_4 = 0
    H[10 * n + 26] = H[26 * n + 10] = 0.0;

    // ========================================================================
    // H[11][12]: OSS11-OSS12 coupling
    // ========================================================================
    double H11_12 = -0.25 * m3_a * std::sqrt(m3_b * m3_c) * delta.bc_df
                   - 0.25 * m3_a * std::sqrt(m3_d * m3_f) * delta.bc_df
                   - 0.25 * m3_e * std::sqrt(m3_b * m3_c) * delta.bc_df
                   - 0.25 * m3_e * std::sqrt(m3_d * m3_f) * delta.bc_df
                   + 0.5 * m3_a * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   - 0.5 * m3_a * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   - 0.5 * m3_a * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   + 0.5 * m3_a * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   + 0.5 * m3_e * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   - 0.5 * m3_e * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   - 0.5 * m3_e * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   + 0.5 * m3_e * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   + 0.25 * m3_a * std::sqrt(m3_b * m3_f) * delta.bf_cd
                   + 0.25 * m3_a * std::sqrt(m3_c * m3_d) * delta.bf_cd
                   + 0.25 * m3_e * std::sqrt(m3_b * m3_f) * delta.bf_cd
                   + 0.25 * m3_e * std::sqrt(m3_c * m3_d) * delta.bf_cd;
    H[11 * n + 12] = H[12 * n + 11] = H11_12;

    // ========================================================================
    // H[11][13]: OSS11-OSS13 coupling
    // ========================================================================
    double H11_13 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_b * m4_c) * W_ab
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_e * m4_f) * W_ab
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_c * m4_f) * delta.ac_bc
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_e) * delta.ac_bc
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_b * m4_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_e * m4_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_e * m4_f) * delta.ae_be
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_c) * delta.ae_be
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_c * m4_f) * delta.af_bf
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_b * m4_e) * delta.af_bf;
    H[11 * n + 13] = H[13 * n + 11] = H11_13;

    // ========================================================================
    // H[11][14]: OSS11-OSS14 coupling
    // ========================================================================
    double H11_14 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_c) * W_df
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_e) * W_df
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_c * m4_d) * delta.ad_af
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_a * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_d * m4_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_e) * delta.de_ef
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_c * m4_d) * delta.de_ef;
    H[11 * n + 14] = H[14 * n + 11] = H11_14;

    // ========================================================================
    // H[11][15]: OSS11-OSS15 coupling
    // ========================================================================
    double H11_15 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_b) * delta.bc_de
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_f) * delta.bc_de
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_d) * delta.bc_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_f) * delta.bc_de
                   + 0.5 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_b) * delta.bd_ce
                   + 0.5 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_f) * delta.be_cd
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_d) * delta.be_cd;
    H[11 * n + 15] = H[15 * n + 11] = H11_15;

    // ========================================================================
    // H[11][16]: OSS11-OSS16 coupling
    // ========================================================================
    double H11_16 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_b * m5_c) * W_ab
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_b * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_e) * W_ab
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_e * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_b * m5_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_b * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_e * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_c * m5_e) * delta.ae_be
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_e * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_b * m5_c) * delta.ae_be
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_b * m5_f) * delta.ae_be;
    H[11 * n + 16] = H[16 * n + 11] = H11_16;

    // ========================================================================
    // H[11][17]: OSS11-OSS17 coupling
    // ========================================================================
    double H11_17 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_c) * W_de
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_f) * W_de
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_d) * W_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_f) * W_de
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_c * m5_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_d * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_a * m5_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_a * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_c) * delta.bd_be
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_d) * delta.bd_be
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_f) * delta.bd_be;
    H[11 * n + 17] = H[17 * n + 11] = H11_17;

    // ========================================================================
    // H[11][18]: OSS11-OSS18 coupling
    // ========================================================================
    double H11_18 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_b) * delta.bc_df
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_e) * delta.bc_df
                   + 0.5 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_b) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_b) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_d * m5_e) * delta.bd_cf
                   + 0.5 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_b) * delta.bf_cd
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_d * m5_e) * delta.bf_cd;
    H[11 * n + 18] = H[18 * n + 11] = H11_18;

    // ========================================================================
    // H[11][19]: OSS11-DES1 coupling
    // ========================================================================
    double H11_19 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * W_bd
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_de
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bf_df
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bf_df;
    H[11 * n + 19] = H[19 * n + 11] = H11_19;

    // ========================================================================
    // H[11][20]: OSS11-DES2 coupling
    // ========================================================================
    double H11_20 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * W_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_ad
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.bf_df
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.bf_df;
    H[11 * n + 20] = H[20 * n + 11] = H11_20;

    // ========================================================================
    // H[11][21]: OSS11-DES3 coupling
    // ========================================================================
    double H11_21 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * W_bd
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_ad
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.bf_df
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.bf_df;
    H[11 * n + 21] = H[21 * n + 11] = H11_21;

    // ========================================================================
    // H[11][22]: OSS11-TOSS_SPS1_0 coupling
    // ========================================================================
    double H11_22 = -0.25 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   - 0.25 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   + 0.25 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   - 0.25 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   - 0.25 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_a * m3_c) * delta.af_ce
                   - 0.5 * std::sqrt(m3_e * m3_f) * delta.af_ce;
    H[11 * n + 22] = H[22 * n + 11] = H11_22;

    // ========================================================================
    // H[11][23]: OSS11-TOSS_SPS1_1 coupling
    // ========================================================================
    double H11_23 = 0.433012701892219 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   + 0.433012701892219 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   - 0.433012701892219 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   + 0.433012701892219 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   + 0.433012701892219 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   - 0.433012701892219 * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m3_a * m3_c) * delta.af_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m3_e * m3_f) * delta.af_ce;
    H[11 * n + 23] = H[23 * n + 11] = H11_23;

    // ========================================================================
    // H[11][24]: OSS11-TOSS_SPS1_2 coupling
    // ========================================================================
    double H11_24 = -0.433012701892219 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   - 0.433012701892219 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   - 0.433012701892219 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   + 0.433012701892219 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   + 0.433012701892219 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   - 0.433012701892219 * std::sqrt(m3_e * m3_f) * delta.ae_cf;
    H[11 * n + 24] = H[24 * n + 11] = H11_24;

    // ========================================================================
    // H[11][25]: OSS11-TOSS_SPS1_3 coupling
    // ========================================================================
    double H11_25 = 0.749999999999999 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   + 0.749999999999999 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   + 0.75 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   - 0.75 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   - 0.75 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   + 0.75 * std::sqrt(m3_e * m3_f) * delta.ae_cf;
    H[11 * n + 25] = H[25 * n + 11] = H11_25;

    // H[11][26]: OSS11-TOSS_SPS1_4 = 0
    H[11 * n + 26] = H[26 * n + 11] = 0.0;

    // ========================================================================
    // H[12][13]: OSS12-OSS13 coupling
    // ========================================================================
    double H12_13 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_b * m4_c) * delta.ac_df
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_c * m4_f) * delta.ac_df
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_b * m4_e) * delta.ac_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_e * m4_f) * delta.ac_df
                   + 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_b * m4_c) * delta.ad_cf
                   + 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_e * m4_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_c * m4_f) * delta.af_cd
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_b * m4_e) * delta.af_cd;
    H[12 * n + 13] = H[13 * n + 12] = H12_13;

    // ========================================================================
    // H[12][14]: OSS12-OSS14 coupling
    // ========================================================================
    double H12_14 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_c) * W_bc
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_e) * W_bc
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_c * m4_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_a * m4_e) * delta.ab_ac
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_a * m4_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_d * m4_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_e) * delta.be_ce
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_c * m4_d) * delta.be_ce
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_c) * delta.bf_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_e) * delta.bf_cf;
    H[12 * n + 14] = H[14 * n + 12] = H12_14;

    // ========================================================================
    // H[12][15]: OSS12-OSS15 coupling
    // ========================================================================
    double H12_15 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_b) * W_ef
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_f) * W_ef
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_d * m4_f) * delta.ae_af
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_a * m4_b) * delta.ae_af
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_f) * delta.be_bf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_b * m4_d) * delta.be_bf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_f) * delta.ce_cf
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_a * m4_f) * delta.de_df
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_b * m4_d) * delta.de_df;
    H[12 * n + 15] = H[15 * n + 12] = H12_15;

    // ========================================================================
    // H[12][16]: OSS12-OSS16 coupling
    // ========================================================================
    double H12_16 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_c) * delta.ac_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_e * m5_f) * delta.ac_df
                   + 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_c) * delta.ad_cf
                   - 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_f) * delta.ad_cf
                   - 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_c * m5_e) * delta.ad_cf
                   + 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_e * m5_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_f) * delta.af_cd
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_c * m5_e) * delta.af_cd;
    H[12 * n + 16] = H[16 * n + 12] = H12_16;

    // ========================================================================
    // H[12][17]: OSS12-OSS17 coupling
    // ========================================================================
    double H12_17 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_c) * delta.bc_ef
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_f) * delta.bc_ef
                   + 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_c) * delta.be_cf
                   - 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_f) * delta.be_cf
                   - 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_c * m5_d) * delta.be_cf
                   + 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_f) * delta.be_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_f) * delta.bf_ce
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_c * m5_d) * delta.bf_ce;
    H[12 * n + 17] = H[17 * n + 12] = H12_17;

    // ========================================================================
    // H[12][18]: OSS12-OSS18 coupling
    // ========================================================================
    double H12_18 = 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[24]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[25]
                   + 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[28]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[46]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[47]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[50]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 100]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 107]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 112]
                   + 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 11]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 125]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 12]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 145]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 158]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 15]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 165]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 178]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 18]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 207]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 208]
                   + 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 20]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 214]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 216]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 219]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 22]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 231]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 232]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 235]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 237]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 260]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 261]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 263]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 264]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 267]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 269]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 271]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 273]
                   + 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 279]
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[si_base_ + 280]
                   + 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 3]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 44]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 45]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 48]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[si_base_ + 50]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 64]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 65]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[si_base_ + 71]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 73]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 75]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 8]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[si_base_ + 9];
    H[12 * n + 18] = H[18 * n + 12] = H12_18;

    // ========================================================================
    // H[12][19]: OSS12-DES1 coupling
    // ========================================================================
    double H12_19 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_af
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_df
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ce_ef
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ce_ef;
    H[12 * n + 19] = H[19 * n + 12] = H12_19;

    // ========================================================================
    // H[12][20]: OSS12-DES2 coupling
    // ========================================================================
    double H12_20 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_b * n0_d * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_af
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_df
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ce_ef
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ce_ef;
    H[12 * n + 20] = H[20 * n + 12] = H12_20;

    // ========================================================================
    // H[12][21]: OSS12-DES3 coupling
    // ========================================================================
    double H12_21 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_af
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_bf
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_bf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ce_ef
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.ce_ef;
    H[12 * n + 21] = H[21 * n + 12] = H12_21;

    // ========================================================================
    // H[12][22]: OSS12-TOSS_SPS1_0 coupling
    // ========================================================================
    double H12_22 = -0.25 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.25 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.5 * std::sqrt(m3_a * m3_b) * delta.ad_be
                   - 0.5 * std::sqrt(m3_d * m3_e) * delta.ad_be
                   + 0.25 * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   - 0.25 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   - 0.25 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   + 0.25 * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[12 * n + 22] = H[22 * n + 12] = H12_22;

    // ========================================================================
    // H[12][23]: OSS12-TOSS_SPS1_1 coupling
    // ========================================================================
    double H12_23 = -0.433012701892219 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   + 0.433012701892219 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   + 0.433012701892219 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   - 0.433012701892219 * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[12 * n + 23] = H[23 * n + 12] = H12_23;

    // ========================================================================
    // H[12][24]: OSS12-TOSS_SPS1_2 coupling
    // ========================================================================
    double H12_24 = -0.433012701892219 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   + 0.433012701892219 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   + 0.433012701892219 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   - 0.433012701892219 * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[12 * n + 24] = H[24 * n + 12] = H12_24;

    // ========================================================================
    // H[12][25]: OSS12-TOSS_SPS1_3 coupling
    // ========================================================================
    double H12_25 = 0.25 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   + 0.25 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.5 * std::sqrt(m3_a * m3_b) * delta.ad_be
                   - 0.5 * std::sqrt(m3_d * m3_e) * delta.ad_be
                   + 0.75 * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   - 0.75 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   - 0.75 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   + 0.75 * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[12 * n + 25] = H[25 * n + 12] = H12_25;

    // ========================================================================
    // H[12][26]: OSS12-TOSS_SPS1_4 coupling
    // ========================================================================
    double H12_26 = -0.707106781186546 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.707106781186546 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.707106781186546 * std::sqrt(m3_a * m3_b) * delta.ad_be
                   - 0.707106781186546 * std::sqrt(m3_d * m3_e) * delta.ad_be;
    H[12 * n + 26] = H[26 * n + 12] = H12_26;

    // ========================================================================
    // H[13][14]: OSS13-OSS14 coupling
    // ========================================================================
    double H13_14 = -0.25 * m4_c * std::sqrt(m4_a * m4_b) * delta.ab_df
                   - 0.25 * m4_e * std::sqrt(m4_a * m4_b) * delta.ab_df
                   - 0.25 * m4_c * std::sqrt(m4_d * m4_f) * delta.ab_df
                   - 0.25 * m4_e * std::sqrt(m4_d * m4_f) * delta.ab_df
                   + 0.5 * m4_c * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   + 0.5 * m4_e * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   - 0.5 * m4_c * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   - 0.5 * m4_e * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   - 0.5 * m4_c * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   - 0.5 * m4_e * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   + 0.5 * m4_c * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   + 0.5 * m4_e * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   + 0.25 * m4_c * std::sqrt(m4_a * m4_f) * delta.af_bd
                   + 0.25 * m4_e * std::sqrt(m4_a * m4_f) * delta.af_bd
                   + 0.25 * m4_c * std::sqrt(m4_b * m4_d) * delta.af_bd
                   + 0.25 * m4_e * std::sqrt(m4_b * m4_d) * delta.af_bd;
    H[13 * n + 14] = H[14 * n + 13] = H13_14;

    // ========================================================================
    // H[13][15]: OSS13-OSS15 coupling
    // ========================================================================
    double H13_15 = -0.25 * m4_b * std::sqrt(m4_a * m4_c) * delta.ac_de
                   - 0.25 * m4_f * std::sqrt(m4_a * m4_c) * delta.ac_de
                   - 0.25 * m4_b * std::sqrt(m4_d * m4_e) * delta.ac_de
                   - 0.25 * m4_f * std::sqrt(m4_d * m4_e) * delta.ac_de
                   + 0.5 * m4_b * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   - 0.5 * m4_b * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   + 0.5 * m4_f * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   - 0.5 * m4_f * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   - 0.5 * m4_b * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   + 0.5 * m4_b * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   - 0.5 * m4_f * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   + 0.5 * m4_f * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   + 0.25 * m4_b * std::sqrt(m4_a * m4_e) * delta.ae_cd
                   + 0.25 * m4_f * std::sqrt(m4_a * m4_e) * delta.ae_cd
                   + 0.25 * m4_b * std::sqrt(m4_c * m4_d) * delta.ae_cd
                   + 0.25 * m4_f * std::sqrt(m4_c * m4_d) * delta.ae_cd;
    H[13 * n + 15] = H[15 * n + 13] = H13_15;

    // ========================================================================
    // H[13][16]: OSS13-OSS16 coupling
    // ========================================================================
    double H13_16 = -0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[25]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[26]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[29]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[47]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[48]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[51]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 102]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 106]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 118]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 123]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 130]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 131]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 132]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 133]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 138]
                   - 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 139]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 140]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 141]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 152]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 157]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 172]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 176]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 186]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 187]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 188]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 189]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 200]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 201]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 202]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 203]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 211]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 212]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 219]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 220]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 221]
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 224]
                   + 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[si_base_ + 225]
                   + 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 57]
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 58]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 62]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 63]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 69]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 70]
                   - 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 71]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 84]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 85]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 86]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[si_base_ + 87]
                   - 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 95]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[si_base_ + 96]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 97]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[si_base_ + 98];
    H[13 * n + 16] = H[16 * n + 13] = H13_16;

    // ========================================================================
    // H[13][17]: OSS13-OSS17 coupling
    // ========================================================================
    double H13_17 = -0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_c) * delta.ab_de
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_f) * delta.ab_de
                   + 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_c) * delta.ad_be
                   - 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_d) * delta.ad_be
                   - 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_a * m5_f) * delta.ad_be
                   + 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_f) * delta.ad_be
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_d) * delta.ae_bd
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_a * m5_f) * delta.ae_bd;
    H[13 * n + 17] = H[17 * n + 13] = H13_17;

    // ========================================================================
    // H[13][18]: OSS13-OSS18 coupling
    // ========================================================================
    double H13_18 = -0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_b) * delta.ac_df
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_e) * delta.ac_df
                   + 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_b) * delta.ad_cf
                   - 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_d) * delta.ad_cf
                   - 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_a * m5_e) * delta.ad_cf
                   + 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_d) * delta.af_cd
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_a * m5_e) * delta.af_cd;
    H[13 * n + 18] = H[18 * n + 13] = H13_18;

    // ========================================================================
    // H[13][19]: OSS13-DES1 coupling
    // ========================================================================
    double H13_19 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ad
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ad
                   + 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_bd
                   - 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.ae_de
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ae_de
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_df
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_df;
    H[13 * n + 19] = H[19 * n + 13] = H13_19;

    // ========================================================================
    // H[13][20]: OSS13-DES2 coupling
    // ========================================================================
    double H13_20 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ad
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ad
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ae_de
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ae_de
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_df;
    H[13 * n + 20] = H[20 * n + 13] = H13_20;

    // ========================================================================
    // H[13][21]: OSS13-DES3 coupling
    // ========================================================================
    double H13_21 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ad
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ad
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_bd
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_cd
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_cd
                   + 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ae_de
                   - 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ae_de
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_df;
    H[13 * n + 21] = H[21 * n + 13] = H13_21;

    // ========================================================================
    // H[13][22]: OSS13-TOSS_SPS1_0 coupling
    // ========================================================================
    double H13_22 = -0.25 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.25 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - 0.5 * std::sqrt(m4_b * m4_c) * delta.be_cf
                   - 0.5 * std::sqrt(m4_e * m4_f) * delta.be_cf
                   + 0.25 * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   - 0.25 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   - 0.25 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   + 0.25 * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[13 * n + 22] = H[22 * n + 13] = H13_22;

    // ========================================================================
    // H[13][23]: OSS13-TOSS_SPS1_1 coupling
    // ========================================================================
    double H13_23 = -0.433012701892219 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   + 0.433012701892219 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   + 0.433012701892219 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   - 0.433012701892219 * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[13 * n + 23] = H[23 * n + 13] = H13_23;

    // ========================================================================
    // H[13][24]: OSS13-TOSS_SPS1_2 coupling
    // ========================================================================
    double H13_24 = -0.433012701892219 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   + 0.433012701892219 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   + 0.433012701892219 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   - 0.433012701892219 * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[13 * n + 24] = H[24 * n + 13] = H13_24;

    // ========================================================================
    // H[13][25]: OSS13-TOSS_SPS1_3 coupling
    // ========================================================================
    double H13_25 = -0.749999999999999 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.749999999999999 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - 0.5 * std::sqrt(m4_b * m4_c) * delta.be_cf
                   - 0.5 * std::sqrt(m4_e * m4_f) * delta.be_cf
                   - 0.249999999999999 * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   + 0.249999999999999 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   + 0.249999999999999 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   - 0.249999999999999 * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[13 * n + 25] = H[25 * n + 13] = H13_25;

    // ========================================================================
    // H[13][26]: OSS13-TOSS_SPS1_4 coupling
    // ========================================================================
    double H13_26 = -0.707106781186546 * std::sqrt(m4_b * m4_c) * delta.be_cf
                   - 0.707106781186546 * std::sqrt(m4_e * m4_f) * delta.be_cf
                   + 0.707106781186547 * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   - 0.707106781186547 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   - 0.707106781186547 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   + 0.707106781186547 * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[13 * n + 26] = H[26 * n + 13] = H13_26;

    // ========================================================================
    // H[14][15]: OSS14-OSS15 coupling
    // ========================================================================
    double H14_15 = -0.25 * m4_a * std::sqrt(m4_b * m4_c) * delta.bc_ef
                   - 0.25 * m4_a * std::sqrt(m4_e * m4_f) * delta.bc_ef
                   - 0.25 * m4_d * std::sqrt(m4_b * m4_c) * delta.bc_ef
                   - 0.25 * m4_d * std::sqrt(m4_e * m4_f) * delta.bc_ef
                   + 0.25 * m4_a * std::sqrt(m4_b * m4_e) * delta.be_cf
                   + 0.25 * m4_a * std::sqrt(m4_c * m4_f) * delta.be_cf
                   + 0.25 * m4_d * std::sqrt(m4_b * m4_e) * delta.be_cf
                   + 0.25 * m4_d * std::sqrt(m4_c * m4_f) * delta.be_cf
                   + 0.5 * m4_a * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   - 0.5 * m4_a * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   - 0.5 * m4_a * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   + 0.5 * m4_a * std::sqrt(m4_e * m4_f) * delta.bf_ce
                   + 0.5 * m4_d * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   - 0.5 * m4_d * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   - 0.5 * m4_d * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   + 0.5 * m4_d * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[14 * n + 15] = H[15 * n + 14] = H14_15;

    // ========================================================================
    // H[14][16]: OSS14-OSS16 coupling
    // ========================================================================
    double H14_16 = -0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_b * m5_c) * delta.ab_df
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_e * m5_f) * delta.ab_df
                   + 0.5 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_b * m5_c) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_e * m5_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_c) * delta.ad_bf
                   + 0.5 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_e * m5_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_e * m5_f) * delta.af_bd
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_c) * delta.af_bd;
    H[14 * n + 16] = H[16 * n + 14] = H14_16;

    // ========================================================================
    // H[14][17]: OSS14-OSS17 coupling
    // ========================================================================
    double H14_17 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_c) * W_ef
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_f) * W_ef
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_c * m5_d) * W_ef
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_f) * W_ef
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_c) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_f) * delta.be_bf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_c * m5_d) * delta.be_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_f) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_c) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_d * m5_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_c * m5_d) * delta.ce_cf;
    H[14 * n + 17] = H[17 * n + 14] = H14_17;

    // ========================================================================
    // H[14][18]: OSS14-OSS18 coupling
    // ========================================================================
    double H14_18 = -0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_b) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_e) * W_bc
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_d) * W_bc
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_e) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_e) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_b) * delta.be_ce
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_d * m5_e) * delta.be_ce
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_b * m5_d) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_b) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_e) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_d) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_e) * delta.bf_cf;
    H[14 * n + 18] = H[18 * n + 14] = H14_18;

    // ========================================================================
    // H[14][19]: OSS14-DES1 coupling
    // ========================================================================
    double H14_19 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * W_bf
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_af
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.bd_df
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.bd_df
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_ef
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_ef;
    H[14 * n + 19] = H[19 * n + 14] = H14_19;

    // ========================================================================
    // H[14][20]: OSS14-DES2 coupling
    // ========================================================================
    double H14_20 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_b * n0_d * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_af
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.bd_df
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.bd_df
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_ef
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_ef;
    H[14 * n + 20] = H[20 * n + 14] = H14_20;

    // ========================================================================
    // H[14][21]: OSS14-DES3 coupling
    // ========================================================================
    double H14_21 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_c * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_af
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bd_df
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bd_df
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_ef
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_ef;
    H[14 * n + 21] = H[21 * n + 14] = H14_21;

    // ========================================================================
    // H[14][22]: OSS14-TOSS_SPS1_0 coupling
    // ========================================================================
    double H14_22 = -0.25 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   - 0.25 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   + 0.25 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   - 0.25 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   - 0.25 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_a * m4_c) * delta.ae_cd
                   - 0.5 * std::sqrt(m4_d * m4_e) * delta.ae_cd;
    H[14 * n + 22] = H[22 * n + 14] = H14_22;

    // ========================================================================
    // H[14][23]: OSS14-TOSS_SPS1_1 coupling
    // ========================================================================
    double H14_23 = -0.433012701892219 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   - 0.433012701892219 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   - 0.433012701892219 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   + 0.433012701892219 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   + 0.433012701892219 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   - 0.433012701892219 * std::sqrt(m4_d * m4_e) * delta.ad_ce;
    H[14 * n + 23] = H[23 * n + 14] = H14_23;

    // ========================================================================
    // H[14][24]: OSS14-TOSS_SPS1_2 coupling
    // ========================================================================
    double H14_24 = 0.433012701892219 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   + 0.433012701892219 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   - 0.433012701892219 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   + 0.433012701892219 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   + 0.433012701892219 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   - 0.433012701892219 * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m4_a * m4_c) * delta.ae_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m4_d * m4_e) * delta.ae_cd;
    H[14 * n + 24] = H[24 * n + 14] = H14_24;

    // ========================================================================
    // H[14][25]: OSS14-TOSS_SPS1_3 coupling
    // ========================================================================
    double H14_25 = -0.25 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   - 0.25 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   - 0.249999999999999 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   + 0.249999999999999 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   + 0.249999999999999 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   - 0.249999999999999 * std::sqrt(m4_d * m4_e) * delta.ad_ce;
    H[14 * n + 25] = H[25 * n + 14] = H14_25;

    // ========================================================================
    // H[14][26]: OSS14-TOSS_SPS1_4 coupling
    // ========================================================================
    double H14_26 = 0.707106781186547 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   + 0.707106781186547 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   + 0.707106781186547 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   - 0.707106781186547 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   - 0.707106781186547 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   + 0.707106781186547 * std::sqrt(m4_d * m4_e) * delta.ad_ce;
    H[14 * n + 26] = H[26 * n + 14] = H14_26;

    // ========================================================================
    // H[15][16]: OSS15-OSS16 coupling
    // ========================================================================
    double H15_16 = -0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_b * m5_c) * delta.ac_de
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_e * m5_f) * delta.ac_de
                   + 0.5 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_b * m5_c) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_e * m5_f) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_c) * delta.ad_ce
                   + 0.5 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_e * m5_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_e * m5_f) * delta.ae_cd
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_c) * delta.ae_cd;
    H[15 * n + 16] = H[16 * n + 15] = H15_16;

    // ========================================================================
    // H[15][17]: OSS15-OSS17 coupling
    // ========================================================================
    double H15_17 = -0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_c) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_f) * W_bc
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_c * m5_d) * W_bc
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_f) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_c) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_f) * delta.be_ce
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_c * m5_d) * delta.be_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_f) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_c) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_d * m5_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_c * m5_d) * delta.bf_cf;
    H[15 * n + 17] = H[17 * n + 15] = H15_17;

    // ========================================================================
    // H[15][18]: OSS15-OSS18 coupling
    // ========================================================================
    double H15_18 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_b) * W_ef
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_e) * W_ef
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_d) * W_ef
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_e) * W_ef
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_e) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_b) * delta.be_bf
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_d * m5_e) * delta.be_bf
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_b * m5_d) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_e) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_d) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_e) * delta.ce_cf;
    H[15 * n + 18] = H[18 * n + 15] = H15_18;

    // ========================================================================
    // H[15][19]: OSS15-DES1 coupling
    // ========================================================================
    double H15_19 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_b * n0_c * n0_f) * W_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ce
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_be
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_de
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.cf_ef
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.cf_ef;
    H[15 * n + 19] = H[19 * n + 15] = H15_19;

    // ========================================================================
    // H[15][20]: OSS15-DES2 coupling
    // ========================================================================
    double H15_20 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_c * n0_e) * W_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ce
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_ae
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_be
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_de
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.cf_ef
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.cf_ef;
    H[15 * n + 20] = H[20 * n + 15] = H15_20;

    // ========================================================================
    // H[15][21]: OSS15-DES3 coupling
    // ========================================================================
    double H15_21 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_d) * W_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_ae
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_de
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.cf_ef
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.cf_ef;
    H[15 * n + 21] = H[21 * n + 15] = H15_21;

    // ========================================================================
    // H[15][22]: OSS15-TOSS_SPS1_0 coupling
    // ========================================================================
    double H15_22 = -0.25 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   - 0.25 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   + 0.25 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   - 0.25 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   - 0.25 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   + 0.25 * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_a * m4_b) * delta.af_bd
                   - 0.5 * std::sqrt(m4_d * m4_f) * delta.af_bd;
    H[15 * n + 22] = H[22 * n + 15] = H15_22;

    // ========================================================================
    // H[15][23]: OSS15-TOSS_SPS1_1 coupling
    // ========================================================================
    double H15_23 = 0.433012701892219 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   + 0.433012701892219 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   - 0.433012701892219 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   + 0.433012701892219 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   + 0.433012701892219 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   - 0.433012701892219 * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m4_a * m4_b) * delta.af_bd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m4_d * m4_f) * delta.af_bd;
    H[15 * n + 23] = H[23 * n + 15] = H15_23;

    // ========================================================================
    // H[15][24]: OSS15-TOSS_SPS1_2 coupling
    // ========================================================================
    double H15_24 = -0.433012701892219 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   - 0.433012701892219 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   - 0.433012701892219 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   + 0.433012701892219 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   + 0.433012701892219 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   - 0.433012701892219 * std::sqrt(m4_d * m4_f) * delta.ad_bf;
    H[15 * n + 24] = H[24 * n + 15] = H15_24;

    // ========================================================================
    // H[15][25]: OSS15-TOSS_SPS1_3 coupling
    // ========================================================================
    double H15_25 = -0.25 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   - 0.25 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   - 0.249999999999999 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   + 0.249999999999999 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   + 0.249999999999999 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   - 0.249999999999999 * std::sqrt(m4_d * m4_f) * delta.ad_bf;
    H[15 * n + 25] = H[25 * n + 15] = H15_25;

    // ========================================================================
    // H[15][26]: OSS15-TOSS_SPS1_4 coupling
    // ========================================================================
    double H15_26 = 0.707106781186547 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   + 0.707106781186547 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   + 0.707106781186547 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   - 0.707106781186547 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   - 0.707106781186547 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   + 0.707106781186547 * std::sqrt(m4_d * m4_f) * delta.ad_bf;
    H[15 * n + 26] = H[26 * n + 15] = H15_26;

    // ========================================================================
    // H[16][17]: OSS16-OSS17 coupling
    // ========================================================================
    double H16_17 = -0.25 * m5_c * std::sqrt(m5_a * m5_b) * delta.ab_de
                   - 0.25 * m5_f * std::sqrt(m5_a * m5_b) * delta.ab_de
                   - 0.25 * m5_c * std::sqrt(m5_d * m5_e) * delta.ab_de
                   - 0.25 * m5_f * std::sqrt(m5_d * m5_e) * delta.ab_de
                   + 0.5 * m5_c * std::sqrt(m5_a * m5_b) * delta.ad_be
                   + 0.5 * m5_f * std::sqrt(m5_a * m5_b) * delta.ad_be
                   - 0.5 * m5_c * std::sqrt(m5_a * m5_e) * delta.ad_be
                   - 0.5 * m5_f * std::sqrt(m5_a * m5_e) * delta.ad_be
                   - 0.5 * m5_c * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - 0.5 * m5_f * std::sqrt(m5_b * m5_d) * delta.ad_be
                   + 0.5 * m5_c * std::sqrt(m5_d * m5_e) * delta.ad_be
                   + 0.5 * m5_f * std::sqrt(m5_d * m5_e) * delta.ad_be
                   + 0.25 * m5_c * std::sqrt(m5_a * m5_e) * delta.ae_bd
                   + 0.25 * m5_f * std::sqrt(m5_a * m5_e) * delta.ae_bd
                   + 0.25 * m5_c * std::sqrt(m5_b * m5_d) * delta.ae_bd
                   + 0.25 * m5_f * std::sqrt(m5_b * m5_d) * delta.ae_bd;
    H[16 * n + 17] = H[17 * n + 16] = H16_17;

    // ========================================================================
    // H[16][18]: OSS16-OSS18 coupling
    // ========================================================================
    double H16_18 = -0.25 * m5_b * std::sqrt(m5_a * m5_c) * delta.ac_df
                   - 0.25 * m5_e * std::sqrt(m5_a * m5_c) * delta.ac_df
                   - 0.25 * m5_b * std::sqrt(m5_d * m5_f) * delta.ac_df
                   - 0.25 * m5_e * std::sqrt(m5_d * m5_f) * delta.ac_df
                   + 0.5 * m5_b * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   - 0.5 * m5_b * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   + 0.5 * m5_e * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   - 0.5 * m5_e * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   - 0.5 * m5_b * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   + 0.5 * m5_b * std::sqrt(m5_d * m5_f) * delta.ad_cf
                   - 0.5 * m5_e * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   + 0.5 * m5_e * std::sqrt(m5_d * m5_f) * delta.ad_cf
                   + 0.25 * m5_b * std::sqrt(m5_a * m5_f) * delta.af_cd
                   + 0.25 * m5_e * std::sqrt(m5_a * m5_f) * delta.af_cd
                   + 0.25 * m5_b * std::sqrt(m5_c * m5_d) * delta.af_cd
                   + 0.25 * m5_e * std::sqrt(m5_c * m5_d) * delta.af_cd;
    H[16 * n + 18] = H[18 * n + 16] = H16_18;

    // ========================================================================
    // H[16][19]: OSS16-DES1 coupling
    // ========================================================================
    double H16_19 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * W_ad
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_df
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_df
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_df;
    H[16 * n + 19] = H[19 * n + 16] = H16_19;

    // ========================================================================
    // H[16][20]: OSS16-DES2 coupling
    // ========================================================================
    double H16_20 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ad
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ad
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_b * n0_c) * W_ad
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_df
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_df;
    H[16 * n + 20] = H[20 * n + 16] = H16_20;

    // ========================================================================
    // H[16][21]: OSS16-DES3 coupling
    // ========================================================================
    double H16_21 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * W_ad
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ad
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_df
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_df;
    H[16 * n + 21] = H[21 * n + 16] = H16_21;

    // ========================================================================
    // H[16][22]: OSS16-TOSS_SPS1_0 coupling
    // ========================================================================
    double H16_22 = -0.25 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.25 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.5 * std::sqrt(m5_b * m5_c) * delta.be_cf
                   + 0.5 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   + 0.5 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - 0.5 * std::sqrt(m5_e * m5_f) * delta.be_cf
                   + 0.25 * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   + 0.25 * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[16 * n + 22] = H[22 * n + 16] = H16_22;

    // ========================================================================
    // H[16][23]: OSS16-TOSS_SPS1_1 coupling
    // ========================================================================
    double H16_23 = -0.433012701892219 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   - 0.433012701892219 * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[16 * n + 23] = H[23 * n + 16] = H16_23;

    // ========================================================================
    // H[16][24]: OSS16-TOSS_SPS1_2 coupling
    // ========================================================================
    double H16_24 = -0.433012701892219 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.433012701892219 * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   - 0.433012701892219 * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[16 * n + 24] = H[24 * n + 16] = H16_24;

    // ========================================================================
    // H[16][25]: OSS16-TOSS_SPS1_3 coupling
    // ========================================================================
    double H16_25 = -0.749999999999999 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.749999999999999 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.5 * std::sqrt(m5_b * m5_c) * delta.be_cf
                   + 0.5 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   + 0.5 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - 0.5 * std::sqrt(m5_e * m5_f) * delta.be_cf
                   - 0.249999999999999 * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   - 0.249999999999999 * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[16 * n + 25] = H[25 * n + 16] = H16_25;

    // ========================================================================
    // H[16][26]: OSS16-TOSS_SPS1_4 coupling
    // ========================================================================
    double H16_26 = -0.707106781186546 * std::sqrt(m5_b * m5_c) * delta.be_cf
                   + 0.707106781186546 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   + 0.707106781186546 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - 0.707106781186546 * std::sqrt(m5_e * m5_f) * delta.be_cf
                   + 0.707106781186547 * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   + 0.707106781186547 * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[16 * n + 26] = H[26 * n + 16] = H16_26;

    // ========================================================================
    // H[17][18]: OSS17-OSS18 coupling
    // ========================================================================
    double H17_18 = -0.25 * m5_a * std::sqrt(m5_b * m5_c) * delta.bc_ef
                   - 0.25 * m5_a * std::sqrt(m5_e * m5_f) * delta.bc_ef
                   - 0.25 * m5_d * std::sqrt(m5_b * m5_c) * delta.bc_ef
                   - 0.25 * m5_d * std::sqrt(m5_e * m5_f) * delta.bc_ef
                   + 0.5 * m5_a * std::sqrt(m5_b * m5_c) * delta.be_cf
                   - 0.5 * m5_a * std::sqrt(m5_b * m5_f) * delta.be_cf
                   - 0.5 * m5_a * std::sqrt(m5_c * m5_e) * delta.be_cf
                   + 0.5 * m5_a * std::sqrt(m5_e * m5_f) * delta.be_cf
                   + 0.5 * m5_d * std::sqrt(m5_b * m5_c) * delta.be_cf
                   - 0.5 * m5_d * std::sqrt(m5_b * m5_f) * delta.be_cf
                   - 0.5 * m5_d * std::sqrt(m5_c * m5_e) * delta.be_cf
                   + 0.5 * m5_d * std::sqrt(m5_e * m5_f) * delta.be_cf
                   + 0.25 * m5_a * std::sqrt(m5_b * m5_f) * delta.bf_ce
                   + 0.25 * m5_a * std::sqrt(m5_c * m5_e) * delta.bf_ce
                   + 0.25 * m5_d * std::sqrt(m5_b * m5_f) * delta.bf_ce
                   + 0.25 * m5_d * std::sqrt(m5_c * m5_e) * delta.bf_ce;
    H[17 * n + 18] = H[18 * n + 17] = H17_18;

    // ========================================================================
    // H[17][19]: OSS17-DES1 coupling
    // ========================================================================
    double H17_19 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   - 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   - 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * W_be;
    H[17 * n + 19] = H[19 * n + 17] = H17_19;

    // ========================================================================
    // H[17][20]: OSS17-DES2 coupling
    // ========================================================================
    double H17_20 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[17 * n + 20] = H[20 * n + 17] = H17_20;

    // ========================================================================
    // H[17][21]: OSS17-DES3 coupling
    // ========================================================================
    double H17_21 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   - 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   - 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be;
    H[17 * n + 21] = H[21 * n + 17] = H17_21;

    // ========================================================================
    // H[17][22]: OSS17-TOSS_SPS1_0 coupling
    // ========================================================================
    double H17_22 = 0.5 * std::sqrt(m5_a * m5_f) * delta.ac_df
                   + 0.5 * std::sqrt(m5_c * m5_d) * delta.ac_df
                   - 0.5 * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   + 0.5 * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   + 0.5 * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_d * m5_f) * delta.ad_cf
                   + std::sqrt(m5_a * m5_c) * delta.af_cd
                   + std::sqrt(m5_d * m5_f) * delta.af_cd;
    H[17 * n + 22] = H[22 * n + 17] = H17_22;

    // H[17][23]: OSS17-TOSS_SPS1_1 = 0
    H[17 * n + 23] = H[23 * n + 17] = 0.0;

    // H[17][24]: OSS17-TOSS_SPS1_2 = 0
    H[17 * n + 24] = H[24 * n + 17] = 0.0;

    // ========================================================================
    // H[17][25]: OSS17-TOSS_SPS1_3 coupling
    // ========================================================================
    double H17_25 = -0.5 * std::sqrt(m5_a * m5_f) * delta.ac_df
                   - 0.5 * std::sqrt(m5_c * m5_d) * delta.ac_df
                   - 0.5 * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   + 0.5 * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   + 0.5 * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_d * m5_f) * delta.ad_cf;
    H[17 * n + 25] = H[25 * n + 17] = H17_25;

    // ========================================================================
    // H[17][26]: OSS17-TOSS_SPS1_4 coupling
    // ========================================================================
    double H17_26 = -0.707106781186546 * std::sqrt(m5_a * m5_f) * delta.ac_df
                   - 0.707106781186546 * std::sqrt(m5_c * m5_d) * delta.ac_df
                   - 0.707106781186546 * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   + 0.707106781186546 * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   + 0.707106781186546 * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   - 0.707106781186546 * std::sqrt(m5_d * m5_f) * delta.ad_cf;
    H[17 * n + 26] = H[26 * n + 17] = H17_26;

    // ========================================================================
    // H[18][19]: OSS18-DES1 coupling
    // ========================================================================
    double H18_19 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_d) * W_cf
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cf
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_af
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_df
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_df;
    H[18 * n + 19] = H[19 * n + 18] = H18_19;

    // ========================================================================
    // H[18][20]: OSS18-DES2 coupling
    // ========================================================================
    double H18_20 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cf
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_b * n0_c) * W_cf
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_d * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_b * n0_d * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_af
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_df
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_df
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_df;
    H[18 * n + 20] = H[20 * n + 18] = H18_20;

    // ========================================================================
    // H[18][21]: OSS18-DES3 coupling
    // ========================================================================
    double H18_21 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cf
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_c * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_af
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_af
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_df
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_df
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_df;
    H[18 * n + 21] = H[21 * n + 18] = H18_21;

    // ========================================================================
    // H[18][22]: OSS18-TOSS_SPS1_0 coupling
    // ========================================================================
    double H18_22 = -0.25 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.25 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.5 * std::sqrt(m5_a * m5_b) * delta.ad_be
                   + 0.5 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   + 0.5 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - 0.5 * std::sqrt(m5_d * m5_e) * delta.ad_be
                   + 0.25 * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   + 0.25 * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[18 * n + 22] = H[22 * n + 18] = H18_22;

    // ========================================================================
    // H[18][23]: OSS18-TOSS_SPS1_1 coupling
    // ========================================================================
    double H18_23 = -0.433012701892219 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   - 0.433012701892219 * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[18 * n + 23] = H[23 * n + 18] = H18_23;

    // ========================================================================
    // H[18][24]: OSS18-TOSS_SPS1_2 coupling
    // ========================================================================
    double H18_24 = -0.433012701892219 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.433012701892219 * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   - 0.433012701892219 * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[18 * n + 24] = H[24 * n + 18] = H18_24;

    // ========================================================================
    // H[18][25]: OSS18-TOSS_SPS1_3 coupling
    // ========================================================================
    double H18_25 = 0.25 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   + 0.25 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.5 * std::sqrt(m5_a * m5_b) * delta.ad_be
                   + 0.5 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   + 0.5 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - 0.5 * std::sqrt(m5_d * m5_e) * delta.ad_be
                   + 0.75 * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   + 0.75 * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[18 * n + 25] = H[25 * n + 18] = H18_25;

    // ========================================================================
    // H[18][26]: OSS18-TOSS_SPS1_4 coupling
    // ========================================================================
    double H18_26 = -0.707106781186546 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.707106781186546 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.707106781186546 * std::sqrt(m5_a * m5_b) * delta.ad_be
                   + 0.707106781186546 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   + 0.707106781186546 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - 0.707106781186546 * std::sqrt(m5_d * m5_e) * delta.ad_be;
    H[18 * n + 26] = H[26 * n + 18] = H18_26;

    // H[19][20]: DES1-DES2 = 0
    H[19 * n + 20] = H[20 * n + 19] = 0.0;

    // H[19][21]: DES1-DES3 = 0
    H[19 * n + 21] = H[21 * n + 19] = 0.0;

    // H[19][22]: DES1-TOSS_SPS1_0 = 0
    H[19 * n + 22] = H[22 * n + 19] = 0.0;

    // H[19][23]: DES1-TOSS_SPS1_1 = 0
    H[19 * n + 23] = H[23 * n + 19] = 0.0;

    // H[19][24]: DES1-TOSS_SPS1_2 = 0
    H[19 * n + 24] = H[24 * n + 19] = 0.0;

    // H[19][25]: DES1-TOSS_SPS1_3 = 0
    H[19 * n + 25] = H[25 * n + 19] = 0.0;

    // H[19][26]: DES1-TOSS_SPS1_4 = 0
    H[19 * n + 26] = H[26 * n + 19] = 0.0;

    // H[21][23]: DES3-TOSS_SPS1_1 = 0
    H[21 * n + 23] = H[23 * n + 21] = 0.0;

    // H[21][24]: DES3-TOSS_SPS1_2 = 0
    H[21 * n + 24] = H[24 * n + 21] = 0.0;

    // H[21][25]: DES3-TOSS_SPS1_3 = 0
    H[21 * n + 25] = H[25 * n + 21] = 0.0;

    // H[21][26]: DES3-TOSS_SPS1_4 = 0
    H[21 * n + 26] = H[26 * n + 21] = 0.0;

    // ========================================================================
    // H[22][23]: TOSS_SPS1_0-TOSS_SPS1_1 coupling
    // ========================================================================
    double H22_23 = -(1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 104]
                   + 0.144337567297406 * E_micro[si_base_ + 105]
                   + (1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 115]
                   - 0.144337567297406 * E_micro[si_base_ + 116]
                   + (1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 153]
                   - 0.144337567297406 * E_micro[si_base_ + 154]
                   - (1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 167]
                   + 0.144337567297406 * E_micro[si_base_ + 168];
    H[22 * n + 23] = H[23 * n + 22] = H22_23;

    // ========================================================================
    // H[22][24]: TOSS_SPS1_0-TOSS_SPS1_2 coupling
    // ========================================================================
    double H22_24 = 0.144337567297406 * E_micro[si_base_ + 101]
                   - (1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 104]
                   - (1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 115]
                   + 0.144337567297406 * E_micro[si_base_ + 121]
                   - 0.144337567297406 * E_micro[si_base_ + 148]
                   + (1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 153]
                   + (1.0 / std::sqrt(3.0)) * E_micro[si_base_ + 167]
                   - 0.144337567297406 * E_micro[si_base_ + 173];
    H[22 * n + 24] = H[24 * n + 22] = H22_24;

    // ========================================================================
    // H[22][25]: TOSS_SPS1_0-TOSS_SPS1_3 coupling
    // ========================================================================
    double H22_25 = -0.083333333333333 * E_micro[si_base_ + 103]
                   + 0.333333333333333 * E_micro[si_base_ + 104]
                   + 0.083333333333333 * E_micro[si_base_ + 114]
                   - 0.333333333333333 * E_micro[si_base_ + 115]
                   + 0.333333333333332 * E_micro[si_base_ + 153]
                   - 0.083333333333333 * E_micro[si_base_ + 155]
                   - 0.333333333333333 * E_micro[si_base_ + 167]
                   + 0.083333333333333 * E_micro[si_base_ + 169];
    H[22 * n + 25] = H[25 * n + 22] = H22_25;

    // ========================================================================
    // H[22][26]: TOSS_SPS1_0-TOSS_SPS1_4 coupling
    // ========================================================================
    double H22_26 = -0.117851130197758 * E_micro[si_base_ + 103]
                   + 0.471404520791031 * E_micro[si_base_ + 104]
                   + 0.117851130197758 * E_micro[si_base_ + 114]
                   - 0.471404520791031 * E_micro[si_base_ + 115]
                   + 0.47140452079103 * E_micro[si_base_ + 153]
                   - 0.117851130197758 * E_micro[si_base_ + 155]
                   - 0.471404520791031 * E_micro[si_base_ + 167]
                   + 0.117851130197758 * E_micro[si_base_ + 169];
    H[22 * n + 26] = H[26 * n + 22] = H22_26;

    // ========================================================================
    // H[23][24]: TOSS_SPS1_1-TOSS_SPS1_2 coupling
    // ========================================================================
    double H23_24 = -0.083333333333333 * E_micro[si_base_ + 103]
                   + 0.333333333333333 * E_micro[si_base_ + 104]
                   + 0.083333333333333 * E_micro[si_base_ + 114]
                   - 0.333333333333333 * E_micro[si_base_ + 115]
                   + 0.333333333333333 * E_micro[si_base_ + 153]
                   - 0.083333333333333 * E_micro[si_base_ + 155]
                   - 0.333333333333333 * E_micro[si_base_ + 167]
                   + 0.083333333333333 * E_micro[si_base_ + 169];
    H[23 * n + 24] = H[24 * n + 23] = H23_24;

    // ========================================================================
    // H[23][25]: TOSS_SPS1_1-TOSS_SPS1_3 coupling
    // ========================================================================
    double H23_25 = 0.144337567297406 * E_micro[si_base_ + 101]
                   - 0.096225044864937 * E_micro[si_base_ + 103]
                   - 0.192450089729875 * E_micro[si_base_ + 104]
                   - 0.096225044864937 * E_micro[si_base_ + 114]
                   - 0.192450089729875 * E_micro[si_base_ + 115]
                   + 0.769800358919499 * E_micro[si_base_ + 119]
                   - 0.048112522432469 * E_micro[si_base_ + 121]
                   + 0.048112522432469 * E_micro[si_base_ + 148]
                   - 0.769800358919501 * E_micro[si_base_ + 149]
                   + 0.192450089729875 * E_micro[si_base_ + 153]
                   + 0.096225044864938 * E_micro[si_base_ + 155]
                   + 0.192450089729875 * E_micro[si_base_ + 167]
                   + 0.096225044864938 * E_micro[si_base_ + 169]
                   - 0.144337567297406 * E_micro[si_base_ + 173];
    H[23 * n + 25] = H[25 * n + 23] = H23_25;

    // ========================================================================
    // H[23][26]: TOSS_SPS1_1-TOSS_SPS1_4 coupling
    // ========================================================================
    double H23_26 = 0.068041381743977 * E_micro[si_base_ + 103]
                   - 0.272165526975908 * E_micro[si_base_ + 104]
                   + 0.068041381743977 * E_micro[si_base_ + 114]
                   - 0.272165526975908 * E_micro[si_base_ + 115]
                   - 0.544331053951818 * E_micro[si_base_ + 119]
                   + 0.136082763487954 * E_micro[si_base_ + 121]
                   - 0.136082763487954 * E_micro[si_base_ + 148]
                   + 0.544331053951816 * E_micro[si_base_ + 149]
                   + 0.272165526975907 * E_micro[si_base_ + 153]
                   - 0.068041381743977 * E_micro[si_base_ + 155]
                   + 0.272165526975908 * E_micro[si_base_ + 167]
                   - 0.068041381743977 * E_micro[si_base_ + 169];
    H[23 * n + 26] = H[26 * n + 23] = H23_26;

    // ========================================================================
    // H[24][25]: TOSS_SPS1_2-TOSS_SPS1_3 coupling
    // ========================================================================
    double H24_25 = 0.096225044864938 * E_micro[si_base_ + 103]
                   - 0.192450089729875 * E_micro[si_base_ + 104]
                   - 0.048112522432469 * E_micro[si_base_ + 105]
                   - 0.096225044864937 * E_micro[si_base_ + 114]
                   + 0.192450089729875 * E_micro[si_base_ + 115]
                   + 0.048112522432469 * E_micro[si_base_ + 116]
                   + 0.192450089729874 * E_micro[si_base_ + 153]
                   - 0.144337567297406 * E_micro[si_base_ + 154]
                   - 0.096225044864937 * E_micro[si_base_ + 155]
                   + 0.7698003589195 * E_micro[si_base_ + 156]
                   - 0.192450089729875 * E_micro[si_base_ + 167]
                   + 0.144337567297406 * E_micro[si_base_ + 168]
                   + 0.096225044864938 * E_micro[si_base_ + 169]
                   - 0.769800358919501 * E_micro[si_base_ + 170];
    H[24 * n + 25] = H[25 * n + 24] = H24_25;

    // ========================================================================
    // H[24][26]: TOSS_SPS1_2-TOSS_SPS1_4 coupling
    // ========================================================================
    double H24_26 = -0.068041381743977 * E_micro[si_base_ + 103]
                   - 0.272165526975908 * E_micro[si_base_ + 104]
                   + 0.136082763487954 * E_micro[si_base_ + 105]
                   + 0.068041381743977 * E_micro[si_base_ + 114]
                   + 0.272165526975908 * E_micro[si_base_ + 115]
                   - 0.136082763487954 * E_micro[si_base_ + 116]
                   + 0.272165526975907 * E_micro[si_base_ + 153]
                   + 0.068041381743977 * E_micro[si_base_ + 155]
                   - 0.544331053951818 * E_micro[si_base_ + 156]
                   - 0.272165526975908 * E_micro[si_base_ + 167]
                   - 0.068041381743977 * E_micro[si_base_ + 169]
                   + 0.544331053951817 * E_micro[si_base_ + 170];
    H[24 * n + 26] = H[26 * n + 24] = H24_26;

    // ========================================================================
    // H[25][26]: TOSS_SPS1_3-TOSS_SPS1_4 coupling
    // ========================================================================
    double H25_26 = 0.039283710065919 * E_micro[si_base_ + 103]
                   + 0.157134840263677 * E_micro[si_base_ + 104]
                   - 0.078567420131838 * E_micro[si_base_ + 105]
                   + 0.039283710065919 * E_micro[si_base_ + 114]
                   + 0.157134840263677 * E_micro[si_base_ + 115]
                   - 0.078567420131838 * E_micro[si_base_ + 116]
                   - 0.314269680527355 * E_micro[si_base_ + 119]
                   - 0.078567420131838 * E_micro[si_base_ + 121]
                   + 0.628539361054706 * E_micro[si_base_ + 122]
                   - 0.078567420131838 * E_micro[si_base_ + 148]
                   - 0.314269680527354 * E_micro[si_base_ + 149]
                   + 0.157134840263677 * E_micro[si_base_ + 150]
                   + 0.157134840263676 * E_micro[si_base_ + 153]
                   + 0.039283710065919 * E_micro[si_base_ + 155]
                   - 0.314269680527355 * E_micro[si_base_ + 156]
                   + 0.157134840263677 * E_micro[si_base_ + 167]
                   + 0.039283710065919 * E_micro[si_base_ + 169]
                   - 0.314269680527354 * E_micro[si_base_ + 170];
    H[25 * n + 26] = H[26 * n + 25] = H25_26;
}

// ============================================================================
// H_kl^scaled = p1 * H_kl^bare * exp(-p2*(Ek-El)^4)
// ============================================================================

std::vector<std::pair<int,int>> REKS66_Scheme0_Spin0_27SI::get_b50_element_pairs() const {
    // 27SI indices: 0=PPS1, 1=OSS1, 2=OSS2, 3=OSS3, 4=OSS4, 5=OSS5, 6=OSS6
    //              7=OSS7, 8=OSS8, 9=OSS9, 10=OSS10, 11=OSS11, 12=OSS12
    //              13=OSS13, 14=OSS14, 15=OSS15, 16=OSS16, 17=OSS17
    //              18=OSS18, 19=DES1, 20=DES2, 21=DES3, 22=TOSS_SPS1_0
    //              23=TOSS_SPS1_1, 24=TOSS_SPS1_2, 25=TOSS_SPS1_3
    //              26=TOSS_SPS1_4
    //
    // These H[i,j] use 4-index ERIs instead of elements of XC kernel:
    return {
        {1, 2}, {1, 3}, {1, 5}, {1, 6}, {1, 9}, {1, 11}, {1, 15}, {1, 17}, {1, 22}, {1, 23},   // OSS1 - OSS2, OSS3, OSS5, OSS6, OSS9, OSS11, OSS15, OSS17, TOSS_SPS1_0, TOSS_SPS1_1
        {2, 3}, {2, 4}, {2, 9}, {2, 12}, {2, 13}, {2, 16}, {2, 18}, {2, 22}, {2, 25}, {2, 26},   // OSS2 - OSS3, OSS4, OSS9, OSS12, OSS13, OSS16, OSS18, TOSS_SPS1_0, TOSS_SPS1_3, TOSS_SPS1_4
        {3, 4}, {3, 7}, {3, 8}, {3, 10}, {3, 14}, {3, 17}, {3, 22}, {3, 24},   // OSS3 - OSS4, OSS7, OSS8, OSS10, OSS14, OSS17, TOSS_SPS1_0, TOSS_SPS1_2
        {4, 5}, {4, 6}, {4, 9}, {4, 11}, {4, 15}, {4, 17}, {4, 22}, {4, 23},   // OSS4 - OSS5, OSS6, OSS9, OSS11, OSS15, OSS17, TOSS_SPS1_0, TOSS_SPS1_1
        {5, 6}, {5, 7}, {5, 10}, {5, 12}, {5, 15}, {5, 18}, {5, 22}, {5, 23}, {5, 24}, {5, 25},   // OSS5 - OSS6, OSS7, OSS10, OSS12, OSS15, OSS18, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3
        {6, 8}, {6, 11}, {6, 13}, {6, 14}, {6, 16}, {6, 22}, {6, 23}, {6, 24}, {6, 25}, {6, 26},   // OSS6 - OSS8, OSS11, OSS13, OSS14, OSS16, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
        {7, 8}, {7, 9}, {7, 11}, {7, 12}, {7, 14}, {7, 18}, {7, 22}, {7, 23}, {7, 24}, {7, 25},   // OSS7 - OSS8, OSS9, OSS11, OSS12, OSS14, OSS18, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3
        {8, 9}, {8, 10}, {8, 13}, {8, 15}, {8, 16}, {8, 22}, {8, 23}, {8, 24}, {8, 25}, {8, 26},   // OSS8 - OSS9, OSS10, OSS13, OSS15, OSS16, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
        {9, 10}, {9, 14}, {9, 17}, {9, 22}, {9, 24},   // OSS9 - OSS10, OSS14, OSS17, TOSS_SPS1_0, TOSS_SPS1_2
        {10, 11}, {10, 12}, {10, 14}, {10, 18}, {10, 22}, {10, 23}, {10, 24}, {10, 25},   // OSS10 - OSS11, OSS12, OSS14, OSS18, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3
        {11, 12}, {11, 15}, {11, 18}, {11, 22}, {11, 23}, {11, 24}, {11, 25},   // OSS11 - OSS12, OSS15, OSS18, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3
        {12, 13}, {12, 16}, {12, 17}, {12, 22}, {12, 23}, {12, 24}, {12, 25}, {12, 26},   // OSS12 - OSS13, OSS16, OSS17, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
        {13, 14}, {13, 15}, {13, 17}, {13, 18}, {13, 22}, {13, 23}, {13, 24}, {13, 25}, {13, 26},   // OSS13 - OSS14, OSS15, OSS17, OSS18, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
        {14, 15}, {14, 16}, {14, 22}, {14, 23}, {14, 24}, {14, 25}, {14, 26},   // OSS14 - OSS15, OSS16, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
        {15, 16}, {15, 22}, {15, 23}, {15, 24}, {15, 25}, {15, 26},   // OSS15 - OSS16, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
        {16, 17}, {16, 18}, {16, 22}, {16, 23}, {16, 24}, {16, 25}, {16, 26},   // OSS16 - OSS17, OSS18, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
        {17, 18}, {17, 22}, {17, 25}, {17, 26},   // OSS17 - OSS18, TOSS_SPS1_0, TOSS_SPS1_3, TOSS_SPS1_4
        {18, 22}, {18, 23}, {18, 24}, {18, 25}, {18, 26}   // OSS18 - TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
    };
}

// ============================================================================
// Active orbital pairs (k,l) for which compute_active_mo_eri must build
// a rank-1 J slot. Read by REKS::compute_si() prior to compute_deltas.
// ============================================================================

std::vector<std::pair<int,int>> REKS66_Scheme0_Spin0_27SI::get_active_eri_pairs() const {
    // pairs: b-d, b-e, b-f, c-d, c-e, c-f, d-e, d-f, e-f
    return {{1, 3}, {1, 4}, {1, 5}, {2, 3}, {2, 4}, {2, 5}, {3, 4}, {3, 5}, {4, 5}};
}

// ============================================================================
// Diabatic 1-RDM (off-diagonal blocks)
// ============================================================================

void REKS66_Scheme0_Spin0_27SI::fill_diabatic_RDM(
    std::vector<double>& rho, int n_si, int n_active) const {

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[1].fon_p;
    double n0_c = n_geminals_[2].fon_p;
    double n0_d = n_geminals_[2].fon_q;
    double n0_e = n_geminals_[1].fon_q;
    double n0_f = n_geminals_[0].fon_q;

    // OSS-layer FONs, scheme 0 (main)
    double m0_a = m_geminals_[0].fon_p;
    double m0_b = m_geminals_[1].fon_p;
    double m0_c = m_geminals_[2].fon_p;
    double m0_d = m_geminals_[2].fon_q;
    double m0_e = m_geminals_[1].fon_q;
    double m0_f = m_geminals_[0].fon_q;

    // OSS-layer FONs, scheme 1 (inter-pair)
    double m1_a = m_geminals_[3].fon_p;
    double m1_b = m_geminals_[4].fon_p;
    double m1_c = m_geminals_[5].fon_p;
    double m1_d = m_geminals_[4].fon_q;
    double m1_e = m_geminals_[5].fon_q;
    double m1_f = m_geminals_[3].fon_q;

    // OSS-layer FONs, scheme 2 (inter-pair)
    double m2_a = m_geminals_[6].fon_p;
    double m2_b = m_geminals_[7].fon_p;
    double m2_c = m_geminals_[8].fon_p;
    double m2_d = m_geminals_[8].fon_q;
    double m2_e = m_geminals_[6].fon_q;
    double m2_f = m_geminals_[7].fon_q;

    // OSS-layer FONs, scheme 3 (inter-pair)
    double m3_a = m_geminals_[9].fon_p;
    double m3_b = m_geminals_[10].fon_p;
    double m3_c = m_geminals_[11].fon_p;
    double m3_d = m_geminals_[10].fon_q;
    double m3_e = m_geminals_[9].fon_q;
    double m3_f = m_geminals_[11].fon_q;

    // OSS-layer FONs, scheme 4 (inter-pair)
    double m4_a = m_geminals_[12].fon_p;
    double m4_b = m_geminals_[13].fon_p;
    double m4_c = m_geminals_[14].fon_p;
    double m4_d = m_geminals_[12].fon_q;
    double m4_e = m_geminals_[14].fon_q;
    double m4_f = m_geminals_[13].fon_q;

    // OSS-layer FONs, scheme 5 (inter-pair)
    double m5_a = m_geminals_[15].fon_p;
    double m5_b = m_geminals_[16].fon_p;
    double m5_c = m_geminals_[17].fon_p;
    double m5_d = m_geminals_[15].fon_q;
    double m5_e = m_geminals_[16].fon_q;
    double m5_f = m_geminals_[17].fon_q;

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS1] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 1) * n_active + 0) * n_active + 5] += t;
        rho[((1 * n_si + 0) * n_active + 0) * n_active + 5] += t;
        rho[((0 * n_si + 1) * n_active + 5) * n_active + 0] += t;
        rho[((1 * n_si + 0) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS2] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 2) * n_active + 1) * n_active + 4] += t;
        rho[((2 * n_si + 0) * n_active + 1) * n_active + 4] += t;
        rho[((0 * n_si + 2) * n_active + 4) * n_active + 1] += t;
        rho[((2 * n_si + 0) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS3] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 3) * n_active + 2) * n_active + 3] += t;
        rho[((3 * n_si + 0) * n_active + 2) * n_active + 3] += t;
        rho[((0 * n_si + 3) * n_active + 3) * n_active + 2] += t;
        rho[((3 * n_si + 0) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS4] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 4) * n_active + 0) * n_active + 5] += t;
        rho[((4 * n_si + 0) * n_active + 0) * n_active + 5] += t;
        rho[((0 * n_si + 4) * n_active + 5) * n_active + 0] += t;
        rho[((4 * n_si + 0) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS5] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 5) * n_active + 1) * n_active + 3] += t;
        rho[((5 * n_si + 0) * n_active + 1) * n_active + 3] += t;
        rho[((0 * n_si + 5) * n_active + 3) * n_active + 1] += t;
        rho[((5 * n_si + 0) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS6] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 6) * n_active + 2) * n_active + 4] += t;
        rho[((6 * n_si + 0) * n_active + 2) * n_active + 4] += t;
        rho[((0 * n_si + 6) * n_active + 4) * n_active + 2] += t;
        rho[((6 * n_si + 0) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS7] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 7) * n_active + 0) * n_active + 4] += t;
        rho[((7 * n_si + 0) * n_active + 0) * n_active + 4] += t;
        rho[((0 * n_si + 7) * n_active + 4) * n_active + 0] += t;
        rho[((7 * n_si + 0) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS8] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 8) * n_active + 1) * n_active + 5] += t;
        rho[((8 * n_si + 0) * n_active + 1) * n_active + 5] += t;
        rho[((0 * n_si + 8) * n_active + 5) * n_active + 1] += t;
        rho[((8 * n_si + 0) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS9] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 9) * n_active + 2) * n_active + 3] += t;
        rho[((9 * n_si + 0) * n_active + 2) * n_active + 3] += t;
        rho[((0 * n_si + 9) * n_active + 3) * n_active + 2] += t;
        rho[((9 * n_si + 0) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS10] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 10) * n_active + 0) * n_active + 4] += t;
        rho[((10 * n_si + 0) * n_active + 0) * n_active + 4] += t;
        rho[((0 * n_si + 10) * n_active + 4) * n_active + 0] += t;
        rho[((10 * n_si + 0) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS11] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 11) * n_active + 1) * n_active + 3] += t;
        rho[((11 * n_si + 0) * n_active + 1) * n_active + 3] += t;
        rho[((0 * n_si + 11) * n_active + 3) * n_active + 1] += t;
        rho[((11 * n_si + 0) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS12] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 12) * n_active + 2) * n_active + 5] += t;
        rho[((12 * n_si + 0) * n_active + 2) * n_active + 5] += t;
        rho[((0 * n_si + 12) * n_active + 5) * n_active + 2] += t;
        rho[((12 * n_si + 0) * n_active + 5) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS13] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 0) * n_active + 0) * n_active + 3] += t;
        rho[((0 * n_si + 13) * n_active + 3) * n_active + 0] += t;
        rho[((13 * n_si + 0) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS14] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 14) * n_active + 1) * n_active + 5] += t;
        rho[((14 * n_si + 0) * n_active + 1) * n_active + 5] += t;
        rho[((0 * n_si + 14) * n_active + 5) * n_active + 1] += t;
        rho[((14 * n_si + 0) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS15] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 15) * n_active + 2) * n_active + 4] += t;
        rho[((15 * n_si + 0) * n_active + 2) * n_active + 4] += t;
        rho[((0 * n_si + 15) * n_active + 4) * n_active + 2] += t;
        rho[((15 * n_si + 0) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS16] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 16) * n_active + 0) * n_active + 3] += t;
        rho[((16 * n_si + 0) * n_active + 0) * n_active + 3] += t;
        rho[((0 * n_si + 16) * n_active + 3) * n_active + 0] += t;
        rho[((16 * n_si + 0) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS17] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 17) * n_active + 1) * n_active + 4] += t;
        rho[((17 * n_si + 0) * n_active + 1) * n_active + 4] += t;
        rho[((0 * n_si + 17) * n_active + 4) * n_active + 1] += t;
        rho[((17 * n_si + 0) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS18] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((0 * n_si + 18) * n_active + 2) * n_active + 5] += t;
        rho[((18 * n_si + 0) * n_active + 2) * n_active + 5] += t;
        rho[((0 * n_si + 18) * n_active + 5) * n_active + 2] += t;
        rho[((18 * n_si + 0) * n_active + 5) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS4] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c)
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e);
        rho[((1 * n_si + 4) * n_active + 0) * n_active + 0] += t;
        rho[((4 * n_si + 1) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c);
        rho[((1 * n_si + 4) * n_active + 1) * n_active + 1] += t;
        rho[((4 * n_si + 1) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c);
        rho[((1 * n_si + 4) * n_active + 2) * n_active + 2] += t;
        rho[((4 * n_si + 1) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e);
        rho[((1 * n_si + 4) * n_active + 3) * n_active + 3] += t;
        rho[((4 * n_si + 1) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e);
        rho[((1 * n_si + 4) * n_active + 4) * n_active + 4] += t;
        rho[((4 * n_si + 1) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c)
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e);
        rho[((1 * n_si + 4) * n_active + 5) * n_active + 5] += t;
        rho[((4 * n_si + 1) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS7] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_b * m2_c)
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_b * m2_d)
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_f)
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_f);
        rho[((1 * n_si + 7) * n_active + 4) * n_active + 5] += t;
        rho[((7 * n_si + 1) * n_active + 4) * n_active + 5] += t;
        rho[((1 * n_si + 7) * n_active + 5) * n_active + 4] += t;
        rho[((7 * n_si + 1) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS8] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_c)
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_d)
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_e)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_e);
        rho[((1 * n_si + 8) * n_active + 0) * n_active + 1] += t;
        rho[((8 * n_si + 1) * n_active + 0) * n_active + 1] += t;
        rho[((1 * n_si + 8) * n_active + 1) * n_active + 0] += t;
        rho[((8 * n_si + 1) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS10] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_c)
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_f);
        rho[((1 * n_si + 10) * n_active + 4) * n_active + 5] += t;
        rho[((10 * n_si + 1) * n_active + 4) * n_active + 5] += t;
        rho[((1 * n_si + 10) * n_active + 5) * n_active + 4] += t;
        rho[((10 * n_si + 1) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS12] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_b)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_e);
        rho[((1 * n_si + 12) * n_active + 0) * n_active + 2] += t;
        rho[((12 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 12) * n_active + 2) * n_active + 0] += t;
        rho[((12 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS13] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_b * m4_c)
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_e * m4_f);
        rho[((1 * n_si + 13) * n_active + 3) * n_active + 5] += t;
        rho[((13 * n_si + 1) * n_active + 3) * n_active + 5] += t;
        rho[((1 * n_si + 13) * n_active + 5) * n_active + 3] += t;
        rho[((13 * n_si + 1) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS14] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_c)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_e);
        rho[((1 * n_si + 14) * n_active + 0) * n_active + 1] += t;
        rho[((14 * n_si + 1) * n_active + 0) * n_active + 1] += t;
        rho[((1 * n_si + 14) * n_active + 1) * n_active + 0] += t;
        rho[((14 * n_si + 1) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS16] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_c)
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_f)
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_c * m5_e)
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_e * m5_f);
        rho[((1 * n_si + 16) * n_active + 3) * n_active + 5] += t;
        rho[((16 * n_si + 1) * n_active + 3) * n_active + 5] += t;
        rho[((1 * n_si + 16) * n_active + 5) * n_active + 3] += t;
        rho[((16 * n_si + 1) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS18] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_b)
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_d)
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_e)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_e);
        rho[((1 * n_si + 18) * n_active + 0) * n_active + 2] += t;
        rho[((18 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 18) * n_active + 2) * n_active + 0] += t;
        rho[((18 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES1] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((1 * n_si + 19) * n_active + 0) * n_active + 5] += t;
        rho[((19 * n_si + 1) * n_active + 0) * n_active + 5] += t;
        rho[((1 * n_si + 19) * n_active + 5) * n_active + 0] += t;
        rho[((19 * n_si + 1) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES2] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((1 * n_si + 20) * n_active + 0) * n_active + 5] += t;
        rho[((20 * n_si + 1) * n_active + 0) * n_active + 5] += t;
        rho[((1 * n_si + 20) * n_active + 5) * n_active + 0] += t;
        rho[((20 * n_si + 1) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES3] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((1 * n_si + 21) * n_active + 0) * n_active + 5] += t;
        rho[((21 * n_si + 1) * n_active + 0) * n_active + 5] += t;
        rho[((1 * n_si + 21) * n_active + 5) * n_active + 0] += t;
        rho[((21 * n_si + 1) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS5] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_c)
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_e)
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_c * m1_f)
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_e * m1_f);
        rho[((2 * n_si + 5) * n_active + 3) * n_active + 4] += t;
        rho[((5 * n_si + 2) * n_active + 3) * n_active + 4] += t;
        rho[((2 * n_si + 5) * n_active + 4) * n_active + 3] += t;
        rho[((5 * n_si + 2) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS6] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_b)
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_d)
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_f)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_f);
        rho[((2 * n_si + 6) * n_active + 1) * n_active + 2] += t;
        rho[((6 * n_si + 2) * n_active + 1) * n_active + 2] += t;
        rho[((2 * n_si + 6) * n_active + 2) * n_active + 1] += t;
        rho[((6 * n_si + 2) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS7] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_b * m2_c)
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_b * m2_d)
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_f)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_f);
        rho[((2 * n_si + 7) * n_active + 0) * n_active + 1] += t;
        rho[((7 * n_si + 2) * n_active + 0) * n_active + 1] += t;
        rho[((2 * n_si + 7) * n_active + 1) * n_active + 0] += t;
        rho[((7 * n_si + 2) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS8] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_c)
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_d)
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_e)
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_e);
        rho[((2 * n_si + 8) * n_active + 4) * n_active + 5] += t;
        rho[((8 * n_si + 2) * n_active + 4) * n_active + 5] += t;
        rho[((2 * n_si + 8) * n_active + 5) * n_active + 4] += t;
        rho[((8 * n_si + 2) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS10] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_b * m3_c)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_f);
        rho[((2 * n_si + 10) * n_active + 0) * n_active + 1] += t;
        rho[((10 * n_si + 2) * n_active + 0) * n_active + 1] += t;
        rho[((2 * n_si + 10) * n_active + 1) * n_active + 0] += t;
        rho[((10 * n_si + 2) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS11] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_c)
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_e * m3_f);
        rho[((2 * n_si + 11) * n_active + 3) * n_active + 4] += t;
        rho[((11 * n_si + 2) * n_active + 3) * n_active + 4] += t;
        rho[((2 * n_si + 11) * n_active + 4) * n_active + 3] += t;
        rho[((11 * n_si + 2) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS14] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_c)
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_e);
        rho[((2 * n_si + 14) * n_active + 4) * n_active + 5] += t;
        rho[((14 * n_si + 2) * n_active + 4) * n_active + 5] += t;
        rho[((2 * n_si + 14) * n_active + 5) * n_active + 4] += t;
        rho[((14 * n_si + 2) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS15] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_b)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_f);
        rho[((2 * n_si + 15) * n_active + 1) * n_active + 2] += t;
        rho[((15 * n_si + 2) * n_active + 1) * n_active + 2] += t;
        rho[((2 * n_si + 15) * n_active + 2) * n_active + 1] += t;
        rho[((15 * n_si + 2) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS17] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c);
        rho[((2 * n_si + 17) * n_active + 0) * n_active + 0] += t;
        rho[((17 * n_si + 2) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c)
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f);
        rho[((2 * n_si + 17) * n_active + 1) * n_active + 1] += t;
        rho[((17 * n_si + 2) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c);
        rho[((2 * n_si + 17) * n_active + 2) * n_active + 2] += t;
        rho[((17 * n_si + 2) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f);
        rho[((2 * n_si + 17) * n_active + 3) * n_active + 3] += t;
        rho[((17 * n_si + 2) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c)
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f);
        rho[((2 * n_si + 17) * n_active + 4) * n_active + 4] += t;
        rho[((17 * n_si + 2) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f);
        rho[((2 * n_si + 17) * n_active + 5) * n_active + 5] += t;
        rho[((17 * n_si + 2) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DES1] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((2 * n_si + 19) * n_active + 1) * n_active + 4] += t;
        rho[((19 * n_si + 2) * n_active + 1) * n_active + 4] += t;
        rho[((2 * n_si + 19) * n_active + 4) * n_active + 1] += t;
        rho[((19 * n_si + 2) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DES2] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((2 * n_si + 20) * n_active + 1) * n_active + 4] += t;
        rho[((20 * n_si + 2) * n_active + 1) * n_active + 4] += t;
        rho[((2 * n_si + 20) * n_active + 4) * n_active + 1] += t;
        rho[((20 * n_si + 2) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DES3] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((2 * n_si + 21) * n_active + 1) * n_active + 4] += t;
        rho[((21 * n_si + 2) * n_active + 1) * n_active + 4] += t;
        rho[((2 * n_si + 21) * n_active + 4) * n_active + 1] += t;
        rho[((21 * n_si + 2) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS5] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_c)
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_e)
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_c * m1_f)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_e * m1_f);
        rho[((3 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 3) * n_active + 1) * n_active + 2] += t;
        rho[((3 * n_si + 5) * n_active + 2) * n_active + 1] += t;
        rho[((5 * n_si + 3) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS6] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_b)
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_d)
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_f)
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_f);
        rho[((3 * n_si + 6) * n_active + 3) * n_active + 4] += t;
        rho[((6 * n_si + 3) * n_active + 3) * n_active + 4] += t;
        rho[((3 * n_si + 6) * n_active + 4) * n_active + 3] += t;
        rho[((6 * n_si + 3) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS9] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b);
        rho[((3 * n_si + 9) * n_active + 0) * n_active + 0] += t;
        rho[((9 * n_si + 3) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b);
        rho[((3 * n_si + 9) * n_active + 1) * n_active + 1] += t;
        rho[((9 * n_si + 3) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b)
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f);
        rho[((3 * n_si + 9) * n_active + 2) * n_active + 2] += t;
        rho[((9 * n_si + 3) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b)
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f);
        rho[((3 * n_si + 9) * n_active + 3) * n_active + 3] += t;
        rho[((9 * n_si + 3) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f);
        rho[((3 * n_si + 9) * n_active + 4) * n_active + 4] += t;
        rho[((9 * n_si + 3) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f);
        rho[((3 * n_si + 9) * n_active + 5) * n_active + 5] += t;
        rho[((9 * n_si + 3) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS11] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_c)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_e * m3_f);
        rho[((3 * n_si + 11) * n_active + 1) * n_active + 2] += t;
        rho[((11 * n_si + 3) * n_active + 1) * n_active + 2] += t;
        rho[((3 * n_si + 11) * n_active + 2) * n_active + 1] += t;
        rho[((11 * n_si + 3) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS12] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_b)
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_e);
        rho[((3 * n_si + 12) * n_active + 3) * n_active + 5] += t;
        rho[((12 * n_si + 3) * n_active + 3) * n_active + 5] += t;
        rho[((3 * n_si + 12) * n_active + 5) * n_active + 3] += t;
        rho[((12 * n_si + 3) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS13] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_c)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_e * m4_f);
        rho[((3 * n_si + 13) * n_active + 0) * n_active + 2] += t;
        rho[((13 * n_si + 3) * n_active + 0) * n_active + 2] += t;
        rho[((3 * n_si + 13) * n_active + 2) * n_active + 0] += t;
        rho[((13 * n_si + 3) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS15] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_b)
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_f);
        rho[((3 * n_si + 15) * n_active + 3) * n_active + 4] += t;
        rho[((15 * n_si + 3) * n_active + 3) * n_active + 4] += t;
        rho[((3 * n_si + 15) * n_active + 4) * n_active + 3] += t;
        rho[((15 * n_si + 3) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS16] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_c)
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_c * m5_e)
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_f)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_e * m5_f);
        rho[((3 * n_si + 16) * n_active + 0) * n_active + 2] += t;
        rho[((16 * n_si + 3) * n_active + 0) * n_active + 2] += t;
        rho[((3 * n_si + 16) * n_active + 2) * n_active + 0] += t;
        rho[((16 * n_si + 3) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS18] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_b)
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_e)
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_d)
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_e);
        rho[((3 * n_si + 18) * n_active + 3) * n_active + 5] += t;
        rho[((18 * n_si + 3) * n_active + 3) * n_active + 5] += t;
        rho[((3 * n_si + 18) * n_active + 5) * n_active + 3] += t;
        rho[((18 * n_si + 3) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DES1] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((3 * n_si + 19) * n_active + 2) * n_active + 3] += t;
        rho[((19 * n_si + 3) * n_active + 2) * n_active + 3] += t;
        rho[((3 * n_si + 19) * n_active + 3) * n_active + 2] += t;
        rho[((19 * n_si + 3) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DES2] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((3 * n_si + 20) * n_active + 2) * n_active + 3] += t;
        rho[((20 * n_si + 3) * n_active + 2) * n_active + 3] += t;
        rho[((3 * n_si + 20) * n_active + 3) * n_active + 2] += t;
        rho[((20 * n_si + 3) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DES3] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((3 * n_si + 21) * n_active + 2) * n_active + 3] += t;
        rho[((21 * n_si + 3) * n_active + 2) * n_active + 3] += t;
        rho[((3 * n_si + 21) * n_active + 3) * n_active + 2] += t;
        rho[((21 * n_si + 3) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS7] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_b * m2_c)
                   - 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_f);
        rho[((4 * n_si + 7) * n_active + 4) * n_active + 5] += t;
        rho[((7 * n_si + 4) * n_active + 4) * n_active + 5] += t;
        rho[((4 * n_si + 7) * n_active + 5) * n_active + 4] += t;
        rho[((7 * n_si + 4) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS8] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_c)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_e);
        rho[((4 * n_si + 8) * n_active + 0) * n_active + 1] += t;
        rho[((8 * n_si + 4) * n_active + 0) * n_active + 1] += t;
        rho[((4 * n_si + 8) * n_active + 1) * n_active + 0] += t;
        rho[((8 * n_si + 4) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS10] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_c)
                   - 0.125 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_f)
                   + 0.125 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_c * m3_d)
                   - 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_f);
        rho[((4 * n_si + 10) * n_active + 4) * n_active + 5] += t;
        rho[((10 * n_si + 4) * n_active + 4) * n_active + 5] += t;
        rho[((4 * n_si + 10) * n_active + 5) * n_active + 4] += t;
        rho[((10 * n_si + 4) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS12] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_b)
                   + 0.125 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_e)
                   - 0.125 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_d)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_e);
        rho[((4 * n_si + 12) * n_active + 0) * n_active + 2] += t;
        rho[((12 * n_si + 4) * n_active + 0) * n_active + 2] += t;
        rho[((4 * n_si + 12) * n_active + 2) * n_active + 0] += t;
        rho[((12 * n_si + 4) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS13] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_b * m4_c)
                   + 0.125 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_b * m4_e)
                   - 0.125 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_f)
                   - 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_e * m4_f);
        rho[((4 * n_si + 13) * n_active + 3) * n_active + 5] += t;
        rho[((13 * n_si + 4) * n_active + 3) * n_active + 5] += t;
        rho[((4 * n_si + 13) * n_active + 5) * n_active + 3] += t;
        rho[((13 * n_si + 4) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS14] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_c)
                   - 0.125 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_e)
                   + 0.125 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_d)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_e);
        rho[((4 * n_si + 14) * n_active + 0) * n_active + 1] += t;
        rho[((14 * n_si + 4) * n_active + 0) * n_active + 1] += t;
        rho[((4 * n_si + 14) * n_active + 1) * n_active + 0] += t;
        rho[((14 * n_si + 4) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS16] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_c)
                   - 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_e * m5_f);
        rho[((4 * n_si + 16) * n_active + 3) * n_active + 5] += t;
        rho[((16 * n_si + 4) * n_active + 3) * n_active + 5] += t;
        rho[((4 * n_si + 16) * n_active + 5) * n_active + 3] += t;
        rho[((16 * n_si + 4) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS18] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_b)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_e);
        rho[((4 * n_si + 18) * n_active + 0) * n_active + 2] += t;
        rho[((18 * n_si + 4) * n_active + 0) * n_active + 2] += t;
        rho[((4 * n_si + 18) * n_active + 2) * n_active + 0] += t;
        rho[((18 * n_si + 4) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DES1] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((4 * n_si + 19) * n_active + 0) * n_active + 5] += t;
        rho[((19 * n_si + 4) * n_active + 0) * n_active + 5] += t;
        rho[((4 * n_si + 19) * n_active + 5) * n_active + 0] += t;
        rho[((19 * n_si + 4) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DES2] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((4 * n_si + 20) * n_active + 0) * n_active + 5] += t;
        rho[((20 * n_si + 4) * n_active + 0) * n_active + 5] += t;
        rho[((4 * n_si + 20) * n_active + 5) * n_active + 0] += t;
        rho[((20 * n_si + 4) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DES3] block
    // ------------------------------------------------------------------
    {   // (a, f)
        double t = 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((4 * n_si + 21) * n_active + 0) * n_active + 5] += t;
        rho[((21 * n_si + 4) * n_active + 0) * n_active + 5] += t;
        rho[((4 * n_si + 21) * n_active + 5) * n_active + 0] += t;
        rho[((21 * n_si + 4) * n_active + 5) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, OSS8] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_c)
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_e);
        rho[((5 * n_si + 8) * n_active + 3) * n_active + 5] += t;
        rho[((8 * n_si + 5) * n_active + 3) * n_active + 5] += t;
        rho[((5 * n_si + 8) * n_active + 5) * n_active + 3] += t;
        rho[((8 * n_si + 5) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, OSS9] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_b)
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_e * m2_f);
        rho[((5 * n_si + 9) * n_active + 1) * n_active + 2] += t;
        rho[((9 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 9) * n_active + 2) * n_active + 1] += t;
        rho[((9 * n_si + 5) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, OSS11] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c);
        rho[((5 * n_si + 11) * n_active + 0) * n_active + 0] += t;
        rho[((11 * n_si + 5) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c)
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f);
        rho[((5 * n_si + 11) * n_active + 1) * n_active + 1] += t;
        rho[((11 * n_si + 5) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c);
        rho[((5 * n_si + 11) * n_active + 2) * n_active + 2] += t;
        rho[((11 * n_si + 5) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c)
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f);
        rho[((5 * n_si + 11) * n_active + 3) * n_active + 3] += t;
        rho[((11 * n_si + 5) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f);
        rho[((5 * n_si + 11) * n_active + 4) * n_active + 4] += t;
        rho[((11 * n_si + 5) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f);
        rho[((5 * n_si + 11) * n_active + 5) * n_active + 5] += t;
        rho[((11 * n_si + 5) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, OSS13] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_b * m4_c)
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_b * m4_e)
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_f)
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_e * m4_f);
        rho[((5 * n_si + 13) * n_active + 0) * n_active + 1] += t;
        rho[((13 * n_si + 5) * n_active + 0) * n_active + 1] += t;
        rho[((5 * n_si + 13) * n_active + 1) * n_active + 0] += t;
        rho[((13 * n_si + 5) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, OSS14] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_c)
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_e)
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_d)
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_e);
        rho[((5 * n_si + 14) * n_active + 3) * n_active + 5] += t;
        rho[((14 * n_si + 5) * n_active + 3) * n_active + 5] += t;
        rho[((5 * n_si + 14) * n_active + 5) * n_active + 3] += t;
        rho[((14 * n_si + 5) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, OSS16] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_b * m5_c)
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_e * m5_f);
        rho[((5 * n_si + 16) * n_active + 0) * n_active + 1] += t;
        rho[((16 * n_si + 5) * n_active + 0) * n_active + 1] += t;
        rho[((5 * n_si + 16) * n_active + 1) * n_active + 0] += t;
        rho[((16 * n_si + 5) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, OSS17] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_c)
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_f);
        rho[((5 * n_si + 17) * n_active + 3) * n_active + 4] += t;
        rho[((17 * n_si + 5) * n_active + 3) * n_active + 4] += t;
        rho[((5 * n_si + 17) * n_active + 4) * n_active + 3] += t;
        rho[((17 * n_si + 5) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((5 * n_si + 19) * n_active + 1) * n_active + 3] += t;
        rho[((19 * n_si + 5) * n_active + 1) * n_active + 3] += t;
        rho[((5 * n_si + 19) * n_active + 3) * n_active + 1] += t;
        rho[((19 * n_si + 5) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, DES2] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((5 * n_si + 20) * n_active + 1) * n_active + 3] += t;
        rho[((20 * n_si + 5) * n_active + 1) * n_active + 3] += t;
        rho[((5 * n_si + 20) * n_active + 3) * n_active + 1] += t;
        rho[((20 * n_si + 5) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS5, DES3] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((5 * n_si + 21) * n_active + 1) * n_active + 3] += t;
        rho[((21 * n_si + 5) * n_active + 1) * n_active + 3] += t;
        rho[((5 * n_si + 21) * n_active + 3) * n_active + 1] += t;
        rho[((21 * n_si + 5) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, OSS7] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_c)
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_f);
        rho[((6 * n_si + 7) * n_active + 0) * n_active + 2] += t;
        rho[((7 * n_si + 6) * n_active + 0) * n_active + 2] += t;
        rho[((6 * n_si + 7) * n_active + 2) * n_active + 0] += t;
        rho[((7 * n_si + 6) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, OSS9] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_b)
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_e * m2_f);
        rho[((6 * n_si + 9) * n_active + 3) * n_active + 4] += t;
        rho[((9 * n_si + 6) * n_active + 3) * n_active + 4] += t;
        rho[((6 * n_si + 9) * n_active + 4) * n_active + 3] += t;
        rho[((9 * n_si + 6) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, OSS10] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_c)
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_c * m3_d)
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_f)
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_f);
        rho[((6 * n_si + 10) * n_active + 0) * n_active + 2] += t;
        rho[((10 * n_si + 6) * n_active + 0) * n_active + 2] += t;
        rho[((6 * n_si + 10) * n_active + 2) * n_active + 0] += t;
        rho[((10 * n_si + 6) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, OSS12] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_b)
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_d)
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_e)
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_e);
        rho[((6 * n_si + 12) * n_active + 4) * n_active + 5] += t;
        rho[((12 * n_si + 6) * n_active + 4) * n_active + 5] += t;
        rho[((6 * n_si + 12) * n_active + 5) * n_active + 4] += t;
        rho[((12 * n_si + 6) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, OSS15] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b);
        rho[((6 * n_si + 15) * n_active + 0) * n_active + 0] += t;
        rho[((15 * n_si + 6) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b);
        rho[((6 * n_si + 15) * n_active + 1) * n_active + 1] += t;
        rho[((15 * n_si + 6) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b)
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f);
        rho[((6 * n_si + 15) * n_active + 2) * n_active + 2] += t;
        rho[((15 * n_si + 6) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f);
        rho[((6 * n_si + 15) * n_active + 3) * n_active + 3] += t;
        rho[((15 * n_si + 6) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b)
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f);
        rho[((6 * n_si + 15) * n_active + 4) * n_active + 4] += t;
        rho[((15 * n_si + 6) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f);
        rho[((6 * n_si + 15) * n_active + 5) * n_active + 5] += t;
        rho[((15 * n_si + 6) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, OSS17] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_c)
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_f);
        rho[((6 * n_si + 17) * n_active + 1) * n_active + 2] += t;
        rho[((17 * n_si + 6) * n_active + 1) * n_active + 2] += t;
        rho[((6 * n_si + 17) * n_active + 2) * n_active + 1] += t;
        rho[((17 * n_si + 6) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, OSS18] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_b)
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_e);
        rho[((6 * n_si + 18) * n_active + 4) * n_active + 5] += t;
        rho[((18 * n_si + 6) * n_active + 4) * n_active + 5] += t;
        rho[((6 * n_si + 18) * n_active + 5) * n_active + 4] += t;
        rho[((18 * n_si + 6) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, DES1] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((6 * n_si + 19) * n_active + 2) * n_active + 4] += t;
        rho[((19 * n_si + 6) * n_active + 2) * n_active + 4] += t;
        rho[((6 * n_si + 19) * n_active + 4) * n_active + 2] += t;
        rho[((19 * n_si + 6) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, DES2] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((6 * n_si + 20) * n_active + 2) * n_active + 4] += t;
        rho[((20 * n_si + 6) * n_active + 2) * n_active + 4] += t;
        rho[((6 * n_si + 20) * n_active + 4) * n_active + 2] += t;
        rho[((20 * n_si + 6) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS6, DES3] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((6 * n_si + 21) * n_active + 2) * n_active + 4] += t;
        rho[((21 * n_si + 6) * n_active + 2) * n_active + 4] += t;
        rho[((6 * n_si + 21) * n_active + 4) * n_active + 2] += t;
        rho[((21 * n_si + 6) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, OSS10] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c)
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f);
        rho[((7 * n_si + 10) * n_active + 0) * n_active + 0] += t;
        rho[((10 * n_si + 7) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c);
        rho[((7 * n_si + 10) * n_active + 1) * n_active + 1] += t;
        rho[((10 * n_si + 7) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c);
        rho[((7 * n_si + 10) * n_active + 2) * n_active + 2] += t;
        rho[((10 * n_si + 7) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f);
        rho[((7 * n_si + 10) * n_active + 3) * n_active + 3] += t;
        rho[((10 * n_si + 7) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c)
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f);
        rho[((7 * n_si + 10) * n_active + 4) * n_active + 4] += t;
        rho[((10 * n_si + 7) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f);
        rho[((7 * n_si + 10) * n_active + 5) * n_active + 5] += t;
        rho[((10 * n_si + 7) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, OSS13] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_c)
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_e)
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_c * m4_f)
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_e * m4_f);
        rho[((7 * n_si + 13) * n_active + 3) * n_active + 4] += t;
        rho[((13 * n_si + 7) * n_active + 3) * n_active + 4] += t;
        rho[((7 * n_si + 13) * n_active + 4) * n_active + 3] += t;
        rho[((13 * n_si + 7) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, OSS15] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_b)
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_d)
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_f)
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_f);
        rho[((7 * n_si + 15) * n_active + 0) * n_active + 2] += t;
        rho[((15 * n_si + 7) * n_active + 0) * n_active + 2] += t;
        rho[((7 * n_si + 15) * n_active + 2) * n_active + 0] += t;
        rho[((15 * n_si + 7) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, OSS16] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_b * m5_c)
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_e * m5_f);
        rho[((7 * n_si + 16) * n_active + 3) * n_active + 4] += t;
        rho[((16 * n_si + 7) * n_active + 3) * n_active + 4] += t;
        rho[((7 * n_si + 16) * n_active + 4) * n_active + 3] += t;
        rho[((16 * n_si + 7) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, OSS17] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_c)
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_f);
        rho[((7 * n_si + 17) * n_active + 0) * n_active + 1] += t;
        rho[((17 * n_si + 7) * n_active + 0) * n_active + 1] += t;
        rho[((7 * n_si + 17) * n_active + 1) * n_active + 0] += t;
        rho[((17 * n_si + 7) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, DES1] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((7 * n_si + 19) * n_active + 0) * n_active + 4] += t;
        rho[((19 * n_si + 7) * n_active + 0) * n_active + 4] += t;
        rho[((7 * n_si + 19) * n_active + 4) * n_active + 0] += t;
        rho[((19 * n_si + 7) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, DES2] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((7 * n_si + 20) * n_active + 0) * n_active + 4] += t;
        rho[((20 * n_si + 7) * n_active + 0) * n_active + 4] += t;
        rho[((7 * n_si + 20) * n_active + 4) * n_active + 0] += t;
        rho[((20 * n_si + 7) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS7, DES3] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_d * n0_e * n0_f)
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((7 * n_si + 21) * n_active + 0) * n_active + 4] += t;
        rho[((21 * n_si + 7) * n_active + 0) * n_active + 4] += t;
        rho[((7 * n_si + 21) * n_active + 4) * n_active + 0] += t;
        rho[((21 * n_si + 7) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, OSS11] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_c)
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_f)
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_c * m3_e)
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_e * m3_f);
        rho[((8 * n_si + 11) * n_active + 3) * n_active + 5] += t;
        rho[((11 * n_si + 8) * n_active + 3) * n_active + 5] += t;
        rho[((8 * n_si + 11) * n_active + 5) * n_active + 3] += t;
        rho[((11 * n_si + 8) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, OSS12] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_b)
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_d)
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_e)
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_e);
        rho[((8 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 8) * n_active + 1) * n_active + 2] += t;
        rho[((8 * n_si + 12) * n_active + 2) * n_active + 1] += t;
        rho[((12 * n_si + 8) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, OSS14] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c);
        rho[((8 * n_si + 14) * n_active + 0) * n_active + 0] += t;
        rho[((14 * n_si + 8) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c)
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e);
        rho[((8 * n_si + 14) * n_active + 1) * n_active + 1] += t;
        rho[((14 * n_si + 8) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c);
        rho[((8 * n_si + 14) * n_active + 2) * n_active + 2] += t;
        rho[((14 * n_si + 8) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e);
        rho[((8 * n_si + 14) * n_active + 3) * n_active + 3] += t;
        rho[((14 * n_si + 8) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e);
        rho[((8 * n_si + 14) * n_active + 4) * n_active + 4] += t;
        rho[((14 * n_si + 8) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c)
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e);
        rho[((8 * n_si + 14) * n_active + 5) * n_active + 5] += t;
        rho[((14 * n_si + 8) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, OSS17] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_c)
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_f);
        rho[((8 * n_si + 17) * n_active + 4) * n_active + 5] += t;
        rho[((17 * n_si + 8) * n_active + 4) * n_active + 5] += t;
        rho[((8 * n_si + 17) * n_active + 5) * n_active + 4] += t;
        rho[((17 * n_si + 8) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, OSS18] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_b)
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_e);
        rho[((8 * n_si + 18) * n_active + 1) * n_active + 2] += t;
        rho[((18 * n_si + 8) * n_active + 1) * n_active + 2] += t;
        rho[((8 * n_si + 18) * n_active + 2) * n_active + 1] += t;
        rho[((18 * n_si + 8) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, DES1] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((8 * n_si + 19) * n_active + 1) * n_active + 5] += t;
        rho[((19 * n_si + 8) * n_active + 1) * n_active + 5] += t;
        rho[((8 * n_si + 19) * n_active + 5) * n_active + 1] += t;
        rho[((19 * n_si + 8) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, DES2] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((8 * n_si + 20) * n_active + 1) * n_active + 5] += t;
        rho[((20 * n_si + 8) * n_active + 1) * n_active + 5] += t;
        rho[((8 * n_si + 20) * n_active + 5) * n_active + 1] += t;
        rho[((20 * n_si + 8) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS8, DES3] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_d * n0_e * n0_f)
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((8 * n_si + 21) * n_active + 1) * n_active + 5] += t;
        rho[((21 * n_si + 8) * n_active + 1) * n_active + 5] += t;
        rho[((8 * n_si + 21) * n_active + 5) * n_active + 1] += t;
        rho[((21 * n_si + 8) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, OSS11] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_c)
                   + 0.125 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_f)
                   - 0.125 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_c * m3_e)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_e * m3_f);
        rho[((9 * n_si + 11) * n_active + 1) * n_active + 2] += t;
        rho[((11 * n_si + 9) * n_active + 1) * n_active + 2] += t;
        rho[((9 * n_si + 11) * n_active + 2) * n_active + 1] += t;
        rho[((11 * n_si + 9) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, OSS12] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_b)
                   - 0.125 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_d)
                   + 0.125 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_e)
                   - 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_e);
        rho[((9 * n_si + 12) * n_active + 3) * n_active + 5] += t;
        rho[((12 * n_si + 9) * n_active + 3) * n_active + 5] += t;
        rho[((9 * n_si + 12) * n_active + 5) * n_active + 3] += t;
        rho[((12 * n_si + 9) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, OSS13] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_c)
                   - 0.125 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_c * m4_f)
                   + 0.125 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_e)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_e * m4_f);
        rho[((9 * n_si + 13) * n_active + 0) * n_active + 2] += t;
        rho[((13 * n_si + 9) * n_active + 0) * n_active + 2] += t;
        rho[((9 * n_si + 13) * n_active + 2) * n_active + 0] += t;
        rho[((13 * n_si + 9) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, OSS15] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_b)
                   + 0.125 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_f)
                   - 0.125 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_d)
                   - 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_f);
        rho[((9 * n_si + 15) * n_active + 3) * n_active + 4] += t;
        rho[((15 * n_si + 9) * n_active + 3) * n_active + 4] += t;
        rho[((9 * n_si + 15) * n_active + 4) * n_active + 3] += t;
        rho[((15 * n_si + 9) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, OSS16] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_c)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_e * m5_f);
        rho[((9 * n_si + 16) * n_active + 0) * n_active + 2] += t;
        rho[((16 * n_si + 9) * n_active + 0) * n_active + 2] += t;
        rho[((9 * n_si + 16) * n_active + 2) * n_active + 0] += t;
        rho[((16 * n_si + 9) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, OSS18] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_b)
                   - 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_e);
        rho[((9 * n_si + 18) * n_active + 3) * n_active + 5] += t;
        rho[((18 * n_si + 9) * n_active + 3) * n_active + 5] += t;
        rho[((9 * n_si + 18) * n_active + 5) * n_active + 3] += t;
        rho[((18 * n_si + 9) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, DES1] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_b * n0_d * n0_f)
                   - 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((9 * n_si + 19) * n_active + 2) * n_active + 3] += t;
        rho[((19 * n_si + 9) * n_active + 2) * n_active + 3] += t;
        rho[((9 * n_si + 19) * n_active + 3) * n_active + 2] += t;
        rho[((19 * n_si + 9) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, DES2] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((9 * n_si + 20) * n_active + 2) * n_active + 3] += t;
        rho[((20 * n_si + 9) * n_active + 2) * n_active + 3] += t;
        rho[((9 * n_si + 20) * n_active + 3) * n_active + 2] += t;
        rho[((20 * n_si + 9) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS9, DES3] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((9 * n_si + 21) * n_active + 2) * n_active + 3] += t;
        rho[((21 * n_si + 9) * n_active + 2) * n_active + 3] += t;
        rho[((9 * n_si + 21) * n_active + 3) * n_active + 2] += t;
        rho[((21 * n_si + 9) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS10, OSS13] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_c)
                   - 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_e * m4_f);
        rho[((10 * n_si + 13) * n_active + 3) * n_active + 4] += t;
        rho[((13 * n_si + 10) * n_active + 3) * n_active + 4] += t;
        rho[((10 * n_si + 13) * n_active + 4) * n_active + 3] += t;
        rho[((13 * n_si + 10) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS10, OSS15] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_b)
                   + 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_f);
        rho[((10 * n_si + 15) * n_active + 0) * n_active + 2] += t;
        rho[((15 * n_si + 10) * n_active + 0) * n_active + 2] += t;
        rho[((10 * n_si + 15) * n_active + 2) * n_active + 0] += t;
        rho[((15 * n_si + 10) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS10, OSS16] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_b * m5_c)
                   + 0.125 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_b * m5_f)
                   - 0.125 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_e)
                   - 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_e * m5_f);
        rho[((10 * n_si + 16) * n_active + 3) * n_active + 4] += t;
        rho[((16 * n_si + 10) * n_active + 3) * n_active + 4] += t;
        rho[((10 * n_si + 16) * n_active + 4) * n_active + 3] += t;
        rho[((16 * n_si + 10) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS10, OSS17] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_c)
                   - 0.125 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_f)
                   + 0.125 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_d)
                   + 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_f);
        rho[((10 * n_si + 17) * n_active + 0) * n_active + 1] += t;
        rho[((17 * n_si + 10) * n_active + 0) * n_active + 1] += t;
        rho[((10 * n_si + 17) * n_active + 1) * n_active + 0] += t;
        rho[((17 * n_si + 10) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS10, DES1] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((10 * n_si + 19) * n_active + 0) * n_active + 4] += t;
        rho[((19 * n_si + 10) * n_active + 0) * n_active + 4] += t;
        rho[((10 * n_si + 19) * n_active + 4) * n_active + 0] += t;
        rho[((19 * n_si + 10) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS10, DES2] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((10 * n_si + 20) * n_active + 0) * n_active + 4] += t;
        rho[((20 * n_si + 10) * n_active + 0) * n_active + 4] += t;
        rho[((10 * n_si + 20) * n_active + 4) * n_active + 0] += t;
        rho[((20 * n_si + 10) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS10, DES3] block
    // ------------------------------------------------------------------
    {   // (a, e)
        double t = 0.125 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((10 * n_si + 21) * n_active + 0) * n_active + 4] += t;
        rho[((21 * n_si + 10) * n_active + 0) * n_active + 4] += t;
        rho[((10 * n_si + 21) * n_active + 4) * n_active + 0] += t;
        rho[((21 * n_si + 10) * n_active + 4) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS11, OSS13] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_b * m4_c)
                   + 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_e * m4_f);
        rho[((11 * n_si + 13) * n_active + 0) * n_active + 1] += t;
        rho[((13 * n_si + 11) * n_active + 0) * n_active + 1] += t;
        rho[((11 * n_si + 13) * n_active + 1) * n_active + 0] += t;
        rho[((13 * n_si + 11) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS11, OSS14] block
    // ------------------------------------------------------------------
    {   // (d, f)
        double t = 0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_c)
                   - 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_e);
        rho[((11 * n_si + 14) * n_active + 3) * n_active + 5] += t;
        rho[((14 * n_si + 11) * n_active + 3) * n_active + 5] += t;
        rho[((11 * n_si + 14) * n_active + 5) * n_active + 3] += t;
        rho[((14 * n_si + 11) * n_active + 5) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS11, OSS16] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_b * m5_c)
                   - 0.125 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_b * m5_f)
                   + 0.125 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_e)
                   + 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_e * m5_f);
        rho[((11 * n_si + 16) * n_active + 0) * n_active + 1] += t;
        rho[((16 * n_si + 11) * n_active + 0) * n_active + 1] += t;
        rho[((11 * n_si + 16) * n_active + 1) * n_active + 0] += t;
        rho[((16 * n_si + 11) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS11, OSS17] block
    // ------------------------------------------------------------------
    {   // (d, e)
        double t = 0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_c)
                   + 0.125 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_f)
                   - 0.125 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_d)
                   - 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_f);
        rho[((11 * n_si + 17) * n_active + 3) * n_active + 4] += t;
        rho[((17 * n_si + 11) * n_active + 3) * n_active + 4] += t;
        rho[((11 * n_si + 17) * n_active + 4) * n_active + 3] += t;
        rho[((17 * n_si + 11) * n_active + 4) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS11, DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((11 * n_si + 19) * n_active + 1) * n_active + 3] += t;
        rho[((19 * n_si + 11) * n_active + 1) * n_active + 3] += t;
        rho[((11 * n_si + 19) * n_active + 3) * n_active + 1] += t;
        rho[((19 * n_si + 11) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS11, DES2] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((11 * n_si + 20) * n_active + 1) * n_active + 3] += t;
        rho[((20 * n_si + 11) * n_active + 1) * n_active + 3] += t;
        rho[((11 * n_si + 20) * n_active + 3) * n_active + 1] += t;
        rho[((20 * n_si + 11) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS11, DES3] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.125 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((11 * n_si + 21) * n_active + 1) * n_active + 3] += t;
        rho[((21 * n_si + 11) * n_active + 1) * n_active + 3] += t;
        rho[((11 * n_si + 21) * n_active + 3) * n_active + 1] += t;
        rho[((21 * n_si + 11) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS12, OSS14] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_c)
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_e);
        rho[((12 * n_si + 14) * n_active + 1) * n_active + 2] += t;
        rho[((14 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 14) * n_active + 2) * n_active + 1] += t;
        rho[((14 * n_si + 12) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS12, OSS15] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_b)
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_f);
        rho[((12 * n_si + 15) * n_active + 4) * n_active + 5] += t;
        rho[((15 * n_si + 12) * n_active + 4) * n_active + 5] += t;
        rho[((12 * n_si + 15) * n_active + 5) * n_active + 4] += t;
        rho[((15 * n_si + 12) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS12, OSS18] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b);
        rho[((12 * n_si + 18) * n_active + 0) * n_active + 0] += t;
        rho[((18 * n_si + 12) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b);
        rho[((12 * n_si + 18) * n_active + 1) * n_active + 1] += t;
        rho[((18 * n_si + 12) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b)
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e);
        rho[((12 * n_si + 18) * n_active + 2) * n_active + 2] += t;
        rho[((18 * n_si + 12) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e);
        rho[((12 * n_si + 18) * n_active + 3) * n_active + 3] += t;
        rho[((18 * n_si + 12) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e);
        rho[((12 * n_si + 18) * n_active + 4) * n_active + 4] += t;
        rho[((18 * n_si + 12) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b)
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e);
        rho[((12 * n_si + 18) * n_active + 5) * n_active + 5] += t;
        rho[((18 * n_si + 12) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS12, DES1] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((12 * n_si + 19) * n_active + 2) * n_active + 5] += t;
        rho[((19 * n_si + 12) * n_active + 2) * n_active + 5] += t;
        rho[((12 * n_si + 19) * n_active + 5) * n_active + 2] += t;
        rho[((19 * n_si + 12) * n_active + 5) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS12, DES2] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((12 * n_si + 20) * n_active + 2) * n_active + 5] += t;
        rho[((20 * n_si + 12) * n_active + 2) * n_active + 5] += t;
        rho[((12 * n_si + 20) * n_active + 5) * n_active + 2] += t;
        rho[((20 * n_si + 12) * n_active + 5) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS12, DES3] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((12 * n_si + 21) * n_active + 2) * n_active + 5] += t;
        rho[((21 * n_si + 12) * n_active + 2) * n_active + 5] += t;
        rho[((12 * n_si + 21) * n_active + 5) * n_active + 2] += t;
        rho[((21 * n_si + 12) * n_active + 5) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS13, OSS16] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c)
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f);
        rho[((13 * n_si + 16) * n_active + 0) * n_active + 0] += t;
        rho[((16 * n_si + 13) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c);
        rho[((13 * n_si + 16) * n_active + 1) * n_active + 1] += t;
        rho[((16 * n_si + 13) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c);
        rho[((13 * n_si + 16) * n_active + 2) * n_active + 2] += t;
        rho[((16 * n_si + 13) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c)
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f);
        rho[((13 * n_si + 16) * n_active + 3) * n_active + 3] += t;
        rho[((16 * n_si + 13) * n_active + 3) * n_active + 3] += t;
    }
    {   // (e, e)
        double t = 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f);
        rho[((13 * n_si + 16) * n_active + 4) * n_active + 4] += t;
        rho[((16 * n_si + 13) * n_active + 4) * n_active + 4] += t;
    }
    {   // (f, f)
        double t = 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f);
        rho[((13 * n_si + 16) * n_active + 5) * n_active + 5] += t;
        rho[((16 * n_si + 13) * n_active + 5) * n_active + 5] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS13, DES1] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((13 * n_si + 19) * n_active + 0) * n_active + 3] += t;
        rho[((19 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 19) * n_active + 3) * n_active + 0] += t;
        rho[((19 * n_si + 13) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS13, DES2] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((13 * n_si + 20) * n_active + 0) * n_active + 3] += t;
        rho[((20 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 20) * n_active + 3) * n_active + 0] += t;
        rho[((20 * n_si + 13) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS13, DES3] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((13 * n_si + 21) * n_active + 0) * n_active + 3] += t;
        rho[((21 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 21) * n_active + 3) * n_active + 0] += t;
        rho[((21 * n_si + 13) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS14, OSS17] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_c)
                   - 0.125 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_f)
                   + 0.125 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_c * m5_d)
                   - 0.125 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_f);
        rho[((14 * n_si + 17) * n_active + 4) * n_active + 5] += t;
        rho[((17 * n_si + 14) * n_active + 4) * n_active + 5] += t;
        rho[((14 * n_si + 17) * n_active + 5) * n_active + 4] += t;
        rho[((17 * n_si + 14) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS14, OSS18] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_b)
                   + 0.125 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_e)
                   - 0.125 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_d)
                   + 0.125 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_e);
        rho[((14 * n_si + 18) * n_active + 1) * n_active + 2] += t;
        rho[((18 * n_si + 14) * n_active + 1) * n_active + 2] += t;
        rho[((14 * n_si + 18) * n_active + 2) * n_active + 1] += t;
        rho[((18 * n_si + 14) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS14, DES1] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((14 * n_si + 19) * n_active + 1) * n_active + 5] += t;
        rho[((19 * n_si + 14) * n_active + 1) * n_active + 5] += t;
        rho[((14 * n_si + 19) * n_active + 5) * n_active + 1] += t;
        rho[((19 * n_si + 14) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS14, DES2] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((14 * n_si + 20) * n_active + 1) * n_active + 5] += t;
        rho[((20 * n_si + 14) * n_active + 1) * n_active + 5] += t;
        rho[((14 * n_si + 20) * n_active + 5) * n_active + 1] += t;
        rho[((20 * n_si + 14) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS14, DES3] block
    // ------------------------------------------------------------------
    {   // (b, f)
        double t = 0.125 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((14 * n_si + 21) * n_active + 1) * n_active + 5] += t;
        rho[((21 * n_si + 14) * n_active + 1) * n_active + 5] += t;
        rho[((14 * n_si + 21) * n_active + 5) * n_active + 1] += t;
        rho[((21 * n_si + 14) * n_active + 5) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS15, OSS17] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.125 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_c)
                   + 0.125 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_f)
                   - 0.125 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_c * m5_d)
                   + 0.125 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_f);
        rho[((15 * n_si + 17) * n_active + 1) * n_active + 2] += t;
        rho[((17 * n_si + 15) * n_active + 1) * n_active + 2] += t;
        rho[((15 * n_si + 17) * n_active + 2) * n_active + 1] += t;
        rho[((17 * n_si + 15) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS15, OSS18] block
    // ------------------------------------------------------------------
    {   // (e, f)
        double t = 0.125 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_b)
                   - 0.125 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_e)
                   + 0.125 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_d)
                   - 0.125 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_e);
        rho[((15 * n_si + 18) * n_active + 4) * n_active + 5] += t;
        rho[((18 * n_si + 15) * n_active + 4) * n_active + 5] += t;
        rho[((15 * n_si + 18) * n_active + 5) * n_active + 4] += t;
        rho[((18 * n_si + 15) * n_active + 5) * n_active + 4] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS15, DES1] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((15 * n_si + 19) * n_active + 2) * n_active + 4] += t;
        rho[((19 * n_si + 15) * n_active + 2) * n_active + 4] += t;
        rho[((15 * n_si + 19) * n_active + 4) * n_active + 2] += t;
        rho[((19 * n_si + 15) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS15, DES2] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((15 * n_si + 20) * n_active + 2) * n_active + 4] += t;
        rho[((20 * n_si + 15) * n_active + 2) * n_active + 4] += t;
        rho[((15 * n_si + 20) * n_active + 4) * n_active + 2] += t;
        rho[((20 * n_si + 15) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS15, DES3] block
    // ------------------------------------------------------------------
    {   // (c, e)
        double t = 0.125 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((15 * n_si + 21) * n_active + 2) * n_active + 4] += t;
        rho[((21 * n_si + 15) * n_active + 2) * n_active + 4] += t;
        rho[((15 * n_si + 21) * n_active + 4) * n_active + 2] += t;
        rho[((21 * n_si + 15) * n_active + 4) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS16, DES1] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((16 * n_si + 19) * n_active + 0) * n_active + 3] += t;
        rho[((19 * n_si + 16) * n_active + 0) * n_active + 3] += t;
        rho[((16 * n_si + 19) * n_active + 3) * n_active + 0] += t;
        rho[((19 * n_si + 16) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS16, DES2] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_d * n0_e * n0_f)
                   - 0.125 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((16 * n_si + 20) * n_active + 0) * n_active + 3] += t;
        rho[((20 * n_si + 16) * n_active + 0) * n_active + 3] += t;
        rho[((16 * n_si + 20) * n_active + 3) * n_active + 0] += t;
        rho[((20 * n_si + 16) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS16, DES3] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.125 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((16 * n_si + 21) * n_active + 0) * n_active + 3] += t;
        rho[((21 * n_si + 16) * n_active + 0) * n_active + 3] += t;
        rho[((16 * n_si + 21) * n_active + 3) * n_active + 0] += t;
        rho[((21 * n_si + 16) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS17, DES1] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_b * n0_c * n0_f)
                   - 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_c * n0_e * n0_f)
                   - 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((17 * n_si + 19) * n_active + 1) * n_active + 4] += t;
        rho[((19 * n_si + 17) * n_active + 1) * n_active + 4] += t;
        rho[((17 * n_si + 19) * n_active + 4) * n_active + 1] += t;
        rho[((19 * n_si + 17) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS17, DES2] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_c)
                   + 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_c * n0_e)
                   + 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_d * n0_f)
                   + 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_d * n0_e * n0_f);
        rho[((17 * n_si + 20) * n_active + 1) * n_active + 4] += t;
        rho[((20 * n_si + 17) * n_active + 1) * n_active + 4] += t;
        rho[((17 * n_si + 20) * n_active + 4) * n_active + 1] += t;
        rho[((20 * n_si + 17) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS17, DES3] block
    // ------------------------------------------------------------------
    {   // (b, e)
        double t = 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_d)
                   - 0.125 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_d * n0_e)
                   - 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((17 * n_si + 21) * n_active + 1) * n_active + 4] += t;
        rho[((21 * n_si + 17) * n_active + 1) * n_active + 4] += t;
        rho[((17 * n_si + 21) * n_active + 4) * n_active + 1] += t;
        rho[((21 * n_si + 17) * n_active + 4) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS18, DES1] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_c * n0_e * n0_f)
                   + 0.125 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_d * n0_e);
        rho[((18 * n_si + 19) * n_active + 2) * n_active + 5] += t;
        rho[((19 * n_si + 18) * n_active + 2) * n_active + 5] += t;
        rho[((18 * n_si + 19) * n_active + 5) * n_active + 2] += t;
        rho[((19 * n_si + 18) * n_active + 5) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS18, DES2] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_c * n0_e)
                   - 0.125 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_b * n0_c)
                   - 0.125 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_d * n0_e * n0_f)
                   + 0.125 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_b * n0_d * n0_f);
        rho[((18 * n_si + 20) * n_active + 2) * n_active + 5] += t;
        rho[((20 * n_si + 18) * n_active + 2) * n_active + 5] += t;
        rho[((18 * n_si + 20) * n_active + 5) * n_active + 2] += t;
        rho[((20 * n_si + 18) * n_active + 5) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS18, DES3] block
    // ------------------------------------------------------------------
    {   // (c, f)
        double t = 0.125 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_d)
                   + 0.125 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_d * n0_e)
                   + 0.125 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_c * n0_f)
                   + 0.125 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_c * n0_e * n0_f);
        rho[((18 * n_si + 21) * n_active + 2) * n_active + 5] += t;
        rho[((21 * n_si + 18) * n_active + 2) * n_active + 5] += t;
        rho[((18 * n_si + 21) * n_active + 5) * n_active + 2] += t;
        rho[((21 * n_si + 18) * n_active + 5) * n_active + 2] += t;
    }

}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS66_Scheme0_Spin0_27SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[1].fon_p;
    double n0_c = n_geminals_[2].fon_p;
    double n0_d = n_geminals_[2].fon_q;
    double n0_e = n_geminals_[1].fon_q;
    double n0_f = n_geminals_[0].fon_q;

    // ''OSS'' fractional occupation numbers
    double m0_a = m_geminals_[0].fon_p;
    double m0_b = m_geminals_[1].fon_p;
    double m0_c = m_geminals_[2].fon_p;
    double m0_d = m_geminals_[2].fon_q;
    double m0_e = m_geminals_[1].fon_q;
    double m0_f = m_geminals_[0].fon_q;
    double m1_a = m_geminals_[3].fon_p;
    double m1_b = m_geminals_[4].fon_p;
    double m1_c = m_geminals_[5].fon_p;
    double m1_d = m_geminals_[4].fon_q;
    double m1_e = m_geminals_[5].fon_q;
    double m1_f = m_geminals_[3].fon_q;
    double m2_a = m_geminals_[6].fon_p;
    double m2_b = m_geminals_[7].fon_p;
    double m2_c = m_geminals_[8].fon_p;
    double m2_d = m_geminals_[8].fon_q;
    double m2_e = m_geminals_[6].fon_q;
    double m2_f = m_geminals_[7].fon_q;
    double m3_a = m_geminals_[9].fon_p;
    double m3_b = m_geminals_[10].fon_p;
    double m3_c = m_geminals_[11].fon_p;
    double m3_d = m_geminals_[10].fon_q;
    double m3_e = m_geminals_[9].fon_q;
    double m3_f = m_geminals_[11].fon_q;
    double m4_a = m_geminals_[12].fon_p;
    double m4_b = m_geminals_[13].fon_p;
    double m4_c = m_geminals_[14].fon_p;
    double m4_d = m_geminals_[12].fon_q;
    double m4_e = m_geminals_[14].fon_q;
    double m4_f = m_geminals_[13].fon_q;
    double m5_a = m_geminals_[15].fon_p;
    double m5_b = m_geminals_[16].fon_p;
    double m5_c = m_geminals_[17].fon_p;
    double m5_d = m_geminals_[15].fon_q;
    double m5_e = m_geminals_[16].fon_q;
    double m5_f = m_geminals_[17].fon_q;
    // S[0][0]: PPS1
    double diag_0 = 0.12499999999999994 * n0_a * n0_b * n0_c
                    + 0.12499999999999994 * n0_a * n0_b * n0_d
                    + 0.12499999999999994 * n0_a * n0_c * n0_e
                    + 0.12499999999999994 * n0_a * n0_d * n0_e
                    + 0.12499999999999994 * n0_b * n0_c * n0_f
                    + 0.12499999999999994 * n0_b * n0_d * n0_f
                    + 0.12499999999999994 * n0_c * n0_e * n0_f
                    + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[0 * n + 0] = diag_0;
    // S[1][1]: OSS1
    double diag_1 = 0.25 * m0_b * m0_c
                    + 0.25 * m0_b * m0_d
                    + 0.25 * m0_c * m0_e
                    + 0.25 * m0_d * m0_e;
    S[1 * n + 1] = diag_1;
    // S[1][4]: OSS1-OSS4
    double S1_4 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c)
                  + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e);
    S[1 * n + 4] = S[4 * n + 1] = S1_4;
    // S[2][2]: OSS2
    double diag_2 = 0.25 * m0_a * m0_c
                    + 0.25 * m0_a * m0_d
                    + 0.25 * m0_c * m0_f
                    + 0.25 * m0_d * m0_f;
    S[2 * n + 2] = diag_2;
    // S[2][17]: OSS2-OSS17
    double S2_17 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c)
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f);
    S[2 * n + 17] = S[17 * n + 2] = S2_17;
    // S[3][3]: OSS3
    double diag_3 = 0.25 * m0_a * m0_b
                    + 0.25 * m0_a * m0_e
                    + 0.25 * m0_b * m0_f
                    + 0.25 * m0_e * m0_f;
    S[3 * n + 3] = diag_3;
    // S[3][9]: OSS3-OSS9
    double S3_9 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b)
                  + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f);
    S[3 * n + 9] = S[9 * n + 3] = S3_9;
    // S[4][4]: OSS4
    double diag_4 = 0.25 * m1_b * m1_c
                    + 0.25 * m1_b * m1_e
                    + 0.25 * m1_c * m1_d
                    + 0.25 * m1_d * m1_e;
    S[4 * n + 4] = diag_4;
    // S[5][5]: OSS5
    double diag_5 = 0.25 * m1_a * m1_c
                    + 0.25 * m1_a * m1_e
                    + 0.25 * m1_c * m1_f
                    + 0.25 * m1_e * m1_f;
    S[5 * n + 5] = diag_5;
    // S[5][11]: OSS5-OSS11
    double S5_11 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c)
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f);
    S[5 * n + 11] = S[11 * n + 5] = S5_11;
    // S[6][6]: OSS6
    double diag_6 = 0.25 * m1_a * m1_b
                    + 0.25 * m1_a * m1_d
                    + 0.25 * m1_b * m1_f
                    + 0.25 * m1_d * m1_f;
    S[6 * n + 6] = diag_6;
    // S[6][15]: OSS6-OSS15
    double S6_15 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b)
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f);
    S[6 * n + 15] = S[15 * n + 6] = S6_15;
    // S[7][7]: OSS7
    double diag_7 = 0.25 * m2_b * m2_c
                    + 0.25 * m2_b * m2_d
                    + 0.25 * m2_c * m2_f
                    + 0.25 * m2_d * m2_f;
    S[7 * n + 7] = diag_7;
    // S[7][10]: OSS7-OSS10
    double S7_10 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c)
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f);
    S[7 * n + 10] = S[10 * n + 7] = S7_10;
    // S[8][8]: OSS8
    double diag_8 = 0.25 * m2_a * m2_c
                    + 0.25 * m2_a * m2_d
                    + 0.25 * m2_c * m2_e
                    + 0.25 * m2_d * m2_e;
    S[8 * n + 8] = diag_8;
    // S[8][14]: OSS8-OSS14
    double S8_14 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c)
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e);
    S[8 * n + 14] = S[14 * n + 8] = S8_14;
    // S[9][9]: OSS9
    double diag_9 = 0.25 * m2_a * m2_b
                    + 0.25 * m2_a * m2_f
                    + 0.25 * m2_b * m2_e
                    + 0.25 * m2_e * m2_f;
    S[9 * n + 9] = diag_9;
    // S[10][10]: OSS10
    double diag_10 = 0.25 * m3_b * m3_c
                     + 0.25 * m3_b * m3_f
                     + 0.25 * m3_c * m3_d
                     + 0.25 * m3_d * m3_f;
    S[10 * n + 10] = diag_10;
    // S[11][11]: OSS11
    double diag_11 = 0.25 * m3_a * m3_c
                     + 0.25 * m3_a * m3_f
                     + 0.25 * m3_c * m3_e
                     + 0.25 * m3_e * m3_f;
    S[11 * n + 11] = diag_11;
    // S[12][12]: OSS12
    double diag_12 = 0.25 * m3_a * m3_b
                     + 0.25 * m3_a * m3_d
                     + 0.25 * m3_b * m3_e
                     + 0.25 * m3_d * m3_e;
    S[12 * n + 12] = diag_12;
    // S[12][18]: OSS12-OSS18
    double S12_18 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b)
                    + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e);
    S[12 * n + 18] = S[18 * n + 12] = S12_18;
    // S[13][13]: OSS13
    double diag_13 = 0.25 * m4_b * m4_c
                     + 0.25 * m4_b * m4_e
                     + 0.25 * m4_c * m4_f
                     + 0.25 * m4_e * m4_f;
    S[13 * n + 13] = diag_13;
    // S[13][16]: OSS13-OSS16
    double S13_16 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c)
                    + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f);
    S[13 * n + 16] = S[16 * n + 13] = S13_16;
    // S[14][14]: OSS14
    double diag_14 = 0.25 * m4_a * m4_c
                     + 0.25 * m4_a * m4_e
                     + 0.25 * m4_c * m4_d
                     + 0.25 * m4_d * m4_e;
    S[14 * n + 14] = diag_14;
    // S[15][15]: OSS15
    double diag_15 = 0.25 * m4_a * m4_b
                     + 0.25 * m4_a * m4_f
                     + 0.25 * m4_b * m4_d
                     + 0.25 * m4_d * m4_f;
    S[15 * n + 15] = diag_15;
    // S[16][16]: OSS16
    double diag_16 = 0.25 * m5_b * m5_c
                     + 0.25 * m5_b * m5_f
                     + 0.25 * m5_c * m5_e
                     + 0.25 * m5_e * m5_f;
    S[16 * n + 16] = diag_16;
    // S[17][17]: OSS17
    double diag_17 = 0.25 * m5_a * m5_c
                     + 0.25 * m5_a * m5_f
                     + 0.25 * m5_c * m5_d
                     + 0.25 * m5_d * m5_f;
    S[17 * n + 17] = diag_17;
    // S[18][18]: OSS18
    double diag_18 = 0.25 * m5_a * m5_b
                     + 0.25 * m5_a * m5_e
                     + 0.25 * m5_b * m5_d
                     + 0.25 * m5_d * m5_e;
    S[18 * n + 18] = diag_18;
    // S[19][19]: DES1
    double diag_19 = 0.12499999999999994 * n0_a * n0_b * n0_c
                     + 0.12499999999999994 * n0_a * n0_b * n0_d
                     + 0.12499999999999994 * n0_a * n0_c * n0_e
                     + 0.12499999999999994 * n0_a * n0_d * n0_e
                     + 0.12499999999999994 * n0_b * n0_c * n0_f
                     + 0.12499999999999994 * n0_b * n0_d * n0_f
                     + 0.12499999999999994 * n0_c * n0_e * n0_f
                     + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[19 * n + 19] = diag_19;
    // S[20][20]: DES2
    double diag_20 = 0.12499999999999994 * n0_a * n0_b * n0_c
                     + 0.12499999999999994 * n0_a * n0_b * n0_d
                     + 0.12499999999999994 * n0_a * n0_c * n0_e
                     + 0.12499999999999994 * n0_a * n0_d * n0_e
                     + 0.12499999999999994 * n0_b * n0_c * n0_f
                     + 0.12499999999999994 * n0_b * n0_d * n0_f
                     + 0.12499999999999994 * n0_c * n0_e * n0_f
                     + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[20 * n + 20] = diag_20;
    // S[21][21]: DES3
    double diag_21 = 0.12499999999999994 * n0_a * n0_b * n0_c
                     + 0.12499999999999994 * n0_a * n0_b * n0_d
                     + 0.12499999999999994 * n0_a * n0_c * n0_e
                     + 0.12499999999999994 * n0_a * n0_d * n0_e
                     + 0.12499999999999994 * n0_b * n0_c * n0_f
                     + 0.12499999999999994 * n0_b * n0_d * n0_f
                     + 0.12499999999999994 * n0_c * n0_e * n0_f
                     + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[21 * n + 21] = diag_21;
    // S[22][22]: TOSS_SPS1_0
    S[22 * n + 22] = 1.0;
    // S[23][23]: TOSS_SPS1_1
    S[23 * n + 23] = 1.0;
    // S[24][24]: TOSS_SPS1_2
    S[24 * n + 24] = 1.0;
    // S[25][25]: TOSS_SPS1_3
    S[25 * n + 25] = 1.0;
    // S[26][26]: TOSS_SPS1_4
    S[26 * n + 26] = 1.0;
}

void REKS66_Scheme0_Spin0_27SI::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                 27SI-4SA-REKS(6,6) State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");
    print_microstate_energies(E_micro);

    // Diagonal configuration energies (from Hamiltonian diagonal)
    int n = si_result.n_states;
    outfile->Printf("\n  Diagonal Configuration Energies:\n");
    outfile->Printf("    E_PPS1 (Perfectly Paired Singlet) = %20.12f Ha\n", si_result.hamiltonian[0 * n + 0]);
    outfile->Printf("    E_OSS1 (Open-Shell Singlet)       = %20.12f Ha\n", si_result.hamiltonian[1 * n + 1]);
    outfile->Printf("    E_OSS2 (Open-Shell Singlet)       = %20.12f Ha\n", si_result.hamiltonian[2 * n + 2]);
    outfile->Printf("    E_OSS3 (Open-Shell Singlet)       = %20.12f Ha\n", si_result.hamiltonian[3 * n + 3]);

    // Lagrangian couplings
    outfile->Printf("\n  Response Lagrangians:\n");
    outfile->Printf("    W_af (a,f pair)                   = %20.12f Ha\n", lagrangians_[0]);
    outfile->Printf("    W_be (b,e pair)                   = %20.12f Ha\n", lagrangians_[1]);
    outfile->Printf("    W_cd (c,d pair)                   = %20.12f Ha\n", lagrangians_[2]);
    outfile->Printf("    W_ae (a,e inter-pair)             = %20.12f Ha\n", lagrangians_[3]);

    // 27SI eigenvalues
    int n_print = std::min(27, static_cast<int>(si_result.energies.size()));
    outfile->Printf("\n  27SI-4SA-REKS(6,6) Adiabatic State Energies:\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si_result.energies[i]);
    }

    // Excitation energies
    if (si_result.energies.size() >= 2) {
        outfile->Printf("\n  Excitation Energies:\n");
        for (int i = 1; i < n_print && i < 4; ++i) {
            double exc_eV = (si_result.energies[i] - si_result.energies[0]) * 27.21138624598;
            outfile->Printf("    S0 -> S%d: Delta E = %12.6f Ha = %12.6f eV\n",
                            i, si_result.energies[i] - si_result.energies[0], exc_eV);
        }
    }

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks
}  // namespace psi
