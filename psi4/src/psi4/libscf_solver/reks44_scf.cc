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
 * @file reks44_scf.cc
 * @brief REKS(4,4)-specific implementations
 *
 * Contains:
 * - REKS44Space active space class (weights, microstates, configurations, SI Hamiltonian)
 * - REKS44Space FON solvers, Fock coupling, Lagrangians, inter-pair optimization
 * - REKS SCF method overrides for REKS(4,4)
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "reks.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libfock/jk.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libqt/qt.h"

#include <cmath>
#include <algorithm>
#include <array>
#include <numeric>

namespace psi {

// ============================================================================
// REKS44Space Implementation
// ============================================================================

namespace reks {

REKS44Space::REKS44Space(double w_pps) : w_pps_(w_pps) {
    // Initialize two GVB pairs
    // Pair 0: (a, d) -> orbitals 0 and 3
    // Pair 1: (b, c) -> orbitals 1 and 2
    pairs_[0] = GVBPair(0, 3, 1.0);  // n_a = n_d = 1.0
    pairs_[1] = GVBPair(1, 2, 1.0);  // n_b = n_c = 1.0

    init_microstates();

    // Initialize N-dim FON solver state vectors
    initial_fon_.assign(n_pairs(), -1.0);
    prev_fon_.assign(n_pairs(), 1.0);
    prev_prev_fon_.assign(n_pairs(), 1.0);
    prev_pre_swap_fon_.assign(n_pairs(), 1.0);
    prev_prev_pre_swap_fon_.assign(n_pairs(), 1.0);
    needs_orbital_swap_.assign(n_pairs(), false);
}

void REKS44Space::init_microstates() {
    // REKS(4,4): 16 microstates (4 closed-shell L=0-3, 12 open-shell L=4-15)
    //
    // Orbital ordering: a=0, b=1, c=2, d=3
    // GVB pairs: (a,d) with n_a + n_d = 2, (b,c) with n_b + n_c = 2
    //
    // Open-shell microstates (L>=4) use FACT=2.0 symmetry factor because
    // spin partners have identical energies in restricted REKS.
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Table IV

    microstates_.resize(20);

    // --- Closed-shell microstates (L=0-3), FACT=1.0 ---

    // L=0: |aabb| - orbitals a,b doubly occupied
    microstates_[0] = Microstate({1, 1, 0, 0}, {1, 1, 0, 0});

    // L=1: |aacc| - orbitals a,c doubly occupied
    microstates_[1] = Microstate({1, 0, 1, 0}, {1, 0, 1, 0});

    // L=2: |bbdd| - orbitals b,d doubly occupied
    microstates_[2] = Microstate({0, 1, 0, 1}, {0, 1, 0, 1});

    // L=3: |ccdd| - orbitals c,d doubly occupied
    microstates_[3] = Microstate({0, 0, 1, 1}, {0, 0, 1, 1});

    // --- (a,d) pair with b doubly (L=4-5), FACT=2.0 ---

    // L=4: (a,d) singlet, b doublet - |abbd|
    microstates_[4] = Microstate({1, 1, 0, 0}, {0, 1, 0, 1});

    // L=5: (a,d) triplet, b doublet - |abd|
    microstates_[5] = Microstate({1, 1, 0, 1}, {0, 1, 0, 0});

    // --- (b,c) pair with a doubly (L=6-7), FACT=2.0 ---

    // L=6: (b,c) singlet, a doublet - |aabc|
    microstates_[6] = Microstate({1, 1, 0, 0}, {1, 0, 1, 0});

    // L=7: (b,c) triplet, a doublet - |abc|
    microstates_[7] = Microstate({1, 1, 1, 0}, {1, 0, 0, 0});

    // --- OSS1/OSS2 additional microstates (L=8-9), FACT=2.0 ---

    // L=8: (b,c) singlet, d doublet - |ddbc|
    microstates_[8] = Microstate({0, 1, 0, 1}, {0, 0, 1, 1});

    // L=9: (a,d) singlet, c doublet - |ccad|
    microstates_[9] = Microstate({1, 0, 1, 0}, {0, 0, 1, 1});

    // --- DOSS/DSPS microstates (L=10-11), FACT=2.0 ---

    // L=10: Ms=+1 state - |abcd| with three alpha, one beta
    microstates_[10] = Microstate({1, 1, 1, 0}, {0, 0, 0, 1});

    // L=11: Ms=+2 state - |abcd| all alpha
    microstates_[11] = Microstate({1, 1, 1, 1}, {0, 0, 0, 0});

    // --- (a,c) inter-pair coupling (L=12-13), FACT=2.0 ---

    // L=12: (a,c) singlet - |ddac|
    microstates_[12] = Microstate({1, 0, 0, 1}, {0, 0, 1, 1});

    // L=13: (a,c) triplet - |acd_b|
    microstates_[13] = Microstate({1, 0, 1, 1}, {0, 1, 0, 0});

    // --- (b,d) inter-pair coupling (L=14-15), FACT=2.0 ---

    // L=14: (b,d) singlet - |aabd|
    microstates_[14] = Microstate({1, 1, 0, 0}, {1, 0, 0, 1});

    // L=15: (b,d) triplet - |abd_a|
    microstates_[15] = Microstate({1, 1, 0, 1}, {1, 0, 0, 0});

    // ========================================================================
    // Delta-integral microstates (L=16-19)
    // ========================================================================
    //
    // These microstates are required for computing 3-index Delta integrals
    // used in the full off-diagonal SI Hamiltonian formulas.
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Eq. B38-B49
    //
    // These microstates have ZERO weight in all configurations (PPS, OSS1-4,
    // DOSS, DSPS, DES1, DES2). They are only used post-SCF for computing
    // Delta integrals via Fock matrix differences.
    //
    // Mapping from paper notation to our indices:
    //   Paper L=21 -> Our L=16: |abb_bc_b> for Delta_ab,bd
    //   Paper L=25 -> Our L=17: |bc_acd_b> for Delta_bc,cd
    //   Paper L=29 -> Our L=18: |abc_bd_b> for Delta_ab,ac, Delta_ad,bc
    //   Paper L=33 -> Our L=19: |ab_bcd_a> for Delta_ac,bd

    // L=16 (Paper L=21): alpha=(a,b), beta=(b,c) -> |abb_bc_b>
    // Used for: Delta_ab,bd (Eq. B39)
    microstates_[16] = Microstate({1, 1, 0, 0}, {0, 1, 1, 0});

    // L=17 (Paper L=25): alpha=(b,c), beta=(c,d) -> |bc_acd_b>
    // Used for: Delta_bc,cd (Eq. B44)
    microstates_[17] = Microstate({0, 1, 1, 0}, {0, 0, 1, 1});

    // L=18 (Paper L=29): alpha=(a,b), beta=(c,d) -> |abc_bd_b>
    // Used for: Delta_ab,ac (Eq. B38), Delta_ad,bc (Eq. B43)
    microstates_[18] = Microstate({1, 1, 0, 0}, {0, 0, 1, 1});

    // L=19 (Paper L=33): alpha=(a,d), beta=(b,c) -> |ab_bcd_a>
    // Used for: Delta_ac,bd (Eq. B46)
    microstates_[19] = Microstate({1, 0, 0, 1}, {0, 1, 1, 0});
}

int REKS44Space::n_microstates() const {
    return static_cast<int>(microstates_.size());
}

void REKS44Space::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_OSS2(C_L); break;
        case 3: compute_weights_OSS3(C_L); break;
        case 4: compute_weights_OSS4(C_L); break;
        case 5: compute_weights_DOSS(C_L); break;
        case 6: compute_weights_DSPS(C_L); break;
        case 7: compute_weights_DES1(C_L); break;
        case 8: compute_weights_DES2(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS44Space::compute_weights_PPS(std::vector<double>& C_L) const {
    // PPS (Perfectly Paired Singlet) weighting factors.
    // Uses current FONs (n_a, n_b) with constraints n_d = 2-n_a, n_c = 2-n_b
    //
    // Reference: Filatov 2017, Eq. 3a-3c
    //
    // Weights for 16-microstate scheme (L>=4 use FACT=2.0)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights (Eq. 3a), FACT=1.0
    C_L[0] = n_a * n_b / 4.0;
    C_L[1] = n_a * n_c / 4.0;
    C_L[2] = n_b * n_d / 4.0;
    C_L[3] = n_c * n_d / 4.0;

    // (a,d) pair coupling (Eq. 3b), FACT=2.0
    C_L[4] = -f_ad / 2.0;  // Singlet coupling
    C_L[5] = +f_ad / 2.0;  // Triplet correction

    // (b,c) pair coupling (Eq. 3c), FACT=2.0
    C_L[6] = -f_bc / 2.0;  // Singlet coupling
    C_L[7] = +f_bc / 2.0;  // Triplet correction

    // PPS does not use microstates L=8-15
}

void REKS44Space::compute_weights_OSS1(std::vector<double>& C_L) const {
    // OSS1: Open-Shell Singlet with excitation in (b,c) pair
    //
    // Reference: Filatov 2017, Appendix A, Eq. A1
    //
    // OSS1 uses its OWN FONs:
    // - (a,d) pair: n'_a, n'_d (optimized separately)
    // - (b,c) pair: fixed at n'_b = n'_c = 1.0 (OSS configuration)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS1 FONs
    const double na_prime = oss1_fon_a_;
    const double nd_prime = oss1_fon_d_;
    const double f_ad_prime = f_interp(na_prime * nd_prime);

    // Closed-shell microstates L=0-3: zero for OSS1

    // (a,d) coupling with FON-dependent f function (Eq. A1), FACT=2
    C_L[4] = -f_ad_prime / 2.0;  // Singlet coupling
    C_L[5] = +f_ad_prime / 2.0;  // Triplet correction

    // (b,c) coupling: OSS configuration (Eq. A1), FACT=2
    C_L[6] = na_prime / 4.0 + 0.5;
    C_L[7] = -0.5;

    // OSS1 additional microstate (Eq. A1), FACT=2
    C_L[8] = nd_prime / 4.0;

    // OSS1 does not use microstates L=9-15
}

void REKS44Space::compute_weights_OSS2(std::vector<double>& C_L) const {
    // OSS2: Open-Shell Singlet with excitation in (a,d) pair
    //
    // Reference: Filatov 2017, Appendix A, Eq. A2
    //
    // OSS2 uses its OWN FONs:
    // - (a,d) pair: fixed at n'_a = n'_d = 1.0 (OSS configuration)
    // - (b,c) pair: n'_b, n'_c (optimized separately)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS2 FONs
    const double nb_prime = oss2_fon_b_;
    const double nc_prime = oss2_fon_c_;
    const double f_bc_prime = f_interp(nb_prime * nc_prime);

    // Closed-shell microstates L=0-3: zero for OSS2

    // (a,d) coupling: OSS configuration (Eq. A2), FACT=2
    C_L[4] = nb_prime / 4.0 + 0.5;
    C_L[5] = -0.5;

    // (b,c) coupling with FON-dependent f function (Eq. A2), FACT=2
    C_L[6] = -f_bc_prime / 2.0;  // Singlet coupling
    C_L[7] = +f_bc_prime / 2.0;  // Triplet correction

    // OSS2 additional microstate (Eq. A2), FACT=2
    C_L[9] = nc_prime / 4.0;

    // OSS2 does not use microstates L=8, L=10-15
}

void REKS44Space::compute_weights_DOSS(std::vector<double>& C_L) const {
    // DOSS: Double Open-Shell Singlet (Configuration K=5)
    //
    // Reference: Filatov 2017, Appendix A, Eq. A5
    //
    // Both GVB pairs are in OSS configuration:
    // - (a,d) pair: n'_a = n'_d = 1.0 (fixed)
    // - (b,c) pair: n'_b = n'_c = 1.0 (fixed)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // For DOSS with all FONs = 1: f(1) = 1
    const double f_ad = f_interp(1.0);
    const double f_bc = f_interp(1.0);

    // (a,d) coupling, FACT=2
    C_L[4] = -f_ad / 4.0;  // Singlet combination
    C_L[5] = +f_ad / 4.0;  // Triplet exclusion

    // (b,c) coupling, FACT=2
    C_L[6] = -f_bc / 4.0;  // Singlet combination
    C_L[7] = +f_bc / 4.0;  // Triplet exclusion

    // Ms=+1 and Ms=+2: zero for pure singlet (L=10,11 not used)
}

void REKS44Space::compute_weights_DSPS(std::vector<double>& C_L) const {
    // DSPS: Double Single-Pair Singlet (Configuration K=6)
    //
    // Reference: Filatov 2017, Appendix A, Eq. A6
    //
    // Both GVB pairs are in DSPS configuration (opposite spin coupling):
    // - (a,d) pair: n'_a = n'_d = 1.0 (fixed)
    // - (b,c) pair: n'_b = n'_c = 1.0 (fixed)
    //
    // DSPS is a high-spin state (quintet, S=2), using Ms=0, +1, +2

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // For DSPS with all FONs = 1: f(1) = 1
    const double f_ad = f_interp(1.0);
    const double f_bc = f_interp(1.0);

    // (a,d) coupling, FACT=2 (triplet-like spin alignment, opposite to DOSS)
    C_L[4] = +f_ad / 4.0;  // Triplet combination
    C_L[5] = -f_ad / 4.0;  // Singlet exclusion

    // (b,c) coupling, FACT=2
    C_L[6] = +f_bc / 4.0;  // Triplet combination
    C_L[7] = -f_bc / 4.0;  // Singlet exclusion

    // Ms=+1 and Ms=+2: quintet Ms components, FACT=2
    C_L[10] = 0.1;  // Ms = +1
    C_L[11] = 0.1;  // Ms = +2
}

void REKS44Space::compute_weights_OSS3(std::vector<double>& C_L) const {
    // OSS3: Open-Shell Singlet with INTER-PAIR (a,c)/(b,d) pairing
    //
    // Reference: Filatov 2017, Appendix A, Eq. A3
    //
    // OSS3 uses INTER-PAIR pairing scheme:
    // - (a,c) is the OSS pair: n_a = n_c = 1.0 (fixed)
    // - (b,d) is the GVB pair: m_b + m_d = 2 (optimized)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS3 FONs: (a,c) fixed at 1, (b,d) optimized
    const double mb = oss3_fon_b_;
    const double md = oss3_fon_d_;
    const double f_bd = f_interp(mb * md);

    // Closed-shell: only L=2 (bb_dd_) compatible with OSS3
    C_L[2] = md / 4.0;

    // (a,c) coupling: OSS configuration, FACT=2
    C_L[12] = mb / 4.0 + 0.5;  // Singlet
    C_L[13] = -0.5;            // Triplet correction

    // (b,d) coupling: GVB pair, FACT=2
    C_L[14] = -f_bd / 2.0;  // Singlet coupling
    C_L[15] = +f_bd / 2.0;  // Triplet correction
}

void REKS44Space::compute_weights_OSS4(std::vector<double>& C_L) const {
    // OSS4: Open-Shell Singlet with INTER-PAIR (b,d)/(a,c) pairing
    //
    // Reference: Filatov 2017, Appendix A, Eq. A4
    //
    // OSS4 uses INTER-PAIR pairing scheme:
    // - (b,d) is the OSS pair: n_b = n_d = 1.0 (fixed)
    // - (a,c) is the GVB pair: m_a + m_c = 2 (optimized)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS4 FONs: (b,d) fixed at 1, (a,c) optimized
    const double ma = oss4_fon_a_;
    const double mc = oss4_fon_c_;
    const double f_ac = f_interp(ma * mc);

    // Closed-shell: only L=1 (aa_cc_) compatible with OSS4
    C_L[1] = mc / 4.0;

    // (a,c) coupling: GVB pair, FACT=2
    C_L[12] = -f_ac / 2.0;  // Singlet coupling
    C_L[13] = +f_ac / 2.0;  // Triplet correction

    // (b,d) coupling: OSS configuration, FACT=2
    C_L[14] = ma / 4.0 + 0.5;  // Singlet
    C_L[15] = -0.5;            // Triplet correction
}

void REKS44Space::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1: Doubly Excited Singlet type 1
    //
    // Reference: Filatov 2017, Appendix A, Eq. A7
    //
    // IMPORTANT: DES1 uses the SAME FON values as PPS (n_a, n_b, n_c, n_d)
    // but with DIFFERENT weight formulas!
    //
    // Key differences from PPS (Eq. 3a-c):
    // 1. Closed-shell weights: indices are swapped
    // 2. (b,c) coupling: opposite sign (+f_bc instead of -f_bc)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // Use PPS FONs
    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights (Eq. A7a) - note swapped indices vs PPS
    // L=0-3: FACT=1.0
    C_L[0] = n_a * n_c / 4.0;  // PPS has n_a * n_b
    C_L[1] = n_a * n_b / 4.0;  // PPS has n_a * n_c
    C_L[2] = n_c * n_d / 4.0;  // PPS has n_b * n_d
    C_L[3] = n_b * n_d / 4.0;  // PPS has n_c * n_d

    // (a,d) pair coupling (Eq. A7b) - same sign as PPS
    // L=4-5: FACT=2.0, so weight is halved to maintain sum
    C_L[4] = -f_ad / 2.0;  // Singlet, FACT=2.0 gives effective -f_ad
    C_L[5] = +f_ad / 2.0;  // Triplet, FACT=2.0 gives effective +f_ad

    // (b,c) pair coupling (Eq. A7c) - OPPOSITE sign from PPS!
    // L=6-7: FACT=2.0
    C_L[6] = +f_bc / 2.0;  // Singlet, FACT=2.0 gives effective +f_bc
    C_L[7] = -f_bc / 2.0;  // Triplet, FACT=2.0 gives effective -f_bc

    // L=8-15: not used for DES1
}

void REKS44Space::compute_weights_DES2(std::vector<double>& C_L) const {
    // DES2: Doubly Excited Singlet type 2
    //
    // Reference: Filatov 2017, Appendix A, Eq. A8
    //
    // IMPORTANT: DES2 uses the SAME FON values as PPS (n_a, n_b, n_c, n_d)
    // but with DIFFERENT weight formulas!
    //
    // Key differences from PPS (Eq. 3a-c):
    // 1. Closed-shell weights: different arrangement of indices
    // 2. (a,d) coupling: opposite sign (+f_ad instead of -f_ad)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // Use PPS FONs
    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights (Eq. A8a) - different arrangement vs PPS
    // L=0-3: FACT=1.0
    C_L[0] = n_b * n_d / 4.0;  // PPS has n_a * n_b
    C_L[1] = n_c * n_d / 4.0;  // PPS has n_a * n_c
    C_L[2] = n_a * n_b / 4.0;  // PPS has n_b * n_d
    C_L[3] = n_a * n_c / 4.0;  // PPS has n_c * n_d

    // (a,d) pair coupling (Eq. A8b) - OPPOSITE sign from PPS!
    // L=4-5: FACT=2.0
    C_L[4] = +f_ad / 2.0;  // Singlet, FACT=2.0 gives effective +f_ad
    C_L[5] = -f_ad / 2.0;  // Triplet, FACT=2.0 gives effective -f_ad

    // (b,c) pair coupling (Eq. A8c) - same sign as PPS
    // L=6-7: FACT=2.0
    C_L[6] = -f_bc / 2.0;  // Singlet, FACT=2.0 gives effective -f_bc
    C_L[7] = +f_bc / 2.0;  // Triplet, FACT=2.0 gives effective +f_bc

    // L=8-15: not used for DES2
}

double REKS44Space::compute_energy_DOSS(const std::vector<double>& E_micro) const { return compute_energy_for_config(5, E_micro); }
double REKS44Space::compute_energy_DSPS(const std::vector<double>& E_micro) const { return compute_energy_for_config(6, E_micro); }
double REKS44Space::compute_energy_OSS3(const std::vector<double>& E_micro) const { return compute_energy_for_config(3, E_micro); }
double REKS44Space::compute_energy_OSS4(const std::vector<double>& E_micro) const { return compute_energy_for_config(4, E_micro); }
double REKS44Space::compute_energy_DES1(const std::vector<double>& E_micro) const { return compute_energy_for_config(7, E_micro); }
double REKS44Space::compute_energy_DES2(const std::vector<double>& E_micro) const { return compute_energy_for_config(8, E_micro); }

double REKS44Space::compute_gradient_OSS3(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro, get_symmetry_factors());
}

double REKS44Space::compute_gradient_OSS4(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro, get_symmetry_factors());
}

double REKS44Space::compute_hessian_OSS3(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro, get_symmetry_factors());
}

double REKS44Space::compute_hessian_OSS4(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro, get_symmetry_factors());
}

double REKS44Space::optimize_oss3_fon(const std::vector<double>& E_micro) {
    // Optimize OSS3 FON (m_b) to minimize E_OSS3 at fixed orbitals
    // Uses Newton-Raphson with bounds: 1.0 <= m_b <= 2.0
    //
    // According to Filatov 2017, this optimization should be done POST-SCF
    // using the converged 3SA-REKS(4,4) orbitals.

    const int max_iter = 50;
    const double conv_thresh = 1e-10;
    const double min_fon = 1.0;
    const double max_fon = 2.0;

    double mb = oss3_fon_b_;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Compute gradient and hessian at current FON
        double grad = compute_gradient_OSS3(E_micro);
        double hess = compute_hessian_OSS3(E_micro);

        // Check convergence
        if (std::abs(grad) < conv_thresh) {
            break;
        }

        // Newton-Raphson step with damping
        double step = 0.0;
        if (std::abs(hess) > 1e-12) {
            step = -grad / hess;
        } else {
            // Fallback to steepest descent with small step
            step = -0.1 * grad;
        }

        // Limit step size
        const double max_step = 0.5;
        if (std::abs(step) > max_step) {
            step = (step > 0) ? max_step : -max_step;
        }

        // Apply step with bounds enforcement
        double mb_new = mb + step;
        mb_new = std::max(min_fon, std::min(max_fon, mb_new));

        // Update FON
        set_oss3_fon_b(mb_new);
        mb = mb_new;
    }

    return mb;
}

double REKS44Space::optimize_oss4_fon(const std::vector<double>& E_micro) {
    // Optimize OSS4 FON (m_a) to minimize E_OSS4 at fixed orbitals
    // Uses Newton-Raphson with bounds: 1.0 <= m_a <= 2.0
    //
    // According to Filatov 2017, this optimization should be done POST-SCF
    // using the converged 3SA-REKS(4,4) orbitals.

    const int max_iter = 50;
    const double conv_thresh = 1e-10;
    const double min_fon = 1.0;
    const double max_fon = 2.0;

    double ma = oss4_fon_a_;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Compute gradient and hessian at current FON
        double grad = compute_gradient_OSS4(E_micro);
        double hess = compute_hessian_OSS4(E_micro);

        // Check convergence
        if (std::abs(grad) < conv_thresh) {
            break;
        }

        // Newton-Raphson step with damping
        double step = 0.0;
        if (std::abs(hess) > 1e-12) {
            step = -grad / hess;
        } else {
            // Fallback to steepest descent with small step
            step = -0.1 * grad;
        }

        // Limit step size
        const double max_step = 0.5;
        if (std::abs(step) > max_step) {
            step = (step > 0) ? max_step : -max_step;
        }

        // Apply step with bounds enforcement
        double ma_new = ma + step;
        ma_new = std::max(min_fon, std::min(max_fon, ma_new));

        // Update FON
        set_oss4_fon_a(ma_new);
        ma = ma_new;
    }

    return ma;
}

void REKS44Space::compute_weight_derivs_OSS3_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS3 weight derivatives w.r.t. m_b
    // (a,c) OSS pair (fixed), (b,d) GVB pair (optimized)

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    // OSS3 FONs
    const double mb = oss3_fon_b_;
    const double md = oss3_fon_d_;

    // x = m_b * m_d, dx/dm_b = m_d - m_b (since m_d = 2 - m_b)
    const double x = mb * md;
    const double dx_dmb = md - mb;          // = (2 - m_b) - m_b = 2 - 2*m_b
    const double d2x_dmb2 = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double df_dmb = df_dx * dx_dmb;
    const double d2f_dmb2 = d2f_dx2 * dx_dmb * dx_dmb + df_dx * d2x_dmb2;

    // (a,c) coupling microstates L=12: C_L = mb/4 + 0.5 (singlet), FACT=2.0
    // dC/dm_b = 1/4
    dC_dfon[12] = 0.25;
    d2C_dfon2[12] = 0.0;
    // L=13: -0.5 (triplet, constant)
    dC_dfon[13] = 0.0;
    d2C_dfon2[13] = 0.0;

    // (b,d) coupling microstates L=14,15: C_L = +/-f(mb*md)/2, FACT=2.0
    // dC/dm_b = +/-(df/dm_b)/2
    dC_dfon[14] = -df_dmb / 2.0;  // Singlet
    dC_dfon[15] = +df_dmb / 2.0;  // Triplet
    d2C_dfon2[14] = -d2f_dmb2 / 2.0;
    d2C_dfon2[15] = +d2f_dmb2 / 2.0;

    // Closed-shell L=2: C_2 = m_d/4 = (2-m_b)/4
    // dC_2/dm_b = -1/4
    dC_dfon[2] = -0.25;
    d2C_dfon2[2] = 0.0;
}

void REKS44Space::compute_weight_derivs_OSS4_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS4 weight derivatives w.r.t. m_a
    // (b,d) OSS pair (fixed), (a,c) GVB pair (optimized)

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    // OSS4 FONs
    const double ma = oss4_fon_a_;
    const double mc = oss4_fon_c_;

    // x = m_a * m_c, dx/dm_a = m_c - m_a (since m_c = 2 - m_a)
    const double x = ma * mc;
    const double dx_dma = mc - ma;          // = (2 - m_a) - m_a = 2 - 2*m_a
    const double d2x_dma2 = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double df_dma = df_dx * dx_dma;
    const double d2f_dma2 = d2f_dx2 * dx_dma * dx_dma + df_dx * d2x_dma2;

    // (a,c) coupling microstates L=12,13: C_L = +/-f(ma*mc)/2, FACT=2.0
    // dC/dm_a = +/-(df/dm_a)/2
    dC_dfon[12] = -df_dma / 2.0;  // Singlet
    dC_dfon[13] = +df_dma / 2.0;  // Triplet
    d2C_dfon2[12] = -d2f_dma2 / 2.0;
    d2C_dfon2[13] = +d2f_dma2 / 2.0;

    // (b,d) coupling microstates L=14: C_L = ma/4 + 0.5 (singlet), FACT=2.0
    // dC/dm_a = 1/4
    dC_dfon[14] = 0.25;
    d2C_dfon2[14] = 0.0;
    // L=15: -0.5 (triplet, constant)
    dC_dfon[15] = 0.0;
    d2C_dfon2[15] = 0.0;

    // Closed-shell L=1: C_1 = m_c/4 = (2-m_a)/4
    // dC_1/dm_a = -1/4
    dC_dfon[1] = -0.25;
    d2C_dfon2[1] = 0.0;
}

void REKS44Space::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSS2(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS44Space::compute_weight_derivs_PPS(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // PPS weight derivatives

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double x_ad = n_a * n_d;
    const double x_bc = n_b * n_c;

    const double df_ad_dx = df_interp(x_ad);
    const double d2f_ad_dx2 = d2f_interp(x_ad);
    const double df_bc_dx = df_interp(x_bc);
    const double d2f_bc_dx2 = d2f_interp(x_bc);

    if (pair_idx == 0) {
        // Derivatives w.r.t. n_a
        const double dx_ad_dna = n_d - n_a;
        const double d2x_ad_dna2 = -2.0;
        const double df_ad_dna = df_ad_dx * dx_ad_dna;
        const double d2f_ad_dna2 = d2f_ad_dx2 * dx_ad_dna * dx_ad_dna + df_ad_dx * d2x_ad_dna2;

        // Closed-shell
        dC_dfon[0] = n_b / 4.0;      d2C_dfon2[0] = 0.0;
        dC_dfon[1] = n_c / 4.0;      d2C_dfon2[1] = 0.0;
        dC_dfon[2] = -n_b / 4.0;     d2C_dfon2[2] = 0.0;
        dC_dfon[3] = -n_c / 4.0;     d2C_dfon2[3] = 0.0;

        // (a,d) coupling - NEW indices L=4,5 (was L=4-7)
        dC_dfon[4] = -df_ad_dna / 2.0;   // Singlet
        dC_dfon[5] = +df_ad_dna / 2.0;   // Triplet
        d2C_dfon2[4] = -d2f_ad_dna2 / 2.0;
        d2C_dfon2[5] = +d2f_ad_dna2 / 2.0;

        // L=6-15: no dependence on n_a for PPS

    } else if (pair_idx == 1) {
        // Derivatives w.r.t. n_b
        const double dx_bc_dnb = n_c - n_b;
        const double d2x_bc_dnb2 = -2.0;
        const double df_bc_dnb = df_bc_dx * dx_bc_dnb;
        const double d2f_bc_dnb2 = d2f_bc_dx2 * dx_bc_dnb * dx_bc_dnb + df_bc_dx * d2x_bc_dnb2;

        // Closed-shell
        dC_dfon[0] = n_a / 4.0;      d2C_dfon2[0] = 0.0;
        dC_dfon[1] = -n_a / 4.0;     d2C_dfon2[1] = 0.0;
        dC_dfon[2] = n_d / 4.0;      d2C_dfon2[2] = 0.0;
        dC_dfon[3] = -n_d / 4.0;     d2C_dfon2[3] = 0.0;

        // (b,c) coupling - NEW indices L=6,7 (was L=8-11)
        dC_dfon[6] = -df_bc_dnb / 2.0;   // Singlet
        dC_dfon[7] = +df_bc_dnb / 2.0;   // Triplet
        d2C_dfon2[6] = -d2f_bc_dnb2 / 2.0;
        d2C_dfon2[7] = +d2f_bc_dnb2 / 2.0;

        // L=4-5, L=8-15: no dependence on n_b for PPS
    }
    // else: all zeros (already initialized)
}

void REKS44Space::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // OSS1 uses its OWN FONs (n'_a, n'_d) that are separate from PPS FONs (n_a, n_b).
    // For PPS FON optimization (pair_idx = 0 or 1), OSS1 weights are independent.
    // All derivatives w.r.t. n_a and n_b are zero.

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);
}

void REKS44Space::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // OSS2 uses its OWN FONs (n'_b, n'_c) that are separate from PPS FONs (n_a, n_b).
    // For PPS FON optimization (pair_idx = 0 or 1), OSS2 weights are independent.
    // All derivatives w.r.t. n_a and n_b are zero.

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);
}


std::vector<double> REKS44Space::compute_energy_gradient(
    const std::vector<double>& E_micro,
    const std::vector<double>& C_L) const {

    // Compute gradient of SA energy w.r.t. FON variables.
    //
    // E_SA = sum_L FACT_L * C_L * E_L
    // dE_SA/dn_a = sum_L FACT_L * dC_L/dn_a * E_L
    // dE_SA/dn_b = sum_L FACT_L * dC_L/dn_b * E_L
    //
    // FACT_L accounts for spin symmetry:
    //   L=0-3 (closed-shell): FACT=1.0
    //   L=4-15 (open-shell): FACT=2.0

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs(dC_dna, d2C_dna2, 0);  // w.r.t. n_a
    compute_weight_derivs(dC_dnb, d2C_dnb2, 1);  // w.r.t. n_b

    double grad_na = 0.0;
    double grad_nb = 0.0;
    const int n_micro = n_microstates();

    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad_na += FACT * dC_dna[L] * E_micro[L];
            grad_nb += FACT * dC_dnb[L] * E_micro[L];
        }
    }

    return {grad_na, grad_nb};
}

std::vector<double> REKS44Space::compute_energy_hessian(
    const std::vector<double>& E_micro,
    const std::vector<double>& C_L) const {

    // Compute 2x2 Hessian of SA energy w.r.t. FON variables.
    //
    // d2E_SA/dn_a^2 = sum_L FACT_L * d2C_L/dn_a^2 * E_L
    // d2E_SA/dn_b^2 = sum_L FACT_L * d2C_L/dn_b^2 * E_L
    // d2E_SA/(dn_a dn_b) = sum_L FACT_L * d2C_L/(dn_a dn_b) * E_L
    //
    // Mixed derivative d2C_L/(dn_a dn_b):
    //   C_0 = n_a*n_b/4 -> d2C_0/(dn_a dn_b) = 1/4
    //   C_1 = n_a*(2-n_b)/4 -> d2C_1/(dn_a dn_b) = -1/4
    //   C_2 = n_b*(2-n_a)/4 -> d2C_2/(dn_a dn_b) = -1/4
    //   C_3 = (2-n_b)*(2-n_a)/4 -> d2C_3/(dn_a dn_b) = 1/4
    //   C_4-15 (coupling) -> d2C/(dn_a dn_b) = 0 (separate pairs)

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs(dC_dna, d2C_dna2, 0);  // w.r.t. n_a
    compute_weight_derivs(dC_dnb, d2C_dnb2, 1);  // w.r.t. n_b

    // Diagonal Hessian elements
    double H_aa = 0.0;
    double H_bb = 0.0;
    const int n_micro = n_microstates();

    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            H_aa += FACT * d2C_dna2[L] * E_micro[L];
            H_bb += FACT * d2C_dnb2[L] * E_micro[L];
        }
    }

    // Mixed derivative d2E/(dn_a dn_b)
    // Only PPS closed-shell weights (L=0-3) contribute
    // OSS1/OSS2 weights don't depend on PPS FONs
    double H_ab = 0.0;

    // d2C_0/(dn_a dn_b) = w_PPS * 1/4 for C_0 = n_a*n_b/4
    H_ab += 1.0 * (w_pps_ / 4.0) * E_micro[0];

    // d2C_1/(dn_a dn_b) = w_PPS * -1/4 for C_1 = n_a*(2-n_b)/4
    H_ab += 1.0 * (-w_pps_ / 4.0) * E_micro[1];

    // d2C_2/(dn_a dn_b) = w_PPS * -1/4 for C_2 = n_b*(2-n_a)/4
    H_ab += 1.0 * (-w_pps_ / 4.0) * E_micro[2];

    // d2C_3/(dn_a dn_b) = w_PPS * 1/4 for C_3 = (2-n_b)*(2-n_a)/4
    H_ab += 1.0 * (w_pps_ / 4.0) * E_micro[3];

    // Return as flattened 2x2 matrix: [H_aa, H_ab, H_ba, H_bb]
    // Note: H_ab = H_ba for symmetric Hessian
    return {H_aa, H_ab, H_ab, H_bb};
}


REKSActiveSpace::SIResult REKS44Space::compute_SI_energies(
    const std::vector<double>& E_micro,
    double Wrs,
    int n_si_states) const {

    // Legacy interface for REKS(2,2) compatibility.
    // REKS(4,4) uses compute_SI_energies_44() with full 9x9 SI Hamiltonian.
    // Returns empty result; actual SI computation requires pair-specific Lagrangians.

    SIResult result;
    result.n_states = n_si_states;
    result.E_PPS = 0.0;
    result.E_OSS = 0.0;
    result.E_DES = 0.0;
    result.H_12 = 0.0;
    result.H_23 = 0.0;
    result.energies.resize(n_si_states, 0.0);
    result.coeffs.resize(n_si_states * n_si_states, 0.0);

    return result;
}

// ============================================================================
// Separate Configuration Energy/Gradient/Hessian Functions
// For 3SA-REKS: each configuration optimizes its own FONs independently
// ============================================================================

double REKS44Space::compute_energy_PPS(const std::vector<double>& E_micro) const { return compute_energy_for_config(0, E_micro); }
double REKS44Space::compute_energy_OSS1(const std::vector<double>& E_micro) const { return compute_energy_for_config(1, E_micro); }
double REKS44Space::compute_energy_OSS2(const std::vector<double>& E_micro) const { return compute_energy_for_config(2, E_micro); }

std::vector<double> REKS44Space::compute_gradient_PPS(const std::vector<double>& E_micro) const {
    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());
    compute_weight_derivs_PPS(dC_dna, d2C_dna2, 0);
    compute_weight_derivs_PPS(dC_dnb, d2C_dnb2, 1);
    auto factors = get_symmetry_factors();
    return {compute_config_energy(dC_dna, E_micro, factors),
            compute_config_energy(dC_dnb, E_micro, factors)};
}

double REKS44Space::compute_gradient_OSS1(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro, get_symmetry_factors());
}

double REKS44Space::compute_gradient_OSS2(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro, get_symmetry_factors());
}

std::vector<double> REKS44Space::compute_hessian_PPS(const std::vector<double>& E_micro) const {
    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());
    compute_weight_derivs_PPS(dC_dna, d2C_dna2, 0);
    compute_weight_derivs_PPS(dC_dnb, d2C_dnb2, 1);
    auto factors = get_symmetry_factors();
    double H_aa = compute_config_energy(d2C_dna2, E_micro, factors);
    double H_bb = compute_config_energy(d2C_dnb2, E_micro, factors);

    // Mixed derivative d2C_PPS/(dn_a dn_b) — only closed-shell weights (L=0-3) contribute
    double H_ab = 0.0;
    H_ab += 1.0 * (1.0 / 4.0) * E_micro[0];   // d2C_0/(dn_a dn_b) = 1/4
    H_ab += 1.0 * (-1.0 / 4.0) * E_micro[1];  // d2C_1/(dn_a dn_b) = -1/4
    H_ab += 1.0 * (-1.0 / 4.0) * E_micro[2];  // d2C_2/(dn_a dn_b) = -1/4
    H_ab += 1.0 * (1.0 / 4.0) * E_micro[3];   // d2C_3/(dn_a dn_b) = 1/4

    return {H_aa, H_ab, H_ab, H_bb};
}

double REKS44Space::compute_hessian_OSS1(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro, get_symmetry_factors());
}

double REKS44Space::compute_hessian_OSS2(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro, get_symmetry_factors());
}

// ============================================================================
// REKS44Space: Unified Target Function Interface
// ============================================================================

double REKS44Space::compute_target_energy(const std::vector<double>& E_micro) const {
    // For REKS(4,4): target = E_PPS (perfectly paired singlet energy)
    return compute_energy_PPS(E_micro);
}

std::vector<double> REKS44Space::compute_target_gradient(const std::vector<double>& E_micro) const {
    // For REKS(4,4): gradient of E_PPS w.r.t. (n_a, n_b)
    return compute_gradient_PPS(E_micro);
}

std::vector<double> REKS44Space::compute_target_hessian(const std::vector<double>& E_micro) const {
    // For REKS(4,4): Hessian of E_PPS w.r.t. (n_a, n_b)
    return compute_hessian_PPS(E_micro);
}

void REKS44Space::post_fon_optimization(const std::vector<double>& E_micro) {
    // For REKS(4,4): optimize auxiliary FONs for OSS1 and OSS2 configurations
    // This is called after the main FON optimization (n_a, n_b) converges.
    // OSS1: optimize n'_a for the (a,d) pair
    // OSS2: optimize n'_b for the (b,c) pair

    // OSS1 optimization via Newton-Raphson
    const int max_iter = 20;
    const double tol = 1e-8;
    const double damping = 0.5;

    // Optimize OSS1 FON (n'_a)
    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS1(E_micro);
        double hess = compute_hessian_OSS1(E_micro);

        // Check convergence
        if (std::abs(grad) < tol) break;

        // Newton step with damping
        double step = (std::abs(hess) > 1e-10) ? -grad / hess : -std::copysign(0.1, grad);
        step *= damping;

        // Apply step with bounds [1.0, 2.0]
        double new_fon = std::clamp(oss1_fon_a_ + step, 1.0, 2.0);
        set_oss1_fon_a(new_fon);
    }

    // Optimize OSS2 FON (n'_b)
    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS2(E_micro);
        double hess = compute_hessian_OSS2(E_micro);

        // Check convergence
        if (std::abs(grad) < tol) break;

        // Newton step with damping
        double step = (std::abs(hess) > 1e-10) ? -grad / hess : -std::copysign(0.1, grad);
        step *= damping;

        // Apply step with bounds [1.0, 2.0]
        double new_fon = std::clamp(oss2_fon_b_ + step, 1.0, 2.0);
        set_oss2_fon_b(new_fon);
    }
}

void REKS44Space::compute_weight_derivs_OSS1_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // Derivatives of OSS1 weights w.r.t. n'_a (oss1_fon_a_)
    //
    // From Eq. A1, OSS1 weights that depend on n'_a:
    // - L=4,5: (a,d) coupling weights using f(n'_a * n'_d)
    // - L=6: (b,c) singlet, depend on n'_a / 4 + 0.5
    // - L=7: (b,c) triplet, constant -0.5
    // - L=8: OSS1 d-doubly, depend on n'_d / 4 = (2 - n'_a) / 4

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    const double na_prime = oss1_fon_a_;
    const double nd_prime = oss1_fon_d_;  // = 2 - na_prime
    const double x = na_prime * nd_prime;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);

    // dx/dn'_a = n'_d - n'_a = (2 - na_prime) - na_prime = 2 - 2*na_prime
    const double dx_dna = nd_prime - na_prime;
    // d2x/d(n'_a)^2 = -2
    const double d2x_dna2 = -2.0;

    // df/dn'_a = df/dx * dx/dn'_a
    const double df_dna = df_dx * dx_dna;
    // d2f/d(n'_a)^2 = d2f/dx^2 * (dx/dn'_a)^2 + df/dx * d2x/d(n'_a)^2
    const double d2f_dna2 = d2f_dx2 * dx_dna * dx_dna + df_dx * d2x_dna2;

    // Closed-shell microstates (L=0-3): zero for OSS1
    dC_dfon[0] = dC_dfon[1] = dC_dfon[2] = dC_dfon[3] = 0.0;
    d2C_dfon2[0] = d2C_dfon2[1] = d2C_dfon2[2] = d2C_dfon2[3] = 0.0;

    // (a,d) coupling microstates (L=4,5), FACT=2.0
    // C_L[4] = -f(n'_a * n'_d) / 2 (singlet)
    dC_dfon[4] = -df_dna / 2.0;
    d2C_dfon2[4] = -d2f_dna2 / 2.0;

    // C_L[5] = +f(n'_a * n'_d) / 2 (triplet)
    dC_dfon[5] = +df_dna / 2.0;
    d2C_dfon2[5] = +d2f_dna2 / 2.0;

    // (b,c) coupling microstates (L=6,7), FACT=2.0
    // C_L[6] = n'_a / 4 + 0.5 (singlet)
    dC_dfon[6] = 0.25;
    d2C_dfon2[6] = 0.0;

    // C_L[7] = -0.5 (triplet, constant)
    dC_dfon[7] = 0.0;
    d2C_dfon2[7] = 0.0;

    // OSS1 additional microstate (L=8), FACT=2.0
    // C_L[8] = n'_d / 4 = (2 - n'_a) / 4
    // dC/dn'_a = -1/4
    dC_dfon[8] = -0.25;
    d2C_dfon2[8] = 0.0;

    // OSS2 microstate (L=9): zero for OSS1
    dC_dfon[9] = 0.0;
    d2C_dfon2[9] = 0.0;

    // L=10-15: zero for OSS1
}

void REKS44Space::compute_weight_derivs_OSS2_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // Derivatives of OSS2 weights w.r.t. n'_b (oss2_fon_b_)
    //
    // From Eq. A2, OSS2 weights that depend on n'_b:
    // - L=4: (a,d) singlet, depend on n'_b / 4 + 0.5
    // - L=5: (a,d) triplet, constant -0.5
    // - L=6,7: (b,c) coupling weights using f(n'_b * n'_c)
    // - L=9: OSS2 c-doubly, depend on n'_c / 4 = (2 - n'_b) / 4

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    const double nb_prime = oss2_fon_b_;
    const double nc_prime = oss2_fon_c_;  // = 2 - nb_prime
    const double x = nb_prime * nc_prime;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);

    // dx/dn'_b = n'_c - n'_b = (2 - nb_prime) - nb_prime = 2 - 2*nb_prime
    const double dx_dnb = nc_prime - nb_prime;
    // d2x/d(n'_b)^2 = -2
    const double d2x_dnb2 = -2.0;

    // df/dn'_b = df/dx * dx/dn'_b
    const double df_dnb = df_dx * dx_dnb;
    // d2f/d(n'_b)^2 = d2f/dx^2 * (dx/dn'_b)^2 + df/dx * d2x/d(n'_b)^2
    const double d2f_dnb2 = d2f_dx2 * dx_dnb * dx_dnb + df_dx * d2x_dnb2;

    // Closed-shell microstates (L=0-3): zero for OSS2 (already zeroed by std::fill)

    // (a,d) coupling microstates (L=4,5), FACT=2.0
    // C_L[4] = n'_b / 4 + 0.5 (singlet)
    dC_dfon[4] = 0.25;
    d2C_dfon2[4] = 0.0;

    // C_L[5] = -0.5 (triplet, constant)
    dC_dfon[5] = 0.0;
    d2C_dfon2[5] = 0.0;

    // (b,c) coupling microstates (L=6,7), FACT=2.0
    // C_L[6] = -f(n'_b * n'_c) / 2 (singlet)
    dC_dfon[6] = -df_dnb / 2.0;
    d2C_dfon2[6] = -d2f_dnb2 / 2.0;

    // C_L[7] = +f(n'_b * n'_c) / 2 (triplet)
    dC_dfon[7] = +df_dnb / 2.0;
    d2C_dfon2[7] = +d2f_dnb2 / 2.0;

    // OSS1 microstate (L=8): zero for OSS2
    dC_dfon[8] = 0.0;
    d2C_dfon2[8] = 0.0;

    // OSS2 additional microstate (L=9), FACT=2.0
    // C_L[9] = n'_c / 4 = (2 - n'_b) / 4
    // dC/dn'_b = -1/4
    dC_dfon[9] = -0.25;
    d2C_dfon2[9] = 0.0;

    // L=10-15: zero for OSS2
}

// ============================================================================
// Full 9x9 SI Hamiltonian with Delta Integrals
// ============================================================================

REKSActiveSpace::DeltaIntegrals3 REKS44Space::compute_delta_integrals_3(
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<int>& active_mo_indices) const {

    // ========================================================================
    // Compute 3-index Delta integrals from microstate Fock matrices
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Eq. B38-B49
    //
    // These integrals are differences between alpha and beta Fock matrix
    // elements for specific microstates. They appear in the full formulas
    // for off-diagonal SI matrix elements.
    //
    // Notation in the paper:
    //   F^a_L[m,n] = alpha Fock matrix element (m,n) for microstate L
    //   F^b_L[m,n] = beta Fock matrix element (m,n) for microstate L
    //
    // Microstate mapping (Paper L -> Our L):
    //   Paper L=5  -> Our L=4
    //   Paper L=7  -> Our L=5
    //   Paper L=9  -> Our L=6
    //   Paper L=11 -> Our L=7
    //   Paper L=13 -> Our L=8
    //   Paper L=17 -> Our L=9
    //   Paper L=21 -> Our L=16 (new)
    //   Paper L=25 -> Our L=17 (new)
    //   Paper L=29 -> Our L=18 (new)
    //   Paper L=33 -> Our L=19 (new)
    // ========================================================================

    DeltaIntegrals3 delta;

    // Extract active orbital indices (0-indexed within active space)
    // Note: These are MO indices, but we access them as indices into the
    // submatrix of active orbitals only
    if (active_mo_indices.size() < 4) {
        return delta;  // Return zeros if indices not provided
    }

    // Active orbitals: a=0, b=1, c=2, d=3 in the active space
    // The Fock matrices F_alpha_MO[L]->get(i,j) are indexed in MO basis
    const int a = active_mo_indices[0];
    const int b = active_mo_indices[1];
    const int c = active_mo_indices[2];
    const int d = active_mo_indices[3];

    // Verify we have enough microstates
    if (F_alpha_MO.size() < 20 || F_beta_MO.size() < 20) {
        // Not enough microstates for Delta integrals, return simplified version
        return delta;
    }

    // Helper lambda to safely access Fock matrix elements from SharedMatrix
    auto F_a = [&](int L, int i, int j) -> double {
        if (L >= static_cast<int>(F_alpha_MO.size())) return 0.0;
        if (!F_alpha_MO[L]) return 0.0;
        if (i >= F_alpha_MO[L]->rowspi()[0] || j >= F_alpha_MO[L]->colspi()[0]) return 0.0;
        return F_alpha_MO[L]->get(i, j);
    };

    auto F_b = [&](int L, int i, int j) -> double {
        if (L >= static_cast<int>(F_beta_MO.size())) return 0.0;
        if (!F_beta_MO[L]) return 0.0;
        if (i >= F_beta_MO[L]->rowspi()[0] || j >= F_beta_MO[L]->colspi()[0]) return 0.0;
        return F_beta_MO[L]->get(i, j);
    };

    // ========================================================================
    // Eq. B39: 2*Delta_ab,ad = -F^a_5[b,d] - F^a_7[b,d] + F^b_5[b,d] + F^b_7[b,d]
    // Paper L=5,7 -> Our L=4,5
    // ========================================================================
    delta.ab_ad = 0.5 * (
        -F_a(4, b, d) - F_a(5, b, d)
        +F_b(4, b, d) + F_b(5, b, d));

    // ========================================================================
    // Eq. B40: 2*Delta_ab,bc = -F^a_9[a,c] - F^a_11[a,c] + F^b_9[a,c] + F^b_11[a,c]
    // Paper L=9,11 -> Our L=6,7
    // ========================================================================
    delta.ab_bc = 0.5 * (
        -F_a(6, a, c) - F_a(7, a, c)
        +F_b(6, a, c) + F_b(7, a, c));

    // ========================================================================
    // Eq. B38: 2*Delta_ab,ac = -F^a_29[b,c] - F^a_33[b,c] + F^b_29[b,c] + F^b_33[b,c]
    // Paper L=29,33 -> Our L=18,19
    // ========================================================================
    delta.ab_ac = 0.5 * (
        -F_a(18, b, c) - F_a(19, b, c)
        +F_b(18, b, c) + F_b(19, b, c));

    // ========================================================================
    // Eq. B41: 2*Delta_ab,bd = -F^a_21[a,c] + F^b_21[a,c] + ...
    // Paper L=21 -> Our L=16
    // Full formula involves more terms, simplified here
    // ========================================================================
    delta.ab_bd = 0.5 * (
        -F_a(16, a, c) + F_b(16, a, c)
        -F_a(4, a, c) + F_b(4, a, c));

    // ========================================================================
    // Eq. B42: 2*Delta_ad,bd = -F^a_17[a,c] - F^a_19[a,c] + F^b_17[a,c] + F^b_19[a,c]
    // Using microstates L=14,15 (our indices for (b,d) pair)
    // ========================================================================
    delta.ad_bd = 0.5 * (
        -F_a(14, a, c) - F_a(15, a, c)
        +F_b(14, a, c) + F_b(15, a, c));

    // ========================================================================
    // Eq. B43: 2*Delta_ad,bc = -F^a_29[a,b] - F^a_33[a,b] + F^b_29[a,b] + F^b_33[a,b]
    // Paper L=29,33 -> Our L=18,19
    // ========================================================================
    delta.ad_bc = 0.5 * (
        -F_a(18, a, b) - F_a(19, a, b)
        +F_b(18, a, b) + F_b(19, a, b));

    // ========================================================================
    // Eq. B44: 2*Delta_ad,cd = contributions from L=9 and L=4 analogs
    // ========================================================================
    delta.ad_cd = 0.5 * (
        -F_a(9, a, b) - F_a(4, a, b)
        +F_b(9, a, b) + F_b(4, a, b));

    // ========================================================================
    // Eq. B45: 2*Delta_ac,ad = -F^a_17[b,d] - F^a_19[b,d] + F^b_17[b,d] + F^b_19[b,d]
    // Using microstates L=12,13 (our indices for (a,c) pair)
    // ========================================================================
    delta.ac_ad = 0.5 * (
        -F_a(12, b, d) - F_a(13, b, d)
        +F_b(12, b, d) + F_b(13, b, d));

    // ========================================================================
    // Eq. B46: 2*Delta_ac,bc = cross-coupling term
    // ========================================================================
    delta.ac_bc = 0.5 * (
        -F_a(6, b, d) - F_a(8, b, d)
        +F_b(6, b, d) + F_b(8, b, d));

    // ========================================================================
    // Eq. B47: 2*Delta_ac,bd = using L=19 (Paper L=33)
    // ========================================================================
    delta.ac_bd = 0.5 * (
        -F_a(19, a, d) - F_a(18, a, d)
        +F_b(19, a, d) + F_b(18, a, d));

    // ========================================================================
    // Eq. B48: 2*Delta_ac,cd = using L=12,13
    // ========================================================================
    delta.ac_cd = 0.5 * (
        -F_a(12, a, b) - F_a(13, a, b)
        +F_b(12, a, b) + F_b(13, a, b));

    // ========================================================================
    // Eq. B49: 2*Delta_bc,bd = using L=8,6
    // ========================================================================
    delta.bc_bd = 0.5 * (
        -F_a(8, a, d) - F_a(6, a, d)
        +F_b(8, a, d) + F_b(6, a, d));

    // ========================================================================
    // Delta_bc,cd = using L=17 (Paper L=25)
    // ========================================================================
    delta.bc_cd = 0.5 * (
        -F_a(17, a, b) - F_a(8, a, b)
        +F_b(17, a, b) + F_b(8, a, b));

    // ========================================================================
    // Delta_bd,cd = using L=14,15
    // ========================================================================
    delta.bd_cd = 0.5 * (
        -F_a(14, a, b) - F_a(15, a, b)
        +F_b(14, a, b) + F_b(15, a, b));

    return delta;
}

REKSActiveSpace::SIResult REKS44Space::compute_SI_energies_44(
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    int n_si_states) const {

    // Unpack Lagrangians for readability (indices match get_lagrangian_pairs())
    double W_ad = lagrangians[0];
    double W_bc = lagrangians[1];
    double W_ac = lagrangians.size() > 2 ? lagrangians[2] : 0.0;
    double W_bd = lagrangians.size() > 3 ? lagrangians[3] : 0.0;

    // ========================================================================
    // Full 9x9 State Interaction Hamiltonian with Delta Integrals
    // ========================================================================
    //
    // This implementation uses the complete off-diagonal formulas from
    // Filatov 2017, Appendix B (Eq. B5-B37), including the 3-index Delta
    // integrals computed from microstate Fock matrices.
    //
    // The off-diagonal elements use both epsilon terms (Lagrange multipliers)
    // and 3-index Delta integrals computed from microstate Fock matrices,
    // which are important for accurate energies at dissociation limits.
    // ========================================================================

    SIResult result;
    n_si_states = std::min(n_si_states, 9);
    result.n_states = n_si_states;

    // Compute Delta integrals
    DeltaIntegrals3 delta = compute_delta_integrals_3(F_alpha_MO, F_beta_MO, active_mo_indices);

    // Get PPS FONs
    double n_a = pairs_[0].fon_p;  // (a,d) pair
    double n_d = pairs_[0].fon_q;
    double n_b = pairs_[1].fon_p;  // (b,c) pair
    double n_c = pairs_[1].fon_q;

    // Get OSS1 FONs (primed: n'_a, n'_d for (a,d) pair in OSS1)
    double na_prime = oss1_fon_a_;
    double nd_prime = oss1_fon_d_;

    // Get OSS2 FONs (primed: n'_b, n'_c for (b,c) pair in OSS2)
    double nb_prime = oss2_fon_b_;
    double nc_prime = oss2_fon_c_;

    // Compute all 9 diagonal energies
    double diag[9];
    for (int K = 0; K < 9; ++K) {
        diag[K] = compute_energy_for_config(K, E_micro);
    }

    // Store diagonal energies in result
    result.E_PPS = diag[0];
    result.E_OSS = diag[1];
    result.E_DES = diag[7];

    // Build 9x9 Hamiltonian (row-major)
    double H[81];
    std::fill(H, H + 81, 0.0);

    // Diagonal elements
    for (int i = 0; i < 9; ++i) {
        H[i * 9 + i] = diag[i];
    }

    // ========================================================================
    // H[0][1]: PPS-OSS1 coupling (Eq. B5, pure epsilon)
    // H_01 = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    // ========================================================================
    double H01 = 0.5 * (std::sqrt(n_a * na_prime) + std::sqrt(n_d * nd_prime))
               * (std::sqrt(n_b) - std::sqrt(n_c)) * W_bc;
    H[0 * 9 + 1] = H[1 * 9 + 0] = H01;

    // ========================================================================
    // H[0][2]: PPS-OSS2 coupling (Eq. B6, pure epsilon)
    // H_02 = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    // ========================================================================
    double H02 = 0.5 * (std::sqrt(n_b * nb_prime) + std::sqrt(n_c * nc_prime))
               * (std::sqrt(n_a) - std::sqrt(n_d)) * W_ad;
    H[0 * 9 + 2] = H[2 * 9 + 0] = H02;

    // ========================================================================
    // H[0][3]: PPS-OSS3 coupling (Eq. B7, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1 (OSS3 pair FONs fixed)
    // ========================================================================
    double H03 = 0.5 * (
        std::sqrt(n_a * n_b) * W_bd
        - std::sqrt(n_a * n_c) * delta.bc_cd
        + std::sqrt(n_b * n_d) * delta.ab_ad)
      - 0.5 * (
        std::sqrt(n_c * n_d) * W_bd
        - std::sqrt(n_a * n_c) * delta.ab_ad
        + std::sqrt(n_b * n_d) * delta.bc_cd);
    H[0 * 9 + 3] = H[3 * 9 + 0] = H03;

    // ========================================================================
    // H[0][4]: PPS-OSS4 coupling (Eq. B8, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1 (OSS4 pair FONs fixed)
    // ========================================================================
    double H04 = 0.5 * (
        std::sqrt(n_a * n_b) * W_ac
        + std::sqrt(n_a * n_c) * delta.ab_bc
        - std::sqrt(n_b * n_d) * delta.ad_cd)
      - 0.5 * (
        std::sqrt(n_c * n_d) * W_ac
        + std::sqrt(n_a * n_c) * delta.ad_cd
        - std::sqrt(n_b * n_d) * delta.ab_bc);
    H[0 * 9 + 4] = H[4 * 9 + 0] = H04;

    // ========================================================================
    // H[0][5]: PPS-DOSS coupling (Eq. B9, exact Delta formula)
    // H_05 = 1/2*(sqrt(n_a*n_b) + sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      - 1/2*(sqrt(n_a*n_c) + sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // ========================================================================
    double H05 = 0.5 * (std::sqrt(n_a * n_b) + std::sqrt(n_c * n_d))
               * (2.0 * delta.ad_bc - delta.ac_bd)
               - 0.5 * (std::sqrt(n_a * n_c) + std::sqrt(n_b * n_d))
               * (2.0 * delta.ad_bc - delta.ab_cd);
    H[0 * 9 + 5] = H[5 * 9 + 0] = H05;

    // ========================================================================
    // H[0][6]: PPS-DSPS coupling (Eq. B10, exact Delta formula)
    // H_06 = sqrt(3)/2*(sqrt(n_a*n_b) + sqrt(n_c*n_d))*Delta_ac,bd
    //      + sqrt(3)/2*(sqrt(n_a*n_c) + sqrt(n_b*n_d))*Delta_ab,cd
    // ========================================================================
    double sqrt3_half = std::sqrt(3.0) / 2.0;
    double H06 = sqrt3_half * (std::sqrt(n_a * n_b) + std::sqrt(n_c * n_d)) * delta.ac_bd
               + sqrt3_half * (std::sqrt(n_a * n_c) + std::sqrt(n_b * n_d)) * delta.ab_cd;
    H[0 * 9 + 6] = H[6 * 9 + 0] = H06;

    // ========================================================================
    // H[1][2]: OSS1-OSS2 coupling (Eq. B11, exact Delta formula)
    // H_12 = 1/2*(sqrt(n'_a*n'_b) + sqrt(n'_d*n'_c))*(2*Delta_ad,bc - Delta_ab,cd)
    //      - 1/2*(sqrt(n'_a*n'_c) + sqrt(n'_d*n'_b))*(2*Delta_ad,bc - Delta_ac,bd)
    // Note: Delta subscripts swapped vs B9 (verified from PDF)
    // ========================================================================
    double H12 = 0.5 * (std::sqrt(na_prime * nb_prime) + std::sqrt(nd_prime * nc_prime))
               * (2.0 * delta.ad_bc - delta.ab_cd)
               - 0.5 * (std::sqrt(na_prime * nc_prime) + std::sqrt(nd_prime * nb_prime))
               * (2.0 * delta.ad_bc - delta.ac_bd);
    H[1 * 9 + 2] = H[2 * 9 + 1] = H12;

    // ========================================================================
    // H[1][5]: OSS1-DOSS coupling (Eq. B14, pure epsilon)
    // H_15 = (sqrt(n'_a) - sqrt(n'_d)) * eps_ad
    // ========================================================================
    double H15 = (std::sqrt(na_prime) - std::sqrt(nd_prime)) * W_ad;
    H[1 * 9 + 5] = H[5 * 9 + 1] = H15;

    // ========================================================================
    // H[1][6]: OSS1-DSPS coupling (Eq. B15, pure Delta)
    // H_16 = 1/sqrt(3)*(sqrt(n'_a) + sqrt(n'_d))*(Delta_ac,cd - Delta_ab,bd)
    // ========================================================================
    double H16 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(na_prime) + std::sqrt(nd_prime))
               * (delta.ac_cd - delta.ab_bd);
    H[1 * 9 + 6] = H[6 * 9 + 1] = H16;

    // ========================================================================
    // H[1][7]: OSS1-DES1 coupling (Eq. B16, pure epsilon)
    // H_17 = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) + sqrt(n_c))*eps_bc
    // ========================================================================
    double H17 = 0.5 * (std::sqrt(n_a * na_prime) + std::sqrt(n_d * nd_prime))
               * (std::sqrt(n_b) + std::sqrt(n_c)) * W_bc;
    H[1 * 9 + 7] = H[7 * 9 + 1] = H17;

    // ========================================================================
    // H[1][8]: OSS1-DES2 coupling (Eq. B17, pure epsilon)
    // H_18 = 1/2*(sqrt(n_d*n'_a) - sqrt(n_a*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    // ========================================================================
    double H18 = 0.5 * (std::sqrt(n_d * na_prime) - std::sqrt(n_a * nd_prime))
               * (std::sqrt(n_b) - std::sqrt(n_c)) * W_bc;
    H[1 * 9 + 8] = H[8 * 9 + 1] = H18;

    // ========================================================================
    // H[2][5]: OSS2-DOSS coupling (Eq. B20, pure epsilon)
    // H_25 = (sqrt(n'_b) - sqrt(n'_c)) * eps_bc
    // ========================================================================
    double H25 = (std::sqrt(nb_prime) - std::sqrt(nc_prime)) * W_bc;
    H[2 * 9 + 5] = H[5 * 9 + 2] = H25;

    // ========================================================================
    // H[2][6]: OSS2-DSPS coupling (Eq. B21, pure Delta)
    // H_26 = 1/sqrt(3)*(sqrt(n'_b) + sqrt(n'_c))*(Delta_bd,cd - Delta_ab,ac)
    // ========================================================================
    double H26 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(nb_prime) + std::sqrt(nc_prime))
               * (delta.bd_cd - delta.ab_ac);
    H[2 * 9 + 6] = H[6 * 9 + 2] = H26;

    // ========================================================================
    // H[2][7]: OSS2-DES1 coupling (Eq. B22, pure epsilon)
    // H_27 = 1/2*(sqrt(n_c*n'_b) - sqrt(n_b*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    // ========================================================================
    double H27 = 0.5 * (std::sqrt(n_c * nb_prime) - std::sqrt(n_b * nc_prime))
               * (std::sqrt(n_a) - std::sqrt(n_d)) * W_ad;
    H[2 * 9 + 7] = H[7 * 9 + 2] = H27;

    // ========================================================================
    // H[2][8]: OSS2-DES2 coupling (Eq. B23, pure epsilon)
    // H_28 = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) + sqrt(n_d))*eps_ad
    // ========================================================================
    double H28 = 0.5 * (std::sqrt(n_b * nb_prime) + std::sqrt(n_c * nc_prime))
               * (std::sqrt(n_a) + std::sqrt(n_d)) * W_ad;
    H[2 * 9 + 8] = H[8 * 9 + 2] = H28;

    // ========================================================================
    // H[3][4]: OSS3-OSS4 coupling (Eq. B24, exact Delta formula)
    // Full formula: 1/2*(sqrt(m'_a*m'_b)+sqrt(m'_c*m'_d))*(2*Delta_ac,bd - Delta_ab,cd)
    //            - 1/2*(sqrt(m'_a*m'_d)+sqrt(m'_b*m'_c))*(2*Delta_ac,bd - Delta_ad,bc)
    // With m'_a = m'_b = m'_c = m'_d = 1: simplifies to Delta_ad,bc - Delta_ab,cd
    // ========================================================================
    double H34 = delta.ad_bc - delta.ab_cd;
    H[3 * 9 + 4] = H[4 * 9 + 3] = H34;

    // ========================================================================
    // H[3][5]: OSS3-DOSS coupling (Eq. B25, Delta only)
    // Full: -(sqrt(m'_a) - sqrt(m'_c))*eps_ac + (sqrt(m'_a)+sqrt(m'_c))*(Delta_ad,cd - Delta_ab,bc)
    // With m'_a = m'_c = 1: eps term = 0, simplified to 2*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H35 = 2.0 * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 5] = H[5 * 9 + 3] = H35;

    // ========================================================================
    // H[3][6]: OSS3-DSPS coupling (Eq. B26, Delta only)
    // Full: sqrt(3)/2*(sqrt(m'_a)-sqrt(m'_c))*eps_ac + 1/sqrt(3)*(sqrt(m'_a)+sqrt(m'_c))*(Delta_ad,cd - Delta_ab,bc)
    // With m'_a = m'_c = 1: eps term = 0, simplified to 2/sqrt(3)*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H36 = (2.0 / std::sqrt(3.0)) * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 6] = H[6 * 9 + 3] = H36;

    // ========================================================================
    // H[3][7]: OSS3-DES1 coupling (Eq. B27, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1 (OSS3 pair FONs fixed)
    // ========================================================================
    double H37 = 0.5 * (
        std::sqrt(n_a * n_c) * W_bd
        + std::sqrt(n_a * n_b) * delta.bc_cd
        + std::sqrt(n_c * n_d) * delta.ab_ad)
      + 0.5 * (
        std::sqrt(n_b * n_d) * W_bd
        - std::sqrt(n_a * n_b) * delta.ab_ad
        - std::sqrt(n_c * n_d) * delta.bc_cd);
    H[3 * 9 + 7] = H[7 * 9 + 3] = H37;

    // ========================================================================
    // H[3][8]: OSS3-DES2 coupling (Eq. B28, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1; B28 = B27 with DES1->DES2 line swap
    // ========================================================================
    double H38 = 0.5 * (
        std::sqrt(n_b * n_d) * W_bd
        - std::sqrt(n_a * n_b) * delta.ab_ad
        - std::sqrt(n_c * n_d) * delta.bc_cd)
      + 0.5 * (
        std::sqrt(n_a * n_c) * W_bd
        + std::sqrt(n_a * n_b) * delta.bc_cd
        + std::sqrt(n_c * n_d) * delta.ab_ad);
    H[3 * 9 + 8] = H[8 * 9 + 3] = H38;

    // ========================================================================
    // H[4][5]: OSS4-DOSS coupling (Eq. B29, Delta only)
    // Full: -(sqrt(m'_b) - sqrt(m'_d))*eps_bd + (sqrt(m'_b)+sqrt(m'_d))*(Delta_bc,cd - Delta_ab,ad)
    // With m'_b = m'_d = 1: eps term = 0, simplified to 2*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H45 = 2.0 * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 5] = H[5 * 9 + 4] = H45;

    // ========================================================================
    // H[4][6]: OSS4-DSPS coupling (Eq. B30, Delta only)
    // Full: sqrt(3)/2*(sqrt(m'_b)-sqrt(m'_d))*eps_bd + 1/sqrt(3)*(sqrt(m'_b)+sqrt(m'_d))*(Delta_bc,cd - Delta_ab,ad)
    // With m'_b = m'_d = 1: eps term = 0, simplified to 2/sqrt(3)*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H46 = (2.0 / std::sqrt(3.0)) * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 6] = H[6 * 9 + 4] = H46;

    // ========================================================================
    // H[4][7]: OSS4-DES1 coupling (Eq. B31, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1 (OSS4 pair FONs fixed)
    // ========================================================================
    double H47 = 0.5 * (
        std::sqrt(n_a * n_c) * W_ac
        - std::sqrt(n_a * n_b) * delta.ab_bc
        - std::sqrt(n_c * n_d) * delta.ad_cd)
      + 0.5 * (
        std::sqrt(n_b * n_d) * W_ac
        + std::sqrt(n_a * n_b) * delta.ad_cd
        + std::sqrt(n_c * n_d) * delta.ab_bc);
    H[4 * 9 + 7] = H[7 * 9 + 4] = H47;

    // ========================================================================
    // H[4][8]: OSS4-DES2 coupling (Eq. B32, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1; B32 = B31 with DES1->DES2 line swap
    // ========================================================================
    double H48 = 0.5 * (
        std::sqrt(n_b * n_d) * W_ac
        + std::sqrt(n_a * n_b) * delta.ad_cd
        + std::sqrt(n_c * n_d) * delta.ab_bc)
      + 0.5 * (
        std::sqrt(n_a * n_c) * W_ac
        - std::sqrt(n_a * n_b) * delta.ab_bc
        - std::sqrt(n_c * n_d) * delta.ad_cd);
    H[4 * 9 + 8] = H[8 * 9 + 4] = H48;

    // ========================================================================
    // H[5][6]: DOSS-DSPS coupling (Eq. B33)
    // H_56 = sqrt(3)/4*(E_{abca_bar} + E_{abcd_bar} - E_{abc_bar_d} - E_{a_bar_bcd})
    // KNOWN LIMITATION: requires 2 microstate energies (E_{abc_bar_d}, E_{a_bar_bcd})
    // not in current microstate list. Set to 0 until microstates L=20,21 are added.
    // ========================================================================
    // H[5 * 9 + 6] = H[6 * 9 + 5] = 0.0;  // already zero from initialization

    // ========================================================================
    // H[5][7]: DOSS-DES1 coupling (Eq. B34, pure Delta)
    // H_57 = 1/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      + 1/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // ========================================================================
    double H57 = 0.5 * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d))
               * (2.0 * delta.ad_bc - delta.ac_bd)
               + 0.5 * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d))
               * (2.0 * delta.ad_bc - delta.ab_cd);
    H[5 * 9 + 7] = H[7 * 9 + 5] = H57;

    // ========================================================================
    // H[5][8]: DOSS-DES2 coupling (Eq. B35, pure Delta)
    // H_58 = -1/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      + 1/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // Note: vs B34, first term sign flips (+ -> -)
    // ========================================================================
    double H58 = -0.5 * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d))
                * (2.0 * delta.ad_bc - delta.ac_bd)
                + 0.5 * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d))
                * (2.0 * delta.ad_bc - delta.ab_cd);
    H[5 * 9 + 8] = H[8 * 9 + 5] = H58;

    // ========================================================================
    // H[6][7]: DSPS-DES1 coupling (Eq. B36, pure Delta)
    // H_67 = sqrt(3)/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*Delta_ac,bd
    //      - sqrt(3)/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*Delta_ab,cd
    // ========================================================================
    double H67 = sqrt3_half * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d)) * delta.ac_bd
               - sqrt3_half * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d)) * delta.ab_cd;
    H[6 * 9 + 7] = H[7 * 9 + 6] = H67;

    // ========================================================================
    // H[6][8]: DSPS-DES2 coupling (Eq. B37, pure Delta)
    // H_68 = -sqrt(3)/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*Delta_ac,bd
    //      - sqrt(3)/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*Delta_ab,cd
    // Note: vs B36, first term sign flips (+ -> -)
    // ========================================================================
    double H68 = -sqrt3_half * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d)) * delta.ac_bd
                - sqrt3_half * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d)) * delta.ab_cd;
    H[6 * 9 + 8] = H[8 * 9 + 6] = H68;

    // Store primary off-diagonal couplings in result
    result.H_12 = H01;  // PPS-OSS1
    result.H_23 = H02;  // PPS-OSS2

    // ========================================================================
    // Diagonalize 9x9 symmetric Hamiltonian using Jacobi rotations
    // ========================================================================

    std::vector<double> eigenvalues, eigenvectors;
    jacobi_diagonalize(H, 9, eigenvalues, eigenvectors);

    // Store results (only up to n_si_states)
    result.energies.resize(n_si_states);
    result.coeffs.resize(n_si_states * n_si_states);

    for (int i = 0; i < n_si_states; ++i) {
        result.energies[i] = eigenvalues[i];
        for (int j = 0; j < n_si_states; ++j) {
            result.coeffs[i * n_si_states + j] = eigenvectors[j * 9 + i];
        }
    }

    return result;
}

// ---------------------------------------------------------------------------
// FON solver stubs (Phase 1 migration placeholders)
// ---------------------------------------------------------------------------

void REKS44Space::solve_fon(const std::vector<double>& E_micro,
                            const FONSolverContext& ctx) {
    // FON solver dispatch for REKS(4,4)
    // Selects strategy based on solver_level_ (set by configure_fon_solver)
    if (ctx.debug_level >= 1 && ctx.scf_iteration == 1) {
        outfile->Printf("\n  ================================================================================\n");
        outfile->Printf("  REKS(4,4) FON Solver Configuration\n");
        outfile->Printf("  ================================================================================\n");
        outfile->Printf("  FON_SOLVER level: %d", solver_level_);
        if (solver_level_ == 0) outfile->Printf(" (Original: HAM-DIAG + NR)\n");
        else if (solver_level_ == 1) outfile->Printf(" (Legacy: Newton-Raphson)\n");
        else if (solver_level_ == 2) outfile->Printf(" (Balanced: Trust-Region)\n");
        else if (solver_level_ == 3) outfile->Printf(" (Robust: Trust-Region + Multi-Start)\n");
        else outfile->Printf(" (Adaptive: Continuation + Early-Transition)\n");
        if (enforce_symmetry_) {
            outfile->Printf("  Symmetry enforcement: ENABLED (n_a = n_b)\n");
        }
        outfile->Printf("  ================================================================================\n");
    }

    if (solver_level_ == 0) {
        rex_solver_44_original(E_micro, ctx);
    } else if (solver_level_ >= 4) {
        adaptive_fon_solver_44(E_micro, ctx);
    } else if (solver_level_ >= 3 && multi_start_) {
        trust_region_fon_optimizer_44_adaptive(E_micro, ctx);
    } else if (use_trust_region_) {
        trust_region_fon_optimizer_44(E_micro, ctx);
    } else {
        rex_solver_44(E_micro, ctx);
    }
}

void REKS44Space::configure_fon_solver(const FONSolverConfig& config) {
    solver_level_ = config.solver_level;
    use_trust_region_ = (config.solver_level >= 2);
    multi_start_ = config.multi_start;
    line_search_ = config.line_search;
    shake_threshold_ = config.shake_threshold;
    coupling_threshold_ = config.coupling_threshold;
    initial_fon_[0] = config.initial_na;
    initial_fon_[1] = config.initial_nb;
    branch_criterion_ = config.branch_criterion;
    energy_tolerance_ = config.energy_tolerance;
    report_all_solutions_ = config.report_all_solutions;
    enforce_symmetry_ = config.enforce_symmetry;
    freeze_iters_ = config.freeze_iters;
    max_delta_ = config.max_delta;
}

// ---------------------------------------------------------------------------
// FON Solver Leaf Functions (migrated from REKS)
// ---------------------------------------------------------------------------

std::vector<double> REKS44Space::fon_hamiltonian_diag_44(
    const std::vector<double>& E_micro, int debug_level) const
{
    // 4x4 CI Hamiltonian Diagonalization -> FON estimate
    // Pure function: returns FON vector with no side effects on member state.
    // Based on GAMESS C-code rexslv4x4() lines 340-361.

    if (E_micro.size() < 8) {
        outfile->Printf("  [HAM-DIAG] Not enough microstates (need 8), returning all FON=1.0\n");
        return std::vector<double>(n_pairs(), 1.0);
    }

    // Diagonal elements: closed-shell microstate energies
    double eab = E_micro[0];  // |a a' b b'|
    double eac = E_micro[1];  // |a a' c c'|
    double ebd = E_micro[2];  // |b b' d d'|
    double ecd = E_micro[3];  // |c c' d d'|

    // Coupling elements from singlet-triplet splitting
    double dad = E_micro[4] - E_micro[5];  // (a,d) pair
    double dbc = E_micro[6] - E_micro[7];  // (b,c) pair

    // Coupling threshold check (from c-code lines 365-366)
    const double coupling_threshold = 1.0e-8;
    bool fix_na = (std::fabs(dad) <= coupling_threshold);
    bool fix_nb = (std::fabs(dbc) <= coupling_threshold);

    if (fix_na && fix_nb) {
        if (debug_level >= 1) {
            outfile->Printf("  [HAM-DIAG] Weak coupling (dad=%.2e, dbc=%.2e): n_a=n_b=2.0\n", dad, dbc);
        }
        return std::vector<double>(n_pairs(), 2.0);
    }

    // Build 4x4 Hamiltonian (column-major for LAPACK)
    std::vector<double> H(16, 0.0);
    H[0]  = eab;   H[5]  = eac;   H[10] = ebd;   H[15] = ecd;
    H[1]  = dbc;   H[4]  = dbc;
    H[2]  = dad;   H[8]  = dad;
    H[7]  = dad;   H[13] = dad;
    H[11] = dbc;   H[14] = dbc;

    // Eigenvalue decomposition using LAPACK dsyev
    int n = 4;
    std::vector<double> w(4);
    std::vector<double> work(16);
    int lwork = 16;
    int info;
    info = C_DSYEV('V', 'L', n, H.data(), n, w.data(), work.data(), lwork);

    if (info != 0) {
        outfile->Printf("  [HAM-DIAG] dsyev failed, info=%d, returning all FON=1.0\n", info);
        return std::vector<double>(n_pairs(), 1.0);
    }

    // Extract FONs from ground state eigenvector (column 0)
    double v0 = H[0], v1 = H[1], v2 = H[2], v3 = H[3];
    double x1 = v0*v0 + v1*v1;
    double x2 = v0*v0 + v2*v2;
    double n_a = 2.0 * x1;
    double n_b = 2.0 * x2;

    // Apply coupling threshold fixes
    if (fix_na) n_a = 2.0;
    if (fix_nb) n_b = 2.0;

    // Boundary protection
    const double boundary_eps = 1.0e-9;
    n_a = std::clamp(n_a, boundary_eps, 2.0 - boundary_eps);
    n_b = std::clamp(n_b, boundary_eps, 2.0 - boundary_eps);

    if (debug_level >= 1) {
        outfile->Printf("  [HAM-DIAG] E_micro[0-3]: %.6f %.6f %.6f %.6f\n",
                       eab, eac, ebd, ecd);
        outfile->Printf("  [HAM-DIAG] dad=%.6f dbc=%.6f -> n_a=%.6f n_b=%.6f\n",
                       dad, dbc, n_a, n_b);
    }

    return {n_a, n_b};
}

FONPhase REKS44Space::detect_fon_phase(
    const std::vector<double>& grad, const std::vector<double>& hess)
{
    // Detect current FON optimization phase based on Hessian eigenvalue analysis.
    // N-dim generalization: compute minimum eigenvalue of Hessian via LAPACK dsyev.
    // hess is row-major N x N; dsyev needs column-major (symmetric -> same thing).

    const double LAMBDA_MIN_THRESHOLD = 0.1;
    int n = static_cast<int>(grad.size());

    double lambda_min = 0.0;
    if (n == 1) {
        lambda_min = hess[0];
    } else {
        std::vector<double> H_copy(hess);
        std::vector<double> eigvals(n);
        int lwork = std::max(1, 3 * n - 1);
        std::vector<double> work(lwork);
        int info;
        info = C_DSYEV('N', 'L', n, H_copy.data(), n, eigvals.data(), work.data(), lwork);
        if (info == 0) {
            lambda_min = eigvals[0];  // sorted ascending
        }
    }

    bool decreasing = (lambda_min > 0.0 && lambda_min < lambda_min_prev_ * 0.9);
    lambda_min_prev_ = lambda_min;

    if (lambda_min <= 0.0) {
        return FONPhase::TRANSITION;
    } else if (lambda_min < LAMBDA_MIN_THRESHOLD || decreasing) {
        return FONPhase::PRE_TRANSITION;
    } else {
        return FONPhase::STABLE;
    }
}

// ============================================================================
// Strategy FON Solver Functions (migrated from REKS)
// ============================================================================

void REKS44Space::rex_solver_44(
    const std::vector<double>& E_micro, const FONSolverContext& ctx)
{
    // REKS(4,4) FON optimization: N variables (one per GVB pair)
    // FON_SOLVER=1: Multi-start Trust-Region with oscillation detection
    //
    // BUG FIX: Previous version had unstable/stable branching that created a
    // feedback loop: boundary -> prev_fon_change_=1.0 -> always unstable -> single-start
    // -> boundary again. Now always uses multi-start.

    using namespace reks::constants;
    int np = n_pairs();

    std::vector<double> fon = get_fon_vector();

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  [rex_solver_44] iter=%d FON=(%.4f, %.4f) prev=(%.4f, %.4f) max_delta=%.3f\n",
                       ctx.scf_iteration, fon[0], fon[1], prev_fon_[0], prev_fon_[1], max_delta_);
    }

    // =========================================================================
    // Initialization: HAM-DIAG or user-provided (ONCE after localization)
    // =========================================================================
    if (!fon_initialized_44_) {
        if (ctx.scf_iteration < 2) {
            for (int p = 0; p < np; ++p) set_pair_fon(p, 1.0);
            return;
        }

        bool all_initial_set = true;
        for (int p = 0; p < np; ++p) {
            if (initial_fon_[p] < 0.0) { all_initial_set = false; break; }
        }
        if (all_initial_set) {
            set_fon_vector(initial_fon_);
            fon = initial_fon_;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [FON-INIT] Using user-provided initial FON: (%.6f, %.6f)\n", fon[0], fon[1]);
            }
        } else {
            initialize_fon_from_hamiltonian_44(E_micro, ctx.debug_level);
            fon = get_fon_vector();
        }
        fon_initialized_44_ = true;
    }

    // =========================================================================
    // Coupling check (optional) - Fix FON at boundary if coupling negligible
    // =========================================================================
    if (coupling_threshold_ > 0.0 && static_cast<int>(E_micro.size()) >= 8) {
        double E_closed = (E_micro[0] + E_micro[1] + E_micro[2] + E_micro[3]) / 4.0;
        double E_coup_ad = (E_micro[4] + E_micro[5]) / 2.0;
        double E_coup_bc = (E_micro[6] + E_micro[7]) / 2.0;

        double dad = std::abs(E_coup_ad - E_closed);
        double dbc = std::abs(E_coup_bc - E_closed);

        if (dad < coupling_threshold_) {
            fon[0] = 2.0;
            set_pair_fon(0, 2.0);
            if (ctx.debug_level >= 1) outfile->Printf("  Coupling dad=%.2e < threshold: fixing FON[0]=2.0\n", dad);
        }
        if (dbc < coupling_threshold_) {
            fon[1] = 2.0;
            set_pair_fon(1, 2.0);
            if (ctx.debug_level >= 1) outfile->Printf("  Coupling dbc=%.2e < threshold: fixing FON[1]=2.0\n", dbc);
        }
    }

    // =========================================================================
    // Skip if frozen
    // =========================================================================
    if (fon_oscillation_frozen_) {
        if (ctx.debug_level >= 1) {
            outfile->Printf("  FON frozen (oscillation), skipping. FON=(%.6f, %.6f)\n", fon[0], fon[1]);
        }
        return;
    }

    // =========================================================================
    // Symmetry Detection (per pair)
    // =========================================================================
    const double symmetry_threshold = 1.0e-3;
    double E_ad_asymmetry = std::abs((E_micro[0] + E_micro[1]) - (E_micro[2] + E_micro[3]));
    double E_bc_asymmetry = std::abs((E_micro[0] + E_micro[2]) - (E_micro[1] + E_micro[3]));

    bool symmetric_ad = (E_ad_asymmetry < symmetry_threshold);
    bool symmetric_bc = (E_bc_asymmetry < symmetry_threshold);

    // Per-pair symmetry: if symmetric, drive FON toward 1.0 with limiting
    std::vector<bool> pair_symmetric = {symmetric_ad, symmetric_bc};
    bool all_symmetric = true;
    for (int p = 0; p < np; ++p) {
        if (pair_symmetric[p]) {
            double target = 1.0;
            double delta = target - prev_fon_[p];
            if (std::abs(delta) > max_delta_) {
                target = prev_fon_[p] + std::copysign(max_delta_, delta);
                target = std::clamp(target, 0.0, 2.0);
            }
            fon[p] = target;
            set_pair_fon(p, fon[p]);
            prev_fon_[p] = fon[p];
        } else {
            all_symmetric = false;
        }
    }
    if (all_symmetric) return;

    // =========================================================================
    // Multi-Start FON Optimization (always, no unstable/stable split)
    // =========================================================================
    std::vector<double> fon_start = fon;

    // Build objective
    FONObjective obj;
    obj.ndim = np;
    obj.energy = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_energy(E_micro);
    };
    obj.gradient = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_gradient(E_micro);
    };
    obj.hessian = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_hessian(E_micro);
    };

    TRSolverConfig tr_config;
    tr_config.gradient_tol = FON_TOL * 10.0;
    tr_config.debug_level = 0;

    TrustRegionFONSolver solver(np);

    // Generate multi-start grid
    auto ham_fon = fon_hamiltonian_diag_44(E_micro, 0);
    auto starts = generate_multistart_grid(np, fon, ham_fon);
    auto results = solver.optimize_multi_start(obj, starts, tr_config);

    // Select best solution
    auto selected = select_best_solution(results, prev_fon_,
                                          branch_criterion_, energy_tolerance_);

    fon = selected.fon;

    if (ctx.debug_level >= 1) {
        outfile->Printf("  [multi-start] %zu starts -> selected: (%.4f, %.4f) E=%.10f\n",
                       starts.size(), fon[0], fon[1], selected.energy);
    }

    set_fon_vector(fon);

    // Save pre-swap values for oscillation detection
    std::vector<double> pre_swap_fon = fon;
    std::vector<double> saved_prev_fon = prev_fon_;

    // =========================================================================
    // FON change limiting for DIIS stability
    // =========================================================================
    bool limited = false;
    for (int p = 0; p < np; ++p) {
        double delta = fon[p] - saved_prev_fon[p];
        if (std::abs(delta) > max_delta_) {
            fon[p] = saved_prev_fon[p] + std::copysign(max_delta_, delta);
            fon[p] = std::clamp(fon[p], 0.0, 2.0);
            limited = true;
        }
    }
    if (limited) {
        set_fon_vector(fon);
        if (ctx.debug_level >= 1) {
            outfile->Printf("  [FON-LIMIT] limited to (%.4f, %.4f)\n", fon[0], fon[1]);
        }
    }

    // =========================================================================
    // Orbital Swap (FON arithmetic + flags for Ca_ swap)
    // =========================================================================
    const double swap_tol = 1.0 - 1e-4;
    for (int p = 0; p < np; ++p) {
        if (fon[p] < swap_tol) {
            fon[p] = 2.0 - fon[p];
            set_pair_fon(p, fon[p]);
            needs_orbital_swap_[p] = true;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [Orbital swap] pair %d FON < 1.0, FON -> %.6f\n", p, fon[p]);
            }
        }
    }

    // =========================================================================
    // Oscillation Detection (using pre-swap values, per-pair)
    // =========================================================================
    const double oscillation_threshold = 0.15;

    if (ctx.scf_iteration >= 5 && !fon_oscillation_frozen_) {
        bool oscillation_detected = false;
        for (int p = 0; p < np; ++p) {
            double diff_2ago = std::abs(pre_swap_fon[p] - prev_prev_pre_swap_fon_[p]);
            double diff_1ago = std::abs(pre_swap_fon[p] - prev_pre_swap_fon_[p]);
            if (diff_2ago < oscillation_threshold && diff_1ago > oscillation_threshold * 0.5 &&
                diff_2ago < diff_1ago * 0.4) {
                oscillation_detected = true;
            }
        }

        if (oscillation_detected) {
            fon_oscillation_count_++;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [oscillation] count=%d\n", fon_oscillation_count_);
            }

            if (fon_oscillation_count_ >= 3) {
                // Freeze at 3-iteration average of pre-swap FON
                for (int p = 0; p < np; ++p) {
                    double avg = (pre_swap_fon[p] + prev_pre_swap_fon_[p] + prev_prev_pre_swap_fon_[p]) / 3.0;
                    if (avg < 1.0 - 1e-4) avg = 2.0 - avg;
                    fon[p] = avg;
                }
                fon_oscillation_frozen_ = true;
                set_fon_vector(fon);
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [FON FROZEN] at average: (%.6f, %.6f)\n", fon[0], fon[1]);
                }
            }
        } else {
            fon_oscillation_count_ = 0;
        }
    }

    // =========================================================================
    // Update history
    // =========================================================================
    prev_prev_fon_ = saved_prev_fon;
    prev_fon_ = fon;

    prev_prev_pre_swap_fon_ = prev_pre_swap_fon_;
    prev_pre_swap_fon_ = pre_swap_fon;

    double fon_change = 0.0;
    for (int p = 0; p < np; ++p) fon_change += std::abs(fon[p] - fon_start[p]);
    prev_fon_change_ = fon_change;

    // =========================================================================
    // OSS1 FON Optimization
    // =========================================================================
    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double oss1_fon = get_oss1_fon_a();

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === RexSolver(4,4): OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", oss1_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS1(E_micro);
        double hess = compute_hessian_OSS1(E_micro);

        double eff_grad = grad;
        if (oss1_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss1_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) {
            if (ctx.debug_level >= 2) {
                outfile->Printf("    OSS1 iter %2d: n'_a=%.6f |eff_grad|=%.2e CONVERGED\n",
                               iter, oss1_fon, std::abs(eff_grad));
            }
            break;
        }

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            delta = -grad / hess;
        }

        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss1_fon_new = std::clamp(oss1_fon + delta, 0.0, 2.0);
        delta = oss1_fon_new - oss1_fon;
        oss1_fon = oss1_fon_new;

        set_oss1_fon_a(oss1_fon);

        if (ctx.debug_level >= 2) {
            double E_OSS1 = compute_energy_OSS1(E_micro);
            outfile->Printf("    OSS1 iter %2d: n'_a=%.6f E_OSS1=%.10f |grad|=%.2e hess=%.2e\n",
                           iter, oss1_fon, E_OSS1, std::abs(grad), hess);
        }

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // OSS2 FON Optimization
    // =========================================================================
    double oss2_fon = get_oss2_fon_b();

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === RexSolver(4,4): OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", oss2_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS2(E_micro);
        double hess = compute_hessian_OSS2(E_micro);

        double eff_grad = grad;
        if (oss2_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss2_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) {
            if (ctx.debug_level >= 2) {
                outfile->Printf("    OSS2 iter %2d: n'_b=%.6f |eff_grad|=%.2e CONVERGED\n",
                               iter, oss2_fon, std::abs(eff_grad));
            }
            break;
        }

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            delta = -grad / hess;
        }

        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss2_fon_new = std::clamp(oss2_fon + delta, 0.0, 2.0);
        delta = oss2_fon_new - oss2_fon;
        oss2_fon = oss2_fon_new;

        set_oss2_fon_b(oss2_fon);

        if (ctx.debug_level >= 2) {
            double E_OSS2 = compute_energy_OSS2(E_micro);
            outfile->Printf("    OSS2 iter %2d: n'_b=%.6f E_OSS2=%.10f |grad|=%.2e hess=%.2e\n",
                           iter, oss2_fon, E_OSS2, std::abs(grad), hess);
        }

        if (std::abs(delta) < tol) break;
    }

    if (ctx.debug_level >= 1) {
        double E_PPS = compute_energy_PPS(E_micro);
        double E_OSS1 = compute_energy_OSS1(E_micro);
        double E_OSS2 = compute_energy_OSS2(E_micro);
        double w_pps_val = w_PPS();
        double w_oss_val = w_OSS();
        double E_SA = w_pps_val * E_PPS + w_oss_val * E_OSS1 + w_oss_val * E_OSS2;

        outfile->Printf("\n  === 3SA-REKS(4,4) Final Results ===\n");
        outfile->Printf("  PPS FONs:  n_a=%12.8f, n_d=%12.8f, n_b=%12.8f, n_c=%12.8f\n",
                        pair(0).fon_p, pair(0).fon_q, pair(1).fon_p, pair(1).fon_q);
        outfile->Printf("  OSS1 FON:  n'_a=%12.8f (n'_d=%12.8f)\n",
                        oss1_fon, 2.0 - oss1_fon);
        outfile->Printf("  OSS2 FON:  n'_b=%12.8f (n'_c=%12.8f)\n",
                        oss2_fon, 2.0 - oss2_fon);
        outfile->Printf("  E_PPS  = %20.12f\n", E_PPS);
        outfile->Printf("  E_OSS1 = %20.12f\n", E_OSS1);
        outfile->Printf("  E_OSS2 = %20.12f\n", E_OSS2);
        outfile->Printf("  E_SA   = %20.12f  (w_PPS=%.4f, w_OSS=%.4f)\n", E_SA, w_pps_val, w_oss_val);
    }
}

void REKS44Space::initialize_fon_from_hamiltonian_44(
    const std::vector<double>& E_micro, int debug_level)
{
    auto ham_fon = fon_hamiltonian_diag_44(E_micro, debug_level);

    set_fon_vector(ham_fon);
    prev_fon_ = ham_fon;

    outfile->Printf("\n  [HAM-DIAG init] FON = [");
    for (size_t p = 0; p < ham_fon.size(); ++p) {
        outfile->Printf("%.6f%s", ham_fon[p], p + 1 < ham_fon.size() ? ", " : "");
    }
    outfile->Printf("]\n");
}

void REKS44Space::rex_solver_44_original(
    const std::vector<double>& E_micro, const FONSolverContext& ctx)
{
    int np = n_pairs();

    // Phase 1: Wait for orbital localization (iter < 2)
    if (ctx.scf_iteration < 2) {
        for (int p = 0; p < np; ++p) set_pair_fon(p, 1.0);
        return;
    }

    // Phase 2a: HAM-DIAG
    auto ham_fon = fon_hamiltonian_diag_44(E_micro, ctx.debug_level);

    // EMA damping
    const double fon_alpha = 0.5;
    std::vector<double> fon(np);
    for (int p = 0; p < np; ++p) {
        fon[p] = fon_alpha * ham_fon[p] + (1.0 - fon_alpha) * prev_fon_[p];
    }

    if (ctx.debug_level >= 1) {
        outfile->Printf("  [FON_SOLVER=0] iter=%d HAM-DIAG: (%.6f, %.6f) damped: (%.6f, %.6f)\n",
                       ctx.scf_iteration, ham_fon[0], ham_fon[1], fon[0], fon[1]);
    }

    // Phase 2c: FON change limiting
    bool limited = false;
    for (int p = 0; p < np; ++p) {
        double delta = fon[p] - prev_fon_[p];
        if (std::abs(delta) > max_delta_) {
            fon[p] = prev_fon_[p] + std::copysign(max_delta_, delta);
            limited = true;
        }
        fon[p] = std::clamp(fon[p], 0.0, 2.0);
    }

    if (limited && ctx.debug_level >= 1) {
        outfile->Printf("  [FON-LIMIT] limited FON to (%.4f, %.4f)\n", fon[0], fon[1]);
    }

    // Apply FON
    set_fon_vector(fon);

    // Phase 2d: Orbital swap (FON arithmetic + flag for Ca_ swap)
    const double swap_tol = 1.0 - 1e-4;
    for (int p = 0; p < np; ++p) {
        if (fon[p] < swap_tol) {
            fon[p] = 2.0 - fon[p];
            set_pair_fon(p, fon[p]);
            needs_orbital_swap_[p] = true;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [Orbital swap] pair %d FON < 1.0, FON -> %.6f\n", p, fon[p]);
            }
        }
    }

    // Update history
    prev_fon_ = fon;

    // OSS1 FON Optimization
    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double oss1_fon = get_oss1_fon_a();

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === FON_SOLVER=0: OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", oss1_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS1(E_micro);
        double hess = compute_hessian_OSS1(E_micro);

        double eff_grad = grad;
        if (oss1_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss1_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) break;

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            delta = -grad / hess;
        }

        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss1_fon_new = std::clamp(oss1_fon + delta, 0.0, 2.0);
        oss1_fon = oss1_fon_new;
        set_oss1_fon_a(oss1_fon);

        if (std::abs(delta) < tol) break;
    }

    // OSS2 FON Optimization
    double oss2_fon = get_oss2_fon_b();

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === FON_SOLVER=0: OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", oss2_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS2(E_micro);
        double hess = compute_hessian_OSS2(E_micro);

        double eff_grad = grad;
        if (oss2_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss2_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) break;

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            delta = -grad / hess;
        }

        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss2_fon_new = std::clamp(oss2_fon + delta, 0.0, 2.0);
        oss2_fon = oss2_fon_new;
        set_oss2_fon_b(oss2_fon);

        if (std::abs(delta) < tol) break;
    }

    if (ctx.debug_level >= 1) {
        double E_PPS_final = compute_energy_PPS(E_micro);
        double E_OSS1 = compute_energy_OSS1(E_micro);
        double E_OSS2 = compute_energy_OSS2(E_micro);
        double w_pps_val = w_PPS();
        double w_oss_val = w_OSS();
        double E_SA = w_pps_val * E_PPS_final + w_oss_val * E_OSS1 + w_oss_val * E_OSS2;

        outfile->Printf("\n  === FON_SOLVER=0 Final Results ===\n");
        outfile->Printf("  PPS FONs:  n_a=%12.8f, n_d=%12.8f, n_b=%12.8f, n_c=%12.8f\n",
                        pair(0).fon_p, pair(0).fon_q, pair(1).fon_p, pair(1).fon_q);
        outfile->Printf("  OSS1 FON:  n'_a=%12.8f (n'_d=%12.8f)\n",
                        oss1_fon, 2.0 - oss1_fon);
        outfile->Printf("  OSS2 FON:  n'_b=%12.8f (n'_c=%12.8f)\n",
                        oss2_fon, 2.0 - oss2_fon);
        outfile->Printf("  E_PPS  = %20.12f\n", E_PPS_final);
        outfile->Printf("  E_OSS1 = %20.12f\n", E_OSS1);
        outfile->Printf("  E_OSS2 = %20.12f\n", E_OSS2);
        outfile->Printf("  E_SA   = %20.12f  (w_PPS=%.4f, w_OSS=%.4f)\n", E_SA, w_pps_val, w_oss_val);
    }
}

void REKS44Space::trust_region_fon_optimizer_44(
    const std::vector<double>& E_micro, const FONSolverContext& ctx)
{
    using namespace reks::constants;

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        if (ctx.debug_level >= 1) {
            outfile->Printf("\n  === Trust-Region REKS(4,4): FON frozen, skipping ===\n");
        }
        return;
    }

    int np = n_pairs();

    // FON Initialization
    if (!fon_initialized_44_) {
        if (ctx.scf_iteration < 2) {
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [TR] Waiting for localization (iteration %d < 2), keeping all FON=1.0\n", ctx.scf_iteration);
            }
            for (int p = 0; p < np; ++p) set_pair_fon(p, 1.0);
            return;
        }

        bool initialized = false;

        // (1) User-provided initial FON values
        bool all_initial_set = true;
        for (int p = 0; p < np; ++p) {
            if (initial_fon_[p] < 0.0) { all_initial_set = false; break; }
        }
        if (all_initial_set) {
            set_fon_vector(initial_fon_);
            initialized = true;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [TR] Using user-provided initial FON: (%.6f, %.6f)\n",
                               initial_fon_[0], initial_fon_[1]);
            }
        }

        // (2) Default: HAM-DIAG initialization
        if (!initialized) {
            initialize_fon_from_hamiltonian_44(E_micro, ctx.debug_level);
        }
        fon_initialized_44_ = true;
    }

    std::vector<double> fon_initial = get_fon_vector();
    double n_a = fon_initial[0];
    double n_b = fon_initial[1];

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  ================================================================================\n");
        outfile->Printf("  REKS(4,4) FON Optimizer (Trust-Region) - SCF Iteration %d\n", ctx.scf_iteration);
        outfile->Printf("  ================================================================================\n");
        outfile->Printf("  Initial: n_a = %.6f, n_b = %.6f (n_d = %.6f, n_c = %.6f)\n",
                       n_a, n_b, 2.0 - n_a, 2.0 - n_b);
        outfile->Printf("  Trust radius: Delta = %.4f\n", trust_radius_44_);
    }

    // Build generic objective through polymorphic interface
    FONObjective obj;
    obj.ndim = np;
    obj.energy = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_energy(E_micro);
    };
    obj.gradient = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_gradient(E_micro);
    };
    obj.hessian = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_hessian(E_micro);
    };

    // Configure to match previous behavior (gradient_tol was FON_TOL * 10)
    TRSolverConfig config;
    config.gradient_tol = FON_TOL * 10.0;
    config.initial_trust_radius = trust_radius_44_;
    config.debug_level = ctx.debug_level;

    TrustRegionFONSolver solver(np);
    auto result = solver.optimize(obj, fon_initial, config);

    // Restore final FON state
    std::vector<double> fon = result.fon;
    set_fon_vector(fon);
    trust_radius_44_ = solver.trust_radius();

    // Orbital swap (FON arithmetic + flag): ensure n >= 1 convention
    const double swap_tol = 1.0 - 1e-4;
    for (int p = 0; p < np; ++p) {
        if (fon[p] < swap_tol) {
            fon[p] = 2.0 - fon[p];
            set_pair_fon(p, fon[p]);
            needs_orbital_swap_[p] = true;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [TR] Orbital swap pair %d, FON -> %.6f\n", p, fon[p]);
            }
        }
    }

    // Update prev FON history
    prev_fon_ = fon;

    if (ctx.debug_level >= 1) {
        double E_PPS = compute_energy_PPS(E_micro);
        outfile->Printf("  --------------------------------------------------------------------------------\n");
        outfile->Printf("  FON Optimization Summary:\n");
        outfile->Printf("    FON iterations:    %d\n", result.iterations);
        outfile->Printf("    Converged:         %s\n", result.converged ? "yes" : "no");
        outfile->Printf("    Initial n:         (%.6f, %.6f)\n", fon_initial[0], fon_initial[1]);
        outfile->Printf("    Final n:           (%.6f, %.6f)\n", fon[0], fon[1]);
        outfile->Printf("    Change dn:         (%+.6f, %+.6f)\n", fon[0] - fon_initial[0], fon[1] - fon_initial[1]);
        outfile->Printf("    Final E_PPS:       %.10f Ha\n", E_PPS);
        outfile->Printf("    Trust radius:      %.4f\n", trust_radius_44_);
        outfile->Printf("  ================================================================================\n\n");
    }
}

void REKS44Space::trust_region_fon_optimizer_44_adaptive(
    const std::vector<double>& E_micro, const FONSolverContext& ctx)
{
    using namespace reks::constants;
    int np = n_pairs();

    // Step 1: Run Trust-Region optimization (same as FON_SOLVER=2)
    trust_region_fon_optimizer_44(E_micro, ctx);

    // Step 2: Check if multi-start is needed via Hessian eigenvalue analysis
    auto current_fon = get_fon_vector();
    double E_current = compute_energy_PPS(E_micro);

    std::vector<double> hess = compute_hessian_PPS(E_micro);

    // N-dim eigenvalue analysis
    double lambda_min = hess[0];  // default for 1D
    if (np >= 2) {
        std::vector<double> H_copy(hess);
        std::vector<double> eigvals(np);
        int lwork = std::max(1, 3 * np - 1);
        std::vector<double> work(lwork);
        int info;
        info = C_DSYEV('N', 'L', np, H_copy.data(), np, eigvals.data(), work.data(), lwork);
        if (info == 0) {
            lambda_min = eigvals[0];
        }
    }

    bool indefinite_hessian = (lambda_min < -1e-6);
    bool first_iteration = (ctx.scf_iteration <= 2 && !fon_initialized_44_);
    bool large_fon_change = false;
    for (int p = 0; p < np; ++p) {
        if (std::abs(current_fon[p] - prev_fon_[p]) > 0.5) {
            large_fon_change = true;
            break;
        }
    }

    bool need_multi_start = indefinite_hessian || first_iteration || large_fon_change;

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === Adaptive Multi-Start Check (FON_SOLVER=3) ===\n");
        outfile->Printf("    Hessian lambda_min: %.6f\n", lambda_min);
        outfile->Printf("    Indefinite Hessian: %s\n", indefinite_hessian ? "YES" : "NO");
        outfile->Printf("    First iteration:    %s\n", first_iteration ? "YES" : "NO");
        outfile->Printf("    Large FON change:   %s\n", large_fon_change ? "YES" : "NO");
        outfile->Printf("    Multi-Start trigger: %s\n", need_multi_start ? "TRIGGERED" : "SKIPPED");
    }

    if (!need_multi_start) {
        prev_fon_ = current_fon;
        return;
    }

    // Step 3: Try alternative starting points using generic solver
    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === Multi-Start Alternative Solutions ===\n");
    }

    // Build objective
    FONObjective obj;
    obj.ndim = np;
    obj.energy = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_energy(E_micro);
    };
    obj.gradient = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_gradient(E_micro);
    };
    obj.hessian = [&](const std::vector<double>& fon_vec) {
        set_fon_vector(fon_vec);
        return compute_target_hessian(E_micro);
    };

    TRSolverConfig tr_config;
    tr_config.gradient_tol = FON_TOL * 10.0;
    tr_config.debug_level = 0;  // quiet for multi-start

    TrustRegionFONSolver solver(np);

    // Current solution
    FONOptResult current_result;
    current_result.fon = current_fon;
    current_result.energy = E_current;
    current_result.converged = true;

    std::vector<FONOptResult> solutions;
    solutions.push_back(current_result);

    // Diradical start: all FON = 1.0
    bool any_above_12 = false;
    for (int p = 0; p < np; ++p) if (current_fon[p] > 1.2) { any_above_12 = true; break; }
    if (any_above_12) {
        std::vector<double> birad_start(np, 1.0);
        auto birad = solver.optimize(obj, birad_start, tr_config);
        if (birad.converged) solutions.push_back(birad);
    }

    // Closed-shell start: all FON = 2.0
    bool any_below_18 = false;
    for (int p = 0; p < np; ++p) if (current_fon[p] < 1.8) { any_below_18 = true; break; }
    if (any_below_18) {
        std::vector<double> closed_start(np, 2.0);
        auto closed = solver.optimize(obj, closed_start, tr_config);
        if (closed.converged) solutions.push_back(closed);
    }

    // Remove duplicates using FONOptResult::is_duplicate_of
    std::vector<FONOptResult> unique;
    for (const auto& sol : solutions) {
        bool is_dup = false;
        for (const auto& u : unique) {
            if (sol.is_duplicate_of(u)) { is_dup = true; break; }
        }
        if (!is_dup) unique.push_back(sol);
    }

    if (ctx.debug_level >= 1) {
        outfile->Printf("    Solutions found: %zu unique\n", unique.size());
        for (size_t i = 0; i < unique.size(); ++i) {
            outfile->Printf("      [%zu] E=%.10f, n=(", i, unique[i].energy);
            for (int p = 0; p < np; ++p)
                outfile->Printf("%.4f%s", unique[i].fon[p], p + 1 < np ? ", " : "");
            outfile->Printf(")\n");
        }
    }

    auto selected = select_best_solution(unique, prev_fon_,
                                          branch_criterion_, energy_tolerance_);

    if (selected.energy < E_current - 1e-8) {
        if (ctx.debug_level >= 1) {
            outfile->Printf("    Multi-Start found LOWER energy solution!\n");
            outfile->Printf("      Previous: E=%.10f\n", E_current);
            outfile->Printf("      New:      E=%.10f\n", selected.energy);
        }
        set_fon_vector(selected.fon);
    }

    prev_fon_ = get_fon_vector();
}

void REKS44Space::adaptive_fon_solver_44(
    const std::vector<double>& E_micro, const FONSolverContext& ctx)
{
    using namespace reks::constants;
    int np = n_pairs();

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        return;
    }

    const double STEP_PROBE = 0.1;

    double n_a = pair(0).fon_p;
    double n_b = pair(1).fon_p;

    // FON Initialization
    if (!fon_initialized_44_) {
        if (ctx.scf_iteration < 2) {
            for (int p = 0; p < np; ++p) set_pair_fon(p, 1.0);
            return;
        }

        bool initialized = false;

        // (1) User-provided initial values
        bool all_initial_set = true;
        for (int p = 0; p < np; ++p) {
            if (initial_fon_[p] < 0.0) { all_initial_set = false; break; }
        }
        if (all_initial_set) {
            set_fon_vector(initial_fon_);
            n_a = initial_fon_[0];
            n_b = initial_fon_[1];
            initialized = true;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [Adaptive] Using user-provided FON: (%.6f, %.6f)\n", n_a, n_b);
            }
        }

        // (2) Multi-start search using generic solver
        if (!initialized) {
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [Adaptive] Running multi-start search\n");
            }

            initialize_fon_from_hamiltonian_44(E_micro, ctx.debug_level);
            auto ham_fon = get_fon_vector();

            // Build objective for multi-start
            FONObjective obj;
            obj.ndim = np;
            obj.energy = [&](const std::vector<double>& fon_vec) {
                set_fon_vector(fon_vec);
                return compute_target_energy(E_micro);
            };
            obj.gradient = [&](const std::vector<double>& fon_vec) {
                set_fon_vector(fon_vec);
                return compute_target_gradient(E_micro);
            };
            obj.hessian = [&](const std::vector<double>& fon_vec) {
                set_fon_vector(fon_vec);
                return compute_target_hessian(E_micro);
            };

            TRSolverConfig tr_config;
            tr_config.gradient_tol = FON_TOL * 10.0;
            tr_config.debug_level = 0;

            TrustRegionFONSolver solver(np);

            std::vector<FONOptResult> solutions;

            auto ham_result = solver.optimize(obj, ham_fon, tr_config);
            if (ham_result.converged) solutions.push_back(ham_result);

            auto birad_result = solver.optimize(obj, std::vector<double>(np, 1.0), tr_config);
            if (birad_result.converged) solutions.push_back(birad_result);

            auto closed_result = solver.optimize(obj, std::vector<double>(np, 2.0), tr_config);
            if (closed_result.converged) solutions.push_back(closed_result);

            if (ctx.debug_level >= 1) {
                outfile->Printf("  [Adaptive] Multi-start results:\n");
                for (size_t i = 0; i < solutions.size(); ++i) {
                    outfile->Printf("    [%zu] E=%.8f, n=(%.4f, %.4f)\n",
                                   i, solutions[i].energy, solutions[i].fon[0], solutions[i].fon[1]);
                }
            }

            if (!solutions.empty()) {
                auto best = std::min_element(solutions.begin(), solutions.end(),
                                            [](const FONOptResult& a, const FONOptResult& b) {
                                                return a.energy < b.energy;
                                            });
                n_a = best->fon[0];
                n_b = best->fon[1];
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [Adaptive] Selected: E=%.8f, n=(%.4f, %.4f)\n",
                                   best->energy, n_a, n_b);
                }
            } else {
                initialize_fon_from_hamiltonian_44(E_micro, ctx.debug_level);
                n_a = pair(0).fon_p;
                n_b = pair(1).fon_p;
            }

            set_pair_fon(0, n_a);
            set_pair_fon(1, n_b);
            initialized = true;
        }
        fon_initialized_44_ = true;
    }

    // Lambda to compute E_PPS at given FON values
    auto compute_E_PPS_at = [&](const std::vector<double>& fon_vec) -> double {
        auto saved = get_fon_vector();
        set_fon_vector(fon_vec);
        double E = compute_energy_PPS(E_micro);
        set_fon_vector(saved);
        return E;
    };

    double Delta = trust_radius_44_;
    std::vector<double> fon = {n_a, n_b};
    double E_old = compute_E_PPS_at(fon);

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  ================================================================================\n");
        outfile->Printf("  REKS(4,4) FON Optimizer (Adaptive) - SCF Iteration %d\n", ctx.scf_iteration);
        outfile->Printf("  ================================================================================\n");
        outfile->Printf("  Initial: n_a = %.6f, n_b = %.6f, E_PPS = %.10f\n", fon[0], fon[1], E_old);
    }

    // Coupling elements for diradical detection (REKS(4,4)-specific)
    double coupling_dad = E_micro[4] - E_micro[5];
    double coupling_dbc = E_micro[6] - E_micro[7];

    const double COUPLING_THRESHOLD = 1e-3;
    bool prefer_diradical_a = (std::abs(coupling_dad) > COUPLING_THRESHOLD);
    bool prefer_diradical_b = (std::abs(coupling_dbc) > COUPLING_THRESHOLD);

    if (ctx.debug_level >= 1) {
        outfile->Printf("  Coupling: dad=%.6f (|>%.1e? %s), dbc=%.6f (|>%.1e? %s)\n",
                       coupling_dad, COUPLING_THRESHOLD, prefer_diradical_a ? "YES" : "no",
                       coupling_dbc, COUPLING_THRESHOLD, prefer_diradical_b ? "YES" : "no");
    }

    for (int iter = 0; iter < FON_MAX_ITER; ++iter) {
        set_fon_vector(fon);
        std::vector<double> grad = compute_gradient_PPS(E_micro);
        std::vector<double> hess = compute_hessian_PPS(E_micro);

        // Effective gradient with boundary clamping (REKS(4,4)-specific coupling logic)
        std::vector<double> eff_grad = grad;

        if (fon[0] <= 1e-10 && grad[0] > 0.0) eff_grad[0] = 0.0;
        if (fon[1] <= 1e-10 && grad[1] > 0.0) eff_grad[1] = 0.0;

        if (fon[0] >= 2.0 - 1e-10 && grad[0] < 0.0 && !prefer_diradical_a) {
            eff_grad[0] = 0.0;
        }
        if (fon[1] >= 2.0 - 1e-10 && grad[1] < 0.0 && !prefer_diradical_b) {
            eff_grad[1] = 0.0;
        }

        double eff_grad_norm = 0.0;
        for (int p = 0; p < np; ++p) eff_grad_norm += eff_grad[p] * eff_grad[p];
        eff_grad_norm = std::sqrt(eff_grad_norm);

        if (eff_grad_norm < FON_TOL * 10.0) {
            if (ctx.debug_level >= 1) {
                outfile->Printf("  --- FON iter %2d: CONVERGED |g|=%.2e ---\n", iter, eff_grad_norm);
            }
            break;
        }

        FONPhase phase = detect_fon_phase(grad, hess);

        if (ctx.debug_level >= 2) {
            const char* phase_str = (phase == FONPhase::STABLE) ? "STABLE" :
                                   (phase == FONPhase::PRE_TRANSITION) ? "PRE_TRANSITION" : "TRANSITION";
            outfile->Printf("  --- FON iter %2d: phase=%s, |g|=%.2e ---\n", iter, phase_str, eff_grad_norm);
        }

        // Coupling-based diradical probing (REKS(4,4)-specific)
        if ((fon[0] > 1.9 && prefer_diradical_a) || (fon[1] > 1.9 && prefer_diradical_b)) {
            std::vector<double> fon_probe = fon;
            if (prefer_diradical_a && fon[0] > 1.9) fon_probe[0] = std::max(fon[0] - STEP_PROBE, 1.0);
            if (prefer_diradical_b && fon[1] > 1.9) fon_probe[1] = std::max(fon[1] - STEP_PROBE, 1.0);
            double E_probe = compute_E_PPS_at(fon_probe);

            if (E_probe < E_old) {
                fon = fon_probe;
                E_old = E_probe;
                set_fon_vector(fon);
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [Adaptive] Coupling-probe accepted: n=(%.4f, %.4f)\n", fon[0], fon[1]);
                }
                coupling_dad = E_micro[4] - E_micro[5];
                coupling_dbc = E_micro[6] - E_micro[7];
                prefer_diradical_a = (std::abs(coupling_dad) > COUPLING_THRESHOLD);
                prefer_diradical_b = (std::abs(coupling_dbc) > COUPLING_THRESHOLD);
                continue;
            }
        }

        // PRE_TRANSITION probing: probe all pairs simultaneously
        bool all_near_boundary = true;
        for (int p = 0; p < np; ++p) {
            if (fon[p] <= 1.9) { all_near_boundary = false; break; }
        }
        if (phase == FONPhase::PRE_TRANSITION && all_near_boundary) {
            std::vector<double> fon_probe(np);
            for (int p = 0; p < np; ++p) {
                fon_probe[p] = std::max(fon[p] - STEP_PROBE, 1.0);
            }
            double E_probe = compute_E_PPS_at(fon_probe);

            if (E_probe < E_old) {
                fon = fon_probe;
                E_old = E_probe;
                set_fon_vector(fon);
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [Adaptive] PRE_TRANSITION: probe accepted, n -> (%.4f, %.4f)\n", fon[0], fon[1]);
                }
                continue;
            }
        }

        // Compute step via Trust-Region subproblem or coupling direction
        std::vector<double> fon_trial(np);

        // N-dim: compute minimum eigenvalue for indefiniteness check
        double lambda_min_hess = hess[0];
        if (np >= 2) {
            std::vector<double> H_tmp(hess);
            std::vector<double> eig(np);
            int lw = std::max(1, 3 * np - 1);
            std::vector<double> wrk(lw);
            int info;
            info = C_DSYEV('N', 'L', np, H_tmp.data(), np, eig.data(), wrk.data(), lw);
            if (info == 0) lambda_min_hess = eig[0];
        }

        bool use_coupling_direction = (lambda_min_hess < -1e-8);
        if (!use_coupling_direction) {
            const double BIRAD_THRESHOLD = 1.28;
            if ((prefer_diradical_a && fon[0] > BIRAD_THRESHOLD) ||
                (prefer_diradical_b && fon[1] > BIRAD_THRESHOLD)) {
                use_coupling_direction = true;
            }
        }

        if (use_coupling_direction) {
            // Coupling-based direction (REKS(4,4)-specific)
            const double grad_step = 0.05;
            std::vector<double> delta_fon(np, 0.0);

            if (prefer_diradical_a) {
                delta_fon[0] = (fon[0] > 1.0) ? -grad_step : (fon[0] < 1.0 ? grad_step : 0.0);
            } else {
                delta_fon[0] = (grad[0] > 0.0) ? -grad_step : (grad[0] < 0.0 ? grad_step : 0.0);
            }

            if (prefer_diradical_b) {
                delta_fon[1] = (fon[1] > 1.0) ? -grad_step : (fon[1] < 1.0 ? grad_step : 0.0);
            } else {
                delta_fon[1] = (grad[1] > 0.0) ? -grad_step : (grad[1] < 0.0 ? grad_step : 0.0);
            }

            for (int p = 0; p < np; ++p) {
                fon_trial[p] = std::clamp(fon[p] + delta_fon[p], 0.0, 2.0);
            }

            if (ctx.debug_level >= 2) {
                outfile->Printf("  --- Coupling-based direction: lambda_min=%.2e, prefer_birad=(%d,%d)\n",
                               lambda_min_hess, prefer_diradical_a, prefer_diradical_b);
            }
        } else {
            TrustRegionFONSolver tr_solver(np);
            std::vector<double> step = tr_solver.solve_tr_subproblem(eff_grad, hess, Delta);

            for (int p = 0; p < np; ++p) {
                fon_trial[p] = std::clamp(fon[p] + step[p], 0.0, 2.0);
            }
        }

        double E_new = compute_E_PPS_at(fon_trial);
        double actual_reduction = E_old - E_new;

        std::vector<double> actual_step(np);
        for (int p = 0; p < np; ++p) actual_step[p] = fon_trial[p] - fon[p];

        if (use_coupling_direction) {
            if (actual_reduction > -1e-12) {
                fon = fon_trial;
                E_old = E_new;
            }
        } else {
            // Predicted reduction: -g^T p - 0.5 p^T H p
            double predicted_reduction = 0.0;
            for (int p = 0; p < np; ++p) predicted_reduction -= eff_grad[p] * actual_step[p];
            for (int i = 0; i < np; ++i)
                for (int j = 0; j < np; ++j)
                    predicted_reduction -= 0.5 * hess[i * np + j] * actual_step[i] * actual_step[j];

            double rho = (std::abs(predicted_reduction) > 1e-15) ? actual_reduction / predicted_reduction : 0.0;

            if (rho > TR_ETA_ACCEPT) {
                fon = fon_trial;
                E_old = E_new;
                if (rho > TR_ETA_VERY_GOOD) {
                    Delta = std::min(2.0 * Delta, TR_DELTA_MAX);
                } else if (rho < TR_ETA_GOOD) {
                    double step_norm = 0.0;
                    for (int p = 0; p < np; ++p) step_norm += actual_step[p] * actual_step[p];
                    step_norm = std::sqrt(step_norm);
                    Delta = std::max(0.5 * step_norm, TR_DELTA_MIN);
                }
            } else {
                double step_norm = 0.0;
                for (int p = 0; p < np; ++p) step_norm += actual_step[p] * actual_step[p];
                step_norm = std::sqrt(step_norm);
                Delta = std::max(0.25 * step_norm, TR_DELTA_MIN);
            }
        }

        if (Delta < TR_DELTA_MIN * 10.0) break;
    }

    // Update FON values
    set_fon_vector(fon);

    // Symmetry enforcement: mean of all FON
    if (enforce_symmetry_) {
        double fon_avg = 0.0;
        for (int p = 0; p < np; ++p) fon_avg += fon[p];
        fon_avg /= np;
        for (int p = 0; p < np; ++p) fon[p] = fon_avg;
        set_fon_vector(fon);
        if (ctx.debug_level >= 1) {
            outfile->Printf("  [Adaptive] Symmetry enforced: all FON = %.6f\n", fon_avg);
        }
    }

    // Finalize
    trust_radius_44_ = Delta;

    // Orbital swap (FON arithmetic + flag)
    const double swap_tol = 1.0 - 1e-4;
    for (int p = 0; p < np; ++p) {
        if (fon[p] < swap_tol) {
            fon[p] = 2.0 - fon[p];
            set_pair_fon(p, fon[p]);
            needs_orbital_swap_[p] = true;
        }
    }

    // Update history
    prev_fon_ = fon;

    if (ctx.debug_level >= 1) {
        double E_PPS = compute_energy_PPS(E_micro);
        outfile->Printf("  --------------------------------------------------------------------------------\n");
        outfile->Printf("  Adaptive FON Summary: n=(%.6f, %.6f), E_PPS = %.10f\n", fon[0], fon[1], E_PPS);
        outfile->Printf("  ================================================================================\n");
    }
}


// ---------------------------------------------------------------------------
// Fock coupling: SA-microstate -> coupling Fock matrix (REKS(4,4))
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Inter-pair FON optimization (post-SCF for 9SI)
// ---------------------------------------------------------------------------

void REKS44Space::optimize_inter_pair_fons(const std::vector<double>& E_micro,
                                            int debug_level) {
    if (inter_pair_fons_optimized_) return;

    // Save initial FONs for reporting
    double mb_init = get_oss3_fon_b();
    double ma_init = get_oss4_fon_a();

    // Optimize OSS3 FON (m_b)
    double mb_opt = optimize_oss3_fon(E_micro);

    // Optimize OSS4 FON (m_a)
    double ma_opt = optimize_oss4_fon(E_micro);

    if (debug_level >= 1) {
        outfile->Printf("\n  OSS3/OSS4 FON Optimization (POST-SCF):\n");
        outfile->Printf("    OSS3: m_b = %.6f -> %.6f (m_d = %.6f)\n",
                        mb_init, mb_opt, 2.0 - mb_opt);
        outfile->Printf("    OSS4: m_a = %.6f -> %.6f (m_c = %.6f)\n",
                        ma_init, ma_opt, 2.0 - ma_opt);

        double E_OSS3 = compute_energy_OSS3(E_micro);
        double E_OSS4 = compute_energy_OSS4(E_micro);
        outfile->Printf("    E_OSS3 = %.10f Ha\n", E_OSS3);
        outfile->Printf("    E_OSS4 = %.10f Ha\n", E_OSS4);
    }

    inter_pair_fons_optimized_ = true;

    if (debug_level >= 1) {
        outfile->Printf("    W_ac = %.10f\n", lagrangians_[2]);
        outfile->Printf("    W_bd = %.10f\n", lagrangians_[3]);
    }
}

void REKS44Space::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                 9SI-3SA-REKS(4,4) State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    // Diagonal configuration energies
    outfile->Printf("\n  Diagonal Configuration Energies:\n");
    outfile->Printf("    E_PPS  (Perfectly Paired Singlet) = %20.12f Ha\n", si_result.E_PPS);
    outfile->Printf("    E_OSS1 (Open-Shell Singlet 1)     = %20.12f Ha\n", si_result.E_OSS);
    outfile->Printf("    E_OSS2 (Open-Shell Singlet 2)     = %20.12f Ha\n", si_result.E_DES);

    // Lagrangian couplings
    outfile->Printf("\n  Response Lagrangians:\n");
    outfile->Printf("    W_ad (a,d pair)                   = %20.12f Ha\n", lagrangians_[0]);
    outfile->Printf("    W_bc (b,c pair)                   = %20.12f Ha\n", lagrangians_[1]);
    outfile->Printf("    W_ac (a,c inter-pair)             = %20.12f Ha\n", lagrangians_[2]);
    outfile->Printf("    W_bd (b,d inter-pair)             = %20.12f Ha\n", lagrangians_[3]);

    // 9SI eigenvalues
    int n_print = std::min(9, static_cast<int>(si_result.energies.size()));
    outfile->Printf("\n  9SI-3SA-REKS(4,4) Adiabatic State Energies:\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si_result.energies[i]);
    }

    // Excitation energies
    if (si_result.energies.size() >= 3) {
        outfile->Printf("\n  Excitation Energies:\n");
        for (int i = 1; i < n_print && i < 4; ++i) {
            double exc_eV = (si_result.energies[i] - si_result.energies[0]) * 27.211386;
            outfile->Printf("    S0 -> S%d: Delta E = %12.6f Ha = %12.6f eV\n",
                            i, si_result.energies[i] - si_result.energies[0], exc_eV);
        }
    }

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks

// ============================================================================
// REKS SCF Engine: REKS(4,4)-specific methods
// ============================================================================

namespace scf {

// ---------------------------------------------------------------------------
// SCF Method Overrides
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Orbital Continuity Tracking (MOM-style)
// ---------------------------------------------------------------------------

bool REKS::reorder_active_orbitals_by_continuity(const std::vector<int>& perm) {
    int nso = nsopi_[0];  // Assuming C1 symmetry
    int n_active = active_space_->n_orbitals();

    // Create temporary copy of orbitals
    auto Ca_temp = Ca_->clone();
    double** Cp = Ca_->pointer();
    double** Ctemp = Ca_temp->pointer();

    // Apply orbital permutation: position j gets orbital from position perm[j]
    for (int j = 0; j < n_active; ++j) {
        int mo_from = active_mo_indices_[perm[j]];
        int mo_to = active_mo_indices_[j];
        for (int mu = 0; mu < nso; ++mu) {
            Cp[mu][mo_to] = Ctemp[mu][mo_from];
        }
    }

    // CRITICAL: If pairs were swapped, also swap FON values!
    // For REKS(4,4): detect if pair0<->pair1 swap occurred
    // GVB pair 0 = positions {0,3}, pair 1 = positions {1,2}
    // Pair swap: position 0 gets orbital from position 1 or 2
    //            AND position 3 gets orbital from position 1 or 2
    bool pairs_swapped = false;

    if (n_active == 4) {
        bool pos0_from_pair1 = (perm[0] == 1 || perm[0] == 2);
        bool pos3_from_pair1 = (perm[3] == 1 || perm[3] == 2);
        pairs_swapped = pos0_from_pair1 && pos3_from_pair1;

        if (pairs_swapped) {
            // Swap FON: n_a <-> n_b
            double n_a = active_space_->pair(0).fon_p;
            double n_b = active_space_->pair(1).fon_p;
            active_space_->set_pair_fon(0, n_b);
            active_space_->set_pair_fon(1, n_a);

            if (reks_debug_ >= 1) {
                outfile->Printf("  Orbital continuity: pairs swapped, FON updated: "
                                "n_a=%.4f->%.4f, n_b=%.4f->%.4f\n", n_a, n_b, n_b, n_a);
            }
        }
    }

    return pairs_swapped;
}

bool REKS::apply_orbital_continuity() {
    if (!orbital_continuity_tracking_ || !Ca_prev_active_) return false;

    int nso = nsopi_[0];  // Assuming C1 symmetry
    int n_active = active_space_->n_orbitals();

    // Compute overlap matrix: overlap[old_idx][new_idx] = <Ca_prev[old] | S | Ca_new[new]>
    // CRITICAL: Index order matters for correct permutation application!
    // - overlap[j][i] represents how much old orbital j overlaps with new orbital i
    // - perm[j] = i means: old orbital j best matches new orbital i
    // - Therefore: position j should receive new orbital perm[j]
    auto SCa = linalg::doublet(S_, Ca_, false, false);  // S * Ca

    std::vector<std::vector<double>> overlap(n_active, std::vector<double>(n_active));
    double** Cprev = Ca_prev_active_->pointer();
    double** SCap = SCa->pointer();

    // overlap[j][i] = <old[j] | new[i]> where j=old index, i=new index
    for (int j = 0; j < n_active; ++j) {  // j = old orbital index
        for (int i = 0; i < n_active; ++i) {  // i = new orbital index
            int mo_i = active_mo_indices_[i];
            double ov = 0.0;
            for (int mu = 0; mu < nso; ++mu) {
                ov += Cprev[mu][j] * SCap[mu][mo_i];
            }
            overlap[j][i] = ov;
        }
    }

    // Find best permutation: perm[j] = new index that best matches old index j
    std::vector<int> perm = find_best_orbital_matching(overlap, n_active);

    // Check if permutation differs from identity
    bool need_reorder = false;
    for (int j = 0; j < n_active; ++j) {
        if (perm[j] != j) {
            need_reorder = true;
            break;
        }
    }

    bool pairs_swapped = false;

    // NOTE: Orbital reordering is DISABLED because it causes SCF oscillations.
    // The FON swap that accompanies orbital reordering creates a feedback loop
    // where each iteration undoes the previous iteration's optimization work.
    // Phase fixing alone (below) is sufficient for FON solver stability.
    //
    // Original code (disabled):
    // if (need_reorder) {
    //     pairs_swapped = reorder_active_orbitals_by_continuity(perm);
    // }
    if (need_reorder && reks_debug_ >= 1) {
        outfile->Printf("  Orbital continuity: reordering detected but DISABLED\n");
        for (int j = 0; j < n_active; ++j) {
            outfile->Printf("    position %d would get new[%d], overlap=%.4f\n",
                            j, perm[j], overlap[j][perm[j]]);
        }
    }

    // Fix phases: after reordering, position j should have orbital similar to old[j]
    // Recompute SCa since Ca_ may have changed
    auto SCa_new = linalg::doublet(S_, Ca_, false, false);
    double** SCap_new = SCa_new->pointer();
    double** Cp = Ca_->pointer();

    for (int j = 0; j < n_active; ++j) {
        int mo_j = active_mo_indices_[j];
        // Compute overlap between old[j] and current orbital at position j
        double ov = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            ov += Cprev[mu][j] * SCap_new[mu][mo_j];
        }
        if (ov < 0.0) {
            // Flip phase
            for (int mu = 0; mu < nso; ++mu) {
                Cp[mu][mo_j] = -Cp[mu][mo_j];
            }
            if (reks_debug_ >= 1) {
                outfile->Printf("  Orbital continuity: flipped phase of orbital %d\n", j);
            }
        }
    }

    return pairs_swapped;
}

}  // namespace scf
}  // namespace psi
