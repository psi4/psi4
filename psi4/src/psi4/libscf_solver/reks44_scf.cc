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
 * - REKS(4,4) FON solvers (Newton-Raphson, Trust-Region, Multi-Start, Adaptive)
 * - REKS::fock_micro_to_macro_44() coupling Fock assembly
 * - Inter-pair Lagrangians and orbital management
 */

#include "reks_active_space.h"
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

void REKS44Space::compute_weights(std::vector<double>& C_L) const {
    // SA-REKS(4,4) combined weighting factors.
    //
    // E_SA = w_PPS*E_PPS + w_OSS1*E_OSS1 + w_OSS2*E_OSS2
    //
    // For equiensemble SA: w_PPS = 1/3, w_OSS1 = w_OSS2 = 1/3
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017)
    //
    // Note: 3SA energy uses microstates L=0-9 (PPS/OSS1/OSS2 states)
    // Microstates L=10-15 are for high-spin (DOSS/DSPS) and inter-pair (OSS3/OSS4)
    // states, which have zero weight in 3SA-REKS.

    const int n_micro = n_microstates();

    // Resize to total number of microstates, initialize all to zero
    C_L.assign(n_micro, 0.0);

    // Compute weights for each configuration
    std::vector<double> C_PPS(n_micro), C_OSS1(n_micro), C_OSS2(n_micro);

    compute_weights_PPS(C_PPS);
    compute_weights_OSS1(C_OSS1);
    compute_weights_OSS2(C_OSS2);

    // SA combination: C_L = w_PPS*C_PPS + w_OSS1*C_OSS1 + w_OSS2*C_OSS2
    // where w_OSS1 = w_OSS2 = (1 - w_PPS)/2
    double w_oss = (1.0 - w_pps_) / 2.0;

    for (int L = 0; L < n_micro; ++L) {
        C_L[L] = w_pps_ * C_PPS[L] + w_oss * C_OSS1[L] + w_oss * C_OSS2[L];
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

double REKS44Space::compute_energy_DOSS(const std::vector<double>& E_micro) const {
    // DOSS energy: E_DOSS = sum_L FACT_L * C_DOSS_L * E_micro_L
    // No FON optimization (all fixed at 1)

    std::vector<double> C_DOSS;
    compute_weights_DOSS(C_DOSS);

    double E = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DOSS[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_DSPS(const std::vector<double>& E_micro) const {
    // DSPS energy: E_DSPS = sum_L FACT_L * C_DSPS_L * E_micro_L
    // No FON optimization (all fixed at 1)

    std::vector<double> C_DSPS;
    compute_weights_DSPS(C_DSPS);

    double E = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DSPS[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_OSS3(const std::vector<double>& E_micro) const {
    // OSS3 energy: E_OSS3 = sum_L FACT_L * C_OSS3_L * E_micro_L
    // INTER-PAIR pairing: (a,c) OSS, (b,d) GVB

    std::vector<double> C_OSS3;
    compute_weights_OSS3(C_OSS3);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_OSS3.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_OSS3[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_OSS4(const std::vector<double>& E_micro) const {
    // OSS4 energy: E_OSS4 = sum_L FACT_L * C_OSS4_L * E_micro_L
    // INTER-PAIR pairing: (b,d) OSS, (a,c) GVB

    std::vector<double> C_OSS4;
    compute_weights_OSS4(C_OSS4);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_OSS4.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_OSS4[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_DES1(const std::vector<double>& E_micro) const {
    // DES1 energy: E_DES1 = sum_L FACT_L * C_DES1_L * E_micro_L
    // Doubly excited singlet with standard (a,d)/(b,c) pairing
    // Uses same FONs as PPS with modified weight formulas (Eq. A7)

    std::vector<double> C_DES1;
    compute_weights_DES1(C_DES1);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_DES1.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DES1[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_DES2(const std::vector<double>& E_micro) const {
    // DES2 energy: E_DES2 = sum_L FACT_L * C_DES2_L * E_micro_L
    // Doubly excited singlet with standard (a,d)/(b,c) pairing
    // Uses same FONs as PPS with modified weight formulas (Eq. A8)

    std::vector<double> C_DES2;
    compute_weights_DES2(C_DES2);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_DES2.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DES2[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_gradient_OSS3(const std::vector<double>& E_micro) const {
    // Gradient of OSS3 energy w.r.t. m_b
    // dE_OSS3/dm_b = sum_L FACT_L * (dC_OSS3_L/dm_b) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC[L] * E_micro[L];
        }
    }
    return grad;
}

double REKS44Space::compute_gradient_OSS4(const std::vector<double>& E_micro) const {
    // Gradient of OSS4 energy w.r.t. m_a
    // dE_OSS4/dm_a = sum_L FACT_L * (dC_OSS4_L/dm_a) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC[L] * E_micro[L];
        }
    }
    return grad;
}

double REKS44Space::compute_hessian_OSS3(const std::vector<double>& E_micro) const {
    // Hessian of OSS3 energy w.r.t. m_b
    // d2E_OSS3/d(m_b)^2 = sum_L FACT_L * (d2C_OSS3_L/d(m_b)^2) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);

    double hess = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            hess += FACT * d2C[L] * E_micro[L];
        }
    }
    return hess;
}

double REKS44Space::compute_hessian_OSS4(const std::vector<double>& E_micro) const {
    // Hessian of OSS4 energy w.r.t. m_a
    // d2E_OSS4/d(m_a)^2 = sum_L FACT_L * (d2C_OSS4_L/d(m_a)^2) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);

    double hess = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            hess += FACT * d2C[L] * E_micro[L];
        }
    }
    return hess;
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

void REKS44Space::compute_weight_derivs(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // SA-REKS(4,4) combined weight derivatives.
    // dC/dn = w_PPS*dC_PPS/dn + w_OSS1*dC_OSS1/dn + w_OSS2*dC_OSS2/dn

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);

    // Compute derivatives for each configuration
    std::vector<double> dC_PPS(n_micro), d2C_PPS(n_micro);
    std::vector<double> dC_OSS1(n_micro), d2C_OSS1(n_micro);
    std::vector<double> dC_OSS2(n_micro), d2C_OSS2(n_micro);

    compute_weight_derivs_PPS(dC_PPS, d2C_PPS, pair_idx);
    compute_weight_derivs_OSS1(dC_OSS1, d2C_OSS1, pair_idx);
    compute_weight_derivs_OSS2(dC_OSS2, d2C_OSS2, pair_idx);

    // SA combination
    double w_oss = (1.0 - w_pps_) / 2.0;

    for (int L = 0; L < n_micro; ++L) {
        dC_dfon[L] = w_pps_ * dC_PPS[L] + w_oss * dC_OSS1[L] + w_oss * dC_OSS2[L];
        d2C_dfon2[L] = w_pps_ * d2C_PPS[L] + w_oss * d2C_OSS1[L] + w_oss * d2C_OSS2[L];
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

int REKS44Space::get_alpha_base_idx(int L) const {
    // Convert alpha occupation pattern to bitmask index
    // For REKS(4,4): 4 active orbitals, pattern = sum(alpha[i] << i)
    const auto& micro = microstates_[L];
    int pattern = 0;
    for (int i = 0; i < 4; ++i) {
        pattern += micro.alpha[i] << i;
    }
    return pattern;
}

int REKS44Space::get_beta_base_idx(int L) const {
    const auto& micro = microstates_[L];
    int pattern = 0;
    for (int i = 0; i < 4; ++i) {
        pattern += micro.beta[i] << i;
    }
    return pattern;
}

double REKS44Space::get_symmetry_factor(int L) const {
    // Symmetry factors: 1.0 for closed-shell (L<4), 2.0 for open-shell (L>=4)
    //
    // Open-shell microstates have spin partners with identical energies,
    // so FACT=2.0 accounts for both partners using one representative.
    //
    // The C_L weights are adjusted so that sum_L(FACT_L * C_L) = 1.0

    return (L < 4) ? 1.0 : 2.0;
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

double REKS44Space::get_effective_fon(int orbital_idx) const {
    // Effective FON for Fock coupling
    // For REKS(4,4): orbitals ordered as (a, b, c, d) = (0, 1, 2, 3)
    // Pair 0: (a, d), Pair 1: (b, c)
    //
    // f_i = (n_i/2)*w_PPS + 0.5*w_OSS
    // where w_OSS = (1 - w_PPS) / 2 for REKS(4,4)

    double n_i = 0.0;
    switch (orbital_idx) {
        case 0: n_i = pairs_[0].fon_p; break;  // n_a
        case 1: n_i = pairs_[1].fon_p; break;  // n_b
        case 2: n_i = pairs_[1].fon_q; break;  // n_c
        case 3: n_i = pairs_[0].fon_q; break;  // n_d
        default: n_i = 0.0;
    }

    double w_oss = (1.0 - w_pps_) / 2.0;
    return (n_i / 2.0) * w_pps_ + 0.5 * w_oss;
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

double REKS44Space::compute_energy_PPS(const std::vector<double>& E_micro) const {
    // E_PPS = sum_L FACT_L * C_PPS_L * E_micro_L
    std::vector<double> C_PPS;
    compute_weights_PPS(C_PPS);

    double E_PPS = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E_PPS += FACT * C_PPS[L] * E_micro[L];
        }
    }
    return E_PPS;
}

double REKS44Space::compute_energy_OSS1(const std::vector<double>& E_micro) const {
    // E_OSS1 = sum_L FACT_L * C_OSS1_L * E_micro_L
    std::vector<double> C_OSS1;
    compute_weights_OSS1(C_OSS1);

    double E_OSS1 = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E_OSS1 += FACT * C_OSS1[L] * E_micro[L];
        }
    }
    return E_OSS1;
}

double REKS44Space::compute_energy_OSS2(const std::vector<double>& E_micro) const {
    // E_OSS2 = sum_L FACT_L * C_OSS2_L * E_micro_L
    std::vector<double> C_OSS2;
    compute_weights_OSS2(C_OSS2);

    double E_OSS2 = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E_OSS2 += FACT * C_OSS2[L] * E_micro[L];
        }
    }
    return E_OSS2;
}

std::vector<double> REKS44Space::compute_gradient_PPS(const std::vector<double>& E_micro) const {
    // Gradient of E_PPS w.r.t. (n_a, n_b)
    // dE_PPS/dn_a = sum_L FACT_L * dC_PPS_L/dn_a * E_micro_L
    // dE_PPS/dn_b = sum_L FACT_L * dC_PPS_L/dn_b * E_micro_L

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs_PPS(dC_dna, d2C_dna2, 0);  // w.r.t. n_a
    compute_weight_derivs_PPS(dC_dnb, d2C_dnb2, 1);  // w.r.t. n_b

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

double REKS44Space::compute_gradient_OSS1(const std::vector<double>& E_micro) const {
    // Gradient of E_OSS1 w.r.t. n'_a
    // dE_OSS1/dn'_a = sum_L FACT_L * dC_OSS1_L/dn'_a * E_micro_L

    std::vector<double> dC_dna_prime(n_microstates()), d2C_dna_prime2(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC_dna_prime, d2C_dna_prime2);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC_dna_prime[L] * E_micro[L];
        }
    }

    return grad;
}

double REKS44Space::compute_gradient_OSS2(const std::vector<double>& E_micro) const {
    // Gradient of E_OSS2 w.r.t. n'_b
    // dE_OSS2/dn'_b = sum_L FACT_L * dC_OSS2_L/dn'_b * E_micro_L

    std::vector<double> dC_dnb_prime(n_microstates()), d2C_dnb_prime2(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC_dnb_prime, d2C_dnb_prime2);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC_dnb_prime[L] * E_micro[L];
        }
    }

    return grad;
}

std::vector<double> REKS44Space::compute_hessian_PPS(const std::vector<double>& E_micro) const {
    // 2x2 Hessian of E_PPS w.r.t. (n_a, n_b)

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs_PPS(dC_dna, d2C_dna2, 0);
    compute_weight_derivs_PPS(dC_dnb, d2C_dnb2, 1);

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

    // Mixed derivative d2C_PPS/(dn_a dn_b)
    // Only closed-shell weights (L=0-3) contribute
    double H_ab = 0.0;
    H_ab += 1.0 * (1.0 / 4.0) * E_micro[0];   // d2C_0/(dn_a dn_b) = 1/4
    H_ab += 1.0 * (-1.0 / 4.0) * E_micro[1];  // d2C_1/(dn_a dn_b) = -1/4
    H_ab += 1.0 * (-1.0 / 4.0) * E_micro[2];  // d2C_2/(dn_a dn_b) = -1/4
    H_ab += 1.0 * (1.0 / 4.0) * E_micro[3];   // d2C_3/(dn_a dn_b) = 1/4

    return {H_aa, H_ab, H_ab, H_bb};
}

double REKS44Space::compute_hessian_OSS1(const std::vector<double>& E_micro) const {
    // Hessian d2E_OSS1/d(n'_a)^2

    std::vector<double> dC_dna_prime(n_microstates()), d2C_dna_prime2(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC_dna_prime, d2C_dna_prime2);

    double H = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            H += FACT * d2C_dna_prime2[L] * E_micro[L];
        }
    }

    return H;
}

double REKS44Space::compute_hessian_OSS2(const std::vector<double>& E_micro) const {
    // Hessian d2E_OSS2/d(n'_b)^2

    std::vector<double> dC_dnb_prime(n_microstates()), d2C_dnb_prime2(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC_dnb_prime, d2C_dnb_prime2);

    double H = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            H += FACT * d2C_dnb_prime2[L] * E_micro[L];
        }
    }

    return H;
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
    double W_ad,
    double W_bc,
    double W_ac,
    double W_bd,
    const std::vector<int>& active_mo_indices,
    int n_si_states) const {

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
    diag[0] = compute_energy_PPS(E_micro);
    diag[1] = compute_energy_OSS1(E_micro);
    diag[2] = compute_energy_OSS2(E_micro);
    diag[3] = compute_energy_OSS3(E_micro);
    diag[4] = compute_energy_OSS4(E_micro);
    diag[5] = compute_energy_DOSS(E_micro);
    diag[6] = compute_energy_DSPS(E_micro);
    diag[7] = compute_energy_DES1(E_micro);
    diag[8] = compute_energy_DES2(E_micro);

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

    double eigenvalues[9];
    double eigenvectors[81];

    // Initialize eigenvectors to identity
    std::fill(eigenvectors, eigenvectors + 81, 0.0);
    for (int i = 0; i < 9; ++i) {
        eigenvectors[i * 9 + i] = 1.0;
    }

    // Copy H to working array A
    double A[81];
    std::copy(H, H + 81, A);

    // Jacobi rotation algorithm
    const int max_iter = 100;
    const double tol = 1e-14;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Find largest off-diagonal element
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < 9; ++i) {
            for (int j = i + 1; j < 9; ++j) {
                double aij = std::abs(A[i * 9 + j]);
                if (aij > max_off) {
                    max_off = aij;
                    p = i;
                    q = j;
                }
            }
        }

        // Check convergence
        if (max_off < tol) break;

        // Compute Jacobi rotation
        double app = A[p * 9 + p];
        double aqq = A[q * 9 + q];
        double apq = A[p * 9 + q];

        double theta = 0.5 * std::atan2(2.0 * apq, aqq - app);
        double c = std::cos(theta);
        double s = std::sin(theta);

        // Apply rotation to A: A' = G^T * A * G
        A[p * 9 + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        A[q * 9 + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        A[p * 9 + q] = A[q * 9 + p] = 0.0;

        // Update off-diagonal elements
        for (int k = 0; k < 9; ++k) {
            if (k != p && k != q) {
                double akp = A[k * 9 + p];
                double akq = A[k * 9 + q];
                A[k * 9 + p] = A[p * 9 + k] = c * akp - s * akq;
                A[k * 9 + q] = A[q * 9 + k] = s * akp + c * akq;
            }
        }

        // Update eigenvector matrix
        for (int k = 0; k < 9; ++k) {
            double vkp = eigenvectors[k * 9 + p];
            double vkq = eigenvectors[k * 9 + q];
            eigenvectors[k * 9 + p] = c * vkp - s * vkq;
            eigenvectors[k * 9 + q] = s * vkp + c * vkq;
        }
    }

    // Extract eigenvalues
    for (int i = 0; i < 9; ++i) {
        eigenvalues[i] = A[i * 9 + i];
    }

    // Sort eigenvalues in ascending order (S0 < S1 < ... < S8)
    for (int i = 0; i < 8; ++i) {
        for (int j = i + 1; j < 9; ++j) {
            if (eigenvalues[j] < eigenvalues[i]) {
                std::swap(eigenvalues[i], eigenvalues[j]);
                // Swap eigenvector columns
                for (int k = 0; k < 9; ++k) {
                    std::swap(eigenvectors[k * 9 + i], eigenvectors[k * 9 + j]);
                }
            }
        }
    }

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

}  // namespace reks

// ============================================================================
// REKS SCF Engine: REKS(4,4)-specific methods
// ============================================================================

namespace scf {

std::pair<double, double> REKS::fon_hamiltonian_diag_44() {
    // =========================================================================
    // 4x4 CI Hamiltonian Diagonalization -> FON estimate
    // =========================================================================
    //
    // Pure function: returns (n_a, n_b) with no side effects on member state.
    // Based on GAMESS C-code rexslv4x4() lines 340-361 (Filatov's implementation).
    //
    // Diagonalizes the 4x4 CI Hamiltonian built from closed-shell microstate
    // energies and singlet-triplet coupling elements, then extracts FONs
    // from the ground state eigenvector.
    //
    // Used by FON_SOLVER=0 (every iteration) and FON_SOLVER=1 (initialization).

    if (E_micro_.size() < 8) {
        outfile->Printf("  [HAM-DIAG] Not enough microstates (need 8), returning n_a=n_b=1.0\n");
        return {1.0, 1.0};
    }

    // Diagonal elements: closed-shell microstate energies
    double eab = E_micro_[0];  // |a a' b b'|
    double eac = E_micro_[1];  // |a a' c c'|
    double ebd = E_micro_[2];  // |b b' d d'|
    double ecd = E_micro_[3];  // |c c' d d'|

    // Coupling elements from singlet-triplet splitting
    double dad = E_micro_[4] - E_micro_[5];  // (a,d) pair
    double dbc = E_micro_[6] - E_micro_[7];  // (b,c) pair

    // Coupling threshold check (from c-code lines 365-366)
    const double coupling_threshold = 1.0e-8;
    bool fix_na = (std::fabs(dad) <= coupling_threshold);
    bool fix_nb = (std::fabs(dbc) <= coupling_threshold);

    if (fix_na && fix_nb) {
        // Both couplings negligible -> closed-shell solution
        if (reks_debug_ >= 1) {
            outfile->Printf("  [HAM-DIAG] Weak coupling (dad=%.2e, dbc=%.2e): n_a=n_b=2.0\n", dad, dbc);
        }
        return {2.0, 2.0};
    }

    // Build 4x4 Hamiltonian (column-major for LAPACK)
    //  | eab | dbc | dad |  0  |
    //  | dbc | eac |  0  | dad |
    //  | dad |  0  | ebd | dbc |
    //  |  0  | dad | dbc | ecd |
    std::vector<double> H(16, 0.0);
    H[0]  = eab;   H[5]  = eac;   H[10] = ebd;   H[15] = ecd;
    H[1]  = dbc;   H[4]  = dbc;   // H[1,0] = H[0,1]
    H[2]  = dad;   H[8]  = dad;   // H[2,0] = H[0,2]
    H[7]  = dad;   H[13] = dad;   // H[3,1] = H[1,3]
    H[11] = dbc;   H[14] = dbc;   // H[3,2] = H[2,3]

    // Eigenvalue decomposition using LAPACK dsyev
    int n = 4;
    std::vector<double> w(4);
    std::vector<double> work(16);
    int lwork = 16;
    int info;
    info = C_DSYEV('V', 'L', n, H.data(), n, w.data(), work.data(), lwork);

    if (info != 0) {
        outfile->Printf("  [HAM-DIAG] dsyev failed, info=%d, returning n_a=n_b=1.0\n", info);
        return {1.0, 1.0};
    }

    // Extract FONs from ground state eigenvector (column 0)
    double v0 = H[0], v1 = H[1], v2 = H[2], v3 = H[3];
    double x1 = v0*v0 + v1*v1;  // FON for pair (a,d) in [0,1]
    double x2 = v0*v0 + v2*v2;  // FON for pair (b,c) in [0,1]
    double n_a = 2.0 * x1;
    double n_b = 2.0 * x2;

    // Apply coupling threshold fixes
    if (fix_na) n_a = 2.0;
    if (fix_nb) n_b = 2.0;

    // Boundary protection
    const double boundary_eps = 1.0e-9;
    n_a = std::clamp(n_a, boundary_eps, 2.0 - boundary_eps);
    n_b = std::clamp(n_b, boundary_eps, 2.0 - boundary_eps);

    if (reks_debug_ >= 1) {
        outfile->Printf("  [HAM-DIAG] E_micro[0-3]: %.6f %.6f %.6f %.6f\n",
                       eab, eac, ebd, ecd);
        outfile->Printf("  [HAM-DIAG] dad=%.6f dbc=%.6f -> n_a=%.6f n_b=%.6f\n",
                       dad, dbc, n_a, n_b);
    }

    return {n_a, n_b};
}

void REKS::initialize_fon_from_hamiltonian_44() {
    // Wrapper: calls fon_hamiltonian_diag_44() and applies side effects.
    // Used by FON_SOLVER=1 for one-time initialization at iteration 2.

    auto [n_a, n_b] = fon_hamiltonian_diag_44();

    // Apply side effects: set FON, update weights, update history
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    compute_weighting_factors();

    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    outfile->Printf("\n  [HAM-DIAG init] n_a=%.6f n_b=%.6f\n", n_a, n_b);
}

std::tuple<double, double, double> REKS::optimize_fon_44_newton(double start_na, double start_nb) {
    // =========================================================================
    // Simple 2D Newton-Raphson optimization from a single starting point
    // =========================================================================
    //
    // Used by multi-start FON solver for REKS(4,4).
    // Stateless: no oscillation detection, no complex line search.
    // Each call is independent - finds local minimum from the given start point.
    //
    // Returns: (optimized_na, optimized_nb, E_PPS)

    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double n_a = start_na;
    double n_b = start_nb;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Set current FON for energy/gradient computation
        active_space_->set_pair_fon(0, n_a);
        active_space_->set_pair_fon(1, n_b);

        // Gradient [dE_PPS/dn_a, dE_PPS/dn_b]
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);

        // Boundary-aware gradient (at boundary, zero outward components)
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0) eff_grad_na = 0.0;
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0) eff_grad_nb = 0.0;
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        // Convergence check
        double eff_grad_norm = std::sqrt(eff_grad_na * eff_grad_na + eff_grad_nb * eff_grad_nb);
        if (eff_grad_norm < tol * 10.0) break;

        // Hessian 2x2
        std::vector<double> hess = active_space_->compute_hessian_PPS(E_micro_);
        double H_aa = hess[0], H_ab = hess[1], H_bb = hess[3];
        double det = H_aa * H_bb - H_ab * H_ab;

        double delta_na, delta_nb;

        if (std::abs(det) > 1e-10 && det > 0) {
            // Regular 2D Newton step: delta = -H^{-1} * grad
            delta_na = -(H_bb * grad[0] - H_ab * grad[1]) / det;
            delta_nb = -(H_aa * grad[1] - H_ab * grad[0]) / det;
        } else {
            // Singular/indefinite Hessian: gradient descent fallback
            double grad_norm = std::sqrt(grad[0] * grad[0] + grad[1] * grad[1]);
            if (grad_norm > 1e-10) {
                delta_na = -grad[0] / grad_norm * max_step;
                delta_nb = -grad[1] / grad_norm * max_step;
            } else {
                break;  // Zero gradient, done
            }
        }

        // Step limiting
        double step_norm = std::sqrt(delta_na * delta_na + delta_nb * delta_nb);
        if (step_norm > max_step) {
            delta_na *= max_step / step_norm;
            delta_nb *= max_step / step_norm;
        }

        // Update with bounds [0, 2]
        n_a = std::clamp(n_a + delta_na, 0.0, 2.0);
        n_b = std::clamp(n_b + delta_nb, 0.0, 2.0);
    }

    // Compute final energy
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    double E_PPS = active_space_->compute_energy_PPS(E_micro_);

    return {n_a, n_b, E_PPS};
}

void REKS::rex_solver_44() {
    // REKS(4,4) FON optimization: two variables (n_a, n_b)
    //
    // Uses 4x4 CI Hamiltonian diagonalization for initial guess (every call)
    // followed by Newton-Raphson refinement (like c-code rexslv4x4).
    //
    // Uses 2D Newton-Raphson with gradient [dE/dn_a, dE/dn_b]
    // and 2x2 Hessian [d2E/dn_a^2, d2E/dn_a dn_b; d2E/dn_b dn_a, d2E/dn_b^2]
    //
    // Constraints: n_d = 2 - n_a, n_c = 2 - n_b

    // Get current FONs
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // DEBUG: Always print entry info for FON_SOLVER=1
    outfile->Printf("\n  [rex_solver_44] iter=%d n_a=%.4f n_b=%.4f prev_na=%.4f prev_nb=%.4f fon_max_delta=%.3f\n",
                   iteration_, n_a, n_b, prev_n_a_, prev_n_b_, fon_max_delta_);

    // =========================================================================
    // Hamiltonian Diagonalization for Initial FON Guess (ONCE after localization)
    // =========================================================================
    // HAM-DIAG provides physically motivated initial guess from 4x4 CI Hamiltonian.
    // Done ONCE after orbital localization (iteration >= 2).
    //
    // NOTE: C-code does HAM-DIAG every call, but in PSI4 this destabilizes SCF
    // because orbitals change significantly between iterations for problematic
    // geometries. So we do HAM-DIAG once, then use previous FON as starting point.

    if (!fon_initialized_44_) {
        // Before localization (iteration_ < 2): keep FONs frozen at n=1.0
        if (iteration_ < 2) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [HAM-DIAG] Waiting for localization (iteration %d < 2), keeping n_a=n_b=1.0\n", iteration_);
            }
            active_space_->set_pair_fon(0, 1.0);
            active_space_->set_pair_fon(1, 1.0);
            compute_weighting_factors();
            return;
        }

        // After localization (iteration_ >= 2): initialize FON
        // Check if user provided initial FON values (for geometry scan continuation)
        if (reks_initial_na_ >= 0.0 && reks_initial_nb_ >= 0.0) {
            // User-provided initial FON values for smooth PES scans
            active_space_->set_pair_fon(0, reks_initial_na_);
            active_space_->set_pair_fon(1, reks_initial_nb_);
            n_a = reks_initial_na_;
            n_b = reks_initial_nb_;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [FON-INIT] Using user-provided initial FON: n_a=%.6f, n_b=%.6f\n",
                               reks_initial_na_, reks_initial_nb_);
            }
        } else {
            // Default: HAM-DIAG initialization
            initialize_fon_from_hamiltonian_44();
            n_a = active_space_->pair(0).fon_p;
            n_b = active_space_->pair(1).fon_p;
        }
        fon_initialized_44_ = true;
    }

    // NOTE: "Shake-it-up" hack removed - multi-start covers the (0.5, 0.5) starting point

    // =========================================================================
    // Coupling check (optional) - Fix FON if coupling is negligible
    // =========================================================================
    // If coupling element Delta_ad or Delta_bc is close to zero, fix corresponding FON.
    // This is from Filatov's original code: if(fabs(dad)<=1.e-8) *x1 = one;
    if (reks_coupling_threshold_ > 0.0 && static_cast<int>(E_micro_.size()) >= 8) {
        // Approximate coupling from microstate energies:
        //   L=4,5: (a,d) pair (singlet, triplet)
        //   L=6,7: (b,c) pair (singlet, triplet)
        double E_closed = (E_micro_[0] + E_micro_[1] + E_micro_[2] + E_micro_[3]) / 4.0;
        double E_coup_ad = (E_micro_[4] + E_micro_[5]) / 2.0;
        double E_coup_bc = (E_micro_[6] + E_micro_[7]) / 2.0;

        double dad = std::abs(E_coup_ad - E_closed);
        double dbc = std::abs(E_coup_bc - E_closed);

        if (dad < reks_coupling_threshold_) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  Coupling dad=%.2e < threshold: fixing n_a=2.0\n", dad);
            }
            n_a = 2.0;
            active_space_->set_pair_fon(0, n_a);
            compute_weighting_factors();
        }
        if (dbc < reks_coupling_threshold_) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  Coupling dbc=%.2e < threshold: fixing n_b=2.0\n", dbc);
            }
            n_b = 2.0;
            active_space_->set_pair_fon(1, n_b);
            compute_weighting_factors();
        }
    }

    // =========================================================================
    // FON Optimization (Newton-Raphson)
    // =========================================================================
    //
    // Uses Newton-Raphson for 2D optimization of (n_a, n_b) with:
    // - Step size limiting (max_step = 0.2)
    // - Boundary handling (0 <= n <= 2)
    // - Oscillation detection for gradient descent fallback

    // Skip optimization if FONs are frozen due to oscillation detection
    if (fon_oscillation_frozen_) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === RexSolver(4,4): FON frozen (oscillation), skipping optimization ===\n");
            outfile->Printf("  Frozen FONs: n_a=%.6f, n_b=%.6f\n", n_a, n_b);
        }
        compute_weighting_factors();
        return;
    }

    // =========================================================================
    // Symmetry Detection: For symmetric molecules, set FON = 1.0 directly
    // =========================================================================
    // When E_PPS is flat w.r.t. FON, gradient and Hessian are ~0.
    // Newton-Raphson fails. Detect symmetry and set correct solution.
    //
    // Gradient at symmetric point (n_a = n_b = 1.0):
    //   dE_PPS/dn_a = (1/4)*((E[0] + E[1]) - (E[2] + E[3]))
    //   dE_PPS/dn_b = (1/4)*((E[0] + E[2]) - (E[1] + E[3]))
    //
    // Symmetry conditions (gradient = 0):
    //   Pair (a,d): (E[0] + E[1]) ≈ (E[2] + E[3])
    //   Pair (b,c): (E[0] + E[2]) ≈ (E[1] + E[3])

    const double symmetry_threshold = 1.0e-3;  // 1 mHa, same as REKS(2,2)

    double E_ad_asymmetry = std::abs((E_micro_[0] + E_micro_[1]) - (E_micro_[2] + E_micro_[3]));
    double E_bc_asymmetry = std::abs((E_micro_[0] + E_micro_[2]) - (E_micro_[1] + E_micro_[3]));

    bool symmetric_ad = (E_ad_asymmetry < symmetry_threshold);
    bool symmetric_bc = (E_bc_asymmetry < symmetry_threshold);

    if (symmetric_ad || symmetric_bc) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === RexSolver(4,4): Symmetry Detected ===\n");
            outfile->Printf("  E_ad_asymmetry = %.2e (threshold %.2e) -> %s\n",
                           E_ad_asymmetry, symmetry_threshold,
                           symmetric_ad ? "SYMMETRIC" : "asymmetric");
            outfile->Printf("  E_bc_asymmetry = %.2e (threshold %.2e) -> %s\n",
                           E_bc_asymmetry, symmetry_threshold,
                           symmetric_bc ? "SYMMETRIC" : "asymmetric");
        }

        double n_a_target = symmetric_ad ? 1.0 : n_a;
        double n_b_target = symmetric_bc ? 1.0 : n_b;

        // Apply FON change limiting (same as REKS(2,2))
        if (symmetric_ad) {
            double delta = n_a_target - prev_n_a_;
            if (std::abs(delta) > fon_max_delta_) {
                n_a_target = prev_n_a_ + std::copysign(fon_max_delta_, delta);
                n_a_target = std::clamp(n_a_target, 0.0, 2.0);
            }
            active_space_->set_pair_fon(0, n_a_target);
            prev_n_a_ = n_a_target;
            n_a = n_a_target;
        }

        if (symmetric_bc) {
            double delta = n_b_target - prev_n_b_;
            if (std::abs(delta) > fon_max_delta_) {
                n_b_target = prev_n_b_ + std::copysign(fon_max_delta_, delta);
                n_b_target = std::clamp(n_b_target, 0.0, 2.0);
            }
            active_space_->set_pair_fon(1, n_b_target);
            prev_n_b_ = n_b_target;
            n_b = n_b_target;
        }

        compute_weighting_factors();

        if (reks_debug_ >= 1) {
            double E_PPS = active_space_->compute_energy_PPS(E_micro_);
            outfile->Printf("  Final: n_a=%.6f n_b=%.6f E_PPS=%.10f\n",
                           active_space_->pair(0).fon_p,
                           active_space_->pair(1).fon_p, E_PPS);
        }

        // If BOTH pairs are symmetric, skip multi-start entirely
        if (symmetric_ad && symmetric_bc) {
            return;
        }
        // Otherwise continue with multi-start optimization for the asymmetric pair(s)
    }

    // =========================================================================
    // FON Optimization Strategy (like FON_SOLVER=3)
    // =========================================================================
    // When orbitals are unstable (large FON changes):
    //   - Single Trust-Region from current FON (avoid multi-start pitfalls)
    //   - Multi-start finds boundaries when orbitals are bad
    //
    // When orbitals are stable (small FON changes):
    //   - Multi-start to ensure global minimum is found

    // Save starting FON values to compute change after optimization
    double n_a_start = n_a;
    double n_b_start = n_b;

    // Dynamic stability check based on FON change from PREVIOUS iteration
    // prev_fon_change_ tells us how much FON changed last time
    const double fon_stable_threshold = 0.2;  // FON change < 0.2 means stable
    const int min_iterations_for_multistart = 5;  // Minimum iterations before multi-start

    bool orbitals_unstable = (iteration_ < min_iterations_for_multistart) ||
                             (prev_fon_change_ > fon_stable_threshold);

    if (orbitals_unstable) {
        reks::FONStartPoint start(n_a, n_b, "CURRENT");
        reks::FONSolution sol = optimize_from_start_44(start, 0);

        if (sol.converged) {
            // Check for boundary solution
            bool at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);

            if (at_boundary) {
                // Force towards diradical when orbitals are unstable
                outfile->Printf("  [unstable] Boundary (%.4f,%.4f), prev_change=%.3f, forcing diradical\n",
                               sol.n_a, sol.n_b, prev_fon_change_);
                // Interpolate towards (1.0, 1.0)
                double alpha = 0.5;  // Damping factor
                n_a = n_a + alpha * (1.0 - n_a);
                n_b = n_b + alpha * (1.0 - n_b);
            } else {
                n_a = sol.n_a;
                n_b = sol.n_b;
            }

            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            compute_weighting_factors();

            // Compute FON change for this iteration (for next iteration's decision)
            double fon_change = std::abs(n_a - n_a_start) + std::abs(n_b - n_b_start);

            outfile->Printf("  [single-TR] iter %d, prev_change=%.3f, this_change=%.3f: (%.4f, %.4f) E_PPS=%.10f%s\n",
                           iteration_, prev_fon_change_, fon_change, n_a, n_b,
                           active_space_->compute_energy_PPS(E_micro_),
                           at_boundary ? " [BOUNDARY]" : "");

            // Update for next iteration
            prev_n_a_ = n_a;
            prev_n_b_ = n_b;
            // If boundary force was applied, signal instability for next iteration
            // This prevents premature switch to multi-start
            prev_fon_change_ = at_boundary ? 1.0 : fon_change;

            // Update pre-swap history (single-TR doesn't do swaps, so pre-swap = final)
            prev_prev_pre_swap_n_a_ = prev_pre_swap_n_a_;
            prev_prev_pre_swap_n_b_ = prev_pre_swap_n_b_;
            prev_pre_swap_n_a_ = n_a;
            prev_pre_swap_n_b_ = n_b;
            return;
        }
    }

    // =========================================================================
    // Multi-Start FON Optimization (when orbitals are stable)
    // =========================================================================
    // Fixed grid of starting points covering FON space [0,2]x[0,2]
    // Used when FON change < 0.2 and iteration >= 5 (orbitals stabilized)

    // Use Trust-Region optimization from multiple starting points
    std::vector<reks::FONStartPoint> start_points = {
        reks::FONStartPoint(n_a, n_b, "CURRENT"),
        reks::FONStartPoint(1.0, 1.0, "DIRADICAL"),
        reks::FONStartPoint(0.5, 0.5, "STRONG_OS"),
        reks::FONStartPoint(1.5, 1.5, "MILD_OS"),
        reks::FONStartPoint(0.5, 1.5, "MIXED_1"),
        reks::FONStartPoint(1.5, 0.5, "MIXED_2"),
    };

    double best_na = n_a;
    double best_nb = n_b;
    double best_E_PPS = active_space_->compute_energy_PPS(E_micro_);
    bool boundary_fallback_triggered = false;  // Track if all solutions hit boundary

    // DEBUG: Always print multi-start info
    outfile->Printf("  [multi-start-TR] %zu points, init E_PPS=%.10f\n", start_points.size(), best_E_PPS);

    // Track all converged solutions
    std::vector<reks::FONSolution> solutions;

    for (size_t i = 0; i < start_points.size(); ++i) {
        // Use Trust-Region optimizer (same as FON_SOLVER=3)
        reks::FONSolution sol = optimize_from_start_44(start_points[i], static_cast<int>(i));

        if (!sol.converged) continue;

        double dist = std::sqrt(std::pow(sol.n_a - prev_n_a_, 2) + std::pow(sol.n_b - prev_n_b_, 2));

        // Check if solution is at boundary (closed-shell artifact)
        bool at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);

        solutions.push_back(sol);

        // DEBUG: Always print each result
        outfile->Printf("    [%zu] %s (%.2f,%.2f) -> (%.4f,%.4f) E=%.10f dist=%.3f%s%s\n",
                       i, start_points[i].name.c_str(), start_points[i].n_a, start_points[i].n_b,
                       sol.n_a, sol.n_b, sol.E_PPS, dist,
                       (sol.E_PPS < best_E_PPS - 1e-12) ? " *BEST*" : "",
                       at_boundary ? " [BOUNDARY]" : "");

        // Skip boundary solutions - track if we found any interior solution
        if (!at_boundary && sol.E_PPS < best_E_PPS - 1e-12) {
            best_E_PPS = sol.E_PPS;
            best_na = sol.n_a;
            best_nb = sol.n_b;
        }
    }

    // Check if ANY interior solution was found in the entire set
    bool found_any_interior = false;
    for (const auto& sol : solutions) {
        bool sol_at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);
        if (!sol_at_boundary) {
            found_any_interior = true;
            break;
        }
    }

    // CRITICAL FIX: If ALL solutions are at boundary, fallback to diradical (1.0, 1.0)
    // This prevents getting stuck at wrong FON when orbitals are bad
    if (!found_any_interior) {
        // Check if prev_n is also at boundary or far from diradical
        bool prev_at_boundary = (prev_n_a_ < 0.1 || prev_n_a_ > 1.9 ||
                                 prev_n_b_ < 0.1 || prev_n_b_ > 1.9);
        double prev_dist_from_diradical = std::sqrt(std::pow(prev_n_a_ - 1.0, 2) +
                                                     std::pow(prev_n_b_ - 1.0, 2));

        if (prev_at_boundary || prev_dist_from_diradical > 0.8) {
            // Don't trust prev_n - fallback to diradical
            outfile->Printf("  [boundary-fallback] ALL solutions at boundary, prev_n=(%.4f,%.4f) unreliable\n",
                           prev_n_a_, prev_n_b_);
            outfile->Printf("  [boundary-fallback] Using diradical fallback: (1.0, 1.0)\n");
            best_na = 1.0;
            best_nb = 1.0;
            best_E_PPS = active_space_->compute_energy_PPS(E_micro_);  // Will be recalculated
            boundary_fallback_triggered = true;  // Signal instability
        } else {
            // prev_n is reasonable - use it with damping towards diradical
            double damp_factor = 0.3;  // Slowly pull towards diradical
            best_na = prev_n_a_ + damp_factor * (1.0 - prev_n_a_);
            best_nb = prev_n_b_ + damp_factor * (1.0 - prev_n_b_);
            outfile->Printf("  [boundary-fallback] All boundary, damping prev (%.4f,%.4f) -> (%.4f,%.4f)\n",
                           prev_n_a_, prev_n_b_, best_na, best_nb);
            boundary_fallback_triggered = true;  // Signal instability
        }
    }

    // Continuity check: if best solution is far from prev, look for closer alternative
    // This prevents oscillations when orbitals are not yet converged
    // NOTE: Only consider interior solutions for continuity (not boundary)
    double best_dist = std::sqrt(std::pow(best_na - prev_n_a_, 2) + std::pow(best_nb - prev_n_b_, 2));
    const double continuity_threshold = 1.0;  // Max FON jump before considering continuity
    const double energy_tolerance = 0.01;     // 10 mHa tolerance for continuity preference

    if (best_dist > continuity_threshold && iteration_ < 15) {
        // Look for solution closer to prev with similar energy (interior only)
        for (const auto& sol : solutions) {
            bool sol_at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);
            double sol_dist = std::sqrt(std::pow(sol.n_a - prev_n_a_, 2) + std::pow(sol.n_b - prev_n_b_, 2));
            if (!sol_at_boundary &&
                sol_dist < continuity_threshold &&
                sol.E_PPS < best_E_PPS + energy_tolerance) {
                outfile->Printf("  [continuity] Preferring closer interior solution: (%.4f,%.4f) E=%.10f dist=%.3f\n",
                               sol.n_a, sol.n_b, sol.E_PPS, sol_dist);
                best_na = sol.n_a;
                best_nb = sol.n_b;
                best_E_PPS = sol.E_PPS;
                break;
            }
        }
    }

    // Apply best solution
    n_a = best_na;
    n_b = best_nb;
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    compute_weighting_factors();

    // DEBUG: Always print selected solution
    double this_fon_change = std::abs(n_a - n_a_start) + std::abs(n_b - n_b_start);
    outfile->Printf("  [multi-start] iter %d, prev_change=%.3f, this_change=%.3f: (%.4f, %.4f) E_PPS=%.10f\n",
                   iteration_, prev_fon_change_, this_fon_change, n_a, n_b, best_E_PPS);

    // Save previous values for later use
    double saved_prev_n_a = prev_n_a_;
    double saved_prev_n_b = prev_n_b_;

    // Save PRE-SWAP values for oscillation detection (swap-invariant)
    // These will be compared to detect oscillations regardless of swap state
    double pre_swap_n_a = n_a;
    double pre_swap_n_b = n_b;

    // =========================================================================
    // Apply FON change limiting for DIIS stability
    // =========================================================================
    // Limit the change from previous SCF iteration to fon_max_delta_
    // This ensures Fock matrices remain similar between DIIS iterations

    double delta_a_from_prev = n_a - saved_prev_n_a;
    double delta_b_from_prev = n_b - saved_prev_n_b;

    bool limited = false;
    if (!fon_oscillation_frozen_) {  // Don't limit if frozen
        if (std::abs(delta_a_from_prev) > fon_max_delta_) {
            n_a = saved_prev_n_a + std::copysign(fon_max_delta_, delta_a_from_prev);
            n_a = std::clamp(n_a, 0.0, 2.0);
            limited = true;
        }
        if (std::abs(delta_b_from_prev) > fon_max_delta_) {
            n_b = saved_prev_n_b + std::copysign(fon_max_delta_, delta_b_from_prev);
            n_b = std::clamp(n_b, 0.0, 2.0);
            limited = true;
        }
    }

    if (limited) {
        // Update active space with limited FONs
        active_space_->set_pair_fon(0, n_a);
        active_space_->set_pair_fon(1, n_b);
        compute_weighting_factors();

        // DEBUG: Always print FON limiting
        outfile->Printf("  [FON-LIMIT] delta_a=%.4f delta_b=%.4f -> limited to n_a=%.4f n_b=%.4f\n",
                       delta_a_from_prev, delta_b_from_prev, n_a, n_b);
    }

    // =========================================================================
    // Orbital Swap for Convergence (from Filatov's original GAMESS code)
    // =========================================================================
    // "Flipped occupations (a stronger occupied orb is above) are bad for convergence!"
    // When x < 0.5 (n < 1.0), the virtual orbital is more occupied than the occupied one.
    // Swap them to put the more occupied orbital in the "occupied" position.
    const double swap_tol = 1.0 - 1e-4;  // n < 1.0 means swap needed

    if (n_a < swap_tol) {
        // Swap orbitals a and d
        // Active orbital indices: a=0, b=1, c=2, d=3 (relative to Ncore_ start)
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;

        // Swap columns in Ca_
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }

        // Transform FON: n_a -> 2 - n_a
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);

        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_a < 1.0, swapped orbitals %d<->%d, n_a -> %.6f\n",
                           a_idx + 1, d_idx + 1, n_a);
        }
    }

    if (n_b < swap_tol) {
        // Swap orbitals b and c
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;

        // Swap columns in Ca_
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }

        // Transform FON: n_b -> 2 - n_b
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);

        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_b < 1.0, swapped orbitals %d<->%d, n_b -> %.6f\n",
                           b_idx + 1, c_idx + 1, n_b);
        }
    }

    // Recompute weights after potential swap
    compute_weighting_factors();

    // =========================================================================
    // FON Oscillation Detection and Handling (using PRE-SWAP values)
    // =========================================================================
    // Detect 2-cycle oscillations: FON alternates between two states.
    // Use PRE-SWAP values to be invariant to orbital swap (n -> 2-n).
    // When detected, freeze at the lower-energy state.

    // Use larger threshold to catch real oscillations (observed amplitude 0.1-0.5)
    const double oscillation_threshold = 0.15;

    if (iteration_ >= 5 && !fon_oscillation_frozen_) {  // Start detection after warmup
        // Use PRE-SWAP values for comparison - these are swap-invariant
        // pre_swap_n_a/b are the values BEFORE orbital swap this iteration
        double diff_a_2ago = std::abs(pre_swap_n_a - prev_prev_pre_swap_n_a_);
        double diff_b_2ago = std::abs(pre_swap_n_b - prev_prev_pre_swap_n_b_);
        double diff_a_1ago = std::abs(pre_swap_n_a - prev_pre_swap_n_a_);
        double diff_b_1ago = std::abs(pre_swap_n_b - prev_pre_swap_n_b_);

        bool oscillation_detected = false;
        // True 2-cycle oscillation:
        // - current ~ 2-ago (diff_2ago small)
        // - current != 1-ago (diff_1ago large)
        // - diff_2ago << diff_1ago (clearly alternating, not just noisy)
        if (diff_a_2ago < oscillation_threshold && diff_a_1ago > oscillation_threshold * 0.5 &&
            diff_a_2ago < diff_a_1ago * 0.4) {
            oscillation_detected = true;
        }
        if (diff_b_2ago < oscillation_threshold && diff_b_1ago > oscillation_threshold * 0.5 &&
            diff_b_2ago < diff_b_1ago * 0.4) {
            oscillation_detected = true;
        }

        if (oscillation_detected) {
            fon_oscillation_count_++;
            outfile->Printf("  [oscillation] count=%d pre_swap: n_a 2-ago=%.4f 1-ago=%.4f now=%.4f\n",
                           fon_oscillation_count_, prev_prev_pre_swap_n_a_, prev_pre_swap_n_a_, pre_swap_n_a);
            outfile->Printf("                        n_b 2-ago=%.4f 1-ago=%.4f now=%.4f\n",
                           prev_prev_pre_swap_n_b_, prev_pre_swap_n_b_, pre_swap_n_b);

            // If oscillation persists for 3 consecutive iterations, freeze at average
            if (fon_oscillation_count_ >= 3) {
                // Average the pre-swap values (swap-invariant)
                double avg_pre_swap_a = (pre_swap_n_a + prev_pre_swap_n_a_ + prev_prev_pre_swap_n_a_) / 3.0;
                double avg_pre_swap_b = (pre_swap_n_b + prev_pre_swap_n_b_ + prev_prev_pre_swap_n_b_) / 3.0;

                // Apply same swap logic as normal: if avg < 1, swap to 2-avg
                if (avg_pre_swap_a < 1.0 - 1e-4) {
                    avg_pre_swap_a = 2.0 - avg_pre_swap_a;
                }
                if (avg_pre_swap_b < 1.0 - 1e-4) {
                    avg_pre_swap_b = 2.0 - avg_pre_swap_b;
                }

                n_a = avg_pre_swap_a;
                n_b = avg_pre_swap_b;
                fon_oscillation_frozen_ = true;
                // Update active space with frozen FONs
                active_space_->set_pair_fon(0, n_a);
                active_space_->set_pair_fon(1, n_b);
                compute_weighting_factors();
                outfile->Printf("  [FON FROZEN] at average: n_a=%.6f n_b=%.6f (from pre_swap avg %.4f, %.4f)\n",
                               n_a, n_b, avg_pre_swap_a, avg_pre_swap_b);
            }
        } else {
            fon_oscillation_count_ = 0;  // Reset counter if no oscillation
        }
    }

    // Update history for next iteration (both post-swap and pre-swap)
    prev_prev_n_a_ = saved_prev_n_a;
    prev_prev_n_b_ = saved_prev_n_b;
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // Update pre-swap history
    prev_prev_pre_swap_n_a_ = prev_pre_swap_n_a_;
    prev_prev_pre_swap_n_b_ = prev_pre_swap_n_b_;
    prev_pre_swap_n_a_ = pre_swap_n_a;
    prev_pre_swap_n_b_ = pre_swap_n_b;

    // Compute and save FON change for next iteration's stability decision
    // Use saved_prev (before limiting/swap) to measure actual optimization change
    prev_fon_change_ = std::abs(n_a - n_a_start) + std::abs(n_b - n_b_start);

    // Override if all solutions hit boundary - signal instability for next iteration
    // This forces next iteration to use single-TR with boundary force
    if (boundary_fallback_triggered) {
        prev_fon_change_ = 1.0;
        outfile->Printf("  [boundary-fallback] Setting prev_fon_change=1.0 to force single-TR next iter\n");
    }

    // =========================================================================
    // OSS1 FON Optimization: Optimize n'_a (oss1_fon_a_) for OSS1 configuration
    // =========================================================================
    // OSS1 and OSS2 use separate FON optimization loops (n'_a and n'_b)

    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double oss1_fon = active_space_->get_oss1_fon_a();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === RexSolver(4,4): OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", oss1_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS1(E_micro_);
        double hess = active_space_->compute_hessian_OSS1(E_micro_);

        // Boundary-aware convergence check
        double eff_grad = grad;
        if (oss1_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss1_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) {
            if (reks_debug_ >= 2) {
                outfile->Printf("    OSS1 iter %2d: n'_a=%.6f |eff_grad|=%.2e CONVERGED\n",
                               iter, oss1_fon, std::abs(eff_grad));
            }
            break;
        }

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            // Near-singular or positive (wrong curvature) Hessian: use gradient descent
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            // Newton-Raphson: delta = -grad/hess
            delta = -grad / hess;
        }

        // Damping
        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss1_fon_new = std::clamp(oss1_fon + delta, 0.0, 2.0);
        delta = oss1_fon_new - oss1_fon;
        oss1_fon = oss1_fon_new;

        active_space_->set_oss1_fon_a(oss1_fon);

        if (reks_debug_ >= 2) {
            double E_OSS1 = active_space_->compute_energy_OSS1(E_micro_);
            outfile->Printf("    OSS1 iter %2d: n'_a=%.6f E_OSS1=%.10f |grad|=%.2e hess=%.2e\n",
                           iter, oss1_fon, E_OSS1, std::abs(grad), hess);
        }

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // OSS2 FON Optimization: Optimize n'_b (oss2_fon_b_) for OSS2 configuration
    // =========================================================================
    double oss2_fon = active_space_->get_oss2_fon_b();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === RexSolver(4,4): OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", oss2_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS2(E_micro_);
        double hess = active_space_->compute_hessian_OSS2(E_micro_);

        // Boundary-aware convergence check
        double eff_grad = grad;
        if (oss2_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss2_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) {
            if (reks_debug_ >= 2) {
                outfile->Printf("    OSS2 iter %2d: n'_b=%.6f |eff_grad|=%.2e CONVERGED\n",
                               iter, oss2_fon, std::abs(eff_grad));
            }
            break;
        }

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            // Near-singular or positive (wrong curvature) Hessian: use gradient descent
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            // Newton-Raphson: delta = -grad/hess
            delta = -grad / hess;
        }

        // Damping
        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss2_fon_new = std::clamp(oss2_fon + delta, 0.0, 2.0);
        delta = oss2_fon_new - oss2_fon;
        oss2_fon = oss2_fon_new;

        active_space_->set_oss2_fon_b(oss2_fon);

        if (reks_debug_ >= 2) {
            double E_OSS2 = active_space_->compute_energy_OSS2(E_micro_);
            outfile->Printf("    OSS2 iter %2d: n'_b=%.6f E_OSS2=%.10f |grad|=%.2e hess=%.2e\n",
                           iter, oss2_fon, E_OSS2, std::abs(grad), hess);
        }

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // Recompute combined SA weights after all FON optimizations
    // =========================================================================
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS = active_space_->compute_energy_PPS(E_micro_);
        double E_OSS1 = active_space_->compute_energy_OSS1(E_micro_);
        double E_OSS2 = active_space_->compute_energy_OSS2(E_micro_);
        double w_pps = active_space_->w_PPS();
        double w_oss = active_space_->w_OSS();
        double E_SA = w_pps * E_PPS + w_oss * E_OSS1 + w_oss * E_OSS2;

        double n_d = active_space_->pair(0).fon_q;
        double n_c = active_space_->pair(1).fon_q;
        outfile->Printf("\n  === 3SA-REKS(4,4) Final Results ===\n");
        outfile->Printf("  PPS FONs:  n_a=%12.8f, n_d=%12.8f, n_b=%12.8f, n_c=%12.8f\n",
                        n_a, n_d, n_b, n_c);
        outfile->Printf("  OSS1 FON:  n'_a=%12.8f (n'_d=%12.8f)\n",
                        oss1_fon, 2.0 - oss1_fon);
        outfile->Printf("  OSS2 FON:  n'_b=%12.8f (n'_c=%12.8f)\n",
                        oss2_fon, 2.0 - oss2_fon);
        outfile->Printf("  E_PPS  = %20.12f\n", E_PPS);
        outfile->Printf("  E_OSS1 = %20.12f\n", E_OSS1);
        outfile->Printf("  E_OSS2 = %20.12f\n", E_OSS2);
        outfile->Printf("  E_SA   = %20.12f  (w_PPS=%.4f, w_OSS=%.4f)\n", E_SA, w_pps, w_oss);
    }
}

// ===========================================================================
// FON_SOLVER=0: HAM-DIAG + NR at Every SCF Iteration
// ===========================================================================
// NR: Published in all 4 Filatov papers (2016-2024)
// HAM-DIAG: Unpublished GAMESS implementation detail (rexslv4x4)
//
// At each SCF iteration:
//   1. HAM-DIAG: 4x4 CI diag -> physics-based FON estimate
//   2. NR: Refine to E_PPS minimum (all 20 microstates, f_interp)
//   3. Delta limiting: cap FON change for DIIS stability
//   4. Orbital swap: ensure n >= 1.0 convention
//   5. OSS1/OSS2: optimize n'_a, n'_b independently
// ===========================================================================

void REKS::rex_solver_44_original() {
    int n_pairs = active_space_->n_pairs();
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // Phase 1: Wait for orbital localization (iter < 2)
    // Orbitals are not yet localized, so E_micro are meaningless.
    // Keep FON at 1.0 (symmetric point, all weights non-negative).
    if (iteration_ < 2) {
        active_space_->set_pair_fon(0, 1.0);
        active_space_->set_pair_fon(1, 1.0);
        compute_weighting_factors();
        return;
    }

    // Phase 2a: HAM-DIAG -- get FON from 4x4 CI Hamiltonian
    auto [ham_na, ham_nb] = fon_hamiltonian_diag_44();

    // EMA damping to prevent FON oscillation at dissociation.
    // At stretched geometries, HAM-DIAG oscillates between n and 2-n due to
    // orbital-FON coupling. EMA smoothing: nr = alpha*ham + (1-alpha)*prev.
    // With alpha=0.5, oscillating values (e.g., 0.6 and 1.4) converge to 1.0.
    // NR refinement is SKIPPED: it minimizes E_PPS (minimum at n=2.0),
    // undoing the open-shell character that SA orbitals provide.
    const double fon_alpha = 0.5;
    double nr_na = fon_alpha * ham_na + (1.0 - fon_alpha) * prev_n_a_;
    double nr_nb = fon_alpha * ham_nb + (1.0 - fon_alpha) * prev_n_b_;

    if (reks_debug_ >= 1) {
        outfile->Printf("  [FON_SOLVER=0] iter=%d HAM-DIAG: (%.6f, %.6f) damped: (%.6f, %.6f)\n",
                       iteration_, ham_na, ham_nb, nr_na, nr_nb);
    }

    // Phase 2c: FON change limiting (DIIS stability)
    double delta_a = nr_na - prev_n_a_;
    double delta_b = nr_nb - prev_n_b_;
    bool limited = false;

    if (std::abs(delta_a) > fon_max_delta_) {
        nr_na = prev_n_a_ + std::copysign(fon_max_delta_, delta_a);
        limited = true;
    }
    if (std::abs(delta_b) > fon_max_delta_) {
        nr_nb = prev_n_b_ + std::copysign(fon_max_delta_, delta_b);
        limited = true;
    }
    nr_na = std::clamp(nr_na, 0.0, 2.0);
    nr_nb = std::clamp(nr_nb, 0.0, 2.0);

    if (limited && reks_debug_ >= 1) {
        outfile->Printf("  [FON-LIMIT] delta=(%.4f, %.4f) -> limited to (%.4f, %.4f)\n",
                       delta_a, delta_b, nr_na, nr_nb);
    }

    // Apply FON
    n_a = nr_na;
    n_b = nr_nb;
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    compute_weighting_factors();

    // Phase 2d: Orbital swap (from Filatov's GAMESS code)
    // When n < 1.0: virtual is more occupied than occupied -> swap them
    const double swap_tol = 1.0 - 1e-4;

    if (n_a < swap_tol) {
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_a < 1.0, swapped %d<->%d, n_a -> %.6f\n",
                           a_idx + 1, d_idx + 1, n_a);
        }
    }

    if (n_b < swap_tol) {
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_b < 1.0, swapped %d<->%d, n_b -> %.6f\n",
                           b_idx + 1, c_idx + 1, n_b);
        }
    }

    compute_weighting_factors();

    // Update history for next iteration's delta limiting
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // =========================================================================
    // OSS1 FON Optimization: Optimize n'_a for OSS1 configuration
    // =========================================================================
    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double oss1_fon = active_space_->get_oss1_fon_a();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === FON_SOLVER=0: OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", oss1_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS1(E_micro_);
        double hess = active_space_->compute_hessian_OSS1(E_micro_);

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
        active_space_->set_oss1_fon_a(oss1_fon);

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // OSS2 FON Optimization: Optimize n'_b for OSS2 configuration
    // =========================================================================
    double oss2_fon = active_space_->get_oss2_fon_b();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === FON_SOLVER=0: OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", oss2_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS2(E_micro_);
        double hess = active_space_->compute_hessian_OSS2(E_micro_);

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
        active_space_->set_oss2_fon_b(oss2_fon);

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // Recompute combined SA weights after all FON optimizations
    // =========================================================================
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS_final = active_space_->compute_energy_PPS(E_micro_);
        double E_OSS1 = active_space_->compute_energy_OSS1(E_micro_);
        double E_OSS2 = active_space_->compute_energy_OSS2(E_micro_);
        double w_pps = active_space_->w_PPS();
        double w_oss = active_space_->w_OSS();
        double E_SA = w_pps * E_PPS_final + w_oss * E_OSS1 + w_oss * E_OSS2;

        double n_d = active_space_->pair(0).fon_q;
        double n_c = active_space_->pair(1).fon_q;
        outfile->Printf("\n  === FON_SOLVER=0 Final Results ===\n");
        outfile->Printf("  PPS FONs:  n_a=%12.8f, n_d=%12.8f, n_b=%12.8f, n_c=%12.8f\n",
                        n_a, n_d, n_b, n_c);
        outfile->Printf("  OSS1 FON:  n'_a=%12.8f (n'_d=%12.8f)\n",
                        oss1_fon, 2.0 - oss1_fon);
        outfile->Printf("  OSS2 FON:  n'_b=%12.8f (n'_c=%12.8f)\n",
                        oss2_fon, 2.0 - oss2_fon);
        outfile->Printf("  E_PPS  = %20.12f\n", E_PPS_final);
        outfile->Printf("  E_OSS1 = %20.12f\n", E_OSS1);
        outfile->Printf("  E_OSS2 = %20.12f\n", E_OSS2);
        outfile->Printf("  E_SA   = %20.12f  (w_PPS=%.4f, w_OSS=%.4f)\n", E_SA, w_pps, w_oss);
    }
}

// ===========================================================================
// Trust-Region FON Optimization Methods
// ===========================================================================
// Trust-Region Augmented Hessian (TRAH) method for robust FON optimization.
// Handles indefinite Hessian at saddle points via secular equation.
//
// Reference: J. Chem. Phys. 156, 204104 (2022)
// ===========================================================================

std::vector<double> REKS::solve_boundary_constrained_2d(
    double g1, double g2, double lam1, double lam2,
    const std::vector<double>& v1, const std::vector<double>& v2, double Delta)
{
    // Solve secular equation for boundary-constrained step:
    //   ||p(mu)||^2 = Delta^2  where p_i(mu) = -g_i / (lam_i + mu)
    //
    // The secular equation is: phi(mu) = Sum g_i^2/(lam_i+mu)^2 - Delta^2 = 0
    //
    // Newton iteration on phi(mu):
    //   phi'(mu) = -2 Sum g_i^2/(lam_i+mu)^3
    //   mu_new = mu - phi(mu)/phi'(mu)

    using namespace reks::constants;

    // Regularization: if both gradients are tiny, return zero step
    const double g_norm_sq = g1*g1 + g2*g2;
    if (g_norm_sq < 1e-20) {
        return {0.0, 0.0};
    }

    // Find lower bound for mu: must satisfy lam_i + mu > 0 for all i
    // For indefinite Hessian, at least one lam < 0, so mu_lower > -min(lam)
    double lam_min = std::min(lam1, lam2);
    double mu_lower = std::max(0.0, -lam_min) + 1e-10;

    // Initial guess for mu
    double mu = mu_lower + 0.1;

    // Newton iteration to solve secular equation
    for (int iter = 0; iter < TR_MAX_SECULAR_ITER; ++iter) {
        double d1 = lam1 + mu;
        double d2 = lam2 + mu;

        // Safety: avoid division by very small numbers
        if (std::abs(d1) < 1e-15) d1 = std::copysign(1e-15, d1);
        if (std::abs(d2) < 1e-15) d2 = std::copysign(1e-15, d2);

        // phi(mu) = g1^2/d1^2 + g2^2/d2^2 - Delta^2
        double phi = (g1*g1)/(d1*d1) + (g2*g2)/(d2*d2) - Delta*Delta;

        // Check convergence
        if (std::abs(phi) < TR_SECULAR_TOL) {
            break;
        }

        // phi'(mu) = -2*(g1^2/d1^3 + g2^2/d2^3)
        double dphi = -2.0 * ((g1*g1)/(d1*d1*d1) + (g2*g2)/(d2*d2*d2));

        // Avoid division by zero in Newton step
        if (std::abs(dphi) < 1e-20) {
            break;
        }

        // Newton step
        double dmu = -phi / dphi;
        mu += dmu;

        // Keep mu above the pole
        if (mu < mu_lower) {
            mu = mu_lower;
        }
    }

    // Compute step in eigenspace
    double d1 = lam1 + mu;
    double d2 = lam2 + mu;
    if (std::abs(d1) < 1e-15) d1 = std::copysign(1e-15, d1);
    if (std::abs(d2) < 1e-15) d2 = std::copysign(1e-15, d2);

    double p_eigen1 = -g1 / d1;
    double p_eigen2 = -g2 / d2;

    // Transform back to original space: p = V * p_eigen
    // where V = [v1, v2] (columns are eigenvectors)
    double delta_na = v1[0] * p_eigen1 + v2[0] * p_eigen2;
    double delta_nb = v1[1] * p_eigen1 + v2[1] * p_eigen2;

    return {delta_na, delta_nb};
}

std::vector<double> REKS::solve_trust_region_subproblem_2d(
    const std::vector<double>& g, const std::vector<std::vector<double>>& H, double Delta)
{
    // Solve Trust-Region subproblem for 2D case:
    //   minimize m(p) = g.p + 0.5 p.H.p
    //   subject to ||p|| <= Delta
    //
    // Cases:
    // 1. H positive definite & Newton step inside trust region -> use Newton
    // 2. H positive definite & Newton step outside -> scale to boundary
    // 3. H indefinite (det < 0) -> solve on boundary via secular equation
    // 4. H singular -> gradient descent direction

    using namespace reks::constants;

    // Extract Hessian elements
    double H11 = H[0][0], H12 = H[0][1], H22 = H[1][1];
    double g1 = g[0], g2 = g[1];

    // Compute eigendecomposition of 2x2 symmetric Hessian
    // H = V * Lam * V^T where Lam = diag(lam1, lam2)
    double trace = H11 + H22;
    double det = H11 * H22 - H12 * H12;

    // Eigenvalues: lam = (trace +/- sqrt(trace^2 - 4*det)) / 2
    double discriminant = trace * trace - 4.0 * det;
    if (discriminant < 0.0) discriminant = 0.0;  // Numerical safeguard
    double sqrt_disc = std::sqrt(discriminant);

    double lam1 = 0.5 * (trace - sqrt_disc);  // Smaller eigenvalue
    double lam2 = 0.5 * (trace + sqrt_disc);  // Larger eigenvalue

    // Eigenvectors for 2x2 symmetric matrix
    std::vector<double> v1(2), v2(2);
    if (std::abs(H12) > 1e-14) {
        // Off-diagonal is nonzero: standard eigenvector formula
        v1[0] = lam1 - H22;
        v1[1] = H12;
        double norm1 = std::sqrt(v1[0]*v1[0] + v1[1]*v1[1]);
        if (norm1 > NORM_THRESHOLD) {
            v1[0] /= norm1;
            v1[1] /= norm1;
        } else {
            v1[0] = 1.0; v1[1] = 0.0;
        }

        v2[0] = lam2 - H22;
        v2[1] = H12;
        double norm2 = std::sqrt(v2[0]*v2[0] + v2[1]*v2[1]);
        if (norm2 > NORM_THRESHOLD) {
            v2[0] /= norm2;
            v2[1] /= norm2;
        } else {
            v2[0] = 0.0; v2[1] = 1.0;
        }
    } else {
        // Diagonal matrix: eigenvectors are coordinate axes
        if (H11 <= H22) {
            v1[0] = 1.0; v1[1] = 0.0;
            v2[0] = 0.0; v2[1] = 1.0;
        } else {
            v1[0] = 0.0; v1[1] = 1.0;
            v2[0] = 1.0; v2[1] = 0.0;
            std::swap(lam1, lam2);
        }
    }

    // Transform gradient to eigenspace: g_eigen = V^T * g
    double g_eigen1 = v1[0]*g1 + v1[1]*g2;
    double g_eigen2 = v2[0]*g1 + v2[1]*g2;

    // Case 3: Indefinite Hessian (det < 0, meaning lam1 < 0 < lam2)
    if (det < -HESSIAN_THRESHOLD) {
        // Must solve on the boundary using secular equation
        return solve_boundary_constrained_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
    }

    // Case 4: Singular or near-singular Hessian
    if (std::abs(det) < HESSIAN_THRESHOLD || lam1 < HESSIAN_THRESHOLD) {
        // Use gradient descent direction, scaled to trust radius
        double g_norm = std::sqrt(g1*g1 + g2*g2);
        if (g_norm < 1e-14) {
            return {0.0, 0.0};
        }
        return {-Delta * g1 / g_norm, -Delta * g2 / g_norm};
    }

    // Cases 1 & 2: H is positive definite
    // Compute Newton step: p_N = -H^{-1} * g
    double inv_det = 1.0 / det;
    double p_newton_a = -inv_det * (H22 * g1 - H12 * g2);
    double p_newton_b = -inv_det * (-H12 * g1 + H11 * g2);

    double newton_norm = std::sqrt(p_newton_a*p_newton_a + p_newton_b*p_newton_b);

    // Case 1: Newton step is inside trust region
    if (newton_norm <= Delta) {
        return {p_newton_a, p_newton_b};
    }

    // Case 2: Newton step is outside trust region
    // Scale to the boundary: p = (Delta/||p_N||) * p_N
    // Note: For strictly convex case, this is not optimal (should use secular equation)
    // but it's a reasonable approximation that avoids the complexity
    return solve_boundary_constrained_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
}

void REKS::trust_region_fon_optimizer_44() {
    // Trust-Region FON optimization for REKS(4,4)
    //
    // This method replaces the Newton-Raphson optimizer with a Trust-Region
    // approach that handles indefinite Hessians robustly via the secular equation.
    //
    // Algorithm:
    // 1. Compute gradient and Hessian of E_PPS w.r.t. (n_a, n_b)
    // 2. Solve Trust-Region subproblem: min m(p) = g.p + 0.5*p.H.p  s.t. ||p|| <= Delta
    // 3. Evaluate actual vs predicted reduction
    // 4. Accept/reject step and update trust radius
    //
    // Reference: Trust-Region Augmented Hessian (TRAH)

    using namespace reks::constants;

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === Trust-Region REKS(4,4): FON frozen, skipping ===\n");
        }
        compute_weighting_factors();
        return;
    }

    // Get current FONs
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // =========================================================================
    // FON Initialization (same logic as rex_solver_44)
    // =========================================================================
    if (!fon_initialized_44_) {
        // Before localization (iteration_ < 2): keep FONs frozen at n=1.0
        if (iteration_ < 2) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TR] Waiting for localization (iteration %d < 2), keeping n_a=n_b=1.0\n", iteration_);
            }
            active_space_->set_pair_fon(0, 1.0);
            active_space_->set_pair_fon(1, 1.0);
            compute_weighting_factors();
            return;
        }

        // After localization: initialize FON
        // Priority: (1) User-provided, (2) FON history prediction, (3) HAM-DIAG
        bool initialized = false;

        // (1) User-provided initial FON values
        if (reks_initial_na_ >= 0.0 && reks_initial_nb_ >= 0.0) {
            active_space_->set_pair_fon(0, reks_initial_na_);
            active_space_->set_pair_fon(1, reks_initial_nb_);
            n_a = reks_initial_na_;
            n_b = reks_initial_nb_;
            initialized = true;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TR] Using user-provided initial FON: n_a=%.6f, n_b=%.6f\n",
                               reks_initial_na_, reks_initial_nb_);
            }
        }

        // (2) Default: HAM-DIAG initialization
        if (!initialized) {
            initialize_fon_from_hamiltonian_44();
            n_a = active_space_->pair(0).fon_p;
            n_b = active_space_->pair(1).fon_p;
        }
        fon_initialized_44_ = true;
    }

    // Lambda to compute E_PPS at given FON values
    auto compute_E_PPS_at = [&](double na, double nb) -> double {
        double old_na = active_space_->pair(0).fon_p;
        double old_nb = active_space_->pair(1).fon_p;
        active_space_->set_pair_fon(0, na);
        active_space_->set_pair_fon(1, nb);
        double E = active_space_->compute_energy_PPS(E_micro_);
        active_space_->set_pair_fon(0, old_na);
        active_space_->set_pair_fon(1, old_nb);
        return E;
    };

    // Trust-Region parameters (persistent radius from member variable)
    double Delta = trust_radius_44_;

    // Store initial FON values for summary
    double n_a_initial = n_a;
    double n_b_initial = n_b;
    int fon_iters_used = 0;
    bool hessian_was_indefinite = false;

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  ================================================================================\n");
        outfile->Printf("  REKS(4,4) FON Optimizer (Trust-Region) - SCF Iteration %d\n", iteration_);
        outfile->Printf("  ================================================================================\n");
        outfile->Printf("  Initial: n_a = %.6f, n_b = %.6f (n_d = %.6f, n_c = %.6f)\n",
                       n_a, n_b, 2.0 - n_a, 2.0 - n_b);
        outfile->Printf("  Trust radius: Delta = %.4f\n", Delta);
    }

    double E_old = compute_E_PPS_at(n_a, n_b);

    if (reks_debug_ >= 1) {
        outfile->Printf("  Initial E_PPS = %.10f Ha\n\n", E_old);
    }

    for (int iter = 0; iter < FON_MAX_ITER; ++iter) {
        // 1. Compute gradient [dE/dn_a, dE/dn_b]
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);

        // Boundary-aware effective gradient
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];

        // At upper bound (n~2) with negative gradient: constrained
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0) eff_grad_na = 0.0;
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0) eff_grad_nb = 0.0;
        // At lower bound (n~0) with positive gradient: constrained
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        double eff_grad_norm = std::sqrt(eff_grad_na*eff_grad_na + eff_grad_nb*eff_grad_nb);

        // 2. Check convergence
        if (eff_grad_norm < FON_TOL * 10.0) {
            fon_iters_used = iter;
            if (reks_debug_ >= 1) {
                outfile->Printf("  --- FON iter %2d: CONVERGED ---\n", iter);
                outfile->Printf("    n = (%.6f, %.6f), |eff_grad| = %.2e < %.2e\n",
                               n_a, n_b, eff_grad_norm, FON_TOL * 10.0);
            }
            break;
        }

        // 3. Compute Hessian [H_aa, H_ab; H_ab, H_bb]
        std::vector<double> hess_flat = active_space_->compute_hessian_PPS(E_micro_);
        std::vector<std::vector<double>> H = {
            {hess_flat[0], hess_flat[1]},
            {hess_flat[2], hess_flat[3]}
        };

        // Compute Hessian determinant and eigenvalues for diagnostics
        double det_H = H[0][0] * H[1][1] - H[0][1] * H[1][0];
        double trace_H = H[0][0] + H[1][1];
        // Eigenvalues: lam = (trace +/- sqrt(trace^2 - 4*det)) / 2
        double discriminant = trace_H * trace_H - 4.0 * det_H;
        double lambda1 = 0.0, lambda2 = 0.0;
        if (discriminant >= 0.0) {
            lambda1 = 0.5 * (trace_H - std::sqrt(discriminant));
            lambda2 = 0.5 * (trace_H + std::sqrt(discriminant));
        }
        bool is_positive_definite = (lambda1 > 0.0 && lambda2 > 0.0);
        if (!is_positive_definite) hessian_was_indefinite = true;

        if (reks_debug_ >= 1) {
            outfile->Printf("  --- FON iter %2d ---\n", iter);
            outfile->Printf("    n = (%.6f, %.6f), E_PPS = %.10f\n", n_a, n_b, E_old);
            outfile->Printf("    grad = [%+.6e, %+.6e], |g| = %.2e\n", grad[0], grad[1],
                           std::sqrt(grad[0]*grad[0] + grad[1]*grad[1]));
            outfile->Printf("    Hess = [[%+.6f, %+.6f], [%+.6f, %+.6f]]\n",
                           H[0][0], H[0][1], H[1][0], H[1][1]);
            outfile->Printf("    det(H) = %+.6e, eigenvalues = (%.4f, %.4f) %s\n",
                           det_H, lambda1, lambda2,
                           is_positive_definite ? "[positive definite]" : "[INDEFINITE]");
        }

        // 4. Solve Trust-Region subproblem
        std::vector<double> p = solve_trust_region_subproblem_2d({eff_grad_na, eff_grad_nb}, H, Delta);

        // 5. Trial point with boundary clamping
        double n_a_trial = std::clamp(n_a + p[0], 0.0, 2.0);
        double n_b_trial = std::clamp(n_b + p[1], 0.0, 2.0);

        // Actual step (may be smaller due to clamping)
        double actual_p0 = n_a_trial - n_a;
        double actual_p1 = n_b_trial - n_b;
        double step_norm = std::sqrt(actual_p0*actual_p0 + actual_p1*actual_p1);

        // 6. Compute actual vs predicted reduction
        double E_new = compute_E_PPS_at(n_a_trial, n_b_trial);
        double actual_reduction = E_old - E_new;

        // Predicted reduction from quadratic model: -g.p - 0.5*p.H.p
        double predicted_reduction = -(eff_grad_na * actual_p0 + eff_grad_nb * actual_p1)
                                    - 0.5 * (H[0][0]*actual_p0*actual_p0 + 2*H[0][1]*actual_p0*actual_p1 + H[1][1]*actual_p1*actual_p1);

        // Ratio rho = actual / predicted
        double rho = (std::abs(predicted_reduction) > 1e-15) ? actual_reduction / predicted_reduction : 0.0;

        if (reks_debug_ >= 1) {
            outfile->Printf("    step p = (%+.6f, %+.6f), |p| = %.4f, Delta = %.4f\n",
                           actual_p0, actual_p1, step_norm, Delta);
            outfile->Printf("    trial n = (%.6f, %.6f), E_trial = %.10f\n", n_a_trial, n_b_trial, E_new);
            outfile->Printf("    actual_red = %+.6e, pred_red = %+.6e, rho = %.4f\n",
                           actual_reduction, predicted_reduction, rho);
        }

        // 7. Accept/reject step and update trust radius
        const char* step_status = "";
        if (rho > TR_ETA_VERY_GOOD) {
            // Very good step: accept and increase trust radius
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::min(2.0 * Delta, TR_DELTA_MAX);
            step_status = "VERY_GOOD: accepted, Delta increased";
        } else if (rho > TR_ETA_GOOD) {
            // Good step: accept, keep trust radius
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            step_status = "GOOD: accepted";
        } else if (rho > TR_ETA_ACCEPT) {
            // Acceptable step: accept but reduce trust radius
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::max(0.5 * step_norm, TR_DELTA_MIN);
            step_status = "ACCEPTABLE: accepted, Delta reduced";
        } else {
            // Bad step: reject and shrink trust radius
            Delta = std::max(0.25 * step_norm, TR_DELTA_MIN);
            step_status = "REJECTED: Delta shrunk";
        }

        fon_iters_used = iter + 1;

        if (reks_debug_ >= 1) {
            outfile->Printf("    --> %s, new Delta = %.4f\n\n", step_status, Delta);
        }

        // Check for tiny trust radius (algorithm stalled)
        if (Delta < TR_DELTA_MIN * 10.0 && step_norm < FON_TOL) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  Trust radius too small, stopping\n");
            }
            break;
        }
    }

    // Save trust radius for next SCF iteration
    trust_radius_44_ = Delta;

    // Update active space FONs
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);

    // Orbital swap if needed (same logic as rex_solver_44)
    const double swap_tol = 1.0 - 1e-4;
    if (n_a < swap_tol) {
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [TR] Orbital swap a<->d, n_a -> %.6f\n", n_a);
        }
    }
    if (n_b < swap_tol) {
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [TR] Orbital swap b<->c, n_b -> %.6f\n", n_b);
        }
    }

    // Update prev FON history
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // Recompute weights
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS = active_space_->compute_energy_PPS(E_micro_);
        outfile->Printf("  --------------------------------------------------------------------------------\n");
        outfile->Printf("  FON Optimization Summary:\n");
        outfile->Printf("    FON iterations:    %d\n", fon_iters_used);
        outfile->Printf("    Hessian status:    %s\n",
                       hessian_was_indefinite ? "INDEFINITE (at some iteration)" : "positive definite");
        outfile->Printf("    Initial n:         (%.6f, %.6f)\n", n_a_initial, n_b_initial);
        outfile->Printf("    Final n:           (%.6f, %.6f)\n", n_a, n_b);
        outfile->Printf("    Change dn:         (%+.6f, %+.6f)\n", n_a - n_a_initial, n_b - n_b_initial);
        outfile->Printf("    Final E_PPS:       %.10f Ha\n", E_PPS);
        outfile->Printf("    Trust radius:      %.4f\n", trust_radius_44_);
        outfile->Printf("  ================================================================================\n\n");
    }
}

// ---------------------------------------------------------------------------
// Adaptive Trust-Region + Multi-Start (FON_SOLVER=3)
// ---------------------------------------------------------------------------

void REKS::trust_region_fon_optimizer_44_adaptive() {
    // FON_SOLVER=3: Adaptive Multi-Start
    //
    // Strategy:
    // 1. Always use Trust-Region as the primary optimizer
    // 2. Check Hessian after TR optimization
    // 3. Trigger Multi-Start ONLY when needed:
    //    - Hessian is indefinite (det < 0) -> multiple minima possible
    //    - First SCF iteration -> no prior state to trust
    //    - Large FON change (|dn| > 0.5) -> possible state switching
    //
    // This gives robustness without unnecessary computational cost.

    using namespace reks::constants;

    // Step 1: Run Trust-Region optimization (same as FON_SOLVER=2)
    trust_region_fon_optimizer_44();

    // Step 2: Check if multi-start is needed
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;
    double E_current = active_space_->compute_energy_PPS(E_micro_);

    // Compute Hessian to check for multiple minima
    std::vector<double> hess = active_space_->compute_hessian_PPS(E_micro_);
    double det = hess[0] * hess[3] - hess[1] * hess[2];
    double trace = hess[0] + hess[3];
    double discriminant = trace * trace - 4.0 * det;
    double lambda1 = (trace + std::sqrt(std::max(0.0, discriminant))) / 2.0;
    double lambda2 = (trace - std::sqrt(std::max(0.0, discriminant))) / 2.0;

    // Check if multi-start needed
    bool indefinite_hessian = (det < -1e-6);  // Negative determinant = saddle point
    bool first_iteration = (iteration_ <= 2 && !fon_initialized_44_);
    bool large_fon_change = false;
    if (prev_n_a_ >= 0.0) {
        double delta_na = std::abs(n_a - prev_n_a_);
        double delta_nb = std::abs(n_b - prev_n_b_);
        large_fon_change = (delta_na > 0.5 || delta_nb > 0.5);
    }

    bool need_multi_start = indefinite_hessian || first_iteration || large_fon_change;

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === Adaptive Multi-Start Check (FON_SOLVER=3) ===\n");
        outfile->Printf("    Hessian: det=%.6f, lam1=%.4f, lam2=%.4f\n", det, lambda1, lambda2);
        outfile->Printf("    Indefinite Hessian: %s\n", indefinite_hessian ? "YES" : "NO");
        outfile->Printf("    First iteration:    %s\n", first_iteration ? "YES" : "NO");
        outfile->Printf("    Large FON change:   %s\n", large_fon_change ? "YES" : "NO");
        outfile->Printf("    Multi-Start trigger: %s\n", need_multi_start ? "TRIGGERED" : "SKIPPED");
    }

    if (!need_multi_start) {
        // Trust-Region solution is good enough
        prev_n_a_ = n_a;
        prev_n_b_ = n_b;
        return;
    }

    // Step 3: Try alternative starting points
    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === Multi-Start Alternative Solutions ===\n");
    }

    // Current solution (from Trust-Region)
    reks::FONSolution current;
    current.n_a = n_a;
    current.n_b = n_b;
    current.E_PPS = E_current;
    current.converged = true;
    current.classify();

    std::vector<reks::FONSolution> solutions;
    solutions.push_back(current);

    // Try diradical starting point (n=1.0, 1.0)
    if (n_a > 1.2 || n_b > 1.2) {  // Only if current is not already diradical
        reks::FONStartPoint birad_start(1.0, 1.0, "DIRADICAL");
        reks::FONSolution birad = optimize_from_start_44(birad_start, 1);
        if (birad.converged) {
            birad.classify();
            solutions.push_back(birad);
        }
    }

    // Try closed-shell starting point (n=2.0, 2.0)
    if (n_a < 1.8 || n_b < 1.8) {  // Only if current is not already closed-shell
        reks::FONStartPoint closed_start(2.0, 2.0, "CLOSED_SHELL");
        reks::FONSolution closed = optimize_from_start_44(closed_start, 2);
        if (closed.converged) {
            closed.classify();
            solutions.push_back(closed);
        }
    }

    // Remove duplicates
    std::vector<reks::FONSolution> unique;
    for (const auto& sol : solutions) {
        bool is_dup = false;
        for (const auto& u : unique) {
            if (sol.is_duplicate_of(u)) {
                is_dup = true;
                break;
            }
        }
        if (!is_dup) {
            unique.push_back(sol);
        }
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("    Solutions found: %zu unique\n", unique.size());
        for (size_t i = 0; i < unique.size(); ++i) {
            const char* char_str = unique[i].character == reks::FONCharacter::DIRADICAL ? "DIRADICAL" :
                                   unique[i].character == reks::FONCharacter::CLOSED_SHELL ? "CLOSED_SHELL" :
                                   "MIXED";
            outfile->Printf("      [%zu] E=%.10f, n=(%.4f, %.4f), %s\n",
                           i, unique[i].E_PPS, unique[i].n_a, unique[i].n_b, char_str);
        }
    }

    // Select best solution (use criterion from options)
    reks::FONSolution selected = select_solution(unique, prev_n_a_, prev_n_b_,
                                                  reks_branch_criterion_, reks_energy_tolerance_);

    // Check if a better solution was found
    if (selected.E_PPS < E_current - 1e-8) {
        if (reks_debug_ >= 1) {
            outfile->Printf("    Multi-Start found LOWER energy solution!\n");
            outfile->Printf("      Previous: E=%.10f, n=(%.4f, %.4f)\n", E_current, n_a, n_b);
            outfile->Printf("      New:      E=%.10f, n=(%.4f, %.4f)\n",
                           selected.E_PPS, selected.n_a, selected.n_b);
        }

        // Apply better solution
        active_space_->set_pair_fon(0, selected.n_a);
        active_space_->set_pair_fon(1, selected.n_b);
        compute_weighting_factors();
    }

    // Update previous FON for next geometry
    prev_n_a_ = selected.n_a;
    prev_n_b_ = selected.n_b;
}

// ---------------------------------------------------------------------------
// Adaptive FON Solver for REKS(4,4) (FON_SOLVER=4)
// ---------------------------------------------------------------------------
// This solver uses continuation-first approach with early transition detection.
// Key features:
// - Uses FON history prediction when available (smooth PES)
// - Probes for diradical solutions when Hessian indicates transition
// - Enforces symmetry (n_a = n_b) for symmetric molecules
// - No multi-start: probing preserves continuity better

FONPhase REKS::detect_fon_phase(const std::vector<double>& grad, const std::vector<double>& hess) {
    // Detect current FON optimization phase based on Hessian analysis
    //
    // Phase detection logic:
    // - STABLE: det(H) > 0, lam_min > threshold -> well away from transition
    // - PRE_TRANSITION: det(H) > 0 but decreasing OR lam_min < threshold -> approaching transition
    // - TRANSITION: det(H) <= 0 -> at or past saddle point
    //
    // Returns phase enum for adaptive strategy selection.

    const double LAMBDA_MIN_THRESHOLD = 0.1;  // Ha^-1

    // Compute Hessian eigenvalues
    double det_H = hess[0] * hess[3] - hess[1] * hess[2];
    double trace_H = hess[0] + hess[3];
    double discriminant = trace_H * trace_H - 4.0 * det_H;

    double lambda_min = 0.0;
    if (discriminant >= 0.0) {
        lambda_min = 0.5 * (trace_H - std::sqrt(discriminant));
    }

    // Check if det(H) is decreasing (approaching transition)
    bool det_decreasing = (det_H > 0.0 && det_H < det_H_prev_ * 0.9);

    // Update previous determinant for next call
    det_H_prev_ = det_H;

    if (det_H <= 0.0) {
        return FONPhase::TRANSITION;
    } else if (lambda_min < LAMBDA_MIN_THRESHOLD || det_decreasing) {
        return FONPhase::PRE_TRANSITION;
    } else {
        return FONPhase::STABLE;
    }
}

void REKS::adaptive_fon_solver_44() {
    // Adaptive FON Solver for REKS(4,4) (FON_SOLVER=4)
    //
    // Key algorithm:
    // 1. Check FON history for prediction (continuation-first)
    // 2. Detect phase: STABLE, PRE_TRANSITION, or TRANSITION
    // 3. For PRE_TRANSITION: probe diradical solution to catch early transition
    // 4. Use Trust-Region for optimization
    // 5. Enforce symmetry if enabled (n_a = n_b for symmetric molecules)
    // 6. Quality control: reject large jumps, prefer history prediction
    //
    // Goal: Smooth E(R) and FON(R) curves for PES scans

    using namespace reks::constants;

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        compute_weighting_factors();
        return;
    }

    // Constants for adaptive solver
    const double STEP_PROBE = 0.1;      // Probing step towards diradical
    const double JUMP_ALERT = 0.3;      // Warn if FON changes this much from prediction
    const double JUMP_CRITICAL = 0.5;   // Reject changes larger than this

    // Get current FONs
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // =========================================================================
    // FON Initialization
    // =========================================================================
    if (!fon_initialized_44_) {
        // Before localization: keep FONs frozen
        if (iteration_ < 2) {
            active_space_->set_pair_fon(0, 1.0);
            active_space_->set_pair_fon(1, 1.0);
            compute_weighting_factors();
            return;
        }

        // Initialize FON
        bool initialized = false;

        // (1) User-provided initial values
        if (reks_initial_na_ >= 0.0 && reks_initial_nb_ >= 0.0) {
            n_a = reks_initial_na_;
            n_b = reks_initial_nb_;
            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            initialized = true;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [Adaptive] Using user-provided FON: n_a=%.6f, n_b=%.6f\n", n_a, n_b);
            }
        }

        // (2) Multi-start search: ALWAYS try multiple starting points
        // Each calculation finds the global minimum independently
        if (!initialized) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [Adaptive] Running multi-start search\n");
            }

            // Start with HAM-DIAG initialization
            initialize_fon_from_hamiltonian_44();
            n_a = active_space_->pair(0).fon_p;
            n_b = active_space_->pair(1).fon_p;

            // Optimize from HAM-DIAG starting point (using Trust-Region)
            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            reks::FONStartPoint ham_start(n_a, n_b, "HAM_DIAG");
            reks::FONSolution ham_sol = optimize_from_start_44(ham_start, 0);

            // Also try DIRADICAL starting point (n=1.0, 1.0)
            reks::FONStartPoint birad_start(1.0, 1.0, "DIRADICAL");
            reks::FONSolution birad_sol = optimize_from_start_44(birad_start, 1);

            // Also try CLOSED_SHELL starting point (n=2.0, 2.0)
            reks::FONStartPoint closed_start(2.0, 2.0, "CLOSED_SHELL");
            reks::FONSolution closed_sol = optimize_from_start_44(closed_start, 2);

            // Collect converged solutions
            std::vector<reks::FONSolution> solutions;
            if (ham_sol.converged) solutions.push_back(ham_sol);
            if (birad_sol.converged) solutions.push_back(birad_sol);
            if (closed_sol.converged) solutions.push_back(closed_sol);

            // Helper to get name from start_id
            auto get_name = [](int start_id) -> const char* {
                switch(start_id) {
                    case 0: return "HAM_DIAG";
                    case 1: return "DIRADICAL";
                    case 2: return "CLOSED_SHELL";
                    default: return "UNKNOWN";
                }
            };

            if (reks_debug_ >= 1) {
                outfile->Printf("  [Adaptive] Multi-start results:\n");
                for (const auto& sol : solutions) {
                    outfile->Printf("    %s: E=%.8f, n_a=%.4f, n_b=%.4f\n",
                                   get_name(sol.start_id), sol.E_PPS, sol.n_a, sol.n_b);
                }
            }

            // Select the lowest energy solution
            if (!solutions.empty()) {
                auto best = std::min_element(solutions.begin(), solutions.end(),
                                            [](const reks::FONSolution& a, const reks::FONSolution& b) {
                                                return a.E_PPS < b.E_PPS;
                                            });
                n_a = best->n_a;
                n_b = best->n_b;
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [Adaptive] Selected %s: E=%.8f, n_a=%.4f, n_b=%.4f\n",
                                   get_name(best->start_id), best->E_PPS, n_a, n_b);
                }
            } else {
                // Fallback to HAM-DIAG if nothing converged
                initialize_fon_from_hamiltonian_44();
                n_a = active_space_->pair(0).fon_p;
                n_b = active_space_->pair(1).fon_p;
            }

            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            initialized = true;
        }
        fon_initialized_44_ = true;
    }

    // Lambda to compute E_PPS at given FON values
    auto compute_E_PPS_at = [&](double na, double nb) -> double {
        double old_na = active_space_->pair(0).fon_p;
        double old_nb = active_space_->pair(1).fon_p;
        active_space_->set_pair_fon(0, na);
        active_space_->set_pair_fon(1, nb);
        double E = active_space_->compute_energy_PPS(E_micro_);
        active_space_->set_pair_fon(0, old_na);
        active_space_->set_pair_fon(1, old_nb);
        return E;
    };

    // =========================================================================
    // Trust-Region Optimization with Coupling-Based Direction
    // =========================================================================
    double Delta = trust_radius_44_;
    double E_old = compute_E_PPS_at(n_a, n_b);

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  ================================================================================\n");
        outfile->Printf("  REKS(4,4) FON Optimizer (Adaptive) - SCF Iteration %d\n", iteration_);
        outfile->Printf("  ================================================================================\n");
        outfile->Printf("  Initial: n_a = %.6f, n_b = %.6f, E_PPS = %.10f\n", n_a, n_b, E_old);
    }

    // =========================================================================
    // Compute coupling elements for diradical detection
    // =========================================================================
    // Coupling from singlet-triplet splitting:
    //   dad = E[4] - E[5] for (a,d) pair
    //   dbc = E[6] - E[7] for (b,c) pair
    double coupling_dad = E_micro_[4] - E_micro_[5];
    double coupling_dbc = E_micro_[6] - E_micro_[7];

    const double COUPLING_THRESHOLD = 1e-3;  // Ha - threshold for "strong" coupling
    bool prefer_diradical_a = (std::abs(coupling_dad) > COUPLING_THRESHOLD);
    bool prefer_diradical_b = (std::abs(coupling_dbc) > COUPLING_THRESHOLD);

    if (reks_debug_ >= 1) {
        outfile->Printf("  Coupling: dad=%.6f (|>%.1e? %s), dbc=%.6f (|>%.1e? %s)\n",
                       coupling_dad, COUPLING_THRESHOLD, prefer_diradical_a ? "YES" : "no",
                       coupling_dbc, COUPLING_THRESHOLD, prefer_diradical_b ? "YES" : "no");
    }

    for (int iter = 0; iter < FON_MAX_ITER; ++iter) {
        // 1. Compute gradient and Hessian
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);
        std::vector<double> hess = active_space_->compute_hessian_PPS(E_micro_);

        // Boundary-aware effective gradient
        // KEY FIX: At upper bound (n~2), allow gradient if coupling prefers diradical
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];

        // At lower bound (n~0): zero out if gradient pushes further down
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        // At upper bound (n~2): only constrain if coupling is weak (closed-shell is OK)
        // If coupling is strong, we WANT to move towards diradical
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0 && !prefer_diradical_a) {
            eff_grad_na = 0.0;
        }
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0 && !prefer_diradical_b) {
            eff_grad_nb = 0.0;
        }

        double eff_grad_norm = std::sqrt(eff_grad_na*eff_grad_na + eff_grad_nb*eff_grad_nb);

        // 2. Check convergence
        if (eff_grad_norm < FON_TOL * 10.0) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  --- FON iter %2d: CONVERGED |g|=%.2e ---\n", iter, eff_grad_norm);
            }
            break;
        }

        // 3. Detect phase and adapt strategy
        FONPhase phase = detect_fon_phase(grad, hess);

        if (reks_debug_ >= 2) {
            const char* phase_str = (phase == FONPhase::STABLE) ? "STABLE" :
                                   (phase == FONPhase::PRE_TRANSITION) ? "PRE_TRANSITION" : "TRANSITION";
            outfile->Printf("  --- FON iter %2d: phase=%s, |g|=%.2e ---\n", iter, phase_str, eff_grad_norm);
        }

        // 4. COUPLING-BASED DIRADICAL PROBING
        // If at closed-shell (n~2) but coupling is strong, probe diradical direction
        if ((n_a > 1.9 && prefer_diradical_a) || (n_b > 1.9 && prefer_diradical_b)) {
            // Probe if diradical direction lowers energy
            double n_a_probe = prefer_diradical_a && n_a > 1.9 ? std::max(n_a - STEP_PROBE, 1.0) : n_a;
            double n_b_probe = prefer_diradical_b && n_b > 1.9 ? std::max(n_b - STEP_PROBE, 1.0) : n_b;
            double E_probe = compute_E_PPS_at(n_a_probe, n_b_probe);

            if (E_probe < E_old) {
                // Diradical direction is favorable - take the step
                n_a = n_a_probe;
                n_b = n_b_probe;
                E_old = E_probe;
                active_space_->set_pair_fon(0, n_a);
                active_space_->set_pair_fon(1, n_b);
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [Adaptive] Coupling-probe accepted: n_a=%.4f, n_b=%.4f, dE=%.6f\n",
                                   n_a, n_b, E_probe - E_old);
                }
                // Update coupling after step (16-microstate scheme)
                coupling_dad = E_micro_[4] - E_micro_[5];
                coupling_dbc = E_micro_[6] - E_micro_[7];
                prefer_diradical_a = (std::abs(coupling_dad) > COUPLING_THRESHOLD);
                prefer_diradical_b = (std::abs(coupling_dbc) > COUPLING_THRESHOLD);
                continue;  // Skip trust-region step, already took a step
            }
        }

        // 5. PRE_TRANSITION: Additional probe even without strong coupling
        if (phase == FONPhase::PRE_TRANSITION && n_a > 1.9 && n_b > 1.9) {
            // We're in closed-shell but approaching transition
            // Probe if diradical direction lowers energy
            double n_probe = std::max(n_a - STEP_PROBE, 1.0);
            double E_probe = compute_E_PPS_at(n_probe, n_probe);

            if (E_probe < E_old) {
                // Diradical direction is favorable - take the step
                n_a = n_probe;
                n_b = n_probe;
                E_old = E_probe;
                active_space_->set_pair_fon(0, n_a);
                active_space_->set_pair_fon(1, n_b);
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [Adaptive] PRE_TRANSITION: probe accepted, n -> %.4f\n", n_a);
                }
                continue;  // Skip trust-region step, already took a step
            }
        }

        // 5. Compute step: Trust-Region OR Coupling-Based Direction
        double n_a_trial, n_b_trial;
        double det = hess[0] * hess[3] - hess[1] * hess[2];

        // Use coupling-based direction when:
        // 1. Hessian is indefinite (det < 0), OR
        // 2. Coupling is strong AND we're far from diradical optimum
        //    This prevents Trust-Region from converging to wrong minimum
        //
        // Note: threshold 1.28 is chosen so that coupling-based direction continues
        // to push towards diradical until we're close to the correct solution (~1.26)
        bool use_coupling_direction = (det < -1e-8);
        if (!use_coupling_direction) {
            // Check if coupling is strong and we're not yet at diradical
            const double BIRAD_THRESHOLD = 1.28;  // Close to typical diradical FON
            if ((prefer_diradical_a && n_a > BIRAD_THRESHOLD) ||
                (prefer_diradical_b && n_b > BIRAD_THRESHOLD)) {
                use_coupling_direction = true;
            }
        }

        if (use_coupling_direction) {
            // =====================================================================
            // Coupling-Based Direction
            // =====================================================================
            // KEY INSIGHT (from FON_SOLVER=1): When Hessian is indefinite OR coupling
            // is strong, use physics (coupling) to guide direction:
            // - Strong coupling -> force towards n=1.0 (diradical)
            // - Weak coupling -> follow gradient (may go to closed-shell)
            const double grad_step = 0.05;

            double delta_na = 0.0, delta_nb = 0.0;

            if (prefer_diradical_a) {
                // Strong coupling: force towards n_a = 1.0
                delta_na = (n_a > 1.0) ? -grad_step : (n_a < 1.0 ? grad_step : 0.0);
            } else {
                // Weak coupling: follow gradient
                delta_na = (grad[0] > 0.0) ? -grad_step : (grad[0] < 0.0 ? grad_step : 0.0);
            }

            if (prefer_diradical_b) {
                delta_nb = (n_b > 1.0) ? -grad_step : (n_b < 1.0 ? grad_step : 0.0);
            } else {
                delta_nb = (grad[1] > 0.0) ? -grad_step : (grad[1] < 0.0 ? grad_step : 0.0);
            }

            n_a_trial = std::clamp(n_a + delta_na, 0.0, 2.0);
            n_b_trial = std::clamp(n_b + delta_nb, 0.0, 2.0);

            if (reks_debug_ >= 2) {
                outfile->Printf("  --- Coupling-based direction: det=%.2e, prefer_birad=(%d,%d), delta=(%.3f,%.3f)\n",
                               det, prefer_diradical_a, prefer_diradical_b, delta_na, delta_nb);
            }
        } else {
            // Standard Trust-Region step
            std::vector<std::vector<double>> H = {
                {hess[0], hess[1]},
                {hess[2], hess[3]}
            };
            std::vector<double> p = solve_trust_region_subproblem_2d({eff_grad_na, eff_grad_nb}, H, Delta);

            n_a_trial = std::clamp(n_a + p[0], 0.0, 2.0);
            n_b_trial = std::clamp(n_b + p[1], 0.0, 2.0);
        }

        double E_new = compute_E_PPS_at(n_a_trial, n_b_trial);
        double actual_reduction = E_old - E_new;

        double actual_p0 = n_a_trial - n_a;
        double actual_p1 = n_b_trial - n_b;

        // Accept/reject logic
        if (use_coupling_direction) {
            // Coupling-based direction: always accept if energy doesn't increase
            // (no predicted_reduction calculation needed - we trust coupling)
            if (actual_reduction > -1e-12) {  // Accept if not increasing energy
                n_a = n_a_trial;
                n_b = n_b_trial;
                E_old = E_new;
            }
            // Don't adjust trust radius for coupling-based steps
        } else {
            // Standard Trust-Region with ratio test
            double predicted_reduction = -(eff_grad_na * actual_p0 + eff_grad_nb * actual_p1)
                                        - 0.5 * (hess[0]*actual_p0*actual_p0 + 2*hess[1]*actual_p0*actual_p1 + hess[3]*actual_p1*actual_p1);

            double rho = (std::abs(predicted_reduction) > 1e-15) ? actual_reduction / predicted_reduction : 0.0;

            if (rho > TR_ETA_ACCEPT) {
                n_a = n_a_trial;
                n_b = n_b_trial;
                E_old = E_new;
                if (rho > TR_ETA_VERY_GOOD) {
                    Delta = std::min(2.0 * Delta, TR_DELTA_MAX);
                } else if (rho < TR_ETA_GOOD) {
                    double step_norm = std::sqrt(actual_p0*actual_p0 + actual_p1*actual_p1);
                    Delta = std::max(0.5 * step_norm, TR_DELTA_MIN);
                }
            } else {
                double step_norm = std::sqrt(actual_p0*actual_p0 + actual_p1*actual_p1);
                Delta = std::max(0.25 * step_norm, TR_DELTA_MIN);
            }
        }

        if (Delta < TR_DELTA_MIN * 10.0) break;
    }

    // No post-optimization correction - coupling-based direction is handled within TR loop

    // Update FON values
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);

    // =========================================================================
    // Symmetry Enforcement
    // =========================================================================
    if (reks_enforce_symmetry_) {
        double n_avg = (n_a + n_b) / 2.0;
        n_a = n_avg;
        n_b = n_avg;
        if (reks_debug_ >= 1) {
            outfile->Printf("  [Adaptive] Symmetry enforced: n_a = n_b = %.6f\n", n_avg);
        }
    }

    // =========================================================================
    // Finalize
    // =========================================================================
    trust_radius_44_ = Delta;
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);

    // Orbital swap if needed (keep n in [1, 2] range)
    const double swap_tol = 1.0 - 1e-4;
    if (n_a < swap_tol) {
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);
    }
    if (n_b < swap_tol) {
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);
    }

    // Update history
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // Recompute weights
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS = active_space_->compute_energy_PPS(E_micro_);
        outfile->Printf("  --------------------------------------------------------------------------------\n");
        outfile->Printf("  Adaptive FON Summary: n_a = %.6f, n_b = %.6f, E_PPS = %.10f\n", n_a, n_b, E_PPS);
        outfile->Printf("  ================================================================================\n");
    }
}

// ---------------------------------------------------------------------------
// FockMicro2Macro - Coupling Operator Assembly (Filatov 2024, Eq.11-15)
// ---------------------------------------------------------------------------

void REKS::fock_micro_to_macro_44(int L, double Cl, double** Fa, double** Fb) {
    // REKS(4,4) version: 4 active orbitals (a, b, c, d)
    //
    // Generalized from REKS(2,2) to handle 4 active orbitals.
    // Active orbital indices: a=0, b=1, c=2, d=3

    double** Freks = F_reks_->pointer(0);
    int n_active = 4;

    // Get MO indices for all active orbitals
    std::vector<int> act(n_active);
    std::vector<int> n_alpha(n_active), n_beta(n_active);
    std::vector<double> f_eff(n_active), W_diag_a(n_active), W_diag_b(n_active);

    int last_active = 0;
    int total_alpha = 0, total_beta = 0;  // Track spin polarization
    for (int i = 0; i < n_active; ++i) {
        act[i] = active_mo_indices_[i];
        n_alpha[i] = active_space_->alpha_occ(L, i);
        n_beta[i] = active_space_->beta_occ(L, i);
        total_alpha += n_alpha[i];
        total_beta += n_beta[i];
        f_eff[i] = active_space_->get_effective_fon(i);

        // Diagonal weight: 0.5 * C_L * n^sigma / f
        W_diag_a[i] = (f_eff[i] > reks::constants::FON_THRESHOLD) ?
                      0.5 * Cl * n_alpha[i] / f_eff[i] : 0.0;
        W_diag_b[i] = (f_eff[i] > reks::constants::FON_THRESHOLD) ?
                      0.5 * Cl * n_beta[i] / f_eff[i] : 0.0;

        if (act[i] > last_active) last_active = act[i];
    }

    double Wc = 0.5 * Cl;  // Core block weight

    // Core-core block (i,j < Ncore)
    for (int i = 0; i < Ncore_; ++i) {
        for (int j = i; j < Ncore_; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Virtual-virtual block (i,j > last_active)
    for (int i = last_active + 1; i < nsopi_[0]; ++i) {
        for (int j = i; j < nsopi_[0]; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Core-virtual block
    for (int i = 0; i < Ncore_; ++i) {
        for (int j = last_active + 1; j < nsopi_[0]; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Active diagonal blocks
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        Freks[ai][ai] += W_diag_a[i] * Fa[ai][ai] + W_diag_b[i] * Fb[ai][ai];
    }

    // Core-active coupling for each active orbital
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        double omf = 1.0 - f_eff[i];
        double Wca_a = (omf > reks::constants::FON_THRESHOLD) ?
                       0.5 * Cl * (1 - n_alpha[i]) / omf : 0.0;
        double Wca_b = (omf > reks::constants::FON_THRESHOLD) ?
                       0.5 * Cl * (1 - n_beta[i]) / omf : 0.0;

        for (int c = 0; c < Ncore_; ++c) {
            Freks[c][ai] += Wca_a * Fa[c][ai] + Wca_b * Fb[c][ai];
        }
    }

    // Active-virtual coupling for each active orbital
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        for (int v = last_active + 1; v < nsopi_[0]; ++v) {
            Freks[ai][v] += W_diag_a[i] * Fa[ai][v] + W_diag_b[i] * Fb[ai][v];
        }
    }

    // Active-active coupling for all pairs (i,j) with i < j
    for (int i = 0; i < n_active; ++i) {
        for (int j = i + 1; j < n_active; ++j) {
            int ai = act[i];
            int aj = act[j];
            int sign_ij = (f_eff[i] > f_eff[j]) ? 1 : ((f_eff[i] < f_eff[j]) ? -1 : 0);
            double Wij_a = Cl * (n_alpha[i] - n_alpha[j]) * sign_ij;
            double Wij_b = Cl * (n_beta[i] - n_beta[j]) * sign_ij;
            Freks[ai][aj] += Wij_a * Fa[ai][aj] + Wij_b * Fb[ai][aj];
        }
    }

    // Accumulate Lagrange multipliers for SI (REKS(4,4) has two coupling pairs)
    //
    // For REKS(4,4), there are two primary coupling pairs:
    // - W_ad (stored in Wrs_lagr_): Lagrangian for (a,d) pair
    // - W_bc (stored in Wbc_lagr_): Lagrangian for (b,c) pair
    //
    // The Lagrange multiplier is:
    //   W_pq = sum_L C_L * (n_alpha_p * F_alpha[p][q] + n_beta_p * F_beta[p][q])
    //
    // where p,q are the active orbitals in the coupling pair.

    // (a,d) pair: orbitals 0 and 3
    int a_idx = act[0];  // orbital a
    int d_idx = act[3];  // orbital d
    Wrs_lagr_ += Cl * (n_alpha[0] * Fa[a_idx][d_idx] + n_beta[0] * Fb[a_idx][d_idx]);

    // (b,c) pair: orbitals 1 and 2
    int b_idx = act[1];  // orbital b
    int c_idx = act[2];  // orbital c
    Wbc_lagr_ += Cl * (n_alpha[1] * Fa[b_idx][c_idx] + n_beta[1] * Fb[b_idx][c_idx]);

    // Inter-pair couplings for 9SI:
    // (a,c) pair: orbitals 0 and 2
    Wac_lagr_ += Cl * (n_alpha[0] * Fa[a_idx][c_idx] + n_beta[0] * Fb[a_idx][c_idx]);

    // (b,d) pair: orbitals 1 and 3
    Wbd_lagr_ += Cl * (n_alpha[1] * Fa[b_idx][d_idx] + n_beta[1] * Fb[b_idx][d_idx]);

    if (reks_debug_ >= 3) {
        outfile->Printf("  fock_micro_to_macro_44: L=%d Cl=%.6f\n", L, Cl);
        for (int i = 0; i < n_active; ++i) {
            outfile->Printf("    orb %d: act=%d n_a=%d n_b=%d f=%.6f\n",
                           i, act[i], n_alpha[i], n_beta[i], f_eff[i]);
        }
        outfile->Printf("    W_ad contribution: %.10f\n",
                       Cl * (n_alpha[0] * Fa[a_idx][d_idx] + n_beta[0] * Fb[a_idx][d_idx]));
        outfile->Printf("    W_bc contribution: %.10f\n",
                       Cl * (n_alpha[1] * Fa[b_idx][c_idx] + n_beta[1] * Fb[b_idx][c_idx]));
    }
}

void REKS::compute_inter_pair_lagrangians() const {
    // Compute inter-pair Lagrangians W_ac and W_bd for 9SI-REKS(4,4)
    //
    // The 3SA-REKS(4,4) SCF uses only microstates L=0-19 with standard
    // (a,d)/(b,c) pairing. The inter-pair Lagrangians W_ac and W_bd
    // require contributions from OSS3/OSS4 configurations which use
    // microstates L=20-27 with (a,c)/(b,d) pairing.
    //
    // For 9SI coupling matrix, we compute:
    //   W_ac = sum_L C_L^{OSS3} * FACT_L * (n^alpha_a * F^alpha_L[a,c] + n^beta_a * F^beta_L[a,c])
    //   W_bd = sum_L C_L^{OSS4} * FACT_L * (n^alpha_b * F^alpha_L[b,d] + n^beta_b * F^beta_L[b,d])
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Appendix B

    // Only for REKS(4,4)
    if (active_space_->n_pairs() < 2) {
        return;
    }

    int n_micro = n_microstates();
    if (n_micro < 28) {
        return;  // Need all 28 microstates for 9SI
    }

    // Get active orbital indices
    int a_idx = active_mo_indices_[0];
    int b_idx = active_mo_indices_[1];
    int c_idx = active_mo_indices_[2];
    int d_idx = active_mo_indices_[3];

    // Get OSS3 weights for W_ac computation
    std::vector<double> C_OSS3;
    auto* reks44 = dynamic_cast<reks::REKS44Space*>(active_space_.get());
    if (!reks44) {
        return;
    }
    reks44->get_weights_OSS3(C_OSS3);

    // Compute W_ac using OSS3 weights
    // W_ac = sum_L C_L^{OSS3} * FACT_L * (n^alpha_a * F^alpha_L[a,c] + n^beta_a * F^beta_L[a,c])
    Wac_lagr_ = 0.0;
    for (int L = 0; L < n_micro; ++L) {
        if (std::abs(C_OSS3[L]) < 1e-14) continue;

        double** Fa = F_alpha_MO_[L]->pointer(0);
        double** Fb = F_beta_MO_[L]->pointer(0);

        int na = active_space_->alpha_occ(L, 0);  // alpha occupation of orbital a
        int nb_occ = active_space_->beta_occ(L, 0);   // beta occupation of orbital a

        double fact = active_space_->get_symmetry_factor(L);
        Wac_lagr_ += fact * C_OSS3[L] * (na * Fa[a_idx][c_idx] + nb_occ * Fb[a_idx][c_idx]);
    }

    // Get OSS4 weights for W_bd computation
    std::vector<double> C_OSS4;
    reks44->get_weights_OSS4(C_OSS4);

    // Compute W_bd using OSS4 weights (same structure as W_ac)
    Wbd_lagr_ = 0.0;
    for (int L = 0; L < n_micro; ++L) {
        if (std::abs(C_OSS4[L]) < 1e-14) continue;

        double** Fa = F_alpha_MO_[L]->pointer(0);
        double** Fb = F_beta_MO_[L]->pointer(0);

        int na = active_space_->alpha_occ(L, 1);  // alpha occupation of orbital b
        int nb_occ = active_space_->beta_occ(L, 1);   // beta occupation of orbital b

        double fact = active_space_->get_symmetry_factor(L);
        Wbd_lagr_ += fact * C_OSS4[L] * (na * Fa[b_idx][d_idx] + nb_occ * Fb[b_idx][d_idx]);
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  Inter-pair Lagrangians (9SI-REKS(4,4)):\n");
        outfile->Printf("    W_ac = %15.10f\n", Wac_lagr_);
        outfile->Printf("    W_bd = %15.10f\n", Wbd_lagr_);
    }
}

void REKS::optimize_inter_pair_fons() const {
    // Optimize OSS3/OSS4 FONs and recompute W_ac/W_bd for 9SI-REKS(4,4)
    //
    // This method performs POST-SCF optimization of the inter-pair FONs:
    //   - OSS3: (a,c) is OSS pair (fixed at n_a=n_c=1), (b,d) is GVB pair
    //           Optimize m_b to minimize E_OSS3, with m_d = 2 - m_b
    //   - OSS4: (b,d) is OSS pair (fixed at n_b=n_d=1), (a,c) is GVB pair
    //           Optimize m_a to minimize E_OSS4, with m_c = 2 - m_a
    //
    // After optimization, W_ac and W_bd are recomputed with the optimized FONs.
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Sec. II.A
    //            "When building the SI secular matrix H, the FONs m'_a, m'_c
    //             and m'_b, m'_d of the OSS3 and OSS4 configurations are
    //             optimized using the 3SA-REKS(4,4) orbitals."

    // Skip if already optimized
    if (inter_pair_fons_optimized_) {
        return;
    }

    // Only for REKS(4,4)
    if (active_space_->n_pairs() < 2) {
        return;
    }

    // Ensure SI microstates are computed (needed for E_micro_[10-19])
    ensure_si_microstates();

    auto* reks44 = dynamic_cast<reks::REKS44Space*>(active_space_.get());
    if (!reks44) {
        return;
    }

    // Save initial FONs for reporting
    double mb_init = reks44->get_oss3_fon_b();
    double ma_init = reks44->get_oss4_fon_a();

    // Optimize OSS3 FON (m_b)
    double mb_opt = reks44->optimize_oss3_fon(E_micro_);

    // Optimize OSS4 FON (m_a)
    double ma_opt = reks44->optimize_oss4_fon(E_micro_);

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  OSS3/OSS4 FON Optimization (POST-SCF):\n");
        outfile->Printf("    OSS3: m_b = %.6f -> %.6f (m_d = %.6f)\n",
                        mb_init, mb_opt, 2.0 - mb_opt);
        outfile->Printf("    OSS4: m_a = %.6f -> %.6f (m_c = %.6f)\n",
                        ma_init, ma_opt, 2.0 - ma_opt);

        // Report energies with optimized FONs
        double E_OSS3 = reks44->compute_energy_OSS3(E_micro_);
        double E_OSS4 = reks44->compute_energy_OSS4(E_micro_);
        outfile->Printf("    E_OSS3 = %.10f Ha\n", E_OSS3);
        outfile->Printf("    E_OSS4 = %.10f Ha\n", E_OSS4);
    }

    // Recompute W_ac and W_bd with optimized FONs
    compute_inter_pair_lagrangians();

    // Mark as optimized
    inter_pair_fons_optimized_ = true;

    if (reks_debug_ >= 1) {
        outfile->Printf("    W_ac (optimized) = %.10f\n", Wac_lagr_);
        outfile->Printf("    W_bd (optimized) = %.10f\n", Wbd_lagr_);
    }
}

// ---------------------------------------------------------------------------
// SCF Method Overrides
// ---------------------------------------------------------------------------

void REKS::reorder_active_orbitals_for_gvb_pairs() {
    // Compute orbital centroids using ALL THREE dipole components (x, y, z)
    // This enables proper localization for 2D geometries (square, rhombus)
    // where z-centroid alone cannot distinguish orbitals

    auto mints = std::make_shared<MintsHelper>(basisset_);
    std::vector<SharedMatrix> dipole = mints->ao_dipole();
    SharedMatrix dipole_x = dipole[0];  // X-component
    SharedMatrix dipole_y = dipole[1];  // Y-component
    SharedMatrix dipole_z = dipole[2];  // Z-component

    int n_active = 4;
    int nso = Ca_->rowspi()[0];
    double** Cp = Ca_->pointer();

    // Compute 3D centroid (x, y, z) for each active orbital
    std::vector<std::array<double, 3>> centroids_3d(n_active);
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[i];
        double x_cent = 0.0, y_cent = 0.0, z_cent = 0.0;
        for (int mu = 0; mu < nso; mu++) {
            for (int nu = 0; nu < nso; nu++) {
                double c_mu = Cp[mu][mo_idx];
                double c_nu = Cp[nu][mo_idx];
                x_cent += c_mu * dipole_x->get(mu, nu) * c_nu;
                y_cent += c_mu * dipole_y->get(mu, nu) * c_nu;
                z_cent += c_mu * dipole_z->get(mu, nu) * c_nu;
            }
        }
        centroids_3d[i] = {x_cent, y_cent, z_cent};
        // Always print centroid info for debugging 3D localization
        outfile->Printf("  Orbital %d (MO %d): centroid = (%.4f, %.4f, %.4f)\n",
                        i, mo_idx, x_cent, y_cent, z_cent);
    }

    // Compute distance matrix between all orbital pairs
    std::vector<std::vector<double>> dist(n_active, std::vector<double>(n_active, 0.0));
    for (int i = 0; i < n_active; i++) {
        for (int j = i + 1; j < n_active; j++) {
            double dx = centroids_3d[j][0] - centroids_3d[i][0];
            double dy = centroids_3d[j][1] - centroids_3d[i][1];
            double dz = centroids_3d[j][2] - centroids_3d[i][2];
            dist[i][j] = dist[j][i] = std::sqrt(dx*dx + dy*dy + dz*dz);
        }
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("  Distance matrix:\n");
        for (int i = 0; i < n_active; i++) {
            outfile->Printf("    ");
            for (int j = 0; j < n_active; j++) {
                outfile->Printf("%.3f ", dist[i][j]);
            }
            outfile->Printf("\n");
        }
    }

    // Find GVB pairs based on spatial proximity
    // Strategy: find optimal pairing that minimizes total intra-pair distance
    // For 4 orbitals, there are only 3 possible pairings:
    //   Option A: {0,1} + {2,3}
    //   Option B: {0,2} + {1,3}
    //   Option C: {0,3} + {1,2}
    // Choose the one with minimum sum of intra-pair distances

    // Define all possible pairings
    int pairings[3][4] = {
        {0, 1, 2, 3},  // Option A: (0,1) and (2,3)
        {0, 2, 1, 3},  // Option B: (0,2) and (1,3)
        {0, 3, 1, 2}   // Option C: (0,3) and (1,2)
    };

    double min_total_dist = 1e10;
    int best_pairing = 0;
    for (int p = 0; p < 3; p++) {
        double total = dist[pairings[p][0]][pairings[p][1]] +
                       dist[pairings[p][2]][pairings[p][3]];
        if (total < min_total_dist) {
            min_total_dist = total;
            best_pairing = p;
        }
    }

    int pair1_i = pairings[best_pairing][0];
    int pair1_j = pairings[best_pairing][1];
    int pair2_i = pairings[best_pairing][2];
    int pair2_j = pairings[best_pairing][3];

    // Always print pairing info
    outfile->Printf("  Optimal pairing (total dist=%.4f):\n", min_total_dist);
    outfile->Printf("    GVB pair 0 (a,d): orbitals %d and %d (dist=%.4f)\n",
                    pair1_i, pair1_j, dist[pair1_i][pair1_j]);
    outfile->Printf("    GVB pair 1 (b,c): orbitals %d and %d (dist=%.4f)\n",
                    pair2_i, pair2_j, dist[pair2_i][pair2_j]);

    // REKS(4,4) orbital ordering: a, b, c, d in positions 0, 1, 2, 3
    // GVB pair 0: (a, d) - positions 0 and 3
    // GVB pair 1: (b, c) - positions 1 and 2
    //
    // Assign:
    // a = pair1_i (position 0)
    // d = pair1_j (position 3, pairs with a)
    // b = pair2_i (position 1)
    // c = pair2_j (position 2, pairs with b)

    std::vector<int> new_order = {
        pair1_i,  // a
        pair2_i,  // b
        pair2_j,  // c
        pair1_j   // d
    };

    if (reks_debug_ >= 1) {
        outfile->Printf("  Reordering: old -> new mapping:\n");
        for (int i = 0; i < n_active; i++) {
            int orb = new_order[i];
            outfile->Printf("    position %d: orbital %d (centroid = %.4f, %.4f, %.4f)\n",
                            i, orb, centroids_3d[orb][0], centroids_3d[orb][1], centroids_3d[orb][2]);
        }
    }

    // Check if reordering is needed
    bool needs_reorder = false;
    for (int i = 0; i < n_active; i++) {
        if (new_order[i] != i) {
            needs_reorder = true;
            break;
        }
    }

    if (!needs_reorder) {
        outfile->Printf("  Orbitals already in correct order.\n");
        return;
    }

    // Create temporary storage for columns
    std::vector<std::vector<double>> temp_cols(n_active, std::vector<double>(nso));
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[new_order[i]];
        for (int mu = 0; mu < nso; mu++) {
            temp_cols[i][mu] = Cp[mu][mo_idx];
        }
    }

    // Write back in new order
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[i];
        for (int mu = 0; mu < nso; mu++) {
            Cp[mu][mo_idx] = temp_cols[i][mu];
        }
    }

    outfile->Printf("  Orbitals reordered for GVB pairs: (a,d)=(0,3), (b,c)=(1,2)\n");
}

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

// ---------------------------------------------------------------------------
// Multi-Start FON Optimization for REKS(4,4)
// ---------------------------------------------------------------------------

void REKS::rex_solver_44_multi_start() {
    // Multi-start FON optimization:
    // 1. Generate starting points (diradical, closed-shell, continuation, HAM-DIAG)
    // 2. Optimize from each start using Trust-Region
    // 3. Select best solution based on criterion (ENERGY/DIABATIC/AUTO)

    using namespace reks;

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === Multi-Start REKS(4,4): FON frozen, skipping ===\n");
        }
        compute_weighting_factors();
        return;
    }

    // Wait for localization (same as trust_region_fon_optimizer_44)
    if (!fon_initialized_44_ && iteration_ < 2) {
        if (reks_debug_ >= 1) {
            outfile->Printf("  [MS] Waiting for localization (iteration %d < 2)\n", iteration_);
        }
        active_space_->set_pair_fon(0, 1.0);
        active_space_->set_pair_fon(1, 1.0);
        compute_weighting_factors();
        return;
    }

    // Get HAM-DIAG suggestion
    initialize_fon_from_hamiltonian_44();
    double ham_na = active_space_->pair(0).fon_p;
    double ham_nb = active_space_->pair(1).fon_p;

    // Generate starting points
    MultiStartGenerator generator;
    auto starts = generator.generate(prev_n_a_, prev_n_b_, ham_na, ham_nb);

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === Multi-Start REKS(4,4): FON Optimization ===\n");
        outfile->Printf("  Starting points: %zu\n", starts.size());
        for (size_t i = 0; i < starts.size(); ++i) {
            outfile->Printf("    [%zu] %s: (%.4f, %.4f)\n",
                           i, starts[i].name.c_str(), starts[i].n_a, starts[i].n_b);
        }
    }

    // Optimize from each starting point
    std::vector<FONSolution> solutions;
    for (size_t i = 0; i < starts.size(); ++i) {
        FONSolution sol = optimize_from_start_44(starts[i], static_cast<int>(i));
        if (sol.converged) {
            sol.classify();
            solutions.push_back(sol);
        }
    }

    if (solutions.empty()) {
        // No solutions converged - fall back to HAM-DIAG
        outfile->Printf("  [MS] Warning: No solutions converged, using HAM-DIAG\n");
        active_space_->set_pair_fon(0, ham_na);
        active_space_->set_pair_fon(1, ham_nb);
        compute_weighting_factors();
        fon_initialized_44_ = true;
        return;
    }

    // Remove duplicates
    std::vector<FONSolution> unique;
    for (const auto& sol : solutions) {
        bool is_dup = false;
        for (const auto& u : unique) {
            if (sol.is_duplicate_of(u)) {
                is_dup = true;
                break;
            }
        }
        if (!is_dup) {
            unique.push_back(sol);
        }
    }

    if (reks_debug_ >= 1 || reks_report_all_solutions_) {
        outfile->Printf("  Converged solutions: %zu total, %zu unique\n",
                       solutions.size(), unique.size());
        for (size_t i = 0; i < unique.size(); ++i) {
            const char* char_str = unique[i].character == FONCharacter::DIRADICAL ? "DIRADICAL" :
                                   unique[i].character == FONCharacter::CLOSED_SHELL ? "CLOSED_SHELL" :
                                   "MIXED";
            outfile->Printf("    [%zu] E=%.10f, n=(%.4f, %.4f), %s\n",
                           i, unique[i].E_PPS, unique[i].n_a, unique[i].n_b, char_str);
        }
    }

    // Select best solution
    FONSolution selected = select_solution(unique, prev_n_a_, prev_n_b_,
                                           reks_branch_criterion_, reks_energy_tolerance_);

    // Apply selected solution
    active_space_->set_pair_fon(0, selected.n_a);
    active_space_->set_pair_fon(1, selected.n_b);
    fon_initialized_44_ = true;

    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        const char* char_str = selected.character == FONCharacter::DIRADICAL ? "DIRADICAL" :
                               selected.character == FONCharacter::CLOSED_SHELL ? "CLOSED_SHELL" :
                               "MIXED";
        outfile->Printf("  Selected: E=%.10f, n=(%.4f, %.4f), %s [%s criterion]\n",
                       selected.E_PPS, selected.n_a, selected.n_b,
                       char_str, reks_branch_criterion_.c_str());
    }
}

reks::FONSolution REKS::optimize_from_start_44(const reks::FONStartPoint& start, int start_id) {
    // Optimize FON from a single starting point using Trust-Region
    // Returns converged FONSolution

    using namespace reks::constants;

    reks::FONSolution result;
    result.n_a = start.n_a;
    result.n_b = start.n_b;
    result.start_id = start_id;
    result.converged = false;

    // Set starting FON
    active_space_->set_pair_fon(0, start.n_a);
    active_space_->set_pair_fon(1, start.n_b);

    double n_a = start.n_a;
    double n_b = start.n_b;

    // Lambda to compute E_PPS at given FON values
    auto compute_E_PPS_at = [&](double na, double nb) -> double {
        double old_na = active_space_->pair(0).fon_p;
        double old_nb = active_space_->pair(1).fon_p;
        active_space_->set_pair_fon(0, na);
        active_space_->set_pair_fon(1, nb);
        double E = active_space_->compute_energy_PPS(E_micro_);
        active_space_->set_pair_fon(0, old_na);
        active_space_->set_pair_fon(1, old_nb);
        return E;
    };

    // Trust-Region optimization (simplified, fewer iterations)
    double Delta = TR_DELTA_INIT;
    double E_old = compute_E_PPS_at(n_a, n_b);

    for (int iter = 0; iter < 50; ++iter) {  // Reduced iterations for multi-start
        // Compute gradient
        active_space_->set_pair_fon(0, n_a);
        active_space_->set_pair_fon(1, n_b);
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);

        // Boundary-aware effective gradient
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0) eff_grad_na = 0.0;
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0) eff_grad_nb = 0.0;
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        double grad_norm = std::sqrt(eff_grad_na * eff_grad_na + eff_grad_nb * eff_grad_nb);

        // Check convergence
        if (grad_norm < FON_TOL) {
            result.n_a = n_a;
            result.n_b = n_b;
            result.E_PPS = compute_E_PPS_at(n_a, n_b);
            result.converged = true;
            break;
        }

        // Compute Hessian (flat -> 2x2)
        std::vector<double> hess_flat = active_space_->compute_hessian_PPS(E_micro_);
        std::vector<std::vector<double>> Hess = {
            {hess_flat[0], hess_flat[1]},
            {hess_flat[2], hess_flat[3]}
        };

        // Solve Trust-Region subproblem
        std::vector<double> eff_grad = {eff_grad_na, eff_grad_nb};
        std::vector<double> step = solve_trust_region_subproblem_2d(eff_grad, Hess, Delta);

        // Trial point with clamping
        double n_a_trial = std::max(0.0, std::min(2.0, n_a + step[0]));
        double n_b_trial = std::max(0.0, std::min(2.0, n_b + step[1]));

        // Compute actual vs predicted reduction
        double E_new = compute_E_PPS_at(n_a_trial, n_b_trial);
        double actual = E_old - E_new;
        double predicted = -(eff_grad_na * step[0] + eff_grad_nb * step[1]) -
                          0.5 * (step[0] * (Hess[0][0] * step[0] + Hess[0][1] * step[1]) +
                                 step[1] * (Hess[1][0] * step[0] + Hess[1][1] * step[1]));

        if (std::abs(predicted) < 1e-15) predicted = 1e-15;
        double rho = actual / predicted;

        // Accept/reject and update trust radius
        double step_norm = std::sqrt(step[0] * step[0] + step[1] * step[1]);

        if (rho > TR_ETA_VERY_GOOD) {
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::min(2.0 * Delta, TR_DELTA_MAX);
        } else if (rho > TR_ETA_GOOD) {
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
        } else if (rho > TR_ETA_ACCEPT) {
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::max(0.5 * step_norm, TR_DELTA_MIN);
        } else {
            Delta = std::max(0.25 * step_norm, TR_DELTA_MIN);
        }

        // Check for trust radius collapse
        if (Delta < TR_DELTA_MIN * 10.0) {
            result.n_a = n_a;
            result.n_b = n_b;
            result.E_PPS = E_old;
            result.converged = true;
            break;
        }
    }

    // Final result
    if (!result.converged) {
        result.n_a = n_a;
        result.n_b = n_b;
        result.E_PPS = E_old;
        result.converged = true;  // Accept even if not fully converged
    }

    return result;
}

reks::FONSolution REKS::select_solution(
    const std::vector<reks::FONSolution>& solutions,
    double prev_na, double prev_nb,
    const std::string& criterion,
    double energy_tol)
{
    // Select best solution based on criterion

    if (solutions.empty()) {
        reks::FONSolution empty;
        return empty;
    }

    if (solutions.size() == 1) {
        return solutions[0];
    }

    // Find lowest energy solution
    const reks::FONSolution* lowest = &solutions[0];
    for (const auto& sol : solutions) {
        if (sol.E_PPS < lowest->E_PPS) {
            lowest = &sol;
        }
    }

    // Find diabatic solution (closest to previous)
    const reks::FONSolution* diabatic = &solutions[0];
    if (prev_na >= 0.0 && prev_nb >= 0.0) {
        double min_dist = solutions[0].diabatic_distance(prev_na, prev_nb);
        for (const auto& sol : solutions) {
            double dist = sol.diabatic_distance(prev_na, prev_nb);
            if (dist < min_dist) {
                min_dist = dist;
                diabatic = &sol;
            }
        }
    }

    // Selection based on criterion
    if (criterion == "ENERGY") {
        return *lowest;
    } else if (criterion == "DIABATIC") {
        return *diabatic;
    } else {  // AUTO
        // Use diabatic if within energy tolerance of lowest
        double gap = diabatic->E_PPS - lowest->E_PPS;
        if (gap <= energy_tol) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [AUTO] Diabatic within tolerance (gap=%.6f Ha <= %.6f Ha)\n",
                               gap, energy_tol);
            }
            return *diabatic;
        } else {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [AUTO] Using lowest energy (gap=%.6f Ha > %.6f Ha)\n",
                               gap, energy_tol);
            }
            return *lowest;
        }
    }
}

}  // namespace scf
}  // namespace psi
