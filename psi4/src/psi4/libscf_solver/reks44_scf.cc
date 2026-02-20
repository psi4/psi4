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
 * @brief REKS(4,4) SCF: microstates, weights, weight derivatives, FON solvers, inter-pair optimization
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"

#include <cmath>
#include <algorithm>

namespace psi {

// ============================================================================
// REKS44Space Implementation
// ============================================================================

namespace reks {

REKS44Space::REKS44Space(double w_pps) : w_pps_(w_pps) {
    // Initialize two GVB pairs
    // Pair 0: (a, d) -> orbitals 0 and 3
    // Pair 1: (b, c) -> orbitals 1 and 2
    pairs_ = {GVBPair(0, 3, 1.0), GVBPair(1, 2, 1.0)};  // n_a=n_d=n_b=n_c=1.0

    init_microstates();

    // Initialize FON solver state (base class) + REKS44-specific defaults
    init_fon_solver_state();
    init_delay_ = 2;                       // Wait for localization
    branch_criterion_ = "AUTO";            // REKS44 default
    energy_tolerance_ = 0.01;              // REKS44 default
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

double REKS44Space::config_energy(int K, const std::vector<double>& E_micro) const {
    return compute_energy_for_config(K, E_micro);
}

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
    return optimize_1d_config_fon(
        oss3_fon_b_,
        [this](double f) { set_oss3_fon_b(f); },
        [this, &E_micro]() { return compute_gradient_OSS3(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS3(E_micro); },
        Config1DNR::post_scf_preset());
}

double REKS44Space::optimize_oss4_fon(const std::vector<double>& E_micro) {
    return optimize_1d_config_fon(
        oss4_fon_a_,
        [this](double f) { set_oss4_fon_a(f); },
        [this, &E_micro]() { return compute_gradient_OSS4(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS4(E_micro); },
        Config1DNR::post_scf_preset());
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

void REKS44Space::compute_config_weight_mixed_derivs(int K, int /*pair_i*/, int /*pair_j*/,
    std::vector<double>& d2C_mixed) const {
    d2C_mixed.assign(n_microstates(), 0.0);
    if (K != 0) return;  // Only PPS (K=0) has non-zero cross-derivatives
    // d2C_PPS_L/(dn_a dn_b): closed-shell microstates only
    // L=0: n_a*n_b/4 -> +1/4
    // L=1: n_a*(2-n_b)/4 -> -1/4
    // L=2: (2-n_a)*n_b/4 -> -1/4
    // L=3: (2-n_a)*(2-n_b)/4 -> +1/4
    // L=4..17: open-shell (approximated as 0, see plan)
    d2C_mixed[0] = 1.0 / 4.0;
    d2C_mixed[1] = -1.0 / 4.0;
    d2C_mixed[2] = -1.0 / 4.0;
    d2C_mixed[3] = 1.0 / 4.0;
}


// ============================================================================
// Per-config gradient/hessian (used by legacy FON_SOLVER=1,3)
// ============================================================================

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

// ---------------------------------------------------------------------------
// FON solver dispatch and configuration
// ---------------------------------------------------------------------------

void REKS44Space::configure_fon_solver(const FONSolverConfig& config) {
    REKSActiveSpace::configure_fon_solver(config);
    coupling_threshold_ = config.coupling_threshold;
}

// ============================================================================
// Virtual Hook Overrides for Unified solve_fon
// ============================================================================

std::vector<bool> REKS44Space::detect_fon_symmetry(
    const std::vector<double>& E_micro) const {
    const double symmetry_threshold = 1.0e-3;
    double E_ad_asymmetry = std::abs((E_micro[0] + E_micro[1]) - (E_micro[2] + E_micro[3]));
    double E_bc_asymmetry = std::abs((E_micro[0] + E_micro[2]) - (E_micro[1] + E_micro[3]));
    return {E_ad_asymmetry < symmetry_threshold, E_bc_asymmetry < symmetry_threshold};
}

void REKS44Space::apply_pre_optimization_constraints(
    const std::vector<double>& E_micro, std::vector<double>& fon) {
    if (coupling_threshold_ > 0.0 && static_cast<int>(E_micro.size()) >= 8) {
        double E_closed = (E_micro[0] + E_micro[1] + E_micro[2] + E_micro[3]) / 4.0;
        double E_coup_ad = (E_micro[4] + E_micro[5]) / 2.0;
        double E_coup_bc = (E_micro[6] + E_micro[7]) / 2.0;

        double dad = std::abs(E_coup_ad - E_closed);
        double dbc = std::abs(E_coup_bc - E_closed);

        if (dad < coupling_threshold_) {
            fon[0] = 2.0;
            set_pair_fon(0, 2.0);
        }
        if (dbc < coupling_threshold_) {
            fon[1] = 2.0;
            set_pair_fon(1, 2.0);
        }
    }
}

void REKS44Space::optimize_config_fons(
    const std::vector<double>& E_micro, const FONSolverContext& ctx) {
    // OSS1 FON Optimization
    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", get_oss1_fon_a());
    }

    optimize_1d_config_fon(
        get_oss1_fon_a(),
        [this](double f) { set_oss1_fon_a(f); },
        [this, &E_micro]() { return compute_gradient_OSS1(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS1(E_micro); },
        Config1DNR::scf_embedded_preset("OSS1", ctx.debug_level));

    // OSS2 FON Optimization
    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", get_oss2_fon_b());
    }

    optimize_1d_config_fon(
        get_oss2_fon_b(),
        [this](double f) { set_oss2_fon_b(f); },
        [this, &E_micro]() { return compute_gradient_OSS2(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS2(E_micro); },
        Config1DNR::scf_embedded_preset("OSS2", ctx.debug_level));

    if (ctx.debug_level >= 1) {
        outfile->Printf("  OSS1 FON: n'_a=%12.8f (n'_d=%12.8f)\n",
                        get_oss1_fon_a(), 2.0 - get_oss1_fon_a());
        outfile->Printf("  OSS2 FON: n'_b=%12.8f (n'_c=%12.8f)\n",
                        get_oss2_fon_b(), 2.0 - get_oss2_fon_b());
    }
}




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

        outfile->Printf("    E_OSS3 = %.10f Ha\n", compute_energy_for_config(3, E_micro));
        outfile->Printf("    E_OSS4 = %.10f Ha\n", compute_energy_for_config(4, E_micro));
    }

    inter_pair_fons_optimized_ = true;

    if (debug_level >= 1) {
        outfile->Printf("    W_ac = %.10f\n", lagrangians_[2]);
        outfile->Printf("    W_bd = %.10f\n", lagrangians_[3]);
    }
}

}  // namespace reks

// ============================================================================
// REKS SCF Engine: REKS(4,4)-specific methods
// ============================================================================

namespace scf {

// ---------------------------------------------------------------------------
// SCF Method Overrides
// ---------------------------------------------------------------------------

}  // namespace scf
}  // namespace psi
