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

#include "reks22_scheme0_spin0.h"

#include "reks_math.h"

#include <cmath>
#include <stdexcept>

namespace psi {
namespace reks {
namespace arch {
namespace {

// ============================================================================
// Constants
// ============================================================================

constexpr int N_MICROSTATES      = 4;
constexpr int N_CONFIGS          = 3;
constexpr int N_N_GEMINALS       = 1;
constexpr int N_M_GEMINALS       = 1;
constexpr int N_LAGRANGIAN_PAIRS = 1;
constexpr int N_ACTIVE_ORBITALS  = 2;

// ============================================================================
// Static tables
// ============================================================================

constexpr Microstate MICROSTATES[N_MICROSTATES] = {
    {{1, 0}, {1, 0}, "|a,a_|"},
    {{0, 1}, {0, 1}, "|b,b_|"},
    {{1, 0}, {0, 1}, "|a,b_|"},
    {{1, 1}, {0, 0}, "|a,b|"},
};

constexpr GeminalTemplate N_GEMINAL_TEMPLATES[N_N_GEMINALS] = {
    {0, {0, 1}},
};

constexpr GeminalTemplate M_GEMINAL_TEMPLATES[N_M_GEMINALS] = {
    {0, {0, 1}},
};

constexpr LagrangianPair LAGRANGIAN_PAIRS[N_LAGRANGIAN_PAIRS] = {
    {0, 1},
};

// DIAG_DEPS[K]: support sets of compute_C_L for config K.
//   microstate_writes : L indices where C_L[L] is non-zero
//   n_geminal_reads   : which n_geminals_[g] the formula reads
//   m_geminal_reads   : which m_geminals_[g] the formula reads
// Non-constexpr because std::vector cannot be constexpr; built once at static-init.
static const DiagDeps DIAG_DEPS[N_CONFIGS] = {
    /* K=0 PPS1 */ { {0, 1, 2, 3}, {0}, {} },
    /* K=1 OSS1 */ { {2, 3},       {},  {} },
    /* K=2 DES1 */ { {0, 1, 2, 3}, {0}, {} },
};

constexpr const char* CONFIG_NAMES[N_CONFIGS] = {
    /* K=0 */ "PPS1",
    /* K=1 */ "OSS1",
    /* K=2 */ "DES1",
};

constexpr ConfigKind CONFIG_KINDS[N_CONFIGS] = {
    /* K=0 PPS1 */ ConfigKind{0, 0, 0, /*flags*/ 0x00},
    /* K=1 OSS1 */ ConfigKind{1, 0, 0, /*flags*/ 0x00},
    /* K=2 DES1 */ ConfigKind{0, 1, 0, /*flags*/ 0x00},
};

constexpr bool IS_CONSTANT_K[N_CONFIGS] = {
    /* K=0 PPS1 */ false,
    /* K=1 OSS1 */ false,
    /* K=2 DES1 */ false,
};

// PAIR_DEPS for off-diagonal H[K_i,K_j]:
//   H[0,1] = (sqrt(n0_a) - sqrt(n0_b)) * W_ab    PPS1-OSS1
//   H[0,2] = 0                                    PPS1-DES1 (no deps -> nullptr)
//   H[1,2] = (sqrt(n0_a) + sqrt(n0_b)) * W_ab    OSS1-DES1
// Pure FON+Lagrangian formulas: microstate_reads = delta_reads = {}.
static const PairDeps PAIR_DEPS_01 = { {}, {0}, {}, {}, {0} };  // (0,1) and (1,0)
static const PairDeps PAIR_DEPS_12 = { {}, {0}, {}, {}, {0} };  // (1,2) and (2,1)

// ============================================================================
// Helper formulas
// ============================================================================

inline void weights_PPS1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;
    const double f_interp_ab = ::psi::reks::f_interp(n0_a * n0_b);

    C_L[0] = 0.5 * n0_a;
    C_L[1] = 0.5 * n0_b;
    C_L[2] = -1.0 * f_interp_ab;
    C_L[3] =  1.0 * f_interp_ab;
}

inline void weights_OSS1(const FONSnapshot& /*fons*/, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);
    C_L[2] =  2.0;
    C_L[3] = -1.0;
}

inline void weights_DES1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;
    const double f_interp_ab = ::psi::reks::f_interp(n0_a * n0_b);

    C_L[0] = 0.5 * n0_b;
    C_L[1] = 0.5 * n0_a;
    C_L[2] = +1.0 * f_interp_ab;
    C_L[3] = -1.0 * f_interp_ab;
}

inline void derivs_PPS1_pps_fon(const FONSnapshot& fons,
                                 std::vector<double>& dC,
                                 std::vector<double>& d2C) {
    dC .assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;
    const double fon_prod_ab    = n0_a * n0_b;
    const double df_interp_ab   = ::psi::reks::df_interp(fon_prod_ab);
    const double d2f_interp_ab  = ::psi::reks::d2f_interp(fon_prod_ab);

    const double dx_dn_ab  = n0_b - n0_a;
    const double d2x_dn2_ab = -2.0;
    const double df_dn_ab  = df_interp_ab * dx_dn_ab;
    const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab
                              + df_interp_ab * d2x_dn2_ab;

    dC [0] = 0.5;
    dC [1] = -0.5;
    dC [2] = -1.0 * df_dn_ab;
    dC [3] =  1.0 * df_dn_ab;
    d2C[2] = -1.0 * d2f_dn2_ab;
    d2C[3] =  1.0 * d2f_dn2_ab;
}

inline void derivs_DES1_pps_fon(const FONSnapshot& fons,
                                 std::vector<double>& dC,
                                 std::vector<double>& d2C) {
    dC .assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;
    const double fon_prod_ab    = n0_a * n0_b;
    const double df_interp_ab   = ::psi::reks::df_interp(fon_prod_ab);
    const double d2f_interp_ab  = ::psi::reks::d2f_interp(fon_prod_ab);

    const double dx_dn_ab  = n0_b - n0_a;
    const double d2x_dn2_ab = -2.0;
    const double df_dn_ab  = df_interp_ab * dx_dn_ab;
    const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab
                              + df_interp_ab * d2x_dn2_ab;

    dC [0] = -0.5;
    dC [1] =  0.5;
    dC [2] =  1.0 * df_dn_ab;
    dC [3] = -1.0 * df_dn_ab;
    d2C[2] =  1.0 * d2f_dn2_ab;
    d2C[3] = -1.0 * d2f_dn2_ab;
}

// ============================================================================
// StudioFns implementations
// ============================================================================

void compute_C_L(int K, const FONSnapshot& fons, std::vector<double>& C_L) {
    switch (K) {
        case 0: weights_PPS1(fons, C_L); break;
        case 1: weights_OSS1(fons, C_L); break;
        case 2: weights_DES1(fons, C_L); break;
        default: C_L.assign(N_MICROSTATES, 0.0); break;
    }
}

void compute_n_weight_derivs(int K, int g,
                              const FONSnapshot& fons,
                              std::vector<double>& dC,
                              std::vector<double>& d2C) {
    dC .assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    if (g != 0) return;  // (2,2) has only one n-geminal

    switch (K) {
        case 0: derivs_PPS1_pps_fon(fons, dC, d2C); break;
        case 1: /* OSS1 has no n-FON dependence */ break;
        case 2: derivs_DES1_pps_fon(fons, dC, d2C); break;
        default: break;
    }
}

void compute_m_weight_derivs(int /*K*/, int /*g*/,
                              const FONSnapshot& /*fons*/,
                              std::vector<double>& dC,
                              std::vector<double>& d2C) {
    // (2,2) has no m-FON dependence in C_L. Zero derivatives.
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);
}

const PairDeps* pair_deps_lookup(int K_i, int K_j) {
    if (K_i == 0 && K_j == 1) return &PAIR_DEPS_01;
    if (K_i == 1 && K_j == 0) return &PAIR_DEPS_01;
    if (K_i == 1 && K_j == 2) return &PAIR_DEPS_12;
    if (K_i == 2 && K_j == 1) return &PAIR_DEPS_12;
    return nullptr;
}

double compute_H_offdiag(int K_i, int K_j,
                          const FONSnapshot& fons,
                          const std::vector<double>& /*E_micro*/,
                          const std::vector<double>& /*deltas*/,
                          const std::vector<double>& lagrangians) {
    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;
    const double W_ab = lagrangians[0];

    // Symmetric: H[i,j] = H[j,i]
    int a = K_i, b = K_j;
    if (a > b) { int tmp = a; a = b; b = tmp; }

    if (a == 0 && b == 1) {
        return std::sqrt(n0_a) * W_ab - std::sqrt(n0_b) * W_ab;
    }
    if (a == 1 && b == 2) {
        return std::sqrt(n0_a) * W_ab + std::sqrt(n0_b) * W_ab;
    }
    // (0,2) PPS1-DES1 = 0; diagonals undefined here.
    return 0.0;
}

void compute_RDM_block(int K_i, int K_j,
                        const FONSnapshot& fons,
                        double* block_out, int N) {
    // Zero block.
    for (int i = 0; i < N * N; ++i) block_out[i] = 0.0;

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;

    int a = K_i, b = K_j;
    if (a > b) { int tmp = a; a = b; b = tmp; }

    if (a == 0 && b == 1) {
        // rho^[PPS1, OSS1] block. Caller mirrors to rho^[OSS1, PPS1].
        const double t = 0.5 * std::sqrt(n0_a) - 0.5 * std::sqrt(n0_b);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    } else if (a == 1 && b == 2) {
        // rho^[OSS1, DES1] block. Caller mirrors to rho^[DES1, OSS1].
        const double t = 0.5 * std::sqrt(n0_a) + 0.5 * std::sqrt(n0_b);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }
    // (0,2) PPS1-DES1: zero block.
}

bool has_b50_pair(int /*K_i*/, int /*K_j*/) {
    // (2,2) has no B50 scaling.
    return false;
}

void fill_SI_overlap(const FONSnapshot& fons,
                      std::vector<double>& S, int n) {
    std::fill(S.begin(), S.end(), 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;
    const double diag_pps_des = 0.5 * n0_a + 0.5 * n0_b;

    // Assumes K_indices = [0..n-1]: K=0 PPS1, K=1 OSS1, K=2 DES1.
    if (n >= 1) S[0 * n + 0] = diag_pps_des;     // PPS1
    if (n >= 2) S[1 * n + 1] = 1.0;              // OSS1
    if (n >= 3) S[2 * n + 2] = diag_pps_des;     // DES1
}

void fill_SI_RDM(const FONSnapshot& fons,
                  double* rho, int n_si, int n_active) {
    // Assumes K_indices = [0..n_si-1]. Diagonal blocks (i == j) are
    // produced by caller (adiabatic projection); we touch only off-diag.
    std::vector<double> block(static_cast<size_t>(n_active * n_active), 0.0);
    for (int i = 0; i < n_si; ++i) {
        for (int j = i + 1; j < n_si; ++j) {
            std::fill(block.begin(), block.end(), 0.0);
            compute_RDM_block(i, j, fons, block.data(), n_active);
            for (int p = 0; p < n_active; ++p) {
                for (int q = 0; q < n_active; ++q) {
                    const double v = block[p * n_active + q];
                    rho[((i * n_si + j) * n_active + p) * n_active + q] += v;
                    rho[((j * n_si + i) * n_active + p) * n_active + q] += v;
                }
            }
        }
    }
}

std::vector<std::pair<int,int>> get_active_eri_pairs() {
    // REKS(2,2) SI Hamiltonian uses pure FON + Lagrangian couplings; no (ij|kl) tiles.
    return {};
}

void compute_n_mixed_weight_derivs(int /*K*/, int /*g_i*/, int /*g_j*/,
                                    const FONSnapshot& /*fons*/,
                                    std::vector<double>& d2C_mixed) {
    // (2,2) has a single n-geminal; cross-derivative is identically zero.
    d2C_mixed.assign(N_MICROSTATES, 0.0);
}

void compute_m_mixed_weight_derivs(int /*K*/, int /*g_i*/, int /*g_j*/,
                                    const FONSnapshot& /*fons*/,
                                    std::vector<double>& d2C_mixed) {
    // (2,2) has a single m-geminal and OSS1 has no m-FON dependence.
    d2C_mixed.assign(N_MICROSTATES, 0.0);
}

// ============================================================================
// File-scope StudioData and StudioFns
// ============================================================================

const StudioData STUDIO_DATA = {
    N_MICROSTATES,
    N_CONFIGS,
    N_N_GEMINALS,
    N_M_GEMINALS,
    N_LAGRANGIAN_PAIRS,
    N_ACTIVE_ORBITALS,
    /*n_orbitals_per_geminal=*/2,
    MICROSTATES,
    N_GEMINAL_TEMPLATES,
    M_GEMINAL_TEMPLATES,
    LAGRANGIAN_PAIRS,
    DIAG_DEPS,
    CONFIG_NAMES,
    CONFIG_KINDS,
    IS_CONSTANT_K,
    /*n_delta_specs=*/0,
    /*delta_specs=*/nullptr,
    /*n_fock_microstate_Ls=*/0,
    /*fock_microstate_Ls=*/nullptr,
    /*si_cov_data=*/nullptr,
    /*si_cov_offsets=*/nullptr,
    /*n_b50_pairs=*/0,
    /*b50_pairs=*/nullptr,
    /*hs_microstate_L_table=*/nullptr,
};

const StudioFns STUDIO_FNS = {
    &compute_C_L,
    &compute_n_weight_derivs,
    &compute_m_weight_derivs,
    &pair_deps_lookup,
    &compute_H_offdiag,
    &compute_RDM_block,
    &has_b50_pair,
    &fill_SI_overlap,
    &fill_SI_RDM,
    &get_active_eri_pairs,
    &compute_n_mixed_weight_derivs,
    &compute_m_mixed_weight_derivs,
};

}  // namespace

StudioRef make_studio_reks22_scheme0_spin0() {
    return StudioRef{ Variant::Reks22_Scheme0_Spin0, &STUDIO_DATA, &STUDIO_FNS };
}

}  // namespace arch
}  // namespace reks
}  // namespace psi
