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

constexpr int N_MICROSTATES          = 4;
constexpr int N_CONFIGS              = 3;
constexpr int N_N_GEMINALS           = 1;
constexpr int N_M_GEMINALS           = 1;
constexpr int N_LAGRANGIAN_PAIRS     = 1;
constexpr int N_ACTIVE_ORBITALS      = 2;
constexpr int N_ORBITALS_PER_GEMINAL = 2;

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

static const DiagDeps DIAG_DEPS[N_CONFIGS] = {
    /* K=0 PPS1 */ {{0, 1, 2, 3}, {0}, {} },
    /* K=1 OSS1 */ {{2, 3}, {}, {} },
    /* K=2 DES1 */ {{0, 1, 2, 3}, {0}, {} },
};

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
    C_L[3] = 1.0 * f_interp_ab;
}

inline void derivs_PPS1_n_g0(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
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

    dC[0]  = 0.5;
    dC[1]  = -0.5;
    dC[2]  = -1.0 * df_dn_ab;
    dC[3]  = 1.0 * df_dn_ab;
    d2C[2] = -1.0 * d2f_dn2_ab;
    d2C[3] = 1.0 * d2f_dn2_ab;
}

inline void weights_OSS1(const FONSnapshot& /*fons*/, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);
    C_L[2] = 2.0;
    C_L[3] = -1.0;
}

inline void weights_DES1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;
    const double f_interp_ab = ::psi::reks::f_interp(n0_a * n0_b);

    C_L[0] = 0.5 * n0_b;
    C_L[1] = 0.5 * n0_a;
    C_L[2] = 1.0 * f_interp_ab;
    C_L[3] = -1.0 * f_interp_ab;
}

inline void derivs_DES1_n_g0(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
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

    dC[0]  = -0.5;
    dC[1]  = 0.5;
    dC[2]  = 1.0 * df_dn_ab;
    dC[3]  = -1.0 * df_dn_ab;
    d2C[2] = 1.0 * d2f_dn2_ab;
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
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    if (K == 0 && g == 0) { derivs_PPS1_n_g0(fons, dC, d2C); return; }
    if (K == 2 && g == 0) { derivs_DES1_n_g0(fons, dC, d2C); return; }
}

void compute_m_weight_derivs(int K, int g,
                              const FONSnapshot& fons,
                              std::vector<double>& dC,
                              std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    (void)K; (void)g; (void)fons;
}

void compute_n_mixed_weight_derivs(int K, int g_i, int g_j,
                              const FONSnapshot& fons,
                              std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);
    if (g_i == g_j) return;
    int a = g_i, b = g_j;
    if (a > b) std::swap(a, b);

    (void)K; (void)a; (void)b; (void)fons;
}

void compute_m_mixed_weight_derivs(int K, int g_i, int g_j,
                              const FONSnapshot& fons,
                              std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);
    if (g_i == g_j) return;
    int a = g_i, b = g_j;
    if (a > b) std::swap(a, b);

    (void)K; (void)a; (void)b; (void)fons;
}

static const PairDeps PAIR_DEPS_0_1 = { {}, {0}, {}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_1_2 = { {}, {0}, {}, {}, {0}, {} };

const PairDeps* pair_deps_lookup(int K_i, int K_j) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);

    if (a == 0 && b == 1) return &PAIR_DEPS_0_1;
    if (a == 1 && b == 2) return &PAIR_DEPS_1_2;
    return nullptr;
}

double compute_H_offdiag(int K_i, int K_j,
                          const FONSnapshot& fons,
                          const std::vector<double>& /*E_micro*/,
                          const std::vector<double>& /*deltas*/,
                          const std::vector<double>& lagrangians) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;

    const double W_ab = lagrangians[0];

    if (a == 0 && b == 1) {
        return std::sqrt(n0_a) * W_ab - std::sqrt(n0_b) * W_ab;
    }
    if (a == 1 && b == 2) {
        return std::sqrt(n0_b) * W_ab + std::sqrt(n0_a) * W_ab;
    }
    return 0.0;
}

void compute_RDM_block(int K_i, int K_j,
                        const FONSnapshot& fons,
                        double* block_out, int N) {
    for (int i = 0; i < N * N; ++i) block_out[i] = 0.0;

    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;

    if (a == 0 && b == 1) {
        const double t = 0.5 * std::sqrt(n0_a) - 0.5 * std::sqrt(n0_b);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 1 && b == 2) {
        const double t = 0.5 * std::sqrt(n0_a) + 0.5 * std::sqrt(n0_b);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }
}

void fill_SI_overlap(const FONSnapshot& fons,
                    std::vector<double>& S, int n) {
    std::fill(S.begin(), S.end(), 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[0].q;

    // S[0][0]: PPS1
    S[0 * n + 0] = 0.5 * n0_a + 0.5 * n0_b;

    // S[1][1]: OSS1
    S[1 * n + 1] = 1.0;

    // S[2][2]: DES1
    S[2 * n + 2] = 0.5 * n0_a + 0.5 * n0_b;
}

void fill_SI_RDM(const FONSnapshot& fons,
                double* rho, int n_si, int n_active) {
    std::fill(rho, rho + n_si * n_si * n_active * n_active, 0.0);

    std::vector<double> block(n_active * n_active, 0.0);
    for (int i = 0; i < n_si; ++i) {
        for (int j = i + 1; j < n_si; ++j) {
            compute_RDM_block(i, j, fons, block.data(), n_active);
            for (int p = 0; p < n_active; ++p) {
                for (int q = 0; q < n_active; ++q) {
                    double v = block[p * n_active + q];
                    if (v == 0.0) continue;
                    rho[((i * n_si + j) * n_active + p) * n_active + q] += v;
                    rho[((j * n_si + i) * n_active + p) * n_active + q] += v;
                }
            }
        }
    }
}

std::vector<std::pair<int,int>> get_active_eri_pairs() {
    return {};
}

bool has_b50_pair(int K_i, int K_j) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);
    (void)a; (void)b;
    return false;
}

// ============================================================================
// Post-dispatch metadata tables
// ============================================================================

constexpr int N_DELTAS = 0;

constexpr int N_FOCK_LS = 0;

constexpr int SI_COV_DATA[10] = { 0, 1, 2, 3, 2, 3, 0, 1, 2, 3 };
constexpr int SI_COV_OFFSETS[N_CONFIGS + 1] = { 0, 4, 6, 10 };

constexpr int N_B50_PAIRS = 0;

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
    N_ORBITALS_PER_GEMINAL,
    MICROSTATES,
    N_GEMINAL_TEMPLATES,
    M_GEMINAL_TEMPLATES,
    LAGRANGIAN_PAIRS,
    DIAG_DEPS,
    N_DELTAS,
    nullptr,
    N_FOCK_LS,
    nullptr,
    SI_COV_DATA,
    SI_COV_OFFSETS,
    N_B50_PAIRS,
    nullptr,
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
