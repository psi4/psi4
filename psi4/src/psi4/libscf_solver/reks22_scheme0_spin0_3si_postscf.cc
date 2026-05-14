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
 * @file reks22_scheme0_spin0_3si_postscf.cc
 * @brief REKS(2,2) post-SCF: State Interaction Hamiltonian and SI output
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

#include <cmath>
#include <string>

#ifdef REKS_STUDIO_SELFCHECK
#include "reks22_scheme0_spin0.h"
#include <sstream>
#endif

namespace psi {
namespace reks {

#ifdef REKS_STUDIO_SELFCHECK
namespace {

inline arch::FONSnapshot studio_snapshot_22(const REKSActiveSpace& self) {
    arch::FONSnapshot fons;
    fons.n_fons.push_back({self.n_geminal(0).fon_p, self.n_geminal(0).fon_q});
    fons.m_fons.push_back({self.m_geminal(0).fon_p, self.m_geminal(0).fon_q});
    return fons;
}

inline const arch::StudioRef& studio_ref_22() {
    static const arch::StudioRef ref = arch::make_studio_reks22_scheme0_spin0();
    return ref;
}

inline void studio_check_scalar(double legacy, double studio,
                                 const char* tag, int K_i = -1, int K_j = -1) {
    const double diff = std::abs(legacy - studio);
    const double tol = 1e-13;
    if (diff > tol) {
        std::ostringstream oss;
        oss << "REKS Studio selfcheck FAIL [" << tag << "]";
        if (K_i >= 0) oss << " K_i=" << K_i;
        if (K_j >= 0) oss << " K_j=" << K_j;
        oss << ": legacy=" << legacy << " studio=" << studio
            << " |diff|=" << diff;
        throw PSIEXCEPTION(oss.str());
    }
}

inline void studio_check_vector(const std::vector<double>& legacy,
                                 const std::vector<double>& studio,
                                 const char* tag, int K = -1) {
    if (legacy.size() != studio.size()) {
        std::ostringstream oss;
        oss << "REKS Studio selfcheck FAIL [" << tag << "]";
        if (K >= 0) oss << " K=" << K;
        oss << ": legacy.size=" << legacy.size()
            << " studio.size=" << studio.size();
        throw PSIEXCEPTION(oss.str());
    }
    for (size_t i = 0; i < legacy.size(); ++i) {
        studio_check_scalar(legacy[i], studio[i], tag, K, static_cast<int>(i));
    }
}

inline void studio_check_derivs(const std::vector<double>& legacy_dC,
                                 const std::vector<double>& legacy_d2C,
                                 const std::vector<double>& studio_dC,
                                 const std::vector<double>& studio_d2C,
                                 const char* tag, int K, int g) {
    if (legacy_dC.size()  != studio_dC.size() ||
        legacy_d2C.size() != studio_d2C.size()) {
        std::ostringstream oss;
        oss << "REKS Studio selfcheck FAIL [" << tag << "] K=" << K << " g=" << g
            << ": size mismatch dC(" << legacy_dC.size() << " vs "
            << studio_dC.size() << ") d2C(" << legacy_d2C.size() << " vs "
            << studio_d2C.size() << ")";
        throw PSIEXCEPTION(oss.str());
    }
    for (size_t L = 0; L < legacy_dC.size(); ++L) {
        studio_check_scalar(legacy_dC[L],  studio_dC[L],
                             tag, K, static_cast<int>(L));
        studio_check_scalar(legacy_d2C[L], studio_d2C[L],
                             tag, K, static_cast<int>(L));
    }
}

}  // anonymous namespace
#endif  // REKS_STUDIO_SELFCHECK

// --- Section 1: Constructor ---

REKS22_Scheme0_Spin0_3SI::REKS22_Scheme0_Spin0_3SI(double w_pps, bool include_hs)
    : REKSGeneratedSpace(/*n_elec=*/2, /*n_orb=*/2,
                         /*n_micro=*/4, /*n_si=*/3, /*n_sa_micro=*/4,
                         /*n_sa_cfg=*/2, /*n_cfg=*/3, w_pps, /*scheme=*/0, include_hs) {
    n_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 1}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    m_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 1}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    units_ = {{2, {0, 1}, 0, 1}};
    lagrangian_pairs_ = {{0, 1}};
    init_microstates();
    finalize_hs();
}

// --- Section 2: Microstates ---

void REKS22_Scheme0_Spin0_3SI::init_microstates() {
    microstates_.resize(n_microstates());

    // --- Closed-shell (L=0-1) ---
    microstates_[0] = Microstate({1, 0}, {1, 0}, "|a,a_|");
    microstates_[1] = Microstate({0, 1}, {0, 1}, "|b,b_|");

    // --- Open-shell (L=2-3) ---
    microstates_[2] = Microstate({1, 0}, {0, 1}, "|a,b_|");
    microstates_[3] = Microstate({1, 1}, {0, 0}, "|a,b|");
}

// --- Section 3: Configuration Weights ---

void REKS22_Scheme0_Spin0_3SI::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_DES1(C_L); break;
        case 3: compute_weights_HS(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS22_Scheme0_Spin0_3SI::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_b = n_geminals_[0].fon_q;
    const double f_interp_ab = f_interp(n0_a * n0_b);

    C_L[0] = 0.5 * n0_a;
    C_L[1] = 0.5 * n0_b;
    C_L[2] = -1.0 * f_interp_ab;
    C_L[3] = 1.0 * f_interp_ab;

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> studio_C_L;
        studio_ref_22().fns->compute_C_L(0, studio_snapshot_22(*this), studio_C_L);
        studio_check_vector(C_L, studio_C_L, "compute_weights_PPS1", 0);
    }
#endif
}

void REKS22_Scheme0_Spin0_3SI::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    C_L[2] = 2.0;
    C_L[3] = -1.0;

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> studio_C_L;
        studio_ref_22().fns->compute_C_L(1, studio_snapshot_22(*this), studio_C_L);
        studio_check_vector(C_L, studio_C_L, "compute_weights_OSS1", 1);
    }
#endif
}

// --- Section 4: Weight Derivatives w.r.t. n-layer FONs ---

void REKS22_Scheme0_Spin0_3SI::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 3: compute_weight_derivs_HS(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS22_Scheme0_Spin0_3SI::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    if (pair_idx == 0) {
        const double n0_a = n_geminals_[0].fon_p;
        const double n0_b = n_geminals_[0].fon_q;
        const double fon_prod_ab = n0_a * n0_b;

        const double df_interp_ab = df_interp(fon_prod_ab);
        const double d2f_interp_ab = d2f_interp(fon_prod_ab);

        const double dx_dn_ab = n0_b - n0_a;
        const double d2x_dn2_ab = -2.0;
        const double df_dn_ab = df_interp_ab * dx_dn_ab;
        const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab + df_interp_ab * d2x_dn2_ab;

        dC_dfon[0] = 0.5;
        dC_dfon[1] = -0.5;
        dC_dfon[2] = -1.0 * df_dn_ab;
        dC_dfon[3] = 1.0 * df_dn_ab;
        d2C_dfon2[2] = -1.0 * d2f_dn2_ab;
        d2C_dfon2[3] = 1.0 * d2f_dn2_ab;
    }

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> sdC, sd2C;
        studio_ref_22().fns->compute_n_weight_derivs(
            0, pair_idx, studio_snapshot_22(*this), sdC, sd2C);
        studio_check_derivs(dC_dfon, d2C_dfon2, sdC, sd2C,
                             "3SI::compute_weight_derivs_PPS1", 0, pair_idx);
    }
#endif
}

// OSS1: n-layer derivative is zero; m-layer derivative in OSS1_oss_fon().
void REKS22_Scheme0_Spin0_3SI::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> sdC, sd2C;
        studio_ref_22().fns->compute_n_weight_derivs(
            1, 0, studio_snapshot_22(*this), sdC, sd2C);
        studio_check_derivs(dC_dfon, d2C_dfon2, sdC, sd2C,
                             "3SI::compute_weight_derivs_OSS1", 1, 0);
    }
#endif
}

// --- Section 5: Per-config FON derivatives (n-FON) ---

void REKS22_Scheme0_Spin0_3SI::compute_weight_derivs_PPS1_pps_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_b = n_geminals_[0].fon_q;
    const double fon_prod_ab = n0_a * n0_b;

    const double df_interp_ab = df_interp(fon_prod_ab);
    const double d2f_interp_ab = d2f_interp(fon_prod_ab);

    const double dx_dn_ab = n0_b - n0_a;
    const double d2x_dn2_ab = -2.0;
    const double df_dn_ab = df_interp_ab * dx_dn_ab;
    const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab + df_interp_ab * d2x_dn2_ab;

    dC_dfon[0] = 0.5;
    dC_dfon[1] = -0.5;
    dC_dfon[2] = -1.0 * df_dn_ab;
    dC_dfon[3] = 1.0 * df_dn_ab;
    d2C_dfon2[2] = -1.0 * d2f_dn2_ab;
    d2C_dfon2[3] = 1.0 * d2f_dn2_ab;

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> sdC, sd2C;
        studio_ref_22().fns->compute_n_weight_derivs(
            0, 0, studio_snapshot_22(*this), sdC, sd2C);
        studio_check_derivs(dC_dfon, d2C_dfon2, sdC, sd2C,
                             "3SI::compute_weight_derivs_PPS1_pps_fon", 0, 0);
    }
#endif
}

void REKS22_Scheme0_Spin0_3SI::compute_weight_derivs_DES1_pps_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_b = n_geminals_[0].fon_q;
    const double fon_prod_ab = n0_a * n0_b;

    const double df_interp_ab = df_interp(fon_prod_ab);
    const double d2f_interp_ab = d2f_interp(fon_prod_ab);

    const double dx_dn_ab = n0_b - n0_a;
    const double d2x_dn2_ab = -2.0;
    const double df_dn_ab = df_interp_ab * dx_dn_ab;
    const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab + df_interp_ab * d2x_dn2_ab;

    dC_dfon[0] = -0.5;
    dC_dfon[1] = 0.5;
    dC_dfon[2] = 1.0 * df_dn_ab;
    dC_dfon[3] = -1.0 * df_dn_ab;
    d2C_dfon2[2] = 1.0 * d2f_dn2_ab;
    d2C_dfon2[3] = -1.0 * d2f_dn2_ab;

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> sdC, sd2C;
        studio_ref_22().fns->compute_n_weight_derivs(
            2, 0, studio_snapshot_22(*this), sdC, sd2C);
        studio_check_derivs(dC_dfon, d2C_dfon2, sdC, sd2C,
                             "3SI::compute_weight_derivs_DES1_pps_fon", 2, 0);
    }
#endif
}

// ============================================================================
// Import SA state from SA module
// ============================================================================

void REKS22_Scheme0_Spin0_3SI::import_sa_state(const REKSActiveSpace& sa) {
    // Copy SA-owned geminal range [0, 1).
    for (int p = 0; p < 1; ++p) {
        n_geminals_[0 + p] = sa.n_geminal(p);
        m_geminals_[0 + p] = sa.m_geminal(p);
    }
    lagrangians_ = sa.get_lagrangians();
}

// ============================================================================
// SI-only Configuration Weights
// ============================================================================

void REKS22_Scheme0_Spin0_3SI::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_b = n_geminals_[0].fon_q;
    const double f_interp_ab = f_interp(n0_a * n0_b);

    C_L[0] = 0.5 * n0_b;
    C_L[1] = 0.5 * n0_a;
    C_L[2] = +1.0 * f_interp_ab;
    C_L[3] = -1.0 * f_interp_ab;

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> studio_C_L;
        studio_ref_22().fns->compute_C_L(2, studio_snapshot_22(*this), studio_C_L);
        studio_check_vector(C_L, studio_C_L, "compute_weights_DES1", 2);
    }
#endif
}

// --- Per-geminal n-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::NWeightContribution>
REKS22_Scheme0_Spin0_3SI::compute_n_weight_derivs(int g) const {
    std::vector<NWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 2;
                compute_weight_derivs_DES1_pps_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            return {};
    }
}

void REKS22_Scheme0_Spin0_3SI::compute_n_geminal_energy_derivs(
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
// State Interaction Hamiltonian
// ============================================================================

void REKS22_Scheme0_Spin0_3SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
#ifdef REKS_STUDIO_SELFCHECK
    const std::vector<double>& E_micro,
#else
    const std::vector<double>& /*E_micro*/,
#endif
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& lagrangians,
    const std::vector<int>& /*active_mo_indices*/,
    const ActiveEriTiles& /*active_eri*/) const {

    // REKS(2,2) off-diagonal SI: pure epsilon couplings, no Delta integrals
    double W_ab = lagrangians[0];

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[0].fon_q;

    // ========================================================================
    // H[0][1]: PPS1-OSS1 coupling
    // ========================================================================
    double H0_1 = std::sqrt(n0_a) * W_ab
                   - std::sqrt(n0_b) * W_ab;
    H[0 * n + 1] = H[1 * n + 0] = H0_1;

    // H[0][2]: PPS1-DES1 = 0
    H[0 * n + 2] = H[2 * n + 0] = 0.0;

    // ========================================================================
    // H[1][2]: OSS1-DES1 coupling
    // ========================================================================
    double H1_2 = std::sqrt(n0_a) * W_ab
                   + std::sqrt(n0_b) * W_ab;
    H[1 * n + 2] = H[2 * n + 1] = H1_2;

#ifdef REKS_STUDIO_SELFCHECK
    {
        const auto fons = studio_snapshot_22(*this);
        const std::vector<double> deltas;
        const std::pair<int,int> pairs[] = { {0, 1}, {0, 2}, {1, 2} };
        for (auto pp : pairs) {
            int Ki = pp.first, Kj = pp.second;
            const double studio_H = studio_ref_22().fns->compute_H_offdiag(
                Ki, Kj, fons, E_micro, deltas, lagrangians);
            studio_check_scalar(H[Ki * n + Kj], studio_H, "fill_SI_hamiltonian", Ki, Kj);
            studio_check_scalar(H[Kj * n + Ki], studio_H, "fill_SI_hamiltonian(sym)", Kj, Ki);
        }
    }
#endif
}

// ============================================================================
// Diabatic 1-RDM (off-diagonal blocks)
// ============================================================================

void REKS22_Scheme0_Spin0_3SI::fill_diabatic_RDM(
    std::vector<double>& rho, int n_si, int n_active) const {

#ifdef REKS_STUDIO_SELFCHECK
    const std::vector<double> rho_before_studio_selfcheck = rho;
#endif

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[0].fon_q;

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS1] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = 0.5 * std::sqrt(n0_a)
                   - 0.5 * std::sqrt(n0_b);
        rho[((0 * n_si + 1) * n_active + 0) * n_active + 1] += t;
        rho[((1 * n_si + 0) * n_active + 0) * n_active + 1] += t;
        rho[((0 * n_si + 1) * n_active + 1) * n_active + 0] += t;
        rho[((1 * n_si + 0) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES1] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = 0.5 * std::sqrt(n0_a)
                   + 0.5 * std::sqrt(n0_b);
        rho[((1 * n_si + 2) * n_active + 0) * n_active + 1] += t;
        rho[((2 * n_si + 1) * n_active + 0) * n_active + 1] += t;
        rho[((1 * n_si + 2) * n_active + 1) * n_active + 0] += t;
        rho[((2 * n_si + 1) * n_active + 1) * n_active + 0] += t;
    }

#ifdef REKS_STUDIO_SELFCHECK
    {
        const auto fons = studio_snapshot_22(*this);
        std::vector<double> studio_block(static_cast<size_t>(n_active * n_active), 0.0);
        const std::pair<int,int> pairs[] = { {0, 1}, {0, 2}, {1, 2} };
        for (auto pp : pairs) {
            int Ki = pp.first, Kj = pp.second;
            std::fill(studio_block.begin(), studio_block.end(), 0.0);
            studio_ref_22().fns->compute_RDM_block(
                Ki, Kj, fons, studio_block.data(), n_active);
            for (int p = 0; p < n_active; ++p) {
                for (int q = 0; q < n_active; ++q) {
                    const size_t i_ij = ((Ki * n_si + Kj) * n_active + p) * n_active + q;
                    const size_t i_ji = ((Kj * n_si + Ki) * n_active + p) * n_active + q;
                    const double delta_ij = rho[i_ij] - rho_before_studio_selfcheck[i_ij];
                    const double delta_ji = rho[i_ji] - rho_before_studio_selfcheck[i_ji];
                    const double studio_val = studio_block[p * n_active + q];
                    studio_check_scalar(delta_ij, studio_val, "fill_diabatic_RDM(ij)", Ki, Kj);
                    studio_check_scalar(delta_ji, studio_val, "fill_diabatic_RDM(ji)", Kj, Ki);
                }
            }
        }

        // Tensor-level cross-check: Studio fill_SI_RDM must reproduce the same
        // delta tensor as the legacy fill_diabatic_RDM applied above.
        std::vector<double> studio_rho(rho.size(), 0.0);
        studio_ref_22().fns->fill_SI_RDM(fons, studio_rho.data(), n_si, n_active);
        for (size_t idx = 0; idx < rho.size(); ++idx) {
            const double delta_legacy = rho[idx] - rho_before_studio_selfcheck[idx];
            studio_check_scalar(delta_legacy, studio_rho[idx],
                                 "3SI::fill_SI_RDM(tensor)");
        }
    }
#endif

}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS22_Scheme0_Spin0_3SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[0].fon_q;
    // S[0][0]: PPS1
    double diag_0 = 0.5 * n0_a
                    + 0.5 * n0_b;
    S[0 * n + 0] = diag_0;
    // S[1][1]: OSS1
    S[1 * n + 1] = 1.0;
    // S[2][2]: DES1
    double diag_2 = 0.5 * n0_a
                    + 0.5 * n0_b;
    S[2 * n + 2] = diag_2;

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> studio_S(static_cast<size_t>(n * n), 0.0);
        studio_ref_22().fns->fill_SI_overlap(studio_snapshot_22(*this), studio_S, n);
        studio_check_vector(S, studio_S, "3SI::fill_SI_overlap");
    }
#endif
}

}  // namespace reks
}  // namespace psi
