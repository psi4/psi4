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
 * @file reks22_scheme0_spin0_2sa_scf.cc
 * @brief REKS(2,2) SA module: microstates, weights, weight derivatives (SCF only)
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include "psi4/libpsi4util/exception.h"

#include <cmath>

#ifdef REKS_STUDIO_SELFCHECK
#include "reks22_scheme0_spin0.h"
#include <sstream>
#endif

namespace psi {
namespace reks {

#ifdef REKS_STUDIO_SELFCHECK
namespace {

inline arch::FONSnapshot studio_snapshot_22_sa(const REKSActiveSpace& self) {
    arch::FONSnapshot fons;
    fons.n_fons.push_back({self.n_geminal(0).fon_p, self.n_geminal(0).fon_q});
    fons.m_fons.push_back({self.m_geminal(0).fon_p, self.m_geminal(0).fon_q});
    return fons;
}

inline const arch::StudioRef& studio_ref_22_sa() {
    static const arch::StudioRef ref = arch::make_studio_reks22_scheme0_spin0();
    return ref;
}

inline void studio_check_vector_sa(const std::vector<double>& legacy,
                                    const std::vector<double>& studio,
                                    const char* tag, int K) {
    if (legacy.size() != studio.size()) {
        std::ostringstream oss;
        oss << "REKS Studio selfcheck FAIL [" << tag << "] K=" << K
            << ": legacy.size=" << legacy.size()
            << " studio.size=" << studio.size();
        throw PSIEXCEPTION(oss.str());
    }
    const double tol = 1e-13;
    for (size_t i = 0; i < legacy.size(); ++i) {
        const double diff = std::abs(legacy[i] - studio[i]);
        if (diff > tol) {
            std::ostringstream oss;
            oss << "REKS Studio selfcheck FAIL [" << tag << "] K=" << K
                << " L=" << i << ": legacy=" << legacy[i]
                << " studio=" << studio[i] << " |diff|=" << diff;
            throw PSIEXCEPTION(oss.str());
        }
    }
}

inline void studio_check_derivs_sa(const std::vector<double>& legacy_dC,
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
    const double tol = 1e-13;
    for (size_t L = 0; L < legacy_dC.size(); ++L) {
        const double d1 = std::abs(legacy_dC[L]  - studio_dC[L]);
        const double d2 = std::abs(legacy_d2C[L] - studio_d2C[L]);
        if (d1 > tol || d2 > tol) {
            std::ostringstream oss;
            oss << "REKS Studio selfcheck FAIL [" << tag << "] K=" << K
                << " g=" << g << " L=" << L
                << ": legacy(dC=" << legacy_dC[L] << ",d2C=" << legacy_d2C[L]
                << ") studio(dC=" << studio_dC[L] << ",d2C=" << studio_d2C[L]
                << ") |diff|=(" << d1 << "," << d2 << ")";
            throw PSIEXCEPTION(oss.str());
        }
    }
}

}  // anonymous namespace
#endif  // REKS_STUDIO_SELFCHECK

// --- Section 1: Constructor ---

REKS22_Scheme0_Spin0_2SA::REKS22_Scheme0_Spin0_2SA(double w_pps, bool include_hs)
    : REKSGeneratedSpace(/*n_elec=*/2, /*n_orb=*/2,
                         /*n_micro=*/4, /*n_si=*/0, /*n_sa_micro=*/4,
                         /*n_sa_cfg=*/2, /*n_cfg=*/2, w_pps, /*scheme=*/0, include_hs) {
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

void REKS22_Scheme0_Spin0_2SA::init_microstates() {
    microstates_.resize(n_microstates());

    // --- Closed-shell (L=0-1) ---
    microstates_[0] = Microstate({1, 0}, {1, 0}, "|a,a_|");
    microstates_[1] = Microstate({0, 1}, {0, 1}, "|b,b_|");

    // --- Open-shell (L=2-3) ---
    microstates_[2] = Microstate({1, 0}, {0, 1}, "|a,b_|");
    microstates_[3] = Microstate({1, 1}, {0, 0}, "|a,b|");
}

// --- Section 3: Configuration Weights ---

void REKS22_Scheme0_Spin0_2SA::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_HS(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS22_Scheme0_Spin0_2SA::compute_weights_PPS1(std::vector<double>& C_L) const {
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
        studio_ref_22_sa().fns->compute_C_L(0, studio_snapshot_22_sa(*this), studio_C_L);
        studio_check_vector_sa(C_L, studio_C_L, "2SA::compute_weights_PPS1", 0);
    }
#endif
}

void REKS22_Scheme0_Spin0_2SA::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    C_L[2] = 2.0;
    C_L[3] = -1.0;

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> studio_C_L;
        studio_ref_22_sa().fns->compute_C_L(1, studio_snapshot_22_sa(*this), studio_C_L);
        studio_check_vector_sa(C_L, studio_C_L, "2SA::compute_weights_OSS1", 1);
    }
#endif
}

// --- Section 4: Weight Derivatives w.r.t. n-layer FONs ---

void REKS22_Scheme0_Spin0_2SA::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_HS(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS22_Scheme0_Spin0_2SA::compute_weight_derivs_PPS1(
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
        studio_ref_22_sa().fns->compute_n_weight_derivs(
            0, pair_idx, studio_snapshot_22_sa(*this), sdC, sd2C);
        studio_check_derivs_sa(dC_dfon, d2C_dfon2, sdC, sd2C,
                                "2SA::compute_weight_derivs_PPS1", 0, pair_idx);
    }
#endif
}

// OSS1: n-layer derivative is zero; m-layer derivative in OSS1_oss_fon().
void REKS22_Scheme0_Spin0_2SA::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

#ifdef REKS_STUDIO_SELFCHECK
    {
        std::vector<double> sdC, sd2C;
        studio_ref_22_sa().fns->compute_n_weight_derivs(
            1, 0, studio_snapshot_22_sa(*this), sdC, sd2C);
        studio_check_derivs_sa(dC_dfon, d2C_dfon2, sdC, sd2C,
                                "2SA::compute_weight_derivs_OSS1", 1, 0);
    }
#endif
}

// --- Section 5: Per-config FON derivatives (n-FON) ---

void REKS22_Scheme0_Spin0_2SA::compute_weight_derivs_PPS1_pps_fon(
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
        studio_ref_22_sa().fns->compute_n_weight_derivs(
            0, 0, studio_snapshot_22_sa(*this), sdC, sd2C);
        studio_check_derivs_sa(dC_dfon, d2C_dfon2, sdC, sd2C,
                                "2SA::compute_weight_derivs_PPS1_pps_fon", 0, 0);
    }
#endif
}

// --- Per-geminal n-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::NWeightContribution>
REKS22_Scheme0_Spin0_2SA::compute_n_weight_derivs(int g) const {
    std::vector<NWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            return {};
    }
}

void REKS22_Scheme0_Spin0_2SA::compute_n_geminal_energy_derivs(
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
// Pure-virtual SI methods inherited from REKSActiveSpace
// (SA module never executes the SI path; throw to fail loudly if called)
// ============================================================================

void REKS22_Scheme0_Spin0_2SA::fill_SI_hamiltonian(
    std::vector<double>& /*H*/, int /*n*/,
    const std::vector<double>& /*E_micro*/,
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& /*lagrangians*/,
    const std::vector<int>& /*active_mo_indices*/,
    const ActiveEriTiles& /*active_eri*/) const {
    throw PSIEXCEPTION("REKS22_Scheme0_Spin0_2SA: SA module has no SI Hamiltonian");
}

}  // namespace reks
}  // namespace psi
