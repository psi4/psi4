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

#include "reks_scf.h"

#include "reks_math.h"

#include "psi4/libfock/jk.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cstddef>
#include <set>
#include <string>

namespace psi {
namespace reks {
namespace scf {

void compute_weights(const studio::Reel&       reel,
                     const studio::Cassette&   sa_cassette,
                     std::vector<double>&    C_L) {
    const int n_micro_studio = sa_cassette.n_catalog_microstates();
    C_L.assign(static_cast<size_t>(n_micro_studio), 0.0);

    thread_local std::vector<double> C_K;
    if (static_cast<int>(C_K.size()) < n_micro_studio) C_K.resize(n_micro_studio);
    const int n_K = static_cast<int>(sa_cassette.K_indices.size());
    for (int i = 0; i < n_K; ++i) {
        const int    K   = sa_cassette.K_indices[i];
        const double w_K = sa_cassette.K_weights[i];
        sa_cassette.compute_C_L(K, reel.fon_state, C_K);
        for (int L : sa_cassette.config_microstate_writes(K))
            C_L[L] += w_K * C_K[L];
    }
}

void compute_n_target_gradient(const studio::Reel&          reel,
                               const studio::Cassette&      sa_cassette,
                               const std::vector<double>& E_L,
                               std::vector<double>&       grad) {
    const int n_micro_studio = sa_cassette.n_catalog_microstates();
    const int n_p            = sa_cassette.n_n_geminals();
    grad.assign(static_cast<size_t>(n_p), 0.0);

    thread_local std::vector<double> dC, d2C, dC_acc;
    if (static_cast<int>(dC.size())     < n_micro_studio) dC.resize(n_micro_studio);
    if (static_cast<int>(d2C.size())    < n_micro_studio) d2C.resize(n_micro_studio);
    if (static_cast<int>(dC_acc.size()) < n_micro_studio) dC_acc.resize(n_micro_studio);
    const int n_K = static_cast<int>(sa_cassette.K_indices.size());
    for (int p = 0; p < n_p; ++p) {
        for (int L : sa_cassette.microstates()) dC_acc[L] = 0.0;
        for (int i = 0; i < n_K; ++i) {
            const int    K   = sa_cassette.K_indices[i];
            const double w_K = sa_cassette.K_weights[i];
            sa_cassette.compute_n_weight_derivs(K, p, reel.fon_state, dC, d2C);
            for (int L : sa_cassette.config_microstate_writes(K))
                dC_acc[L] += w_K * dC[L];
        }
        double g_p = 0.0;
        for (int L : sa_cassette.microstates())
            g_p += dC_acc[L] * E_L[L];
        grad[p] = g_p;
    }
    // HS contributes zero to derivatives (HS microstate has no FON dep).
}

void compute_n_target_hessian(const studio::Reel&          reel,
                              const studio::Cassette&      sa_cassette,
                              const std::vector<double>& E_L,
                              std::vector<double>&       H) {
    const int n_micro_studio = sa_cassette.n_catalog_microstates();
    const int n_p            = sa_cassette.n_n_geminals();
    H.assign(static_cast<size_t>(n_p) * static_cast<size_t>(n_p), 0.0);

    thread_local std::vector<double> dC, d2C, d2C_acc, d2C_mix;
    if (static_cast<int>(dC.size())      < n_micro_studio) dC.resize(n_micro_studio);
    if (static_cast<int>(d2C.size())     < n_micro_studio) d2C.resize(n_micro_studio);
    if (static_cast<int>(d2C_acc.size()) < n_micro_studio) d2C_acc.resize(n_micro_studio);
    if (static_cast<int>(d2C_mix.size()) < n_micro_studio) d2C_mix.resize(n_micro_studio);
    const int n_K = static_cast<int>(sa_cassette.K_indices.size());

    // Diagonal H[p,p] = sum_L (d2 C_L / dn_p^2) * E_L[L].
    for (int p = 0; p < n_p; ++p) {
        for (int L : sa_cassette.microstates()) d2C_acc[L] = 0.0;
        for (int i = 0; i < n_K; ++i) {
            const int    K   = sa_cassette.K_indices[i];
            const double w_K = sa_cassette.K_weights[i];
            sa_cassette.compute_n_weight_derivs(K, p, reel.fon_state, dC, d2C);
            for (int L : sa_cassette.config_microstate_writes(K))
                d2C_acc[L] += w_K * d2C[L];
        }
        double H_pp = 0.0;
        for (int L : sa_cassette.microstates())
            H_pp += d2C_acc[L] * E_L[L];
        H[p * n_p + p] = H_pp;
    }

    // Off-diagonal H[p,q] from mixed second derivatives.
    for (int p = 0; p < n_p; ++p) {
        for (int q = p + 1; q < n_p; ++q) {
            for (int L : sa_cassette.microstates()) d2C_acc[L] = 0.0;
            for (int i = 0; i < n_K; ++i) {
                const int    K   = sa_cassette.K_indices[i];
                const double w_K = sa_cassette.K_weights[i];
                sa_cassette.compute_n_mixed_weight_derivs(K, p, q,
                                                      reel.fon_state,
                                                      d2C_mix);
                for (int L : sa_cassette.config_microstate_writes(K))
                    d2C_acc[L] += w_K * d2C_mix[L];
            }
            double H_pq = 0.0;
            for (int L : sa_cassette.microstates())
                H_pq += d2C_acc[L] * E_L[L];
            H[p * n_p + q] = H_pq;
            H[q * n_p + p] = H_pq;
        }
    }
}

double compute_E_SA(const studio::Cassette&      sa_cassette,
                    const std::vector<double>& E_L,
                    const std::vector<double>& C_L) {
    double E_SA = 0.0;
    for (int L : sa_cassette.microstates()) E_SA += C_L[L] * E_L[L];
    return E_SA;
}

void compute_all_f_eff(const studio::Cassette&     sa_cassette,
                       const studio::FONSnapshot&  fons,
                       std::vector<double>&        f_eff) {
    const int n_micro  = sa_cassette.n_catalog_microstates();
    const int n_active = sa_cassette.n_active_orbitals();
    const int n_K      = static_cast<int>(sa_cassette.K_indices.size());

    // C_K[K] depends only on fons, not on the orbital, so compute it once per
    // config and reuse across all orbitals (otherwise compute_C_L would run
    // n_active times more than needed).
    thread_local std::vector<std::vector<double>> C_K_cache;
    if (static_cast<int>(C_K_cache.size()) < n_K) C_K_cache.resize(n_K);
    for (int i = 0; i < n_K; ++i) {
        if (static_cast<int>(C_K_cache[i].size()) < n_micro)
            C_K_cache[i].resize(n_micro);
        sa_cassette.compute_C_L(sa_cassette.K_indices[i], fons, C_K_cache[i]);
    }

    f_eff.assign(n_active, 0.0);
    for (int orbital_idx = 0; orbital_idx < n_active; ++orbital_idx) {
        double fe = 0.0;
        for (int i = 0; i < n_K; ++i) {
            const double w_K = sa_cassette.K_weights[i];
            const std::vector<double>& C_K = C_K_cache[i];
            double occ = 0.0;
            for (int L : sa_cassette.config_microstate_writes(sa_cassette.K_indices[i])) {
                const auto& m = sa_cassette.microstate(L);
                occ += C_K[L] * static_cast<double>(
                           m.alpha[orbital_idx] + m.beta[orbital_idx]);
            }
            fe += w_K * occ;
        }
        f_eff[orbital_idx] = 0.5 * fe;
    }
}

MicrostateEnergy microstate_energy(const studio::Reel& reel, int L,
                                   int alpha_idx, int beta_idx,
                                   const SharedMatrix& H, double E_nuc,
                                   bool apply_xc) {
    const SharedMatrix& Da = reel.base_densities[alpha_idx];
    const SharedMatrix& Db = reel.base_densities[beta_idx];

    MicrostateEnergy e;
    e.E_1e = Da->vector_dot(H) + Db->vector_dot(H);
    e.E_2e = 0.5 * (reel.E_Fa_L[L] + reel.E_Fb_L[L] - e.E_1e);
    e.xc_correction = apply_xc
        ? reel.E_xc_L[L] - 0.5 * (reel.tr_D_Vxc_a_L[L] + reel.tr_D_Vxc_b_L[L])
        : 0.0;
    e.total = e.E_1e + e.E_2e + E_nuc + e.xc_correction;
    return e;
}

void build_base_densities(const studio::Cassette&   cassette,
                          const std::vector<int>& referenced_bitmasks,
                          studio::Reel&             reel,
                          int                     Ncore,
                          const std::vector<int>& active_mo,
                          const SharedMatrix&     Ca) {
    const int nso      = Ca->rowspi()[0];
    const int nmo      = Ca->colspi()[0];
    const int n_active = cassette.n_active_orbitals();
    double**  Cp       = Ca->pointer(0);

    // Pattern 0 = core only (D = C_core C_core^T). Always built: it is the seed
    // copied into every other pattern, whether or not 0 is itself referenced.
    reel.base_densities[0]->zero();
    if (Ncore > 0) {
        double** Dp = reel.base_densities[0]->pointer(0);
        C_DGEMM('N', 'T', nso, nso, Ncore, 1.0, Cp[0], nmo, Cp[0], nmo, 0.0,
                Dp[0], nso);
    }

    // Pattern p>0: copy core, then add c_i c_i^T for each active orbital i with
    // bit i set in p. Built ONLY for bitmasks the active pool references (base
    // density p is populated iff bitmask p is referenced); the rest
    // are never dereferenced. The full 2^M pattern set is built only when the
    // pool references it (e.g. full SI).
    for (int p : referenced_bitmasks) {
        if (p == 0) continue;  // core-only seed already built above
        reel.base_densities[p]->copy(reel.base_densities[0]);
        double** Dp = reel.base_densities[p]->pointer(0);
        for (int i = 0; i < n_active; ++i) {
            if (p & (1 << i)) {
                const int mo_idx = active_mo[i];
                C_DGER(nso, nso, 1.0, &Cp[0][mo_idx], nmo,
                       &Cp[0][mo_idx], nmo, Dp[0], nso);
            }
        }
    }
}

void build_jk_cache(
    const studio::Cassette&         cassette,
    studio::Reel&                   reel,
    int                           Ncore,
    const std::vector<int>&       active_mo,
    const SharedMatrix&           Ca,
    const SharedMatrix&           C_occ_cache,
    psi::JK&                      jk,
    psi::SuperFunctional&         functional,
    const SharedMatrix&           Da,
    SharedMatrix                  Va_out,
    const std::shared_ptr<psi::RV>&  rv_potential,
    SharedMatrix&                 J_at_c_occ,
    SharedMatrix&                 K_at_c_occ,
    SharedMatrix&                 wK_at_c_occ,
    SharedMatrix                  G_for_DIIS,
    double&                       xc_E_rv,
    double&                       vv10_E_rv) {
    const int nso       = Ca->rowspi()[0];
    const int n_active  = cassette.n_active_orbitals();

    // 1. Build C_core (Ncore cols of Ca) and c_act_i (1 col each).
    double** Cp = Ca->pointer(0);
    SharedMatrix C_core;
    if (Ncore > 0) {
        C_core = std::make_shared<Matrix>("C_core", nso, Ncore);
        double** Ccp = C_core->pointer(0);
        for (int mu = 0; mu < nso; ++mu) {
            for (int k = 0; k < Ncore; ++k) {
                Ccp[mu][k] = Cp[mu][k];
            }
        }
    }
    std::vector<SharedMatrix> c_act(n_active);
    for (int i = 0; i < n_active; ++i) {
        c_act[i] = std::make_shared<Matrix>("c_act_" + std::to_string(i),
                                            nso, 1);
        const int mo_idx = active_mo[i];
        double** Cap = c_act[i]->pointer(0);
        for (int mu = 0; mu < nso; ++mu) {
            Cap[mu][0] = Cp[mu][mo_idx];
        }
    }

    const int core_present = (Ncore > 0) ? 1 : 0;
    const int c_occ_slot   = core_present + n_active;

    // 2. JK push and compute over [C_core?, c_act_*, C_occ].
    auto& C_left  = jk.C_left();
    auto& C_right = jk.C_right();
    C_left.clear();
    C_right.clear();
    if (Ncore > 0) C_left.push_back(C_core);
    for (int i = 0; i < n_active; ++i) C_left.push_back(c_act[i]);
    C_left.push_back(C_occ_cache);
    jk.compute();

    const bool needs_K  = functional.is_x_hybrid() || functional.is_x_lrc();
    const bool is_x_lrc = functional.is_x_lrc();

    // 3. Clone JK output into reel per-orbital cache.
    const auto& J_ref = jk.J();
    if (static_cast<int>(J_ref.size()) != c_occ_slot + 1) {
        throw PSIEXCEPTION(
            "scf::build_jk_cache: jk J size " +
            std::to_string(J_ref.size()) + " != core_present + n_active + 1 " +
            std::to_string(c_occ_slot + 1));
    }
    if (Ncore > 0) {
        reel.J_core = J_ref[0]->clone();
    } else {
        reel.J_core.reset();
    }
    reel.J_act.assign(n_active, SharedMatrix{});
    for (int i = 0; i < n_active; ++i) {
        reel.J_act[i] = J_ref[core_present + i]->clone();
    }
    if (needs_K) {
        const auto& K_ref = jk.K();
        if (Ncore > 0) reel.K_core = K_ref[0]->clone();
        else           reel.K_core.reset();
        reel.K_act.assign(n_active, SharedMatrix{});
        for (int i = 0; i < n_active; ++i) {
            reel.K_act[i] = K_ref[core_present + i]->clone();
        }
    } else {
        reel.K_core.reset();
        reel.K_act.clear();
    }
    if (is_x_lrc) {
        const auto& wK_ref = jk.wK();
        if (Ncore > 0) reel.wK_core = wK_ref[0]->clone();
        else           reel.wK_core.reset();
        reel.wK_act.assign(n_active, SharedMatrix{});
        for (int i = 0; i < n_active; ++i) {
            reel.wK_act[i] = wK_ref[core_present + i]->clone();
        }
    } else {
        reel.wK_core.reset();
        reel.wK_act.clear();
    }

    // 4. HF DIIS slot aliases (closed-shell C_occ).
    const double alpha = functional.x_alpha();
    J_at_c_occ = J_ref[c_occ_slot];
    if (needs_K) K_at_c_occ = jk.K()[c_occ_slot];
    else         K_at_c_occ.reset();
    if (is_x_lrc) wK_at_c_occ = jk.wK()[c_occ_slot];
    else          wK_at_c_occ.reset();

    // 5. Build closed-shell RHF G for DIIS.
    G_for_DIIS->zero();
    G_for_DIIS->axpy(2.0, J_at_c_occ);
    if (functional.is_x_hybrid() && !(is_x_lrc && jk.get_wcombine())) {
        G_for_DIIS->axpy(-alpha, K_at_c_occ);
    }
    if (is_x_lrc) {
        const double beta = functional.x_beta();
        if (jk.get_wcombine()) G_for_DIIS->axpy(-1.0, wK_at_c_occ);
        else                   G_for_DIIS->axpy(-beta, wK_at_c_occ);
    }

    // 6. Closed-shell RV (DFT) -> Va_out, fold into G_for_DIIS.
    const bool needs_xc = functional.needs_xc();
    if (needs_xc && rv_potential) {
        rv_potential->set_D({Da});
        rv_potential->compute_V({Va_out});
        xc_E_rv   = rv_potential->quadrature_values()["FUNCTIONAL"];
        vv10_E_rv = functional.needs_vv10()
                        ? rv_potential->quadrature_values()["VV10"]
                        : 0.0;
        G_for_DIIS->add(Va_out);
    } else {
        xc_E_rv   = 0.0;
        vv10_E_rv = 0.0;
    }
}

void build_microstate_xc(
    studio::Reel&                   reel,
    const studio::Cassette&         cassette,
    const std::vector<int>&         microstate_Ls,
    int                           Ncore,
    psi::SuperFunctional&         functional,
    const std::shared_ptr<psi::UV>&  uv_potential,
    const std::shared_ptr<psi::RV>&  rv_potential,
    const SharedMatrix&           C_core_active_buffer,
    const Dimension&              nsopi) {
    auto& V_xc_alpha_L = reel.V_xc_alpha_L;
    auto& V_xc_beta_L  = reel.V_xc_beta_L;
    auto& E_xc_L       = reel.E_xc_L;
    const int n_active     = cassette.n_active_orbitals();
    const auto& L_list     = microstate_Ls;
    const int n_L          = static_cast<int>(L_list.size());

    const bool needs_xc = functional.needs_xc();
    if (needs_xc && uv_potential) {
        // Per-L occupation vectors (Ncore doubly + active) sized to the
        // cassette L set; compute_V_microstates is subset-aware (its n_micro
        // = occ_alpha.size()).
        const int n_p = Ncore + n_active;
        std::vector<std::vector<double>> occ_alpha(n_L,
            std::vector<double>(n_p, 0.0));
        std::vector<std::vector<double>> occ_beta(n_L,
            std::vector<double>(n_p, 0.0));
        for (int idx = 0; idx < n_L; ++idx) {
            const int L = L_list[idx];
            const auto& m = cassette.microstate(L);
            for (int i = 0; i < Ncore; ++i) {
                occ_alpha[idx][i] = 1.0;
                occ_beta[idx][i]  = 1.0;
            }
            for (int i = 0; i < n_active; ++i) {
                occ_alpha[idx][Ncore + i] = static_cast<double>(m.alpha[i]);
                occ_beta[idx][Ncore + i]  = static_cast<double>(m.beta[i]);
            }
        }

        // Pointer vectors are sized once by allocate_reel; make_shared the
        // active-only misses here. compute_V_microstates zeroes each output V
        // before accumulating, so no caller-side zero of a reused slot is needed.
        for (int idx = 0; idx < n_L; ++idx) {
            const int L = L_list[idx];
            if (!V_xc_alpha_L[L]) {
                std::string suffix = " L=" + std::to_string(L);
                V_xc_alpha_L[L] = std::make_shared<Matrix>(
                    "V_xc_alpha" + suffix, nsopi, nsopi);
                V_xc_beta_L[L]  = std::make_shared<Matrix>(
                    "V_xc_beta"  + suffix, nsopi, nsopi);
            }
        }

        // L-set-sized aliases for compute_V_microstates output, mapped to the
        // catalog-indexed slots.
        std::vector<SharedMatrix> V_xc_alpha_local(n_L);
        std::vector<SharedMatrix> V_xc_beta_local(n_L);
        std::vector<double>       E_xc_local(n_L, 0.0);
        for (int idx = 0; idx < n_L; ++idx) {
            const int L = L_list[idx];
            V_xc_alpha_local[idx] = V_xc_alpha_L[L];
            V_xc_beta_local[idx]  = V_xc_beta_L[L];
        }

        // Partition by closed-shell (occ_alpha == occ_beta, core always equal):
        // closed -> restricted RV (half libxc, single back-projection, V_beta = V_alpha),
        // open -> unrestricted UV (both channels).
        std::vector<int> open_idx, closed_idx;
        for (int idx = 0; idx < n_L; ++idx)
            (occ_alpha[idx] == occ_beta[idx] ? closed_idx : open_idx).push_back(idx);

        if (!open_idx.empty()) {
            std::vector<std::vector<double>> oa, ob;
            std::vector<SharedMatrix> va, vb;
            std::vector<double> e(open_idx.size(), 0.0);
            for (int idx : open_idx) {
                oa.push_back(occ_alpha[idx]);
                ob.push_back(occ_beta[idx]);
                va.push_back(V_xc_alpha_local[idx]);
                vb.push_back(V_xc_beta_local[idx]);
            }
            uv_potential->compute_V_microstates(C_core_active_buffer, oa, ob, va, vb, e);
            for (size_t j = 0; j < open_idx.size(); ++j) E_xc_local[open_idx[j]] = e[j];
        }

        if (!closed_idx.empty()) {
            if (!rv_potential)
                throw PSIEXCEPTION("build_microstate_xc: rv_potential required for closed-shell microstates");
            std::vector<std::vector<double>> oc;
            std::vector<SharedMatrix> vc;
            std::vector<double> e(closed_idx.size(), 0.0);
            for (int idx : closed_idx) {
                oc.push_back(occ_alpha[idx]);
                vc.push_back(V_xc_alpha_local[idx]);
            }
            rv_potential->compute_V_microstates(C_core_active_buffer, oc, vc, e);
            for (size_t j = 0; j < closed_idx.size(); ++j) {
                const int idx = closed_idx[j];
                E_xc_local[idx] = e[j];
                V_xc_beta_local[idx]->copy(V_xc_alpha_local[idx]);
            }
        }

        // Remap E_xc and cache tr(D . V_xc) for cassette L's.
        for (int idx = 0; idx < n_L; ++idx) {
            const int L = L_list[idx];
            E_xc_L[L] = E_xc_local[idx];
            const auto& m = cassette.microstate(L);
            const int alpha_idx = studio::base_density_index(m, n_active, /*beta=*/false);
            const int beta_idx  = studio::base_density_index(m, n_active, /*beta=*/true);
            reel.tr_D_Vxc_a_L[L] =
                reel.base_densities[alpha_idx]->vector_dot(V_xc_alpha_L[L]);
            reel.tr_D_Vxc_b_L[L] =
                reel.base_densities[beta_idx]->vector_dot(V_xc_beta_L[L]);
        }
    }
}

void build_sa_focks_MO(
    studio::Reel&                        reel,
    const studio::Cassette&              cassette,
    const std::vector<int>&              microstate_Ls,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    psi::JK&                           jk,
    const SharedMatrix&                H) {
    const std::vector<SharedMatrix>& V_xc_alpha_L = reel.V_xc_alpha_L;
    const std::vector<SharedMatrix>& V_xc_beta_L  = reel.V_xc_beta_L;
    const int n_active = cassette.n_active_orbitals();
    const int n_micro  = cassette.n_catalog_microstates();

    // Fock-basis MOs for the AO->MO transform; the caller snapshots these into
    // reel.Ca_fock_transform once per SCF iter so compute_si() reuses the same
    // basis even after form_C rotates the live Ca_.
    const SharedMatrix& Ca = reel.Ca_fock_transform;
    const int N            = Ca->rowspi()[0];
    const int Mn           = Ca->colspi()[0];

    // K-pattern scratch: shape from F_alpha_AO_buffer.
    auto K_tmp_alpha = std::make_shared<Matrix>(
        "K_alpha tmp",
        reel.F_alpha_AO_buffer->rowspi(),
        reel.F_alpha_AO_buffer->colspi());
    auto K_tmp_beta  = std::make_shared<Matrix>(
        "K_beta tmp",
        reel.F_beta_AO_buffer->rowspi(),
        reel.F_beta_AO_buffer->colspi());

    double** Cp = Ca->pointer(0);
    double** Tp = reel.temp_buffer->pointer(0);

    const bool is_x_hybrid = functional.is_x_hybrid();
    const bool is_x_lrc    = functional.is_x_lrc();
    const bool wcombine    = is_x_lrc && jk.get_wcombine();
    const double alpha     = functional.x_alpha();
    const double beta_lrc  = is_x_lrc ? functional.x_beta() : 0.0;
    const bool needs_xc    = functional.needs_xc();

    if (static_cast<int>(reel.E_Fa_L.size()) != n_micro) {
        reel.E_Fa_L.assign(n_micro, 0.0);
        reel.E_Fb_L.assign(n_micro, 0.0);
    }

    auto assemble_K_pat = [&](int p, SharedMatrix out) {
        if (Ncore > 0 && reel.K_core) out->copy(reel.K_core);
        else                          out->zero();
        for (int i = 0; i < n_active; ++i) {
            if (p & (1 << i)) out->add(reel.K_act[i]);
        }
    };
    auto assemble_wK_pat = [&](int p, SharedMatrix out) {
        if (Ncore > 0 && reel.wK_core) out->copy(reel.wK_core);
        else                           out->zero();
        for (int i = 0; i < n_active; ++i) {
            if (p & (1 << i)) out->add(reel.wK_act[i]);
        }
    };

    for (int L : microstate_Ls) {
        const auto& m = cassette.microstate(L);
        const int alpha_idx = studio::base_density_index(m, n_active, /*beta=*/false);
        const int beta_idx  = studio::base_density_index(m, n_active, /*beta=*/true);

        // J pattern: 2*J_core + sum_{i: alpha_idx>>i & 1} J_act[i]
        //                    + sum_{i: beta_idx >>i & 1} J_act[i].
        reel.J_buffer->zero();
        if (Ncore > 0 && reel.J_core) reel.J_buffer->axpy(2.0, reel.J_core);
        for (int i = 0; i < n_active; ++i) {
            if (alpha_idx & (1 << i)) reel.J_buffer->add(reel.J_act[i]);
            if (beta_idx  & (1 << i)) reel.J_buffer->add(reel.J_act[i]);
        }

        reel.F_alpha_AO_buffer->copy(H);
        reel.F_alpha_AO_buffer->add(reel.J_buffer);
        reel.F_beta_AO_buffer ->copy(H);
        reel.F_beta_AO_buffer ->add(reel.J_buffer);

        // wcombine: K is merged into wK; skip the separate K term.
        if (is_x_hybrid && !reel.K_act.empty() && !wcombine) {
            assemble_K_pat(alpha_idx, K_tmp_alpha);
            assemble_K_pat(beta_idx,  K_tmp_beta);
            reel.F_alpha_AO_buffer->axpy(-alpha, K_tmp_alpha);
            reel.F_beta_AO_buffer ->axpy(-alpha, K_tmp_beta);
        }
        if (is_x_lrc && !reel.wK_act.empty()) {
            assemble_wK_pat(alpha_idx, K_tmp_alpha);
            assemble_wK_pat(beta_idx,  K_tmp_beta);
            if (wcombine) {
                reel.F_alpha_AO_buffer->axpy(-1.0, K_tmp_alpha);
                reel.F_beta_AO_buffer ->axpy(-1.0, K_tmp_beta);
            } else {
                reel.F_alpha_AO_buffer->axpy(-beta_lrc, K_tmp_alpha);
                reel.F_beta_AO_buffer ->axpy(-beta_lrc, K_tmp_beta);
            }
        }
        if (needs_xc && !V_xc_alpha_L.empty()) {
            reel.F_alpha_AO_buffer->add(V_xc_alpha_L[L]);
            reel.F_beta_AO_buffer ->add(V_xc_beta_L[L]);
        }

        // Cache tr(D . F_AO) before the AO buffer is overwritten.
        reel.E_Fa_L[L] =
            reel.base_densities[alpha_idx]->vector_dot(reel.F_alpha_AO_buffer);
        reel.E_Fb_L[L] =
            reel.base_densities[beta_idx ]->vector_dot(reel.F_beta_AO_buffer);

        // AO -> MO: F_MO = C^T F_AO C (Tp scratch).
        {
            double** Fa_AO = reel.F_alpha_AO_buffer->pointer(0);
            double** Fa_MO = reel.F_MO_alpha_L[L]->pointer(0);
            C_DGEMM('N', 'N', N, N, N, 1.0, Fa_AO[0], N, Cp[0], Mn, 0.0,
                    Tp[0], N);
            C_DGEMM('T', 'N', N, N, N, 1.0, Cp[0], Mn, Tp[0], N, 0.0,
                    Fa_MO[0], N);
        }
        {
            double** Fb_AO = reel.F_beta_AO_buffer->pointer(0);
            double** Fb_MO = reel.F_MO_beta_L[L]->pointer(0);
            C_DGEMM('N', 'N', N, N, N, 1.0, Fb_AO[0], N, Cp[0], Mn, 0.0,
                    Tp[0], N);
            C_DGEMM('T', 'N', N, N, N, 1.0, Cp[0], Mn, Tp[0], N, 0.0,
                    Fb_MO[0], N);
        }
    }
}

void fill_missing_si_focks(
    studio::Reel&                          reel,
    const studio::Cassette&                sa_cassette,
    const std::vector<studio::Cassette>&   si_cassettes,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    const std::shared_ptr<psi::UV>&    uv_potential,
    const std::shared_ptr<psi::RV>&    rv_potential,
    const SharedMatrix&                C_core_active_buffer,
    const Dimension&                   nsopi,
    psi::JK&                           jk,
    const SharedMatrix&                H) {
    // Build the post-SCF gap: microstates each SI cassette's Hamiltonian reads
    // that the SCF live set (sa_cassette) did not build. Each cassette is driven
    // by its own pool -- the crew reads occupation through the cassette that owns
    // the microstate -- and a microstate shared by two SI cassettes is built once.
    std::set<int> built;  // L's already built in this gap-fill pass (cross-cassette dedup)
    for (const studio::Cassette& si_cassette : si_cassettes) {
        std::vector<int> L_to_build;
        for (int L : si_cassette.microstates()) {
            if (sa_cassette.active(L)) continue;       // built during SCF
            if (!built.insert(L).second) continue;     // built for an earlier SI cassette
            L_to_build.push_back(L);
        }
        if (L_to_build.empty()) continue;

        build_microstate_xc(reel, si_cassette, L_to_build, Ncore, functional,
                                  uv_potential, rv_potential, C_core_active_buffer, nsopi);
        build_sa_focks_MO(reel, si_cassette, L_to_build, Ncore, functional, jk, H);
    }
}

void build_si_microstate_focks(const studio::Reel&                  reel,
                               const studio::Cassette&              cassette,
                               const studio::Cassette&              sa_cassette,
                               const SharedMatrix&                H,
                               double                             nuclear_repulsion,
                               bool                               needs_xc,
                               std::vector<double>&               E_L) {
    const int n_active = cassette.n_active_orbitals();

    for (int Ls : cassette.microstates()) {
        if (sa_cassette.active(Ls)) continue;  // already built in the SCF live set

        const auto& m = cassette.microstate(Ls);
        const int alpha_idx = studio::base_density_index(m, n_active, /*beta=*/false);
        const int beta_idx  = studio::base_density_index(m, n_active, /*beta=*/true);

        E_L[Ls] = microstate_energy(reel, Ls, alpha_idx, beta_idx, H,
                                    nuclear_repulsion, needs_xc).total;
    }
}

void assemble_F_reks_MO(studio::Reel&                        reel,
                        const studio::Cassette&              sa_cassette,
                        const std::vector<double>&         C_L,
                        const std::vector<SharedMatrix>&   F_MO_alpha_L,
                        const std::vector<SharedMatrix>&   F_MO_beta_L,
                        const std::vector<int>&            active_mo,
                        int                                Ncore,
                        int                                N,
                        SharedMatrix                       F_reks_MO) {
    if (reel.lagrangians_frozen) {
        throw PSIEXCEPTION(
            "scf::assemble_F_reks_MO called after lagrangians frozen "
            "(post-SCF). This invariant guards Stage III / compute_si from "
            "rebuilding the coupling Fock and Lagrangians.");
    }
    F_reks_MO->zero();
    reel.lagrangians.assign(
        static_cast<size_t>(sa_cassette.n_lagrangian_pairs()), 0.0);

    const int n_active       = sa_cassette.n_active_orbitals();
    const int n_pairs        = sa_cassette.n_lagrangian_pairs();
    double**  F              = F_reks_MO->pointer(0);

    // f_eff is independent of L (depends only on reel.fon_state); precompute
    // all active orbitals in one pass.
    std::vector<double> f_eff;
    compute_all_f_eff(sa_cassette, reel.fon_state, f_eff);
    std::vector<int>    act(n_active);
    int last_active = 0;
    for (int i = 0; i < n_active; ++i) {
        act[i] = active_mo[i];
        if (act[i] > last_active) last_active = act[i];
    }

    std::vector<int>    n_alpha(n_active), n_beta(n_active);
    std::vector<double> W_diag_a(n_active), W_diag_b(n_active);

    // Iterate the active pool's microstates, not the catalog. An inactive L
    // cannot contribute (its C_L is zero by construction); dropping the
    // catalog-bound tail is exact identity.
    for (int L : sa_cassette.microstates()) {
        const auto&   micro = sa_cassette.microstate(L);
        const double  Cl    = C_L[L];
        double**      Fa    = F_MO_alpha_L[L]->pointer(0);
        double**      Fb    = F_MO_beta_L[L]->pointer(0);

        for (int i = 0; i < n_active; ++i) {
            n_alpha[i] = micro.alpha[i];
            n_beta[i]  = micro.beta[i];
            W_diag_a[i] = (f_eff[i] > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * n_alpha[i] / f_eff[i] : 0.0;
            W_diag_b[i] = (f_eff[i] > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * n_beta[i]  / f_eff[i] : 0.0;
        }
        const double Wc = 0.5 * Cl;

        // Core-core
        for (int i = 0; i < Ncore; ++i) {
            for (int j = i; j < Ncore; ++j) {
                F[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
            }
        }
        // Virtual-virtual
        for (int i = last_active + 1; i < N; ++i) {
            for (int j = i; j < N; ++j) {
                F[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
            }
        }
        // Core-virtual
        for (int i = 0; i < Ncore; ++i) {
            for (int j = last_active + 1; j < N; ++j) {
                F[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
            }
        }
        // Active diagonal
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            F[ai][ai] += W_diag_a[i] * Fa[ai][ai] + W_diag_b[i] * Fb[ai][ai];
        }
        // Core-active coupling
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            double omf = 1.0 - f_eff[i];
            double Wca_a = (omf > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * (1 - n_alpha[i]) / omf : 0.0;
            double Wca_b = (omf > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * (1 - n_beta[i])  / omf : 0.0;
            for (int c = 0; c < Ncore; ++c) {
                F[c][ai] += Wca_a * Fa[c][ai] + Wca_b * Fb[c][ai];
            }
        }
        // Active-virtual coupling
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            for (int v = last_active + 1; v < N; ++v) {
                F[ai][v] += W_diag_a[i] * Fa[ai][v] + W_diag_b[i] * Fb[ai][v];
            }
        }
        // Active-active coupling (all pairs i<j)
        for (int i = 0; i < n_active; ++i) {
            for (int j = i + 1; j < n_active; ++j) {
                int ai = act[i];
                int aj = act[j];
                int sign_ij = (f_eff[i] > f_eff[j]) ? 1
                              : ((f_eff[i] < f_eff[j]) ? -1 : 0);
                double Wij_a = Cl * (n_alpha[i] - n_alpha[j]) * sign_ij;
                double Wij_b = Cl * (n_beta[i]  - n_beta[j])  * sign_ij;
                F[ai][aj] += Wij_a * Fa[ai][aj] + Wij_b * Fb[ai][aj];
            }
        }

        // Accumulate Lagrange multipliers.
        for (int p = 0; p < n_pairs; ++p) {
            const auto& pr = sa_cassette.lagrangian_pair(p);
            int ai = act[pr.orb_from];
            int aj = act[pr.orb_to];
            reel.lagrangians[p] +=
                Cl * (n_alpha[pr.orb_from] * Fa[ai][aj]
                    + n_beta [pr.orb_from] * Fb[ai][aj]);
        }
    }

    // Symmetrize upper -> lower.
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            F[j][i] = F[i][j];
        }
    }
}

}  // namespace scf
}  // namespace reks
}  // namespace psi
