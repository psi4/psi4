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

#ifndef REKS_DIIS_ADAPTERS_H
#define REKS_DIIS_ADAPTERS_H

#include "reks_gvb_diis.h"
#include "reks_orbital_diis.h"
#include "reks_cassette.h"
#include "psi4/libmints/matrix.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

/// Everything the (only) wavefunction-touching component -- the adapter -- needs for one collapsed
/// DIIS step: build payload+error, store, solve, apply. Non-owning pointers into the driver's
/// members; valid only for the call. The build inputs are identical for both engines; the frame
/// handles and apply targets are consumed per formulation.
struct StepContext {
    // --- frame handles (Axis-B landing + ORB rotation) ---
    SharedMatrix*        Ca = nullptr;          ///< live orbitals
    SharedMatrix*        Ca_ref = nullptr;      ///< ORB DIIS frame anchor
    std::vector<double>* cum_kappa = nullptr;   ///< ORB cumulative kappa
    double               orb_base_map_damp = 0.6;  ///< ORB re-anchored base-map damping alpha

    // --- shared build inputs (F^g / Newton step) ---
    SharedMatrix F_gen;                                         ///< generalized Fock (nmo x nmo, MO)
    const std::vector<std::vector<double>>* F_MO_diag_a_L = nullptr;
    const std::vector<std::vector<double>>* F_MO_diag_b_L = nullptr;
    const std::vector<double>*              C_L = nullptr;
    const studio::Cassette*                 sa_cassette = nullptr;
    const std::vector<int>*                 active_mo_indices = nullptr;
    int Ncore = 0;
    int nmo = 0;
    const std::vector<double>* gamma_aa = nullptr;
    const std::vector<double>* gamma_ca = nullptr;
    const std::vector<double>* ipr_diag_aa = nullptr;

    // --- apply targets / AO transform ---
    SharedMatrix  SC;            ///< AO<-MO map S*Ca for the error/payload transforms
    SharedMatrix  F_reks_MO;     ///< ORB placeholder Fock (MO)
    SharedMatrix  reel_F_reks;   ///< ORB placeholder Fock (AO), written for the SCF monitor
    SharedMatrix* Fa = nullptr;  ///< SCF alpha Fock target
    SharedMatrix* Fb = nullptr;  ///< SCF beta Fock target

    // --- diagnostics ---
    int    debug_level = 0;
    int    iteration = -1;
    double gorb = 0.0;                            ///< ||g_orb|| at this iterate (debug print only)
    const std::vector<double>* n_fon_dbg = nullptr;  ///< n-FON snapshot for the debug echo (may be null)
};

/// Outcome of one collapsed step, consumed by the driver's trajectory bookkeeping.
struct StepResult {
    bool   extrap_ok = false;  ///< an extrapolated step was taken (vs the base map)
    double err_max = 0.0;      ///< max |error component| this step (ORB CycleMonitor merit)
    bool   cap_fired = false;  ///< ORB step cap fired this step
};

/// Frame memento for A9 rewind. Trivial for CFM (frame-free AO history); ORB carries the DIIS
/// frame (Ca_ref anchor + cumulative kappa) so a rewind lands on a consistent frame.
struct EngineMemento {
    SharedMatrix        Ca_ref;      ///< ORB frame anchor; null for CFM
    std::vector<double> cum_kappa;   ///< ORB cumulative kappa
};

/// Port isolating the CFM/ORBITAL engine asymmetry from the driver. The driver is engine-blind:
/// run_step owns the whole build/store/solve/apply for the active formulation; the Axis-B landing
/// methods own restart/rewind. Payload, base map, and apply are adapter-internal.
class IEngineAdapter {
   public:
    virtual ~IEngineAdapter() = default;

    /// One collapsed DIIS step: build the payload + error, store, solve (extrapolate else base
    /// map), and apply the result to the SCF Fock / cumulative rotation. Returns the step outcome.
    virtual StepResult run_step(const StepContext& ctx) = 0;

    // --- Axis-B landing methods (Section 2.5): the CFM/ORB asymmetry lives here ---
    /// Abandon extrapolation and re-establish the base map (Axis-B restart target).
    virtual void restart(const StepContext& ctx) = 0;
    /// A9 rewind companion: reconcile history/frame after the driver rewinds Ca_/FONs to best.
    virtual void on_rewind(const StepContext& ctx) = 0;
    /// Capture / restore the frame memento for a best-iterate rewind.
    virtual EngineMemento snapshot(const StepContext& ctx) const = 0;
    virtual void restore(const EngineMemento& m, const StepContext& ctx) = 0;
    virtual const char* name() const = 0;
};

/// CFM (Muller composite-Fock) engine wrapper. Payload = F^g in AO basis.
class CfmAdapter final : public IEngineAdapter {
   public:
    explicit CfmAdapter(GVBDIISEngine* engine) : engine_(engine) {}

    /// Flatten the strict upper triangle of a symmetric matrix (CFM error-vector layout).
    static std::vector<double> flatten_upper_triangle(SharedMatrix M, int nmo) {
        return GVBDIISEngine::flatten_upper_triangle(M, nmo);
    }

    /// Build the multishell Fock F^g in MO basis (Muller Eq 3.15b').
    SharedMatrix build_multishell_fock(
        SharedMatrix F_gen,
        const std::vector<std::vector<double>>& F_MO_diag_a_L,
        const std::vector<std::vector<double>>& F_MO_diag_b_L,
        const std::vector<double>& C_L,
        const studio::Cassette& sa_cassette,
        const std::vector<int>& active_mo_indices,
        int Ncore, int nmo,
        const std::vector<double>& gamma_aa = {},
        const std::vector<double>& gamma_ca = {},
        int debug_level = 0,
        int iteration = -1,
        const std::vector<double>& ipr_diag_aa = {}) const {
        return engine_->build_multishell_fock(F_gen, F_MO_diag_a_L, F_MO_diag_b_L, C_L,
                                              sa_cassette, active_mo_indices, Ncore, nmo,
                                              gamma_aa, gamma_ca, debug_level, iteration,
                                              ipr_diag_aa);
    }

    /// Store F^g (AO) payload with its off-diagonal error vector.
    void store(SharedMatrix F_g_AO, const std::vector<double>& error_AO) {
        engine_->store(F_g_AO, error_AO);
    }

    /// Concrete history ops (driver activation resets + lockstep self-check).
    void reset() { engine_->reset(); }
    void drop_newest() { engine_->drop_newest(); }
    int  count() const { return engine_->count(); }
    std::vector<double> last_coefficients() const { return engine_->last_coefficients(); }

    /// Build F^g + occupied-row error, store, extrapolate (else the raw F^g base map), and copy
    /// F^opt into the SCF Fock for diagonalization.
    StepResult run_step(const StepContext& ctx) override {
        const int nmo = ctx.nmo;
        auto F_g_MO = engine_->build_multishell_fock(
            ctx.F_gen, *ctx.F_MO_diag_a_L, *ctx.F_MO_diag_b_L, *ctx.C_L, *ctx.sa_cassette,
            *ctx.active_mo_indices, ctx.Ncore, nmo, deref(ctx.gamma_aa), deref(ctx.gamma_ca),
            ctx.debug_level, ctx.iteration, deref(ctx.ipr_diag_aa));

        // Error matrix: off-diagonal of the occupied rows in MO basis.
        auto E_MO = std::make_shared<Matrix>("Error MO", nmo, nmo);
        E_MO->zero();
        double** Eg = E_MO->pointer(0);
        double** Fg = F_g_MO->pointer(0);
        for (int i = 0; i < ctx.Ncore; ++i)
            for (int j = i + 1; j < nmo; ++j) { Eg[i][j] = Fg[i][j]; Eg[j][i] = Fg[i][j]; }
        for (int ai : *ctx.active_mo_indices)
            for (int j = ai + 1; j < nmo; ++j) { Eg[ai][j] = Fg[ai][j]; Eg[j][ai] = Fg[ai][j]; }

        auto E_AO = linalg::triplet(ctx.SC, E_MO, ctx.SC, false, false, true);
        auto error = flatten_upper_triangle(E_AO, E_AO->rowdim(0));
        auto F_g_AO = linalg::triplet(ctx.SC, F_g_MO, ctx.SC, false, false, true);

        if (ctx.debug_level >= 1) print_error_debug(error, nmo, ctx);
        engine_->store(F_g_AO, error);
        if (ctx.debug_level >= 2) print_gradient_breakdown(ctx);
        if (ctx.debug_level >= 1)
            outfile->Printf("  [GVB-DIIS] iter=%d count=%d max_err=%.3e gorb=%.3e\n", ctx.iteration,
                            engine_->count(), engine_->last_max_error(), ctx.gorb);

        SharedMatrix F_extrap = engine_->extrapolate();
        const bool extrap_ok = (F_extrap != nullptr);

        // Base map when no extrapolation: the fresh composite-Fock diagonalization on the raw F^g.
        apply(extrap_ok ? F_extrap : F_g_AO, ctx);

        if (ctx.debug_level >= 1) {
            outfile->Printf("  [GVB-DIIS] iter=%d extrapolated=%s |c|^2=%.3e\n", ctx.iteration,
                            extrap_ok ? "yes" : "no", engine_->last_c_norm_sq());
            if (extrap_ok) {
                auto q = engine_->last_coefficients();
                outfile->Printf("  [GVB-DIIS] iter=%d DIIS coefficients:", ctx.iteration);
                for (size_t k = 0; k < q.size(); ++k) outfile->Printf(" %.4f", q[k]);
                outfile->Printf("\n");
            }
        }
        return {extrap_ok, 0.0, false};
    }

    /// AO error frame-independent: a restart is a plain history clear.
    void restart(const StepContext&) override { engine_->reset(); }
    /// AO history is frame-independent: keep the well-conditioned vectors, drop only the offender.
    void on_rewind(const StepContext&) override { engine_->drop_newest(); }
    /// Frame-free: no memento.
    EngineMemento snapshot(const StepContext&) const override { return {}; }
    void restore(const EngineMemento&, const StepContext&) override {}
    const char* name() const override { return "CFM"; }

   private:
    static const std::vector<double>& deref(const std::vector<double>* p) {
        static const std::vector<double> empty;
        return p ? *p : empty;
    }

    /// F^opt -> SCF Fock (SCF diagonalizes).
    void apply(SharedMatrix F_opt, const StepContext& ctx) {
        (*ctx.Fa)->copy(F_opt);
        (*ctx.Fb)->copy(*ctx.Fa);
    }

    /// Max/RMS error location + n-FON echo.
    void print_error_debug(const std::vector<double>& error, int nmo, const StepContext& ctx) const {
        double err_max = 0.0, err_rms = 0.0;
        int err_max_idx = 0;
        for (int k = 0; k < static_cast<int>(error.size()); ++k) {
            double ae = std::abs(error[k]);
            err_rms += error[k] * error[k];
            if (ae > err_max) { err_max = ae; err_max_idx = k; }
        }
        err_rms = std::sqrt(err_rms / error.size());
        int ei = 0, ej = 1, cnt = 0;
        for (int ii = 0; ii < nmo && cnt <= err_max_idx; ++ii)
            for (int jj = ii + 1; jj < nmo && cnt <= err_max_idx; ++jj) {
                if (cnt == err_max_idx) { ei = ii; ej = jj; }
                ++cnt;
            }
        outfile->Printf("  [GVB-DIIS] iter=%d error: max=%.3e at (%d,%d), rms=%.3e, size=%d\n",
                        ctx.iteration, err_max, ei, ej, err_rms, static_cast<int>(error.size()));
        if (ctx.n_fon_dbg) {
            const auto& fv = *ctx.n_fon_dbg;
            outfile->Printf("  [GVB-DIIS] iter=%d FON=(", ctx.iteration);
            for (size_t p = 0; p < fv.size(); ++p)
                outfile->Printf("%.6f%s", fv[p], p + 1 < fv.size() ? ", " : "");
            outfile->Printf(")\n");
        }
    }

    /// Orbital-gradient norm split by rotation-block type.
    void print_gradient_breakdown(const StepContext& ctx) const {
        double** Fgp = ctx.F_gen->pointer(0);
        const auto& act = *ctx.active_mo_indices;
        const int first_virt = act.back() + 1;
        const int n_act = static_cast<int>(act.size());
        double aa_sq = 0, ca_sq = 0, cv_sq = 0, av_sq = 0;
        for (int i = 0; i < n_act; ++i)
            for (int j = i + 1; j < n_act; ++j) {
                double g = -2.0 * (Fgp[act[i]][act[j]] - Fgp[act[j]][act[i]]);
                aa_sq += g * g;
            }
        for (int c = 0; c < ctx.Ncore; ++c)
            for (int ai : act) {
                double g = -2.0 * (Fgp[c][ai] - Fgp[ai][c]);
                ca_sq += g * g;
            }
        for (int c = 0; c < ctx.Ncore; ++c)
            for (int v = first_virt; v < ctx.nmo; ++v) {
                double g = -2.0 * Fgp[c][v];
                cv_sq += g * g;
            }
        for (int ai : act)
            for (int v = first_virt; v < ctx.nmo; ++v) {
                double g = -2.0 * Fgp[ai][v];
                av_sq += g * g;
            }
        outfile->Printf("  [GVB-DIIS] iter=%d gorb_components: aa=%.3e ca=%.3e cv=%.3e av=%.3e\n",
                        ctx.iteration, std::sqrt(aa_sq), std::sqrt(ca_sq), std::sqrt(cv_sq),
                        std::sqrt(av_sq));
    }

    GVBDIISEngine* engine_;
};

/// ORBITAL (Ionova-Carter r-GDIIS) engine wrapper. Payload = cumulative kappa.
class OrbAdapter final : public IEngineAdapter {
   public:
    explicit OrbAdapter(OrbitalDIISEngine* engine) : engine_(engine) {}

    /// Non-redundant rotation-parameter count for the packed kappa vector.
    static int n_nonred(int Ncore, int n_act, int n_virt) {
        return OrbitalDIISEngine::n_nonred(Ncore, n_act, n_virt);
    }

    /// Newton step in the packed kappa basis at the current iterate.
    std::vector<double> compute_newton_rotation(
        SharedMatrix F_gen,
        const std::vector<std::vector<double>>& F_MO_diag_a_L,
        const std::vector<std::vector<double>>& F_MO_diag_b_L,
        const std::vector<double>& C_L,
        const studio::Cassette& sa_cassette,
        const std::vector<int>& active_mo_indices,
        int Ncore, int nmo,
        const std::vector<double>& gamma_aa = {},
        const std::vector<double>& gamma_ca = {},
        int debug_level = 0,
        int iteration = -1,
        const std::vector<double>& ipr_diag_aa = {}) const {
        return engine_->compute_newton_rotation(F_gen, F_MO_diag_a_L, F_MO_diag_b_L, C_L,
                                                sa_cassette, active_mo_indices, Ncore, nmo,
                                                gamma_aa, gamma_ca, debug_level, iteration,
                                                ipr_diag_aa);
    }

    /// Store cumulative-kappa payload with its per-iter Newton-step error.
    void store(const std::vector<double>& cum_kappa, const std::vector<double>& error) {
        engine_->store(cum_kappa, error);
    }

    /// Cap |kappa^opt| for Pade-expm safety; returns true if the cap fired.
    bool apply_step_cap(std::vector<double>& kappa_opt) const {
        return engine_->apply_step_cap(kappa_opt);
    }

    /// Ca_new = Ca_ref * exp(K(kappa)).
    SharedMatrix apply_rotation(SharedMatrix Ca_ref,
                                const std::vector<double>& kappa,
                                const std::vector<int>& active_mo_indices,
                                int Ncore, int nmo) const {
        return engine_->apply_rotation(Ca_ref, kappa, active_mo_indices, Ncore, nmo);
    }

    /// Concrete history ops (driver activation resets + lockstep self-check).
    void reset() { engine_->reset(); }
    void drop_newest() { engine_->drop_newest(); }
    int  count() const { return engine_->count(); }
    std::vector<double> last_coefficients() const { return engine_->last_coefficients(); }

    /// Newton step + r-GDIIS cumulative trial, store, extrapolate (else the re-anchored base map),
    /// cap, commit the cumulative kappa, and set the SCF placeholder Fock (the actual expm(K)
    /// rotation is deferred to form_C).
    StepResult run_step(const StepContext& ctx) override {
        auto error = engine_->compute_newton_rotation(
            ctx.F_gen, *ctx.F_MO_diag_a_L, *ctx.F_MO_diag_b_L, *ctx.C_L, *ctx.sa_cassette,
            *ctx.active_mo_indices, ctx.Ncore, ctx.nmo, deref(ctx.gamma_aa), deref(ctx.gamma_ca),
            ctx.debug_level, ctx.iteration, deref(ctx.ipr_diag_aa));

        // r-GDIIS: cum_trial = previous cumulative + Newton (zeroed if the frame resized).
        std::vector<double> cum_trial = *ctx.cum_kappa;
        const int n_kappa = static_cast<int>(error.size());
        if (static_cast<int>(cum_trial.size()) != n_kappa) cum_trial.assign(n_kappa, 0.0);
        for (int k = 0; k < n_kappa; ++k) cum_trial[k] += error[k];

        engine_->store(cum_trial, error);
        std::vector<double> kappa_opt = engine_->extrapolate();
        const bool extrap_ok = !kappa_opt.empty();
        if (!extrap_ok) kappa_opt = base_map(error, ctx);

        const bool capped = engine_->apply_step_cap(kappa_opt);
        if (capped && ctx.debug_level >= 1) {
            double max_abs = 0.0;
            for (double v : kappa_opt) max_abs = std::max(max_abs, std::abs(v));
            outfile->Printf("  [ORB-DIIS] iter=%d step cap fired (max=%.4f)\n", ctx.iteration, max_abs);
        }

        *ctx.cum_kappa = kappa_opt;

        double err_max = 0.0;
        for (double e : error) err_max = std::max(err_max, std::abs(e));
        if (ctx.debug_level >= 1) {
            outfile->Printf(
                "  [ORB-DIIS] iter=%d count=%d err_max=%.3e gorb=%.3e extrap=%s |c|^2=%.3e\n",
                ctx.iteration, engine_->count(), err_max, ctx.gorb, extrap_ok ? "yes" : "no",
                engine_->last_c_norm_sq());
            if (extrap_ok) {
                auto q = engine_->last_coefficients();
                outfile->Printf("  [ORB-DIIS] iter=%d coeffs:", ctx.iteration);
                for (size_t k = 0; k < q.size(); ++k) outfile->Printf(" %.4f", q[k]);
                outfile->Printf("\n");
            }
        }

        // Placeholder Fock for the SCF monitor; the orbital update is expm(K)*Ca_ref_ in form_C.
        auto F_reks_AO = linalg::triplet(ctx.SC, ctx.F_reks_MO, ctx.SC, false, false, true);
        ctx.reel_F_reks->copy(F_reks_AO);
        (*ctx.Fa)->copy(ctx.reel_F_reks);
        (*ctx.Fb)->copy(*ctx.Fa);
        return {extrap_ok, err_max, capped};
    }

    /// cum_kappa is frame-relative: restart clears history AND re-anchors the frame to the current
    /// orbitals with zero cumulative rotation. The next base map is then damped (arm=damp_next_).
    void restart(const StepContext& ctx) override {
        engine_->reset();
        reanchor(ctx);
        damp_next_ = true;
    }
    const char* name() const override { return "ORBITAL"; }

    /// A9 rewind companion: the frame-relative history is stale once Ca_ is rewound, so flush it.
    /// The frame itself is set by restore() from the best-iterate memento (paired in the pipeline).
    void on_rewind(const StepContext&) override { engine_->reset(); }

    /// Frame memento = the Ca_ref anchor + cumulative kappa.
    EngineMemento snapshot(const StepContext& ctx) const override {
        EngineMemento m;
        if (ctx.Ca_ref && *ctx.Ca_ref) m.Ca_ref = (*ctx.Ca_ref)->clone();
        if (ctx.cum_kappa) m.cum_kappa = *ctx.cum_kappa;
        return m;
    }
    void restore(const EngineMemento& m, const StepContext& ctx) override {
        if (ctx.Ca_ref && m.Ca_ref) {
            *ctx.Ca_ref = m.Ca_ref->clone();
            (*ctx.Ca_ref)->set_name("Ca_ref (orbital DIIS)");
        }
        if (ctx.cum_kappa) *ctx.cum_kappa = m.cum_kappa;
    }

   private:
    static const std::vector<double>& deref(const std::vector<double>* p) {
        static const std::vector<double> empty;
        return p ? *p : empty;
    }

    /// Base map on the re-anchored frame. After a restart, a damped Newton step (alpha*Newton);
    /// otherwise the r-GDIIS cumulative trial (previous cumulative + Newton).
    std::vector<double> base_map(const std::vector<double>& nw, const StepContext& ctx) {
        std::vector<double> kappa(nw.size(), 0.0);
        if (damp_next_) {
            for (size_t k = 0; k < nw.size(); ++k) kappa[k] = ctx.orb_base_map_damp * nw[k];
            damp_next_ = false;
        } else {
            const bool size_ok = ctx.cum_kappa && ctx.cum_kappa->size() == nw.size();
            for (size_t k = 0; k < nw.size(); ++k)
                kappa[k] = (size_ok ? (*ctx.cum_kappa)[k] : 0.0) + nw[k];
        }
        return kappa;
    }

    void reanchor(const StepContext& ctx) {
        if (ctx.Ca && *ctx.Ca && ctx.Ca_ref) {
            *ctx.Ca_ref = (*ctx.Ca)->clone();
            (*ctx.Ca_ref)->set_name("Ca_ref (orbital DIIS)");
        }
        if (ctx.cum_kappa) std::fill(ctx.cum_kappa->begin(), ctx.cum_kappa->end(), 0.0);
    }

    OrbitalDIISEngine* engine_;
    bool damp_next_ = false;  ///< the next base map after a restart is damped
};

/// Lockstep-contract self-check (plan Section 2.2). Pure delegation means the adapter's
/// live-slot view IS the wrapped engine's history: this drives a full ring cycle
/// (store past capacity -> smallest-|q| eviction), then drop_newest and reset, asserting
/// count() and the coefficient-vector size stay in lockstep with the engine on both
/// adapters. Returns true on pass. Exercised via the REKS_DIIS_ADAPTER_SELFCHECK env gate.
inline bool reks_diis_adapter_lockstep_selfcheck() {
    const int cap = 4;

    // CFM: SharedMatrix payload, error = upper triangle (size nmo*(nmo-1)/2).
    {
        DiisConfig cfg;
        cfg.max_vectors = cap;
        GVBDIISEngine engine(cfg);
        CfmAdapter adapter(&engine);
        if (adapter.count() != 0) return false;
        const int nmo = 3;
        for (int s = 0; s < 2 * cap; ++s) {
            auto F_g = std::make_shared<Matrix>("lockstep F^g", nmo, nmo);
            F_g->set(0, 1, 0.1 * (s + 1));
            F_g->set(1, 0, 0.1 * (s + 1));
            auto error = CfmAdapter::flatten_upper_triangle(F_g, nmo);
            adapter.store(F_g, error);
            const int expect = std::min(s + 1, cap);
            if (adapter.count() != expect) return false;
            if (static_cast<int>(adapter.last_coefficients().size()) != adapter.count()) return false;
        }
        const int before = adapter.count();
        adapter.drop_newest();
        if (adapter.count() != before - 1) return false;
        adapter.reset();
        if (adapter.count() != 0) return false;
    }

    // ORBITAL: cumulative-kappa vector payload, error = per-iter Newton step.
    {
        DiisConfig cfg;
        cfg.max_vectors = cap;
        OrbitalDIISEngine engine(cfg);
        OrbAdapter adapter(&engine);
        if (adapter.count() != 0) return false;
        const int kdim = 5;
        std::vector<double> cum(kdim, 0.0), error(kdim, 0.0);
        for (int s = 0; s < 2 * cap; ++s) {
            for (int k = 0; k < kdim; ++k) {
                cum[k] += 0.01;
                error[k] = 0.01 * (s + 1);
            }
            adapter.store(cum, error);
            const int expect = std::min(s + 1, cap);
            if (adapter.count() != expect) return false;
            if (static_cast<int>(adapter.last_coefficients().size()) != adapter.count()) return false;
        }
        const int before = adapter.count();
        adapter.drop_newest();
        if (adapter.count() != before - 1) return false;
        adapter.reset();
        if (adapter.count() != 0) return false;
    }

    return true;
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_ADAPTERS_H
