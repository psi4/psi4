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

#ifndef REKS_H
#define REKS_H

#include "hf.h"
#include "reks_si_types.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"
#include "reks_convergence.h"
#include "reks_trah_solver.h"
#include "reks_gradient_engine.h"
#include "reks_gvb_diis.h"
#include "reks_orbital_diis.h"
#include "reks_scf.h"
#include "reks_si.h"
#include "reks_rdm.h"
#include "reks_naturals.h"
#include "reks_report.h"
#include "reks_fon_relax.h"
#include "psi4/libfock/v.h"
#include <vector>
#include <memory>
#include <set>
#include <tuple>
#include <utility>
#include <array>
#include <chrono>
#include <map>
#include <string>

namespace psi {
namespace reks { struct FONObjective; }
namespace scf {


/// Compact pair-ERI store for GVB-DIIS Phase B. Holds only the blocks
/// compute_gamma_vectors consumes -- active-active and core-active -- never
/// core-core. J[p,q] = (pp|qq), K[p,q] = (pq|pq) (Mulliken), with active
/// orbital a_i = active_mo_indices_[i].
///   J_aa/K_aa : n_act x n_act, indexed [i*n_act + j]   (a_i, a_j)
///   J_ca/K_ca : Ncore x n_act, indexed [c*n_act + k]   (core c, active a_k)
struct GvbPairEris {
    int Ncore = 0;
    int n_act = 0;
    std::vector<double> J_aa, K_aa;
    std::vector<double> J_ca, K_ca;
};


/**
 * @class REKS
 * @brief Restricted Ensemble Kohn-Sham (REKS) SCF engine.
 *
 * SCF over the Catalog/Cassette/Reel active space; the SCF flow is
 * the same for REKS(2,2), (4,4), etc.
 */
class REKS : public HF {
   protected:
    SharedMatrix Dold_;
    SharedMatrix G_;
    SharedMatrix J_;
    SharedMatrix K_;
    SharedMatrix wK_;

    /// Variant-specific dispatch tables (fn pointers + static data).
    reks::studio::Catalog catalog_{};

    /// Mutable runtime state owned by REKS for the Catalog path (FONs,
    /// per-microstate Focks/energies, lagrangians, base densities, ...).
    /// Allocated by allocate_reel; sized from catalog_ + nsopi_/nso_.
    reks::studio::Reel reel_;

    /// SA cassette: the SCF pool's K_indices and per-K
    /// SA weights; sole authority on the active set and pool sizes.
    reks::studio::Cassette sa_cassette_;

    /// SI cassettes: one per user SI_REKS_CONFIGS entry, in order.
    /// Each carries K_indices for that si_cassette; empty K_weights (SI does not
    /// average). compute_si() iterates these over si:: free functions.
    std::vector<reks::studio::Cassette> si_cassettes_;

    /// Run-wide active set: union of sa_cassette_ and all
    /// si_cassettes_ coverage, computed once at init. The allocation ceiling and
    /// global-L membership authority for active-only allocation. NO remap.
    reks::studio::CallSheet call_sheet_;

    void assemble_F_reks_MO();

    /// Host adapter for the base-density build: delegates to
    /// scf::build_base_densities, writing reel_.base_densities.
    void build_base_densities();

    /// Member-context adapter from the HF SCF driver (form_G) into the scf crew
    /// free-function pipeline for the SA per-L Focks. Runs, in order:
    ///   scf::build_jk_cache       -- L-independent JK batch + per-orbital
    ///                                     cache + closed-shell RV + DIIS G,
    ///   scf::build_microstate_xc  -- per-L UV XC for the sa_cassette L set,
    ///   scf::build_sa_focks_MO    -- per-L AO Fock + AO->MO for the sa_cassette
    ///                                     L set,
    /// populating reel.J_core/.K_core/.J_act/.K_act/.wK_*/.F_MO_diag_*_L/.F_MO_arows_*_L/
    /// .E_F*_L/.tr_D_Vxc_*_L/.V_xc_*_L/.E_xc_L. build_sa_focks_MO assembles the
    /// per-L J/K/wK patterns inline off these Reel caches. SI L's outside the sa_cassette set
    /// are filled post-SCF by scf::fill_missing_si_focks (compute_si).
    void build_sa_focks();

    /// Alpha/beta base-density bitmask for microstate L: sum_i occ[i] << i over
    /// the active orbitals, read from sa_cassette_.microstate(L).
    [[nodiscard]] int base_idx(int L, bool alpha) const;

    int Ncore_ = -1;                       ///< Number of core (doubly occupied) orbitals
    std::vector<int> active_mo_indices_;   ///< Active orbital MO indices

    bool si_computed_ = false;  ///< Flag: compute_si() has run (post-SCF)

    /// Stored SI Hamiltonian result from compute_si() (for getters).
    /// In multi-SI mode, this is the primary (first) SI result.
    reks::SIResult si_result_;

    std::vector<reks::SIResult> si_results_;

    // Refill C_core_active_buffer_ with [Ca_(:,0..Ncore_), Ca_(:,active_mo_indices_)].
    // Lazy-allocates if shape mismatch.
    void fill_C_core_active();

    // Persistent workspace for build_generalized_fock(). Aliased to its return
    // value. Callers must not hold the SharedMatrix across another call.
    mutable SharedMatrix F_gen_workspace_;

    // Per-iter Ca_subset("SO","OCC") cache. Filled in form_D, read in
    // build_sa_focks within the same SCF iter (Ca_ does not change between
    // them).
    SharedMatrix C_occ_cache_;

    // (Ncore + n_active) column subset of Ca_, refilled at each use site.
    // Avoids per-iter make_shared in build_sa_focks/compute_si.
    SharedMatrix C_core_active_buffer_;

    // UKS XC for microstates whose D_alpha may differ from D_beta.
    std::shared_ptr<psi::UV> uv_potential_;

    // RKS XC for the closed-shell SCF density Da_ (Db_ aliases Da_).
    std::shared_ptr<psi::RV> rv_potential_;

    double vv10_E_rv_ = 0.0;

    /// Polarized version of functional (from build_polarized())
    std::shared_ptr<SuperFunctional> polarized_functional_;

    int reks_debug_ = 0;           ///< 0=none, 1=energies, 2=matrices, 3=all

    // Stage timing (parallel to timer_on/off; gated by reks_debug_>=1).
    mutable std::map<std::string, double> scf_iter_times_;
    mutable std::map<std::string, double> scf_total_times_;  ///< sum over all SCF iterations
    mutable std::map<std::string, double> post_scf_times_;   ///< post-SCF accumulator (compute_si etc.)
    mutable std::chrono::steady_clock::time_point iter_start_time_;
    mutable std::chrono::steady_clock::time_point scf_start_time_;
    mutable int last_logged_iter_ = -1;
    mutable int n_iters_logged_ = 0;
    mutable bool scf_summary_printed_ = false;

    void log_iter_timings_(int iter, double iter_total_seconds) const;
    void log_scf_summary_() const;
    void log_post_scf_summary_(const char* phase_label) const;
    void log_jk_xc_summary_(const char* phase_label,
                            const std::map<std::string, double>& bucket,
                            double phase_total_seconds) const;

    // IPR delocalization penalty (always-on; adds Loewdin IPR to E_tot, F_gen
    // active block, and TRAH Hessian).

    SharedMatrix                      S_half_;           ///< S^{1/2}, built in common_init
    std::vector<int>                  ao2atom_;          ///< AO -> atom center
    std::vector<std::vector<int>>     atom_to_ao_;       ///< inverse map
    int                               n_atoms_ipr_ = 0;  ///< molecule_->natom()

    double      lambda_ipr_ = 0.0;       ///< REKS_DELOC_IPR_PENALTY (constant over SCF)
    std::string ipr_method_ = "LOWDIN";  ///< LOWDIN | MULLIKEN

    // Diagnostic caches, populated inside the compute_ipr_* routines.
    mutable double last_ipr_total_ = 0.0;
    mutable double last_ipr_epen_  = 0.0;
    mutable double last_ipr_gmax_  = 0.0;

    // Lowdin-population memo: the energy/F_gen/Hessian IPR terms call
    // compute_loewdin_populations on the same orbitals within one combined_step.
    // The result depends only on the active columns of Ca_, so it is cached against
    // a clone of those columns and reused while they are unchanged (exact compare,
    // recomputed the moment Ca_ rotates -- no staleness).
    mutable SharedMatrix                          ipr_pop_Ca_act_;
    mutable std::vector<std::vector<double>>      ipr_pop_p_A_;
    mutable std::vector<std::vector<double>>      ipr_pop_a_A_;

    // Rolling IPR history (2-slot) for the DIIS-aliasing guard in form_F.
    double ipr_prev_     = -1.0;
    double ipr_prevprev_ = -1.0;

    // Streak fail-safe: guard disables itself when target basin is unreachable.
    int    ipr_guard_streak_           = 0;
    double ipr_guard_streak_start_ipr_ = -1.0;
    bool   ipr_guard_disabled_         = false;

    /// Build S^{1/2}, ao2atom, atom_to_ao. Throws on non-c1 or singular S.
    void build_ipr_static_data();

    /// Loewdin populations + pair overlaps for current Ca.
    ///   p_A[i][A] = sum_{mu in A} Ctil_{mu i}^2
    ///   a_A[pair_idx(i,j)][A] = sum_{mu in A} Ctil_{mu i} Ctil_{mu j}  (upper-triangle)
    /// LOWDIN uses Ctil = S^{1/2} * Ca; MULLIKEN uses the symmetric mixed-product form.
    void compute_loewdin_populations(
        std::vector<std::vector<double>>& p_A,
        std::vector<std::vector<double>>& a_A) const;

    /// Return E_pen = lambda * IPR_total. Populates last_ipr_{total,epen}.
    double compute_ipr_penalty_energy() const;

    /// Add IPR contribution to the MO-basis generalized Fock active-active
    /// block:  F_gen[p,q] += 2*lambda * sum_A p_A(p) * a_A(p,q).
    /// Single gradient-injection point; TRAH and GVB-DIIS both consume F_gen.
    void add_ipr_contribution_to_F_gen(SharedMatrix F_gen) const;

    /// Add full IPR Hessian contribution (on- and off-diagonal) into hess
    /// active-active block. hess is row-major [N x N] with N = n_rot + n_fon +
    /// n_mfon; only [0..n_rot) x [0..n_rot) is touched.
    void add_ipr_contribution_to_hessian(
        std::vector<double>& hess, int N) const;

    /// One-line per-iteration IPR diagnostic.
    void print_ipr_iteration_diagnostic(int iter, double g_orb_max) const;

    /// Final summary after SCF convergence.
    void print_ipr_final_diagnostic() const;

    // ========================================================================
    // FON Optimization Config (read from options)
    // ========================================================================

    /// Initial m-FON (inter-pair coupling) values per m-geminal. Empty =
    /// leave constructor defaults (1.0). Read from REKS_INITIAL_M_FON array
    /// option. Size must equal sa_cassette_.geminals_active[1].size() if provided.
    std::vector<double> reks_initial_m_fons_;

    /// Experimental m-FON lower bound. < 0 = disabled.
    /// When >= 0, constrains every effective m-geminal FON to
    /// [reks_m_fon_lower_, 2.0] in TRAH and GVB-DIIS SCF paths.
    /// "Effective" = geminals with non-empty generation-1 weight derivs.
    /// Read from REKS_M_FON option.
    double reks_m_fon_lower_ = -1.0;


    std::vector<double> prev_fon_;       ///< prev-iter FON for delta tracking
    double prev_E_total_ = 0.0;          ///< prev-iter E_SA for dE / oscillation
    double prev_dE_ = 0.0;               ///< prev dE for sign-flip detection
    double last_computed_dE_ = 0.0;      ///< dE computed in print_sa_diagnostics before prev_E_total_ update
    int energy_oscillation_count_ = 0;   ///< cumulative dE sign-flip count

    /// Adaptive level-shift + MOM-style reorder applied around F_MO diag in form_C.
    reks::OrbitalGuard orbital_guard_;

    // TRAH combined solver (joint orbital+FON).
    bool use_trah_ = false;                    ///< Use TRAH combined solver
    reks::TRAHState trah_state_;               ///< Trust region persistent state
    bool trah_kappa_disabled_ = false;         ///< Kappa rotations disabled after persistent cycle

    // AHC (Adaptive Hessian Correction): PI-controller from rho feedback adds
    // per-block diagonal shifts to H_oo / H_ff / H_mm; three EMA fractions
    // separate the blocks because their scales differ by ~O(10) at boundary.
    double ahc_rho_smooth_ = 1.0;                 ///< EMA of step quality rho
    double ahc_pred_orb_frac_smooth_ = 0.5;       ///< EMA orbital fraction of pred dE
    /// EMA FON fraction of pred dE, per generation. gen 0 (n) seeds at 0.5,
    /// higher generations at 0.0 (inactive until they carry prediction weight).
    std::array<double, reks::studio::kMaxGen> ahc_pred_fon_frac_smooth_{0.5};
    double ahc_integral_ = 0.0;                   ///< Accumulated I-term for AHC
    static constexpr double AHC_BETA_ = 0.3;      ///< EMA smoothing coefficient
    static constexpr double AHC_I_RATE_ = 0.15;   ///< I-term accumulation rate
    static constexpr double AHC_I_MAX_ = 20.0;    ///< I-term anti-windup cap

    // PGC: Projected Gradient Convergence (diagnostic only)
    bool pgc_boundary_stationary_ = false;      ///< All FON at KKT boundary
    double pgc_gorb_norm_ = 1.0;               ///< ||g_orb|| at boundary
    double prev_gorb_at_boundary_ = -1.0;      ///< ||g_orb|| at previous boundary iter (-1 = not set)
    std::vector<double> prev_orb_step_;        ///< previous raw TRS orbital step (Aitken soft-mode extrapolation)

    // READ guess with all FON pinned at boundary -> zero TRAH step (KKT-OK but
    // wrong basin). On detection, CI-init restarts FON to escape the trap.
    bool read_boundary_trap_ = false;

    // BFGS H_oo: rank-2 quasi-Newton update with Powell damping (PD-preserving),
    // initialized from REKSGradientEngine diagonal. Active for all variants.
    std::vector<double> bfgs_B_;           ///< H_oo Hessian approximation (n_rot*n_rot, row-major)
    std::vector<double> bfgs_prev_g_;      ///< Previous combined gradient (N)
    std::vector<double> bfgs_prev_step_;   ///< Previous applied step (N)
    bool bfgs_initialized_ = false;        ///< Has B been initialized?
    int bfgs_update_count_ = 0;            ///< Number of successful BFGS updates
    int consecutive_bad_rho_ = 0;          ///< Consecutive rho < 0 events (triggers BFGS reset at 2)

    // kDIIS: orbital-gradient DIIS at boundary stagnation (FON locked, kappa
    // converging slowly). Ref: Fischer-Almlof 1992 SO/DIIS, kappa-reset variant.
    std::vector<std::vector<double>> kdiis_g_history_;  ///< Ring buffer of orbital gradients (each n_rot)
    int kdiis_count_ = 0;              ///< Stored gradients in ring buffer (up to KDIIS_MAX_VEC)
    int kdiis_oldest_ = 0;             ///< Index of oldest entry in ring buffer
    bool kdiis_active_ = false;        ///< kDIIS override engaged
    int kdiis_stag_count_ = 0;         ///< Consecutive boundary stagnation iterations
    int kdiis_energy_fail_ = 0;        ///< Consecutive energy increases while kDIIS active
    bool kdiis_used_prev_ = false;     ///< kDIIS was used in previous iteration
    static constexpr int KDIIS_MAX_VEC = 6;    ///< Max gradient vectors in ring buffer
    static constexpr int KDIIS_MIN_VEC = 3;    ///< Min vectors before extrapolation
    static constexpr int KDIIS_TRIGGER = 3;    ///< Stagnation iterations before kDIIS activates

    /// TRAH combined FON+orbital step (called from form_C)
    void combined_step();

    // Active n/m-FON working vectors (joint-position-indexed): map the active
    // geminal pool (sa_cassette_.{n,m}_geminals_active, the optimizer's FON layout)
    // to/from reel_.fon_state. Position i <-> absolute geminal {n,m}_geminals_active[i].
    // Generic per-generation FON working vector (joint-position-indexed within
    // generation gen): maps gen's active geminal pool to/from reel_.fon_state.
    std::vector<double> fon_vector(int gen) const {
        const auto& act = sa_cassette_.geminals_active[gen];
        std::vector<double> v;
        v.reserve(act.size());
        for (int g : act) v.push_back(reel_.fon_state.layers[gen][g].p);
        return v;
    }
    void set_fon_vector(int gen, const std::vector<double>& fons) {
        const auto& act = sa_cassette_.geminals_active[gen];
        if (fons.size() != act.size())
            throw PSIEXCEPTION("set_fon_vector: size does not match active geminal pool");
        for (size_t i = 0; i < act.size(); ++i)
            reel_.fon_state.layers[gen][act[i]] = {fons[i], 2.0 - fons[i]};
    }
    // gen 0 (n) and gen 1 (m) named convenience wrappers for the GVB-DIIS /
    // fon-relax paths that name the two lowest generations explicitly.
    std::vector<double> n_fon_vector() const { return fon_vector(0); }
    void set_n_fon_vector(const std::vector<double>& fons) { set_fon_vector(0, fons); }
    std::vector<double> m_fon_vector() const { return fon_vector(1); }
    void set_m_fon_vector(const std::vector<double>& fons) { set_fon_vector(1, fons); }

    // GVB-DIIS (Muller et al., JCP 100, 1226, 1994).
    bool use_gvb_diis_ = false;                ///< Use GVB-DIIS convergence accelerator
    bool gvb_diis_active_ = false;             ///< GVB-DIIS active (vs TRAH warmup)
    reks::GVBDIISEngine gvb_diis_;             ///< DIIS engine (F^g storage + extrapolation)
    SharedMatrix F_gen_;                       ///< Generalized Fock, set in form_F() for reuse
    double gvb_diis_gorb_norm_ = 0.0;          ///< Full orbital gradient norm for convergence
    double gvb_diis_gorb_prev_ = 0.0;          ///< Previous gorb for stall detection
    int gvb_diis_stall_count_ = 0;             ///< Consecutive iterations without gorb improvement
    bool gvb_diis_had_swaps_ = false;          ///< Orbital swaps in previous form_C (reset DIIS)
    int gvb_diis_start_ = 5;                   ///< First iteration to use F^g (burn-in with F_reks)
    bool gvb_fon_initialized_ = false;         ///< First gvb_fon_step() call sets FON=1.0

    // Orbital-rotation DIIS (Sano 1995 / Brorsen 2024); coexists with CFM,
    // selected by REKS_DIIS_FORMULATION = CFM (default) or ORBITAL.
    enum class DIISFormulation { CFM, ORBITAL };
    DIISFormulation diis_formulation_ = DIISFormulation::CFM;
    reks::OrbitalDIISEngine orbital_diis_;         ///< Orbital-rotation DIIS engine
    SharedMatrix Ca_ref_;                          ///< Frozen baseline for cumulative kappa
    std::vector<double> orbital_diis_cum_kappa_;   ///< Current cumulative kappa (size n_nonred)
    int orbital_diis_cap_streak_ = 0;              ///< Consecutive iters where step cap fired
    // ORBITAL active flag + limit-cycle detector (cap-saturated stall in
    // err_max/gorb -> one-iter-delayed rollback to CFM).
    bool orbital_runtime_active_ = false;
    double orbital_last_err_max_ = -1.0;
    double orbital_last_gorb_ = -1.0;
    int orbital_stall_count_ = 0;
    bool orbital_pending_switch_to_cfm_ = false;
    /// Step cap fired in this form_F's ORBITAL branch (separate signal from
    /// orbital_diis_cap_streak_ so engine self-reset cannot mask detection).
    bool orbital_cap_fired_this_iter_ = false;
    double orbital_stall_tol_ = 1e-7;
    int orbital_stall_max_ = 5;
    /// FON snapshot at ORBITAL activation; restored on limit-cycle fall-back
    /// so CFM resumes from the activation (Ca, FON) instead of the trapped one.
    std::vector<double> n_fon_ref_;
    std::vector<double> m_fon_ref_;

    /// Full orbital-gradient norm over all rotation pairs (aa, ca, cv, av).
    double compute_full_gradient_norm(SharedMatrix F_gen) const;

    /// Single NR step for FON with trust region + boundary guard (GVB-DIIS mode).
    void gvb_fon_step();

    /// Diagnostic: dump the n-FON energy landscape (per-pair 1D scans + a 2D
    /// f0-f1 slice) to a .dat file when env REKS_LANDSCAPE_DUMP_ITER lists the
    /// current iteration. No-op otherwise. Off the production path.
    void dump_fon_landscape(const reks::FONObjective&  obj,
                            const std::vector<double>& fon_before, int P);

    /// Print detailed microstate diagnostics each iteration
    void print_sa_diagnostics();

    /// One-line per-iter diagnostic: "[REKS_DIAG] key=value ..." (grep/awk-friendly).
    void print_iteration_diagnostics();

    // READ-guess FON channel: reel_.fon_state is reset to FON=1.0 each
    // common_init, so saved FON is shuttled through guess_fon_ (set by proc.py)
    // and applied in REKS::guess(). Presence of guess_fon_ + guess_Ca_ marks
    // the loaded basis as trusted (form_C/form_G/combined_step skip resets).
    /// Generation-0 (n) READ guess + READ-restart sentinel.
    SharedMatrix guess_fon_;

    /// READ guesses for the higher FON generations (gen >= 1: m, u, v, w);
    /// slot gen holds that generation's saved FON, null when absent. Generalizes
    /// the former single m-FON twin to every generation the SA pool may activate.
    std::array<SharedMatrix, reks::studio::kMaxGen> guess_fon_upper_;

    /// REKS-specific initialization
    void reks_common_init();

    /// iter<=0 form_C on a trusted READ guess: no-op on Ca_, copies F_MO diagonal
    /// into epsilon_a_. Joint kappa+FON correction is left to combined_step at iter>=1.
    void form_C_read_guess_update();

    /// Allocate all REKS-specific matrices
    void allocate_reks_matrices();

    /// Print per-pool memory footprint of REKS-owned matrices.
    /// `tag` is appended to the header so the same routine can be called at
    /// different sa_cassette points (e.g. "after allocate", "after sa_focks").
    void print_memory_footprint(const std::string& tag) const;

    /// Compute microstate energies E_L
    void compute_sa_energies();

    /// Compute weighting factors C_L (delegates to scf::compute_weights)
    void compute_weighting_factors();

    /// Build each SI cassette's Hamiltonian post-SCF. Fills the SI-only gap of the
    /// Reel caches (reel_.F_MO_arows_*_L, base densities, reel_.E_L) from the
    /// converged orbitals over each cassette's microstates_active (global L, sparse),
    /// relaxes one global SI FON over the cassette union, then diagonalizes per
    /// cassette into si_results_ (si_result_ aliases si_results_[0]).
    void compute_si();

    /// Pure result of state-property computation; print + register live elsewhere.
    struct SIProperties {
        std::vector<std::array<double, 3>> perm_dipole;   ///< [n_si], atomic units
        std::vector<std::array<double, 3>> trans_dipole;  ///< [n_pairs], atomic units
        std::vector<double> osc_str;                      ///< [n_pairs]
    };

    /// Cassette-independent dipole data for compute_state_properties: nuclear + core
    /// dipole and the active-block MO dipole over the frozen orbitals (Ca_fock_transform).
    struct DipoleIntegralCache {
        std::array<double, 3> mu_nuc  = {0.0, 0.0, 0.0};
        std::array<double, 3> mu_core = {0.0, 0.0, 0.0};
        std::array<std::vector<double>, 3> d_act;   ///< [axis][p*N_act+q]
    };

    /// Build the cassette-independent dipole integrals (see DipoleIntegralCache).
    DipoleIntegralCache build_dipole_integral_cache() const;

    /// Pure: permanent + transition dipoles + oscillator strengths for the given
    /// SI cassette and its diagonalized result. rho_diab is the prebuilt diabatic
    /// 1-RDM tensor (rdm::diabatic); dip is the cassette-independent dipole cache.
    SIProperties compute_state_properties(const reks::studio::Cassette& cassette,
                                          const reks::SIResult& sir,
                                          const std::vector<double>& rho_diab,
                                          const DipoleIntegralCache& dip) const;

    /// Always-on MO-consistency block (Ca vs Ca_fock_transform; window around active).
    void print_mo_consistency() const;

    /// Debug-only F_REKS_MO block (off-diag occ/act -> 0 at convergence).
    void print_f_reks_mo_debug() const;

    /// `==> METHOD State Properties (K=N) <==` section banner. Label reflects the
    /// SI cassette's own pool dimension (not the variant catalog default).
    void print_state_properties_header(const reks::studio::Cassette& cassette, int K) const;

    /// SI Hamiltonian + Overlap matrices (uses report::print_si_matrix).
    void print_si_hamiltonian_overlap(const reks::studio::Cassette& cassette,
                                      const reks::SIResult& sir) const;

    /// Per-active-orbital occupations from n-/m-geminals plus orbital energies
    /// and the geminal pair partitioning of every scheme the cassette spans.
    /// n-FON rows for n-layer schemes, m-FON rows for every m-layer scheme.
    void print_fon_table(const reks::studio::Cassette& cassette) const;

    /// Trans dipoles + oscillator strengths (K labels module).
    void print_state_dipoles(const SIProperties& props, int K,
                             const reks::SIResult& sir) const;

    /// Register SI-module data as wfn variables under "<BASE> K=<K>" (and bare
    /// base when primary_alias). Sole call site of set_array_variable for SI data.
    void register_si_wfn_variables(int K,
                                   const reks::SIResult& sir,
                                   const SIProperties& props,
                                   bool primary_alias,
                                   const std::vector<double>& rho_diab);

    // State-resolved natural orbitals / 1-RDM: compute, print, register.

    /// Pure delegate; empty when SI data is missing or fill_diabatic_RDM unavailable.
    /// rho_diab is the prebuilt diabatic 1-RDM tensor (rdm::diabatic).
    reks::StateNaturalOrbitals compute_state_natural(
        const reks::studio::Cassette& cassette, const reks::SIResult& sir,
        const std::vector<double>& rho_diab) const;

    /// Tables A (full SI eigenvector) + B (per-state FONs / NOs) + integrity block.
    void print_state_natural(const reks::StateNaturalOrbitals& nos, int K,
                             const reks::studio::Cassette& cassette,
                             const reks::SIResult& sir,
                             const std::vector<double>& rho_diab) const;

    /// Register NO data as wfn variables: " K=<K>" per module, " STATE=<k>" per state;
    /// also bare aliases when primary_alias.
    void register_natural_wfn_variables(
        int K,
        const reks::StateNaturalOrbitals& nos,
        bool primary_alias);

    void setup_potential() override;  ///< Create UV potential instead of RV
    void save_density_and_energy() override;
    double compute_initial_E() override;
    void damping_update(double damp) override;
    /// REKS-specific guess: READ propagates full Ca (incl. active virtuals)
    /// without touching nalphapi_/nalpha_; all other types delegate to HF::guess().
    void guess() override;
    /// Schmidt-extend C to a full S-orthonormal basis on irrep h, keeping cols
    /// 0..n_loaded-1 fixed and seeding the rest from X. Repairs half-empty Ca_
    /// from non-REKS sources (active virtuals zero in proc.py output).
    static void complete_orbital_basis(SharedMatrix C, SharedMatrix S, SharedMatrix X,
                                       int n_loaded, int h);
    void form_D() override;
    void form_G() override;
    void form_V() override;           ///< Use UV for spin-polarized XC
    void form_F() override;
    SharedMatrix form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) override;  ///< PGC: use ||g_orb|| for convergence at KKT boundary
    void form_C(double shift = 0.0) override;
    double compute_E() override;
    void finalize() override;         ///< Clean up UV potential
    void print_orbitals() override;   ///< 3-section print: Core / Active (with FON) / Virtual

    /// Pair-driven active-space MO ERI build. Builds (ij|kl) tiles only for the
    /// canonical pairs (k<=l) listed in rank1_pairs. Each off-diagonal pair triggers
    /// 2 rank-1 J-builds via the +/- trick u_+/- = (c_k +/- c_l)/sqrt(2);
    /// diagonal (k==l) triggers 1. Universal across JK backends (Disk/Direct/DF/CD/MemDF)
    /// via jk_->compute().
    [[nodiscard]] reks::ActiveEriTiles compute_active_mo_eri(
        const std::vector<int>& active_mo_indices,
        const std::vector<std::pair<int,int>>& rank1_pairs);

    /// Pair-only ERIs for GVB-DIIS Phase B. Builds JK for the n_act active
    /// densities only (M-scaled, per blue paper Section 5) and contracts the
    /// active-active + core-active blocks consumed by compute_gamma_vectors;
    /// the core-core block is never formed. Non-const: refills the persistent
    /// pair_eri_* scratch buffers on the Reel (same pattern as build_F_acc_MO).
    GvbPairEris compute_pair_eris();

    /// Compute two-electron Hessian corrections gamma_aa and gamma_ca
    /// for GVB-DIIS (Phase B, Eq 2.19 in Muller 1994).
    void compute_gamma_vectors(
        const GvbPairEris& pe,
        std::vector<double>& gamma_aa,
        std::vector<double>& gamma_ca) const;

    /// Asymmetric generalized Fock for orbital gradient G[i,a] = 2*(F_gen[i,a]-F_gen[a,i]):
    ///   F_gen[p,q] = sum_L C_L * (n_alpha_L[p] * Fa_L[p,q] + n_beta_L[p] * Fb_L[p,q]).
    /// Asymmetric because row occupation weights differ across core/active/virt;
    /// distinct from the symmetrized reel_.F_reks_MO used for diagonalization.
    SharedMatrix build_generalized_fock() const;

    /// Build reel_.F_acc_MO = transform of Sum_L C_L (Fa_AO_L + Fb_AO_L), the
    /// C_L-weighted accumulated MO Fock. Reconstructed from the persisted JK/XC
    /// pattern components (not from per-L matrices) because the current-iteration
    /// C_L is finalized in form_G after build_sa_focks_MO runs. Supplies the
    /// uniform-weight off-diagonal blocks: assemble_F_reks_MO bulk (0.5x) and
    /// build_generalized_fock core rows (1x). Called once at form_F entry.
    void build_F_acc_MO();

   public:
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional);
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional,
         Options& options, std::shared_ptr<PSIO> psio);
    ~REKS() override;

    /// Create C1 symmetry deep copy
    std::shared_ptr<REKS> c1_deep_copy(std::shared_ptr<BasisSet> basis);

    std::shared_ptr<VBase> V_potential() const override { return rv_potential_; }

    /// Seed the generation-0 (n) active-space FON from a saved wavefunction
    /// (READ-guess path). Matrix must have sa_cassette_.geminals_active[0].size()
    /// entries; values within 1e-8 of {0,2} are clamped inside to avoid boundary
    /// traps. When unset (e.g. RHF->REKS cross-read or pre-FON .npy), form_C iter=0
    /// diagonalizes without an active-active freeze.
    void guess_fon(SharedMatrix fon) { guess_fon_ = fon; }

    /// Read-only access to the READ-guess FON vector (nullptr if not set).
    SharedMatrix guess_fon() const { return guess_fon_; }

    /// Seed a higher-generation (gen >= 1: m, u, v, w) active FON from a saved
    /// wavefunction. Companion to guess_fon(); applied alongside generation 0 in
    /// REKS::guess(). Size must equal sa_cassette_.geminals_active[gen].size().
    void guess_fon_upper(int gen, SharedMatrix fon) { guess_fon_upper_[gen] = fon; }

    /// Read-only access to a higher-generation READ-guess FON (nullptr if not set).
    SharedMatrix guess_fon_upper(int gen) const { return guess_fon_upper_[gen]; }

    /// Total microstate count (Catalog basis).
    [[nodiscard]] int n_microstates() const {
        return sa_cassette_.n_catalog_microstates();
    }

    /// SA microstate count = cardinality of sa_cassette cassette's F_MO build set.
    [[nodiscard]] int n_sa_microstates() const {
        return static_cast<int>(sa_cassette_.microstates_active.size());
    }

    /// Get microstate energy for index L
    [[nodiscard]] double get_microstate_energy(int L) const {
        return reel_.E_L[L];
    }

    /// Get f_interp value for n-geminal g (default: geminal 0)
    [[nodiscard]] double get_f_value(int g = 0) const {
        const auto& layer = reel_.fon_state.layers[0];
        if (g < 0 || g >= static_cast<int>(layer.size())) return 0.0;
        const auto& fon = layer[g];
        return reks::f_interp(fon.p * fon.q);
    }

    /// Get SI Hamiltonian matrix (pre-diagonalization)
    [[nodiscard]] SharedMatrix SI_hamiltonian() const;
    /// Get SI eigenvalues (adiabatic state energies)
    [[nodiscard]] SharedVector SI_energies() const;
    /// Get SI eigenvectors (rows = states)
    [[nodiscard]] SharedMatrix SI_coefficients() const;
    /// Get SI overlap matrix
    [[nodiscard]] SharedMatrix SI_overlap() const;

    /// Bonding-orbital FON of geminal g in generation gen (0=n, 1=m, 2=u, ...).
    [[nodiscard]] double get_fon_p(int g, int gen = 0) const {
        if (gen < 0 || gen >= reks::studio::kMaxGen) return 0.0;
        const auto& layer = reel_.fon_state.layers[gen];
        return (g >= 0 && g < static_cast<int>(layer.size())) ? layer[g].p : 0.0;
    }

    /// Antibonding-orbital FON of geminal g in generation gen (0=n, 1=m, 2=u, ...).
    [[nodiscard]] double get_fon_q(int g, int gen = 0) const {
        if (gen < 0 || gen >= reks::studio::kMaxGen) return 0.0;
        const auto& layer = reel_.fon_state.layers[gen];
        return (g >= 0 && g < static_cast<int>(layer.size())) ? layer[g].q : 0.0;
    }

    /// Get Lagrangian element by index
    [[nodiscard]] double get_lagrangian(int idx) const {
        const auto& l = reel_.lagrangians;
        return (idx >= 0 && idx < static_cast<int>(l.size())) ? l[idx] : 0.0;
    }

    /// Configuration energy E_K = sum_L C_L(K, fons) * E_L[L].
    [[nodiscard]] double get_config_energy(int K) const {
        if (K < 0 || K >= sa_cassette_.n_configs()) return 0.0;
        std::vector<double> C_K(sa_cassette_.n_catalog_microstates(), 0.0);
        sa_cassette_.compute_C_L(K, reel_.fon_state, C_K);
        double E = 0.0;
        for (int L : sa_cassette_.config_microstate_writes(K))
            E += C_K[L] * reel_.E_L[L];
        return E;
    }

    /// Number of n-geminals (PPS layer == geminal slots per generation).
    [[nodiscard]] int n_pairs() const { return sa_cassette_.n_geminals(); }

    /// Scheme tag of n-geminal g (0 = SCF-optimized, >0 = post-SCF).
    [[nodiscard]] int get_n_scheme(int g) const {
        return (g >= 0 && g < sa_cassette_.n_geminals())
            ? sa_cassette_.geminal_templates()[g].scheme : -1;
    }

    /// Total configuration count (variant-global codegen constant).
    [[nodiscard]] int n_configs() const { return sa_cassette_.n_configs(); }

    /// Number of Lagrangian elements (variant-global; SCF accumulates into reel_.lagrangians).
    [[nodiscard]] int n_lagrangians() const {
        return sa_cassette_.n_lagrangian_pairs();
    }

    /// Dimension of the SI Hamiltonian (variant config count, HS excluded).
    /// Exposed to the Python API and the jtests SI-energy harness.
    [[nodiscard]] int n_si_states() const { return sa_cassette_.n_configs(); }

    /// Number of doubly-occupied core orbitals (MOs below the active space).
    [[nodiscard]] int get_Ncore() const { return Ncore_; }

    /// Number of active orbitals.
    [[nodiscard]] int n_active_orbitals() const {
        return sa_cassette_.n_active_orbitals();
    }

    /// MO indices of active orbitals (length n_active_orbitals).
    [[nodiscard]] std::vector<int> get_active_mo_indices() const {
        return active_mo_indices_;
    }

    /// Active accelerators this SCF iter for `@REKS iter ...` status string;
    /// labels in {"CFM-GVB-DIIS","ORB-GVB-DIIS","TRAH","kDIIS"}, empty at iter<=0.
    [[nodiscard]] std::vector<std::string> get_iter_accel_labels() const;

};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
