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
#include "reks_active_space.h"
#include "reks_convergence.h"
#include "reks_trah_solver.h"
#include "reks_gradient_engine.h"
#include "reks_gvb_diis.h"
#include "reks_orbital_diis.h"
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
namespace scf {


/**
 * @class REKS
 * @brief Restricted Ensemble Kohn-Sham (REKS) SCF engine.
 *
 * SCF over a polymorphic active space (REKSActiveSpace); the SCF flow is
 * the same for REKS(2,2), (4,4), etc.
 */
class REKS : public HF {
   protected:
    // Storage previously inherited from RHF.
    SharedMatrix Dold_;
    SharedMatrix G_;
    SharedMatrix J_;
    SharedMatrix K_;
    SharedMatrix wK_;

    /// Active space (SA module for SCF, SI modules for post-SCF).
    std::unique_ptr<reks::REKSActiveSpace> active_space_;

    int Ncore_ = -1;                       ///< Number of core (doubly occupied) orbitals
    std::vector<int> active_mo_indices_;   ///< Active orbital MO indices

    /// Base densities indexed by occupation bitmask (4 for (2,2), 16 for (4,4)).
    std::vector<SharedMatrix> base_densities_;

    // Microstate data: SA-only during SCF, full set after compute_si.
    std::vector<SharedMatrix> F_alpha_micro_;
    std::vector<SharedMatrix> F_beta_micro_;
    std::vector<double> E_micro_;
    std::vector<double> C_micro_;

    SharedMatrix F_reks_;          ///< Assembled coupling Fock matrix (AO basis)
    SharedMatrix F_reks_MO_;       ///< F_reks in MO basis
    bool si_computed_ = false;  ///< Flag: compute_si() has run (post-SCF)

    /// Stored SI Hamiltonian result from compute_si() (for getters).
    /// In multi-SI mode, this is the primary (first) SI result.
    reks::REKSActiveSpace::SIResult si_result_;

    std::vector<std::unique_ptr<reks::REKSActiveSpace>> si_modules_;
    std::vector<reks::REKSActiveSpace::SIResult> si_results_;

    /// Parallel to si_modules_: user K_i from REKS_MULTI_SI[i] (or reks_K if empty).
    /// Keys per-K wfn variables ("SSR ENERGIES K=<K>", etc.).
    std::vector<int> si_module_ids_;

    /// Orbitals per GVB pair (reks[5]); persisted as "REKS G" scalar in finalize().
    int reks_g_ = 0;

    /// JK results from the last build_sa_focks SCF iter, reused by compute_si() so
    /// SA and SI Fock matrices come from the same JK (batch-screening differences
    /// can amplify to ~7 mHa in the SI Hamiltonian via Delta integrals).
    std::vector<SharedMatrix> J_saved_;
    std::vector<SharedMatrix> K_saved_;
    std::vector<SharedMatrix> wK_saved_;

    /// Ca_ snapshot at the AO->MO Fock transform. compute_si() must use this
    /// (not post-convergence Ca_, which form_C/form_D mutate via phase-fix /
    /// localization).
    SharedMatrix Ca_fock_transform_;

    // Pre-allocated work matrices.
    std::vector<SharedMatrix> C_base_;
    SharedMatrix J_work_;
    SharedMatrix Temp_work_;
    std::vector<SharedMatrix> F_MO_alpha_sa_;
    std::vector<SharedMatrix> F_MO_beta_sa_;

    // Spin-polarized XC via UV (UKS) so open-shell microstates with D_alpha != D_beta
    // are handled correctly; closed-shell case collapses to V_alpha = V_beta.
    std::shared_ptr<psi::UV> uv_potential_;

    /// Polarized version of functional (from build_polarized())
    std::shared_ptr<SuperFunctional> polarized_functional_;

    std::vector<SharedMatrix> V_xc_alpha_sa_;
    std::vector<SharedMatrix> V_xc_beta_sa_;
    std::vector<double> E_xc_sa_;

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

    std::string localization_type_;    ///< "NONE" or "BOYS"
    bool localization_done_ = false;
    bool localization_header_printed_ = false;
    void localize_active_space();

    /// Pair-overlap maximizer (ff = |C^p|^2 * S^2 * |C^q|^2) per GVB unit; no-op
    /// when MOs are canonical.
    void delocalize_active_pairs();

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
    // FON Optimization Config (read from options, passed to active_space_)
    // ========================================================================

    /// Initial FON values per n-geminal. Empty = use HAM-DIAG initialization.
    /// Read from REKS_INITIAL_FON array option. Size must equal REKS::n_pairs()
    /// (number of n-geminals in the SA active space) if provided.
    std::vector<double> reks_initial_fons_;

    /// Initial m-FON (inter-pair coupling) values per m-geminal. Empty =
    /// leave constructor defaults (1.0). Read from REKS_INITIAL_M_FON array
    /// option. Size must equal active_space_->n_m_geminals() if provided.
    std::vector<double> reks_initial_m_fons_;

    /// Experimental m-FON lower bound. < 0 = disabled.
    /// When >= 0, constrains every effective m-geminal FON to
    /// [reks_m_fon_lower_, 2.0] in TRAH and GVB-DIIS SCF paths.
    /// "Effective" = geminals with non-empty compute_m_weight_derivs.
    /// Read from REKS_M_FON option.
    double reks_m_fon_lower_ = -1.0;


    // ========================================================================
    // Microstate Flip Diagnostics
    // ========================================================================
    //
    // Track microstate energy ordering to detect "root flipping" - a known
    // convergence problem in MCSCF when two states are nearly degenerate.
    //
    // At avoided crossings, E_micro_[0] and E_micro_[1] can swap ordering,
    // causing SCF to oscillate between different electronic configurations.

    /// Previous iteration microstate energies (for flip detection)
    std::vector<double> prev_E_micro_;

    /// Previous iteration FON values (for delta tracking in diagnostics)
    std::vector<double> prev_fon_;

    /// Count of microstate flips detected during SCF
    int microstate_flip_count_ = 0;

    // ========================================================================
    // Energy Oscillation Diagnostics (for Adaptive Damping)
    // ========================================================================
    //
    // Track total energy changes to detect oscillations that indicate
    // the need for stronger damping or level shift.

    /// Previous total energy for oscillation detection
    double prev_E_total_ = 0.0;

    /// Previous energy change (E[n] - E[n-1]) for direction tracking
    double prev_dE_ = 0.0;

    /// dE computed in print_sa_diagnostics() before prev_E_total_ is updated.
    /// Used by print_iteration_diagnostics() and populate_convergence_state().
    double last_computed_dE_ = 0.0;

    /// Count of energy direction changes (oscillations)
    int energy_oscillation_count_ = 0;

    // Read-only convergence snapshot, refreshed each SCF iteration.
    reks::ConvergenceState convergence_state_;

    /// Populate convergence_state_ from existing diagnostics.
    /// Called at end of form_G() after print_iteration_diagnostics().
    void populate_convergence_state();

    /// Saved from form_C OrbitalGuard for next populate_convergence_state() call
    double last_max_active_mixing_ = 0.0;
    int last_max_mixing_target_ = -1;
    bool last_mixing_is_virtual_ = false;

    /// OrbitalGuard: auto level shift + intrusion diagnostic in form_C
    reks::OrbitalGuard orbital_guard_;

    // TRAH combined solver (joint orbital+FON).
    bool use_trah_ = false;                    ///< Use TRAH combined solver
    reks::TRAHState trah_state_;               ///< Trust region persistent state
    bool trah_kappa_disabled_ = false;         ///< Kappa rotations disabled after persistent cycle

    /// Basin escape for FON boundary traps: detect non-stationary boundary,
    /// reset FON to 1.0, freeze N iters, then release into TRAH joint mode.
    struct BasinEscapeState {
        bool active = false;                ///< Currently in freeze phase
        int freeze_remaining = 0;           ///< Iterations left in freeze
        std::vector<int> boundary_count;    ///< Per-n-geminal: consecutive iters at boundary
        std::vector<int> boundary_count_m;  ///< Per-m-geminal: consecutive iters at boundary
        double pre_escape_energy = 0.0;     ///< E_SA before escape (for comparison)
        bool escape_attempted = false;      ///< Already tried once (don't loop)
    };
    BasinEscapeState basin_escape_;

    // AHC (Adaptive Hessian Correction): PI-controller from rho feedback adds
    // per-block diagonal shifts to H_oo / H_ff / H_mm; three EMA fractions
    // separate the blocks because their scales differ by ~O(10) at boundary.
    double ahc_rho_smooth_ = 1.0;                 ///< EMA of step quality rho
    double ahc_pred_orb_frac_smooth_ = 0.5;       ///< EMA orbital fraction of pred dE
    double ahc_pred_nfon_frac_smooth_ = 0.5;      ///< EMA n-FON fraction of pred dE
    double ahc_pred_mfon_frac_smooth_ = 0.0;      ///< EMA m-FON fraction of pred dE (0 when inactive)
    double ahc_integral_ = 0.0;                   ///< Accumulated I-term for AHC
    static constexpr double AHC_BETA_ = 0.3;      ///< EMA smoothing coefficient
    static constexpr double AHC_I_RATE_ = 0.15;   ///< I-term accumulation rate
    static constexpr double AHC_I_MAX_ = 20.0;    ///< I-term anti-windup cap

    // PGC: Projected Gradient Convergence (diagnostic only)
    bool pgc_boundary_stationary_ = false;      ///< All FON at KKT boundary
    double pgc_gorb_norm_ = 1.0;               ///< ||g_orb|| at boundary
    double prev_gorb_at_boundary_ = -1.0;      ///< ||g_orb|| at previous boundary iter (-1 = not set)

    // READ guess with all FON pinned at boundary -> zero TRAH step (KKT-OK but
    // wrong basin). On detection, CI-init restarts FON to escape the trap.
    bool read_boundary_trap_ = false;

    // Same-role pair mask from Jacobi drift correction in guess(): pairs where
    // H_core was near-degenerate are excluded from gradient zeroing in
    // combined_step() because Jacobi cannot correct their drift.
    std::set<std::pair<int,int>> degenerate_pair_mask_;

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
    bool kdiis_active_ = false;        ///< Currently using kDIIS override
    int kdiis_stag_count_ = 0;         ///< Consecutive boundary stagnation iterations
    int kdiis_energy_fail_ = 0;        ///< Consecutive energy increases while kDIIS active
    bool kdiis_used_prev_ = false;     ///< kDIIS was used in previous iteration
    static constexpr int KDIIS_MAX_VEC = 6;    ///< Max gradient vectors in ring buffer
    static constexpr int KDIIS_MIN_VEC = 3;    ///< Min vectors before extrapolation
    static constexpr int KDIIS_TRIGGER = 3;    ///< Stagnation iterations before kDIIS activates

    /// TRAH combined FON+orbital step (called from form_C)
    void combined_step();

    // GVB-DIIS (Muller et al., JCP 100, 1226, 1994).
    bool use_gvb_diis_ = false;                ///< Use GVB-DIIS convergence accelerator
    bool gvb_diis_active_ = false;             ///< GVB-DIIS currently active (vs TRAH warmup)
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

    // Experimental FON solvers.
    bool debug_fon_ = false;
    bool debug_fon_ci_done_ = false;

    /// FON micro-solver: CI init + NR with golden-ratio line search per SCF iter.
    void debug_fon_solver();
    /// CI-only FON solver for GVB-DIIS: CI-init without NR refinement.
    void ci_fon_solver();
    /// Single NR step for FON with trust region + boundary guard (GVB-DIIS mode).
    void gvb_fon_step();

    // TRAH auto-trigger: log-slope of dD history (a la ORCA).
    std::vector<double> dD_history_;

    /// Print detailed microstate diagnostics each iteration
    void print_sa_diagnostics();

    /// One-line per-iter diagnostic: "[REKS_DIAG] key=value ..." (grep/awk-friendly).
    void print_iteration_diagnostics();

    // FON-solver options (read from Psi4 options, passed to active_space_).
    bool reks_enforce_symmetry_ = false; ///< Enforce n_a = n_b
    std::string reks_branch_criterion_ = "AUTO";
    double reks_energy_tolerance_ = 0.01;
    bool reks_report_all_solutions_ = false;

    // READ-guess FON channel: active_space_ is rebuilt with FON=1.0 each
    // common_init, so saved FON is shuttled through guess_fon_ (set by proc.py)
    // and applied in REKS::guess(). Presence of guess_fon_ + guess_Ca_ marks
    // the loaded basis as trusted (form_C/form_G/combined_step skip resets).
    SharedMatrix guess_fon_;

    /// m-FON twin of guess_fon_; absent for old .npy or n_m_geminals()==0.
    SharedMatrix guess_m_fon_;

    /// Previous REKS Fa (AO); feeds Jacobi projection drift correction in guess().
    SharedMatrix guess_Fa_;

    /// Previous epsilon_a (= diag(Fa_MO)); Fa eigenvalues split mirror GVB pairs
    /// (~0.05 Eh for H6 p0/p2) where H_core eigenvalues are degenerate.
    std::shared_ptr<Vector> guess_epsilon_;

    /// REKS-specific initialization
    void reks_common_init();

    /// iter<=0 form_C on a trusted READ guess: no-op on Ca_, copies F_MO diagonal
    /// into epsilon_a_. Joint kappa+FON correction is left to combined_step at iter>=1.
    void form_C_read_guess_update();

    /// Allocate all REKS-specific matrices
    void allocate_reks_matrices();

    /// Build base density matrices D00, D10, D01, D11
    void build_base_densities();

    /// Build UHF-like Fock matrices for each SA microstate
    void build_sa_focks();

    /// Compute microstate energies E_L
    void compute_sa_energies();

    /// Newton-Raphson FON optimization (dispatcher)
    void rex_solver();

    /// Compute weighting factors C_L (delegates to active_space_)
    void compute_weighting_factors();

    /// Compute SI-only microstates post-SCF and build SI Hamiltonian.
    /// Uses local arrays for SI Fock/energy/F_MO (not stored in member arrays).
    /// Stores results in si_result_ and fills E_micro_[n_sa..n_total-1].
    void compute_si();

    /// Debug output: header
    void print_reks_header() const;
    /// Debug output: iteration info
    void print_reks_iteration(int iter, double E_tot, double dE, double dD) const;
    /// Debug output: FON info
    void print_fon_info() const;
    /// Print SI-SA state energies (called after SCF convergence)
    void print_SI_energies() const;

    /// Pure result of state-property computation; print + register live elsewhere.
    struct SIProperties {
        std::vector<std::array<double, 3>> perm_dipole;   ///< [n_si], atomic units
        std::vector<std::array<double, 3>> trans_dipole;  ///< [n_pairs], atomic units
        std::vector<double> osc_str;                      ///< [n_pairs]
    };

    /// Pure: permanent + transition dipoles + oscillator strengths from si_result_.
    SIProperties compute_state_properties() const;

    /// Print state properties to outfile (K labels module).
    void print_state_properties(const SIProperties& props, int K) const;

    /// Register SI-module data as wfn variables under "<BASE> K=<K>" (and bare
    /// base when primary_alias). Sole call site of set_array_variable for SI data.
    void register_si_wfn_variables(int K,
                                   const reks::REKSActiveSpace::SIResult& sir,
                                   const SIProperties& props,
                                   bool primary_alias);

    // State-resolved natural orbitals / 1-RDM (compute/print/register, mirrors SI).

    /// Pure delegate; empty when SI data is missing or fill_diabatic_RDM unavailable.
    reks::REKSActiveSpace::StateNaturalOrbitals compute_state_natural() const;

    /// Tables A (full SI eigenvector) + B (per-state FONs / NOs) + integrity block.
    void print_state_natural(const reks::REKSActiveSpace::StateNaturalOrbitals& nos,
                             int K) const;

    /// Register NO data as wfn variables: " K=<K>" per module, " STATE=<k>" per state;
    /// also bare aliases when primary_alias.
    void register_natural_wfn_variables(
        int K,
        const reks::REKSActiveSpace::StateNaturalOrbitals& nos,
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

    /// Pair-driven active-space MO ERI build. Builds (ij|kl) tiles only for the
    /// canonical pairs (k<=l) listed in rank1_pairs. Each off-diagonal pair triggers
    /// 2 rank-1 J-builds via the +/- trick u_+/- = (c_k +/- c_l)/sqrt(2);
    /// diagonal (k==l) triggers 1. Universal across JK backends (Disk/Direct/DF/CD/MemDF)
    /// via jk_->compute().
    [[nodiscard]] reks::ActiveEriTiles compute_active_mo_eri(
        const std::vector<int>& active_mo_indices,
        const std::vector<std::pair<int,int>>& rank1_pairs);

    /// Pair-only ERIs for GVB-DIIS Phase B. Layout [J | K], size 2*M*M
    /// (M = Ncore + n_act):
    ///   J[p,q] = (pp|qq),  K[p,q] = (pq|pq)  (Mulliken).
    std::vector<double> compute_pair_eris() const;

    /// Compute two-electron Hessian corrections gamma_aa and gamma_ca
    /// for GVB-DIIS (Phase B, Eq 2.19 in Muller 1994).
    /// pair_eris layout: see compute_pair_eris() (size 2*M*M).
    void compute_gamma_vectors(
        const std::vector<double>& pair_eris, int M,
        std::vector<double>& gamma_aa,
        std::vector<double>& gamma_ca) const;

    /// Asymmetric generalized Fock for orbital gradient G[i,a] = 2*(F_gen[i,a]-F_gen[a,i]):
    ///   F_gen[p,q] = sum_L C_L * (n_alpha_L[p] * Fa_L[p,q] + n_beta_L[p] * Fb_L[p,q]).
    /// Asymmetric because row occupation weights differ across core/active/virt;
    /// distinct from the symmetrized F_reks_MO_ used for diagonalization.
    /// Ref: Q-Chem manual Sec. 7.9.5 (CASSCF orbital gradient).
    SharedMatrix build_generalized_fock() const;

   public:
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional);
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional,
         Options& options, std::shared_ptr<PSIO> psio);
    ~REKS() override;

    /// Create C1 symmetry deep copy
    std::shared_ptr<REKS> c1_deep_copy(std::shared_ptr<BasisSet> basis);

    /// Return UV potential for Python finalize (quadrature_values)
    std::shared_ptr<VBase> V_potential() const override { return uv_potential_; }

    /// Seed active-space FON from a saved wavefunction (READ-guess path).
    /// Matrix must have n_n_geminals() entries; values within 1e-8 of {0,2}
    /// are clamped inside to avoid boundary traps. When unset (e.g. RHF->REKS
    /// cross-read or pre-FON .npy), form_C iter=0 falls back to blind-diag.
    void guess_fon(SharedMatrix fon) { guess_fon_ = fon; }

    /// Read-only access to the READ-guess FON vector (nullptr if not set).
    SharedMatrix guess_fon() const { return guess_fon_; }

    /// Seed the active-space m-FON vector from a saved wavefunction.
    /// Parallel to guess_fon(); applied alongside n-FON in REKS::guess().
    /// Size must equal active_space_->n_m_geminals() (row or column layout).
    void guess_m_fon(SharedMatrix m_fon) { guess_m_fon_ = m_fon; }

    /// Read-only access to the READ-guess m-FON vector (nullptr if not set).
    SharedMatrix guess_m_fon() const { return guess_m_fon_; }

    /// Seed previous REKS Fa for the Jacobi projection drift correction in guess().
    /// Fa eigenvalues split mirror-equivalent GVB pairs (H_core does not).
    void guess_Fa(SharedMatrix Fa) { guess_Fa_ = Fa; }
    SharedMatrix guess_Fa() const { return guess_Fa_; }

    /// Seed orbital energies for the Jacobi projection drift correction.
    void guess_epsilon(std::shared_ptr<Vector> eps) { guess_epsilon_ = eps; }
    std::shared_ptr<Vector> guess_epsilon() const { return guess_epsilon_; }

    /// Get active space definition
    [[nodiscard]] const reks::REKSActiveSpace& active_space() const {
        return *active_space_;
    }

    /// Get number of microstates
    [[nodiscard]] int n_microstates() const {
        return active_space_->n_microstates();
    }

    /// Get number of SA microstates (non-zero C_L during SCF)
    [[nodiscard]] int n_sa_microstates() const {
        return active_space_->n_sa_microstates();
    }

    /// Get microstate energy for index L
    [[nodiscard]] double get_microstate_energy(int L) const {
        return E_micro_[L];
    }

    /// Get weighting factor for microstate L
    [[nodiscard]] double get_C_L(int L) const {
        return C_micro_[L];
    }

    /// Get f_interp value for n-geminal (default: geminal 0)
    [[nodiscard]] double get_f_value(int pair = 0) const {
        if (pair < 0 || pair >= active_space_->n_n_geminals()) return 0.0;
        const auto& g = active_space_->n_geminal(pair);
        return reks::f_interp(g.fon_p * g.fon_q);
    }

    /// Get SI Hamiltonian matrix (pre-diagonalization)
    [[nodiscard]] SharedMatrix SI_hamiltonian() const;
    /// Get SI eigenvalues (adiabatic state energies)
    [[nodiscard]] SharedVector SI_energies() const;
    /// Get SI eigenvectors (rows = states)
    [[nodiscard]] SharedMatrix SI_coefficients() const;
    /// Get SI overlap matrix
    [[nodiscard]] SharedMatrix SI_overlap() const;

    /// Get FON for bonding orbital of n-geminal i
    [[nodiscard]] double get_fon_p(int pair) const {
        return (pair >= 0 && pair < active_space_->n_n_geminals())
            ? active_space_->n_geminal(pair).fon_p : 0.0;
    }

    /// Get FON for antibonding orbital of n-geminal i
    [[nodiscard]] double get_fon_q(int pair) const {
        return (pair >= 0 && pair < active_space_->n_n_geminals())
            ? active_space_->n_geminal(pair).fon_q : 0.0;
    }

    /// Get Lagrangian element by index
    [[nodiscard]] double get_lagrangian(int idx) const {
        const auto& l = active_space_->get_lagrangians();
        return (idx >= 0 && idx < static_cast<int>(l.size())) ? l[idx] : 0.0;
    }

    /// Get configuration energy by index K
    [[nodiscard]] double get_config_energy(int K) const {
        return active_space_->config_energy(K, E_micro_);
    }

    /// Number of n-geminals.
    [[nodiscard]] int n_pairs() const { return active_space_->n_n_geminals(); }

    /// Scheme tag of n-geminal g (0 = SCF-optimized, >0 = post-SCF).
    [[nodiscard]] int get_n_scheme(int g) const {
        return (g >= 0 && g < active_space_->n_n_geminals())
            ? active_space_->n_geminal(g).scheme : -1;
    }

    /// Get FON for bonding orbital of m-geminal g
    [[nodiscard]] double get_m_fon_p(int g) const {
        return (g >= 0 && g < active_space_->n_m_geminals())
            ? active_space_->m_geminal(g).fon_p : 0.0;
    }

    /// Get FON for antibonding orbital of m-geminal g
    [[nodiscard]] double get_m_fon_q(int g) const {
        return (g >= 0 && g < active_space_->n_m_geminals())
            ? active_space_->m_geminal(g).fon_q : 0.0;
    }

    /// Number of m-geminals.
    [[nodiscard]] int n_m_pairs() const { return active_space_->n_m_geminals(); }

    /// Scheme tag of m-geminal g (0 = SCF-optimized, >0 = post-SCF).
    [[nodiscard]] int get_m_scheme(int g) const {
        return (g >= 0 && g < active_space_->n_m_geminals())
            ? active_space_->m_geminal(g).scheme : -1;
    }

    /// Number of configurations (SA + SI-only)
    [[nodiscard]] int n_configs() const { return active_space_->n_configs(); }

    /// Number of Lagrangian elements
    [[nodiscard]] int n_lagrangians() const {
        return static_cast<int>(active_space_->get_lagrangians().size());
    }

    /// Number of SI states
    [[nodiscard]] int n_si_states() const { return active_space_->n_si_states(); }

    /// Number of doubly-occupied core orbitals (MOs below the active space).
    [[nodiscard]] int get_Ncore() const { return Ncore_; }

    /// Number of active orbitals (size of active_mo_indices_).
    [[nodiscard]] int n_active_orbitals() const {
        return static_cast<int>(active_mo_indices_.size());
    }

    /// MO indices of active orbitals (length n_active_orbitals).
    [[nodiscard]] std::vector<int> get_active_mo_indices() const {
        return active_mo_indices_;
    }

};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
