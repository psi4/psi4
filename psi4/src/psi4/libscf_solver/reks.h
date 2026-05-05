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
 * @brief Restricted Ensemble Kohn-Sham (REKS) SCF engine
 *
 * This class implements the REKS SCF procedure using a pluggable
 * active space definition (REKSActiveSpace). The SCF algorithm is
 * the same for all REKS variants (2,2), (4,4), etc.
 *
 * Architecture:
 * - Level 1: reks_math.h - pure math functions (f_interp, etc.)
 * - Level 2: reks_active_space.h - active space interface + implementations
 * - Level 3: reks.h/cc - SCF engine (this class)
 *
 *
 * References:
 * - Filatov, M. "Note on SA-REKS, SSR, CP-REKS implementation" (2024)
 * - Filatov, M.; Shaik, S. Chem. Phys. Lett. 1999, 304, 429-437
 * - Filatov, M. et al. J. Chem. Phys. 147, 064104 (2017)
 */
class REKS : public HF {
   protected:
    // ========================================================================
    // Storage (previously inherited from RHF)
    // ========================================================================

    SharedMatrix Dold_;
    SharedMatrix G_;
    SharedMatrix J_;
    SharedMatrix K_;
    SharedMatrix wK_;

    // ========================================================================
    // Active Space (polymorphic)
    // ========================================================================

    /// Active space (SA module for SCF, SI modules for post-SCF)
    std::unique_ptr<reks::REKSActiveSpace> active_space_;

    // ========================================================================
    // Core Orbital Information
    // ========================================================================

    int Ncore_ = -1;                       ///< Number of core (doubly occupied) orbitals
    std::vector<int> active_mo_indices_;   ///< Active orbital MO indices (generalized from active_r_, active_s_)

    // ========================================================================
    // Base Density Matrices (generalized for REKS(N,M))
    // ========================================================================

    /// Base densities indexed by occupation bitmask
    /// For REKS(2,2): 4 densities (patterns 0-3)
    /// For REKS(4,4): 16 densities (patterns 0-15)
    std::vector<SharedMatrix> base_densities_;

    // ========================================================================
    // Microstate Data (dynamically sized: SA microstates during SCF, all after compute_si)
    // ========================================================================

    std::vector<SharedMatrix> F_alpha_micro_;  ///< Alpha Fock for each microstate
    std::vector<SharedMatrix> F_beta_micro_;   ///< Beta Fock for each microstate
    std::vector<double> E_micro_;              ///< Energy for each microstate
    std::vector<double> C_micro_;              ///< Weighting factors for each microstate

    // ========================================================================
    // Coupling Fock Matrix
    // ========================================================================

    SharedMatrix F_reks_;          ///< Assembled coupling Fock matrix (AO basis)
    SharedMatrix F_reks_MO_;       ///< F_reks in MO basis
    bool si_computed_ = false;  ///< Flag: compute_si() has run (post-SCF)

    /// Stored SI Hamiltonian result from compute_si() (for getters).
    /// In multi-SI mode, this is the primary (first) SI result.
    reks::REKSActiveSpace::SIResult si_result_;

    std::vector<std::unique_ptr<reks::REKSActiveSpace>> si_modules_;
    std::vector<reks::REKSActiveSpace::SIResult> si_results_;

    /// Parallel to si_modules_: user-supplied K_i from REKS_MULTI_SI[i] (or
    /// single reks_K if REKS_MULTI_SI is empty). Used to key per-K wavefunction
    /// variables: "SSR ENERGIES K=<K>", "SSR HAMILTONIAN K=<K>", etc.
    std::vector<int> si_module_ids_;

    /// Number of orbitals per GVB pair (reks[5]). Saved in reks_common_init
    /// for persistence of "REKS G" scalar variable in finalize().
    int reks_g_ = 0;

    /// Saved JK results from the last SCF iteration of build_sa_focks().
    /// Reused by compute_si() so that SA and SI Fock matrices come
    /// from the same JK computation. PK integrals are theoretically
    /// deterministic per-density, but batch-level screening can introduce
    /// sub-uHa differences that amplify to ~7 mHa in the SI Hamiltonian
    /// via Delta integrals.
    std::vector<SharedMatrix> J_saved_;
    std::vector<SharedMatrix> K_saved_;
    std::vector<SharedMatrix> wK_saved_;

    /// MO coefficient matrix saved at the point of AO->MO Fock transform.
    /// After SCF convergence, form_C() modifies Ca_ (phase-fixing from
    /// diagonalization) and form_D() modifies it further (localization).
    /// compute_si() must use the SAME Ca_ that form_F() used for the
    /// AO->MO transform, not the post-convergence Ca_.
    SharedMatrix Ca_fock_transform_;

    // ========================================================================
    // Pre-allocated Work Matrices (for HPC efficiency)
    // ========================================================================

    /// Work matrices for C columns for each base density pattern
    std::vector<SharedMatrix> C_base_;     ///< Generalized from C_D00_, C_D10_, etc.
    SharedMatrix J_work_;                   ///< Work matrix: temporary for J_total
    SharedMatrix Temp_work_;                ///< Work matrix: temporary for AO-to-MO transforms
    std::vector<SharedMatrix> F_MO_alpha_sa_;  ///< Pre-allocated MO-basis alpha Fock
    std::vector<SharedMatrix> F_MO_beta_sa_;   ///< Pre-allocated MO-basis beta Fock

    // ========================================================================
    // XC (Exchange-Correlation) Support - Spin-Polarized via UV
    // ========================================================================
    //
    // REKS uses UV (UKS) potential for spin-polarized XC computation.
    // This allows proper treatment of open-shell microstates (L=2, L=3)
    // where alpha and beta densities differ.
    //
    // For closed-shell microstates (D_alpha = D_beta), UV gives V_alpha = V_beta
    // automatically, so this approach is universal.

    /// UV potential for spin-polarized XC (replaces RV from RHF)
    std::shared_ptr<psi::UV> uv_potential_;

    /// Polarized version of functional (from build_polarized())
    std::shared_ptr<SuperFunctional> polarized_functional_;

    std::vector<SharedMatrix> V_xc_alpha_sa_;  ///< Alpha XC potential for each SA microstate
    std::vector<SharedMatrix> V_xc_beta_sa_;   ///< Beta XC potential for each microstate
    std::vector<double> E_xc_sa_;              ///< XC energy for each microstate

    // ========================================================================
    // Debug Level
    // ========================================================================

    int reks_debug_ = 0;           ///< 0=none, 1=energies, 2=matrices, 3=all

    // ========================================================================
    // Stage timing (chrono-based, parallel to timer_on/off; gated by reks_debug_>=1)
    // ========================================================================

    mutable std::map<std::string, double> scf_iter_times_;   ///< current SCF iteration accumulator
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

    // ========================================================================
    // Orbital Localization for Active Space
    // ========================================================================

    std::string localization_type_;    ///< "NONE" or "BOYS"
    bool localization_done_ = false;   ///< Track if localization has been applied
    bool localization_header_printed_ = false;  ///< Print header only once (not static for thread safety)
    /// Apply Boys localization to active space orbitals
    void localize_active_space();

    // ========================================================================
    // Pair Delocalization
    // ========================================================================
    //
    // Enforce canonical (delocalized) active MOs by maximizing the pair
    // overlap metric ff = |C^p|^2 * S^2 * |C^q|^2 for each GVB pair.
    // Called every SCF iteration after orbital rotation (exp(K) or Fock diag).
    // No parameters: self-limiting (no-op when MOs are already canonical).

    /// Delocalize active MO pairs via Givens rotation (pair overlap maximization)
    void delocalize_active_pairs();

    // ========================================================================
    // IPR Delocalization Penalty (always-on; Loewdin-population IPR added to
    // total energy, generalized Fock active-active block, and TRAH Hessian).
    // ========================================================================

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

    // Rolling IPR history for DIIS-aliasing guard. Two-slot buffer:
    // ipr_prev_ holds IPR from the previous SCF iteration, ipr_prevprev_
    // from the one before. A monotonic rise across all three consecutive
    // iterations, while IPR is already on the localization side of its
    // healthy-drift buffer, flags aliased DIIS extrapolation and triggers
    // a conservative (no-extrapolate + reset) step in the GVB-DIIS block.
    double ipr_prev_     = -1.0;
    double ipr_prevprev_ = -1.0;

    // Streak fail-safe for IPR-guard. When the guard keeps firing for
    // ipr_guard_streak_limit_ consecutive iterations with no net IPR drop
    // relative to the streak's starting value, the target basin is
    // unreachable from the current trajectory. The guard disables itself
    // so SCF converges to its natural (lowest-energy) basin instead of
    // grinding through hundreds of unproductive raw-gradient steps.
    int    ipr_guard_streak_           = 0;
    double ipr_guard_streak_start_ipr_ = -1.0;
    bool   ipr_guard_disabled_         = false;

    /// Build S^{1/2}, ao2atom, atom_to_ao. Throws on non-c1 or singular S.
    void build_ipr_static_data();

    /// Compute Lowdin populations and pair overlaps for the current Ca.
    ///   p_A[i][A] = sum_{mu in A} Ctil_{mu i}^2
    ///   a_A[pair_idx(i,j)][A] = sum_{mu in A} Ctil_{mu i} Ctil_{mu j}  (upper-triangle)
    /// where Ctil = S^{1/2} * Ca[:, active] for LOWDIN; for MULLIKEN an
    /// equivalent mixed-product form is used.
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

    // ========================================================================
    // Convergence State (read-only snapshot, populated each SCF iteration)
    // ========================================================================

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

    // ========================================================================
    // TRAH Combined Solver (joint orbital+FON optimization)
    // ========================================================================

    bool use_trah_ = false;                    ///< Use TRAH combined solver
    reks::TRAHState trah_state_;               ///< Trust region persistent state
    bool trah_kappa_disabled_ = false;         ///< Kappa rotations disabled after persistent cycle

    /// Basin escape: freeze-and-relax for FON boundary traps.
    /// Detects when FON is stuck at boundary with large |g_fon| (not a stationary point),
    /// resets FON to 1.0, freezes for N iterations (orbital-only optimization via DIIS),
    /// then releases for TRAH joint optimization in the correct basin.
    struct BasinEscapeState {
        bool active = false;                ///< Currently in freeze phase
        int freeze_remaining = 0;           ///< Iterations left in freeze
        std::vector<int> boundary_count;    ///< Per-n-geminal: consecutive iters at boundary
        std::vector<int> boundary_count_m;  ///< Per-m-geminal: consecutive iters at boundary
        double pre_escape_energy = 0.0;     ///< E_SA before escape (for comparison)
        bool escape_attempted = false;      ///< Already tried once (don't loop)
    };
    BasinEscapeState basin_escape_;

    // AHC: Adaptive Hessian Correction (PI-controller from rho feedback).
    // Adds diagonal shift to H_oo, H_ff (n-FON), H_mm (m-FON) when step quality
    // rho is low. Three separate EMA fractions (summing to 1) drive three
    // separate lambdas, because H_ff and H_mm differ by ~O(10) near the
    // boundary and a lumped mean biases one block.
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

    // READ boundary trap detection: READ guess with all FON on boundary
    // can produce zero TRAH step (KKT-satisfied but wrong basin).
    // When detected, CI-init restarts FON to escape the trap.
    bool read_boundary_trap_ = false;           ///< Zero-step at boundary after READ detected

    // Degenerate same-role pair mask from Jacobi drift correction in guess().
    // Entry (i,j) is true if active orbital pair (i,j) was skipped by Jacobi
    // due to near-degenerate H_core eigenvalues. These directions are excluded
    // from the gradient zeroing in combined_step() because Jacobi cannot
    // correct their drift, so zeroing would only accumulate it.
    std::set<std::pair<int,int>> degenerate_pair_mask_;

    // BFGS: quasi-Newton Hessian for H_oo block.
    // Replaces diagonal H_oo with full Hessian learned from gradient history.
    // Rank-2 BFGS update with Powell damping guarantees positive definiteness.
    // Initialized from REKSGradientEngine diagonal H (same starting point).
    // Works for all variants: REKS(2,2) N=2 through REKS(6,6) N=18.
    std::vector<double> bfgs_B_;           ///< H_oo Hessian approximation (n_rot*n_rot, row-major)
    std::vector<double> bfgs_prev_g_;      ///< Previous combined gradient (N)
    std::vector<double> bfgs_prev_step_;   ///< Previous applied step (N)
    bool bfgs_initialized_ = false;        ///< Has B been initialized?
    int bfgs_update_count_ = 0;            ///< Number of successful BFGS updates
    int consecutive_bad_rho_ = 0;          ///< Consecutive rho < 0 events (triggers BFGS reset at 2)

    // kDIIS: DIIS acceleration on orbital gradients at boundary stagnation.
    // When FON is locked at KKT boundary and kappa converges slowly (x0.9/iter),
    // kDIIS interpolates gradient history to extrapolate optimal kappa direction.
    // Reference: Fischer-Almlof 1992 SO/DIIS, simplified for kappa-reset basis.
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

    // ========================================================================
    // GVB-DIIS (Muller et al. JCP 100, 1226, 1994)
    // ========================================================================

    bool use_gvb_diis_ = false;                ///< Use GVB-DIIS convergence accelerator
    bool gvb_diis_active_ = false;             ///< GVB-DIIS currently active (vs TRAH warmup)
    reks::GVBDIISEngine gvb_diis_;             ///< DIIS engine (F^g storage + extrapolation)
    SharedMatrix F_gen_;                        ///< Generalized Fock, set in form_F() for reuse
    double gvb_diis_gorb_norm_ = 0.0;          ///< Full orbital gradient norm for convergence
    double gvb_diis_gorb_prev_ = 0.0;          ///< Previous gorb for stall detection
    int gvb_diis_stall_count_ = 0;             ///< Consecutive iterations without gorb improvement
    bool gvb_diis_had_swaps_ = false;          ///< Orbital swaps in previous form_C (reset DIIS)
    int gvb_diis_start_ = 5;                   ///< First iteration to use F^g (burn-in with F_reks)
    bool gvb_fon_initialized_ = false;         ///< First gvb_fon_step() call sets FON=1.0

    // ----- Orbital-rotation DIIS path (Sano 1995 / Brorsen 2024) -----
    // Co-exists with the CFM (Muller 1994) path. Selected at runtime via
    // REKS_DIIS_FORMULATION = CFM (default) or ORBITAL.
    enum class DIISFormulation { CFM, ORBITAL };
    DIISFormulation diis_formulation_ = DIISFormulation::CFM;
    reks::OrbitalDIISEngine orbital_diis_;       ///< Orbital-rotation DIIS engine
    SharedMatrix Ca_ref_;                          ///< Frozen baseline for cumulative kappa
    std::vector<double> orbital_diis_cum_kappa_;   ///< Current cumulative kappa (size n_nonred)
    int orbital_diis_cap_streak_ = 0;              ///< Consecutive iters where step cap fired
    /// Pure-ORBITAL by default + fall-back-to-CFM on detected limit cycle.
    /// `orbital_runtime_active_` starts true at activation (matches Sano 1995
    /// defaults). The detector below tracks `err_max` and `gorb` constancy
    /// across ORBITAL iterations: if both stay within `orbital_stall_tol_`
    /// for `orbital_stall_max_` consecutive iters while the step cap is
    /// firing, that is a cap-saturated limit cycle outside the convergence
    /// basin (observed: REKS44 c2h4_dimer SAD, identical block norms at
    /// iter 50/100/149). The pending-switch flag triggers a one-iter-delayed
    /// rollback to CFM at the start of the next form_F call.
    bool orbital_runtime_active_ = false;
    double orbital_last_err_max_ = -1.0;
    double orbital_last_gorb_ = -1.0;
    int orbital_stall_count_ = 0;
    bool orbital_pending_switch_to_cfm_ = false;
    /// Per-iter boolean: true if step cap fired during this form_F's ORBITAL
    /// branch. Independent of orbital_diis_cap_streak_ (which the engine
    /// zeroes every 3 saturating iters for its own DIIS-history-reset logic);
    /// the limit-cycle detector reads this signal so the engine's reset does
    /// not mask the cap-firing observation.
    bool orbital_cap_fired_this_iter_ = false;
    /// Tolerance for considering err_max / gorb "unchanged" iter-to-iter.
    double orbital_stall_tol_ = 1e-7;
    /// Number of consecutive stalled iters before switching to CFM.
    int orbital_stall_max_ = 5;
    /// FON snapshot at ORBITAL activation. Restored on limit-cycle fall-back so
    /// CFM-after-fallback resumes from the same (Ca, FON) starting point that
    /// CFM-from-SAD would have at the activation iter -- otherwise the
    /// boundary-FON inherited from the limit cycle steers CFM into a different
    /// basin than CFM-only converges to.
    std::vector<double> n_fon_ref_;
    std::vector<double> m_fon_ref_;

    /// Compute full orbital gradient norm from generalized Fock matrix.
    /// Includes all rotation pairs: active-active, core-active, core-virtual, active-virtual.
    double compute_full_gradient_norm(SharedMatrix F_gen) const;

    // ========================================================================
    // Debug FON Solver (experimental alternative path)
    // ========================================================================

    bool debug_fon_ = false;                   ///< Use experimental FON solver
    bool debug_fon_ci_done_ = false;           ///< CI-init done (first iteration only)

    /// FON micro-solver: CI init + NR with golden-ratio line search per SCF iter.
    void debug_fon_solver();
    /// CI-only FON solver for GVB-DIIS: CI-init without NR refinement.
    void ci_fon_solver();
    /// Single NR step for FON with trust region + boundary guard (GVB-DIIS mode).
    void gvb_fon_step();

    // ========================================================================
    // TRAH Auto-Trigger Diagnostics
    // ========================================================================
    //
    // Track convergence rate to detect when TRAH-style optimization might help.
    // ORCA monitors log-slope of gradient; if slope is too shallow, TRAH triggers.

    /// History of density changes (dD) for log-slope calculation (last 5 values)
    std::vector<double> dD_history_;

    /// Print detailed microstate diagnostics each iteration
    void print_sa_diagnostics();

    /// Print single-line parseable diagnostic summary for each SCF iteration.
    /// Format: [REKS_DIAG] key=value key=value ... (one line, all data)
    /// Grep-friendly, parseable by awk/pandas. Emitted at debug >= 1.
    void print_iteration_diagnostics();

    // ========================================================================
    // FON Solver Configuration (read from options, passed to active_space_)
    // ========================================================================

    bool reks_enforce_symmetry_ = false; ///< Enforce n_a = n_b
    std::string reks_branch_criterion_ = "AUTO";
    double reks_energy_tolerance_ = 0.01;
    bool reks_report_all_solutions_ = false;

    // ========================================================================
    // READ-guess FON channel
    // ========================================================================
    //
    // FON is state that lives inside active_space_ and is lost across SCF
    // invocations because active_space_ is rebuilt in reks_common_init with
    // default FON=1.0. For REKS->REKS READ restarts we route the saved FON
    // vector through this member (set by proc.py via the guess_fon() setter)
    // and apply it in REKS::guess() before the first form_F.
    //
    // Presence of guess_fon_ (together with guess_Ca_) also signals to
    // form_C, form_G, and combined_step that the loaded active-space basis
    // is trusted: active-active block is frozen in form_C iter=0, rex_solver
    // is skipped in form_G iter=0, and the CI-init FON reset in
    // combined_step's first call is bypassed.
    SharedMatrix guess_fon_;

    /// READ-guess vector for m-FON (inter-pair coupling).
    /// Parallel to guess_fon_ but for m_geminals_. Set by proc.py when the
    /// saved wavefunction carries a "REKS M_FON" array variable. Applied in
    /// REKS::guess() with the same boundary-clamping logic as guess_fon_.
    /// Absent when the saved .npy predates m-FON persistence or when
    /// n_m_geminals() == 0 (no m-FON degrees of freedom).
    SharedMatrix guess_m_fon_;

    /// Converged Fa from the previous REKS calculation (AO basis of previous geometry).
    /// Used by the Jacobi projection drift correction in REKS::guess().
    /// Set by proc.py via guess_Fa() setter during READ-guess path.
    SharedMatrix guess_Fa_;

    /// Converged orbital energies (epsilon_a) from the previous REKS calculation.
    /// These are Fa eigenvalues = diagonal of Fa_MO. Used by the Jacobi rotation
    /// in REKS::guess() to determine the degeneracy criterion: unlike H_core
    /// eigenvalues, Fa eigenvalues distinguish mirror-equivalent GVB pairs
    /// through electron-electron interaction (splitting ~0.05 Eh for H6 p0/p2).
    std::shared_ptr<Vector> guess_epsilon_;

    // ========================================================================
    // Protected Methods
    // ========================================================================

    /// REKS-specific initialization
    void reks_common_init();

    /// MO-basis Fock update for iter<=0 on a trusted READ guess.
    ///
    /// Analogue of the iter>0 TRAH path's F_MO-diagonalize-rotate sequence,
    /// stripped down: no OrbitalGuard staircase, no swap detection, no
    /// phase-fix post processing. We trust that the loaded orbitals are
    /// already correctly ordered and phased, and that FON has been
    /// restored via guess_fon_ so the active-active block of F_MO is
    /// essentially diagonal.
    ///
    /// Steps:
    ///   1. F_MO = Ca^T * Fa_ * Ca
    ///   2. Zero active-active off-diagonals (freeze active block)
    ///   3. Diagonalize F_MO -> U, eps
    ///   4. Ca_ = Ca_ * U (in place), epsilon_a_ = eps
    ///   5. find_occupation()
    ///
    /// Called only from form_C() when iteration_ <= 0 and guess_Ca_ and
    /// guess_fon_ are both set.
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

    /// Pure result of state-property computation: no side effects, no printing,
    /// no wavefunction-variable registration. Separated for SRP: compute,
    /// print, and serialize are three different responsibilities.
    struct SIProperties {
        std::vector<std::array<double, 3>> perm_dipole;   ///< [n_si], atomic units
        std::vector<std::array<double, 3>> trans_dipole;  ///< [n_pairs], atomic units
        std::vector<double> osc_str;                      ///< [n_pairs]
    };

    /// Compute transition/permanent dipoles and oscillator strengths (pure).
    /// Reads si_result_, active_space_, Ca_fock_transform_, base_densities_.
    /// Returns computed properties without touching outfile or wfn variables.
    SIProperties compute_state_properties() const;

    /// Print state properties to outfile. K is included in the header so
    /// multi-SI output is readable.
    void print_state_properties(const SIProperties& props, int K) const;

    /// Register all SI-module data as wavefunction variables under per-K names
    /// ("<BASE> K=<K>"). When primary_alias is true, additionally registers
    /// under base names (no suffix) using the same shared_ptr. Single source
    /// of serialization — the only place set_array_variable is called for
    /// SI data. Called once per SI module from finalize().
    void register_si_wfn_variables(int K,
                                   const reks::REKSActiveSpace::SIResult& sir,
                                   const SIProperties& props,
                                   bool primary_alias);

    // ------------------------------------------------------------------------
    // State-resolved natural orbitals / 1-RDM
    // ------------------------------------------------------------------------
    //
    // Pipeline parallel to compute/print/register_state_properties:
    //   compute -> pure (delegates to active_space_->compute_state_natural_orbitals)
    //   print   -> outfile only (Tables A and B + integrity diagnostics)
    //   register-> WFN variables, including AO projection of NOs

    /// Pure delegate. Returns empty struct when SI data missing or when
    /// active_space_ does not provide fill_diabatic_RDM yet.
    reks::REKSActiveSpace::StateNaturalOrbitals compute_state_natural() const;

    /// Print Table A (full SI eigenvector composition, K x K) and Table B
    /// (per-state FONs and natural orbitals expanded in active SCF MOs),
    /// followed by an integrity block (trace, max asymmetry, occ range).
    /// No-op when nos.n_states < 1.
    void print_state_natural(const reks::REKSActiveSpace::StateNaturalOrbitals& nos,
                             int K) const;

    /// Register natural-orbital data as wavefunction variables. Names follow
    /// the SI convention with two suffixes: " K=<K>" per SI module, plus
    /// " STATE=<k>" for per-state matrices. When primary_alias is true,
    /// additionally registers without the K-suffix.
    void register_natural_wfn_variables(
        int K,
        const reks::REKSActiveSpace::StateNaturalOrbitals& nos,
        bool primary_alias);

    // ========================================================================
    // SCF Method Overrides
    // ========================================================================

    void setup_potential() override;  ///< Create UV potential instead of RV
    void save_density_and_energy() override;
    double compute_initial_E() override;
    void damping_update(double damp) override;
    /// REKS-specific guess handling. For READ guess, propagates the full Ca
    /// matrix (active virtuals included) without overwriting nalphapi_ /
    /// nalpha_, which are already correct from reks_common_init. For all
    /// other guess types (SAD, CORE, GWH, HUCKEL, SAPGAU), delegates to
    /// HF::guess().
    void guess() override;
    void form_D() override;
    void form_G() override;
    void form_V() override;           ///< Use UV for spin-polarized XC
    void form_F() override;
    SharedMatrix form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) override;  ///< PGC: use ||g_orb|| for convergence at KKT boundary
    void form_C(double shift = 0.0) override;
    double compute_E() override;
    void finalize() override;         ///< Clean up UV potential

    /// Compute active-space MO ERI tensor (Mulliken notation).
    /// Returns vector of size N^4 where N = active_mo_indices.size().
    /// Index: result[p*N^3 + q*N^2 + r*N + s] = (pq|rs)_MO.
    ///
    /// Implementation: routes through jk_->compute() with N^2 symmetric rank-1
    /// densities (one batched call). Off-diagonal pairs (k,l), k != l, are
    /// recovered via a +/- decomposition of D_kl_sym = 1/2 (c_k c_l^T + c_l c_k^T):
    ///   u_+ = (c_k+c_l)/sqrt(2),  u_- = (c_k-c_l)/sqrt(2)
    ///   J(D_kl_sym) = 1/2 (J(u_+ u_+^T) - J(u_- u_-^T))
    /// Diagonal pairs (k==l) use D_kk = c_k c_k^T directly.
    ///
    /// Numerical consistency with SCF: exact for PK/DIRECT/OUT_OF_CORE;
    /// DF-approximated for DF/MEM_DF; CD-approximated for CD.
    /// Non-const: jk_->C_left()/C_right() / set_do_K modify member state.
    std::vector<double> compute_active_mo_eri(
        const std::vector<int>& active_mo_indices);

    /// Compute pair-only ERI tensors needed by GVB-DIIS Phase B.
    /// Returns flat vector of size 2*M*M, M = Ncore + n_act, layout [J | K]:
    ///   result[p*M + q]         = J[p,q] = (pp|qq) Mulliken
    ///   result[M*M + p*M + q]   = K[p,q] = (pq|pq) Mulliken
    /// Implementation routes through jk_ with rank-1 densities D_p = c_p c_p^T,
    /// so it inherits scf_type (PK/DF/MEM_DF/...) of the SCF driver.
    std::vector<double> compute_pair_eris() const;

    /// Compute two-electron Hessian corrections gamma_aa and gamma_ca
    /// for GVB-DIIS (Phase B, Eq 2.19 in Muller 1994).
    /// pair_eris layout: see compute_pair_eris() (size 2*M*M).
    void compute_gamma_vectors(
        const std::vector<double>& pair_eris, int M,
        std::vector<double>& gamma_aa,
        std::vector<double>& gamma_ca) const;

    /// Build ASYMMETRIC generalized Fock matrix for orbital gradient
    ///
    /// For MCSCF/REKS, the orbital gradient requires the generalized Fock matrix:
    ///   G[i][a] = 2 * (F_gen[i][a] - F_gen[a][i])
    ///
    /// where F_gen is defined as:
    ///   F_gen[p][q] = sum_L C_L * (n_alpha_L[p] * Fa_L[p][q] + n_beta_L[p] * Fb_L[p][q])
    ///
    /// This matrix is ASYMMETRIC because different rows have different occupation weights:
    /// - Core row i: n_alpha = n_beta = 1 for all microstates
    /// - Active row a: n_alpha, n_beta depend on microstate L
    /// - Virtual row v: n_alpha = n_beta = 0 for all microstates
    ///
    /// NOTE: This is different from F_reks_MO_ which is SYMMETRIZED for diagonalization.
    /// F_reks_MO_ cannot be used for gradient because the symmetrization destroys the
    /// asymmetry that encodes the orbital gradient information.
    ///
    /// Reference: Q-Chem manual Sec. 7.9.5 (CASSCF orbital gradient)
    /// @return Asymmetric generalized Fock matrix [nmo x nmo]
    SharedMatrix build_generalized_fock() const;

   public:
    // ========================================================================
    // Constructors
    // ========================================================================

    /**
     * @brief Construct REKS SCF engine
     * @param ref_wfn Reference wavefunction
     * @param functional DFT functional (or HF if nullptr)
     */
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional);

    /**
     * @brief Construct REKS with explicit options and PSIO
     * @param ref_wfn Reference wavefunction
     * @param functional DFT functional
     * @param options Psi4 options object
     * @param psio PSIO object for file I/O
     */
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional,
         Options& options, std::shared_ptr<PSIO> psio);

    /// Destructor
    ~REKS() override;

    // ========================================================================
    // Public Interface
    // ========================================================================

    /// Create C1 symmetry deep copy
    std::shared_ptr<REKS> c1_deep_copy(std::shared_ptr<BasisSet> basis);

    /// Return UV potential for Python finalize (quadrature_values)
    std::shared_ptr<VBase> V_potential() const override { return uv_potential_; }

    /// Seed the active-space FON vector from a saved wavefunction.
    ///
    /// Called by proc.py during the READ-guess path before compute_energy().
    /// The matrix must have exactly n_n_geminals() entries (row-major,
    /// shape (1, n_fon) or (n_fon, 1)). Values are applied in REKS::guess()
    /// after guess_Ca_ has been copied into Ca_, with boundary clamping:
    /// values within fon_bnd_margin (1e-8) of 0.0 or 2.0 are pushed inside
    /// to avoid trapping the FON solver at the boundary.
    ///
    /// For cross-reference reads (e.g. RHF -> REKS) or when the saved
    /// wavefunction has no FON slot, this is never called and guess_fon_
    /// stays null -- form_C iter=0 then falls back to blind-diag.
    void guess_fon(SharedMatrix fon) { guess_fon_ = fon; }

    /// Read-only access to the READ-guess FON vector (nullptr if not set).
    SharedMatrix guess_fon() const { return guess_fon_; }

    /// Seed the active-space m-FON vector from a saved wavefunction.
    /// Parallel to guess_fon(); applied alongside n-FON in REKS::guess().
    /// Size must equal active_space_->n_m_geminals() (row or column layout).
    void guess_m_fon(SharedMatrix m_fon) { guess_m_fon_ = m_fon; }

    /// Read-only access to the READ-guess m-FON vector (nullptr if not set).
    SharedMatrix guess_m_fon() const { return guess_m_fon_; }

    /// Seed the Fock matrix from a saved wavefunction for projection drift correction.
    /// The matrix is the converged Fa from the previous REKS calculation, used by
    /// the Jacobi rotation in REKS::guess() to align active MOs with the GVB pair
    /// structure. Unlike H_core, Fa distinguishes mirror-equivalent pairs through
    /// electron-electron interaction.
    void guess_Fa(SharedMatrix Fa) { guess_Fa_ = Fa; }
    SharedMatrix guess_Fa() const { return guess_Fa_; }

    /// Seed the orbital energies from a saved wavefunction for projection drift correction.
    void guess_epsilon(std::shared_ptr<Vector> eps) { guess_epsilon_ = eps; }
    std::shared_ptr<Vector> guess_epsilon() const { return guess_epsilon_; }

    // ========================================================================
    // Accessors for Testing & Analysis
    // ========================================================================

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

    // ========================================================================
    // Generic Indexed Accessors (for any REKS(N,N))
    // ========================================================================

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
