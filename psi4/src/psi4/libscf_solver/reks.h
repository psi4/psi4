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

#include "rhf.h"
#include "reks_active_space.h"
#include "psi4/libfock/v.h"
#include <vector>
#include <memory>
#include <tuple>
#include <utility>

namespace psi {
namespace scf {

/// FON optimization phase for adaptive solver (FON_SOLVER=4)
enum class FONPhase {
    STABLE,         ///< Hessian positive definite, well away from transition
    PRE_TRANSITION, ///< Hessian still positive but eigenvalues decreasing (approaching transition)
    TRANSITION      ///< Hessian indefinite (at or past saddle point)
};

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
 * Current Implementation: REKS(2,2) via REKS22Space
 * Future: REKS(4,4) via REKS44Space
 *
 * References:
 * - Filatov, M. "Note on SA-REKS, SSR, CP-REKS implementation" (2024)
 * - Filatov, M.; Shaik, S. Chem. Phys. Lett. 1999, 304, 429-437
 * - Filatov, M. et al. J. Chem. Phys. 147, 064104 (2017)
 */
class REKS : public RHF {
   protected:
    // ========================================================================
    // Active Space (polymorphic)
    // ========================================================================

    /// Active space definition (REKS22Space, REKS44Space, etc.)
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
    // Microstate Data (dynamically sized)
    // ========================================================================

    std::vector<SharedMatrix> D_alpha_micro_;  ///< Alpha density for each microstate
    std::vector<SharedMatrix> D_beta_micro_;   ///< Beta density for each microstate
    std::vector<SharedMatrix> F_alpha_micro_;  ///< Alpha Fock for each microstate
    std::vector<SharedMatrix> F_beta_micro_;   ///< Beta Fock for each microstate
    std::vector<double> E_micro_;              ///< Energy for each microstate
    std::vector<double> C_L_;                  ///< Weighting factors for each microstate

    // ========================================================================
    // Coupling Fock Matrix
    // ========================================================================

    SharedMatrix F_reks_;          ///< Assembled coupling Fock matrix (AO basis)
    SharedMatrix F_reks_MO_;       ///< F_reks in MO basis
    double Wrs_lagr_ = 0.0;        ///< Off-diagonal Lagrange multiplier for SI (REKS(2,2): r,s; REKS(4,4): a,d)
    double Wbc_lagr_ = 0.0;        ///< Off-diagonal Lagrange multiplier for (b,c) pair (REKS(4,4) only)
    mutable double Wac_lagr_ = 0.0;        ///< Off-diagonal Lagrange multiplier for (a,c) inter-pair (REKS(4,4) 9SI only)
    mutable double Wbd_lagr_ = 0.0;        ///< Off-diagonal Lagrange multiplier for (b,d) inter-pair (REKS(4,4) 9SI only)
    mutable bool inter_pair_fons_optimized_ = false;  ///< Flag: true after OSS3/OSS4 FON optimization (9SI)
    mutable bool si_microstates_ready_ = false;  ///< Flag: SI-only microstates computed post-SCF

    /// Saved JK results from the last SCF iteration of build_microstate_focks().
    /// Reused by ensure_si_microstates() so that SA and SI Fock matrices come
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
    /// ensure_si_microstates() must use the SAME Ca_ that form_F() used
    /// for the AO->MO transform, not the post-convergence Ca_.
    SharedMatrix Ca_fock_transform_;

    // ========================================================================
    // Pre-allocated Work Matrices (for HPC efficiency)
    // ========================================================================

    /// Work matrices for C columns for each base density pattern
    std::vector<SharedMatrix> C_base_;     ///< Generalized from C_D00_, C_D10_, etc.
    SharedMatrix J_work_;                   ///< Work matrix: temporary for J_total
    SharedMatrix Temp_work_;                ///< Work matrix: temporary for AO-to-MO transforms
    std::vector<SharedMatrix> F_alpha_MO_;  ///< Pre-allocated MO-basis alpha Fock
    std::vector<SharedMatrix> F_beta_MO_;   ///< Pre-allocated MO-basis beta Fock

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

    std::vector<SharedMatrix> D_total_micro_;     ///< Total density (alpha+beta) for each microstate (debug)
    std::vector<SharedMatrix> V_xc_alpha_micro_;  ///< Alpha XC potential for each microstate
    std::vector<SharedMatrix> V_xc_beta_micro_;   ///< Beta XC potential for each microstate
    std::vector<double> E_xc_micro_;              ///< XC energy for each microstate

    // ========================================================================
    // Debug Level
    // ========================================================================

    int reks_debug_ = 0;           ///< 0=none, 1=energies, 2=matrices, 3=all

    // ========================================================================
    // Orbital Localization for Active Space
    // ========================================================================

    std::string localization_type_;    ///< "NONE" or "BOYS"
    bool localization_done_ = false;   ///< Track if localization has been applied
    int localization_freeze_iter_ = 0; ///< Freeze localization after this iteration (0=never freeze)

    /// Apply Boys localization to active space orbitals
    void localize_active_space();

    /// Reorder active orbitals for REKS(4,4) GVB pairs based on centroids
    void reorder_active_orbitals_for_gvb_pairs();

    /// Save active orbitals before localization for continuity tracking
    void save_active_orbitals_for_tracking();

    /// Apply orbital continuity tracking after localization (MOM-style)
    /// Returns true if GVB pairs were swapped (requiring FON swap)
    bool apply_orbital_continuity();

    /// Find best orbital matching with GVB pair constraints
    /// @param overlap Overlap matrix: overlap[j][i] = <old[j] | new[i]>
    /// @param n Number of active orbitals
    /// @return Permutation: perm[j] = new index for position j
    std::vector<int> find_best_orbital_matching(const std::vector<std::vector<double>>& overlap, int n);

    /// Reorder active orbitals according to permutation, swap FON if pairs change
    /// @param perm Permutation: position j gets orbital from position perm[j]
    /// @return True if GVB pairs were swapped
    bool reorder_active_orbitals_by_continuity(const std::vector<int>& perm);

    // ========================================================================
    // FON Optimization Control (Two-Phase SCF)
    // ========================================================================
    //
    // Phase 1: Freeze FON for initial iterations to let orbitals converge.
    //          DIIS works correctly with consistent C_L weights.
    // Phase 2: Enable FON optimization with step limiting.
    //
    // This is the standard approach for multi-configurational SCF methods
    // (CASSCF, RASSCF) and ensures proper DIIS convergence.

    /// Number of SCF iterations to freeze FON at initial value (Phase 1)
    /// At n_r = 1.0 (symmetric), all weights are non-negative, so no freeze is needed.
    /// GAMESS optimizes FON from iteration 1, so we match that behavior.
    int fon_freeze_iters_ = 0;

    /// Maximum FON change per SCF iteration (Phase 2 damping)
    /// Set to 2.0 to effectively disable (was 0.3)
    /// This allows FON to quickly escape from saddle point n=1.0
    double fon_max_delta_ = 2.0;

    /// Previous FON values for delta limiting
    double prev_n_r_ = 1.0;        ///< REKS(2,2): previous n_r (starts symmetric)
    double prev_n_a_ = 1.0;        ///< REKS(4,4): previous n_a (starts symmetric)
    double prev_n_b_ = 1.0;        ///< REKS(4,4): previous n_b (starts symmetric)

    /// FON change from previous iteration (for dynamic stability detection)
    /// Large value = orbitals unstable, use conservative single-TR
    /// Small value = orbitals stable, can use multi-start
    double prev_fon_change_ = 1.0; ///< Start with "unstable" assumption

    /// Flag: reset DIIS when transitioning from Phase 1 to Phase 2
    bool fon_phase_transition_ = false;

    /// Enable line search with golden ratio for REKS(4,4) FON optimization.
    /// Prevents oscillations when Newton-Raphson step increases energy.
    bool reks_line_search_ = true;

    /// Threshold for "shake it up" - if FON is within this of 1.0, reset to 0.5.
    /// Prevents FON locking at the degenerate point n=1.0. Set to 0.0 to disable.
    double reks_shake_threshold_ = 1e-6;

    /// Coupling threshold for REKS(4,4). If coupling element is below this,
    /// fix corresponding FON at boundary (2.0). Set to 0.0 to disable (default).
    double reks_coupling_threshold_ = 0.0;

    /// Initial FON value for n_a (REKS(4,4) geometry scan continuation).
    /// Set to -1.0 to use HAM-DIAG initialization (default).
    /// For geometry scans, set to previous geometry's FON for smooth PES.
    double reks_initial_na_ = -1.0;

    /// Initial FON value for n_b (REKS(4,4) geometry scan continuation).
    /// Set to -1.0 to use HAM-DIAG initialization (default).
    double reks_initial_nb_ = -1.0;

    /// FON history for oscillation detection (last 3 values)
    double prev_prev_n_a_ = 1.0;   ///< n_a from 2 iterations ago
    double prev_prev_n_b_ = 1.0;   ///< n_b from 2 iterations ago

    /// Pre-swap FON history for oscillation detection (swap-invariant)
    /// Orbital swap transforms n -> 2-n, confusing oscillation detection.
    /// These track BEFORE swap to detect oscillations correctly.
    double prev_pre_swap_n_a_ = 1.0;   ///< pre-swap n_a from previous iteration
    double prev_pre_swap_n_b_ = 1.0;   ///< pre-swap n_b from previous iteration
    double prev_prev_pre_swap_n_a_ = 1.0;  ///< pre-swap n_a from 2 iterations ago
    double prev_prev_pre_swap_n_b_ = 1.0;  ///< pre-swap n_b from 2 iterations ago

    /// Counter for consecutive oscillations
    int fon_oscillation_count_ = 0;

    /// Flag: FONs are frozen due to oscillation detection
    bool fon_oscillation_frozen_ = false;

    /// Flag: REKS(4,4) FONs have been initialized from Hamiltonian diagonalization
    bool fon_initialized_44_ = false;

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

    /// Sign of (E_micro_[0] - E_micro_[1]) from previous iteration
    /// Positive = E_1 > E_2, Negative = E_1 < E_2
    double prev_E_gap_sign_ = 0.0;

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

    /// Count of energy direction changes (oscillations)
    int energy_oscillation_count_ = 0;

    // ========================================================================
    // TRAH Auto-Trigger Diagnostics
    // ========================================================================
    //
    // Track convergence rate to detect when TRAH-style optimization might help.
    // ORCA monitors log-slope of gradient; if slope is too shallow, TRAH triggers.

    /// History of density changes (dD) for log-slope calculation (last 5 values)
    std::vector<double> dD_history_;

    /// Print detailed microstate diagnostics each iteration
    void print_microstate_diagnostics();

    // ========================================================================
    // Trust-Region FON Optimization (REKS(4,4))
    // ========================================================================
    //
    // Trust-Region Augmented Hessian (TRAH) method for robust FON optimization.
    // Handles indefinite Hessian at saddle points and near boundaries.
    //
    // Reference: J. Chem. Phys. 156, 204104 (2022)

    /// Flag: use Trust-Region method instead of Newton-Raphson for REKS(4,4)
    bool use_trust_region_44_ = false;

    /// Current trust region radius (persistent across SCF iterations)
    double trust_radius_44_ = reks::constants::TR_DELTA_INIT;

    // ========================================================================
    // Multi-Start FON Optimization
    // ========================================================================

    /// Flag: enable multi-start FON optimization
    bool reks_multi_start_ = false;

    /// Branch selection criterion: "ENERGY", "DIABATIC", or "AUTO"
    std::string reks_branch_criterion_ = "AUTO";

    /// Energy tolerance for AUTO branch selection (Ha)
    double reks_energy_tolerance_ = 0.01;

    /// Report all solutions (debug)
    bool reks_report_all_solutions_ = false;

    /// FON solver level: 1=Fast(NR), 2=Balanced(TR), 3=Robust(TR+MS), 4=Adaptive
    int fon_solver_level_ = 2;

    // ========================================================================
    // Adaptive FON Solver (FON_SOLVER=4)
    // ========================================================================

    /// Previous Hessian determinant for trend detection
    double det_H_prev_ = 1.0;

    /// Flag: FON values should be symmetric (n_a = n_b) based on molecular symmetry
    bool is_symmetric_fon_ = true;

    /// Flag: enforce FON symmetry from user option
    bool reks_enforce_symmetry_ = false;

    // ========================================================================
    // Orbital Continuity Tracking (MOM-style)
    // ========================================================================

    /// Previous iteration active orbitals for continuity tracking
    SharedMatrix Ca_prev_active_;

    /// Enable orbital continuity tracking (default: true)
    bool orbital_continuity_tracking_ = true;

    // ========================================================================
    // Protected Methods
    // ========================================================================

    /// REKS-specific initialization
    void reks_common_init();

    /// Allocate all REKS-specific matrices
    void allocate_reks_matrices();

    /// Build base density matrices D00, D10, D01, D11
    void build_base_densities();

    /// Map base densities to microstate alpha/beta densities
    void build_microstate_densities();

    /// Build UHF-like Fock matrices for each microstate
    void build_microstate_focks();

    /// Compute microstate energies E_L
    void compute_microstate_energies();

    /// Newton-Raphson FON optimization (dispatcher)
    void rex_solver();

    /// REKS(2,2) FON optimization: single variable n_r
    void rex_solver_22();

    /// REKS(4,4) FON optimization: two variables (n_a, n_b)
    void rex_solver_44();

    /// REKS(4,4) FON_SOLVER=0: HAM-DIAG + NR at every SCF iteration
    /// Original Filatov algorithm: HAM-DIAG starting point + NR refinement
    void rex_solver_44_original();

    /// Trust-Region FON optimization for REKS(4,4)
    /// Handles indefinite Hessian robustly via secular equation
    void trust_region_fon_optimizer_44();

    /// Adaptive Trust-Region + Multi-Start for REKS(4,4) (FON_SOLVER=3)
    /// Uses Trust-Region by default, triggers Multi-Start only when needed
    /// (indefinite Hessian, first iteration, or large FON change)
    void trust_region_fon_optimizer_44_adaptive();

    /// Adaptive FON solver for REKS(4,4) (FON_SOLVER=4)
    /// Continuation-first approach with early transition detection.
    /// Auto-probes for diradical solutions when Hessian indicates transition.
    void adaptive_fon_solver_44();

    /// Detect current FON optimization phase based on Hessian analysis
    /// @param grad Gradient vector [dE/dn_a, dE/dn_b]
    /// @param hess Hessian matrix (2x2 as flat vector [H_aa, H_ab, H_ba, H_bb])
    /// @return Current phase: STABLE, PRE_TRANSITION, or TRANSITION
    FONPhase detect_fon_phase(const std::vector<double>& grad, const std::vector<double>& hess);

    /// Multi-start FON optimization for REKS(4,4)
    /// Tries multiple starting points and selects best based on criterion
    void rex_solver_44_multi_start();

    /// Optimize FON from a single starting point using Trust-Region
    /// @param start Starting point (n_a, n_b)
    /// @param start_id ID of this starting point (for tracking)
    /// @return Converged FON solution
    reks::FONSolution optimize_from_start_44(const reks::FONStartPoint& start, int start_id);

    /// Select best solution from list based on criterion
    reks::FONSolution select_solution(
        const std::vector<reks::FONSolution>& solutions,
        double prev_na, double prev_nb,
        const std::string& criterion,
        double energy_tol);

    /// Solve Trust-Region subproblem: min g.p + 0.5*p.H.p s.t. ||p|| <= Delta
    /// @param g Gradient vector [g_a, g_b]
    /// @param H Hessian matrix (2x2)
    /// @param Delta Trust region radius
    /// @return Step vector [dn_a, dn_b]
    std::vector<double> solve_trust_region_subproblem_2d(
        const std::vector<double>& g, const std::vector<std::vector<double>>& H, double Delta);

    /// Solve secular equation for boundary-constrained step
    /// When Newton step is outside trust region or Hessian is indefinite
    /// @param g1, g2 Gradient in eigenspace
    /// @param lam1, lam2 Hessian eigenvalues
    /// @param v1, v2 Hessian eigenvectors (2-element each)
    /// @param Delta Trust region radius
    /// @return Step vector in original space [dn_a, dn_b]
    std::vector<double> solve_boundary_constrained_2d(
        double g1, double g2, double lam1, double lam2,
        const std::vector<double>& v1, const std::vector<double>& v2, double Delta);

    /// Initialize FON from 4x4 CI Hamiltonian diagonalization (REKS(4,4) only)
    /// Wrapper: calls fon_hamiltonian_diag_44() and applies side effects.
    void initialize_fon_from_hamiltonian_44();

    /// Pure 4x4 CI Hamiltonian diagonalization for FON estimate
    /// Returns (n_a, n_b) with no side effects on member state.
    /// Used by FON_SOLVER=0 (every iteration) and FON_SOLVER=1 (initialization).
    std::pair<double, double> fon_hamiltonian_diag_44();

    // ============================================================================
    // FON Solver Helper Functions (shared between rex_solver_22 and rex_solver_44)
    // ============================================================================

    /// Compute 1D Newton step with max step limiting
    /// @param grad Gradient dE/dn
    /// @param hess Hessian d^2E/dn^2
    /// @param max_step Maximum allowed step size
    /// @return Newton step clamped to [-max_step, max_step]
    double compute_newton_step_1d(double grad, double hess, double max_step);

    /// Simple 2D Newton-Raphson optimization from a single starting point
    /// Used by multi-start FON solver for REKS(4,4)
    /// Stateless: no oscillation detection, no complex line search
    /// @param start_na Starting value for n_a
    /// @param start_nb Starting value for n_b
    /// @return Tuple (optimized_na, optimized_nb, E_PPS)
    std::tuple<double, double, double> optimize_fon_44_newton(double start_na, double start_nb);

    /// Apply FON limiting based on change from previous SCF iteration
    /// @param fon Current FON values (modified in place)
    /// @param prev_fon Previous iteration FON values
    /// @param max_delta Maximum allowed change per SCF iteration
    void apply_fon_limiting(std::vector<double>& fon,
                            const std::vector<double>& prev_fon,
                            double max_delta);

    /// Clamp FON values to physically valid range [0, 2]
    /// @param fon FON values (modified in place)
    void clamp_fon_boundaries(std::vector<double>& fon);

    /// Check FON convergence with boundary awareness
    /// At boundaries (n=0 or n=2), only check gradient sign, not magnitude
    /// @param fon Current FON values
    /// @param grad Gradient values
    /// @param tol Convergence tolerance for gradient
    /// @return true if converged
    bool check_fon_convergence(const std::vector<double>& fon,
                               const std::vector<double>& grad,
                               double tol);

    /// Compute weighting factors C_L (delegates to active_space_)
    void compute_weighting_factors();

    /// Add microstate L contribution to coupling Fock matrix (dispatcher)
    void fock_micro_to_macro(int L, double Cl, double** Fa, double** Fb);

    /// REKS(2,2) version of coupling Fock assembly
    void fock_micro_to_macro_22(int L, double Cl, double** Fa, double** Fb);

    /// REKS(4,4) version of coupling Fock assembly
    void fock_micro_to_macro_44(int L, double Cl, double** Fa, double** Fb);

    /// Compute SI-only microstates (L=n_sa..n_total-1) after SCF convergence.
    /// Lazy: only runs once per SCF, uses si_microstates_ready_ flag.
    /// Computes JK, XC, Fock, energies, and AO->MO transforms for SI microstates.
    void ensure_si_microstates() const;

    /// Compute inter-pair Lagrangians W_ac and W_bd for 9SI-REKS(4,4)
    /// These require OSS3/OSS4 microstate weights, not 3SA weights
    void compute_inter_pair_lagrangians() const;

    /**
     * @brief Optimize inter-pair FONs and recompute W_ac/W_bd for 9SI
     *
     * This should be called POST-SCF, after 3SA-REKS converges.
     * It performs:
     *   1. Optimize OSS3 FON (m_b) to minimize E_OSS3
     *   2. Optimize OSS4 FON (m_a) to minimize E_OSS4
     *   3. Recompute W_ac and W_bd with optimized FONs
     *
     * After calling this method, get_W_ac() and get_W_bd() will
     * return the correct values for 9SI Hamiltonian construction.
     *
     * This method is const because it only modifies mutable internal state
     * (Wac_lagr_, Wbd_lagr_, inter_pair_fons_optimized_) and the OSS3/OSS4
     * FONs in the active space, which are not part of the SCF solution.
     */
    void optimize_inter_pair_fons() const;

    /// Debug output: header
    void print_reks_header() const;
    /// Debug output: iteration info
    void print_reks_iteration(int iter, double E_tot, double dE, double dD) const;
    /// Debug output: microstate energies
    void print_microstate_energies() const;
    /// Debug output: FON info
    void print_fon_info() const;
    /// Print SI-SA state energies (called after SCF convergence)
    void print_SI_energies() const;

    // ========================================================================
    // SCF Method Overrides
    // ========================================================================

    void setup_potential() override;  ///< Create UV potential instead of RV
    void form_D() override;
    void form_G() override;
    void form_V() override;           ///< Use UV for spin-polarized XC
    void form_F() override;
    void form_C(double shift = 0.0) override;
    double compute_E() override;
    void finalize() override;         ///< Clean up UV potential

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
     * @brief Construct REKS with default REKS(2,2) active space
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
    /// REKS uses UV for spin-polarized XC; RV (potential_) is kept for SOSCF only.
    std::shared_ptr<VBase> V_potential() const override { return uv_potential_; }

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
        return C_L_[L];
    }

    // ========================================================================
    // FON Accessors
    // ========================================================================

    // --- REKS(2,2) Accessors (pair 0: r,s) ---

    /// Get FON for orbital r (REKS(2,2), or n_a for REKS(4,4))
    [[nodiscard]] double get_n_r() const {
        return active_space_->pair(0).fon_p;
    }

    /// Get FON for orbital s (REKS(2,2), or n_d for REKS(4,4))
    [[nodiscard]] double get_n_s() const {
        return active_space_->pair(0).fon_q;
    }

    /// Get f_interp value at current FON (only valid for REKS(2,2))
    [[nodiscard]] double get_f_value() const {
        const auto& p = active_space_->pair(0);
        return reks::f_interp(p.fon_p * p.fon_q);
    }

    // --- REKS(4,4) Accessors (pair 0: a,d and pair 1: b,c) ---

    /// Get FON for orbital a (pair 0, REKS(4,4))
    [[nodiscard]] double get_n_a() const {
        return active_space_->pair(0).fon_p;
    }

    /// Get FON for orbital d (pair 0, REKS(4,4))
    [[nodiscard]] double get_n_d() const {
        return active_space_->pair(0).fon_q;
    }

    /// Get FON for orbital b (pair 1, REKS(4,4) only)
    /// @return n_b if REKS(4,4), 0.0 otherwise
    [[nodiscard]] double get_n_b() const {
        if (active_space_->n_pairs() >= 2) {
            return active_space_->pair(1).fon_p;
        }
        return 0.0;
    }

    /// Get FON for orbital c (pair 1, REKS(4,4) only)
    /// @return n_c if REKS(4,4), 0.0 otherwise
    [[nodiscard]] double get_n_c() const {
        if (active_space_->n_pairs() >= 2) {
            return active_space_->pair(1).fon_q;
        }
        return 0.0;
    }

    // ========================================================================
    // Response Lagrangian Accessors
    // ========================================================================

    /// Get W_ad Lagrange multiplier (off-diagonal SI coupling for a,d pair)
    /// For REKS(2,2) this is Wrs
    [[nodiscard]] double get_Wrs() const {
        return Wrs_lagr_;
    }

    /// Get W_ad Lagrange multiplier (same as Wrs, alternative name for REKS(4,4))
    [[nodiscard]] double get_W_ad() const {
        return Wrs_lagr_;
    }

    /// Get W_bc Lagrange multiplier (off-diagonal SI coupling for b,c pair)
    /// Only valid for REKS(4,4)
    [[nodiscard]] double get_Wbc() const {
        return Wbc_lagr_;
    }

    /// Get W_bc Lagrange multiplier (alternative name)
    [[nodiscard]] double get_W_bc() const {
        return Wbc_lagr_;
    }

    /// Get W_ac Lagrange multiplier (inter-pair SI coupling for a,c)
    /// Only valid for REKS(4,4) 9SI
    /// Triggers OSS3/OSS4 FON optimization if not done yet
    [[nodiscard]] double get_W_ac() const {
        optimize_inter_pair_fons();
        return Wac_lagr_;
    }

    /// Get W_bd Lagrange multiplier (inter-pair SI coupling for b,d)
    /// Only valid for REKS(4,4) 9SI
    /// Triggers OSS3/OSS4 FON optimization if not done yet
    [[nodiscard]] double get_W_bd() const {
        optimize_inter_pair_fons();
        return Wbd_lagr_;
    }

    // ========================================================================
    // SI-SA-REKS State Energies
    // ========================================================================

    /// Get SI state energy for state index (0 = ground, 1 = S1, etc.)
    /// For REKS(4,4): uses full 9x9 SI Hamiltonian (Filatov 2017, Appendix B)
    /// For REKS(2,2): uses 2x2 SI Hamiltonian
    /// @param state State index (0 to n_si_states-1)
    /// @param n_si_states Number of SI states (up to 9 for REKS(4,4), up to 3 for REKS(2,2))
    /// @return State energy in Hartree
    [[nodiscard]] double get_SI_energy(int state, int n_si_states = 2) const {
        if (active_space_->n_pairs() >= 2) {
            // REKS(4,4): full 9x9 SI with Delta integrals
            optimize_inter_pair_fons();
            auto si = active_space_->compute_SI_energies_44(
                E_micro_, F_alpha_MO_, F_beta_MO_,
                Wrs_lagr_, Wbc_lagr_, Wac_lagr_, Wbd_lagr_,
                active_mo_indices_, n_si_states);
            if (state >= 0 && state < static_cast<int>(si.energies.size())) {
                return si.energies[state];
            }
            return 0.0;
        }
        // REKS(2,2): original 2x2/3x3 method
        auto si = active_space_->compute_SI_energies(E_micro_, Wrs_lagr_, n_si_states);
        if (state >= 0 && state < static_cast<int>(si.energies.size())) {
            return si.energies[state];
        }
        return 0.0;
    }

    /// Get PPS diagonal energy
    [[nodiscard]] double get_E_PPS() const {
        if (active_space_->n_pairs() >= 2) {
            return active_space_->compute_energy_PPS(E_micro_);
        }
        auto si = active_space_->compute_SI_energies(E_micro_, Wrs_lagr_, 2);
        return si.E_PPS;
    }

    /// Get OSS diagonal energy (OSS1 for REKS(4,4))
    [[nodiscard]] double get_E_OSS() const {
        if (active_space_->n_pairs() >= 2) {
            return active_space_->compute_energy_OSS1(E_micro_);
        }
        auto si = active_space_->compute_SI_energies(E_micro_, Wrs_lagr_, 2);
        return si.E_OSS;
    }

    /// Get DES diagonal energy (OSS2 for REKS(4,4))
    [[nodiscard]] double get_E_DES() const {
        if (active_space_->n_pairs() >= 2) {
            return active_space_->compute_energy_OSS2(E_micro_);
        }
        auto si = active_space_->compute_SI_energies(E_micro_, Wrs_lagr_, 3);
        return si.E_DES;
    }

    // --- REKS(4,4) Specific State Energy Accessors ---

    /// Get E_OSS1 diagonal energy (REKS(4,4) only)
    [[nodiscard]] double get_E_OSS1() const {
        if (active_space_->n_pairs() >= 2) {
            return active_space_->compute_energy_OSS1(E_micro_);
        }
        return 0.0;
    }

    /// Get E_OSS2 diagonal energy (REKS(4,4) only)
    [[nodiscard]] double get_E_OSS2() const {
        if (active_space_->n_pairs() >= 2) {
            return active_space_->compute_energy_OSS2(E_micro_);
        }
        return 0.0;
    }

    /// Get triplet energy (from microstate 3 for REKS(2,2))
    [[nodiscard]] double get_E_triplet() const {
        if (E_micro_.size() > 3) {
            return E_micro_[3];
        }
        return 0.0;
    }

    // --- REKS(4,4) Additional Configuration Energies ---

    /// Get DOSS (Double Open-Shell Singlet) configuration energy
    /// Only valid for REKS(4,4). Uses fixed FONs: n'_a=n'_d=n'_b=n'_c=1
    [[nodiscard]] double get_E_DOSS() const {
        if (active_space_->n_pairs() >= 2) {
            ensure_si_microstates();
            auto* space44 = dynamic_cast<const reks::REKS44Space*>(active_space_.get());
            if (space44) {
                return space44->compute_energy_DOSS(E_micro_);
            }
        }
        return 0.0;
    }

    /// Get DSPS (Double Single-Pair Singlet) configuration energy
    /// Only valid for REKS(4,4). Uses fixed FONs: n'_a=n'_d=n'_b=n'_c=1
    [[nodiscard]] double get_E_DSPS() const {
        if (active_space_->n_pairs() >= 2) {
            ensure_si_microstates();
            auto* space44 = dynamic_cast<const reks::REKS44Space*>(active_space_.get());
            if (space44) {
                return space44->compute_energy_DSPS(E_micro_);
            }
        }
        return 0.0;
    }

    /// Get OSS3 (Inter-pair Open-Shell Singlet) configuration energy
    /// Only valid for REKS(4,4). INTER-PAIR pairing: (a,c) OSS, (b,d) GVB
    [[nodiscard]] double get_E_OSS3() const {
        if (active_space_->n_pairs() >= 2) {
            ensure_si_microstates();
            return active_space_->compute_energy_OSS3(E_micro_);
        }
        return 0.0;
    }

    /// Get OSS4 (Inter-pair Open-Shell Singlet) configuration energy
    /// Only valid for REKS(4,4). INTER-PAIR pairing: (b,d) OSS, (a,c) GVB
    [[nodiscard]] double get_E_OSS4() const {
        if (active_space_->n_pairs() >= 2) {
            ensure_si_microstates();
            return active_space_->compute_energy_OSS4(E_micro_);
        }
        return 0.0;
    }

    /// Get DES1 (Doubly Excited Singlet type 1) configuration energy
    /// Only valid for REKS(4,4). Standard pairing, doubly excited
    [[nodiscard]] double get_E_DES1() const {
        if (active_space_->n_pairs() >= 2) {
            ensure_si_microstates();
            auto* space44 = dynamic_cast<const reks::REKS44Space*>(active_space_.get());
            if (space44) {
                return space44->compute_energy_DES1(E_micro_);
            }
        }
        return 0.0;
    }

    /// Get DES2 (Doubly Excited Singlet type 2) configuration energy
    /// Only valid for REKS(4,4). Inter-pair pairing, doubly excited
    [[nodiscard]] double get_E_DES2() const {
        if (active_space_->n_pairs() >= 2) {
            ensure_si_microstates();
            auto* space44 = dynamic_cast<const reks::REKS44Space*>(active_space_.get());
            if (space44) {
                return space44->compute_energy_DES2(E_micro_);
            }
        }
        return 0.0;
    }
};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
