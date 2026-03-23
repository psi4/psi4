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
#include "psi4/libfock/v.h"
#include <vector>
#include <memory>
#include <tuple>
#include <utility>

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
 * Implemented: REKS(2,2) via REKS22_Scheme0_Spin0_2SA_3SI, REKS(4,4) via REKS44_Scheme0_Spin0_3SA_9SI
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

    /// Active space definition (REKS22_Scheme0_Spin0_2SA_3SI, REKS44_Scheme0_Spin0_3SA_9SI, etc.)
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
    reks::REKSActiveSpace::SIResult si_result_;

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
    // Orbital Localization for Active Space
    // ========================================================================

    std::string localization_type_;    ///< "NONE" or "BOYS"
    bool localization_done_ = false;   ///< Track if localization has been applied
    bool localization_header_printed_ = false;  ///< Print header only once (not static for thread safety)
    /// Apply Boys localization to active space orbitals
    void localize_active_space();

    /// Rotate active MOs toward localization (symmetry-broken initial guess)
    void apply_symmetry_broken_guess();
    bool symbreak_done_ = false;  ///< Symmetry-broken guess already applied
    std::vector<double> kappa_floor_prev_step_;  ///< Locked kappa signs for oscillation damping

    // ========================================================================
    // Delocalization Penalty (Anti-Pipek-Mezey)
    // ========================================================================
    //
    // Continuous, self-regulating penalty that pushes active MOs toward equal
    // Lowdin population distribution across atoms.
    //
    // E_total = E_SA + alpha * L_PM,  L_PM = sum_i sum_A (Q_A^i)^2
    // g_PM[p,q] = 4 * alpha * sum_A (Q_A^p + Q_A^q) * T_A[p][q]
    //
    // Self-regulating: g_PM = 0 exactly when orbitals are uniformly delocalized.
    // Energy error vs pure E_SA: O(alpha^2).

    double deloc_alpha_ = 0.0;        ///< Penalty strength (0 = disabled)
    bool deloc_initialized_ = false;  ///< S eigendecomposition cached

    /// S = V * diag(s_i) * V^T cached from overlap matrix (computed once)
    SharedMatrix S_evecs_;             ///< Eigenvectors of overlap matrix [nso x nso]
    SharedVector S_evals_sqrt_;        ///< sqrt(eigenvalues) of overlap matrix [nso]

    /// atom_func_start_[A] = index of first basis function on atom A
    /// atom_func_count_[A] = number of basis functions on atom A
    std::vector<int> atom_func_start_;
    std::vector<int> atom_func_count_;

    /// One-time initialization: eigendecompose S, build atom-to-function map
    void init_delocalization_data();

    /// Compute delocalization penalty gradient for active-active orbital rotations.
    /// Returns g_PM vector of size n_rot = n_act*(n_act-1)/2.
    /// Also returns L_PM value (the penalty functional) via out parameter.
    std::vector<double> compute_delocalization_gradient(double alpha, double& L_PM_out);

    // ========================================================================
    // FON Optimization Config (read from options, passed to active_space_)
    // ========================================================================

    /// Initial FON values per GVB pair. Empty = use HAM-DIAG initialization.
    /// Read from REKS_INITIAL_FON array option. Size must equal n_pairs() if provided.
    std::vector<double> reks_initial_fons_;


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
        bool active = false;              ///< Currently in freeze phase
        int freeze_remaining = 0;         ///< Iterations left in freeze
        std::vector<int> boundary_count;  ///< Per-pair: consecutive iters at boundary
        double pre_escape_energy = 0.0;   ///< E_SA before escape (for comparison)
        bool escape_attempted = false;    ///< Already tried once (don't loop)
    };
    BasinEscapeState basin_escape_;

    // AHC: Adaptive Hessian Correction (PI-controller from rho feedback).
    // P-term: proportional correction = max(0, 1/rho_s - 1).
    // I-term: accumulated integral that grows until rho -> 1.
    // Without I-term, P-controller settles at rho = sqrt(H_diag/H_true) < 1.
    double ahc_rho_smooth_ = 1.0;              ///< EMA of step quality rho
    double ahc_pred_orb_frac_smooth_ = 0.5;    ///< EMA of orbital fraction of predicted dE
    double ahc_integral_ = 0.0;                ///< Accumulated I-term for AHC
    static constexpr double AHC_BETA_ = 0.3;   ///< EMA smoothing coefficient
    static constexpr double AHC_I_RATE_ = 0.15; ///< I-term accumulation rate
    static constexpr double AHC_I_MAX_ = 20.0;  ///< I-term anti-windup cap

    // PGC: Projected Gradient Convergence (diagnostic only)
    bool pgc_boundary_stationary_ = false;      ///< All FON at KKT boundary
    double pgc_gorb_norm_ = 1.0;               ///< ||g_orb|| at boundary
    double prev_gorb_at_boundary_ = -1.0;      ///< ||g_orb|| at previous boundary iter (-1 = not set)

    // SR1: quasi-Newton Hessian for inter-pair orbital rotations.
    // The diagonal Hessian misses Fock-response coupling between inter-pair
    // rotations (~-50% of H_diag at FON=2.0 boundary). SR1 learns this
    // coupling from gradient differences, correcting rho from ~2.0 to ~1.0.
    // Inter-pair = bonding-bonding + antibonding-antibonding rotations.
    std::vector<double> sr1_B_;             ///< SR1 Hessian approximation (K*K, row-major)
    std::vector<double> sr1_prev_g_;        ///< Previous inter-pair gradient (K)
    std::vector<double> sr1_prev_kappa_;    ///< Previous inter-pair kappa step (K)
    std::vector<int> sr1_indices_;          ///< Indices of inter-pair rotations in kappa vector
    int sr1_update_count_ = 0;             ///< Number of accumulated SR1 updates
    int sr1_stagnation_count_ = 0;         ///< Consecutive iters of boundary stagnation (for SR1 trigger)
    double sr1_prev_kappa_max_ = 1.0;      ///< Previous iteration's max|kappa| (for activation check)
    static constexpr int SR1_MIN_UPDATES_ = 3;      ///< Minimum updates before applying
    static constexpr int SR1_STAGNATION_ITERS_ = 5;  ///< Consecutive stagnation iters before applying
    static constexpr double SR1_SKIP_TOL_ = 1e-8;   ///< Safeguard denominator tolerance
    static constexpr double SR1_KAPPA_MAX_ = 0.15;  ///< Max kappa for SR1 application regime
    double sr1_best_gorb_ = 1e10;                   ///< Best g_orb seen during SR1 accumulation
    int sr1_no_improve_count_ = 0;                  ///< Iters without g_orb improvement (for stagnation)

    /// TRAH combined FON+orbital step (called from form_C)
    void combined_step();

    // ========================================================================
    // Debug FON Solver (experimental alternative path)
    // ========================================================================

    bool debug_fon_ = false;                   ///< Use experimental FON solver
    bool debug_fon_ci_done_ = false;           ///< CI-init done (first iteration only)

    /// FON micro-solver: CI init + NR with golden-ratio line search per SCF iter.
    void debug_fon_solver();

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
    // Protected Methods
    // ========================================================================

    /// REKS-specific initialization
    void reks_common_init();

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
    /// Debug output: microstate energies
    void print_sa_energies() const;
    /// Debug output: FON info
    void print_fon_info() const;
    /// Print SI-SA state energies (called after SCF convergence)
    void print_SI_energies() const;

    // ========================================================================
    // SCF Method Overrides
    // ========================================================================

    void setup_potential() override;  ///< Create UV potential instead of RV
    void save_density_and_energy() override;
    double compute_initial_E() override;
    void damping_update(double damp) override;
    void form_D() override;
    void form_G() override;
    void form_V() override;           ///< Use UV for spin-polarized XC
    void form_F() override;
    SharedMatrix form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) override;  ///< PGC: use ||g_orb|| for convergence at KKT boundary
    void form_C(double shift = 0.0) override;
    double compute_E() override;
    void finalize() override;         ///< Clean up UV potential

    /// Compute active-space MO ERI tensor (Mulliken notation)
    /// Returns vector of size N^4 where N = active_mo_indices.size()
    /// Index: result[p*N^3 + q*N^2 + r*N + s] = (pq|rs)_MO
    std::vector<double> compute_active_mo_eri(
        const std::vector<int>& active_mo_indices) const;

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

    /// Get f_interp value for GVB pair (default: pair 0)
    [[nodiscard]] double get_f_value(int pair = 0) const {
        if (pair < 0 || pair >= active_space_->n_pairs()) return 0.0;
        const auto& p = active_space_->pair(pair);
        return reks::f_interp(p.fon_p * p.fon_q);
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

    /// Get FON for bonding orbital of GVB pair i
    [[nodiscard]] double get_fon_p(int pair) const {
        return (pair >= 0 && pair < active_space_->n_pairs())
            ? active_space_->pair(pair).fon_p : 0.0;
    }

    /// Get FON for antibonding orbital of GVB pair i
    [[nodiscard]] double get_fon_q(int pair) const {
        return (pair >= 0 && pair < active_space_->n_pairs())
            ? active_space_->pair(pair).fon_q : 0.0;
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

    /// Number of GVB pairs
    [[nodiscard]] int n_pairs() const { return active_space_->n_pairs(); }

    /// Number of configurations (SA + SI-only)
    [[nodiscard]] int n_configs() const { return active_space_->n_configs(); }

    /// Number of Lagrangian elements
    [[nodiscard]] int n_lagrangians() const {
        return static_cast<int>(active_space_->get_lagrangians().size());
    }

    /// Number of SI states
    [[nodiscard]] int n_si_states() const { return active_space_->n_si_states(); }

};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
