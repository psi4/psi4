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
 * Implemented: REKS(2,2) via REKS22Space, REKS(4,4) via REKS44Space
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
    int localization_freeze_iter_ = 0; ///< Freeze localization after this iteration (0=never freeze)

    /// Apply Boys localization to active space orbitals
    void localize_active_space();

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

    // ========================================================================
    // FON Optimization Config (read from options, passed to active_space_)
    // ========================================================================

    /// Coupling threshold for REKS(4,4). If coupling element is below this,
    /// fix corresponding FON at boundary (2.0). Set to 0.0 to disable (default).
    double reks_coupling_threshold_ = 0.0;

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
    void print_sa_diagnostics();

    // ========================================================================
    // FON Solver Configuration (read from options, passed to active_space_)
    // ========================================================================

    int fon_solver_level_ = 1;           ///< 1=Multi-start TR (robust), 2=Single-start TR (fast)
    bool reks_enforce_symmetry_ = false; ///< Enforce n_a = n_b
    std::string reks_branch_criterion_ = "AUTO";
    double reks_energy_tolerance_ = 0.01;
    bool reks_report_all_solutions_ = false;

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
        return C_micro_[L];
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

    /// Get f_interp value for GVB pair (default: pair 0)
    [[nodiscard]] double get_f_value(int pair = 0) const {
        if (pair < 0 || pair >= active_space_->n_pairs()) return 0.0;
        const auto& p = active_space_->pair(pair);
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
    /// @return n_b if REKS(4,4), 0.0 if only 1 pair
    [[nodiscard]] double get_n_b() const {
        return (active_space_->n_pairs() >= 2) ? active_space_->pair(1).fon_p : 0.0;
    }

    /// Get FON for orbital c (pair 1, REKS(4,4) only)
    /// @return n_c if REKS(4,4), 0.0 if only 1 pair
    [[nodiscard]] double get_n_c() const {
        return (active_space_->n_pairs() >= 2) ? active_space_->pair(1).fon_q : 0.0;
    }

    // ========================================================================
    // Response Lagrangian Accessors
    // ========================================================================

    /// Get W_ad Lagrange multiplier (off-diagonal SI coupling for a,d pair)
    /// For REKS(2,2) this is Wrs
    [[nodiscard]] double get_Wrs() const {
        return active_space_->get_lagrangians()[0];
    }

    /// Get W_ad Lagrange multiplier (same as Wrs, alternative name for REKS(4,4))
    [[nodiscard]] double get_W_ad() const {
        return active_space_->get_lagrangians()[0];
    }

    /// Get W_bc Lagrange multiplier (off-diagonal SI coupling for b,c pair)
    /// Only valid for REKS(4,4)
    [[nodiscard]] double get_Wbc() const {
        const auto& l = active_space_->get_lagrangians();
        return l.size() > 1 ? l[1] : 0.0;
    }

    /// Get W_bc Lagrange multiplier (alternative name)
    [[nodiscard]] double get_W_bc() const {
        const auto& l = active_space_->get_lagrangians();
        return l.size() > 1 ? l[1] : 0.0;
    }

    /// Get W_ac Lagrange multiplier (inter-pair SI coupling for a,c)
    /// Only valid for REKS(4,4) 9SI, post-SCF (requires compute_si())
    [[nodiscard]] double get_W_ac() const {
        const auto& l = active_space_->get_lagrangians();
        return l.size() > 2 ? l[2] : 0.0;
    }

    /// Get W_bd Lagrange multiplier (inter-pair SI coupling for b,d)
    /// Only valid for REKS(4,4) 9SI, post-SCF (requires compute_si())
    [[nodiscard]] double get_W_bd() const {
        const auto& l = active_space_->get_lagrangians();
        return l.size() > 3 ? l[3] : 0.0;
    }

    // ========================================================================
    // SI-SA-REKS State Energies
    // ========================================================================

    /// Get SI state energy for state index (0 = ground, 1 = S1, etc.)
    /// For REKS(4,4): uses stored 9SI result from compute_si()
    /// For REKS(2,2): computes on the fly (cheap 2x2/3x3 diagonalization)
    /// @param state State index (0 to n_si_states-1)
    /// @param n_si_states Number of SI states (up to 9 for REKS(4,4), up to 3 for REKS(2,2))
    [[nodiscard]] double get_SI_energy(int state, int n_si_states = 2) const;

    // --- Configuration Energy Accessors (via indexed dispatch) ---
    // Config indices: 0=PPS, 1=OSS1/OSS, 2=OSS2, 3=OSS3, 4=OSS4,
    //                 5=DOSS, 6=DSPS, 7=DES1, 8=DES2

    [[nodiscard]] double get_E_PPS()  const { return active_space_->config_energy(0, E_micro_); }
    [[nodiscard]] double get_E_OSS()  const { return active_space_->config_energy(1, E_micro_); }
    [[nodiscard]] double get_E_DES()  const { return active_space_->config_energy(2, E_micro_); }
    [[nodiscard]] double get_E_OSS1() const { return active_space_->config_energy(1, E_micro_); }
    [[nodiscard]] double get_E_OSS2() const { return active_space_->config_energy(2, E_micro_); }
    [[nodiscard]] double get_E_OSS3() const { return active_space_->config_energy(3, E_micro_); }
    [[nodiscard]] double get_E_OSS4() const { return active_space_->config_energy(4, E_micro_); }
    [[nodiscard]] double get_E_DOSS() const { return active_space_->config_energy(5, E_micro_); }
    [[nodiscard]] double get_E_DSPS() const { return active_space_->config_energy(6, E_micro_); }
    [[nodiscard]] double get_E_DES1() const { return active_space_->config_energy(7, E_micro_); }
    [[nodiscard]] double get_E_DES2() const { return active_space_->config_energy(8, E_micro_); }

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

    /// Get triplet energy (REKS(2,2) only: microstate 3 is the triplet)
    [[nodiscard]] double get_E_triplet() const {
        if (active_space_->n_pairs() != 1) return 0.0;  // only defined for REKS(2,2)
        return (E_micro_.size() > 3) ? E_micro_[3] : 0.0;
    }
};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
