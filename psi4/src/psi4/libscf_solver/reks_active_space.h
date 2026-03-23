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

#ifndef REKS_ACTIVE_SPACE_H
#define REKS_ACTIVE_SPACE_H

/**
 * @file reks_active_space.h
 * @brief Level 2: Abstract interface for REKS(N,M) active space
 *
 * Defines the REKSActiveSpace abstract class that encapsulates:
 * - Active space parameters (N electrons, M orbitals)
 * - GVB pair structure and FON management
 * - Microstate occupation patterns
 * - Weight computation (the key abstraction for different REKS variants)
 *
 * Concrete implementations (via REKSGeneratedSpace intermediate):
 * - REKS22_Spin0_2SA_3SI: REKS(2,2) - 2 electrons in 2 orbitals
 * - REKS33_Spin1_2SA_3SI: REKS(3,3) - 3 electrons in 3 orbitals, doublet
 * - REKS44_Spin0_3SA_9SI: REKS(4,4) - 4 electrons in 4 orbitals
 */

#include "reks_math.h"
#include "reks_convergence.h"
#include "reks_fon_solver.h"
#include <memory>
#include <string>
#include <vector>
#include <set>
#include <tuple>
#include <utility>

namespace psi {

// Forward declaration for Psi4 Matrix type (used in compute_SI_energies)
class Matrix;
using SharedMatrix = std::shared_ptr<Matrix>;

// Forward declaration for REKS SCF class (friend access during Phase 1 migration)
namespace scf { class REKS; }

namespace reks {

// ============================================================================
// Abstract Base Class: REKSActiveSpace
// ============================================================================

/**
 * @class REKSActiveSpace
 * @brief Abstract interface defining REKS(N,M) active space structure
 *
 * This class provides the interface that the REKS SCF engine uses to
 * interact with specific active space implementations. The key abstraction
 * is weight computation: different (N,M) setups have different formulas
 * for computing C_L weights, but the SCF algorithm remains the same.
 */
class REKSActiveSpace {
public:
    virtual ~REKSActiveSpace() = default;

    // ========================================================================
    // Active Space Parameters
    // ========================================================================

    /// Number of active electrons (N in REKS(N,M))
    virtual int n_electrons() const = 0;

    /// Number of active orbitals (M in REKS(N,M))
    virtual int n_orbitals() const = 0;

    /// Number of GVB pairs (typically N/2)
    virtual int n_pairs() const = 0;

    /// Number of unique microstates
    virtual int n_microstates() const = 0;

    /// Number of SI states (dimension of SI Hamiltonian)
    [[nodiscard]] virtual int n_si_states() const = 0;

    // ========================================================================
    // SA/SI Microstate Split
    // ========================================================================
    //
    // SA microstates (L=0..n_sa-1) have non-zero C_L weights during SCF.
    // SI-only microstates (L=n_sa..n_total-1) have C_L=0 during SCF and
    // are computed once post-SCF for the SI Hamiltonian.
    //
    // For REKS(2,2): all 4 microstates are SA (no split).
    // For REKS(4,4): L=0-9 are SA, L=10-19 are SI-only.

    /// Number of microstates in the SA ensemble (non-zero C_L during SCF).
    /// Default: all microstates are SA (preserves REKS(2,2) behavior).
    [[nodiscard]] virtual int n_sa_microstates() const { return n_microstates(); }

    /// Base density patterns needed by SA microstates only.
    /// Computed dynamically from n_sa_microstates() + get_alpha/beta_base_idx().
    [[nodiscard]] std::vector<int> sa_base_patterns() const;

    /// Number of SA base density patterns.
    [[nodiscard]] int n_sa_base_densities() const { return static_cast<int>(sa_base_patterns().size()); }

    /// Map base density pattern index -> JK batch index for SA computation.
    /// Returns -1 if pattern is not in the SA batch.
    [[nodiscard]] int sa_pattern_to_jk(int pattern) const;

    // ========================================================================
    // GVB Pair Management
    // ========================================================================

    /// Get GVB pair by index (0-based)
    const GVBPair& pair(int i) const { return pairs_[i]; }

    /// Set FON for pair i (fon_p; fon_q is automatically 2-fon_p)
    void set_pair_fon(int i, double fon_p) { pairs_[i].set_fon(fon_p); }

    // ========================================================================
    // GVB Unit Access (generalized pair groups)
    // ========================================================================

    /// Number of GVB units (= n_pairs for current GVB(2,2) variants)
    int n_units() const { return static_cast<int>(units_.size()); }

    /// Get GVB unit by index (0-based)
    const GVBUnit& unit(int i) const { return units_[i]; }

    /// Any unit is a singly-occupied molecular orbital?
    bool has_somo() const {
        for (const auto& u : units_)
            if (u.is_somo()) return true;
        return false;
    }

    /// Any unit with more than 1 independent FON DoF? (future GVB(2,K>2))
    bool has_multi_orbital_units() const {
        for (const auto& u : units_)
            if (u.n_dof > 1) return true;
        return false;
    }

    // ========================================================================
    // Flat FON Wrappers
    // ========================================================================

    /// Get independent FON value at flat index k (= pairs_[k].fon_p)
    double get_fon(int k) const { return pairs_[k].fon_p; }

    /// Set independent FON value at flat index k (updates constraint via GVBPair)
    void set_fon(int k, double val) { pairs_[k].set_fon(val); }

    // ========================================================================
    // Microstate Access
    // ========================================================================

    /// Get microstate by index (0-based)
    virtual const Microstate& microstate(int L) const = 0;

    // ========================================================================
    // Weight Computation (THE KEY ABSTRACTION!)
    // ========================================================================

    /**
     * @brief Number of SA configurations
     * @return 2 for REKS(2,2) (PPS, OSS), 3 for REKS(4,4) (PPS, OSS1, OSS2)
     */
    [[nodiscard]] virtual int n_sa_configs() const = 0;

    /// Scheme selector (0 = default). Set via input, dispatched in derived classes.
    [[nodiscard]] int scheme() const { return scheme_; }

    /**
     * @brief SA weight for configuration K
     * @param K Configuration index (0=PPS, 1=OSS/OSS1, 2=OSS2)
     *
     * Default: w_pps for K=0, (1-w_pps)/(n_sa_configs-1) for K>0.
     * Equal weights when w_pps = 1/n_sa_configs.
     */
    [[nodiscard]] virtual double sa_config_weight(int K) const {
        return (K == 0) ? w_pps_ : (1.0 - w_pps_) / (n_sa_configs() - 1);
    }

    /**
     * @brief Compute C_L weights for a single SA configuration
     * @param K Configuration index
     * @param[out] C_L Weights (resized to n_microstates, zeroed for unused)
     */
    virtual void compute_config_weights(int K, std::vector<double>& C_L) const = 0;

    /**
     * @brief Compute dC_L/d(fon) for a single SA configuration
     * @param K Configuration index
     * @param pair_idx GVB pair index (which FON variable)
     * @param[out] dC First derivatives
     * @param[out] d2C Second derivatives
     */
    virtual void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const = 0;

    /**
     * @brief Compute d2C_L/(d fon_i d fon_j) for a single SA configuration
     * @param K Configuration index
     * @param pair_i First GVB pair index
     * @param pair_j Second GVB pair index (pair_j > pair_i)
     * @param[out] d2C_mixed Cross-derivatives (resized to n_microstates, zeroed)
     *
     * Default returns zeros -- correct for configs depending on only one pair's FON.
     */
    virtual void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const {
        d2C_mixed.assign(n_microstates(), 0.0);
    }

    /**
     * @brief Compute combined SA-REKS weights: C_L = sum_K w_K * C_K_L
     *
     * Default implementation uses n_sa_configs(), sa_config_weight(K),
     * and compute_config_weights(K, C_L).
     */
    void compute_weights(std::vector<double>& C_L) const;

    /**
     * @brief Compute combined SA-REKS weight derivatives
     *
     * Default implementation uses compute_config_weight_derivs.
     */
    void compute_weight_derivs(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx = 0) const;

    /**
     * @brief Compute combined SA-REKS cross-derivatives d2C_L/(d fon_i d fon_j)
     */
    void compute_weight_mixed_derivs(int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const;

    /**
     * @brief Compute energy for a single configuration
     * @param K Configuration index (0=PPS, etc.)
     * @param E_micro Microstate energies
     * @return E_K = sum_L C_K_L * E_L (weights include symmetry factors)
     */
    [[nodiscard]] double compute_energy_for_config(int K, const std::vector<double>& E_micro) const {
        std::vector<double> C_K;
        compute_config_weights(K, C_K);
        return compute_config_energy(C_K, E_micro);
    }

    // ========================================================================
    // Microstate Occupation Access (for density matrix construction)
    // ========================================================================

    /**
     * @brief Get alpha occupation for orbital in microstate
     * @param L Microstate index
     * @param orbital Active orbital index (0-based)
     * @return 0 or 1
     */
    virtual int alpha_occ(int L, int orbital) const = 0;

    /**
     * @brief Get beta occupation for orbital in microstate
     * @param L Microstate index
     * @param orbital Active orbital index (0-based)
     * @return 0 or 1
     */
    virtual int beta_occ(int L, int orbital) const = 0;

    // ========================================================================
    // Orbital Index Management
    // ========================================================================

    /**
     * @brief Get active orbital indices in MO space
     * @param Ncore Number of core (doubly occupied) orbitals
     * @return Vector of active MO indices (0-based)
     *
     * For REKS(2,2): returns {Ncore, Ncore+1}
     * For REKS(4,4): returns {Ncore, Ncore+1, Ncore+2, Ncore+3}
     */
    [[nodiscard]] virtual std::vector<int> get_active_mo_indices(int Ncore) const = 0;

    // ========================================================================
    // Base Density Pattern Enumeration (for efficient JK batching)
    // ========================================================================

    /**
     * @brief Get unique base density occupation patterns
     * @return Vector of bitmask patterns
     *
     * Pattern: bitmask where bit i = occupation of active orbital i
     * REKS(2,2): {0b00, 0b01, 0b10, 0b11} = {0, 1, 2, 3}
     * REKS(4,4): {0b0000, ..., 0b1111} = {0, ..., 15}
     */
    [[nodiscard]] virtual std::vector<int> get_base_density_patterns() const = 0;

    /**
     * @brief Number of unique base densities
     * @return 2^M for REKS(N,M)
     */
    [[nodiscard]] virtual int n_base_densities() const = 0;

    // ========================================================================
    // Microstate-to-BaseDensity Mapping
    // ========================================================================

    /**
     * @brief Get base density index for alpha density of microstate L
     * @param L Microstate index
     * @return Index into base_density_patterns array
     *
     * Converts alpha occupation pattern to bitmask: index = sum(alpha[i] * 2^i)
     */
    [[nodiscard]] int get_alpha_base_idx(int L) const {
        const auto& m = microstate(L);
        int idx = 0;
        for (int i = 0; i < n_orbitals(); ++i)
            idx += m.alpha[i] << i;
        return idx;
    }

    /**
     * @brief Get base density index for beta density of microstate L
     * @param L Microstate index
     * @return Index into base_density_patterns array
     */
    [[nodiscard]] int get_beta_base_idx(int L) const {
        const auto& m = microstate(L);
        int idx = 0;
        for (int i = 0; i < n_orbitals(); ++i)
            idx += m.beta[i] << i;
        return idx;
    }

    // ========================================================================
    // Multi-variable FON Optimization
    // ========================================================================

    /**
     * @brief Number of independent FON variables
     * @return Number of GVB pairs (1 for REKS(2,2), 2 for REKS(4,4), etc.)
     */
    [[nodiscard]] virtual int n_fon_variables() const = 0;

    /**
     * @brief Get all FON values as vector
     * @return Vector of fon_p values for each pair
     */
    [[nodiscard]] virtual std::vector<double> get_fon_vector() const = 0;

    /**
     * @brief Set FON values from vector
     * @param fons Vector of fon_p values (one per pair)
     */
    virtual void set_fon_vector(const std::vector<double>& fons) = 0;

    /**
     * @brief Compute gradient of E_SA w.r.t. FON variables
     * @param E_micro Vector of microstate energies
     * @param C_L Vector of current weights
     * @return Gradient vector of length n_fon_variables()
     *
     * For REKS(2,2): returns {dE/dn_r}
     * For REKS(4,4): returns {dE/dn_a, dE/dn_b}
     */
    [[nodiscard]] virtual std::vector<double> compute_energy_gradient(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const;

    /**
     * @brief Compute Hessian of E_SA w.r.t. FON variables
     * @param E_micro Vector of microstate energies
     * @param C_L Vector of current weights
     * @return Hessian matrix (row-major, n_fon_variables x n_fon_variables)
     *
     * For REKS(2,2): returns {d^2E/dn_r^2}
     * For REKS(4,4): returns {d^2E/dn_a^2, d^2E/dn_a dn_b, d^2E/dn_b dn_a, d^2E/dn_b^2}
     */
    [[nodiscard]] virtual std::vector<double> compute_energy_hessian(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const;

    // ========================================================================
    // Unified Target Function Interface (for dimension-agnostic FON solver)
    // ========================================================================

    /**
     * @brief Compute target energy for FON optimization
     *
     * This is the objective function minimized by the FON solver.
     * Returns E_SA (state-averaged energy) for all REKS(N,N).
     *
     * @param E_micro Vector of microstate energies
     * @return Target energy value
     */
    [[nodiscard]] virtual double compute_target_energy(
        const std::vector<double>& E_micro) const;

    /**
     * @brief Compute gradient of target energy w.r.t. FON variables
     *
     * Returns {dE_SA/dn_pair} for each GVB pair.
     *
     * @param E_micro Vector of microstate energies
     * @return Gradient vector of length n_pairs()
     */
    [[nodiscard]] virtual std::vector<double> compute_target_gradient(
        const std::vector<double>& E_micro) const;

    /**
     * @brief Compute Hessian of target energy w.r.t. FON variables
     *
     * Returns d2E_SA/(dn_i dn_j) (row-major, n_pairs x n_pairs).
     *
     * @param E_micro Vector of microstate energies
     * @return Hessian matrix (row-major, n_pairs x n_pairs)
     */
    [[nodiscard]] virtual std::vector<double> compute_target_hessian(
        const std::vector<double>& E_micro) const;

    // ========================================================================
    // FON Solver (polymorphic dispatch)
    // ========================================================================

    /**
     * @brief Optimize FON variables given microstate energies
     *
     * Unified algorithm: init -> freeze -> oscillation check -> symmetry ->
     * pre-optimization constraints -> TR optimization -> limiting -> swaps ->
     * oscillation detection -> history update -> config FONs.
     *
     * Derived classes customize behavior through virtual hooks:
     * - initialize_fon_from_ci(): CI Hamiltonian initialization
     * - detect_fon_symmetry(): per-pair symmetry detection
     * - optimize_config_fons(): per-config OSS1/OSS2 optimization
     *
     * @param E_micro Vector of SA microstate energies
     * @param ctx Per-iteration context (SCF iteration, debug level)
     */
    virtual void solve_fon(const std::vector<double>& E_micro,
                           const FONSolverContext& ctx);

    /**
     * @brief Configure FON solver options (called once from reks_common_init)
     *
     * Stores common parameters (freeze_iters, max_delta, etc.).
     *
     * @param config Configuration read from Psi4 Options
     */
    virtual void configure_fon_solver(const FONSolverConfig& config);

    /// Access FON diagnostics snapshot from the last solve_fon() call.
    [[nodiscard]] const FONDiagnostics& fon_diagnostics() const { return fon_diagnostics_; }

    // ========================================================================
    // Fock Coupling: SA -> Macro Fock Matrix
    // ========================================================================

    /**
     * @brief Describes an orbital pair for Lagrangian accumulation.
     *
     * During fock_sa_to_macro(), each pair contributes:
     *   lagrangians_[k] += Cl * (n_alpha[orb_from] * Fa[act[orb_from]][act[orb_to]]
     *                           + n_beta[orb_from]  * Fb[act[orb_from]][act[orb_to]])
     */
    struct LagrangianPair {
        int orb_from;   ///< Active orbital providing occupation weight
        int orb_to;     ///< Other active orbital
    };

    /// Get the Lagrangian pair definitions for this active space.
    /// REKS(2,2): {{0,1}} (one pair: r->s)
    /// REKS(4,4): {{0,3},{1,2},{0,2},{1,3}} (W_ad, W_bc, W_ac, W_bd)
    [[nodiscard]] virtual const std::vector<LagrangianPair>& get_lagrangian_pairs() const = 0;

    /**
     * @brief Add SA-microstate L contribution to coupling Fock matrix.
     *
     * Internally accumulates Lagrange multipliers.
     *
     * @param L Microstate index
     * @param Cl_scaled Config weight C_L (FACT absorbed)
     * @param Fa_MO Alpha Fock matrix in MO basis (pointer to 2D array)
     * @param Fb_MO Beta Fock matrix in MO basis
     * @param F_reks Output coupling Fock matrix (upper triangle, accumulated)
     * @param active_mo Active orbital MO indices
     * @param Ncore Number of core orbitals
     * @param N Total MO dimension (nsopi[0])
     */
    void fock_sa_to_macro(
        int L, double Cl_scaled,
        double** Fa_MO, double** Fb_MO,
        double** F_reks,
        const std::vector<int>& active_mo,
        int Ncore, int N);

    /// Reset accumulated Lagrangians before a new Fock coupling loop.
    virtual void reset_lagrangians() {
        lagrangians_.assign(get_lagrangian_pairs().size(), 0.0);
        inter_pair_fons_optimized_ = false;
    }

    /// Get accumulated Lagrange multipliers (indexed by get_lagrangian_pairs()).
    [[nodiscard]] const std::vector<double>& get_lagrangians() const { return lagrangians_; }

    void optimize_inter_pair_fons(const std::vector<double>& E_micro,
                                   int debug_level = 0);

    // ========================================================================
    // Fock Coupling Weights
    // ========================================================================

    /**
     * @brief Get effective FON for active orbital
     * @param orbital_idx Active orbital index (0-based within active space)
     * @return Effective occupation for Fock coupling
     *
     * Exact effective FON from the SA ensemble density matrix:
     *   f_i = (1/2) * sum_K w_K * sum_L C_L^(K) * (alpha_occ(L,i) + beta_occ(L,i))
     *
     * Weights C_L already include symmetry factors for open-shell microstates.
     */
    [[nodiscard]] double get_effective_fon(int orbital_idx) const {
        double f_eff = 0.0;
        for (int K = 0; K < n_sa_configs(); ++K) {
            std::vector<double> C_L;
            compute_config_weights(K, C_L);
            double occ_sum = 0.0;
            for (int L = 0; L < n_sa_microstates(); ++L) {
                occ_sum += C_L[L] * (alpha_occ(L, orbital_idx) + beta_occ(L, orbital_idx));
            }
            f_eff += sa_config_weight(K) * occ_sum;
        }
        return f_eff / 2.0;
    }

    // ========================================================================
    // SI-SA (State Interaction) Methods
    // ========================================================================

    /**
     * @brief SI Hamiltonian result structure
     *
     * For 2SI-2SA-REKS: 2x2 matrix between PPS and OSS
     * For 3SI-2SA-REKS: 3x3 matrix including DES
     */
    struct SIResult {
        int n_states;                    ///< Matrix dimension (= number of SI configs)
        std::vector<double> energies;    ///< Eigenvalues (adiabatic state energies) [n_states]
        std::vector<double> coeffs;      ///< Eigenvectors, row-major [n_states * n_states]
        std::vector<double> hamiltonian; ///< H matrix, row-major [n_states * n_states]
        std::vector<double> overlap;     ///< S matrix, row-major [n_states * n_states]
    };

    /// Diagonalize n x n SI eigenproblem H*c = E*S*c.
    /// Uses Jacobi when S=I, DSYGV for generalized case. Both destroyed.
    SIResult diagonalize_hamiltonian(std::vector<double> H, std::vector<double> S, int n) const;

    // ========================================================================
    // Configuration Energy by Index (replaces named compute_energy_CONFIG virtuals)
    // ========================================================================

    /// Total number of configurations (SA + SI-only).
    /// SA configs: indices 0..n_sa_configs()-1 (PPS, OSS1, OSS2 for REKS(4,4))
    /// SI-only configs: indices n_sa_configs()..n_configs()-1 (OSS3, OSS4, DES1, etc.)
    [[nodiscard]] virtual int n_configs() const { return n_sa_configs(); }

    /// Energy of configuration K (SA or SI-only) from microstate energies.
    /// Delegates to compute_energy_for_config(K) which uses compute_config_weights(K).
    /// Works for all K: unknown configs get zero weights, returning zero energy.
    [[nodiscard]] virtual double config_energy(int K,
        const std::vector<double>& E_micro) const {
        return compute_energy_for_config(K, E_micro);
    }

    // ========================================================================
    // Orbital Swap Management (used by FON solver)
    // ========================================================================

    /// Reset orbital swap flags before FON solving.
    /// Sizes the vector to n_pairs() and sets all to false.
    void reset_swap_flags() {
        needs_orbital_swap_.assign(n_pairs(), false);
    }

    /// Get orbital swap flags set during FON solving.
    /// Returns one bool per GVB pair.
    [[nodiscard]] const std::vector<bool>& get_orbital_swaps() const {
        return needs_orbital_swap_;
    }

    /**
     * @brief Compute full SI Hamiltonian (template method)
     *
     * Non-virtual orchestrator: allocates H, fills diagonal from config energies,
     * calls fill_SI_hamiltonian() for off-diagonal (per-N,N data), then diagonalizes.
     *
     * @param E_micro Microstate energies from SCF
     * @param F_alpha_MO Vector of alpha Fock matrices in MO basis
     * @param F_beta_MO Vector of beta Fock matrices in MO basis
     * @param lagrangians Lagrange multipliers from Fock coupling
     * @param active_mo_indices Active orbital indices in MO basis
     * @return SIResult with hamiltonian, eigenvalues, and eigenvectors
     */
    [[nodiscard]] SIResult compute_SI_energies(
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const;

    /**
     * @brief Fill off-diagonal elements of SI Hamiltonian (pure data, per-N,N)
     *
     * Called by compute_SI_energies() after diagonal is filled.
     * Implementations contain only: lagrangian unpacking, FON extraction,
     * delta integrals (if needed), and H[i*n+j] = formula assignments.
     */
    virtual void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const = 0;

    /**
     * @brief Fill SI overlap matrix (default: identity)
     *
     * Override in variants where SI configurations are non-orthogonal (S != I).
     * Called by compute_SI_energies() before diagonalization.
     */
    virtual void fill_SI_overlap(std::vector<double>& S, int n) const;

    /// Human-readable names for SI configuration indices.
    /// Override in each variant with correct labels.
    virtual std::vector<std::string> get_si_config_names() const {
        std::vector<std::string> names(n_si_states());
        for (int i = 0; i < n_si_states(); ++i) names[i] = "cfg" + std::to_string(i);
        return names;
    }

    // ========================================================================
    // B50 Scaling (DFT/MRCI correction for K2c elements)
    // ========================================================================

    /// Set HF exchange fraction (from functional->x_alpha())
    void set_hf_exchange_fraction(double x_alpha) { x_alpha_ = x_alpha; }

    /// Set SA weight for PPS configuration (used for validation correction)
    void set_w_pps(double w) { w_pps_ = w; }

    /// Get (i,j) pairs of SI Hamiltonian elements requiring B50 scaling.
    /// These are off-diagonal elements containing only K2c (bare MO ERI)
    /// integrals, which lack the XC kernel present in K2b/K1 elements.
    /// Default: empty (no B50 needed, e.g. REKS(2,2) or HF).
    [[nodiscard]] virtual std::vector<std::pair<int,int>> get_b50_element_pairs() const {
        return {};
    }

    // ========================================================================
    // SI Results Printing
    // ========================================================================

    /// Print SI-SA-REKS state energies (polymorphic)
    /// @param E_micro Microstate energies
    /// @param si_result Stored SIResult (may be empty for REKS(2,2))
    virtual void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const = 0;

    // ========================================================================
    // Factory Methods
    // ========================================================================

    /// Create REKS(2,2) active space (2 SI states)
    static std::unique_ptr<REKSActiveSpace> create_2_2_2si(double w_pps = 1.0/2.0);

    /// Create REKS(2,2) active space (3 SI states)
    static std::unique_ptr<REKSActiveSpace> create_2_2_3si(double w_pps = 1.0/2.0);

    /// Create REKS(3,3) active space (3 SI states, doublet)
    static std::unique_ptr<REKSActiveSpace> create_3_3_3si(double w_pps = 1.0/2.0);

    /// Create REKS(4,4) active space (2 SI states, 1SA)
    static std::unique_ptr<REKSActiveSpace> create_4_4_2si(double w_pps = 1.0);

    /// Create REKS(4,4) active space (6 SI states)
    static std::unique_ptr<REKSActiveSpace> create_4_4_6si(double w_pps = 1.0/3.0);

    /// Create REKS(4,4) active space (9 SI states)
    static std::unique_ptr<REKSActiveSpace> create_4_4_9si(double w_pps = 1.0/3.0);

    /// Create REKS(4,4) active space (18 SI states, full SI space)
    static std::unique_ptr<REKSActiveSpace> create_4_4_18si(double w_pps = 1.0/3.0);

    /// Create REKS(6,6) active space (27 SI states)
    static std::unique_ptr<REKSActiveSpace> create_6_6_27si(double w_pps = 1.0/4.0);

    /// Create active space variant from specification [N, M, S, K, G, w_pps, scheme].
    /// Dispatches via internal registry. Throws on unsupported combination.
    static std::unique_ptr<REKSActiveSpace> create(int N, int M, int S, int K, int G,
                                                   double w_pps, int scheme);

    // ========================================================================
    // FON Solver Public API (used by pipeline stages)
    // ========================================================================

    /// Build FONObjective from polymorphic compute_target_* methods.
    /// E_micro is captured by reference -- caller must ensure it outlives the result.
    FONObjective build_fon_objective(const std::vector<double>& E_micro);

    /// Build FONObjective for PPS (K=0) config-specific energy.
    /// Uses compute_energy_for_config(0) instead of compute_target_energy.
    /// E_micro is captured by reference -- caller must ensure it outlives the result.
    FONObjective build_pps_objective(const std::vector<double>& E_micro);

    /// Assemble SA pair FON from PPS-optimal FON and current OSS config FON.
    /// Sets pairs_ to pps_fon, computes weighted average via get_effective_fon.
    std::vector<double> assemble_sa_fon(const std::vector<double>& pps_fon);

    /// Limit per-pair FON change to max_delta. Returns true if any pair was limited.
    bool apply_fon_limiting(std::vector<double>& fon,
                            const std::vector<double>& prev_fon,
                            double max_delta) const;

    /// Apply orbital swaps: if fon[p] < 1-1e-4, flip to 2-fon and set swap flag.
    void apply_orbital_swaps(std::vector<double>& fon);

    /// Initialize FON from CI Hamiltonian diagonalization.
    /// Default: GVB-PP CI diag. REKS(4,4) overrides for 4x4 CI.
    virtual std::vector<double> initialize_fon_from_ci(
        const std::vector<double>& E_micro, int debug_level, int iteration = -1) const;

    /// Detect per-pair FON symmetry from microstate energies.
    virtual std::vector<bool> detect_fon_symmetry(
        const std::vector<double>& E_micro) const;

    /// Per-config FON optimization (multi-start only).
    void optimize_config_fons(
        const std::vector<double>& E_micro, const FONSolverContext& ctx);

    /// Fill diagnostics snapshot at current FON point.
    void fill_fon_diagnostics(const std::vector<double>& E_micro,
                              const std::vector<bool>& pair_symmetric,
                              bool was_limited);

protected:
    /// SA weight for PPS configuration (K=0). Default = 1/n_sa_configs (equal weights).
    double w_pps_ = 1.0/2.0;

    /// Scheme selector (0 = default/standard). Stored for dispatch in derived classes.
    int scheme_ = 0;

    /// HF exchange fraction (0.0 = pure DFT, 0.5 = BHHLYP, 1.0 = HF).
    /// Used by B50 scaling in compute_SI_energies.
    double x_alpha_ = 1.0;

    /// GVB pairs for active orbitals (initialized by derived class constructors)
    std::vector<GVBPair> pairs_;

    /// GVB units: metadata grouping pairs into logical orbital groups.
    /// Populated by derived class constructors alongside pairs_.
    std::vector<GVBUnit> units_;

    /// Accumulated Lagrange multipliers (set by fock_sa_to_macro, read by SI code).
    /// Indexed by get_lagrangian_pairs(): [0]=W_ad/W_rs, [1]=W_bc, [2]=W_ac, [3]=W_bd
    std::vector<double> lagrangians_;

    /// Orbital swap flags: set by solve_fon() when FON < 1 (n -> 2-n swap).
    /// One flag per GVB pair. Sized by reset_swap_flags() before each solve_fon().
    std::vector<bool> needs_orbital_swap_;

    // ========================================================================
    // FON Solver: Virtual Hooks (override in derived classes)
    // ========================================================================

    virtual int n_config_fon_vars(int /*K*/) const { return 0; }
    virtual bool compute_config_fon_derivs(int /*K*/, int /*j*/,
        std::vector<double>& dC, std::vector<double>& d2C) const { return false; }
    virtual double get_config_fon(int /*K*/, int /*j*/ = 0) const { return -1.0; }
    virtual void set_config_fon(int /*K*/, int /*j*/, double /*fon*/) {}

    // ========================================================================
    // FON Pipeline (replaces 15 scattered member variables)
    // ========================================================================

    FONPipelineContext fon_ctx_;     ///< Persistent pipeline state
    FONPipeline fon_pipeline_;      ///< Pipeline of stages

    /// Build default pipeline (called from configure_fon_solver).
    void build_default_pipeline();

    // --- Diagnostics snapshot (filled by solve_fon each iteration) ---
    FONDiagnostics fon_diagnostics_;        ///< Last FON solver diagnostics

    /// Initialize FON pipeline context vectors (called from derived constructors).
    void init_fon_solver_state();

    /// Flag: inter-pair (post-SCF) FONs already optimized this SI cycle.
    bool inter_pair_fons_optimized_ = false;

private:
    /// Generic 1D optimization loop for a range of config FON variables.
    void optimize_config_fon_range(
        const std::vector<double>& E_micro, int K_begin, int K_end,
        const Config1DNR& preset, int debug_level);

    /// Cached SA JK index map: pattern -> JK batch index (-1 if not in SA batch)
    mutable std::vector<int> sa_jk_map_;
    mutable bool sa_jk_map_initialized_ = false;
};

// ============================================================================
// REKSGeneratedSpace: Intermediate class for code-generated variants
// ============================================================================

/**
 * @class REKSGeneratedSpace
 * @brief Intermediate base for generated REKS(N,M) active spaces
 *
 * Provides generic storage (vectors) and default implementations for all
 * structural methods (constants, microstates, FON vectors, base densities).
 * Concrete variant classes inherit from this and only implement:
 * - init_microstates() + constructor
 * - compute_config_weights/derivs (the physics)
 * - fill_SI_hamiltonian + print_si_results (post-SCF)
 */
class REKSGeneratedSpace : public REKSActiveSpace {
public:
    REKSGeneratedSpace(int n_elec, int n_orb, int n_pairs,
                       int n_micro, int n_si, int n_sa_micro,
                       int n_sa_cfg, int n_cfg, double w_pps,
                       int scheme = 0);

    // --- Constants (stored, not hardcoded) ---
    int n_electrons() const override { return n_electrons_; }
    int n_orbitals() const override { return n_orbitals_; }
    int n_pairs() const override { return n_pairs_; }
    int n_microstates() const override { return n_microstates_; }
    int n_si_states() const override { return n_si_states_; }
    int n_sa_microstates() const override { return n_sa_microstates_; }
    [[nodiscard]] int n_sa_configs() const override { return n_sa_configs_; }
    [[nodiscard]] int n_configs() const override { return n_configs_; }

    // --- Microstate access (generic via vector) ---
    const Microstate& microstate(int L) const override { return microstates_[L]; }
    int alpha_occ(int L, int orbital) const override { return microstates_[L].alpha[orbital]; }
    int beta_occ(int L, int orbital) const override { return microstates_[L].beta[orbital]; }

    // --- Orbital indices (generic: consecutive from Ncore) ---
    [[nodiscard]] std::vector<int> get_active_mo_indices(int Ncore) const override;

    // --- Base density patterns (generic: 0..2^M-1) ---
    [[nodiscard]] std::vector<int> get_base_density_patterns() const override;
    [[nodiscard]] int n_base_densities() const override { return 1 << n_orbitals_; }

    // --- Lagrangian pairs (generic via vector) ---
    [[nodiscard]] const std::vector<LagrangianPair>& get_lagrangian_pairs() const override {
        return lagrangian_pairs_;
    }

    // --- FON vector access (generic: one variable per pair) ---
    [[nodiscard]] int n_fon_variables() const override { return n_pairs_; }
    [[nodiscard]] std::vector<double> get_fon_vector() const override;
    void set_fon_vector(const std::vector<double>& fons) override;

    // --- Per-config FON (generic via 2D vectors) ---
    int n_config_fon_vars(int K) const override;
    double get_config_fon(int K, int j = 0) const override;
    void set_config_fon(int K, int j, double fon) override;

protected:
    int n_electrons_, n_orbitals_, n_pairs_;
    int n_microstates_, n_si_states_, n_sa_microstates_;
    int n_sa_configs_, n_configs_;

    std::vector<Microstate> microstates_;
    std::vector<LagrangianPair> lagrangian_pairs_;

    /// Per-config primary FON (config_fon_p_[K][j]). Empty inner = no FON for config K.
    std::vector<std::vector<double>> config_fon_p_;
    /// Per-config secondary FON (= 2 - primary). Empty inner = no FON for config K.
    std::vector<std::vector<double>> config_fon_q_;
};

// ============================================================================
// REKS(2,2) Implementation — 2 SI states
// ============================================================================

/**
 * @class REKS22_Spin0_2SA_2SI
 * @brief REKS(2,2) active space: 2 electrons in 2 orbitals, 2 SI states
 *
 * 1 GVB pair: (a,b)
 * 2 configs: PPS1, OSS1
 */
class REKS22_Spin0_2SA_2SI final : public REKSGeneratedSpace {
public:
    explicit REKS22_Spin0_2SA_2SI(double w_pps = 1.0/2.0);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS", "OSS"};
    }

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
};

// ============================================================================
// REKS(2,2) Implementation — 3 SI states
// ============================================================================

/**
 * @class REKS22_Spin0_2SA_3SI
 * @brief REKS(2,2) active space: 2 electrons in 2 orbitals
 *
 * Single GVB pair (a, b) with FON constraint: n_a + n_b = 2.
 * 4 unique microstates.
 *
 * Microstate structure:
 *   L=0: a doubly occupied      alpha={1,0}, beta={1,0}  |a,a_|
 *   L=1: b doubly occupied      alpha={0,1}, beta={0,1}  |b,b_|
 *   L=2: a-alpha, b-beta        alpha={1,0}, beta={0,1}  |a,b_|
 *   L=3: triplet-like           alpha={1,1}, beta={0,0}  |a,b|
 */
class REKS22_Spin0_2SA_3SI final : public REKSGeneratedSpace {
public:
    explicit REKS22_Spin0_2SA_3SI(double w_pps = 0.5);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS", "OSS", "DES"};
    }

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;
    void compute_weights_DES1(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx) const;

    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx) const;
};

// ============================================================================
// REKS(3,3) Implementation — 3 SI states, doublet (S=1/2)
// ============================================================================

/**
 * @class REKS33_Spin1_2SA_3SI
 * @brief REKS(3,3) active space: 3 electrons in 3 orbitals, doublet
 *
 * GVB(2,2) pair (a, c) with SOMO (b): n_a + n_c = 2, n_b = 1.
 * 6 unique microstates (all open-shell due to SOMO).
 *
 * Microstate structure (orbital order: a=0, b=1, c=2):
 *   L=0: |a,a_,b|   alpha={1,1,0}, beta={1,0,0}
 *   L=1: |a,b,c_|   alpha={1,1,0}, beta={0,0,1}
 *   L=2: |a,b,c|    alpha={1,1,1}, beta={0,0,0}
 *   L=3: |a,b_,c_|  alpha={1,0,0}, beta={0,1,1}
 *   L=4: |a,b_,c|   alpha={1,0,1}, beta={0,1,0}
 *   L=5: |b,c,c_|   alpha={0,1,1}, beta={0,0,1}
 */
class REKS33_Spin1_2SA_3SI final : public REKSGeneratedSpace {
public:
    explicit REKS33_Spin1_2SA_3SI(double w_pps = 0.5);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS", "OSS", "DES"};
    }

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;
    void compute_weights_DES1(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx) const;

    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx) const;
};

// ============================================================================
// REKS(4,4) Implementation — 2 SI states
// ============================================================================

/**
 * @class REKS44_Spin0_1SA_2SI
 * @brief REKS(4,4) active space: 4 electrons in 4 orbitals, 2 SI states
 *
 * 2 GVB pairs: (a,d), (b,c)
 * 2 configs: PPS1, PPS2
 */
class REKS44_Spin0_1SA_2SI final : public REKSGeneratedSpace {
public:
    explicit REKS44_Spin0_1SA_2SI(double w_pps = 1.0/1.0);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    [[nodiscard]] double sa_config_weight(int /*K*/) const override { return 1.0; }

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS", "OSS"};
    }

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_PPS2(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
};

// ============================================================================
// REKS(4,4) Implementation — 6 SI states
// ============================================================================

/**
 * @class REKS44_Spin0_3SA_6SI
 * @brief REKS(4,4) active space: 4 electrons in 4 orbitals, 6 SI states
 *
 * 2 GVB pairs: (a,d), (b,c)
 * 6 configs: PPS1, OSS1, OSS2, PPS2, OSS3, OSS4
 */
class REKS44_Spin0_3SA_6SI final : public REKSGeneratedSpace {
public:
    explicit REKS44_Spin0_3SA_6SI(double w_pps = 1.0/3.0);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    bool compute_config_fon_derivs(int K, int j,
        std::vector<double>& dC, std::vector<double>& d2C) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS1", "OSS1", "OSS2", "PPS2", "OSS3", "OSS4"};
    }

    /// B50-scaled element pairs: K2c-only off-diagonal elements.
    /// 6SI indices: 0=PPS1, 1=OSS1, 2=OSS2, 3=PPS2, 4=OSS3, 5=OSS4
    [[nodiscard]] std::vector<std::pair<int,int>> get_b50_element_pairs() const override;

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;
    void compute_weights_OSS2(std::vector<double>& C_L) const;
    void compute_weights_PPS2(std::vector<double>& C_L) const;
    void compute_weights_OSS3(std::vector<double>& C_L) const;
    void compute_weights_OSS4(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS2(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;

    void compute_weight_derivs_OSS1_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS2_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS3_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS4_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
};

// ============================================================================
// REKS(4,4) Implementation — 9 SI states
// ============================================================================

/**
 * @class REKS44_Spin0_3SA_9SI
 * @brief REKS(4,4) active space: 4 electrons in 4 orbitals
 *
 * Two GVB pairs: (a, d) and (b, c)
 * Constraints: n_a + n_d = 2, n_b + n_c = 2
 */
class REKS44_Spin0_3SA_9SI final : public REKSGeneratedSpace {
public:
    explicit REKS44_Spin0_3SA_9SI(double w_pps = 1.0/3.0);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    bool compute_config_fon_derivs(int K, int j,
        std::vector<double>& dC, std::vector<double>& d2C) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS1", "OSS1", "OSS2", "OSS3", "OSS4", "DES1", "DES2", "DOSS0", "DOSS1"};
    }

    /// B50-scaled element pairs: K2c-only off-diagonal elements.
    /// 9SI indices: 0=PPS1, 1=OSS1, 2=OSS2, 3=OSS3, 4=OSS4, 5=DES1, 6=DES2, 7=DOSS0, 8=DOSS1
    [[nodiscard]] std::vector<std::pair<int,int>> get_b50_element_pairs() const override;

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;
    void compute_weights_OSS2(std::vector<double>& C_L) const;
    void compute_weights_OSS3(std::vector<double>& C_L) const;
    void compute_weights_OSS4(std::vector<double>& C_L) const;
    void compute_weights_DES1(std::vector<double>& C_L) const;
    void compute_weights_DES2(std::vector<double>& C_L) const;
    void compute_weights_DOSS_SPS1_0(std::vector<double>& C_L) const;
    void compute_weights_DOSS_SPS1_1(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS2(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;

    void compute_weight_derivs_OSS1_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS2_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS3_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS4_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
};

/**
 * @class REKS44_Spin0_3SA_18SI
 * @brief REKS(4,4) active space with 18 SI states
 *
 * Two GVB pairs: (a, d) and (b, c)
 * 18 configs: PPS1-2, OSS1-4, DES1-4, OSS_DES1-4, DDES1-2, DOSS_SPS1
 */
class REKS44_Spin0_3SA_18SI final : public REKSGeneratedSpace {
public:
    explicit REKS44_Spin0_3SA_18SI(double w_pps = 1.0/3.0);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    bool compute_config_fon_derivs(int K, int j,
        std::vector<double>& dC, std::vector<double>& d2C) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS1", "OSS1", "OSS2", "PPS2", "OSS3", "OSS4", "DES1", "DES2", "DES3", "DES4", "OD1", "OD2", "OD3", "OD4", "DDES1", "DDES2", "DOSS0", "DOSS1"};
    }

    /// B50-scaled element pairs for 18SI.
    /// 18SI indices: 0=PPS1,1=OSS1,2=OSS2,3=PPS2,4=OSS3,5=OSS4,
    ///   6=DES1,7=DES2,8=DES3,9=DES4,10=OSS_DES1,11=OSS_DES2,
    ///   12=OSS_DES3,13=OSS_DES4,14=DDES1,15=DDES2,16=DOSS0,17=DOSS1
    [[nodiscard]] std::vector<std::pair<int,int>> get_b50_element_pairs() const override;

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_PPS2(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;
    void compute_weights_OSS2(std::vector<double>& C_L) const;
    void compute_weights_OSS3(std::vector<double>& C_L) const;
    void compute_weights_OSS4(std::vector<double>& C_L) const;
    void compute_weights_DES1(std::vector<double>& C_L) const;
    void compute_weights_DES2(std::vector<double>& C_L) const;
    void compute_weights_DES3(std::vector<double>& C_L) const;
    void compute_weights_DES4(std::vector<double>& C_L) const;
    void compute_weights_OSS_DES1(std::vector<double>& C_L) const;
    void compute_weights_OSS_DES2(std::vector<double>& C_L) const;
    void compute_weights_OSS_DES3(std::vector<double>& C_L) const;
    void compute_weights_OSS_DES4(std::vector<double>& C_L) const;
    void compute_weights_DDES1(std::vector<double>& C_L) const;
    void compute_weights_DDES2(std::vector<double>& C_L) const;
    void compute_weights_DOSS_SPS1_0(std::vector<double>& C_L) const;
    void compute_weights_DOSS_SPS1_1(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS2(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;

    void compute_weight_derivs_OSS1_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS2_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS3_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS4_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS_DES1_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS_DES2_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS_DES3_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS_DES4_oss_fon(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
};

/**
 * @class REKS66_Spin0_4SA_27SI
 * @brief REKS(6,6) active space: 6 electrons in 6 orbitals, 27 SI states
 *
 * Three GVB pairs: (a, f), (b, e), (c, d)
 * 27 configs: PPS1, OSS1-18, DES1-3, TOSS_SPS1_0-4
 */
class REKS66_Spin0_4SA_27SI final : public REKSGeneratedSpace {
public:
    explicit REKS66_Spin0_4SA_27SI(double w_pps = 1.0/4.0);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    bool compute_config_fon_derivs(int K, int j,
        std::vector<double>& dC, std::vector<double>& d2C) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(std::vector<double>& S, int n) const override;
    std::vector<std::string> get_si_config_names() const override {
        return {"PPS1", "OSS1", "OSS2", "OSS3", "PPS2", "PPS3", "OSS4", "OSS5", "OSS6", "DES1", "DES2", "DES3", "OD1", "OD2", "OD3", "OD4", "OD5", "OD6", "OD7", "OD8", "OD9", "DDES1", "DDES2", "DDES3", "TOSS0", "TOSS1", "TOSS2"};
    }

private:
    void init_microstates();

    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;
    void compute_weights_OSS2(std::vector<double>& C_L) const;
    void compute_weights_OSS3(std::vector<double>& C_L) const;
    void compute_weights_OSS4(std::vector<double>& C_L) const;
    void compute_weights_OSS5(std::vector<double>& C_L) const;
    void compute_weights_OSS6(std::vector<double>& C_L) const;
    void compute_weights_OSS7(std::vector<double>& C_L) const;
    void compute_weights_OSS8(std::vector<double>& C_L) const;
    void compute_weights_OSS9(std::vector<double>& C_L) const;
    void compute_weights_OSS10(std::vector<double>& C_L) const;
    void compute_weights_OSS11(std::vector<double>& C_L) const;
    void compute_weights_OSS12(std::vector<double>& C_L) const;
    void compute_weights_OSS13(std::vector<double>& C_L) const;
    void compute_weights_OSS14(std::vector<double>& C_L) const;
    void compute_weights_OSS15(std::vector<double>& C_L) const;
    void compute_weights_OSS16(std::vector<double>& C_L) const;
    void compute_weights_OSS17(std::vector<double>& C_L) const;
    void compute_weights_OSS18(std::vector<double>& C_L) const;
    void compute_weights_DES1(std::vector<double>& C_L) const;
    void compute_weights_DES2(std::vector<double>& C_L) const;
    void compute_weights_DES3(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_0(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_1(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_2(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_3(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_4(std::vector<double>& C_L) const;

    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS2(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS3(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;

    void compute_weight_derivs_OSS1_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS1_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS2_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS2_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS3_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS3_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS4_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS4_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS5_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS5_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS6_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS6_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS7_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS7_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS8_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS8_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS9_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS9_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS10_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS10_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS11_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS11_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS12_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS12_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS13_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS13_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS14_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS14_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS15_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS15_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS16_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS16_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS17_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS17_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS18_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS18_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_ACTIVE_SPACE_H
