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
 * Concrete implementations:
 * - REKS22Space: REKS(2,2) - 2 electrons in 2 orbitals
 * - REKS44Space: REKS(4,4) - 4 electrons in 4 orbitals (future)
 */

#include "reks_math.h"
#include <memory>
#include <vector>
#include <array>
#include <set>
#include <tuple>
#include <utility>

namespace psi {

// Forward declaration for Psi4 Matrix type (used in compute_SI_energies_44)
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
    virtual const GVBPair& pair(int i) const = 0;

    /// Set FON for pair i (fon_p; fon_q is automatically 2-fon_p)
    virtual void set_pair_fon(int i, double fon_p) = 0;

    // ========================================================================
    // Microstate Access
    // ========================================================================

    /// Get microstate by index (0-based)
    virtual const Microstate& microstate(int L) const = 0;

    // ========================================================================
    // Weight Computation (THE KEY ABSTRACTION!)
    // ========================================================================

    /**
     * @brief Compute C_L weights for all microstates
     *
     * The weights depend on current FONs and state-averaging parameters.
     * For REKS(2,2) with SA weights (w_PPS, w_OSS):
     *   C_0 = w_PPS * n_r/2
     *   C_1 = w_PPS * n_s/2
     *   C_2 = w_OSS - 0.5*w_PPS*f(n_r*n_s)
     *   C_3 = 0.5*w_PPS*f(n_r*n_s) - 0.5*w_OSS
     *
     * @param[out] C_L Vector of weights (resized if needed)
     */
    /**
     * @brief Number of SA configurations
     * @return 2 for REKS(2,2) (PPS, OSS), 3 for REKS(4,4) (PPS, OSS1, OSS2)
     */
    [[nodiscard]] virtual int n_sa_configs() const = 0;

    /**
     * @brief SA weight for configuration K
     * @param K Configuration index (0=PPS, 1=OSS/OSS1, 2=OSS2)
     */
    [[nodiscard]] virtual double sa_config_weight(int K) const = 0;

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
     * @brief Compute energy for a single configuration
     * @param K Configuration index (0=PPS, etc.)
     * @param E_micro Microstate energies
     * @return E_K = sum_L FACT_L * C_K_L * E_L
     */
    [[nodiscard]] double compute_energy_for_config(int K, const std::vector<double>& E_micro) const {
        std::vector<double> C_K;
        compute_config_weights(K, C_K);
        return compute_config_energy(C_K, E_micro, get_symmetry_factors());
    }

    // ========================================================================
    // State Averaging Parameters
    // ========================================================================

    /// Weight for PPS (Perfectly Paired Singlet) state
    virtual double w_PPS() const = 0;

    /// Weight for OSS (Open-Shell Singlet) state
    virtual double w_OSS() const = 0;

    /// Set state-averaging weights
    virtual void set_sa_weights(double w_pps, double w_oss) = 0;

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
    // Energy Weighting (Symmetry Factors)
    // ========================================================================

    /**
     * @brief Get symmetry factor (FACT) for microstate L
     * @param L Microstate index
     * @return Multiplier for energy contribution (1.0 or 2.0)
     *
     * Closed-shell microstates (alpha == beta) get FACT=1.0.
     * Open-shell microstates (alpha != beta) get FACT=2.0, accounting
     * for spin partners with identical energies.
     */
    [[nodiscard]] double get_symmetry_factor(int L) const {
        const auto& m = microstate(L);
        return (m.alpha == m.beta) ? 1.0 : 2.0;
    }

    /// Get symmetry factors for all microstates as a vector (convenience for compute_config_energy)
    [[nodiscard]] std::vector<double> get_symmetry_factors() const {
        std::vector<double> factors(n_microstates());
        for (int L = 0; L < n_microstates(); ++L) {
            factors[L] = get_symmetry_factor(L);
        }
        return factors;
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
        const std::vector<double>& C_L) const = 0;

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
        const std::vector<double>& C_L) const = 0;

    // ========================================================================
    // Unified Target Function Interface (for dimension-agnostic FON solver)
    // ========================================================================

    /**
     * @brief Compute target energy for FON optimization
     *
     * This is the objective function minimized by the FON solver.
     * For REKS(2,2): returns E_SA (state-averaged energy)
     * For REKS(4,4): returns E_PPS (perfectly paired singlet energy)
     *
     * @param E_micro Vector of microstate energies
     * @return Target energy value
     */
    [[nodiscard]] virtual double compute_target_energy(
        const std::vector<double>& E_micro) const = 0;

    /**
     * @brief Compute gradient of target energy w.r.t. FON variables
     *
     * For REKS(2,2): returns {dE_SA/dn_r}
     * For REKS(4,4): returns {dE_PPS/dn_a, dE_PPS/dn_b}
     *
     * @param E_micro Vector of microstate energies
     * @return Gradient vector of length n_fon_variables()
     */
    [[nodiscard]] virtual std::vector<double> compute_target_gradient(
        const std::vector<double>& E_micro) const = 0;

    /**
     * @brief Compute Hessian of target energy w.r.t. FON variables
     *
     * For REKS(2,2): returns {d2E_SA/dn_r^2}
     * For REKS(4,4): returns {H_aa, H_ab, H_ba, H_bb} (row-major)
     *
     * @param E_micro Vector of microstate energies
     * @return Hessian matrix (row-major, n_fon_variables x n_fon_variables)
     */
    [[nodiscard]] virtual std::vector<double> compute_target_hessian(
        const std::vector<double>& E_micro) const = 0;

    /**
     * @brief Post-optimization hook for auxiliary FON variables
     *
     * Called after main FON optimization completes.
     * For REKS(2,2): no-op (no auxiliary variables)
     * For REKS(4,4): optimizes OSS1/OSS2 FONs
     *
     * @param E_micro Vector of microstate energies
     */
    virtual void post_fon_optimization(const std::vector<double>& E_micro) {}

    // ========================================================================
    // FON Solver (polymorphic dispatch - replaces rex_solver() if-chain)
    // ========================================================================

    /**
     * @brief Optimize FON variables given microstate energies
     *
     * This is the main entry point for FON optimization, called from form_G().
     * Replaces the old rex_solver() with its if-dispatch by n_pairs.
     *
     * REKS22Space: 1D Newton-Raphson
     * REKS44Space: dispatch by solver_level (NR/TR/MS/Adaptive/Original)
     *
     * @param E_micro Vector of SA microstate energies
     * @param ctx Per-iteration context (SCF iteration, debug level)
     */
    virtual void solve_fon(const std::vector<double>& E_micro,
                           const FONSolverContext& ctx) = 0;

    /**
     * @brief Configure FON solver options (called once from reks_common_init)
     *
     * Default implementation stores nothing (REKS22Space has no config).
     * REKS44Space overrides to store solver_level, multi_start, etc.
     *
     * @param config Configuration read from Psi4 Options
     */
    virtual void configure_fon_solver(const FONSolverConfig& /*config*/) {}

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
     * @param Cl_scaled Scaled weight: FACT_L * C_L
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
    }

    /// Get accumulated Lagrange multipliers (indexed by get_lagrangian_pairs()).
    [[nodiscard]] const std::vector<double>& get_lagrangians() const { return lagrangians_; }

    /// Optimize inter-pair FONs and recompute W_ac/W_bd (post-SCF, 9SI).
    /// Default: no-op (REKS(2,2) has no inter-pair coupling).
    virtual void optimize_inter_pair_fons(const std::vector<double>& /*E_micro*/,
                                           int /*debug_level*/ = 0) {}

    // ========================================================================
    // Fock Coupling Weights
    // ========================================================================

    /**
     * @brief Get effective FON for active orbital
     * @param orbital_idx Active orbital index (0-based within active space)
     * @return Effective occupation for Fock coupling
     *
     * f_i = (n_i/2)*w_PPS + 0.5*w_OSS for SA-REKS
     *
     * For REKS(2,2): orbital_idx=0 -> f_r, orbital_idx=1 -> f_s
     */
    /**
     * @brief Effective FON for Fock matrix coupling
     * @param orbital_idx Active orbital index (0-based)
     * @return f_i = (n_i/2)*w_PPS + 0.5*w_OSS
     *
     * Looks up the FON from the GVB pair containing this orbital.
     */
    [[nodiscard]] double get_effective_fon(int orbital_idx) const {
        double n_i = 0.0;
        for (int p = 0; p < n_pairs(); ++p) {
            if (pair(p).p == orbital_idx) { n_i = pair(p).fon_p; break; }
            if (pair(p).q == orbital_idx) { n_i = pair(p).fon_q; break; }
        }
        return (n_i / 2.0) * w_PPS() + 0.5 * w_OSS();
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
        int n_states;                    ///< Number of states (2 or 3)
        std::vector<double> energies;    ///< Eigenvalues (state energies)
        std::vector<double> coeffs;      ///< Eigenvectors (row-major: coeffs[state*n_states + component])
        double E_PPS;                    ///< PPS diagonal element
        double E_OSS;                    ///< OSS diagonal element
        double E_DES;                    ///< DES diagonal element (3SI only)
        double H_12;                     ///< PPS-OSS coupling
        double H_23;                     ///< OSS-DES coupling (3SI only)
    };

    /**
     * @brief 3-index Delta integrals for full off-diagonal SI Hamiltonian
     *
     * These integrals are differences between microstate Fock matrices
     * evaluated at specific orbital pairs. They appear in the full formulas
     * for off-diagonal SI matrix elements (Filatov 2017, Eq. B38-B49).
     *
     * Naming convention: Delta_{pq,rs} represents the coupling integral
     * involving orbital pairs (p,q) and (r,s).
     *
     * The Delta integrals are computed from Fock matrix differences:
     *   Delta_ab,cd = 0.5 * (F^a_L[m,n] - F^b_L[m,n] + ...)
     * where F^sigma_L is the spin-sigma Fock matrix for microstate L.
     */
    struct DeltaIntegrals3 {
        // Delta_ab,* family (Eq. B38-B41)
        double ab_ac;   ///< Delta_ab,ac - requires L=18,19 (Eq. B38)
        double ab_ad;   ///< Delta_ab,ad - uses L=4,5 (Eq. B39)
        double ab_bc;   ///< Delta_ab,bc - uses L=6,7 (Eq. B40)
        double ab_bd;   ///< Delta_ab,bd - requires L=16 (Eq. B41)
        double ab_cd;   ///< Delta_ab,cd - 4-index approximation (Eq. B10)

        // Delta_ac,* family (Eq. B45-B47)
        double ac_ad;   ///< Delta_ac,ad - uses L=12,13 (Eq. B45)
        double ac_bc;   ///< Delta_ac,bc - cross-coupling (Eq. B46)
        double ac_bd;   ///< Delta_ac,bd - requires L=19 (Eq. B47)
        double ac_cd;   ///< Delta_ac,cd - uses L=12,13 (Eq. B48)

        // Delta_ad,* family (Eq. B42-B44)
        double ad_bc;   ///< Delta_ad,bc - requires L=18,19 (Eq. B43)
        double ad_bd;   ///< Delta_ad,bd - uses L=14,15 (Eq. B42)
        double ad_cd;   ///< Delta_ad,cd - uses L=9,L=4 (Eq. B44)

        // Delta_bc,* family (Eq. B49, B44)
        double bc_bd;   ///< Delta_bc,bd - uses L=8,L=6 (Eq. B49)
        double bc_cd;   ///< Delta_bc,cd - requires L=17 (Eq. B44 analog)

        // Delta_bd,cd (Eq. B50)
        double bd_cd;   ///< Delta_bd,cd - uses L=14,15 analog

        /// Zero-initialize all integrals
        DeltaIntegrals3() : ab_ac(0), ab_ad(0), ab_bc(0), ab_bd(0), ab_cd(0),
                            ac_ad(0), ac_bc(0), ac_bd(0), ac_cd(0),
                            ad_bc(0), ad_bd(0), ad_cd(0),
                            bc_bd(0), bc_cd(0), bd_cd(0) {}
    };

    /**
     * @brief Compute SI Hamiltonian and solve eigenvalue problem
     *
     * @param E_micro Microstate energies from SCF
     * @param Wrs Lagrange multiplier (off-diagonal coupling)
     * @param n_si_states Number of SI states (2 for 2SI, 3 for 3SI)
     * @return SIResult with eigenvalues and eigenvectors
     *
     * 2SI-2SA Hamiltonian:
     *   H_11 = E_PPS = sum_L C_L^{PPS} * FACT * E_L  (C_L computed with w_PPS=1, w_OSS=0)
     *   H_22 = E_OSS = 2*E_L[2] - E_L[3]
     *   H_12 = Wrs * (sqrt(n_r) - sqrt(n_s)) * sqrt(2)
     *
     * 3SI-2SA adds:
     *   H_33 = E_DES
     *   H_23 = Wrs * (sqrt(n_r) + sqrt(n_s)) * sqrt(2)
     *   H_13 = 0
     */
    [[nodiscard]] virtual SIResult compute_SI_energies(
        const std::vector<double>& E_micro,
        double Wrs,
        int n_si_states = 2) const = 0;

    // ========================================================================
    // 3SA-REKS Configuration-Specific Methods (REKS(4,4) only)
    // ========================================================================

    /// Compute energy for PPS configuration only (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_PPS(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute energy for OSS1 configuration only (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_OSS1(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute energy for OSS2 configuration only (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_OSS2(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute gradient for PPS configuration (default: returns empty for REKS(2,2))
    [[nodiscard]] virtual std::vector<double> compute_gradient_PPS(const std::vector<double>& E_micro) const {
        return {};
    }

    /// Compute gradient of OSS1 energy w.r.t. n'_a (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_gradient_OSS1(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute gradient of OSS2 energy w.r.t. n'_b (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_gradient_OSS2(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute hessian for PPS configuration (default: returns empty for REKS(2,2))
    [[nodiscard]] virtual std::vector<double> compute_hessian_PPS(const std::vector<double>& E_micro) const {
        return {};
    }

    /// Compute hessian of OSS1 energy (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_hessian_OSS1(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute hessian of OSS2 energy (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_hessian_OSS2(const std::vector<double>& E_micro) const { return 0.0; }

    /// Get/Set OSS1 FON for (a,d) pair (default: no-op for REKS(2,2))
    virtual double get_oss1_fon_a() const { return 1.0; }
    virtual void set_oss1_fon_a(double fon) {}

    /// Get/Set OSS2 FON for (b,c) pair (default: no-op for REKS(2,2))
    virtual double get_oss2_fon_b() const { return 1.0; }
    virtual void set_oss2_fon_b(double fon) {}

    // ========================================================================
    // OSS3/OSS4 FON Management (INTER-PAIR pairing: (a,c) and (b,d))
    // ========================================================================
    //
    // OSS3: (a,c) is OSS pair (fixed n_a=n_c=1), (b,d) is GVB pair (m_b+m_d=2)
    // OSS4: (b,d) is OSS pair (fixed n_b=n_d=1), (a,c) is GVB pair (m_a+m_c=2)

    /// Get/Set OSS3 FON for (b,d) pair: m_b (default: 1.0)
    virtual double get_oss3_fon_b() const { return 1.0; }
    virtual void set_oss3_fon_b(double fon) {}

    /// Get/Set OSS4 FON for (a,c) pair: m_a (default: 1.0)
    virtual double get_oss4_fon_a() const { return 1.0; }
    virtual void set_oss4_fon_a(double fon) {}

    /// Compute OSS3 configuration energy (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_OSS3(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute OSS4 configuration energy (default: returns 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_OSS4(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute gradient of OSS3 energy w.r.t. m_b (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_gradient_OSS3(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute gradient of OSS4 energy w.r.t. m_a (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_gradient_OSS4(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute hessian of OSS3 energy w.r.t. m_b (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_hessian_OSS3(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute hessian of OSS4 energy w.r.t. m_a (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_hessian_OSS4(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute DOSS configuration energy (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_DOSS(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute DSPS configuration energy (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_DSPS(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute DES1 configuration energy (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_DES1(const std::vector<double>& E_micro) const { return 0.0; }

    /// Compute DES2 configuration energy (default: 0 for REKS(2,2))
    [[nodiscard]] virtual double compute_energy_DES2(const std::vector<double>& E_micro) const { return 0.0; }

    // ========================================================================
    // Orbital Swap Management (used by FON solver)
    // ========================================================================

    /// Reset orbital swap flags before FON solving (default: no-op)
    virtual void reset_swap_flags() {}

    /// Orbital swap result for post-FON processing
    struct OrbitalSwaps {
        bool swap_a = false;  ///< Swap pair 0 orbitals (a <-> d)
        bool swap_b = false;  ///< Swap pair 1 orbitals (b <-> c)
    };

    /// Get orbital swap flags set during FON solving (default: no swaps)
    [[nodiscard]] virtual OrbitalSwaps get_orbital_swaps() const { return {}; }

    /**
     * @brief Optimize OSS3 FON (m_b) to minimize E_OSS3 at fixed orbitals
     *
     * Uses Newton-Raphson optimization with gradient and hessian.
     * This should be called POST-SCF, after 3SA-REKS converges.
     * FON constraint: m_b + m_d = 2
     *
     * @param E_micro Microstate energies from converged 3SA-REKS
     * @return Optimized m_b value (1.0 <= m_b <= 2.0)
     */
    virtual double optimize_oss3_fon(const std::vector<double>& E_micro) { return 1.0; }

    /**
     * @brief Optimize OSS4 FON (m_a) to minimize E_OSS4 at fixed orbitals
     *
     * Uses Newton-Raphson optimization with gradient and hessian.
     * This should be called POST-SCF, after 3SA-REKS converges.
     * FON constraint: m_a + m_c = 2
     *
     * @param E_micro Microstate energies from converged 3SA-REKS
     * @return Optimized m_a value (1.0 <= m_a <= 2.0)
     */
    virtual double optimize_oss4_fon(const std::vector<double>& E_micro) { return 1.0; }

    /**
     * @brief Compute 9SI-3SA Hamiltonian for REKS(4,4) (Filatov 2017, Appendix B)
     *
     * Full 9x9 State Interaction Hamiltonian for all 9 configurations:
     *   1. PPS   - Perfectly Paired Singlet
     *   2. OSS1  - (b,c) OSS, (a,d) GVB
     *   3. OSS2  - (a,d) OSS, (b,c) GVB
     *   4. OSS3  - (a,c) OSS (inter-pair), (b,d) GVB
     *   5. OSS4  - (b,d) OSS (inter-pair), (a,c) GVB
     *   6. DOSS  - Double Open-Shell Singlet
     *   7. DSPS  - Double Single-Pair Singlet
     *   8. DES1  - Doubly Excited Singlet type 1
     *   9. DES2  - Doubly Excited Singlet type 2
     *
     * @param E_micro Microstate energies from SCF
     * @param F_alpha_MO Vector of alpha Fock matrices in MO basis (one per microstate)
     * @param F_beta_MO Vector of beta Fock matrices in MO basis (one per microstate)
     * @param W_ad Lagrange multiplier for (a,d) pair coupling
     * @param W_bc Lagrange multiplier for (b,c) pair coupling
     * @param W_ac Lagrange multiplier for (a,c) inter-pair coupling
     * @param W_bd Lagrange multiplier for (b,d) inter-pair coupling
     * @param active_mo_indices Active orbital indices in MO basis [a, b, c, d]
     * @param n_si_states Number of SI states (up to 9)
     * @return SIResult with eigenvalues and eigenvectors
     */
    [[nodiscard]] virtual SIResult compute_SI_energies_44(
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& /*F_alpha_MO*/,
        const std::vector<SharedMatrix>& /*F_beta_MO*/,
        const std::vector<double>& /*lagrangians*/,
        const std::vector<int>& /*active_mo_indices*/,
        int n_si_states = 9) const {
        // Default: return placeholder (REKS(2,2) doesn't use this)
        SIResult result;
        result.n_states = n_si_states;
        result.energies.resize(n_si_states, 0.0);
        result.coeffs.resize(n_si_states * n_si_states, 0.0);
        return result;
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

    /// Create REKS(2,2) active space
    static std::unique_ptr<REKSActiveSpace> create_2_2(double w_pps = 0.5, double w_oss = 0.5);

    /// Create REKS(4,4) active space (future implementation)
    static std::unique_ptr<REKSActiveSpace> create_4_4(double w_pps = 1.0/3.0);

protected:
    /// Accumulated Lagrange multipliers (set by fock_sa_to_macro, read by SI code).
    /// Indexed by get_lagrangian_pairs(): [0]=W_ad/W_rs, [1]=W_bc, [2]=W_ac, [3]=W_bd
    std::vector<double> lagrangians_;

private:
    /// Cached SA JK index map: pattern -> JK batch index (-1 if not in SA batch)
    mutable std::vector<int> sa_jk_map_;
    mutable bool sa_jk_map_initialized_ = false;
};

// ============================================================================
// REKS(2,2) Implementation
// ============================================================================

/**
 * @class REKS22Space
 * @brief REKS(2,2) active space: 2 electrons in 2 orbitals
 *
 * Single GVB pair (r, s) with FON constraint: n_r + n_s = 2.
 * 4 unique microstates (using spin symmetry).
 *
 * Microstate structure:
 *   L=0: r doubly occupied      alpha={1,0}, beta={1,0}
 *   L=1: s doubly occupied      alpha={0,1}, beta={0,1}
 *   L=2: r-alpha, s-beta        alpha={1,0}, beta={0,1}
 *   L=3: triplet-like           alpha={1,1}, beta={0,0}
 */
class REKS22Space final : public REKSActiveSpace {
public:
    /**
     * @brief Construct REKS(2,2) active space
     * @param w_pps Weight for PPS state (default: 0.5)
     * @param w_oss Weight for OSS state (default: 0.5)
     */
    explicit REKS22Space(double w_pps = 0.5, double w_oss = 0.5);

    // ========================================================================
    // REKSActiveSpace Interface Implementation
    // ========================================================================

    int n_electrons() const override { return 2; }
    int n_orbitals() const override { return 2; }
    int n_pairs() const override { return 1; }
    int n_microstates() const override { return 4; }

    const GVBPair& pair(int i) const override { return pair_; }
    void set_pair_fon(int i, double fon_p) override { pair_.set_fon(fon_p); }

    const Microstate& microstate(int L) const override { return microstates_[L]; }

    [[nodiscard]] int n_sa_configs() const override { return 2; }  // PPS, OSS
    [[nodiscard]] double sa_config_weight(int K) const override {
        return (K == 0) ? w_pps_ : w_oss_;
    }
    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;

    double w_PPS() const override { return w_pps_; }
    double w_OSS() const override { return w_oss_; }
    void set_sa_weights(double w_pps, double w_oss) override {
        w_pps_ = w_pps;
        w_oss_ = w_oss;
    }

    int alpha_occ(int L, int orbital) const override {
        return microstates_[L].alpha[orbital];
    }
    int beta_occ(int L, int orbital) const override {
        return microstates_[L].beta[orbital];
    }

    // ========================================================================
    // Interface Methods Implementation
    // ========================================================================

    [[nodiscard]] std::vector<int> get_active_mo_indices(int Ncore) const override {
        return {Ncore, Ncore + 1};
    }

    [[nodiscard]] std::vector<int> get_base_density_patterns() const override {
        // 4 patterns: 0b00=0 (none), 0b01=1 (s only), 0b10=2 (r only), 0b11=3 (r and s)
        return {0, 1, 2, 3};
    }

    [[nodiscard]] int n_base_densities() const override { return 4; }  // 2^2

    [[nodiscard]] const std::vector<LagrangianPair>& get_lagrangian_pairs() const override {
        static const std::vector<LagrangianPair> pairs = {{0, 1}};  // W_rs: orbital r -> orbital s
        return pairs;
    }

    [[nodiscard]] int n_fon_variables() const override { return 1; }

    [[nodiscard]] std::vector<double> get_fon_vector() const override {
        return {pair_.fon_p};
    }

    void set_fon_vector(const std::vector<double>& fons) override {
        if (!fons.empty()) {
            pair_.set_fon(fons[0]);
        }
    }

    [[nodiscard]] std::vector<double> compute_energy_gradient(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const override;

    [[nodiscard]] std::vector<double> compute_energy_hessian(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const override;

    // ========================================================================
    // Unified Target Function Interface (REKS(2,2): target = E_SA)
    // ========================================================================

    [[nodiscard]] double compute_target_energy(
        const std::vector<double>& E_micro) const override;

    [[nodiscard]] std::vector<double> compute_target_gradient(
        const std::vector<double>& E_micro) const override;

    [[nodiscard]] std::vector<double> compute_target_hessian(
        const std::vector<double>& E_micro) const override;

    // post_fon_optimization() uses default (no-op) for REKS(2,2)

    void solve_fon(const std::vector<double>& E_micro,
                   const FONSolverContext& ctx) override;

    void configure_fon_solver(const FONSolverConfig& config) override;

    [[nodiscard]] SIResult compute_SI_energies(
        const std::vector<double>& E_micro,
        double Wrs,
        int n_si_states = 2) const override;

    // Diagonal configuration energies (used by REKS getters)
    [[nodiscard]] double compute_energy_PPS(const std::vector<double>& E_micro) const override;
    [[nodiscard]] double compute_energy_OSS1(const std::vector<double>& E_micro) const override;
    [[nodiscard]] double compute_energy_OSS2(const std::vector<double>& E_micro) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    // ========================================================================
    // REKS(2,2) Specific Accessors
    // ========================================================================

    /// Get FON for orbital r (same as pair_.fon_p)
    double n_r() const { return pair_.fon_p; }

    /// Get FON for orbital s (same as pair_.fon_q)
    double n_s() const { return pair_.fon_q; }

    /// Set FON for orbital r (n_s is automatically 2 - n_r)
    void set_n_r(double n) { pair_.set_fon(n); }

    /// Get f_interp(n_r * n_s)
    double f_value() const { return f_interp(pair_.fon_p * pair_.fon_q); }

private:
    GVBPair pair_{0, 1, 1.0};           ///< Single GVB pair (r=0, s=1)
    double w_pps_;                       ///< SA weight for PPS
    double w_oss_;                       ///< SA weight for OSS
    std::array<Microstate, 4> microstates_;  ///< 4 unique microstates

    // --- FON solver config (set via configure_fon_solver) ---
    int freeze_iters_ = 0;               ///< Phase 1 frozen iterations
    double max_delta_ = 2.0;             ///< Max FON change per SCF iteration

    // --- FON solver state ---
    double prev_n_r_ = 1.0;             ///< Previous FON for step limiting

    /// Initialize microstate occupation patterns
    void init_microstates();
};

// ============================================================================
// REKS(4,4) Implementation (placeholder for future)
// ============================================================================

/**
 * @class REKS44Space
 * @brief REKS(4,4) active space: 4 electrons in 4 orbitals (future)
 *
 * Two GVB pairs: (a, d) and (b, c)
 * Constraints: n_a + n_d = 2, n_b + n_c = 2
 *
 * Based on: Filatov et al. J. Chem. Phys. 147, 064104 (2017)
 */
class REKS44Space final : public REKSActiveSpace {
    // Temporary: forwarding bridges in REKS need access during Phase 1 migration.
    // Remove when old REKS FON methods are deleted (Task 8).
    friend class psi::scf::REKS;

public:
    explicit REKS44Space(double w_pps = 1.0/3.0);

    int n_electrons() const override { return 4; }
    int n_orbitals() const override { return 4; }
    int n_pairs() const override { return 2; }
    int n_microstates() const override;
    int n_sa_microstates() const override { return 10; }

    const GVBPair& pair(int i) const override { return pairs_[i]; }
    void set_pair_fon(int i, double fon_p) override { pairs_[i].set_fon(fon_p); }

    const Microstate& microstate(int L) const override { return microstates_[L]; }

    [[nodiscard]] int n_sa_configs() const override { return 3; }  // PPS, OSS1, OSS2
    [[nodiscard]] double sa_config_weight(int K) const override {
        return (K == 0) ? w_pps_ : (1.0 - w_pps_) / 2.0;
    }
    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;

    double w_PPS() const override { return w_pps_; }
    double w_OSS() const override { return (1.0 - w_pps_) / 2.0; }
    void set_sa_weights(double w_pps, double w_oss) override { w_pps_ = w_pps; }

    // ========================================================================
    // OSS1/OSS2 FON Management (separate FONs for each configuration)
    // ========================================================================

    /// Get OSS1 FON for (a,d) pair (n'_a)
    double get_oss1_fon_a() const override { return oss1_fon_a_; }

    /// Set OSS1 FON for (a,d) pair (n'_a)
    void set_oss1_fon_a(double fon) override { oss1_fon_a_ = fon; oss1_fon_d_ = 2.0 - fon; }

    /// Get OSS2 FON for (b,c) pair (n'_b)
    double get_oss2_fon_b() const override { return oss2_fon_b_; }

    /// Set OSS2 FON for (b,c) pair (n'_b)
    void set_oss2_fon_b(double fon) override { oss2_fon_b_ = fon; oss2_fon_c_ = 2.0 - fon; }

    // ========================================================================
    // OSS3/OSS4 FON Management (INTER-PAIR pairing: (a,c) and (b,d))
    // ========================================================================

    /// Get OSS3 FON for (b,d) pair (m_b)
    double get_oss3_fon_b() const override { return oss3_fon_b_; }

    /// Set OSS3 FON for (b,d) pair (m_b)
    void set_oss3_fon_b(double fon) override { oss3_fon_b_ = fon; oss3_fon_d_ = 2.0 - fon; }

    /// Get OSS4 FON for (a,c) pair (m_a)
    double get_oss4_fon_a() const override { return oss4_fon_a_; }

    /// Set OSS4 FON for (a,c) pair (m_a)
    void set_oss4_fon_a(double fon) override { oss4_fon_a_ = fon; oss4_fon_c_ = 2.0 - fon; }

    int alpha_occ(int L, int orbital) const override {
        return microstates_[L].alpha[orbital];
    }
    int beta_occ(int L, int orbital) const override {
        return microstates_[L].beta[orbital];
    }

    // ========================================================================
    // Interface Methods Implementation
    // ========================================================================

    [[nodiscard]] std::vector<int> get_active_mo_indices(int Ncore) const override {
        return {Ncore, Ncore + 1, Ncore + 2, Ncore + 3};
    }

    [[nodiscard]] std::vector<int> get_base_density_patterns() const override {
        // 16 patterns: 0b0000=0 to 0b1111=15
        std::vector<int> patterns;
        patterns.reserve(16);
        for (int p = 0; p < 16; ++p) {
            patterns.push_back(p);
        }
        return patterns;
    }

    [[nodiscard]] int n_base_densities() const override { return 16; }  // 2^4

    [[nodiscard]] const std::vector<LagrangianPair>& get_lagrangian_pairs() const override {
        // [0]=W_ad (a->d), [1]=W_bc (b->c), [2]=W_ac (a->c), [3]=W_bd (b->d)
        static const std::vector<LagrangianPair> pairs = {{0, 3}, {1, 2}, {0, 2}, {1, 3}};
        return pairs;
    }

    [[nodiscard]] int n_fon_variables() const override { return 2; }

    [[nodiscard]] std::vector<double> get_fon_vector() const override {
        return {pairs_[0].fon_p, pairs_[1].fon_p};
    }

    void set_fon_vector(const std::vector<double>& fons) override {
        if (fons.size() >= 2) {
            pairs_[0].set_fon(fons[0]);
            pairs_[1].set_fon(fons[1]);
        }
    }

    [[nodiscard]] std::vector<double> compute_energy_gradient(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const override;

    [[nodiscard]] std::vector<double> compute_energy_hessian(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const override;

    // ========================================================================
    // Unified Target Function Interface (REKS(4,4): target = E_PPS)
    // ========================================================================

    [[nodiscard]] double compute_target_energy(
        const std::vector<double>& E_micro) const override;

    [[nodiscard]] std::vector<double> compute_target_gradient(
        const std::vector<double>& E_micro) const override;

    [[nodiscard]] std::vector<double> compute_target_hessian(
        const std::vector<double>& E_micro) const override;

    /// Post-optimization: optimizes OSS1/OSS2 auxiliary FONs
    void post_fon_optimization(const std::vector<double>& E_micro) override;

    void solve_fon(const std::vector<double>& E_micro,
                   const FONSolverContext& ctx) override;

    void configure_fon_solver(const FONSolverConfig& config) override;

    void reset_lagrangians() override {
        lagrangians_.assign(get_lagrangian_pairs().size(), 0.0);
        inter_pair_fons_optimized_ = false;
    }

    void optimize_inter_pair_fons(const std::vector<double>& E_micro,
                                   int debug_level = 0) override;

    [[nodiscard]] SIResult compute_SI_energies(
        const std::vector<double>& E_micro,
        double Wrs,
        int n_si_states = 2) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    /// Compute 9SI-3SA state energies for REKS(4,4) (Filatov 2017, Appendix B)
    /// Full 9x9 Hamiltonian with Delta integrals and all 4 Lagrangians
    [[nodiscard]] SIResult compute_SI_energies_44(
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        int n_si_states = 9) const override;

    /**
     * @brief Compute 3-index Delta integrals from microstate Fock matrices
     *
     * Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Eq. B38-B49
     *
     * @param F_alpha_MO Vector of alpha Fock matrices in MO basis (SharedMatrix)
     * @param F_beta_MO Vector of beta Fock matrices in MO basis (SharedMatrix)
     * @param active_mo_indices Active orbital indices in MO basis [a, b, c, d]
     * @return DeltaIntegrals3 structure with all computed integrals
     */
    [[nodiscard]] DeltaIntegrals3 compute_delta_integrals_3(
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<int>& active_mo_indices) const;

    // ========================================================================
    // Additional Configuration Energy Accessors (public for Python bindings)
    // ========================================================================

    /**
     * @brief Compute DOSS configuration energy
     * E_DOSS = sum_L FACT_L * C_DOSS_L * E_sa_L
     * No FON optimization (all fixed at 1)
     */
    [[nodiscard]] double compute_energy_DOSS(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute DSPS configuration energy
     * E_DSPS = sum_L FACT_L * C_DSPS_L * E_sa_L
     * No FON optimization (all fixed at 1)
     */
    [[nodiscard]] double compute_energy_DSPS(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute OSS3 configuration energy (INTER-PAIR pairing)
     * E_OSS3 = sum_L FACT_L * C_OSS3_L * E_sa_L
     * (a,c) OSS pair (fixed), (b,d) GVB pair (optimized)
     */
    [[nodiscard]] double compute_energy_OSS3(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute OSS4 configuration energy (INTER-PAIR pairing)
     * E_OSS4 = sum_L FACT_L * C_OSS4_L * E_sa_L
     * (b,d) OSS pair (fixed), (a,c) GVB pair (optimized)
     */
    [[nodiscard]] double compute_energy_OSS4(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute gradient of OSS3 energy w.r.t. m_b
     * @return scalar dE_OSS3/dm_b
     */
    [[nodiscard]] double compute_gradient_OSS3(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute gradient of OSS4 energy w.r.t. m_a
     * @return scalar dE_OSS4/dm_a
     */
    [[nodiscard]] double compute_gradient_OSS4(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute hessian of OSS3 energy w.r.t. m_b
     * @return scalar d^2E_OSS3/d(m_b)^2
     */
    [[nodiscard]] double compute_hessian_OSS3(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute hessian of OSS4 energy w.r.t. m_a
     * @return scalar d^2E_OSS4/d(m_a)^2
     */
    [[nodiscard]] double compute_hessian_OSS4(const std::vector<double>& E_micro) const override;

    /**
     * @brief Optimize OSS3 FON (m_b) to minimize E_OSS3 at fixed orbitals
     *
     * Uses Newton-Raphson optimization with gradient and hessian.
     * Called POST-SCF after 3SA-REKS converges.
     * Applies FON constraint: 1.0 <= m_b <= 2.0 (with m_d = 2 - m_b)
     *
     * @param E_micro Microstate energies from converged 3SA-REKS
     * @return Optimized m_b value
     */
    double optimize_oss3_fon(const std::vector<double>& E_micro) override;

    /**
     * @brief Optimize OSS4 FON (m_a) to minimize E_OSS4 at fixed orbitals
     *
     * Uses Newton-Raphson optimization with gradient and hessian.
     * Called POST-SCF after 3SA-REKS converges.
     * Applies FON constraint: 1.0 <= m_a <= 2.0 (with m_c = 2 - m_a)
     *
     * @param E_micro Microstate energies from converged 3SA-REKS
     * @return Optimized m_a value
     */
    double optimize_oss4_fon(const std::vector<double>& E_micro) override;

    /**
     * @brief Compute DES1 (Doubly Excited Singlet type 1) configuration energy
     * E_DES1 = sum_L FACT_L * C_DES1_L * E_sa_L
     * Standard (a,d)/(b,c) pairing, doubly excited: n_a=n_b=0, n_c=n_d=2
     * From Filatov 2017 Appendix A, Eq. A7
     */
    [[nodiscard]] double compute_energy_DES1(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute DES2 (Doubly Excited Singlet type 2) configuration energy
     * E_DES2 = sum_L FACT_L * C_DES2_L * E_sa_L
     * Inter-pair (a,c)/(b,d) pairing, doubly excited: n_a=n_d=0, n_b=n_c=2
     * From Filatov 2017 Appendix A, Eq. A8
     */
    [[nodiscard]] double compute_energy_DES2(const std::vector<double>& E_micro) const override;

    // ========================================================================
    // Public accessors for 9SI Lagrangian computation
    // ========================================================================

    /**
     * @brief Get OSS3 configuration weights for 9SI Lagrangian computation
     * @param C_L Output vector of weights (resized to 28 elements)
     */
    void get_weights_OSS3(std::vector<double>& C_L) const { compute_weights_OSS3(C_L); }

    /**
     * @brief Get OSS4 configuration weights for 9SI Lagrangian computation
     * @param C_L Output vector of weights (resized to 28 elements)
     */
    void get_weights_OSS4(std::vector<double>& C_L) const { compute_weights_OSS4(C_L); }

private:
    std::array<GVBPair, 2> pairs_;       ///< Two GVB pairs: (a,d) and (b,c)
    double w_pps_;
    std::vector<Microstate> microstates_;

    // OSS1 FONs: n'_a and n'_d for (a,d) pair; (b,c) fixed at (1,1)
    double oss1_fon_a_{2.0};  ///< n'_a for OSS1 (start at closed-shell limit)
    double oss1_fon_d_{0.0};  ///< n'_d for OSS1 (= 2 - n'_a)

    // OSS2 FONs: (a,d) fixed at (1,1); n'_b and n'_c for (b,c) pair
    double oss2_fon_b_{2.0};  ///< n'_b for OSS2 (start at closed-shell limit)
    double oss2_fon_c_{0.0};  ///< n'_c for OSS2 (= 2 - n'_b)

    // OSS3 FONs: (a,c) fixed at (1,1); m_b and m_d for INTER-PAIR (b,d)
    double oss3_fon_b_{2.0};  ///< m_b for OSS3 (start at closed-shell limit)
    double oss3_fon_d_{0.0};  ///< m_d for OSS3 (= 2 - m_b)

    // OSS4 FONs: (b,d) fixed at (1,1); m_a and m_c for INTER-PAIR (a,c)
    double oss4_fon_a_{2.0};  ///< m_a for OSS4 (start at closed-shell limit)
    double oss4_fon_c_{0.0};  ///< m_c for OSS4 (= 2 - m_a)

    void init_microstates();

    // ========================================================================
    // FON Solver Configuration (set via configure_fon_solver)
    // ========================================================================

    int solver_level_ = 2;              ///< 0=Original, 1=NR, 2=TR, 3=TR+MS, 4=Adaptive
    bool use_trust_region_ = false;     ///< Derived: solver_level >= 2
    bool multi_start_ = false;          ///< Enable multi-start optimization
    bool line_search_ = true;           ///< Enable golden-ratio line search
    double shake_threshold_ = 1e-6;     ///< Reset FON if within this of 1.0
    double coupling_threshold_ = 0.0;   ///< Fix FON at boundary if coupling below this
    double initial_na_ = -1.0;          ///< Initial n_a (-1.0 = use HAM-DIAG)
    double initial_nb_ = -1.0;          ///< Initial n_b (-1.0 = use HAM-DIAG)
    std::string branch_criterion_ = "AUTO";  ///< "ENERGY", "DIABATIC", or "AUTO"
    double energy_tolerance_ = 0.01;    ///< Energy tolerance for AUTO branch (Ha)
    bool report_all_solutions_ = false; ///< Report all multi-start solutions (debug)
    bool enforce_symmetry_ = false;     ///< Enforce n_a = n_b symmetry
    int freeze_iters_ = 0;              ///< Freeze FON for this many initial SCF iterations
    double max_delta_ = 2.0;            ///< Max FON change per SCF iteration

    // ========================================================================
    // Post-SCF State
    // ========================================================================

    bool inter_pair_fons_optimized_ = false;  ///< Flag: OSS3/OSS4 FON optimization done

    // ========================================================================
    // FON Solver State (persistent across SCF iterations)
    // ========================================================================

    double prev_n_a_ = 1.0;             ///< Previous n_a
    double prev_n_b_ = 1.0;             ///< Previous n_b
    double prev_prev_n_a_ = 1.0;        ///< n_a from 2 iterations ago
    double prev_prev_n_b_ = 1.0;        ///< n_b from 2 iterations ago

    double prev_pre_swap_n_a_ = 1.0;    ///< Pre-swap n_a from previous iteration
    double prev_pre_swap_n_b_ = 1.0;    ///< Pre-swap n_b from previous iteration
    double prev_prev_pre_swap_n_a_ = 1.0;  ///< Pre-swap n_a from 2 iterations ago
    double prev_prev_pre_swap_n_b_ = 1.0;  ///< Pre-swap n_b from 2 iterations ago

    double prev_fon_change_ = 1.0;      ///< FON change from previous iteration
    bool fon_phase_transition_ = false;  ///< Reset DIIS at phase transition
    int fon_oscillation_count_ = 0;      ///< Consecutive oscillation counter
    bool fon_oscillation_frozen_ = false;///< FONs frozen due to oscillation
    bool fon_initialized_44_ = false;    ///< FONs initialized from HAM-DIAG
    double trust_radius_44_ = reks::constants::TR_DELTA_INIT;  ///< Trust region radius
    double det_H_prev_ = 1.0;           ///< Previous Hessian determinant
    bool is_symmetric_fon_ = true;       ///< FON symmetry (n_a = n_b) detected

    // ========================================================================
    // FON Solver Leaf Functions (migrated from REKS)
    // ========================================================================

    /// 4x4 CI Hamiltonian diagonalization -> FON estimate (n_a, n_b)
    std::pair<double, double> fon_hamiltonian_diag_44(
        const std::vector<double>& E_micro, int debug_level) const;

    /// Simple 2D Newton-Raphson optimization from a single starting point
    /// Returns (optimized_na, optimized_nb, E_PPS)
    std::tuple<double, double, double> optimize_fon_44_newton(
        double start_na, double start_nb, const std::vector<double>& E_micro);

    /// Solve boundary-constrained step via secular equation (pure math)
    std::vector<double> solve_boundary_constrained_2d(
        double g1, double g2, double lam1, double lam2,
        const std::vector<double>& v1, const std::vector<double>& v2, double Delta) const;

    /// Solve Trust-Region subproblem for 2D case
    std::vector<double> solve_trust_region_subproblem_2d(
        const std::vector<double>& g, const std::vector<std::vector<double>>& H, double Delta) const;

    /// Detect FON optimization phase from Hessian analysis
    FONPhase detect_fon_phase(const std::vector<double>& grad, const std::vector<double>& hess);

    /// Select best solution from multi-start results
    FONSolution select_solution(
        const std::vector<FONSolution>& solutions,
        double prev_na, double prev_nb,
        const std::string& criterion, double energy_tol, int debug_level) const;

    // ========================================================================
    // FON Solver Strategy Functions (migrated from REKS)
    // ========================================================================

    /// Swap flags: set by strategy functions when FON swap (n -> 2-n) occurs.
    /// The REKS bridge reads these to perform Ca_ column swaps.
    bool needs_orbital_swap_a_ = false;
    bool needs_orbital_swap_b_ = false;

    void reset_swap_flags() override {
        needs_orbital_swap_a_ = false;
        needs_orbital_swap_b_ = false;
    }

    [[nodiscard]] OrbitalSwaps get_orbital_swaps() const override {
        return {needs_orbital_swap_a_, needs_orbital_swap_b_};
    }

    /// Initialize FON from 4x4 CI Hamiltonian diagonalization
    void initialize_fon_from_hamiltonian_44(const std::vector<double>& E_micro, int debug_level);

    /// Optimize FON from single starting point using Trust-Region
    FONSolution optimize_from_start_44(const FONStartPoint& start, int start_id,
                                        const std::vector<double>& E_micro);

    /// FON_SOLVER=0: HAM-DIAG + EMA damping (Filatov's original algorithm)
    void rex_solver_44_original(const std::vector<double>& E_micro, const FONSolverContext& ctx);

    /// FON_SOLVER=2: Trust-Region optimization
    void trust_region_fon_optimizer_44(const std::vector<double>& E_micro, const FONSolverContext& ctx);

    /// FON_SOLVER=3: Trust-Region + Adaptive Multi-Start
    void trust_region_fon_optimizer_44_adaptive(const std::vector<double>& E_micro, const FONSolverContext& ctx);

    /// FON_SOLVER=4: Adaptive solver with coupling-based direction
    void adaptive_fon_solver_44(const std::vector<double>& E_micro, const FONSolverContext& ctx);

    /// FON_SOLVER=1: Newton-Raphson with multi-start and oscillation detection
    void rex_solver_44(const std::vector<double>& E_micro, const FONSolverContext& ctx);

    /// Multi-start FON optimization (helper for FON_SOLVER=1)
    void rex_solver_44_multi_start(const std::vector<double>& E_micro, const FONSolverContext& ctx);

    // ========================================================================
    // SA-REKS(4,4) Configuration Weight Computation
    // ========================================================================

    /**
     * @brief Compute PPS (Perfectly Paired Singlet) weights
     * Uses current FONs (n_a, n_b, n_c, n_d)
     */
    void compute_weights_PPS(std::vector<double>& C_L) const;

    /**
     * @brief Compute OSS1 weights (single excitation in (b,c) pair)
     * Uses n_a, n_d from pair (a,d); fixes n_b=n_c=1 for pair (b,c)
     * From Filatov 2017 Appendix A, Eq. A1
     */
    void compute_weights_OSS1(std::vector<double>& C_L) const;

    /**
     * @brief Compute OSS2 weights (single excitation in (a,d) pair)
     * Uses n_b, n_c from pair (b,c); fixes n_a=n_d=1 for pair (a,d)
     * From Filatov 2017 Appendix A, Eq. A2
     */
    void compute_weights_OSS2(std::vector<double>& C_L) const;

    /**
     * @brief Compute DOSS (Double Open-Shell Singlet) weights
     * Both pairs in OSS configuration: n'_a=n'_d=n'_b=n'_c=1 (fixed)
     * From Filatov 2017 Appendix A, Eq. A5
     * Uses microstates L=8-11 (b,c coupling) and L=16-17 (Ms=+/-1)
     */
    void compute_weights_DOSS(std::vector<double>& C_L) const;

    /**
     * @brief Compute DSPS (Double Single-Pair Singlet) weights
     * Both pairs in DSPS configuration: n'_a=n'_d=n'_b=n'_c=1 (fixed)
     * From Filatov 2017 Appendix A, Eq. A6
     * Uses microstates L=8-11 (b,c coupling) and L=18-19 (Ms=+/-2)
     */
    void compute_weights_DSPS(std::vector<double>& C_L) const;

    /**
     * @brief Compute OSS3 weights (INTER-PAIR: (a,c) OSS, (b,d) GVB)
     * (a,c) OSS pair (fixed n_a=n_c=1), (b,d) GVB pair with m_b+m_d=2
     * Uses microstates L=0-3, L=20-27
     * From Filatov 2017 Appendix A, Eq. A3
     */
    void compute_weights_OSS3(std::vector<double>& C_L) const;

    /**
     * @brief Compute OSS4 weights (INTER-PAIR: (b,d) OSS, (a,c) GVB)
     * (b,d) OSS pair (fixed n_b=n_d=1), (a,c) GVB pair with m_a+m_c=2
     * Uses microstates L=0-3, L=20-27
     * From Filatov 2017 Appendix A, Eq. A4
     */
    void compute_weights_OSS4(std::vector<double>& C_L) const;

    /**
     * @brief Compute DES1 (Doubly Excited Singlet type 1) weights
     * Standard (a,d)/(b,c) pairing with doubly excited character
     * Uses SAME FON values as PPS but with modified weight formulas
     * From Filatov 2017 Appendix A, Eq. A7
     */
    void compute_weights_DES1(std::vector<double>& C_L) const;

    /**
     * @brief Compute DES2 (Doubly Excited Singlet type 2) weights
     * Standard (a,d)/(b,c) pairing with doubly excited character
     * Uses SAME FON values as PPS but with modified weight formulas
     * From Filatov 2017 Appendix A, Eq. A8
     */
    void compute_weights_DES2(std::vector<double>& C_L) const;

    /**
     * @brief Compute PPS weight derivatives
     */
    void compute_weight_derivs_PPS(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx) const;

    /**
     * @brief Compute OSS1 weight derivatives (only w.r.t. n_a)
     */
    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx) const;

    /**
     * @brief Compute OSS2 weight derivatives (only w.r.t. n_b)
     */
    void compute_weight_derivs_OSS2(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2,
        int pair_idx) const;

    // ========================================================================
    // Separate Configuration Energy and Gradient Functions (override base class)
    // For 3SA-REKS, each configuration optimizes its own FONs independently
    // ========================================================================

    /**
     * @brief Compute PPS configuration energy
     * E_PPS = sum_L FACT_L * C_PPS_L * E_sa_L
     */
    [[nodiscard]] double compute_energy_PPS(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute OSS1 configuration energy
     * E_OSS1 = sum_L FACT_L * C_OSS1_L * E_sa_L
     */
    [[nodiscard]] double compute_energy_OSS1(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute OSS2 configuration energy
     * E_OSS2 = sum_L FACT_L * C_OSS2_L * E_sa_L
     */
    [[nodiscard]] double compute_energy_OSS2(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute gradient of PPS energy w.r.t. (n_a, n_b)
     * @return 2-element vector [dE_PPS/dn_a, dE_PPS/dn_b]
     */
    [[nodiscard]] std::vector<double> compute_gradient_PPS(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute gradient of OSS1 energy w.r.t. n'_a
     * @return scalar dE_OSS1/dn'_a
     */
    [[nodiscard]] double compute_gradient_OSS1(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute gradient of OSS2 energy w.r.t. n'_b
     * @return scalar dE_OSS2/dn'_b
     */
    [[nodiscard]] double compute_gradient_OSS2(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute hessian of PPS energy w.r.t. (n_a, n_b)
     * @return 4-element vector [H_aa, H_ab, H_ba, H_bb]
     */
    [[nodiscard]] std::vector<double> compute_hessian_PPS(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute hessian of OSS1 energy w.r.t. n'_a
     * @return scalar d^2E_OSS1/d(n'_a)^2
     */
    [[nodiscard]] double compute_hessian_OSS1(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute hessian of OSS2 energy w.r.t. n'_b
     * @return scalar d^2E_OSS2/d(n'_b)^2
     */
    [[nodiscard]] double compute_hessian_OSS2(const std::vector<double>& E_micro) const override;

    /**
     * @brief Compute OSS1 weight derivatives w.r.t. n'_a
     * Used internally by compute_gradient_OSS1 and compute_hessian_OSS1
     */
    void compute_weight_derivs_OSS1_oss_fon(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2) const;

    /**
     * @brief Compute OSS2 weight derivatives w.r.t. n'_b
     * Used internally by compute_gradient_OSS2 and compute_hessian_OSS2
     */
    void compute_weight_derivs_OSS2_oss_fon(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2) const;

    /**
     * @brief Compute OSS3 weight derivatives w.r.t. m_b
     * Used internally by compute_gradient_OSS3 and compute_hessian_OSS3
     */
    void compute_weight_derivs_OSS3_oss_fon(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2) const;

    /**
     * @brief Compute OSS4 weight derivatives w.r.t. m_a
     * Used internally by compute_gradient_OSS4 and compute_hessian_OSS4
     */
    void compute_weight_derivs_OSS4_oss_fon(
        std::vector<double>& dC_dfon,
        std::vector<double>& d2C_dfon2) const;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_ACTIVE_SPACE_H
