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
 * - n-geminal / GVB-unit structure and FON management
 * - Microstate occupation patterns
 * - Weight computation (the key abstraction for different REKS variants)
 *
 * Concrete implementations (via REKSGeneratedSpace intermediate):
 * - REKS22_Scheme0_Spin0_2SA + 2SI/3SI: REKS(2,2) - 2 electrons in 2 orbitals (modular SA+SI)
 * - REKS33_Scheme0_Spin1_2_2SA_3SI: REKS(3,3) - 3 electrons in 3 orbitals, doublet (S=1/2)
 * - REKS44_Scheme0_Spin0_3SA_9SI: REKS(4,4) - 4 electrons in 4 orbitals
 */

#include "reks_math.h"
#include "reks_convergence.h"
#include "reks_fon_solver.h"
#include <array>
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
    // Geminal storage (n_geminals_ for n-FONs of Psi_0, m_geminals_ for m-FONs
    // of Psi_1 configurations). Each geminal owns (orbitals[0], orbitals[1])
    // plus fon_p / fon_q = 2 - fon_p.
    // ========================================================================

    struct Geminal {
        int scheme;
        std::array<int, 2> orbitals;
        double fon_p;
        double fon_q;
        void set(double n_p) { fon_p = n_p; fon_q = 2.0 - n_p; }
    };

    int n_n_geminals() const { return static_cast<int>(n_geminals_.size()); }
    int n_m_geminals() const { return static_cast<int>(m_geminals_.size()); }
    const Geminal& n_geminal(int g) const { return n_geminals_[g]; }
    const Geminal& m_geminal(int g) const { return m_geminals_[g]; }
    void set_n_fon(int g, double v) { n_geminals_[g].set(v); }
    void set_m_fon(int g, double v) { m_geminals_[g].set(v); }

    // ========================================================================
    // GVB Unit Access (generalized pair groups)
    // ========================================================================

    /// Number of GVB units (one per active-orbital grouping).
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
    // Microstate Access
    // ========================================================================

    /// Get microstate by index (0-based)
    virtual const Microstate& microstate(int L) const = 0;

    /// Orbital labels for active space (e.g. {"a","b"} for REKS(2,2))
    virtual std::vector<std::string> get_orbital_labels() const {
        std::vector<std::string> labels(n_orbitals());
        for (int i = 0; i < n_orbitals(); ++i) labels[i] = std::string(1, 'a' + i);
        return labels;
    }

    /// Format microstate L as determinant string, e.g. "|a,a_|"
    std::string microstate_label(int L) const {
        const auto& ms = microstate(L);
        if (!ms.label.empty()) return ms.label;
        // Fallback: compute dynamically (for microstates without stored label)
        auto labels = get_orbital_labels();
        std::string s = "|";
        bool first = true;
        for (int i = 0; i < n_orbitals(); ++i) {
            if (ms.alpha[i]) {
                if (!first) s += ",";
                s += labels[i];
                first = false;
            }
        }
        for (int i = 0; i < n_orbitals(); ++i) {
            if (ms.beta[i]) {
                if (!first) s += ",";
                s += labels[i] + "_";
                first = false;
            }
        }
        s += "|";
        return s;
    }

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
     * @param K Configuration index (0=PPS, 1=OSS/OSS1, 2=OSS2, ..., n_configs-1=HS if present)
     *
     * If sa_weights_ is non-empty (user override via REKS_SA_WEIGHTS), returns
     * sa_weights_[K] directly. Otherwise falls back to default formula using w_pps_:
     * w_pps for K=0, (1-w_pps)/n_non_pps for K>0, where
     * n_non_pps = n_sa_configs-1 + (has_hs ? 1 : 0).
     *
     * NOTE: Derived overrides MUST respect sa_weights_ to keep the override
     * path functional.
     */
    [[nodiscard]] virtual double sa_config_weight(int K) const {
        if (!sa_weights_.empty()) return sa_weights_[K];
        int n_non_pps = n_sa_configs() - 1 + (has_hs() ? 1 : 0);
        return (K == 0) ? w_pps_ : (1.0 - w_pps_) / n_non_pps;
    }

    /// Whether this space includes a High-Spin (HS) configuration.
    /// HS is an all-alpha determinant added to SA averaging but excluded from SI.
    [[nodiscard]] virtual bool has_hs() const { return false; }

    /// Switch case index for the HS configuration weight function.
    [[nodiscard]] virtual int hs_config_index() const { return -1; }

    /// SA weight for the HS configuration.
    /// If sa_weights_ is non-empty, returns sa_weights_[hs_config_index()].
    /// Otherwise falls back to default formula (= OSS weights).
    [[nodiscard]] virtual double hs_weight() const {
        if (!has_hs()) return 0.0;
        if (!sa_weights_.empty()) return sa_weights_[hs_config_index()];
        int n_non_pps = n_sa_configs() - 1 + 1;
        return (1.0 - w_pps_) / n_non_pps;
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
     * @param g n-geminal index (which FON variable, = index into n_geminals_)
     * @param[out] dC First derivatives
     * @param[out] d2C Second derivatives
     */
    virtual void compute_config_weight_derivs(int K, int g,
        std::vector<double>& dC, std::vector<double>& d2C) const = 0;

    /**
     * @brief Compute d2C_L/(d fon_i d fon_j) for a single SA configuration
     * @param K Configuration index
     * @param g_i First n-geminal index
     * @param g_j Second n-geminal index (g_j > g_i)
     * @param[out] d2C_mixed Cross-derivatives (resized to n_microstates, zeroed)
     *
     * Default returns zeros -- correct for configs depending on only one n-geminal FON.
     */
    virtual void compute_config_weight_mixed_derivs(int K, int g_i, int g_j,
        std::vector<double>& d2C_mixed) const {
        d2C_mixed.assign(n_microstates(), 0.0);
    }

    /**
     * @brief Per-geminal m-FON energy derivative (1D in fon_p of m_geminals_[g]).
     *
     * Aggregates contributions from every configuration whose Psi_1 operator
     * reads ``m_geminals_[g]``:
     *     dE_dfon   = sum_K w_configs[K] * sum_L dC_L^K  * E_micro[L]
     *     d2E_dfon2 = sum_K w_configs[K] * sum_L d2C_L^K * E_micro[L]
     *
     * Caller supplies @p w_configs as a snapshot (SA: user-fixed config
     * weights; SI: squared eigenvector components). The caller is responsible
     * for refreshing @p w_configs between Newton steps.
     *
     * Default implementation returns zeros -- correct for variants whose
     * derived classes do not override (i.e., no m-FON-dependent configs).
     *
     * @param g         m-geminal slot index in ``m_geminals_``.
     * @param w_configs Configuration weights, size = n_configs().
     * @param E_micro   Microstate energies, size = n_microstates().
     * @param[out] dE_dfon    dE / d fon_p of m_geminals_[g].
     * @param[out] d2E_dfon2  d^2 E / d fon_p^2 of m_geminals_[g].
     */
    virtual void compute_m_geminal_energy_derivs(
        int /*g*/,
        const std::vector<double>& /*w_configs*/,
        const std::vector<double>& /*E_micro*/,
        double& dE_dfon,
        double& d2E_dfon2) const {
        dE_dfon = 0.0;
        d2E_dfon2 = 0.0;
    }

    /**
     * @brief Scalar energy derivatives w.r.t. n-geminal g (1D).
     *
     * Mirror of compute_m_geminal_energy_derivs. Default returns zeros; the
     * generator overrides this in any class whose configs read the n-layer
     * (PPS, DES, DDES, TDES). Caller supplies @p w_configs as a snapshot.
     */
    virtual void compute_n_geminal_energy_derivs(
        int /*g*/,
        const std::vector<double>& /*w_configs*/,
        const std::vector<double>& /*E_micro*/,
        double& dE_dfon,
        double& d2E_dfon2) const {
        dE_dfon = 0.0;
        d2E_dfon2 = 0.0;
    }

    /**
     * @brief Raw per-config dC/dm_g, d2C/dm_g^2 for m-geminal g.
     *
     * Each entry represents one (config_K, dC, d2C) contribution to the
     * m-FON derivative. Engines (TRAH, GVB-DIIS) multiply by
     * w_configs[config_K] and sum over microstates to get the scalar
     * derivatives, or use the raw vectors directly for H_om assembly.
     *
     * Default: empty vector = no contribution. Overridden per variant for
     * REKS(4,4) (one contribution per g) and REKS(6,6) (two contributions
     * per g; see reks66_scheme0_spin0_4sa_scf.cc:1215 for the two-weight
     * dispatch that motivates the vector return type).
     */
    struct MWeightContribution {
        int config_K;              ///< SA config index whose weight this applies with.
        std::vector<double> dC;    ///< dC_L^{config_K} / dm_g, size = n_microstates().
        std::vector<double> d2C;   ///< d2C_L^{config_K} / dm_g^2, size = n_microstates().
    };
    virtual std::vector<MWeightContribution>
    compute_m_weight_derivs(int /*g*/) const { return {}; }

    /**
     * @brief Raw per-config d2C/(dm_{g_i} dm_{g_j}) for distinct m-geminal pair.
     *
     * Each entry represents one (config_K, d2C_mixed) contribution to the
     * m-FON cross-Hessian element H_mm[g_i, g_j]. Caller multiplies by
     * w_configs[config_K] and sums over microstates.
     *
     * Default: empty (off-diagonal H_mm = 0). Overridden only in
     * REKS(6,6) 4SA, where the existing helpers
     * compute_weight_derivs_OSS{1,2,3}_oss_fon_mixed_* carry unconditional
     * non-zero constants (independent of df_dn_*) that make H_mm
     * structurally non-diagonal even at the initialized m=1 state.
     */
    struct MMixedContribution {
        int config_K;                     ///< SA config index (weight lookup).
        std::vector<double> d2C_mixed;    ///< d2C_L^{config_K} / (dm_i dm_j), size = n_microstates().
    };
    virtual std::vector<MMixedContribution>
    compute_m_mixed_weight_derivs(int /*g_i*/, int /*g_j*/) const { return {}; }

    /**
     * @brief Raw per-config dC/dn_g, d2C/dn_g^2 for n-geminal g.
     *
     * Each entry represents one (config_K, dC, d2C) contribution to the
     * n-FON derivative. Mirrors MWeightContribution but for the n-layer
     * (PPS / DES / DDES / TDES configs). Default empty -- overridden per
     * variant by the generated classes.
     */
    struct NWeightContribution {
        int config_K;
        std::vector<double> dC;
        std::vector<double> d2C;
    };
    virtual std::vector<NWeightContribution>
    compute_n_weight_derivs(int /*g*/) const { return {}; }

    /**
     * @brief Raw per-config d2C/(dn_{g_i} dn_{g_j}) for distinct n-geminal pair.
     *
     * Mirror of MMixedContribution. Required only by full multi-D solvers
     * (TRAH, GVB-DIIS); the per-geminal 1D NR sweep does not call it.
     * Default empty.
     */
    struct NMixedContribution {
        int config_K;
        std::vector<double> d2C_mixed;
    };
    virtual std::vector<NMixedContribution>
    compute_n_mixed_weight_derivs(int /*g_i*/, int /*g_j*/) const { return {}; }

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
        int g = 0) const;

    /**
     * @brief Compute combined SA-REKS cross-derivatives d2C_L/(d fon_i d fon_j)
     */
    void compute_weight_mixed_derivs(int g_i, int g_j,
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
     * @brief Get all n-FON values as vector
     * @return Vector of fon_p values for each n-geminal (size n_n_geminals())
     */
    [[nodiscard]] virtual std::vector<double> get_n_fon_vector() const = 0;

    /**
     * @brief Set n-FON values from vector
     * @param fons Vector of fon_p values (one per n-geminal, size n_n_geminals())
     */
    virtual void set_n_fon_vector(const std::vector<double>& fons) = 0;

    /**
     * @brief Get all m-FON values as vector
     * @return Vector of fon_p values for each m-geminal (size n_m_geminals())
     */
    [[nodiscard]] virtual std::vector<double> get_m_fon_vector() const = 0;

    /**
     * @brief Set m-FON values from vector
     * @param fons Vector of fon_p values (one per m-geminal, size n_m_geminals())
     */
    virtual void set_m_fon_vector(const std::vector<double>& fons) = 0;

    /**
     * @brief Compute gradient of E_SA w.r.t. FON variables
     * @param E_micro Vector of microstate energies
     * @param C_L Vector of current weights
     * @return Gradient vector of length n_n_geminals()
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
     * @return Hessian matrix (row-major, n_n_geminals x n_n_geminals)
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
     * @brief Compute gradient of target energy w.r.t. n-FON variables
     *
     * Returns {dE_SA/dn_g} for each n-geminal.
     *
     * @param E_micro Vector of microstate energies
     * @return Gradient vector of length n_n_geminals()
     */
    [[nodiscard]] virtual std::vector<double> compute_target_gradient(
        const std::vector<double>& E_micro) const;

    /**
     * @brief Compute Hessian of target energy w.r.t. n-FON variables
     *
     * Returns d2E_SA/(dn_i dn_j) (row-major, n_n_geminals x n_n_geminals).
     *
     * @param E_micro Vector of microstate energies
     * @return Hessian matrix (row-major, n_n_geminals x n_n_geminals)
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
     * - optimize_m_geminals(): per-geminal m-FON optimization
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
        m_post_scf_optimized_ = false;
        n_post_scf_optimized_ = false;
    }

    /// Get accumulated Lagrange multipliers (indexed by get_lagrangian_pairs()).
    [[nodiscard]] const std::vector<double>& get_lagrangians() const { return lagrangians_; }

    /// Per-geminal m-FON optimization (1D Newton-Raphson per m-geminal).
    /// w_configs is a caller-provided snapshot of configuration weights.
    void optimize_m_geminals(const std::vector<double>& E_micro,
                             const std::vector<double>& w_configs,
                             const FONSolverContext& ctx);

    /// Post-SCF per-geminal m-FON optimization for non-SA geminals only.
    /// Skips scheme==0 (already optimized in SCF). For each scheme>0 m-geminal,
    /// reads owner configs from compute_m_weight_derivs(g) and optimizes against
    /// sum_{K in owners} E_K (indicator weights). Empty contribs -> skip.
    /// Outer loop iterates per-geminal NR sweeps until ||delta|| < tol or MAX_OUTER.
    /// Runs at most once per SI cycle (guarded by m_post_scf_optimized_).
    void optimize_m_geminals_post_scf(const std::vector<double>& E_micro,
                                       int debug_level = 0);

    /// Post-SCF per-geminal n-FON optimization for non-SA geminals only.
    /// Same semantics as optimize_m_geminals_post_scf but for n-FONs.
    /// Runs at most once per SI cycle (guarded by n_post_scf_optimized_).
    void optimize_n_geminals_post_scf(const std::vector<double>& E_micro,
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
        if (has_hs()) {
            std::vector<double> C_L;
            compute_config_weights(hs_config_index(), C_L);
            double occ_sum = 0.0;
            for (int L = 0; L < n_sa_microstates(); ++L) {
                occ_sum += C_L[L] * (alpha_occ(L, orbital_idx) + beta_occ(L, orbital_idx));
            }
            f_eff += hs_weight() * occ_sum;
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
    // State-resolved 1-RDM and natural orbitals
    // ========================================================================

    /**
     * @brief Per-state natural occupations and orbitals in the active subspace.
     *
     * Built by ``compute_state_natural_orbitals`` from the diabatic 1-RDM tensor
     * rho^(IJ) and the SI eigenvectors c^(k). Layout is flat row-major:
     *   occupations[k*N + alpha]            -- descending eigenvalue alpha
     *   orbitals   [k*N*N + p*N + alpha]    -- U^(k)[p, alpha], col alpha = u_alpha
     *   rdm        [k*N*N + p*N + q]        -- pre-diagonalization rho^(k)
     */
    struct StateNaturalOrbitals {
        int n_states = 0;
        int n_active = 0;
        std::vector<double> occupations;
        std::vector<double> orbitals;
        std::vector<double> rdm;
    };

    /**
     * @brief Build adiabatic 1-RDM and natural orbitals for every SI state.
     *
     * Template method. Allocates rho^(IJ) tensor, calls ``fill_diabatic_RDM``
     * (codegen-emitted) for off-diagonal blocks, fills diagonal rho^(II)_{pp}
     * = n_p^(I) using ``compute_config_weights`` and ``alpha_occ/beta_occ``,
     * contracts with SI eigenvectors, diagonalizes each rho^(k) with
     * ``jacobi_diagonalize``. Output occupations are descending.
     *
     * @param sir  Converged SIResult from ``compute_SI_energies``.
     * @return     StateNaturalOrbitals; empty struct if sir.n_states < 1.
     */
    [[nodiscard]] StateNaturalOrbitals compute_state_natural_orbitals(
        const SIResult& sir) const;

    /**
     * @brief Build full diabatic 1-RDM tensor rho^(KL) in active basis.
     *
     * Layout: out[((K*n_si + L)*N + p)*N + q]. Off-diagonal (K != L) blocks
     * are filled by ``fill_diabatic_RDM`` (codegen). Diagonal (K == L) blocks
     * are populated as rho^(KK)_{pp} = sum_M C_M^(K) * (alpha_occ(M,p) +
     * beta_occ(M,p)), with off-diagonal (p != q) entries identically zero.
     *
     * Shared helper: callers are ``compute_state_natural_orbitals`` and
     * ``compute_cross_state_RDM``; both need the same diabatic tensor.
     */
    [[nodiscard]] std::vector<double> build_diabatic_RDM_tensor(
        int n_si) const;

    /**
     * @brief Adiabatic cross-state 1-RDM tensor in active basis.
     *
     * Layout: out[((I*n_si + J)*N + p)*N + q] = <I_adiab| a^dag_p a_q |J_adiab>
     * with I, J running over SI eigenstates. Built as
     *   rho_adiab[I][J] = sum_KL c_I^K c_J^L rho_diab[K][L]
     * where ``sir.coeffs[I*n_si + K] = c_I^K`` (row I = eigenvector I).
     *
     * Used by ``REKS::compute_state_properties`` to evaluate permanent and
     * transition dipoles via Tr[rho^(IJ) d_active]. Diagonal blocks I == J
     * are the per-state active-block 1-RDM rho^(I).
     *
     * Cost: O(n_si^4 * N^2). Negligible for all current variants.
     *
     * @param sir  Converged SIResult.
     * @return     Flat tensor; empty if sir.n_states < 1.
     */
    [[nodiscard]] std::vector<double> compute_cross_state_RDM(
        const SIResult& sir) const;

    /**
     * @brief Fill diabatic 1-RDM tensor in active-orbital basis (codegen).
     *
     * Layout: ``rho[((I*n_si + J)*n_active + p)*n_active + q]``.
     *
     * Codegen writes ONLY off-diagonal blocks (I != J). Each non-zero
     * matrix-element formula emits four ``+=`` writes (orbital mirror p<->q
     * times state mirror (I,J)<->(J,I)). The diagonal blocks rho^(II) are
     * filled by ``compute_state_natural_orbitals`` from FONs and microstate
     * occupations -- codegen MUST NOT touch them.
     *
     * Buffer is pre-zeroed by the caller; size = ``n_si * n_si * n_active * n_active``.
     *
     * Non-pure-virtual default throws PSIEXCEPTION so that:
     *   (a) SA-only variants (no SI -> no 1-RDM) inherit the throw without
     *       any per-class boilerplate;
     *   (b) the ``has_diabatic_rdm`` gate guarantees this default is never
     *       reached for SI variants whose codegen has not yet emitted an
     *       override -- the orchestrator early-outs first.
     */
    virtual void fill_diabatic_RDM(
        std::vector<double>& /*rho*/,
        int /*n_si*/,
        int /*n_active*/) const;

    /// Whether this variant provides a working ``fill_diabatic_RDM`` (codegen
    /// has emitted the off-diagonal writes). Default false; SI variants
    /// override to true once codegen lands. Gates the entire natural-orbital
    /// pipeline in REKS::finalize() so that builds whose codegen is still
    /// pending stay test-green without try/catch around the throw stub.
    [[nodiscard]] virtual bool has_diabatic_rdm() const { return false; }

    // ========================================================================
    // Configuration Energy by Index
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

    /// Reset n-FON swap flags before FON solving.
    /// Sizes the vector to n_n_geminals() and sets all to false.
    void reset_swap_flags() {
        needs_n_fon_swap_.assign(n_n_geminals(), false);
    }

    /// Get n-FON swap flags set during FON solving.
    /// Returns one bool per n-geminal.
    [[nodiscard]] const std::vector<bool>& get_orbital_swaps() const {
        return needs_n_fon_swap_;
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

    /// Import converged SA state (FONs + Lagrangians) from SA module.
    virtual void import_sa_state(const REKSActiveSpace& sa);

    /// Set SA weight for PPS configuration (used for validation correction).
    /// Does NOT touch sa_weights_; if sa_weights_ is set, it continues to win.
    void set_w_pps(double w) { w_pps_ = w; }

    /// Get SA weight for PPS configuration.
    /// If sa_weights_ is set (user override), returns sa_weights_[0];
    /// otherwise returns the raw scalar w_pps_.
    [[nodiscard]] double w_pps() const {
        return sa_weights_.empty() ? w_pps_ : sa_weights_[0];
    }

    /// Set explicit per-config SA weights (user override via REKS_SA_WEIGHTS).
    /// Length must equal n_sa_configs() + (has_hs() ? 1 : 0); all values must
    /// be non-negative and sum to 1.0 (tolerance 1e-8). Throws PSIEXCEPTION on
    /// violation. Passing an empty vector clears the override (reverts to the
    /// w_pps_ formula).
    void set_sa_weights(const std::vector<double>& w);

    /// Read-only access to explicit SA weights. Empty vector = default formula.
    [[nodiscard]] const std::vector<double>& sa_weights() const { return sa_weights_; }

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

    /// Print microstate energies with determinant labels
    void print_microstate_energies(const std::vector<double>& E_micro) const;

    /// Print SI-SA-REKS state energies (polymorphic)
    /// @param E_micro Microstate energies
    /// @param si_result Stored SIResult (may be empty for REKS(2,2))
    virtual void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const = 0;

    // ========================================================================
    // Factory Methods
    // ========================================================================

    // REKS(2,2) SA module
    static std::unique_ptr<REKSActiveSpace> reks22_scheme0_spin0_2sa(double w_pps = 1.0/2.0);
    // REKS(2,2) SI modules
    static std::unique_ptr<REKSActiveSpace> reks22_scheme0_spin0_2si(double w_pps = 1.0/2.0, bool include_hs = false);
    static std::unique_ptr<REKSActiveSpace> reks22_scheme0_spin0_3si(double w_pps = 1.0/2.0, bool include_hs = false);
    // REKS(4,4) SA modules
    static std::unique_ptr<REKSActiveSpace> reks44_scheme0_spin0_3sa(double w_pps = 1.0/3.0);
    static std::unique_ptr<REKSActiveSpace> reks44_scheme1_spin0_3sa(double w_pps = 1.0/3.0);
    // REKS(4,4) SI modules
    static std::unique_ptr<REKSActiveSpace> reks44_scheme0_spin0_9si(double w_pps = 1.0/3.0, bool include_hs = false);
    static std::unique_ptr<REKSActiveSpace> reks44_scheme0_spin0_18si(double w_pps = 1.0/3.0, bool include_hs = false);
    static std::unique_ptr<REKSActiveSpace> reks44_scheme1_spin0_9si(double w_pps = 1.0/3.0, bool include_hs = false);
    static std::unique_ptr<REKSActiveSpace> reks44_scheme1_spin0_18si(double w_pps = 1.0/3.0, bool include_hs = false);
    // REKS(6,6) SA module
    static std::unique_ptr<REKSActiveSpace> reks66_scheme0_spin0_4sa(double w_pps = 1.0/4.0);
    // REKS(6,6) SI modules
    static std::unique_ptr<REKSActiveSpace> reks66_scheme0_spin0_27si(double w_pps = 1.0/4.0, bool include_hs = false);

    /// Create active space variant from specification [N, M, S, L, K, G, w_pps, scheme].
    /// L = SA configs, K = SI states. Dispatches via internal registry.
    static std::unique_ptr<REKSActiveSpace> create(int N, int M, int S, int L, int K, int G,
                                                   double w_pps, int scheme);

    /// Create SA-only module for SCF phase (no SI states).
    static std::unique_ptr<REKSActiveSpace> create_sa(int N, int M, int S, int L,
                                                      double w_pps, int scheme,
                                                      bool include_hs = false);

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

    /// Build 1D FONObjective for m-geminal g. The objective uses
    /// compute_m_geminal_energy_derivs(g, w_configs, E_micro, dE, d2E) internally.
    /// E_micro and w_configs are captured by reference; callers must keep them
    /// alive for the lifetime of the returned objective.
    FONObjective build_m_geminal_objective(int g,
                                           const std::vector<double>& E_micro,
                                           const std::vector<double>& w_configs);

    /// Build 1D FONObjective for n-geminal g. The objective uses
    /// compute_n_geminal_energy_derivs(g, w_configs, E_micro, dE, d2E) internally.
    /// E_micro and w_configs are captured by reference; callers must keep them
    /// alive for the lifetime of the returned objective.
    FONObjective build_n_geminal_objective(int g,
                                           const std::vector<double>& E_micro,
                                           const std::vector<double>& w_configs);

    /// Assemble SA pair FON from PPS-optimal FON and current OSS config FON.
    /// Applies pps_fon to n_geminals_ and returns the weighted-average occupation.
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

    /// Fill diagnostics snapshot at current FON point.
    void fill_fon_diagnostics(const std::vector<double>& E_micro,
                              const std::vector<bool>& pair_symmetric,
                              bool was_limited);

protected:
    /// SA weight for PPS configuration (K=0). Default = 1/n_sa_configs (equal weights).
    double w_pps_ = 1.0/2.0;

    /// Explicit per-config SA weights (user override via REKS_SA_WEIGHTS).
    /// Empty: use w_pps_ formula. Non-empty: direct lookup per K.
    /// Length when set: n_sa_configs() + (has_hs() ? 1 : 0).
    std::vector<double> sa_weights_;

    /// Scheme selector (0 = default/standard). Stored for dispatch in derived classes.
    int scheme_ = 0;

    /// HF exchange fraction (0.0 = pure DFT, 0.5 = BHHLYP, 1.0 = HF).
    /// Used by B50 scaling in compute_SI_energies.
    double x_alpha_ = 1.0;

    /// n-FON storage: one Geminal per independent n-DoF of the Psi_0 (PPS)
    /// configuration. Single-scheme variants populate a single block of slots.
    /// Multi-scheme SI variants (REKS(4,4) 18SI) concatenate scheme-0 slots
    /// first, then scheme-1 slots. Populated by derived-class constructors.
    std::vector<Geminal> n_geminals_;

    /// m-FON storage: one Geminal per independent m-DoF of the Psi_1 (OSS,
    /// OSS_DES, DOSS, ...) configurations. Populated by derived-class
    /// constructors. Each entry is referenced by the derived class's
    /// compute_m_geminal_energy_derivs() override.
    std::vector<Geminal> m_geminals_;

    /// GVB units: metadata grouping active orbitals into logical groups for SCF.
    /// Populated by derived class constructors alongside n_geminals_.
    /// For a non-SOMO unit u with n_dof==1, units_[u].fon_offset indexes
    /// the n_geminals_ slot whose FON drives the unit's active-block density.
    std::vector<GVBUnit> units_;

    /// Accumulated Lagrange multipliers (set by fock_sa_to_macro, read by SI code).
    /// Indexed by get_lagrangian_pairs(): [0]=W_ad/W_rs, [1]=W_bc, [2]=W_ac, [3]=W_bd
    std::vector<double> lagrangians_;

    /// n-FON swap flags: set by solve_fon() when FON < 1 (n -> 2-n swap).
    /// One flag per n-geminal. Sized by reset_swap_flags() before each solve_fon().
    std::vector<bool> needs_n_fon_swap_;

    // ========================================================================
    // FON Pipeline
    // ========================================================================

    FONPipelineContext fon_ctx_;     ///< Persistent pipeline state
    FONPipeline fon_pipeline_;      ///< Pipeline of stages

    /// Build default pipeline (called from configure_fon_solver).
    void build_default_pipeline();

    // --- Diagnostics snapshot (filled by solve_fon each iteration) ---
    FONDiagnostics fon_diagnostics_;        ///< Last FON solver diagnostics

    /// Initialize FON pipeline context vectors (called from derived constructors).
    void init_fon_solver_state();

    /// Guards against re-running per-geminal post-SCF optimization within one
    /// SI cycle. Reset by reset_lagrangians(). Split per layer: m and n
    /// optimizations may both run once per cycle independently.
    bool m_post_scf_optimized_ = false;
    bool n_post_scf_optimized_ = false;

private:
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
    REKSGeneratedSpace(int n_elec, int n_orb,
                       int n_micro, int n_si, int n_sa_micro,
                       int n_sa_cfg, int n_cfg, double w_pps,
                       int scheme = 0, bool include_hs = false);

    // --- Constants (stored, not hardcoded) ---
    int n_electrons() const override { return n_electrons_; }
    int n_orbitals() const override { return n_orbitals_; }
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

    // --- n-FON vector access (one variable per n-geminal) ---
    [[nodiscard]] std::vector<double> get_n_fon_vector() const override;
    void set_n_fon_vector(const std::vector<double>& fons) override;

    // --- m-FON vector access (one variable per m-geminal) ---
    [[nodiscard]] std::vector<double> get_m_fon_vector() const override;
    void set_m_fon_vector(const std::vector<double>& fons) override;

    // --- HS configuration (generic for all generated spaces) ---
    [[nodiscard]] bool has_hs() const override { return include_hs_; }
    [[nodiscard]] int hs_config_index() const override { return include_hs_ ? n_configs_ - 1 : -1; }

protected:
    /// HS weight function: all-alpha determinant at si_base_ - 1, weight = 1.0.
    void compute_weights_HS(std::vector<double>& C_L) const;
    /// HS weight derivatives: all-alpha determinant has no FON dependence.
    void compute_weight_derivs_HS(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int g) const;

    /// Insert HS microstate after init_microstates(). Call from derived constructor.
    void finalize_hs();

    int n_electrons_, n_orbitals_;
    int n_microstates_, n_si_states_, n_sa_microstates_;
    int n_sa_configs_, n_configs_;

    /// Base index for SI microstates: n_sa_micro (no HS) or n_sa_micro + 1 (HS).
    int si_base_;

    /// Whether this space includes a High-Spin configuration at runtime.
    bool include_hs_;

    std::vector<Microstate> microstates_;
    std::vector<LagrangianPair> lagrangian_pairs_;
};

// ============================================================================
// REKS(2,2) — SA module
// ============================================================================

#include "reks22_scheme0_spin0_2sa.h"

// ============================================================================
// REKS(2,2) — SI modules
// ============================================================================

#include "reks22_scheme0_spin0_2si.h"
#include "reks22_scheme0_spin0_3si.h"

// ============================================================================
// REKS(4,4) — SA modules
// ============================================================================

#include "reks44_scheme0_spin0_3sa.h"
#include "reks44_scheme1_spin0_3sa.h"

// ============================================================================
// REKS(4,4) — SI modules
// ============================================================================

#include "reks44_scheme0_spin0_9si.h"
#include "reks44_scheme0_spin0_18si.h"
#include "reks44_scheme1_spin0_9si.h"
#include "reks44_scheme1_spin0_18si.h"

// ============================================================================
// REKS(6,6) — SA modules
// ============================================================================

#include "reks66_scheme0_spin0_4sa.h"

// ============================================================================
// REKS(6,6) — SI modules
// ============================================================================

#include "reks66_scheme0_spin0_27si.h"

}  // namespace reks
}  // namespace psi

#endif  // REKS_ACTIVE_SPACE_H
