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
 * @brief Abstract interface for REKS(N,M) active space.
 *
 * Encapsulates active-space params, n/m-geminal storage, microstate patterns,
 * and the weight-computation abstraction that distinguishes REKS variants.
 * Concrete classes are produced via REKSGeneratedSpace + scheme tags.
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

/**
 * @class REKSActiveSpace
 * @brief Abstract interface for REKS(N,M) active spaces; concrete subclasses
 * differ only in weight-computation formulas.
 */
class REKSActiveSpace {
public:
    virtual ~REKSActiveSpace() = default;

    /// Number of active electrons (N in REKS(N,M))
    virtual int n_electrons() const = 0;

    /// Number of active orbitals (M in REKS(N,M))
    virtual int n_orbitals() const = 0;

    /// Number of unique microstates
    virtual int n_microstates() const = 0;

    /// Number of SI states (dimension of SI Hamiltonian)
    [[nodiscard]] virtual int n_si_states() const = 0;

    // SA/SI microstate split: L = 0..n_sa-1 are SA (non-zero C_L during SCF),
    // L = n_sa..n_total-1 are SI-only and computed once post-SCF.

    /// Default: all microstates are SA (REKS(2,2) behavior).
    [[nodiscard]] virtual int n_sa_microstates() const { return n_microstates(); }

    /// Base density patterns needed by SA microstates only.
    /// Computed dynamically from n_sa_microstates() + get_alpha/beta_base_idx().
    [[nodiscard]] std::vector<int> sa_base_patterns() const;

    /// Number of SA base density patterns.
    [[nodiscard]] int n_sa_base_densities() const { return static_cast<int>(sa_base_patterns().size()); }

    /// Map base density pattern index -> JK batch index for SA computation.
    /// Returns -1 if pattern is not in the SA batch.
    [[nodiscard]] int sa_pattern_to_jk(int pattern) const;

    // Geminal storage: n_geminals_ -> n-FONs of Psi_0, m_geminals_ -> m-FONs of Psi_1.
    // Each geminal owns (orbitals[0], orbitals[1]) and fon_p/fon_q = 2 - fon_p.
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

    // Weight computation (the key abstraction).

    /// Number of SA configurations: 2 for REKS(2,2) (PPS, OSS), 3 for REKS(4,4).
    [[nodiscard]] virtual int n_sa_configs() const = 0;

    /// Scheme selector (0 = default).
    [[nodiscard]] int scheme() const { return scheme_; }

    /// SA weight for configuration K. With REKS_SA_WEIGHTS override, returns
    /// sa_weights_[K]; default formula uses w_pps_ for K=0, (1-w_pps)/n_non_pps for K>0.
    /// Derived overrides must honour sa_weights_ to keep the override path live.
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

    /// SA weight for the HS config; honours sa_weights_, defaults to OSS weight.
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

    /// 1D m-FON derivatives at m_geminals_[g]:
    ///   dE   = sum_K w_configs[K] * sum_L dC_L^K  * E_micro[L]
    ///   d2E  = sum_K w_configs[K] * sum_L d2C_L^K * E_micro[L].
    /// Caller refreshes w_configs between Newton steps; default returns zeros.
    virtual void compute_m_geminal_energy_derivs(
        int /*g*/,
        const std::vector<double>& /*w_configs*/,
        const std::vector<double>& /*E_micro*/,
        double& dE_dfon,
        double& d2E_dfon2) const {
        dE_dfon = 0.0;
        d2E_dfon2 = 0.0;
    }

    /// Mirror of compute_m_geminal_energy_derivs for n-layer; default zeros.
    virtual void compute_n_geminal_energy_derivs(
        int /*g*/,
        const std::vector<double>& /*w_configs*/,
        const std::vector<double>& /*E_micro*/,
        double& dE_dfon,
        double& d2E_dfon2) const {
        dE_dfon = 0.0;
        d2E_dfon2 = 0.0;
    }

    /// Raw per-config dC/dm_g and d2C/dm_g^2 contributions; engines
    /// weight by w_configs[config_K] and sum over microstates.
    /// Vector return supports REKS(6,6) (two contribs per g).
    struct MWeightContribution {
        int config_K;              ///< SA config index whose weight this applies with.
        std::vector<double> dC;    ///< dC_L^{config_K} / dm_g, size = n_microstates().
        std::vector<double> d2C;   ///< d2C_L^{config_K} / dm_g^2, size = n_microstates().
    };
    virtual std::vector<MWeightContribution>
    compute_m_weight_derivs(int /*g*/) const { return {}; }

    /// Per-config d2C/(dm_{g_i} dm_{g_j}); default empty (H_mm diagonal).
    /// Overridden only by REKS(6,6) 4SA (non-zero unconditional constants
    /// keep H_mm non-diagonal at m=1).
    struct MMixedContribution {
        int config_K;                     ///< SA config index (weight lookup).
        std::vector<double> d2C_mixed;    ///< d2C_L^{config_K} / (dm_i dm_j), size = n_microstates().
    };
    virtual std::vector<MMixedContribution>
    compute_m_mixed_weight_derivs(int /*g_i*/, int /*g_j*/) const { return {}; }

    /// Per-config dC/dn_g, d2C/dn_g^2 contributions for the n-layer
    /// (mirror of MWeightContribution, default empty).
    struct NWeightContribution {
        int config_K;
        std::vector<double> dC;
        std::vector<double> d2C;
    };
    virtual std::vector<NWeightContribution>
    compute_n_weight_derivs(int /*g*/) const { return {}; }

    /// Per-config d2C/(dn_{g_i} dn_{g_j}); used by multi-D solvers (TRAH/GVB-DIIS).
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

    /// Alpha/beta occupation (0 or 1) for `orbital` in microstate `L`.
    virtual int alpha_occ(int L, int orbital) const = 0;
    virtual int beta_occ(int L, int orbital) const = 0;

    /// Active orbital indices in MO space; REKS(N,M) returns {Ncore, ..., Ncore+M-1}.
    [[nodiscard]] virtual std::vector<int> get_active_mo_indices(int Ncore) const = 0;

    /// Unique base-density patterns as bitmasks (bit i = occ of active orbital i);
    /// REKS(N,M) returns {0, 1, ..., 2^M - 1}.
    [[nodiscard]] virtual std::vector<int> get_base_density_patterns() const = 0;

    /// Number of unique base densities (2^M).
    [[nodiscard]] virtual int n_base_densities() const = 0;

    /// Bitmask of microstate L's alpha density: idx = sum_i alpha[i] * 2^i.
    [[nodiscard]] int get_alpha_base_idx(int L) const {
        const auto& m = microstate(L);
        int idx = 0;
        for (int i = 0; i < n_orbitals(); ++i)
            idx += m.alpha[i] << i;
        return idx;
    }

    /// Bitmask of microstate L's beta density.
    [[nodiscard]] int get_beta_base_idx(int L) const {
        const auto& m = microstate(L);
        int idx = 0;
        for (int i = 0; i < n_orbitals(); ++i)
            idx += m.beta[i] << i;
        return idx;
    }

    /// fon_p vector accessors for n- and m-geminals (size n_n_geminals/n_m_geminals).
    [[nodiscard]] virtual std::vector<double> get_n_fon_vector() const = 0;
    virtual void set_n_fon_vector(const std::vector<double>& fons) = 0;
    [[nodiscard]] virtual std::vector<double> get_m_fon_vector() const = 0;
    virtual void set_m_fon_vector(const std::vector<double>& fons) = 0;

    /// Gradient and Hessian of E_SA w.r.t. n-FON variables.
    /// Layout: row-major n_n_geminals x n_n_geminals for the Hessian.
    [[nodiscard]] virtual std::vector<double> compute_energy_gradient(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const;
    [[nodiscard]] virtual std::vector<double> compute_energy_hessian(
        const std::vector<double>& E_micro,
        const std::vector<double>& C_L) const;

    // Target function interface (dimension-agnostic FON solver).

    /// Target energy = E_SA (state-averaged) for all REKS(N,N).
    [[nodiscard]] virtual double compute_target_energy(
        const std::vector<double>& E_micro) const;

    /// {dE_SA/dn_g} for each n-geminal.
    [[nodiscard]] virtual std::vector<double> compute_target_gradient(
        const std::vector<double>& E_micro) const;

    /// d2E_SA/(dn_i dn_j) row-major n_n_geminals x n_n_geminals.
    [[nodiscard]] virtual std::vector<double> compute_target_hessian(
        const std::vector<double>& E_micro) const;

    // FON solver pipeline:
    //   init -> freeze -> osc-check -> symmetry -> {TR or config-decomp} ->
    //   limit -> swaps -> osc-detect -> history -> config-FON -> diagnostics.
    // Variant hooks: initialize_fon_from_ci, detect_fon_symmetry, optimize_m_geminals.
    virtual void solve_fon(const std::vector<double>& E_micro,
                           const FONSolverContext& ctx);

    /// Configure FON-solver params (called once from reks_common_init).
    virtual void configure_fon_solver(const FONSolverConfig& config);

    /// Access FON diagnostics snapshot from the last solve_fon() call.
    [[nodiscard]] const FONDiagnostics& fon_diagnostics() const { return fon_diagnostics_; }

    // SA -> macro Fock coupling.

    /// Orbital pair for Lagrangian accumulation. fock_sa_to_macro adds
    /// lagrangians_[k] += Cl * (n_alpha * Fa + n_beta * Fb)[orb_from][orb_to].
    struct LagrangianPair {
        int orb_from;
        int orb_to;
    };

    /// REKS(2,2): {{0,1}}; REKS(4,4): {{0,3},{1,2},{0,2},{1,3}} (W_ad, W_bc, W_ac, W_bd).
    [[nodiscard]] virtual const std::vector<LagrangianPair>& get_lagrangian_pairs() const = 0;

    /// Add microstate L's contribution to the coupling Fock and accumulate Lagrangians.
    /// F_reks accumulates upper triangle; Cl_scaled has FACT absorbed.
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

    /// Per-m-geminal 1D NR; w_configs is a caller-provided weight snapshot.
    void optimize_m_geminals(const std::vector<double>& E_micro,
                             const std::vector<double>& w_configs,
                             const FONSolverContext& ctx);

    /// Post-SCF Stage II m-FON for scheme>0 geminals: per primary K-group
    /// 1D/2D NR with multistart, outer Gauss-Seidel, single-shot per SI cycle.
    void optimize_m_geminals_post_scf(const std::vector<double>& E_micro,
                                       int debug_level = 0);

    /// Mirror of optimize_m_geminals_post_scf for n-FON.
    void optimize_n_geminals_post_scf(const std::vector<double>& E_micro,
                                       int debug_level = 0);

    /// Effective FON for orbital orbital_idx, exact from the SA ensemble:
    ///   f_i = 1/2 * sum_K w_K * sum_L C_L^(K) * (alpha_occ + beta_occ).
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

    /// SI Hamiltonian result. 2SI-2SA: 2x2 (PPS, OSS); 3SI-2SA: 3x3 (+ DES); etc.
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

    /// Per-state natural occupations + orbitals (active basis), row-major:
    ///   occupations[k*N + alpha]          descending occ
    ///   orbitals   [k*N*N + p*N + alpha]  column alpha = u_alpha
    ///   rdm        [k*N*N + p*N + q]      pre-diag rho^(k)
    struct StateNaturalOrbitals {
        int n_states = 0;
        int n_active = 0;
        std::vector<double> occupations;
        std::vector<double> orbitals;
        std::vector<double> rdm;
    };

    /// Build adiabatic 1-RDM + natural orbitals: fill rho^(IJ) (codegen off-diag,
    /// FON diag), contract with SI eigenvectors, diagonalize per-state rho^(k);
    /// returns empty struct when sir.n_states < 1.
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

    /// Template-method orchestrator: H diagonal from config energies, off-diagonal
    /// via fill_SI_hamiltonian, then diagonalize. Returns SIResult.
    [[nodiscard]] SIResult compute_SI_energies(
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const;

    /// Fill off-diagonal SI Hamiltonian entries; pure data (lagrangian unpacking,
    /// FON extraction, delta integrals, formula assignments).
    virtual void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const = 0;

    /// Fill SI overlap; default = identity. Override for non-orthogonal SI bases.
    virtual void fill_SI_overlap(std::vector<double>& S, int n) const;

    /// Human-readable names for SI config indices (override per variant).
    virtual std::vector<std::string> get_si_config_names() const {
        std::vector<std::string> names(n_si_states());
        for (int i = 0; i < n_si_states(); ++i) names[i] = "cfg" + std::to_string(i);
        return names;
    }

    /// Set HF exchange fraction (from functional->x_alpha()).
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

    /// Explicit per-config SA weights (REKS_SA_WEIGHTS override). Length must equal
    /// n_sa_configs() + (has_hs() ? 1 : 0), values >= 0, sum 1 (tol 1e-8); throws
    /// otherwise. Empty vector clears the override.
    void set_sa_weights(const std::vector<double>& w);

    /// Read-only access to explicit SA weights. Empty vector = default formula.
    [[nodiscard]] const std::vector<double>& sa_weights() const { return sa_weights_; }

    /// Off-diagonal SI elements that need B50 (K2c-only, no XC kernel); empty
    /// for HF / variants that don't apply the correction.
    [[nodiscard]] virtual std::vector<std::pair<int,int>> get_b50_element_pairs() const {
        return {};
    }

    /// Print microstate energies with determinant labels.
    void print_microstate_energies(const std::vector<double>& E_micro) const;

    /// Polymorphic SI-SA energy print; si_result may be empty for REKS(2,2).
    virtual void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const = 0;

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

    // FON solver public API (used by pipeline stages).
    // Inputs captured by reference -- caller must keep them alive for the
    // returned objective.

    /// FONObjective wrapping compute_target_* methods.
    FONObjective build_fon_objective(const std::vector<double>& E_micro);

    /// FONObjective for PPS (K=0) config-specific energy via compute_energy_for_config(0).
    FONObjective build_pps_objective(const std::vector<double>& E_micro);

    /// 1D FONObjective for m-geminal g via compute_m_geminal_energy_derivs.
    FONObjective build_m_geminal_objective(int g,
                                           const std::vector<double>& E_micro,
                                           const std::vector<double>& w_configs);

    /// 1D FONObjective for n-geminal g via compute_n_geminal_energy_derivs.
    FONObjective build_n_geminal_objective(int g,
                                           const std::vector<double>& E_micro,
                                           const std::vector<double>& w_configs);

    /// Apply pps_fon to n_geminals_ and return weighted-average SA pair FON.
    std::vector<double> assemble_sa_fon(const std::vector<double>& pps_fon);

    /// Cap per-pair FON change to max_delta; returns true if any pair was limited.
    bool apply_fon_limiting(std::vector<double>& fon,
                            const std::vector<double>& prev_fon,
                            double max_delta) const;

    /// Orbital swaps: flip fon[p] -> 2-fon when fon[p] < 1-1e-4 and set swap flag.
    void apply_orbital_swaps(std::vector<double>& fon);

    /// FON init via CI Hamiltonian diag (GVB-PP default; REKS(4,4) override for 4x4).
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
    /// SA weight for PPS configuration (K=0); default 1/n_sa_configs.
    double w_pps_ = 1.0/2.0;

    /// Explicit per-config SA weights from REKS_SA_WEIGHTS (empty -> use w_pps_).
    std::vector<double> sa_weights_;

    int scheme_ = 0;        ///< Scheme selector (0 = default).
    double x_alpha_ = 1.0;  ///< HF exchange fraction (used by B50 scaling).

    /// n-FON storage: one Geminal per independent n-DoF of Psi_0 (PPS).
    /// REKS(4,4) 18SI concatenates scheme-0 then scheme-1 blocks.
    std::vector<Geminal> n_geminals_;

    /// m-FON storage: one Geminal per independent m-DoF of Psi_1 configs.
    std::vector<Geminal> m_geminals_;

    /// GVB units (orbital groupings); for n_dof==1 unit u, units_[u].fon_offset
    /// indexes the n_geminals_ slot driving its active-block density.
    std::vector<GVBUnit> units_;

    /// Accumulated Lagrangians indexed by get_lagrangian_pairs().
    std::vector<double> lagrangians_;

    /// solve_fon swap flags (n -> 2-n when FON < 1), one per n-geminal.
    std::vector<bool> needs_n_fon_swap_;

    FONPipelineContext fon_ctx_;
    FONPipeline fon_pipeline_;

    void build_default_pipeline();

    FONDiagnostics fon_diagnostics_;

    void init_fon_solver_state();

    /// Single-shot guards for per-geminal post-SCF optimization (reset by
    /// reset_lagrangians()); m and n run independently.
    bool m_post_scf_optimized_ = false;
    bool n_post_scf_optimized_ = false;

private:
    /// Cached SA JK index map: pattern -> JK batch index (-1 if not in SA batch)
    mutable std::vector<int> sa_jk_map_;
    mutable bool sa_jk_map_initialized_ = false;
};

/**
 * @class REKSGeneratedSpace
 * @brief Intermediate base for generated REKS(N,M) variants. Provides generic
 * storage and default structural methods; subclasses implement init_microstates,
 * compute_config_weights/derivs, fill_SI_hamiltonian, and print_si_results.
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

// REKS(2,2)
#include "reks22_scheme0_spin0_2sa.h"
#include "reks22_scheme0_spin0_2si.h"
#include "reks22_scheme0_spin0_3si.h"

// REKS(4,4)
#include "reks44_scheme0_spin0_3sa.h"
#include "reks44_scheme1_spin0_3sa.h"
#include "reks44_scheme0_spin0_9si.h"
#include "reks44_scheme0_spin0_18si.h"
#include "reks44_scheme1_spin0_9si.h"
#include "reks44_scheme1_spin0_18si.h"

// REKS(6,6)
#include "reks66_scheme0_spin0_4sa.h"
#include "reks66_scheme0_spin0_27si.h"

}  // namespace reks
}  // namespace psi

#endif  // REKS_ACTIVE_SPACE_H
