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

#ifndef REKS_CONVERGENCE_H
#define REKS_CONVERGENCE_H

/**
 * @file reks_convergence.h
 * @brief Level 1.5: Convergence diagnostics and FON pipeline infrastructure
 *
 * Contains:
 * - ConvergenceState: read-only snapshot of SCF convergence diagnostics
 * - FONAction, FONStage, FONPipeline: pipeline infrastructure for FON solving
 * - FONPipelineContext: persistent state for FON pipeline across SCF iterations
 * - OrbitalGuard: auto level shift + intrusion diagnostic for form_C
 *
 * Header dependency: includes reks_math.h, forward-declares REKSActiveSpace.
 */

#include "reks_math.h"
#include <vector>
#include <memory>
#include <string>
#include <algorithm>
#include <cmath>
#include <utility>

namespace psi {
namespace reks {

// Forward declaration (full definition in reks_active_space.h)
class REKSActiveSpace;

// ============================================================================
// ConvergenceState: Read-Only SCF Convergence Snapshot
// ============================================================================

/**
 * @brief Read-only snapshot of SCF convergence diagnostics.
 *
 * Populated once per SCF iteration by REKS::populate_convergence_state().
 * Consumed by FON stages, OrbitalGuard, and any future convergence aids.
 * Nobody writes to this directly -- it's a snapshot of existing diagnostics.
 */
struct ConvergenceState {
    // --- SCF iteration info ---
    int iteration = 0;  ///< Current SCF iteration number

    // --- Energy diagnostics ---
    double E_SA = 0.0;                 ///< State-averaged energy
    double dE = 0.0;                   ///< Energy change from previous iteration
    int energy_oscillation_count = 0;  ///< Count of energy direction changes

    // --- Microstate diagnostics ---
    double min_microstate_gap = 1e10;  ///< Min |E_i - E_j| among SA microstates
    int microstate_flip_count = 0;     ///< Count of microstate ordering flips

    // --- Orbital gap diagnostics ---
    double active_virtual_gap = 0.0;  ///< eps[first_virtual] - eps[last_active]

    // --- Orbital mixing diagnostics (from form_C) ---
    double max_active_mixing = 0.0;  ///< Largest off-diagonal |U[a][j]| for active a
    int max_mixing_target = -1;      ///< MO index of the mixing partner
    bool mixing_is_virtual = false;  ///< true if mixing partner is virtual

    // --- FON solver diagnostics ---
    double fon_grad_norm = 0.0;           ///< FON gradient norm
    double trust_radius = 0.0;            ///< FON trust region radius
    bool fon_oscillation_frozen = false;  ///< FONs frozen due to oscillation

    // --- Convenience methods ---

    /**
     * @brief Whether convergence is troubled and may need stabilization.
     *
     * Returns true if any of:
     * - Energy oscillation count > 3
     * - Active-virtual gap < 0.2 Eh
     * - Max active mixing > 0.2
     */
    bool needs_stabilization() const {
        return energy_oscillation_count > 3 || (active_virtual_gap < 0.2 && active_virtual_gap > -1e10) ||
               max_active_mixing > 0.2;
    }

    /**
     * @brief Suggested level shift for orbital diagonalization.
     *
     * DISABLED: heuristic had hardcoded thresholds and magic numbers
     * that need proper calibration. Only user-specified LEVEL_SHIFT is used.
     */
    double suggested_level_shift() const { return 0.0; }
};

// ============================================================================
// FON Pipeline Action Codes
// ============================================================================

/// Return code from each FONStage::run()
enum class FONAction {
    CONTINUE,   ///< Proceed to next stage
    SKIP_REST,  ///< Skip remaining stages (early exit, e.g., frozen FON)
    DONE        ///< Pipeline finished (diagnostics stage)
};

// ============================================================================
// FON Pipeline Context (persistent state across SCF iterations)
// ============================================================================

/**
 * @brief Persistent state for the FON pipeline, held by REKSActiveSpace.
 *
 * Replaces the 15 scattered member variables that were in REKSActiveSpace.
 * All FON solver state is consolidated here.
 */
struct FONPipelineContext {
    // --- Configuration (set via configure_fon_solver) ---
    int freeze_iters = 0;                     ///< Phase 1 frozen iterations
    int init_delay = 0;                       ///< Delay FON init by N iters
    double max_delta = 0.3;                   ///< Max FON change per SCF iteration
    std::string branch_criterion = "ENERGY";  ///< Multi-start selection
    double energy_tolerance = 0.0;            ///< Energy tolerance for AUTO branch
    std::vector<double> initial_fon;          ///< User-provided initial FON (-1.0 = auto)

    // --- Runtime state (persistent across SCF iterations) ---
    bool fon_initialized = false;                    ///< One-shot init flag
    double trust_radius = constants::TR_DELTA_INIT;  ///< Persistent TR radius
    std::vector<double> prev_fon;                    ///< Previous FON values
    std::vector<double> prev_prev_fon;               ///< FON from 2 iterations ago
    std::vector<double> prev_pre_swap_fon;           ///< Pre-swap FON from previous iteration
    std::vector<double> prev_prev_pre_swap_fon;      ///< Pre-swap FON from 2 iterations ago
    int fon_oscillation_count = 0;                   ///< Consecutive oscillation counter
    bool fon_oscillation_frozen = false;             ///< FONs frozen due to oscillation
    std::vector<double> pps_fon;                     ///< PPS-specific FON trajectory (persistent)
    bool pps_fon_initialized = false;                ///< PPS FON one-shot init flag

    // --- Per-iteration scratch (reset each call) ---
    std::vector<bool> pair_symmetric;    ///< Symmetry detection results
    std::vector<double> pre_swap_fon;    ///< FON before orbital swaps
    bool was_limited = false;            ///< FON was limited this iteration
    std::vector<double> saved_prev_fon;  ///< Copy of prev_fon before update

    // --- Cross-layer reference ---
    const ConvergenceState* convergence = nullptr;  ///< Optional convergence state

    // --- Per-call info (copied from FONSolverContext) ---
    int scf_iteration = 0;  ///< Current SCF iteration
    int debug_level = 0;    ///< Debug output level
};

// ============================================================================
// FON Stage Base Class
// ============================================================================

/**
 * @brief Abstract base class for a single stage of the FON pipeline.
 *
 * Each stage encapsulates one phase of the FON optimization process.
 * Stages operate on the fon vector, E_micro energies, the active space,
 * and the shared pipeline context.
 *
 * Concrete stages live in reks_active_space.cc (anonymous namespace).
 */
class FONStage {
   public:
    virtual ~FONStage() = default;

    /// Short name for logging and pipeline manipulation (e.g., "INIT", "TR_OPTIMIZE")
    virtual const char* name() const = 0;

    /**
     * @brief Execute this stage.
     * @param fon       Current FON values (may be modified)
     * @param E_micro   Microstate energies (read-only)
     * @param space     Active space (for calling helpers)
     * @param ctx       Pipeline context (persistent state)
     * @return FONAction indicating how pipeline should proceed
     */
    virtual FONAction run(std::vector<double>& fon, const std::vector<double>& E_micro, REKSActiveSpace& space,
                          FONPipelineContext& ctx) = 0;
};

// ============================================================================
// FON Pipeline
// ============================================================================

/**
 * @brief Ordered sequence of FONStage objects that collectively implement solve_fon().
 *
 * Provides named insertion/removal for extensibility:
 * - insert_before("TR_OPTIMIZE", make_unique<MyStage>())
 * - replace("DIAGNOSTICS", make_unique<MyDiagStage>())
 */
class FONPipeline {
   public:
    FONPipeline() = default;

    /// Add a stage to the end of the pipeline.
    void add(std::unique_ptr<FONStage> stage) { stages_.push_back(std::move(stage)); }

    /// Insert a stage before the named stage. Returns false if name not found.
    bool insert_before(const char* target_name, std::unique_ptr<FONStage> stage) {
        for (auto it = stages_.begin(); it != stages_.end(); ++it) {
            if (std::string((*it)->name()) == target_name) {
                stages_.insert(it, std::move(stage));
                return true;
            }
        }
        return false;
    }

    /// Insert a stage after the named stage. Returns false if name not found.
    bool insert_after(const char* target_name, std::unique_ptr<FONStage> stage) {
        for (auto it = stages_.begin(); it != stages_.end(); ++it) {
            if (std::string((*it)->name()) == target_name) {
                stages_.insert(it + 1, std::move(stage));
                return true;
            }
        }
        return false;
    }

    /// Replace a stage by name. Returns false if name not found.
    bool replace(const char* target_name, std::unique_ptr<FONStage> stage) {
        for (auto& s : stages_) {
            if (std::string(s->name()) == target_name) {
                s = std::move(stage);
                return true;
            }
        }
        return false;
    }

    /// Remove a stage by name. Returns false if name not found.
    bool remove(const char* target_name) {
        for (auto it = stages_.begin(); it != stages_.end(); ++it) {
            if (std::string((*it)->name()) == target_name) {
                stages_.erase(it);
                return true;
            }
        }
        return false;
    }

    /// Run all stages in order. Stops on SKIP_REST or DONE.
    void run(std::vector<double>& fon, const std::vector<double>& E_micro, REKSActiveSpace& space,
             FONPipelineContext& ctx) {
        for (auto& stage : stages_) {
            FONAction action = stage->run(fon, E_micro, space, ctx);
            if (action == FONAction::SKIP_REST || action == FONAction::DONE) {
                break;
            }
        }
    }

    /// Number of stages
    int size() const { return static_cast<int>(stages_.size()); }

    /// Check if pipeline is empty
    bool empty() const { return stages_.empty(); }

   private:
    std::vector<std::unique_ptr<FONStage>> stages_;
};

// ============================================================================
// OrbitalGuard: Auto Level Shift + Intrusion Diagnostic
// ============================================================================

/**
 * @brief Orbital guard for form_C: auto level shift and intrusion diagnostic.
 *
 * pre_diag():  Apply level shift to F_MO diagonal before diagonalization.
 * post_diag(): Phase fix, extract mixing diagnostics, restore eigenvalues.
 *
 * Level shift is determined by ConvergenceState::suggested_level_shift().
 * In Phase 1-3, this returns 0.0 (no behavior change).
 */
class OrbitalGuard {
   public:
    struct InvertedPair {
        int p;       ///< Bonding index in active space
        int q;       ///< Antibonding index in active space
        double F_p;  ///< Fock diagonal of bonding orbital
        double F_q;  ///< Fock diagonal of antibonding orbital
    };

    /// Pairs that had inverted Fock diagonals in last pre_diag call
    const std::vector<InvertedPair>& inverted_pairs() const { return last_inverted_pairs_; }

    struct MixingResult {
        double max_active_mixing = 0.0;  ///< Largest off-diagonal |U[a][j]|
        int max_mixing_target = -1;      ///< MO index of mixing partner
        bool mixing_is_virtual = false;  ///< true if partner is virtual
        int n_swaps = 0;                 ///< Number of eigenvector reorderings (SwapOrbs)
    };

    /**
     * @brief Apply pair-aware staircase level shift before diagonalization.
     *
     * Creates equal gap S between all adjacent orbital subspaces:
     *   Core: level 0 (no shift)
     *   Active_k: level (k+1)*S  (default staircase)
     *   Virtual: level (n_active+1)*S
     *
     * Pair-aware correction: For each GVB pair (p,q), if the Fock diagonal
     * is inverted (F[p][p] > F[q][q]), swap the staircase levels for that pair.
     * This prevents the staircase from amplifying eigenvalue inversion at
     * stretched geometries, which causes catastrophic orbital rotation and
     * FON collapse to closed-shell.
     *
     * @param F_MO    Fock matrix pointer (modified in place)
     * @param N       Matrix dimension
     * @param Ncore   Number of core orbitals
     * @param active_indices  Active MO indices (sorted ascending)
     * @param pairs   GVB pairs: (p_idx, q_idx) within active space
     * @param state   Convergence state snapshot
     * @param debug   Debug level
     * @param user_shift  User-specified shift floor (from LEVEL_SHIFT option)
     * @return Shift applied (0.0 if no shift needed)
     */
    inline double pre_diag(double** F_MO, int N, int Ncore, const std::vector<int>& active_indices,
                           const std::vector<std::pair<int, int>>& pairs, const ConvergenceState& state, int debug,
                           double user_shift = 0.0) {
        // Adaptive shift: decay the shift when orbitals are stable,
        // increase if scrambling detected. Uses max_mix and n_swaps
        // from the PREVIOUS post_diag call as feedback.
        double shift = compute_adaptive_shift(state.iteration, user_shift);

        last_shift_ = shift;
        if (shift <= 0.0) return 0.0;

        int n_active = static_cast<int>(active_indices.size());
        int first_virt = active_indices.back() + 1;

        // Build per-MO shift vector: core=0, active=staircase, virt=virt_shift
        last_all_shifts_.assign(N, 0.0);
        // Active staircase: (k+1)*S for k-th active orbital
        for (int k = 0; k < n_active; ++k) last_all_shifts_[active_indices[k]] = (k + 1) * shift;

        // Pair-aware swap: for each pair, if Fock diagonal is inverted
        // (bonding > antibonding), swap their staircase levels
        last_inverted_pairs_.clear();
        for (const auto& pr : pairs) {
            int p = pr.first;   // bonding index in active space
            int q = pr.second;  // antibonding index in active space
            int mo_p = active_indices[p];
            int mo_q = active_indices[q];
            double F_p = F_MO[mo_p][mo_p];
            double F_q = F_MO[mo_q][mo_q];
            if (F_p > F_q) {
                std::swap(last_all_shifts_[mo_p], last_all_shifts_[mo_q]);
                last_inverted_pairs_.push_back({p, q, F_p, F_q});
            }
        }

        // Virtual shift
        double virt_shift = (n_active + 1) * shift;
        for (int v = first_virt; v < N; ++v) last_all_shifts_[v] = virt_shift;

        // Apply shifts
        for (int i = 0; i < N; ++i) F_MO[i][i] += last_all_shifts_[i];

        return shift;
    }

    /**
     * @brief Post-diag: phase fix, eigenvector reordering, intrusion diagnostic, eigenvalue restore.
     *
     * Eigenvector reordering (SwapOrbs): After Fock diagonalization, eigenvectors
     * may be permuted relative to original MO ordering. For each orbital i
     * (core + active), find which eigenvector column has its max component at
     * position i, and swap it into column i. This prevents catastrophic orbital
     * mixing that destroys FON pair assignments.
     *
     * Reference: Filatov's SwapOrbs() in reks.cpp:775-803.
     */
    inline MixingResult post_diag(double** U, double* eps, int N, int Ncore, const std::vector<int>& active_indices,
                                  const ConvergenceState& /*state*/, int debug) {
        // Phase fix: ensure diagonal of U > 0
        for (int j = 0; j < N; ++j) {
            if (U[j][j] < 0.0) {
                for (int i = 0; i < N; ++i) {
                    U[i][j] = -U[i][j];
                }
            }
        }

        // Eigenvector reordering (SwapOrbs):
        // For each orbital i = 0..last_active, find which eigenvector column j
        // has its max absolute component at row i, meaning eigenvector j most
        // resembles original MO i. If j != i, swap columns i and j.
        //
        // Filatov iterates eigenvectors and finds where each has its max component.
        // We iterate target positions and find which column belongs there.
        // Both approaches are greedy; this one directly ensures slot i gets the
        // right eigenvector.
        MixingResult result;
        int last_reorder = active_indices.empty() ? Ncore - 1 : active_indices.back();
        for (int i = 0; i <= last_reorder; ++i) {
            // Find which column j (>= i) has max |U[i][j]| -- i.e., which
            // eigenvector has the largest component at position i
            int best_j = i;
            double best_val = std::abs(U[i][i]);
            for (int j = i + 1; j < N; ++j) {
                double val = std::abs(U[i][j]);
                if (val > best_val) {
                    best_val = val;
                    best_j = j;
                }
            }
            if (best_j != i) {
                // Swap columns i and best_j of U
                for (int k = 0; k < N; ++k) {
                    double tmp = U[k][i];
                    U[k][i] = U[k][best_j];
                    U[k][best_j] = tmp;
                }
                // Swap eigenvalues and their associated shifts
                std::swap(eps[i], eps[best_j]);
                if (!last_all_shifts_.empty()) std::swap(last_all_shifts_[i], last_all_shifts_[best_j]);

                ++result.n_swaps;
            }
            // Phase fix after swap: ensure U[i][i] > 0
            if (U[i][i] < 0.0) {
                for (int k = 0; k < N; ++k) U[k][i] = -U[k][i];
            }
        }

        // Extract max active-nonactive mixing (after reordering)
        if (active_indices.empty()) return result;
        int first_virt = active_indices.back() + 1;
        for (int a : active_indices) {
            double max_mix = 0.0;
            int max_j = -1;
            for (int j = 0; j < N; ++j) {
                if (j == a) continue;
                if (std::abs(U[a][j]) > max_mix) {
                    max_mix = std::abs(U[a][j]);
                    max_j = j;
                }
            }
            if (max_mix > result.max_active_mixing) {
                result.max_active_mixing = max_mix;
                result.max_mixing_target = max_j;
                result.mixing_is_virtual = (max_j >= first_virt);
            }
            if (debug >= 1 && max_mix > 0.1) {
                const char* block = (max_j < Ncore) ? "core" : (max_j >= first_virt) ? "virt" : "active";
                (void)block;  // used below
            }
        }

        // Restore eigenvalues by undoing staircase shift from pre_diag.
        // last_all_shifts_ tracks swaps from SwapOrbs, so each position
        // gets the correct undo regardless of eigenvector reordering.
        if (last_shift_ > 0.0) {
            for (int i = 0; i < N; ++i) eps[i] -= last_all_shifts_[i];
            last_shift_ = 0.0;
        }

        // Save diagnostics for adaptive shift feedback in next pre_diag call
        prev_max_mix_ = result.max_active_mixing;
        prev_n_swaps_ = result.n_swaps;

        return result;
    }

    /// Current adaptive shift value (read-only accessor for diagnostics)
    double adaptive_shift() const { return adaptive_shift_; }

    /// Enable/disable adaptive decay of the staircase shift.
    /// When false, compute_adaptive_shift() returns user_shift unchanged
    /// (fixed staircase driven by the LEVEL_SHIFT input option).
    void set_adaptive(bool enabled) { adaptive_enabled_ = enabled; }

   private:
    /**
     * @brief Compute adaptive level shift based on convergence feedback.
     *
     * Uses max_mix and n_swaps from the PREVIOUS post_diag as the control signal.
     * The shift decays when orbitals are stable (max_mix < 0.15, no swaps),
     * and increases if scrambling is detected (max_mix > 0.3 or swaps > 0).
     *
     * Decay rate depends on how suppressed the mixing is:
     *   max_mix < 0.001 -> factor 0.5 (shift way too large)
     *   max_mix < 0.01  -> factor 0.7 (still too suppressed)
     *   max_mix < 0.05  -> factor 0.85 (approaching optimal)
     *   max_mix < 0.15  -> factor 0.95 (near optimal)
     *
     * The feedback loop is self-correcting: if shift drops too fast, max_mix
     * increases in the next iteration, which slows the decay.
     *
     * @param iter       Current SCF iteration
     * @param user_shift User-specified LEVEL_SHIFT (ceiling for adaptive shift)
     * @return Effective shift to use for staircase
     */
    double compute_adaptive_shift(int iter, double user_shift) {
        // No shift requested -> no adaptive shift
        if (user_shift <= 0.0) {
            adaptive_shift_ = 0.0;
            return 0.0;
        }

        // Adaptive decay disabled (LEVEL_SHIFT_ADAPT=false):
        // hold the staircase at the user-specified value for every iteration.
        if (!adaptive_enabled_) {
            adaptive_shift_ = user_shift;
            adaptive_initialized_ = true;
            return user_shift;
        }

        // First call or early iterations: use full user shift
        if (iter <= 3 || !adaptive_initialized_) {
            adaptive_shift_ = user_shift;
            adaptive_initialized_ = true;
            return adaptive_shift_;
        }

        double prev_shift = adaptive_shift_;

        // Classify stability from previous iteration's post_diag results
        bool stable = (prev_n_swaps_ == 0) && (prev_max_mix_ < 0.15);
        bool scrambled = (prev_n_swaps_ > 0) || (prev_max_mix_ > 0.30);

        if (stable) {
            // Decay: rate depends on how over-suppressed the mixing is
            double decay;
            if (prev_max_mix_ < 0.001)
                decay = 0.5;  // shift way too large, halve it
            else if (prev_max_mix_ < 0.01)
                decay = 0.7;  // still too suppressed
            else if (prev_max_mix_ < 0.05)
                decay = 0.85;  // approaching optimal range
            else
                decay = 0.95;  // near optimal, slow decay

            adaptive_shift_ *= decay;
        } else if (scrambled) {
            // Safety increase: revert toward user value
            adaptive_shift_ = std::min(adaptive_shift_ * 1.5, user_shift);
        }
        // else: hold steady (0.15 <= max_mix <= 0.30, no swaps)

        // Bounds: floor prevents numerical issues, ceiling prevents exceeding user value.
        // Floor of 0.1 ensures the staircase shift always exceeds typical
        // active-virtual Fock gaps at dissociation (~0.01-0.05), preventing
        // orbital scrambling from V_xc-amplified density changes.
        const double shift_floor = 0.01;
        adaptive_shift_ = std::max(adaptive_shift_, shift_floor);
        adaptive_shift_ = std::min(adaptive_shift_, user_shift);

        return adaptive_shift_;
    }

    double last_shift_ = 0.0;                        ///< Shift magnitude applied in pre_diag
    std::vector<double> last_all_shifts_;            ///< Per-MO shifts (swapped with eigenvectors in post_diag)
    std::vector<InvertedPair> last_inverted_pairs_;  ///< Pairs with inverted Fock diag
    bool inversion_ever_detected_ = false;           ///< Sticky: once true, stays true

    // Adaptive shift state
    double adaptive_shift_ = 0.0;        ///< Current adaptive shift value
    bool adaptive_initialized_ = false;  ///< First-call flag
    bool adaptive_enabled_ = true;       ///< LEVEL_SHIFT_ADAPT: when false, staircase is fixed at user_shift
    double prev_max_mix_ = 1.0;          ///< max_mix from previous post_diag (init=1.0 = conservative)
    int prev_n_swaps_ = 0;               ///< n_swaps from previous post_diag
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_CONVERGENCE_H
