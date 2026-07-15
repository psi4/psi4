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

#ifndef REKS_DIIS_CONFIG_H
#define REKS_DIIS_CONFIG_H

namespace psi {
namespace reks {

/// Shared GVB-DIIS configuration, read ONCE from options. The invariant core, per-adapter, and
/// Axis-A fields are handed to BOTH engines (CFM + ORBITAL); the Axis-B monitor fields configure
/// the controller's monitors; the outcome fields (mon_grace, mon_progress_eps, fon_branch_tol,
/// restart_budget) are also consumed by the driver's OutcomeGuard. read_options.cc is the single
/// source of user intent; each option overwrites the matching field, then
/// assemble_conditioning_chain() instantiates only the enabled Axis-A policies.
struct DiisConfig {
    // --- invariant core ---
    int    max_vectors   = 10;      ///< ring buffer capacity (DIIS_MAX_VECS)
    double e_max         = 1e10;    ///< skip DIIS if max|error| > e_max (effectively off)
    int    gvb_diis_start = 3;      ///< SCF iteration to start GVB-DIIS (burn-in before)
    enum class Formulation { CFM, ORBITAL } formulation = Formulation::ORBITAL;

    // --- per-adapter (engine-specific) ---
    double level_shift   = 1.0;     ///< CFM: gap between adjacent shells in F^D diagonal
    double B_floor       = 0.1;     ///< Newton-step denominator floor (both engines)

    // --- Axis A: conditioning chain (all ON; identity on a healthy Gram) ---
    bool   cond_angle_filter = true;  ///< enable Pollock-Rebholz angle filter (+ Chupin stale)
    double angle_tol     = 0.1;       ///< c_s: min sin(angle to kept span) to keep a vector
    double stale_delta   = 1e-4;      ///< Chupin stale-drop: drop error >= 1/delta x newest (0 off)
    double kappa_bypass  = 1e9;       ///< cond(F) bit-identity bypass boundary; above it -> engaged
    double svd_rcond     = 1e-8;      ///< engaged SVD-on-F singular-value truncation
    double coeff_norm_max = 1e3;      ///< |c|^2 length bound; above it a bypassed solve re-conditions
    bool   cond_tikhonov = true;      ///< enable Tikhonov ridge policy on the engaged SVD path
    double tikhonov_scale = 0.0;      ///< engaged ridge magnitude (0 = off; self-gating, no ridge)

    // --- ORB step safety (Pade-expm bounds; carried verbatim) ---
    double max_step_kappa = 0.5;      ///< cap on |kappa^opt[i]|
    bool   two_level_saturation = true;  ///< per-pair 2-level eigenvector-angle step bound

    // --- Axis B + A9: restart monitors (PROVISIONAL defaults, preserve current behavior; the
    //     production default is an OUTPUT of measurement stage M-B, NOT asserted here) ---
    bool   mon_verdict     = true;    ///< A9 post-hoc verdict (REKS_GVB_ROBUST_VERDICT)
    double verdict_rho     = 1.5;     ///< A9 trip ratio: rewind if gorb > rho * prev_gorb
    int    verdict_rewind_streak = 3; ///< consecutive A9 rewinds w/o a new best before escalate-restart
    int    mon_grace       = 3;       ///< verdict grace after any event + nonmonotone reference depth M
    double mon_progress_eps = 1e-2;   ///< sufficient-decrease progress: gorb <= (1-eps) * best_gorb
    double fon_branch_tol   = 0.1;    ///< theta_f: endpoint FON displacement of a branch transition
    int    restart_budget   = 2;      ///< monitor restarts without sufficient improvement before quiesce
    bool   floor_accept     = false;  ///< stationary-floor acceptance channel (path not implemented)
    bool   mon_cycle       = true;    ///< no-progress / cap-streak restart monitor
    int    cycle_window    = 12;      ///< no-progress window: iters without a new best before restart
    double cycle_stall_tol = 1e-7;    ///< superseded by cycle_window (exposed; unused by the monitor)
    int    cycle_stall_max = 5;       ///< superseded by cycle_window (exposed; unused by the monitor)
    int    cycle_cap_streak = 3;      ///< consecutive step-cap fires before restart
    double orb_base_map_damp = 0.6;   ///< ORB re-anchored base-map damping alpha [D5]
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_CONFIG_H
