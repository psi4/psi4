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

struct DiisConfig {
    int    max_vectors   = 10;      ///< ring buffer capacity (DIIS_MAX_VECS)
    double e_max         = 1e10;    ///< skip DIIS if max|error| > e_max (effectively off)

    double level_shift   = 1.0;     ///< CFM: F^g[i][i] = i * level_shift, 0-based MO index
    double B_floor       = 0.1;     ///< Newton-step denominator floor: denom = -max(|B|, B_floor)

    // Conditioning chain.
    bool   cond_angle_filter = true;  ///< Pollock-Rebholz angle filter (+ Chupin stale-drop)
    double angle_tol     = 0.1;       ///< c_s: min sin(angle to kept span) to keep a vector
    double stale_delta   = 1e-4;      ///< Chupin stale-drop: drop error >= newest/sqrt(delta) (0 off)
    double kappa_bypass  = 1e9;       ///< decision cond(E) bypass boundary (raw-E SVD); above it -> engaged
    double svd_rcond     = 1e-8;      ///< engaged SVD on F: drops sigma_k/sigma_max < svd_rcond
    double coeff_norm_max = 1e3;      ///< universal |c|^2 bound on every solve; trip -> escalation ladder
    bool   cond_tikhonov = true;      ///< Tikhonov ridge policy on the engaged SVD path
    double tikhonov_scale = 0.0;      ///< engaged ridge magnitude; 0 -> delta = 0 (no ridge)

    // ORB step bounds.
    double max_step_kappa = 0.5;      ///< cap on |kappa^opt[i]|
    bool   two_level_saturation = true;  ///< per-rotation 2-level eigenvector-angle step bound

    // Restart monitors.
    bool   mon_verdict     = true;    ///< A9 post-hoc verdict (REKS_GVB_ROBUST_VERDICT)
    double verdict_rho     = 1.5;     ///< A9 trip ratio: rewind if gorb > rho * max(gorb over last mon_grace iters)
    int    verdict_rewind_streak = 3; ///< consecutive A9 trips w/o sufficient decrease -> escalate-restart
    int    mon_grace       = 3;       ///< verdict grace after any event + nonmonotone reference depth M
    double mon_progress_eps = 1e-2;   ///< sufficient-decrease progress: gorb <= (1-eps) * best_gorb
    double fon_branch_tol   = 0.1;    ///< theta_f: min FON displacement (vs best) of a branch transition
    int    restart_budget   = 2;      ///< monitor restarts without sufficient improvement before quiesce
    bool   mon_cycle       = true;    ///< no-progress / cap-streak restart monitor
    int    cycle_window    = 12;      ///< no-progress window: iters without sufficient decrease before restart
    int    cycle_cap_streak = 3;      ///< consecutive step-cap fires before restart
    double orb_base_map_damp = 0.6;   ///< ORB re-anchored base-map damping alpha
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_CONFIG_H
