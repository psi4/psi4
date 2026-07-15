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

#ifndef REKS_DIIS_OUTCOME_H
#define REKS_DIIS_OUTCOME_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace psi {
namespace reks {

/// Outcome-state authority for the GVB-DIIS driver: the per-step energy-descent veto input
/// (Fletcher-Leyffer 2002 filter acceptance; Host et al. 2008 SCF energy acceptance), the
/// energy-band departure adjudicator (basin transition B vs localization signature S), and the
/// restart budget (determinism argument). Queries only -- it emits no directives; the controller
/// stays the trajectory-decision authority, the driver the execution authority. S and B are
/// COMPUTED predicates on the current observation, never stored state.
///
///   band = max(tau_E, g_best^2 / (2 B_floor))   energy resolution of the floor
///   B    = (E_sa <= E_best - band) AND (fon_disp >= theta_f)
///   S    = (E_sa <  E_best - band) AND (fon_disp <  theta_f)
///          AND (g_best^2 / (2 B_floor) <= tau_E)          [stationary-grade best]
/// Both are false while best is unset.
class OutcomeGuard {
   public:
    void configure(double tau_E, double theta_f, double B_floor, int latch_grace,
                   int restart_budget, double progress_eps) {
        tau_e_ = tau_E;
        theta_f_ = theta_f;
        b_floor_ = B_floor;
        latch_grace_ = latch_grace;
        restart_budget_ = restart_budget;
        progress_eps_ = progress_eps;
    }

    /// Re-init at GVB-DIIS activation.
    void arm() {
        prev_e_sa_ = nan_();
        best_e_sa_ = 0.0;
        best_gorb_mirror_ = -1.0;
        basin_latch_ = false;
        latch_clear_streak_ = 0;
        b_fire_count_ = 0;
        restarts_since_improvement_ = 0;
        have_cur_ = false;
        cur_e_sa_ = nan_();
        cur_fon_disp_ = 0.0;
        cur_gorb_ = 0.0;
        iteration_ = 0;
    }

    /// Per-iteration observation (null steps included): rolls prev_e_sa_ to the previous frame's
    /// E_SA and advances the latch clock (latch clears after B false for latch_grace iterations).
    void observe(double E_sa, double fon_disp, double gorb, int iteration) {
        if (have_cur_) prev_e_sa_ = cur_e_sa_;
        cur_e_sa_ = E_sa;
        cur_fon_disp_ = fon_disp;
        cur_gorb_ = gorb;
        iteration_ = iteration;
        have_cur_ = true;
        if (basin_latch_) {
            if (b_raw()) {
                latch_clear_streak_ = 0;
            } else if (++latch_clear_streak_ >= latch_grace_) {
                basin_latch_ = false;
                latch_clear_streak_ = 0;
            }
        }
    }

    /// Best mirrors + the improvement clock: a sufficient decrease of best (F2 test) resets the
    /// restart budget.
    void on_capture(double E_sa, double gorb) {
        if (best_gorb_mirror_ >= 0.0 && gorb <= (1.0 - progress_eps_) * best_gorb_mirror_)
            restarts_since_improvement_ = 0;
        best_e_sa_ = E_sa;
        best_gorb_mirror_ = gorb;
    }

    /// B-execution notification: best invalidated, latch set, budget reset (the new basin gets
    /// the full recovery machinery).
    void on_best_invalidated() {
        best_e_sa_ = 0.0;
        best_gorb_mirror_ = -1.0;
        basin_latch_ = true;
        latch_clear_streak_ = 0;
        ++b_fire_count_;
        restarts_since_improvement_ = 0;
    }

    /// A monitor-driven restart executed without sufficient improvement of best (S-refusal
    /// restarts count too).
    void on_monitor_restart() { ++restarts_since_improvement_; }

    /// F4 quiescence: monitor verdicts are silenced once the budget is exhausted.
    bool budget_exhausted() const { return restarts_since_improvement_ >= restart_budget_; }

    /// Veto input: genuine SA-energy descent beyond the gate resolution vs the previous frame.
    bool energy_descent() const {
        return have_cur_ && !std::isnan(prev_e_sa_) && cur_e_sa_ <= prev_e_sa_ - tau_e_;
    }

    /// B AND latch clear: execute the basin-transition re-baseline.
    bool basin_transition_fire() const { return b_raw() && !basin_latch_; }

    /// S: FON-silent departure below a stationary-grade best.
    bool localization_signature() const { return s_raw(); }

    /// Capture refusal: S holds, or a B-true iteration of a latched transition.
    bool refuse_capture() const { return s_raw() || (basin_latch_ && b_raw()); }

    int b_fire_count() const { return b_fire_count_; }
    int restarts_since_improvement() const { return restarts_since_improvement_; }

   private:
    static double nan_() { return std::numeric_limits<double>::quiet_NaN(); }

    bool best_set() const { return best_gorb_mirror_ >= 0.0; }

    /// Energy resolution of the floor: quadratic-model content of the best residual gradient
    /// with the solver's own floored curvature.
    double band() const {
        return std::max(tau_e_, best_gorb_mirror_ * best_gorb_mirror_ / (2.0 * b_floor_));
    }

    bool b_raw() const {
        return have_cur_ && best_set() && cur_e_sa_ <= best_e_sa_ - band() &&
               cur_fon_disp_ >= theta_f_;
    }

    bool s_raw() const {
        return have_cur_ && best_set() && cur_e_sa_ < best_e_sa_ - band() &&
               cur_fon_disp_ < theta_f_ &&
               best_gorb_mirror_ * best_gorb_mirror_ / (2.0 * b_floor_) <= tau_e_;
    }

    // configuration
    double tau_e_ = 1e-7;
    double theta_f_ = 0.1;
    double b_floor_ = 0.1;
    int    latch_grace_ = 3;
    int    restart_budget_ = 2;
    double progress_eps_ = 1e-2;

    // outcome state
    double prev_e_sa_ = std::numeric_limits<double>::quiet_NaN();
    double best_e_sa_ = 0.0;
    double best_gorb_mirror_ = -1.0;
    bool   basin_latch_ = false;
    int    latch_clear_streak_ = 0;
    int    b_fire_count_ = 0;
    int    restarts_since_improvement_ = 0;

    // current observation
    bool   have_cur_ = false;
    double cur_e_sa_ = std::numeric_limits<double>::quiet_NaN();
    double cur_fon_disp_ = 0.0;
    double cur_gorb_ = 0.0;
    int    iteration_ = 0;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_OUTCOME_H
