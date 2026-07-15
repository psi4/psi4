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

#ifndef REKS_DIIS_MONITORS_H
#define REKS_DIIS_MONITORS_H

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

namespace psi {
namespace reks {

/// Trajectory-side restart verdicts (Axis B + A9). Ordered by the fixed compose rule:
/// SWITCH is exclusive and highest; a REWIND runs before a RESTART.
enum class MonitorVerdict { CONTINUE, REWIND_TO_BEST, RESTART_BASE_MAP, SWITCH_FORMULATION };

/// One monitor's decision. reason is a static string for the debug log.
struct MonitorAction {
    MonitorVerdict verdict = MonitorVerdict::CONTINUE;
    const char*    reason  = "";
};

/// Read-only view of the iteration trajectory handed to each monitor. Carries error-based merits
/// (gorb, err_max), step flags, and the outcome layer's energy-descent veto bit. Energy is never
/// a selection merit: no energy magnitude enters extrapolation or state selection; the veto only
/// marks a genuinely descending iteration as non-trip (Fletcher-Leyffer 2002 filter acceptance --
/// sufficient improvement in either measure).
struct TrajectoryView {
    int    iteration = 0;
    double gorb = 0.0;          ///< ||g_orb|| at the current iterate (result of the previous step)
    double prev_gorb = -1.0;    ///< ||g_orb|| at the previous iterate
    double best_gorb = -1.0;    ///< lowest gorb seen this SCF (-1 = unset)
    double err_max = 0.0;       ///< max |error component| of the previous step
    bool   prev_did_extrap = false;
    bool   best_available = false;
    bool   cap_fired = false;   ///< ORB step cap fired on the previous step (ORB-only signal)
    int    last_rollback_iter = -100;  ///< last executed rewind/restart/switch event
    bool   orbital_active = false;
    bool   energy_descent = false;  ///< E_SA descent beyond tau_E this step (outcome-guard veto)
};

/// Trajectory-side monitor port. review() is a pure decision on the trajectory: it never touches
/// orbitals, FONs, or history (a monitor may update only its own detection bookkeeping).
class IRestartMonitor {
   public:
    virtual ~IRestartMonitor() = default;
    virtual MonitorAction review(const TrajectoryView& t) = 0;
    virtual void arm() {}                       ///< re-init per-SCF detection state at activation
    virtual const char* name() const = 0;
};

/// A9 post-hoc verdict (Toth-Kelley 2015 safeguarded acceleration; Pulay 1982 restart-on-error-
/// increase): an extrapolated step that raises ||g_orb|| beyond rho * max(gorb over the last M
/// iterates) is diverging -> rewind to the best iterate (nonmonotone reference, Grippo,
/// Lampariello & Lucidi 1986). No verdict inside the grace window after any executed
/// rewind/restart/switch: the history refills at one vector per iteration (count=1 plain step,
/// count=2..3 extrapolation), so the verdict resumes at the first step with a functioning
/// subspace. A run of streak_max consecutive rewinds without a new best is a stuck limit cycle:
/// escalate to RESTART_BASE_MAP so the driver re-anchors from best instead of re-entering the
/// same diverging step. M = grace (one transient's worth of memory).
class VerdictMonitor final : public IRestartMonitor {
   public:
    VerdictMonitor(bool enabled, double rho, int streak_max, int grace, double progress_eps)
        : enabled_(enabled), rho_(rho), streak_max_(streak_max), grace_(grace),
          progress_eps_(progress_eps) {}

    void arm() override {
        rewind_streak_ = 0;
        ring_.clear();
    }

    MonitorAction review(const TrajectoryView& t) override {
        // Sufficient decrease (Zhang-O'Donoghue-Boyd 2020), not mere strict decrease.
        if (t.best_available && t.gorb <= (1.0 - progress_eps_) * t.best_gorb) rewind_streak_ = 0;
        // Energy-descent veto (decision-level): a genuinely descending step is non-trip; no
        // rewind_streak_ drift, the gorb still enters the nonmonotone reference.
        if (t.energy_descent) {
            push_ring(t.gorb);
            return {};
        }
        double ref = -1.0;
        for (double g : ring_) ref = std::max(ref, g);
        const bool trip = enabled_ && t.prev_did_extrap &&
                          t.iteration > t.last_rollback_iter + grace_ && ref > 0.0 &&
                          t.best_available && t.gorb > rho_ * ref;
        push_ring(t.gorb);
        if (!trip) return {};
        if (++rewind_streak_ >= streak_max_) {  // repeated futile rewinds -> restart the base map
            rewind_streak_ = 0;
            return {MonitorVerdict::RESTART_BASE_MAP, "rewind-streak"};
        }
        return {MonitorVerdict::REWIND_TO_BEST, "gorb increase beyond rho"};
    }
    const char* name() const override { return "A9-verdict"; }

   private:
    void push_ring(double g) {
        ring_.push_back(g);
        if (static_cast<int>(ring_.size()) > grace_) ring_.erase(ring_.begin());
    }

    bool   enabled_;
    double rho_;
    int    streak_max_;
    int    grace_;
    double progress_eps_;
    int    rewind_streak_ = 0;
    std::vector<double> ring_;  ///< last M observed gorbs (M = grace); the nonmonotone reference
};

/// Error-based no-progress / cap-streak restart monitor (Toth-Kelley 2015 bounded-progress window;
/// Pratapa-Suryanarayana 2015 and Zhang-ODonoghue-Boyd 2020 no-progress restart). Two cap-
/// INDEPENDENT-plus-cap triggers, both emitting RESTART_BASE_MAP (re-anchored damped restart from
/// best):
///   - no-progress: no new lowest gorb for `window` consecutive iterations (a stalled fixed point,
///     the dominant failure; fires for CFM and ORB).
///   - cap-streak: a run of ORB Pade-expm step-cap fires (ORB-only signal; inert for CFM).
class CycleMonitor final : public IRestartMonitor {
   public:
    CycleMonitor(bool enabled, int window, int cap_streak, double progress_eps)
        : enabled_(enabled), window_(window), cap_streak_max_(cap_streak),
          progress_eps_(progress_eps) {}

    void arm() override {
        no_progress_count_ = 0;
        cap_streak_ = 0;
    }

    MonitorAction review(const TrajectoryView& t) override {
        if (!enabled_) return {};

        // Energy-descent veto (decision-level): descent is progress; no verdict, cap-streak
        // trigger included (no streak increment).
        if (t.energy_descent) {
            no_progress_count_ = 0;
            return {};
        }

        // Consecutive step-cap fires: extrapolation repeatedly hitting the Pade-expm bound.
        cap_streak_ = t.cap_fired ? cap_streak_ + 1 : 0;
        if (cap_streak_ >= cap_streak_max_) {
            cap_streak_ = 0;
            return {MonitorVerdict::RESTART_BASE_MAP, "cap-streak"};
        }

        // No-progress window: sufficient decrease below best (Zhang-O'Donoghue-Boyd 2020) resets
        // the counter; W iterations without one is a stalled fixed point (a converging run beats
        // the 1% test on at least one iteration per window).
        const bool progress = !t.best_available || t.gorb <= (1.0 - progress_eps_) * t.best_gorb;
        no_progress_count_ = progress ? 0 : no_progress_count_ + 1;
        if (no_progress_count_ >= window_) {
            no_progress_count_ = 0;
            return {MonitorVerdict::RESTART_BASE_MAP, "no-progress"};
        }
        return {};
    }
    const char* name() const override { return "cycle"; }

   private:
    bool   enabled_;
    int    window_;
    int    cap_streak_max_;
    double progress_eps_;
    int    no_progress_count_ = 0;
    int    cap_streak_ = 0;
};

/// Ordered set of enabled monitors. review() runs each and returns every verdict; the caller
/// (DiisController) composes them under the fixed rewind-before-restart rule.
class MonitorList {
   public:
    void add(std::unique_ptr<IRestartMonitor> m) { monitors_.push_back(std::move(m)); }
    void clear() { monitors_.clear(); }

    std::vector<MonitorAction> review(const TrajectoryView& t) {
        std::vector<MonitorAction> out;
        out.reserve(monitors_.size());
        for (auto& m : monitors_) out.push_back(m->review(t));
        return out;
    }
    void arm_all() {
        for (auto& m : monitors_) m->arm();
    }

   private:
    std::vector<std::unique_ptr<IRestartMonitor>> monitors_;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_MONITORS_H
