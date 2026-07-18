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

#ifndef REKS_DIIS_CONTROLLER_H
#define REKS_DIIS_CONTROLLER_H

#include "reks_diis_config.h"
#include "reks_diis_monitors.h"
#include "reks_diis_adapters.h"

#include <memory>
#include <vector>

namespace psi {
namespace reks {

/// Composed monitor verdict: rewind and restart may co-fire (rewind first);
/// switch_formulation excludes both.
struct ResolvedAction {
    bool        switch_formulation = false;
    bool        rewind = false;
    bool        restart = false;
    const char* reason = "";
};

/// Owns the Axis-B monitors; routes each iteration's solve through the engine adapter selected
/// by formulation (CFM vs ORBITAL).
class DiisController {
   public:
    void configure(const DiisConfig& cfg) {
        monitors_.clear();
        monitors_.add(std::make_unique<VerdictMonitor>(cfg.mon_verdict, cfg.verdict_rho,
                                                       cfg.verdict_rewind_streak, cfg.mon_grace,
                                                       cfg.mon_progress_eps));
        monitors_.add(std::make_unique<CycleMonitor>(cfg.mon_cycle, cfg.cycle_window,
                                                     cfg.cycle_cap_streak, cfg.mon_progress_eps));
    }

    /// Non-owning: both adapters must outlive the controller.
    void bind(CfmAdapter* cfm, OrbAdapter* orb) {
        cfm_ = cfm;
        orb_ = orb;
        active_ = cfm;
    }

    void select(bool orbital) {
        active_ = orbital ? static_cast<IEngineAdapter*>(orb_) : static_cast<IEngineAdapter*>(cfm_);
    }

    IEngineAdapter* active() const { return active_; }

    /// RESTART_BASE_MAP if any structural trigger fires; the check order sets only the reason label.
    MonitorAction pre_step_directive(bool swap_detected, bool ipr_guard_fires,
                                     bool basin_transition) const {
        if (basin_transition) return {MonitorVerdict::RESTART_BASE_MAP, "basin-transition"};
        if (swap_detected) return {MonitorVerdict::RESTART_BASE_MAP, "orbital-swap"};
        if (ipr_guard_fires) return {MonitorVerdict::RESTART_BASE_MAP, "ipr-basin"};
        return {};
    }

    StepResult step(const StepContext& ctx) { return active_->run_step(ctx); }

    void arm() { monitors_.arm_all(); }

    /// reason keeps the first verdict fired; SWITCH_FORMULATION overrides it.
    ResolvedAction review(const TrajectoryView& t) {
        ResolvedAction r;
        for (const MonitorAction& a : monitors_.review(t)) {
            switch (a.verdict) {
                case MonitorVerdict::SWITCH_FORMULATION:
                    r.switch_formulation = true;
                    r.reason = a.reason;
                    break;
                case MonitorVerdict::REWIND_TO_BEST:
                    r.rewind = true;
                    if (r.reason[0] == '\0') r.reason = a.reason;
                    break;
                case MonitorVerdict::RESTART_BASE_MAP:
                    r.restart = true;
                    if (r.reason[0] == '\0') r.reason = a.reason;
                    break;
                case MonitorVerdict::CONTINUE:
                    break;
            }
        }
        if (r.switch_formulation) {
            r.rewind = false;
            r.restart = false;
        }
        return r;
    }

   private:
    MonitorList     monitors_;
    CfmAdapter*     cfm_ = nullptr;
    OrbAdapter*     orb_ = nullptr;
    IEngineAdapter* active_ = nullptr;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_CONTROLLER_H
