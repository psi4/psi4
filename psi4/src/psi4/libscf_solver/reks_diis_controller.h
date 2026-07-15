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

/// The trajectory verdicts, composed under the fixed rewind-before-restart rule (Section 2.3).
/// SWITCH_FORMULATION is exclusive: it suppresses REWIND/RESTART for the iteration it fires.
struct ResolvedAction {
    bool        switch_formulation = false;
    bool        rewind = false;
    bool        restart = false;
    const char* reason = "";
};

/// Owns the Axis-B monitor list + the engine adapters, selects the active adapter by formulation,
/// and runs the collapsed solve (build/store/solve/apply through the active adapter). The driver is
/// engine-blind: it hands over a StepContext and reads back a StepResult / ResolvedAction.
class DiisController {
   public:
    /// (Re)build the monitor list from config. mon_verdict carries REKS_GVB_ROBUST_VERDICT.
    void configure(const DiisConfig& cfg) {
        monitors_.clear();
        monitors_.add(std::make_unique<VerdictMonitor>(cfg.mon_verdict, cfg.verdict_rho,
                                                       cfg.verdict_rewind_streak, cfg.mon_grace,
                                                       cfg.mon_progress_eps));
        monitors_.add(std::make_unique<CycleMonitor>(cfg.mon_cycle, cfg.cycle_window,
                                                     cfg.cycle_cap_streak, cfg.mon_progress_eps));
    }

    /// Bind the two engine adapters (owned by the driver, stable member addresses).
    void bind(CfmAdapter* cfm, OrbAdapter* orb) {
        cfm_ = cfm;
        orb_ = orb;
        active_ = cfm;
    }

    /// Select the active adapter for this iteration's solve (ORBITAL vs CFM).
    void select(bool orbital) {
        active_ = orbital ? static_cast<IEngineAdapter*>(orb_) : static_cast<IEngineAdapter*>(cfm_);
    }

    /// The active adapter -- for the driver's wavefunction landing (snapshot/restore/on_rewind/restart).
    IEngineAdapter* active() const { return active_; }

    /// Structural pre-step directive (Section 2.4): an orbital swap, the IPR basin guard, and the
    /// outcome guard's basin-transition re-baseline all demand an idempotent history flush +
    /// re-anchor. Evaluated BEFORE the monitor review; structural provenance is this code path,
    /// never a monitor verdict.
    MonitorAction pre_step_directive(bool swap_detected, bool ipr_guard_fires,
                                     bool basin_transition) const {
        if (basin_transition) return {MonitorVerdict::RESTART_BASE_MAP, "basin-transition"};
        if (swap_detected) return {MonitorVerdict::RESTART_BASE_MAP, "orbital-swap"};
        if (ipr_guard_fires) return {MonitorVerdict::RESTART_BASE_MAP, "ipr-basin"};
        return {};
    }

    /// The collapsed solve: build payload + error, store, solve, apply through the active adapter.
    StepResult step(const StepContext& ctx) { return active_->run_step(ctx); }

    /// Re-init per-SCF monitor detection state at DIIS activation.
    void arm() { monitors_.arm_all(); }

    /// Run every monitor and compose the verdicts. SWITCH is exclusive and highest; otherwise a
    /// REWIND is scheduled before a RESTART so a co-fire rewinds-to-best then restarts from there.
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
