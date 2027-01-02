/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#include "reks_fon_step.h"

#include "reks_objectives.h"
#include "reks_report_level.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace psi {
namespace reks {

using report::reports;

void FonStep::configure(const MicroSolverConfig& cfg, double boundary_skin, double fon_min) {
    cfg_ = cfg;
    cfg_.lower_bound = fon_min;
    cfg_.upper_bound = 2.0 - fon_min;
    boundary_skin_ = boundary_skin;
    fon_min_ = fon_min;
}

void FonStep::relax(const FonStepContext& ctx) {
    timer_on("REKS: gvb_fon_step");

    const int n_sec = ctx.sa_cassette.n_sectors();
    const int n_gen = ctx.sa_cassette.n_generations();
    const int P = static_cast<int>(ctx.sa_cassette.geminals_active_gen(0).size());

    if (!initialized_) {
        // No active n-geminal (e.g. OSS-only pool): no n-FON to solve, and no zero-size DSYEV.
        if (P == 0) {
            initialized_ = true;
            timer_off("REKS: gvb_fon_step");
            return;
        }

        // Per-sector gen-0 seed: multi-start (all-1.0 vs GVB-PP CI), preferring the
        // interior minimum over a boundary basin.
        for (int sec = 0; sec < n_sec; ++sec) {
            const int P_s = static_cast<int>(ctx.sa_cassette.geminals_active(sec, 0).size());
            if (P_s == 0) continue;

            if (reports(4) && n_sec > 1)
                outfile->Printf("  [GVB-FON] iter=%d sector %d init\n", ctx.iteration, sec);

            auto snap = std::make_shared<reks::studio::FONSnapshot>(ctx.reel.fon_state[sec]);
            auto obj  = reks::build_geminal_objective(sec, 0, ctx.sa_cassette, snap, ctx.reel.E_L);
            reks::FONMicroSolver init_solver(P_s);

            auto is_boundary = [&](const std::vector<double>& f) {
                for (int p = 0; p < P_s; ++p)
                    if (std::min(f[p], 2.0 - f[p]) <= boundary_skin_) return true;
                return false;
            };

            std::vector<std::vector<double>> starts;
            starts.push_back(std::vector<double>(P_s, 1.0));
            auto fon_ci = reks::fon_init_from_ci(sec, ctx.sa_cassette, ctx.reel.E_L, ctx.iteration,
                                                 /*narrate=*/false);
            if (static_cast<int>(fon_ci.size()) == P_s) {
                bool different = false;
                for (int p = 0; p < P_s; ++p)
                    if (std::abs(fon_ci[p] - 1.0) > 1e-6) { different = true; break; }
                if (different) starts.push_back(fon_ci);
            }

            std::vector<double> best_interior_fon;
            double best_interior_E = std::numeric_limits<double>::infinity();
            std::vector<double> best_any_fon = starts[0];
            double best_any_E = std::numeric_limits<double>::infinity();
            int best_idx_any = -1, best_idx_int = -1;
            for (size_t st = 0; st < starts.size(); ++st) {
                auto res = init_solver.solve(obj, starts[st], cfg_);
                double E_try = obj.energy(res.fon);
                bool boundary = is_boundary(res.fon);
                if (reports(4)) {
                    outfile->Printf("  [GVB-FON] iter=%d multi-start %zu: start=(", ctx.iteration, st);
                    for (int p = 0; p < P_s; ++p)
                        outfile->Printf("%.4f%s", starts[st][p], p + 1 < P_s ? "," : "");
                    outfile->Printf(") -> FON=(");
                    for (int p = 0; p < P_s; ++p)
                        outfile->Printf("%.6f%s", res.fon[p], p + 1 < P_s ? "," : "");
                    outfile->Printf(") E=%.10f%s\n", E_try, boundary ? " [boundary]" : "");
                }
                if (E_try < best_any_E) {
                    best_any_E = E_try;
                    best_any_fon = res.fon;
                    best_idx_any = static_cast<int>(st);
                }
                if (!boundary && E_try < best_interior_E) {
                    best_interior_E = E_try;
                    best_interior_fon = res.fon;
                    best_idx_int = static_cast<int>(st);
                }
            }
            std::vector<double> best_fon = best_interior_fon.empty() ? best_any_fon : best_interior_fon;
            double best_E = best_interior_fon.empty() ? best_any_E : best_interior_E;
            int best_idx = best_interior_fon.empty() ? best_idx_any : best_idx_int;
            if (reports(4) && starts.size() > 1) {
                outfile->Printf("  [GVB-FON] iter=%d multi-start picked branch %d (E=%.10f, %s)\n",
                                ctx.iteration, best_idx, best_E,
                                best_interior_fon.empty() ? "no interior found, using best E" : "interior preferred");
            }

            studio::set_fon_vector(ctx.reel, ctx.sa_cassette, sec, 0, best_fon);
            if (reports(4)) {
                outfile->Printf("  [GVB-FON] iter=%d init: FON=(", ctx.iteration);
                for (int p = 0; p < P_s; ++p)
                    outfile->Printf("%.6f%s", best_fon[p], p + 1 < P_s ? "," : "");
                outfile->Printf(")\n");
            }
        }

        initialized_ = true;
        timer_off("REKS: gvb_fon_step");
        return;
    }

    // Per-generation FON floor: REKS_<G>_FON if set (>= 0), else fon_min_.
    auto fon_lower = [&](int gen) {
        return ctx.fon_lower[gen] >= 0.0 ? ctx.fon_lower[gen] : fon_min_;
    };

    const bool trace = reports(4);

    // Newton-Raphson per (sector, generation) block against its sector's snapshot; the FON Hessian is
    // block-diagonal, so the order is free.
    for (int sec = 0; sec < n_sec; ++sec) {
        if (trace && n_sec > 1)
            outfile->Printf("  [GVB-FON] iter=%d sector %d\n", ctx.iteration, sec);
        for (int gen = 0; gen < n_gen; ++gen) {
            const auto& gem = ctx.sa_cassette.geminals_active(sec, gen);
            const int Pg = static_cast<int>(gem.size());
            if (Pg == 0) continue;  // no active geminals: skip the zero-dim DSYEV.

            const double lo = fon_lower(gen);
            std::vector<double> x0 = studio::fon_vector(ctx.reel, ctx.sa_cassette, sec, gen);

            auto snap = std::make_shared<reks::studio::FONSnapshot>(ctx.reel.fon_state[sec]);
            auto obj  = reks::build_geminal_objective(sec, gen, ctx.sa_cassette, snap, ctx.reel.E_L);

            reks::FONMicroSolver solver(Pg);
            reks::MicroSolverConfig cfg = cfg_;
            cfg.lower_bound = lo;

            auto res = solver.solve(obj, x0, cfg);

            // Clamp to a bound only when the step reached it from strictly inside (x0 not already past it).
            for (int k = 0; k < Pg; ++k) {
                if (res.fon[k] >= 2.0 - fon_min_ && x0[k] < 2.0 - fon_min_)
                    res.fon[k] = 2.0 - fon_min_;
                if (res.fon[k] <= lo && x0[k] > lo)
                    res.fon[k] = lo;
            }

            studio::set_fon_vector(ctx.reel, ctx.sa_cassette, sec, gen, res.fon);

            if (trace) {
                const std::string chan = reks::studio::fon_channel_name(gen, sec);
                outfile->Printf("  [GVB-FON] iter=%d %s-NR_iters=%d %s-FON=(",
                                ctx.iteration, chan.c_str(), res.nr_iterations, chan.c_str());
                for (int k = 0; k < Pg; ++k)
                    outfile->Printf("%.8f%s", res.fon[k], k + 1 < Pg ? ", " : "");
                outfile->Printf(") %s-prev=(", chan.c_str());
                for (int k = 0; k < Pg; ++k)
                    outfile->Printf("%.8f%s", x0[k], k + 1 < Pg ? ", " : "");
                outfile->Printf(")\n");
            }
        }
    }

    timer_off("REKS: gvb_fon_step");
}

}  // namespace reks
}  // namespace psi
