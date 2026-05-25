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

#include "reks_second_unit.h"

#include "reks_fon_solver.h"

#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace second_unit {

namespace {

constexpr double OUTER_TOL = 1e-7;

// C_K weight expressions for scheme>0 geminals are singular at occupancy = 2.0
// (closed-shell limit; df_interp denominator -> 0). Keep the NR box strictly
// inside [LB, 2 - eps] so the solver never evaluates dC/d2C at the singularity.
// The same bound is used for seed construction in run_nd_group (avoid placing
// a multistart corner exactly at the singularity).
constexpr double POSTSCF_UPPER_BOUND = 2.0 - 1e-8;

struct SideOps {
    // Storage accessor: returns the side's GeminalFON vector inside a snapshot.
    std::vector<arch::GeminalFON>& (*get_fons)(arch::FONSnapshot&);
    // Cassette-active geminals on this side.
    const std::vector<int>& (*get_active)(const arch::Cassette&);
    // Side's geminal_reads list in a DiagDeps row.
    const std::vector<int>& (*get_reads)(const arch::DiagDeps&);
    // Pointer-to-member of Cassette for the side's d/d2 C weight-deriv formula.
    decltype(&arch::Cassette::compute_n_weight_derivs)       weight_derivs;
    decltype(&arch::Cassette::compute_n_mixed_weight_derivs) mixed_derivs;
    // Side's geminal_templates array, read through the cassette.
    const arch::GeminalTemplate* (*get_templates)(const arch::Cassette&);
    const char* name;
};

inline const SideOps N_SIDE = {
    [](arch::FONSnapshot& s) -> std::vector<arch::GeminalFON>& { return s.n_fons; },
    [](const arch::Cassette& c) -> const std::vector<int>& { return c.n_geminals_active; },
    [](const arch::DiagDeps& d) -> const std::vector<int>& { return d.n_geminal_reads; },
    &arch::Cassette::compute_n_weight_derivs,
    &arch::Cassette::compute_n_mixed_weight_derivs,
    [](const arch::Cassette& c) -> const arch::GeminalTemplate* { return c.n_geminal_templates(); },
    "n"
};
inline const SideOps M_SIDE = {
    [](arch::FONSnapshot& s) -> std::vector<arch::GeminalFON>& { return s.m_fons; },
    [](const arch::Cassette& c) -> const std::vector<int>& { return c.m_geminals_active; },
    [](const arch::DiagDeps& d) -> const std::vector<int>& { return d.m_geminal_reads; },
    &arch::Cassette::compute_m_weight_derivs,
    &arch::Cassette::compute_m_mixed_weight_derivs,
    [](const arch::Cassette& c) -> const arch::GeminalTemplate* { return c.m_geminal_templates(); },
    "m"
};

MicroSolverConfig make_microsolver_config(const Config1DNR& preset,
                                          bool use_line_search,
                                          int  debug_level) {
    MicroSolverConfig mcfg;
    mcfg.max_nr_iter           = preset.max_iter;
    mcfg.gradient_tol          = preset.grad_tol;
    mcfg.convergence_tol       = preset.check_step_convergence ? preset.step_tol : 0.0;
    mcfg.max_step              = preset.max_step;
    mcfg.lower_bound           = preset.lower_bound;
    mcfg.upper_bound           = POSTSCF_UPPER_BOUND;
    mcfg.boundary_masking      = preset.boundary_masking;
    mcfg.hess_threshold        = preset.hess_threshold;
    mcfg.reject_positive_hess  = preset.reject_positive_hess;
    mcfg.proportional_fallback = preset.proportional_fallback;
    mcfg.fallback_fraction     = preset.fallback_fraction;
    mcfg.use_line_search       = use_line_search;
    mcfg.debug_level           = debug_level;
    return mcfg;
}

// Primary-K lookup: first K in edit_list.K_indices that reads geminal g on
// the selected side. The state-specific FON for g is anchored on the
// indicator-K within the current cassette (VIEW §3.3). If no cassette config
// reads g, the geminal is not active for this edit_list and the caller skips it.
int find_primary_K(const arch::Cassette&  edit_list,
                   const SideOps&         side,
                   int                    g) {
    for (int K : edit_list.K_indices) {
        const auto& reads = side.get_reads(edit_list.diag_deps(K));
        if (std::find(reads.begin(), reads.end(), g) != reads.end()) return K;
    }
    return -1;
}

// N-dimensional NR for one primary-K group (K, gs) on either n- or m-side.
// Minimises E_K(x) = sum_L C_L^{K}(x) * E_micro[L] over x in [LB, UB]^N where
// x[i] = side_fons[gs[i]].p. Multistart from 2^N corner-points + start point;
// keeps the lowest-energy result. Returns max_i |x_new[i] - x_old[i]| as the
// outer-GS termination delta.
//
// Generic N: 1D / 2D / 3D / ... all go through this function. FONMicroSolver
// is N-dim natively; Hessian uses side.weight_derivs for diag and
// side.mixed_derivs for off-diag (zero when gs[i] == gs[j]).
double run_nd_group(const arch::Cassette&      edit_list,
                    int                        K,
                    const std::vector<int>&    gs,
                    const SideOps&             side,
                    const std::vector<double>& E_micro,
                    const Config1DNR&          preset,
                    arch::FONSnapshot&         snap,
                    int                        debug_level) {
    const int N       = static_cast<int>(gs.size());
    const int n_micro = static_cast<int>(E_micro.size());
    assert(n_micro == edit_list.n_catalog_microstates());
    // compute_C_L / weight_derivs touch only diag_deps[K].microstate_writes;
    // elsewhere outputs are 0. Sum only over that set.
    const std::vector<int>& Ls = edit_list.config_microstate_writes(K);
    auto weight_derivs = [&edit_list, &side](int Kc, int g,
                                             const arch::FONSnapshot& f,
                                             std::vector<double>& dC_,
                                             std::vector<double>& d2C_) {
        (edit_list.*(side.weight_derivs))(Kc, g, f, dC_, d2C_);
    };
    auto mixed_derivs = [&edit_list, &side](int Kc, int gi, int gj,
                                            const arch::FONSnapshot& f,
                                            std::vector<double>& d2Cm) {
        (edit_list.*(side.mixed_derivs))(Kc, gi, gj, f, d2Cm);
    };

    // Pre-allocated work buffers shared across all objective evaluations of
    // this group (one run_nd_group call = multistart * NR iters * 3 lambdas).
    // weights_K re-sizes-or-zeros them per call; no realloc once at n_micro.
    std::vector<double> C_K(n_micro);
    std::vector<double> dC(n_micro), d2C(n_micro);
    std::vector<double> d2C_mixed(n_micro);

    auto write_x = [&side, &gs, &snap, N](const std::vector<double>& x) {
        auto& fons = side.get_fons(snap);
        for (int i = 0; i < N; ++i) fons[gs[i]] = { x[i], 2.0 - x[i] };
    };

    FONObjective obj;
    obj.ndim = N;
    obj.energy = [&edit_list, K, &E_micro, &snap, &Ls, write_x, &C_K]
                 (const std::vector<double>& x) {
        write_x(x);
        edit_list.compute_C_L(K, snap, C_K);
        double E = 0.0;
        for (int L : Ls) E += C_K[L] * E_micro[L];
        return E;
    };
    obj.gradient = [&, K, weight_derivs, N]
                   (const std::vector<double>& x) {
        write_x(x);
        std::vector<double> grad(N, 0.0);
        for (int i = 0; i < N; ++i) {
            weight_derivs(K, gs[i], snap, dC, d2C);
            double dE = 0.0;
            for (int L : Ls) dE += dC[L] * E_micro[L];
            grad[i] = dE;
        }
        return grad;
    };
    obj.hessian = [&, K, weight_derivs, mixed_derivs, N]
                  (const std::vector<double>& x) {
        write_x(x);
        std::vector<double> H(N * N, 0.0);
        for (int i = 0; i < N; ++i) {
            weight_derivs(K, gs[i], snap, dC, d2C);
            double d2E = 0.0;
            for (int L : Ls) d2E += d2C[L] * E_micro[L];
            H[i * N + i] = d2E;
        }
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                mixed_derivs(K, gs[i], gs[j], snap, d2C_mixed);
                double d2E_ij = 0.0;
                for (int L : Ls) d2E_ij += d2C_mixed[L] * E_micro[L];
                H[i * N + j] = d2E_ij;
                H[j * N + i] = d2E_ij;
            }
        }
        return H;
    };

    // Snapshot old values for delta computation.
    std::vector<double> x_old(N);
    {
        auto& fons = side.get_fons(snap);
        for (int i = 0; i < N; ++i) x_old[i] = fons[gs[i]].p;
    }

    // Multistart seeds: 2^N corner-points of [LB, UB]^N plus the entry FON
    // x_old. Same construction for every N (generalises the legacy 1D/2D
    // seeds without piecewise branching). UB matches POSTSCF_UPPER_BOUND
    // (the solver's box) so no corner sits exactly at the C_K singularity.
    std::vector<std::vector<double>> seeds;
    const double lb = preset.lower_bound;
    const double ub = POSTSCF_UPPER_BOUND;
    const int n_corners = 1 << N;
    seeds.reserve(static_cast<size_t>(n_corners) + 1);
    for (int mask = 0; mask < n_corners; ++mask) {
        std::vector<double> s(N);
        for (int i = 0; i < N; ++i) s[i] = ((mask >> i) & 1) ? ub : lb;
        seeds.push_back(std::move(s));
    }
    seeds.push_back(x_old);

    // 1D uses raw NR + clamp (legacy); 2D+ uses line-search (legacy 2D path).
    auto mcfg = make_microsolver_config(preset,
                                        /*use_line_search=*/(N >= 2),
                                        debug_level);

    auto fmt_g_list = [&gs, N]() {
        std::string s;
        for (int i = 0; i < N; ++i) {
            if (i) s += ",";
            s += std::to_string(gs[i]);
        }
        return s;
    };

    double best_E = std::numeric_limits<double>::infinity();
    std::vector<double> best_x = x_old;
    for (const auto& seed : seeds) {
        FONMicroSolver solver(N);
        auto result = solver.solve(obj, seed, mcfg);
        // res.energy holds the energy at result.fon -- no need to call
        // obj.energy() again (avoids one extra compute_C_L per multistart).
        if (result.energy < best_E) {
            best_E = result.energy;
            best_x = result.fon;
        }
        if (debug_level >= 1) {
            std::string seed_str;
            for (int i = 0; i < N; ++i) {
                if (i) seed_str += ",";
                seed_str += std::to_string(seed[i]);
            }
            const std::string g_str = fmt_g_list();
            // Per-NR-iter trace (legacy format). result.history populated by
            // FONMicroSolver when cfg.debug_level >= 1.
            for (const auto& it : result.history) {
                outfile->Printf("  second_unit %s K=%d g=[%s] seed=[%s] "
                                "iter=%d energy=%.10f grad_norm=%.2e step_norm=%.2e\n",
                                side.name, K, g_str.c_str(), seed_str.c_str(),
                                it.iter, it.energy, it.grad_norm, it.step_norm);
            }
            outfile->Printf("  second_unit %s K=%d g=[%s] seed=[%s] "
                            "FINAL iter=%d energy=%.10f conv=%d\n",
                            side.name, K, g_str.c_str(), seed_str.c_str(),
                            result.nr_iterations, result.energy,
                            result.converged ? 1 : 0);
        }
    }
    // Commit best_x to snap and compute delta.
    {
        std::vector<double> tmp = best_x;
        write_x(tmp);
    }
    double max_delta = 0.0;
    for (int i = 0; i < N; ++i) {
        max_delta = std::max(max_delta, std::abs(best_x[i] - x_old[i]));
    }
    return max_delta;
}

// Side orchestrator: cassette-active scheme>0 geminals on `side`, grouped by
// primary K, refined via outer Gauss-Seidel until max_delta < OUTER_TOL.
// No upper iteration cap: block-coordinate descent over N-D NR blocks with
// descent guarantee converges by theory; if a variant fails to converge
// here, that is a physical bug in the solver / Hessian assembly, not a
// case for cap'ing the loop.
void optimize_side(const arch::Cassette&      edit_list,
                   const SideOps&             side,
                   const std::vector<double>& E_micro,
                   arch::FONSnapshot&         snap,
                   int                        debug_level) {
    std::map<int, std::vector<int>> groups;
    const auto* templates = side.get_templates(edit_list);
    for (int g : side.get_active(edit_list)) {
        if (templates[g].scheme == 0) continue;
        int K = find_primary_K(edit_list, side, g);
        if (K < 0) continue;
        groups[K].push_back(g);
    }
    if (groups.empty()) return;

    auto preset = Config1DNR::post_scf_preset();
    for (int outer = 0; ; ++outer) {
        double max_delta = 0.0;
        for (const auto& kv : groups) {
            max_delta = std::max(max_delta,
                run_nd_group(edit_list, kv.first, kv.second, side,
                             E_micro, preset, snap, debug_level));
        }
        if (debug_level >= 1) {
            outfile->Printf("  second_unit %s outer=%d max_delta=%.2e\n",
                            side.name, outer, max_delta);
        }
        if (max_delta < OUTER_TOL) break;
    }
}

}  // namespace

PostSCFState optimize_fons(const arch::Cassette&      edit_list,
                           const arch::FONSnapshot&   fons_initial,
                           const std::vector<double>& E_micro,
                           int                        debug_level) {
    arch::FONSnapshot snap = fons_initial;
    optimize_side(edit_list, N_SIDE, E_micro, snap, debug_level);
    optimize_side(edit_list, M_SIDE, E_micro, snap, debug_level);
    return PostSCFState{ std::move(snap.n_fons), std::move(snap.m_fons) };
}

}  // namespace second_unit
}  // namespace reks
}  // namespace psi
