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

#include "reks_fon_relax.h"

#include "reks_fon_solver.h"

#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace fon_relax {

namespace {

constexpr double OUTER_TOL = 1e-7;

// Uniform safety box for every relaxed FON. Required by the scheme>0 C_K weight
// singularity at occupancy = 2.0 (closed-shell limit; df_interp denominator ->
// 0): keeping the NR box strictly inside [LB, 2 - eps] stops the solver
// evaluating dC/d2C at the singularity. Conservative-but-safe for scheme-0
// SI-only geminals (finite there): the 1e-8 pin below exact-2.0 is < OUTER_TOL,
// so invisible to convergence. The same bound seeds run_nd_group's corners.
constexpr double POSTSCF_UPPER_BOUND = 2.0 - 1e-8;

struct SideOps {
    // Storage accessor: returns the side's GeminalFON vector inside a snapshot.
    std::vector<studio::GeminalFON>& (*get_fons)(studio::FONSnapshot&);
    // Cassette-active geminals on this side.
    const std::vector<int>& (*get_active)(const studio::Cassette&);
    // Side's geminal_reads list in a DiagDeps row.
    const std::vector<int>& (*get_reads)(const studio::DiagDeps&);
    // Pointer-to-member of Cassette for the side's d/d2 C weight-deriv formula.
    decltype(&studio::Cassette::compute_n_weight_derivs)       weight_derivs;
    decltype(&studio::Cassette::compute_n_mixed_weight_derivs) mixed_derivs;
    const char* name;
};

inline const SideOps N_SIDE = {
    [](studio::FONSnapshot& s) -> std::vector<studio::GeminalFON>& { return s.n_fons; },
    [](const studio::Cassette& c) -> const std::vector<int>& { return c.n_geminals_active; },
    [](const studio::DiagDeps& d) -> const std::vector<int>& { return d.n_geminal_reads; },
    &studio::Cassette::compute_n_weight_derivs,
    &studio::Cassette::compute_n_mixed_weight_derivs,
    "n"
};
inline const SideOps M_SIDE = {
    [](studio::FONSnapshot& s) -> std::vector<studio::GeminalFON>& { return s.m_fons; },
    [](const studio::Cassette& c) -> const std::vector<int>& { return c.m_geminals_active; },
    [](const studio::DiagDeps& d) -> const std::vector<int>& { return d.m_geminal_reads; },
    &studio::Cassette::compute_m_weight_derivs,
    &studio::Cassette::compute_m_mixed_weight_derivs,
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

// Primary-K lookup: minimum global config index in si_cassette.K_indices that
// reads geminal g on the selected side. The catalog emits a geminal's reference
// config ahead of its excited mirrors, so the minimum index is that reference;
// its E_K(x) minimum is interior, while excited partners minimize at the FON
// boundary. Using the minimum makes the anchor invariant under pool reordering.
// Returns -1 if no config reads g (geminal inactive in this cassette).
int find_primary_K(const studio::Cassette&  si_cassette,
                   const SideOps&         side,
                   int                    g) {
    int primary = -1;
    for (int K : si_cassette.K_indices) {
        const auto& reads = side.get_reads(si_cassette.diag_deps(K));
        if (std::find(reads.begin(), reads.end(), g) != reads.end()) {
            if (primary < 0 || K < primary) primary = K;
        }
    }
    return primary;
}

// N-dimensional NR for one primary-K group (K, gs) on either n- or m-side.
// Minimises E_K(x) = sum_L C_L^{K}(x) * E_L[L] over x in [LB, UB]^N where
// x[i] = side_fons[gs[i]].p. Multistart from 2^N corner-points + start point;
// keeps the lowest-energy result. Returns max_i |x_new[i] - x_old[i]| as the
// outer-GS termination delta.
//
// Generic N: 1D / 2D / 3D / ... all go through this function. FONMicroSolver
// is N-dim natively; Hessian uses side.weight_derivs for diag and
// side.mixed_derivs for off-diag (zero when gs[i] == gs[j]).
double run_nd_group(const studio::Cassette&      si_cassette,
                    int                        K,
                    const std::vector<int>&    gs,
                    const SideOps&             side,
                    const std::vector<double>& E_L,
                    const Config1DNR&          preset,
                    studio::FONSnapshot&         snap,
                    int                        debug_level) {
    const int N       = static_cast<int>(gs.size());
    const int n_micro = static_cast<int>(E_L.size());
    // compute_C_L / weight_derivs touch only diag_deps[K].microstate_writes;
    // elsewhere outputs are 0. Sum only over that set.
    const std::vector<int>& Ls = si_cassette.config_microstate_writes(K);
    auto weight_derivs = [&si_cassette, &side](int Kc, int g,
                                             const studio::FONSnapshot& f,
                                             std::vector<double>& dC_,
                                             std::vector<double>& d2C_) {
        (si_cassette.*(side.weight_derivs))(Kc, g, f, dC_, d2C_);
    };
    auto mixed_derivs = [&si_cassette, &side](int Kc, int gi, int gj,
                                            const studio::FONSnapshot& f,
                                            std::vector<double>& d2Cm) {
        (si_cassette.*(side.mixed_derivs))(Kc, gi, gj, f, d2Cm);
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
    obj.energy = [&si_cassette, K, &E_L, &snap, &Ls, write_x, &C_K]
                 (const std::vector<double>& x) {
        write_x(x);
        si_cassette.compute_C_L(K, snap, C_K);
        double E = 0.0;
        for (int L : Ls) E += C_K[L] * E_L[L];
        return E;
    };
    obj.gradient = [&, K, weight_derivs, N]
                   (const std::vector<double>& x) {
        write_x(x);
        std::vector<double> grad(N, 0.0);
        for (int i = 0; i < N; ++i) {
            weight_derivs(K, gs[i], snap, dC, d2C);
            double dE = 0.0;
            for (int L : Ls) dE += dC[L] * E_L[L];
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
            for (int L : Ls) d2E += d2C[L] * E_L[L];
            H[i * N + i] = d2E;
        }
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                mixed_derivs(K, gs[i], gs[j], snap, d2C_mixed);
                double d2E_ij = 0.0;
                for (int L : Ls) d2E_ij += d2C_mixed[L] * E_L[L];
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
    // x_old. Same construction for every N (no piecewise branching on N).
    // UB matches POSTSCF_UPPER_BOUND (the solver's box) so no corner sits
    // exactly at the C_K singularity.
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

    // 1D uses raw NR + clamp; 2D+ uses line-search.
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
    // Comma-joined FON vector at .8f -- resolves the near-boundary regime (UB = 2 - 1e-8).
    auto fmt_vec = [](const std::vector<double>& v) {
        std::string s;
        char buf[32];
        for (size_t i = 0; i < v.size(); ++i) {
            if (i) s += ",";
            std::snprintf(buf, sizeof(buf), "%.8f", v[i]);
            s += buf;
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
            const std::string seed_str = fmt_vec(seed);
            const std::string g_str = fmt_g_list();
            // Per-NR-iter trace. result.history populated by
            // FONMicroSolver when cfg.debug_level >= 1.
            for (const auto& it : result.history) {
                outfile->Printf("  fon_relax %s K=%d g=[%s] seed=[%s] "
                                "iter=%d fon=[%s] energy=%.10f grad_norm=%.2e step_norm=%.2e\n",
                                side.name, K, g_str.c_str(), seed_str.c_str(),
                                it.iter, fmt_vec(it.fon).c_str(), it.energy,
                                it.grad_norm, it.step_norm);
            }
            outfile->Printf("  fon_relax %s K=%d g=[%s] seed=[%s] "
                            "FINAL iter=%d fon=[%s] energy=%.10f conv=%d\n",
                            side.name, K, g_str.c_str(), seed_str.c_str(),
                            result.nr_iterations, fmt_vec(result.fon).c_str(),
                            result.energy, result.converged ? 1 : 0);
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

// Side orchestrator: relax the geminals this SI cassette adds on top of the
// SCF pool (SI.active \ SA.active) on `side`, grouped by primary K, refined via
// outer Gauss-Seidel until max_delta < OUTER_TOL. Pool membership decides what
// to relax: a geminal in the SA active set keeps its SCF-converged FON
// (re-relaxing destroys the SA minimum); a geminal only an SI config reads is
// relaxed here because SCF never touched it.
// No iteration cap: block-coordinate descent with a descent guarantee converges.
void optimize_side(const studio::Cassette&      si_cassette,
                   const studio::Cassette&      sa_cassette,
                   const SideOps&             side,
                   const std::vector<double>& E_L,
                   studio::FONSnapshot&         snap,
                   int                        debug_level) {
    std::map<int, std::vector<int>> groups;
    const std::vector<int>& sa_active = side.get_active(sa_cassette);
    for (int g : side.get_active(si_cassette)) {
        if (std::find(sa_active.begin(), sa_active.end(), g) != sa_active.end()) continue;
        int K = find_primary_K(si_cassette, side, g);
        if (K < 0) continue;
        groups[K].push_back(g);
    }
    if (groups.empty()) return;

    auto preset = Config1DNR::post_scf_preset();
    for (int outer = 0; ; ++outer) {
        double max_delta = 0.0;
        for (const auto& kv : groups) {
            max_delta = std::max(max_delta,
                run_nd_group(si_cassette, kv.first, kv.second, side,
                             E_L, preset, snap, debug_level));
        }
        if (debug_level >= 1) {
            outfile->Printf("  fon_relax %s outer=%d max_delta=%.2e\n",
                            side.name, outer, max_delta);
        }
        if (max_delta < OUTER_TOL) break;
    }
}

}  // namespace

Result optimize(const studio::Cassette&      si_cassette,
                           const studio::Cassette&      sa_cassette,
                           const studio::FONSnapshot&   fons_initial,
                           const std::vector<double>& E_L,
                           int                        debug_level) {
    studio::FONSnapshot snap = fons_initial;
    optimize_side(si_cassette, sa_cassette, N_SIDE, E_L, snap, debug_level);
    optimize_side(si_cassette, sa_cassette, M_SIDE, E_L, snap, debug_level);
    return Result{ std::move(snap.n_fons), std::move(snap.m_fons) };
}

}  // namespace fon_relax
}  // namespace reks
}  // namespace psi
