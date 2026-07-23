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
// evaluating dC/d2C at the singularity. The 1e-8 pin below exact-2.0 is
// < OUTER_TOL, so invisible to convergence.
constexpr double POSTSCF_UPPER_BOUND = 2.0 - 1e-8;

// One FON generation's accessors into the generation-indexed snapshot / cassette
// / DiagDeps storage. A single `gen` keys every accessor below. `name` is the
// FON channel name (n, m, u, ...; nt1/mt1/... for higher-spin run sectors).
struct SideOps {
    int  gen;
    std::string name;

    std::vector<studio::GeminalFON>& fons(studio::FONSnapshot& s) const {
        return s.layers[gen];
    }
    const std::vector<int>& active(const studio::Cassette& c) const {
        return c.geminals_active_gen(gen);
    }
    studio::IntSpan reads(const studio::DiagDepsView& d) const {
        return d.geminal_reads[gen];
    }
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
        const auto& reads = side.reads(si_cassette.diag_deps(K));
        if (std::find(reads.begin(), reads.end(), g) != reads.end()) {
            if (primary < 0 || K < primary) primary = K;
        }
    }
    return primary;
}

// N-dimensional NR for one primary-K group (K, gs) on generation side.gen.
// Minimises E_K(x) = sum_L C_L^{K}(x) * E_L[L] over x in [LB, UB]^N where
// x[i] = side_fons[gs[i]].p. When symmetrize is set, symmetry-partner coords (E_K
// invariant under their swap) are folded to one shared FON, so the minimisation
// runs on the swap-symmetric manifold (n_red <= N classes); off -> n_red == N.
// Multistart from 2^n_red corner-points + start point; keeps the lowest-energy
// result. Returns max_i |x_new[i] - x_old[i]| as the outer-GS termination delta.
//
// Hessian diag d2E/dx_i^2 via compute_weight_derivs, off-diag d2E/dx_i dx_j
// via compute_mixed_weight_derivs.
double run_nd_group(const studio::Cassette&      si_cassette,
                    int                        K,
                    const std::vector<int>&    gs,
                    const SideOps&             side,
                    const std::vector<double>& E_L,
                    const Config1DNR&          preset,
                    studio::FONSnapshot&         snap,
                    bool                       symmetrize,
                    int                        debug_level) {
    const int N       = static_cast<int>(gs.size());
    const int n_micro = static_cast<int>(E_L.size());
    // compute_C_L / weight_derivs touch only diag_deps[K].microstate_writes;
    // elsewhere outputs are 0. Sum only over that set.
    const studio::IntSpan Ls = si_cassette.config_microstate_writes(K);
    const int gen = side.gen;
    auto weight_derivs = [&si_cassette, gen](int Kc, int g,
                                             const studio::FONSnapshot& f,
                                             std::vector<double>& dC_,
                                             std::vector<double>& d2C_) {
        si_cassette.compute_weight_derivs(gen, Kc, g, f, dC_, d2C_);
    };
    auto mixed_derivs = [&si_cassette, gen](int Kc, int gi, int gj,
                                            const studio::FONSnapshot& f,
                                            std::vector<double>& d2Cm) {
        si_cassette.compute_mixed_weight_derivs(gen, Kc, gi, gj, f, d2Cm);
    };

    // Scratch (n_micro) for compute_C_L / weight_derivs / mixed_derivs.
    std::vector<double> C_K(n_micro);
    std::vector<double> dC(n_micro), d2C(n_micro);
    std::vector<double> d2C_mixed(n_micro);

    auto write_x = [&side, &gs, &snap, N](const std::vector<double>& x) {
        auto& fons = side.fons(snap);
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
        auto& fons = side.fons(snap);
        for (int i = 0; i < N; ++i) x_old[i] = fons[gs[i]].p;
    }

    const double lb = preset.lower_bound;
    const double ub = POSTSCF_UPPER_BOUND;

    // Symmetry-partner classes: coords i,j are partners iff E_K is invariant under
    // swapping x_i,x_j -- holds only when the swapped geminals' microstates are
    // energy-degenerate (E_K carries E_L), so coords stay singletons absent such
    // degeneracy. cls[i] = class index of coord i; n_red = number of classes.
    std::vector<int> uf(N);
    for (int i = 0; i < N; ++i) uf[i] = i;
    auto uf_find = [&uf](int a) {
        while (uf[a] != a) { uf[a] = uf[uf[a]]; a = uf[a]; }
        return a;
    };
    if (symmetrize) {
        const double span = ub - lb;
        const double vlo[2] = { lb + 0.20 * span, lb + 0.45 * span };
        const double vhi[2] = { lb + 0.75 * span, lb + 0.95 * span };
        // Probe E_K at two generic in-box points and their x_i<->x_j swap; tol sits
        // between the SCF symmetry residual (~1e-9) and real asymmetry (~1e-2).
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                if (uf_find(i) == uf_find(j)) continue;
                bool symmetric = true;
                for (int t = 0; t < 2 && symmetric; ++t) {
                    std::vector<double> xp(N);
                    for (int k = 0; k < N; ++k) xp[k] = ((k + t) & 1) ? vhi[t] : vlo[t];
                    xp[i] = vlo[t];
                    xp[j] = vhi[t];
                    const double e0 = obj.energy(xp);
                    std::swap(xp[i], xp[j]);
                    const double e1 = obj.energy(xp);
                    if (std::abs(e0 - e1) > 1e-7 * std::max(1.0, std::abs(e0)))
                        symmetric = false;
                }
                if (symmetric) uf[uf_find(i)] = uf_find(j);
            }
        }
    }
    std::vector<int> cls(N);
    std::vector<int> root_to_cls(N, -1);
    int n_red = 0;
    for (int i = 0; i < N; ++i) {
        const int r = uf_find(i);
        if (root_to_cls[r] < 0) root_to_cls[r] = n_red++;
        cls[i] = root_to_cls[r];
    }

    // Expand a per-class coordinate vector to the full N FONs (x_i = y_cls[i]).
    auto expand = [&cls, N](const std::vector<double>& y) {
        std::vector<double> x(N);
        for (int i = 0; i < N; ++i) x[i] = y[cls[i]];
        return x;
    };

    // Reduced objective on the class coords (x_i = y_cls[i]); the fold is
    // g_c = sum_{i in c} g_i,  H_cd = sum_{i in c, j in d} H_ij.
    FONObjective obj_red;
    obj_red.ndim = n_red;
    obj_red.energy = [&obj, expand](const std::vector<double>& y) {
        return obj.energy(expand(y));
    };
    obj_red.gradient = [&obj, expand, &cls, N, n_red](const std::vector<double>& y) {
        const std::vector<double> gx = obj.gradient(expand(y));
        std::vector<double> g(n_red, 0.0);
        for (int i = 0; i < N; ++i) g[cls[i]] += gx[i];
        return g;
    };
    obj_red.hessian = [&obj, expand, &cls, N, n_red](const std::vector<double>& y) {
        const std::vector<double> Hx = obj.hessian(expand(y));
        std::vector<double> H(static_cast<size_t>(n_red) * n_red, 0.0);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                H[cls[i] * n_red + cls[j]] += Hx[i * N + j];
        return H;
    };

    // Reduced entry point: project x_old onto the symmetric manifold (class mean).
    std::vector<double> y_old(n_red, 0.0);
    std::vector<int> csize(n_red, 0);
    for (int i = 0; i < N; ++i) { y_old[cls[i]] += x_old[i]; ++csize[cls[i]]; }
    for (int c = 0; c < n_red; ++c) y_old[c] /= csize[c];

    // Multistart seeds: 2^n_red corner-points of [LB, UB]^n_red plus y_old; every
    // seed lies on the symmetric manifold. UB matches POSTSCF_UPPER_BOUND (the
    // solver's box) so no corner sits exactly at the C_K singularity.
    std::vector<std::vector<double>> seeds;
    const int n_corners = 1 << n_red;
    seeds.reserve(static_cast<size_t>(n_corners) + 1);
    for (int mask = 0; mask < n_corners; ++mask) {
        std::vector<double> s(n_red);
        for (int c = 0; c < n_red; ++c) s[c] = ((mask >> c) & 1) ? ub : lb;
        seeds.push_back(std::move(s));
    }
    seeds.push_back(y_old);

    // 1D uses raw NR + clamp; 2D+ uses line-search.
    auto mcfg = make_microsolver_config(preset,
                                        /*use_line_search=*/(n_red >= 2),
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
    std::vector<double> best_y = y_old;
    for (const auto& seed : seeds) {
        FONMicroSolver solver(n_red);
        auto result = solver.solve(obj_red, seed, mcfg);
        if (result.energy < best_E) {
            best_E = result.energy;
            best_y = result.fon;
        }
        if (debug_level >= 1) {
            const std::string seed_str = fmt_vec(expand(seed));
            const std::string g_str = fmt_g_list();
            for (const auto& it : result.history) {
                outfile->Printf("  fon_relax %s K=%d g=[%s] seed=[%s] "
                                "iter=%d fon=[%s] energy=%.10f grad_norm=%.2e step_norm=%.2e\n",
                                side.name.c_str(), K, g_str.c_str(), seed_str.c_str(),
                                it.iter, fmt_vec(expand(it.fon)).c_str(), it.energy,
                                it.grad_norm, it.step_norm);
            }
            outfile->Printf("  fon_relax %s K=%d g=[%s] seed=[%s] "
                            "FINAL iter=%d fon=[%s] energy=%.10f conv=%d\n",
                            side.name.c_str(), K, g_str.c_str(), seed_str.c_str(),
                            result.nr_iterations, fmt_vec(expand(result.fon)).c_str(),
                            result.energy, result.converged ? 1 : 0);
        }
    }
    const std::vector<double> best_x = expand(best_y);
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

// One side (generation): relax the SI.active \ SA.active geminals, grouped by
// primary K, by outer Gauss-Seidel sweeps over the groups until
// max_delta < OUTER_TOL. SA-active geminals are skipped (keep their SCF FON).
// No iteration cap: block-coordinate descent with a descent guarantee converges.
void optimize_side(const studio::Cassette&      si_cassette,
                   const studio::Cassette&      sa_cassette,
                   int                        sa_sector,
                   const SideOps&             side,
                   const std::vector<double>& E_L,
                   studio::FONSnapshot&         snap,
                   bool                       symmetrize,
                   int                        debug_level) {
    std::map<int, std::vector<int>> groups;
    // Frozen set = this sector's SA active geminals only; a geminal SA-active in
    // another sector must still relax here if it is SI-only for this sector.
    const std::vector<int>& sa_active = sa_cassette.geminals_active(sa_sector, side.gen);
    for (int g : side.active(si_cassette)) {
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
                             E_L, preset, snap, symmetrize, debug_level));
        }
        if (debug_level >= 1) {
            outfile->Printf("  fon_relax %s outer=%d max_delta=%.2e\n",
                            side.name.c_str(), outer, max_delta);
        }
        if (max_delta < OUTER_TOL) break;
    }
}

}  // namespace

Result optimize(const studio::Cassette&      si_cassette,
                           const studio::Cassette&      sa_cassette,
                           int                        sa_sector,
                           const studio::FONSnapshot&   fons_initial,
                           const std::vector<double>& E_L,
                           bool                       symmetrize,
                           int                        debug_level) {
    studio::FONSnapshot snap = fons_initial;
    // Relax every FON generation the SI cassette carries (n, m, u, ...): each is
    // an independent block-coordinate side, all driven by the same N-dim NR.
    for (int gen = 0; gen < si_cassette.n_generations(); ++gen) {
        SideOps side{ gen, studio::fon_channel_name(gen, si_cassette.sector()) };
        optimize_side(si_cassette, sa_cassette, sa_sector, side, E_L, snap, symmetrize, debug_level);
    }
    return Result{ std::move(snap.layers) };
}

}  // namespace fon_relax
}  // namespace reks
}  // namespace psi
