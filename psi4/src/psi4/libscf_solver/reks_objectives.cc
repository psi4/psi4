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

#include "reks_objectives.h"

#include "reks_gradient_engine.h"

#include <cassert>
#include <cstddef>

namespace psi {
namespace reks {

double n_geminal_target_energy(const arch::StudioRef& studio,
                               const arch::Cassette& program,
                               const arch::FONSnapshot& fons,
                               const std::vector<double>& E_micro,
                               std::vector<double>& C_K_buf,
                               std::vector<double>& C_L_buf) {
    const int n_micro = static_cast<int>(E_micro.size());
    assert(n_micro == studio.data->n_microstates);
    const int n_K     = static_cast<int>(program.K_indices.size());

    if (static_cast<int>(C_K_buf.size()) < n_micro) C_K_buf.resize(n_micro);
    C_L_buf.assign(n_micro, 0.0);
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        studio.fns->compute_C_L(K, fons, C_K_buf);
        for (int L : studio.data->diag_deps[K].microstate_writes)
            C_L_buf[L] += w_K * C_K_buf[L];
    }
    double E = 0.0;
    for (int L : program.microstates_to_build_F_MO) E += C_L_buf[L] * E_micro[L];
    return E;
}

std::vector<double>
n_geminal_target_gradient(const arch::StudioRef& studio,
                          const arch::Cassette& program,
                          const arch::FONSnapshot& fons,
                          const std::vector<double>& E_micro) {
    return REKSGradientEngine::compute_n_fon_gradient(studio, program, fons, E_micro);
}

std::vector<double>
n_geminal_target_hessian(const arch::StudioRef& studio,
                         const arch::Cassette& program,
                         const arch::FONSnapshot& fons,
                         const std::vector<double>& E_micro) {
    return REKSGradientEngine::compute_n_fon_hessian(studio, program, fons, E_micro);
}

double m_geminal_target_energy(const arch::StudioRef& studio,
                               const arch::Cassette& program,
                               const arch::FONSnapshot& fons,
                               const std::vector<double>& E_micro,
                               std::vector<double>& C_K_buf) {
    const int n_micro = static_cast<int>(E_micro.size());
    assert(n_micro == studio.data->n_microstates);
    const int n_K     = static_cast<int>(program.K_indices.size());

    if (static_cast<int>(C_K_buf.size()) < n_micro) C_K_buf.resize(n_micro);
    double E = 0.0;
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        if (w_K == 0.0) continue;
        studio.fns->compute_C_L(K, fons, C_K_buf);
        double E_K = 0.0;
        for (int L : studio.data->diag_deps[K].microstate_writes)
            E_K += C_K_buf[L] * E_micro[L];
        E += w_K * E_K;
    }
    return E;
}

void m_geminal_target_grad_hess(const arch::StudioRef& studio,
                                const arch::Cassette& program,
                                int g_abs,
                                const arch::FONSnapshot& fons,
                                const std::vector<double>& E_micro,
                                std::vector<double>& dC_K_buf,
                                std::vector<double>& d2C_K_buf,
                                double& dE_out, double& d2E_out) {
    const int n_micro = static_cast<int>(E_micro.size());
    assert(n_micro == studio.data->n_microstates);
    const int n_K     = static_cast<int>(program.K_indices.size());

    if (static_cast<int>(dC_K_buf.size())  < n_micro) dC_K_buf.resize(n_micro);
    if (static_cast<int>(d2C_K_buf.size()) < n_micro) d2C_K_buf.resize(n_micro);
    double dE = 0.0, d2E = 0.0;
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        studio.fns->compute_m_weight_derivs(K, g_abs, fons, dC_K_buf, d2C_K_buf);
        for (int L : studio.data->diag_deps[K].microstate_writes) {
            dE  += w_K * dC_K_buf[L]  * E_micro[L];
            d2E += w_K * d2C_K_buf[L] * E_micro[L];
        }
    }
    dE_out  = dE;
    d2E_out = d2E;
}

FONObjective
build_n_geminal_objective(const arch::StudioRef& studio,
                          const arch::Cassette& program,
                          std::shared_ptr<arch::FONSnapshot> snap,
                          const std::vector<double>& E_micro) {
    FONObjective obj;
    obj.ndim = static_cast<int>(program.n_geminals_active.size());

    // Scratch buffers shared across all callback invocations; energy/gradient/
    // hessian write into these, no per-call alloc. Wrapped in shared_ptr so the
    // three lambdas can copy-capture without losing the storage when this
    // builder returns.
    const int n_micro = studio.data->n_microstates;
    auto C_K_buf = std::make_shared<std::vector<double>>(n_micro);
    auto C_L_buf = std::make_shared<std::vector<double>>(n_micro);

    auto write = [snap, &program](const std::vector<double>& x) {
        const size_t N = program.n_geminals_active.size();
        assert(x.size() == N);
        for (size_t i = 0; i < N; ++i) {
            const int g = program.n_geminals_active[i];
            snap->n_fons[g] = { x[i], 2.0 - x[i] };
        }
    };

    obj.energy = [snap, &studio, &program, &E_micro, write, C_K_buf, C_L_buf]
                 (const std::vector<double>& x) {
        write(x);
        return n_geminal_target_energy(studio, program, *snap, E_micro,
                                       *C_K_buf, *C_L_buf);
    };
    obj.gradient = [snap, &studio, &program, &E_micro, write]
                   (const std::vector<double>& x) {
        write(x);
        return n_geminal_target_gradient(studio, program, *snap, E_micro);
    };
    obj.hessian = [snap, &studio, &program, &E_micro, write]
                  (const std::vector<double>& x) {
        write(x);
        return n_geminal_target_hessian(studio, program, *snap, E_micro);
    };
    return obj;
}

FONObjective
build_m_geminal_objective(const arch::StudioRef& studio,
                          const arch::Cassette& program,
                          int g_abs,
                          std::shared_ptr<arch::FONSnapshot> snap,
                          const std::vector<double>& E_micro) {
    FONObjective obj;
    obj.ndim = 1;

    const int n_micro = studio.data->n_microstates;
    auto C_K_buf   = std::make_shared<std::vector<double>>(n_micro);
    auto dC_K_buf  = std::make_shared<std::vector<double>>(n_micro);
    auto d2C_K_buf = std::make_shared<std::vector<double>>(n_micro);

    auto write = [snap, g_abs](const std::vector<double>& x) {
        assert(x.size() == 1);
        snap->m_fons[g_abs] = { x[0], 2.0 - x[0] };
    };

    obj.energy = [snap, &studio, &program, &E_micro, write, C_K_buf]
                 (const std::vector<double>& x) {
        write(x);
        return m_geminal_target_energy(studio, program, *snap, E_micro, *C_K_buf);
    };
    obj.gradient = [snap, &studio, &program, g_abs, &E_micro, write,
                    dC_K_buf, d2C_K_buf]
                   (const std::vector<double>& x) {
        write(x);
        double dE = 0.0, d2E = 0.0;
        m_geminal_target_grad_hess(studio, program, g_abs, *snap, E_micro,
                                   *dC_K_buf, *d2C_K_buf, dE, d2E);
        return std::vector<double>{ dE };
    };
    obj.hessian = [snap, &studio, &program, g_abs, &E_micro, write,
                   dC_K_buf, d2C_K_buf]
                  (const std::vector<double>& x) {
        write(x);
        double dE = 0.0, d2E = 0.0;
        m_geminal_target_grad_hess(studio, program, g_abs, *snap, E_micro,
                                   *dC_K_buf, *d2C_K_buf, dE, d2E);
        return std::vector<double>{ d2E };
    };
    return obj;
}

}  // namespace reks
}  // namespace psi
