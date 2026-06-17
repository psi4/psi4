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

#include "reks_symmetry.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <tuple>
#include <utility>

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/petitelist.h"
#include "psi4/libmints/pointgrp.h"
#include "psi4/libmints/dimension.h"

namespace psi {
namespace reks {

namespace {
/// Restores the molecule's point group on scope exit. The symmetry-adapted AO->SO map
/// is built by transiently setting the real point group on the live (C1-forced) basis
/// molecule; this guard guarantees C1 is restored even if aotoso construction throws.
struct PointGroupGuard {
    std::shared_ptr<Molecule> mol;
    std::shared_ptr<PointGroup> saved;
    PointGroupGuard(std::shared_ptr<Molecule> m, std::shared_ptr<PointGroup> s)
        : mol(std::move(m)), saved(std::move(s)) {}
    ~PointGroupGuard() { mol->set_point_group(saved); }
};
}  // namespace

int OrbitalSymmetrizer::occ_class(int j, int ncore, int nactive) {
    if (j < ncore) return 0;
    if (j < ncore + nactive) return 1;
    return 2;
}

OrbitalSymmetrizer::OrbitalSymmetrizer(const std::shared_ptr<BasisSet>& basis, const SharedMatrix& S,
                                       Options& options, int debug)
    : debug_(debug), S_(S) {
    nso_ = S_->rowspi()[0];

    auto mol = basis->molecule();
    auto real_pg = mol->find_highest_point_group();
    pg_symbol_ = real_pg->symbol();
    const int real_nirrep = real_pg->char_table().nirrep();

    if (real_nirrep <= 1) {
        active_ = false;
        outfile->Printf("  [REKS_SYMM] point group C1: no spatial symmetry to project onto; "
                        "REKS_SYMMETRIZE is a no-op.\n");
        return;
    }

    // Build the symmetry-adapted AO->SO map on the LIVE basis via a transient point-group
    // swap (include_pure_transform=false -> AO rows are the spherical SO basis = S_/Ca_ rows).
    SharedMatrix aotoso;
    {
        PointGroupGuard guard(mol, mol->point_group());
        mol->set_point_group(real_pg);
        MintsHelper helper(basis, options, 0);
        auto pl = helper.petite_list(false);
        nirrep_ = pl->nirrep();
        aotoso = pl->aotoso();
    }

    if (aotoso->rowdim(0) != nso_) {
        std::ostringstream err;
        err << "REKS_SYMMETRIZE: AO->SO row dimension " << aotoso->rowdim(0)
            << " does not match the SCF basis dimension " << nso_ << ".";
        throw PSIEXCEPTION(err.str());
    }

    // Extract per-irrep SO coefficient blocks Q_h (nso x nso_h). Empty irreps are skipped.
    const auto& ct = real_pg->char_table();
    Q_.assign(nirrep_, nullptr);
    nso_h_.assign(nirrep_, 0);
    irrep_labels_.assign(nirrep_, "");
    for (int h = 0; h < nirrep_; ++h) {
        irrep_labels_[h] = ct.gamma(h).symbol();
        const int ncol = aotoso->coldim(h);
        nso_h_[h] = ncol;
        if (ncol == 0) continue;
        auto Qh = std::make_shared<Matrix>("Q_irrep", nso_, ncol);
        for (int i = 0; i < nso_; ++i)
            for (int j = 0; j < ncol; ++j) Qh->set(0, i, j, aotoso->get(h, i, j));
        Q_[h] = Qh;
    }

    // The irrep SO subspaces are S-orthogonal (S is block-diagonal across irreps) only in
    // the canonical symmetry frame; a non-canonical geometry leaks cross-irrep overlap.
    double max_cross = 0.0;
    for (int h1 = 0; h1 < nirrep_; ++h1) {
        if (!Q_[h1]) continue;
        for (int h2 = h1 + 1; h2 < nirrep_; ++h2) {
            if (!Q_[h2]) continue;
            auto X = linalg::triplet(Q_[h1], S_, Q_[h2], true, false, false);
            max_cross = std::max(max_cross, X->absmax());
        }
    }
    if (max_cross > 1e-6) {
        std::ostringstream err;
        err << "REKS_SYMMETRIZE: spatial irreps are S-coupled (max cross overlap " << max_cross
            << "); the molecule is not in the canonical symmetry frame. Omit no_reorient or "
               "place the molecule in its canonical orientation.";
        throw PSIEXCEPTION(err.str());
    }

    // Oblique S-projector onto each irrep: Pi_h = Q_h (Q_h^T S Q_h)^{-1} Q_h^T S. The Gram
    // inverse absorbs the SALC normalization, so idempotency holds regardless of convention.
    Pi_.assign(nirrep_, nullptr);
    for (int h = 0; h < nirrep_; ++h) {
        if (!Q_[h]) continue;
        auto G = linalg::triplet(Q_[h], S_, Q_[h], true, false, false);  // nso_h x nso_h
        G->power(-1.0, 1.0e-12);
        auto QG = linalg::doublet(Q_[h], G, false, false);       // nso x nso_h
        auto QGQt = linalg::doublet(QG, Q_[h], false, true);     // nso x nso
        Pi_[h] = linalg::doublet(QGQt, S_, false, false);        // nso x nso
    }

    active_ = true;

    if (debug_ >= 1) {
        outfile->Printf("  [REKS_SYMM] point group %s; per-irrep SO counts:", pg_symbol_.c_str());
        for (int h = 0; h < nirrep_; ++h)
            outfile->Printf(" %s=%d", irrep_labels_[h].c_str(), nso_h_[h]);
        outfile->Printf("  (max cross-irrep overlap %.2e)\n", max_cross);
    }
}

void OrbitalSymmetrizer::project(const SharedMatrix& C, int ncore, int nactive) const {
    if (!active_) return;
    const int nmo = C->colspi()[0];

    // Projection of every column onto every irrep, and the irrep populations.
    auto SC = linalg::doublet(S_, C, false, false);  // nso x nmo
    std::vector<SharedMatrix> PiC(nirrep_, nullptr);
    std::vector<std::vector<double>> pop(nirrep_, std::vector<double>(nmo, 0.0));
    double** scp = SC->pointer(0);
    for (int h = 0; h < nirrep_; ++h) {
        if (!Pi_[h]) continue;
        PiC[h] = linalg::doublet(Pi_[h], C, false, false);  // nso x nmo
        double** pp = PiC[h]->pointer(0);
        for (int j = 0; j < nmo; ++j) {
            double s = 0.0;
            for (int mu = 0; mu < nso_; ++mu) s += scp[mu][j] * pp[mu][j];
            pop[h][j] = s;
        }
    }

    // Count-constrained assignment: each irrep takes at most nso_h columns, greedily by
    // descending population (the cap prevents over-assigning an irrep in the broken region).
    std::vector<int> assign(nmo, -1);
    std::vector<int> cap = nso_h_;
    std::vector<std::tuple<double, int, int>> order;
    order.reserve(static_cast<size_t>(nirrep_) * nmo);
    for (int h = 0; h < nirrep_; ++h) {
        if (!Pi_[h]) continue;
        for (int j = 0; j < nmo; ++j) order.emplace_back(pop[h][j], j, h);
    }
    std::sort(order.begin(), order.end(),
              [](const auto& a, const auto& b) { return std::get<0>(a) > std::get<0>(b); });
    int nassigned = 0;
    for (const auto& t : order) {
        const int j = std::get<1>(t);
        const int h = std::get<2>(t);
        if (assign[j] >= 0 || cap[h] <= 0) continue;
        assign[j] = h;
        --cap[h];
        if (++nassigned == nmo) break;
    }
    // Fallback for any column left unassigned (capacity exhausted by ties): highest-pop irrep
    // with remaining room.
    for (int j = 0; j < nmo; ++j) {
        if (assign[j] >= 0) continue;
        int best_h = -1;
        double best_p = -1.0;
        for (int h = 0; h < nirrep_; ++h) {
            if (!Pi_[h] || cap[h] <= 0) continue;
            if (pop[h][j] > best_p) {
                best_p = pop[h][j];
                best_h = h;
            }
        }
        if (best_h < 0) throw PSIEXCEPTION("REKS_SYMMETRIZE: orbital irrep assignment failed.");
        assign[j] = best_h;
        --cap[best_h];
    }

    // Overwrite each column with its projection onto the assigned irrep.
    double** cp = C->pointer(0);
    for (int j = 0; j < nmo; ++j) {
        double** pp = PiC[assign[j]]->pointer(0);
        for (int mu = 0; mu < nso_; ++mu) cp[mu][j] = pp[mu][j];
    }

    // Per-(irrep x occupied-class) Loewdin orthonormalization in the S metric. Mixing is
    // confined to columns sharing both irrep and class, so irreps and the core/active/virtual
    // partition are preserved.
    for (int h = 0; h < nirrep_; ++h) {
        if (!Pi_[h]) continue;
        for (int cls = 0; cls < 3; ++cls) {
            std::vector<int> cols;
            for (int j = 0; j < nmo; ++j)
                if (assign[j] == h && occ_class(j, ncore, nactive) == cls) cols.push_back(j);
            if (cols.empty()) continue;
            const int k = static_cast<int>(cols.size());
            auto Cg = std::make_shared<Matrix>("Cg", nso_, k);
            double** cgp = Cg->pointer(0);
            for (int c = 0; c < k; ++c)
                for (int mu = 0; mu < nso_; ++mu) cgp[mu][c] = cp[mu][cols[c]];
            auto M = linalg::triplet(Cg, S_, Cg, true, false, false);  // k x k
            M->power(-0.5, 1.0e-12);
            auto Co = linalg::doublet(Cg, M, false, false);  // nso x k
            double** cop = Co->pointer(0);
            for (int c = 0; c < k; ++c)
                for (int mu = 0; mu < nso_; ++mu) cp[mu][cols[c]] = cop[mu][c];
        }
    }
}

double OrbitalSymmetrizer::idempotency_residual(const SharedMatrix& C, int ncore, int nactive) const {
    if (!active_) return 0.0;
    auto Cp = C->clone();
    project(Cp, ncore, nactive);
    Cp->subtract(C);
    auto DSD = linalg::triplet(Cp, S_, Cp, true, false, false);  // nmo x nmo
    double acc = 0.0;
    const int nmo = C->colspi()[0];
    for (int j = 0; j < nmo; ++j) acc += DSD->get(0, j, j);
    return std::sqrt(std::max(0.0, acc));
}

}  // namespace reks
}  // namespace psi
