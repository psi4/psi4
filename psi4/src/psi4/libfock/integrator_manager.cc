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

#include "integrator_manager.h"

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/petitelist.h"
#include "psi4/libpsi4util/exception.h"

#include <utility>


namespace psi {
void DensityFunctionalIntegratorManager::set_D(std::vector<SharedMatrix> Dvec) {
    if (Dvec.size() > 2) {
        throw PSIEXCEPTION("VBase::set_D: Can only set up to two D vectors.");
    }

    // Build AO2USO matrix, if needed
    if (!AO2USO_ && (Dvec[0]->nirrep() != 1)) {
        auto integral = std::make_shared<IntegralFactory>(primary_);
        PetiteList pet(primary_, integral);
        AO2USO_ = SharedMatrix(pet.aotoso());
        USO2AO_ = AO2USO_->transpose();
    }

    if (AO2USO_) {
        nbf_ = AO2USO_->rowspi()[0];
    } else {
        nbf_ = Dvec[0]->rowspi()[0];
    }

    // Allocate the densities
    if (D_AO_.size() != Dvec.size()) {
        D_AO_.clear();
        for (size_t i = 0; i < Dvec.size(); i++) {
            D_AO_.push_back(std::make_shared<Matrix>("D AO temp", nbf_, nbf_));
        }
    }

    // Copy over the AO
    for (size_t i = 0; i < Dvec.size(); i++) {
        if (Dvec[i]->nirrep() != 1) {
            D_AO_[i]->remove_symmetry(Dvec[i], USO2AO_);
        } else {
            D_AO_[i]->copy(Dvec[i]);
        }
    }
}

void DensityFunctionalIntegratorManager::set_Cocc(std::vector<SharedMatrix> Coccvec) {
    if (Coccvec.size() > 2) {
        throw PSIEXCEPTION("DensityFunctionalIntegratorManager::set_Cocc: Can only set up to two Cocc matrices.");
    }

    for (const auto& Cocc : Coccvec) {
        if (Cocc->nirrep() != 1) {
            throw PSIEXCEPTION("DensityFunctionalIntegratorManager::set_Cocc: Occupied orbitals must be in the AO basis.");
        }
    }

    Cocc_AO_ = std::move(Coccvec);
}

namespace {
[[noreturn]] void not_implemented(const DensityFunctionalIntegratorManager& mgr, const std::string& what) {
    throw PSIEXCEPTION(mgr.get_name() + " DFT integrator: " + what + " not implemented.");
}
}  // namespace

SharedMatrix DensityFunctionalIntegratorManager::compute_gradient() { not_implemented(*this, "compute_gradient"); }
void DensityFunctionalIntegratorManager::compute_Vx(const std::vector<SharedMatrix>, std::vector<SharedMatrix>) {
    not_implemented(*this, "compute_Vx");
}
void DensityFunctionalIntegratorManager::compute_Vx_triplet(const std::vector<SharedMatrix>, std::vector<SharedMatrix>) {
    not_implemented(*this, "compute_Vx_triplet");
}
SharedMatrix DensityFunctionalIntegratorManager::compute_hessian() { not_implemented(*this, "compute_hessian"); }
std::vector<SharedMatrix> DensityFunctionalIntegratorManager::compute_fock_derivatives() {
    not_implemented(*this, "compute_fock_derivatives");
}

const std::shared_ptr<Molecule> DensityFunctionalIntegratorManager::molecule() { return primary_->molecule(); }
} // namespace psi

