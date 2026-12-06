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
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>
#include <algorithm>
#include <vector>
#include <libint2/config.h>
#include "psi4/libmints/writer.h"
#include "psi4/psi4-dec.h"
#include "psi4/physconst.h"
#include "psi4/masses.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libmints/pointgrp.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/petitelist.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libqt/qt.h"

using namespace psi;

FCHKWriter::FCHKWriter(std::shared_ptr<Wavefunction> wavefunction) : wavefunction_(wavefunction) {}

void FCHKWriter::write_number(const char *label, double value) { fprintf(chk_, "%-43sR%27.15e\n", label, value); }

void FCHKWriter::write_number(const char *label, int value) { fprintf(chk_, "%-43sI%17d\n", label, value); }

void FCHKWriter::write_sym_matrix(const char *label, const SharedMatrix &mat) {
    int dim = mat->rowdim();
    fprintf(chk_, "%-43s%-3s N=%12d\n", label, "R", (dim * dim + dim) / 2);

    int count = 0;
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j <= i; ++j) {
            fprintf(chk_, "%16.8e", mat->get(i, j));
            if (count % 5 == 4) fprintf(chk_, "\n");
            ++count;
        }
    }
    if (count % 5) fprintf(chk_, "\n");
}

void FCHKWriter::write_matrix(const char *label, const SharedVector &mat) {
    int dim = mat->dim();
    fprintf(chk_, "%-43s%-3s N=%12d\n", label, "R", dim);

    int count = 0;
    for (int i = 0; i < dim; ++i) {
        fprintf(chk_, "%16.8e", mat->get(count));
        if (count % 5 == 4) fprintf(chk_, "\n");
        ++count;
    }
    if (count % 5) fprintf(chk_, "\n");
}

void FCHKWriter::write_matrix(const char *label, const SharedMatrix &mat) {
    int rowdim = mat->rowdim();
    int coldim = mat->coldim();
    fprintf(chk_, "%-43s%-3s N=%12d\n", label, "R", rowdim * coldim);

    int count = 0;
    for (int i = 0; i < rowdim; ++i) {
        for (int j = 0; j < coldim; ++j) {
            fprintf(chk_, "%16.8e", mat->get(i, j));
            if (count % 5 == 4) fprintf(chk_, "\n");
            ++count;
        }
    }
    if (count % 5) fprintf(chk_, "\n");
}

void FCHKWriter::write_matrix(const char *label, const std::vector<double> &mat) {
    int dim = mat.size();
    fprintf(chk_, "%-43s%-3s N=%12d\n", label, "R", dim);

    int count = 0;
    for (int i = 0; i < dim; ++i) {
        fprintf(chk_, "%16.8e", mat[count]);
        if (count % 5 == 4) fprintf(chk_, "\n");
        ++count;
    }
    if (count % 5) fprintf(chk_, "\n");
}

void FCHKWriter::write_matrix(const char *label, const std::vector<int> &mat) {
    int dim = mat.size();
    fprintf(chk_, "%-43s%-3s N=%12d\n", label, "I", dim);

    int count = 0;
    for (int i = 0; i < dim; ++i) {
        fprintf(chk_, "%12d", mat[count]);
        if (count % 6 == 5) fprintf(chk_, "\n");
        ++count;
    }
    if (count % 6) fprintf(chk_, "\n");
}

void FCHKWriter::set_postscf_density_label(const std::string &label) {
    postscf_density_label_ = ("Total" + label);
    spin_postscf_density_label_ = ("Spin" + label);
}

void FCHKWriter::write(const std::string &filename) {
    std::shared_ptr<BasisSet> basis = wavefunction_->basisset();
    int maxam = basis->max_am();
    std::shared_ptr<Molecule> mol = wavefunction_->molecule();
    std::shared_ptr<Wavefunction> refwf = wavefunction_->reference_wavefunction();

    // Orbitals
    Ca_ao = wavefunction_->Ca_subset("AO");
    Cb_ao = wavefunction_->Cb_subset("AO");

    const std::string &name = wavefunction_->name();
    const std::string &basisname = basis->name();
    int nbf = basis->nbf();
    int nmo = Ca_ao->ncol();
    int nalpha = wavefunction_->nalpha();
    int nbeta = wavefunction_->nbeta();
    int natoms = mol->natom();
    int nprimitive = basis->nprimitive();

    // SCF density matrices
    SharedMatrix Da_ao;
    SharedMatrix Db_ao;
    // Post-Hartree-Fock density matrices
    SharedMatrix DPHFa_ao;
    SharedMatrix DPHFb_ao;

    // Post Hartree Fock?
    bool pHF = (refwf != NULL);

    if (pHF) {
        Da_ao = refwf->Da_subset("AO");
        Db_ao = refwf->Db_subset("AO");
        DPHFa_ao = wavefunction_->Da_subset("AO");
        DPHFb_ao = wavefunction_->Db_subset("AO");
    } else {
        // SCF level of theory
        Da_ao = wavefunction_->Da_subset("AO");
        Db_ao = wavefunction_->Db_subset("AO");
    }

    // Total and spin density
    SharedMatrix Dspin_ao;
    SharedMatrix DPHFtot_ao;
    SharedMatrix DPHFspin_ao;

    Dtot_ao = Da_ao->clone();
    Dtot_ao->add(Db_ao);
    Dspin_ao = Da_ao->clone();
    Dspin_ao->subtract(Db_ao);

    if (pHF) {
        DPHFtot_ao = DPHFa_ao->clone();
        DPHFtot_ao->add(DPHFb_ao);
        DPHFspin_ao = DPHFa_ao->clone();
        DPHFspin_ao->subtract(DPHFb_ao);
    }

    std::vector<double> coords;
    std::vector<double> nuc_charges;
    std::vector<int> atomic_numbers;
    std::vector<int> int_atomic_weights;
    std::vector<double> atomic_weights;
    double to_bohr = mol->units() == Molecule::Angstrom ? 1.0 / pc_bohr2angstroms : 1.0;
    for (int atom = 0; atom < natoms; ++atom) {
        int intZ = static_cast<int>(mol->Z(atom));
        atomic_weights.push_back(mol->mass(atom));
        int_atomic_weights.push_back(mol->mass_number(atom));
        nuc_charges.push_back(mol->Z(atom));
        atomic_numbers.push_back(intZ > 0 ? mol->true_atomic_number(atom) : intZ); // care about ECP & ghosts!
        const Vector3 &xyz = mol->xyz(atom);
        coords.push_back(xyz[0]);
        coords.push_back(xyz[1]);
        coords.push_back(xyz[2]);
    }
    // For Cartesian functions we need to add a basis function normalization
    // constant of
    //      _______________________________
    //     / (2lx-1)!! (2ly-1)!! (2lz-1)!!
    //    /  -----------------------------
    //  \/             (2l-1)!!
    //
    // which is omitted in the CCA standard, adopted by Psi4.
    //
    // We also need to order basis functions to the Gaussian / GAMESS convention.
    // * When psi4_SHGAUSS_ORDERING=gaussian (usual case), spherical
    // harmonics are already defined appropriately, with the exception of
    // the fact that p functions are ordered 0 +1 -1, which is Z X Y, but
    // the FCHK format calls for X Y Z; this is a simple reordering operation.
    // * When psi4_SHGAUSS_ORDERING=standard (unusual but configurable), all
    // spherical harmonics need reordering.

    //
    // Cartesian functions are ordered as in Gaussian: special orders for d
    // and f, and for l >= 4 a loop over lx and then ly in increasing order
    // (z^l first), as verified against Gaussian 09 FCHK files.

    // Position of x^lx y^ly z^lz in a Psi4 (CCA) Cartesian shell: xx, xy, xz, yy, yz, zz, ...
    auto cca_index = [](int l, int lx, int lz) { return (l - lx) * (l - lx + 1) / 2 + lz; };
    // (2n-1)!!, with (-1)!! = 1
    auto odd_double_factorial = [](int n) {
        double r = 1.0;
        for (int k = 2 * n - 1; k > 1; k -= 2) r *= k;
        return r;
    };
    // FCHK order of the (lx, ly, lz) exponents in a Cartesian shell
    auto fchk_cartesians = [](int l) {
        std::vector<std::array<int, 3>> c;
        if (l == 1) {
            c = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        } else if (l == 2) {
            c = {{2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}};
        } else if (l == 3) {
            c = {{3, 0, 0}, {0, 3, 0}, {0, 0, 3}, {1, 2, 0}, {2, 1, 0},
                 {2, 0, 1}, {1, 0, 2}, {0, 1, 2}, {0, 2, 1}, {1, 1, 1}};
        } else {
            for (int lx = 0; lx <= l; ++lx)
                for (int ly = 0; ly <= l - lx; ++ly) c.push_back({lx, ly, l - lx - ly});
        }
        return c;
    };
    // FCHK position of the real solid harmonic with this m in a shell with l >= 2: 0, +1, -1, +2, -2, ...
    auto fchk_pure_index = [](int m) { return m == 0 ? 0 : (m > 0 ? 2 * m - 1 : -2 * m); };

    // transmat(fchk index, Psi4 index)
    auto transmat = std::make_shared<Matrix>("Reorder", nbf, nbf);
    int offset = 0;
    for (int nshell = 0; nshell < basis->nshell(); ++nshell) {
        const GaussianShell &shell = basis->shell(nshell);
        int am = shell.am();
        if (am == 0) {
            transmat->set(offset, offset, 1.0);
        } else if (am == 1) {
            // FCHK p shells are x, y, z, i.e., m = +1, -1, 0, in both representations
            const int psi4_index[3] = {
#if psi4_SHGSHELL_ORDERING == LIBINT_SHGSHELL_ORDERING_STANDARD
                // Psi4 pure p: -1, 0, +1 (y, z, x); Cartesian p: x, y, z
                shell.is_pure() ? 2 : 0, shell.is_pure() ? 0 : 1, shell.is_pure() ? 1 : 2
#elif psi4_SHGSHELL_ORDERING == LIBINT_SHGSHELL_ORDERING_GAUSSIAN
                // Psi4 pure p: 0, +1, -1 (z, x, y); Cartesian p: x, y, z
                shell.is_pure() ? 1 : 0, shell.is_pure() ? 2 : 1, shell.is_pure() ? 0 : 2
#else
#  error "unknown value of macro psi4_SHGSHELL_ORDERING"
#endif
            };
            for (int row = 0; row < 3; ++row) transmat->set(offset + row, offset + psi4_index[row], 1.0);
        } else if (shell.is_pure()) {
            for (int m = -am; m <= am; ++m) {
#if psi4_SHGSHELL_ORDERING == LIBINT_SHGSHELL_ORDERING_STANDARD
                // Psi4: -l, ..., +l
                const int col = m + am;
#else
                // Psi4 already uses the FCHK order
                const int col = fchk_pure_index(m);
#endif
                transmat->set(offset + fchk_pure_index(m), offset + col, 1.0);
            }
        } else {
            const auto cart = fchk_cartesians(am);
            for (size_t row = 0; row < cart.size(); ++row) {
                const auto &[lx, ly, lz] = cart[row];
                transmat->set(offset + row, offset + cca_index(am, lx, lz),
                              std::sqrt(odd_double_factorial(lx) * odd_double_factorial(ly) *
                                        odd_double_factorial(lz) / odd_double_factorial(am)));
            }
        }
        offset += shell.nfunction();
    }

    SharedMatrix reorderedDt(Dtot_ao->clone());
    reorderedDt->back_transform(Dtot_ao, transmat);
    SharedMatrix reorderedDs(Dspin_ao->clone());
    reorderedDs->back_transform(Dspin_ao, transmat);

    SharedMatrix reorderedDPHFt;
    SharedMatrix reorderedDPHFs;
    if (pHF) {
        reorderedDPHFt = (DPHFtot_ao->clone());
        reorderedDPHFt->back_transform(DPHFtot_ao, transmat);
        reorderedDPHFs = (DPHFspin_ao->clone());
        reorderedDPHFs->back_transform(DPHFspin_ao, transmat);
    }

    auto reorderedCa = std::make_shared<Matrix>("Reordered Ca", Ca_ao->ncol(), Ca_ao->nrow());
    auto reorderedCb = std::make_shared<Matrix>("Reordered Cb", Cb_ao->ncol(), Cb_ao->nrow());
    reorderedCa->gemm(true, true, 1.0, Ca_ao, transmat, 0.0);
    reorderedCb->gemm(true, true, 1.0, Cb_ao, transmat, 0.0);
    for (int i = 0; i < reorderedDt->nrow(); ++i)
        for (int j = 0; j < reorderedDt->ncol(); ++j)
            if (std::fabs(reorderedDt->get(i, j)) < 1E-12) reorderedDt->set(i, j, 0.0);
    for (int i = 0; i < reorderedCa->nrow(); ++i)
        for (int j = 0; j < reorderedCa->ncol(); ++j)
            if (std::fabs(reorderedCa->get(i, j)) < 1E-12) reorderedCa->set(i, j, 0.0);
    for (int i = 0; i < reorderedCb->nrow(); ++i)
        for (int j = 0; j < reorderedCb->ncol(); ++j)
            if (std::fabs(reorderedCb->get(i, j)) < 1E-12) reorderedCb->set(i, j, 0.0);
    std::vector<double> shell_coords;
    std::vector<double> coefficients;
    std::vector<double> exponents;
    std::vector<int> prim_per_shell;
    std::vector<int> shell_to_atom;
    std::vector<int> shell_am;
    int nshell = basis->nshell();
    for (int shell = 0; shell < nshell; ++shell) {
        const GaussianShell &s = basis->shell(shell);
        int am = s.am();
        int nprim = s.nprimitive();
        prim_per_shell.push_back(nprim);
        int center = basis->shell_to_center(shell);
        shell_to_atom.push_back(center + 1);
        const Vector3 &xyz = mol->xyz(center);
        shell_coords.push_back(xyz[0]);
        shell_coords.push_back(xyz[1]);
        shell_coords.push_back(xyz[2]);
        int shell_type_fac = s.am() > 1 && s.is_pure() ? -1 : 1;
        shell_am.push_back(shell_type_fac * am);
        double normfac = 1.0;
        if (am > 1)
            // Undo the angular momentum normalization, applied by the ERD code
            normfac = sqrt(df[2 * am] / pow(2.0, 2.0 * am));
        for (int prim = 0; prim < nprim; ++prim) {
            exponents.push_back(s.exp(prim));
            double normfac2 = normfac / pow(s.exp(prim), 0.5 * ((double)am + 1.5));
            coefficients.push_back(normfac2 * s.erd_coef(prim));
        }
    }

    // Everything that can fail has been done; only now create the file, and close it on any exit
    chk_ = fopen(filename.c_str(), "w");
    if (chk_ == nullptr) {
        throw PSIEXCEPTION("FCHKWriter::write: could not open " + filename + " for writing");
    }
    struct FileCloser {
        FILE *&file;
        ~FileCloser() {
            if (file) fclose(file);
            file = nullptr;
        }
    } closer{chk_};

    fprintf(chk_, "Generated by Psi4\n");
    std::string jobtype = wavefunction_->gradient() ? "FORCE" : "SP";
    fprintf(chk_, "%10s%30s%30s\n", jobtype.c_str(), name.c_str(), basisname.c_str());
    write_number("Number of atoms", natoms);
    write_number("Charge", mol->molecular_charge());
    write_number("Multiplicity", mol->multiplicity());
    write_number("Number of electrons", nalpha + nbeta);
    write_number("Number of alpha electrons", nalpha);
    write_number("Number of beta electrons", nbeta);
    write_number("Number of basis functions", nbf);
    write_number("Number of independent functions", nmo);
    write_matrix("Atomic numbers", atomic_numbers);
    write_matrix("Nuclear charges", nuc_charges);
    write_matrix("Current cartesian coordinates", coords);
    write_matrix("Integer atomic weights", int_atomic_weights);
    write_matrix("Real atomic weights", atomic_weights);
    write_number("Number of primitive shells", nprimitive);
    write_number("Number of contracted shells", nshell);
    write_number("Pure/Cartesian d shells", !basis->has_puream());
    write_number("Pure/Cartesian f shells", !basis->has_puream());
    write_number("Highest angular momentum", maxam);
    write_number("Largest degree of contraction", basis->max_nprimitive());
    write_matrix("Shell types", shell_am);
    write_matrix("Number of primitives per shell", prim_per_shell);
    write_matrix("Shell to atom map", shell_to_atom);
    write_matrix("Primitive exponents", exponents);
    write_matrix("Contraction coefficients", coefficients);
    write_matrix("Coordinates of each shell", shell_coords);
    write_number("Total Energy", wavefunction_->energy());

    // This is the format expected in the formatted checkpoint file
    write_matrix("Alpha Orbital Energies", wavefunction_->epsilon_a_subset("AO"));
    write_matrix("Alpha MO coefficients", reorderedCa);
    write_sym_matrix("Total SCF Density", reorderedDt);
    // labels for the densities are figured out at the python level
    if (pHF) write_sym_matrix(postscf_density_label_.c_str(), reorderedDPHFt);
    if (!wavefunction_->same_a_b_orbs() || !wavefunction_->same_a_b_dens()) {
        // These are only printed out if the orbitals or density is not spin-restricted
        write_matrix("Beta Orbital Energies", wavefunction_->epsilon_b_subset("AO"));
        write_matrix("Beta MO coefficients", reorderedCb);
        write_sym_matrix("Spin SCF Density", reorderedDs);
        if (pHF) write_sym_matrix(spin_postscf_density_label_.c_str(), reorderedDPHFs);
    }

    SharedMatrix gradient = wavefunction_->gradient();
    if (gradient) write_matrix("Cartesian Gradient", gradient);
}

MOWriter::MOWriter(std::shared_ptr<Wavefunction> wavefunction)
    : wavefunction_(wavefunction), restricted_(wavefunction->same_a_b_orbs()) {}

void MOWriter::write() {
    // Get the molecule for ease
    BasisSet &basisset = *wavefunction_->basisset().get();
    Molecule &mol = *basisset.molecule().get();

    // Convert Ca & Cb
    // make copies
    Matrix Ca(wavefunction_->Ca());
    Matrix Cb(wavefunction_->Cb());
    Vector &Ea = *wavefunction_->epsilon_a().get();
    Vector &Eb = *wavefunction_->epsilon_b().get();

    auto pl = std::make_shared<PetiteList>(wavefunction_->basisset(), wavefunction_->integral());

    // get the "aotoso" transformation matrix, ao by so
    SharedMatrix aotoso = pl->aotoso();
    // need dimensions
    const Dimension aos = pl->AO_basisdim();
    const Dimension sos = pl->SO_basisdim();
    const Dimension mos = wavefunction_->nmopi();

    auto Ca_ao_mo = std::make_shared<Matrix>("Ca AO x MO", aos, mos);
    auto Cb_ao_mo = std::make_shared<Matrix>("Cb AO x MO", aos, mos);

    // do the half transform
    Ca_ao_mo->gemm(false, false, 1.0, aotoso, Ca, 0.0);
    Cb_ao_mo->gemm(false, false, 1.0, aotoso, Cb, 0.0);

    int nirrep = Ca_ao_mo->nirrep();

    // order orbitals in terms of energy:
    int minorb;
    nmo = mos.sum();

    map.assign(nmo, 0);
    std::vector<bool> skip(nmo, false);
    for (int orb = 0; orb < nmo; orb++) {
        int count = 0;
        double minen = 1.0e9;
        for (int h = 0; h < nirrep; h++) {
            for (int n = 0; n < wavefunction_->nmopi()[h]; n++) {
                if (skip[count]) {
                    count++;
                    continue;
                }
                if (Ea.get(h, n) <= minen) {
                    minen = Ea.get(h, n);
                    minorb = count;
                }

                count++;
            }
        }
        map[orb] = minorb;
        skip[minorb] = true;
    }

    // reorder orbitals:
    nso = wavefunction_->nso();
    eps.assign(nmo, 0.0);
    sym.assign(nmo, 0);
    occ.assign(nmo, 0);
    C_data.assign(nmo * nso, 0.0);

    int count = 0;
    int extra = restricted_ ? 1 : 0;
    for (int h = 0; h < nirrep; h++) {
        double **Ca_old = Ca_ao_mo->pointer(h);
        for (int n = 0; n < wavefunction_->nmopi()[h]; n++) {
            occ[count] = n < (wavefunction_->doccpi()[h] + wavefunction_->soccpi()[h]) ? 1 : 0;
            occ[count] += n < wavefunction_->doccpi()[h] ? extra : 0;
            eps[count] = Ea.get(h, n);
            sym[count] = h;
            for (int mu = 0; mu < nso; mu++) {
                C_data[mu * nmo + count] = Ca_old[mu][n];
            }
            count++;
        }
    }

    // dump to output file
    outfile->Printf("\n");
    if (restricted_)
        outfile->Printf("  ==> Molecular Orbitals <==\n");
    else
        outfile->Printf("  ==> Alpha-Spin Molecular Orbitals <==\n");
    outfile->Printf("\n");

    write_mos(mol);

    // now for beta spin
    if (!restricted_) {
        // order orbitals in terms of energy
        std::fill(skip.begin(), skip.end(), false);
        for (int orb = 0; orb < nmo; orb++) {
            int count = 0;
            double minen = 1.0e9;
            for (int h = 0; h < nirrep; h++) {
                for (int n = 0; n < wavefunction_->nmopi()[h]; n++) {
                    if (skip[count]) {
                        count++;
                        continue;
                    }

                    if (Eb.get(h, n) <= minen) {
                        minen = Eb.get(h, n);
                        minorb = count;
                    }
                    count++;
                }
            }
            map[orb] = minorb;
            skip[minorb] = true;
        }

        // reorder orbitals:
        std::fill(C_data.begin(), C_data.end(), 0.0);
        count = 0;
        for (int h = 0; h < nirrep; h++) {
            double **Ca_old = Cb_ao_mo->pointer(h);
            for (int n = 0; n < wavefunction_->nmopi()[h]; n++) {
                occ[count] = n < wavefunction_->doccpi()[h] ? 1 : 0;
                eps[count] = Eb.get(h, n);
                sym[count] = h;
                for (int mu = 0; mu < nso; mu++) {
                    C_data[mu * nmo + count] = Ca_old[mu][n];
                }
                count++;
            }
        }

        // dump to output file
        outfile->Printf("\n");
        outfile->Printf("  ==> Beta-Spin Molecular Orbitals <==\n");
        outfile->Printf("\n");
        write_mos(mol);
    }
}

void MOWriter::write_mos(Molecule &mol) {
    CharacterTable ct = mol.point_group()->char_table();

    BasisSet &basisset = *wavefunction_->basisset().get();

    std::vector<std::string> ao_labels;
    for (int s = 0; s < basisset.nshell(); s++) {
        GaussianShell shell = basisset.shell(s);
        int center = shell.ncenter() + 1;
        int am = shell.am();
        char amchar = shell.amchar();
        std::string basename = mol.symbol(shell.ncenter()) + std::to_string(center) + " ";
        basename += char(amchar);

        if (shell.is_pure()) {
            ao_labels.push_back(basename + "0");
            for (int i = 0; i < am; i++) {
                ao_labels.push_back(basename + "+" + std::to_string(i + 1));
                ao_labels.push_back(basename + "-" + std::to_string(i + 1));
            }
            continue;
        }

        for (int j = 0; j < am + 1; j++) {
            int lx = am - j;
            for (int lz = 0; lz < j + 1; lz++) {
                int ly = j - lz;
                std::string x = "";
                for (int count = 0; count < lx; count++) x += "x";
                std::string y = "";
                for (int count = 0; count < ly; count++) y += "y";
                std::string z = "";
                for (int count = 0; count < lz; count++) z += "z";
                std::string name = basename + x + y + z;
                ao_labels.push_back(basename + x + y + z);
            }
        }
    }

    // print mos (5 columns)
    int ncols = 5;
    int ncolsleft = nmo % ncols;
    int nrows = (nmo - ncolsleft) / ncols;

    // print the full rows:
    int count = 0;
    for (int i = 0; i < nrows; i++) {
        // print blank space
        outfile->Printf("                ");
        // print mo number
        for (int j = 0; j < ncols; j++) {
            outfile->Printf("%13d", count + j + 1);
        }
        outfile->Printf("\n");
        outfile->Printf("\n");
        // print orbitals
        for (int mu = 0; mu < nso; mu++) {
            // print ao labels
            outfile->Printf(" %-4d %-10s", mu + 1, ao_labels[mu].c_str());
            for (int j = 0; j < ncols; j++) {
                outfile->Printf("%13.7lf", C_data[mu * nmo + map[count + j]]);
            }
            outfile->Printf("\n");
        }
        outfile->Printf("\n");
        // print energy
        outfile->Printf("            Ene ");
        for (int j = 0; j < ncols; j++) {
            outfile->Printf("%13.7lf", eps[map[count + j]]);
        }
        outfile->Printf("\n");
        // print symmetry
        outfile->Printf("            Sym ");
        for (int j = 0; j < ncols; j++) {
            outfile->Printf("%13s", ct.gamma(sym[map[count + j]]).symbol());
        }
        outfile->Printf("\n");
        // print occupancy
        outfile->Printf("            Occ ");
        for (int j = 0; j < ncols; j++) {
            outfile->Printf("%13d", occ[map[count + j]]);
        }
        outfile->Printf("\n");
        outfile->Printf("\n");
        outfile->Printf("\n");
        count += ncols;
    }

    // print the partial rows:
    if (ncolsleft > 0) {
        // print blank space
        outfile->Printf("               ");
        // print mo number
        for (int j = 0; j < ncolsleft; j++) {
            outfile->Printf("%13d", count + j + 1);
        }
        outfile->Printf("\n");
        outfile->Printf("\n");
        // print orbitals
        for (int mu = 0; mu < nso; mu++) {
            // print ao labels
            outfile->Printf(" %-4d %-10s", mu + 1, ao_labels[mu].c_str());
            for (int j = 0; j < ncolsleft; j++) {
                outfile->Printf("%13.7lf", C_data[mu * nmo + map[count + j]]);
            }
            outfile->Printf("\n");
        }
        outfile->Printf("\n");
        // print energy
        outfile->Printf("            Ene ");
        for (int j = 0; j < ncolsleft; j++) {
            outfile->Printf("%13.7lf", eps[map[count + j]]);
        }
        outfile->Printf("\n");
        outfile->Printf("            Sym ");
        for (int j = 0; j < ncolsleft; j++) {
            outfile->Printf("%13s", ct.gamma(sym[map[count + j]]).symbol());
        }
        outfile->Printf("\n");
        // print occupancy
        outfile->Printf("            Occ ");
        for (int j = 0; j < ncolsleft; j++) {
            outfile->Printf("%13d", occ[map[count + j]]);
        }
        outfile->Printf("\n");
        outfile->Printf("\n");
    }
}
