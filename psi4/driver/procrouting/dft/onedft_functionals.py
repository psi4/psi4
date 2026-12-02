#
# @BEGIN LICENSE
#
# Psi4: an open-source quantum chemistry software package
#
# Copyright (c) 2007-2026 The Psi4 Developers.
#
# The copyrights for code used from other parties are included in
# the corresponding files.
#
# This file is part of Psi4.
#
# Psi4 is free software; you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, version 3.
#
# Psi4 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License along
# with Psi4; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
#
# @END LICENSE
#

"""
List of learned (OneDFT) functionals, evaluated by GauXC from a TorchScript model file.

A definition carries an "onedft" block naming its model file in place of LibXC
x_functionals/c_functionals. The model file is not distributed with Psi4; GauXC looks
for it in GAUXC_ONEDFT_MODEL_DIR, then in its own model directory. These functionals
are registered as methods only when Psi4 is built with gauxc_ENABLE_ONEDFT.
"""

funcs = []

funcs.append({
    "name": "Skala",
    "onedft": {
        "model": "skala-1.0.fun",
    },
    "description": '    Skala Learned Meta-GGA-Level XC Functional\n',
    "citation": '    G. Luise, C.-W. Huang, T. Vogels, et al., arXiv:2506.14665, 2025\n',
    "doi": "10.48550/arXiv.2506.14665",
})

# TorchScript models of traditional functionals shipped with GauXC (its OneDFT test models). They track
#   the LibXC functionals closely but not exactly (float32 parameters, density clamping, autograd
#   potentials), so they get their own names rather than shadowing LibXC PBE and TPSS.
funcs.append({
    "name": "OneDFT-PBE",
    "onedft": {
        "model": "pbe.fun",
    },
    "description": '    PBE GGA Exchange-Correlation Functional, GauXC OneDFT Model\n',
    "citation": '    J. P. Perdew et al., Phys. Rev. Lett., 77, 3865, 1996\n',
    "doi": "10.1103/PhysRevLett.77.3865",
})

funcs.append({
    "name": "OneDFT-TPSS",
    "onedft": {
        "model": "tpss.fun",
    },
    "description": '    TPSS Meta-GGA Exchange-Correlation Functional, GauXC OneDFT Model\n',
    "citation": '    J. Tao et al., Phys. Rev. Lett., 91, 146401, 2003\n',
    "doi": "10.1103/PhysRevLett.91.146401",
})

functional_list = {}
for functional in funcs:
    functional_list[functional["name"].lower()] = functional
