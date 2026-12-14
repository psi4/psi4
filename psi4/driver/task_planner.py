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

__all__ = [
    "expand_cbs_methods",
    "task_planner",
    "TaskComputers",
]

import copy
import logging
import os
from typing import Dict, Tuple, Union

from qcelemental.models.v2 import DriverEnum

from psi4 import core

from . import p4util
from .constants import pp
from .driver_findif import FiniteDifferenceComputer
from .driver_nbody import ManyBodyComputer
from .driver_cbs import CompositeComputer, composite_procedures, cbs_text_parser
from .driver_util import negotiate_convergence_criterion, negotiate_derivative_type
from .p4util.exceptions import ValidationError
from .procrouting.dft.superfunctionals import functional_uses_xdm
from .procrouting.xdm_params import has_xdm_suffix
from .task_base import AtomicComputer

logger = logging.getLogger(__name__)

TaskComputers = Union[AtomicComputer, CompositeComputer, FiniteDifferenceComputer, ManyBodyComputer]


# Documented string spellings of the dertype kwarg
_DERTYPE_LEVELS = {"none": None, "energy": 0, "gradient": 1, "first": 1, "hessian": 2, "second": 2}


def _negotiate_derivative_type(driver, method, user_dertype, uses_xdm):
    if uses_xdm and driver == "gradient":
        if isinstance(user_dertype, str):
            if user_dertype.lower() not in _DERTYPE_LEVELS:
                raise ValidationError(f"dertype ({user_dertype}) should be one of {list(_DERTYPE_LEVELS)} or an int.")
            user_dertype = _DERTYPE_LEVELS[user_dertype.lower()]
        if user_dertype not in (None, 0):
            raise NotImplementedError("Analytic XDM gradients are not implemented; use dertype=0.")
        user_dertype = 0
    return negotiate_derivative_type(driver, method, user_dertype, verbose=1)


def expand_cbs_methods(method: str, basis: str, driver: DriverEnum, **kwargs) -> Tuple[str, str, Dict]:
    """Sort out the user input method string into recognized fields. Handles cases like:

    (i) ``"mp2"`` -- passes through;
    (ii) ``"mp2/cc-pvdz"`` -- broken into method and basis fields;
    (iii) ``"mp2/cc-pv[d,t]z"`` -- processed into method="cbs" & CBSMetadata spec;
    (iv) ``method="cbs", cbsmeta=CBSMetadata`` -- passes through.

    Parameters
    ----------
    method
        User first argument to driver function. A string hint of the method --
        see cases above.
    basis
        User basis hint.
    driver
        The calling driver function. Note for finite difference that this is
        the target driver, not the means driver.

    """
    if method == 'cbs' and kwargs.get('cbsmeta', False):
        return method, basis, kwargs['cbsmeta']

    # Expand CBS methods
    if "/" in method:
        kwargs["ptype"] = driver
        cbsmeta = cbs_text_parser(method, **kwargs)

        # Single call detected
        if "cbs_metadata" not in cbsmeta:
            method = cbsmeta["method"]
            basis = cbsmeta["basis"]
        else:
            method = "cbs"
    else:
        cbsmeta = {}

    return method, basis, cbsmeta


def task_planner(driver: DriverEnum, method: str, molecule: core.Molecule, **kwargs) -> TaskComputers:
    """Plans a task graph of a complex computation.

    Canonical Task layering:
     - ManyBody - BSSE treatment, many-body expansion
     - FiniteDifference - derivatives through stencils
     - Composite - basis set extrapolation, focal-point methods
     - Atomic - analytic single-points

    Parameters
    ----------
    driver
        The resulting type of computation: e/g/h. Note that for finite difference
        this should be the target driver, not the means driver.
    method
        A string representation of the method such as "HF" or "B3LYP". Special
        cases are: "cbs".
    molecule
        A Psi4 base molecule to use.
    kwargs
        User keyword arguments, often used to configure task computers.

    Returns
    -------
    Union[AtomicComputer, CompositeComputer, FiniteDifferenceComputer, ManyBodyComputer]
        A simple (:class:`~psi4.driver.AtomicComputer`) or layered (:class:`~psi4.driver.driver_cbs.CompositeComputer`, :class:`~psi4.driver.driver_findif.FiniteDifferenceComputer`, :class:`~psi4.driver.driver_nbody.ManyBodyComputer`) task object. Layered objects contain many and multiple types of computers in a graph.

    """

    # Only pull the changed options
    keywords = p4util.prepare_options_for_set_options()

    keywords["function_kwargs"] = {}
    if "external_potentials" in kwargs:
        keywords["function_kwargs"].update({"external_potentials": kwargs.pop("external_potentials")})

    # Need to add full path to pcm file
    if "PCM__PCMSOLVER_PARSED_FNAME" in keywords.keys():
        fname = keywords["PCM__PCMSOLVER_PARSED_FNAME"]
        keywords["PCM__PCMSOLVER_PARSED_FNAME"] = os.path.join(os.getcwd(), fname)

    # Pull basis out of kwargs, override globals if user specified
    basis = kwargs.pop("basis", keywords.pop("BASIS", "(auto)"))
    method = method.lower()

    # Expand CBS methods
    method, basis, cbsmeta = expand_cbs_methods(method, basis, driver, **kwargs)
    if method in composite_procedures:
        kwargs.update({'cbs_metadata': composite_procedures[method](**kwargs)})
        method = 'cbs'

    pertinent_findif_kwargs = ['findif_irrep', 'findif_stencil_size', 'findif_step_size', 'findif_verbose']
    current_findif_kwargs = {kw: kwargs.pop(kw) for kw in pertinent_findif_kwargs if kw in kwargs}
    # explicit: 'findif_mode'

    pertinent_manybody_kwargs = ["bsse_type", "return_total_data", "max_nbody", "supersystem_ie_only", "embedding_charges", ] 
    current_manybody_kwargs = {kw: kwargs.pop(kw) for kw in pertinent_manybody_kwargs if kw in kwargs}
    # explicit: "levels"

    dft_functional = kwargs.get("dft_functional")
    needs_dispersion_metadata = driver != "energy" or current_manybody_kwargs.get("bsse_type") is not None
    dft_uses_xdm = (needs_dispersion_metadata or not callable(dft_functional)) and functional_uses_xdm(dft_functional)
    task_uses_xdm = dft_uses_xdm or has_xdm_suffix(method)
    uses_xdm = task_uses_xdm or any(has_xdm_suffix(m) for m in (kwargs.get("levels") or {}).values())
    xdm_counterpoise = False
    if current_manybody_kwargs.get("bsse_type") is not None:
        bsse_type = current_manybody_kwargs["bsse_type"]
        bsse_types = [bsse_type] if isinstance(bsse_type, str) else bsse_type
        xdm_counterpoise = uses_xdm and any(item.lower() in {"cp", "vmfc"} for item in bsse_types)
        # Counterpoise XDM energies superpose ghost-centre moments across subsystem
        # tasks after they run (procrouting/xdm_counterpoise.py). That correction
        # has no derivative, so gradients would silently miss it.
        if xdm_counterpoise and driver != "energy":
            raise NotImplementedError(f"Counterpoise-based XDM {driver}s are not implemented; use bsse_type='nocp'.")
        if uses_xdm:
            # Counterpoise and no-CP XDM energies take differently fitted damping
            # parameters, but share the full-cluster tasks.
            if (xdm_counterpoise and any(item.lower() == "nocp" for item in bsse_types)
                    and not core.has_option_changed("SCF", "XDM_DISPERSION_PARAMETERS")):
                raise ValidationError(
                    "XDM uses different damping parameters for counterpoise and no-CP energies; run "
                    "bsse_type='nocp' separately from 'cp'/'vmfc', or set XDM_DISPERSION_PARAMETERS.")
            keywords.pop("SCF__XDM_COUNTERPOISE", None)
            keywords["XDM_COUNTERPOISE"] = xdm_counterpoise

    # XDM has no analytic derivatives: gradients are finite differences of the
    # full XDM energy (see proc_table, where XDM registers for energy only).
    if uses_xdm and driver in ("hessian", "properties"):
        raise NotImplementedError(f"XDM {driver} is not implemented.")
    if driver == "gradient" and dft_uses_xdm and callable(dft_functional) and method != "cbs":
        raise ValidationError(
            "XDM gradients cannot use a callable dft_functional: QCSchema cannot pass a Python function "
            "to displaced energy calculations. Use a named functional such as 'b3lyp-xdm' or a "
            "dft_functional dictionary with XDM dispersion.")

    # Build a packet
    packet = {"molecule": molecule, "driver": driver, "method": method, "basis": basis, "keywords": keywords}

    # First check for BSSE type
    if current_manybody_kwargs.get("bsse_type", None) is not None:
        levels = kwargs.pop('levels', None)
        dertype = kwargs.pop("dertype", None)

        plan = ManyBodyComputer.from_psi4_task_planner(levels=levels, **packet, **current_manybody_kwargs)  # **kwargs)
        original_molecule = packet.pop("molecule")

        # Add tasks for every nbody level requested
        for mc_level_idx, mtd in enumerate(plan.levels.values()):
            mtdkey = plan.input_data.specification.specification[mtd].model.method
            mtdin = mtdkey if mtd == "(auto)" else mtd
            method, basis, cbsmeta = expand_cbs_methods(mtdin, basis, driver, cbsmeta=cbsmeta, **kwargs)  # NEW mtd->mtdkey
            packet.update({'method': method, 'basis': basis})

            # Tell the task builder which level to add a task list for
            # * see https://github.com/psi4/psi4/pull/1351#issuecomment-549948276 for discussion of where build_tasks logic should live
            if method == "cbs":
                # This CompositeComputer is discarded after being used for dermode.
                simplekwargs = copy.deepcopy(kwargs)
                simplecbsmeta = copy.deepcopy(cbsmeta)
                simplecbsmeta['verbose'] = 0
                dummyplan = CompositeComputer(**packet, **simplecbsmeta, molecule=original_molecule, **simplekwargs)

                methods = [sr.method for sr in dummyplan.task_list]
                # TODO: pass more info, so fn can use for managed_methods -- ref, qc_module, fc/ae, conv/df
                dermode = negotiate_derivative_type(driver, methods, dertype, verbose=1)

                if dermode[0] == dermode[1]:  # analytic
                    logger.info("PLANNING MB(CBS):  {mc_level_idx=} {packet=} {cbsmeta=} {dertype=} kw={kwargs}")
                    plan.build_tasks(CompositeComputer, **packet, mc_level_idx=mc_level_idx, **cbsmeta, **kwargs)  # TODO dertype expected in kwargs?

                else:
                    logger.info(
                        f"PLANNING MB(FD(CBS):  {mc_level_idx=} {packet=} {cbsmeta=} findif_kw={current_findif_kwargs} kw={kwargs}"
                    )
                    # untested
                    plan.build_tasks(FiniteDifferenceComputer,
                                     **packet,
                                     mc_level_idx=mc_level_idx,
                                     findif_mode=dermode,
                                     computer="composite",
                                     **cbsmeta,
                                     **current_findif_kwargs,
                                     **kwargs)
                                     # TODO dertype expected in kwargs?

            else:
                level_uses_xdm = dft_uses_xdm or has_xdm_suffix(method)
                dermode = _negotiate_derivative_type(driver, method, dertype, level_uses_xdm)
                if dermode[0] == dermode[1]:  # analytic
                    logger.info(f"PLANNING MB:  {mc_level_idx=} {packet=} {kwargs=}")
                    plan.build_tasks(AtomicComputer, **packet, mc_level_idx=mc_level_idx, **kwargs)
                                     # TODO dertype expected in kwargs?
                else:
                    logger.info(
                        f"PLANNING MB(FD):  {mc_level_idx=} {packet=} findif_kw={current_findif_kwargs} kw={kwargs}"
                    )
                    plan.build_tasks(FiniteDifferenceComputer,
                                     **packet,
                                     mc_level_idx=mc_level_idx,
                                     findif_mode=dermode,
                                     **current_findif_kwargs,
                                     **kwargs)
                                     # TODO dertype expected in kwargs?

        return plan

    # Check for CBS
    elif method == "cbs":
        kwargs.update(cbsmeta)
        # This CompositeComputer is discarded after being used for dermode. Could have used directly for analytic except for excess printing with FD
        simplekwargs = copy.deepcopy(kwargs)
        simplekwargs['verbose'] = 0
        dummyplan = CompositeComputer(**packet, **simplekwargs)

        methods = [sr.method for sr in dummyplan.task_list]
        # TODO: pass more info, so fn can use for managed_methods -- ref, qc_module, fc/ae, conv/df
        dermode = negotiate_derivative_type(driver, methods, kwargs.pop('dertype', None), verbose=1)

        if dermode[0] == dermode[1]:  # analytic
            logger.info('PLANNING CBS:  packet={packet} kw={kwargs}')
            plan = CompositeComputer(**packet, **kwargs)
            return plan
        else:
            # For FD(CBS(Atomic)), the CompositeComputer above is discarded after being used for dermode.
            logger.info(
                f'PLANNING FD(CBS):  dermode={dermode} packet={packet} findif_kw={current_findif_kwargs} kw={kwargs}')
            plan = FiniteDifferenceComputer(**packet,
                                            findif_mode=dermode,
                                            computer="composite",
                                            **current_findif_kwargs,
                                            **kwargs)
            return plan

    # Done with Wrappers -- know we want E, G, or H -- but may still be FD or AtomicComputer
    else:
        dermode = _negotiate_derivative_type(driver, method, kwargs.pop('dertype', None), task_uses_xdm)
        convcrit = negotiate_convergence_criterion(dermode, method, return_optstash=False)

        if dermode[0] == dermode[1]:  # analytic
            logger.info(f'PLANNING Atomic:  keywords={keywords}')
            return AtomicComputer(**packet, **kwargs)
        else:
            keywords.update(convcrit)
            logger.info(
                f'PLANNING FD:  dermode={dermode} keywords={keywords} findif_kw={current_findif_kwargs} kw={kwargs}')
            return FiniteDifferenceComputer(**packet,
                                            findif_mode=dermode,
                                            **current_findif_kwargs,
                                            **kwargs)
