"""
Interaction-induced one-electron properties of dimers from SAPT0 and SAPT(DFT),
``psi4.properties("sapt0" | "sapt(dft)")``: the monomer values, the first-order
polarization and exchange terms, and the second-order induction, exchange-induction,
dispersion and exchange-dispersion terms with the totals (approximate for SAPT(DFT)).

The reference values come from propSAPT v0.5.0 (https://github.com/btyrcha/propSAPT),
whose terms of each operator component were assembled into these QCVariables; the port
agrees with it to 1e-10 a.u. on the same Psi4.
"""

import numpy as np
import pytest

import psi4
from psi4 import compare_values

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.sapt]

HE_H2 = """
symmetry c1
no_com
no_reorient
units bohr
0 1
He  -2.500000000   0.000000000   0.000000000
--
0 1
H    1.775500000   0.000000000   0.000000000
H    3.224500000   0.000000000   0.000000000
"""

WATER_DIMER = """
symmetry c1
no_com
no_reorient
0 1
O   -1.41606479    0.00000000    0.00000000
H   -0.52004811    0.00000000   -0.08624091
H   -1.81884655    0.00000000   -0.89989100
--
0 1
O    1.41606479    0.00000000    0.00000000
H    1.71179607   -0.76501221    0.50083629
H    1.71179607    0.76501221    0.50083629
"""

CONVERGENCE = {"e_convergence": 1e-10, "d_convergence": 1e-11, "cphf_r_convergence": 1e-10}

# He-H2, SAPT0/aug-cc-pVDZ, SCF_TYPE DIRECT
REF_HE_H2_SAPT0 = {
    'SAPT MONOMER A DIPOLE': [-0.000666424666, -0.0, 0.0],
    'SAPT MONOMER B DIPOLE': [-3.7557148e-05, 0.0, 0.0],
    'SAPT POL10,R DIPOLE': [-0.000214727451, 0.0, -0.0],
    'SAPT POL10,R DIPOLE - A': [-0.004535069512, -0.0, -0.0],
    'SAPT POL10,R DIPOLE - B': [0.004320342061, 0.0, -0.0],
    'SAPT EXCH10(S^2) DIPOLE': [-0.016025621138, -0.0, 0.0],
    'SAPT EXCH10(S^2) DIPOLE - A': [0.005959150125, -0.0, 0.0],
    'SAPT EXCH10(S^2) DIPOLE - B': [-0.021984771263, -0.0, 0.0],
    'SAPT EXCH10 DIPOLE': [-0.016052648008, -0.0, 0.0],
    'SAPT EXCH10 DIPOLE - A': [0.005969362232, -0.0, 0.0],
    'SAPT EXCH10 DIPOLE - B': [-0.02202201024, -0.0, 0.0],
    'SAPT IND20,R DIPOLE': [0.001135562598, 0.0, -0.0],
    'SAPT IND20,R DIPOLE - A': [-0.000138626423, -0.0, -0.0],
    'SAPT IND20,R DIPOLE - B': [0.001274189021, 0.0, -0.0],
    'SAPT IND20,U DIPOLE': [0.00100747924, 0.0, -0.0],
    'SAPT IND20,U DIPOLE - A': [-0.000126851623, -0.0, -0.0],
    'SAPT IND20,U DIPOLE - B': [0.001134330863, 0.0, -0.0],
    'SAPT EXCH-IND20,R(S^2) DIPOLE': [-0.002163041484, -0.0, 0.0],
    'SAPT EXCH-IND20,U(S^2) DIPOLE': [-0.001639929098, -0.0, 0.0],
    'SAPT DISP20,U DIPOLE': [0.001681566167, 0.0, -0.0],
    'SAPT DISP20,U DIPOLE - A': [-0.000570087029, 0.0, -0.0],
    'SAPT DISP20,U DIPOLE - B': [0.002251653196, -0.0, -0.0],
    'SAPT EXCH-DISP20,U(S^2) DIPOLE': [-0.000237157197, -0.0, 0.0],
    'SAPT IND DIPOLE': [-0.001027478886, 0.0, 0.0],
    'SAPT DISP DIPOLE': [0.00144440897, 0.0, -0.0],
    'SAPT TOTAL DIPOLE': [-0.015850445376, -0.0, -0.0],
    'SAPT MONOMER A QUADRUPOLE': [[-0.793369038733, -0.0, -0.0], [-0.0, -0.798317558007, 0.0],
                                  [-0.0, 0.0, -0.798317558007]],
    'SAPT MONOMER B QUADRUPOLE': [[-1.075117252717, -0.0, 0.0], [-0.0, -1.564897242189, -0.0],
                                  [0.0, -0.0, -1.564897242189]],
    'SAPT POL10,R QUADRUPOLE': [[0.029805473662, 0.0, -0.0], [0.0, -7.17547e-05, 0.0], [-0.0, 0.0, -7.17547e-05]],
    'SAPT POL10,R QUADRUPOLE - A': [[0.020173323423, 0.0, 0.0], [0.0, 0.000155718774, -0.0],
                                    [0.0, -0.0, 0.000155718774]],
    'SAPT POL10,R QUADRUPOLE - B': [[0.009632150239, 0.0, -0.0], [0.0, -0.000227473474, 0.0],
                                    [-0.0, 0.0, -0.000227473474]],
    'SAPT EXCH10(S^2) QUADRUPOLE': [[-0.057776521313, -0.0, 0.0], [-0.0, 0.005465853993, 0.0],
                                    [0.0, 0.0, 0.005465853993]],
    'SAPT EXCH10(S^2) QUADRUPOLE - A': [[-0.01389998052, -0.0, 0.0], [-0.0, 0.002295703624, 0.0],
                                        [0.0, 0.0, 0.002295703624]],
    'SAPT EXCH10(S^2) QUADRUPOLE - B': [[-0.043876540793, -0.0, 0.0], [-0.0, 0.003170150369, -0.0],
                                        [0.0, -0.0, 0.003170150369]],
    'SAPT EXCH10 QUADRUPOLE': [[-0.057880706346, -0.0, 0.0], [-0.0, 0.005475807242, 0.0], [0.0, 0.0, 0.005475807242]],
    'SAPT EXCH10 QUADRUPOLE - A': [[-0.013925994723, -0.0, 0.0], [-0.0, 0.002299989748, 0.0],
                                   [0.0, 0.0, 0.002299989748]],
    'SAPT EXCH10 QUADRUPOLE - B': [[-0.043954711623, -0.0, 0.0], [-0.0, 0.003175817494, -0.0],
                                   [0.0, -0.0, 0.003175817494]],
    'SAPT IND20,R QUADRUPOLE': [[0.00033710635, 0.0, -0.0], [0.0, -0.000337116592, -0.0],
                                [-0.0, -0.0, -0.000337116592]],
    'SAPT IND20,R QUADRUPOLE - A': [[-6.8459793e-05, 0.0, 0.0], [0.0, -0.000130767875, 0.0],
                                    [0.0, 0.0, -0.000130767875]],
    'SAPT IND20,R QUADRUPOLE - B': [[0.000405566143, 0.0, -0.0], [0.0, -0.000206348717, -0.0],
                                    [-0.0, -0.0, -0.000206348717]],
    'SAPT IND20,U QUADRUPOLE': [[0.000631857901, 0.0, -0.0], [0.0, -0.000271002999, -0.0],
                                [-0.0, -0.0, -0.000271002999]],
    'SAPT IND20,U QUADRUPOLE - A': [[2.16204e-05, 0.0, 0.0], [0.0, -0.000106536365, 0.0], [0.0, 0.0, -0.000106536365]],
    'SAPT IND20,U QUADRUPOLE - B': [[0.000610237501, 0.0, -0.0], [0.0, -0.000164466634, -0.0],
                                    [-0.0, -0.0, -0.000164466634]],
    'SAPT EXCH-IND20,R(S^2) QUADRUPOLE': [[-0.002299257293, 0.0, 0.0], [0.0, 0.0001958684, -0.0],
                                          [0.0, -0.0, 0.0001958684]],
    'SAPT EXCH-IND20,U(S^2) QUADRUPOLE': [[-0.001868881311, 0.0, 0.0], [0.0, 0.000143028877, -0.0],
                                          [0.0, -0.0, 0.000143028877]],
    'SAPT DISP20,U QUADRUPOLE': [[0.007085194583, -0.0, -0.0], [-0.0, -0.001294247407, -0.0],
                                 [-0.0, -0.0, -0.001294247407]],
    'SAPT DISP20,U QUADRUPOLE - A': [[0.001255972686, -0.0, 0.0], [-0.0, -0.000562378213, -0.0],
                                     [0.0, -0.0, -0.000562378213]],
    'SAPT DISP20,U QUADRUPOLE - B': [[0.005829221897, 0.0, -0.0], [0.0, -0.000731869194, -0.0],
                                     [-0.0, -0.0, -0.000731869194]],
    'SAPT EXCH-DISP20,U(S^2) QUADRUPOLE': [[-0.001139523355, 0.0, 0.0], [0.0, 0.000150839121, -0.0],
                                           [0.0, -0.0, 0.000150839121]],
    'SAPT IND QUADRUPOLE': [[-0.001962150943, 0.0, 0.0], [0.0, -0.000141248192, -0.0], [0.0, -0.0, -0.000141248192]],
    'SAPT DISP QUADRUPOLE': [[0.005945671228, -0.0, -0.0], [-0.0, -0.001143408286, -0.0],
                             [-0.0, -0.0, -0.001143408286]],
    'SAPT TOTAL QUADRUPOLE': [[-0.024091712399, -0.0, 0.0], [-0.0, 0.004119396064, -0.0], [0.0, -0.0, 0.004119396064]],
    'SAPT MONOMER A OCTUPOLE': [[[5.953429697466, 0.0, 0.0], [0.0, 1.992559035438, 0.0], [0.0, 0.0, 1.992559035438]],
                                [[0.0, 1.992559035438, 0.0], [1.992559035438, -0.0, 0.0], [0.0, 0.0, -0.0]],
                                [[0.0, 0.0, 1.992559035438], [0.0, 0.0, -0.0], [1.992559035438, -0.0, 0.0]]],
    'SAPT MONOMER B OCTUPOLE': [[[-8.076795996831, -0.0, 0.0], [-0.0, -3.908630406444, 0.0],
                                 [0.0, 0.0, -3.908630406444]],
                                [[-0.0, -3.908630406444, 0.0], [-3.908630406444, 0.0, 0.0], [0.0, 0.0, 0.0]],
                                [[0.0, 0.0, -3.908630406444], [0.0, 0.0, 0.0], [-3.908630406444, 0.0, 0.0]]],
    'SAPT POL10,R OCTUPOLE': [[[-0.036560745934, 0.0, -0.0], [0.0, 0.000545288859, 0.0], [-0.0, 0.0, 0.000545288859]],
                              [[0.0, 0.000545288859, 0.0], [0.000545288859, 0.0, -0.0], [0.0, -0.0, 0.0]],
                              [[-0.0, 0.0, 0.000545288859], [0.0, -0.0, 0.0], [0.000545288859, 0.0, -0.0]]],
    'SAPT POL10,R OCTUPOLE - A': [[[-0.082388170843, -0.0, -0.0], [-0.0, -0.003893261094, -0.0],
                                   [-0.0, -0.0, -0.003893261094]],
                                  [[-0.0, -0.003893261094, -0.0], [-0.003893261094, -0.0, -0.0], [-0.0, -0.0, -0.0]],
                                  [[-0.0, -0.0, -0.003893261094], [-0.0, -0.0, -0.0], [-0.003893261094, -0.0, -0.0]]],
    'SAPT POL10,R OCTUPOLE - B': [[[0.04582742491, 0.0, -0.0], [0.0, 0.004438549954, 0.0], [-0.0, 0.0,
                                                                                            0.004438549954]],
                                  [[0.0, 0.004438549954, 0.0], [0.004438549954, 0.0, -0.0], [0.0, -0.0, 0.0]],
                                  [[-0.0, 0.0, 0.004438549954], [0.0, -0.0, 0.0], [0.004438549954, 0.0, -0.0]]],
    'SAPT EXCH10(S^2) OCTUPOLE': [[[-0.175573981562, -0.0, 0.0], [-0.0, -0.022172037679, 0.0],
                                   [0.0, 0.0, -0.022172037679]],
                                  [[-0.0, -0.022172037679, 0.0], [-0.022172037679, -0.0, 0.0], [0.0, 0.0, -0.0]],
                                  [[0.0, 0.0, -0.022172037679], [0.0, 0.0, -0.0], [-0.022172037679, -0.0, 0.0]]],
    'SAPT EXCH10(S^2) OCTUPOLE - A': [[[0.05268817706, -0.0, 0.0], [-0.0, 0.001985893714, 0.0],
                                       [0.0, 0.0, 0.001985893714]],
                                      [[-0.0, 0.001985893714, 0.0], [0.001985893714, -0.0, 0.0], [0.0, 0.0, -0.0]],
                                      [[0.0, 0.0, 0.001985893714], [0.0, 0.0, -0.0], [0.001985893714, -0.0, 0.0]]],
    'SAPT EXCH10(S^2) OCTUPOLE - B': [[[-0.228262158622, -0.0, 0.0], [-0.0, -0.024157931393, 0.0],
                                       [0.0, 0.0, -0.024157931393]],
                                      [[-0.0, -0.024157931393, 0.0], [-0.024157931393, -0.0, 0.0], [0.0, 0.0, -0.0]],
                                      [[0.0, 0.0, -0.024157931393], [0.0, 0.0, -0.0], [-0.024157931393, -0.0, 0.0]]],
    'SAPT EXCH10 OCTUPOLE': [[[-0.175864578797, -0.0, 0.0], [-0.0, -0.022210318452, 0.0], [0.0, 0.0, -0.022210318452]],
                             [[-0.0, -0.022210318452, 0.0], [-0.022210318452, -0.0, 0.0], [0.0, 0.0, -0.0]],
                             [[0.0, 0.0, -0.022210318452], [0.0, 0.0, -0.0], [-0.022210318452, -0.0, 0.0]]],
    'SAPT EXCH10 OCTUPOLE - A': [[[0.052781780981, -0.0, 0.0], [-0.0, 0.001988185152, 0.0], [0.0, 0.0,
                                                                                             0.001988185152]],
                                 [[-0.0, 0.001988185152, 0.0], [0.001988185152, -0.0, 0.0], [0.0, 0.0, -0.0]],
                                 [[0.0, 0.0, 0.001988185152], [0.0, 0.0, -0.0], [0.001988185152, -0.0, 0.0]]],
    'SAPT EXCH10 OCTUPOLE - B': [[[-0.228646359778, -0.0, 0.0], [-0.0, -0.024198503603, 0.0],
                                  [0.0, 0.0, -0.024198503603]],
                                 [[-0.0, -0.024198503603, 0.0], [-0.024198503603, -0.0, 0.0], [0.0, 0.0, -0.0]],
                                 [[0.0, 0.0, -0.024198503603], [0.0, 0.0, -0.0], [-0.024198503603, -0.0, 0.0]]],
    'SAPT IND20,R OCTUPOLE': [[[0.006415721255, 0.0, -0.0], [0.0, 0.001167567778, 0.0], [-0.0, 0.0, 0.001167567778]],
                              [[0.0, 0.001167567778, 0.0], [0.001167567778, 0.0, -0.0], [0.0, -0.0, 0.0]],
                              [[-0.0, 0.0, 0.001167567778], [0.0, -0.0, 0.0], [0.001167567778, 0.0, -0.0]]],
    'SAPT IND20,R OCTUPOLE - A': [[[0.000675531694, -0.0, -0.0], [-0.0, 0.000218529491, 0.0],
                                   [-0.0, 0.0, 0.000218529491]],
                                  [[-0.0, 0.000218529491, 0.0], [0.000218529491, -0.0, -0.0], [0.0, -0.0, -0.0]],
                                  [[-0.0, 0.0, 0.000218529491], [0.0, -0.0, -0.0], [0.000218529491, -0.0, -0.0]]],
    'SAPT IND20,R OCTUPOLE - B': [[[0.00574018956, 0.0, -0.0], [0.0, 0.000949038287, 0.0], [-0.0, 0.0,
                                                                                            0.000949038287]],
                                  [[0.0, 0.000949038287, 0.0], [0.000949038287, 0.0, -0.0], [0.0, -0.0, 0.0]],
                                  [[-0.0, 0.0, 0.000949038287], [0.0, -0.0, 0.0], [0.000949038287, 0.0, -0.0]]],
    'SAPT IND20,U OCTUPOLE': [[[0.006080596089, 0.0, -0.0], [0.0, 0.001067320837, 0.0], [-0.0, 0.0, 0.001067320837]],
                              [[0.0, 0.001067320837, 0.0], [0.001067320837, 0.0, -0.0], [0.0, -0.0, 0.0]],
                              [[-0.0, 0.0, 0.001067320837], [0.0, -0.0, 0.0], [0.001067320837, 0.0, -0.0]]],
    'SAPT IND20,U OCTUPOLE - A': [[[0.00021559446, -0.0, -0.0], [-0.0, 0.00016913525, 0.0], [-0.0, 0.0,
                                                                                             0.00016913525]],
                                  [[-0.0, 0.00016913525, 0.0], [0.00016913525, -0.0, -0.0], [0.0, -0.0, -0.0]],
                                  [[-0.0, 0.0, 0.00016913525], [0.0, -0.0, -0.0], [0.00016913525, -0.0, -0.0]]],
    'SAPT IND20,U OCTUPOLE - B': [[[0.005865001629, 0.0, -0.0], [0.0, 0.000898185587, 0.0],
                                   [-0.0, 0.0, 0.000898185587]],
                                  [[0.0, 0.000898185587, 0.0], [0.000898185587, 0.0, -0.0], [0.0, -0.0, 0.0]],
                                  [[-0.0, 0.0, 0.000898185587], [0.0, -0.0, 0.0], [0.000898185587, 0.0, -0.0]]],
    'SAPT EXCH-IND20,R(S^2) OCTUPOLE':
    [[[-0.022725864925, -0.0, 0.0], [-0.0, -0.002449425095, -0.0], [0.0, -0.0, -0.002449425095]],
     [[-0.0, -0.002449425095, -0.0], [-0.002449425095, -0.0, 0.0], [-0.0, 0.0, -0.0]],
     [[0.0, -0.0, -0.002449425095], [-0.0, 0.0, -0.0], [-0.002449425095, -0.0, 0.0]]],
    'SAPT EXCH-IND20,U(S^2) OCTUPOLE':
    [[[-0.017047242997, -0.0, 0.0], [-0.0, -0.001836479527, -0.0], [0.0, -0.0, -0.001836479527]],
     [[-0.0, -0.001836479527, -0.0], [-0.001836479527, -0.0, 0.0], [-0.0, 0.0, -0.0]],
     [[0.0, -0.0, -0.001836479527], [-0.0, 0.0, -0.0], [-0.001836479527, -0.0, 0.0]]],
    'SAPT DISP20,U OCTUPOLE': [[[0.020035736938, 0.0, -0.0], [0.0, 0.002163123171, 0.0], [-0.0, 0.0, 0.002163123171]],
                               [[0.0, 0.002163123171, 0.0], [0.002163123171, 0.0, -0.0], [0.0, -0.0, 0.0]],
                               [[-0.0, 0.0, 0.002163123171], [0.0, -0.0, 0.0], [0.002163123171, 0.0, -0.0]]],
    'SAPT DISP20,U OCTUPOLE - A': [[[-0.002872232215, 0.0, -0.0], [0.0, 0.000692358884, 0.0],
                                    [-0.0, 0.0, 0.000692358884]],
                                   [[0.0, 0.000692358884, 0.0], [0.000692358884, 0.0, -0.0], [0.0, -0.0, 0.0]],
                                   [[-0.0, 0.0, 0.000692358884], [0.0, -0.0, 0.0], [0.000692358884, 0.0, -0.0]]],
    'SAPT DISP20,U OCTUPOLE - B': [[[0.022907969153, 0.0, -0.0], [0.0, 0.001470764287, -0.0],
                                    [-0.0, -0.0, 0.001470764287]],
                                   [[0.0, 0.001470764287, -0.0], [0.001470764287, -0.0, -0.0], [-0.0, -0.0, -0.0]],
                                   [[-0.0, -0.0, 0.001470764287], [-0.0, -0.0, -0.0], [0.001470764287, -0.0, -0.0]]],
    'SAPT EXCH-DISP20,U(S^2) OCTUPOLE': [[[-0.002976889571, -0.0, 0.0], [-0.0, -0.000373608992, 0.0],
                                          [0.0, 0.0, -0.000373608992]],
                                         [[-0.0, -0.000373608992, 0.0], [-0.000373608992, -0.0, -0.0],
                                          [0.0, -0.0, -0.0]],
                                         [[0.0, 0.0, -0.000373608992], [0.0, -0.0, -0.0],
                                          [-0.000373608992, -0.0, -0.0]]],
    'SAPT IND OCTUPOLE': [[[-0.016310143671, -0.0, 0.0], [-0.0, -0.001281857317, 0.0], [0.0, 0.0, -0.001281857317]],
                          [[-0.0, -0.001281857317, 0.0], [-0.001281857317, -0.0, 0.0], [0.0, 0.0, -0.0]],
                          [[0.0, 0.0, -0.001281857317], [0.0, 0.0, -0.0], [-0.001281857317, -0.0, 0.0]]],
    'SAPT DISP OCTUPOLE': [[[0.017058847367, 0.0, -0.0], [0.0, 0.001789514179, 0.0], [-0.0, 0.0, 0.001789514179]],
                           [[0.0, 0.001789514179, 0.0], [0.001789514179, 0.0, -0.0], [0.0, -0.0, 0.0]],
                           [[-0.0, 0.0, 0.001789514179], [0.0, -0.0, 0.0], [0.001789514179, 0.0, -0.0]]],
    'SAPT TOTAL OCTUPOLE': [[[-0.211676621034, -0.0, -0.0], [-0.0, -0.02115737273, 0.0], [-0.0, 0.0, -0.02115737273]],
                            [[-0.0, -0.02115737273, 0.0], [-0.02115737273, -0.0, -0.0], [0.0, -0.0, -0.0]],
                            [[-0.0, 0.0, -0.02115737273], [0.0, -0.0, -0.0], [-0.02115737273, -0.0, -0.0]]],
    'SAPT MONOMER A ESP AT CENTER 1':
    -3.361382870621,
    'SAPT MONOMER B ESP AT CENTER 1':
    0.004133157124,
    'SAPT POL10,R ESP AT CENTER 1':
    0.000106655344,
    'SAPT POL10,R ESP AT CENTER 1 - A':
    0.000522242428,
    'SAPT POL10,R ESP AT CENTER 1 - B':
    -0.000415587084,
    'SAPT EXCH10(S^2) ESP AT CENTER 1':
    -0.000706402372,
    'SAPT EXCH10(S^2) ESP AT CENTER 1 - A':
    -0.002808647429,
    'SAPT EXCH10(S^2) ESP AT CENTER 1 - B':
    0.002102245057,
    'SAPT EXCH10 ESP AT CENTER 1':
    -0.000708497287,
    'SAPT EXCH10 ESP AT CENTER 1 - A':
    -0.002814116834,
    'SAPT EXCH10 ESP AT CENTER 1 - B':
    0.002105619547,
    'SAPT IND20,R ESP AT CENTER 1':
    -2.894993e-06,
    'SAPT IND20,R ESP AT CENTER 1 - A':
    0.000212908542,
    'SAPT IND20,R ESP AT CENTER 1 - B':
    -0.000215803535,
    'SAPT IND20,U ESP AT CENTER 1':
    -1.156212e-05,
    'SAPT IND20,U ESP AT CENTER 1 - A':
    0.000175056561,
    'SAPT IND20,U ESP AT CENTER 1 - B':
    -0.000186618682,
    'SAPT EXCH-IND20,R(S^2) ESP AT CENTER 1':
    0.00014648489,
    'SAPT EXCH-IND20,U(S^2) ESP AT CENTER 1':
    0.000116073741,
    'SAPT DISP20,U ESP AT CENTER 1':
    0.000538064374,
    'SAPT DISP20,U ESP AT CENTER 1 - A':
    0.000691964185,
    'SAPT DISP20,U ESP AT CENTER 1 - B':
    -0.000153899811,
    'SAPT EXCH-DISP20,U(S^2) ESP AT CENTER 1':
    -4.1799826e-05,
    'SAPT IND ESP AT CENTER 1':
    0.000143589897,
    'SAPT DISP ESP AT CENTER 1':
    0.000496264548,
    'SAPT TOTAL ESP AT CENTER 1':
    3.8012502e-05,
    'SAPT MONOMER A ESP AT CENTER 2':
    -5.917675e-06,
    'SAPT MONOMER B ESP AT CENTER 2':
    -1.080195502955,
    'SAPT POL10,R ESP AT CENTER 2':
    7.1595918e-05,
    'SAPT POL10,R ESP AT CENTER 2 - A':
    -0.000321601819,
    'SAPT POL10,R ESP AT CENTER 2 - B':
    0.000393197737,
    'SAPT EXCH10(S^2) ESP AT CENTER 2':
    -0.00160438739,
    'SAPT EXCH10(S^2) ESP AT CENTER 2 - A':
    0.000623063627,
    'SAPT EXCH10(S^2) ESP AT CENTER 2 - B':
    -0.002227451017,
    'SAPT EXCH10 ESP AT CENTER 2':
    -0.001607286981,
    'SAPT EXCH10 ESP AT CENTER 2 - A':
    0.000624070302,
    'SAPT EXCH10 ESP AT CENTER 2 - B':
    -0.002231357284,
    'SAPT IND20,R ESP AT CENTER 2':
    0.000293034114,
    'SAPT IND20,R ESP AT CENTER 2 - A':
    -3.3404404e-05,
    'SAPT IND20,R ESP AT CENTER 2 - B':
    0.000326438518,
    'SAPT IND20,U ESP AT CENTER 2':
    0.00023973694,
    'SAPT IND20,U ESP AT CENTER 2 - A':
    -2.8186809e-05,
    'SAPT IND20,U ESP AT CENTER 2 - B':
    0.000267923749,
    'SAPT EXCH-IND20,R(S^2) ESP AT CENTER 2':
    -0.000237941363,
    'SAPT EXCH-IND20,U(S^2) ESP AT CENTER 2':
    -0.00018119806,
    'SAPT DISP20,U ESP AT CENTER 2':
    0.000197009785,
    'SAPT DISP20,U ESP AT CENTER 2 - A':
    -4.8816897e-05,
    'SAPT DISP20,U ESP AT CENTER 2 - B':
    0.000245826681,
    'SAPT EXCH-DISP20,U(S^2) ESP AT CENTER 2':
    -2.1282923e-05,
    'SAPT IND ESP AT CENTER 2':
    5.5092751e-05,
    'SAPT DISP ESP AT CENTER 2':
    0.000175726861,
    'SAPT TOTAL ESP AT CENTER 2':
    -0.001304871451,
    'SAPT MONOMER A ESP AT CENTER 3':
    -8.408828e-06,
    'SAPT MONOMER B ESP AT CENTER 3':
    -1.080346961277,
    'SAPT POL10,R ESP AT CENTER 3':
    0.000614436384,
    'SAPT POL10,R ESP AT CENTER 3 - A':
    -0.000163675551,
    'SAPT POL10,R ESP AT CENTER 3 - B':
    0.000778111936,
    'SAPT EXCH10(S^2) ESP AT CENTER 3':
    -0.003615947949,
    'SAPT EXCH10(S^2) ESP AT CENTER 3 - A':
    0.000326364675,
    'SAPT EXCH10(S^2) ESP AT CENTER 3 - B':
    -0.003942312624,
    'SAPT EXCH10 ESP AT CENTER 3':
    -0.003622308246,
    'SAPT EXCH10 ESP AT CENTER 3 - A':
    0.000326885089,
    'SAPT EXCH10 ESP AT CENTER 3 - B':
    -0.003949193335,
    'SAPT IND20,R ESP AT CENTER 3':
    0.000198158806,
    'SAPT IND20,R ESP AT CENTER 3 - A':
    -1.2567998e-05,
    'SAPT IND20,R ESP AT CENTER 3 - B':
    0.000210726804,
    'SAPT IND20,U ESP AT CENTER 3':
    0.000178036528,
    'SAPT IND20,U ESP AT CENTER 3 - A':
    -1.0638723e-05,
    'SAPT IND20,U ESP AT CENTER 3 - B':
    0.00018867525,
    'SAPT EXCH-IND20,R(S^2) ESP AT CENTER 3':
    -0.000334004327,
    'SAPT EXCH-IND20,U(S^2) ESP AT CENTER 3':
    -0.000256403144,
    'SAPT DISP20,U ESP AT CENTER 3':
    0.000549797915,
    'SAPT DISP20,U ESP AT CENTER 3 - A':
    -2.4567611e-05,
    'SAPT DISP20,U ESP AT CENTER 3 - B':
    0.000574365526,
    'SAPT EXCH-DISP20,U(S^2) ESP AT CENTER 3':
    -6.2297738e-05,
    'SAPT IND ESP AT CENTER 3':
    -0.000135845521,
    'SAPT DISP ESP AT CENTER 3':
    0.000487500177,
    'SAPT TOTAL ESP AT CENTER 3':
    -0.002656217206,
    'SAPT MONOMER A MULLIKEN CHARGES': [-1.514676e-06, -0.009460828631, 0.009462343307],
    'SAPT MONOMER B MULLIKEN CHARGES': [0.002991947833, 0.009281786833, -0.012273734666],
    'SAPT POL10,R MULLIKEN CHARGES': [0.00014463965, 0.003430380682, -0.003575020332],
    'SAPT POL10,R MULLIKEN CHARGES - A': [0.000741352294, -0.000164531442, -0.000576820852],
    'SAPT POL10,R MULLIKEN CHARGES - B': [-0.000596712644, 0.003594912125, -0.00299819948],
    'SAPT EXCH10(S^2) MULLIKEN CHARGES': [0.002230418664, 0.006644802607, -0.008875221271],
    'SAPT EXCH10(S^2) MULLIKEN CHARGES - A': [-0.001902943944, 0.005345452533, -0.003442508589],
    'SAPT EXCH10(S^2) MULLIKEN CHARGES - B': [0.004133362608, 0.001299350074, -0.005432712682],
    'SAPT EXCH10 MULLIKEN CHARGES': [0.002233628107, 0.006642777429, -0.008876405537],
    'SAPT EXCH10 MULLIKEN CHARGES - A': [-0.001907036078, 0.005353426777, -0.003446390699],
    'SAPT EXCH10 MULLIKEN CHARGES - B': [0.004140664185, 0.001289350652, -0.005430014838],
    'SAPT IND20,R MULLIKEN CHARGES': [-0.000243562258, -7.5749186e-05, 0.000319311444],
    'SAPT IND20,R MULLIKEN CHARGES - A': [7.7608692e-05, -0.000224262382, 0.00014665369],
    'SAPT IND20,R MULLIKEN CHARGES - B': [-0.00032117095, 0.000148513196, 0.000172657754],
    'SAPT IND20,U MULLIKEN CHARGES': [-0.000215107715, 0.000149857578, 6.5250137e-05],
    'SAPT IND20,U MULLIKEN CHARGES - A': [6.2333837e-05, -0.000201213826, 0.000138879989],
    'SAPT IND20,U MULLIKEN CHARGES - B': [-0.000277441552, 0.000351071404, -7.3629852e-05],
    'SAPT EXCH-IND20,R(S^2) MULLIKEN CHARGES': [0.000307449321, -1.9758092e-05, -0.000287691229],
    'SAPT EXCH-IND20,U(S^2) MULLIKEN CHARGES': [0.000229974718, -7.0229072e-05, -0.000159745647],
    'SAPT DISP20,U MULLIKEN CHARGES': [-2.2446982e-05, 0.000739057648, -0.000716610666],
    'SAPT DISP20,U MULLIKEN CHARGES - A': [0.000248034838, -0.000137724764, -0.000110310074],
    'SAPT DISP20,U MULLIKEN CHARGES - B': [-0.00027048182, 0.000876782412, -0.000606300592],
    'SAPT EXCH-DISP20,U(S^2) MULLIKEN CHARGES': [1.9713946e-05, -0.00038246414, 0.000362750195],
    'SAPT IND MULLIKEN CHARGES': [6.3887063e-05, -9.5507278e-05, 3.1620215e-05],
    'SAPT DISP MULLIKEN CHARGES': [-2.733036e-06, 0.000356593508, -0.000353860471],
    'SAPT TOTAL MULLIKEN CHARGES': [0.002439421783, 0.010334244341, -0.012773666125],
    'SAPT MONOMER A LOWDIN CHARGES': [0.031800498127, -0.029186902364, -0.002613595763],
    'SAPT MONOMER B LOWDIN CHARGES': [-0.011993091586, 0.005265171033, 0.006727920554],
    'SAPT POL10,R LOWDIN CHARGES': [-9.2277485e-05, -9.3014725e-05, 0.00018529221],
    'SAPT POL10,R LOWDIN CHARGES - A': [0.000520709988, -0.000460763459, -5.994653e-05],
    'SAPT POL10,R LOWDIN CHARGES - B': [-0.000612987473, 0.000367748734, 0.000245238739],
    'SAPT EXCH10(S^2) LOWDIN CHARGES': [0.001754269752, -0.000878385841, -0.00087588391],
    'SAPT EXCH10(S^2) LOWDIN CHARGES - A': [-0.001549558554, 0.000681714985, 0.000867843569],
    'SAPT EXCH10(S^2) LOWDIN CHARGES - B': [0.003303828305, -0.001560100826, -0.001743727479],
    'SAPT EXCH10 LOWDIN CHARGES': [0.001756878871, -0.000879567097, -0.000877311774],
    'SAPT EXCH10 LOWDIN CHARGES - A': [-0.001552499202, 0.000683429975, 0.000869069228],
    'SAPT EXCH10 LOWDIN CHARGES - B': [0.003309378073, -0.001562997072, -0.001746381001],
    'SAPT IND20,R LOWDIN CHARGES': [-0.000210645083, 0.000141945429, 6.8699654e-05],
    'SAPT IND20,R LOWDIN CHARGES - A': [6.8354617e-05, -5.2474491e-05, -1.5880126e-05],
    'SAPT IND20,R LOWDIN CHARGES - B': [-0.0002789997, 0.00019441992, 8.457978e-05],
    'SAPT IND20,U LOWDIN CHARGES': [-0.000181344288, 0.00012314392, 5.8200368e-05],
    'SAPT IND20,U LOWDIN CHARGES - A': [5.6237866e-05, -4.3539405e-05, -1.2698461e-05],
    'SAPT IND20,U LOWDIN CHARGES - B': [-0.000237582154, 0.000166683324, 7.089883e-05],
    'SAPT EXCH-IND20,R(S^2) LOWDIN CHARGES': [0.000329980796, -0.00018145731, -0.000148523486],
    'SAPT EXCH-IND20,U(S^2) LOWDIN CHARGES': [0.000250390403, -0.000141095515, -0.000109294888],
    'SAPT DISP20,U LOWDIN CHARGES': [-4.8375277e-05, -9.8260423e-05, 0.0001466357],
    'SAPT DISP20,U LOWDIN CHARGES - A': [0.000201350905, -0.000170170551, -3.1180354e-05],
    'SAPT DISP20,U LOWDIN CHARGES - B': [-0.000249726182, 7.1910128e-05, 0.000177816054],
    'SAPT EXCH-DISP20,U(S^2) LOWDIN CHARGES': [1.5853918e-05, -5.215731e-06, -1.0638188e-05],
    'SAPT IND LOWDIN CHARGES': [0.000119335713, -3.9511882e-05, -7.9823832e-05],
    'SAPT DISP LOWDIN CHARGES': [-3.2521358e-05, -0.000103476154, 0.000135997512],
    'SAPT TOTAL LOWDIN CHARGES': [0.001751415741, -0.001115569857, -0.000635845884]
}
REF_HE_H2_SAPT0_ENERGY = 0.000638971671

# the same, the S^inf exchange-induction dipole terms (DO_IND_EXCH_SINF)
REF_HE_H2_SAPT0_SINF = {
    'SAPT EXCH-IND20,R(S^INF) DIPOLE': [-0.002172468899, -0.0, 0.0],
    'SAPT EXCH-IND20,U(S^INF) DIPOLE': [-0.001647458473, -0.0, 0.0]
}

# water dimer, SAPT(DFT)/cc-pVDZ, PBE0 with the GRAC shifts of test_saptdft.py, SCF_TYPE DF
REF_WATER_SAPTDFT = {
    'SAPT MONOMER A DIPOLE': [0.346057973577, 0.0, -0.659044801174],
    'SAPT MONOMER B DIPOLE': [0.453579823242, 0.0, 0.660148028415],
    'SAPT POL1,R DIPOLE': [0.150341387086, 0.0, 0.032247870966],
    'SAPT POL1,R DIPOLE - A': [0.044633843585, 0.0, -0.002501384728],
    'SAPT POL1,R DIPOLE - B': [0.105707543501, 0.0, 0.034749255694],
    'SAPT EXCH1(S^2) DIPOLE': [-0.026277786946, -0.0, -0.00977538475],
    'SAPT EXCH1(S^2) DIPOLE - A': [0.090713980043, 0.0, 0.001586441409],
    'SAPT EXCH1(S^2) DIPOLE - B': [-0.116991766989, -0.0, -0.011361826159],
    'SAPT EXCH1 DIPOLE': [-0.026727751611, -0.0, -0.009967586018],
    'SAPT EXCH1 DIPOLE - A': [0.092118808655, 0.0, 0.001603920953],
    'SAPT EXCH1 DIPOLE - B': [-0.118846560266, -0.0, -0.011571506971],
    'SAPT IND2,R DIPOLE': [0.053005100439, -0.0, 0.009230579343],
    'SAPT IND2,R DIPOLE - A': [-0.018574726582, -0.0, 0.001516223572],
    'SAPT IND2,R DIPOLE - B': [0.071579827021, 0.0, 0.007714355771],
    'SAPT IND2,U DIPOLE': [0.049220371906, -0.0, 0.008885008859],
    'SAPT IND2,U DIPOLE - A': [-0.017158291945, -0.0, 0.001374234015],
    'SAPT IND2,U DIPOLE - B': [0.066378663852, 0.0, 0.007510774844],
    'SAPT EXCH-IND2,R(S^2) DIPOLE': [-0.030540803464, -0.0, -0.004479717115],
    'SAPT EXCH-IND2,U(S^2) DIPOLE': [-0.026728440153, -0.0, -0.004038637313],
    'SAPT DISP2,U DIPOLE': [0.00220628781, 0.0, 0.001152896029],
    'SAPT DISP2,U DIPOLE - A': [-0.01349081416, -0.0, 0.000338015675],
    'SAPT DISP2,U DIPOLE - B': [0.01569710197, 0.0, 0.000814880354],
    'SAPT EXCH-DISP2,U(S^2) DIPOLE': [-0.002331621555, -0.0, -0.000717776628],
    'SAPT IND DIPOLE': [0.022464296975, -0.0, 0.004750862229],
    'SAPT DISP DIPOLE': [-0.000125333745, 0.0, 0.000435119401],
    'SAPT TOTAL DIPOLE': [0.145952598705, 0.0, 0.027466266577],
    'SAPT MONOMER A QUADRUPOLE': [[-5.264710148982, -0.0, 2.296178587363], [-0.0, -5.169764690645, -0.0],
                                  [2.296178587363, -0.0, -3.767674090673]],
    'SAPT MONOMER B QUADRUPOLE': [[-2.667477720181, 1e-12, 2.247806552181], [1e-12, -3.108287027381, 0.0],
                                  [2.247806552181, 0.0, -4.390481498409]],
    'SAPT POL1,R QUADRUPOLE': [[0.150761736158, 0.0, 0.089731956532], [0.0, 0.049575584081, 0.0],
                               [0.089731956532, 0.0, 0.00644757382]],
    'SAPT POL1,R QUADRUPOLE - A': [[-0.235742624465, -0.0, -0.016419452125], [-0.0, -0.016306855628, 0.0],
                                   [-0.016419452125, 0.0, -0.026570554395]],
    'SAPT POL1,R QUADRUPOLE - B': [[0.386504360623, 0.0, 0.106151408657], [0.0, 0.065882439709, 0.0],
                                   [0.106151408657, 0.0, 0.033018128215]],
    'SAPT EXCH1(S^2) QUADRUPOLE': [[-0.469197050418, -0.0, -0.039299764774], [-0.0, -0.00353690507, -0.0],
                                   [-0.039299764774, -0.0, -0.004116247823]],
    'SAPT EXCH1(S^2) QUADRUPOLE - A': [[-0.179885276495, -0.0, -0.014078214699], [-0.0, 0.004957381503, 0.0],
                                       [-0.014078214699, 0.0, -0.004793696134]],
    'SAPT EXCH1(S^2) QUADRUPOLE - B': [[-0.289311773922, -0.0, -0.025221550076], [-0.0, -0.008494286572, -0.0],
                                       [-0.025221550076, -0.0, 0.000677448311]],
    'SAPT EXCH1 QUADRUPOLE': [[-0.47739944249, -0.0, -0.039995888199], [-0.0, -0.003671095593, -0.0],
                              [-0.039995888199, -0.0, -0.004212737374]],
    'SAPT EXCH1 QUADRUPOLE - A': [[-0.18312790913, -0.0, -0.014314069336], [-0.0, 0.005006915246, 0.0],
                                  [-0.014314069336, 0.0, -0.004885386788]],
    'SAPT EXCH1 QUADRUPOLE - B': [[-0.29427153336, -0.0, -0.025681818863], [-0.0, -0.008678010839, -0.0],
                                  [-0.025681818863, -0.0, 0.000672649414]],
    'SAPT IND2,R QUADRUPOLE': [[0.140577682627, 0.0, 0.011706848553], [0.0, 0.008899233245, 0.0],
                               [0.011706848553, 0.0, -0.000468449553]],
    'SAPT IND2,R QUADRUPOLE - A': [[-0.016147310492, 0.0, -0.007600878506], [0.0, -0.004997178458, -0.0],
                                   [-0.007600878506, -0.0, -0.006979681684]],
    'SAPT IND2,R QUADRUPOLE - B': [[0.156724993119, 0.0, 0.019307727059], [0.0, 0.013896411702, 0.0],
                                   [0.019307727059, 0.0, 0.006511232131]],
    'SAPT IND2,U QUADRUPOLE': [[0.133645262381, 0.0, 0.012368053881], [0.0, 0.009434285224, 0.0],
                               [0.012368053881, 0.0, 8.4808549e-05]],
    'SAPT IND2,U QUADRUPOLE - A': [[-0.015629982598, 0.0, -0.006987845822], [0.0, -0.004609328809, 0.0],
                                   [-0.006987845822, 0.0, -0.006445707403]],
    'SAPT IND2,U QUADRUPOLE - B': [[0.14927524498, 0.0, 0.019355899704], [0.0, 0.014043614033, 0.0],
                                   [0.019355899704, 0.0, 0.006530515952]],
    'SAPT EXCH-IND2,R(S^2) QUADRUPOLE': [[-0.115157447227, -0.0, -0.005612380064], [-0.0, -0.00298975755, -0.0],
                                         [-0.005612380064, -0.0, -0.000374031688]],
    'SAPT EXCH-IND2,U(S^2) QUADRUPOLE': [[-0.105645267814, -0.0, -0.005244980614], [-0.0, -0.002927922684, -0.0],
                                         [-0.005244980614, -0.0, -0.000557724992]],
    'SAPT DISP2,U QUADRUPOLE': [[0.069171866387, 0.0, 0.002826254919], [0.0, -0.0011990484, 0.0],
                                [0.002826254919, 0.0, -0.000621914544]],
    'SAPT DISP2,U QUADRUPOLE - A': [[0.032247094469, -0.0, 0.001101593293], [-0.0, -0.000523424706, -0.0],
                                    [0.001101593293, -0.0, 0.000760572047]],
    'SAPT DISP2,U QUADRUPOLE - B': [[0.036924771918, 0.0, 0.001724661627], [0.0, -0.000675623694, 0.0],
                                    [0.001724661627, 0.0, -0.001382486591]],
    'SAPT EXCH-DISP2,U(S^2) QUADRUPOLE': [[-0.03414810026, -0.0, -0.003365545605], [-0.0, -0.000274015229, -0.0],
                                          [-0.003365545605, -0.0, -0.000326317313]],
    'SAPT IND QUADRUPOLE': [[0.0254202354, -0.0, 0.006094468489], [-0.0, 0.005909475695, -0.0],
                            [0.006094468489, -0.0, -0.000842481241]],
    'SAPT DISP QUADRUPOLE': [[0.035023766127, 0.0, -0.000539290686], [0.0, -0.001473063629, 0.0],
                             [-0.000539290686, 0.0, -0.000948231856]],
    'SAPT TOTAL QUADRUPOLE': [[-0.266193704805, 0.0, 0.055291246136], [0.0, 0.050340900553, 0.0],
                              [0.055291246136, 0.0, 0.000444123348]]
}
REF_WATER_SAPTDFT_ENERGY = -0.004399083969


def _dipole(refs):
    """The dipole variables of `refs`."""

    return {key: value for key, value in refs.items() if " DIPOLE" in key}


def _second_order(wfn, prefixes=("SAPT IND", "SAPT EXCH-IND", "SAPT DISP", "SAPT EXCH-DISP", "SAPT TOTAL")):
    """The second-order property variables on `wfn` whose names start with `prefixes`."""

    return [key for key in wfn.variables() if key.startswith(prefixes) and not key.endswith("ENERGY")]


def _check_variables(refs, wfn):
    """Every reference variable on the wavefunction and in the globals, and the parts of
    monomers A and B adding up to their terms."""

    for key, ref in refs.items():
        assert compare_values(ref, wfn.variable(key), 8, key)
        assert compare_values(ref, psi4.variable(key), 8, f"{key} (global)")

    for key in refs:
        if key.endswith(" - A"):
            total = key[:-len(" - A")]
            parts = np.asarray(wfn.variable(f"{total} - A")) + np.asarray(wfn.variable(f"{total} - B"))
            assert compare_values(np.asarray(wfn.variable(total)), parts, 10, f"{total} = A + B")


@pytest.mark.quick
def test_sapt0_properties_he_h2():
    """SAPT0 terms of every operator kind: multipoles to the octupole, the ESP at the
    nuclei and the population charges."""

    dimer = psi4.geometry(HE_H2)
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "direct", **CONVERGENCE})

    properties = ["dipole", "quadrupole", "multipole(3)", "esp_at_nuclei", "mulliken_charges", "lowdin_charges"]
    energy, wfn = psi4.properties("sapt0", properties=properties, molecule=dimer, return_wfn=True)

    _check_variables(REF_HE_H2_SAPT0, wfn)
    # the S^inf exchange-induction terms only with DO_IND_EXCH_SINF
    assert not [key for key in _second_order(wfn) if "(S^INF)" in key]

    # the monomer values are those of OEProp on the monomers in the dimer-centered basis
    for label, (real, ghost) in (("A", (1, 2)), ("B", (2, 1))):
        _, monomer = psi4.energy("scf", molecule=dimer.extract_subsets(real, ghost), return_wfn=True)
        oeprop = psi4.core.OEProp(monomer)
        oeprop.set_title("MONOMER")
        for prop in properties:
            oeprop.add(prop.upper())
        oeprop.compute()

        for name in ("DIPOLE", "QUADRUPOLE", "OCTUPOLE"):
            assert compare_values(psi4.variable(f"MONOMER {name}"), wfn.variable(f"SAPT MONOMER {label} {name}"), 8,
                                  f"monomer {label} {name} vs OEProp")
        for name in ["ESP AT CENTER 1", "ESP AT CENTER 2", "ESP AT CENTER 3", "MULLIKEN CHARGES", "LOWDIN CHARGES"]:
            assert compare_values(monomer.variable(name), wfn.variable(f"SAPT MONOMER {label} {name}"), 8,
                                  f"monomer {label} {name} vs OEProp")

    # the energy is the SAPT(DFT) code's with HF monomers
    assert compare_values(REF_HE_H2_SAPT0_ENERGY, energy, 8, "CURRENT ENERGY")
    psi4.set_options({"sapt_dft_functional": "hf", "sapt_dft_do_dhf": False})
    assert compare_values(psi4.energy("sapt(dft)", molecule=dimer), energy, 8, "energy vs energy('sapt(dft)')")


@pytest.mark.quick
def test_sapt0_properties_sinf_he_h2():
    """The S^inf exchange-induction terms, with DO_IND_EXCH_SINF, which gives the S^inf
    exchange-induction energy too."""

    dimer = psi4.geometry(HE_H2)
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "direct", "do_ind_exch_sinf": True, **CONVERGENCE})

    _, wfn = psi4.properties("sapt0", properties=["dipole"], molecule=dimer, return_wfn=True)

    _check_variables({**_dipole(REF_HE_H2_SAPT0), **REF_HE_H2_SAPT0_SINF}, wfn)
    assert "EXCH-IND20,R (S^INF)" in wfn.variables()


@pytest.mark.quick
def test_sapt0_properties_uncoupled_he_h2():
    """With COUPLED_INDUCTION false, the second-order terms of the uncoupled induction
    amplitudes only, the same as with the coupled ones, and the induction class and the
    total made with them."""

    dimer = psi4.geometry(HE_H2)
    psi4.set_options({"basis": "aug-cc-pvdz", "scf_type": "direct", "coupled_induction": False, **CONVERGENCE})

    _, wfn = psi4.properties("sapt0", properties=["dipole"], molecule=dimer, return_wfn=True)

    refs = _dipole(REF_HE_H2_SAPT0)
    with_coupled = ("SAPT IND DIPOLE", "SAPT TOTAL DIPOLE")
    _check_variables({key: value for key, value in refs.items() if "20,R" not in key and key not in with_coupled}, wfn)
    assert not _second_order(wfn, ("SAPT IND20,R", "SAPT EXCH-IND20,R"))

    ind = np.add(refs["SAPT IND20,U DIPOLE"], refs["SAPT EXCH-IND20,U(S^2) DIPOLE"])
    total = np.asarray(refs["SAPT POL10,R DIPOLE"]) + refs["SAPT EXCH10 DIPOLE"] + ind + refs["SAPT DISP DIPOLE"]
    assert compare_values(ind, wfn.variable("SAPT IND DIPOLE"), 8, "IND of the uncoupled amplitudes")
    assert compare_values(total, wfn.variable("SAPT TOTAL DIPOLE"), 8, "TOTAL of the uncoupled amplitudes")


@pytest.mark.saptdft
def test_saptdft_properties_water():
    """SAPT(DFT) terms, which drop the order index of the intramonomer correlation. With
    Kohn-Sham monomers, the second-order terms approximate the field derivatives of their
    energies (the Hartree-Fock kernel in the field change of the Fock operators), so their
    references are propSAPT's values, not finite-field derivatives."""

    dimer = psi4.geometry(WATER_DIMER)
    psi4.set_options({
        "basis": "cc-pvdz",
        "sapt_dft_functional": "pbe0",
        "sapt_dft_grac_shift_a": 0.19807358,
        "sapt_dft_grac_shift_b": 0.19830016,
        **CONVERGENCE
    })

    energy, wfn = psi4.properties("sapt(dft)", properties=["dipole", "quadrupole"], molecule=dimer, return_wfn=True)

    _check_variables(REF_WATER_SAPTDFT, wfn)
    assert "SAPT POL10,R DIPOLE" not in wfn.variables()
    assert "SAPT IND20,R DIPOLE" not in wfn.variables()
    # the S^inf exchange-induction terms only with DO_IND_EXCH_SINF
    assert not [key for key in _second_order(wfn) if "(S^INF)" in key]

    # the energy is that of SAPT(DFT) without the delta HF correction
    assert compare_values(REF_WATER_SAPTDFT_ENERGY, energy, 8, "CURRENT ENERGY")
    psi4.set_options({"sapt_dft_do_dhf": False})
    assert compare_values(psi4.energy("sapt(dft)", molecule=dimer), energy, 8, "energy vs energy('sapt(dft)')")


@pytest.mark.quick
@pytest.mark.parametrize("prop, message", [
    ("grid_esp", "one operator per grid point"),
    ("mayer_indices", "not linear in the one-particle density"),
    ("dipole_polarizabilities", "not linear in the one-particle density"),
    ("dipol", "Did you mean"),
])
def test_sapt_properties_rejected(prop, message):
    """Properties that are not linear in the density, or not yet available."""

    psi4.geometry(HE_H2)
    psi4.set_options({"basis": "cc-pvdz"})

    with pytest.raises(psi4.ValidationError, match=message):
        psi4.properties("sapt0", properties=["dipole", prop])
