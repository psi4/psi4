.. #
.. # @BEGIN LICENSE
.. #
.. # Psi4: an open-source quantum chemistry software package
.. #
.. # Copyright (c) 2007-2026 The Psi4 Developers.
.. #
.. # The copyrights for code used from other parties are included in
.. # the corresponding files.
.. #
.. # This file is part of Psi4.
.. #
.. # Psi4 is free software; you can redistribute it and/or modify
.. # it under the terms of the GNU Lesser General Public License as published by
.. # the Free Software Foundation, version 3.
.. #
.. # Psi4 is distributed in the hope that it will be useful,
.. # but WITHOUT ANY WARRANTY; without even the implied warranty of
.. # MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
.. # GNU Lesser General Public License for more details.
.. #
.. # You should have received a copy of the GNU Lesser General Public License along
.. # with Psi4; if not, write to the Free Software Foundation, Inc.,
.. # 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
.. #
.. # @END LICENSE
.. #

.. include:: autodoc_abbr_options_c.rst

.. index:: REKS, SA-REKS, SI-SA-REKS, SSR

.. _`sec:reks`:

REKS: Spin-Restricted Ensemble-Referenced Kohn--Sham Methods
============================================================

.. codeauthor:: Konstantin Komarov
.. sectionauthor:: Konstantin Komarov

*Module:* :ref:`Keywords <apdx:scfreks>`, :ref:`PSI Variables <apdx:scf_psivar>`, :source:`LIBREKS <psi4/src/psi4/libreks>`, :source:`LIBSCF_SOLVER <psi4/src/psi4/libscf_solver>`

Introduction
------------

REKS is the spin-restricted ensemble-referenced Kohn--Sham method
[Filatov:1998:689]_ [Filatov:1999:429]_ [Moreira:2007:764]_. Its multistate
extensions are state-averaged REKS (SA-REKS) [Kazaryan:2008:12980]_ and
state-interaction SA-REKS (SI-SA-REKS, or SSR) [Filatov:2013:4526]_
[Filatov:2015:146]_ [Filatov:2016:97]_ [Filatov:2016:21040]_
[Filatov:2016:244104]_ [Filatov:2017:064104]_. REKS/SSR combines
Kohn--Sham DFT with ensemble representations of the energy and the density.
Non-dynamic correlation within the active orbitals is treated by the ensemble
formalism, with variationally optimized fractional occupation numbers (FONs);
the approximate density functional is intended to describe the remaining dynamic
correlation. This separation is a modeling interpretation
rather than an exact partitioning of correlation. The |PSIfour| implementation (REKS
Studio) for REKS(:math:`M`,\ :math:`M`) active spaces is described in
[Komarov:2026:15008475]_ [Komarov:2026:15013232]_. Updates of the project, detailed
examples and the capabilities of the development branch are at
`reksstudio.github.io <https://reksstudio.github.io>`_.

REKS is requested with |scf__reference| ``REKS``, and the active space is set by
|scf__reks|; the method name passed to :py:func:`~psi4.driver.energy` selects the
functional (``hf`` for exact exchange). A minimal input::

   molecule h2 {
   0 1
   H 0.0 0.0 0.0
   H 0.0 0.0 2.2
   symmetry c1
   }

   set {
     reference reks
     reks [2, 2]
     basis cc-pvdz
   }

   energy('bhhlyp')

Active space, geminals and configurations
-----------------------------------------

REKS(:math:`M`,\ :math:`M`) distributes :math:`M` active electrons over
:math:`M` active orbitals; it is set by |scf__reks| ``[M, M]`` with
:math:`M = 2, 4` or 6 (:ref:`sec:reks_catalogue`). The remaining :math:`(N-M)/2` core orbitals are doubly occupied
(:math:`N` electrons in total). The active orbitals are divided into
:math:`P = M/2` nominally doubly occupied and :math:`P` nominally empty
orbitals. A pairing scheme pairs each occupied orbital with one empty orbital;
there are :math:`P!` pairing schemes. The active orbitals are labeled
:math:`a, b, \ldots` (:ref:`sec:reks_active`). Scheme 0 pairs the first active
orbital with the last, the second with the second to last, and so on: :math:`(a,d)`,
:math:`(b,c)` in REKS(4,4); :math:`(a,f)`, :math:`(b,e)`, :math:`(c,d)` in
REKS(6,6). In REKS(4,4), scheme 1 pairs :math:`(a,c)` and :math:`(b,d)`. The
output lists the pairs of every scheme.

The configurations are built from geminals, two-electron wavefunctions built on
a pair of orthogonal orbitals :math:`(\varphi_p,\varphi_q)`, as in the
generalized valence bond wavefunction with perfect pairing (GVB-PP). Each pair
supports four geminals: three singlet geminals (perfectly spin-paired singlet,
PPS; open-shell singlet, OSS; doubly excited singlet, DES) and one triplet
geminal:

.. math::

   \Phi_{\text{PPS}}(p,q) &= \tfrac{1}{\sqrt{2}}\bigl(\sqrt{n_p^{(s)}}\,|p\bar{p}\rangle - \sqrt{n_q^{(s)}}\,|q\bar{q}\rangle\bigr) ,\\
   \Phi_{\text{OSS}}(p,q) &= \tfrac{1}{\sqrt{2}}\bigl(|p\bar{q}\rangle + |q\bar{p}\rangle\bigr) ,\\
   \Phi_{\text{DES}}(p,q) &= \tfrac{1}{\sqrt{2}}\bigl(\sqrt{n_q^{(s)}}\,|p\bar{p}\rangle + \sqrt{n_p^{(s)}}\,|q\bar{q}\rangle\bigr) ,\\
   \Phi_{\text{T}}(p,q) &= \tfrac{1}{\sqrt{2}}\bigl(|p\bar{q}\rangle - |q\bar{p}\rangle\bigr) ,

where :math:`|p\bar{q}\rangle` is the determinant with :math:`\varphi_p` occupied
by an :math:`\alpha` and :math:`\varphi_q` by a :math:`\beta` electron. The FONs of the pair in pairing scheme :math:`s` satisfy
:math:`n_p^{(s)} + n_q^{(s)} = 2`; they are shared by the PPS and DES geminals
of the pair in scheme :math:`s`, while the OSS and triplet geminals carry none. Within a pairing scheme, a
geminal product state (GPS) is the antisymmetrized product of :math:`P`
geminals,

.. math::

   \Psi_K^{(s)} = \hat{\mathcal{A}}\bigl[(\text{core})\,\Phi_{t_1}(p_1,q_1)\,\Phi_{t_2}(p_2,q_2)\cdots\Phi_{t_P}(p_P,q_P)\bigr] ,

with :math:`(p_k,q_k)` the pairs of scheme :math:`s`, :math:`t_k` the type of
geminal :math:`k` and :math:`\hat{\mathcal{A}}` the antisymmetrizer.

For :math:`P \ge 2`, the maximally open-shell GPSs, in which every geminal is an
OSS, carry no FONs and are replaced by their orthogonalized combinations, the
spin-polarized singlet (SPS) configurations.
Together, the SPS configurations and the remaining GPSs are the
diabatic SA-REKS states: the full set of configurations from which the SA-REKS
ensemble and the basis of :math:`\mathbf{H}^{\text{SSR}}` are selected.
Configurations of higher multiplicity are generated by the same procedure after
coupling the pair spins to the total spin :math:`S`; each spin sector, labeled
in input by the integer :math:`2S`, has its own set of configurations. In every
spin sector, the orthogonalized combinations of the maximally open-shell
configurations, in which every geminal is an OSS or a triplet geminal, carry the
suffix SPS in their names.

A configuration name gives the number of OSS geminals (OSS, DOSS, TOSS for one,
two, three) and then the number of DES geminals (DES, DDES, TDES); the two parts
are joined by an underscore when both are present. The GPS with PPS geminals
only is the reference PPS state. A prefix ``T_``, ``TT_`` or ``TTT_`` marks one,
two or three triplet geminals. Within each configuration type, the index in the
name counts the configurations of scheme 0 first, then those of scheme 1, and so
on, so that PPS1 and PPS2 are the reference PPS states of schemes 0 and 1. SPS
configurations are numbered from 0; the output marks them ``<spin-projected>``.
In REKS(4,4), OSS1 carries the OSS geminal
on :math:`(a,d)`, OSS2 on :math:`(b,c)`; T_PPS1 and T_PPS2 carry the triplet
geminal on :math:`(a,d)` and :math:`(b,c)`, T_PPS3 and T_PPS4 on :math:`(a,c)`
and :math:`(b,d)`. The one :math:`2S = 2` configuration of REKS(2,2) is ``T1``.
The REKS(4,4) sectors hold 18
(:math:`2S = 0`), 11 (:math:`2S = 2`) and 1 (:math:`2S = 4`) configurations:

* :math:`2S = 0`, input indices 0 to 17: ``PPS1``, ``OSS1``, ``OSS2``,
  ``PPS2``, ``OSS3``, ``OSS4``, ``DES1`` to ``DES4``, ``OSS_DES1`` to
  ``OSS_DES4``, ``DDES1``, ``DDES2``, ``DOSS_SPS_0``, ``DOSS_SPS_1``;
* :math:`2S = 2`: ``T_PPS1`` to ``T_PPS4``, ``T_DES1`` to ``T_DES4``,
  ``T_OSS_SPS_0`` to ``T_OSS_SPS_2``;
* :math:`2S = 4`: ``TT_SPS_0``.

Input indices count from 0 within each spin sector (``T_PPS1`` is index 0 of
:math:`2S = 2`); in the output, the configurations are numbered across all
sectors.

Concepts in detail: `reksstudio.github.io/manual/concepts
<https://reksstudio.github.io/manual/concepts/>`_.

SA-REKS ensemble
----------------

The SCF makes the SA-REKS energy stationary with respect to the Kohn--Sham (KS)
orbitals and the FONs:

.. math::

   E^{\text{SA-REKS}} = \sum_K w_K E_K^{\text{REKS}} .

The configuration energies are :math:`E_K^{\text{REKS}} = \sum_L C_L^K E[\rho_L^\alpha,\rho_L^\beta]`, where
:math:`E[\rho_L^\alpha,\rho_L^\beta]` are the KS energies of individual
single-determinant microstates and the coefficients :math:`C_L^K` are functions
of the active-orbital FONs. In the term that couples the two doubly occupied
determinants of a pair, the FON prefactor
:math:`\sqrt{n_p n_q}` is replaced by the interpolating function
[Moreira:2007:764]_

.. math::

   f(n_p,n_q) = (n_p n_q)^{1 - \frac{1}{2}\frac{n_p n_q + \delta}{1 + \delta}} ,

with :math:`\delta` set by |scf__reks_fon_interp_delta| (default 0.4).
:py:func:`~psi4.driver.energy` returns the ensemble energy
:math:`E^{\text{SA-REKS}}`; the energies of the individual states are the SSR
state energies.

* |scf__sa_reks_configs| lists the configurations of the ensemble by index or
  name. Default: one ensemble in the lowest spin sector of the run. For
  :math:`2S = 0` it holds the PPS reference and the :math:`P` OSS
  configurations of pairing scheme 0. In REKS(4,4) it is ``[PPS1, OSS1, OSS2]``
  for :math:`2S = 0`, ``[T_PPS1, T_PPS2]`` for :math:`2S = 2` and
  ``[TT_SPS_0]`` for :math:`2S = 4`. The output lists the ensemble.
* |scf__sa_reks_weights| sets :math:`w_K`: one per configuration in input
  order, then one per |scf__sa_reks_extra| determinant. The blocks of all spin
  sectors form one ensemble. The weights are fixed, non-negative and sum to 1. Without this option, the ensemble is an
  equiensemble, appended determinants included.
* |scf__sa_reks_extra| appends single determinants to the SA ensemble but not
  to :math:`\mathbf{H}^{\text{SSR}}`; each is given by its active occupations
  ``[alpha(M) | beta(M)]``. Adding the high-spin determinant to the SA ensemble
  is recommended: it stabilizes the orbital optimization.

SSR states
----------

An SSR pool is a list of configurations with its own secular equation; all pools
share one orbital optimization. The output lists the pools, numbered from 0,
each with its size and a label such as ``18SI-4SA-REKS(4,4)  2S=0`` (18 configurations in the pool, 4 members in the
SA-REKS ensemble). The generation of a FON is the number of
open-shell (OSS or triplet) geminals in the GPS that carries it. The output
labels the FONs of generations 0, 1, 2, ... ``n``, ``m``, ``u``, ...
(``n-FON``, ``m-FON``), with the suffix ``t1``, ``t2``, ... in the second,
third, ... spin sector of the run (``mt1-FON``). Some FONs are
needed by the SSR pools but not used by the SA ensemble: FONs whose pairing
scheme, generation or spin sector is absent from the SA ensemble. After the SCF,
these FONs are relaxed once at the converged orbitals, with the SA-ensemble FONs
fixed.

A model Hamiltonian :math:`\mathbf{H}^{\text{SSR}}` is then constructed in the
basis of the configurations of an SSR pool. Its diagonal elements are
:math:`H_{KK} = E_K^{\text{SA-REKS}}`, where :math:`E_K^{\text{SA-REKS}}` is the
configuration energy :math:`E_K^{\text{REKS}}` evaluated with the converged KS
orbitals and FONs. The off-diagonal couplings
:math:`H_{KK'}` are derived by applying the Slater--Condon rules to a system of
(nearly) non-interacting electrons and integrating over the electron--electron
interaction strength [Filatov:2016:97]_; this interpolation assumes that the
FONs do not depend on the interaction strength. The secular equation

.. math::

   \mathbf{H}^{\text{SSR}} \mathbf{c}_I = \mathbf{S}^{\text{SSR}} \mathbf{c}_I E_I^{\text{SSR}}

is solved for the SSR state energies :math:`E_I^{\text{SSR}}` and the expansion
coefficients :math:`\mathbf{c}_I`; :math:`\mathbf{S}^{\text{SSR}}` is the
overlap matrix between the diabatic SA-REKS states. The output prints it as
``SI Eigenproblem``. The equation is solved by canonical orthogonalization with the relative overlap cutoff
|scf__si_reks_overlap_cutoff|; linearly dependent combinations are removed,
so a pool can have fewer SSR states than configurations (16
of 18 in the :math:`2S = 0` pool of the H\ :sub:`4` example below; the output
notes ``2 of 18 SI configurations linearly dependent``).

* |scf__si_reks_configs| lists the SSR pools. As a list of lists, it
  holds the pools of one sector: :math:`2S = x` when |scf__si_reks_2spin| is
  ``[x]``, otherwise the lowest spin sector of the run. Default: one pool of all
  configurations of the lowest spin sector of the run. ``[]`` turns SSR off,
  leaving SA-REKS only.
* |scf__si_reks_report_states| caps the number of reported SSR states, one value
  per pool; the values for the pools of all spin sectors form one list, in
  ascending :math:`2S`.

Besides an index or a name, an entry of |scf__sa_reks_configs| or
|scf__si_reks_configs| may be a token: ``full``, ``sps``, ``single-scheme:N``,
``mixed-scheme:N`` (N is the pairing scheme), a configuration type or a name
pattern; an SSR pool also takes ``exclude:X``. In PSIthon input, ``-`` replaces
``:`` (``single-scheme-N``) and only ``*`` patterns are available. The option
descriptions define the tokens.

.. _`sec:reks_spin`:

Spin sectors
------------

Spin sectors are selected by the options below, not by the molecule
multiplicity. The sectors of a run are the union of the sectors of the SA
ensemble blocks and SSR pools, in ascending :math:`2S`; the output lists them
under ``REKS Sector Map``. When none is declared, the
lowest available sector runs. The available sectors are listed under
:ref:`sec:reks_catalogue`. Spin sectors in detail:
`reksstudio.github.io/learn/branch/spin
<https://reksstudio.github.io/learn/branch/spin/>`_.

* As a list of lists, |scf__sa_reks_configs| holds one SA ensemble block per
  sector; as a list of lists of lists, |scf__si_reks_configs| holds one group of
  SSR pools per sector.
* With |scf__sa_reks_2spin|, SA block :math:`i` belongs to the :math:`i`-th
  :math:`2S` listed there, and an empty block ``[]`` declares that sector;
  |scf__si_reks_2spin| does the same for SSR group :math:`i`.
* Without a 2SPIN option, block or group :math:`i` belongs to the :math:`i`-th
  available sector, and ``[]`` skips that sector.
* Without |scf__sa_reks_configs|, a single label ``[x]`` in
  |scf__sa_reks_2spin| moves the default SA ensemble to :math:`2S = x`; the
  default SSR pool follows, because :math:`2S = x` is then the lowest sector of
  the run. Without |scf__si_reks_configs|, ``[x]`` in |scf__si_reks_2spin|
  moves the default SSR pool.

The input below runs REKS(4,4) for H\ :sub:`4`. It gives the default SA
ensemble explicitly, adds the high-spin determinant and declares full SSR pools
in the singlet, triplet and quintet sectors::

   molecule h4 {
   0 1
   H 0.0 0.0 -3.75
   H 0.0 0.0 -1.25
   H 0.0 0.0  1.25
   H 0.0 0.0  3.75
   symmetry c1
   }

   set {
     reference reks
     reks [4, 4]
     basis 6-31g
     sa_reks_configs [PPS1, OSS1, OSS2]
     sa_reks_extra [[1, 1, 1, 1, 0, 0, 0, 0]]
     si_reks_2spin [0, 2, 4]
     si_reks_configs [[[full]], [[full]], [[full]]]
   }

   energy('bhhlyp')

Orbital optimization
--------------------

Four solvers are available:

* the plain alternation of orbital rotation and FON relaxation
  (|scf__reks_gvb_diis| and |scf__reks_use_trah| false);
* the trust-region augmented-Hessian (TRAH) method
  [Helmich-Paris:2021:164104]_ [Helmich-Paris:2022:204104]_ on the
  active-active rotations and the FONs (|scf__reks_use_trah| true,
  |scf__reks_gvb_diis| false);
* the generalized-valence-bond direct inversion in the iterative subspace
  (GVB-DIIS) [Pulay:1980]_ [Pulay:1982:556]_ extrapolating a composite Fock
  operator [Muller:1994:1226]_ (|scf__reks_gvb_diis|,
  |scf__reks_diis_formulation| ``CFM``);
* GVB-DIIS extrapolating the rotation parameters directly [Ionova:1995:1251]_
  [Sethio:2024:2472]_ (|scf__reks_gvb_diis|, |scf__reks_diis_formulation|
  ``ORBITAL``).

The default is GVB-DIIS with ``ORBITAL``. With both |scf__reks_use_trah| and
|scf__reks_gvb_diis| true, TRAH runs first; GVB-DIIS takes over no earlier than
iteration |scf__reks_gvb_diis_start|. Solvers in detail:
`reksstudio.github.io/learn/branch/solvers
<https://reksstudio.github.io/learn/branch/solvers/>`_.

The single-determinant accelerators of |PSIfour| (|scf__diis|, |scf__soscf|,
|scf__scf_initial_accelerator|) are not available in REKS; the driver turns them
off in every REKS run. Unless the user sets them, the driver sets
|scf__level_shift| 0.6 and |scf__level_shift_cutoff| 0.0.

.. _`sec:reks_active`:

Active orbitals
---------------

Without initial-guess orbitals read from a file, the active orbitals are the
:math:`P` highest occupied and the :math:`P` lowest unoccupied orbitals of the
guess set by |scf__guess|, in ascending orbital energy: for REKS(4,4),
:math:`a, b, c, d` are the HOMO-1, HOMO, LUMO and LUMO+1. A nominally empty
active orbital may be degenerate (within :math:`10^{-4}\,E_\mathrm{h}`) with
other unoccupied orbitals of the guess. In the first SCF iteration, it is then
rotated among these degenerate orbitals to maximize its exchange integral with
the nominally occupied orbital of its pair.

The default SA ensemble holds configurations of pairing scheme 0 only, so each
pair of scheme 0 must be a bonding orbital and its antibonding partner. The
active orbitals must therefore be given in the order
:math:`[\varphi_1, \ldots, \varphi_P, \varphi_P^*, \ldots, \varphi_1^*]`.

The active orbitals are best taken from an RKS calculation with the functional,
basis and |globals__scf_type| of the REKS run. Its converged orbitals are read
as the initial guess with |scf__guess| ``READ`` or with the ``restart_file``
keyword argument of :py:func:`~psi4.driver.energy`.
|scf__guess_active_window| chooses the active orbitals :math:`a, b, \ldots`,
one entry per active orbital: ``HOMO-k``, ``LUMO+k`` or a 0-based MO index (MO
:math:`k`\ A is index :math:`k-1`). When a chosen orbital enters the active space,
the orbital that held its position moves to the column the chosen orbital came
from. A REKS, RHF or UHF (alpha orbitals) wavefunction is read in the same
way. Reading a REKS wavefunction with the same active space also restores its FONs
in the spin sectors of the same :math:`2S`, and the run skips the first-iteration rotation among degenerate orbitals. A
wavefunction from another basis or geometry is projected; a REKS wavefunction
keeps its pairs. A missing file for
``READ`` is an error. The window is applied at every ``READ``, also when a REKS
wavefunction is read; a nonempty |scf__guess_active_window| with any |scf__guess| other than ``READ``
is an error, so set it to ``[]`` after the calculation that uses the window.

REKS(4,4) of s-trans-butadiene over the :math:`\pi` system uses the pairs
:math:`(\pi_1, \pi_4^*)` and :math:`(\pi_2, \pi_3^*)`:

.. list-table::
   :widths: 50 50

   * - .. image:: /reks_butadiene_17A.png
          :alt: s-trans-butadiene RKS orbital 17A, pi4*
     - .. image:: /reks_butadiene_16A.png
          :alt: s-trans-butadiene RKS orbital 16A, pi3*
   * - **d** 17A LUMO+1 :math:`\pi_4^*`, :math:`\varepsilon = 0.1441`
     - **c** 16A LUMO :math:`\pi_3^*`, :math:`\varepsilon = 0.0268`
   * - .. image:: /reks_butadiene_14A.png
          :alt: s-trans-butadiene RKS orbital 14A, pi1
     - .. image:: /reks_butadiene_15A.png
          :alt: s-trans-butadiene RKS orbital 15A, pi2
   * - **a** 14A HOMO-1 :math:`\pi_1`, :math:`\varepsilon = -0.3718`
     - **b** 15A HOMO :math:`\pi_2`, :math:`\varepsilon = -0.2689`

RKS BH&HLYP/6-31G(d) orbitals, slice 0.6 |Angstrom| above the molecular plane,
positive lobes copper, negative lobes blue. One column per pair of scheme 0, the antibonding partner
above the bonding orbital. Each label gives active orbital, MO, character and orbital
energy (:math:`E_\mathrm{h}`). The HOMO-2 (13A, :math:`\varepsilon = -0.4075`)
is :math:`\sigma`. The RKS calculation and the REKS run::

   molecule butadiene {
   0 1
   C
   C 1 1.34
   C 2 1.46 1 124.0
   C 3 1.34 2 124.0 1 180.0
   H 1 1.08 2 121.0 3 0.0
   H 1 1.08 2 121.0 3 180.0
   H 2 1.09 1 119.0 3 180.0
   H 3 1.09 4 119.0 2 180.0
   H 4 1.08 3 121.0 2 0.0
   H 4 1.08 3 121.0 2 180.0
   symmetry c1
   }

   set basis 6-31g(d)
   set scf_type pk
   energy('bhhlyp')

   set reference reks
   set reks [4, 4]
   set guess read
   set guess_active_window ["HOMO-1", "HOMO", "LUMO", "LUMO+1"]
   energy('bhhlyp')

The output shows the pairs of scheme 0, the active window as MO columns, the
SA-REKS energy and the FONs of scheme 0 in the order :math:`a, b, c, d`.
An entry :math:`(i, j)` of ``swaps`` means that MO column :math:`j` was moved
into active column :math:`i` (both 0-based)::

         scheme 0 : (a,d) & (b,c)
     GUESS READ: active window ['HOMO-1', 'HOMO', 'LUMO', 'LUMO+1'] -> MO columns [13, 14, 15, 16] (swaps [])
     @REKS Final Energy:  -155.67033132749086
         n-FON (Scheme0)   1.999999    1.999138    0.000862    0.000001

With ``"HOMO-2"`` in place of ``"HOMO-1"``, the :math:`\sigma` orbital 13A becomes
active orbital :math:`a` without its antibonding partner::

     GUESS READ: active window ['HOMO-2', 'HOMO', 'LUMO', 'LUMO+1'] -> MO columns [13, 14, 15, 16] (swaps [(13, 12)])
     @REKS Final Energy:  -155.67155759813051
         n-FON (Scheme0)   2.000000    1.998861    0.001139    0.000000

The pair :math:`(a,d)` stays at :math:`n_a = 2.000000`. A start from the SAD
guess converges to the same solution as the ``"HOMO-2"`` window. |scf__molden_write| writes the converged
orbitals, with the FONs of the ``n-FON (Scheme0)`` line as occupations.

More examples (ethylene, hexatriene, diffuse bases, degenerate orbitals, scans):
`reksstudio.github.io/manual/first-calculation
<https://reksstudio.github.io/manual/first-calculation/>`_.

.. _`sec:reks_catalogue`:

Catalogues
----------

|PSIfour| ships the catalogues of working equations for REKS(2,2)
(:math:`2S = 0, 2`), REKS(4,4) (:math:`2S = 0, 2, 4`) and REKS(6,6)
(:math:`2S = 0, 2, 4, 6`). A run with another active space stops with an error
that lists the installed catalogues.

Requirements and limitations
----------------------------

* Required: C1 symmetry (``symmetry c1``) and multiplicity 1; charged molecules
  are allowed.
* Tested: |globals__scf_type| ``PK``, ``DIRECT``, ``OUT_OF_CORE``, ``DF``,
  ``MEM_DF``, ``DISK_DF``, ``CD``, ``DFDIRJ+LINK`` and ``DFDIRJ+COSX``; LDA,
  GGA, meta-GGA, global hybrid and range-separated functionals, and -D3
  dispersion corrections.
* Refused: |globals__pcm|, |globals__ddx|, |globals__pe|, EFP fragments,
  double-hybrid functionals, VV10 nonlocal correlation, |scf__mom_start|,
  |scf__frac_start|, |scf__damping_percentage|, |scf__stability_analysis|,
  |scf__tdscf_states|, |scf__dft_grac_shift|, a non-``INTERNAL``
  |globals__orbital_optimizer_package|, and post-SCF methods on a REKS reference.

Output
------

In the output, the SSR pools are numbered from 0 (``State Properties (pool 0)``);
when the run has several spin sectors, each pool is marked with its :math:`2S`. For each pool, the output lists:

* the SSR state energies (:math:`E_\mathrm{h}`) in ascending order, labeled
  S0, S1, ... in every spin sector, triplet and quintet included;
* the excitation energies from S0 of that pool (a gap between sectors is the
  difference of the total energies);
* the weights of the configurations in each state;
* the transition dipole moments, oscillator strengths and natural-orbital
  occupations of the SSR states.

The SSR state energies are also stored as :psivar:`SSR ROOT n TOTAL ENERGY`
and :psivar:`SSR TOTAL ENERGIES`; the other REKS PSI variables are listed under
:ref:`PSI Variables <apdx:scf_psivar>`.

|scf__reks_report_level| sets the detail of the REKS report. Output in detail:
`reksstudio.github.io/manual/properties
<https://reksstudio.github.io/manual/properties/>`_.
