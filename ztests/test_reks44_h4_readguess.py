#!/usr/bin/env python
"""
Minimal test: 3 REKS(4,4)/H4 points (R = 0.85, 0.86, 0.87 A).

Runs twice to compare startup strategies:
    mode = "cold"  -- every point starts from SAD guess (fully independent)
    mode = "read"  -- every point after the first reads orbitals from the
                      previous converged REKS point (guess = read)

Expected: the "read" mode should converge in fewer iterations than "cold",
because neighbouring points on the PES have almost identical orbitals.

Purpose: confirm the suspected bug in the orbital-read guess path for REKS.
If "read" does NOT reduce iteration count (or diverges / gives a different
energy), the bug is reproduced.
"""

import os
import shutil
import sys

sys.path.insert(0, "/Users/stan/Codebase/psi4_dir/main/build/stage/lib")

import psi4

psi4.set_memory("2 GB")

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

BASIS = "6-31g(d)"
R_VALUES = [0.55, 2.00, 2.05]
R_VALUES = [round(0.5 + i * 0.05, 2) for i in range(int((5.0 - 0.5) / 0.05) + 1)]

OUTPUT_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "out_reks44_h4_readguess"
)
os.makedirs(OUTPUT_DIR, exist_ok=True)

COMMON_OPTS = {
    "basis": BASIS,
    "scf_type": "pk",
    "reference": "reks",
    "df_scf_guess": False,
    "maxiter": 150,
    "e_convergence": 7,
    "d_convergence": 5,
    # DFT
    "dft_grid_name": "SG1",
    # DIIS
    "diis": False,
    "diis_start": 1,
    "diis_max_vecs": 10,
    "diis_rms_error": True,
    # Accelerator
    "scf_initial_accelerator": "NONE",
    "scf_initial_start_diis_transition": 0.1,
    "scf_initial_finish_diis_transition": 1e-4,
    # Level shift
    "level_shift": 0.6,
    "level_shift_cutoff": 0.0,
    "damping_percentage": 0.0,
    # SOSCF
    "soscf": False,
    "soscf_start_convergence": 1e-2,
    # REKS solver
    "reks_debug_fon": False,
    "reks_use_trah": True,
    "reks_debug": 1,
    "fail_on_maxiter": False,
    "reks_localization": "none",
    # REKS(4,4): 3 SA states, 18 SI microstates, 2 pairs, f=1/3
    "reks": [4, 4, 0, 3, 18, 2, 0.333333333, 0],
}


def h4_chain_molecule(R):
    """Linear H4 chain with equal spacing R (Angstrom)."""
    return psi4.geometry(f"""
    0 1
    H  0.0  0.0  0.0
    H  0.0  0.0  {R}
    H  0.0  0.0  {2 * R}
    H  0.0  0.0  {3 * R}
    symmetry c1
    """)


# ---------------------------------------------------------------------------
# Single-point driver
# ---------------------------------------------------------------------------


def run_point(R, mode, prev_backup):
    """Run one REKS(4,4)/H4 point.

    mode:
        "cold"  -- start from SAD, ignore prev_backup.
        "read"  -- if prev_backup is given, copy it into the scratch path that
                   Psi4 will read as file 180 for the current run, and set
                   guess = read.

    Returns (E, n_iter, converged, fon_list, new_backup_path_or_None).
    fon_list is the converged FON values (one per pair).
    new_backup is a saved copy of this run's .180.npy, so the next call can
    reuse it after psi4.core.clean() wipes scratch.
    """
    out_path = os.path.join(OUTPUT_DIR, f"reks44_h4_{mode}_{R:.2f}.out")
    psi4.core.set_output_file(out_path, False)

    mol = h4_chain_molecule(R)

    opts = dict(COMMON_OPTS)
    if mode == "read" and prev_backup is not None:
        # Psi4 derives the file-180 scratch path from the molecule name + PID.
        # Copy the saved previous .npy to that exact location before setting
        # guess = read so the SCF pulls it in.
        prefix = psi4.core.get_writer_file_prefix(mol.name())
        fname = os.path.basename(os.path.abspath(prefix))
        scratch = psi4.core.IOManager.shared_object().get_default_path()
        curr_npy = os.path.join(scratch, fname + ".180.npy")
        shutil.copy2(prev_backup, curr_npy)
        opts["guess"] = "read"
        print(f"    [read] copied previous orbitals -> {curr_npy}")
    else:
        # Force a clean start: SAD guess, no scratch reuse.
        opts["guess"] = "sad"

    psi4.set_options(opts)

    try:
        E, wfn = psi4.energy("bhhlyp", return_wfn=True)
    except Exception as e:
        msg = str(e).splitlines()[0][:80]
        print(f"    FAIL: {msg}")
        return None, None, False, None, None

    n_iter = wfn.iteration_
    maxiter = opts["maxiter"]
    converged = n_iter < maxiter

    # Extract FON values
    fon_list = []
    try:
        fon_mat = wfn.array_variable("REKS FON")
        for k in range(fon_mat.shape[1]):
            fon_list.append(fon_mat.np[0, k])
    except Exception:
        pass

    # Persist this run's .180.npy outside the scratch dir BEFORE core.clean()
    # runs, otherwise the next iteration would have nothing to copy from.
    src_npy = wfn.get_scratch_filename(180) + ".npy"
    backup = None
    if converged and os.path.exists(src_npy):
        backup = os.path.join(OUTPUT_DIR, f"backup_{mode}_R{R:.2f}.180.npy")
        shutil.copy2(src_npy, backup)

    return E, n_iter, converged, fon_list, backup


# ---------------------------------------------------------------------------
# Scan driver
# ---------------------------------------------------------------------------


def run_scan(mode):
    print(f"\n{'=' * 72}")
    print(f"REKS(4,4)/H4 scan -- mode = {mode!r}")
    print(f"{'=' * 72}")
    print(f"{'R(A)':>8} {'E (Eh)':>22} {'iter':>6} {'status':>14}")
    print("-" * 56)

    psi4.core.clean()  # no stale scratch at start of a mode

    results = []
    prev_backup = None
    for R in R_VALUES:
        E, n_iter, converged, fon_list, backup = run_point(R, mode, prev_backup)

        if E is None:
            status = "CRASH"
            results.append((R, None, None, False, []))
        else:
            status = "OK" if converged else "NOT CONV"
            fon_str = "  ".join(f"{f:.6f}" for f in fon_list) if fon_list else "N/A"
            print(f"{R:>8.2f} {E:>22.12f} {n_iter:>6d} {status:>14}  FON: {fon_str}")
            results.append((R, E, n_iter, converged, fon_list))

        # Only propagate the backup if the point converged; otherwise reading
        # a half-baked wavefunction would only muddy the diagnosis.
        if mode == "read" and backup is not None:
            prev_backup = backup

        psi4.core.clean()

    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    cold = run_scan("cold")
    read = run_scan("read")

    # Determine number of FON values from first successful result
    n_fon = 0
    for r in cold:
        if r[4]:
            n_fon = len(r[4])
            break

    print(f"\n{'=' * 72}")
    print("Comparison: cold SAD guess vs read orbital guess")
    print(f"{'=' * 72}")

    # Build header with FON columns
    fon_hdr_c = "".join(f" {'f' + str(k + 1) + '_c':>8}" for k in range(n_fon))
    fon_hdr_r = "".join(f" {'f' + str(k + 1) + '_r':>8}" for k in range(n_fon))
    hdr = (
        f"{'R(A)':>8} {'E_cold':>20} {'it_c':>5}{fon_hdr_c}"
        f"  {'E_read':>20} {'it_r':>5}{fon_hdr_r} {'dE(r-c)':>12}"
    )
    print(hdr)
    print("-" * len(hdr))

    for rc, rr in zip(cold, read):
        R, Ec, ic, okc, fonc = rc
        _, Er, ir, okr, fonr = rr
        if Ec is None or Er is None:
            print(f"{R:>8.2f}  one of the runs crashed")
            continue
        dE = Er - Ec
        tag_c = "" if okc else "*"
        tag_r = "" if okr else "*"
        fon_c_str = "".join(f" {f:>8.6f}" for f in fonc) if fonc else ""
        fon_r_str = "".join(f" {f:>8.6f}" for f in fonr) if fonr else ""
        print(
            f"{R:>8.2f} {Ec:>20.12f} {ic:>4d}{tag_c:1s}{fon_c_str}"
            f"  {Er:>20.12f} {ir:>4d}{tag_r:1s}{fon_r_str} {dE:>12.2e}"
        )

    def total(results):
        return sum(r[2] for r in results if r[2] is not None and r[3])

    tc, tr = total(cold), total(read)
    print(f"\nTotal iterations: cold = {tc}   read = {tr}")
    if tr >= tc:
        print("WARNING: orbital-read guess did NOT reduce iteration count.")
        print("         This is consistent with the suspected read-guess bug.")
    else:
        print(
            f"OK: read guess saved {tc - tr} iterations "
            f"({100.0 * (tc - tr) / tc:.1f}%)."
        )

    print(f"\nPer-point logs: {OUTPUT_DIR}/reks44_h4_<mode>_<R>.out")


if __name__ == "__main__":
    main()
