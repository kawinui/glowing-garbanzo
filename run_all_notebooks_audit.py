#!/usr/bin/env python3
"""
Automated Reproducibility & Assertion Audit Runner (v3 Group-2 Release — Full 24/24 Coverage).
"""
import argparse
import json
import sys
import traceback
import warnings
from pathlib import Path
from time import perf_counter

FAST_NOTEBOOKS = [
    "01_step3_quantum_and_geometry/light-triangles-3-4.ipynb",
    "01_step3_quantum_and_geometry/formal-rigorous-audit-3-3-to-3-9.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-7A.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-7B.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-8.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-9.ipynb",
    "02_step4_soil_root_trunk_branch/step4A_formal_soil_root_trunk_branch.ipynb",
    "02_step4_soil_root_trunk_branch/step4B_formal_gauge_and_thermal_branching.ipynb",
    "02_step4_soil_root_trunk_branch/step4C_formal_kibble_zurek_branch_selection.ipynb",
    "03_step5_cyclic_cosmology/step5A_formal_cyclic_cosmology_dynamics.ipynb",
    "03_step5_cyclic_cosmology/step5B_formal_ekpyrotic_and_perturbations.ipynb",
    "04_step6_predictions_and_data/step6_formal_predictions_and_data_audit.ipynb",
    "06_phase2_onhold_workarounds/phase2_OH1_formal_dirac_and_brickwall_qca.ipynb",
    "06_phase2_onhold_workarounds/phase2_OH2_formal_poisson_rgg_and_causal_set.ipynb",
    "06_phase2_onhold_workarounds/phase2_OH8_formal_bianchiIX_and_inhom_ekpyrotic.ipynb",
    "06_phase2_onhold_workarounds/phase2_OH10_formal_beyond_horndeski_and_conversion.ipynb",
]

HEAVY_NOTEBOOKS = [
    "01_step3_quantum_and_geometry/light-triangles-3-4B.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-5A.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-5B.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-5B-noise-tradeoff.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-5C.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-6A.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-6B.ipynb",
    "01_step3_quantum_and_geometry/quantum-commutators-3-6AB-deep-audit.ipynb",
]


def run_notebook(nb_path: Path) -> tuple[bool, float, str, int]:
    t0 = perf_counter()
    with nb_path.open("r", encoding="utf-8") as f:
        nb = json.load(f)
    ns = {}
    code_idx = 0
    warn_count = 0
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            for cell in nb.get("cells", []):
                if cell.get("cell_type") != "code":
                    continue
                code_idx += 1
                src = "".join(cell.get("source", []))
                exec(compile(src, f"{nb_path.name}#cell{code_idx}", "exec"), ns)
            warn_count = len(caught)
        return True, perf_counter() - t0, f"OK ({code_idx} code cells)", warn_count
    except Exception:
        return False, perf_counter() - t0, traceback.format_exc(), warn_count


def main():
    parser = argparse.ArgumentParser(description="Re-execute all 24 research notebooks and verify all assertions.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--fast", action="store_true", help="Run 16 fast formal symbolic, ODE, PDE, Step 6 & Phase-2 notebooks.")
    group.add_argument("--all", action="store_true", help="Run all 24/24 notebooks including 3.4B & 3.5A-3.6B.")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent
    targets = FAST_NOTEBOOKS + (HEAVY_NOTEBOOKS if args.all else [])
    if not args.fast and not args.all:
        print("Defaulting to --fast mode (16/24 notebooks; pass --all for all 24/24 notebooks).\n")

    passed = 0
    failed = 0
    total_warns = 0
    t_total = perf_counter()
    for rel in targets:
        p = root / rel
        if not p.exists():
            print(f"[MISSING] {rel}")
            failed += 1
            continue
        ok, dt, msg, nw = run_notebook(p)
        total_warns += nw
        if ok:
            w_tag = f" | {nw} DeprecationWarnings" if nw else ""
            print(f"[PASS] {dt:6.2f}s | {rel} ({msg}{w_tag})")
            passed += 1
        else:
            print(f"[FAIL] {dt:6.2f}s | {rel}\n{msg}")
            failed += 1

    print(f"\nSummary: {passed}/{len(targets)} passed, {failed} failed, {total_warns} DeprecationWarnings in {perf_counter() - t_total:.2f}s.")
    sys.exit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()
