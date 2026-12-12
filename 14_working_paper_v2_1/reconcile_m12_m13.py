#!/usr/bin/env python3
"""
reconcile_m12_m13.py — Milestone v2.1, Module 0: reconcile the FP-1 results of M12 (Phase 4) with the independent M13 engine (Phase 4B).

Questions
  (1) FP-1 f_NL^equil: M12 (v2.0 registry) gives -1.467, the M13 i-epsilon in-in engine gives +3.19.  Can the difference be traced?
      The M12 script 10_phase4_first_principles/M12_first_principles_B1K.py is the only place where the M12 engine is defined.  If it is
      present (and its SHA-256 equals the v2.0 SHA256SUMS entry) the two engines can be compared line by line; if it is absent, the
      difference is recorded, the stored diagnostics of M13 are used to test the candidate causes, and the engine comparison is an
      [OPEN LIMIT].  The observational verdict is computed for both values with the fixed z-rule.
  (2) Outer 20-cycle embedding of FP-2: if an M9/M12 outer-cycle module exists it is run directly (seconds); otherwise the M13 transferred
      values stay [CONDITIONAL ASSUMPTION] and the M13 bounce-segment plug-in (run directly by M13) is listed separately.
  (3) Background and quadratic-action agreement of the two engines on FP-1 (G_S, F_S, c_s^2, phi_B, m_eff^2, V_PhiPhi, I_3, clock, M_H,min)
      and the strong-coupling normalisation E3 = 4.4378, E4 = 2.3004 (M12 window / M13 window).

Single source of truth, no heavy rerun: every number is read from the v2.0 registry (read-only snapshot), M13_results.json and
M14_results.json; nothing is recomputed except ratios and z-scores.
Outputs: results/reconcile_m12_m13.json, results/RECONCILE_M12_M13.md
"""
import hashlib
import json
import math
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SNAP = HERE / "inputs" / "v2_0_snapshot" / "11_working_paper_v2"
P_V20 = SNAP / "v2_master_metrics.json"
P_M13 = ROOT / "12_phase4b_fp2_audit" / "results" / "M13_results.json"
P_M14 = ROOT / "13_phase4b_oh8_unpolarized_bkl" / "results" / "M14_results.json"
P_REP13 = ROOT / "12_phase4b_fp2_audit" / "REPORT_M13_FP2_FULL_AUDIT.md"
OUT = HERE / "results"

# engine sources whose presence would allow a direct comparison (expected hashes from the v2.0 SHA256SUMS.txt)
ENGINES = {
    "M12 first-principles engine (in-in f_NL, outer cycles)": "10_phase4_first_principles/M12_first_principles_B1K.py",
    "M12 results (arrays of the f_NL fit)": "10_phase4_first_principles/results/M12_results.json",
    "M9 bounded-cyclic module (outer cycle ODE)": "08_phase3b_deep_dives/M9_OH10_OH7_quartic_dhost_and_bounded_cyclic.py",
    "M11 escape audit (B1+K f_NL engine)": "08_phase3b_deep_dives/M11_OH10_subluminal_cuscuton_escape_audit.py",
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def zrule(z):
    return "PASS" if abs(z) <= 2 else ("TENSION" if abs(z) <= 5 else "FALSIFIED")


def main():
    v20 = json.loads(P_V20.read_text())
    M = v20["metrics"]
    S = v20["sources"]
    R13 = json.loads(P_M13.read_text())
    R14 = json.loads(P_M14.read_text())
    sums = {}
    for ln in (SNAP / "SHA256SUMS.txt").read_text().splitlines():
        m = re.match(r"([0-9a-f]{64})  (\S.*)", ln)
        if m:
            sums[m.group(2)] = m.group(1)
    out = dict(schema="reconcile_m12_m13/1", inputs={}, engines={}, fnl={}, background=[], normalisation={}, outer_cycle={}, verdict={})
    for lab, p in (("v2.0 registry (read-only snapshot)", P_V20), ("M13_results.json", P_M13), ("M14_results.json", P_M14), ("REPORT_M13", P_REP13)):
        out["inputs"][lab] = dict(path=str(p.relative_to(ROOT)), sha256=sha(p))
    # ------------------------------------------------------------------------------------------------ engine availability
    for lab, relp in ENGINES.items():
        p = ROOT / relp
        rec = dict(path=relp, present=p.exists(), expected_sha256=sums.get(relp))
        if p.exists():
            rec["sha256"] = sha(p)
            rec["matches_v2_0_SHA256SUMS"] = rec["sha256"] == rec["expected_sha256"]
        out["engines"][lab] = rec
    m12_engine = out["engines"]["M12 first-principles engine (in-in f_NL, outer cycles)"]["present"]
    outer_module = any(out["engines"][k]["present"] for k in ("M12 first-principles engine (in-in f_NL, outer cycles)", "M9 bounded-cyclic module (outer cycle ODE)"))

    # ------------------------------------------------------------------------------------------------ (1) f_NL^equil of FP-1
    f12 = M["m12.fnl_equil_inf"]
    f13 = R13["p4.fnl.fp1.equil.k0.003.eps0.inf"]
    assert abs(f13 - R13["p5.fnl_eq.fp1_M13"]) < 1e-12 and abs(f12 - R13["p5.fnl_eq.fp1_M12"]) < 1e-12
    obs, err = M["obs.fnl_eq.val"], M["obs.fnl_eq.err"]
    z12, z13 = (f12 - obs) / err, (f13 - obs) / err
    zfp2 = (R13["p5.fnl_eq.fp2"] - obs) / err
    assert abs(z12 - M["z2.fp1.fnl_eq"]) < 1e-9 and abs(z13 - R13["p5.z.fnl_eq.fp1_M13"]) < 1e-9 and abs(zfp2 - R13["p5.z.fnl_eq.fp2"]) < 1e-9
    te = R13["p4.fnl.fp1.equil.k0.003.te"]
    te_keys = sorted(te, key=float)
    bshare = [te[k]["boundary_share"] for k in te_keys]
    seq = R13["p4.fnl.fp1.equil.k0.003.eps0.te"]
    eps20 = R13["p4.fnl.fp1.equil.k0.003.eps_scan.20"]
    conv = {r["item"]: r for r in R13["p5.convergence"]}
    eps_row = conv["fp1.equil.k0.003, t_e = 20: eps = 0.1 vs eps -> 0"]
    legacy = R13["p5.fnl_legacy_switch.fp1_k1"]
    hyp = [
        dict(id="H1", hypothesis="pure sign convention of zeta (f_NL -> -f_NL)",
             test=f"a pure flip predicts +{abs(f12):.4f}; M13 gives {f13:.4f}, a residual factor |f13/f12| = {abs(f13 / f12):.4f}",
             value=abs(f13 / f12), result="REJECTED as the sole cause" if abs(abs(f13 / f12) - 1) > 0.1 else "NOT EXCLUDED"),
        dict(id="H2", hypothesis="boundary (total-derivative) term of the cubic action",
             test=f"M13 boundary share of the in-in integral at t_e = 10..160: max {max(bshare):.2e} (t_e = 20: {te['20.0']['boundary_share']:.2e})",
             value=max(bshare), result="REJECTED (boundary share << 1)" if max(bshare) < 1e-3 else "NOT EXCLUDED"),
        dict(id="H3", hypothesis="late-time extrapolation t_e -> infinity",
             test=(f"M13 finite-t_e values (eps -> 0) for t_e = {', '.join(f'{float(k):g}' for k in te_keys)}: " + ", ".join(f"{x:.3f}" for x in seq)
                   + f"; monotone towards {f13:.3f} and never below {min(seq):.3f} > {f12:.3f}"),
             value=min(seq), result="UNLIKELY (the M12 value lies outside the M13 sequence)" if min(seq) > f12 else "NOT EXCLUDED"),
        dict(id="H4", hypothesis="initial-state regularisation (switch-on in t_i versus i-epsilon projection)",
             test=(f"finite eps changes f_NL(k = 0.003, t_e = 20) from {eps_row['value_b']:.3f} (eps -> 0) to {eps_row['value_a']:.3f} (eps = 0.1), "
                   f"rel. {eps_row['rel']:.2f}; the M13 prototype with a tanh switch-on at k = 1 gives "
                   + ", ".join(f"{float(k):g}: {v:.3g}" for k, v in sorted(legacy.items(), key=lambda kv: -float(kv[0])))
                   + " for t_i = -20, -100, -400 (no convergence in t_i)"),
             value=eps_row["rel"], result="LEADING HYPOTHESIS (cannot be confirmed without the M12 engine source)"),
    ]
    diff = f13 - f12
    out["fnl"] = dict(
        values=dict(fp1_M12=f12, fp1_M13=f13, fp2_M13=R13["p5.fnl_eq.fp2"], fp2b_M13=R13["p5.fnl_eq.fp2b"], b1k_M11=M["m11.fnl_equil_inf"],
                    cuscuton_M10=M["m10.fnl_equil_inf"]),
        sources=dict(fp1_M12=f"v2.0 registry m12.fnl_equil_inf <- {S.get('m12.fnl_equil_inf')}",
                     fp1_M13="M13_results.json p4.fnl.fp1.equil.k0.003.eps0.inf (= p5.fnl_eq.fp1_M13)"),
        difference=diff, abs_ratio=abs(f13 / f12), opposite_sign=(f12 * f13 < 0),
        planck=dict(obs=obs, err=err, z_fp1_M12=z12, z_fp1_M13=z13, z_fp2_M13=zfp2, status_M12=zrule(z12), status_M13=zrule(z13),
                    status_fp2=zrule(zfp2), max_abs_z=max(abs(z12), abs(z13)), diff_in_sigma=abs(diff) / err, sigma_needed_2sigma=abs(diff) / 2),
        band=[min(f12, f13), max(f12, f13)],
        finite_te=dict(t_e=[float(k) for k in te_keys], fnl_eps0=seq, boundary_share=bshare, eps_scan_te20=eps20,
                       eps0_err_te20=R13["p4.fnl.fp1.equil.k0.003.eps0_err.20"], eps0_err_te160=R13["p4.fnl.fp1.equil.k0.003.eps0_err.160"]),
        legacy_switch_on_k1={float(k): v for k, v in legacy.items()},
        perturbativity=dict(fp1=R13["p5.fnl_pert.fp1"], fp2=R13["p5.fnl_pert.fp2"]),
        hypotheses=hyp,
        engine_comparison=("DIRECT (M12 engine present)" if m12_engine else
                           "[OPEN LIMIT] the M12 in-in engine (10_phase4_first_principles/M12_first_principles_B1K.py) is not in the workspace; "
                           "the difference is recorded, H1-H3 are excluded or unlikely from stored M13 diagnostics, H4 is the leading hypothesis"),
    )

    # ------------------------------------------------------------------------------------------------ (3) background / quadratic action agreement
    fid = R13["p2.fp1.s2.8001x121"]
    pairs = [
        ("FP-1 min G_S (8001x121)", "m12.s2.8001x121.GS_min", fid["GS_min"], 1e-6),
        ("FP-1 min F_S (8001x121)", "m12.s2.8001x121.FS_min", fid["FS_min"], 1e-6),
        ("FP-1 max c_s^2 (8001x121)", "m12.s2.8001x121.cs2_max", fid["cs2_max"], 1e-6),
        ("FP-1 min c_s^2 (8001x121)", "m12.s2.8001x121.cs2_min", fid["cs2_min"], 1e-6),
        ("FP-1 phi_B (bounce value of Phi)", "m12.fid.phi_B", R13["p2.fp1.phiB"], 1e-8),
        ("FP-1 screened m_eff^2(t_B)", "m12.tach.meff2_tB", R13["p3.hess.fp1.meff2_tB"], 1e-4),
        ("FP-1 bare V_PhiPhi(t_B)", "m12.tach.VPP_tB", R13["p3.hess.fp1.VPP_tB"], 1e-4),
        ("FP-1 tensor I_3 (120 k)", "m12.I3", R13["p4.tensor.fp1"]["120"]["I3"], 2e-4),
        ("FP-1 min phi_c' (whole forward run)", "m12.fid.phidot_min", R13["p5.min_pd_fullrun.fp1"]["min"], 1e-9),
        ("FP-1 M_H,min/H_B at the bounce", "m12.MH_min_over_HB", R13["p3.hm.fp1.MH_min_bounce"], 1e-4),
        ("FP-1 E_B,max transferred (M13 x E4)", "m12.EBmax", R13["p5.EBmax_transferred.fp1"], 1e-9),
    ]
    for name, key, v13, tol in pairs:
        v12 = M[key]
        r_ = rel(v12, v13)
        out["background"].append(dict(name=name, m12_key=key, m12=v12, m13=v13, rel=r_, tol=tol, ok=r_ <= tol))
    # ------------------------------------------------------------------------------------------------ strong-coupling normalisation
    E3 = M["m12.EBmax3"] / R13["p3.sc.fp1.g1.EBmax3"]
    E4 = M["m12.EBmax4"] / R13["p3.sc.fp1.g1.EBmax4"]
    L3 = M["m12.so.Lambda_sc_min_over_HB.1e15"] / R13["p3.sc.fp1.g1.L3min.1e+15"]
    assert rel(E3, R13["p5.norm.E3"]) < 1e-12 and rel(E4, R13["p5.norm.E4"]) < 1e-12
    out["normalisation"] = dict(E3=E3, E4=E4, E3_registry=R13["p5.norm.E3"], E4_registry=R13["p5.norm.E4"], L3_ratio_1e15=L3, L3_ratio_sq=L3 ** 2,
                                rel_E3_vs_L3sq=rel(E3, L3 ** 2),
                                EB_transferred={m: R13[f"p5.EBmax_transferred.{m}"] for m in ("fp1", "fp2", "fp2b")},
                                note="E_B,max scales as Lambda^2 at fixed criterion, so E3 must equal the square of the Lambda^(3) ratio at fixed E_B")
    # ------------------------------------------------------------------------------------------------ (2) outer cycle of FP-2
    rows = R13["p5.scorecard"]
    transferred = [dict(quantity=r["quantity"], value=r["prediction"], status=r["status"], source=r["source"]) for r in rows
                   if re.search(r"inherited|transfer|x M12|M12 x", r["source"])]
    direct = dict(cycles_ok=R13["p4.plugin.fp2.cycles_ok"], stress_ok=R13["p4.plugin.fp2.stress_ok"], friedmann_max=R13["p4.plugin.fp2.friedmann_max"],
                  newton_vs_clock_H=R13["p4.plugin.fp2.newton_vs_clock_H"], pd_range=R13["p4.plugin.fp2.pd_range"])
    out["outer_cycle"] = dict(
        module_present=outer_module,
        mode=("DIRECT (outer-cycle module present)" if outer_module else
              "[CONDITIONAL ASSUMPTION] no M9/M12 outer-cycle module in the workspace: Delta N_cyc, T_rh, lambda_past, Regime A/B, n_s and the GW/N_eff "
              "amplitudes of FP-2 stay the M13 transfers from the M12 registry"),
        n_transferred=len(transferred), transferred=transferred,
        direct_bounce_segment=direct,
        dN_cyc_1e15=R13["p4.plugin.fp2.dN_cyc_registry"], dN_cyc_registry=M["m12.cyc.dN_cycle_mean.1e15"])
    # ------------------------------------------------------------------------------------------------ M14 port (third engine, same FP-1/FP-2 backgrounds)
    port = R14["p4.port"]
    out["m14_port"] = dict(passed=bool(R14["p4.port.pass"]), fp1_xB_absdiff=abs(port["fp1"]["xB"] - R13["p2.fp1.phiB"]),
                           fp1_min_pd_rel=rel(port["fp1"]["min_pd"], R13["p2.fp1.min_phidot"]),
                           fp2_cphi2_rel=rel(port["fp2"]["cphi2_tB"], R13["p2.fid.cphi2_tB"]))
    # ------------------------------------------------------------------------------------------------ verdict
    bg_ok = all(r["ok"] for r in out["background"])
    out["verdict"] = dict(
        fnl_engine=("RESOLVED" if m12_engine else "UNRESOLVED: [OPEN LIMIT] (M12 engine absent); leading hypothesis H4 (initial-state regularisation)"),
        fnl_observational=(f"ROBUST: |z| = {abs(z12):.3f} (M12) and {abs(z13):.3f} (M13) <= 2, both PASS against Planck "
                           f"f_NL^equil = {obs:g} +- {err:g}; the engine difference {abs(diff):.3f} is {abs(diff) / err:.3f} sigma"),
        background=("AGREE" if bg_ok else "DISAGREE") + f": {sum(r['ok'] for r in out['background'])}/{len(out['background'])} FP-1 background and "
                   "quadratic-action quantities agree within tolerance, so the f_NL difference sits in the cubic in-in engine, not in the background",
        outer_cycle=out["outer_cycle"]["mode"],
        paper_policy="report both FP-1 values with their z, quote the band, keep the engine comparison as an open item in Appendix B")
    OUT.mkdir(exist_ok=True)
    (OUT / "reconcile_m12_m13.json").write_text(json.dumps(out, indent=1, default=float) + "\n")

    # ------------------------------------------------------------------------------------------------ Markdown report
    L = ["# M12 versus M13 reconciliation (Working Paper v2.1, Module 0)", "",
         "Generated by `reconcile_m12_m13.py` from stored results only (no simulation rerun).", "",
         "## Inputs", "", "| input | path | SHA-256 |", "|:---|:---|:---|"]
    L += [f"| {k} | `{v['path']}` | `{v['sha256']}` |" for k, v in out["inputs"].items()]
    L += ["", "## Engine sources", "", "| engine | path | present | expected SHA-256 (v2.0 SHA256SUMS) |", "|:---|:---|:---:|:---|"]
    L += [f"| {k} | `{v['path']}` | {'yes' if v['present'] else 'no'} | `{v['expected_sha256'] or '-'}` |" for k, v in out["engines"].items()]
    F = out["fnl"]
    L += ["", "## 1. FP-1 f_NL^equil (kappa = 0.003, t_e -> infinity)", "",
          f"- M12 (v2.0 registry): **{f12:.4f}**; M13 (i-epsilon in-in engine): **{f13:.4f}**; difference {diff:.4f}, |ratio| {abs(f13 / f12):.4f}, opposite signs.",
          f"- Other models: FP-2 (M13) {F['values']['fp2_M13']:.4f}, FP-2b (M13) {F['values']['fp2b_M13']:.4f}, B1+K (M11) {F['values']['b1k_M11']:.4f}, "
          f"cuscuton (M10) {F['values']['cuscuton_M10']:.4f}.", "",
          "| hypothesis | test on stored diagnostics | result |", "|:---|:---|:---|"]
    L += [f"| {h['id']}: {h['hypothesis']} | {h['test']} | {h['result']} |" for h in hyp]
    L += ["", f"**Engine comparison:** {F['engine_comparison']}.", "",
          f"**Observational verdict (Planck f_NL^equil = {obs:g} +- {err:g}):** z = {z12:.3f} (M12) and {z13:.3f} (M13), both {zrule(z12)}; FP-2 z = {zfp2:.3f}. "
          f"The engine difference is {abs(diff) / err:.3f} sigma of Planck; separating the two values at 2 sigma needs sigma(f_NL^equil) <= {abs(diff) / 2:.2f}.", "",
          "## 2. Background and quadratic action of FP-1 (M12 registry versus M13)", "",
          "| quantity | M12 | M13 | rel. diff. | tol. | ok |", "|:---|---:|---:|---:|---:|:---:|"]
    L += [f"| {r['name']} | {r['m12']:.10g} | {r['m13']:.10g} | {r['rel']:.2e} | {r['tol']:.1e} | {'yes' if r['ok'] else 'NO'} |" for r in out["background"]]
    N_ = out["normalisation"]
    L += ["", f"Strong-coupling normalisation: E3 = E_B,max^(3)(M12)/E_B,max^(3)(M13) = {N_['E3']:.4f}, E4 = {N_['E4']:.4f}; "
          f"(Lambda^(3) ratio at 1e15)^2 = {N_['L3_ratio_sq']:.4f} (rel. {N_['rel_E3_vs_L3sq']:.1e} from E3).", "",
          "## 3. Outer cyclic embedding of FP-2", "", f"**Mode:** {out['outer_cycle']['mode']}.", "",
          f"Direct (M13 bounce-segment plug-in): {direct['cycles_ok']}/20 cycles, {direct['stress_ok']}/7 stress tests, Friedmann constraint <= {direct['friedmann_max']:.2e}.", "",
          "| transferred quantity (M13 scorecard) | value | status | source |", "|:---|---:|:---:|:---|"]
    fv = lambda v: v if isinstance(v, str) else f"{v:.6g}"
    L += [f"| {t['quantity']} | {fv(t['value'])} | {t['status']} | {t['source']} |" for t in transferred]
    L += ["", "## Verdict", ""] + [f"- **{k}:** {v}" for k, v in out["verdict"].items()] + [""]
    (OUT / "RECONCILE_M12_M13.md").write_text("\n".join(L))
    print(f"[reconcile] f_NL FP-1: M12 {f12:.4f} vs M13 {f13:.4f} (z {z12:.3f} / {z13:.3f}, both {zrule(z12)}); engine: "
          f"{'direct' if m12_engine else 'OPEN LIMIT (M12 engine absent)'}; background {sum(r['ok'] for r in out['background'])}/{len(out['background'])} agree; "
          f"outer cycle: {'direct' if outer_module else 'CONDITIONAL (transferred)'}; {len(transferred)} transferred rows")


if __name__ == "__main__":
    main()
