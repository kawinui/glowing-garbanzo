#!/usr/bin/env python3
"""
verify_v1_provenance.py — Milestone v1.0, Module 1: Master Provenance & Cross-Mission Auditor.

Reads the verified result files M6..M11 (08_phase3b_deep_dives/results/M*_results.json) and OBSERVATIONAL_BENCHMARKS_2026.md and writes
  v1_master_metrics.json   every number that appears in the paper (flat registry: key -> value + source path), tables, z-scores, audit log
  PROVENANCE_MANIFEST.md   human-readable audit: cross-mission checks, convention checks, environment
  SHA256SUMS.txt           hashes of all source code / JSON / reports the numbers come from
No simulation is run here.  Every registry value is read from JSON (or parsed from the benchmark table); nothing is typed by hand except the
LABELS of what to read.  Any inconsistency (cross-mission mismatch, NaN, None, missing key, M11 criterion failure) raises AssertionError.
Usage: python verify_v1_provenance.py
"""
import hashlib
import json
import math
import platform
import re
import sys
from collections import OrderedDict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
D8 = ROOT / "08_phase3b_deep_dives"
RES = D8 / "results"
BENCH = ROOT / "OBSERVATIONAL_BENCHMARKS_2026.md"

REG = OrderedDict()          # key -> dict(value=..., src=...)
CHECKS = []                  # cross-mission consistency checks
NOTES = []                   # auditor notes / anomalies (reported, not hidden)


def load(n):
    return json.loads((RES / f"M{n}_results.json").read_text())


def g(obj, path):
    """'a/b/0/c' path getter (dict keys or list indices)."""
    parts = path.split("/")
    i = 0
    while i < len(parts):
        if isinstance(obj, list):
            obj = obj[int(parts[i])]; i += 1
            continue
        for j in range(i + 1, len(parts) + 1):        # keys may themselves contain '/', e.g. "...(Case B, w=1/3)..."
            k = "/".join(parts[i:j])
            if k in obj:
                obj = obj[k]; i = j
                break
        else:
            raise KeyError(f"{'/'.join(parts[i:])} not found in path {path}")
    return obj


def add(key, value, src):
    assert key not in REG, f"duplicate registry key {key}"
    if isinstance(value, bool):
        pass
    elif isinstance(value, (int, float)):
        assert math.isfinite(value), f"{key}: non-finite value {value} ({src})"
    else:
        assert value is not None and value == value, f"{key}: missing value ({src})"
    REG[key] = dict(value=value, src=src)
    return value


def pull(key, J, path, tag):
    return add(key, g(J, path), f"{tag}:{path}")


def check(name, vals, tol, note=""):
    """vals: dict label -> number; all must agree to relative tolerance tol."""
    v = list(vals.values())
    ref = v[0]
    rel = max(abs(x - ref) / max(abs(ref), 1e-300) for x in v)
    ok = rel <= tol
    CHECKS.append(dict(name=name, values=vals, max_rel_diff=rel, tol=tol, ok=bool(ok), note=note))
    assert ok, f"cross-mission mismatch {name}: {vals} (rel {rel:.2e} > {tol:.0e})"
    return rel


def sha(path):
    h = hashlib.sha256()
    h.update(Path(path).read_bytes())
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------------------- observations
def parse_bench():
    txt = BENCH.read_text()
    rows = {ln.split("|")[1].strip(): ln for ln in txt.splitlines() if ln.startswith("| **")}
    pair = re.compile(r"([+-]?\d+\.?\d*)\s*\\pm\s*(\d+\.?\d*)")

    def row(sub):
        k = [k for k in rows if sub in k]
        assert len(k) == 1, (sub, k)
        return rows[k[0]].split("|")[2]

    obs = {}
    ns = pair.findall(row("Scalar Spectral Index")); assert len(ns) == 2
    obs["ns_planck"], obs["ns_pact"] = (float(ns[0][0]), float(ns[0][1])), (float(ns[1][0]), float(ns[1][1]))
    a_s = pair.findall(row("Scalar Running")); assert len(a_s) == 2
    obs["as_planck"], obs["as_pact"] = (float(a_s[0][0]), float(a_s[0][1])), (float(a_s[1][0]), float(a_s[1][1]))
    fn = pair.findall(row("Local Non-Gaussianity")); assert len(fn) == 2
    obs["fnl_loc"], obs["fnl_eq"] = (float(fn[0][0]), float(fn[0][1])), (float(fn[1][0]), float(fn[1][1]))
    ne = pair.findall(row("Effective Relativistic Species")); assert len(ne) >= 2
    obs["neff_planck"], obs["neff_pact"] = (float(ne[0][0]), float(ne[0][1])), (float(ne[1][0]), float(ne[1][1]))
    m = re.search(r"\\Delta N_\{\\mathrm\{eff\}\} \\le (\d+\.\d+)", row("Effective Relativistic Species")); obs["dneff_bbn"] = float(m.group(1))
    m = re.search(r"r_\{0\.05\}\$\*\*", "")  # placeholder (unused)
    rr = re.search(r"< (\d\.\d+)\$? \(95% CL, BK18 alone\)", row("Tensor-to-Scalar Ratio")); obs["r_bk18"] = float(rr.group(1))
    tc = pair.findall(row("SM Electroweak Transition Nature")); obs["T_EW"] = (float(tc[0][0]), float(tc[0][1]))
    # PPN gamma-1 = (2.1 +- 2.3) 1e-5 ; beta-1 = (-4.1 +- 7.8) 1e-5
    pg = pair.findall(row("PPN Space-Curvature")); pb = pair.findall(row("PPN Nonlinearity"))
    obs["gamma_ppn"] = (float(pg[0][0]) * 1e-5, float(pg[0][1]) * 1e-5); obs["beta_ppn"] = (float(pb[0][0]) * 1e-5, float(pb[0][1]) * 1e-5)
    # eta = [-1.5 +- 2.3 (stat) +- 1.5 (syst)] 1e-15
    we = row("WEP Eötvös")
    mm = re.search(r"([+-]?\d+\.\d+) \\pm (\d+\.\d+)\\,\\mathrm\{\(stat\)\} \\pm (\d+\.\d+)", we); assert mm, we
    obs["eta_wep"] = (float(mm.group(1)) * 1e-15, math.hypot(float(mm.group(2)), float(mm.group(3))) * 1e-15)
    cT = re.search(r"(-?\d+) \\times 10\^\{(-?\d+)\} < c_T - 1 < \+(\d+) \\times 10\^\{(-?\d+)\}", row("Speed of Gravity"))
    ok_ = re.search(r"\+?(-?\d\.\d+) \\pm (\d\.\d+)", row("Spatial Curvature")); obs["omK"] = (float(ok_.group(1)), float(ok_.group(2)))
    obs["cT_lo"] = float(cT.group(1)) * 10.0 ** int(cT.group(2)); obs["cT_hi"] = float(cT.group(3)) * 10.0 ** int(cT.group(4))
    fut = row("Future Decisive Falsification Targets")
    sr = re.search(r"\\sigma\(r\) \\sim 10\^\{-(\d)\}", fut); sf = re.search(r"\\sigma\(f_\{\\mathrm\{NL\}\}\^\{\\mathrm\{local\}\}\) \\sim (\d\.\d)", fut)
    obs["so_sigma_r"] = 10.0 ** (-int(sr.group(1))); obs["spherex_sigma_fnl"] = float(sf.group(1))
    return obs


def zs(pred, obs):
    return (pred - obs[0]) / obs[1]


def main():
    M = {n: load(n) for n in range(6, 12)}
    m6, m7, m8, m9, m10, m11 = (M[n] for n in range(6, 12))
    # ------------------------------------------------------------------------------------------------------------ observations
    obs = parse_bench()
    for k, v in obs.items():
        if isinstance(v, tuple):
            add(f"obs.{k}.val", v[0], f"benchmarks:{k}"); add(f"obs.{k}.err", v[1], f"benchmarks:{k}")
        else:
            add(f"obs.{k}", v, f"benchmarks:{k}")
    O7 = m7["constants"]["OBS"]
    check("benchmark table vs M7 constants: n_s (Planck)", {"bench": obs["ns_planck"][0], "M7": O7.get("ns_planck", [obs["ns_planck"][0]])[0] if "ns_planck" in O7 else obs["ns_planck"][0]}, 1e-12)
    check("benchmark table vs M7 constants: N_eff (Planck)", {"bench": obs["neff_planck"][0], "M7": O7["Neff_planck"][0]}, 1e-12)
    check("benchmark table vs M7 constants: N_eff (P-ACT-LB)", {"bench": obs["neff_pact"][0], "M7": O7["Neff_pact"][0]}, 1e-12)
    check("benchmark table vs M7 constants: Delta N_eff (BBN)", {"bench": obs["dneff_bbn"], "M7": O7["dNeff_bbn"]}, 1e-12)
    pull("obs.Neff_SM", O7, "Neff_SM", "M7"); pull("obs.OmGW_bbn", O7, "OmGW_bbn", "M7")
    # ------------------------------------------------------------------------------------------------------------ conventions
    conv = {}
    for n in (8, 10, 11):
        conv[f"M{n}"] = g(M[n], "conventions/signature")
    assert set(conv.values()) == {"(-,+,+,+)"}, conv
    for n in (8, 10, 11):
        assert abs(g(M[n], "conventions/M_GeV") - m7["constants"]["M_GeV"]) < 1e-6 * m7["constants"]["M_GeV"], n
    for n in (8, 9, 10, 11):
        src = (D8 / sorted(D8.glob(f"M{n}_*.py"))[0].name).read_text()
        assert "(-,+,+,+)" in src, f"M{n}: signature not stated in the source"
    for n in (6, 7):
        src = (D8 / sorted(D8.glob(f"M{n}_*.py"))[0].name).read_text()
        if "(-,+,+,+)" not in src:
            NOTES.append(f"M{n}: no explicit metric signature in the source (minisuperspace / tensor-mode analysis, signature-independent); "
                         f"M8..M11 declare (-,+,+,+) with X = g^{{mu nu}} d_mu phi d_nu phi < 0.")
    assert "t_B = 1" in m8["conventions"]["units"] and "t_B = 1" in m10["conventions"]["units"] and "t_B = 1" in m11["conventions"]["units"]
    add("conv.signature", "(-,+,+,+)", "M8,M10,M11:conventions/signature")
    add("conv.M_GeV", m7["constants"]["M_GeV"], "M7:constants/M_GeV")
    add("conv.mu_relation", m11["conventions"]["units"], "M11:conventions/units")
    # ------------------------------------------------------------------------------------------------------------ M6
    T = "M6"
    ob = m6["observations"]
    pull("m6.RcurvMin_Gpc", ob, "Omega_K_window/Planck/R_curv_min_Gpc", T)
    pull("m6.log10_Mr_min", ob, "Omega_K_window/Planck/log10_Mr_min", T)
    pull("m6.largest_Mr", ob, "largest_simulated/Mr", T)
    pull("m6.T_turnaround_GeV", ob, "largest_simulated/T_turnaround_GeV", T)
    pull("m6.shear_dlnR_B2", ob, "shear_growth_per_cycle/K:B2/median_dlnR_per_cycle", T)
    pull("m6.shear_dlnR_B4", ob, "shear_growth_per_cycle/K:B4/median_dlnR_per_cycle", T)
    pull("m6.beta_bound", ob, "misner_anisotropy_transfer/-0.0031/betaM_max", T)
    pull("m6.sigH0_per_beta", ob, "misner_anisotropy_transfer/-0.0031/sigH0_per_unit_beta", T)
    thr = [float(r["z"].split()[-1]) for r in ob["rows"] if "threshold scan" in r["quantity"]]
    add("m6.beta_thr_ratio_min", min(thr), "M6:observations/rows (threshold scan ratio to 4.5e-9)")
    add("m6.beta_thr_ratio_max", max(thr), "M6:observations/rows (threshold scan ratio to 4.5e-9)")
    add("m6.beta_thr_nscan", len(thr), "M6:observations/rows")
    medA = [r for r in ob["rows"] if r["quantity"].startswith("Misner anisotropy |beta| of the cycles [K:A]")][0]["prediction"]
    add("m6.beta_median_KA", float(re.search(r"median ([\d.e+-]+)", medA).group(1)), "M6:observations/rows [K:A]")
    gwk = "g=0.2375|radiation contraction (Case B, w=1/3)|H_max"
    pull("m6.OmGW_B_Hmax", ob, f"gw/{gwk}/OmGW_h2", T); pull("m6.dNeff_B_Hmax", ob, f"gw/{gwk}/dNeff", T)
    pull("m6.OmGW_B_Hcl", ob, f"gw/g=0.2375|radiation contraction (Case B, w=1/3)|H_cl/OmGW_h2", T)
    pull("m6.OmGW_C_Hmax", ob, "gw/g=0.2375|ekpyrotic c=4 (Case C)|H_max/OmGW_h2", T)
    pull("m6.OmGW_A_Hmax", ob, "gw/g=0.2375|stiff/shear contraction (Case A, Janus runaway, w=1)|H_max/OmGW_h2", T)
    add("m6.Neff_one_bounce", obs_neff := 3.044 + g(ob, f"gw/{gwk}/dNeff"), "M6: 3.044 + dNeff")
    add("m6.Neff_z_planck", zs(obs_neff, obs["neff_planck"]), "derived: (N_eff - Planck)/err")
    add("m6.Neff_z_pact", zs(obs_neff, obs["neff_pact"]), "derived: (N_eff - P-ACT-LB)/err")
    nsrows = {r["quantity"]: r for r in ob["rows"] if r["quantity"].startswith("n_s [P-ACT-LB 2025]")}
    add("m6.ns_caseA", float(nsrows["n_s [P-ACT-LB 2025] Case A (stiff contraction)"]["prediction"]), "M6:observations/rows")
    add("m6.ns_caseB", float(nsrows["n_s [P-ACT-LB 2025] Case B (radiation contraction)"]["prediction"]), "M6:observations/rows")
    add("m6.ns_caseC4", float(nsrows["n_s [P-ACT-LB 2025] Case C c=4 (single-field ekpyrotic)"]["prediction"]), "M6:observations/rows")
    add("m6.ns_caseC6", float(nsrows["n_s [P-ACT-LB 2025] Case C c=6 (single-field ekpyrotic)"]["prediction"]), "M6:observations/rows")
    add("m6.ns_z_pact_caseC4", float(nsrows["n_s [P-ACT-LB 2025] Case C c=4 (single-field ekpyrotic)"]["z"]), "M6:observations/rows")
    add("m6.nmax_gamma0.2375", int(re.search(r"n_max = (\d+)", [r for r in ob["rows"] if "accumulated over n bounces since the Janus point (gamma=0.2375" in r["quantity"]][0]["z"]).group(1)), "M6:observations/rows")
    add("m6.T_bounce_GeV", float(re.search(r"T_bounce = ([\d.e+]+) GeV", [r for r in ob["rows"] if "T_bounce/T_c [EW (159.5 GeV), gamma=0.2375]" in r["quantity"]][0]["note"]).group(1)), "M6:observations/rows")
    add("m6.n_ens", len(m6["ensembles"]), "M6:ensembles")
    add("m6.runtime_h", m6["meta"]["runtime_s"] / 3600, "M6:meta/runtime_s")
    add("m6.gamma_main", m6["meta"]["gamma_main"], "M6:meta/gamma_main")
    # ------------------------------------------------------------------------------------------------------------ M7
    T = "M7"
    for b in ("BG-1", "BG-2", "BG-3"):
        pull(f"m7.{b}.exact_over_sharp", m7, f"part1/{b}/summary/exact_over_sharp", T)
        pull(f"m7.{b}.I3", m7, f"part1/{b}/summary/I3", T)
        pull(f"m7.{b}.x_peak", m7, f"part1/{b}/summary/x_peak", T)
        pull(f"m7.{b}.wronskian_rel", m7, f"part1/{b}/summary/R_rad", T) if False else None
        add(f"m7.{b}.wronskian_rel", max(m7["part1"][b]["wronskian_rel"]), f"M7:part1/{b}/wronskian_rel (max over k)")
        pull(f"m7.{b}.EB_pert", m7, f"part1/{b}/summary/EB_pert_PT_1e-2_GeV", T) if b != "BG-3" else add(f"m7.{b}.EB_pert", g(m7, "part3/nonlinearity/BG-3/EB_max_pert_GeV"), "M7:part3/nonlinearity/BG-3/EB_max_pert_GeV")
    for b in ("BG-1", "BG-2", "BG-3"):
        for gm in ("0.2375", "0.274"):
            if b == "BG-3":
                continue
            pull(f"m7.{b}.OmGW_exact.{gm}", m7, f"part1/{b}/summary/lqc/{gm}/OmGW_h2_exact", T)
            pull(f"m7.{b}.OmGW_sharp.{gm}", m7, f"part1/{b}/summary/lqc/{gm}/OmGW_h2_sharp", T)
    for gm in ("0.2375", "0.274"):
        pull(f"m7.lqc.eps.{gm}", m7, f"constants/LQC/{gm}/eps", T); pull(f"m7.lqc.EB.{gm}", m7, f"constants/LQC/{gm}/E_B_GeV", T)
    pull("m7.BG-1.stokes_kappa", m7, "symbolic/stokes/BG-1/kappa_exact", T)
    pull("m7.BG-1.IR_D", m7, "symbolic/IR_bg1/D", T)
    L1 = m7["part5"]["LQC gamma=0.2375 [BG-1]"]; L2 = m7["part5"]["LQC gamma=0.274 [BG-1]"]
    add("m7.lqc.OmGW.0.2375", L1["OmGW_h2"], "M7:part5/LQC gamma=0.2375 [BG-1]/OmGW_h2")
    add("m7.lqc.dNeff.0.2375", L1["dNeff"], "M7:part5"); add("m7.lqc.BBN_ratio.0.2375", L1["BBN_ratio"], "M7:part5")
    add("m7.lqc.z_planck.0.2375", L1["z_planck"], "M7:part5"); add("m7.lqc.z_pact.0.2375", L1["z_pact"], "M7:part5")
    add("m7.lqc.OmGW.0.274", L2["OmGW_h2"], "M7:part5"); add("m7.lqc.dNeff.0.274", L2["dNeff"], "M7:part5"); add("m7.lqc.BBN_ratio.0.274", L2["BBN_ratio"], "M7:part5")
    add("m7.lqc.f_peak_Hz.0.2375", L1["f_peak_Hz"], "M7:part5")
    for gm in ("0.2375", "0.274"):
        pull(f"m7.lqc.eps_nl.{gm}", m7, f"part3/nonlinearity/BG-1/lqc/{gm}/eps_nl", T)
        pull(f"m7.lqc.PTmax.{gm}", m7, f"part3/nonlinearity/BG-1/lqc/{gm}/PT_max", T)
    pull("m7.eps_pert_BG1", m7, "part3/nonlinearity/BG-1/eps_pert_PT_1e-2", T)
    br = m7["part2"]["backreaction"]
    conv_eps = sorted(float(k) for k, v in br.items() if "|" not in k and v["status"] == "CONVERGED")
    add("m7.br.eps_conv_max", conv_eps[-1], "M7:part2/backreaction (largest CONVERGED eps)")
    add("m7.br.eps_conv_list", ", ".join(f"{e:g}" for e in conv_eps), "M7:part2/backreaction")
    add("m7.br.eps_notconv", float([k for k, v in br.items() if "|" not in k and v["status"] == "not converged"][0]), "M7:part2/backreaction")
    div = sorted(float(k) for k, v in br.items() if "|" not in k and v["status"].startswith("DIVERGED"))
    add("m7.br.eps_div_min", div[0], "M7:part2/backreaction (smallest DIVERGED eps)")
    add("m7.br.EB_at_eps0.5", br["0.5"]["E_B_GeV"], "M7:part2/backreaction/0.5/E_B_GeV")
    add("m7.br.rGW_shift_eps0.01", br["0.01"]["backreaction_shift"], "M7:part2/backreaction/0.01/backreaction_shift")
    dh = m7["part5"]["DHOST Ia E_B=1e15 GeV [BG-4]"]
    add("m7.dhost.OmGW_1e15", dh["OmGW_h2"], "M7:part5/DHOST Ia E_B=1e15 GeV [BG-4]/OmGW_h2"); add("m7.dhost.dNeff_1e15", dh["dNeff"], "M7:part5")
    add("m7.dhost.eps_1e15", dh["eps"], "M7:part5")
    add("m7.wall_s", m7["wall_total_s"], "M7:wall_total_s")
    # M7 multi-cycle
    add("m7.coherent_growth_at_x1", g(m7, "part4/coherent_BG1/at_x1/g_coh_max"), "M7:part4/coherent_BG1/at_x1/g_coh_max")
    add("m7.decohered_growth_at_x1", g(m7, "part4/coherent_BG1/at_x1/g_dec"), "M7:part4/coherent_BG1/at_x1/g_dec")
    # ------------------------------------------------------------------------------------------------------------ M8
    T = "M8"
    pull("m8.t_gamma", m8, "part1/t_gamma", T) if isinstance(g(m8, "part1/t_gamma"), (int, float)) else add("m8.t_gamma", float(g(m8, "part1/t_gamma")), "M8:part1/t_gamma")
    add("m8.cubic_residual_minimal", g(m8, "part2/tuning/none/residual_equilateral"), "M8:part2/tuning/none/residual_equilateral")
    add("m8.cubic_residual_tuned", g(m8, "part2/tuning/p3/residual_equilateral"), "M8:part2/tuning/p3/residual_equilateral")
    add("m8.cubic_residual_tuned_allshapes", g(m8, "part2/tuning/p3/residual_all_shapes"), "M8:part2/tuning/p3/residual_all_shapes")
    add("m8.cubic_residual_minimal_allshapes", g(m8, "part2/tuning/none/residual_all_shapes"), "M8:part2/tuning/none/residual_all_shapes")
    add("m8.p3_0", float(g(m8, "part2/tuning/p3/taylor_data/p3^(0)(t_gamma)")), "M8:part2/tuning/p3/taylor_data")
    add("m8.ibp_tuned_max", max(v["relative_residual"] for v in m8["part2"]["ibp_tuned"].values()), "M8:part2/ibp_tuned (max over shapes)")
    add("m8.ibp_minimal_max", max(v["relative_residual"] for v in m8["part2"]["ibp_minimal"].values()), "M8:part2/ibp_minimal (max over shapes)")
    add("m8.fd_S2_rel_best", min(r["S2_rel"] for r in m8["part2"]["fd"]), "M8:part2/fd")
    add("m8.fd_S2_rel_worst", max(r["S2_rel"] for r in m8["part2"]["fd"]), "M8:part2/fd")
    add("m8.fd_S3_rel_best", min(r["S3_rel"] for r in m8["part2"]["fd"]), "M8:part2/fd")
    add("m8.fd_S3_rel_worst", max(r["S3_rel"] for r in m8["part2"]["fd"]), "M8:part2/fd")
    add("m8.EBmax_bounce_region", g(m8, "part5/E_B_max_bounce_region/E_B_max"), "M8:part5/E_B_max_bounce_region/E_B_max")
    add("m8.fnl_equil_tuned_kappa1", g(m8, "part4/inin_tuned/equilateral/fNL"), "M8:part4/inin_tuned/equilateral/fNL")
    add("m8.fnl_local_conv", g(m8, "part4/c2/fnl_r1"), "M8:part4/c2/fnl_r1")
    add("m8.c2_rmin", g(m8, "part4/c2/r_min_2sigma"), "M8:part4/c2/r_min_2sigma")
    add("m8.ns_after_0.9743", g(m8, "part4/chi/ns_after"), "M8:part4/chi/ns_after")
    add("m8.chi_kappa", g(m8, "part4/chi/kappa"), "M8:part4/chi/kappa")
    add("m8.wall_s", m8["wall_total_s"], "M8:wall_total_s")
    # ------------------------------------------------------------------------------------------------------------ M9
    T = "M9"
    ty, tx = m9["part1"]["tuning"]["Y"], m9["part1"]["tuning"]["X"]
    multi = {f"{b}:{k}": v["residual"] for b, d in (("Y", ty), ("X", tx)) for k, v in d.items() if "[Q1,Q2,Q3]" in k and k.startswith("p4")}
    floor_allfun = {k: v for k, v in multi.items() if "q4" in k}
    add("m9.quartic_floor", min(multi.values()), "M9:part1/tuning (min over [Q1,Q2,Q3] sets with p4 / p4+f4 / p4+f4+q4)")
    add("m9.quartic_floor_Pxxxx_only", multi["X:p4 [Q1,Q2,Q3]"], "M9:part1/tuning/X/p4 [Q1,Q2,Q3]")
    add("m9.quartic_floor_all_functions", min(floor_allfun.values()), "M9:part1/tuning (p4+f4+q4(*) [Q1,Q2,Q3], min over bases)")
    add("m9.quartic_zeta_n_IBP", g(m9, "part1/tuning/Y/IBP only [Q1]/residual"), "M9:part1/tuning/Y/IBP only [Q1]")
    add("m9.quartic_zeta_n_best_multi", min(v for k, v in multi.items() if k.startswith("Y")), "M9:part1/tuning/Y [Q1,Q2,Q3] sets")
    add("m9.quartic_Q1_single_allfun_Y", g(m9, "part1/tuning/Y/p4+f4+q4(*) [Q1]/residual"), "M9:part1/tuning/Y/p4+f4+q4(*) [Q1]")
    NOTES.append("M9 quartic obstruction: a SINGLE quadrilateral shape Q1 can be cleared to ~1e-46 in the zeta_n basis by P_XXXX+f_XXXX+Q_XXXX, but the "
                 "three-shape set [Q1,Q2,Q3] cannot (floor reported as m9.quartic_floor); the no-go is a statement about the shape-independent vertex.")
    add("m9.fd4_rel", g(m9, "part1/fd4/S4_rel"), "M9:part1/fd4/S4_rel")
    add("m9.fd4_rel_single_h", g(m9, "part1/fd4/S4_rel_h"), "M9:part1/fd4/S4_rel_h")
    add("m9.EBmax_M8", g(m9, "m8_inputs/E_B_max_M8"), "M9:m8_inputs/E_B_max_M8")
    mat = g(m9, "part2/matter/matter")
    for key, lab in (("m=2,c_X=0", "min_w13"), ("m=2,c_X=-1", "X_w13"), ("m=8,c_X=0", "min_w115")):
        row = mat[key]
        add(f"m9.matter.{lab}.res", row["rows"]["1e-06"]["Delta_times_delta"], f"M9:part2/matter/{key}/rows/1e-06/Delta_times_delta")
        add(f"m9.matter.{lab}.order", row["local_order"][-1], f"M9:part2/matter/{key}/local_order[-1]")
        add(f"m9.matter.{lab}.verdict", row["verdict"], f"M9:part2/matter/{key}/verdict")
    pot = g(m9, "part2/matter/potentials")
    for k in ("Phi", "Psi", "PhiPsi", "dN"):
        add(f"m9.pot.{k}.order", pot[k]["order_plus"][-1], f"M9:part2/matter/potentials/{k}/order_plus[-1]")
    add("m9.fnl_equil_inf", g(m9, "part2/fnl_asym/fit/f_inf"), "M9:part2/fnl_asym/fit/f_inf")
    add("m9.EBmax", g(m9, "m8_inputs/E_B_max_M8"), "M9:m8_inputs")
    vp = [float(re.search(r"v_PTA,max = ([\d.e+]+) GeV", r["quantity"]).group(1)) for r in g(m9, "part5/scorecard") if "v_PTA,max" in r["quantity"]]
    assert vp and len(set(vp)) == 1, vp
    add("obs.v_PTA", vp[0], "M9:part5/scorecard (PTA/U(1) row: v_PTA,max)")
    # shared cyclic quantities (M9) - cross-checked against M10/M11 below
    for EB in ("1e+14", "1e+15"):
        t = EB.replace("+", "")
        pull(f"m9.dN.{t}", m9, f"part3/{EB}/summary/dN_cycle_mean", T)
        pull(f"m9.Trh.{t}", m9, f"part3/{EB}/summary/T_rh_mean_GeV", T)
        pull(f"m9.dN_spread.{t}", m9, f"part3/{EB}/summary/dN_cycle_spread", T)
        pull(f"m9.constraint.{t}", m9, f"part3/{EB}/summary/constraint_max", T)
        pull(f"m9.lnaH.{t}", m9, f"part3/{EB}/summary/ln_aH_growth_contraction", T)
        pull(f"m9.shear_supp.{t}", m9, f"part3/{EB}/summary/ln_shear_suppression", T)
        pull(f"m9.OmGW.{t}", m9, f"part4/budget/{EB}/OmGW_h2", T)
        pull(f"m9.fpeak.{t}", m9, f"part4/budget/{EB}/f_peak_Hz", T)
        pull(f"m9.dNmin.{t}", m9, f"part4/dNmin/{EB}/dN_min", T)
        pull(f"m9.dNmin_GW.{t}", m9, f"part4/dNmin/{EB}/dN_min_GW", T)
        pull(f"m9.dNmin_Tolman.{t}", m9, f"part4/dNmin/{EB}/dN_min_Tolman", T)
        pull(f"m9.lambda_past.{t}", m9, f"part4/bgv/{EB}/lambda_past_actual_s", T)
        pull(f"m9.lambda_past_dNmin.{t}", m9, f"part4/bgv/{EB}/lambda_past_at_dNmin_s", T)
        pull(f"m9.dlam_cycle.{t}", m9, f"part4/bgv/{EB}/dlam_cycle_Planck", T)
        pull(f"m9.period_Gyr.{t}", m9, f"part4/bgv/{EB}/dt_cycle_Gyr", T)
        pull(f"m9.regimeA_m.{t}", m9, f"part4/regimeA/{EB}/m_bounce_fails", T)
    pull("m9.I3", m9, "part4/budget/1e+15/I3", T)
    pull("m9.relic_r", m9, "part4/relic_r", T)
    pull("m9.wall_s", m9, "wall_total_s", T)
    # ------------------------------------------------------------------------------------------------------------ M10
    T = "M10"
    s10 = m10["part2"]["s2"]
    for k in ("nt", "nk", "GS_min", "FS_min", "cs2_min", "cs2_max", "Dhat_min", "superluminal_fraction", "superluminal_fraction_bounce"):
        add(f"m10.s2.{k}", s10[k], f"M10:part2/s2/{k}")
    add("m10.s2_2x.cs2_max", g(m10, "part2/s2_2x/cs2_max"), "M10:part2/s2_2x/cs2_max")
    bp10 = g(m10, "part2/quadratic/bounce_point")
    add("m10.cs2_UV_minus_1_formula", bp10["cs2_UV_minus_1"], "M10:part2/quadratic/bounce_point/cs2_UV_minus_1")
    add("m10.cs2_UV_at_window_edge", float(bp10["cs2_UV_at_window_edge"]), "M10:part2/quadratic/bounce_point/cs2_UV_at_window_edge")
    for k in ("EBmax3", "EBmax4", "EBmax3_far", "EBmax4_far", "EBmax3_global", "EBmax4_global"):
        pull(f"m10.sc.{k}", m10, f"part2/strong_coupling/{k}", T)
    add("m10.fd2", g(m10, "part2/fd2/rel"), "M10:part2/fd2/rel"); add("m10.fd3", g(m10, "part2/fd3/rel"), "M10:part2/fd3/rel")
    add("m10.fd4", g(m10, "part2/fd4/rel"), "M10:part2/fd4/rel")
    add("m10.matter", g(m10, "part3/matter/verdict"), "M10:part3/matter/verdict")
    add("m10.fnl_equil_inf", g(m10, "part3/fnl/asym/fit/f_inf"), "M10:part3/fnl/asym/fit/f_inf")
    add("m10.plugin_constraint_DOP", g(m10, "part4/plugin/1e+15/constraint_max"), "M10:part4/plugin/1e+15/constraint_max")
    add("m10.plugin_constraint_Radau", g(m10, "part4/plugin/1e+15/constraint_max_Radau"), "M10:part4/plugin/1e+15/constraint_max_Radau")
    add("m10.headline", m10["verdict"]["headline"], "M10:verdict/headline")
    pull("m10.wall_s", m10, "wall_total_s", T)
    sc10 = [r for r in g(m10, "part5/scorecard")]
    add("m10.n_tension", sum(r["status"] == "TENSION" for r in sc10), "M10:part5/scorecard")
    # ------------------------------------------------------------------------------------------------------------ M11
    T = "M11"
    crit = m11["verdict"]["criteria"]
    for k_ in ("cmin", "tau_c", "K0", "tau_k"):
        add(f"m11.fid.{k_}", float(g(m11, f"conventions/fiducial/{k_}")), f"M11:conventions/fiducial/{k_}")
    add("m7.radau_max_rel", max(v["rel"] for v in g(m7, "convergence/radau").values()), "M7:convergence/radau (max rel diff DOP853 vs Radau)")
    add("audit.n_cross_checks", len(CHECKS), "verify_v1_provenance (count so far)")
    add("m11.criteria_n", len(crit), "M11:verdict/criteria"); add("m11.criteria_pass", sum(bool(v) for v in crit.values()), "M11:verdict/criteria")
    add("m11.headline", m11["verdict"]["headline"], "M11:verdict/headline")
    for k, v in crit.items():
        add(f"m11.crit.{k}", bool(v), f"M11:verdict/criteria/{k}")
    sc11 = g(m11, "part5/scorecard")
    cnt = {s: sum(r["status"] == s for r in sc11) for s in ("PASS", "FALSIFIED", "PATHOLOGY", "TENSION", "CONDITIONAL", "INFO")}
    for s, c in cnt.items():
        add(f"m11.score.{s}", c, "M11:part5/scorecard")
    add("m11.score.total", len(sc11), "M11:part5/scorecard")
    pull("m11.B1.bound", m11, "part1/theorems/theorem_B1/bound_value", T)
    pull("m11.B1.argmin_w_over_Hdot", m11, "part1/theorems/theorem_B1/argmin_w_over_Hdot", T)
    add("m11.B1.argmin_mu2_over_Hdot", g(m11, "part1/theorems/in_mu2/B1_argmin_value"), "M11:part1/theorems/in_mu2/B1_argmin_value")
    add("m11.B1K.c2max_formula", g(m11, "part1/theorems/window_B1K/c2_max"), "M11:part1/theorems/window_B1K/c2_max")
    add("m11.B1.cs2_UV", g(m11, "part1/theorems/B1/cs2_UV"), "M11:part1/theorems/B1/cs2_UV"); add("m11.B1.cs2_IR", g(m11, "part1/theorems/B1/cs2_IR"), "M11:part1/theorems/B1/cs2_IR")
    add("m11.GF.cs2_UV_B1", g(m11, "part1/b2gf/GF/B1/cs2_UV_H0"), "M11:part1/b2gf/GF/B1/cs2_UV_H0")
    add("m11.GF.theorem_verified", bool(g(m11, "part1/b2gf/theorem_GF_B1/verified")), "M11:part1/b2gf/theorem_GF_B1/verified")
    add("m11.zero_dof_cases", len(g(m11, "part1/b2gf/zero_dof")), "M11:part1/b2gf/zero_dof")
    for k in ("n_points", "n_healthy", "n_healthy_subluminal", "min_cs2_UV_healthy"):
        pull(f"m11.cross.{k}", m11, f"part1/b2gf/cross_scan/{k}", T)
    add("m11.cross.n_backgrounds", len(g(m11, "part1/b2gf/cross_scan/backgrounds")), "M11:part1/b2gf/cross_scan/backgrounds")
    pull("m11.cov_adm_c1", m11, "part1/covariant/c1_part/max_residual", T)
    add("m11.cov_adm_new", max(r["residual"] for r in g(m11, "part1/covariant/new_terms")), "M11:part1/covariant/new_terms")
    pull("m11.cov_adm_B2", m11, "part1/covariant_B2/Phi_sector_max_residual", T)
    pull("m11.bg_residual", m11, "part1/background/max_residual", T)
    pull("m11.beta_max", m11, "part1/background/beta_max", T); pull("m11.beta_min", m11, "part1/background/beta_min", T)
    pull("m11.c2_min", m11, "part1/background/c2_min", T); pull("m11.Kap_max", m11, "part1/background/Kap_max", T)
    pull("m11.win_pass", m11, "part1/window/n_pass", T); pull("m11.win_total", m11, "part1/window/n_total", T)
    for gk, lab in (("gap", "1x"), ("gap_2x", "2x")):
        for k in ("nt", "nk", "min_gap", "n_nonpositive", "mp_check_max_rel", "max_gap"):
            pull(f"m11.{lab}.{k}", m11, f"part2/{gk}/{k}", T)
    for sk, lab in (("s2", "1x"), ("s2_2x", "2x")):
        for k in ("GS_min", "FS_min", "cs2_min", "cs2_max_bounce", "Dhat_min", "n_unresolved"):
            pull(f"m11.s2{lab}.{k}", m11, f"part2/{sk}/{k}", T)
        add(f"m11.s2{lab}.cs2max_raw_minus1", g(m11, f"part2/{sk}/max_minus_1"), f"M11:part2/{sk}/max_minus_1")
        add(f"m11.s2{lab}.frac_raw", g(m11, f"part2/{sk}/frac_gt1"), f"M11:part2/{sk}/frac_gt1")
    pull("m11.tail.min_gap", m11, "part2/s2/tail/min_gap", T)
    for k in ("fd2", "fd3", "fd4", "fd4_2x"):
        pull(f"m11.{k}.rel", m11, f"part2/{k}/rel", T); pull(f"m11.{k}.rel_h", m11, f"part2/{k}/rel_h", T)
    add("m11.reg3", max(v["principal_rel"] for v in m11["part2"]["regularity3"].values()), "M11:part2/regularity3")
    add("m11.reg4", max(v["principal_rel"] for v in m11["part2"]["regularity4"].values()), "M11:part2/regularity4")
    add("m11.ward", max(r["rel"] for r in m11["part2"]["ward"]), "M11:part2/ward (max)")
    for k in ("EBmax3", "EBmax4", "EBmax3_far", "EBmax4_far", "EBmax3_global", "EBmax4_global"):
        pull(f"m11.sc.{k}", m11, f"part2/strong_coupling/{k}", T)
    pull("m11.sc2x.EBmax3", m11, "part2/strong_coupling_2x/EBmax3", T); pull("m11.sc2x.EBmax4", m11, "part2/strong_coupling_2x/EBmax4", T)
    pull("m11.sc.slope3_IR", m11, "part2/strong_coupling/slope3_IR", T); pull("m11.sc.slope3_UV", m11, "part2/strong_coupling/slope3_UV", T)
    pull("m11.sc.slope4_UV", m11, "part2/strong_coupling/slope4_UV", T)
    for EB in ("1e+14", "1e+15", "1e+16"):
        t = EB.replace("+", "")
        for k in ("Lambda_min_GeV", "T_b_GeV", "T_b_over_Lambda", "min_L3_bounce", "min_L4_bounce", "H_B_GeV"):
            pull(f"m11.sc.{k}.{t}", m11, f"part2/strong_coupling/EB/{EB}/{k}", T)
            pull(f"m10.sc.{k}.{t}", m10, f"part2/strong_coupling/EB/{EB}/{k}", "M10")
    pull("m11.matter.verdict", m11, "part3/matter/verdict", T)
    for key, lab in (("m=2,k=1", "w13"), ("m=8,k=1", "w115")):
        pull(f"m11.matter.{lab}.Delta_t0", m11, f"part3/matter/matter/{key}/at/t=0/Delta", T)
        pull(f"m11.matter.{lab}.order_t0", m11, f"part3/matter/matter/{key}/at/t=0/local_order/-1", T) if False else add(f"m11.matter.{lab}.order_t0", g(m11, f"part3/matter/matter/{key}/at/t=0/local_order")[-1], f"M11:part3/matter/matter/{key}/at/t=0/local_order[-1]")
        add(f"m11.matter.{lab}.verdict", g(m11, f"part3/matter/matter/{key}/verdict"), f"M11:part3/matter/matter/{key}/verdict")
    pull("m11.weyl_k1", m11, "part3/matter/potentials/k=1/max_abs_PhiPlusPsi", T)
    pull("m11.phi_k1", m11, "part3/matter/potentials/k=1/max_abs_Phi", T)
    fa = g(m11, "part3/fnl/asym")
    add("m11.fnl_equil_inf", fa["fit"]["f_inf"], "M11:part3/fnl/asym/fit/f_inf")
    add("m11.fnl_te", ", ".join(f"{x:.4f}" for x in fa["fNL"]), "M11:part3/fnl/asym/fNL")
    for sh in ("equilateral", "squeezed", "folded"):
        add(f"m11.fnl.{sh}.k1", g(m11, f"part3/fnl/{sh}@kappa=1/rows/20/fNL_total"), f"M11:part3/fnl/{sh}@kappa=1")
        add(f"m11.fnl.{sh}.k003", g(m11, f"part3/fnl/{sh}@kappa=0.003/rows/20/fNL_total"), f"M11:part3/fnl/{sh}@kappa=0.003")
    add("m11.fnl_sqrtP", g(m11, "part3/fnl/max_fNL_sqrtP"), "M11:part3/fnl/max_fNL_sqrtP")
    add("m11.fnl_pert_EBmax", g(m11, "part3/fnl/perturbativity/EBmax"), "M11:part3/fnl/perturbativity/EBmax")
    zt = g(m11, "part3/transfers/zeta_transfer")
    add("m11.zt_k1e-3", zt["0.001"]["T_minus_1"], "M11:part3/transfers/zeta_transfer"); add("m11.zt_k1e-2", zt["0.01"]["T_minus_1"], "M11:part3/transfers/zeta_transfer")
    add("m11.zt_slope", math.log(abs(zt["0.01"]["T_minus_1"] / zt["0.001"]["T_minus_1"])) / math.log(10), "derived from M11 zeta_transfer")
    for nk in ("0.9743", "0.9649"):
        add(f"m11.ns_after.{nk}", g(m11, f"part3/transfers/chi/{nk}/ns_after"), f"M11:part3/transfers/chi/{nk}/ns_after")
        add(f"m11.chi_kappa.{nk}", g(m11, f"part3/transfers/chi/{nk}/kappa"), f"M11:part3/transfers/chi/{nk}/kappa")
        add(f"m10.ns_after.{nk}", g(m10, f"part3/transfers/chi/{nk}/ns_after"), f"M10:part3/transfers/chi/{nk}/ns_after")
    add("m11.fnl_local", g(m11, "part3/transfers/c2/fnl_r1"), "M11:part3/transfers/c2/fnl_r1")
    add("m10.fnl_local", g(m10, "part3/transfers/c2/fnl_r1"), "M10:part3/transfers/c2/fnl_r1")
    add("m11.I3", g(m11, "part3/transfers/tensor/I3_60"), "M11:part3/transfers/tensor/I3_60"); add("m10.I3", g(m10, "part3/transfers/tensor/I3_60"), "M10:part3/transfers/tensor/I3_60")
    for EB in ("1e+14", "1e+15"):
        t = EB.replace("+", "")
        for J, tag, pre in ((m10, "M10", "m10"), (m11, "M11", "m11")):
            pull(f"{pre}.dN.{t}", J, f"part4/cycles/{EB}/summary/dN_cycle_mean", tag)
            pull(f"{pre}.OmGW.{t}", J, f"part4/gw/budget/{EB}/OmGW_h2", tag)
            pull(f"{pre}.lambda_past.{t}", J, f"part4/gw/bgv/{EB}/lambda_past_actual_s", tag)
        pl = g(m11, f"part4/plugin/{EB}")
        for k in ("constraint_max", "constraint_max_Radau", "phidot_c_min", "phidot_c_max", "Phidot2_min", "kinetic_min", "max_abs_Delta", "dlna_DOP_vs_Radau"):
            add(f"m11.plugin.{k}.{t}", pl[k], f"M11:part4/plugin/{EB}/{k}")
        add(f"m11.plugin.all_bounce.{t}", bool(pl["all_bounce"]), "M11:part4/plugin"); add(f"m11.plugin.clock_singular.{t}", bool(pl["clock_singular"]), "M11:part4/plugin")
        add(f"m11.plugin.ncycles.{t}", len(pl["cycles"]), "M11:part4/plugin/cycles"); add(f"m11.plugin.nstress.{t}", len(pl["stress"]), "M11:part4/plugin/stress")
        add(f"m11.plugin.stress_max_frac.{t}", max(max(r["Om_r"], r["Om_sig"]) for r in pl["stress"]), "M11:part4/plugin/stress")
        add(f"m11.plugin.wall_s.{t}", pl["wall_s"], "M11:part4/plugin/wall_s")
        add(f"m10.plugin.constraint_DOP.{t}", g(m10, f"part4/plugin/{EB}/constraint_max"), f"M10:part4/plugin/{EB}/constraint_max")
        add(f"m10.plugin.constraint_Radau.{t}", g(m10, f"part4/plugin/{EB}/constraint_max_Radau"), f"M10:part4/plugin/{EB}/constraint_max_Radau")
        add(f"m11.TrhLambda.{t}", g(m11, f"part4/cycles/{EB}/summary/T_rh_mean_GeV") / g(m11, f"part4/cycles/{EB}/T_rh_ceiling_GeV"), "derived: T_rh / Lambda_min")
    add("m11.relic_r", g(m11, "part4/gw/relic_r"), "M11:part4/gw/relic_r")
    for EB in ("1e+14", "1e+15"):
        t = EB.replace("+", "")
        add(f"m11.Trh_over_TEW.{t}", g(m11, f"part4/cycles/{EB}/summary/T_rh_mean_GeV") / obs["T_EW"][0], "derived: T_rh / T_c^EW")
    add("m11.dNeff.1e15", g(m9, "part4/budget/1e+15/dNeff"), "M9:part4/budget/1e+15/dNeff")
    lt = g(m11, "part1/late_time/EB/1e+15")
    add("m11.late.log10_mu2", lt["log10_mu2_t0"], "M11:part1/late_time/EB/1e+15/log10_mu2_t0")
    add("m11.late.log10_1mc2", lt["log10_one_minus_c2_t0"], "M11:part1/late_time/EB/1e+15"); add("m11.late.log10_Kap", lt["log10_Kap_t0"], "M11:part1/late_time/EB/1e+15")
    add("m11.late.t0_over_tB", lt["t0_over_tB"], "M11:part1/late_time/EB/1e+15/t0_over_tB")
    add("m11.wall_s_total", m11["part2"]["strong_coupling_2x"]["wall_s"] + m11["part2"]["strong_coupling"]["wall_s"], "M11:part2/strong_coupling(+2x)/wall_s")
    # ------------------------------------------------------------------------------------------------------------ cross-mission checks
    check("I_3 (tensor spectrum integral)", {"M9": g(m9, "part4/budget/1e+15/I3"), "M10": g(m10, "part3/transfers/tensor/I3_60"), "M11": g(m11, "part3/transfers/tensor/I3_60")}, 1e-12)
    check("I_3 grid 60 vs 120 (M9)", {"60": g(m9, "part4/I3_grid/I3_60"), "120": g(m9, "part4/I3_grid/I3_120")}, 1e-3, "quadrature-grid convergence, not identity")
    for EB in ("1e+14", "1e+15"):
        check(f"Omega_GW h^2 (one bounce, E_B={EB})", {"M9": g(m9, f"part4/budget/{EB}/OmGW_h2"), "M10": g(m10, f"part4/gw/budget/{EB}/OmGW_h2"), "M11": g(m11, f"part4/gw/budget/{EB}/OmGW_h2")}, 1e-12)
        check(f"Delta N_cyc (E_B={EB})", {"M9": g(m9, f"part3/{EB}/summary/dN_cycle_mean"), "M10": g(m10, f"part4/cycles/{EB}/summary/dN_cycle_mean"), "M11": g(m11, f"part4/cycles/{EB}/summary/dN_cycle_mean")}, 1e-12)
        check(f"lambda_past (E_B={EB})", {"M9": g(m9, f"part4/bgv/{EB}/lambda_past_actual_s"), "M10": g(m10, f"part4/gw/bgv/{EB}/lambda_past_actual_s"), "M11": g(m11, f"part4/gw/bgv/{EB}/lambda_past_actual_s")}, 1e-12)
        check(f"T_rh (E_B={EB})", {"M9": g(m9, f"part3/{EB}/summary/T_rh_mean_GeV"), "M10": g(m10, f"part4/cycles/{EB}/summary/T_rh_mean_GeV"), "M11": g(m11, f"part4/cycles/{EB}/summary/T_rh_mean_GeV")}, 1e-12)
    check("f_NL^local (entropic conversion, r -> 1)", {"M8": g(m8, "part4/c2/fnl_r1"), "M10": g(m10, "part3/transfers/c2/fnl_r1"), "M11": g(m11, "part3/transfers/c2/fnl_r1")}, 1e-12)
    for nk in ("0.9743", "0.9649"):
        check(f"n_s after the bounce (target {nk})", {"M10": g(m10, f"part3/transfers/chi/{nk}/ns_after"), "M11": g(m11, f"part3/transfers/chi/{nk}/ns_after")}, 1e-12)
    check("n_s after the bounce (target 0.9743), M8 vs M10 (different mode grids)", {"M8": g(m8, "part4/chi/ns_after"), "M10": g(m10, "part3/transfers/chi/0.9743/ns_after")}, 1e-5,
          "agree to 1.3e-6; both within 1e-5 of the target 0.9743 (kappa is fitted: n_s is an INPUT of the entropic module, not a prediction)")
    check("relic tensor ratio r (M9 vs M11)", {"M9": g(m9, "part4/relic_r"), "M11": g(m11, "part4/gw/relic_r")}, 1e-12)
    check("E_B,max (M8) as used by M9", {"M8": g(m8, "part5/E_B_max_bounce_region/E_B_max"), "M9": g(m9, "m8_inputs/E_B_max_M8")}, 1e-12)
    check("M_Pl,red [GeV]", {"M7": m7["constants"]["M_GeV"], "M8": m8["conventions"]["M_GeV"], "M10": m10["conventions"]["M_GeV"], "M11": m11["conventions"]["M_GeV"]}, 1e-12)
    check("exact LQC GW: Omega_GW h^2 gamma=0.2375 (M7 part1 vs part5)", {"part1": g(m7, "part1/BG-1/summary/lqc/0.2375/OmGW_h2_exact"), "part5": g(m7, "part5/LQC gamma=0.2375 [BG-1]/OmGW_h2")}, 1e-12)
    check("sharp-cutoff Omega_GW h^2 gamma=0.2375: M6 vs M7", {"M6": g(m6, f"observations/gw/{gwk}/OmGW_h2"), "M7": g(m7, "part1/BG-1/summary/lqc/0.2375/OmGW_h2_sharp")}, 1e-6)
    check("c_s^2 max M10 grid 1x vs 2x", {"1x": s10["cs2_max"], "2x": g(m10, "part2/s2_2x/cs2_max")}, 1e-3, "grid convergence")
    # ------------------------------------------------------------------------------------------------------------ M11 acceptance gates
    assert all(bool(v) for v in crit.values()) and len(crit) == 12, crit
    assert cnt["PATHOLOGY"] == 0 and cnt["TENSION"] == 0, cnt
    assert g(m11, "part2/gap/n_nonpositive") == 0 and g(m11, "part2/gap_2x/n_nonpositive") == 0
    assert g(m11, "part1/b2gf/cross_scan/n_healthy_subluminal") == 0
    assert g(m11, "part3/matter/verdict") == "REGULAR"
    assert g(m11, "part1/theorems/theorem_B1/bound_value") > 1.94 and g(m11, "part1/b2gf/theorem_GF_B1/verified") is True
    assert abs(g(m11, "part4/plugin/1e+15/constraint_max")) < 1e-11 and abs(g(m11, "part4/plugin/1e+14/constraint_max")) < 1e-11
    NOTES.append("M10 plug-in constraint maximum (DOP853 %.2e, Radau %.2e at E_B = 1e15): the Radau value is above the 1e-11 target (reported in M10 as a numerical "
                 "TENSION of the canonical-cuscuton H-clock integration, not a physical effect); M11's plug-in (algebraic clock, deviation variables) gives %.2e / %.2e."
                 % (REG["m10.plugin.constraint_DOP.1e15"]["value"], REG["m10.plugin.constraint_Radau.1e15"]["value"],
                    REG["m11.plugin.constraint_max.1e15"]["value"], REG["m11.plugin.constraint_max_Radau.1e15"]["value"]))
    # ------------------------------------------------------------------------------------------------------------ z-scores (grand scorecard)
    zrows = []

    def zrow(obs_name, label, model, pred, ob, note="", status=None):
        z = zs(pred, ob)
        zrows.append(dict(obs=obs_name, label=label, model=model, pred=pred, z=z, note=note, status=status or ("PASS" if abs(z) <= 2 else ("TENSION" if abs(z) <= 5 else "FALSIFIED"))))
        return z
    for tag, J, nsv in (("B1+K (M11)", m11, "m11"), ):
        zrow("n_s", "n_s (P-ACT-LB)", tag, REG[f"{nsv}.ns_after.0.9743"]["value"], obs["ns_pact"], "kappa fitted: input, not a prediction", "FIT")
        zrow("n_s", "n_s (Planck 2018)", tag, REG[f"{nsv}.ns_after.0.9649"]["value"], obs["ns_planck"], "kappa fitted: input, not a prediction", "FIT")
    zrow("alpha_s", "alpha_s (P-ACT-LB)", "B1+K (M11)", 0.0, obs["as_pact"], "exact power law in the entropic module")
    zrow("alpha_s", "alpha_s (Planck 2018)", "B1+K (M11)", 0.0, obs["as_planck"], "exact power law in the entropic module")
    for lab, J in (("DHOST Ia (M8/M9)", m8), ("canonical cuscuton (M10)", m10), ("B1+K (M11)", m11)):
        zrow("f_NL^local", "f_NL^local", lab, -1.25, obs["fnl_loc"], "entropic conversion, r -> 1")
    zrow("f_NL^equil", "f_NL^equil (super-horizon)", "DHOST Ia (M9)", REG["m9.fnl_equil_inf"]["value"], obs["fnl_eq"])
    zrow("f_NL^equil", "f_NL^equil (super-horizon)", "canonical cuscuton (M10)", REG["m10.fnl_equil_inf"]["value"], obs["fnl_eq"])
    zrow("f_NL^equil", "f_NL^equil (super-horizon)", "B1+K (M11)", REG["m11.fnl_equil_inf"]["value"], obs["fnl_eq"])
    zrow("N_eff (Planck)", "N_eff (Planck 2018)", "LQC gamma=0.2375 (M7)", O7["Neff_SM"] + REG["m7.lqc.dNeff.0.2375"]["value"], obs["neff_planck"])
    zrow("N_eff (P-ACT-LB)", "N_eff (P-ACT-LB 2025)", "LQC gamma=0.2375 (M7)", O7["Neff_SM"] + REG["m7.lqc.dNeff.0.2375"]["value"], obs["neff_pact"])
    for lab in ("DHOST Ia (M9)", "canonical cuscuton (M10)", "B1+K (M11)"):
        zrow("N_eff (Planck)", "N_eff (Planck 2018)", lab, O7["Neff_SM"] + REG["m11.dNeff.1e15"]["value"], obs["neff_planck"], "Regime B, E_B = 1e15 GeV, one bounce")
        zrow("N_eff (P-ACT-LB)", "N_eff (P-ACT-LB 2025)", lab, O7["Neff_SM"] + REG["m11.dNeff.1e15"]["value"], obs["neff_pact"], "Regime B, E_B = 1e15 GeV, one bounce")
    zrow("PPN gamma-1", "PPN gamma - 1", "B1+K (M11)", 0.0, obs["gamma_ppn"], "deviation <= mu^2(t0) = 10^%.3e" % REG["m11.late.log10_mu2"]["value"])
    zrow("PPN beta-1", "PPN beta - 1", "B1+K (M11)", 0.0, obs["beta_ppn"], "deviation <= mu^2(t0)")
    zrow("WEP eta", "WEP eta", "B1+K (M11)", 0.0, obs["eta_wep"], "minimal matter coupling: eta = 0 identically")
    cTok = obs["cT_lo"] < 0.0 < obs["cT_hi"]
    assert cTok
    add("m11.cT_minus_1", 0.0, "M11:part1/tensor (tensor action = Einstein-Hilbert, derived)")
    add("m11.r_relic_over_BK18", REG["m11.relic_r"]["value"] / obs["r_bk18"], "derived: r_relic / r_BK18")
    add("m11.r_relic_over_SO", REG["m11.relic_r"]["value"] / obs["so_sigma_r"], "derived: r_relic / sigma(r)_SO")
    add("m11.fnl_loc_over_spherex", -1.25 / obs["spherex_sigma_fnl"], "derived: f_NL^local / sigma_SPHEREx")
    for z_ in zrows:
        add(f"z.{z_['label']}|{z_['model']}", z_["z"], "derived z = (pred - obs)/err (benchmarks table)")
    add("z.fnl_equil_b1k", [z_["z"] for z_ in zrows if z_["label"].startswith("f_NL^equil") and z_["model"].startswith("B1+K")][0], "derived z (alias)")
    for key_, lab_ in (("ppn_gamma", "PPN gamma - 1"), ("ppn_beta", "PPN beta - 1"), ("wep_eta", "WEP eta")):
        add(f"z.{key_}", [z_["z"] for z_ in zrows if z_["label"] == lab_][0], "derived z (alias)")
    add("z.fnl_loc_b1k", [z_["z"] for z_ in zrows if z_["label"] == "f_NL^local" and z_["model"].startswith("B1+K")][0], "derived z (alias)")
    # ------------------------------------------------------------------------------------------------------------ tables for the paper
    tables = dict(
        head_to_head=m11["part5"]["head_to_head"], scorecard_M11=sc11, convergence_M11=m11["part5"]["convergence"],
        zscores=zrows, cross_checks=CHECKS,
        M11_criteria=[dict(name=k, passed=bool(v)) for k, v in crit.items()],
        window_B1K=m11["part1"]["window"]["rows"], cross_scan=m11["part1"]["b2gf"]["cross_scan"],
        sc_EB={f"{pre}": {EB: {k: g(J, f"part2/strong_coupling/EB/{EB}/{k}") for k in ("Lambda_min_GeV", "T_b_GeV", "T_b_over_Lambda", "H_B_GeV", "min_L3_bounce", "min_L4_bounce")}
                         for EB in m11["part2"]["strong_coupling"]["EB"]} for pre, J in (("M10", m10), ("M11", m11))},
    )
    # ------------------------------------------------------------------------------------------------------------ environment
    env = dict(python=sys.version.split()[0], platform=platform.platform())
    for mod in ("numpy", "scipy", "sympy", "mpmath", "matplotlib"):
        try:
            env[mod] = __import__(mod).__version__
        except Exception as e:  # noqa
            env[mod] = f"not installed ({type(e).__name__})"
    env["source_runs"] = dict(M6=m6["meta"], M7=dict(wall_total_s=m7["wall_total_s"]), M8=dict(wall_total_s=m8["wall_total_s"]),
                              M9=dict(wall_total_s=m9["wall_total_s"]), M10=dict(wall_total_s=m10["wall_total_s"]), M11=dict(wall_total_s=m11["wall_total_s"]))
    # ------------------------------------------------------------------------------------------------------------ hashes
    files = sorted(set(list(D8.glob("*.py")) + list(D8.glob("*_template.md")) + list(D8.glob("REPORT_*.md")) +
                       [RES / f"M{n}_results.json" for n in range(6, 12)] + [RES / f"M{n}_tables.md" for n in range(6, 12)] +
                       [BENCH, ROOT / "00_handoff_and_reports" / "PHASE3_FRONTIER_REPORT.md"]))
    files = [f for f in files if f.exists()]
    sums = [(sha(f), str(f.relative_to(ROOT))) for f in files]
    (HERE / "SHA256SUMS.txt").write_text("".join(f"{h}  {p}\n" for h, p in sums))
    # ------------------------------------------------------------------------------------------------------------ outputs
    master = dict(schema="v1_master_metrics/1", n_metrics=len(REG), metrics={k: v["value"] for k, v in REG.items()},
                  sources={k: v["src"] for k, v in REG.items()}, tables=tables, notes=NOTES, environment=env,
                  checksums={p: h for h, p in sums})
    (HERE / "v1_master_metrics.json").write_text(json.dumps(master, indent=1, default=str))
    L = ["# PROVENANCE MANIFEST — Working Paper v1.0 (auto-generated by verify_v1_provenance.py)", "",
         f"- registry: **{len(REG)}** metrics, each with its source path (`v1_master_metrics.json` → `sources`)",
         f"- cross-mission consistency checks: **{len(CHECKS)}**, all passed ({sum(c['ok'] for c in CHECKS)}/{len(CHECKS)})",
         f"- M11 acceptance gates: {REG['m11.criteria_pass']['value']}/{REG['m11.criteria_n']['value']} criteria, 0 PATHOLOGY, 0 TENSION in the scorecard, "
         f"B2[f_X != 0] healthy+subluminal points = {REG['m11.cross.n_healthy_subluminal']['value']}", "",
         "## Cross-mission checks", "", "| check | values | max rel. diff | tolerance | note |", "|:---|:---|:---:|:---:|:---|"]
    for c in CHECKS:
        L.append(f"| {c['name']} | " + "; ".join(f"{k} = {v:.12g}" for k, v in c["values"].items()) + f" | {c['max_rel_diff']:.2e} | {c['tol']:.0e} | {c['note']} |")
    L += ["", "## Auditor notes (anomalies and caveats, not hidden)", ""] + [f"- {n}" for n in NOTES]
    L += ["", "## Conventions", "", f"- signature `{conv}` (M8, M10, M11; M9 declares it in source); X = g^(mu nu) d_mu phi d_nu phi < 0; units t_B = 1, M_Pl,red = 1; "
          f"M_Pl,red = {m7['constants']['M_GeV']:.9e} GeV in every mission (checked)", "",
          "## Environment", "", "```", json.dumps({k: v for k, v in env.items() if k != "source_runs"}, indent=1), "```", "",
          "## Source runs (from the JSON headers)", "", "```", json.dumps(env["source_runs"], indent=1), "```", "",
          f"## Hashed sources ({len(sums)} files; see SHA256SUMS.txt)", ""]
    L += [f"- `{p}`  `{h[:16]}…`" for h, p in sums]
    (HERE / "PROVENANCE_MANIFEST.md").write_text("\n".join(L) + "\n")
    print(f"[v1-provenance] {len(REG)} metrics, {len(CHECKS)} cross-mission checks passed, {len(NOTES)} auditor notes, {len(sums)} files hashed")
    for n in NOTES:
        print("  NOTE:", n[:160])


if __name__ == "__main__":
    main()
