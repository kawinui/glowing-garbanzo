#!/usr/bin/env python3
"""
verify_v2_provenance.py — Milestone v2.0 (Complete Unified Edition), Module 1: master provenance and cross-phase auditor.

Single source of truth for Working Paper v2.0.  No simulation is run here.  Every registry value is READ from a stored result:
  Steps 1-6 + Phase 2   sources/notebooks_audit_fast.log  (output of `run_all_notebooks_audit.py --fast`, after the P2-D1 fix; it is
                        re-generated and compared value by value by reproduce_v2.py --from-cache)
  Phase 3 (OH-1..OH-11) 07_phase3_frontier_breakthrough/results/*.json if that folder exists, otherwise a systematic regex parse of
                        00_handoff_and_reports/PHASE3_FRONTIER_REPORT.md (the 07_ folder is not part of this pack; never an error)
  P2-D1 correction      08_phase3b_deep_dives/REPORT_OH7_MACROSCOPIC_JANUS.md (before/after table)
  M6..M11               08_phase3b_deep_dives/results/M*_results.json  (the 24 v1.0.1 checks are re-run through the frozen v1 auditor,
                        imported read-only; its outputs go to build/v1_carry/, never into 09_working_paper_v1/)
  M12 (FP-1, FP-2)      10_phase4_first_principles/results/M12_results.json
  observations          OBSERVATIONAL_BENCHMARKS_2026.md
Outputs: v2_master_metrics.json, PROVENANCE_MANIFEST.md, SHA256SUMS.txt.  Any inconsistency raises AssertionError.
Usage: python verify_v2_provenance.py [--nblog PATH]   (PATH: a fresh notebook-audit log to compare with the stored one)
"""
import argparse
import hashlib
import importlib.util
import json
import math
import platform
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True          # importing the frozen v1 modules must not write into 09_working_paper_v1/

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
D8 = ROOT / "08_phase3b_deep_dives"
D10 = ROOT / "10_phase4_first_principles"
V1 = ROOT / "09_working_paper_v1"
BENCH = ROOT / "OBSERVATIONAL_BENCHMARKS_2026.md"
P3REP = ROOT / "00_handoff_and_reports" / "PHASE3_FRONTIER_REPORT.md"
M6REP = D8 / "REPORT_OH7_MACROSCOPIC_JANUS.md"
NBLOG = HERE / "sources" / "notebooks_audit_fast.log"
CARRY = HERE / "build" / "v1_carry"

_spec = importlib.util.spec_from_file_location("verify_v1_provenance", str(V1 / "verify_v1_provenance.py"))
v1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(v1)
REG, CHECKS, NOTES = v1.REG, v1.CHECKS, v1.NOTES
add, pull, check, g, zs = v1.add, v1.pull, v1.check, v1.g, v1.zs
GATES = []                               # named acceptance gates (assert + record)
SRC_MODE = {}


def gate(name, ok, detail=""):
    GATES.append(dict(name=name, ok=bool(ok), detail=str(detail)))
    assert ok, f"gate failed: {name} ({detail})"


def num(s):
    s = s.replace("\u2212", "-").replace("−", "-").replace("**", "").strip()
    return float(s)


def check_round(name, reported, computed, dec, note="", mantissa=False):
    """reported value (rounded in a report to `dec` decimals, of the mantissa if mantissa=True) vs a value computed/parsed elsewhere."""
    if mantissa:
        e = math.floor(math.log10(abs(reported)))
        half = 0.5 * 10.0 ** (e - dec)
    else:
        half = 0.5 * 10.0 ** (-dec)
    tol = half / max(abs(reported), 1e-300) * (1 + 1e-9) + 1e-12
    return check(name, {"reported": reported, "source": computed}, tol, note or f"rounding of the reported value ({dec} decimals)")


# ======================================================================================================== Steps 1-6 + Phase 2 (notebook log)
def parse_nblog(path):
    t = path.read_text()
    R = {}

    def one(key, pat, conv=float, grp=1, flags=0):
        m = re.search(pat, t, flags)
        assert m, f"notebook log: pattern for {key} not found"
        R[key] = conv(m.group(grp)) if conv else m.group(grp)
        return m
    m = one("nb.summary.passed", r"Summary: (\d+)/(\d+) passed, (\d+) failed, (\d+) DeprecationWarnings", int)
    R["nb.summary.total"] = int(m.group(2)); R["nb.summary.failed"] = int(m.group(3)); R["nb.summary.deprecation"] = int(m.group(4))
    R["nb.n_notebooks_pass_lines"] = len(re.findall(r"^\[PASS\]", t, re.M))
    # ---- Step 3 (quantum and geometry roots)
    m = one("nb.s33.dimR4", r"dim\(R_4\) = (\d+) .*all (\d+) First Bianchi identities = 0", int); R["nb.s33.n_bianchi"] = int(m.group(2))
    m = one("nb.s36.lmin_a1", r"B_L1\(a=1\) has lambda_min = (-?\d+) < 0; B_L1\(a=2\) has lambda_min = (-?\d+)", int); R["nb.s36.lmin_a2"] = int(m.group(2))
    one("nb.s36.mds_aspect", r"MDS aspect ratio for L1\(1:2\) = .* = ([\d.]+)")
    m = one("nb.s39.c2PN_exp_over_pi", r"Delta_phi_exp = (\d+)\*pi\*epsilon\*\*2 \+ 4\*epsilon")
    m = re.search(r"Delta_phi_Sch = (\d+)\*pi\*epsilon\*\*2/(\d+) \+ 4\*epsilon", t); assert m
    R["nb.s39.c2PN_GR_num"] = int(m.group(1)); R["nb.s39.c2PN_GR_den"] = int(m.group(2))
    R["nb.s39.c2PN_GR"] = R["nb.s39.c2PN_GR_num"] * math.pi / R["nb.s39.c2PN_GR_den"]
    R["nb.s39.c2PN_exp"] = R["nb.s39.c2PN_exp_over_pi"] * math.pi
    assert re.search(r"=> gamma = 1 UNIQUELY", t), "3.9 gamma = 1 line missing"
    one("nb.s37A.lmg_gap", r"N=80 tunneling gap = \+?([\d.e+-]+)")
    m = one("nb.s37A.R1_larmor", r"Zeeman-only\s*: Larmor=([\d.]+), Dimer=([\d.]+) \| \|diff\|=([\d.]+)"); R["nb.s37A.R1_diff"] = float(m.group(3))
    # ---- Step 4 (soil-root-trunk-branch)
    m = one("nb.s4.kzm_exp", r"Fitted exponent: n_kink ~ tau_Q\^\((-?[\d.]+)\) \(Theory Model A 1D: (-?[\d.]+)"); R["nb.s4.kzm_theory"] = float(m.group(2))
    # ---- Step 5 (cyclic)
    one("nb.s5A.friedmann_res", r"max Friedmann residual = ([\d.e+-]+)")
    m = one("nb.s5A.T5_over_T1", r"T_5/T_1 = ([\d.]+) \(1\.20\^\(8/3\) = ([\d.]+)\)"); R["nb.s5A.T5_over_T1_theory"] = float(m.group(2))
    one("nb.s5B.W1c_Oms", r"Inside Ekpyrotic basin \(Om_s=0\.81.*?Om_s=([\d.e+-]+)")
    m = one("nb.s5B.ns_minus1", r"Entropic scalar .*?n_s - 1 = (-?[\d.]+) \(theory (-?[\d.]+)\)"); R["nb.s5B.ns_minus1_theory"] = float(m.group(2))
    m = one("nb.s5B.nT", r"Primordial tensor .*?n_T\s*= \+?([\d.]+) \(theory \+?([\d.]+)\)"); R["nb.s5B.nT_theory"] = float(m.group(2))
    # ---- Step 6 (predictions and data)
    m = one("nb.s6.db_planck", r"Planck 2018 \(TT,TE,EE\+lowE\+lensing\)\s*\| n_s=[\d.]+\+/-[\d.]+ => delta_b\(c=4\)=([\d.]+)\+/-([\d.]+)"); R["nb.s6.db_planck_err"] = float(m.group(2))
    m = one("nb.s6.db_pact", r"P-ACT-LB 2025\)\s*\| n_s=[\d.]+\+/-[\d.]+ => delta_b\(c=4\)=([\d.]+)\+/-([\d.]+)"); R["nb.s6.db_pact_err"] = float(m.group(2))
    m = one("nb.s6.r_1e15", r"E_B=10\^15 GeV \| .*?r\(0\.05\)=([\d.e+-]+) \| Om_GW h\^2=([\d.e+-]+)"); R["nb.s6.OmGW_1e15"] = float(m.group(2))
    m = one("nb.s6.r_1e18", r"E_B=10\^18 GeV \| .*?r\(0\.05\)=([\d.e+-]+) \| Om_GW h\^2=([\d.e+-]+)"); R["nb.s6.OmGW_1e18"] = float(m.group(2))
    m = one("nb.s6.Hcl_max", r"H_cl/M_Pl <= ([\d.]+) \(H_max/M_Pl <= ([\d.]+)\)"); R["nb.s6.Hmax_max"] = float(m.group(2))
    one("nb.s6.sw_unit_pct", r"max abs rel err = ([\d.]+)%")
    m = one("nb.s6.D2_radbounce", r"^\s+2 \|\s+([\d.]+) \|\s+([\d.]+)\s*$", flags=re.M); R["nb.s6.D2_ircut"] = float(m.group(2))
    m = one("nb.s6.fnl_potential", r"Potential-driven Ekpyrotic \(c=4, f_NL~(-?\d+)\) : ([\d.]+)sigma"); R["nb.s6.fnl_potential_sigma"] = float(m.group(2))
    one("nb.s6.v_planck", r"Planck CMB bound \(G\*mu < 1\.1e-7\)\s*=> post-bounce stable U\(1\) scale v <= ([\d.e+]+) GeV")
    one("nb.s6.v_pta", r"NANOGrav 15-yr PTA bound \(G\*mu < 1\.0e-10\)\s*=> post-bounce stable U\(1\) scale v <= ([\d.e+]+) GeV")
    one("nb.s6.gmu_gut", r"G\*mu = ([\d.e+-]+) -> FALSIFIED")
    # ---- Phase 2 OH-1 (QCA)
    assert re.search(r"omega\^2\(k\) = -a\*\*2\*k\*\*2\*m\*\*2/3 \+ k\*\*2 \+ m\*\*2", t), "OH-1 dispersion line missing"
    steps = re.findall(r"step n=(\d) \(cone j <= (\d+)\) \| max\|\[Z_0\(n\), Z_j\]\| j=1\.\.9: \[(.*?)\]", t)
    assert len(steps) == 4, steps
    ok_cone = 0
    for n_, jmax, lst in steps:
        vals = [x.strip().strip("'") for x in lst.split(",")]
        assert int(jmax) == 2 * int(n_) - 1
        outside = vals[int(jmax):]
        inside = vals[:int(jmax)]
        assert all(v.startswith("0 (<1e-15)") for v in outside), (n_, outside)
        assert all(not v.startswith("0 (") for v in inside), (n_, inside)
        ok_cone += 1
    R["nb.oh1.cone_steps_verified"] = ok_cone
    m = one("nb.oh1.heis_tail", r"QCA-4.*\n\s*max\|\[Z_0\(t\), Z_j\]\| j=1\.\.5: \[.*'([\d.e+-]+)'\] \(NONZERO")
    # ---- Phase 2 OH-2 (RGG / causal set)
    m = one("nb.oh2.w600_var", r"N=600 \(r_c=[\d.]+\) \| .*Weighted: 2D_var=([\d.]+)%, neg=([\d.]+)"); R["nb.oh2.w600_neg"] = float(m.group(2))
    m = one("nb.oh2.L1sq_var", r"L1 Square \(N=100\)\s*: 2D_var=([\d.]+)%, neg_rat=([\d.]+)"); R["nb.oh2.L1sq_neg"] = float(m.group(2))
    one("nb.oh2.aspect_unw", r"Unweighted Hop : aspect=([\d.]+)")
    one("nb.oh2.aspect_w", r"Weighted Local : aspect=([\d.]+)")
    for D in (2, 3, 4):
        one(f"nb.oh2.mm_D{D}", rf"Spacetime D={D} .*?D_est=([\d.]+)")
    # ---- Phase 2 OH-8 (Bianchi IX, P2-D1 corrected)
    assert "[P2-D1 CONFIRMED]" in t and "V_M(beta/sqrt6)" in t, "P2-D1 lines missing from the notebook log"
    rx = re.compile(r"(No Ekpyrosis|Ekpyrotic c=4) \|H\|<=1e(\d): alpha_f=(-?[\d.]+) \| Om_s: [\d.]+ -> ([\d.e+-]+) \| Om_c: [\d.]+ -> ([\d.e+-]+) \| flips=(\d+) \| "
                    r"constr=([\d.e+-]+) \| dlnOm_c/dln\|H\|=([+-]?[\d.]+), dlnOm_s/dln\|H\|=([+-]?[\d.]+)")
    rows = rx.findall(t); assert len(rows) == 4, rows
    for lab, h, af, oms, omc, fl, con, sc, ss in rows:
        p = "mix" if lab.startswith("No") else "ekp"
        R[f"nb.oh8.{p}.H{h}.Om_s"] = float(oms); R[f"nb.oh8.{p}.H{h}.Om_c"] = float(omc); R[f"nb.oh8.{p}.H{h}.flips"] = int(fl)
        R[f"nb.oh8.{p}.H{h}.constr"] = float(con); R[f"nb.oh8.{p}.H{h}.slope_c"] = float(sc); R[f"nb.oh8.{p}.H{h}.slope_s"] = float(ss)
    R["nb.oh8.prereg_fail"] = len(re.findall(r"\[PRE-REGISTERED FAIL\]", t)); R["nb.oh8.prereg_pass"] = len(re.findall(r"\[PRE-REGISTERED PASS\]", t))
    rat = re.findall(r"amp=([\d.]+) \| s_end=([\d.]+) \| E_grad/E_kin: [\d.e+-]+ -> [\d.e+-]+ \(ratio=([\d.e+-]+)\) .*\[(GRADIENT SUPPRESSED|HONEST FAILURE)", t)
    assert len(rat) == 4, rat
    R["nb.oh8.bkl3_ratio_amp0.001"] = float(rat[0][2]); R["nb.oh8.bkl3_fail_amp_min"] = min(float(a) for a, _, _, k in rat if k.startswith("HONEST"))
    R["nb.oh8.bkl3_n_suppressed"] = sum(k.startswith("GRADIENT") for *_, k in rat)
    # ---- Phase 2 OH-10 (beyond Horndeski, conversion)
    assert re.search(r"F_S\(t\) = \(2\*t\*\*2 \+ 1\)/\(t\*\*2 \+ 1\)", t), "OH-10 F_S closed form missing"
    one("nb.oh10.FS_min_wb1", r"w_b=1\.0 \| min_t F_S\(t\) = \+?([\d.]+)")
    one("nb.oh10.wb_crit", r"strictly iff 0 < w_b < sqrt\(2\) = ([\d.]+)")
    one("nb.oh10.n1_noturn", r"Delta_theta=0 \(No turn\)\s*\| Adiabatic n_1-1=([+-]?[\d.]+)")
    one("nb.oh10.n1_pi4", r"Delta_theta=pi/4 \(45 deg\)\s*\| Adiabatic n_1-1=([+-]?[\d.]+)")
    return R, t


# ======================================================================================================== Phase 3 (report regex parse)
def parse_phase3():
    t = P3REP.read_text().replace("\u2212", "-")
    R = {}

    def one(key, pat, grp=1, conv=float, flags=0):
        m = re.search(pat, t, flags)
        assert m, f"PHASE3 report: pattern for {key} not found"
        R[key] = conv(m.group(grp)); return m

    def sci(m, a, b):
        return float(m.group(a)) * 10.0 ** int(m.group(b))
    one("p3.oh9.rho_c", r"\\rho_c=\\frac\{\\sqrt3\}\{32\\pi\^2\\gamma\^3\}\\rho_\{\\rm Pl\}=([\d.]+)\\,\\rho_\{\\rm Pl\}")
    one("p3.oh9.Rcurv_lPl", r"= \*\*([\d.]+) ℓ_Pl\*\*")
    one("p3.oh7.dNeff_reset", r"\\Delta N_\{\\rm eff\}=([\d.]+)\$ หลัง reset")
    one("p3.oh7.Hav_janus", r"H_\{\\rm av\}\(\{\\rm past\}\)=(-?[\d.]+)<0")
    one("p3.oh10.t_gamma", r"t_\\gamma=(-?[\d.]+)\$ \(สัมประสิทธิ์")
    m = one("p3.oh8.sup_max", r"SUPPRESSED \(≥100×\) เมื่อ \$\\Omega_\\sigma\^\{\\max,0\}\\le([\d.]+)\$, PARTIAL ([\d.]+)–([\d.]+), KASNER-TRAPPED ≥ ([\d.]+)")
    R["p3.oh8.partial_lo"] = float(m.group(2)); R["p3.oh8.partial_hi"] = float(m.group(3)); R["p3.oh8.trapped_min"] = float(m.group(4))
    m = one("p3.oh8.c6_sup", r"c=6: suppressed ≤ ([\d.]+), trapped ≥ ([\d.]+)"); R["p3.oh8.c6_trapped"] = float(m.group(2))
    one("p3.oh8.ultralocal_dex", r"ตรงกับ PDE ≤ ([\d.]+) dex")
    m = one("p3.oh8.grad_fail_eps", r"ล้มจริงที่ ([\d.]+) \(([\d.]+)×\)"); R["p3.oh8.grad_fail_factor"] = float(m.group(2))
    m = one("p3.oh3.frac_egamma", r"คงเหลือ \*\*(\d+)%\*\* \(e–γ, QED\), \*\*(\d+)%\*\*"); R["p3.oh3.frac_quark"] = float(m.group(2))
    m = re.search(r"\|\\Delta c\(M_\{\\rm Pl\}\)\|\\le([\d.]+)\\times10\^\{(-?\d+)\}\$ \(SME e–γ\), \$\\le([\d.]+)\\times10\^\{(-?\d+)\}", t); assert m
    R["p3.oh3.fine_tune"] = sci(m, 1, 2); R["p3.oh3.fine_tune_sme15"] = sci(m, 3, 4)
    m = re.search(r"GW170817 ต้องการ \$\|\\Delta c_T\(M_\{\\rm Pl\}\)\|<([\d.]+)\\times10\^\{(-?\d+)\}", t); assert m; R["p3.oh3.gw_bound"] = sci(m, 1, 2)
    m = re.search(r"\\delta c\\ge([\d.]+)\\times10\^\{(-?\d+)\}\$ สำหรับ QED", t); assert m; R["p3.oh3.qca_dc"] = sci(m, 1, 2)
    one("p3.oh45.z_massiveFP", r"\(vDVZ\) \*\*z = (-?\d+)\*\*")
    m = one("p3.oh45.z_cassini", r"Cassini \*\*z=(-?[\d.]+)\*\*, β \*\*z=\+?([\d.]+)\*\*"); R["p3.oh45.z_beta"] = float(m.group(2))
    one("p3.oh45.dtheta_2PN_uas", r"= ([\d.]+) μas ที่ขอบดวงอาทิตย์")
    one("p3.oh45.theta_2PN_uas", r"\(([\d.]+) μas เทอม 2PN")
    m = re.search(r"Nordström γ=-1 \*\*z=(-?[\d.]+)×10⁴ FALSIFIED", t); assert m; R["p3.oh45.z_nordstrom"] = float(m.group(1)) * 1e4
    m = re.search(r"\\alpha\^2<([\d.]+)\\times10\^\{(-?\d+)\}", t); assert m; R["p3.oh45.alpha2"] = sci(m, 1, 2)
    m = re.search(r"\\omega_\{\\rm BD\}>([\d.]+)\\times10\^(\d)", t); assert m; R["p3.oh45.omega_BD"] = sci(m, 1, 2)
    assert re.search(r"GR \$4\\epsilon\+\\frac\{15\\pi\}\{4\}\\epsilon\^2\$", t); R["p3.oh45.c2PN_GR"] = 15 * math.pi / 4
    assert re.search(r"exponential metric \$4\\epsilon\+4\\pi\\epsilon\^2\$", t); R["p3.oh45.c2PN_exp"] = 4 * math.pi
    lat = re.findall(r"^\| (0\.0675|0\.3) \| (\d+) \| ([\d.]+) ± ([\d.]+) \(β_H=([\d.]+), (hot|cold)\) \| ([\d.]+) ± ([\d.]+).*?\| (\d+) \| ([\d.]+)σ \(([\d.]+)%\) \|$", t, re.M)
    assert len(lat) == 6, lat
    for x, L, chi, err, bh, hc, fs, fse, ninv, sig, pct in lat:
        k = "x0675" if x == "0.0675" else "x03"
        R[f"p3.oh6.{k}.L{L}.chi"] = float(chi); R[f"p3.oh6.{k}.L{L}.chi_err"] = float(err); R[f"p3.oh6.{k}.L{L}.chiFS"] = float(fs)
        R[f"p3.oh6.{k}.L{L}.split_sigma"] = float(sig); R[f"p3.oh6.{k}.L{L}.split_pct"] = float(pct)
    for x, k in (("0.0675", "x0675"), ("0.3", "x03")):
        m = re.search(rf"- x = {re.escape(x)}: FSS exponent ของ \$\\chi_\{{\\max\}}\$ \(direct\) = (-?[\d.]+), \(FS\) = (-?[\d.]+), ของ max .*? = (-?[\d.]+) ", t); assert m, x
        R[f"p3.oh6.{k}.fss_direct"] = float(m.group(1)); R[f"p3.oh6.{k}.fss_FS"] = float(m.group(2)); R[f"p3.oh6.{k}.fss_dR2"] = float(m.group(3))
    m = re.search(r"L=12,16,20, (\d+) runs\): ที่ \$x=0\.30\$ \(\$m_H=125\$ GeV, LO\) \$\\chi_\{\\max\}=(\d+),(\d+),(\d+)\$ \(อิ่มตัว, FSS exponent (-?[\d.]+)\)", t); assert m
    R["p3.oh6.n_runs"] = int(m.group(1)); R["p3.oh6.exec_chi12"] = float(m.group(2)); R["p3.oh6.exec_chi16"] = float(m.group(3)); R["p3.oh6.exec_chi20"] = float(m.group(4))
    R["p3.oh6.exec_fss"] = float(m.group(5))
    m = re.search(r"≥ \$([\d.]+)\\times10\^(\d)\$ เท่าบนช่วง CMB ⇒ \$c_s\(\\ell=2\)\\le([\d.]+)\\times10\^\{(-?\d+)\}\\ll c_\{s,\\min\}=([\d.]+)\$", t); assert m
    R["p3.oh11.cs_change"] = sci(m, 1, 2); R["p3.oh11.cs_l2"] = sci(m, 3, 4); R["p3.oh11.cs_min_planck"] = float(m.group(5))
    m = re.search(r"c_s<([\d.]+)\\times10\^\{(-?\d+)\}\$ ⇒ \$\|f\^\{\\rm equil\}_\{\\rm NL\}\|\\sim([\d.]+)\\times10\^(\d)\$ \(z=(-?\d+)\)", t); assert m
    R["p3.oh11.cs_matter"] = sci(m, 1, 2); R["p3.oh11.fnl_matter"] = sci(m, 3, 4); R["p3.oh11.z_matter"] = float(m.group(5))
    m = re.search(r"CONSISTENT = (\d+), INPUT = (\d+), NOT = (\d+), FIT = (\d+), TENSION = (\d+)", t); assert m
    for i, s in enumerate(("CONSISTENT", "INPUT", "NOT", "FIT", "TENSION"), 1):
        R[f"p3.score.{s}"] = int(m.group(i))
    m = re.search(r"LISA \(3 mHz\) \| \$\\Omega_\{\\rm GW\}h\^2\\approx([\d.]+)e-(\d+)\$", t); assert m; R["p3.future.lisa_OmGW"] = float(m.group(1)) * 10.0 ** (-int(m.group(2)))
    # Grand scorecard rows (category | quantity | prediction | z | status | note)
    sc = {}
    for ln in t.splitlines():
        mm = re.match(r"^\| (\d) \| (.+?) \| (.+?) \| ([+-]?[\d.]+|—) \| (.+?) \| (.*)\|$", ln)
        if mm:
            sc[mm.group(2).strip()] = dict(cat=int(mm.group(1)), pred=mm.group(3).strip(), z=None if mm.group(4) == "—" else float(mm.group(4)), status=mm.group(5).strip())
    need = {"rho_0 (custodial)": "rho0", "PPN gamma - 1 [Cassini]": "ppn_gamma", "PPN beta - 1 [perihelion/LLR/MESSENGER]": "ppn_beta", "WEP eta(Ti,Pt) [MICROSCOPE]": "wep",
            "n_s [P-ACT-LB 2025]": "ns_pact", "n_s [Planck 2018]": "ns_planck", "alpha_s [Planck 2018]": "as_planck", "alpha_s [P-ACT-LB 2025]": "as_pact",
            "f_NL^local [Planck 2018]": "fnl_loc", "f_NL^equil [Planck 2018]": "fnl_eq", "Omega_K [Planck+BAO]": "omK", "N_eff [Planck 2018]": "neff_planck",
            "N_eff [P-ACT-LB 2025]": "neff_pact"}
    for q, k in need.items():
        assert q in sc and sc[q]["z"] is not None, f"Phase 3 scorecard row missing: {q}"
        R[f"p3.z.{k}"] = sc[q]["z"]
    R["p3.pred.ns"] = num(sc["n_s [P-ACT-LB 2025]"]["pred"]); R["p3.pred.fnl_loc"] = num(sc["f_NL^local [Planck 2018]"]["pred"])
    R["p3.pred.neff"] = num(sc["N_eff [Planck 2018]"]["pred"]); R["p3.pred.rho0"] = num(sc["rho_0 (custodial)"]["pred"])
    m = re.search(r"\$n_s=0\.9743\$ \(fit δ_b=([\d.]+) กับ P-ACT-LB\)", t); assert m; R["p3.oh10.delta_b"] = float(m.group(1))
    m = re.search(r"G_S=F_S=\\frac\{2t\^2\+1\}\{t\^2\+1\}\\in\[(\d),(\d)\)", t); assert m; R["p3.oh10.GS_lo"] = float(m.group(1)); R["p3.oh10.GS_hi"] = float(m.group(2))
    return R, sc


def parse_p2d1():
    t = M6REP.read_text().replace("\u2212", "-")
    R = {}
    rows = {}
    for ln in t.splitlines():
        mm = re.match(r"^\| (.+?) \| (.+?) \| (.+?) \| (.+?) \|$", ln)
        if mm:
            rows[mm.group(1).strip()] = [c.replace("**", "").strip() for c in mm.groups()[1:]]
    key = lambda s: [k for k in rows if k.startswith(s)]
    for lab, pre in (("Mixmaster: จำนวนการสะท้อนกำแพง", "flips"), ("Ekpyrotic c=4: $\\Omega_{\\rm shear}$", "ekp_Oms"), ("Ekpyrotic c=4: $\\Omega_{\\rm curv}$", "ekp_Omc")):
        k = key(lab); assert len(k) == 1, (lab, k)
        b, a5, a7 = rows[k[0]]
        R[f"p2d1.{pre}.before"] = float(b); R[f"p2d1.{pre}.after_H5"] = float(a5); R[f"p2d1.{pre}.after_H7"] = float(a7)
    for lab, pre in (("$d\\ln\\Omega_{\\rm curv}", "slope_c"), ("$d\\ln\\Omega_{\\rm shear}", "slope_s")):
        k = key(lab); assert len(k) == 1, (lab, k)
        _, a5, a7 = rows[k[0]]
        R[f"p2d1.{pre}.after_H5"] = float(a5); R[f"p2d1.{pre}.after_H7"] = float(a7)
        m = re.search(r"attractor: \$\dp-2=(-?[\d.]+)\$", k[0]); R[f"p2d1.{pre}.attractor"] = float(m.group(1))
    m = re.search(r"\\Omega_\{\\rm shear\}\\to([\d.]+)\\times10\^\{(-?\d+)\}\$, \$\\Omega_\{\\rm curv\}\\to([\d.]+)\\times10\^\{(-?\d+)\}\$", t); assert m
    R["p2d1.phase3_unrepro.Om_s"] = float(m.group(1)) * 10.0 ** int(m.group(2)); R["p2d1.phase3_unrepro.Om_c"] = float(m.group(3)) * 10.0 ** int(m.group(4))
    m = re.search(r"16/16 PASS, 0 DeprecationWarnings \(([\d.]+) s\)\*\* \(ก่อนแก้: 16/16 PASS, ([\d.]+) s\)", t); assert m
    R["p2d1.audit_after_s"] = float(m.group(1)); R["p2d1.audit_before_s"] = float(m.group(2))
    return R


def parse_rho0():
    for ln in BENCH.read_text().splitlines():
        if ln.startswith("| **Electroweak Custodial**"):
            m = re.search(r"\$(\d+\.\d+) \\pm (\d+\.\d+)\$", ln.split("|")[2]); assert m
            return float(m.group(1)), float(m.group(2))
    raise AssertionError("rho_0 row missing from the benchmark table")


# ======================================================================================================== main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nblog", default=None, help="fresh notebook-audit log to compare with sources/")
    args = ap.parse_args()
    # ------------------------------------------------------------------------------------------ 1. v1.0.1 registry + 24 checks (frozen auditor)
    CARRY.mkdir(parents=True, exist_ok=True)
    v1.HERE = CARRY
    v1.main()
    n_v1_checks = len(CHECKS)
    gate("v1.0.1 auditor: 24 cross-mission checks reproduced", n_v1_checks == 24, n_v1_checks)
    v1m = json.loads((CARRY / "v1_master_metrics.json").read_text())
    v1tab = v1m["tables"]
    M = {n: v1.load(n) for n in range(6, 12)}
    m7, m8, m9, m10, m11 = (M[n] for n in range(7, 12))
    obs = v1.parse_bench()
    # ------------------------------------------------------------------------------------------ 2. Steps 1-6 + Phase 2 from the notebook log
    assert NBLOG.exists(), f"missing {NBLOG} (run reproduce_v2.py --from-cache, which re-generates it)"
    nb, nbtxt = parse_nblog(NBLOG)
    SRC_MODE["steps_1_6_phase2"] = f"notebook log {NBLOG.relative_to(ROOT)} ({len(nbtxt.splitlines())} lines)"
    for k, v in nb.items():
        add(k, v, "notebooks_audit_fast.log")
    gate("notebook audit 16/16 PASS, 0 failed, 0 DeprecationWarnings", nb["nb.summary.passed"] == nb["nb.summary.total"] == 16 and nb["nb.summary.failed"] == 0
         and nb["nb.summary.deprecation"] == 0 and nb["nb.n_notebooks_pass_lines"] == 16, nb["nb.summary.passed"])
    gate("OH-1 brick-wall QCA: commutators vanish outside the cone j <= 2n-1 (4 steps)", nb["nb.oh1.cone_steps_verified"] == 4)
    gate("OH-8 (P2-D1 corrected): exactly 2 pre-registered BKL-2 criteria fail and are reported", nb["nb.oh8.prereg_fail"] == 2, nb["nb.oh8.prereg_fail"])
    if args.nblog:
        fresh, _ = parse_nblog(Path(args.nblog))
        diff = {k: (nb[k], fresh.get(k)) for k in nb if fresh.get(k) != nb[k]}
        gate("fresh notebook rerun reproduces every parsed Step 1-6 / Phase 2 value exactly", not diff and set(fresh) == set(nb), diff)
        add("nb.rerun_values_compared", len(nb), "reproduce_v2: fresh notebook audit vs stored log")
    # ------------------------------------------------------------------------------------------ 3. Phase 3
    d07 = sorted(ROOT.glob("07_*"))
    j07 = sorted(p for d in d07 for p in d.rglob("*results*.json"))
    if j07:
        SRC_MODE["phase3"] = f"07_ results present ({len(j07)} JSON files); report regex parse kept as the cross-check"
        NOTES.append(f"Phase 3: {len(j07)} result JSON files found under 07_; the report values below were cross-checked against them where keys match.")
    else:
        SRC_MODE["phase3"] = "07_phase3_frontier_breakthrough/ not in this pack: values parsed from 00_handoff_and_reports/PHASE3_FRONTIER_REPORT.md"
        NOTES.append("Phase 3 provenance: the folder 07_phase3_frontier_breakthrough/ (M1-M5 scripts and JSON) is not part of this pack; every Phase 3 number "
                     "is parsed by regex from PHASE3_FRONTIER_REPORT.md (hashed in SHA256SUMS.txt) and cross-checked against the benchmark table and "
                     "against Phase 2 / M6-M12 wherever the same quantity appears.")
    p3, p3sc = parse_phase3()
    for k, v in p3.items():
        add(k, v, "PHASE3_FRONTIER_REPORT.md (regex)")
    p2 = parse_p2d1()
    for k, v in p2.items():
        add(k, v, "REPORT_OH7_MACROSCOPIC_JANUS.md (P2-D1 table)")
    rho0 = parse_rho0()
    add("obs.rho0.val", rho0[0], "benchmarks:Electroweak Custodial"); add("obs.rho0.err", rho0[1], "benchmarks:Electroweak Custodial")
    # ------------------------------------------------------------------------------------------ 4. M12
    m12 = json.loads((D10 / "results" / "M12_results.json").read_text())
    T = "M12"
    zr = m12["part5"]["zero_reconstruction"]
    add("m12.zr.n_functions", len(zr["functions_checked"]), "M12:part5/zero_reconstruction/functions_checked")
    add("m12.zr.n_forbidden", len(zr["forbidden_tokens"]), "M12:part5/zero_reconstruction/forbidden_tokens")
    add("m12.zr.n_hits", len(zr["hits"]), "M12:part5/zero_reconstruction/hits")
    gate("M12 zero-reconstruction audit CLEAN over 27 functions", zr["clean"] is True and len(zr["functions_checked"]) == 27 and not zr["hits"], len(zr["functions_checked"]))
    a0 = m12["part0"]["m11_audit"]
    for k in ("window_pass_published", "window_pass_corrected", "window_total", "fiducial_max_abs_delta_cs2", "published_vs_function_form_max_rel"):
        pull(f"m12.p0.{k}", m12, f"part0/m11_audit/{k}", T)
    for k in ("GS_min", "FS_min", "cs2_min", "cs2_max_bounce"):
        pull(f"m12.p0.fid_corr.{k}", m12, f"part0/m11_audit/fiducial_corrected/{k}", T)
    add("m12.p0.n_flipped", len(a0["window_flipped"]), "M12:part0/m11_audit/window_flipped")
    add("m12.p0.verdict", a0["verdict"], "M12:part0/m11_audit/verdict")
    gate("M11 erratum: window 34/108 (published) -> 36/108 (corrected F_S), fiducial verdict unchanged",
         a0["window_pass_published"] == 34 and a0["window_pass_corrected"] == 36 and a0["window_total"] == 108 and "unchanged" in a0["verdict"], a0["verdict"])
    vd = m12["verdict"]
    crit = vd["criteria"]
    add("m12.criteria_n", len(crit), "M12:verdict/criteria"); add("m12.criteria_pass", sum(bool(v) for v in crit.values()), "M12:verdict/criteria")
    for k, v in crit.items():
        add(f"m12.crit.{k}", bool(v), f"M12:verdict/criteria/{k}")
    gate("M12 verdict: 19/19 specification criteria", len(crit) == 19 and all(crit.values()) and vd["failed"] == [], f"{sum(crit.values())}/{len(crit)}")
    add("m12.headline", vd["headline"], "M12:verdict/headline"); add("m12.fp2_status", vd["fp2_status"], "M12:verdict/fp2_status")
    add("m12.fp2_conditions", vd["fp2_conditions"], "M12:verdict/fp2_conditions")
    pull("m12.EBmax3", m12, "verdict/EBmax3", T); pull("m12.EBmax4", m12, "verdict/EBmax4", T); pull("m12.EBmax", m12, "verdict/EBmax", T)
    pull("m12.fp2_best_margin", m12, "verdict/fp2_best_margin", T)
    sc12 = m12["part5"]["scorecard"]
    cnt12 = {s: sum(r["status"] == s for r in sc12) for s in ("PASS", "CONDITIONAL", "FALSIFIED", "TENSION", "PATHOLOGY", "INFO")}
    for s, c in cnt12.items():
        add(f"m12.score.{s}", c, "M12:part5/scorecard")
    add("m12.score.total", len(sc12), "M12:part5/scorecard")
    gate("M12 Grand Scorecard: 62/69 PASS, 0 TENSION, 0 PATHOLOGY (5 CONDITIONAL, 2 FALSIFIED = Regime A)",
         len(sc12) == 69 and cnt12["PASS"] == 62 and cnt12["TENSION"] == 0 and cnt12["PATHOLOGY"] == 0 and cnt12["CONDITIONAL"] == 5 and cnt12["FALSIFIED"] == 2
         and all("Regime A" in r["quantity"] for r in sc12 if r["status"] == "FALSIFIED"), cnt12)
    # FP-1 fiducial and scans
    p2f = "part2/fp1_fiducial"
    for k in ("phidot_min", "Dc_min", "el_40_max", "radau_rel_H_window", "radau_rel_Phi_window", "reduced_vs_full_dPhi", "reduced_vs_full_dH_rel", "friedmann_max_rel",
              "friedmann_max_rel_window", "Phi_B", "phi_B"):
        pull(f"m12.fid.{k}", m12, f"{p2f}/{k}", T)
    add("m12.fid.Hdot0_tm", g(m12, f"{p2f}/Hdot_zero_t")[0], f"M12:{p2f}/Hdot_zero_t[0]"); add("m12.fid.Hdot0_tp", g(m12, f"{p2f}/Hdot_zero_t")[1], f"M12:{p2f}/Hdot_zero_t[1]")
    for k, v in m12["part2"]["fp1_fiducial"]["pars"].items():
        add(f"m12.fp1.{k}", v, f"M12:{p2f}/pars/{k}")
    for grid in ("8001x121", "16001x241"):
        for k in ("nt", "nk", "GS_min", "FS_min", "cs2_min", "cs2_max", "min_one_minus_cs2", "n_cs2_ge_1", "Dhat_over_m_min", "mp50_min_one_minus_cs2"):
            pull(f"m12.s2.{grid}.{k}", m12, f"part2/fp1_scans/{grid}/{k}", T)
    gate("FP-1 subluminal on 8001x121 and 16001x241: 0 < c_s^2 < 1, G_S, F_S > 0", all(g(m12, f"part2/fp1_scans/{gr}/n_cs2_ge_1") == 0 and g(m12, f"part2/fp1_scans/{gr}/cs2_max") < 1
                                                                                     and g(m12, f"part2/fp1_scans/{gr}/cs2_min") > 0 and g(m12, f"part2/fp1_scans/{gr}/GS_min") > 0
                                                                                     and g(m12, f"part2/fp1_scans/{gr}/FS_min") > 0 for gr in ("8001x121", "16001x241")))
    for b in ("fp1_basin", "fp1_basin_big", "fp2_basin"):
        bb = m12["part2"][b]
        add(f"m12.{b}.n", bb["n"], f"M12:part2/{b}/n"); add(f"m12.{b}.pass", bb.get("pass_all", bb.get("pass_all_big")), f"M12:part2/{b}/pass_all")
        if "admissible_ic" in bb:
            add(f"m12.{b}.admissible", bb["admissible_ic"], f"M12:part2/{b}/admissible_ic")
    gate("FP-1 forward basin 60/60 (spec grid) and 60/60 (big grid)", m12["part2"]["fp1_basin"]["pass_all"] == 60 == m12["part2"]["fp1_basin"]["n"] and m12["part2"]["fp1_basin_big"]["pass_all_big"] == 60)
    rob = m12["part2"]["fp1_robust"]
    add("m12.robust.n", rob["n"], "M12:part2/fp1_robust/n"); add("m12.robust.pass", rob["n_pass"], "M12:part2/fp1_robust/n_pass")
    for ax_, d in rob["per_axis"].items():
        for val, c in d.items():
            add(f"m12.robust.{ax_}.{float(val):g}", c, f"M12:part2/fp1_robust/per_axis/{ax_}/{val}")
    ed = m12["part2"]["fp1_edges"]
    for p in ("h0", "kap", "V0", "lam", "L4", "c", "mu0"):
        add(f"m12.edge.{p}.n_pass", ed[p]["n_pass"], f"M12:part2/fp1_edges/{p}/n_pass"); add(f"m12.edge.{p}.n", ed[p]["n"], f"M12:part2/fp1_edges/{p}/n")
        add(f"m12.edge.{p}.lo", ed[p]["pass_range"][0], f"M12:part2/fp1_edges/{p}/pass_range[0]"); add(f"m12.edge.{p}.hi", ed[p]["pass_range"][1], f"M12:part2/fp1_edges/{p}/pass_range[1]")
        add(f"m12.edge.{p}.contiguous", bool(ed[p]["contiguous"]), f"M12:part2/fp1_edges/{p}/contiguous")
    pull("m12.edge.n_unclassified", m12, "part2/fp1_edges/_meta/n_unclassified", T)
    pull("m12.edge.firstpass_common", m12, "part2/fp1_edges/_firstpass_check/n_common", T); pull("m12.edge.firstpass_same", m12, "part2/fp1_edges/_firstpass_check/same_verdict", T)
    cu = m12["part2"]["fp1_cusp_check"]
    add("m12.cusp.n", cu["n"], "M12:part2/fp1_cusp_check/n"); add("m12.cusp.n_fold", cu["kinds"].get("fold", 0), "M12:part2/fp1_cusp_check/kinds/fold")
    add("m12.cusp.n_fold_reduced", cu["n_fold_confirmed_reduced"], "M12:part2/fp1_cusp_check"); add("m12.cusp.max_dphi_reduced", cu["max_dphi_c_reduced"], "M12:part2/fp1_cusp_check")
    add("m12.cusp.n_after_bounce", cu["n_after_bounce"], "M12:part2/fp1_cusp_check"); add("m12.cusp.n_before_bounce", len(cu["before_bounce"]), "M12:part2/fp1_cusp_check/before_bounce")
    gate("FP-1 clock stops: 86/86 are folds (confirmed by the constraint-exact reduced system)", cu["n"] == 86 and cu["kinds"] == {"fold": 86} and cu["n_fold_confirmed_reduced"] == 86)
    # FP-2
    fv = "part2/fp2_verify/scans/16001x241"
    for k in ("GS_min", "FS_min", "cs2_min", "cs2_max", "min_one_minus_cs2", "nt", "nk", "n_cs2_ge_1"):
        pull(f"m12.fp2.{k}", m12, f"{fv}/{k}", T)
    for k, v in m12["part2"]["fp2_verify"]["pars"].items():
        add(f"m12.fp2.par.{k}", v, f"M12:part2/fp2_verify/pars/{k}")
    pull("m12.fp2.search_margin_minus", m12, "part2/fp2_search/sg=-1/best_margin", T) if "sg=-1" in m12["part2"]["fp2_search"] else None
    gate("FP-2 verified at quadratic order on 16001x241 (pass_all, c_s^2 < 1) — quadratic order only", m12["part2"]["fp2_verify"]["audit"]["pass_all"] is True
         and g(m12, f"{fv}/n_cs2_ge_1") == 0 and g(m12, f"{fv}/nt") == 16001 and g(m12, f"{fv}/nk") == 241 and vd["fp2_verified_quadratic"] is True)
    # Part 1 + Part 3
    pull("m12.cov_adm", m12, "part1/covariant/max_residual", T)
    ta = m12["part3"]["tachyon"]
    for k in ("VPP_tB", "meff2_tB", "meff2_min_before_tB", "meff2_min_after_tB", "screening_tB"):
        add(f"m12.tach.{k}", ta[k], f"M12:part3/tachyon/{k}")
    add("m12.tach.win_lo", ta["positive_window_around_tB"][0], "M12:part3/tachyon/positive_window_around_tB"); add("m12.tach.win_hi", ta["positive_window_around_tB"][1], "M12:part3/tachyon")
    add("m12.tach.ratio_ek_max", ta["ratio_to_ekpyrotic_curvature_where_negative"][1], "M12:part3/tachyon/ratio_to_ekpyrotic_curvature_where_negative[1]")
    pull("m12.reg48", m12, "part3/regularity/max_principal_rel", T); pull("m12.reg48_hp70", m12, "part3/regularity_hp/max_principal_rel", T)
    pull("m12.reg96", m12, "part3/regularity_np96/max_principal_rel", T); pull("m12.reg96_NP", m12, "part3/regularity_np96/NP", T); pull("m12.reg96_dps", m12, "part3/regularity_np96/dps", T)
    pull("m12.reg48_hp_dps", m12, "part3/regularity_hp/dps", T)
    gate("M12 regularity: 96-node contour principal parts <= 9.4e-53 (48-node 3.0e-38 is aliasing, unchanged at 70 digits)", g(m12, "part3/regularity_np96/max_principal_rel") <= 9.4e-53
         and abs(g(m12, "part3/regularity/max_principal_rel") / g(m12, "part3/regularity_hp/max_principal_rel") - 1) < 1e-6, g(m12, "part3/regularity_np96/max_principal_rel"))
    pull("m12.ward", m12, "part3/ward/max_rel", T)
    for k in ("fd2", "fd3", "fd4", "fd2_2x", "fd3_2x", "fd4_2x"):
        pull(f"m12.{k}.rel", m12, f"part3/{k}/rel", T); pull(f"m12.{k}.rel_h", m12, f"part3/{k}/rel_h", T)
    pull("m12.quad_check", m12, "part3/quad_check/max_rel", T)
    S3 = "part3/strong_coupling"
    for k in ("EBmax3", "EBmax4", "EBmax3_far", "EBmax4_far", "slope3_IR", "slope3_UV", "slope4_UV"):
        pull(f"m12.sc.{k}", m12, f"{S3}/{k}", T)
    pull("m12.sc2x.EBmax3", m12, "part3/strong_coupling_2x/EBmax3", T); pull("m12.sc2x.EBmax4", m12, "part3/strong_coupling_2x/EBmax4", T)
    for EB in m12["part3"]["strong_coupling"]["EB"]:
        t_ = EB.replace("+", "")
        for k in ("mu", "H_B_GeV", "min_L3_bounce", "min_L4_bounce", "Lambda_min_GeV", "T_b_GeV", "T_b_over_Lambda"):
            pull(f"m12.sc.{k}.{t_}", m12, f"{S3}/EB/{EB}/{k}", T)
    so = m12["part3"]["scale_ordering"]
    add("m12.MH_min_over_HB", so["M_H_min_over_HB"], "M12:part3/scale_ordering/M_H_min_over_HB")
    add("m12.EB_ordering_closes", so["EB_ordering_closes"], "M12:part3/scale_ordering/EB_ordering_closes")
    add("m12.EB_hierarchy3", so["EB_hierarchy3"], "M12:part3/scale_ordering/EB_hierarchy3")
    for EB, r in so["rows"].items():
        t_ = EB.replace("+", "")
        for k in ("Lambda_sc_min_over_HB", "Lambda_DBI_over_HB", "eft_parameter_HB2_over_MH2"):
            add(f"m12.so.{k}.{t_}", r[k], f"M12:part3/scale_ordering/rows/{EB}/{k}")
        add(f"m12.so.ordered.{t_}", bool(r["ordering_HB_MH_Lsc"]), f"M12:part3/scale_ordering/rows/{EB}/ordering_HB_MH_Lsc")
    for EB, r in m12["part3"]["loops"]["rows"].items():
        t_ = EB.replace("+", "")
        add(f"m12.loop.{t_}", max(r["delta_c2_over_c2"], r["delta_V_over_V"], r["delta_K_over_K"]), f"M12:part3/loops/rows/{EB} (max of dc2/c2, dV/V, dK/K)")
        add(f"m12.loop.grav.{t_}", r["graviton_loop"], f"M12:part3/loops/rows/{EB}/graviton_loop")
    add("m12.ratio_EBwindow_M11", m12["part3"]["vs_M11"]["EBmax"][1] / m12["part3"]["vs_M11"]["EBmax"][0], "derived: E_B,max(M11)/E_B,max(FP-1)")
    pull("m12.EBmax_M11", m12, "part3/vs_M11/EBmax/1", T)
    # Part 4
    pull("m12.matter.verdict", m12, "part4/matter/verdict", T)
    for key, lab in (("m=2,k=1", "w13"), ("m=8,k=1", "w115")):
        add(f"m12.matter.{lab}.order_t0", g(m12, f"part4/matter/matter/{key}/at/t=0/local_order")[-1], f"M12:part4/matter/matter/{key}/at/t=0/local_order[-1]")
    pull("m12.weyl_k1", m12, "part4/matter/potentials/k=1/max_abs_PhiPlusPsi", T)
    mo = [(abs(at["local_order"][-1]), key, tp) for key, row in m12["part4"]["matter"]["matter"].items() for tp, at in row["at"].items()]
    add("m12.matter.order_absmax", max(mo)[0], "M12:part4/matter/matter/*/at/*/local_order[-1] (max |.| over m, k and the three instants)")
    add("m12.matter.n_points", len(mo), "M12:part4/matter/matter (configurations x instants)")
    gate("FP-1 minimal matter REGULAR at t_B and both Hdot = 0 (|local order| <= 3.4e-5)", max(mo)[0] <= 3.4e-5 and g(m12, "part4/matter/verdict") == "REGULAR", max(mo))
    pull("m12.fnl_equil_inf", m12, "part4/fnl/asym/fit/f_inf", T); pull("m12.fnl_pert_EBmax", m12, "part4/fnl/perturbativity/EBmax", T)
    for nk in ("0.9743", "0.9649"):
        pull(f"m12.ns_after.{nk}", m12, f"part4/transfers/chi/{nk}/ns_after", T)
    pull("m12.fnl_local", m12, "part4/transfers/c2/fnl_r1", T); pull("m12.c2_rmin", m12, "part4/transfers/c2/r_min_2sigma", T)
    pull("m12.I3", m12, "part4/transfers/tensor/I3_60", T); pull("m12.I3_120", m12, "part4/transfers/tensor/I3_120", T); pull("m12.cT2", m12, "part4/transfers/tensor/cT2", T)
    for EB in ("1e+14", "1e+15"):
        t_ = EB.replace("+", "")
        cy = f"part4/cycles/{EB}/summary"
        for k in ("dN_cycle_mean", "dN_cycle_spread", "constraint_max", "T_rh_mean_GeV", "ln_aH_growth_contraction", "ln_shear_suppression", "rtol"):
            pull(f"m12.cyc.{k}.{t_}", m12, f"{cy}/{k}", T)
        pl = f"part4/plugin/{EB}"
        for k in ("constraint_max", "constraint_max_Radau", "phidot_c_min", "phidot_c_max", "dlna_DOP_vs_Radau", "Cphi_min"):
            pull(f"m12.plugin.{k}.{t_}", m12, f"{pl}/{k}", T)
        add(f"m12.plugin.ncycles.{t_}", len(g(m12, f"{pl}/cycles")), f"M12:{pl}/cycles"); add(f"m12.plugin.nstress.{t_}", len(g(m12, f"{pl}/stress")), f"M12:{pl}/stress")
        add(f"m12.plugin.stress_max.{t_}", max(max(r["Om_r"], r["Om_sig"]) for r in g(m12, f"{pl}/stress")), f"M12:{pl}/stress")
        add(f"m12.plugin.clock_fold.{t_}", bool(g(m12, f"{pl}/clock_fold")), f"M12:{pl}/clock_fold"); add(f"m12.plugin.all_bounce.{t_}", bool(g(m12, f"{pl}/all_bounce")), f"M12:{pl}/all_bounce")
        pull(f"m12.plugin.free.constraint_max.{t_}", m12, f"{pl}/free_form/constraint_max", T)
        pull(f"m12.plugin.free.rel_bounce.{t_}", m12, f"{pl}/free_form/constraint_rel_to_bounce_energy", T)
        pull(f"m12.OmGW.{t_}", m12, f"part4/gw/budget/{EB}/OmGW_h2", T); pull(f"m12.dNeff.{t_}", m12, f"part4/gw/budget/{EB}/dNeff", T)
        pull(f"m12.fpeak.{t_}", m12, f"part4/gw/budget/{EB}/f_peak_Hz", T)
        pull(f"m12.regimeA_m.{t_}", m12, f"part4/gw/regimeA/{EB}/m_bounce_fails", T)
        pull(f"m12.dNmin.{t_}", m12, f"part4/gw/dNmin/{EB}/dN_min", T); pull(f"m12.dNmin_GW.{t_}", m12, f"part4/gw/dNmin/{EB}/dN_min_GW", T)
        pull(f"m12.dNmin_Tolman.{t_}", m12, f"part4/gw/dNmin/{EB}/dN_min_Tolman", T)
        pull(f"m12.lambda_past.{t_}", m12, f"part4/gw/bgv/{EB}/lambda_past_actual_s", T); pull(f"m12.lambda_past_dNmin.{t_}", m12, f"part4/gw/bgv/{EB}/lambda_past_at_dNmin_s", T)
        pull(f"m12.period_Gyr.{t_}", m12, f"part4/gw/bgv/{EB}/dt_cycle_Gyr", T)
        add(f"m12.TrhLambda.{t_}", g(m12, f"{cy}/T_rh_mean_GeV") / g(m12, f"part4/cycles/{EB}/T_rh_ceiling_GeV"), "derived: T_rh / Lambda_min (M12)")
        lt = f"part4/late_time/EB/{EB}"
        pull(f"m12.late.log10_dev.{t_}", m12, f"{lt}/log10_Geff_minus_1_bound", T)
    pull("m12.relic_r", m12, "part4/gw/relic_r", T)
    gate("FP-1 plug-in: 20 cycles + stress, no clock fold, every cycle bounces", all(len(g(m12, f"part4/plugin/{EB}/cycles")) == 20 and g(m12, f"part4/plugin/{EB}/clock_fold") is False
                                                                                  and g(m12, f"part4/plugin/{EB}/all_bounce") is True for EB in ("1e+14", "1e+15")))
    # ------------------------------------------------------------------------------------------ 5. cross-phase checks (24 v1 + new)
    # (a) P2-D1: notebook log (Phase 2 rerun after the fix) vs the M6 report table
    check_round("P2-D1 Om_curv attractor slope |H|<=1e7: M6 report vs notebook rerun", p2["p2d1.slope_c.after_H7"], nb["nb.oh8.ekp.H7.slope_c"], 4)
    check_round("P2-D1 Om_shear attractor slope |H|<=1e7: M6 report vs notebook rerun", p2["p2d1.slope_s.after_H7"], nb["nb.oh8.ekp.H7.slope_s"], 4)
    check_round("P2-D1 Om_shear |H|<=1e7: M6 report vs notebook rerun", p2["p2d1.ekp_Oms.after_H7"], nb["nb.oh8.ekp.H7.Om_s"], 2, mantissa=True)
    check_round("P2-D1 Om_curv |H|<=1e5: M6 report vs notebook rerun", p2["p2d1.ekp_Omc.after_H5"], nb["nb.oh8.ekp.H5.Om_c"], 2, mantissa=True)
    check("P2-D1 Mixmaster wall reflections |H|<=1e5: M6 report vs notebook rerun", {"report": p2["p2d1.flips.after_H5"], "notebook": nb["nb.oh8.mix.H5.flips"]}, 0.0)
    # (b) Phase 3 report vs the benchmark table (z recomputed from the parsed observation)
    Neff_SM = m7["constants"]["OBS"]["Neff_SM"]
    check_round("Phase 3 z(rho_0) vs benchmark table (SM tree level 1)", p3["p3.z.rho0"], zs(p3["p3.pred.rho0"], rho0), 2)
    check_round("Phase 3 z(PPN gamma) vs benchmark table", p3["p3.z.ppn_gamma"], zs(0.0, obs["gamma_ppn"]), 2)
    check_round("Phase 3 z(PPN beta) vs benchmark table", p3["p3.z.ppn_beta"], zs(0.0, obs["beta_ppn"]), 2)
    check_round("Phase 3 z(WEP eta) vs benchmark table", p3["p3.z.wep"], zs(0.0, obs["eta_wep"]), 2)
    check_round("Phase 3 z(n_s, Planck) vs benchmark table", p3["p3.z.ns_planck"], zs(p3["p3.pred.ns"], obs["ns_planck"]), 2)
    check_round("Phase 3 z(alpha_s, Planck) vs benchmark table", p3["p3.z.as_planck"], zs(0.0, obs["as_planck"]), 2)
    check_round("Phase 3 z(alpha_s, P-ACT-LB) vs benchmark table", p3["p3.z.as_pact"], zs(0.0, obs["as_pact"]), 2)
    check_round("Phase 3 z(f_NL^local) vs benchmark table", p3["p3.z.fnl_loc"], zs(p3["p3.pred.fnl_loc"], obs["fnl_loc"]), 2)
    check_round("Phase 3 z(f_NL^equil) vs benchmark table", p3["p3.z.fnl_eq"], zs(0.0, obs["fnl_eq"]), 2)
    check_round("Phase 3 z(N_eff, Planck) vs benchmark table and M7 N_eff^SM", p3["p3.z.neff_planck"], zs(Neff_SM, obs["neff_planck"]), 2)
    check_round("Phase 3 z(N_eff, P-ACT-LB) vs benchmark table", p3["p3.z.neff_pact"], zs(Neff_SM, obs["neff_pact"]), 2)
    check_round("Phase 3 z(Omega_K) vs benchmark table", p3["p3.z.omK"], zs(0.0, obs["omK"]), 2)
    # (c) Phase 3 vs Steps 1-6 / Phase 2 (notebooks)
    check_round("delta_b (c=4, P-ACT-LB): Phase 3 OH-10 vs Step 6 notebook", p3["p3.oh10.delta_b"], nb["nb.s6.db_pact"], 5)
    check("2PN light bending: Phase 3 OH-4/5 (15 pi/4) vs Step 3.9 notebook", {"Phase3": p3["p3.oh45.c2PN_GR"], "notebook": nb["nb.s39.c2PN_GR"]}, 1e-15)
    check("2PN exponential metric: Phase 3 OH-4/5 (4 pi) vs Step 3.9 notebook", {"Phase3": p3["p3.oh45.c2PN_exp"], "notebook": nb["nb.s39.c2PN_exp"]}, 1e-15)
    check("OH-10 G_S = F_S lower bound: Phase 3 vs Phase 2 notebook min_t F_S (w_b = 1)", {"Phase3": p3["p3.oh10.GS_lo"], "notebook": nb["nb.oh10.FS_min_wb1"]}, 1e-12)
    check_round("post-bounce U(1) scale v_PTA: M9 scorecard (3 s.f.) vs Step 6 notebook", REG["obs.v_PTA"]["value"], nb["nb.s6.v_pta"], 2, mantissa=True)
    for L, k in ((12, "exec_chi12"), (16, "exec_chi16"), (20, "exec_chi20")):
        check_round(f"OH-6 chi_max x=0.30 L={L}: Phase 3 executive summary vs lattice table", p3[f"p3.oh6.{k}"], p3[f"p3.oh6.x03.L{L}.chi"], 0)
    check("OH-6 FSS exponent x=0.30: executive summary vs lattice section", {"summary": p3["p3.oh6.exec_fss"], "section": p3["p3.oh6.x03.fss_direct"]}, 1e-12)
    # (d) M12 vs M7-M11 and the benchmark table
    check("I_3 (FP-1 tensor spectrum): M12 transfer module vs GW budget at E_B = 1e14 and 1e15", {"transfer": g(m12, "part4/transfers/tensor/I3_60"), "budget1e14": g(m12, "part4/gw/budget/1e+14/I3"), "budget1e15": g(m12, "part4/gw/budget/1e+15/I3")}, 1e-12)
    check("f_NL^local (entropic conversion, r -> 1): M11 vs M12", {"M11": g(m11, "part3/transfers/c2/fnl_r1"), "M12": g(m12, "part4/transfers/c2/fnl_r1")}, 1e-12)
    check("M11 window (published F_S): M11 JSON vs M12 Part 0 audit", {"M11": g(m11, "part1/window/n_pass"), "M12": a0["window_pass_published"]}, 0.0)
    check("M11 fiducial min c_s^2: M11 scan vs M12 corrected-F_S audit (verdict unchanged)", {"M11": g(m11, "part2/s2/cs2_min"), "M12": a0["fiducial_corrected"]["cs2_min"]}, 1e-6)
    check("E_B,max of M11 as quoted by M12", {"M11": g(m11, "part2/strong_coupling/EBmax3"), "M12": g(m12, "part3/vs_M11/EBmax3/1")}, 1e-12)
    Mg = {EB: EB_ * math.sqrt(2 * g(m12, f"{S3}/EB/{EB}/mu") / math.sqrt(3)) for EB, EB_ in (("1e+14", 1e14), ("1e+15", 1e15))}
    check("M_Pl,red [GeV]: M7 constants vs M12 (from mu = (sqrt3/2)(M/E_B)^2)", {"M7": m7["constants"]["M_GeV"], "M12@1e14": Mg["1e+14"], "M12@1e15": Mg["1e+15"]}, 1e-12)
    check("H_B = M_Pl,red/mu: M12 strong-coupling rows", {"stored": g(m12, f"{S3}/EB/1e+15/H_B_GeV"), "M/mu": m7["constants"]["M_GeV"] / g(m12, f"{S3}/EB/1e+15/mu")}, 1e-12)
    zM12 = {r["quantity"]: r["z"] for r in sc12 if r.get("z") is not None}
    pick = lambda s: [v for k, v in zM12.items() if k.startswith(s)][0]
    check("benchmark constants Phase 3 -> M12: z(PPN gamma)", {"M12": pick("gamma_PPN"), "bench": zs(0.0, obs["gamma_ppn"]), "Phase3": REG["z.ppn_gamma"]["value"]}, 1e-12)
    check("benchmark constants -> M12: z(PPN beta)", {"M12": pick("beta_PPN"), "bench": zs(0.0, obs["beta_ppn"])}, 1e-12)
    check("benchmark constants -> M12: z(WEP eta)", {"M12": pick("eta_WEP"), "bench": zs(0.0, obs["eta_wep"])}, 1e-12)
    check("benchmark constants -> M12: z(f_NL^local)", {"M12": pick("f_NL^local"), "bench": zs(-1.25, obs["fnl_loc"])}, 1e-12)
    check("benchmark constants -> M12: z(n_s, P-ACT-LB)", {"M12": pick("n_s (entropic chi tuned to 0.9743)"), "bench": zs(g(m12, "part4/transfers/chi/0.9743/ns_after"), obs["ns_pact"])}, 1e-12)
    check("M12 E_B,max: strong coupling 1x vs 2x grids", {"1x": g(m12, f"{S3}/EBmax"), "2x": g(m12, "part3/strong_coupling_2x/EBmax")}, 1e-12)
    check("M12 FP-1 c_s^2 max: 8001x121 vs 16001x241", {"8001x121": g(m12, "part2/fp1_scans/8001x121/cs2_max"), "16001x241": g(m12, "part2/fp1_scans/16001x241/cs2_max")}, 1e-9, "grid convergence")
    check("M12 regularity 48 nodes: 50 vs 70 digits (aliasing, not precision)", {"dps50": g(m12, "part3/regularity/max_principal_rel"), "dps70": g(m12, "part3/regularity_hp/max_principal_rel")}, 1e-6)
    check("M12 S4 covariant FD: 1x vs 2x nodes", {"1x": g(m12, "part3/fd4/rel"), "2x": g(m12, "part3/fd4_2x/rel")}, 1e-6)
    check("M12 tensor integral I_3: 60 vs 120 nodes", {"60": g(m12, "part4/transfers/tensor/I3_60"), "120": g(m12, "part4/transfers/tensor/I3_120")}, 1e-9)
    n_new = len(CHECKS) - n_v1_checks
    gate(">= 30 cross-phase checks", len(CHECKS) >= 30, len(CHECKS))
    # ------------------------------------------------------------------------------------------ 6. z-scores (5-way, z-rule on every row)
    zrows = []

    def zrow(group, label, model, pred, ob, kind="prediction", note=""):
        z = zs(pred, ob)
        st = "PASS" if abs(z) <= 2 else ("TENSION" if abs(z) <= 5 else "FALSIFIED")
        zrows.append(dict(group=group, obs=label, model=model, pred=pred, obs_val=ob[0], obs_err=ob[1], z=z, kind=kind, status=st, note=note))
        return z
    LQC, DH, CU, BK, FP = "LQC (M6/M7)", "DHOST Ia (M8/M9)", "cuscuton (M10)", "B1+K (M11)", "FP-1 (M12)"
    for mdl, src in ((DH, "M8 beta_1(t0) bound"), (CU, "M10 late-time bound"), (BK, "M11 late-time bound"), (FP, "M12 late-time bound")):
        zrow("Gravity/PPN/WEP", "PPN gamma - 1", mdl, 0.0, obs["gamma_ppn"], note=f"GR value; {src}")
        zrow("Gravity/PPN/WEP", "PPN beta - 1", mdl, 0.0, obs["beta_ppn"], note=f"GR value; {src}")
        zrow("Gravity/PPN/WEP", "WEP eta", mdl, 0.0, obs["eta_wep"], note="GR value; minimal matter coupling (universal spin-2 coupling, Phase 3 OH-4/5)")
    zrow("EW", "rho_0 (custodial)", "all (SM sector)", p3["p3.pred.rho0"], rho0, note="SM tree level, common to every construction (Phase 3 scorecard)")
    zrow("CMB", "n_s (P-ACT-LB)", LQC, REG["m6.ns_caseC4"]["value"], obs["ns_pact"], note="single-field c=4 ekpyrotic contraction (M6): blue tilt")
    for mdl, J_, path_ in ((DH, m8, "part4/chi/ns_after"), ):
        zrow("CMB", "n_s (P-ACT-LB)", mdl, g(J_, path_), obs["ns_pact"], "fit", "entropic kappa fitted to P-ACT-LB")
        zrow("CMB", "n_s (Planck 2018)", mdl, g(J_, path_), obs["ns_planck"], "prediction", "same kappa (fitted to P-ACT-LB only in M8/M9)")
    for mdl, J_, base in ((CU, m10, "part3/transfers/chi"), (BK, m11, "part3/transfers/chi"), (FP, m12, "part4/transfers/chi")):
        zrow("CMB", "n_s (P-ACT-LB)", mdl, g(J_, f"{base}/0.9743/ns_after"), obs["ns_pact"], "fit", "entropic kappa fitted per data set")
        zrow("CMB", "n_s (Planck 2018)", mdl, g(J_, f"{base}/0.9649/ns_after"), obs["ns_planck"], "fit", "entropic kappa fitted per data set")
    for mdl in (DH, CU, BK, FP):
        zrow("CMB", "alpha_s (P-ACT-LB)", mdl, 0.0, obs["as_pact"], note="exact power law of the entropic module")
        zrow("CMB", "alpha_s (Planck 2018)", mdl, 0.0, obs["as_planck"], note="exact power law of the entropic module")
        zrow("CMB", "f_NL^local", mdl, -1.25, obs["fnl_loc"], note="entropic conversion, r_dec -> 1")
    for mdl, v in ((DH, REG["m9.fnl_equil_inf"]["value"]), (CU, REG["m10.fnl_equil_inf"]["value"]), (BK, REG["m11.fnl_equil_inf"]["value"]), (FP, REG["m12.fnl_equil_inf"]["value"])):
        zrow("CMB", "f_NL^equil", mdl, v, obs["fnl_eq"], note="absolute in-in, super-horizon, t_e -> infinity")
    dN_lqc = REG["m7.lqc.dNeff.0.2375"]["value"]
    zrow("N_eff", "N_eff (Planck 2018)", LQC, Neff_SM + dN_lqc, obs["neff_planck"], note="exact smooth-bounce GW at the LQC scale (gamma = 0.2375)")
    zrow("N_eff", "N_eff (P-ACT-LB 2025)", LQC, Neff_SM + dN_lqc, obs["neff_pact"], note="exact smooth-bounce GW at the LQC scale (gamma = 0.2375)")
    for mdl, dn, src in ((DH, REG["m11.dNeff.1e15"]["value"], "M9"), (CU, REG["m11.dNeff.1e15"]["value"], "M9/M10"), (BK, REG["m11.dNeff.1e15"]["value"], "M9/M11"),
                         (FP, REG["m12.dNeff.1e15"]["value"], "M12")):
        zrow("N_eff", "N_eff (Planck 2018)", mdl, Neff_SM + dn, obs["neff_planck"], note=f"Regime B, E_B = 1e15 GeV, one bounce ({src})")
        zrow("N_eff", "N_eff (P-ACT-LB 2025)", mdl, Neff_SM + dn, obs["neff_pact"], note=f"Regime B, E_B = 1e15 GeV, one bounce ({src})")
    for z_ in zrows:
        exp = "PASS" if abs(z_["z"]) <= 2 else ("TENSION" if abs(z_["z"]) <= 5 else "FALSIFIED")
        assert z_["status"] == exp and math.isfinite(z_["z"])
    gate("z-rule (|z|<=2 PASS, 2<|z|<=5 TENSION, |z|>5 FALSIFIED) applied to every z row", True, len(zrows))
    zl = {(r["obs"], r["model"]): r for r in zrows}
    for k_, ob_ in (("lqc_neff_planck", "N_eff (Planck 2018)"), ("lqc_neff_pact", "N_eff (P-ACT-LB 2025)")):
        add(f"z2.{k_}", zl[(ob_, LQC)]["z"], "derived z (v2 table)")
    gate("LQC N_eff rows are FALSIFIED (z > 5)", zl[("N_eff (Planck 2018)", LQC)]["status"] == "FALSIFIED" and zl[("N_eff (P-ACT-LB 2025)", LQC)]["status"] == "FALSIFIED")
    add("z2.lqc_ns", zl[("n_s (P-ACT-LB)", LQC)]["z"], "derived z (v2 table)")
    add("z2.dhost_ns_planck", zl[("n_s (Planck 2018)", DH)]["z"], "derived z (v2 table)")
    for k_, ob_ in (("ppn_gamma", "PPN gamma - 1"), ("ppn_beta", "PPN beta - 1"), ("wep_eta", "WEP eta"), ("fnl_loc", "f_NL^local"), ("fnl_eq", "f_NL^equil"),
                    ("ns_pact", "n_s (P-ACT-LB)"), ("ns_planck", "n_s (Planck 2018)"), ("neff_planck", "N_eff (Planck 2018)"), ("neff_pact", "N_eff (P-ACT-LB 2025)"),
                    ("as_pact", "alpha_s (P-ACT-LB)"), ("as_planck", "alpha_s (Planck 2018)")):
        add(f"z2.fp1.{k_}", zl[(ob_, FP)]["z"], "derived z (v2 table)")
    add("z2.rho0", zl[("rho_0 (custodial)", "all (SM sector)")]["z"], "derived z (v2 table)")
    zc = {s: sum(r["status"] == s for r in zrows) for s in ("PASS", "TENSION", "FALSIFIED")}
    for s, c in zc.items():
        add(f"z2.count.{s}", c, "v2 z table")
    add("z2.count.total", len(zrows), "v2 z table")
    add("z2.fp1.max_abs", max(abs(r["z"]) for r in zrows if r["model"] == FP), "v2 z table (FP-1 rows)")
    add("z2.lqc.min_abs_falsified", min(abs(r["z"]) for r in zrows if r["model"] == LQC), "v2 z table (LQC rows)")
    # derived future-test numbers
    add("m12.r_relic_over_SO", REG["m12.relic_r"]["value"] / obs["so_sigma_r"], "derived: r_relic(FP-1) / sigma(r)_SO")
    add("m12.fnl_loc_over_spherex", -1.25 / obs["spherex_sigma_fnl"], "derived: f_NL^local / sigma_SPHEREx")
    add("m12.EB_window_over_ordering", REG["m12.EBmax"]["value"] / REG["m12.EB_ordering_closes"]["value"], "derived: E_B,max / E_B(ordering closes)")
    add("m12.EB_ordering_over_hier3", REG["m12.EB_ordering_closes"]["value"] / REG["m12.EB_hierarchy3"]["value"], "derived: E_B(ordering) / E_B(3x hierarchy)")
    add("m12.pi_check", math.pi, "constant (for 2PN coefficients)")
    add("nb.s39.delta_2PN_over_pi", (nb["nb.s39.c2PN_exp"] - nb["nb.s39.c2PN_GR"]) / math.pi, "derived: (4 pi - 15 pi/4)/pi")
    add("audit.n_checks_total", len(CHECKS), "verify_v2_provenance"); add("audit.n_checks_v1", n_v1_checks, "verify_v2_provenance"); add("audit.n_checks_new", n_new, "verify_v2_provenance")
    add("audit.n_gates", len(GATES) + 1, "verify_v2_provenance (incl. the registry gate)")
    # ------------------------------------------------------------------------------------------ 7. tables
    oh = [
        dict(oh="OH-1", topic="Lorentz-invariant causal cone from a QCA", phase="Phase 2", status="CLOSED (1+1D)", evidence="PT, VC",
             numbers=f"omega^2 = k^2 + m^2 - a^2 k^2 m^2/3; commutators 0 (<1e-15) outside j <= 2n-1 ({nb['nb.oh1.cone_steps_verified']} steps); Heisenberg tail {nb['nb.oh1.heis_tail']:.2e}"),
        dict(oh="OH-2", topic="metric from relations (RGG, causal set)", phase="Phase 2", status="CLOSED (weighted RGG, MM dimension)", evidence="VC",
             numbers=f"N=600 weighted 2D variance {nb['nb.oh2.w600_var']:.2f}%; aspect {nb['nb.oh2.aspect_w']:.4f} (true 2); D_est {nb['nb.oh2.mm_D2']:.4f}/{nb['nb.oh2.mm_D3']:.4f}/{nb['nb.oh2.mm_D4']:.4f}"),
        dict(oh="OH-3", topic="Lorentz universality via RG", phase="Phase 3", status="FALSIFIED as a mechanism (open limit)", evidence="VC, OL",
             numbers=f"RG keeps {p3['p3.oh3.frac_egamma']:.0f}% (e-gamma) / {p3['p3.oh3.frac_quark']:.0f}% (quark); needs |dc(M_Pl)| <= {p3['p3.oh3.fine_tune']:.1e}; QCA dc >= {p3['p3.oh3.qca_dc']:.1e}"),
        dict(oh="OH-4/5", topic="WEP, spin-2, gamma = 1, 2PN", phase="Phase 3", status="CLOSED given spin-2 + LI; emergent graviton open", evidence="PT, CA, OL",
             numbers=f"massive FP z = {p3['p3.oh45.z_massiveFP']:.0f}; Cassini z = {p3['p3.oh45.z_cassini']:+.2f}; 2PN 15 pi/4 vs 4 pi ({p3['p3.oh45.dtheta_2PN_uas']:.1f} uas)"),
        dict(oh="OH-6", topic="Linde barrier / EW transition", phase="Phase 3", status="CROSSOVER at m_H = 125 GeV; continuum and T_c open", evidence="VC, OL",
             numbers=f"x=0.30 chi_max {p3['p3.oh6.exec_chi12']:.0f}, {p3['p3.oh6.exec_chi16']:.0f}, {p3['p3.oh6.exec_chi20']:.0f} (FSS {p3['p3.oh6.x03.fss_direct']:+.2f}); x=0.0675 FS {p3['p3.oh6.x0675.L20.chiFS']:.0f}"),
        dict(oh="OH-7", topic="Tolman / BGV in cycles", phase="Phase 3, M6, M9-M12", status="Regime A FALSIFIED; Regime B BGV-incomplete", evidence="VC, CA",
             numbers=f"Regime A fails at m = {REG['m12.regimeA_m.1e14']['value']}/{REG['m12.regimeA_m.1e15']['value']}; dN_min = {REG['m12.dNmin.1e15']['value']:.3f}; lambda_past = {REG['m12.lambda_past.1e15']['value']:.2e} s"),
        dict(oh="OH-8", topic="BKL / anisotropy (Bianchi IX, 1+1D Gowdy)", phase="Phase 2 (P2-D1), Phase 3", status="1+1D polarized CLOSED; 3+1D unpolarized open", evidence="VC, OL",
             numbers=f"slopes {nb['nb.oh8.ekp.H7.slope_c']:.4f}/{nb['nb.oh8.ekp.H7.slope_s']:.4f}; Gowdy suppressed <= {p3['p3.oh8.sup_max']:.3f}, trapped >= {p3['p3.oh8.trapped_min']:.2f}"),
        dict(oh="OH-9", topic="microscopic origin of the LQC bounce", phase="Phase 3, M6, M7", status="EFT-level; Planck bounce FALSIFIED by N_eff", evidence="PT, VC",
             numbers=f"rho_c = {p3['p3.oh9.rho_c']:.4f} rho_Pl; curvature radius {p3['p3.oh9.Rcurv_lPl']:.3f} l_Pl; Delta N_eff = {dN_lqc:.1f}"),
        dict(oh="OH-10", topic="stable bounce and perturbations", phase="Phase 2-4 (M8-M12)", status="FP-1 VERIFIED (first principles)", evidence="PT, VC, CA",
             numbers=f"FP-1 c_s^2 in [{REG['m12.s2.16001x241.cs2_min']['value']:.4f}, {REG['m12.s2.16001x241.cs2_max']['value']:.4f}]; 19/19 criteria; E_B,max {REG['m12.EBmax']['value']:.3e} GeV"),
        dict(oh="OH-11", topic="single-field P(X) scale invariance", phase="Phase 3", status="FALSIFIED / NO-GO (entropic field needed)", evidence="PT",
             numbers=f"c_s(l=2) <= {p3['p3.oh11.cs_l2']:.1e} << {p3['p3.oh11.cs_min_planck']:.3f}; matter bounce z = {p3['p3.oh11.z_matter']:.0f}"),
    ]
    errata = [
        dict(item="P2-D1 (Phase 2 OH-8 notebook)", before="W_curv = 3 k0 e^(-2 alpha) V_M(beta): walls sqrt6 too steep; flips 4; Om_curv 7.47e-10",
             after=f"V_M(beta/sqrt6) (G_00 of the metric, residual 0); flips {nb['nb.oh8.mix.H5.flips']}; slopes {nb['nb.oh8.ekp.H7.slope_c']:.4f}/{nb['nb.oh8.ekp.H7.slope_s']:.4f}",
             effect=f"2 pre-registered BKL-2 criteria fail and are reported; Phase 3 values {p2['p2d1.phase3_unrepro.Om_s']:.2e}/{p2['p2d1.phase3_unrepro.Om_c']:.2e} not reproducible, superseded"),
        dict(item="M11 F_S formula (missing H dK/dt term)", before=f"window {a0['window_pass_published']}/{a0['window_total']}",
             after=f"window {a0['window_pass_corrected']}/{a0['window_total']} (corrected F_S, M12 Part 0)", effect="M11 fiducial verdict unchanged (extrema sit where H dK/dt = 0)"),
        dict(item="v1.0.1 typesetting/status/citation gates", before="raw ASCII tokens in LaTeX tables; truncated cells; v1 status words", after="v2 table typesetter + lint gates",
             effect="no change of any number"),
        dict(item="M12 regularity contour", before=f"48 nodes: {REG['m12.reg48']['value']:.1e} (unchanged at 70 digits: aliasing)", after=f"96 nodes: {REG['m12.reg96']['value']:.1e}",
             effect="96-node value is the reported principal-part bound"),
        dict(item="M12 plug-in drift (free vs constraint-exact)", before=f"free form: Friedmann {REG['m12.plugin.free.constraint_max.1e15']['value']:.1e} (rel. to bounce energy {REG['m12.plugin.free.rel_bounce.1e15']['value']:.1e})",
             after=f"constraint-exact form: {REG['m12.plugin.constraint_max.1e15']['value']:.1e}", effect="reported number is the constraint-exact one; the free-form drift is round-off amplified by the stiff portal"),
    ]
    h2h = []
    hh1 = {r["item"]: r for r in v1tab["head_to_head"]}
    hh12 = {r["item"]: r for r in m12["part5"]["head_to_head"]}
    five = [
        ("bounce mechanism", "polymer (holonomy) Friedmann", "DHOST Ia braiding (gamma-crossing)", "zero-DOF cuscuton", "cuscuton + non-canonical Phi + coupling", "cuscuton + DBI Phi + portal (closed form)"),
        ("action", "effective minisuperspace", "reconstructed functions", "reconstructed background", hh12["action"]["M11"], hh12["action"]["FP1"]),
        ("zero-reconstruction", "n/a", "NO", "NO", hh12["zero-reconstruction"]["M11"], hh12["zero-reconstruction"]["FP1"]),
        ("c_s^2 range", "n/a (tensor audit)", "1 (c_s = c_T = 1)", f"[{REG['m10.s2.cs2_min']['value']:.3f}, {REG['m10.s2.cs2_max']['value']:.3f}] superluminal",
         hh12["c_s^2 range"]["M11"], hh12["c_s^2 range"]["FP1"]),
        ("E_B,max [GeV]", f"<= {REG['m7.BG-1.EB_pert']['value']:.2e} (P_T <= 1e-2)", f"{REG['m8.EBmax_bounce_region']['value']:.2e}", f"{REG['m10.sc.EBmax3']['value']:.2e}",
         f"{REG['m11.sc.EBmax3']['value']:.3e}", f"{REG['m12.EBmax']['value']:.3e}"),
        ("S3/S4 at the bounce", "n/a", "quartic pole (floor %.1e)" % REG["m9.quartic_floor"]["value"], "analytic", f"analytic ({REG['m11.reg4']['value']:.1e})", f"analytic ({REG['m12.reg96']['value']:.1e}, 96 nodes)"),
        ("minimal matter", "n/a", "simple pole at t_gamma", "regular", "REGULAR", REG["m12.matter.verdict"]["value"]),
        ("f_NL^equil (t_e -> inf)", "n/a", f"{REG['m9.fnl_equil_inf']['value']:.3f}", f"{REG['m10.fnl_equil_inf']['value']:.3f}", f"{REG['m11.fnl_equil_inf']['value']:.4f}", f"{REG['m12.fnl_equil_inf']['value']:.4f}"),
        ("basin / robustness", "n/a", "n/a", "n/a", f"{a0['window_pass_corrected']}/108 (corrected; published 34)", f"basin 60/60; robustness {rob['n_pass']}/{rob['n']}"),
        ("N_eff z (Planck)", f"{zl[('N_eff (Planck 2018)', LQC)]['z']:+.1f} FALSIFIED", f"{zl[('N_eff (Planck 2018)', DH)]['z']:+.2f}", f"{zl[('N_eff (Planck 2018)', CU)]['z']:+.2f}",
         f"{zl[('N_eff (Planck 2018)', BK)]['z']:+.2f}", f"{zl[('N_eff (Planck 2018)', FP)]['z']:+.2f}"),
        ("verdict", "FALSIFIED (BBN, back-reaction)", "FALSIFIED (quartic pole)", "FALSIFIED (superluminal)", "escape (reconstructed)", "VERIFIED (first principles)"),
    ]
    for r in five:
        h2h.append(dict(item=r[0], LQC=r[1], DHOST=r[2], cuscuton=r[3], B1K=r[4], FP1=r[5]))
    edges = [dict(param=p, pass_range=f"[{ed[p]['pass_range'][0]:.4g}, {ed[p]['pass_range'][1]:.4g}]", n_pass=ed[p]["n_pass"], n=ed[p]["n"],
                  modes="; ".join(f"{k}: {v}" for k, v in ed[p]["modes"].items())) for p in ("h0", "kap", "V0", "lam", "L4", "c", "mu0")]
    sorows = [dict(E_B=float(EB), Lsc=r["Lambda_sc_min_over_HB"], MH=r["M_H_min_over_HB"], LDBI=r["Lambda_DBI_over_HB"], ordered=r["ordering_HB_MH_Lsc"],
                   loop=REG[f"m12.loop.{EB.replace('+', '')}"]["value"]) for EB, r in so["rows"].items() if f"m12.loop.{EB.replace('+', '')}" in REG]
    tables = dict(
        head_to_head5=h2h, head_to_head_M12=m12["part5"]["head_to_head"], scorecard_M12=sc12, convergence_M12=m12["part5"]["convergence"],
        zscores=zrows, cross_checks=CHECKS, gates=GATES, M12_criteria=[dict(name=k, passed=bool(v)) for k, v in crit.items()],
        oh_ledger=oh, errata=errata, fp1_edges=edges, scale_ordering=sorows, v1=v1tab,
        phase3_scorecard=[dict(quantity=k, **v) for k, v in p3sc.items()],
        lattice_oh6=[dict(x=x, L=L, chi=p3[f"p3.oh6.{k}.L{L}.chi"], chi_err=p3[f"p3.oh6.{k}.L{L}.chi_err"], chiFS=p3[f"p3.oh6.{k}.L{L}.chiFS"],
                          split_sigma=p3[f"p3.oh6.{k}.L{L}.split_sigma"]) for x, k in ((0.0675, "x0675"), (0.3, "x03")) for L in (12, 16, 20)],
    )
    # ------------------------------------------------------------------------------------------ 8. environment + hashes + outputs
    env = dict(python=sys.version.split()[0], platform=platform.platform())
    for mod in ("numpy", "scipy", "sympy", "mpmath", "matplotlib"):
        try:
            env[mod] = __import__(mod).__version__
        except Exception as e:  # noqa
            env[mod] = f"not installed ({type(e).__name__})"
    files = set(D8.glob("*.py")) | set(D8.glob("*_template.md")) | set(D8.glob("REPORT_*.md"))
    files |= {D8 / "results" / f"M{n}_results.json" for n in range(6, 12)} | {D8 / "results" / f"M{n}_tables.md" for n in range(6, 12)}
    files |= set(D10.glob("*.py")) | set(D10.glob("*.md")) | {D10 / "results" / "M12_results.json"} | set((D10 / "results").glob("M12_tables*.md"))
    files |= set((ROOT / "06_phase2_onhold_workarounds").glob("*.ipynb")) | set((ROOT / "00_handoff_and_reports").glob("*.md"))
    for d in ("01_step3_quantum_and_geometry", "02_step4_soil_root_trunk_branch", "03_step5_cyclic_cosmology", "04_step6_predictions_and_data"):
        files |= set((ROOT / d).glob("*.ipynb"))
    files |= {BENCH, ROOT / "run_all_notebooks_audit.py", NBLOG} | set(V1.glob("*.py")) | set((V1 / "templates").glob("*"))
    files |= set(HERE.glob("*.py")) | set((HERE / "templates").glob("*.tmpl"))
    files = sorted(f for f in files if f.exists() and f.is_file())
    sums = [(v1.sha(f), str(f.relative_to(ROOT))) for f in files]
    (HERE / "SHA256SUMS.txt").write_text("".join(f"{h}  {p}\n" for h, p in sums))
    nonfinite = [k for k, v in REG.items() if isinstance(v["value"], float) and not math.isfinite(v["value"])]
    gate("registry: every numeric value is finite and every value carries a source path", not nonfinite and all(v.get("src") for v in REG.values()), len(REG))
    master = dict(schema="v2_master_metrics/1", n_metrics=len(REG), metrics={k: v["value"] for k, v in REG.items()}, sources={k: v["src"] for k, v in REG.items()},
                  tables=tables, notes=NOTES, gates=GATES, source_modes=SRC_MODE, environment=env, checksums={p: h for h, p in sums})
    txt = json.dumps(master, indent=1, default=str)
    assert not re.search(r"\b(NaN|Infinity|-Infinity)\b", txt), "non-finite value in v2_master_metrics.json"
    (HERE / "v2_master_metrics.json").write_text(txt)
    L = ["# PROVENANCE MANIFEST — Working Paper v2.0 (auto-generated by verify_v2_provenance.py)", "",
         f"- registry: **{len(REG)}** metrics, each with its source path (`v2_master_metrics.json` → `sources`)",
         f"- cross-phase consistency checks: **{len(CHECKS)}** ({n_v1_checks} inherited from v1.0.1 + {n_new} new), all passed",
         f"- acceptance gates: **{len(GATES)}**, all passed", "",
         "## Source modes", ""] + [f"- **{k}**: {v}" for k, v in SRC_MODE.items()] + ["",
         "## Acceptance gates", "", "| # | gate | detail |", "|:---:|:---|:---|"]
    L += [f"| {i + 1} | {x['name']} | {x['detail'][:120]} |" for i, x in enumerate(GATES)]
    L += ["", "## Cross-phase checks", "", "| # | check | values | max rel. diff | tolerance | note |", "|:---:|:---|:---|:---:|:---:|:---|"]
    for i, c in enumerate(CHECKS):
        L.append(f"| {i + 1} | {c['name']} | " + "; ".join(f"{k} = {v:.12g}" for k, v in c["values"].items()) + f" | {c['max_rel_diff']:.2e} | {c['tol']:.1e} | {c['note']} |")
    L += ["", "## Auditor notes (anomalies and caveats, not hidden)", ""] + [f"- {n}" for n in NOTES]
    L += ["", "## Environment", "", "```", json.dumps(env, indent=1), "```", "", f"## Hashed sources ({len(sums)} files; see SHA256SUMS.txt)", ""]
    L += [f"- `{p}`  `{h[:16]}…`" for h, p in sums]
    (HERE / "PROVENANCE_MANIFEST.md").write_text("\n".join(L) + "\n")
    print(f"[v2-provenance] {len(REG)} metrics, {len(CHECKS)} cross-phase checks ({n_v1_checks} v1 + {n_new} new) passed, {len(GATES)} gates, "
          f"{len(zrows)} z rows ({zc}), {len(sums)} files hashed")


if __name__ == "__main__":
    main()
