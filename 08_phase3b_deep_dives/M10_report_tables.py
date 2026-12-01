#!/usr/bin/env python3
"""Render every table of REPORT_OH10_CUSCUTON_BOUNCE.md (written to results/M10_tables.md) and every number of the report text
(placeholders {{key}} / {{TABLE:X}} in M10_report_template.md) directly from results/M10_results.json.  No number is typed by hand:
values() below only reads and formats JSON entries (and derives PASS/FAIL words from them)."""
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "M10_results.json").read_text())
P1, P2, P3, P4, P5 = (R.get(k, {}) for k in ("part1", "part2", "part3", "part4", "part5"))
VD = R.get("verdict", {})
M_GEV = 1.220890e19 / math.sqrt(8 * math.pi)


def f(x, fmt="{:.3g}"):
    if x is None:
        return "—"
    if isinstance(x, str):
        try:
            x = float(x)
        except ValueError:
            return x
    if isinstance(x, bool):
        return "ใช่" if x else "ไม่"
    if isinstance(x, float) and not math.isfinite(x):
        return "∞" if x > 0 else "—"
    return fmt.format(x)


def e(x, d=2):
    return f(x, "{:.%de}" % d)


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def tex(s):
    """sympy string -> compact inline math (only cosmetic replacements)."""
    if s is None:
        return "—"
    s = str(s)
    for a_, b_ in (("Derivative(a(t), t)", "ADOT"), ("Pd(t)", "PHIDOT"), ("mu2(t)", "m"), ("a(t)", "a"), ("g2(t)", "g2"), ("c2(t)", "c2"), ("kappa", "KAPPA")):
        s = s.replace(a_, b_)
    s = s.replace("**", "^").replace("*", "\\,").replace("mu2_eff", "MUEFF").replace("Hdot_bg", "HDBG").replace("Hdot", "\\dot H")
    s = re.sub(r"\b([gc])([12])\b", lambda m_: m_.group(1) + "_" + m_.group(2), s)
    s = s.replace("ADOT", "\\dot a").replace("PHIDOT", "\\dot\\Phi").replace("KAPPA", "\\kappa")
    s = re.sub(r"\bm\b", lambda m_: "\\mu^2", s)
    s = s.replace("MUEFF", "\\mu^2_{\\rm eff}").replace("HDBG", "\\dot H_{\\rm bg}")
    return f"${s}$"


T = {}


def table(name, lines):
    if lines:
        T[name] = "\n".join(lines) + "\n"


EBS = [k for k in ("1e+14", "1e+15") if k in P4.get("cycles", {})]

# ------------------------------------------------------------------ B0: covariant -> ADM identity
cv = P1.get("covariant", {})
if cv:
    L = ["| $t$ | $\\lvert R-(R_3+K_{ij}K^{ij}-K^2+2\\nabla(nK)-2\\nabla a)\\rvert$ | $\\lvert -X_c-(u^2-N^2w)/N^2\\rvert$ | $\\lvert\\sqrt{-g}-N\\sqrt h\\rvert$ | "
         "$\\lvert\\sqrt{-g}L_{\\rm cov}-L_{\\rm ADM}-\\partial_\\mu J^\\mu\\rvert$ | $\\sqrt{-g}L_{\\rm cov}$ | $-X_c$ |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for r in cv["rows"]:
        L.append(f"| {r['t']:+.3f} | {e(r['R_identity'], 1)} | {e(r['X_identity'], 1)} | {e(r['sqrtg'], 1)} | **{e(r['full_Lagrangian'], 1)}** | {f(r['Lcov'], '{:+.6f}')} | {f(r['minus_Xc'], '{:.6f}')} |")
    table("B0", L)

# ------------------------------------------------------------------ B1: background residuals
bgd = P1.get("background", {})
if bgd:
    L = ["| $t/t_B$ | Friedmann | Raychaudhuri | cuscuton constraint | Φ-EOM | $\\dot H$ | $\\dot\\Phi^2$ | $\\dot\\phi_c$ |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for r in bgd["residuals"]:
        L.append(f"| {r['t']:+.6f} | {e(r['friedmann'], 1)} | {e(r['raychaudhuri'], 1)} | {e(r['cuscuton'], 1)} | {e(r['phi_eom'], 1)} | {f(r['Hdot'], '{:+.5f}')} | "
                 f"{f(r['Pd2'], '{:.5f}')} | {f(r['phic_dot'], '{:.12f}')} |")
    table("B1", L)
    cu = bgd.get("cusp", {})
    L = ["| กรณี | $t/t_B$ | $\\dot\\phi_c$ | $X_c$ | หมายเหตุ |", "|:---|:---:|:---:|:---:|:---|"]
    for r in cu.get("at_Hdot_zero", []):
        L.append(f"| reconstruction ($\\phi_c=t$), $\\dot H=0$ | {r['t'][:14]} | {f(r['phic_dot'], '{:.12f}')} | −1 | $\\dot\\Phi^2$ = {f(r['Pd2'], '{:.5f}')}, $\\mu^2$ = {f(r['mu2'], '{:.5f}')} |")
    L.append(f"| reconstruction, min บน $[-20,20]$ | — | {f(cu.get('profile_min_phidot'), '{:.12f}')} | — | ไม่มี cusp |")
    for r in cu.get("constant_mu", []):
        L.append(f"| $\\mu$ คงที่ (Boruah et al.) | {r['t']} | {e(r['phic_dot'])} | {e(r['X_c'])} | $\\dot\\phi_c\\to0$ เมื่อกลับสู่ GR (cusp ของ $\\sqrt{{-X}}$) |")
    table("B2", L)

# ------------------------------------------------------------------ Q: quadratic sector + C2
qd = P2.get("quadratic", {})
c2 = P2.get("C2", {})
if qd:
    bp = qd.get("bounce_point", {})
    L = ["| ปริมาณ | C1 (cuscuton มาตรฐาน) | C2 (extended, หลังเงื่อนไข 0-DOF) |", "|:---|:---|:---|",
         f"| det ของ kernel constraint $3\\times3$ | {tex(qd.get('det'))} | {tex(c2.get('det'))} |",
         f"| $G_S$ | {tex(qd.get('GS'))} | $G_S^{{\\rm C1}}(\\mu^2\\to\\mu^2_{{\\rm eff}})$ (ผลต่าง = {tex(c2.get('GS_minus_GS1_eff'))}) |",
         f"| $F_S$ ที่ $H=0$ | {tex(bp.get('FS_H0'))} | $F_S^{{\\rm C1}}(\\mu^2_{{\\rm eff}})$ + {tex(c2.get('FS_minus_FS1_eff'))} |",
         f"| $c_s^2(k\\to0)$ ที่ $H=0$ | {tex(bp.get('cs2_IR_H0'))} | {tex(c2.get('cs2_IR_H0'))} |",
         f"| $c_s^2(k\\to\\infty)$ ที่ $H=0$ | {tex(bp.get('cs2_UV_H0'))} | {tex(c2.get('cs2_UV_H0'))} |",
         f"| $c_s^2(\\infty)-1$ ที่ $H=0$ | {tex(bp.get('cs2_UV_minus_1'))} $>0$ | {tex(c2.get('cs2_UV_minus_1'))} $>0$ |",
         f"| $c_s^2(\\infty)$ ที่ขอบหน้าต่างเสถียร ($\\mu^2\\to6\\dot H$) | {bp.get('cs2_UV_at_window_edge')} (ค่าต่ำสุด) | เท่ากัน |",
         f"| เงื่อนไข 0 extra DOF | อัตโนมัติ | " + ", ".join(tex(f"{k_} = {v_}".replace("Derivative(a(t), t)/a(t)", "H").replace("(t)", "")) for k_, v_ in c2.get("conditions", {}).items()) + " |"]
    table("Q", L)

# ------------------------------------------------------------------ S2: stability scan
s2, s2b = P2.get("s2", {}), P2.get("s2_2x", {})
if s2:
    L = ["| grid ($t\\times k$) | $\\min G_S$ | $\\min F_S$ | $\\min c_s^2$ (ที่ $t,k$) | $\\max c_s^2$ (ที่ $t,k$) | สัดส่วน $c_s^2>1$ (ทั้งหมด / $\\lvert t\\rvert\\le2$) | $\\min\\hat\\Delta$ |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for s_ in (s2, s2b):
        if s_:
            L.append(f"| {s_['nt']}×{s_['nk']} | {f(s_['GS_min'], '{:.6f}')} | {f(s_['FS_min'], '{:.6f}')} | {f(s_['cs2_min'], '{:.5f}')} ({s_['at_cs2_min'][0]:+.2f}, {e(s_['at_cs2_min'][1], 1)}) | "
                     f"**{f(s_['cs2_max'], '{:.5f}')}** ({s_['at_cs2_max'][0]:+.3f}, {e(s_['at_cs2_max'][1], 1)}) | {f(s_['superluminal_fraction'], '{:.3f}')} / "
                     f"{f(s_['superluminal_fraction_bounce'], '{:.3f}')} | {e(s_['Dhat_min'])} |")
    table("S2", L)
    L = ["| $k/k_B$ | " + " | ".join(e(k_, 0) for k_ in s2.get("ks_sample", [])) + " |", "|:---:|" + ":---:|" * len(s2.get("ks_sample", [])),
         "| $c_s^2(t=0)$ | " + " | ".join(f(v, "{:.5f}") for v in s2.get("cs2_t0", [])) + " |"]
    table("S2b", L)

# ------------------------------------------------------------------ FD
L = ["| อันดับ | configuration | time nodes × spatial | $h$ | FD covariant ($h$) | FD ($h/2$) | Richardson | สูตร SymPy | rel. ($h$) | rel. (Richardson) |",
     "|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
cfg = {"fd2": "หนึ่งโหมด $k=1$", "fd3": "สามเหลี่ยม (1,0,0),(0,1,0),(−1,−1,0)", "fd4": "quadrilateral Q1 + ฟิลด์ constraint ชั้นสอง", "fd4_2x": "Q1, time nodes ×2"}
for k_ in ("fd2", "fd3", "fd4", "fd4_2x"):
    fd = P2.get(k_)
    if fd:
        L.append(f"| $S^{{({fd['order']})}}$ | {cfg[k_]} | {fd['nodes']} × {fd['Ns']}² | {e(fd['h'], 0)} | {fd['FD_h'][:18]} | {fd['FD_h2'][:18]} | {fd['FD_richardson'][:18]} | "
                 f"{fd['formula'][:18]} | {e(fd['rel_h'], 1)} | **{e(fd['rel'], 1)}** |")
table("FD", L)

# ------------------------------------------------------------------ REG: regularity
L = ["| จุด | vertex | $\\lvert V\\rvert$ scale | principal part สูงสุด (ลำดับ 1..6) | สัมพัทธ์ | local slope ต่ำสุด (1 = analytic) |", "|:---|:---:|:---:|:---:|:---:|:---:|"]
for lab, key in (("S3", "regularity3"), ("S4 (Q1)", "regularity4")):
    for nm, v in P2.get(key, {}).items():
        L.append(f"| {nm} ($t$ = {v['t'][:12]}) | {lab} | {e(v['max_abs_V'])} | {e(v['max_principal_part'], 1)} | {e(v['principal_rel'], 1)} | {f(v.get('min_slope'), '{:+.3f}')} |")
cr = P3.get("constraint_regularity", {})
for nm, v in cr.items():
    L.append(f"| {nm} | $\\alpha,\\psi,\\pi$ coefficients, GM, OM ($k=1$) | — | — | {e(v['max_principal_rel'], 1)} | — |")
table("REG", L)
w = P2.get("ward", [])
if w:
    L = ["| $t$ | $3c_0$ | $\\dot c_1$ | $\\ddot c_2$ | $\\lvert3c_0-\\dot c_1+\\ddot c_2\\rvert/\\max$ |", "|:---:|:---:|:---:|:---:|:---:|"]
    for r in w:
        L.append(f"| {r['t']:+.2f} | {e(r['three_c0'], 4)} | {e(r['dc1'], 4)} | {e(r['d2c2'], 4)} | {e(r['rel'], 1)} |")
    table("W", L)

# ------------------------------------------------------------------ LAM: strong coupling
sc, sc2 = P2.get("strong_coupling", {}), P2.get("strong_coupling_2x", {})
if sc:
    L = ["| $E_B$ [GeV] | $\\mu=M/H_B$ | $H_B$ [GeV] | $\\min_{\\lvert t\\rvert\\le2}\\Lambda^{(3)}/H_B$ (t) | $\\min\\Lambda^{(4)}/H_B$ (t) | $\\Lambda^{(3)}(0)/H_B$ | "
         "$\\Lambda_{\\min}$ [GeV] | $T_b/\\Lambda_{\\min}$ | $\\ge10H_B$ | นอก bounce $\\Lambda\\ge10\\lvert H\\rvert$ | $E_{\\rm IR}/H_B$ |", "|:---:|" + ":---:|" * 10]
    for k_, r in sc["EB"].items():
        L.append(f"| {k_} | {e(r['mu'])} | {e(r['H_B_GeV'])} | {f(r['min_L3_bounce'], '{:.3f}')} ({r['t_min_L3']:+.2f}) | {f(r['min_L4_bounce'], '{:.3f}')} ({r['t_min_L4']:+.2f}) | "
                 f"{f(r['L3_t0'], '{:.2f}')} | {e(r['Lambda_min_GeV'])} | {f(r['T_b_over_Lambda'], '{:.3g}')} | {'PASS' if r['pass_10HB'] else '**FAIL**'} | "
                 f"{'PASS' if r['pass_far_10H'] else 'FAIL'} | {e(r['E_IR3_over_HB'], 1)} |")
    table("LAM", L)
    L = ["| ปริมาณ | grid 1× | grid 2× |", "|:---|:---:|:---:|",
         f"| grid ($t\\times E$) | {sc['nt']}×{sc['nE']} | {sc2.get('nt', '—')}×{sc2.get('nE', '—')} |",
         f"| $E_{{B,\\max}}^{{(3)}}$ [GeV] ($\\min_{{\\lvert t\\rvert\\le2}}\\Lambda^{{(3)}}\\ge10H_B$) | **{e(sc['EBmax3'], 4)}** | {e(sc2.get('EBmax3'), 4)} |",
         f"| $E_{{B,\\max}}^{{(4)}}$ [GeV] | **{e(sc['EBmax4'], 4)}** | {e(sc2.get('EBmax4'), 4)} |",
         f"| นอก bounce ($\\Lambda\\ge10\\lvert H(t)\\rvert$): $E_{{B,\\max}}^{{(3)}}$, $E_{{B,\\max}}^{{(4)}}$ | {e(sc['EBmax3_far'])}, {e(sc['EBmax4_far'])} | {e(sc2.get('EBmax3_far'))}, {e(sc2.get('EBmax4_far'))} |",
         f"| ตามตัวอักษร $\\min_{{t\\in[-20,20]}}\\Lambda\\ge10H_B$: (3), (4) | {e(sc['EBmax3_global'])}, {e(sc['EBmax4_global'])} | {e(sc2.get('EBmax3_global'))}, {e(sc2.get('EBmax4_global'))} |",
         f"| slope IR / UV ของ $g_3(E)$ | {f(sc['slope3_IR'], '{:+.3f}')} / {f(sc['slope3_UV'], '{:+.3f}')} | {f(sc2.get('slope3_IR'), '{:+.3f}')} / {f(sc2.get('slope3_UV'), '{:+.3f}')} |",
         f"| slope IR / UV ของ $g_4(E)$ | {f(sc['slope4_IR'], '{:+.3f}')} / {f(sc['slope4_UV'], '{:+.3f}')} | {f(sc2.get('slope4_IR'), '{:+.3f}')} / {f(sc2.get('slope4_UV'), '{:+.3f}')} |",
         f"| $C_3^{{\\rm IR}}$ ($g_3\\to C_3/E$), $C_4^{{\\rm IR}}$ ($g_4\\to C_4$) | {e(sc['C3_IR'], 4)}, {e(sc['C4_IR'], 4)} | {e(sc2.get('C3_IR'), 4)}, {e(sc2.get('C4_IR'), 4)} |",
         f"| $C_3^{{\\rm UV}}$ ($g_3\\to C E^{{4}}$), $C_4^{{\\rm UV}}$ ($g_4\\to CE^8$) | {e(sc['C3_UV'], 4)}, {e(sc['C4_UV'], 4)} | {e(sc2.get('C3_UV'), 4)}, {e(sc2.get('C4_UV'), 4)} |"]
    table("LAM2", L)
    r16 = sc["EB"].get("1e+16") or list(sc["EB"].values())[-1]
    if "profile_t" in r16:
        L = ["| $t/t_B$ | " + " | ".join(f"{x:g}" for x in r16["profile_t"]) + " |", "|:---:|" + ":---:|" * len(r16["profile_t"]),
             "| $\\Lambda^{(3)}/H_B$ | " + " | ".join(f(x, "{:.3g}") for x in r16["L3_profile"]) + " |",
             "| $\\Lambda^{(4)}/H_B$ | " + " | ".join(f(x, "{:.3g}") for x in r16["L4_profile"]) + " |",
             "| $10\\lvert H\\rvert/H_B$ | " + " | ".join(f(10 * x, "{:.3g}") for x in r16["absH_profile"]) + " |"]
        table("LAMt", L)

# ------------------------------------------------------------------ MA: matter
ma = P3.get("matter", {})
if ma:
    L = ["| ของไหลทดสอบ | $k$ | จุด | $\\Delta$ (DOP853) | $\\Delta$ (Radau) | local order | $\\lvert\\Delta(t_*+10^{-6})-\\Delta(t_*-10^{-6})\\rvert$ | $\\max_t\\lvert\\Delta\\rvert$ | สถานะ |",
         "|:---|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for key, v in ma["matter"].items():
        for nm, x in v["at"].items():
            L.append(f"| $P=Y^{{{v['m']}}}$ ($w$ = {f(v['w'], '{:.4f}')}) | {f(v['k'], '{:g}')} | {nm} | {f(x['Delta'], '{:+.8e}')} | {f(x['Delta_Radau'], '{:+.8e}')} | "
                     f"{f(x['local_order'][-1], '{:+.1e}')} | {e(x['jump_at_1em6'], 1)} | {e(v['max_abs_Delta'])} | {x['verdict']} |")
    table("MA", L)
    L = ["| $k$ | $\\max\\lvert\\Phi\\rvert$ | $\\max\\lvert\\Psi\\rvert$ | $\\max\\lvert\\Phi+\\Psi\\rvert$ (Weyl) | $\\max\\lvert\\delta N\\rvert$ | $\\max\\lvert\\zeta\\rvert$ | "
         "$\\Phi,\\Psi$ ที่ $t=0$ | $\\Phi,\\Psi$ ที่ $\\dot H=0$ (+) |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for key, v in ma["potentials"].items():
        a0 = v["at"].get("t=0", {}); a1 = v["at"].get("Hdot=0 (+)", {})
        L.append(f"| {key[2:]} | {e(v['max_abs_Phi'], 3)} | {e(v['max_abs_Psi'], 3)} | {e(v['max_abs_PhiPlusPsi'], 3)} | {e(v['max_abs_dN'], 3)} | {e(v['max_abs_zeta'], 3)} | "
                 f"{f(a0.get('Phi'), '{:+.4e}')}, {f(a0.get('Psi'), '{:+.4e}')} | {f(a1.get('Phi'), '{:+.4e}')}, {f(a1.get('Psi'), '{:+.4e}')} |")
    table("POT", L)

# ------------------------------------------------------------------ FN: f_NL
fn = P3.get("fnl", {})
if fn:
    L = ["| รูปทรง | $\\kappa=k/k_B$ | $t_e$=10 | $t_e$=20 | $t_e$=40 | boundary term (max) | rel. spread | $\\hat P_\\zeta(t_e=20)$ | $\\max\\lvert f\\rvert\\sqrt{A_s}$ |",
         "|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for key, v in fn.items():
        if "@" not in key:
            continue
        s_, kap = key.split("@kappa=")
        rw = v["rows"]
        bmax = max(abs(r["fNL_boundary"]) for r in rw.values())
        L.append(f"| {s_} | {kap} | {f(rw['10']['fNL_total'], '{:+.6g}')} | {f(rw['20']['fNL_total'], '{:+.6g}')} | {f(rw['40']['fNL_total'], '{:+.6g}')} | {e(bmax, 1)} | "
                 f"{e(v['rel_spread'], 1)} | {e(rw['20']['P_hat'], 3)} | {e(v['fNL_sqrtP'], 1)} |")
    table("FN", L)
    a_ = fn.get("asym", {})
    if a_:
        L = ["| $t_e$ | " + " | ".join(f"{x:g}" for x in a_["t_e"]) + " | fit $f_\\infty$ | Richardson (คู่สุดท้าย) |", "|:---:|" + ":---:|" * (len(a_["t_e"]) + 2),
             "| $f_{\\rm NL}^{\\rm equil}(\\kappa=0.003)$ | " + " | ".join(f(x, "{:+.5f}") for x in a_["fNL"]) + f" | **{f(a_['fit']['f_inf'], '{:+.5f}')}** | {f(a_['richardson'][-1], '{:+.5f}')} |"]
        table("FNA", L)

# ------------------------------------------------------------------ TR: transfers
tr = P3.get("transfers", {})
if tr:
    L = ["| ปริมาณ | ค่า | Radau | หมายเหตุ |", "|:---|:---:|:---:|:---|"]
    for k_, v in tr.get("zeta_transfer", {}).items():
        L.append(f"| $T_\\zeta-1$ ($k$ = {k_}, $t$: −20 → +20) | {e(v['T_minus_1'], 2)} | {e(v['T_Radau'] - 1, 2)} | $(T_\\zeta-1)/k^2$ = {f(v['T_minus_1'] / float(k_)**2, '{:.1f}')}; Wronskian {e(v['wronskian'], 1)} |")
    for k_, v in tr.get("chi", {}).items():
        L.append(f"| χ: $n_s$ ก่อน / หลัง bounce (เป้า {k_}, κ = {f(v['kappa'], '{:.6f}')}) | {f(v['ns_before'], '{:.5f}')} / **{f(v['ns_after'], '{:.5f}')}** | "
                 f"{f(v['ns_after_Radau'], '{:.5f}')} | Wronskian {e(v['wronskian'], 1)}; $\\nu^2$ = {tex(v['nu2'])} |")
    c2t = tr.get("c2", {})
    if c2t:
        L.append(f"| $f_{{\\rm NL}}^{{\\rm local}}$ (conversion C2, $r\\to1$) | {f(c2t['fnl_r1'], '{:+.4f}')} | — | {tex(c2t['fnl_r'])} |")
    te = tr.get("tensor", {})
    if te:
        L.append(f"| $I_3=\\int k^3n_k\\,dk$ (60 / 120 จุด) | {f(te['I3_60'], '{:.8e}')} | — | 120 จุด: {f(te['I3_120'], '{:.8e}')} |")
        for k_, v in te.get("check", {}).items():
            L.append(f"| $n_k$ ($k$ = {k_}) | {e(v['DOP853'], 5)} | {e(v['Radau'], 5)} | rel {e(v['rel_radau'], 1)} |")
    table("TR", L)

# ------------------------------------------------------------------ CY: cycles + plug-in
cy = P4.get("cycles", {})
if cy:
    L = ["| $E_B$ [GeV] | $T_{\\rm rh}$ [GeV] | $\\Lambda_{\\min}$ [GeV] | วัฏจักร | $\\Delta N_{\\rm cyc}$ | spread | Radau rel | rtol 1e-13 rel | constraint max | ln(aH) โต | ln shear | คาบ [Gyr] | $T_{\\rm rh}/T_c^{\\rm EW}$ |",
         "|:---:|" + ":---:|" * 12]
    for k_, c in cy.items():
        s_ = c["summary"]
        L.append(f"| {k_} | {e(s_['T_rh_mean_GeV'], 3)} | {e(c['T_rh_ceiling_GeV'])} | {s_['ncyc']} | {f(s_['dN_cycle_mean'], '{:.8f}')} | {e(s_['dN_cycle_spread'], 1)} | "
                 f"{e(abs(c['radau']['dN_cycle_mean'] / s_['dN_cycle_mean'] - 1), 1)} | {e(abs(c['tight']['dN_cycle_mean'] / s_['dN_cycle_mean'] - 1), 1)} | {e(s_['constraint_max'], 1)} | "
                 f"{f(s_['ln_aH_growth_contraction'], '{:.2f}')} | {f(s_['ln_shear_suppression'], '{:.1f}')} | {f(s_['dt_cycle_Planck'] * 6.582119569e-25 / M_GEV / 3.156e16, '{:.1f}')} | "
                 f"{e(s_['T_rh_mean_GeV'] / 159.5, 2)} |")
    table("CY", L)
pl = P4.get("plugin", {})
if pl:
    L = ["| $E_B$ | วัฏจักร | $\\max\\Omega_{\\rm fluids}$ ที่ทางเข้า | $\\max\\Omega_\\sigma$ | constraint max DOP853 (rtol 1e-14) / Radau (rtol 5e-14) | $\\dot\\phi_c$ min / max | "
         "$\\max\\lvert\\Delta\\ln a/\\Delta\\ln a_{\\rm module}-1\\rvert$ | bounce ทุกวัฏจักร |", "|:---:|" + ":---:|" * 7]
    for k_, v in pl.items():
        L.append(f"| {k_} | {len(v['cycles'])} | {e(max(r['Om_fluids'] for r in v['cycles']), 1)} | {e(max(r['Om_sig'] for r in v['cycles']), 1)} | "
                 f"{e(v['constraint_max'], 1)} / {e(v.get('constraint_max_Radau'), 1)} | "
                 f"{f(v['phidot_c_min'], '{:.10f}')} / {f(v['phidot_c_max'], '{:.10f}')} | {e(v['dlna_dev_max'], 1)} | {'ใช่' if v['all_bounce'] else '**ไม่**'} |")
    table("PL", L)
    k0 = list(pl)[0]
    L = ["| $\\Omega_r$ ที่ทางเข้า | $\\Omega_\\sigma$ ที่ทางเข้า | bounce | $\\dot\\phi_c$ min / max | constraint max DOP853 / Radau | $\\Delta\\ln a$ (DOP853 / Radau) | $\\Omega_\\sigma$ ที่ทางออก | "
         "$\\dot\\Phi_{\\rm exit}/\\dot\\Phi_{\\rm bg}-1$ |", "|:---:|" + ":---:|" * 7]
    for r in pl[k0]["stress"]:
        L.append(f"| {f(r['Om_r'], '{:g}')} | {f(r['Om_sig'], '{:g}')} | {'ใช่' if r['bounce'] else '**ไม่**'} | {f(r['phidot_c_min'], '{:.6f}')} / {f(r['phidot_c_max'], '{:.6f}')} | "
                 f"{e(r['constraint_max'], 1)} / {e(r.get('constraint_Radau'), 1)} | {f(r['dlna'], '{:.10f}')} / {f(r['dlna_Radau'], '{:.10f}')} | {e(r['Om_sig_exit'], 3)} | {e(r['Pd_exit_rel'], 3)} |")
    table("PLS", L)

# ------------------------------------------------------------------ GW
gw = P4.get("gw", {})
if gw:
    L = ["| $E_B$ | $\\Omega_{\\rm GW}h^2$ (1 bounce) | $f_{\\rm peak}$ [Hz] | Regime A: bounce พังที่ m | Regime B: $\\Omega^\\infty/\\Omega_1$ | Regime B $\\Omega^\\infty h^2$ | "
         "$\\Delta N_{\\min}$ (GW / Tolman) | $\\lambda_{\\rm past}$ [s] | $r_{\\rm relic}$ |", "|:---:|" + ":---:|" * 8]
    for k_, g in gw.get("budget", {}).items():
        ra = gw["regimeA"][k_]; rb = gw["regimeB"][k_]; dm = gw["dNmin"][k_]; bg_ = gw["bgv"][k_]; rl = gw["relic"][k_]
        L.append(f"| {k_} | {e(g['OmGW_h2'])} | {e(g['f_peak_Hz'])} | {ra['m_bounce_fails']} | {f(rb['rows'][-1]['I3_ratio'], '{:.12f}')} | {e(num(rb['after_m']['inf']))} | "
                 f"{f(dm['dN_min'], '{:.3f}')} ({f(dm['dN_min_GW'], '{:.3f}')} / {f(dm['dN_min_Tolman'], '{:.3f}')}) | {e(bg_['lambda_past_actual_s'])} | {e(rl['r_relic'], 1)} |")
    table("GW", L)

# ------------------------------------------------------------------ LT: late time
lt = P1.get("late_time", {})
if lt:
    L = ["| $E_B$ [GeV] | $H_B$ [GeV] | $t_0/t_B$ | $\\log_{10}\\mu^2(t_0)$ | ขอบเขต $\\lvert G_{\\rm eff}/G_N-1\\rvert,\\lvert\\gamma-1\\rvert,\\lvert\\beta-1\\rvert$ | $\\eta_{\\rm WEP}$ |", "|:---:|" + ":---:|" * 5]
    for k_, v in lt["EB"].items():
        L.append(f"| {k_} | {e(v['H_B_GeV'])} | {e(v['t0_over_tB'])} | {f(v['log10_mu2_t0'], '{:.4e}')} | $<10^{{{f(v['log10_mu2_t0'], '{:.3e}')}}}$ | {f(v['eta_WEP'], '{:g}')} (minimal) |")
    L.append("")
    L.append("| $t/t_B$ | " + " | ".join(f"{e_['t']:g}" for e_ in lt["edges"]) + " |")
    L.append("|:---:|" + ":---:|" * len(lt["edges"]))
    L.append("| $\\log_{10}(\\mu^2/H^2)$ | " + " | ".join(f(e_.get("log10_mu2_over_H2"), "{:.1f}") for e_ in lt["edges"]) + " |")
    L.append("| $V_c/3H^2$ (quadrature 40 หลัก) | " + " | ".join(e(e_["Vc_over_3H2"], 1) for e_ in lt["edges"]) + " |")
    table("LT", L)

# ------------------------------------------------------------------ H2H, SC, CV
hh = P5.get("head_to_head", [])
if hh:
    L = ["| ประเด็น | LQC (M6/M7) | DHOST Ia + γ-crossing (M8/M9) | Cuscuton C1/C2 (M10) |", "|:---|:---|:---|:---|"]
    for r in hh:
        L.append(f"| {r['item']} | {r['LQC']} | {r['DHOST']} | {r['cuscuton']} |")
    table("H2H", L)
scr = P5.get("scorecard", [])
if scr:
    L = ["| หมวด | ปริมาณ | ทำนาย | ข้อมูล / เกณฑ์ | z | สถานะ | หมายเหตุ |", "|:---|:---|:---:|:---:|:---:|:---:|:---|"]
    for r in scr:
        p_ = r["prediction"]
        ps = f(p_, "{:.4g}") if isinstance(p_, (int, float)) and not isinstance(p_, bool) else str(p_)
        st = r["status"]
        st = f"**{st}**" if st in ("FALSIFIED", "PATHOLOGY") else st
        L.append(f"| {r['category']} | {r['quantity']} | {ps} | {r['observation']} | {f(r['z'], '{:+.2f}') if r['z'] is not None else '—'} | {st} | {r.get('note', '')} |")
    table("SC", L)
cvv = P5.get("convergence", [])
if cvv:
    L = ["| รายการ | ค่า a | ค่า b | rel. | หมายเหตุ |", "|:---|:---:|:---:|:---:|:---|"]
    for r in cvv:
        L.append(f"| {r['item']} | {f(r['value_a'], '{:.10g}')} | {f(r['value_b'], '{:.10g}')} | {e(r['rel'], 1)} | {r.get('note', '')} |")
    table("CV", L)


def values():
    V = {}
    bgd = P1.get("background", {})
    V["c1"] = str(bgd.get("c1", ""))[:14]; V["Vend"] = e(bgd.get("Vend"), 1); V["bg_res"] = e(bgd.get("max_residual"), 1); V["Pd2min"] = e(bgd.get("Pd2_min"), 3)
    rts = bgd.get("Hdot_roots", ["", ""])
    V["tr1"] = rts[0][:12]; V["tr2"] = rts[-1][:12]
    V["cov_res"] = e(P1.get("covariant", {}).get("max_residual"), 1)
    V["phimin"] = f(bgd.get("cusp", {}).get("profile_min_phidot"), "{:.12f}")
    ck = P1.get("clock", {})
    V["clock"] = tex(ck.get("phidot_reconstruction"))
    s2 = P2.get("s2", {})
    for k_ in ("GS_min", "FS_min"):
        V[k_] = f(s2.get(k_), "{:.5f}")
    V["cs2min"] = f(s2.get("cs2_min"), "{:.4f}"); V["cs2max"] = f(s2.get("cs2_max"), "{:.4f}"); V["Dhmin"] = e(s2.get("Dhat_min"))
    V["cs2max_t"] = f(s2.get("at_cs2_max", [None])[0], "{:+.2f}")
    V["slfrac"] = f(100 * num(s2.get("superluminal_fraction")), "{:.1f}"); V["slfracb"] = f(100 * num(s2.get("superluminal_fraction_bounce")), "{:.1f}")
    for k_ in ("fd2", "fd3", "fd4", "fd4_2x"):
        V[f"{k_}_rel"] = e(P2.get(k_, {}).get("rel"), 1); V[f"{k_}_relh"] = e(P2.get(k_, {}).get("rel_h"), 1)
    reg = [v["principal_rel"] for k_ in ("regularity3", "regularity4") for v in P2.get(k_, {}).values()]
    V["reg_max"] = e(max(reg), 1) if reg else "—"
    cr = P3.get("constraint_regularity", {})
    V["creg_max"] = e(max(v["max_principal_rel"] for v in cr.values()), 1) if cr else "—"
    w = P2.get("ward", [])
    V["ward"] = e(max(r["rel"] for r in w), 1) if w else "—"
    sc = P2.get("strong_coupling", {}); sc2 = P2.get("strong_coupling_2x", {})
    V["EBmax3"] = e(sc.get("EBmax3"), 3); V["EBmax4"] = e(sc.get("EBmax4"), 3); V["EBmax"] = e(sc.get("EBmax"), 3)
    V["EBmax3_2x"] = e(sc2.get("EBmax3"), 3); V["EBmax4_2x"] = e(sc2.get("EBmax4"), 3)
    V["EBmax3_glob"] = e(sc.get("EBmax3_global")); V["EBmax4_glob"] = e(sc.get("EBmax4_global"))
    V["EBfar3"] = e(sc.get("EBmax3_far")); V["EBfar4"] = e(sc.get("EBmax4_far"))
    V["sl3IR"] = f(sc.get("slope3_IR"), "{:+.3f}"); V["sl3UV"] = f(sc.get("slope3_UV"), "{:+.3f}"); V["sl4IR"] = f(sc.get("slope4_IR"), "{:+.3f}"); V["sl4UV"] = f(sc.get("slope4_UV"), "{:+.3f}")
    V["C3IR"] = e(sc.get("C3_IR"), 3); V["C3UV"] = e(sc.get("C3_UV"), 3); V["C4UV"] = e(sc.get("C4_UV"), 3); V["C4IR"] = e(sc.get("C4_IR"), 3)
    V["q_vs_c"] = ("**ไม่** เข้มกว่า" if num(sc.get("EBmax4")) >= num(sc.get("EBmax3")) else "**เข้มกว่า**")
    V["hot_all"] = ("ทุก $E_B$ ในตาราง ⇒ hot bounce ไม่ได้" if all(not r["hot_bounce_allowed"] for r in sc.get("EB", {}).values())
                    else "สำหรับบาง $E_B$ ⇒ hot bounce ได้เฉพาะ $E_B$ ที่ $T_b\\le\\Lambda_{\\min}$")
    for k_, r in sc.get("EB", {}).items():
        V[f"L3_{k_}"] = f(r["min_L3_bounce"], "{:.2f}"); V[f"L4_{k_}"] = f(r["min_L4_bounce"], "{:.2f}"); V[f"Lmin_{k_}"] = e(r["Lambda_min_GeV"])
        V[f"TbL_{k_}"] = f(r["T_b_over_Lambda"], "{:.3g}"); V[f"EIR_{k_}"] = e(r["E_IR3_over_HB"], 1)
    ma = P3.get("matter", {})
    V["matter_verdict"] = ma.get("verdict", "—")
    if ma:
        V["D2_0"] = f(ma["matter"].get("m=2,k=1", {}).get("at", {}).get("t=0", {}).get("Delta"), "{:+.6e}")
        V["D8_0"] = f(ma["matter"].get("m=8,k=1", {}).get("at", {}).get("t=0", {}).get("Delta"), "{:+.6e}")
        V["ord_max"] = e(max(abs(x["local_order"][-1]) for v in ma["matter"].values() for x in v["at"].values()), 1)
        V["weyl_max"] = e(max(v["max_abs_PhiPlusPsi"] for v in ma["potentials"].values()), 3)
    m2 = P3.get("matter_2x", {})
    V["matter_2x"] = e(abs(m2["b"] / m2["a"] - 1), 1) if m2 else "—"
    fn = P3.get("fnl", {})
    if fn:
        for key, v in fn.items():
            if "@" in key:
                s_, kap = key.split("@kappa=")
                V[f"fnl_{s_}_{kap}"] = f(v["rows"]["20"]["fNL_total"], "{:+.4g}"); V[f"fnlsp_{s_}_{kap}"] = e(v["rel_spread"], 1)
        a_ = fn.get("asym", {})
        V["fnl_inf"] = f(a_.get("fit", {}).get("f_inf"), "{:+.4f}"); V["fnl_rich"] = f((a_.get("richardson") or [None])[-1], "{:+.4f}")
        V["fnl_dev"] = e(a_.get("fit", {}).get("max_dev"), 1)
        V["fnl_te"] = ", ".join(f"{x:g}" for x in a_.get("t_e", []))
        pb = fn.get("perturbativity", {})
        V["pert_EBmax"] = e(pb.get("EBmax")); V["pert_max"] = e(max(pb.values())) if pb else "—"
        V["fsqA"] = e(fn.get("max_fNL_sqrtP"), 1)
        cc = fn.get("crosscheck", {})
        V["fnl_rad"] = e(max(v["rel_radau"] for v in cc.values()), 1) if cc else "—"
        V["fnl_res2"] = e(max(v["rel_res2"] for v in cc.values()), 1) if cc else "—"
        V["fnl_rtol"] = e(max(v["rel_rtol"] for v in cc.values()), 1) if cc else "—"
        bmax = max(abs(r["fNL_boundary"]) for k_, v in fn.items() if "@" in k_ for r in v["rows"].values())
        V["bnd_max"] = e(bmax, 1)
    tr = P3.get("transfers", {})
    ch = tr.get("chi", {})
    for k_, v in ch.items():
        V[f"ns_{k_}"] = f(v["ns_after"], "{:.5f}"); V[f"kap_{k_}"] = f(v["kappa"], "{:.6f}")
    zt = tr.get("zeta_transfer", {})
    V["zt_max"] = e(max(abs(v["T_minus_1"]) for v in zt.values()), 1) if zt else "—"
    V["zt_1e-3"] = e(zt.get("0.001", {}).get("T_minus_1"), 2); V["zt_k2"] = f(zt.get("0.001", {}).get("T_minus_1", float("nan")) / 1e-6, "{:.0f}")
    V["zt_k2b"] = f(zt.get("0.01", {}).get("T_minus_1", float("nan")) / 1e-4, "{:.0f}")
    V["chiW"] = e(max(v["wronskian"] for v in ch.values()), 1) if ch else "—"
    V["chiDR"] = e(max(abs(v["ns_after_Radau"] - v["ns_after"]) for v in ch.values()), 1) if ch else "—"
    V["fnl_loc"] = f(tr.get("c2", {}).get("fnl_r1"), "{:+.4f}")
    V["I3"] = f(tr.get("tensor", {}).get("I3_60"), "{:.6e}")
    for k_, c in P4.get("cycles", {}).items():
        s_ = c["summary"]
        V[f"dN_{k_}"] = f(s_["dN_cycle_mean"], "{:.6f}"); V[f"Trh_{k_}"] = e(s_["T_rh_mean_GeV"], 3); V[f"cons_{k_}"] = e(s_["constraint_max"], 1)
        V[f"aH_{k_}"] = f(s_["ln_aH_growth_contraction"], "{:.2f}"); V[f"per_{k_}"] = f(s_["dt_cycle_Planck"] * 6.582119569e-25 / M_GEV / 3.156e16, "{:.1f}")
        V[f"Lc_{k_}"] = e(c["T_rh_ceiling_GeV"]); V[f"shear_{k_}"] = f(s_["ln_shear_suppression"], "{:.1f}")
    for k_, v in P4.get("plugin", {}).items():
        V[f"plc_{k_}"] = e(v["constraint_max"], 1); V[f"plmin_{k_}"] = f(v["phidot_c_min"], "{:.6f}"); V[f"plmax_{k_}"] = f(v["phidot_c_max"], "{:.6f}")
        V[f"pldl_{k_}"] = e(v["dlna_dev_max"], 1); V[f"plcR_{k_}"] = e(v.get("constraint_max_Radau"), 1); V[f"plDR_{k_}"] = e(v.get("dlna_DOP_vs_Radau"), 1)
        st = v["stress"]
        V[f"plsmin_{k_}"] = f(min(r["phidot_c_min"] for r in st), "{:.4f}"); V[f"plsmax_{k_}"] = f(max(r["phidot_c_max"] for r in st), "{:.4f}")
        V[f"plsb_{k_}"] = "ใช่" if all(r["bounce"] for r in st) else "ไม่"
    gw = P4.get("gw", {})
    for k_, g in gw.get("budget", {}).items():
        V[f"Om_{k_}"] = e(g["OmGW_h2"]); V[f"fpk_{k_}"] = e(g["f_peak_Hz"])
        V[f"mfail_{k_}"] = str(gw["regimeA"][k_]["m_bounce_fails"]); V[f"dNmin_{k_}"] = f(gw["dNmin"][k_]["dN_min"], "{:.3f}")
        V[f"lam_{k_}"] = e(gw["bgv"][k_]["lambda_past_actual_s"]); V[f"Binf_{k_}"] = e(num(gw["regimeB"][k_]["after_m"]["inf"]))
    V["r_relic"] = e(gw.get("relic_r"), 1)
    lt = P1.get("late_time", {})
    if lt:
        ks = list(lt["EB"])
        V["lmu_t0"] = f(lt["EB"][ks[0]]["log10_mu2_t0"], "{:.3e}"); V["lmu_t0_hi"] = f(lt["EB"][ks[-1]]["log10_mu2_t0"], "{:.3e}")
    c2 = P2.get("C2", {})
    V["c2_cond"] = ", ".join(tex(f"{k_} = {v_}".replace("Derivative(a(t), t)/a(t)", "H").replace("(t)", "")) for k_, v_ in c2.get("conditions", {}).items())
    V["c2_dF"] = tex(c2.get("FS_minus_FS1_eff"))
    V["c2_uv"] = tex(c2.get("cs2_UV_H0")); V["c1_uv"] = tex(P2.get("quadratic", {}).get("bounce_point", {}).get("cs2_UV_H0"))
    V["c1_uvm1"] = tex(P2.get("quadratic", {}).get("bounce_point", {}).get("cs2_UV_minus_1"))
    V["c1_ir"] = tex(P2.get("quadratic", {}).get("bounce_point", {}).get("cs2_IR_H0"))
    V["headline"] = VD.get("headline", "—")
    V["C1_status"] = VD.get("C1", {}).get("status", "—"); V["C2_status"] = VD.get("C2", {}).get("status", "—")
    scr = P5.get("scorecard", [])
    V["n_rows"] = str(len(scr)); V["n_pass"] = str(sum(1 for r in scr if r["status"] == "PASS"))
    V["n_fail"] = str(sum(1 for r in scr if r["status"] == "FALSIFIED")); V["n_path"] = str(sum(1 for r in scr if r["status"] == "PATHOLOGY"))
    V["n_cond"] = str(sum(1 for r in scr if r["status"] == "CONDITIONAL"))
    V["wall_h"] = f(R.get("wall_total_s", 0) / 3600, "{:.2f}")
    return V


VAL = values()
out = ["# M10 tables (auto-generated from results/M10_results.json by M10_report_tables.py)\n"]
for k_, v in T.items():
    out.append(f"## {k_}\n\n{v}")
(HERE / "results" / "M10_tables.md").write_text("\n".join(out))
print(f"wrote results/M10_tables.md ({len(T)} tables)")
tpl = HERE / "M10_report_template.md"
if tpl.exists():
    txt = tpl.read_text()

    def rep(m):
        k_ = m.group(1)
        if k_.startswith("TABLE:"):
            name = k_[6:]
            if name not in T:
                raise KeyError(f"table {name} missing")
            return T[name].rstrip("\n")
        if k_ not in VAL:
            raise KeyError(f"template placeholder {k_} has no JSON-derived value")
        return VAL[k_]
    txt = re.sub(r"\{\{([^}]+)\}\}", rep, txt)
    (HERE / "REPORT_OH10_CUSCUTON_BOUNCE.md").write_text(txt)
    print(f"wrote REPORT_OH10_CUSCUTON_BOUNCE.md ({len(txt.splitlines())} lines)")
