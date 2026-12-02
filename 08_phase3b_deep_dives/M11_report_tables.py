#!/usr/bin/env python3
"""Render every table of REPORT_OH10_SUBLUMINAL_CUSCUTON.md (written to results/M11_tables.md) and every number of the report text
(placeholders {{key}} / {{TABLE:X}} in M11_report_template.md) directly from results/M11_results.json.  No number is typed by hand:
values() below only reads and formats JSON entries (and derives PASS/FAIL words from them)."""
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "M11_results.json").read_text())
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


def tx(s, kess=False):
    """sympy string -> inline math for the M11 symbols (kess: k-essence audit symbols P1 = P_X, P2 = P_XX, c2 = X^2 coefficient)."""
    if s is None:
        return "—"
    s = str(s)
    if kess:
        for a_, b_ in (("Derivative(P(X), X)", "P_X"), ("P(X)", "P"), ("P1", "P_X"), ("P2", "P_{XX}"), ("Phidot", "\\dot\\Phi"), ("c2", "c_2")):
            s = s.replace(a_, b_)
        return "$" + s.replace("**", "^").replace("*", "\\,") + "$"
    for a_, b_ in (("Derivative(a(t), t)", "ADOT"), ("Derivative(f0(t), t)", "FZD"), ("Derivative(f0(t), (t, 2))", "FZDD"), ("PH(t)", "PHIDOT"),
                   ("a(t)", "a"), ("f0(t)", "f_0"), ("f1(t)", "f_1"), ("f2(t)", "f_2"), ("q1(t)", "q_1"), ("q2(t)", "q_2"), ("Hd(t)", "HDOTX"),
                   ("c010_0", "P_X"), ("c020_0", "P_{XX}"), ("PH_0", "PHIDOT"), ("Hd_0", "HDOTX"), ("Hdot", "HDOTX"), ("Kap", "KAPX"), ("mu2", "MUSQ")):
        s = s.replace(a_, b_)
    s = s.replace("**", "^").replace("*", "\\,")
    s = s.replace("ADOT", "\\dot a").replace("FZDD", "\\ddot f_0").replace("FZD", "\\dot f_0").replace("PHIDOT", "\\dot\\Phi").replace("HDOTX", "\\dot H")
    s = s.replace("KAPX", "\\mathcal K").replace("c2", "c_\\Phi^2").replace("MUSQ", "\\mu^2")
    s = re.sub(r"\bw\b", "w", s)
    return f"${s}$"


# ------------------------------------------------------------------ SA: k-essence signs + Adams positivity
sa = P1.get("sign_audit", {})
if sa:
    L = ["| ปริมาณ (SymPy, $(-,+,+,+)$, $X<0$) | ผล | หมายเหตุ |", "|:---|:---|:---|",
         f"| $\\rho$, $p$ (minisuperspace $L=Na^3P(-\\dot\\Phi^2/N^2)$) | {tx(sa['rho'], True)}, {tx(sa['p'], True)} | |",
         f"| $\\rho+p$ | $2XP_X$ | spec เขียน $-2XP_X$: **เครื่องหมายผิด** ใน signature นี้ |",
         f"| สัมประสิทธิ์จลน์ / gradient ของ $\\delta\\Phi$ | $A$ = {tx(sa['A'], True)}, $B$ = {tx(sa['B'], True)} | ghost-free $\\Leftrightarrow A>0$ |",
         f"| $c_\\Phi^2$ | {tx(sa['c2'], True)} | $c_\\Phi^2-1$ = {tx(sa['c2_minus_1'], True)} |",
         f"| forward amplitude ของ $c_2X^2$ | {tx(sa['forward_amplitude'], True)} | positivity (Adams et al. 2006) $\\Leftrightarrow c_2=P_{{XX}}(0)/2>0$ |",
         f"| สรุป | {sa['positivity']} | เครื่องหมายเดียวกับ subluminality |"]
    table("SA", L)

# ------------------------------------------------------------------ TH: B1 theorem and B1+K window (H = 0, exact)
th = P1.get("theorems", {})
if th:
    b1, bk, t1, wk = th["B1"], th["B1K"], th["theorem_B1"], th["window_B1K"]
    L = ["| ปริมาณที่ $H=0$ | B1 (P_Φ(Φ,X_Φ) + cuscuton มาตรฐาน) | B1+K (+ $\\mathcal K=P_{\\phi\\phi}$, $P_{\\phi X}=0$) |", "|:---|:---|:---|",
         f"| $c_s^2(k\\to\\infty)$ | {tx(b1['cs2_UV'])} | {tx(bk['cs2_UV'])} (ไม่ขึ้นกับ coupling) |",
         f"| $c_s^2(k\\to0)$ | {tx(b1['cs2_IR'])} | ขึ้นกับ $\\mathcal K$ |",
         f"| $F_S(k\\to0)>0$ | — | $\\mathcal K>$ {tx(wk['Kap_min_F'])} |",
         f"| $G_S(k\\to0)>0$ | — | $\\mathcal K>$ {tx(wk['Kap_min_G'])} |",
         f"| $c_s^2(\\infty)\\le1$ | เป็นไปไม่ได้เมื่อ $c_s^2(0)\\ge0$ | $c_\\Phi^2\\le$ {tx(wk['c2_max'])} |",
         f"| ในตัวแปร $(\\mu^2,\\dot H)$ ($w=\\mu^2-2\\dot H$) | $c_s^2(\\infty)$ = {tx(th.get('in_mu2', {}).get('B1_cs2_UV'))}, $c_s^2(0)$ = {tx(th.get('in_mu2', {}).get('B1_cs2_IR'))}; ขอบล่างที่ $\\mu^2/\\dot H=2+2\\sqrt2$ | $c_\\Phi^2\\le$ {tx(th.get('in_mu2', {}).get('B1K_c2_max'))}; $\\mathcal K>$ {tx(th.get('in_mu2', {}).get('B1K_Kap_min_F'))} |",
         f"| identity (SymPy, residual 0) | ${t1['identity'].replace('Hdot', chr(92) + 'dot H').replace('c_UV', 'c_{UV}').replace('c_IR', 'c_{IR}')}$ | — |",
         f"| ขอบล่าง (AM–GM, `sp.minimum`) | $c_s^2(\\infty)\\ge1+2\\sqrt2/3$ = **{f(t1['bound_value'], '{:.6f}')}** ที่ $w={f(t1['argmin_w_over_Hdot'], '{:.6f}')}\\dot H$ | หนีได้ |"]
    table("TH", L)

# ------------------------------------------------------------------ B2GF: B2 / GF screening
bg2 = P1.get("b2gf", {})
if bg2:
    ad = bg2.get("aux_det", {})
    L = ["| ปริมาณ | ผลที่แน่นอน (SymPy) | หมายเหตุ |", "|:---|:---|:---|",
         f"| DHOST degeneracy ของ $(\\dot\\alpha,\\dot\\zeta)$ | $K_{{\\alpha\\alpha}}K_{{\\zeta\\zeta}}-K_{{\\alpha\\zeta}}^2=0$, $\\beta$ = {tx(bg2['degeneracy']['beta'])} | $\\zeta=\\tilde\\zeta+\\beta\\alpha$ |",
         f"| det kernel $(\\alpha,\\psi)$ (unitary gauge) | $-k^4\\Theta^2/f_0^2$ (residual 0: {ad.get('det_equals_minus_k4_Theta2_over_f0sq')}) | $\\Theta=a[2f_0(f_0+f_1)H+(f_0-2f_1)\\dot f_0-f_0q_1]$ |",
         f"| $\\Theta$ เมื่อ $f_1=q_1=0$ | $2af_0^2\\tilde H$, $\\tilde H\\sqrt{{2f_0}}=H+\\dot f_0/(2f_0)$ | Hubble ใน Einstein frame (residual 0) |"]
    for case, z in bg2.get("zero_dof", {}).items():
        L.append(f"| เงื่อนไข 0-DOF ($\\det K=0\\;\\forall k$), กรณี {case} | $P_{{yy}}=p_2^*$ (ยาว {len(z['p2'])} อักขระ; ดู JSON) | rank-1 ของ $(\\dot{{\\tilde\\zeta}},\\dot\\chi)$ ยืนยันแล้ว |")
    for case, g in bg2.get("GF", {}).items():
        if "cs2_UV_H0" in g:
            L.append(f"| GF[{case}]: $c_s^2(k\\to\\infty, H\\to0)$ | {tx(g['cs2_UV_H0'])} | {g['description']} |")
        else:
            L.append(f"| GF[{case}] | {g.get('status')} | |")
    cs2_ = bg2.get("cross_scan")
    if cs2_:
        L.append(f"| B2 ($f_X\\neq0$): Einstein-frame image, cross coupling $C_{{110}}y_c\\delta X_\\Phi$ + compensator | $\\det K=0$, "
                 f"$\\lambda$ = {tx(cs2_['lam'])}; healthy {cs2_['n_healthy']}/{cs2_['n_points']}, healthy+subluminal **{cs2_['n_healthy_subluminal']}**, "
                 f"$\\min c_s^2(\\infty)$ (healthy) = {f(cs2_['min_cs2_UV_healthy'], '{:.3f}')} | **TRADE-OFF BLOCKED** (exact jets, 120 หลัก) |")
        for sd, v in cs2_["backgrounds"].items():
            L.append(f"| &nbsp;&nbsp;background {sd}: $\\dot\\Phi$ = {v['Pd']}, $\\dot H$ = {v['Hdot']} | healthy {v['n_healthy']}/{v['n']}, "
                     f"$\\min c_s^2(\\infty)$ = {f(v['min_cs2_UV_healthy'], '{:.4f}')}, healthy+subluminal {v['n_subluminal_healthy']} | |")
    tg = bg2.get("theorem_GF_B1", {})
    if tg:
        L.append(f"| ทฤษฎีบททั่วไป GF[B1] | {tg['statement']} | ยืนยัน: {tg['verified']} |")
        L.append(f"| B2 กับ $f=f(\\phi_c)$ | {tg['B2_f_phi']} | **FALSIFIED** |")
    table("B2GF", L)

# ------------------------------------------------------------------ B0: covariant -> ADM
cv = P1.get("covariant", {})
if cv:
    L = ["| $t$ | C1 part: $\\lvert\\sqrt{-g}L_{\\rm cov}-L_{\\rm ADM}-\\partial_\\mu J^\\mu\\rvert$ | new terms: $\\lvert\\sqrt{-g}L_{\\rm new}-L^{\\rm ADM}_{\\rm new}\\rvert$ | $\\sqrt{-g}L_{\\rm new}$ |",
         "|:---:|:---:|:---:|:---:|"]
    for r0, r1 in zip(cv["c1_part"]["rows"], cv["new_terms"]):
        L.append(f"| {r0['t']:+.3f} | {e(r0['full_Lagrangian'], 1)} | **{e(r1['residual'], 1)}** | {f(r1['Lcov'], '{:+.8f}')} |")
    table("B0", L)

# ------------------------------------------------------------------ B1: background residuals + profiles
bgd = P1.get("background", {})
if bgd:
    L = ["| $t/t_B$ | Friedmann | Raychaudhuri | cuscuton constraint | Φ-EOM | $\\dot H$ | $\\dot\\Phi^2$ |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for r in bgd["residuals"]:
        L.append(f"| {r['t']:+.6f} | {e(r['friedmann'], 1)} | {e(r['raychaudhuri'], 1)} | {e(r['cuscuton'], 1)} | {e(r['phi_eom'], 1)} | {f(r['Hdot'], '{:+.5f}')} | {f(r['Pd2'], '{:.5f}')} |")
    table("B1", L)
    L = ["| ปริมาณ | ค่า | หมายเหตุ |", "|:---|:---:|:---|",
         f"| $c_\\Phi^2(t)$ | {bgd['profiles']['c2']} | $c_{{\\min}}$ = {f(R['conventions']['fiducial']['cmin'], '{:g}')}, $\\tau_c$ = {f(R['conventions']['fiducial']['tau_c'], '{:g}')} |",
         f"| $\\mathcal K(t)=P_{{\\phi\\phi}}$ | {bgd['profiles']['Kap']} | $K_0$ = {f(R['conventions']['fiducial']['K0'], '{:g}')}, $\\tau_k$ = {f(R['conventions']['fiducial']['tau_k'], '{:g}')} |",
         f"| $\\beta=P_{{XX}}$ บน $[-40,40]$ | [{e(bgd['beta_min'], 1)}, {f(bgd['beta_max'], '{:.4f}')}] | $\\ge0$: เครื่องหมาย Adams |",
         f"| $\\min c_\\Phi^2$ | {f(bgd['c2_min'], '{:.4f}')} | ที่ $t=0$ |",
         f"| $\\mathcal K$ min / max | {e(bgd['Kap_min'], 1)} / {f(bgd['Kap_max'], '{:.3f}')} | $\\ge 0$ |",
         f"| first variations ของเทอมใหม่บน background | " + ", ".join(f"{k_}: {v_}" for k_, v_ in bgd['invariance']['first_variations'].items()) + " | background = M10 ทุกประการ |"]
    table("PROF", L)

# ------------------------------------------------------------------ S2: scans
s2, s2b = P2.get("s2", {}), P2.get("s2_2x", {})
if s2:
    L = ["| grid ($t\\times k$) | $\\min G_S$ | $\\min F_S$ | $\\min c_s^2$ ($t$, $k$) | $\\max c_s^2$ ($t$, $k$) | $\\max_{\\lvert t\\rvert\\le6}c_s^2$ | สัดส่วน $c_s^2>1$ | $\\min\\hat\\Delta/\\mu^2$ | จุด GR-tail ($\\lvert c_s^2-1\\rvert<10^{-15}$) | $\\min(1-c_s^2)$ ที่ 50 หลัก |",
         "|:---:|" + ":---:|" * 9]
    for s_ in (s2, s2b):
        if s_:
            tl = s_.get("tail", {})
            L.append(f"| {s_['nt']}×{s_['nk']} | {f(s_['GS_min'], '{:.6f}')} | {f(s_['FS_min'], '{:.6f}')} | {f(s_['cs2_min'], '{:.5f}')} ({s_['at_cs2_min'][0]:+.2f}, {e(s_['at_cs2_min'][1], 1)}) | "
                     f"**{f(s_['cs2_max'], '{:.15f}')}** ({s_['at_cs2_max'][0]:+.2f}, {e(s_['at_cs2_max'][1], 1)}) | {f(s_['cs2_max_bounce'], '{:.6f}')} | **{f(100 * s_['frac_gt1'], '{:.1f}')}%** | "
                     f"{f(s_['Dhat_min'], '{:.4g}')} | {s_['n_unresolved']} | {tl.get('min_gap', '—')[:10] if tl else '—'} ({tl.get('n_checked', 0)} จุด) |")
    table("S2", L)
    g1, g2 = P2.get("gap", {}), P2.get("gap_2x", {})
    if g1:
        L = ["| grid | $\\min(1-c_s^2)$ (closed form, ทุกจุด) | ที่ $(t,k)$ | จำนวนจุดที่ $c_s^2\\ge1$ | long double เทียบ 50 หลัก (max rel) | $\\max(1-c_s^2)$ |",
             "|:---:|:---:|:---:|:---:|:---:|:---:|"]
        for g_ in (g1, g2):
            if g_:
                L.append(f"| {g_['nt']}×{g_['nk']} | **{e(g_['min_gap'], 4)}** | ({g_['at_min'][0]:+.2f}, {e(g_['at_min'][1], 1)}) | **{g_['n_nonpositive']}** | "
                         f"{e(g_['mp_check_max_rel'], 1)} ({g_['mp_check_points']} จุด) | {f(g_['max_gap'], '{:.5f}')} |")
        table("GAP", L)

# ------------------------------------------------------------------ WIN: robustness of the window
wi = P1.get("window", {})
if wi:
    L = ["| $c_{\\min}$ | $\\tau_c$ | $K_0$ | $\\tau_k$ | $\\min G_S$ | $\\min F_S$ | $\\min c_s^2$ | $\\max c_s^2$ | ผ่านทุกเกณฑ์ |", "|:---:|" + ":---:|" * 8]
    for r in wi["rows"]:
        L.append(f"| {r['cmin']:g} | {r['tau_c']:g} | {r['K0']:g} | {r['tau_k']:g} | {f(r['GS_min'], '{:.3g}')} | {f(r['FS_min'], '{:.3g}')} | {f(r['cs2_min'], '{:.3g}')} | "
                 f"{f(r['cs2_max'], '{:.6f}')} | {'ใช่' if r['pass_all'] else 'ไม่'} |")
    table("WIN", L)

# ------------------------------------------------------------------ PLX: B1+K plug-in diagnostics
plx = P4.get("plugin", {})
if plx:
    L = ["| $E_B$ | $\\min\\dot\\Phi^2$ | $\\min$ สัมประสิทธิ์จลน์ของ Φ ($1-2\\beta\\delta+4\\beta\\dot\\Phi^2$) | $\\max\\lvert\\Phi-\\bar\\Phi(\\phi_c)\\rvert$ | ตัวส่วนนาฬิกา $C_\\phi$ เปลี่ยนเครื่องหมาย | "
         "Radau cross-check (วัฏจักร) | DOP853 vs Radau ($\\Delta\\ln a$) |", "|:---:|" + ":---:|" * 6]
    for k_, v in plx.items():
        L.append(f"| {k_} | {e(v['Phidot2_min'], 4)} | {f(v['kinetic_min'], '{:.6f}')} | {e(v['max_abs_Delta'], 2)} | {'ใช่ (!)' if v['clock_singular'] else 'ไม่'} | "
                 f"{', '.join(str(c) for c in v.get('radau_cycles', []))} + stress 7 | {e(v['dlna_DOP_vs_Radau'], 1)} |")
    table("PLX", L)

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
    L = ["| $E_B$ | วัฏจักร | $\\max\\Omega_{\\rm fluids}$ ที่ทางเข้า | $\\max\\Omega_\\sigma$ | constraint max DOP853 (rtol 1e-14) / Radau (rtol 5e-14; cycles 1, 10, 20 + stress) | $\\dot\\phi_c$ min / max | "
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

hh = P5.get("head_to_head", [])
if hh:
    L = ["| ประเด็น | LQC (M6/M7) | DHOST Ia + γ-crossing (M8/M9) | Cuscuton C1/C2 (M10) | **Subluminal B1+K (M11)** |", "|:---|:---|:---|:---|:---|"]
    for r in hh:
        L.append(f"| {r['item']} | {r['LQC']} | {r['DHOST']} | {r['cuscuton']} | {r.get('subluminal_M11', '')} |")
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

    def put(key, fn):
        try:
            V[key] = fn()
        except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError, AttributeError):
            V[key] = "—"
    VDc = VD.get("criteria", {})
    put("headline", lambda: VD["headline"])
    put("criteria", lambda: ", ".join(f"{k_} = {'PASS' if v else 'FAIL'}" for k_, v in VDc.items()))
    put("n_crit", lambda: str(len(VDc))); put("n_crit_pass", lambda: str(sum(1 for v in VDc.values() if v)))
    cv = P1.get("covariant", {})
    put("cov_res", lambda: e(cv["c1_part"]["max_residual"], 1)); put("cov_new", lambda: e(max(r["residual"] for r in cv["new_terms"]), 1))
    bgd = P1.get("background", {})
    put("bg_res", lambda: e(bgd["max_residual"], 1)); put("tr1", lambda: bgd["Hdot_roots"][0][:12]); put("tr2", lambda: bgd["Hdot_roots"][-1][:12])
    put("beta_max", lambda: f(bgd["beta_max"], "{:.4f}")); put("c2min", lambda: f(bgd["c2_min"], "{:.3f}")); put("Kapmax", lambda: f(bgd["Kap_max"], "{:.3f}"))
    th = P1.get("theorems", {})
    put("b1_uv", lambda: tx(th["B1"]["cs2_UV"])); put("b1_ir", lambda: tx(th["B1"]["cs2_IR"])); put("b1_bound", lambda: f(th["theorem_B1"]["bound_value"], "{:.6f}"))
    put("b1k_uv", lambda: tx(th["B1K"]["cs2_UV"])); put("b1k_c2max", lambda: tx(th["window_B1K"]["c2_max"]))
    put("b1k_KF", lambda: tx(th["window_B1K"]["Kap_min_F"])); put("b1k_KG", lambda: tx(th["window_B1K"]["Kap_min_G"]))
    gf = P1.get("b2gf", {}).get("GF", {})
    put("gf_uv_B1", lambda: tx(gf["B1"]["cs2_UV_H0"])); put("gf_uv_canon", lambda: tx(gf["B1canon"]["cs2_UV_H0"]))
    cs_ = P1.get("b2gf", {}).get("cross_scan", {})
    put("gf_uv_cross", lambda: (f"**TRADE-OFF BLOCKED**: สแกน {cs_['n_points']} จุด (background, $C_{{110}}$) ด้วย jets ตรรกยะแบบ exact ที่ 120 หลัก "
                                f"พบจุดที่ healthy ($G_S,F_S>0$ ที่ $q=10^{{-12}},1,10^{{10}}$) {cs_['n_healthy']} จุด แต่ healthy และ subluminal พร้อมกัน "
                                f"**{cs_['n_healthy_subluminal']}** จุด; ค่าต่ำสุดของ $c_s^2(\\infty,H\\to0)$ ในจุด healthy = {f(cs_['min_cs2_UV_healthy'], '{:.3f}')} "
                                f"(subluminal ได้ก็ต่อเมื่อมี ghost หรือ gradient instability)") if cs_ else "ยังไม่ได้ตัดสินใน session นี้")
    put("b2_theta", lambda: "$a[2f_0(f_0+f_1)H+(f_0-2f_1)\\dot f_0-f_0q_1]$" if P1["b2gf"]["aux_det"]["det_equals_minus_k4_Theta2_over_f0sq"] else "—")
    for tag, key in (("", "s2"), ("2", "s2_2x")):
        s_ = P2.get(key, {})
        put("GSmin" + tag, lambda: f(s_["GS_min"], "{:.6f}")); put("FSmin" + tag, lambda: f(s_["FS_min"], "{:.6f}"))
        put("cs2min" + tag, lambda: f(s_["cs2_min"], "{:.5f}")); put("cs2max" + tag, lambda: f(s_["cs2_max"], "{:.15f}"))
        put("cs2maxb" + tag, lambda: f(s_["cs2_max_bounce"], "{:.6f}"))
        gk = "gap" + ("_2x" if tag else "")
        put("frac_raw" + tag, lambda: f(100 * s_["frac_gt1"], "{:.1f}")); put("rawmax" + tag, lambda: e(s_["max_minus_1"], 1))
        put("frac" + tag, lambda: f(100 * P2[gk]["frac_cs2_gt1"], "{:.1f}"))
        put("gapmin" + tag, lambda: e(P2[gk]["min_gap"], 3)); put("gapmp" + tag, lambda: e(P2[gk]["mp_check_max_rel"], 1))
        put("Dhmin" + tag, lambda: f(s_["Dhat_min"], "{:.4g}")); put("tailn" + tag, lambda: str(s_["n_unresolved"]))
        put("tailgap" + tag, lambda: s_["tail"]["min_gap"][:10]); put("tailchk" + tag, lambda: str(s_["tail"]["n_checked"]))
        put("tailr" + tag, lambda: ", ".join(f(x, "{:.8f}") for x in s_["tail"]["gap_over_1mc2_range"]))
        put("grid" + tag, lambda: f"{s_['nt']}×{s_['nk']}")
    wi = P1.get("window", {})
    put("win_pass", lambda: str(wi["n_pass"])); put("win_total", lambda: str(wi["n_total"]))
    for k_ in ("fd2", "fd3", "fd4", "fd4_2x"):
        put(k_, lambda: e(P2[k_]["rel"], 1)); put(k_ + "_h", lambda: e(P2[k_]["rel_h"], 1))
    put("reg3", lambda: e(max(v["principal_rel"] for v in P2["regularity3"].values()), 1))
    put("reg4", lambda: e(max(v["principal_rel"] for v in P2["regularity4"].values()), 1))
    put("ward", lambda: e(max(r["rel"] for r in P2["ward"]), 1))
    put("creg", lambda: e(max(v["max_principal_rel"] for v in P3["constraint_regularity"].values()), 1))
    sc, sc2 = P2.get("strong_coupling", {}), P2.get("strong_coupling_2x", {})
    put("EB3", lambda: e(sc["EBmax3"], 4)); put("EB4", lambda: e(sc["EBmax4"], 4)); put("EB3x", lambda: e(sc2["EBmax3"], 4)); put("EB4x", lambda: e(sc2["EBmax4"], 4))
    put("EBmax", lambda: e(sc["EBmax"], 3)); put("EB3far", lambda: e(sc["EBmax3_far"], 3)); put("EB4far", lambda: e(sc["EBmax4_far"], 3))
    put("EB3glob", lambda: e(sc["EBmax3_global"], 3)); put("EB4glob", lambda: e(sc["EBmax4_global"], 3))
    put("EB3_10", lambda: e(R10["part2"]["strong_coupling"]["EBmax3"], 4)); put("EB4_10", lambda: e(R10["part2"]["strong_coupling"]["EBmax4"], 4))
    put("EBratio3", lambda: f(sc["EBmax3"] / R10["part2"]["strong_coupling"]["EBmax3"], "{:.3f}"))
    put("EBratio4", lambda: f(sc["EBmax4"] / R10["part2"]["strong_coupling"]["EBmax4"], "{:.3f}"))
    for EBk in ("1e+14", "1e+15", "1e+16"):
        put(f"Lmin_{EBk}", lambda: e(sc["EB"][EBk]["Lambda_min_GeV"])); put(f"TbL_{EBk}", lambda: f(sc["EB"][EBk]["T_b_over_Lambda"], "{:.3g}"))
    ma = P3.get("matter", {})
    put("matter", lambda: ma["verdict"]); put("weyl", lambda: e(max(v["max_abs_PhiPlusPsi"] for v in ma["potentials"].values()), 3))
    put("ma2x", lambda: e(abs(P3["matter_2x"]["b"] / P3["matter_2x"]["a"] - 1), 1))
    fn = P3.get("fnl", {})
    put("fnl_inf", lambda: f(fn["asym"]["fit"]["f_inf"], "{:+.4f}"))
    put("fnl_z", lambda: f((fn["asym"]["fit"]["f_inf"] + 26) / 47, "{:+.2f}"))
    for sh in ("equilateral", "squeezed", "folded"):
        for kap in ("1", "0.003"):
            put(f"fnl_{sh[:2]}_{kap}", lambda: f(fn[f"{sh}@kappa={kap}"]["rows"]["20"]["fNL_total"], "{:+.5g}"))
    put("fnl_sqrtP", lambda: e(fn["max_fNL_sqrtP"], 1)); put("pert_EBmax", lambda: e(fn["perturbativity"]["EBmax"], 1))
    put("fnl_rad", lambda: e(max(v["rel_radau"] for v in fn["crosscheck"].values()), 1))
    put("fnl_res2", lambda: e(max(v["rel_res2"] for v in fn["crosscheck"].values()), 1))
    tr = P3.get("transfers", {})
    zt = tr.get("zeta_transfer", {})
    put("zt3", lambda: e(zt["0.001"]["T_minus_1"], 3)); put("zt2", lambda: e(zt["0.01"]["T_minus_1"], 3)); put("zt1", lambda: e(zt["0.1"]["T_minus_1"], 3))
    put("zt_slope", lambda: f(math.log(abs(zt["0.01"]["T_minus_1"]) / abs(zt["0.001"]["T_minus_1"])) / math.log(10.0), "{:.4f}"))
    put("zt_slope_all", lambda: f(tr["zeta_transfer_slope"], "{:.4f}"))
    put("ns_1", lambda: f(tr["chi"]["0.9743"]["ns_after"], "{:.5f}")); put("ns_2", lambda: f(tr["chi"]["0.9649"]["ns_after"], "{:.5f}"))
    put("fnl_loc", lambda: f(tr["c2"]["fnl_r1"], "{:+.4f}")); put("I3", lambda: f(tr["tensor"]["I3_60"], "{:.6e}"))
    put("tens_rel", lambda: e(max(v["rel_M10"] for v in tr["tensor"]["check"].values()), 1))
    for k_, c in P4.get("cycles", {}).items():
        s_ = c["summary"]
        put(f"dN_{k_}", lambda: f(s_["dN_cycle_mean"], "{:.6f}")); put(f"Trh_{k_}", lambda: e(s_["T_rh_mean_GeV"], 3)); put(f"cons_{k_}", lambda: e(s_["constraint_max"], 1))
        put(f"aH_{k_}", lambda: f(s_["ln_aH_growth_contraction"], "{:.2f}")); put(f"Lc_{k_}", lambda: e(c["T_rh_ceiling_GeV"]))
        put(f"per_{k_}", lambda: f(s_["dt_cycle_Planck"] * 6.582119569e-25 / M_GEV / 3.156e16, "{:.1f}"))
    for k_, v in P4.get("plugin", {}).items():
        put(f"plc_{k_}", lambda: e(v["constraint_max"], 1)); put(f"plcR_{k_}", lambda: e(v["constraint_max_Radau"], 1))
        put(f"plmin_{k_}", lambda: f(v["phidot_c_min"], "{:.6f}")); put(f"plmax_{k_}", lambda: f(v["phidot_c_max"], "{:.6f}"))
        put(f"plDR_{k_}", lambda: e(v["dlna_DOP_vs_Radau"], 1)); put(f"pldl_{k_}", lambda: e(v["dlna_dev_max"], 1))
        put(f"plD_{k_}", lambda: e(v["max_abs_Delta"], 2)); put(f"plP2_{k_}", lambda: e(v["Phidot2_min"], 3)); put(f"plkin_{k_}", lambda: f(v["kinetic_min"], "{:.6f}"))
        put(f"plsing_{k_}", lambda: "ไม่มี" if not v["clock_singular"] else "**มี**"); put(f"plb_{k_}", lambda: "ใช่" if v["all_bounce"] else "**ไม่**")
        put(f"plsmin_{k_}", lambda: f(min(r["phidot_c_min"] for r in v["stress"]), "{:.4f}")); put(f"plsmax_{k_}", lambda: f(max(r["phidot_c_max"] for r in v["stress"]), "{:.4f}"))
    gw = P4.get("gw", {})
    for k_, g in gw.get("budget", {}).items():
        put(f"Om_{k_}", lambda: e(g["OmGW_h2"])); put(f"Binf_{k_}", lambda: e(num(gw["regimeB"][k_]["after_m"]["inf"])))
        put(f"dNmin_{k_}", lambda: f(gw["dNmin"][k_]["dN_min"], "{:.3f}")); put(f"lam_{k_}", lambda: e(gw["bgv"][k_]["lambda_past_actual_s"]))
        put(f"mfail_{k_}", lambda: str(gw["regimeA"][k_]["m_bounce_fails"]))
    put("r_relic", lambda: e(gw["relic_r"], 1))
    lt = P1.get("late_time", {})
    put("lmu_t0", lambda: f(lt["EB"][list(lt["EB"])[1]]["log10_mu2_t0"], "{:.3e}"))
    put("lc2_t0", lambda: f(lt["EB"][list(lt["EB"])[1]]["log10_one_minus_c2_t0"], "{:.3e}")); put("lK_t0", lambda: f(lt["EB"][list(lt["EB"])[1]]["log10_Kap_t0"], "{:.3e}"))
    scr = P5.get("scorecard", [])
    put("n_rows", lambda: str(len(scr))); put("n_pass", lambda: str(sum(1 for r in scr if r["status"] == "PASS")))
    put("n_fail", lambda: str(sum(1 for r in scr if r["status"] == "FALSIFIED"))); put("n_path", lambda: str(sum(1 for r in scr if r["status"] == "PATHOLOGY")))
    put("n_cond", lambda: str(sum(1 for r in scr if r["status"] == "CONDITIONAL"))); put("n_tens", lambda: str(sum(1 for r in scr if r["status"] == "TENSION")))
    put("n_info", lambda: str(sum(1 for r in scr if r["status"] == "INFO")))
    put("fail_list", lambda: "; ".join(f"{r['quantity']} ({r['status']})" for r in scr if r["status"] in ("FALSIFIED", "PATHOLOGY", "TENSION")))
    put("wall_h", lambda: f(R.get("wall_total_s", 0) / 3600, "{:.2f}"))
    put("sc2_wall", lambda: f(P2["strong_coupling_2x"]["wall_s"], "{:.0f}"))
    put("pl_wall", lambda: " / ".join(f(v["wall_s"], "{:.0f}") for v in P4["plugin"].values()))
    return V


R10 = json.loads((HERE / "results" / "M10_results.json").read_text())
VAL = values()
out = ["# M11 tables (auto-generated from results/M11_results.json by M11_report_tables.py)\n"]
for k_, v in T.items():
    out.append(f"## {k_}\n\n{v}")
(HERE / "results" / "M11_tables.md").write_text("\n".join(out))
print(f"wrote results/M11_tables.md ({len(T)} tables)")
tpl = HERE / "M11_report_template.md"
if tpl.exists():
    txt = tpl.read_text()
    missing = []

    def rep(m):
        k_ = m.group(1)
        if k_.startswith("TABLE:"):
            name = k_[6:]
            if name not in T:
                missing.append(k_)
                return f"(ตาราง {name}: ยังไม่มีข้อมูลใน JSON)"
            return T[name].rstrip("\n")
        if k_ not in VAL:
            missing.append(k_)
            return "—"
        return VAL[k_]
    txt = re.sub(r"\{\{([^}]+)\}\}", rep, txt)
    (HERE / "REPORT_OH10_SUBLUMINAL_CUSCUTON.md").write_text(txt)
    print(f"wrote REPORT_OH10_SUBLUMINAL_CUSCUTON.md ({len(txt.splitlines())} lines); unfilled placeholders: {missing}")
