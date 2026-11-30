#!/usr/bin/env python3
"""Render the Markdown tables of REPORT_OH9_NONLINEAR_GW_BOUNCE.md directly from results/M7_results.json
(no number is typed by hand).  Usage: python M7_report_tables.py  ->  results/M7_tables.md"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "M7_results.json").read_text())
P1, P2, P3, P4, P5, C = (R.get(k, {}) for k in ("part1", "part2", "part3", "part4", "part5", "convergence"))
K = R["constants"]
LQC = K["LQC"]


def f(x, fmt="{:.3g}"):
    if isinstance(x, str):
        return x
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "—"
    return fmt.format(x)


def e(x, d=2):
    return f(x, "{:.%de}" % d)


def eb(log10):
    """E_B from log10 (handles astronomically small values)."""
    if log10 is None:
        return "—"
    if log10 > -30:
        return e(10.0**log10)
    return f"10^{log10:.0f}"


out = []
P = out.append
BGS = ("BG-1", "BG-2", "BG-3", "BG-4")
BGNAME = {"BG-1": "BG-1 LQC รังสี", "BG-2": "BG-2 LQC stiff", "BG-3": "BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25)", "BG-4": "BG-4 DHOST Ia (เวลาคอนฟอร์มัล)"}

# ---------------------------------------------------------------- V: verdict key numbers
P("### ตาราง V — ตัวเลขชี้ขาด (LQC, พื้นหลังรังสี BG-1)\n")
P("| ปริมาณ | γ = 0.2375 | γ = 0.274 |")
P("|:---|:---:|:---:|")
P(f"| $\\epsilon=H_{{\\rm cl}}^2/M^2$ ($E_B$) | {f(LQC['0.2375']['eps'],'{:.2f}')} ({e(LQC['0.2375']['E_B_GeV'])} GeV) | {f(LQC['0.274']['eps'],'{:.2f}')} ({e(LQC['0.274']['E_B_GeV'])} GeV) |")
for lab, key in (("$\\Omega_{\\rm GW}h^2$ แม่นตรง", "OmGW_h2_exact"), ("$\\Omega_{\\rm GW}h^2$ sharp-cutoff (M6)", "OmGW_h2_sharp"), ("$\\max_k P_T^{\\rm prim}$", "PTprim_max")):
    P(f"| {lab} | {e(P1['BG-1']['summary']['lqc']['0.2375'][key])} | {e(P1['BG-1']['summary']['lqc']['0.274'][key])} |")
for g_ in ("0.2375", "0.274"):
    pass
o1 = P5.get("LQC gamma=0.2375 [BG-1]", {}); o2 = P5.get("LQC gamma=0.274 [BG-1]", {})
P(f"| $\\Delta N_{{\\rm eff}}$ (free-streaming) | {f(o1.get('dNeff'),'{:.2f}')} | {f(o2.get('dNeff'),'{:.2f}')} |")
P(f"| z (Planck / P-ACT-LB) | {f(o1.get('z_planck'),'{:+.1f}')} / {f(o1.get('z_pact'),'{:+.1f}')} | {f(o2.get('z_planck'),'{:+.1f}')} / {f(o2.get('z_pact'),'{:+.1f}')} |")
r2 = P2.get("BG-1", {}).get("rhoGW_over_rhoc_0_LQC", {})
if r2:
    P(f"| $\\rho_{{\\rm GW}}^{{\\rm ren}}(0)/\\rho_c$ ($\\mu_R$ = 0.1 / 1 / 10 $k_B$) | {f(r2['0.2375']['0.1'],'{:+.2f}')} / {f(r2['0.2375']['1.0'],'{:+.2f}')} / {f(r2['0.2375']['10.0'],'{:+.2f}')} | "
      f"{f(r2['0.274']['0.1'],'{:+.2f}')} / {f(r2['0.274']['1.0'],'{:+.2f}')} / {f(r2['0.274']['10.0'],'{:+.2f}')} |")
nl = P3.get("nonlinearity", {}).get("BG-1", {}).get("lqc", {})
if nl:
    P(f"| $\\rho_{{\\rm GW}}/\\rho_{{\\rm rad}}$ หลัง bounce | {f(nl['0.2375']['Omega_GW_after_bounce'],'{:.2f}')} | {f(nl['0.274']['Omega_GW_after_bounce'],'{:.2f}')} |")
    P(f"| $\\epsilon_{{\\rm nl}}=\\sqrt{{\\max P_T}}$ ; $h_{{\\rm rms}}$ | {f(nl['0.2375']['eps_nl'],'{:.1f}')} ; {f(nl['0.2375']['h_rms'],'{:.1f}')} | {f(nl['0.274']['eps_nl'],'{:.1f}')} ; {f(nl['0.274']['h_rms'],'{:.1f}')} |")
    P(f"| $H_{{\\rm cl}}/M$ | {f(nl['0.2375']['H_cl_over_M'],'{:.2f}')} | {f(nl['0.274']['H_cl_over_M'],'{:.2f}')} |")
ent = P4.get("entropy", {}).get("BG-1", {})
if ent:
    P(f"| $(\\Delta S/S)_{{\\rm GW}}$ ต่อ bounce | {f(ent['lqc']['0.2375']['dS_over_S'],'{:.2f}')} | {f(ent['lqc']['0.274']['dS_over_S'],'{:.2f}')} |")
P("")

# ---------------------------------------------------------------- S: sharp vs exact
P("### ตาราง S — Sharp-Cutoff (M6) vs Exact Smooth-Bounce (γ = 0.2375)\n")
P("| แบบจำลอง | $\\kappa_{\\rm stokes}$ (fit UV tail / closed form) | $\\max_k P_T^{\\rm prim}$ | $\\Omega_{\\rm GW}h^2$ | exact/sharp | IR $n_k x^2$ | $\\rho^{\\rm ren}_{\\rm GW}(0)/\\rho_c$ ($\\mu_R=k_B$) [0.1 … 10 $k_B$] | $(\\Delta S/S)_{\\rm GW}$ |")
P("|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|")
for bg in ("BG-1", "BG-2", "BG-3"):
    s_ = P1[bg]["summary"]; st = P1[bg]["stokes"]
    sh = P4.get("entropy", {}).get(bg, {}).get("sharp", {})
    nT = P1[bg]["nT_sharp"]
    eps = LQC["0.2375"]["eps"]
    P(f"| sharp cut-off M6 ($n_T$={f(nT,'{:.3g}')}, คู่กับ {bg}) | ∞ (ตัดแข็ง) | {f(eps / (2 * math.pi**2),'{:.2f}')} | {e(s_['lqc']['0.2375']['OmGW_h2_sharp'])} | 1 | "
      f"{f(sh.get('IR_nx2'),'{:.3f}') if bg == 'BG-1' else '—'} | ไม่นิยาม (ไม่มีพลวัต) | {f(sh.get('lqc', {}).get('0.2375', {}).get('dS_over_S'),'{:.3f}')} |")
    rr = P2.get(bg, {}).get("rhoGW_over_rhoc_0_LQC", {}).get("0.2375", {})
    xs = np.array(P1[bg]["x"]); ns = np.array(P1[bg]["n"])
    kap = f"{f(st.get('kappa_local_tail'),'{:.4f}')} / {f(st.get('kappa_exact'),'{:.4f}')}" if "kappa_exact" in st else f"{f(st.get('kappa_local_tail'),'{:.4f}')} / (ไม่มี closed form)"
    P(f"| **exact {BGNAME[bg]}** | {kap} | {f(s_['lqc']['0.2375']['PTprim_max'],'{:.1f}')} | {e(s_['lqc']['0.2375']['OmGW_h2_exact'])} | "
      f"{f(s_['exact_over_sharp'],'{:.1f}')} | {f(ns[0] * xs[0]**2,'{:.3g}')} (slope {f(s_['IR_slope'],'{:+.2f}')}) | "
      f"{f(rr.get('1.0'),'{:+.2f}')} [{f(rr.get('0.1'),'{:+.2f}')} … {f(rr.get('10.0'),'{:+.2f}')}] | "
      f"{f(P4.get('entropy', {}).get(bg, {}).get('lqc', {}).get('0.2375', {}).get('dS_over_S'),'{:.3f}')} |")
s4 = P1["BG-4"]["summary"]
P(f"| exact BG-4 DHOST Ia (conformal solver) | {f(P1['BG-4']['stokes'].get('kappa_local_tail'),'{:.4f}')} | {f(s4['lqc']['0.2375']['PTprim_max'],'{:.1f}')} | "
  f"{e(s4['lqc']['0.2375']['OmGW_h2_exact'])} | {f(s4['exact_over_sharp'],'{:.1f}')} | = BG-1 | = BG-1 | = BG-1 |")
P("")

# ---------------------------------------------------------------- N: spectrum samples
P("### ตาราง N — สเปกตรัม Bogoliubov แม่นตรง $\\lvert\\beta_k\\rvert^2$ (ตัวอย่างจากกริด $N_k$)\n")
xq = (1e-4, 1e-2, 0.1, 0.3, 1.0, 3.0, 10.0, 20.0)
P("| พื้นหลัง | " + " | ".join(f"x={x:g}" for x in xq) + " | $I_3=\\int x^3n\\,dx$ | $x_{\\rm peak}$ ($x^4 n$) |")
P("|:---|" + ":---:|" * (len(xq) + 2))
rows = [(BGNAME[b], P1[b]) for b in BGS]
for tw, d in P1.get("BG-3_tw", {}).items():
    rows.append((f"BG-3 ($t_w$ = {tw})", dict(x=P1["BG-3"]["x"], n=d["n"], summary=d["summary"])))
for lab, d in rows:
    xs = np.array(d["x"]); ns = np.array(d["n"])
    vals = [e(float(np.exp(np.interp(math.log(x), np.log(xs), np.log(ns))))) for x in xq]
    P(f"| {lab} | " + " | ".join(vals) + f" | {f(d['summary']['I3'],'{:.4f}')} | {f(d['summary']['x_peak'],'{:.2f}')} |")
P("")

# ---------------------------------------------------------------- K: Stokes
P("### ตาราง K — หาง UV แบบ Stokes $\\lvert\\beta_k\\rvert^2\\simeq A\\,x^p e^{-\\kappa x}$ (fit ในหน้าต่าง $10^{-18}<n<10^{-3}$)\n")
P("| พื้นหลัง | จุด | κ (2-par) | κ (3-par) [p] | κ (หาง) | κ closed form | ส่วนเบี่ยง (หาง) | A fit (2-par) | $A_{\\rm pred}=4\\cos^2\\pi(q-\\tfrac12)$ |")
P("|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|")
for bg in BGS:
    st = P1[bg]["stokes"]
    P(f"| {BGNAME[bg]} | {st.get('n_points')} | {f(st.get('kappa_2par'),'{:.4f}')} | {f(st.get('kappa_3par'),'{:.4f}')} [{f(st.get('p_3par'),'{:+.2f}')}] | "
      f"{f(st.get('kappa_local_tail'),'{:.4f}')} | {f(st.get('kappa_exact'),'{:.6f}') if 'kappa_exact' in st else '—'} | "
      f"{f(st.get('kappa_local_tail_reldev'),'{:+.1e}') if 'kappa_exact' in st else '—'} | {f(st.get('A_2par'),'{:.2f}')} | {f(st.get('A_uv_pred'),'{:.3f}') if 'A_uv_pred' in st else '—'} |")
for tw, d in P1.get("BG-3_tw", {}).items():
    st = d["stokes"]
    P(f"| BG-3 ($t_w$={tw}) | {st.get('n_points')} | {f(st.get('kappa_2par'),'{:.4f}')} | {f(st.get('kappa_3par'),'{:.4f}')} [{f(st.get('p_3par'),'{:+.2f}')}] | {f(st.get('kappa_local_tail'),'{:.4f}')} | — | — | {f(st.get('A_2par'),'{:.2f}')} | — |")
P("")

# ---------------------------------------------------------------- R: renormalised stress tensor
P("### ตาราง R — เทนเซอร์พลังงาน–ความเครียดที่ renormalise แบบ adiabatic อันดับ 4 (หน่วย $H_{\\rm cl}^4$; $\\rho/\\rho_c=\\epsilon\\tilde\\rho/3$)\n")
P("| พื้นหลัง | $\\tilde\\rho(0)$ [$\\mu_R$=0.1 / 1 / 10 $k_B$] | $\\tilde p(0)$ ($\\mu_R=k_B$) | $d\\tilde\\rho/d\\ln\\mu_R=e_4/2\\pi^2$ | conservation (max rel) | UV tail | $a^4\\tilde\\rho$(10 $t_B$) vs $I_3/\\pi^2$ | $E_B$ ที่ $\\lvert\\rho_{\\rm GW}/\\rho_c\\rvert(0)<10^{-2}$ ($\\mu_R=k_B$ / แย่สุด) |")
P("|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|")
for bg in ("BG-1", "BG-2", "BG-3"):
    d = P2.get(bg)
    if not d:
        continue
    P(f"| {BGNAME[bg]} | {f(d['rho0']['0.1'],'{:+.5f}')} / {f(d['rho0']['1.0'],'{:+.5f}')} / {f(d['rho0']['10.0'],'{:+.5f}')} | {f(d['p0']['1.0'],'{:+.5f}')} | "
      f"{f(d['muR_log_coeff'],'{:.5f}')} | {e(d['conservation_maxrel'],1)} | {e(d['tail_frac0'],1)} | {f(d['late_a4rho'],'{:.4f}')} vs {f(d['I3_over_pi2'],'{:.4f}')} | "
      f"{e(d['EB_threshold_1em2_GeV'])} / {e(d['EB_threshold_1em2_worst_muR_GeV'])} GeV |")
dk = P2.get("BG-1", {}).get("dense_k_control")
if dk:
    P(f"\nกริด k หนาแน่น (BG-1, $N_k$ = {dk['N_k']}): $\\tilde\\rho(0)$ = {f(dk['rho0'],'{:+.7f}')} (กริด log 120: {f(P2['BG-1']['rho0']['1.0'],'{:+.7f}')}); "
      f"$a^4\\tilde\\rho$(10 $t_B$) = {f(dk['late_a4rho'],'{:.5f}')}; conservation {e(dk['conservation_maxrel'],1)}")
P("")
prof = P2.get("BG-1", {}).get("profile")
if prof:
    P("### ตาราง R2 — โปรไฟล์เวลา $\\rho_{\\rm GW}^{\\rm ren}(t)/\\rho_c$ และ $p^{\\rm ren}_{\\rm GW}(t)/\\rho_c$ ที่ LQC γ = 0.2375 (BG-1, $\\mu_R=k_B$; $t_B=1/(2H_{\\rm cl})$)\n")
    ts = np.array(prof["t"])
    eps = LQC["0.2375"]["eps"]
    P("| $t/t_B$ | " + " | ".join(f"{tq / 0.5:+.0f}" if abs(tq / 0.5) >= 1 else f"{tq / 0.5:+.1f}" for tq in (-5, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 5)) + " |")
    P("|:---|" + ":---:|" * 11)
    for lab, key in (("$\\rho_{\\rm GW}/\\rho_c$", "rho_mu1.0"), ("$p_{\\rm GW}/\\rho_c$", "p_mu1.0")):
        P(f"| {lab} | " + " | ".join(f(eps / 3 * float(np.interp(tq, ts, prof[key])), '{:+.3f}') for tq in (-5, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 5)) + " |")
    P(f"| $\\rho_{{\\rm rad}}/\\rho_c$ | " + " | ".join(f(1 / float(np.interp(tq, ts, prof['a']))**4, '{:.3f}') for tq in (-5, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 5)) + " |")
    P("")

# ---------------------------------------------------------------- B: back-reaction
br = P2.get("backreaction", {})
if br:
    P("### ตาราง B — Back-reaction แบบ self-consistent (Picard; reduction of order สำหรับพจน์ local อันดับ 4; low-pass σ = $t_B$/10)\n")
    P("| ε | $E_B$ [GeV] | low-pass | สถานะ | รอบ | $\\max\\lvert\\Delta r_{\\rm GW}\\rvert$ สุดท้าย | $r_{\\rm GW}(0)$ อันดับหนึ่ง (กรองแล้ว) → self-consistent | การเลื่อนจาก back-reaction | constraint max | $\\rho_{\\rm GW}/\\rho_{\\rm tot}$ ($t$=10 $t_B$) |")
    P("|:---:|:---:|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|")
    for key, r in br.items():
        it = r["iterations"]
        last = it[-1] if it else {}
        P(f"| {f(r['eps'],'{:.4g}')} | {e(r['E_B_GeV'])} | {'σ=' + str(r['sigma_lowpass']) if r.get('sigma_lowpass') else 'ไม่กรอง'} | {r['status']} | {len(it)} | "
          f"{e(last.get('max_abs_change_rGW'),1)} | {f(r.get('rGW0_first_lowpass', r['rGW0_first']),'{:+.4e}')} → "
          f"{f(r['rGW0_final'],'{:+.4e}') if r['status'] == 'CONVERGED' else 'ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด ' + f(r['rGW0_final'],'{:+.3e}') + '; สูงสุด ' + e(max([h['rGW0'] for h in it] or [float('nan')]), 1) + ')'} | "
          f"{f(r['backreaction_shift'] * 100,'{:+.2f}') + ' %' if r.get('backreaction_shift') is not None else '—'} | {e(last.get('constraint_max'),1)} | {f(last.get('late_OmegaGW'),'{:.4f}')} |")
    P("")

# ---------------------------------------------------------------- L: non-linearity
nlr = P3.get("nonlinearity", {})
if nlr:
    P("### ตาราง L — ความไม่เชิงเส้น (Isaacson / $\\epsilon_{\\rm nl}=\\sqrt{P_T}$) ที่ LQC และ $E_{B,\\max}^{\\rm pert}$ ($\\max_k P_T<10^{-2}$)\n")
    P("| พื้นหลัง | γ | $H_{\\rm cl}/M$ | $\\max P_T^{\\rm prim}$ | $\\epsilon_{\\rm nl}$ | $h_{\\rm rms}$ | $\\rho_{\\rm GW}/\\rho_{\\rm rad}$ หลัง bounce | $E_{B,\\max}^{\\rm pert}$ [GeV] |")
    P("|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|")
    for bg in BGS:
        row = nlr[bg]
        for g_ in ("0.2375", "0.274"):
            q = row["lqc"][g_]
            P(f"| {BGNAME[bg]} | {g_} | {f(q['H_cl_over_M'],'{:.2f}')} | {f(q['PT_max'],'{:.1f}')} | {f(q['eps_nl'],'{:.2f}')} | {f(q['h_rms'],'{:.2f}')} | {f(q['Omega_GW_after_bounce'],'{:.2f}')} | {e(row['EB_max_pert_GeV'])} |")
    P("")

# ---------------------------------------------------------------- T: thermalisation
th = P3.get("thermalisation")
if th:
    P("### ตาราง T — Graviton thermalisation ที่ bounce (ช่วงความไม่แน่นอน $c_\\sigma\\in[1/64\\pi,\\,1]$)\n")
    P("| γ | $T_b/M$ ($T_b$ GeV) | trans-Planckian | $\\Gamma_{gX}/H_{\\rm cl}$ ที่ $T_b$ | $N_{\\rm int}$ ตลอด bounce | $T_{\\rm dec}$ [GeV] (GR) | thermalise? |")
    P("|:---:|:---:|:---:|:---:|:---:|:---:|:---:|")
    for g_, row in th["per_gamma"].items():
        lo, hi = row["c_sigma_min"], row["c_sigma_max"]
        P(f"| {g_} | {f(row['T_b_over_M'],'{:.3f}')} ({e(row['T_b_GeV'])}) | {'ใช่' if row['trans_planckian'] else 'ไม่'} | {e(lo['Gamma_gX_over_Hcl'],1)} … {e(hi['Gamma_gX_over_Hcl'],1)} | "
          f"{e(lo['N_int_bounce'],1)} … {e(hi['N_int_bounce'],1)} | {e(hi['T_dec_GeV'])} … {e(lo['T_dec_GeV'])} | {'ใช่' if lo['thermalised'] else 'ไม่'} (c_σ min) / {'ใช่' if hi['thermalised'] else 'ไม่'} (c_σ max) |")
    P(f"\nเพดาน thermal: $\\Delta N_{{\\rm eff}}^{{\\rm eq}}$ = {f(th['dNeff_eq'],'{:.4f}')} (สูตรตามตัวอักษรที่ไม่มี $(11/4)^{{4/3}}$: {f(th['dNeff_eq_literal'],'{:.4f}')}) ⇒ z(Planck) = {f(th['z_planck_eq'],'{:+.2f}')}, z(P-ACT-LB) = {f(th['z_pact_eq'],'{:+.2f}')}\n")

# ---------------------------------------------------------------- M: multi-cycle
if P4:
    P("### ตาราง M — $E_{B,\\max}(m)$ [GeV] หลัง $m$ วัฏจักร (decohered stimulated, BG-1); ข้อจำกัดรวม = min(BBN, P-ACT 2σ, $\\max P_T<10^{-2}$)\n")
    ms = (1, 2, 3, 5, 10, 20, 50, 100, 1000, 10**6)
    P("| $x_{\\rm IR}=k_{\\rm IR}/k_B$ | เกณฑ์ | " + " | ".join(f"m={m:g}" for m in ms) + " |")
    P("|:---:|:---|" + ":---:|" * len(ms))
    for xir in ("x_IR=1e-4", "x_IR=1e-2", "x_IR=1"):
        rows = {r["m"]: r for r in P4["BG-1"][xir]}
        for lab, key in (("BBN", "log10_EBmax_BBN"), ("P-ACT 2σ", "log10_EBmax_P-ACT 2sigma"), ("perturbative", "log10_EBmax_pert"), ("**รวม**", "log10_EBmax_all")):
            P(f"| {xir.split('=')[1]} | {lab} | " + " | ".join(eb(rows[m][key]) if m in rows else "—" for m in ms) + " |")
    P("")
    P("| พื้นหลัง ($x_{\\rm IR}=10^{-4}$, รวม) | " + " | ".join(f"m={m:g}" for m in ms) + " |")
    P("|:---|" + ":---:|" * len(ms))
    for bg in ("BG-1", "BG-2", "BG-3"):
        rows = {r["m"]: r for r in P4[bg]["x_IR=1e-4"]}
        P(f"| {BGNAME[bg]} | " + " | ".join(eb(rows[m]["log10_EBmax_all"]) if m in rows else "—" for m in ms) + " |")
    P("")
    P("### ตาราง M2 — $n_{\\max}(E_B)$: จำนวนวัฏจักรสูงสุดที่ผ่านเกณฑ์ (BG-1, decohered)\n")
    P("| $E_B$ [GeV] | BBN ($x_{\\rm IR}$=1e-4 / 1e-2 / 1) | P-ACT 2σ ($x_{\\rm IR}$=1e-4 / 1e-2 / 1) |")
    P("|:---:|:---:|:---:|")
    for row in P4["nmax_vs_EB_BG1"]:
        if abs(row["log10_EB"] - round(row["log10_EB"])) > 1e-9:
            continue
        P(f"| 1e{row['log10_EB']:.0f} | {row['nmax_BBN_x_IR=1e-4']} / {row['nmax_BBN_x_IR=1e-2']} / {row['nmax_BBN_x_IR=1']} | "
          f"{row['nmax_P-ACT 2sigma_x_IR=1e-4']} / {row['nmax_P-ACT 2sigma_x_IR=1e-2']} / {row['nmax_P-ACT 2sigma_x_IR=1']} |")
    P("\n(ค่า 50 = ขอบบนของการสแกน m = 1…50 ก่อนช่วง 100…1e6; ค่าในตาราง M ใช้ตรวจ m ใหญ่)\n")
    co = P4["coherent_BG1"]
    P("### ตาราง M3 — วัฏจักรแบบ coherent (Floquet) vs decohered: อัตราการโตของ $n$ ต่อรอบ (BG-1)\n")
    P("(คอลัมน์สุดท้าย = $(1/m)\\ln\\langle U_{m-1}(x)^2\\rangle_\\theta$ ที่ m = 50: รวมการโตแบบ secular $\\propto m^2$ ใกล้ขอบ band ด้วย จึงอาจเกินค่า max ของ band เมื่อ band แคบมาก — เปรียบเทียบกับ decohered ที่โต $\\propto m$ ในกรณีเดียวกัน)\n")
    P("| $x$ | $\\lvert\\beta\\rvert^2$ | band fraction $(2/\\pi)\\arccos(1/\\lvert\\alpha\\rvert)$ | decohered $\\ln(1+2\\lvert\\beta\\rvert^2)$ | coherent max $2\\ln(\\lvert\\alpha\\rvert+\\lvert\\beta\\rvert)$ | coherent เฉลี่ยเฟส (m=50) |")
    P("|:---:|:---:|:---:|:---:|:---:|:---:|")
    xs = np.array(co["x"]); n1 = np.array(P1["BG-1"]["n"])
    for xq_ in (1e-2, 0.1, 0.3, 1.0, 2.0, 3.0, 5.0):
        j = int(np.argmin(np.abs(np.log(xs / xq_))))
        P(f"| {f(xs[j],'{:.3g}')} | {e(n1[j])} | {f(co['band_fraction'][j],'{:.3f}')} | {f(co['growth_decohered'][j],'{:.3g}')} | {f(co['growth_coherent_max'][j],'{:.3g}')} | {f(co['growth_coherent_avg_m50'][j],'{:.3g}')} |")
    P("")
    P("### ตาราง M4 — เอนโทรปี squeezing ต่อ bounce $(\\Delta S/S)_{\\rm GW}$ (∝ $\\epsilon^{3/4}$)\n")
    P("| พื้นหลัง | $a^3 s_{\\rm GW}$ [$k_B^3$] | γ=0.2375 | γ=0.274 | sharp-cutoff M6 (γ=0.2375) | ค่าที่ $E_B=10^{16}$ GeV |")
    P("|:---|:---:|:---:|:---:|:---:|:---:|")
    for bg in ("BG-1", "BG-2", "BG-3"):
        en = P4["entropy"][bg]
        eps16 = (1e16 / K["M_GeV"])**4 / 3
        P(f"| {BGNAME[bg]} | {f(en['a3_sGW'],'{:.4f}')} | {f(en['lqc']['0.2375']['dS_over_S'],'{:.3f}')} | {f(en['lqc']['0.274']['dS_over_S'],'{:.3f}')} | "
          f"{f(en['sharp']['lqc']['0.2375']['dS_over_S'],'{:.3f}')} | {e(en['dS_over_S_per_eps34'] * eps16**0.75)} |")
    P("")

# ---------------------------------------------------------------- O: observational scorecard
if P5:
    P("### ตาราง O — Observational scorecard (z = (pred − obs)/σ, σ = stat ⊕ syst ตาม OBSERVATIONAL_BENCHMARKS_2026.md)\n")
    P("| กรณี | $E_B$ [GeV] | $\\Omega_{\\rm GW}h^2$ (BBN ≤ 1.232e-6) | $\\Delta N_{\\rm eff}$ | z Planck (2.99±0.17) | z P-ACT-LB (2.86±0.13) | $r_{0.05}$ (BK18 < 0.036) | $f_{\\rm peak}$ [Hz] |")
    P("|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|")
    for lab, o in P5.items():
        P(f"| {lab} | {e(o['E_B_GeV'])} | {e(o['OmGW_h2'])} (×{e(o['BBN_ratio'],1)}) **{o['BBN_status']}** | {e(o['dNeff'])} | {f(o['z_planck'],'{:+.2f}')} **{o['planck_status']}** | "
          f"{f(o['z_pact'],'{:+.2f}')} **{o['pact_status']}** | {e(o.get('r_star'),1) + ' ' + o.get('r_status', '') if 'r_star' in o else '—'} | {e(o.get('f_peak_Hz')) if 'f_peak_Hz' in o else '—'} |")
    P("")
    P("### ตาราง D — $\\Omega_{\\rm GW}(f)h^2$ ที่แถบเครื่องวัด (ความไวเป็น INPUT ภายนอก benchmark file)\n")
    dets = list(K["detectors"].keys())
    P("| กรณี | " + " | ".join(dets) + " |")
    P("|:---|" + ":---:|" * len(dets))
    for lab, o in P5.items():
        if "detectors" not in o:
            continue
        P(f"| {lab} | " + " | ".join(f"{e(o['detectors'][d]['OmGW_h2'],1)} ({'ตรวจได้' if o['detectors'][d]['detectable'] else 'ไม่'})" for d in dets) + " |")
    P("\nความไวอ้างอิง: " + "; ".join(f"{d}: {e(v['Omh2'],0)} — {v['ref']}" for d, v in K["detectors"].items()) + "\n")
    sw = P1["BG-4"].get("EB_sweep", [])
    P("### ตาราง E — สแกน $E_B$ (DHOST Ia / BG-4: เฉพาะ ε ที่เปลี่ยน)\n")
    P("| $E_B$ [GeV] | ε | $\\max P_T^{\\rm prim}$ | $\\Omega_{\\rm GW}h^2$ exact | sharp M6 | $\\Delta N_{\\rm eff}$ |")
    P("|:---:|:---:|:---:|:---:|:---:|:---:|")
    for r in sw:
        if abs(r["log10_EB"] - round(r["log10_EB"])) > 1e-9:
            continue
        P(f"| 1e{r['log10_EB']:.0f} | {e(r['eps'])} | {e(r['PTprim_max'])} | {e(r['OmGW_h2'])} | {e(r['OmGW_h2_sharp'])} | {e(r['dNeff'])} |")
    P("")

# ---------------------------------------------------------------- X: convergence
if C:
    P("### ตาราง X — Convergence & cross-check\n")
    P("| การทดสอบ | ผล |")
    P("|:---|:---|")
    for bg, w in C.get("wronskian", {}).items():
        P(f"| Wronskian {BGNAME[bg]} (ทุก k) | max $\\lvert W-i\\rvert$ = {e(w['abs_max'],1)} ({w['n_abs_ok']}/{w['N']} < 1e-10); max $\\lvert W-i\\rvert/(1+2n)$ = {e(w['rel_max'],1)} |")
    for key, r in C.get("radau", {}).items():
        P(f"| Radau vs DOP853 {key} | n = {f(r['n_DOP853'],'{:.12e}')} vs {f(r['n_Radau'],'{:.12e}')} (rel {e(r['rel'],1)}) |")
    for bg in ("BG-1", "BG-2", "BG-3"):
        rows = C.get(bg, {})
        for lab, row in rows.items():
            if lab == "N_k=120,kmax=30":
                continue
            P(f"| {BGNAME[bg]}: {lab} vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\\Omega_{{\\rm GW}}^{{\\rm exact}}$) = {f(row['I3_rel'],'{:+.1e}')}" +
              (f"; Δ$\\tilde\\rho(0)$/$\\tilde\\rho(0)$ = {f(row['rho0_rel'],'{:+.1e}')}" if "rho0_rel" in row else "") + f"; max W rel {e(row['wronskian_rel_max'],1)} |")
    P(f"| BG-4 (conformal τ) vs BG-1 (cosmic t) | max rel diff = {e(P1['BG-4']['conformal_vs_cosmic_maxrel'],1)} (n>1e-18), {e(P1['BG-4']['conformal_vs_cosmic_maxrel_x_le_10'],1)} (x ≤ 10) |")
    P(f"| BG-2 conformal τ cross-check | max rel diff = {e(P1['BG-2']['conformal_check']['maxrel'],1)} |")
    P(f"| IR closed form BG-1 ($n x^2\\to D^2$ = {f(R['symbolic']['IR_bg1']['n_x2_limit'],'{:.10f}')}) | rel dev {e(P1['BG-1'].get('IR_closed_form_dev'),1)} |")
    P("")

(HERE / "results" / "M7_tables.md").write_text("\n".join(out) + "\n")
print(f"wrote results/M7_tables.md ({len(out)} lines)")


# ---------------------------------------------------------------- narrative values (every number in the report text comes from here)
def tables_by_id(lines):
    """split the rendered tables into blocks keyed by their id ("V", "S", ..., "X")."""
    blocks, cur, key = {}, [], None
    for ln in lines:
        if ln.startswith("### ตาราง "):
            if key:
                blocks[key] = cur
            key = ln.split()[2]
            cur = [ln]
        elif key:
            cur.append(ln)
    if key:
        blocks[key] = cur
    return {k_: "\n".join(v).strip() + "\n" for k_, v in blocks.items()}


def values():
    Vv = {}
    for g_, tag in (("0.2375", "g1"), ("0.274", "g2")):
        Vv[f"eps_{tag}"] = f(LQC[g_]["eps"], "{:.2f}")
        Vv[f"EB_{tag}"] = e(LQC[g_]["E_B_GeV"])
        o = P5[f"LQC gamma={g_} [BG-1]"]
        Vv[f"Om_{tag}"] = e(o["OmGW_h2"]); Vv[f"dN_{tag}"] = f(o["dNeff"], "{:.1f}")
        Vv[f"zP_{tag}"] = f(o["z_planck"], "{:+.0f}"); Vv[f"zA_{tag}"] = f(o["z_pact"], "{:+.0f}")
        Vv[f"BBNx_{tag}"] = f(o["BBN_ratio"], "{:.0f}")
        Vv[f"Omsh_{tag}"] = e(P1["BG-1"]["summary"]["lqc"][g_]["OmGW_h2_sharp"])
        Vv[f"PT_{tag}"] = f(P1["BG-1"]["summary"]["lqc"][g_]["PTprim_max"], "{:.0f}")
        q = P3["nonlinearity"]["BG-1"]["lqc"][g_]
        Vv[f"Hcl_{tag}"] = f(q["H_cl_over_M"], "{:.1f}"); Vv[f"OmB_{tag}"] = f(q["Omega_GW_after_bounce"], "{:.1f}")
        Vv[f"hrms_{tag}"] = f(q["h_rms"], "{:.0f}")
        rr = P2["BG-1"]["rhoGW_over_rhoc_0_LQC"][g_]
        for mu, t_ in (("0.1", "lo"), ("1.0", "mid"), ("10.0", "hi")):
            Vv[f"rho_{tag}_{t_}"] = f(rr[mu], "{:+.2f}")
        Vv[f"dS_{tag}"] = f(P4["entropy"]["BG-1"]["lqc"][g_]["dS_over_S"], "{:.2f}")
        th = P3["thermalisation"]["per_gamma"][g_]
        Vv[f"Tb_{tag}"] = f(th["T_b_over_M"], "{:.2f}")
        Vv[f"Nint_lo_{tag}"] = e(th["c_sigma_min"]["N_int_bounce"], 1); Vv[f"Nint_hi_{tag}"] = e(th["c_sigma_max"]["N_int_bounce"], 1)
    for bg, tag in (("BG-1", "1"), ("BG-2", "2"), ("BG-3", "3")):
        Vv[f"ratio{tag}"] = f(P1[bg]["summary"]["exact_over_sharp"], "{:.0f}")
        Vv[f"OmBG{tag}"] = e(P1[bg]["summary"]["lqc"]["0.2375"]["OmGW_h2_exact"])
        Vv[f"dS{tag}"] = f(P4["entropy"][bg]["lqc"]["0.2375"]["dS_over_S"], "{:.2f}")
        Vv[f"rho0_{tag}"] = f(P2[bg]["rhoGW_over_rhoc_0_LQC"]["0.2375"]["1.0"], "{:+.2f}")
        Vv[f"EBpert{tag}"] = e(P1[bg]["summary"]["EB_pert_PT_1e-2_GeV"])
        Vv[f"EBbr{tag}"] = e(P2[bg]["EB_threshold_1em2_GeV"]); Vv[f"EBbrw{tag}"] = e(P2[bg]["EB_threshold_1em2_worst_muR_GeV"])
        Vv[f"PTmax{tag}"] = f(P1[bg]["summary"]["lqc"]["0.2375"]["PTprim_max"], "{:.0f}")
    Vv["dSsharp"] = f(P4["entropy"]["BG-1"]["sharp"]["lqc"]["0.2375"]["dS_over_S"], "{:.3f}")
    Vv["IRsharp"] = f(P4["entropy"]["BG-1"]["sharp"]["IR_nx2"], "{:.2f}")
    st1, st2 = P1["BG-1"]["stokes"], P1["BG-2"]["stokes"]
    Vv["k1"] = f(st1["kappa_local_tail"], "{:.4f}"); Vv["k1ex"] = f(st1["kappa_exact"], "{:.4f}"); Vv["k1dev"] = f(abs(st1["kappa_local_tail_reldev"]) * 100, "{:.2f}")
    Vv["k2"] = f(st2["kappa_local_tail"], "{:.4f}"); Vv["k2ex"] = f(st2["kappa_exact"], "{:.4f}"); Vv["k2dev"] = f(abs(st2["kappa_local_tail_reldev"]) * 100, "{:.2f}")
    Vv["k3"] = f(P1["BG-3"]["stokes"]["kappa_local_tail"], "{:.3f}")
    tw = P1.get("BG-3_tw", {})
    Vv["k3tw01"] = f(tw.get("0.1", {}).get("stokes", {}).get("kappa_2par"), "{:.3f}"); Vv["k3tw1"] = f(tw.get("1.0", {}).get("stokes", {}).get("kappa_2par"), "{:.3f}")
    Vv["D2"] = f(R["symbolic"]["IR_bg1"]["n_x2_limit"], "{:.6f}"); Vv["D2dev"] = e(P1["BG-1"]["IR_closed_form_dev"], 1)
    Vv["xpeak1"] = f(P1["BG-1"]["summary"]["x_peak"], "{:.2f}")
    Vv["muRcoef"] = f(P2["BG-1"]["muR_log_coeff"], "{:.4f}")
    Vv["rho0BG1"] = f(P2["BG-1"]["rho0"]["1.0"], "{:+.4f}")
    Vv["late1"] = f(P2["BG-1"]["late_a4rho"], "{:.4f}"); Vv["I3pi1"] = f(P2["BG-1"]["I3_over_pi2"], "{:.4f}")
    # back-reaction
    br = P2["backreaction"]
    conv = [r for k_, r in br.items() if "unfiltered" not in k_ and r["status"] == "CONVERGED"]
    div = [r for k_, r in br.items() if "unfiltered" not in k_ and r["status"].startswith(("DIVERGED", "NO BOUNCE"))]
    nc = [r for k_, r in br.items() if "unfiltered" not in k_ and r["status"] == "not converged"]
    Vv["br_eps_nc"] = ", ".join(f(r["eps"], "{:.3g}") for r in nc) if nc else "—"
    Vv["br_eps_conv"] = f(max(r["eps"] for r in conv), "{:.3g}") if conv else "—"
    Vv["br_EB_conv"] = e(max(r["E_B_GeV"] for r in conv)) if conv else "—"
    Vv["br_eps_div"] = f(min(r["eps"] for r in div), "{:.3g}") if div else "—"
    Vv["br_EB_div"] = e(min(r["E_B_GeV"] for r in div)) if div else "—"
    rb = br.get("0.1")
    if rb:
        Vv["br01_first"] = f(rb.get("rGW0_first_lowpass", rb["rGW0_first"]), "{:.4e}"); Vv["br01_final"] = f(rb["rGW0_final"], "{:.4e}")
        Vv["br01_shift"] = f(rb["backreaction_shift"] * 100, "{:+.2f}") if rb.get("backreaction_shift") is not None else "—"
    for key_, tag_ in (("0.5", "05"), ("1", "1"), ("2", "2")):
        r_ = br.get(key_)
        if r_:
            Vv[f"br{tag_}_status"] = r_["status"]
            Vv[f"br{tag_}_shift"] = f(r_["backreaction_shift"] * 100, "{:+.1f}") if r_.get("backreaction_shift") is not None else "—"
    unf = [(k_, r) for k_, r in br.items() if "unfiltered" in k_]
    Vv["br_unf"] = "; ".join(f"ε = {f(r['eps'],'{:.3g}')}: {r['status']}" for k_, r in unf)
    # thermal
    th = P3["thermalisation"]
    Vv["dNeq"] = f(th["dNeff_eq"], "{:.3f}"); Vv["dNeq_lit"] = f(th["dNeff_eq_literal"], "{:.4f}")
    Vv["zPeq"] = f(th["z_planck_eq"], "{:+.2f}"); Vv["zAeq"] = f(th["z_pact_eq"], "{:+.2f}")
    # multi-cycle
    need = P4["log10_EBmax_needed_BG1"]
    for xir, tag in (("x_IR=1e-4", "a"), ("x_IR=1e-2", "b"), ("x_IR=1", "c")):
        for m, mt in ((1, "1"), (10, "10"), (1000, "1e3"), (10**6, "1e6")):
            Vv[f"EBm{mt}{tag}"] = eb(need[f"all|{xir}|m={m}"])
    co = P4["coherent_BG1"]["at_x1"]
    Vv["coh_x"] = f(co["x"], "{:.2f}"); Vv["coh_band"] = f(co["band_fraction"], "{:.2f}")
    Vv["coh_dec"] = f(co["g_dec"], "{:.2f}"); Vv["coh_max"] = f(co["g_coh_max"], "{:.2f}"); Vv["coh_avg"] = f(co["g_coh_avg"], "{:.2f}")
    xs1 = np.array(P1["BG-1"]["x"]); n1 = np.array(P1["BG-1"]["n"])
    from scipy.integrate import simpson
    w_ = xs1**4 * n1
    I_tot = simpson(w_, x=np.log(xs1)); m_ = xs1 <= 0.5
    I_below = simpson(w_[m_], x=np.log(xs1[m_]))
    Vv["I3_above_cut_pct"] = f((1 - I_below / I_tot) * 100, "{:.0f}")
    Vv["IR_ratio"] = f(R["symbolic"]["IR_bg1"]["n_x2_limit"] / P4["entropy"]["BG-1"]["sharp"]["IR_nx2"], "{:.1f}")
    pr = P2["BG-1"]["profile"]; ts_ = np.array(pr["t"]); rr_ = np.array(pr["rho_mu1.0"]); aa_ = np.array(pr["a"])
    for g_, tag in (("0.2375", "g1"), ("0.274", "g2")):
        rg = LQC[g_]["eps"] / 3 * rr_
        j_ = int(np.argmax(rg))
        Vv[f"rhoGWmax_{tag}"] = f(rg[j_], "{:.2f}"); Vv[f"t_rhoGWmax_{tag}"] = f(ts_[j_] / 0.5, "{:+.1f}")
        Vv[f"Rtotmax_{tag}"] = f(float(np.max(rg + 1 / aa_**4)), "{:.2f}")
    nm = {r["log10_EB"]: r for r in P4["nmax_vs_EB_BG1"]}
    for lg in (16.0, 17.0, 18.0):
        r = nm.get(lg)
        if r:
            Vv[f"nmax{int(lg)}"] = f"{r['nmax_BBN_x_IR=1e-4']} / {r['nmax_BBN_x_IR=1e-2']} / {r['nmax_BBN_x_IR=1']}"
    # DHOST
    for lg in (15, 16, 17, 18):
        o = P5[f"DHOST Ia E_B=1e{lg} GeV [BG-4]"]
        Vv[f"OmD{lg}"] = e(o["OmGW_h2"], 1); Vv[f"fD{lg}"] = e(o["f_peak_Hz"], 1); Vv[f"PTD{lg}"] = e(o["PTprim_max"], 1)
        Vv[f"zAD{lg}"] = f(o["z_pact"], "{:+.2f}")
    # convergence
    if C:
        Vv["radau_max"] = e(max(r["rel"] for r in C["radau"].values()), 1)
        Vv["Nk_I3"] = e(max(abs(C[bg]["N_k=240,kmax=30"]["I3_rel"]) for bg in ("BG-1", "BG-2", "BG-3")), 1)
        Vv["Nk_rho"] = e(abs(C["BG-1"]["N_k=240,kmax=30"].get("rho0_rel", float("nan"))), 1)
        if "N_k=120,kmax=40" in C["BG-1"]:
            Vv["km_rho1"] = e(abs(C["BG-1"]["N_k=120,kmax=40"]["rho0_rel"]), 1)
            Vv["km_rho3"] = e(abs(C["BG-3"]["N_k=120,kmax=40"].get("rho0_rel", float("nan"))), 1)
            Vv["rtol_I3"] = e(max(abs(C[bg]["N_k=120,kmax=30,rtol=1e-11"]["I3_rel"]) for bg in ("BG-1", "BG-2", "BG-3")), 1)
            Vv["eta_I3"] = e(max(abs(C[bg]["N_k=120,kmax=30,eta=1e-7"]["I3_rel"]) for bg in ("BG-1", "BG-2", "BG-3")), 1)
        w = C["wronskian"]
        Vv["W_rel"] = e(max(v["rel_max"] for v in w.values()), 1)
        Vv["W_abs_ok"] = ", ".join(f"{k_} {v['n_abs_ok']}/{v['N']}" for k_, v in w.items())
    Vv["conf_max"] = e(P1["BG-4"]["conformal_vs_cosmic_maxrel_x_le_10"], 1)
    return Vv


tpl_path = HERE / "M7_report_template.md"
if tpl_path.exists():
    import re
    Vv = values()
    TB = tables_by_id(out)
    txt = tpl_path.read_text()

    def sub_(m_):
        key = m_.group(1)
        if key.startswith("TABLE:"):
            return TB[key.split(":", 1)[1]]
        if key not in Vv:
            raise KeyError(f"template placeholder {key} has no JSON-derived value")
        return Vv[key]
    rep = re.sub(r"\{\{([^}]+)\}\}", sub_, txt)
    (HERE / "REPORT_OH9_NONLINEAR_GW_BOUNCE.md").write_text(rep)
    print(f"wrote REPORT_OH9_NONLINEAR_GW_BOUNCE.md ({len(rep.splitlines())} lines) from M7_report_template.md")
