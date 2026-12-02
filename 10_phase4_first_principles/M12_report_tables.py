#!/usr/bin/env python3
"""Render every table of REPORT_M12_FIRST_PRINCIPLES_B1K.md (written to results/M12_tables.md) and every number of the report text
(placeholders {{key}} / {{TABLE:X}} in M12_report_template.md) directly from results/M12_results.json.  No number is typed by hand:
values() below only reads and formats JSON entries (and derives PASS/FAIL words from them)."""
import json
import math
import re
from pathlib import Path

import os

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ.get("M12_OUTDIR", str(HERE)))                       # dry runs write elsewhere
R = json.loads(Path(os.environ.get("M12_RESULTS", str(HERE / "results" / "M12_results.json"))).read_text())
P0, P1, P2, P3, P4, P5 = (R.get(k, {}) for k in ("part0", "part1", "part2", "part3", "part4", "part5"))
VD = R.get("verdict", {})
M_GEV = 1.220890e19 / math.sqrt(8 * math.pi)
R11 = json.loads((HERE.parent / "08_phase3b_deep_dives" / "results" / "M11_results.json").read_text())


def g(d, *keys, default=None):
    for k_ in keys:
        if isinstance(d, list) and isinstance(k_, int) and -len(d) <= k_ < len(d):
            d = d[k_]
            continue
        if not isinstance(d, dict) or k_ not in d:
            return default
        d = d[k_]
    return d


def f(x, fmt="{:.3g}"):
    if x is None:
        return "—"
    if isinstance(x, bool):
        return "ใช่" if x else "ไม่"
    if isinstance(x, str):
        try:
            x = float(x)
        except ValueError:
            return x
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


def tx(s):
    """sympy string -> inline math (cosmetic replacements only)."""
    if s is None:
        return "—"
    s = str(s)
    for a_, b_ in (("Derivative(P(X), X)", "P_X"), ("P(X)", "P"), ("Hdot", "HDOTX"), ("Kap", "KAPX"), ("mu2", "MUSQ"), ("Phidot", "PHIDOT"),
                   ("C2dot", "C2DOT"), ("PfX", "PFX"), ("sqrt(2)", "SQRTTWO")):
        s = s.replace(a_, b_)
    s = s.replace("**", "^").replace("*", "\\,")
    s = s.replace("HDOTX", "\\dot H").replace("KAPX", "\\mathcal K").replace("MUSQ", "\\mu^2").replace("PHIDOT", "\\dot\\Phi").replace("C2DOT", "\\dot c_\\Phi^2")
    s = s.replace("PFX", "P_{\\phi X}\\dot\\phi_c").replace("SQRTTWO", "\\sqrt2")
    s = re.sub(r"\bc2\b", "c_\\\\Phi^2", s)
    return f"${s}$"


T = {}


def _esc_math_pipes(line):
    """GFM splits table cells on every unescaped '|', also inside $...$: escape the pipes of math spans (|t - t_B|, max|Phi|, ...)."""
    parts = line.split("$")
    for i_ in range(1, len(parts), 2):
        parts[i_] = re.sub(r"(?<!\\)\|", r"\\|", parts[i_])
    return "$".join(parts)


def cx(s_):
    """plain-text cell content from the results (e.g. '|t - t_B| <= 25'): escape its pipes."""
    return re.sub(r"(?<!\\)\|", r"\\|", str(s_))


def table(name, lines):
    if lines:
        T[name] = "\n".join(_esc_math_pipes(l_) for l_ in lines) + "\n"


def ok(b):
    return "**PASS**" if b else "**FAIL**"


# ------------------------------------------------------------------ A0: M11 audit
a0 = P0.get("m11_audit", {})
if a0:
    fp_, fc_ = a0.get("fiducial_published", {}), a0.get("fiducial_corrected", {})
    L = ["| รายการ | ค่า | หมายเหตุ |", "|:---|:---|:---|",
         f"| สูตร F_S แบบ generic ที่ M11 ตีพิมพ์ vs การ derive แบบ function-form | ต่างกันสูงสุด {f(100 * num(a0.get('published_vs_function_form_max_rel')), '{:.1f}')}% | เทอมที่หายเป็นเชิงเส้นใน $\\dot{{\\mathcal K}}$: {f(a0.get('missing_term_linear_in_Kapdot'))} |",
         f"| สูตรที่แก้แล้ว (เก็บ $\\mathcal K(t)$ ไว้ก่อนอนุพันธ์) vs function-form | {e(a0.get('check_function_form_max_rel'), 1)} | ตรงกันแบบ exact |",
         f"| fiducial M11 (8001×121): $\\min F_S$ | {f(fp_.get('FS_min'), '{:.6f}')} → {f(fc_.get('FS_min'), '{:.6f}')} | ค่าสุดขั้วอยู่ที่ $H\\dot{{\\mathcal K}}=0$ |",
         f"| fiducial M11: $\\max c_s^2$ ($|t|\\le6$) | {f(fp_.get('cs2_max_bounce'), '{:.6f}')} → {f(fc_.get('cs2_max_bounce'), '{:.6f}')} | $\\max|\\delta c_s^2|$ = {e(a0.get('fiducial_max_abs_delta_cs2'))} |",
         f"| หน้าต่าง robustness ของ M11 | {a0.get('window_pass_published')}/{a0.get('window_total')} → **{a0.get('window_pass_corrected')}/{a0.get('window_total')}** | configuration ที่เปลี่ยนผล: {len(a0.get('window_flipped', []))} |",
         f"| ข้อสรุป | {a0.get('verdict', '—')} | erratum ของ M11 |"]
    table("A0", L)

# ------------------------------------------------------------------ S1: symbolic anatomy
sa, h0, fo, me, cv = P1.get("sign_audit", {}), P1.get("h0", {}), P1.get("fold", {}), P1.get("mediator", {}), P1.get("covariant", {})
if sa:
    L = ["| ปริมาณ (SymPy, residual 0) | ผล | หมายเหตุ |", "|:---|:---|:---|",
         f"| $\\rho$, $p$ ของ $P(X)$ ใน $(-,+,+,+)$ | {tx(sa['rho'])}, {tx(sa['p'])} | $\\rho+p=2XP_X$ (spec เขียน $-2XP_X$: เครื่องหมายผิด) |",
         f"| $c_\\Phi^2$ | {tx(sa['c2'])} (P1 = $P_X$, P2 = $P_{{XX}}$) | $c_\\Phi^2-1$ = {tx(sa['c2_minus_1'])} |",
         f"| forward amplitude ของ $c_2X^2$ | {tx(sa['forward_amplitude'])} | {sa['positivity']} |",
         f"| decoupling identity (canonical frame) | G_S symbolic residual {g(P1, 'crosscheck', 'GS_symbolic_residual')}, exact residual 0 ที่ {g(P1, 'crosscheck', 'n_points')} จุดสุ่ม | $m=\\mu^2\\dot\\phi_c$, $\\mathcal K=V_{{\\phi\\Phi}}\\dot\\phi_c\\dot\\Phi$ |",
         f"| $c_s^2(k\\to\\infty)|_{{H=0}}$ | {tx(h0.get('cs2_UV'))} | ไม่ขึ้นกับ $\\mathcal K$ และ $P_{{\\phi X}}$ |",
         f"| $c_s^2(k\\to0)|_{{H=0}}$ | {tx(h0.get('cs2_IR'))} | |",
         f"| $F_S(k\\to0)>0$ | $\\mathcal K>$ {tx(h0.get('Kap_min_F'))} | $G_S(k\\to0)>0$: $\\mathcal K>$ {tx(h0.get('Kap_min_G'))} |",
         f"| $c_s^2(\\infty)\\le1$ | $c_\\Phi^2\\le$ {tx(h0.get('c2_max'))} | threshold ต่ำสุด $\\mathcal K^*$ = {tx(h0.get('Kap_star'))} |",
         f"| เครื่องหมาย/ขอบล่างของ $V_{{\\phi_c\\Phi}}$ | {h0.get('Vcross_bound')} | AM–GM: {tx(h0.get('amgm_min'))} |",
         f"| clock: $D_c$ | {fo.get('Dc_identity')} | $\\mathcal K\\ge0$, $\\dot\\phi_c>0\\Rightarrow D_c>0$ |",
         f"| fold Jacobian ที่ $H=0$ | {fo.get('Cphi_at_H0')} | ที่ threshold: $\\mathcal K^*-3m\\dot H$ = {tx(fo.get('Kstar_minus_3mHdot'))} > 0 iff $w>2\\dot H$ |",
         f"| heavy mediator (tree) | $\\chi$ = {me.get('chi_solution')}; $L_{{\\rm eff}}$ = {me.get('L_eff')} | $P_{{XX}}$ = {tx(me.get('P_XX'))} > 0 อัตโนมัติ |",
         f"| induced potential / cross term | {tx(me.get('V_induced'))}; cross = {tx(me.get('cross_coefficient'))} = {tx(me.get('cross_in_c2_kap'))} | V_φΦ > 0 ได้ แต่ V_ΦΦ < 0 (ทิศ tachyonic ของ U) |",
         f"| covariant → ADM (40 หลัก, finite amplitude) | max residual {e(cv.get('max_residual'), 1)} | เทอม FP: {e(max([r_['residual'] for r_ in cv.get('new_terms', [])] or [float('nan')]), 1)} |"]
    di = P1.get("dt_identity", {})
    if di:
        L.insert(5, f"| minisuperspace: EL ของ $\\phi_c$ = constraint $3\\mu^2H+\\mu^2_\\Phi\\dot\\Phi=V_\\phi$ | residual {di['constraint_residual']} (ไม่มี $\\ddot\\phi_c$, $\\dot\\phi_c$: {f(di['no_phi_c_acceleration'])}) | ครอบคลุม $\\mu^2(\\phi_c,\\Phi)$ |")
        L.insert(6, f"| $\\frac{{d}}{{dt}}(3\\mu^2H)=V_{{\\phi\\phi}}\\dot\\phi_c+V_{{\\phi\\Phi}}\\dot\\Phi$ | residual {di['dt_identity_residual']} | Raychaudhuri บน Friedmann surface: residual {di['raychaudhuri_residual']} |")
        L.insert(7, f"| forward clock: {di['clock_equation']} | residual {di['clock_equation_residual']} | สมการที่ engine ใช้ |")
    table("S1", L)

# ------------------------------------------------------------------ FID: fiducial forward run
fid = P2.get("fp1_fiducial", {})
if fid:
    pars = fid.get("pars", {})
    L = ["| ปริมาณ | ค่า | หมายเหตุ |", "|:---|:---|:---|",
         f"| พารามิเตอร์คงที่ (7) | " + ", ".join(f"{k_} = {f(v_, '{:.6g}')}" for k_, v_ in pars.items()) + " | + สเกล $E_B$ |",
         f"| เริ่ม (forward) | $\\phi_{{c,i}}$ = {f(fid.get('x0'))}, $\\Phi_i$ = {f(fid.get('Phi0'), '{:.6f}')} (attractor เชิงวิเคราะห์ของโมเดล) | $H_i<0$, $|\\phi_c|\\gg\\sigma$ |",
         f"| bounce | $\\phi_c$ = {f(fid.get('phi_B'), '{:.6f}')}, $t$ = {e(fid.get('t_bounce_from_start'), 4)} หลังจุดเริ่ม | |",
         f"| $\\dot H=0$ | $t-t_B$ = " + ", ".join(f(x, '{:+.4f}') for x in fid.get('Hdot_zero_t', [])) + " | |",
         f"| DOP853 vs Radau ($|t-t_B|\\le25$) | Φ {e(fid.get('radau_rel_Phi_window'), 1)}, H {e(fid.get('radau_rel_H_window'), 1)} | rtol 1e-13 |",
         f"| free vs constraint-exact | ΔΦ {e(fid.get('reduced_vs_full_dPhi'), 1)}, ΔH {e(fid.get('reduced_vs_full_dH_rel'), 1)} | |",
         f"| Friedmann (free form) ในหน้าต่าง | rel {e(fid.get('friedmann_max_rel_window'), 1)}, abs {e(fid.get('friedmann_drift_abs_window'), 1)} | drift คงที่ (neutral) |",
         f"| $\\min\\dot\\phi_c$ (cusp) | {e(fid.get('phidot_min'))} | > 0 |",
         f"| $\\min D_c$; การเปลี่ยนเครื่องหมาย $C_\\phi$ | {e(fid.get('Dc_min'))}; {len(fid.get('Cphi_sign_changes_t', []))} ครั้ง | ไม่มี fold |",
         f"| EL อิสระ (40 หลัก) ที่ $t_B$, $\\dot H=0$ ทั้งสอง | max residual {e(fid.get('el_40_max'), 1)} | < 1e-38 |"]
    table("FID", L)

# ------------------------------------------------------------------ PROF: profiles
pr = P2.get("fp1_profiles", [])
if pr:
    L = ["| $t-t_B$ | $H$ | $\\dot H$ | $w$ | $c_\\Phi^2$ | $m=\\mu^2\\dot\\phi_c$ | $\\mathcal K$ | $\\mathcal K/\\mathcal K_{\\min}$ | $\\dot\\phi_c$ | $C_\\phi$ | $\\min_k G_S$ | $\\min_k F_S$ | $\\max_k c_s^2$ |",
         "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for q in pr:
        L.append(f"| {f(q['t'], '{:+.2f}')} | {e(q['H'])} | {e(q['Hdot'])} | {e(q['w'])} | {f(q['c2'], '{:.4f}')} | {e(q['m'])} | {e(q['Kap'])} | "
                 f"{f(q['Kap_over_Kmin'], '{:.2f}') if q.get('Kap_over_Kmin') else '—'} | {e(q['phidot'])} | {e(q['Cphi'])} | {f(q['GS_min_k'], '{:.3f}')} | "
                 f"{f(q['FS_min_k'], '{:.3f}')} | {f(q['cs2_max_k'], '{:.4f}')} |")
    table("PROF", L)

# ------------------------------------------------------------------ SCAN
sc = P2.get("fp1_scans", {})
if sc:
    L = ["| กริด | $\\min G_S$ | $\\min F_S$ | $c_s^2$ range | จุด $c_s^2\\ge1$ | $\\min(1-c_s^2)$ 50 หลัก | long double vs 50 หลัก | $\\min(1-c_s^2)/(1-c_\\Phi^2)$ | $\\min\\hat\\Delta/m$ |",
         "|:---|---:|---:|:---|---:|---:|---:|---:|---:|"]
    for g_, v in sc.items():
        L.append(f"| {g_} | {f(v['GS_min'], '{:.6f}')} | {f(v['FS_min'], '{:.6f}')} | [{f(v['cs2_min'], '{:.5f}')}, {f(v['cs2_max'], '{:.10f}')}] | {v['n_cs2_ge_1']} | "
                 f"{e(v['mp50_min_one_minus_cs2'], 3)} ({v['mp50_points']} จุด) | {e(v['longdouble_vs_mp50_max_rel'], 1)} | {f(v['min_gap_ratio'], '{:.5f}')} | {e(v['Dhat_over_m_min'])} |")
    table("SCAN", L)

# ------------------------------------------------------------------ BASIN / ROBUST / EDGES / FP2
bs, bb, rb, ed = P2.get("fp1_basin", {}), P2.get("fp1_basin_big", {}), P2.get("fp1_robust", {}), P2.get("fp1_edges", {})
if bs:
    L = ["| ปริมาณ | ค่า |", "|:---|:---|",
         f"| จำนวน trajectory | {bs['n']} ($\\phi_{{c,i}}$ × $\\Delta\\Phi_i$ × $(\\Omega_r,\\Omega_\\sigma)$ ≤ 0.3) |",
         f"| initial data ที่ admissible (Friedmann มีคำตอบจริง) | {bs['admissible_ic']} |",
         f"| bounce เรียบ (กริด 801×41 bounce-dense) | {bs['bounce']} |",
         f"| ผ่านทุกเกณฑ์ (801×41) | {bs['pass_all']} ({f(100 * bs['frac_pass'], '{:.1f}')}%) |"]
    if bb:
        L += [f"| bounce เรียบ (ไม่มี cusp/fold, $D_c>0$) | **{bb['smooth_bounce']}/{bb['n']}** ({f(100 * bb['frac_smooth'], '{:.1f}')}%) |",
              f"| ผ่านทุกเกณฑ์บน 8001×121 **และ** 16001×241 (+ 50 หลัก) | **{bb['pass_all_big']}/{bb['n']}** ({f(100 * bb['frac_pass_big'], '{:.1f}')}%) |",
              f"| สัดส่วนของไหลสูงสุดที่ bounce | {e(max([num(r_.get('Om_fluids_at_bounce')) for r_ in bb['rows'] if r_.get('Om_fluids_at_bounce') is not None] or [float('nan')]))} |"]
    table("BASIN", L)
if rb:
    L = ["| แกนพารามิเตอร์ | ค่า | ผ่าน (ต่อค่า) |", "|:---|:---|:---|"]
    for k_, vals in rb["axes"].items():
        L.append(f"| {k_} | {', '.join(f(v, '{:.4g}') for v in vals)} | {', '.join(str(rb['per_axis'][k_][str(v)]) if str(v) in rb['per_axis'][k_] else '—' for v in vals)} |")
    L.append(f"| **รวม** | {rb['n']} configuration | **{rb['n_pass']}/{rb['n']}** ({f(100 * rb['n_pass'] / max(rb['n'], 1), '{:.1f}')}%) |")
    table("ROBUST", L)
MODE_TH = {"pass": "ผ่าน", "superluminal": "superluminal", "cusp / clock stop": "นาฬิกาหยุด (fold หรือ cusp)",
           "unclassified (wall budget, DBI speed-limit regime)": "จัดประเภทไม่ได้ในงบเวลา (DBI ชน speed limit)",
           "no Friedmann root (inadmissible initial data)": "ไม่มีราก Friedmann", "no bounce": "ไม่มี bounce",
           "|t - t_B| <= 20 window not reached": "ไปไม่ถึงหน้าต่าง $|t-t_B|\\le20$", "ghost/gradient": "ghost/gradient", "error": "error"}


cc_ = P2.get("fp1_cusp_check", {})
EDGE_STOP = {(list(r_["pars"])[0], round(list(r_["pars"].values())[0], 12)): r_ for r_ in cc_.get("rows", []) if r_["source"] == "edge"}


def refined_modes(k_, v):
    """edge-sweep failure modes with the clock stops resolved by fp1_cusp_check (fold vs cusp, before/after the bounce)."""
    out_ = {}
    for r_ in v["rows"]:
        m_ = r_["mode"]
        c_ = EDGE_STOP.get((k_, round(r_["value"], 12))) if m_ == "cusp / clock stop" else None
        if c_ and c_.get("kind") in ("fold", "cusp"):
            m_ = f"clock {c_['kind']} {'หลัง' if c_.get('bounce_phi_c') is not None else 'ก่อน'} bounce"
        out_[m_] = out_.get(m_, 0) + 1
    return out_


def mode_th(m_):
    return "+".join(MODE_TH.get(q, q) for q in m_.split("+")) if m_ not in MODE_TH else MODE_TH[m_]


if ed:
    fidp = P2.get("fp1_fiducial", {}).get("pars", {})
    L = ["| พารามิเตอร์ (ตัวอื่นคงที่ที่ fiducial) | ค่า fiducial | ช่วงที่สแกน | ช่วงที่ผ่านทุกเกณฑ์ | จำนวนที่ผ่าน | จุดที่ไม่ผ่าน: สาเหตุ (จำนวน) |",
         "|:---|---:|:---|:---|---:|:---|"]
    for k_, v in ed.items():
        if not isinstance(v, dict) or "rows" not in v:
            continue
        vals = [r_["value"] for r_ in v["rows"]]
        pr = v.get("pass_range")
        ms = "; ".join(f"{mode_th(m_)} {n_}" for m_, n_ in sorted(refined_modes(k_, v).items(), key=lambda z: -z[1]) if m_ != "pass") or "—"
        L.append(f"| {k_} | {f(fidp.get(k_), '{:.4g}')} | [{f(min(vals), '{:.3g}')}, {f(max(vals), '{:.3g}')}] ({v['n']} จุด) | "
                 f"{'[' + f(pr[0], '{:.3g}') + ', ' + f(pr[1], '{:.3g}') + ']' if pr else 'ไม่มี'}{'' if v.get('contiguous', True) else ' (ไม่ต่อเนื่อง)'} | "
                 f"{v['n_pass']}/{v['n']} | {ms} |")
    table("EDGES", L)
if cc_:
    L = ["| แหล่ง | จำนวนการหยุด | fold ($D_c\\to0$, $|\\dot\\phi_c|\\to\\infty$) | cusp ($\\dot\\phi_c\\to0$) | หลัง bounce ($t-t_B$ ของ fold) | ก่อน bounce | pole เดียวกันในรูปแบบ constraint-exact | rerun bit-identical |",
         "|:---|---:|---:|---:|:---|:---|:---|---:|"]
    for src_, lab_ in (("robust", "robustness map (±25%)"), ("edge", "edge sweeps 1 มิติ")):
        rr_ = [r_ for r_ in cc_["rows"] if r_["source"] == src_]
        if not rr_:
            continue
        aft_ = [r_ for r_ in rr_ if r_.get("bounce_phi_c") is not None]
        bef_ = [r_ for r_ in rr_ if r_.get("bounce_phi_c") is None]
        conf_ = [r_ for r_ in rr_ if r_.get("reduced_dphi_c") is not None and r_["reduced_dphi_c"] < 1e-2]
        L.append(f"| {lab_} | {len(rr_)} | {sum(r_.get('kind') == 'fold' for r_ in rr_)} | {sum(r_.get('kind') == 'cusp' for r_ in rr_)} | "
                 f"{len(aft_)}" + (f" ([{min(r_['t_stop_minus_tB'] for r_ in aft_):.2f}, {max(r_['t_stop_minus_tB'] for r_ in aft_):.2f}])" if aft_ else "") + " | "
                 f"{len(bef_)}" + (" (" + ", ".join(f"{list(r_['pars'])[0]} = {list(r_['pars'].values())[0]:.3g}" for r_ in bef_) + ")" if bef_ else "") + " | "
                 f"{len(conf_)}/{len(rr_)} (max $|\\Delta\\phi_c|$ = {e(max([r_['reduced_dphi_c'] for r_ in conf_] or [float('nan')]), 1)}) | "
                 f"{sum(bool(r_.get('rerun_identical')) for r_ in rr_)}/{len(rr_)} |")
    table("STOPS", L)
f2p = P2.get("fp2_profile", {})
if f2p:
    L = ["| profile ของ portal ใน FP-2: $U={\\rm sech}^n\\phi_c(\\Phi-\\lambda\\phi_c)$ | Friedmann มีรากบน ekpyrotic attractor ($\\phi_c=-8,-12$; $c_2\\in\\{0.1,1,10\\}$; ${\\rm sg}=\\pm1$) | ผล |",
         "|:---|---:|:---|"]
    for k_, v in f2p.items():
        L.append(f"| {k_} | {f(100 * v['frac_admissible'], '{:.0f}')}% ({sum(r_['friedmann_root'] for r_ in v['rows'])}/{len(v['rows'])}) | "
                 f"{'ไม่มี GR limit: cross term ครอบ cuscuton constraint' if v['frac_admissible'] == 0 else 'GR limit ปกติ'} |")
    table("FP2PROF", L)
f2s, f2b = P2.get("fp2_search", {}), P2.get("fp2_bounce", {})
if f2s:
    L = ["| เครื่องหมาย $g_Xg_V$ | best tail-normalised margin | best parameters | $M_{H,\\min}/H_B=\\sqrt{\\hat\\kappa}$ | $c_\\Phi^2(t_B)$ | $c_{2,\\max}=w/(w+4\\dot H)$ | $\\mathcal K/\\mathcal K_{\\min}$ ($P_{\\phi X}=0$ formula) | $P_{\\phi X}\\dot\\phi_c$ |",
         "|:---|---:|:---|---:|---:|---:|---:|---:|"]
    for k_, v in f2s.get("searches", {}).items():
        b_ = f2b.get(k_, {})
        bp = v.get("best_pars") or {}
        L.append(f"| {k_} | {f(v.get('best_margin'), '{:+.4f}')} | " + ", ".join(f"{kk}={f(vv, '{:.4g}')}" for kk, vv in bp.items() if kk not in ('mu0', 'c', 'sg')) +
                 f" | {f(math.sqrt(num(bp.get('kap'))), '{:.2f}') if bp else '—'} | {f(b_.get('c2_bounce'), '{:.4f}')} | {f(b_.get('c2_max'), '{:.4f}')} | {f(num(b_.get('Kap')) / num(b_.get('Kap_min_PfX0')), '{:.3f}') if b_.get('completed') else '—'} | {e(b_.get('PfX'))} |")
    table("FP2", L)

fv = P2.get("fp2_verify", {})
if fv:
    fdv, scv = fv["fiducial"], fv["scans"]
    L = ["| ปริมาณ (FP-2 ที่จุดดีที่สุดของการค้นหา) | ค่า |", "|:---|:---|",
         "| พารามิเตอร์ | " + ", ".join(f"{k_} = {f(v_, '{:.5g}')}" for k_, v_ in fv["pars"].items()) + f" (profile $n$ = 4) |",
         f"| forward run: bounce ที่ $\\phi_c$ | {f(fdv.get('phi_B'), '{:.5f}')}; $\\dot H=0$ ที่ $t-t_B$ = " + ", ".join(f(x, '{:+.4f}') for x in fdv.get('Hdot_zero_t', [])) + " |",
         f"| DOP853 vs Radau (Φ, H) | {e(fdv.get('radau_rel_Phi_window'), 1)}, {e(fdv.get('radau_rel_H_window'), 1)} |",
         f"| EL อิสระ 40 หลัก | {e(fdv.get('el_40_max'), 1)} |",
         f"| $\\min\\dot\\phi_c$, $\\min D_c$, การเปลี่ยนเครื่องหมาย $C_\\phi$ | {e(fdv.get('phidot_min'))}, {e(fdv.get('Dc_min'))}, {len(fdv.get('Cphi_sign_changes_t', []))} |"]
    for g_, v in scv.items():
        L.append(f"| scan {g_} | $\\min G_S$ = {f(v['GS_min'], '{:.5f}')}, $\\min F_S$ = {f(v['FS_min'], '{:.5f}')}, $c_s^2\\in$[{f(v['cs2_min'], '{:.5f}')}, {f(v['cs2_max'], '{:.8f}')}], "
                 f"จุด $c_s^2\\ge1$: {v['n_cs2_ge_1']}, $\\min(1-c_s^2)$ 50 หลัก = {e(v['mp50_min_one_minus_cs2'], 3)}, $\\min\\hat\\Delta/m$ = {e(v['Dhat_over_m_min'])} |")
    table("FP2V", L)

# ------------------------------------------------------------------ FD / REG / WARD / SC / SCALES / LOOP / TACH
fdr = [(k_, P3[k_]) for k_ in ("fd2", "fd3", "fd4", "fd2_2x", "fd3_2x", "fd4_2x") if k_ in P3]
if fdr:
    L = ["| อันดับ | nodes ($t$) | FD covariant (Richardson $h$, $h/2$) | สูตร SymPy (vertex engine) | rel. diff | rel. diff ($h$ เดียว) |", "|:---|---:|:---|:---|---:|---:|"]
    for k_, v in fdr:
        L.append(f"| S{v['order']}{' (2× nodes)' if '2x' in k_ else ''} | {v['nodes']} | {v['FD_richardson'][:24]} | {v['formula'][:24]} | {e(v['rel'], 1)} | {e(v['rel_h'], 1)} |")
    qc = P3.get("quad_check")
    if qc:
        L.append(f"| S2 (engine) vs สูตร generic ที่แก้แล้ว | 12 จุดสุ่ม | — | — | {e(qc['max_rel'], 1)} | — |")
    table("FD", L)
for nm, key in (("REG", "regularity"), ("REGHP", "regularity_hp"), ("REG96", "regularity_np96")):
    rg = P3.get(key)
    if rg:
        L = ["| จุด | $t-t_B$ (exact บน series) | S3 principal (rel) | S4 principal (rel) | constraint coeff. (rel ต่อ contour) | slope ขั้นต่ำ |", "|:---|:---|---:|---:|---:|---:|"]
        for p_, v3 in rg["cubic"].items():
            v4 = rg["quartic"].get(p_, {}); vc = rg["constraints"].get(p_, {})
            L.append(f"| {p_} | {v3['t'][:22]} | {e(v3['principal_rel'], 1)} | {e(v4.get('principal_rel'), 1)} | {e(vc.get('max_principal_rel'), 1)} | "
                     f"{f(min(v3['min_slope'], v4.get('min_slope', 9)), '{:+.4f}')} |")
        L.append(f"| **สูงสุด** | {rg.get('dps', 50)} หลัก, contour {rg.get('NP', 48)} จุด | | | **{e(rg['max_principal_rel'], 1)}** | |")
        table(nm, L)
ce = P3.get("centres_hp") or P3.get("centres")
if ce:
    L = ["| จุดศูนย์กลาง series | radius ~ | tail $|c_K|R^K$ (H, $R=0.05$) | tail ($\\tilde\\mu^2$) | $V_\\phi=3mH$ | Friedmann |", "|:---|---:|---:|---:|---:|---:|"]
    for i, (p_, tv) in enumerate(ce["points"].items()):
        L.append(f"| {p_} | {f(ce['rho'][i], '{:.3f}')} | {e(ce['tail_H_R005'][i], 1)} | {e(ce['tail_mu2_R005'][i], 1)} | {e(ce['v1_identity'][i], 1)} | {e(ce['friedmann'][i], 1)} |")
    L.append(f"| order $K$ | {ce['K']} | | | | |")
    table("CENTRES", L)
w_ = P3.get("ward")
if w_:
    L = ["| $t$ | $3c_0$ | $\\dot c_1$ | $\\ddot c_2$ | rel |", "|---:|---:|---:|---:|---:|"]
    for r_ in w_["rows"]:
        L.append(f"| {f(r_['t'], '{:+.2f}')} | {e(r_['three_c0'], 4)} | {e(r_['dc1'], 4)} | {e(r_['d2c2'], 4)} | {e(r_['rel'], 1)} |")
    table("WARD", L)
st, st2 = P3.get("strong_coupling", {}), P3.get("strong_coupling_2x", {})
sc11 = R11.get("part2", {}).get("strong_coupling", {})
if st:
    L = ["| ปริมาณ | FP-1 กริด 1× (801×221) | FP-1 กริด 2× (1601×441) | M11 (reconstructed B1+K) |", "|:---|---:|---:|---:|",
         f"| $E_{{B,\\max}}^{{(3)}}$ ($\\min_{{|t|\\le2}}\\Lambda^{{(3)}}\\ge10H_B$) | **{e(st['EBmax3'], 4)}** GeV | {e(st2.get('EBmax3'), 4)} GeV | {e(sc11.get('EBmax3'), 4)} GeV |",
         f"| $E_{{B,\\max}}^{{(4)}}$ | **{e(st['EBmax4'], 4)}** GeV | {e(st2.get('EBmax4'), 4)} GeV | {e(sc11.get('EBmax4'), 4)} GeV |",
         f"| นอก bounce ($\\Lambda\\ge10|H|$) | {e(st['EBmax3_far'], 3)} / {e(st['EBmax4_far'], 3)} GeV | {e(st2.get('EBmax3_far'), 3)} / {e(st2.get('EBmax4_far'), 3)} GeV | {e(sc11.get('EBmax3_far'), 3)} / {e(sc11.get('EBmax4_far'), 3)} GeV |",
         f"| เกณฑ์ตามตัวอักษร $\\min_{{|t|\\le20}}\\Lambda\\ge10H_B$ | {e(st['EBmax3_global'], 3)} / {e(st['EBmax4_global'], 3)} GeV | — | {e(sc11.get('EBmax3_global'), 3)} / {e(sc11.get('EBmax4_global'), 3)} GeV |",
         f"| slope IR/UV ของ $G_3$, $G_4$ | {f(st['slope3_IR'], '{:+.3f}')}/{f(st['slope3_UV'], '{:+.3f}')}, {f(st['slope4_IR'], '{:+.3f}')}/{f(st['slope4_UV'], '{:+.3f}')} | | |"]
    table("SC", L)
    L = ["| $E_B$ [GeV] | $H_B$ [GeV] | $\\min_{|t|\\le2}\\Lambda^{(3)}/H_B$ | $\\min\\Lambda^{(4)}/H_B$ | $t$ ของค่าต่ำสุด | $\\Lambda_{\\min}$ [GeV] | $T_b/\\Lambda_{\\min}$ (FP-1) | $T_b/\\Lambda_{\\min}$ (M11) | ผ่าน 10$H_B$ / นอก 10$|H|$ |",
         "|:---|---:|---:|---:|---:|---:|---:|---:|:---|"]
    for k_, v in st["EB"].items():
        v11 = sc11.get("EB", {}).get(k_, {})
        L.append(f"| {k_} | {e(v['H_B_GeV'], 3)} | {f(v['min_L3_bounce'], '{:.4g}')} | {f(v['min_L4_bounce'], '{:.4g}')} | {f(v['t_min_L3'], '{:+.2f}')} | "
                 f"{e(v['Lambda_min_GeV'], 3)} | {f(v['T_b_over_Lambda'], '{:.4g}')} | {f(v11.get('T_b_over_Lambda'), '{:.4g}')} | {f(v['pass_10HB'])} / {f(v['pass_far_10H'])} |")
    table("SCEB", L)
so = P3.get("scale_ordering", {})
if so:
    L = ["| $E_B$ | $\\mu=M/H_B$ | $M_H/H_B\\ge\\sqrt{\\hat\\kappa s_B}$ | $\\Lambda_{\\rm sc,min}/H_B$ | $\\Lambda_{\\rm DBI}/H_B$ | $H_B\\ll M_H\\le\\Lambda_{\\rm sc}$ | $\\Lambda_{\\rm sc}\\le\\Lambda_{\\rm DBI}$ |",
         "|:---|---:|---:|---:|---:|:---|:---|"]
    for k_, v in so["rows"].items():
        L.append(f"| {k_} | {e(v['mu'], 3)} | {f(v['M_H_min_over_HB'], '{:.2f}')} | {f(v['Lambda_sc_min_over_HB'], '{:.4g}')} | {f(v['Lambda_DBI_over_HB'], '{:.4g}')} | "
                 f"{f(v['ordering_HB_MH_Lsc'])} | {f(v['ordering_Lsc_below_LDBI'])} |")
    table("SCALES", L)
lp = P3.get("loops", {})
if lp:
    L = ["| $E_B$ | cut-off $\\Lambda/H_B$ | $\\delta c_2/c_2$ (DBI) | $\\delta V/V$ (CW) | $\\delta\\mathcal K_{\\rm eff}/\\mathcal K_{\\rm eff}$ | graviton loop | technically natural |",
         "|:---|---:|---:|---:|---:|---:|:---|"]
    for k_, v in lp["rows"].items():
        L.append(f"| {k_} | {f(v['Lambda_over_HB'], '{:.4g}')} | {e(v['delta_c2_over_c2'])} | {e(v['delta_V_over_V'])} | {e(v['delta_K_over_K'])} | {e(v['graviton_loop'])} | {f(v['technically_natural'])} |")
    table("LOOP", L)
ta = P3.get("tachyon", {})
if ta:
    L = ["| ปริมาณ | ค่า | หมายเหตุ |", "|:---|:---|:---|",
         f"| bare $V_{{\\Phi\\Phi}}$ ต่ำสุด | {f(ta['VPP_min'], '{:.2f}')} ที่ $t-t_B$ = {f(ta['t_VPP_min'], '{:+.3f}')} | จาก portal $-\\hat\\kappa\\,{{\\rm sech}}^6$ |",
         f"| Hessian บน constraint surface $m_{{\\rm eff}}^2=V_{{\\Phi\\Phi}}+V_{{\\phi\\Phi}}^2/C_\\phi$ ที่ $t_B$ | **{f(ta['meff2_tB'], '{:+.4f}')}** | screening ของค่า bare: {f(ta['screening_tB'], '{:.4f}')} |",
         f"| ช่วงของ $m_{{\\rm eff}}^2$ ($|t-t_B|\\le20$) | [{f(ta['meff2_min'], '{:+.4f}')}, {f(ta['meff2_max'], '{:+.4f}')}] | ค่าต่ำสุดที่ $t$ = {f(ta['t_meff2_min'], '{:+.3f}')} |",
         f"| ช่วงรอบ $t_B$ ที่ $m_{{\\rm eff}}^2>0$ ($t-t_B$) | ({f((ta.get('positive_window_around_tB') or [None, None])[0], '{:+.4f}')}, "
         f"{f((ta.get('positive_window_around_tB') or [None, None])[1], '{:+.4f}')}) | บวกทุกจุดในช่วง: {f(ta.get('positive_inside_window'))} |",
         *[f"| {lab_}: $m_{{\\rm eff}}^2<0$ บน $t-t_B\\in$ | [{f(ta[kr_][0], '{:+.3f}')}, {f(ta[kr_][1], '{:+.3f}')}] | ค่าต่ำสุด {f(ta[km_], '{:+.4f}')}; "
           f"อัตราส่วนต่อความโค้งของ scaling attractor $-c^2(c^2/2-3)H^2$: [{e(ta[kq_][0], 2)}, {f(ta[kq_][1], '{:.5f}')}] |"
           for lab_, kr_, km_, kq_ in (("ก่อน bounce", "negative_before_tB", "meff2_min_before_tB", "ratio_to_ekpyrotic_curvature_before_tB"),
                                       ("หลัง bounce", "negative_after_tB", "meff2_min_after_tB", "ratio_to_ekpyrotic_curvature_after_tB")) if ta.get(kr_)],
         f"| $\\min C_\\phi$ | {e(ta['Cphi_min'])} | > 0 ตลอด (ไม่มี fold) |"]
    table("TACH", L)

# ------------------------------------------------------------------ Part 4
ma = P4.get("matter", {})
if ma:
    L = ["| ของไหลทดสอบ | $k$ | $\\max|\\Delta|$ | $\\Delta(t_B)$ | $\\Delta(\\dot H=0^-)$ | $\\Delta(\\dot H=0^+)$ | local order | ผล |", "|:---|---:|---:|---:|---:|---:|---:|:---|"]
    for key, v in ma.get("matter", {}).items():
        at = v["at"]; ks_ = list(at)
        L.append(f"| $P=Y^{v['m']}$ ($w$ = {f(v['w'], '{:.4f}')}) | {f(v['k'])} | {e(v['max_abs_Delta'], 3)} | " + " | ".join(e(at[p_]['Delta'], 4) for p_ in ks_) +
                 f" | {e(max(abs(x['local_order'][-1]) for x in at.values()), 1)} | {v['verdict']} |")
    for key, v in ma.get("potentials", {}).items():
        L.append(f"| Bardeen ({key}) | | $\\max|\\Phi|$ = {e(v['max_abs_Phi'], 3)} | $\\max|\\Psi|$ = {e(v['max_abs_Psi'], 3)} | Weyl $\\max|\\Phi+\\Psi|$ = {e(v['max_abs_PhiPlusPsi'], 3)} | $\\max|\\delta N|$ = {e(v['max_abs_dN'], 3)} | | finite |")
    table("MATTER", L)
fn = P4.get("fnl", {})
if fn:
    L = ["| shape @ $\\kappa$ | $t_e$ = 10 | 20 | 40 | rel. spread | $|f_{\\rm NL}|\\sqrt{A_s}$ |", "|:---|---:|---:|---:|---:|---:|"]
    for key, v in fn.items():
        if "@" not in key:
            continue
        rw = v["rows"]
        L.append(f"| {key} | " + " | ".join(f(rw[t_]['fNL_total'], '{:+.5g}') for t_ in ("10", "20", "40") if t_ in rw) +
                 f" | {e(v['rel_spread'], 1)} | {e(v['fNL_sqrtP'], 1)} |")
    asy = fn.get("asym", {})
    if asy:
        L.append(f"| super-horizon ($\\kappa=0.003$) $t_e$ = {asy['t_e']} | " + ", ".join(f(x, '{:+.5f}') for x in asy["fNL"]) +
                 f" | fit $f_\\infty$ = **{f(asy['fit']['f_inf'], '{:+.5f}')}** (max dev {e(asy['fit']['max_dev'], 1)}) | |")
    for k_, v in fn.get("perturbativity", {}).items():
        L.append(f"| perturbativity $\\max|f_{{\\rm NL}}|\\sqrt{{P_\\zeta}}$ ($E_B$ = {k_}) | {e(v)} | | | | |")
    table("FNL", L)
tr = P4.get("transfers", {})
if tr:
    L = ["| ปริมาณ | ค่า | cross-check |", "|:---|:---|:---|"]
    for k_, v in tr.get("zeta_transfer", {}).items():
        L.append(f"| $T_\\zeta-1$ ($k$ = {k_}) | {e(v['T_minus_1'], 4)} | Radau {e(v['T_Radau'] - 1, 4)}, Wronskian {e(v['wronskian'], 1)} |")
    zt_ = tr.get("zeta_transfer", {})
    sl_low = (math.log(abs(zt_["0.01"]["T_minus_1"]) / abs(zt_["0.001"]["T_minus_1"])) / math.log(10)) if ("0.01" in zt_ and "0.001" in zt_) else None
    L.append(f"| $d\\ln|T-1|/d\\ln k$ | {f(sl_low, '{:.4f}')} ($k$ = 1e-3 → 1e-2); {f(tr.get('zeta_transfer_slope'), '{:.4f}')} (1e-3 → 1e-1) | คาด 2 ($k^2$) เมื่อ $|T-1|\\ll1$ |")
    for k_, v in tr.get("chi", {}).items():
        L.append(f"| $n_s$ ของ $\\chi$ (target {k_}) | ก่อน {f(v['ns_before'], '{:.5f}')}, หลัง **{f(v['ns_after'], '{:.5f}')}** | Radau {f(v['ns_after_Radau'], '{:.5f}')} |")
    c2_ = tr.get("c2", {})
    if c2_:
        L.append(f"| $f_{{\\rm NL}}^{{\\rm local}}$ (conversion, $r\\to1$) | {f(c2_.get('fnl_r1'), '{:.4f}')} | |")
    te = tr.get("tensor", {})
    if te:
        L.append(f"| $c_T^2$ | {f(te.get('cT2'))} (exact) | {te.get('cT_note', '')} |")
        L.append(f"| $I_3=\\int x^3 n\\,dx$ | {e(te['I3_60'], 6)} | 120 จุด: {e(te['I3_120'], 6)} |")
        for k_, v in te.get("check", {}).items():
            L.append(f"| tensor $n_k$ ($k$ = {k_}) | {e(v['DOP853'], 4)} | Radau rel {e(v['rel_radau'], 1)} |")
    table("TR", L)
md = P4.get("module", {})
if md:
    L = ["| ปริมาณ | entry ($t_B-30$) | exit ($t_B+30$) |", "|:---|---:|---:|",
         f"| $H$ | {e(md['entry']['H'], 6)} | {e(md['exit']['H'], 6)} |",
         f"| $\\sqrt{{-2\\dot H}}$ | {e(md['entry']['Phidot'], 6)} | {e(md['exit']['Phidot'], 6)} |",
         f"| $V=\\dot H+3H^2$ | {e(md['entry']['V'], 4)} | {e(md['exit']['V'], 4)} |",
         f"| $\\Delta\\ln a$, $\\int a\\,dt$ | {f(md['dlna'], '{:.10f}')} | {f(md['int_a_dt'], '{:.6f}')} |"]
    table("MOD", L)
cy = P4.get("cycles", {})
if cy:
    L = ["| $E_B$ | $T_{\\rm rh}$ [GeV] | $T_{\\rm rh}/\\Lambda_{\\min}$ | $\\Delta N_{\\rm cyc}$ (DOP853) | Radau | rtol 1e-13 | $N_{\\rm ek}$ | $\\ln(aH)$ growth | outer constraint | attractor mismatch |",
         "|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k_, c in cy.items():
        s_ = c["summary"]
        L.append(f"| {k_} | {e(s_['T_rh_mean_GeV'], 3)} | {f(s_['T_rh_mean_GeV'] / c['T_rh_ceiling_GeV'], '{:.3f}')} | {f(s_['dN_cycle_mean'], '{:.8f}')} | "
                 f"{f(c['radau']['dN_cycle_mean'], '{:.8f}')} | {f(c['tight']['dN_cycle_mean'], '{:.8f}')} | {f(s_['N_ek_mean'], '{:.4f}')} | {f(s_['ln_aH_growth_contraction'], '{:.3f}')} | "
                 f"{e(s_['constraint_max'], 1)} | {e(s_['attractor_mismatch_max'], 1)} |")
    table("CYC", L)
pl = P4.get("plugin", {})
if pl:
    L = ["| $E_B$ | Friedmann (constraint-exact) DOP853 / Radau | $\\Delta\\ln a$ DOP853 vs Radau | $\\dot\\phi_c$ range | fold | $\\min C_\\phi$ | bounce ทุกกรณี | free-form drift (rel 3H² / rel bounce energy) |",
         "|:---|:---|---:|:---|:---|---:|:---|:---|"]
    for k_, v in pl.items():
        fr = v.get("free_form", {})
        L.append(f"| {k_} | {e(v['constraint_max'], 1)} / {e(v['constraint_max_Radau'], 1)} | {e(v['dlna_DOP_vs_Radau'], 1)} | [{f(v['phidot_c_min'], '{:.5f}')}, {f(v['phidot_c_max'], '{:.4f}')}] | "
                 f"{f(v['clock_fold'])} | {e(v['Cphi_min'])} | {f(v['all_bounce'])} | {e(fr.get('constraint_max'), 1)} / {e(fr.get('constraint_rel_to_bounce_energy'), 1)} |")
    k0 = list(pl)[-1]
    L.append("| stress (Ω_r, Ω_σ) | " + "; ".join(f"({s_['Om_r']:g}, {s_['Om_sig']:g}): Δln a = {s_['dlna']:.6f}" for s_ in pl[k0]["stress"]) + " | | | | | | |")
    table("PLUG", L)
gw = P4.get("gw", {})
if gw:
    L = ["| $E_B$ | $\\Omega_{\\rm GW}h^2$ (1 bounce) | $f_{\\rm peak}$ [Hz] | Regime A: bounce พังที่ $m$ | Regime B: $\\Omega_{\\rm GW}h^2(m\\to\\infty)$ | $\\Delta N_{\\min}$ | $\\lambda_{\\rm past}$ [s] |",
         "|:---|---:|---:|---:|---:|---:|---:|"]
    for k_, b_ in gw.get("budget", {}).items():
        L.append(f"| {k_} | {e(b_['OmGW_h2'], 3)} | {e(b_['f_peak_Hz'], 2)} | {g(gw, 'regimeA', k_, 'm_bounce_fails')} | {e(num(g(gw, 'regimeB', k_, 'after_m', 'inf')), 3)} | "
                 f"{f(g(gw, 'dNmin', k_, 'dN_min'), '{:.4f}')} | {e(g(gw, 'bgv', k_, 'lambda_past_actual_s'), 3)} |")
    L.append(f"| relic $r_{{0.05}}$ | {e(gw.get('relic_r'))} | | | | | |")
    table("GW", L)
lt = P4.get("late_time", {})
if lt:
    L = ["| $E_B$ [GeV] | $H_0/H_B$ | $\\log_{10}\\mu^2(t_0)$ | $\\log_{10}(\\mu^2/H_0^2)$ | $\\log_{10}$ portal | $\\eta_{\\rm WEP}$ | $c_T^2-1$ |", "|:---|---:|---:|---:|---:|---:|---:|"]
    for k_, v in lt["EB"].items():
        L.append(f"| {k_} | {e(v['H0_over_HB'], 3)} | {f(v['log10_mu2'], '{:.1f}')} | {f(v['log10_mu2_over_H0sq'], '{:.1f}')} | {f(v['log10_portal'], '{:.1f}')} | 0 | 0 |")
    table("LATE", L)

# ------------------------------------------------------------------ Part 5
scr = P5.get("scorecard", [])
if scr:
    L = ["| หมวด | ปริมาณ | การทำนาย | การสังเกต/เกณฑ์ | $z$ | สถานะ | หมายเหตุ |", "|:---|:---|:---|:---|---:|:---|:---|"]
    for r_ in scr:
        pred = r_["prediction"]
        ps = pred if isinstance(pred, str) else (e(pred, 3) if isinstance(pred, float) and (abs(pred) < 1e-3 or abs(pred) > 1e4) and pred != 0 else f(pred, "{:.6g}"))
        L.append(f"| {cx(r_['category'])} | {cx(r_['quantity'])} | {cx(ps)} | {cx(r_['observation'])} | {f(r_['z'], '{:+.2f}') if r_['z'] is not None else '—'} | **{r_['status']}** | {cx(r_.get('note', ''))} |")
    table("SCORE", L)
hh = P5.get("head_to_head", [])
if hh:
    L = ["| รายการ | M11 (reconstructed B1+K) | FP-1 (forward, DBI + portal) | FP-2 (heavy-mediator image) |", "|:---|:---|:---|:---|"]
    for r_ in hh:
        L.append(f"| {cx(r_['item'])} | {cx(r_['M11'])} | {cx(r_['FP1'])} | {cx(r_['FP2'])} |")
    table("H2H", L)
co = P5.get("convergence", [])
if co:
    L = ["| การตรวจ | ค่า A | ค่า B | rel/residual | หมายเหตุ |", "|:---|---:|---:|---:|:---|"]
    for r_ in co:
        L.append(f"| {cx(r_['item'])} | {e(r_['value_a'], 4) if isinstance(r_['value_a'], float) else f(r_['value_a'])} | "
                 f"{e(r_['value_b'], 4) if isinstance(r_['value_b'], float) else f(r_['value_b'])} | {e(r_['rel'], 1) if isinstance(r_['rel'], (int, float)) else f(r_['rel'])} | {cx(r_.get('note', ''))} |")
    table("CONV", L)
cr = VD.get("criteria", {})
if cr:
    L = ["| เกณฑ์ | ผล |", "|:---|:---|"] + [f"| {k_} | {ok(v)} |" for k_, v in cr.items()]
    table("CRIT", L)
zr = P5.get("zero_reconstruction", {})
if zr:
    table("ZR", ["| ปริมาณ | ค่า |", "|:---|:---|", f"| ฟังก์ชันใน pipeline ที่ตรวจ source | {len(zr['functions_checked'])} |",
                 f"| token ต้องห้าม | {', '.join('`' + t_ + '`' for t_ in zr['forbidden_tokens'])} |", f"| พบ | {zr['hits'] or 'ไม่พบ'} |",
                 f"| ผล | **{'CLEAN' if zr['clean'] else 'NOT CLEAN'}** |", f"| หมายเหตุ | {zr['note']} |"])


# ------------------------------------------------------------------ scalar placeholders
def values():
    Vv = {}

    def put(k_, fn_):
        try:
            Vv[k_] = fn_()
        except Exception:
            Vv[k_] = "—"
    put("headline", lambda: VD["headline"]); put("fp2_status", lambda: VD["fp2_status"]); put("fp2_conditions", lambda: VD["fp2_conditions"])
    put("fp2_MH", lambda: f(math.sqrt(P2["fp2_verify"]["pars"]["kap"]), "{:.2f}")); put("fp2_kap", lambda: f(P2["fp2_verify"]["pars"]["kap"], "{:.3g}"))
    put("n_crit", lambda: str(len(cr))); put("n_crit_pass", lambda: str(sum(cr.values()))); put("failed", lambda: ", ".join(VD.get("failed", [])) or "ไม่มี")
    put("EB3", lambda: e(P3["strong_coupling"]["EBmax3"], 4)); put("EB4", lambda: e(P3["strong_coupling"]["EBmax4"], 4))
    put("EB3_2x", lambda: e(P3["strong_coupling_2x"]["EBmax3"], 4)); put("EB4_2x", lambda: e(P3["strong_coupling_2x"]["EBmax4"], 4))
    put("EB3_11", lambda: e(sc11["EBmax3"], 4)); put("EB4_11", lambda: e(sc11["EBmax4"], 4))
    put("EBratio", lambda: f(P3["strong_coupling"]["EBmax"] / sc11["EBmax"], "{:.3f}"))
    put("Tb15", lambda: f(P3["strong_coupling"]["EB"]["1e+15"]["T_b_over_Lambda"], "{:.4g}")); put("Tb15_11", lambda: f(sc11["EB"]["1e+15"]["T_b_over_Lambda"], "{:.4g}"))
    put("Lmin15", lambda: e(P3["strong_coupling"]["EB"]["1e+15"]["Lambda_min_GeV"], 3))
    put("tmin15", lambda: f(P3["strong_coupling"]["EB"]["1e+15"]["t_min_L3"], "{:+.2f}"))
    put("L0_15", lambda: f(P3["strong_coupling"]["EB"]["1e+15"]["L3_t0"], "{:.4g}"))
    for gk in ("8001x121", "16001x241"):
        s_ = sc.get(gk, {})
        tag = "1" if gk == "8001x121" else "2"
        put(f"GS{tag}", lambda s_=s_: f(s_["GS_min"], "{:.6f}")); put(f"FS{tag}", lambda s_=s_: f(s_["FS_min"], "{:.6f}"))
        put(f"cs2min{tag}", lambda s_=s_: f(s_["cs2_min"], "{:.5f}")); put(f"cs2max{tag}", lambda s_=s_: f(s_["cs2_max"], "{:.10f}"))
        put(f"gap{tag}", lambda s_=s_: e(s_["mp50_min_one_minus_cs2"], 3)); put(f"Dh{tag}", lambda s_=s_: e(s_["Dhat_over_m_min"], 2))
        put(f"nsup{tag}", lambda s_=s_: str(s_["n_cs2_ge_1"]))
    put("reg", lambda: e(min(P3[k_]["max_principal_rel"] for k_ in ("regularity", "regularity_hp", "regularity_np96") if k_ in P3), 1))
    put("reg50", lambda: e(P3["regularity"]["max_principal_rel"], 1)); put("reg70", lambda: e(P3["regularity_hp"]["max_principal_rel"], 1))
    put("reg96", lambda: e(P3["regularity_np96"]["max_principal_rel"], 1))
    put("reg_dps", lambda: "50 หลัก/contour 96 จุด" if "regularity_np96" in P3 else ("70 หลัก" if "regularity_hp" in P3 else "50 หลัก"))
    put("ward", lambda: e(P3["ward"]["max_rel"], 1))
    put("fd2", lambda: e(P3["fd2"]["rel"], 1)); put("fd3", lambda: e(P3["fd3"]["rel"], 1)); put("fd4", lambda: e(P3["fd4"]["rel"], 1))
    put("fd4_2x", lambda: e(P3["fd4_2x"]["rel"], 1)); put("fd3_2x", lambda: e(P3["fd3_2x"]["rel"], 1)); put("fd2_2x", lambda: e(P3["fd2_2x"]["rel"], 1))
    put("meff", lambda: f(P3["tachyon"]["meff2_tB"], "{:+.3f}")); put("vpp", lambda: f(P3["tachyon"]["VPP_tB"], "{:.2f}"))
    put("MH", lambda: f(P3["scale_ordering"]["M_H_min_over_HB"], "{:.2f}"))
    put("loopmax", lambda: e(max(max(v["delta_c2_over_c2"], v["delta_V_over_V"], v["delta_K_over_K"]) for v in P3["loops"]["rows"].values())))
    put("matter", lambda: P4["matter"]["verdict"])
    put("fnl_inf", lambda: f(P4["fnl"]["asym"]["fit"]["f_inf"], "{:+.4f}"))
    put("fnl_z", lambda: f((P4["fnl"]["asym"]["fit"]["f_inf"] + 26) / 47, "{:+.3f}"))
    put("fnl11", lambda: f(R11["part3"]["fnl"]["asym"]["fit"]["f_inf"], "{:+.4f}"))
    put("pert", lambda: e(P4["fnl"]["perturbativity"]["EBmax"]))
    put("ns1", lambda: f(P4["transfers"]["chi"]["0.9743"]["ns_after"], "{:.5f}")); put("ns2", lambda: f(P4["transfers"]["chi"]["0.9649"]["ns_after"], "{:.5f}"))
    put("fnl_loc", lambda: f(P4["transfers"]["c2"]["fnl_r1"], "{:.3f}"))
    put("I3", lambda: e(P4["transfers"]["tensor"]["I3_60"], 5))
    for k_ in ("1e+14", "1e+15"):
        put(f"plc_{k_}", lambda k_=k_: e(P4["plugin"][k_]["constraint_max"], 1)); put(f"plcR_{k_}", lambda k_=k_: e(P4["plugin"][k_]["constraint_max_Radau"], 1))
        put(f"plmin_{k_}", lambda k_=k_: f(P4["plugin"][k_]["phidot_c_min"], "{:.5f}")); put(f"plfold_{k_}", lambda k_=k_: f(P4["plugin"][k_]["clock_fold"]))
        put(f"plfree_{k_}", lambda k_=k_: e(P4["plugin"][k_]["free_form"]["constraint_rel_to_bounce_energy"], 1))
        put(f"dN_{k_}", lambda k_=k_: f(P4["cycles"][k_]["summary"]["dN_cycle_mean"], "{:.6f}"))
        put(f"lnaH_{k_}", lambda k_=k_: f(P4["cycles"][k_]["summary"]["ln_aH_growth_contraction"], "{:.2f}"))
        put(f"Om_{k_}", lambda k_=k_: e(P4["gw"]["budget"][k_]["OmGW_h2"], 3))
    put("basin_smooth", lambda: f"{P2['fp1_basin_big']['smooth_bounce']}/{P2['fp1_basin_big']['n']}")
    put("basin_pass", lambda: f"{P2['fp1_basin_big']['pass_all_big']}/{P2['fp1_basin_big']['n']}")
    put("basin_pass_pct", lambda: f(100 * P2["fp1_basin_big"]["frac_pass_big"], "{:.1f}"))
    put("robust", lambda: f"{P2['fp1_robust']['n_pass']}/{P2['fp1_robust']['n']}")
    put("robust_pct", lambda: f(100 * P2["fp1_robust"]["n_pass"] / P2["fp1_robust"]["n"], "{:.1f}"))
    rows_r = P2.get("fp1_robust", {}).get("rows", [])
    put("rob_stop", lambda: str(sum(1 for q in rows_r if q.get("completed") is False)))
    put("rob_stop_range", lambda: f"[{min(q['stop_phi_c'] for q in rows_r if q.get('completed') is False):.2f}, {max(q['stop_phi_c'] for q in rows_r if q.get('completed') is False):.2f}]")
    put("rob_superlum", lambda: str(sum(1 for q in rows_r if q.get("scanned") and not q.get("subluminal"))))
    put("rob_noscan", lambda: str(sum(1 for q in rows_r if q.get("bounce") and q.get("scanned") is False)))
    put("rob_stop_V0", lambda: ", ".join(sorted({f"{q['V0']:g}" for q in rows_r if q.get("completed") is False})))
    put("rob_sup_counts", lambda: "; ".join(", ".join(f"{ax_} = {v_:g}: {n_}" for v_, n_ in sorted(__import__("collections").Counter(q[ax_] for q in rows_r if q.get("scanned") and not q.get("subluminal")).items()))
                                            for ax_ in ("V0", "L4")))
    ccs_ = P2.get("fp1_cusp_check", {})
    put("stop_n", lambda: str(ccs_["n"])); put("stop_fold", lambda: str(ccs_["kinds"].get("fold", 0))); put("stop_cusp", lambda: str(ccs_["kinds"].get("cusp", 0)))
    put("stop_Dc", lambda: e(1 / ccs_["max_Dc_ratio"], 1)); put("stop_pd", lambda: e(ccs_["min_phidot_ratio"], 1))
    put("stop_conf", lambda: f"{ccs_['n_fold_confirmed_reduced']}/{ccs_['kinds'].get('fold', 0)}"); put("stop_dphi", lambda: e(ccs_["max_dphi_c_reduced"], 1))
    put("stop_after", lambda: f"{ccs_['n_after_bounce']}/{ccs_['n']}")
    put("stop_rob_after", lambda: f"{sum(1 for r_ in ccs_['rows'] if r_['source'] == 'robust' and r_.get('bounce_phi_c') is not None)}/{sum(1 for r_ in ccs_['rows'] if r_['source'] == 'robust')}")
    put("stop_rob_t", lambda: (lambda tt_: f"[{min(tt_):.2f}, {max(tt_):.2f}]")([r_["t_stop_minus_tB"] for r_ in ccs_["rows"] if r_["source"] == "robust" and r_.get("bounce_phi_c") is not None]))
    edg_ = P2.get("fp1_edges", {})
    gam_ = lambda keys_, pred_: [r_["gamma_DBI_max"] for k_ in keys_ for r_ in edg_.get(k_, {}).get("rows", []) if pred_(k_, r_) and r_.get("gamma_DBI_max") is not None]
    fidp_ = P2.get("fp1_fiducial", {}).get("pars", {})
    put("edge_gamma_fid", lambda: f(gam_(("V0",), lambda k_, r_: abs(r_["value"] - fidp_["V0"]) < 1e-12)[0], "{:.2f}"))
    put("edge_sup_gamma_VL", lambda: (lambda g_: f"[{min(g_):.2f}, {max(g_):.2f}]")(gam_(("V0", "L4"), lambda k_, r_: r_["mode"] == "superluminal" and (r_["value"] < fidp_[k_] if k_ == "V0" else r_["value"] > fidp_[k_]))))
    put("edge_sup_gamma_other", lambda: (lambda g_: f"[{min(g_):.2f}, {max(g_):.2f}]")(gam_(("kap", "lam", "c", "mu0"), lambda k_, r_: "superluminal" in r_["mode"])))
    put("rob_dead", lambda: "; ".join(f"{k_} = {v_}" for k_, d_ in P2["fp1_robust"]["per_axis"].items() for v_, n_ in d_.items() if n_ == 0) or "ไม่มี")
    edm = P2.get("fp1_edges", {}).get("_meta", {})
    edfp = P2.get("fp1_edges", {}).get("_firstpass_check", {})
    edr = [r_ for k_, v_ in P2.get("fp1_edges", {}).items() if not k_.startswith("_") for r_ in v_["rows"]]
    put("rho_rng", lambda: f"{min(P3['centres']['rho']):.2f}–{max(P3['centres']['rho']):.2f}")
    put("ord15", lambda: f(P3["scale_ordering"]["rows"]["1e+15"]["Lambda_sc_min_over_HB"] / P3["scale_ordering"]["rows"]["1e+15"]["M_H_min_over_HB"], "{:.2f}"))
    put("merged_list", lambda: "; ".join(f"`{f_}`: {', '.join(k_)}" for f_, k_ in R["meta"]["merged_from"].items()))
    put("edge_budget", lambda: f(edm["budget_s"], "{:.0f}")); put("edge_workers", lambda: str(edm["workers"]))
    put("edge_median", lambda: f(edm["point_wall_median_s"], "{:.1f}")); put("edge_radau", lambda: str(edm["n_radau"]))
    put("edge_unclass", lambda: str(edm["n_unclassified"])); put("edge_npts", lambda: str(edm["n_points"]))
    put("edge_unclass_list", lambda: ", ".join(f"{k_} = {r_['value']:.3g}" for k_, v_ in P2["fp1_edges"].items() if not k_.startswith("_")
                                               for r_ in v_["rows"] if r_["mode"].startswith("unclassified")) or "ไม่มี")
    g_un = [max(a_["gamma_DBI"] for a_ in r_["attempts"] if a_.get("gamma_DBI") is not None) for r_ in edr
            if r_["mode"].startswith("unclassified") and any(a_.get("gamma_DBI") is not None for a_ in r_["attempts"])]
    put("edge_gamma", lambda: f(min(g_un), "{:.3g}"))
    put("edge_cphi2", lambda: e(1 / min(g_un)**2, 1))

    def unclass_sentence():
        if edm["n_unclassified"] == 0:
            return "ทุกจุดจัดประเภทได้ภายในงบเวลา"
        return (f"จุดที่ยังไม่จบในงบทั้งสองนับเป็น**ไม่ผ่าน**เสมอ (ไม่ถูกนับว่าผ่านหรือ falsified): มี {edm['n_unclassified']} จุด ({Vv['edge_unclass_list']}) "
                f"ซึ่งสนาม $\\Phi$ ถูกดันเข้าหา speed limit ของ DBI: ณ จุดที่หยุด $\\gamma=1/\\sqrt{{1+X/L_4}}\\ge{Vv['edge_gamma']}$ "
                f"(คือ $c_\\Phi^2=1/\\gamma^2\\le{Vv['edge_cphi2']}$) เทียบกับ $\\gamma\\le{Vv['edge_gamma_pass']}$ ตลอด trajectory ของทุกจุดที่ผ่าน")
    put("edge_gamma_pass", lambda: f(max([r_["gamma_DBI_max"] for r_ in edr if r_["pass_all"] and r_.get("gamma_DBI_max") is not None] or [float("nan")]), "{:.3g}"))
    put("edge_unclass_sentence", unclass_sentence)
    put("edge_fp", lambda: f"{edfp['same_verdict']}/{edfp['n_common']}")
    put("edge_fp_dm", lambda: e(edfp["max_abs_margin3_diff"], 1))
    put("edge_fp_h", lambda: f(edfp["first_pass_elapsed_s"] / 3600, "{:.1f}"))
    put("edge_fp_at", lambda: f"{edfp['first_pass_stalled_at'][0]} = {edfp['first_pass_stalled_at'][1]:g}")
    put("edge_narrow", lambda: "; ".join(f"{k_} ∈ [{v_['pass_range'][0]:.3g}, {v_['pass_range'][1]:.3g}] ({v_['n_pass']}/{v_['n']})" if v_["pass_range"] else f"{k_}: ไม่มี"
                                         for k_, v_ in sorted(((k_, v_) for k_, v_ in P2["fp1_edges"].items() if not k_.startswith("_")),
                                                              key=lambda z: z[1]["n_pass"] / z[1]["n"])))
    put("edge_narrow3", lambda: "; ".join(Vv["edge_narrow"].split("; ")[:3]))
    put("m11_window", lambda: f"{P0['m11_audit']['window_pass_published']}/{P0['m11_audit']['window_total']} → {P0['m11_audit']['window_pass_corrected']}/{P0['m11_audit']['window_total']}")
    put("m11_dev", lambda: f(100 * P0["m11_audit"]["published_vs_function_form_max_rel"], "{:.1f}"))
    put("n_rows", lambda: str(len(scr)))

    def falsified_note():
        fl = [r_ for r_ in scr if r_["status"] == "FALSIFIED"]
        if not fl:
            return "Scorecard ไม่มีแถว FALSIFIED"
        if all(r_["quantity"].startswith("Regime A") for r_ in fl):
            return (f"Scorecard มี FALSIFIED {len(fl)} แถว ทั้งหมดคือ Regime A ($\\Delta N=0$) ของ GW หลายวัฏจักร: bounce พังที่วัฏจักร $m$ = "
                    + " / ".join(f"{r_['prediction']:.0f}" for r_ in fl) + " (" + " / ".join(r_["quantity"].split("E_B = ")[-1].rstrip(")") for r_ in fl)
                    + " GeV) จึงต้องใช้ Regime B เหมือน M9–M11 (เป็นคุณสมบัติของการฝังในจักรวาลวงจร ไม่ใช่ของ action FP-1 โดยตรง; §6.7)")
        return "Scorecard มี FALSIFIED: " + "; ".join(r_["quantity"] for r_ in fl)
    put("falsified_note", falsified_note)
    for stt in ("PASS", "TENSION", "FALSIFIED", "PATHOLOGY", "CONDITIONAL", "INFO"):
        put(f"n_{stt}", lambda stt=stt: str(sum(1 for r_ in scr if r_["status"] == stt)))
    put("fail_list", lambda: "; ".join(f"{r_['quantity']} ({r_['status']})" for r_ in scr if r_["status"] in ("FALSIFIED", "PATHOLOGY", "TENSION")) or "ไม่มี")
    put("wall_h", lambda: f(R.get("meta", {}).get("wall_total_s", 0) / 3600, "{:.2f}"))
    so_ = P3.get("scale_ordering", {})
    put("EB_order", lambda: e(so_["EB_ordering_closes"], 2)); put("EB_h3", lambda: e(so_["EB_hierarchy3"], 2))
    ta_ = P3.get("tachyon", {})
    put("meff_win", lambda: f"({ta_['positive_window_around_tB'][0]:+.3f}, {ta_['positive_window_around_tB'][1]:+.3f})")
    put("meff_ratio_max", lambda: f(ta_["ratio_to_ekpyrotic_curvature_where_negative"][1], "{:.5f}"))

    def rec():
        crit_ = VD.get("criteria", {})
        bad = [k_ for k_, v_ in crit_.items() if not v_]
        so_ = P3.get("scale_ordering", {})
        eb_ok = min(num(P3.get("strong_coupling", {}).get("EBmax")), num(so_.get("EB_ordering_closes")))
        if not bad:
            return (f"**แนะนำ Working Paper v2.0** ทุกเกณฑ์ของ spec ผ่านสำหรับ FP-1 ซึ่งเป็น action แบบ closed form ที่มีค่าคงที่ 7 ตัว อินทิเกรตไปข้างหน้าอย่างเดียว "
                    rf"และแทน B1+K แบบ reconstructed ของ M11 ได้ v2.0 ควรระบุหน้าต่าง $E_B\lesssim$ {e(eb_ok, 2)} GeV (ขอบล่างของ $E_{{B,\max}}$ จาก strong coupling "
                    f"และจุดที่ลำดับสเกลของ heavy mediator ปิด) และระบุข้อจำกัด 1–7 ในหัวข้อ 0 ให้ชัด โดยเฉพาะหน้าต่างพารามิเตอร์ที่แคบในบางทิศ (ข้อ 6) "
                    f"และการต้องใช้ Regime B ของจักรวาลวงจร (ข้อ 7) Mission 8 (OH-8/OH-6) ควรเริ่มหลัง v2.0 "
                    rf"โดยมีโจทย์ค้างคือ (i) UV completion ของ portal ที่มี $M_H\gg\sqrt{{\hat\kappa}}H_B$ แบบไม่จูน (ii) $c_\pi=\infty$ ของ cuscuton "
                    f"(iii) การ derive profile แบบ sech จากโครงสร้างที่ลึกกว่า และ (iv) S3/S4, $\\Lambda_{{\\rm sc}}$ และ Part 4 ของ FP-2 "
                    f"(ต้องขยาย vertex engine ให้รองรับ $P_{{\\phi X}}$) **งานนี้ไม่ได้ทำ OH-6 หรือ OH-8**")
        return (f"**ยังไม่แนะนำ Working Paper v2.0** เกณฑ์ที่ไม่ผ่านคือ {', '.join(bad)} ควรทำ Mission 8 เพื่อแก้ข้อเหล่านี้ก่อน "
                f"(OH-8/OH-6 ตามลำดับความสำคัญของข้อที่ล้ม) **งานนี้ไม่ได้ทำ OH-6 หรือ OH-8**")
    put("recommendation", rec)
    return Vv


VAL = values()
out = ["# M12 tables (auto-generated from results/M12_results.json by M12_report_tables.py)\n"]
for k_, v in T.items():
    out.append(f"## {k_}\n\n{v}")
(OUT / "results").mkdir(parents=True, exist_ok=True)
(OUT / "results" / "M12_tables.md").write_text("\n".join(out))
print(f"wrote results/M12_tables.md ({len(T)} tables)")
tpl = HERE / "M12_report_template.md"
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
        if k_ not in VAL or VAL[k_] == "—":
            missing.append(k_)
        return VAL.get(k_, "—")
    txt = re.sub(r"\{\{([^}]+)\}\}", rep, txt)
    (OUT / "REPORT_M12_FIRST_PRINCIPLES_B1K.md").write_text(txt)
    print(f"wrote REPORT_M12_FIRST_PRINCIPLES_B1K.md ({len(txt.splitlines())} lines); unfilled placeholders: {missing}")
