#!/usr/bin/env python3
"""Render every table of REPORT_OH10_COVARIANT_DHOST_CUBIC.md (written to results/M8_tables.md) and every number in the report text
(placeholders {{key}} / {{TABLE:X}} in M8_report_template.md, values computed in M8_report_values.py) directly from
results/M8_results.json.  No number is typed by hand."""
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "M8_results.json").read_text())
P1, P2, P3, P4, P5 = (R.get(k, {}) for k in ("part1", "part2", "part3", "part4", "part5"))


def f(x, fmt="{:.3g}"):
    if x is None:
        return "—"
    if isinstance(x, str):
        return x
    if isinstance(x, float) and not math.isfinite(x):
        return "—"
    return fmt.format(x)


def e(x, d=2):
    return f(x, "{:.%de}" % d)


PAT = {"(0, 0, 0)": "ζ̃ζ̃ζ̃", "(1, 0, 0)": "ζ̃̇ζ̃ζ̃", "(0, 1, 0)": "ζ̃ζ̃̇ζ̃", "(0, 0, 1)": "ζ̃ζ̃ζ̃̇", "(1, 1, 0)": "ζ̃̇ζ̃̇ζ̃",
       "(1, 0, 1)": "ζ̃̇ζ̃ζ̃̇", "(0, 1, 1)": "ζ̃ζ̃̇ζ̃̇", "(1, 1, 1)": "ζ̃̇ζ̃̇ζ̃̇"}
SIDES_MP = {"equilateral": "(1, 1, 1)", "flattened": "(1, 0.502, 0.502)", "folded": "(1, 1, 2)", "scalene": "(1, 1.36, 1.91)",
            "scalene-2": "(1.1, 1.08, 0.61)"}


def op_name(key):
    m = re.match(r"\(\((\d), (\d), (\d)\), (-?\d+)\)", key)
    if not m:
        return key
    p = f"({m.group(1)}, {m.group(2)}, {m.group(3)})"
    return f"{PAT.get(p, p)} · k^{int(m.group(4))}"


T, VAL = {}, {}


def table(name, lines):
    if lines:
        T[name] = "\n".join(lines) + "\n"


# ------------------------------------------------------------------ I
L = ["| t | R = R₃+KK−K²+2∇(nK)−2∇·a | □φ = −AK−V | φ^μφ_μρφ^ρνφ_ν = A⁴Y−A²V² | (φ^μφ_μνφ^ν)² = A⁴V² | X = −A² | √−g L_cov − (√−g ℒ_unitary + ∂J) |",
     "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
for r in P1.get("covariant_identity_rows", []):
    L.append(f"| {f(r['t'], '{:+.3f}')} | {e(r['R_identity'], 1)} | {e(r['box_identity'], 1)} | {e(r['L4_identity'], 1)} | {e(r['L5_identity'], 1)} | "
             f"{e(r['X_identity'], 1)} | {e(r['full_Lagrangian'], 1)} |")
table("I", L)

# ------------------------------------------------------------------ C
cfn = P1.get("covariant_functions", {})
pc = P2.get("p3_conditions", {})
L = ["| ฟังก์ชัน (φ = t, y = X+1) | นิพจน์ปิด / ค่า |", "|:---|:---|"]
for k_ in ("p0", "p1", "q1", "f1"):
    L.append(f"| {k_} | `{cfn.get(k_, '—')}` |")
L.append("| p2 = P_XX/2 | จาก G_S เป้าหมาย: p2 = Θ̃²[G_S − G_S(p2 = 0)]/4 (นิพจน์เต็มใน JSON) |")
if pc:
    L.append(f"| p3 = P_XXX/6 | minimal: 0 ; **tuned:** `{pc['form']}`, σ = {pc['sigma']} t_B |")
L.append("| q0, q2, q3, f2, f3 | 0 |")
L.append("| A₁ = A₂ = A₃ = A₅ | 0 (c_T = 1, ไม่มี GW decay, degeneracy) ; A₄ = 6 f_X²/f |")
table("C1", L)
L = ["| t/t_B | p₀ | p₁ | p₂ | q₁ | f₁ = f_X | A₄ = 6f_X²/f |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
for r in P1.get("covariant_table", []):
    L.append(f"| {f(r['t'], '{:+.4f}')} | {f(r['p0'], '{:+.4e}')} | {f(r['p1'], '{:+.4e}')} | {f(r['p2'], '{:+.4e}')} | {f(r['q1'], '{:+.4e}')} | "
             f"{f(r['f1'], '{:+.4e}')} | {f(r['A4'], '{:.4e}')} |")
table("C2", L)
br, brt = P1.get("background_residuals", {}), P2.get("tuned_background_residuals", {})
L = ["| สมการ (Euler–Lagrange ของ action โคแวเรียนต์บน minisuperspace, 40 หลัก, 8 เวลารวม t = 0, t_γ) | minimal | tuned P_XXX |", "|:---|:---:|:---:|"]
for k_ in br:
    L.append(f"| {k_} | {e(br[k_], 1)} | {e(brt.get(k_), 1)} |")
table("C3", L)
asy = P1.get("asymptotics_t2_times", {})
if asy:
    L = ["| ฟังก์ชัน | t²×ค่า ที่ t → +∞ | t²×ค่า ที่ t → −∞ |", "|:---|:---:|:---:|"]
    for k_, v in asy.items():
        L.append(f"| {k_} | {v['t2_times_value_plus']} | {v['t2_times_value_minus']} |")
    table("C4", L)

# ------------------------------------------------------------------ E
eft = P1.get("eft", {})
nm = dict(aK="α_K", aB="α_B", aL="α_L", aT="α_T", aH="α_H", b1="β₁", b2="β₂", b3="β₃")
table("E", ["| ฟังก์ชัน EFT | อนุมานจาก action โคแวเรียนต์ (f_n, q_n, p_n: สัมประสิทธิ์ Taylor ใน y) |", "|:---|:---|"] +
      [f"| {nm.get(k_, k_)} | `{v}` |" for k_, v in eft.items()])

# ------------------------------------------------------------------ F
L = ["| หน้าต่าง (t_c, σ) | S₁ (tadpole) | S₂: action โคแวเรียนต์ | S₂: สูตร G_S, F_S | rel. diff | S₃: action โคแวเรียนต์ | S₃: vertex | rel. diff | h ; จุด |",
     "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
for r in P2.get("fd", []):
    L.append(f"| ({r['tc']}, {r['sig']}) | {e(r['S1_cov'], 1)} | {r['S2_cov'][:18]} | {r['S2_formula'][:18]} | {e(r['S2_rel'], 1)} | {r['S3_cov'][:18]} | "
             f"{r['S3_formula'][:18]} | {e(r['S3_rel'], 1)} | {e(r['h'], 0)} ; {r['nodes']}×{r['Ns']}² |")
table("F", L)

# ------------------------------------------------------------------ W
L = ["| t/t_B | 3c₀ | dc₁/dt | d²c₂/dt² | 3c₀ − ċ₁ + c̈₂ | สัมพัทธ์ |", "|:---:|:---:|:---:|:---:|:---:|:---:|"]
for r in P2.get("ward", []):
    L.append(f"| {f(r['t'], '{:+.1f}')} | {f(r['three_c0'], '{:+.6e}')} | {f(r['dc1'], '{:+.6e}')} | {f(r['d2c2'], '{:+.6e}')} | {e(r['source'], 1)} | {e(r['rel'], 1)} |")
table("W", L)

# ------------------------------------------------------------------ L
La = P2.get("laurent_minimal", {})
if La:
    sl = La["local_slopes"]
    L = ["| leg pattern | equilateral: ลำดับ pole เฉพาะที่ (+δ: 1e-6→1e-9 / 1e-9→1e-12 ; −δ เช่นเดียวกัน) | flattened | folded | scalene | \\|c\\| ที่ δ = +1e-6, +1e-9, +1e-12 |",
         "|:---|:---:|:---:|:---:|:---:|:---|"]
    for p, v in sl["equilateral"].items():
        vals = La["values"].get(p, {}).get("+", [])
        L.append(f"| {PAT.get(p, p)} | {v[0][0]:.4f} / {v[0][1]:.4f} ; {v[1][0]:.4f} / {v[1][1]:.4f} | "
                 + " | ".join(f"{sl[s][p][0][1]:.3f}" for s in ("flattened", "folded", "scalene")) + f" | {', '.join(vals)} |")
    table("L1", L)
    L = ["| leg pattern | principal part (Cauchy contour r = 0.08, 96 จุด, equilateral): สัมประสิทธิ์ของ δ⁻¹, δ⁻², δ⁻³, δ⁻⁴, δ⁻⁵ |", "|:---|:---|"]
    for p, v in La["principal"]["equilateral"].items():
        L.append(f"| {PAT.get(p, p)} | {', '.join(v)} |")
    table("L2", L)
Lt = P2.get("laurent_tuned", {})
if Lt:
    sl = Lt["local_slopes"]["equilateral"]
    table("L2t", ["| leg pattern (tuned, ก่อน IBP) | ลำดับ pole เฉพาะที่ equilateral (+δ ; −δ) |", "|:---|:---:|"] +
          [f"| {PAT.get(p, p)} | {v[0][1]:.3f} ; {v[1][1]:.3f} |" for p, v in sl.items()])
ib, ibt = P2.get("ibp_minimal", {}), P2.get("ibp_tuned", {})
L = ["| รูปสามเหลี่ยม (\\|k₁\\|,\\|k₂\\|,\\|k₃\\|) | minimal: residual หลัง IBP เหมาะที่สุด | ขนาด principal part | tuned P_XXX: residual หลัง IBP |", "|:---|:---:|:---:|:---:|"]
for k_ in ib:
    L.append(f"| {k_} {SIDES_MP.get(k_, '')} | {e(ib[k_]['relative_residual'])} | {e(ib[k_]['principal_scale'])} | "
             f"{e(ibt.get(k_, {}).get('relative_residual'), 1)}{' (ไม่ได้ใช้ในการ tune)' if k_ == 'scalene-2' else ''} |")
table("L3", L)
tu = P2.get("tuning", {})
L = ["| ฟังก์ชันอิสระ (ข้อมูล Taylor อันดับ 0–3 ที่ t_γ) | residual (equilateral) | residual (4 รูปพร้อมกัน) | rank / unknowns / สมการ |", "|:---|:---:|:---:|:---:|"]
for k_, v in tu.items():
    if k_.startswith("_"):
        continue
    L.append(f"| {k_.replace('none', 'ไม่มี (minimal)')} | {e(v['residual_equilateral'], 1)} | {e(v['residual_all_shapes'], 1)} | {v['rank_all'][0]} / {v['rank_all'][1]} / {v['rank_all'][2]} |")
table("L4", L)
cn = tu.get("_jacobian_column_norms", {})
if cn:
    table("L5", ["| ข้อมูล | max \\|∂(principal parts)/∂x\\| |", "|:---|:---:|"] + [f"| {k_} | {e(v, 2)} |" for k_, v in cn.items()])
if pc:
    L = ["| เงื่อนไขแม่นตรง (P_XXX = 6 p3, φ = t) | ค่า (40 หลัก) |", "|:---|:---|"]
    for k_, v in pc["taylor"].items():
        L.append(f"| M2a: {k_} | {v} |")
    L.append(f"| M2a: residual ร่วม 4 รูป ; rank | {e(pc['residual'], 1)} ; {pc['rank'][0]}/{pc['rank'][1]} unknowns, {pc['rank'][2]} สมการ |")
    epc = P4.get("ekp_p3_conditions")
    if epc:
        for k_, v in epc["taylor"].items():
            L.append(f"| ekpyrotic → DHOST: {k_} | {v} |")
        L.append(f"| ekpyrotic: residual ; max IBP residual ของ regular vertex | {e(epc['residual'], 1)} ; {e(epc['rv_ibp_residual_max'], 1)} |")
    table("L6", L)
rvx = P2.get("regular_vertex", {})
if rvx:
    ks = list(rvx["equilateral"].keys())
    L = ["| รูป | " + " | ".join(f"δ = {k_}" for k_ in ks) + " |", "|:---|" + ":---:|" * len(ks)]
    for sh, d in rvx.items():
        L.append(f"| {sh}: max_P \\|V_reg\\| | " + " | ".join(f"{max(d[k_].values()):.6e}" for k_ in ks) + " |")
    table("L7", L)


# ------------------------------------------------------------------ S
def sc_table(key, label):
    sc = P3.get(key)
    if not sc:
        return []
    L = [f"| E_B [GeV] | μ = M/H_B | min_t Λ_sc/H_B ({label}) | t ที่ min | ตัวดำเนินการ | Λ_sc/H_B ที่ t = 0 | Λ_sc/H_B ที่จุดกริดใกล้ t_γ ที่สุด | "
         "partial-wave min | T_b/H_B | min Λ_sc/T_b | ≥ 10 H_B | T_b < Λ_sc |",
         "|:---:|:---:|:---:|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for k_, v in sc["EB"].items():
        L.append(f"| {k_} | {e(v['mu'])} | {e(v['min_Lambda_over_HB'])} | {f(v['t_at_min'], '{:+.5f}')} | {op_name(v['operator_at_min'])} | "
                 f"{e(v['Lambda_over_HB_t0'])} | {e(v['Lambda_over_HB_tgamma_grid'])} | {e(v['min_Lambda_pw'])} | {e(v['T_b_over_H_B'])} | "
                 f"{e(v['min_Lambda_over_Tb'])} | {'ผ่าน' if v['criterion1_pass'] else '**ไม่ผ่าน**'} | {'ผ่าน' if v['criterion2_pass'] else '**ไม่ผ่าน**'} |")
    return L


table("S1", sc_table("minimal", "minimal"))
table("S2", sc_table("tuned", "tuned P_XXX"))
ops, opm = P3.get("tuned", {}).get("operators", {}), P3.get("minimal", {}).get("operators", {})
if ops:
    L = ["| ตัวดำเนินการ (leg pattern · k^d) | n = #∂ | max_t g·μ (tuned) | g·μ ที่ t = 0 (tuned) | max_t g·μ บนกริด (minimal) |", "|:---|:---:|:---:|:---:|:---:|"]
    for k_, v in sorted(ops.items(), key=lambda kv: -kv[1]["g_max"])[:14]:
        L.append(f"| {op_name(k_)} | {v['n']} | {e(v['g_max'])} | {e(v['g_t0'])} | {e(opm.get(k_, {}).get('g_max'))} |")
    table("S3", L)
L = ["| E_B [GeV] | min Λ_sc/H_B กริด 1× (tuned) | กริด 2× (tuned) | rel. diff | min Λ_sc/H_B กริด 1× (minimal) | กริด 2× (minimal) |", "|:---:|:---:|:---:|:---:|:---:|:---:|"]
for k_ in P3.get("tuned", {}).get("EB", {}):
    a1 = P3["tuned"]["EB"][k_]["min_Lambda_over_HB"]; a2 = P3.get("tuned_2x", {}).get("EB", {}).get(k_, {}).get("min_Lambda_over_HB")
    b1 = P3["minimal"]["EB"][k_]["min_Lambda_over_HB"]; b2 = P3.get("minimal_2x", {}).get("EB", {}).get(k_, {}).get("min_Lambda_over_HB")
    L.append(f"| {k_} | {e(a1, 4)} | {e(a2, 4)} | {e(abs(a2 / a1 - 1) if a2 else None, 1)} | {e(b1, 3)} | {e(b2, 3)} |")
table("S4", L)
W5 = P5.get("eb_window_tuned", {})
if W5:
    L = ["| E_B [GeV] | H_B [GeV] | Λ_sc,min [GeV] (tuned) | T_b [GeV] | T_b/Λ_sc | T_rh,max = min(T_b, Λ_sc) [GeV] | T_rh,max/T_EW | สถานะ |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---|"]
    for k_, w in W5.items():
        st = "ผ่านทุกเกณฑ์" if (w["crit1"] and w["crit2"]) else ("Λ_sc ≥ 10 H_B ผ่าน; ต้อง reheat หลัง bounce ที่ T_rh < Λ_sc" if w["crit1"] else "**ไม่ผ่าน Λ_sc ≥ 10 H_B**")
        L.append(f"| {k_} | {e(w['H_B_GeV'])} | {e(w['Lambda_min_GeV'])} | {e(w['T_b_GeV'])} | {e(w['T_b_over_Lambda'])} | {e(w['T_rh_max_GeV'])} | "
                 f"{e(w['T_rh_max_GeV'] / 159.5)} | {st} |")
    table("S5", L)
pk = P3.get("scalar_power", [])
table("P", ["| k/k_B | μ²P_ζ (vacuum, t_e = 10 t_B) | Wronskian |", "|:---:|:---:|:---:|"] +
      [f"| {r['k']} | {e(r['P_hat'], 4)} | {f(r['wronskian'], '{:.10f}')} |" for r in pk])

# ------------------------------------------------------------------ B (in-in)
mi = P4.get("inin_minimal", {})
if mi:
    ds = list(mi["equilateral"]["fNL_vs_delta"].keys())
    L = ["| รูป (k ~ k_B) | " + " | ".join(f"δ = {d}" for d in ds) + " | p | C (f_NL ≈ C (t_B/δ)^p) |", "|:---|" + ":---:|" * (len(ds) + 2)]
    for sh in ("equilateral", "squeezed", "folded"):
        v = mi[sh]
        L.append(f"| {sh} ({', '.join(f'{x:.3g}' for x in v['sides'])}) | " + " | ".join(e(v["fNL_vs_delta"][d]) for d in ds) +
                 f" | {f(-v['divergence_exponent'], '{:.4f}')} | {f(v['C_leading'], '{:+.4e}')} |")
    table("B1", L)
    sh = mi["superhorizon"]
    L = ["| κ = k/k_B (classical super-horizon, equilateral) | f_NL ที่ δ = 1e-2 | δ = 1e-4 | p | C(κ) ของ δ⁻³ |", "|:---:|:---:|:---:|:---:|:---:|"]
    for k_, v in sh["by_kappa"].items():
        L.append(f"| {k_} | {e(v['fNL_vs_delta']['0.01'])} | {e(v['fNL_vs_delta']['0.0001'])} | {f(-v['divergence_exponent'], '{:.3f}')} | {e(v['C_leading'], 3)} |")
    table("B2", L)
tu4 = P4.get("inin_tuned", {})
if tu4:
    L = ["| รูป (k ~ k_B), tuned | f_NL (DOP853, กริด 1×) | กริด 2× | Radau | rel. diff (2× ; Radau) | Wronskian |", "|:---|:---:|:---:|:---:|:---:|:---:|"]
    for sh, v in tu4.items():
        rad = float(v["fNL_Radau"])          # NaN (stored as a string) where the Radau check was not run
        L.append(f"| {sh} | {f(v['fNL'], '{:+.6e}')} | {f(v['fNL_res2'], '{:+.6e}')} | {f(rad, '{:+.6e}') if math.isfinite(rad) else 'ไม่ได้รัน'} | "
                 f"{e(abs(v['fNL_res2'] / v['fNL'] - 1), 1)} ; {e(abs(rad / v['fNL'] - 1), 1) if math.isfinite(rad) else '—'} | {e(v['wronskian'], 1)} |")
    table("B3", L)

# ------------------------------------------------------------------ K (ekpyrotic)
eb = P4.get("ekp_background")
if eb:
    L = ["| ปริมาณ | ค่า |", "|:---|:---:|",
         f"| w เฟสต้น (ekpyrotic, c = 4) / เฟสปลาย (รังสี) | {f(eb['w_early'], '{:.4f}')} / {f(eb['w_late'], '{:.4f}')} |",
         f"| min G_S = min F_S (c_s² = c_T² = 1 ทุก t) | {f(eb['min_GS'], '{:.4f}')} |",
         f"| t_γ ; 𝒩(t_γ) | {eb['t_gamma'][:14]} ; {e(eb['N_at_tgamma'], 1)} |"]
    es = P4.get("ekp_strong_coupling", {}).get("EB", {})
    for k_ in ("1e+14", "1e+16", "1e+18"):
        if k_ in es:
            v = es[k_]
            L.append(f"| tuned P_XXX: min_t Λ_sc/H_B ที่ E_B = {k_} GeV (t, ตัวดำเนินการ) | {e(v['min_Lambda_over_HB'])} ({f(v['t_at_min'], '{:+.4f}')}, {op_name(v['operator_at_min'])}) |")
    for k_, v in P4.get("zeta_transfer", {}).items():
        L.append(f"| ζ̃ transfer k/k_B = {k_}: T − 1 (DOP853 ; Radau), Wronskian | {f(v['T_minus_1'], '{:+.3e}')} ; {f(v['T_Radau'] - 1, '{:+.3e}')}, {e(v['wronskian'], 1)} |")
    ch = P4.get("chi")
    if ch:
        L.append(f"| χ entropic: κ (n_s เป้า {ch['ns_target']}) | {f(ch['kappa'], '{:.5f}')} |")
        L.append(f"| n_s ก่อน bounce / หลัง bounce (DOP853) / หลัง (Radau) | {f(ch['ns_before'], '{:.5f}')} / {f(ch['ns_after'], '{:.5f}')} / {f(ch['ns_after_Radau'], '{:.5f}')} |")
        L.append(f"| Wronskian χ (max dev) | {e(ch['wronskian'], 1)} |")
    ts = P4.get("tensor_spectrum")
    if ts:
        L.append(f"| tensor (ตัวแก้ M7): I₃ = ∫x³n_x dx ; max Wronskian rel. | {e(ts['I3'], 4)} ; {e(ts['wronskian_rel_max'], 1)} |")
    for k_, v in P4.get("tensor", {}).items():
        L.append(f"| Ω_GW h² (E_B = {k_} GeV) | {e(v['OmGW_h2'])} |")
    c2 = P4.get("c2")
    if c2:
        L.append(f"| C2 sudden decay (δN อันดับสอง, SymPy): f_NL^local(r) ; r → 1 | `{c2['fnl_r']}` ; {f(c2['fnl_r1'], '{:.4f}')} |")
    table("K", L)

# ------------------------------------------------------------------ O
L = ["| หมวด | ปริมาณ | คำทำนาย | ค่าสังเกต / เกณฑ์ | z | สถานะ | หมายเหตุ |", "|:---|:---|:---:|:---:|:---:|:---:|:---|"]
for r in P5.get("scorecard", []):
    pred = r["prediction"]
    pred = e(pred) if isinstance(pred, float) and pred != 0 and (abs(pred) < 1e-3 or abs(pred) > 1e4) else f(pred, "{:.5g}")
    L.append(f"| {r['category']} | {r['quantity']} | {pred} | {r['observation']} | {f(r['z'], '{:+.2f}')} | **{r['status']}** | {r['note']} |")
table("O", L)

order = ["I", "C1", "C2", "C3", "C4", "E", "F", "W", "L1", "L2", "L2t", "L3", "L4", "L5", "L6", "L7", "S1", "S2", "S3", "S4", "S5", "P", "B1", "B2", "B3", "K", "O"]
(HERE / "results" / "M8_tables.md").write_text("\n".join(f"### ตาราง {k_}\n\n{T[k_]}" for k_ in order if k_ in T))
print(f"wrote results/M8_tables.md ({len(T)} tables)")

tpl = HERE / "M8_report_template.md"
if tpl.exists():
    import importlib.util
    spec = importlib.util.spec_from_file_location("m8vals", HERE / "M8_report_values.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    VAL.update(mod.values(R))
    txt = tpl.read_text()
    txt = re.sub(r"\{\{TABLE:([A-Za-z0-9]+)\}\}\n", lambda m: T[m.group(1)] + "\n", txt)
    def rep(m):
        if m.group(1) not in VAL:
            raise KeyError(f"template placeholder {m.group(1)} has no JSON-derived value")
        return str(VAL[m.group(1)])
    txt = re.sub(r"\{\{([A-Za-z0-9_]+)\}\}", rep, txt)
    (HERE / "REPORT_OH10_COVARIANT_DHOST_CUBIC.md").write_text(txt)
    print(f"wrote REPORT_OH10_COVARIANT_DHOST_CUBIC.md ({len(txt.splitlines())} lines)")
