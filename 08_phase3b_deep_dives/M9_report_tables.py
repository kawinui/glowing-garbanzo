#!/usr/bin/env python3
"""Render every table of REPORT_OH10_OH7_QUARTIC_AND_CYCLIC.md (written to results/M9_tables.md) and every number of the report text
(placeholders {{key}} / {{TABLE:X}} in M9_report_template.md) directly from results/M9_results.json.  No number is typed by hand:
values() below only reads and formats JSON entries (and derives PASS/FAIL words from them)."""
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "M9_results.json").read_text())
P1, P2, P3, P4, P5 = (R.get(k, {}) for k in ("part1", "part2", "part3", "part4", "part5"))
M8I = R.get("m8_inputs", {})


def f(x, fmt="{:.3g}"):
    if x is None:
        return "—"
    if isinstance(x, str):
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


PAT4 = {}
for p in [(a, b, c, d) for a in (0, 1) for b in (0, 1) for c in (0, 1) for d in (0, 1)]:
    PAT4[str(p)] = "".join("ζ̇" if q else "ζ" for q in p)

T, VAL = {}, {}


def table(name, lines):
    if lines:
        T[name] = "\n".join(lines) + "\n"


EBS = [k for k in ("1e+14", "1e+15") if k in P3]

# ------------------------------------------------------------------ S1: vertices
L = ["| quadrilateral | $k_1,k_2,k_3,k_4$ | vertex (kB) | $P_{XXXX}$ ปรากฏเป็น | ลำดับอนุพันธ์สูงสุดของ δ |", "|:---:|:---:|:---:|:---:|:---:|"]
QK = {"Q1": "(1,0,0) (0,1,0) (−2,1,0) (1,−2,0)", "Q2": "(1,0,0) (0,1,0) (0,0,1) (−1,−1,−1)", "Q3": "(2,0,0) (−1,1,0) (0,−2,1) (−1,1,−1)",
      "Q4 (out-of-sample)": "(1,1,0) (−2,0,1) (0,−1,−2) (1,0,1)"}
for nm, v in P1.get("vertices", {}).items():
    lab = nm if nm != "Q4" else "Q4 (out-of-sample)"
    L.append(f"| {lab} | {QK.get(lab, '')} | {f(v.get('size_kB'), '{:.0f}')} | $384a^3p_4\\dot\\zeta^4/\\tilde\\Theta^4$ เท่านั้น | {v.get('dd_max_order', 1)} |")
table("S1", L)

# ------------------------------------------------------------------ F4: covariant FD
fd = P1.get("fd4")
if fd:
    L = ["| หน้าต่าง $(t_c,\\sigma)$ | time nodes × spatial | $h$ | FD ($h$) | FD ($h/2$) | Richardson $(4D_{h/2}-D_h)/3$ | สูตร SymPy (constraint ชั้น 1+2) | rel. diff ($h$ / $h/2$ / Richardson) |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|",
         f"| ({fd['tc']}, {fd['sig']}) | {fd['nodes']} × {fd['Ns']}² | {e(fd['h'], 0)} | {fd.get('S4_cov_h', '—')[:20]} | {fd.get('S4_cov_h2', '—')[:20]} | "
         f"{fd['S4_covariant'][:20]} | {fd['S4_formula'][:20]} | {e(fd.get('S4_rel_h'), 1)} / {e(fd.get('S4_rel_h2'), 1)} / **{e(fd['S4_rel'], 1)}** |"]
    table("F4", L)

# ------------------------------------------------------------------ L1: local orders
lo = P1.get("local_orders", {})
lox = P1.get("local_orders_X", {})
ppn = P1.get("principal_parts_norms", {})


def pp_order(d, tol=1e-25, scale=None):
    """highest pole order whose principal-part coefficient exceeds tol x (global scale of the basis, default: this pattern's max)."""
    mx = scale if scale is not None else (max(d) if d else 0)
    o = 0
    for q, v in enumerate(d, 1):
        if mx > 0 and v / mx > tol:
            o = q
    return o


def pp_scale(basis):
    return max([max(v) for v in ppn.get(basis, {}).values()] + [0])


if lo:
    L = ["| pattern | ζ̃ (ไม่ redefinition): slope 1e-6→1e-9 / 1e-9→1e-12 | ζ_n (basis M8 on-shell): slope | ลำดับ pole จาก contour: basis Y | basis X (cubic-consistent) |",
         "|:---:|:---:|:---:|:---:|:---:|"]
    a0 = lo.get("zeta~ (no redefinition)", {}); a1 = lo.get("zeta_n (M8 on-shell basis)", {})
    for P in PAT4:
        s0 = a0.get(P, [[None, None], [None, None]])[0]; s1 = a1.get(P, [[None, None], [None, None]])[0]
        oy = pp_order(ppn.get("Y", {}).get(P, []), scale=pp_scale("Y")); ox = pp_order(ppn.get("X", {}).get(P, []), scale=pp_scale("X"))
        L.append(f"| {PAT4[P]} | {f(s0[0], '{:.4f}')} / {f(s0[1], '{:.4f}')} | {f(s1[0], '{:.4f}')} / {f(s1[1], '{:.4f}')} | {oy} | {ox} |")
    table("L1", L)

# ------------------------------------------------------------------ L3: tuning
tu = P1.get("tuning", {})
oos = P1.get("oos", {})
if tu:
    L = ["| basis | อิสระที่ใช้ | Q1 เท่านั้น: residual (rank) | ร่วม Q1–Q3: residual (rank) | out-of-sample Q4 (Taylor data คงที่) |", "|:---:|:---|:---:|:---:|:---:|"]
    for basis, lab in (("Y", "ζ_n (M8 on-shell, ไม่รวม δ_b)"), ("X", "cubic-consistent (รวม δ_b จาก IBP ของ S3)")):
        for setn in ("IBP only", "p4", "p4+f4", "p4+f4+q4(*)"):
            a_ = tu.get(basis, {}).get(f"{setn} [Q1]"); b_ = tu.get(basis, {}).get(f"{setn} [Q1,Q2,Q3]")
            o_ = oos.get(f"{basis}: {setn}")
            if not a_:
                continue
            L.append(f"| {lab} | {setn.replace('p4', '$P_{XXXX}$').replace('f4', '$f_{XXXX}$').replace('q4', '$Q_{XXXX}$')} | {e(a_['residual'], 1)} ({a_['rank'][0]}/{a_['rank'][1]}) | "
                     f"{e(b_['residual'], 1) if b_ else '—'} ({b_['rank'][0] if b_ else ''}/{b_['rank'][1] if b_ else ''}) | {e(o_['residual'], 1) if o_ else '—'} |")
    table("L3", L)
    # best-fit Taylor data (not exact)
    L = ["| สัมประสิทธิ์ | fit ร่วม basis X: $P_{XXXX}$ เท่านั้น | fit ร่วม basis X: $P_{XXXX}+f_{XXXX}$ | fit Q1 เท่านั้น basis X: $P_{XXXX}$ |", "|:---:|:---:|:---:|:---:|"]
    xa = tu.get("X", {}).get("p4 [Q1,Q2,Q3]", {}).get("x", {}); xb = tu.get("X", {}).get("p4+f4 [Q1,Q2,Q3]", {}).get("x", {})
    xc = tu.get("X", {}).get("p4 [Q1]", {}).get("x", {})
    for m in range(4):
        k_ = f"('p4', {m})"
        L.append(f"| $p_4^{{({m})}}(t_\\gamma)/{m}!$ | {xa.get(k_, '—')[:22]} | {xb.get(k_, '—')[:22]} | {xc.get(k_, '—')[:22]} |")
    for m in range(8):
        k_ = f"('f4', {m})"
        if k_ in xb:
            L.append(f"| $f_4^{{({m})}}(t_\\gamma)/{m}!$ | — | {xb[k_][:22]} | — |")
    table("L4", L)

# ------------------------------------------------------------------ S: Lambda^(4)
l4 = P1.get("lambda4", {})
TG = float(M8I.get("t_gamma", "nan"))


def l4_bounce(v, tlist):
    """min Lambda^(4)/H_B in the bounce region |t| <= 2 away from the gamma window (|t - t_g| > 0.6), from the stored (every 4th) samples."""
    ts = tlist[::4]
    vals = [lv for tt, lv in zip(ts, v["lam_t"]) if abs(tt) <= 2 and abs(tt - TG) > 0.6]
    return min(vals) if vals else None


def l4_window(v, thr=10.0):
    """half-width of the contiguous region around t_g where Lambda^(4) < thr H_B (geometric near grid)."""
    pts = sorted(((abs(d), lv) for d, lv in v.get("Lambda4_near", []) if d != 0), key=lambda q: q[0])
    w = 0.0
    for d, lv in pts:
        if lv < thr:
            w = d
        else:
            break
    return w
def ebmax_reg(l4d, thr=10.0):
    """largest E_B with min Lambda^(4)/H_B >= thr in the bounce region outside the gamma window (log-log interpolation)."""
    pts = sorted((float(k_), l4_bounce(v, l4d["t"])) for k_, v in l4d.get("EB", {}).items())
    for (e1, l1), (e2, l2) in zip(pts[:-1], pts[1:]):
        if l1 >= thr > l2:
            return 10**(math.log10(e1) + (math.log10(l1) - math.log10(thr)) / (math.log10(l1) - math.log10(l2)) * (math.log10(e2) - math.log10(e1)))
    return None


l4n = P1.get("lambda4_nodd", {})
if l4:
    L = ["| basis | $E_B$ [GeV] | $\\mu=M/H_B$ | $\\min\\Lambda^{(4)}/H_B$, bounce region $|t|\\le2$, $|t-t_\\gamma|>0.6$ | $\\Lambda^{(4)}(t=0)/H_B$ | $\\min_{|t-t_\\gamma|>0.6}\\Lambda^{(4)}/H_B$ (t) | หน้าต่าง $\\Lambda^{(4)}<10H_B$ รอบ $t_\\gamma$ | $\\Lambda^{(4)}/H_B$ ที่ $|t-t_\\gamma|$=1e-4 | M8: $\\min_t\\Lambda^{(3)}/H_B$ |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for lab, ld in (("ζ_n (Q1–Q3)", l4), ("ζ̃ ไม่ redefinition (Q1)", l4n)):
        for k_, v in ld.get("EB", {}).items():
            near = {round(math.log10(abs(d)), 1): lv for d, lv in v.get("Lambda4_near", []) if d != 0}
            l_1e4 = near.get(-4.0)
            L.append(f"| {lab} | {k_} | {e(v['mu'])} | {e(l4_bounce(v, ld['t']))} | {e(v['Lambda4_t0'])} | {e(v['min_Lambda4_far'])} ({f(v['t_at_min_far'], '{:+.2f}')}) | "
                     f"{e(l4_window(v))} $t_B$ | {e(l_1e4)} | {e(v.get('min_Lambda3_M8'))} |")
    table("S", L)

# ------------------------------------------------------------------ TR: Taylor coefficients
ty = P1.get("taylor", {})
if ty:
    L = ["| n | $p_n(t_\\gamma)$ (40 หลัก) | ที่มา |", "|:---:|:---|:---|"]
    src = {0: "สมการพื้นหลัง (M8)", 1: "สมการพื้นหลัง (M8)", 2: "$G_S$ (M8)", 3: "เงื่อนไขแม่นตรง cubic (M8)", 4: "best fit quartic (ไม่มีคำตอบแม่นตรง)"}
    for k_, v in ty.get("p", {}).items():
        n_ = int(k_[1:])
        L.append(f"| {n_} | {v} | {src.get(n_, '')} |")
    L += ["", "| อัตราส่วน | ค่า |", "|:---:|:---:|"] + [f"| {k_} | {f(v, '{:.4f}')} |" for k_, v in ty.get("ratios", {}).items()]
    table("TR", L)

# ------------------------------------------------------------------ FN: f_NL
fn = P2.get("fnl", {})
if fn:
    L = ["| รูป | $\\kappa=k/k_B$ | $t_e$ | $f_{\\rm NL}^{\\rm in-in}$ | boundary (field redefinition) | $f_{\\rm NL}$ รวม | $\\hat P_\\zeta$ |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for key, v in fn.items():
        if key == "crosscheck":
            continue
        s_, kap = key.split("@kappa=")
        for te, r in v["rows"].items():
            L.append(f"| {s_} | {kap} | {te} | {f(r['fNL_inin'], '{:+.6g}')} | {f(r['fNL_boundary'], '{:+.4g}')} | {f(r['fNL_total'], '{:+.6g}')} | {e(r['P_hat'])} |")
    table("FN", L)
    L = ["| รูป | κ | ค่าเฉลี่ย $t_e$=10/20/40 | rel. spread | สถานะ |", "|:---:|:---:|:---:|:---:|:---:|"]
    for key, v in fn.items():
        if key == "crosscheck":
            continue
        s_, kap = key.split("@kappa=")
        stt = ("คงที่" if v["rel_spread"] < 1e-3 else ("super-horizon: ลู่เข้าแบบ $t_e^{-1/2}$ (decaying mode) — ดู $f_{\\rm NL}^\\infty$" if float(kap) < 0.1
               else "แกว่งตาม $t_e$ (sub-horizon, ไม่ใช่ปริมาณอนุรักษ์)"))
        L.append(f"| {s_} | {kap} | {f(v['mean'], '{:+.5g}')} | {e(v['rel_spread'], 1)} | {stt} |")
    table("FN2", L)
pb = P2.get("perturbativity", {})
if pb:
    table("PB", ["| $E_B$ [GeV] | $\\max|f_{\\rm NL}|\\sqrt{P_\\zeta}$ | ≪ 1 ? |", "|:---:|:---:|:---:|"] +
          [f"| {k_} | {e(v)} | {'PASS' if v < 1e-2 else 'FAIL'} |" for k_, v in pb.items()])

# ------------------------------------------------------------------ MA: matter audit
ma = P2.get("matter", {})
if ma:
    pot = ma["potentials"]
    L = ["| ปริมาณที่ $t_\\gamma$ | ลำดับ pole ($+$: 1e-6→1e-9, 1e-9→1e-12) | ลำดับ pole ($-$) | residue × δ |", "|:---:|:---:|:---:|:---:|"]
    for key, lab in (("dN", "$\\delta N=\\dot{\\tilde\\zeta}/\\tilde\\Theta$"), ("Phi", "$\\Phi=\\delta N+\\dot\\psi$"), ("Psi", "$\\Psi=-\\zeta-H\\psi$"),
                     ("PhiPsi", "$\\Phi+\\Psi$ (Weyl $E_{ij}\\propto\\partial_i\\partial_j(\\Phi+\\Psi)$)")):
        v = pot[key]
        res_ = pot.get("Phi_residue_times_delta") if key == "Phi" else (pot.get("Psi_residue_times_delta") if key == "Psi" else None)
        L.append(f"| {lab} | {f(v['order_plus'][0], '{:.6f}')}, {f(v['order_plus'][1], '{:.6f}')} | {f(v['order_minus'][0], '{:.6f}')}, {f(v['order_minus'][1], '{:.6f}')} | {f(res_, '{:+.6e}') if res_ is not None else '—'} |")
    table("MA1", L)
    L = ["| ของไหลทดสอบ $P(\\hat Y)=\\hat Y^m$ | $w$ | coupling | ลำดับ pole ของ Δ | Δ·δ ที่ δ=1e-6 | Δ(δ=1e-6) | คำตัดสิน |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for key, v in ma["matter"].items():
        rows = v["rows"]; last = rows[sorted(rows, key=lambda q: float(q))[0]]
        cpl = "minimal ($C=1$)" if v["c_X"] == 0 else "$C=e^{" + str(v["c_X"]) + "(X+1)}$"
        L.append(f"| m = {v['m']} | {f(v['w'], '{:.4f}')} | {cpl} | {f(v['local_order'][-1], '{:+.4f}')} | "
                 f"{f(last['Delta_times_delta'], '{:+.4e}')} | {f(last['Delta'], '{:+.4e}')} | **{v['verdict']}** |")
    table("MA2", L)

# ------------------------------------------------------------------ CY: cycles
for EBk in EBS:
    c = P3[EBk]; rows = c["rows"]
    L = ["| วัฏจักร | $N_{\\max}-N_{\\rm exit}$ | $\\Delta N_{\\rm cyc}$ | $N_{\\rm ek}$ (ln a หด) | ln(aH) โต (ekpyrosis) | $T_{\\rm rh}$ [GeV] | $N_{\\rm DE}$ onset | constraint II / III | $\\Omega_{\\rm fluids}$ (entry) | ln S (comoving) |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    sel = list(range(0, min(5, len(rows)))) + list(range(max(5, len(rows) - 3), len(rows)))
    for i in sel:
        r = rows[i]
        L.append(f"| {r['cycle']} | {f(r['N_expansion'], '{:.6f}')} | {f(r['dN_cycle'], '{:.10f}')} | {f(r['N_ekpyrotic_contraction'], '{:.6f}')} | {f(r['ln_aH_growth_contraction'], '{:.4f}')} | "
                 f"{e(r['T_rh_GeV'], 6)} | {f(r['N_DE_onset'], '{:.4f}')} | {e(r['constraint_phase_II'], 1)} / {e(r['constraint_phase_III'], 1)} | {e(abs(r['Omega_fluids_entry']), 0)} | {f(r['lnS_comoving'], '{:.3f}')} |")
    table(f"CY_{EBk}", L)
L = ["| $E_B$ [GeV] | วัฏจักร | $\\langle\\Delta N_{\\rm cyc}\\rangle$ | spread | DOP853 vs Radau | rtol 1e-12 vs 1e-13 | $T_{\\rm rh}$ [GeV] | คาบ [Gyr] | constraint max | energy identity | ln(Ω_σ) ต่อ contraction | ln(aH) โต |",
     "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
for EBk in EBS:
    s_ = P3[EBk]["summary"]; rr = P3[EBk].get("radau", {}); rt = P3[EBk].get("tight", {})
    per = s_["dt_cycle_Planck"] * 6.582119569e-25 / (1.220890e19 / math.sqrt(8 * math.pi)) / 3.156e16
    L.append(f"| {EBk} | {s_['ncyc']} | {f(s_['dN_cycle_mean'], '{:.10f}')} | {e(s_['dN_cycle_spread'], 1)} | {e(abs(rr.get('dN_cycle_mean', float('nan')) / s_['dN_cycle_mean'] - 1), 1)} | "
             f"{e(abs(rt.get('dN_cycle_mean', float('nan')) / s_['dN_cycle_mean'] - 1), 1)} | {e(s_['T_rh_mean_GeV'], 4)} | {f(per, '{:.1f}')} | {e(s_['constraint_max'], 1)} | "
             f"{e(s_['energy_identity_max'], 1)} | {f(s_['ln_shear_suppression'], '{:.2f}')} | {f(s_['ln_aH_growth_contraction'], '{:.2f}')} |")
table("CS", L)

# ------------------------------------------------------------------ GW
spc = P4.get("spectrum", [])
if spc:
    L = ["| $k/(a_BH_B)$ | $n_k=|\\beta_k|^2$ | Wronskian | $k^4n_k$ |", "|:---:|:---:|:---:|:---:|"]
    for r in spc[::6]:
        L.append(f"| {e(r['k'])} | {e(r['n'], 4)} | {e(r['wronskian'], 1)} | {e(r['k']**4 * r['n'])} |")
    table("GW1", L)
bud = P4.get("budget", {})
if bud:
    L = ["| $E_B$ [GeV] | $I_3=\\int k^3n_kdk$ | $\\Omega_{\\rm GW}$ ที่ module exit | $D_{\\rm rh}$ (exit → radiation) | $\\rho_{\\rm GW}/\\rho_r$ | $\\Omega_{\\rm GW}h^2$ วันนี้ | $\\Delta N_{\\rm eff}$ | $f_{\\rm peak}$ [Hz] | $n_{\\rm peak}$ |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for k_, g in bud.items():
        L.append(f"| {k_} | {e(g['I3'], 4)} | {e(g['Omega_exit'])} | {f(g['D_rh'], '{:.3f}')} | {e(g['rho_GW_over_rho_r'])} | {e(g['OmGW_h2'])} | {e(g['dNeff'])} | {e(g['f_peak_Hz'])} | {f(g['n_peak'], '{:.4f}')} |")
    table("GW2", L)
ra = P4.get("regimeA", {})
if ra:
    L = ["| m | " + " | ".join(f"$E_B$={k_}: $I_3^{{(m)}}/I_3^{{(1)}}$ | $\\max_xn^{{(m)}}$ (IR end) | $\\rho_{{r,\\rm old}}/\\rho_{{\\rm exit}}$" for k_ in ra) + " |",
         "|:---:|" + ":---:|" * (3 * len(ra))]
    ms = [1, 2, 3, 5, 7, 10, 20, 25, 30, 50]
    for m in ms:
        cells = []
        for k_, v in ra.items():
            row = [q for q in v["rows"] if q["m"] == m]
            if row:
                q = row[0]
                cells += [e(q["I3_ratio"]), e(q["n_peak"]), f(q["radiation_old_over_rho_exit"], "{:.3f}") + (" ⚠" if q["radiation_old_over_rho_exit"] >= 1 else "")]
            else:
                cells += ["—"] * 3
        L.append(f"| {m} | " + " | ".join(cells) + " |")
    table("RA", L)
rb = P4.get("regimeB", {})
if rb:
    L = ["| $\\Delta N_{\\rm cyc}$ | " + " | ".join(f"$E_B$={k_}: $\\Omega^\\infty/\\Omega_1$ | $\\Omega^\\infty_{{\\rm GW}}h^2$ | $\\rho_{{r,\\rm old}}/\\rho_{{\\rm exit}}$" for k_ in rb) + " |",
         "|:---:|" + ":---:|" * (3 * len(rb))]
    first = list(rb.values())[0]["rows"]
    for i in range(len(first)):
        cells = []
        for k_, v in rb.items():
            q = v["rows"][i]
            ir = num(q["I3_ratio"])
            cells += [f(ir, "{:.12f}") if ir < 1e6 else e(ir), e(num(q["OmGW_inf_h2"])), e(num(q["radiation_old_over_rho_exit"]))]
        L.append(f"| {f(first[i]['dN'], '{:.4g}')} | " + " | ".join(cells) + " |")
    table("RB", L)
dmn = P4.get("dNmin", {}); dms = P4.get("dNmin_scan", {})
if dmn:
    L = ["| $E_B$ [GeV] | $T_{\\rm rh}$ [GeV] | $R_{\\rm ref}=\\rho_r a^4/(\\rho a^4)_{\\rm exit}$ | $\\Delta N_{\\min}^{\\rm GW}$ ($\\Omega^\\infty\\le0.1\\times$BBN) | $\\Delta N_{\\min}^{\\rm Tolman}$ (≤1%) | $\\Delta N_{\\min}$ | $\\Delta N_{\\rm cyc}$ จริง | $T_{\\rm rh}/T_c^{\\rm EW}$ |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for k_, sc in dms.items():
        for tr, v in sc.items():
            L.append(f"| {k_} | {tr} | {f(v['R_ref'], '{:.4f}')} | {e(v['dN_min_GW'])} | {f(v['dN_min_Tolman'], '{:.4f}')} | {f(v['dN_min'], '{:.4f}')} | {f(v['dN_cycle'], '{:.4f}')} | {e(v['T_rh_over_T_EW'])} |")
    table("DN", L)
bg = P4.get("bgv", {})
if bg:
    L = ["| $E_B$ [GeV] | $H_{\\rm avg}=\\Delta N/\\Delta t$ [Planck] | คาบ $\\Delta t_{\\rm cyc}$ [Gyr] | $\\Delta\\lambda_{\\rm cyc}$ [Planck] | $\\lambda_{\\rm past}$ ($\\Delta N$ จริง) [s] | $\\lambda_{\\rm past}$ ($\\Delta N_{\\min}$) [s] | proper time อดีต | geodesically complete? |",
         "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for k_, v in bg.items():
        L.append(f"| {k_} | {e(v['H_avg_Planck'])} | {f(v['dt_cycle_Gyr'], '{:.1f}')} | {e(v['dlam_cycle_Planck'])} | {e(v['lambda_past_actual_s'])} | {e(v['lambda_past_at_dNmin_s'])} | ∞ | **ไม่** (BGV) |")
    table("BG", L)
rl = P4.get("relic", {})
if rl:
    L = ["| $E_B$ [GeV] | ln $x_{\\rm CMB}$ (bounce ปัจจุบัน) | ln x ที่ bounce ก่อน | $n_1$ ที่นั่น | r (ไม่มี decay) | e-fold sub-horizon decay | r relic |", "|:---:|:---:|:---:|:---:|:---:|:---:|:---:|"]
    for k_, v in rl.items():
        L.append(f"| {k_} | {f(v['ln_x_cmb_now'], '{:.3f}')} | {f(v['ln_x_at_previous_bounce'], '{:.3f}')} | {f(v['n1_there'], '{:.4f}')} | {e(v['r_upper_bound_no_decay'], 1)} | {f(v['N_subhorizon'], '{:.2f}')} | {e(v['r_relic'], 1)} |")
    table("RL", L)

# ------------------------------------------------------------------ O: scorecard, CV: convergence
sc = P5.get("scorecard", [])
if sc:
    L = ["| หมวด | ปริมาณ | ทำนาย | ข้อมูล 2026 | z | สถานะ | หมายเหตุ |", "|:---|:---|:---:|:---:|:---:|:---:|:---|"]
    for r in sc:
        pr = r["prediction"]
        prs = e(pr) if isinstance(pr, (int, float)) and pr is not None and (abs(pr) > 1e4 or (abs(pr) < 1e-3 and pr != 0)) else f(pr, "{:.4g}")
        L.append(f"| {r['category']} | {r['quantity']} | {prs} | {r['observation']} | {f(r['z'], '{:+.2f}') if r['z'] is not None else '—'} | **{r['status']}** | {r['note']} |")
    table("O", L)
cv = P5.get("convergence", [])
if cv:
    L = ["| การตรวจ | ค่า A | ค่า B | rel. / residual | หมายเหตุ |", "|:---|:---:|:---:|:---:|:---|"]
    for r in cv:
        a_ = r["value_a"]; b_ = r["value_b"]
        L.append(f"| {r['item']} | {a_ if isinstance(a_, str) else e(a_, 6) if a_ is not None else '—'} | {b_ if isinstance(b_, str) else e(b_, 6) if b_ is not None else '—'} | {e(r['rel'], 1)} | {r.get('note', '')} |")
    table("CV", L)


# ------------------------------------------------------------------ values for the text
def values():
    V = {}
    V["tg"] = M8I.get("t_gamma", "")[:22]
    V["p3c"] = ", ".join(x[:12] for x in M8I.get("p3_conditions", []))
    V["EBmax_M8"] = e(M8I.get("E_B_max_M8"))
    vt = P1.get("vertices", {})
    V["v4_kB"] = f(sum(v.get("size_kB", 0) for v in vt.values()) / max(len(vt), 1), "{:.0f}")
    ls = P1.get("lambda_structure", {})
    V["lam_res"] = e(ls.get("fit_residual_50digit"), 1)
    fd = P1.get("fd4") or {}
    V["fd_rel"] = e(fd.get("S4_rel"), 1) if fd else "—"
    V["fd_rel_h"] = e(fd.get("S4_rel_h"), 1) if fd else "—"; V["fd_h"] = e(fd.get("h"), 0) if fd else "—"
    V["fd_nodes"] = str(fd.get("nodes", "—"))
    V["fd_status"] = ("ผ่าน" if fd.get("S4_rel", 1) < 1e-6 else "ไม่ผ่าน") if fd else "ยังไม่เสร็จ"
    tu = P1.get("tuning", {})
    g = lambda b, k_: tu.get(b, {}).get(k_, {}).get("residual")
    V["resY_ibp"] = e(g("Y", "IBP only [Q1,Q2,Q3]"), 1); V["resY_p4"] = e(g("Y", "p4 [Q1,Q2,Q3]"), 1); V["resY_all"] = e(g("Y", "p4+f4+q4(*) [Q1,Q2,Q3]"), 1)
    V["resX_ibp"] = e(g("X", "IBP only [Q1,Q2,Q3]"), 1); V["resX_p4"] = e(g("X", "p4 [Q1,Q2,Q3]"), 1); V["resX_p4f4"] = e(g("X", "p4+f4 [Q1,Q2,Q3]"), 1)
    V["resX_all"] = e(g("X", "p4+f4+q4(*) [Q1,Q2,Q3]"), 1); V["resX_p4_Q1"] = e(g("X", "p4 [Q1]"), 1)
    allres = [v["residual"] for b in tu.values() for k_, v in b.items() if "[Q1,Q2,Q3]" in k_]
    V["res_min_joint"] = e(min(allres), 1) if allres else "—"
    nogo = bool(allres) and min(allres) > 1e-30
    V["S4_verdict"] = "QUARTIC STRONG-COUPLING NO-GO" if nogo else "SURVIVES (quartic poles removable)"
    V["S4_short"] = "ไม่ได้" if nogo else "ได้"
    oo = P1.get("oos", {})
    V["oos_X"] = e(oo.get("X: p4+f4", {}).get("residual"), 1)
    ws = P1.get("window_sensitivity", {})
    V["win_inf"] = e(ws.get("1e6", {}).get("p4+f4(0..3) [Q1,Q2,Q3]"), 1) if ws else "—"
    V["win_05"] = e(ws.get("0.5", {}).get("p4+f4(0..3) [Q1,Q2,Q3]"), 1) if ws else "—"
    ppn = P1.get("principal_parts_norms", {})
    V["ordY_max"] = str(max([pp_order(v, scale=pp_scale("Y")) for v in ppn.get("Y", {}).values()] + [0]))
    V["ordX_max"] = str(max([pp_order(v, scale=pp_scale("X")) for v in ppn.get("X", {}).values()] + [0]))
    V["EBmax4_Y"] = e(ebmax_reg(P1.get("lambda4", {}))); V["EBmax4_n"] = e(ebmax_reg(P1.get("lambda4_nodd", {})))
    l4nn = P1.get("lambda4_nodd", {}).get("EB", {})
    for k_ in ("1e+11", "1e+12", "1e+13", "1e+14", "1e+15", "1e+16"):
        if k_ in l4nn:
            V[f"L4nbr_{k_}"] = e(l4_bounce(l4nn[k_], P1["lambda4_nodd"]["t"])); V[f"dscnn_{k_}"] = e(l4_window(l4nn[k_]))
    l4 = P1.get("lambda4", {}).get("EB", {})
    for k_ in ("1e+11", "1e+12", "1e+13", "1e+14", "1e+15", "1e+16"):
        if k_ in l4:
            V[f"L4far_{k_}"] = e(l4[k_]["min_Lambda4_far"]); V[f"L4t0_{k_}"] = e(l4[k_]["Lambda4_t0"]); V[f"dsc_{k_}"] = e(l4[k_]["delta_sc"])
            V[f"L3_{k_}"] = e(l4[k_].get("min_Lambda3_M8"))
            V[f"L4br_{k_}"] = e(l4_bounce(l4[k_], P1["lambda4"]["t"])); V[f"dscn_{k_}"] = e(l4_window(l4[k_]))
    ty = P1.get("taylor", {})
    for k_, v in ty.get("p", {}).items():
        V[f"tay_{k_}"] = v[:12]
    V["RX_last"] = f(ty.get("R_X_last"), "{:.3f}")
    V["p4a"] = tu.get("X", {}).get("p4 [Q1,Q2,Q3]", {}).get("x", {}).get("('p4', 0)", "—")[:8]
    V["p4b"] = tu.get("X", {}).get("p4+f4 [Q1,Q2,Q3]", {}).get("x", {}).get("('p4', 0)", "—")[:8]
    for k_, v in ty.get("ratios", {}).items():
        V["ratio_" + k_.replace("|", "").replace("/", "_")] = f(v, "{:.3f}")
    fn = P2.get("fnl", {})
    for key, v in fn.items():
        if key != "crosscheck":
            s_, kap = key.split("@kappa=")
            V[f"fnl_{s_}_{kap}"] = f(v["mean"], "{:+.4g}"); V[f"fnlsp_{s_}_{kap}"] = e(v["rel_spread"], 1)
            V[f"fnlmax_{s_}_{kap}"] = f(v["max_abs"], "{:.4g}")
    cc = fn.get("crosscheck", {})
    if cc:
        V["fnl_rad"] = e(abs(cc["Radau"] / cc["DOP853"] - 1), 1); V["fnl_res2"] = e(abs(cc["res2"] / cc["DOP853"] - 1), 1)
    pb = P2.get("perturbativity", {})
    V["pert_max"] = e(max(pb.values())) if pb else "—"
    ma = P2.get("matter", {})
    if ma:
        pot = ma["potentials"]
        V["phi_res"] = f(pot["Phi_residue_times_delta"], "{:+.4f}"); V["psi_res"] = f(pot["Psi_residue_times_delta"], "{:+.4f}")
        V["phipsi_ord"] = e(abs(pot["PhiPsi"]["order_plus"][-1]), 1)
        mm = ma["matter"]
        V["D2min"] = f(mm["m=2,c_X=0"]["rows"]["1e-06"]["Delta_times_delta"], "{:+.2f}") if "m=2,c_X=0" in mm else "—"
        V["D8min"] = f(mm["m=8,c_X=0"]["rows"]["1e-06"]["Delta_times_delta"], "{:+.2f}") if "m=8,c_X=0" in mm else "—"
        V["D2x"] = f(mm["m=2,c_X=-1"]["rows"]["1e-06"]["Delta"], "{:+.3g}") if "m=2,c_X=-1" in mm else "—"
        V["D8x"] = f(mm["m=8,c_X=-1"]["rows"]["1e-06"]["Delta"], "{:+.3g}") if "m=8,c_X=-1" in mm else "—"
    for k_ in EBS:
        s_ = P3[k_]["summary"]
        V[f"dN_{k_}"] = f(s_["dN_cycle_mean"], "{:.6f}"); V[f"dNsp_{k_}"] = e(s_["dN_cycle_spread"], 1); V[f"ncyc_{k_}"] = str(s_["ncyc"])
        V[f"Trh_{k_}"] = e(s_["T_rh_mean_GeV"], 3); V[f"cons_{k_}"] = e(s_["constraint_max"], 1)
        V[f"rad_{k_}"] = e(abs(P3[k_]["radau"]["dN_cycle_mean"] / s_["dN_cycle_mean"] - 1), 1)
        V[f"Nek_{k_}"] = f(s_["N_ek_mean"], "{:.3f}"); V[f"aH_{k_}"] = f(s_["ln_aH_growth_contraction"], "{:.2f}")
        V[f"shear_{k_}"] = f(s_["ln_shear_suppression"], "{:.1f}"); V[f"Nexp_{k_}"] = f(s_["N_expansion_mean"], "{:.3f}")
        V[f"per_{k_}"] = f(s_["dt_cycle_Planck"] * 6.582119569e-25 / (1.220890e19 / math.sqrt(8 * math.pi)) / 3.156e16, "{:.1f}")
        V[f"flu_{k_}"] = e(s_["Omega_fluids_entry_max"], 0); V[f"eid_{k_}"] = e(s_["energy_identity_max"], 1)
        V[f"Phip_{k_}"] = f(s_["Phi_period"], "{:.6f}")
        ph = [r_["Phi_exit"] for r_ in P3[k_]["rows"]]
        dph = [b - a for a, b in zip(ph[:-1], ph[1:])]
        V[f"Phisp_{k_}"] = e(max(dph) - min(dph), 1) if len(dph) > 1 else "—"
    mod = P3.get("module", {})
    V["dlna_mod"] = f(mod.get("dlna"), "{:.4f}")
    for k_, gg in P4.get("budget", {}).items():
        V[f"Om_{k_}"] = e(gg["OmGW_h2"]); V[f"fpk_{k_}"] = e(gg["f_peak_Hz"]); V[f"Drh_{k_}"] = f(gg["D_rh"], "{:.2f}"); V[f"npk_{k_}"] = f(gg["n_peak"], "{:.3f}")
    for k_, a_ in P4.get("regimeA", {}).items():
        V[f"mfail_{k_}"] = str(a_["m_bounce_fails"]); V[f"Rref_{k_}"] = f(a_["R_ref"], "{:.4f}")
        V[f"n50_{k_}"] = e([q for q in a_["rows"] if q["m"] == 50][0]["n_peak"])
        V[f"grow_{k_}"] = f(a_["growth_per_cycle_peak"], "{:.3f}")
    for k_, b_ in P4.get("regimeB", {}).items():
        V[f"Binf_{k_}"] = f(b_["rows"][-1]["I3_ratio"], "{:.12f}")
    for k_, d_ in P4.get("dNmin", {}).items():
        V[f"dNmin_{k_}"] = f(d_["dN_min"], "{:.3f}"); V[f"dNminGW_{k_}"] = f(d_["dN_min_GW"], "{:.3f}"); V[f"dNminT_{k_}"] = f(d_["dN_min_Tolman"], "{:.3f}")
    for k_, b_ in P4.get("bgv", {}).items():
        V[f"lam_{k_}"] = e(b_["lambda_past_actual_s"]); V[f"lammin_{k_}"] = e(b_["lambda_past_at_dNmin_s"]); V[f"Havg_{k_}"] = e(b_["H_avg_Planck"])
    for k_, r_ in P4.get("relic", {}).items():
        V[f"rrel_{k_}"] = e(r_["r_relic"], 1)
    fa = P2.get("fnl_asym", {})
    if fa:
        V["fnl_inf"] = f(fa["fit"]["f_inf"], "{:+.3f}"); V["fnl_inf_dev"] = e(fa["fit"]["max_dev"], 1); V["fnl_rich"] = f(fa["richardson"][-1], "{:+.3f}")
        V["fnl_te_list"] = ", ".join(f"{x:g}" for x in fa["t_e"])
    bk = {}
    for key, v in fn.items():
        if key == "crosscheck":
            continue
        kap = key.split("@kappa=")[1]
        for r in v["rows"].values():
            bk[kap] = max(bk.get(kap, 0.0), abs(r["fNL_boundary"] / r["fNL_total"]))
    V["bnd_k1"] = f(100 * bk.get("1", float("nan")), "{:.2f}"); V["bnd_k3"] = f(100 * bk.get("0.003", float("nan")), "{:.3f}")
    V["p3res_M8"] = e(M8I.get("p3_residual"), 1)
    pn = P1.get("probe_normalisation", {})
    V["probe_norm"] = e(pn.get("max_rel"), 1) if pn else "—"
    dxr = P1.get("dx_residuals", {})
    V["dx_res_max"] = e(max(dxr.values()), 1) if dxr else "—"
    xs_ = [abs(float(v)) for b in tu.values() for k_, rr in b.items() for kk, v in rr.get("x", {}).items() if "'f4', 4" in kk or "'f4', 5" in kk or "'f4', 6" in kk or "'f4', 7" in kk]
    V["f4_wall"] = e(max(xs_), 0) if xs_ else "—"
    # irreducible remainder in the cubic-consistent basis: largest pole order (<= true maximal order) with residual > 1e-20 of the scale
    omax = max([pp_order(v, scale=pp_scale("X")) for v in ppn.get("X", {}).values()] + [0])
    irr = []
    for k_, rr in tu.get("X", {}).items():
        if "[Q1,Q2,Q3]" in k_ and "residual_by_order" in rr:
            irr.append(max([int(si) for si, v in rr["residual_by_order"].items() if v > 1e-20 and int(si) <= omax] + [0]))
    V["irr_min"] = str(min(irr)) if irr else "—"
    inp = P3.get("inputs", {})
    V["f_sigma"] = e(inp.get("f_sigma"), 0); V["N_DE"] = f(inp.get("N_DE"), "{:g}"); V["rhoL"] = e(inp.get("rho_Lambda_GeV4"), 1)
    V["gstar"] = f(inp.get("g_star"), "{:g}"); V["Tm"] = f(mod.get("Tm"), "{:g}"); V["w_ek"] = f(mod.get("w_ek"), "{:.4f}"); V["c_ek"] = f(mod.get("c_ek"), "{:g}")
    sc = P5.get("scorecard", [])
    V["n_pass"] = str(sum(1 for r in sc if r["status"] == "PASS")); V["n_fail"] = str(sum(1 for r in sc if r["status"] == "FALSIFIED"))
    V["n_tension"] = str(sum(1 for r in sc if r["status"] == "TENSION")); V["n_rows"] = str(len(sc))
    return V


VAL = values()
out = ["# M9 tables (auto-generated from results/M9_results.json by M9_report_tables.py)\n"]
for k_, v in T.items():
    out.append(f"## {k_}\n\n{v}")
(HERE / "results" / "M9_tables.md").write_text("\n".join(out))
print(f"wrote results/M9_tables.md ({len(T)} tables)")
tpl = HERE / "M9_report_template.md"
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
    (HERE / "REPORT_OH10_OH7_QUARTIC_AND_CYCLIC.md").write_text(txt)
    print(f"wrote REPORT_OH10_OH7_QUARTIC_AND_CYCLIC.md ({len(txt.splitlines())} lines)")
