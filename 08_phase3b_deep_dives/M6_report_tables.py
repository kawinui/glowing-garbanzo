#!/usr/bin/env python3
"""Render the Markdown tables of REPORT_OH7_MACROSCOPIC_JANUS.md directly from results/M6_results.json
(no number is typed by hand).  Usage: python M6_report_tables.py  ->  results/M6_tables.md"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results" / "M6_results.json").read_text())


def f(x, fmt="{:.3g}"):
    if isinstance(x, str):
        return x
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "—"
    return fmt.format(x)


out = []
P = out.append

# ---------------------------------------------------------------- ensembles
P("### ตาราง E1 — Ensemble (N=40 ต่อกรณี, เดินหน้า + ถอยหลัง)\n")
P("| กรณี | scheme | $M_r$ | อื่น ๆ | Janus ($v_{\\min}$) [CI95] | Janus ($v_{\\max}$) | slope $\\ln v_{\\min}$ fwd / bwd | slope $\\ln v_{\\max}$ fwd / bwd | $f_{\\rm shear}$ ที่ bounce: แรก → สุดท้าย fwd / bwd | แอมพลิจูด $\\ln(v_{\\max}/v_{\\min})$: แรก → fwd / bwd | BGV (div/marg/conv) | $H_{\\rm av}$(past) median [frac<0] | สถานะ | max $\\lvert C\\rvert/(V\\rho_c)$ [n>1e-11] |")
P("|:---|:---:|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---|:---:|")
for key, s in R.get("ensembles", {}).items():
    c = s["config"]
    other = []
    if c["U0"]:
        other.append(f"ekpyrotic c={c['cc']:g}")
    if c["entropy"]:
        other.append(f"ΔS/S={c['entropy']:g}")
    if c["pchi"] and not c["U0"]:
        other.append(f"p_χ={c['pchi']:g}")
    st = ", ".join(f"{k}:{v}" for k, v in s["status_counts"].items())
    bgv = s["BGV_class_counts"]
    P(f"| {c['name']} | {c['scheme']} | {c['Mr']:.0e} | {'; '.join(other)} | {s['janus_count']}/{s['n_complete']} = {f(s['janus_fraction'],'{:.2f}')} "
      f"[{f(s['janus_CI95'][0],'{:.2f}')}, {f(s['janus_CI95'][1],'{:.2f}')}] | {f(s['janus_vmax_fraction'],'{:.2f}')} | "
      f"{f(s['median_slope_lnvmin_fwd'],'{:+.3f}')} / {f(s['median_slope_lnvmin_bwd'],'{:+.3f}')} | "
      f"{f(s['median_slope_lnvmax_fwd'],'{:+.3f}')} / {f(s['median_slope_lnvmax_bwd'],'{:+.3f}')} | "
      f"{f(s['median_fshear_bounce_first'])} → {f(s['median_fshear_bounce_last_fwd'])} / {f(s['median_fshear_bounce_last_bwd'])} | "
      f"{f(s['median_amp_first'],'{:.2f}')} → {f(s['median_amp_last_fwd'],'{:.2f}')} / {f(s['median_amp_last_bwd'],'{:.2f}')} | "
      f"{bgv.get('divergent',0)}/{bgv.get('marginal',0)}/{bgv.get('convergent',0)} | "
      f"{f(s['median_Hav_past_at_last_recollapse'],'{:+.2e}')} [{f(s['frac_Hav_past_negative_at_last_recollapse'],'{:.2f}')}] | {st} | "
      f"{f(s['maxC_max'],'{:.1e}')} [{s['n_maxC_above_1e11']}] |")
P("")

# ---------------------------------------------------------------- past wing (all trajectories with a complete backward run)
P("### ตาราง E1b — ปีกอดีต (ทุกวิถีที่อินทิเกรตถอยหลังครบ nb bounce ไม่ว่าทิศอนาคตจะจบอย่างไร)\n")
P("| กรณี | n (bwd ครบ) | frac slope $\\ln v_{\\min}$(bwd) > 0 | median slope $\\ln v_{\\min}$ / $\\ln v_{\\max}$ (bwd) | BGV ปีกอดีต div/marg/conv | สถานะทิศอนาคต |")
P("|:---|:---:|:---:|:---:|:---:|:---|")
for key, rows in R.get("ensemble_rows", {}).items():
    nb = R["ensembles"][key]["config"]["nb"]
    rr = [r for r in rows if not r.get("failed") and len(r.get("lnvmin_bwd", [])) >= nb and r["status"][1] == "done"]
    if not rr:
        continue
    sl = np.array([r["slope_lnvmin_bwd"] for r in rr], float)
    sm = np.array([r["slope_lnvmax_bwd"] for r in rr], float)
    cls = {"divergent": 0, "marginal": 0, "convergent": 0}
    for r in rr:
        s_, e_ = r["slope_ln_dLam"], r["slope_ln_dLam_err"]
        cls["divergent" if s_ - 2 * e_ > 0 else ("convergent" if s_ + 2 * e_ < 0 else "marginal")] += 1
    fst = {}
    for r in rr:
        fst[r["status"][0]] = fst.get(r["status"][0], 0) + 1
    P(f"| {key} | {len(rr)} | {np.mean(sl > 0):.2f} | {np.nanmedian(sl):+.3f} / {np.nanmedian(sm):+.3f} | {cls['divergent']}/{cls['marginal']}/{cls['convergent']} | "
      + ", ".join(f"{k}:{v}" for k, v in fst.items()) + " |")
P("")

# ---------------------------------------------------------------- threshold
if R.get("threshold"):
    P("### ตาราง E2 — เกณฑ์แอมพลิจูดของ Janus (K-type, Case B)\n")
    P("| $M_r$ | $\\Omega_{\\rm shear}(0)$ | $\\lvert\\beta\\rvert$ เริ่มต้น ≤ | Janus [CI95] | slope $\\ln v_{\\min}$ fwd / bwd | $f_{\\rm shear}$ ที่ bounce แรก → สุดท้าย | median $\\lvert\\beta\\rvert$ (events) | สถานะ |")
    P("|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---|")
    for nm, s in R["threshold"].items():
        c = s["config"]
        P(f"| {c['Mr']:.0e} | {c['om_lo']:.0e} | {c['beta_amp']:.1e} | {s['janus_count']}/{s['n_complete']} = {f(s['janus_fraction'],'{:.2f}')} "
          f"[{f(s['janus_CI95'][0],'{:.2f}')}, {f(s['janus_CI95'][1],'{:.2f}')}] | {f(s['median_slope_lnvmin_fwd'],'{:+.4f}')} / {f(s['median_slope_lnvmin_bwd'],'{:+.4f}')} | "
          f"{f(s['median_fshear_bounce_first'],'{:.2e}')} → {f(s['median_fshear_bounce_last_fwd'],'{:.2e}')} | {f(s['median_abs_beta_events'],'{:.2e}')} | "
          f"{', '.join(f'{k}:{v}' for k, v in s['status_counts'].items())} |")
    P("")

# ---------------------------------------------------------------- floquet
fl = [x for x in R.get("floquet", [])]
P("### ตาราง F — Floquet monodromy ของวัฏจักร isotropic (บล็อกแอนไอโซโทรปี 2×2)\n")
P("| scheme | γ | $M_r$ | $p_\\chi$ | รอบ | tr M | det M | μ/รอบ | ชนิด | $a_{\\max}/a_b$ | $R_b^{-1/2}/\\ell_{\\rm Pl}$ | $T_{\\rm cyc}$ |")
P("|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|")
for x in sorted(fl, key=lambda q: (q["scheme"], q["gamma"], q["pchi"], q["Mr"])):
    if not x.get("ok"):
        P(f"| {x['scheme']} | {x['gamma']} | {x['Mr']:.1e} | {x['pchi']:g} | {x['n_cycles']} | คำนวณไม่ได้ | — | — | {x['error'][:60]} | — | — | — |")
        continue
    unres = x["scheme"] == "K" and x["Mr"] > 1.5e14
    kind = ("unresolved (precision)" if unres else ("hyperbolic" if x['hyperbolic'] else 'elliptic'))
    P(f"| {x['scheme']} | {x['gamma']} | {x['Mr']:.1e} | {x['pchi']:g} | {x['n_cycles']} | {x['trace']:+.6f} | {x['det']:.8f} | {x['mu_per_cycle']:.4f} | "
      f"{kind} | {x['a_max']/x['a_bounce']:.4g} | {x['curv_radius_bounce']:.4f} | {x['T_cyc']:.4g} |")
P("")
prec_path = HERE / "results" / "M6_floquet_precision.json"
if prec_path.exists():
    pr = json.loads(prec_path.read_text())
    P("#### ตาราง F2 — Precision test ของ tr M (K-type, γ = 0.2375)\n")
    P("| $M_r$ | tr (rtol 1e-12, production) | tr (rtol 1e-12, scaled atol) | tr (rtol 1e-13, scaled atol) | max \\|Δtr\\| | power law $2-{\\rm tr}=A M_r^{-1/2}$ | สถานะ |")
    P("|:---:|:---:|:---:|:---:|:---:|:---:|:---|")
    byM = {}
    for o in pr:
        byM.setdefault(o["Mr"], {})[(o["rtol"], o["scaled"])] = o
    A_ = None
    ref = byM.get(1e10, {}).get((1e-13, True))
    if ref and ref["ok"]:
        A_ = (2 - ref["trace"]) * math.sqrt(1e10)
    for M in sorted(byM):
        d = byM[M]
        trs = [d[k]["trace"] for k in ((1e-12, False), (1e-12, True), (1e-13, True)) if k in d and d[k]["ok"]]
        dtr = max(trs) - min(trs) if trs else float("nan")
        pl = A_ / math.sqrt(M) if A_ else float("nan")
        st = "converged" if dtr < 0.3 * pl else ("partly converged" if dtr < 3 * pl else "UNRESOLVED (precision-limited)")
        P(f"| {M:.0e} | " + " | ".join(f"{d[k]['trace']:+.8f}" if k in d and d[k]["ok"] else "—" for k in ((1e-12, False), (1e-12, True), (1e-13, True)))
          + f" | {dtr:.1e} | 2-tr ≈ {pl:.1e} | {st} |")
    P("")
# linear transient amplification from the monodromy matrices
P("#### ตาราง F3 — การขยายชั่วคราวเชิงเส้นสูงสุด $A=\\max_n\\lVert M^n\\rVert$ (K-type, คำนวณจาก M ที่เก็บไว้, เฉพาะ $M_r\\le10^{12}$ ที่ converged)\n")
P("| γ | $M_r$ | θ (rad/รอบ) | $A$ | $A\\cdot\\theta$ |")
P("|:---:|:---:|:---:|:---:|:---:|")
amp_rows = []
for x in sorted([q for q in fl if q.get("ok") and q["scheme"] == "K" and q["pchi"] == 0 and q["Mr"] <= 1.5e12 and abs(q["trace"]) < 2],
                key=lambda q: (q["gamma"], q["Mr"])):
    M = np.array(x["M"]); th = math.acos(x["trace"] / 2)
    Pm = np.eye(2); A = 1.0
    for n in range(1, int(4 * math.pi / th) + 5):
        Pm = Pm @ M; A = max(A, np.linalg.norm(Pm, 2))
    amp_rows.append((x["gamma"], x["Mr"], th, A))
    if abs(math.log10(x["Mr"]) - round(math.log10(x["Mr"]))) < 1e-6:
        P(f"| {x['gamma']} | {x['Mr']:.0e} | {th:.4g} | {A:.4g} | {A*th:.3f} |")
for g in (0.2375, 0.274):
    rr = [r for r in amp_rows if r[0] == g and r[1] >= 1e4]
    if len(rr) >= 3:
        P(f"- γ={g}: fit $A\\propto M_r^{{{np.polyfit(np.log10([r[1] for r in rr]), np.log10([r[3] for r in rr]), 1)[0]:.3f}}}$, "
          f"$\\theta\\propto M_r^{{{np.polyfit(np.log10([r[1] for r in rr]), np.log10([r[2] for r in rr]), 1)[0]:.3f}}}$ ($10^4\\le M_r\\le10^{{12}}$)")
P("")
lin_path = HERE / "results" / "M6_linearity_test.json"
if lin_path.exists():
    lin = json.loads(lin_path.read_text())
    P("#### ตาราง F4 — Linearity test (ทิศเริ่มต้นเดียวกัน, หลายแอมพลิจูด): $f_{\\rm shear}/\\Omega_0$ ที่ bounce 1…6 และ $\\lvert\\beta\\rvert$ ที่ bounce 6\n")
    P("| $M_r$ | $p_\\chi$ | k | $\\Omega_0$ | $f/\\Omega_0$ (bounce 1…6) | $\\lvert\\beta\\rvert_6$ |")
    P("|:---:|:---:|:---:|:---:|:---|:---:|")
    for o in lin:
        if "f_over_Om" not in o or o["pchi"] != 300.0:
            continue
        P(f"| {o['Mr']:.0e} | {o['pchi']:g} | {o['k']} | {o['Om0']:.0e} | " + " ".join(f"{v:.3g}" for v in o["f_over_Om"]) + f" | {o['beta'][-1]:.1e} |")
    on = [o for o in lin if "onset" in o]
    if on:
        oo = on[0]["onset"]
        ks = sorted(oo.keys(), key=float)
        P("")
        for k_ in ks:
            v = oo[k_]
            P(f"- onset ไม่เชิงเส้น (เบี่ยงจากแอมพลิจูดเล็กสุด > 2%, {v['n']} ลำดับ, รวม $p_\\chi$ = 300 และ 0): $M_r$ = {float(k_):.0e}: "
              f"median $\\lvert\\beta_{{\\rm nl}}\\rvert$ = {v['median_beta_at_2pct_deviation']:.2e} (min {v['min']:.2e}, max {v['max']:.2e})")
        e_ = on[0]["exponent"]
        b12 = oo[ks[-1]]["median_beta_at_2pct_deviation"]; m12 = oo[ks[-1]]["min"]; m5 = oo[ks[0]]["min"]
        e2 = math.log10(m12 / m5) / 7
        P(f"- two-point scaling: $\\lvert\\beta_{{\\rm nl}}\\rvert\\propto M_r^{{{e_:.3f}}}$ (median) / $M_r^{{{e2:.3f}}}$ (min) ⇒ extrapolation (ติดป้าย EXTRAPOLATION) ที่ $M_r=10^{{123}}$: "
          f"{b12*10**(e_*111):.1e} … {m12*10**(e2*111):.1e} ≪ ขอบ CMB $4.5\\times10^{{-9}}$")
    P("")
lr_path = HERE / "results" / "M6_linear_longrun.json"
if lr_path.exists():
    lr = json.loads(lr_path.read_text())
    P("#### ตาราง F5 — Long run 30 bounce ที่ $\\Omega_0=10^{-8}$ (K-type)\n")
    P("| $M_r$ | k | ทิศ | สถานะ | bounce ที่ $f_{\\rm shear}>0.5$ ครั้งแรก | max $\\lvert\\beta\\rvert$ | $\\ln f_{\\rm shear}$ (bounce 1…) |")
    P("|:---:|:---:|:---:|:---|:---:|:---:|:---|")
    for o in lr:
        lf = o["ln_fshear"]
        first = next((i + 1 for i, v in enumerate(lf) if v > math.log(0.5)), None)
        P(f"| {o['Mr']:.0e} | {o['k']} | {o['direction']:+d} | {o['status']} | {first if first else '—'} | {max(o['absbeta']):.2g} | "
          + " ".join(f"{v:.1f}" for v in lf[:12]) + (" …" if len(lf) > 12 else "") + " |")
    P("")
# scaling-law fits (isotropic, pure radiation, K-type)
for sc, g in (("K", 0.2375), ("K", 0.274), ("A", 0.2375), ("A", 0.274)):
    pts = [x for x in fl if x.get("ok") and x["scheme"] == sc and x["gamma"] == g and x["pchi"] == 0 and 1e5 <= x["Mr"] <= 1e20]
    if len(pts) < 3:
        continue
    lM = np.log10([x["Mr"] for x in pts])
    fit = lambda arr: float(np.polyfit(lM, np.log10(arr), 1)[0])
    P(f"- Scaling ({sc}-type, γ={g}, $10^5\\le M_r\\le10^{{20}}$, {len(pts)} จุด): "
      f"$a_{{\\max}}/a_b\\propto M_r^{{{fit([x['a_max']/x['a_bounce'] for x in pts]):.4f}}}$, "
      f"$T_{{\\rm cyc}}\\propto M_r^{{{fit([x['T_cyc'] for x in pts]):.4f}}}$, "
      f"$\\Delta\\lambda_{{\\rm cyc}}=\\oint a\\,dt\\propto M_r^{{{fit([x['Lam_cyc'] for x in pts]):.4f}}}$, "
      f"$V_b\\propto M_r^{{{fit([x['V_bounce'] for x in pts]):.4f}}}$; "
      f"$R_b^{{-1/2}}$ = {min(x['curv_radius_bounce'] for x in pts):.4f}–{max(x['curv_radius_bounce'] for x in pts):.4f} $\\ell_{{\\rm Pl}}$; "
      f"max |tr M| = {max(abs(x['trace']) for x in pts):.6f}, max μ = {max(x['mu_per_cycle'] for x in pts):.4f}")
P("")

# ---------------------------------------------------------------- convergence
conv = R.get("convergence", [])
P("### ตาราง X — Convergence & Independent Cross-Check\n")
P("| กรณี | การทดสอบ | n traj | rel. diff ของ $v_{\\min}$ ที่ bounce 1 / 2 / 3 / สุดท้าย (max over traj) | max constraint | ผล |")
P("|:---|:---|:---:|:---:|:---:|:---|")
groups = {}
for c in conv:
    groups.setdefault((c["scheme"] + ":" + c["case"], c["mode"]), []).append(c)
# per-trajectory predictability horizon: first bounce at which a 1e-9 perturbation of V0 exceeds 1e-6
hor = {}
for c in conv:
    if c["mode"] == "horizon":
        r = c.get("rel_diff_vmin", [])
        hor[(c["scheme"] + ":" + c["case"], c["k"])] = next((i + 1 for i, d in enumerate(r) if d > 1e-6), len(r) + 1)
for (case, mode), cs in groups.items():
    rd = [c.get("rel_diff_vmin", []) for c in cs]
    L = max((len(r) for r in rd), default=0)
    cols = []
    for i in (0, 1, 2):
        v = [r[i] for r in rd if len(r) > i]
        cols.append(f(max(v), "{:.1e}") if v else "—")
    last = [r[-1] for r in rd if r]
    cols.append(f(max(last), "{:.1e}") if last else "—")
    mc = max(c["base_maxC"] for c in cs)
    if mode == "horizon":
        hs = [hor[(case, c["k"])] for c in cs]
        verdict = "horizon (bounce แรกที่ diff > 1e-6): " + ", ".join(str(h) if h <= L else f">{L}" for h in hs)
        name = "perturb $V_0$ by $10^{-9}$"
    else:
        okk, tested = True, 0
        for c in cs:
            h = hor.get((case, c["k"]), 99)
            for i, d in enumerate(c.get("rel_diff_vmin", [])):
                if i + 1 < h:
                    tested += 1
                    okk = okk and d < 1e-6
        lab = "Radau (analytic Jacobian, 3 bounces)" if mode == "radau" else "rtol 5e-13 vs 1e-12"
        verdict = ("PASS" if okk else "FAIL") + f" ภายใน predictability horizon ของแต่ละวิถี ({tested} bounce-comparisons, เกณฑ์ 1e-6); {lab}"
        name = "Radau vs DOP853" if mode == "radau" else "2× tolerance"
    P(f"| {case} | {name} | {len(cs)} | {' / '.join(cols)} | {mc:.1e} | {verdict} |")
for key, s in R.get("ensemble_tol2x", {}).items():
    b = R["ensembles"][key]
    inside = b["p16_slope_lnvmin_bwd"] <= s["median_slope_lnvmin_bwd"] <= b["p84_slope_lnvmin_bwd"]
    P(f"| {key} | ensemble 2× tolerance (N={s['n_complete']}) | {s['n_complete']} | Janus {f(b['janus_fraction'],'{:.3f}')} → {f(s['janus_fraction'],'{:.3f}')}; "
      f"median slope bwd {f(b['median_slope_lnvmin_bwd'],'{:+.3f}')} → {f(s['median_slope_lnvmin_bwd'],'{:+.3f}')} (16–84% ของ rtol 1e-12: {f(b['p16_slope_lnvmin_bwd'],'{:+.2f}')}…{f(b['p84_slope_lnvmin_bwd'],'{:+.2f}')}) | {f(s['maxC_max'],'{:.1e}')} | "
      f"{'PASS' if abs(b['janus_fraction']-s['janus_fraction']) <= 0.15 and inside else 'CHECK'} (สถิติ ensemble เสถียร; วิถีเดี่ยวเกิน horizon จึงต่างกันได้) |")
P("")
P("#### ตาราง X2 — Hamiltonian constraint $\\max_t\\lvert C\\rvert/(V\\rho_c)$ ตลอดทุกวิถี (หลังนโยบาย rerun rtol 1e-13 อัตโนมัติ)\n")
P("| scheme | n วิถี (คู่ fwd+bwd) | n ที่ > 1e-11 | max | median ของ max ต่อ ensemble | จำนวน rerun |")
P("|:---:|:---:|:---:|:---:|:---:|:---:|")
for sc in ("K", "A"):
    ens = [v for k, v in R.get("ensembles", {}).items() if k.startswith(sc + ":")]
    if not ens:
        continue
    ntot = sum(v["n_total"] - v["n_failed_ic"] for v in ens)
    nov = sum(v["n_maxC_above_1e11"] for v in ens)
    mx = max(v["maxC_max"] for v in ens)
    md = float(np.median([v["maxC_median"] for v in ens]))
    nr = sum(v["n_reruns"] for v in ens)
    P(f"| {sc} | {ntot} | {nov} ({100*nov/ntot:.1f}%) | {mx:.1e} | {md:.1e} | {nr} |")
thr = R.get("threshold", {})
if thr:
    ntot = sum(v["n_total"] - v["n_failed_ic"] for v in thr.values()); nov = sum(v["n_maxC_above_1e11"] for v in thr.values())
    P(f"| K (threshold scan) | {ntot} | {nov} ({100*nov/ntot:.1f}%) | {max(v['maxC_max'] for v in thr.values()):.1e} | "
      f"{float(np.median([v['maxC_median'] for v in thr.values()])):.1e} | {sum(v['n_reruns'] for v in thr.values())} |")
P("")
cc = R.get("coordinate_crosscheck")
if cc:
    P(f"| — | $G_{{\\hat0\\hat0}}$ แบบ coordinate basis (Christoffel/Ricci, rational chart) | — | residual = {cc['residual']} | — | {'PASS' if cc['zero'] else 'FAIL'} ({cc['seconds']:.0f} s) |")
P("")

# ---------------------------------------------------------------- scorecard
obs = R.get("observations", {})
P("### ตาราง O — Observational Comparison Scorecard\n")
P("| หมวด | ปริมาณ | คำทำนาย | ค่าสังเกต (2026) | z / อัตราส่วน | สถานะ | หมายเหตุ |")
P("|:---:|:---|:---|:---|:---:|:---|:---|")
for r in obs.get("rows", []):
    P(f"| {r['category']} | {r['quantity']} | {r['prediction']} | {r['observed']} | {r['z']} | **{r['status']}** | {r['note']} |")
P("")
w = obs.get("Omega_K_window", {})
for lab, v in w.items():
    P(f"- Ω_K window ({lab} H0): R_curv ≥ {v['R_curv_min_Gpc']:.1f} Gpc, S ≥ {v['S_min']:.3e}, M_r ≥ 10^{v['log10_Mr_min']:.2f}")
for nm, g in obs.get("shear_growth_per_cycle", {}).items():
    P(f"- d ln(ρ_σ/ρ_r)_bounce / d(cycle) [{nm}, M_r={g['Mr']:.0e}]: median {g['median_dlnR_per_cycle']:+.3f} (16–84%: {g['p16']:+.3f} … {g['p84']:+.3f})")
tr = obs.get("misner_anisotropy_transfer", {})
for k, v in tr.items():
    P(f"- Ω_K = {k}: (σ/H)_0 = {v['sigH0_per_unit_beta']:.3e} × β_canonical ⇒ |β_Misner| < {v['betaM_max']:.2e}")
(HERE / "results" / "M6_tables.md").write_text("\n".join(out) + "\n")
print("\n".join(out))
