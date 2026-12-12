#!/usr/bin/env python3
"""M15 report builder: every number in results/M15_tables.md and REPORT_M15_OH6_LATTICE_CONTINUUM.md is read
from results/M15_results.json (no number is typed by hand).

placeholders in M15_report_template.md
  {{v:KEY~FMT}}   value of results[KEY]; nested access with '/', e.g. {{v:part_2/x_phys~%.4f}}
  {{t:NAME}}      a generated table (the same tables are written to results/M15_tables.md)
  {{x:NAME}}      a generated sentence / paragraph whose wording depends on the results
"""
import json
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.environ.get("M15_RESULTS", os.path.join(HERE, "results", "M15_results.json"))
TPL = os.path.join(HERE, "M15_report_template.md")
OUT_T = os.environ.get("M15_TABLES_OUT", os.path.join(HERE, "results", "M15_tables.md"))
OUT_R = os.environ.get("M15_REPORT_OUT", os.path.join(HERE, "REPORT_M15_OH6_LATTICE_CONTINUUM.md"))
R = json.load(open(RES))
MISSING = []


def get(key, default=None):
    """value at key ('a/b/c' walks into dicts/lists); an absent key is logged in MISSING, a stored null is not"""
    parts = key.split("/")
    if parts[0] not in R:
        MISSING.append(key)
        return default
    v = R[parts[0]]
    for p in parts[1:]:
        if isinstance(v, dict) and p in v:
            v = v[p]
        elif isinstance(v, list):
            try:
                v = v[int(p)]
            except (ValueError, IndexError):
                MISSING.append(key)
                return default
        else:
            if v is not None:
                MISSING.append(key)
            return default
    return default if v is None else v


def f(x, fmt="%.4g"):
    if x is None:
        return "n/a"
    if isinstance(x, bool):
        return "ใช่" if x else "ไม่"
    if isinstance(x, int) and "d" not in fmt and "g" not in fmt and "f" not in fmt and "e" not in fmt:
        return str(x)
    if isinstance(x, (int, float)):
        if isinstance(x, float) and x != x:
            return "n/a"
        try:
            return fmt % x
        except TypeError:
            return str(x)
    if isinstance(x, (list, tuple)):
        return "[" + ", ".join(f(y, fmt) for y in x) + "]"
    if isinstance(x, dict):
        return "; ".join("%s = %s" % (k, f(v, fmt)) for k, v in x.items())
    if isinstance(x, str) and x.strip().lower() == "nan":
        return "n/a"
    return str(x)


def pm(v, e, fmt="%.4f"):
    if v is None:
        return "n/a"
    return "%s ± %s" % (f(v, fmt), f(e, fmt)) if e is not None else f(v, fmt)


def sgn(v, fmt="%.4f"):
    return "n/a" if v is None else ("+" if v >= 0 else "−") + (fmt % abs(v))


def _esc(s):
    return re.sub(r"(?<!\\)\|", r"\\|", s)


def table(head, rows):
    out = ["| " + " | ".join(_esc(h) for h in head) + " |", "|" + "|".join(["---"] * len(head)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(_esc(c) if isinstance(c, str) else _esc(f(c)) for c in r) + " |")
    return "\n".join(out)


def ok_mark(b):
    if b is None:
        return "n/a"
    if isinstance(b, str):
        return {"PASS": "✅ ผ่าน", "FAIL": "❌ ไม่ผ่าน"}.get(b, b)
    return "✅ ผ่าน" if b else "❌ ไม่ผ่าน"


P1 = lambda k, d=None: get("part_1/" + k, d)
P2 = lambda k, d=None: get("part_2/" + k, d)
P3 = lambda k, d=None: get("part_3/" + k, d)
P4 = lambda k, d=None: get("part_4/" + k, d)
P5 = lambda k, d=None: get("part_5/" + k, d)
GROUP_TH = {"3B": "3B (SU(2), x_phys)", "P3x": "P3x (SU(2), x = %s)" % f((get("part_3/x_P3x", []) or [None])[0], "%.2f"),
            "3C": "3C (SU(2)×U(1), x_phys, z_phys)"}


def ens_items(prefix=None):
    e = P3("ens", {}) or {}
    out = []
    for k, r in e.items():
        if prefix and not k.startswith(prefix):
            continue
        out.append((k, r))
    order = {"3B": 0, "P3x": 1, "3C": 2}
    return sorted(out, key=lambda kv: (order.get(kv[0].split("|")[0], 9), float(kv[0].split("|")[1]), int(kv[0].split("|")[2])))


def dyT():
    b = P4("su2u1") or P4("su2") or {}
    return b.get("dy_dT")


# ---------------------------------------------------------------------------------------- tables
SCORE_TH = {
    "SymPy residuals (map, beta fns, counterterms)": "SymPy residual = 0: (a) lattice↔continuum map รวม z, (b) β-function SM 1/2-loop และการหักล้าง ln μ_4D, (c) counterterm 2-loop รวม ln(3β_G/2)",
    "Watson Sigma to 30 digits (3 methods)": "Watson Σ ถึง 30 หลัก (3 วิธีอิสระ)",
    "1A C vs Python < 1e-13": "1A: kernel C เทียบ Python reference < 10⁻¹³",
    "1B Schwinger-Dyson 4/site < 2 sigma": "1B: Schwinger–Dyson = 4/site ภายใน 2σ (SU(2) และ U(1))",
    "1C hot/cold crossover agree; first-order hysteresis": "1C: hot/cold ตรงกันที่ crossover; แยกกันที่ first-order control",
    "1D tau_int / N_eff / blocking / FS validation": "1D: τ_int, N_eff, block ≥ 10τ, FS leave-one-out, τ ของ HB เทียบ HB+OR",
    "Continuum chi2/dof (linear) <= 3": "continuum fit (linear ใน 1/β_G) χ²/dof ≤ 3",
    "Cross-over: FSS exponent ~ 0 at the largest volumes": "crossover: FSS exponent ของ χ̃_max ≈ 0 ที่ปริมาตรใหญ่",
    "Cross-over: B4_min -> 2/3": "crossover: B₄,min → 2/3 (2/3 − B₄,min ∝ V⁻¹)",
    "First-order control x = 0.0675: gamma/nu ~ 3, double peak, B4 < 2/3": "first-order control x = 0.0675: γ/ν ≈ 3, double peak, B₄ < 2/3",
    "T_c^EW vs 159.5 +- 1.5 (z_comb <= 2)": "T_c^EW เทียบ 159.5 ± 1.5 GeV (|z_comb| ≤ 2)",
    "SU(2) vs SU(2)xU(1) not significantly different": "SU(2) เทียบ SU(2)×U(1): ไม่ต่างอย่างมีนัย (≤ 2σ)",
}


def T_score():
    rows = []
    for i, s in enumerate(P5("scorecard", []) or []):
        rows.append(["%d" % (i + 1), SCORE_TH.get(s["item"], s["item"]), ok_mark(s["status"]), s.get("detail") or ""])
    return table(["#", "เกณฑ์", "สถานะ", "รายละเอียด (จาก JSON)"], rows)


def T_proofs():
    rows = []
    for lab, key in (("(a) lattice ↔ continuum map", "proof_lattice_map"), ("(b) β-functions SM + ln μ_4D", "proof_beta"),
                     ("(c) counterterm 2-loop", "proof_counterterms")):
        res = P1(key + "/residuals", {}) or {}
        for k, v in res.items():
            rows.append([lab, "`%s`" % k, "`%s`" % v])
    return table(["ชุด", "เอกลักษณ์ (identity)", "SymPy residual"], rows)


def T_remainders():
    rem = P1("proof_beta/two_loop_order_remainders", {}) or {}
    rows = [["`%s`" % k, "`%s`" % (v if len(str(v)) < 160 else str(v)[:157] + "…")] for k, v in rem.items()]
    return table(["quantity", "ส่วนเหลืออันดับ 2-loop (คาดว่าไม่หักล้างที่อันดับที่ตัด)"], rows) if rows else "n/a"


def T_watson():
    w = P1("watson", {}) or {}
    rows = [["Γ-function (Watson W_s; Σ = 2πW_s/3)", w.get("Sigma_gamma"), "—"],
            ["Brillouin zone → 1D (K(m) ผ่าน AGM)", w.get("Sigma_BZ"), f(w.get("diff_BZ"), "%.1e")],
            ["Bessel ∫e^{−3t/2}I₀(t/2)³ + asymptotic tail", w.get("Sigma_bessel"), f(w.get("diff_bessel"), "%.1e")],
            ["ค่าตีพิมพ์ (Laine–Rajantie)", w.get("lit"), f(w.get("diff_lit"), "%.1e")],
            ["ค่าใน m15_lattice_map.SIGMA", "—", f(w.get("module_value_diff"), "%.1e")]]
    return table(["วิธี", "Σ", "|Δ| เทียบ Γ-form"], rows)


def T_consts():
    c = P1("constants", {}) or {}
    num = P1("proof_counterterms/numeric", {}) or {}
    rows = [["Σ", f(c.get("SIGMA"), "%.14f"), "Watson (Part 1, 30 หลัก)"],
            ["δ", f(c.get("DELTA"), "%.6f"), "± %s" % f((c.get("const_err") or {}).get("delta"), "%.0e")],
            ["ρ", f(c.get("RHO"), "%.6f"), "± %s" % f((c.get("const_err") or {}).get("rho"), "%.0e")],
            ["κ₁", f(c.get("KAPPA1"), "%.6f"), "± %s" % f((c.get("const_err") or {}).get("kappa1"), "%.0e")],
            ["κ₄", f(c.get("KAPPA4"), "%.6f"), "± %s" % f((c.get("const_err") or {}).get("kappa4"), "%.0e")],
            ["ζ", f(c.get("ZETA"), "%.5f"), "± %s" % f((c.get("const_err") or {}).get("zeta"), "%.0e")],
            ["ζ + Σ²/4 − δ (order parameter)", f(num.get("pdp_combination"), "%.6f"),
             "Laine–Rajantie พิมพ์ %s, DR16 พิมพ์ %s" % (f(num.get("pdp_LR_printed"), "%.5f"), f(num.get("pdp_DR16_printed"), "%.4f"))],
            ["max |C(x,z) exact − printed| (สัมประสิทธิ์)", f(num.get("C_coeff_maxdiff"), "%.1e"),
             "exact: %s; printed: %s" % (f(num.get("C_coeffs_exact"), "%.5f"), f(num.get("C_coeffs_printed"), "%.5f"))]]
    return table(["ค่าคงที่", "ค่า", "หมายเหตุ"], rows)


def T_extval():
    ev = P1("external_validations", {}) or {}
    rows = []
    for k in ("x0.06444", "x0.08970"):
        r = ev.get(k)
        if not r:
            continue
        rows.append(["KLRS 1996 (hep-lat/9510020), x = %s, z = 0" % k[1:], f(r["beta_G"], "%g"),
                     f(r["y_c"], "%.5f"), "%s (deg %d)" % (f(r["y_c_cont"], "%.5f"), r["fit_deg"]),
                     pm(r["literature"][0], r["literature"][1], "%.5f"), f(r["pull"], "%.2f")])
    t1 = table(["แหล่ง", "β_G", "y_c(β_G) จาก map ของเรา", "continuum (fit)", "ค่าตีพิมพ์", "pull"], rows)
    r2 = [[f(r["beta_G"], "%g"), f(r["gamma"], "%g"), f(r["y_ours"], "%.5f"), f(r["y_lit"], "%.5f"), f(r["diff"], "%+.5f")]
          for r in ev.get("KLRS97_z0.3", [])]
    t2 = table(["β_G", "γ (compact U(1))", "y_c (map ของเรา + compact term)", "y_c ตีพิมพ์ (hep-lat/9612006)", "ผลต่าง"], r2)
    return t1 + "\n\nKLRS 1997 (x = 0.06444, z = 0.3, U(1) แบบ compact):\n\n" + t2


def T_t1a():
    rows = []
    for r in (P1("test_1A/rows", []) or []):
        rows.append(["SU(2)×U(1)" if r["u1"] else "SU(2)", r["L"], f(r["maxdiff"], "%.1e"), f(r["rng_equal"]),
                     f(r["dU"], "%.1e"), f(r["dA"], "%.1e"), f(r["dP"], "%.1e"),
                     f(r["moved_U"], "%.3f"), f(r["moved_A"], "%.3f"), f(r["moved_P"], "%.3f")])
    return table(["ทฤษฎี", "L", "max diff (obs + fields)", "RNG state เท่ากัน", "|ΔU|", "|Δα|", "|ΔΦ|",
                  "field เคลื่อน U", "α", "Φ"], rows)


def T_t1b():
    rows = []
    for r in (P1("test_1B/rows", []) or []):
        rows.append(["SU(2)×U(1)" if r["u1"] else "SU(2)", r["L"], f(r["x"], "%.4f"), f(r["z"], "%.4f"), f(r["y"], "%+.3f"),
                     r["n_meas"], f(r["tau_int"], "%.2f"), pm(r["mean"], max(r["err_tau"], r["err_jk"]), "%.5f"),
                     f(r["dev_sigma"], "%+.2f")])
    t = table(["ทฤษฎี", "L", "x", "z", "y", "N_meas", "τ_int", "⟨SD⟩ (เป้า 4)", "pull (σ)"], rows)
    hi = P1("test_1B_hi/rows", []) or []
    if hi:
        r2 = [["SU(2)×U(1)" if r["u1"] else "SU(2)", "HB + %d OR" % r["n_or"] if r["n_or"] else "HB อย่างเดียว",
               "%d × %d" % (r["n_seeds"], r["n_meas_each"]), pm(r["mean"], r["err"], "%.5f"), f(r["dev_sigma"], "%+.2f"),
               "%s (dof %d)" % (f(r["chi2_between_seeds"], "%.2f"), r["n_seeds"] - 1), f(r.get("dev_sigma_scaled"), "%+.2f")] for r in hi]
        t += "\n\nสถิติสูง (seed อิสระ, มีและไม่มี overrelaxation):\n\n" + table(
            ["ทฤษฎี", "update", "seeds × N", "⟨SD⟩", "pull (σ)", "χ² ระหว่าง seed", "pull หลัง scale √(χ²/dof)"], r2)
    return t


def T_inputs():
    reg = P2("registry/inputs", {}) or {}
    names = dict(mH="m_H [GeV]", mW="m_W [GeV]", mZ="m_Z [GeV]", mt="m_t [GeV]", alphas="α_s(m_Z)", GF="G_F [GeV⁻²]")
    rows = []
    for k, lab in names.items():
        r = reg.get(k, {})
        rows.append([lab, f(P2("inputs/" + k), "%.8g"), f(P2("input_err/" + k), "%.4g"), f(r.get("in_registry")),
                     "%d" % r.get("n_name_hits", 0), ", ".join(r.get("name_hits_examples", [])[:2]) or "—",
                     "%d" % len(r.get("value_window_hits", []))])
    return table(["input", "ค่า (spec)", "σ", "อยู่ใน registry v2.1?", "key ชื่อเดียวกัน", "ตัวอย่าง key", "ค่าในช่วงเดียวกัน (บังเอิญ)"], rows)


def T_msbar():
    a, b = P2("msbar_mZ", {}) or {}, P2("msbar_nnlo_Mt", {}) or {}
    keys = [("mu0", "μ₀ [GeV]", "%.4f"), ("g", "g", "%.5f"), ("gp", "g′", "%.5f"), ("gS", "g_s", "%.5f"), ("gY", "g_Y (top)", "%.5f"),
            ("lam", "λ", "%.5f"), ("m", "m [GeV] (m² = 2ν²)", "%.3f")]
    rows = [[lab, f(a.get(k), fmt), f(b.get(k), fmt)] for k, lab, fmt in keys]
    return table(["coupling", "central: KLRS 1-loop @ m_Z", "variant: NNLO (Buttazzo) @ M_t"], rows)


def T_drtable():
    rows = [[f(r["T"], "%.1f"), f(r["x"], "%.5f"), f(r["y"], "%+.5f"), f(r["z"], "%.5f"), f(r["g3sq_over_T"], "%.5f"),
             f(r["mD_over_T"], "%.4f"), f(r["mDp_over_T"], "%.4f"), f(r["h3_over_g3sq"], "%.4f"), f(r["dy_dT"], "%.5f")]
            for r in (P2("table", []) or [])]
    return table(["T [GeV]", "x", "y", "z", "g₃²/T", "m_D/T", "m_D′/T", "h₃/g₃²", "dy/dT [GeV⁻¹]"], rows)


def T_muscan():
    out = []
    for lab, key in (("2-loop running", "mu_scan_2loop"), ("1-loop running (diagnostic)", "mu_scan_1loop")):
        rows = []
        for r in (P2(key, []) or []):
            rows.append([f(r["c_mu"], "%.4f"), f(r["mu_over_T"], "%.4f"), f(r["x"], "%.5f"), f(r["y"], "%+.5f"), f(r["z"], "%.5f"),
                         f(r["g3sq_over_T"], "%.5f"), f(r.get("T_at_y-0.050"), "%.3f"), f(r.get("T_at_y-0.075"), "%.3f"),
                         f(r.get("T_at_y-0.100"), "%.3f")])
        out.append("**%s**\n\n" % lab + table(["c_μ", "μ_4D/T", "x(160)", "y(160)", "z(160)", "g₃²/T(160)",
                                                "T(y = −0.050)", "T(y = −0.075)", "T(y = −0.100)"], rows))
    return "\n\n".join(out)


VAR_TH = {"central (KLRS 1L @ mZ, 2L run, U(1) tree)": "central (KLRS 1-loop @ m_Z, running 2-loop, U(1) tree)",
          "U(1) run + 1L abelian matching": "U(1): running + matching 1-loop แบบ abelian",
          "no U(1) part in f_2m (pure SU(2) inversion)": "ไม่มีส่วน U(1) ใน f_2m (inversion แบบ SU(2) ล้วน)",
          "NNLO MS-bar inputs (Buttazzo)": "NNLO MS-bar inputs (Buttazzo et al.)",
          "KLRS matching at mu0 = M_t": "KLRS matching ที่ μ₀ = M_t", "1-loop running": "running 1-loop"}


def T_variants():
    rows = []
    for k, r in (P2("variants", {}) or {}).items():
        rows.append([VAR_TH.get(k, k), f(r["x"], "%.5f"), f(r["y"], "%+.5f"), f(r["z"], "%.5f"), f(r["g3sq_over_T"], "%.5f"),
                     f(r.get("T_at_y-0.050"), "%.3f"), f(r.get("T_at_y-0.075"), "%.3f"), f(r.get("T_at_y-0.100"), "%.3f")])
    return table(["variant", "x(160)", "y(160)", "z(160)", "g₃²/T", "T(y = −0.050)", "T(y = −0.075)", "T(y = −0.100)"], rows)


def T_inprop():
    rows = []
    for blk in (P2("input_propagation", []) or []):
        for k, v in blk["per_input"].items():
            rows.append([f(blk["y_target"], "%+.3f"), k, f(v["sigma"], "%.4g"), f(v["dT"], "%+.4f")])
        rows.append([f(blk["y_target"], "%+.3f"), "**รวม (quadrature)**", "—", f(blk["total"], "%.4f")])
    return table(["y เป้าหมาย", "input", "σ", "ΔT [GeV] ต่อ 1σ"], rows)


def T_dr16cmp():
    rows = []
    for r in (get("part_2/dr16/rows", []) or []):
        rows.append([f(r["T"], "%g"), f(r["x_M15"], "%.5f"), f(r["x_DR16"], "%.5f"), f(r["y_M15"], "%+.4f"), f(r["y_DR16"], "%+.4f"),
                     f(r["y_diff"], "%+.4f"), f(r["z_M15"], "%.5f"), f(r["z_DR16"], "%.5f"), f(r["g3sq_over_T_M15"], "%.5f"),
                     f(r["g3sq_over_T_DR16"], "%.5f")])
    return table(["T", "x M15", "x DR16", "y M15", "y DR16", "Δy", "z M15", "z DR16", "g₃²/T M15", "g₃²/T DR16"], rows)


def T_hints():
    rows = []
    lab = dict(x="x", z="z", g3sq_over_T="g₃²/T", y="y")
    for k, r in (P2("user_hints", {}) or {}).items():
        rows.append([lab.get(k, k), f(r["value"], "%.5f"), "[%s, %s]" % (f(r["hint"][0], "%g"), f(r["hint"][1], "%g")),
                     "✅ อยู่ในช่วง" if r["inside"] else "❌ อยู่นอกช่วง", f(r["dist_to_range"], "%+.4f"),
                     f(100 * r["rel_dist"], "%.1f") + " %" if r["rel_dist"] == r["rel_dist"] else "n/a",
                     f(r["DR16_digitized"], "%.5f")])
    return table(["ปริมาณ (T = 160 GeV)", "M15", "ช่วงที่ spec แนะนำ", "ผล", "ระยะถึงช่วง", "ระยะสัมพัทธ์", "DR16 (digitized)"], rows)


def T_grid():
    g = P3("grid", {}) or {}
    rows = []
    for k, r in ens_items():
        gname, b_, L = k.split("|")[:3]
        ys = r.get("ys") or []
        rows.append([GROUP_TH.get(gname, gname), b_, L, f(4 * int(L) / float(b_), "%.2f"),
                     "%d" % (r["n_runs"] if r.get("complete") else r.get("n_plan", 0)),
                     ("%s … %s" % (f(min(ys), "%+.4f"), f(max(ys), "%+.4f"))) if ys else "—"])
    t = table(["ชุด", "β_G", "L", "L g₃²", "จำนวนค่า y (run)", "ช่วง y"], rows)
    r2 = []
    for L, v in sorted((g.get("grid_3A") or {}).items(), key=lambda kv: int(kv[0])):
        r2.append([L, f(4 * int(L) / float((P3("bG_3A") or [float("nan")])[0]), "%g"), "กลาง %s, ระยะ %s, %d ค่า" % (f(v[0], "%+.4f"), f(v[1], "%g"), v[2]),
                   ", ".join(v[3]), v[4]])
    b3 = (P3("bG_3A") or [None])[0]
    t += "\n\nfirst-order control (3A, β_G = %s):\n\n" % f(b3, "%g") + table(["L", "L g₃²", "y", "start", "N_meas ต่อ run"], r2)
    t += "\n\nN_meas ต่อ run = %s (3A ตามตาราง), N_therm = %s, update = heatbath + %s overrelaxation ต่อการวัด 1 ครั้ง; ระยะ y: %s; " \
         "ศูนย์กลาง y เลื่อนตาม x_phys ด้วย %s" % (f(g.get("N_meas_per_run")), f(g.get("N_therm")), f(g.get("n_or")), g.get("spacing_rule"),
                                                 f(g.get("x_shift_of_centres"), "%+.4f"))
    return t


def T_ens():
    rows = []
    for k, r in ens_items():
        g, bG, L = k.split("|")[:3]
        if not r.get("complete"):
            rows.append([GROUP_TH.get(g, g), bG, L, "—", "%d/%d run" % (r.get("n_have", 0), r.get("n_plan", 0))] + ["—"] * 9)
            continue
        p, e = r["peaks"], r["peaks_err"]
        loo = r.get("fs_loo") or []
        rows.append([GROUP_TH.get(g, g), bG, L, f(r["Lg2"], "%.2f"), "%d × %d" % (r["n_runs"], r["N_meas_total"] // max(r["n_runs"], 1)),
                     f(r["tau_max"], "%.1f"), f(r["N_eff_total"], "%.0f"), "%d (%s)" % (r["nblk"], f(r.get("block_over_tau_min"), "%.1f")),
                     pm(p["y_chi"], e["y_chi"], "%.5f"), pm(p["chi_max"], e["chi_max"], "%.3f"), f(p["y_slope"], "%.5f"),
                     pm(p["y_chiL"], e["y_chiL"], "%.5f"), pm(p["B4_min"], e["B4_min"], "%.5f"),
                     f(min(x["kish"] for x in loo), "%.0f") if loo else "—"])
    return table(["ชุด", "β_G", "L", "L g₃²", "runs × N_meas", "τ_int max", "N_eff รวม", "blocks (block/τ min)",
                  "y_c (χ̃ peak)", "χ̃_max", "y (slope peak)", "y (χ_L peak)", "B₄,min", "Kish N (LOO, min)"], rows)


def T_runs():
    rows = []
    for k, r in ens_items():
        if not r.get("complete"):
            continue
        g, bG, L = k.split("|")[:3]
        for x in r["runs"]:
            rows.append([g, bG, L, f(x["y"], "%+.6f"), x["start"], x["n"], pm(x["tau"], x["dtau"], "%.1f"), f(x["neff"], "%.0f"),
                         f(x["block_over_tau"], "%.1f"), pm(x["phi2"], x["phi2_err"], "%.5f"), pm(x["chi"], x["chi_err"], "%.3f"),
                         f(x["B4"], "%.5f"), f(x["tau_hop"], "%.1f")])
    return table(["ชุด", "β_G", "L", "y", "start", "N_meas", "τ_int (R̄²)", "N_eff", "block/τ", "⟨φ†φ⟩/g₃²", "χ̃ (direct)", "B₄", "τ_int (hop)"], rows)


def T_a3():
    a = P3("3A", {}) or {}
    rows = []
    for L in sorted([k for k in a if k.isdigit()], key=int):
        r = a[L]
        if not r.get("complete"):
            rows.append([L, "—", "%d/%d run" % (r.get("n_have", 0), r.get("n_plan", 0))] + ["—"] * 7)
            continue
        fs = r.get("fs") or {}
        hy = "; ".join("y = %s: %s σ" % (f(h["y"], "%+.4f"), f(h["split_sigma"], "%.1f")) for h in r["hysteresis"]) or "—"
        rows.append([L, f(r["Lg2"], "%g"), "%d" % len(r["runs"]), "%d" % r["total_tunnellings"], f(r["fs_valid"]), hy,
                     pm(fs.get("peaks", {}).get("y_chi"), fs.get("peaks_err", {}).get("y_chi"), "%.5f") if fs else "—",
                     pm(fs.get("peaks", {}).get("chi_max"), fs.get("peaks_err", {}).get("chi_max"), "%.2f") if fs else "—",
                     f(fs.get("peaks", {}).get("B4_min"), "%.4f") if fs else "—",
                     f((fs.get("hist") or {}).get("dip_ratio"), "%.3f") if fs else "—"])
    t = table(["L", "L g₃²", "runs", "tunnelling รวม", "FS ใช้ได้ (ทุก run tunnel ≥ 2)", "hot/cold split", "y_c (FS)", "χ̃_max (FS)", "B₄,min", "dip/max (histogram)"], rows)
    fss = a.get("fss")
    if fss:
        t += "\n\nFSS ของ χ̃_max (first-order control): γ/ν = %s (χ²/dof = %s/%d) จาก L = %s" % (
            pm(fss["gamma_over_nu"], fss["err"], "%.2f"), f(fss["chi2"], "%.2f"), fss["dof"], fss["Ls"])
    return t


def T_inf():
    rows = []
    for b, r in sorted((P3("inf", {}) or {}).items(), key=lambda kv: float(kv[0])):
        lin = (r["fits"] or {}).get("lin_invV")
        rows.append([f(float(b), "%g"), f(r["L"]), f(r["Lg2"], "%.2f"),
                     ", ".join(pm(y, e, "%.5f") for y, e in zip(r["y_c"], r["y_err"])),
                     pm(r["y_inf"], r["y_inf_err"], "%.5f"),
                     "%s/%d" % (f(lin["chi2"], "%.2f"), lin["dof"]) if lin else "—",
                     pm(r["y_alt"], r["y_alt_err"], "%.5f"), f(r["sigma_L"], "%.5f")])
    return table(["β_G", "L", "L g₃²", "y_c(L)", "y_c(∞): fit c/(Lg₃²)³", "χ²/dof", "ทางเลือก: 2 ปริมาตรใหญ่สุด", "σ_L"], rows)


def T_cont():
    c = P3("cont", {}) or {}
    rows = []
    for lab, k in (("linear, L→∞ primary", "cont_lin_primary"), ("quadratic, L→∞ primary", "cont_quad_primary"),
                   ("linear, L→∞ alternative", "cont_lin_alt_L"), ("quadratic, L→∞ alternative", "cont_quad_alt_L")):
        r = c.get(k)
        if not r:
            continue
        rows.append([lab, pm(r["c"][0], r["err"], "%.5f"), f(r["c"][1], "%+.4f"), f(r["c"][2], "%+.4f") if len(r["c"]) > 2 else "—",
                     "%s/%d" % (f(r["chi2"], "%.2f"), r["dof"]), f(r["chi2_dof"], "%.2f")])
    t = table(["fit y_c(β_G) = y_c^cont + c₁/β_G (+ c₂/β_G²)", "y_c^cont", "c₁", "c₂", "χ²/ndof", "χ²/dof"], rows)
    fv = c.get("fixed_volume") or {}
    r2 = []
    for k, r in fv.items():
        r2.append([f(float(k), "%g"), f(r["beta_G"], "%g"), f(r["y_c"], "%.5f"), pm(r["lin"]["c"][0], r["lin"]["err"], "%.5f"),
                   f(r["lin"]["chi2_dof"], "%.2f"), f(r["chi_max"], "%.3f"), pm(r["chi_lin"]["c"][0], r["chi_lin"]["err"], "%.3f"),
                   f(r["chi_lin"]["chi2_dof"], "%.2f")])
    if r2:
        t += "\n\nที่ปริมาตรกายภาพคงที่ (ไม่ทำ L → ∞): \n\n" + table(
            ["L g₃²", "β_G", "y_c", "y_c^cont (linear)", "χ²/dof", "χ̃_max", "χ̃_max^cont (linear)", "χ²/dof"], r2)
    return t


def T_fss():
    rows = []
    for b, r in sorted((P3("fss", {}) or {}).items(), key=lambda kv: float(kv[0])):
        rows.append([f(float(b), "%g"), f(r["L"]), f(r["Lg2"], "%.2f"),
                     ", ".join(pm(c, e, "%.3f") for c, e in zip(r["chi_max"], r["chi_err"])),
                     pm(r["exponent"], r["exponent_err"], "%.3f"), f(r["local_exponents"], "%.2f"), f(r["B4_min"], "%.5f"),
                     f(r["V_times_B4_deficit"], "%.3f")])
    t = table(["β_G", "L", "L g₃²", "χ̃_max(L)", "exponent (ทุก L)", "exponent เฉพาะที่ (คู่ติดกัน)", "B₄,min(L)", "V g₃⁶ (2/3 − B₄,min)"], rows)
    big = P3("fss_large_volumes", []) or []
    if big:
        t += "\n\nปริมาตรใหญ่ (L g₃² ≥ %s): " % f(P3("criteria/fss_Lg2_min"), "%g") + "; ".join(
            "β_G = %s, L g₃² = %s: exponent = %s" % (f(x["beta_G"], "%g"), f(x["Lg2"], "%.1f"), pm(x["exponent"], x["err"], "%.2f")) for x in big)
    b4 = P3("b4_scaling", []) or []
    if b4:
        t += "\n\n2/3 − B₄,min ∝ V^−p: " + "; ".join("β_G = %s: p = %s" % (f(x["beta_G"], "%g"), f(x["power"], "%.2f")) for x in b4)
    return t


def T_p3x():
    rows = []
    reg = P5("head_to_head", []) or []
    ph3 = [r for r in reg if r["name"].startswith("Phase 3")]
    chi3 = ph3[0]["chi"] if ph3 else []
    xb, bb = (P3("x_P3x") or [None])[0], (P3("bG_P3x") or [None])[0]
    ens = P3("ens", {}) or {}
    Ls = sorted({int(k.split("|")[2]) for k in ens if k.startswith("P3x|")})
    for i, L in enumerate(Ls):
        a = ens.get("P3x|%g|%d" % (bb, L)) or {}
        b = ens.get("3B|%g|%d|x_phys" % (bb, L)) or {}
        rows.append([L, pm(a.get("peaks", {}).get("y_chi"), a.get("peaks_err", {}).get("y_chi"), "%.5f") if a.get("complete") else "—",
                     pm(a.get("peaks", {}).get("chi_max"), a.get("peaks_err", {}).get("chi_max"), "%.3f") if a.get("complete") else "—",
                     pm(b.get("peaks", {}).get("y_chi"), b.get("peaks_err", {}).get("y_chi"), "%.5f") if b.get("complete") else "—",
                     f(chi3[i] if i < len(chi3) else None, "%.1f")])
    t = table(["L (β_G = %s)" % f(bb, "%g"), "M15 y_c (x = %s)" % f(xb, "%.2f"), "M15 χ̃_max (x = %s)" % f(xb, "%.2f"), "M15 y_c (x_phys)",
               "Phase 3 χ_max (registry; normalisation ไม่ได้บันทึก)"], rows)
    fx = (P3("P3x/fss", {}) or {}).get("%.1f" % bb if bb is not None else "")
    if fx:
        t += "\n\nFSS exponent ของ χ̃_max ที่ x = %s, β_G = %s, L = %s: M15 = %s; Phase 3 (direct) = %s, Phase 3 (FS) = %s" % (
            f(xb, "%.2f"), f(bb, "%g"), f(fx["L"]), pm(fx["exponent"], fx["exponent_err"], "%.3f"), f(ph3[0].get("fss") if ph3 else None, "%.3f"),
            f(ph3[0].get("fss_FS") if ph3 else None, "%.3f"))
    d = P4("dydx", {}) or {}
    if d.get("rows"):
        t += "\n\ndy_c/dx (β_G = %s, x_phys เทียบ x = %s): " % (f(bb, "%g"), f(xb, "%.2f")) + "; ".join(
            "L = %d: %s" % (r["L"], pm(r["slope"], r["err"], "%.3f")) for r in d["rows"]) + \
            " → เฉลี่ย %s; cross-check จากวรรณกรรม %s (%s)" % (pm(d["slope"], d["err"], "%.3f"), f(d["literature"]["value"], "%.3f"),
                                                             d["literature"]["source"])
    return t


def T_u1():
    u = P3("u1", {}) or {}
    rows = []
    for r in u.get("rows", []):
        rows.append([f(r["beta_G"], "%g"), r["L"], f(r["Lg2"], "%g"), f(r["y_su2"], "%.5f"), f(r["y_su2u1"], "%.5f"),
                     pm(r["dy"], r["dy_err"], "%.5f"), f(r["chi_su2"], "%.3f"), f(r["chi_su2u1"], "%.3f"),
                     pm(r["chi_ratio"], r["chi_ratio_err"], "%.3f"), f(r["width_su2"], "%.4f"), f(r["width_su2u1"], "%.4f")])
    t = table(["β_G", "L", "L g₃²", "y_c SU(2)", "y_c SU(2)×U(1)", "Δy_c", "χ̃_max SU(2)", "χ̃_max SU(2)×U(1)", "อัตราส่วน χ̃",
               "HWHM_y SU(2)", "HWHM_y SU(2)×U(1)"], rows)
    if u.get("rows"):
        t += "\n\nค่าเฉลี่ยถ่วงน้ำหนัก Δy_c = %s (χ² = %s/%d)" % (pm(u.get("mean_dy"), u.get("mean_dy_err"), "%.5f"),
                                                                f(u.get("chi2_const"), "%.2f"), u.get("dof_const", 0))
        if u.get("per_beta_G"):
            t += "; ต่อ β_G: " + "; ".join("β_G = %s: %s" % (f(b, "%g"), pm(d, e, "%.5f")) for b, d, e in u["per_beta_G"])
        if u.get("cont_lin"):
            c = u["cont_lin"]
            t += "; continuum (linear ใน 1/β_G): Δy_c^cont = %s, χ²/dof = %s" % (pm(c["c"][0], c["err"], "%.5f"), f(c["chi2_dof"], "%.2f"))
    return t


def T_tests():
    t = P3("tests", {}) or {}
    rows = [[f(r["beta_G"], "%g"), r["L"], f(r["y"], "%+.6f"), pm(r["hot"], r["err_hot"], "%.5f"), pm(r["cold"], r["err_cold"], "%.5f"),
             f(r["tau_hot"], "%.1f"), f(r["tau_cold"], "%.1f"), f(r["split_sigma"], "%.2f")] for r in (t.get("1C_crossover") or {}).get("rows", [])]
    out = "**1C crossover (x_phys):**\n\n" + table(["β_G", "L", "y", "⟨R̄²⟩ hot", "⟨R̄²⟩ cold", "τ hot", "τ cold", "|Δ|/σ"], rows)
    r2 = [[r["L"], f(r["y"], "%+.4f"), f(r["hot"], "%.4f"), f(r["cold"], "%.4f"), f(r["split_sigma"], "%.1f"), r["tunnels_hot"], r["tunnels_cold"]]
          for r in (t.get("1C_first_order") or {}).get("rows", [])]
    out += "\n\n**1C first-order control (x = %s, β_G = %s):**\n\n" % (f((P3("x_3A") or [None])[0], "%.4f"), f((P3("bG_3A") or [None])[0], "%g")) + table(
        ["L", "y", "⟨φ†φ⟩/g₃² hot", "⟨φ†φ⟩/g₃² cold", "|Δ|/σ", "tunnelling hot", "tunnelling cold"], r2)
    r3 = [[f(r["beta_G"], "%g"), r["L"], f(r["y"], "%+.6f"), pm(r["tau_HB"], r["dtau_HB"], "%.1f"), pm(r["tau_HBOR"], r["dtau_HBOR"], "%.1f"),
           f(1e6 * r["sec_per_update_HB"], "%.0f"), f(1e6 * r["sec_per_update_HBOR"], "%.0f"), f(r["gain"], "%.2f")] for r in t.get("1D_tau", [])]
    out += "\n\n**1D τ_int: heatbath อย่างเดียว เทียบ heatbath + 4 overrelaxation:**\n\n" + table(
        ["β_G", "L", "y", "τ_int HB", "τ_int HB+OR", "µs/update HB", "µs/update HB+OR", "ต้นทุนต่อ sample อิสระ: HB / HB+OR"], r3)
    fl = P3("fs_loo_summary", {}) or {}
    out += "\n\n**FS leave-one-run-out:** n = %s; |pull| < 2 สำหรับ ⟨φ†φ⟩: %s, สำหรับ χ̃: %s; max |pull|: ⟨φ†φ⟩ %s, χ̃ %s" % (
        f(fl.get("n")), f(100 * fl["frac_phi2_within_2sig"], "%.0f") + " %" if fl.get("frac_phi2_within_2sig") is not None else "n/a",
        f(100 * fl["frac_chi_within_2sig"], "%.0f") + " %" if fl.get("frac_chi_within_2sig") is not None else "n/a",
        f(fl.get("max_abs_pull_phi2"), "%.2f"), f(fl.get("max_abs_pull_chi"), "%.2f"))
    return out


SRC_TH = {"stat_reweight": "(1) สถิติ + reweighting (jackknife ของ continuum fit)", "L_to_inf": "(2) L → ∞ (primary − ทางเลือก)",
          "a_to_0": "(3) a → 0 (linear − quadratic)", "mu_4D": "(4) μ_4D ∈ [πT, 4πT]",
          "SM_inputs_matching": "(5) SM inputs ⊕ matching (NNLO, μ₀ = M_t)", "dim6": "(6) operator มิติ 6, O(g⁶)"}


def T_tc():
    rows = []
    blocks = [b for b in (P4("su2"), P4("su2u1")) if b]
    for k in SRC_TH:
        rows.append([SRC_TH[k]] + [f(b["sources"][k], "%.3f") for b in blocks])
    rows.append(["**รวม (quadrature)**"] + ["**%s**" % f(b["total"], "%.3f") for b in blocks])
    head = ["แหล่ง [GeV]"] + [b["label"] for b in blocks]
    t = table(head, rows)
    r2 = []
    for b in blocks:
        r2.append([b["label"], f(b["y_c"], "%+.5f"), f(b["dy_dT"], "%.5f"), pm(b["T_c"], b["total"], "%.2f"), f(b["z_obs"], "%+.2f"),
                   f(b["z_comb"], "%+.2f"), b["z_class"], f(b["inputs_total"], "%.3f"), f(b["matching_total"], "%.3f"),
                   "%s (%s)" % (f(b["one_loop_running_diag"]["T_c"], "%.2f"), f(b["one_loop_running_diag"]["dT"], "%+.2f"))])
    t += "\n\n" + table(["ทฤษฎี", "y_c^cont", "dy/dT [GeV⁻¹]", "T_c [GeV]", "z_obs", "z_comb", "class", "σ inputs", "σ matching",
                         "running 1-loop (diagnostic)"], r2)
    return t


def T_tcmu():
    blocks = [b for b in (P4("su2"), P4("su2u1")) if b]
    if not blocks:
        return "n/a"
    rows = []
    for i, m in enumerate(blocks[0]["mu_scan"]):
        rows.append([f(m["c_mu"], "%.4f"), f(m["mu_over_T"], "%.3f")] + ["%s (%s)" % (f(b["mu_scan"][i]["T_c"], "%.3f"),
                                                                                    f(b["mu_scan"][i]["dT"], "%+.3f")) for b in blocks])
    return table(["c_μ", "μ_4D/T"] + ["T_c (ΔT) " + b["label"] for b in blocks], rows)


def T_tcbeta():
    tb = P4("tc_beta", {}) or {}
    rows = []
    for r in tb.get("rows", []):
        rows.append([f(r["beta_G"], "%g"), pm(r["y_inf"], r["y_inf_err"], "%.5f"), pm(r["T_su2"], r["T_su2_err"], "%.2f"),
                     f(r.get("dy_u1"), "%+.5f"), pm(r.get("T_su2u1"), r.get("T_su2u1_err"), "%.2f"), f(r["DR16_fit_line"], "%.2f"),
                     f(r.get("diff_vs_DR16_fit_line"), "%+.2f")])
    t = table(["β_G", "y_c(L→∞)", "T_c SU(2)", "Δy_c U(1)", "T_c SU(2)×U(1)", "DR16: เส้น fit T_c(β_G)", "ผลต่าง"], rows)
    pts = tb.get("DR16_points") or []
    fl = tb.get("DR16_fit_line") or {}
    if pts:
        t += "\n\nDR16 (digitized จาก phi22_max_cont.eps): " + "; ".join("β_G = %s: %s GeV" % (f(p["beta_G"], "%.2f"), pm(p["T_c"], p["err"], "%.3f")) for p in pts) + \
            "; เส้น fit T_c = %s %s/β_G GeV; continuum %s" % (f(fl.get("T_at_0"), "%.3f"), sgn(fl.get("slope_per_inv_beta_G"), "%.3f"),
                                                             pm((tb.get("DR16_continuum") or {}).get("T_c"), (tb.get("DR16_continuum") or {}).get("err"), "%.3f"))
    return t


def T_dr16dec():
    d = P4("dr16_decomp")
    if not d:
        return "n/a"
    rows = [["T_c DR16 (continuum fit, Sec. 4)", f(d["T_DR16"], "%.2f")],
            ["y_c DR16 = y_DR16(T_c) (digitized params.eps)", f(d["y_c_DR16"], "%+.5f")],
            ["x DR16 ที่ T_c", f(d["x_DR16"], "%.4f")],
            ["y_c DR16 ย้ายไป x_phys ด้วย dy_c/dx", f(d["y_c_DR16_at_x_phys"], "%+.5f")],
            ["y_c M15 (SU(2)×U(1), continuum)", f(d["y_c_M15"], "%+.5f")],
            ["Δy_c (M15 − DR16) ที่ x เดียวกัน = ส่วน lattice", f(d["dy_lattice"], "%+.5f")],
            ["T จาก DR ของเราที่ y_c ของ DR16", f(d["T_ourDR_of_DR16_yc"], "%.2f")],
            ["ΔT ส่วน lattice = T_M15 − T_ourDR(y_c DR16)", f(d["dT_lattice"], "%+.2f")],
            ["ΔT ส่วน DR = T_ourDR(y_c DR16) − T_DR16", f(d["dT_DR"], "%+.2f")],
            ["ΔT รวม = T_M15 − T_DR16", f(d["dT_total"], "%+.2f")]]
    return table(["ปริมาณ", "ค่า"], rows)


def T_width():
    w = P4("width", {}) or {}
    d = dyT()
    rows = []
    for r in w.get("per_beta_G", []):
        rows.append([f(r["beta_G"], "%g"), r["L"], f(r["Lg2"], "%.2f"), f(r["hwhm_sym"], "%.4f"),
                     f(r["hwhm_sym"] / d if (r["hwhm_sym"] is not None and d) else None, "%.2f"),
                     pm(r["chi_max"], r["chi_err"], "%.3f"), f(r["chi_edge_broken_over_max"], "%.3f")])
    t = table(["β_G", "L (ใหญ่สุด)", "L g₃²", "HWHM_y (ด้าน symmetric)", "HWHM_T [GeV]", "χ̃_max", "χ̃(ขอบ broken)/χ̃_max"], rows)
    t += "\n\nFWHM proxy (2 × HWHM ด้าน symmetric) = %s GeV (spread ระหว่าง β_G %s GeV); g₃²/T ที่ T_c = %s" % (
        f(w.get("fwhm_proxy_T"), "%.2f"), f(w.get("fwhm_proxy_T_spread"), "%.2f"), f(w.get("g3sq_over_T"), "%.4f"))
    s = P4("slope", {}) or {}
    if s:
        t += "\n\nความชันสูงสุด d⟨φ†φ/T²⟩/dT = %s GeV⁻¹; χ̃_max ในหน่วย DR16 (χ̃/(g₃²/T)) = %s" % (
            f(s.get("max_dphi2_dT_per_GeV"), "%.4f"), f(s.get("chi_DR16_units"), "%.2f"))
    hw = []
    for r in (P5("head_to_head", []) or []):
        if r["name"].startswith("DR16"):
            hw = r.get("hwhm") or []
    if hw:
        t += "\n\nDR16 (digitized χ(T), β_G = 9): " + "; ".join("L/a = %d: T_peak = %s, χ_peak = %s, HWHM ด้าน symmetric = %s GeV, χ(T = %s)/χ_peak = %s" % (
            h["L_over_a"], f(h["T_peak"], "%.2f"), f(h["chi_peak"], "%.2f"), f(h["hwhm_sym_GeV"], "%.2f"), f(h["T_low_end"], "%g"),
            f(h["chi_low_T_end_over_peak"], "%.2f")) for h in hw)
    return t


def T_fp():
    fp = P4("fp", {}) or {}
    rows = [[r["model"], f(r["T_rh"], "%.3e"), f(r["T_rh_over_Tc"], "%.2e")] for r in fp.get("ratio", [])]
    t = table(["แบบจำลอง", "T_rh [GeV] (registry)", "T_rh / T_c^EW"], rows)
    t += "\n\nx_phys / x_c(endpoint) = %s / %s = %s" % (f(fp.get("x_phys"), "%.4f"), f(fp.get("x_endpoint"), "%.4f"), f(fp.get("x_over_endpoint"), "%.2f"))
    return t


def T_h2h():
    rows = []
    for r in (P5("head_to_head", []) or []):
        if r["name"].startswith("Phase 3"):
            rows.append([r["name"], str(r["x"]), "—", "χ_max(L = 12, 16, 20) = %s (normalisation ของ Phase 3)" % f(r["chi"], "%.1f"),
                         "direct %s / FS %s" % (f(r.get("fss"), "%.2f"), f(r.get("fss_FS"), "%.2f")), r.get("note", "")])
        elif r["name"].startswith("DR16"):
            rows.append([r["name"], f(r["x"], "%.4f"), pm(r["T_c"], r["err"], "%.2f"),
                         "χ_peak (หน่วย DR16, β_G = 9): " + ", ".join("L/a %d: %s" % (int(a), f(c, "%.2f")) for a, c in r["chi_vol"]),
                         "—", "T_c(β_G): " + ", ".join("%s → %s" % (f(b, "%.1f"), f(t, "%.2f")) for b, t, e in r["T_c_beta"])])
        else:
            rows.append([r["name"], f(r["x"], "%.4f"), pm(r["T_c"], r["err"], "%.2f"), "y_c^cont = %s" % f(r["y_c"], "%+.5f"),
                         "—", "z_comb = %s (%s)" % (f(r["z_comb"], "%+.2f"), r["z_class"])])
    return table(["ผล", "x", "T_c [GeV]", "χ / y_c", "FSS exponent", "หมายเหตุ"], rows)


def T_crit():
    c = get("meta/criteria", {}) or {}
    lab = dict(neff_min_per_ensemble="N_eff รวมต่อ (β_G, L) ขั้นต่ำ", block_over_tau_min="block ≥ k·τ_int: k",
               loo_frac_within_2sigma_min="สัดส่วน FS-LOO ที่ |pull| < 2 ขั้นต่ำ", c1_crossover_max_sigma="1C crossover: |Δ|/σ สูงสุด",
               c1_first_order_min_sigma="1C first-order: split ขั้นต่ำ (σ)", fss_Lg2_min="FSS: ใช้ L g₃² ≥",
               fss_tolerance="FSS: |exponent| < 2σ + tol, tol", b4_power_min="B₄: p ขั้นต่ำ (2/3 − B₄ ∝ V^−p)",
               fo_gamma_nu_min="first-order: γ/ν ขั้นต่ำ", fo_dip_max="first-order: dip/max สูงสุด",
               fo_B4_deficit_min="first-order: 2/3 − B₄,min ขั้นต่ำ")
    return table(["เกณฑ์ (กำหนดในโค้ดก่อนวิเคราะห์ข้อมูล production)", "ค่า"], [[lab.get(k, k), f(v, "%g")] for k, v in c.items()])


def T_dev():
    return table(["ไฟล์", "การเปลี่ยนแปลง", "ผลต่อตัวเลข"], [[d["file"], d["change"], d["effect"]] for d in (get("meta/deviations", []) or [])])


def T_refs():
    rows = []
    for k, r in (get("meta/references", {}) or {}).items():
        au = r["authors"]
        au_s = ", ".join(au[:4]) + (" et al." if len(au) > 4 else "")
        rows.append(["arXiv:" + k, au_s, r["title"], r.get("journal_ref") or "—", r.get("doi") or "—"])
    return table(["arXiv", "ผู้แต่ง", "ชื่อเรื่อง", "วารสาร", "DOI"], rows)


def T_prov():
    m = get("meta", {}) or {}
    rows = [["inputs/" + k, "`%s`" % v] for k, v in (m.get("inputs_sha256") or {}).items()]
    rows += [[k, "`%s`" % v] for k, v in (m.get("sources_sha256") or {}).items()]
    rows.append(["results/preregistration_M15.json", "`%s`" % m.get("preregistration_sha256")])
    return table(["ไฟล์", "sha256"], rows)


TABLES = dict(grid=T_grid, score=T_score, proofs=T_proofs, remainders=T_remainders, watson=T_watson, consts=T_consts, extval=T_extval, t1a=T_t1a,
              t1b=T_t1b, inputs=T_inputs, msbar=T_msbar, drtable=T_drtable, muscan=T_muscan, variants=T_variants, inprop=T_inprop,
              dr16cmp=T_dr16cmp, hints=T_hints, ens=T_ens, a3=T_a3, inf=T_inf, cont=T_cont, fss=T_fss, p3x=T_p3x, u1=T_u1,
              tests=T_tests, tc=T_tc, tcmu=T_tcmu, tcbeta=T_tcbeta, dr16dec=T_dr16dec, width=T_width, fp=T_fp, h2h=T_h2h, crit=T_crit, dev=T_dev,
              refs=T_refs, prov=T_prov, runs=T_runs)
TITLES = dict(grid="กริด production (pre-registered)", score="OH-6 scorecard", proofs="SymPy residuals", remainders="ส่วนเหลืออันดับ 2-loop (บันทึกแยก)", watson="Watson Σ",
              consts="ค่าคงที่ lattice ของ counterterm", extval="External validation ของ map + counterterm", t1a="Test 1A",
              t1b="Test 1B (Schwinger–Dyson)", inputs="SM inputs และ registry", msbar="MS-bar couplings", drtable="ตาราง DR T ∈ [130, 190] GeV",
              muscan="μ_4D scan", variants="DR variants", inprop="การแพร่ของความไม่แน่นอนของ inputs", dr16cmp="DR เทียบ DR16 (digitized)",
              hints="ตรวจค่าที่ spec แนะนำ", ens="Convergence table ต่อ (β_G, L)", a3="3A first-order control", inf="L → ∞",
              cont="Continuum limit", fss="FSS และ B₄", p3x="Phase 3 cross-check", u1="3C U(1)_Y shift",
              tests="Tests 1C, 1D, FS validation", tc="T_c^EW: budget 6 แหล่ง", tcmu="T_c ตาม μ_4D", tcbeta="T_c(β_G) เทียบ DR16", dr16dec="แยกส่วนต่าง T_c เทียบ DR16: lattice เทียบ DR",
              width="ความกว้างและความชันของ crossover", fp="FP-1/FP-2", h2h="Head-to-head", crit="เกณฑ์ตัดสินที่ไม่ได้ระบุใน pre-registration",
              dev="การเปลี่ยนแปลงหลัง pre-registration", refs="เอกสารอ้างอิง (ตรวจจาก arXiv)", prov="Provenance (sha256)",
              runs="Convergence table ต่อ run")


# ---------------------------------------------------------------------------------------- sentences
def texts():
    X = {}
    v = P5("verdict", "n/a")
    X["verdict"] = "**%s**" % v
    fl = P5("flags", []) or []
    X["flags"] = ("**Flags:** " + "; ".join(fl)) if fl else "**Flags:** ไม่มี (ไม่มีเงื่อนไข TENSION / SYSTEMATIC LIMIT ใดถูกกระตุ้น)"
    # q1
    xp, x16 = P2("x_phys"), None
    for r in (get("part_2/dr16/rows", []) or []):
        if r["T"] == 160:
            x16 = r["x_DR16"]
    x_lo = (P3("x_P3x") or [None])[0]
    var = P2("variants", {}) or {}
    xn = (var.get("NNLO MS-bar inputs (Buttazzo)") or {}).get("x")
    xm = (var.get("KLRS matching at mu0 = M_t") or {}).get("x")
    fp = P4("fp", {}) or {}
    hint = (P2("user_hints", {}) or {}).get("x", {})
    X["q1"] = ("x_phys(T = 160 GeV) = **%s** (KLRS 1-loop matching ที่ m_Z, running 2-loop, μ_4D = 2πTe^{−γ_E}); variants: NNLO %s, μ₀ = M_t %s; "
               "DR16 (digitized) %s. เทียบค่า LO ของ Phase 3 (%s): ต่าง %s; เทียบ endpoint x_c ≈ %s: x_phys/x_c = %s → อยู่ลึกในบริเวณที่ไม่มี "
               "transition (crossover). ค่าที่ spec แนะนำ x ≈ %s–%s %s (ระยะ %s)") % (
        f(xp, "%.4f"), f(xn, "%.4f"), f(xm, "%.4f"), f(x16, "%.4f"), f(x_lo, "%.2f"), sgn(xp - x_lo if (xp is not None and x_lo is not None) else None, "%.4f"),
        f(fp.get("x_endpoint"), "%.4f"), f(fp.get("x_over_endpoint"), "%.2f"), f((hint.get("hint") or [None])[0], "%g"),
        f((hint.get("hint") or [None, None])[1], "%g"), "อยู่ในช่วง" if hint.get("inside") else "**ไม่ได้รับการสนับสนุน** จาก DR ของเราหรือของ DR16",
        sgn(hint.get("dist_to_range"), "%.4f"))
    # q2
    c = P3("cont", {}) or {}
    if "y_cont" in c:
        big = P3("fss_large_volumes", []) or []
        b4 = P3("b4_scaling", []) or []
        fo = (P3("3A", {}) or {}).get("fss") or {}
        X["q2"] = ("y_c^cont(z = 0) = **%s** (stat) ± %s (a → 0) ± %s (L → ∞); χ²/dof: linear **%s**, quadratic **%s**. "
                   "FSS exponent ของ χ̃_max ที่ L g₃² ≥ %s: %s (%s); 2/3 − B₄,min ∝ V^−p: %s (%s); first-order control x = %s: γ/ν = %s (%s). %s") % (
            pm(c["y_cont"], c["y_cont_stat"], "%.5f"), f(c["sigma_a"], "%.5f"), f(c["sigma_Linf"], "%.5f"), f(c["chi2dof_lin"], "%.2f"),
            f(c["chi2dof_quad"], "%.2f"), f(P3("criteria/fss_Lg2_min"), "%g"),
            "; ".join("β_G = %s: %s" % (f(x["beta_G"], "%g"), pm(x["exponent"], x["err"], "%.2f")) for x in big) or "n/a",
            ok_mark(P3("fss_ok")), "; ".join("β_G = %s: p = %s" % (f(x["beta_G"], "%g"), f(x["power"], "%.2f")) for x in b4) or "n/a",
            ok_mark(P3("b4_ok")), f((P3("x_3A") or [None])[0], "%.4f"), pm(fo.get("gamma_over_nu"), fo.get("err"), "%.2f"), ok_mark(P3("fo_ok")),
            "**สรุป: continuum transition เป็น crossover**" if (P3("fss_ok") and P3("b4_ok")) else
            "**สรุป: ข้อมูลไม่พอจะยืนยัน crossover ตามเกณฑ์ที่กำหนด (ดู scorecard)**")
    else:
        X["q2"] = "continuum limit ยังไม่มีข้อมูลครบ"
    # q3
    u = P3("u1", {}) or {}
    s2, s3, vs = P4("su2"), P4("su2u1"), P4("su2_vs_su2u1")
    if s3:
        X["q3"] = ("Δy_c(U(1)) = y_c(SU(2)×U(1)) − y_c(SU(2)) = **%s** (continuum, stat) ± %s (a → 0) ± %s (L → ∞); ค่าเฉลี่ยทุก (β_G, L) %s; "
                   "χ̃_max ratio %s; T_c(SU(2)×U(1)) − T_c(SU(2)) = **%s GeV** (%s σ ของส่วน lattice ของ shift) → %s") % (
            pm(s3["dy_u1_cont"], s3["dy_u1_stat"], "%.5f"), f(s3["dy_u1_a"], "%.5f"), f(s3["dy_u1_L"], "%.5f"),
            pm(u.get("mean_dy"), u.get("mean_dy_err"), "%.5f"), f([r["chi_ratio"] for r in u.get("rows", [])], "%.3f"),
            sgn(vs["dT"], "%.2f"), f(abs(vs["z"]), "%.1f"),
            "ต่างอย่างมีนัย (SYSTEMATIC LIMIT)" if vs["significant"] else "ไม่ต่างอย่างมีนัยที่ 2σ")
    else:
        X["q3"] = "ยังไม่มีผล SU(2)×U(1) ครบ"
    # q4
    if s3:
        T_ = s3
        ratios = fp.get("ratio", [])
        X["q4"] = ("T_c^EW (SU(2)×U(1)) = **%s GeV** (budget 6 แหล่ง); SU(2) อย่างเดียว %s GeV; เทียบ %s ± %s GeV: z_obs = %s, z_comb = **%s** → **%s**. "
                   "FP-1/FP-2: T_rh/T_c^EW = %s ≫ 1 → จักรวาลผ่าน EW crossover หลัง reheating ในสมดุลความร้อน: ไม่มี first-order EW phase transition "
                   "(จึงไม่มีคลื่นความโน้มถ่วงจาก EWPT), ไม่มี branch memory / supercooling, และ EWBG แบบ SM ล้วนล้มเหลว (ไม่มีการออกนอกสมดุล)") % (
            pm(T_["T_c"], T_["total"], "%.2f"), pm(s2["T_c"], s2["total"], "%.2f") if s2 else "n/a", f(P2("registry/T_EW/val"), "%.1f"),
            f(P2("registry/T_EW/err"), "%.1f"), f(T_["z_obs"], "%+.2f"), f(T_["z_comb"], "%+.2f"), T_["z_class"],
            ", ".join("%s: %s" % (r["model"].split(" ")[0], f(r["T_rh_over_Tc"], "%.1e")) for r in ratios))
    else:
        X["q4"] = "ยังไม่มีผล T_c^EW ครบ"
    # limitations
    lim = []
    lim.append("- **นิยาม T_c:** ใช้ตำแหน่ง peak ของ χ̃ ของ ⟨φ†φ⟩ (เหมือน DR16) ซึ่งเป็น pseudo-critical temperature ของ crossover — ไม่ใช่จุดวิกฤตที่นิยามได้เฉพาะตัว; "
               "observable อื่น (ความชัน, χ_L) ให้ y ต่างกันเล็กน้อย (ตาราง convergence)")
    lim.append("- **DR:** matching 1-loop (KLRS 1996) + running 2-loop; operator มิติ 6 ประเมินจาก δy = %s (ประมาณการ, ไม่ได้คำนวณจาก lattice)" % f(
        (P4("su2u1") or P4("su2") or {}).get("dim6_dy"), "%g"))
    if P4("width/fwhm_proxy_T") is not None:
        q = P5("dr16_quoted", {}) or {}
        lim.append("- **ความกว้าง:** ด้าน broken ของ χ̃(T) เป็น plateau (χ̃(ขอบ broken)/χ̃_max = %s) จึงไม่มี FWHM แบบปกติ; รายงาน 2 × HWHM "
                   "ด้าน symmetric แทน — DR16 ใช้คำว่า width ~%s GeV / cross-over region %s–%s GeV จากการที่ thermodynamics เบี่ยงจากพฤติกรรม "
                   "hot/cold ซึ่งเป็นนิยามต่างกัน" % (f([r["chi_edge_broken_over_max"] for r in P4("width/per_beta_G", [])], "%.2f"),
                                                    f(q.get("width_GeV"), "%g"), f(q.get("region_lo_GeV"), "%g"), f(q.get("region_hi_GeV"), "%g")))
    lg = sorted({r["Lg2"] for r in (P3("u1", {}) or {}).get("rows", [])})
    lim.append("- **3C (U(1)):** มีเฉพาะ L g₃² = %s (ไม่มี L → ∞ เต็ม); shift ใช้คู่ (β_G, L) เดียวกันซึ่งหักล้าง finite-volume ส่วนใหญ่ "
               "และ σ_L ของ shift ประเมินจากความต่างระหว่างปริมาตรเล็กสุดกับใหญ่สุด" % f(lg, "%g"))
    lim.append("- **DR16 digitization:** ค่าจากรูป EPS (parse เป็นข้อมูล) มีความละเอียดจำกัด; ใช้เปรียบเทียบเท่านั้น ไม่ได้ใช้คำนวณ T_c")
    lim.append("- **Phase 3:** registry v2.1 ไม่ได้บันทึก β_G และ normalisation ของ χ ของ Phase 3 จึงเทียบได้เฉพาะ FSS exponent และตำแหน่ง/ความแรงเชิงคุณภาพ")
    X["limits"] = "\n".join(lim)
    # run history
    runs_ = []
    lp = os.path.join(os.path.dirname(RES), "M15_log.txt")
    if os.path.exists(lp):
        for ln in open(lp, encoding="utf-8"):
            if ln.startswith("=== M15 run: "):
                runs_.append(ln.strip()[len("=== M15 run: "):])
    X["runlog"] = ("ประวัติการรันใน `results/M15_log.txt` (บันทึกต่อท้าย): " + " → ".join("(%d) %s" % (i + 1, r) for i, r in enumerate(runs_))) if runs_ else ""
    m = get("meta", {}) or {}
    X["meta"] = "git HEAD ขณะรัน `%s`, Python %s, NumPy %s, %s; UTC %s" % (m.get("git_head", "")[:10], m.get("python"), m.get("numpy"),
                                                                         m.get("platform"), m.get("utc"))
    return X


def main():
    X = texts()
    tabs = {k: fn() for k, fn in TABLES.items()}
    os.makedirs(os.path.dirname(OUT_T), exist_ok=True)
    with open(OUT_T, "w") as fh:
        fh.write("# M15 tables (auto-generated from results/M15_results.json by M15_report_tables.py)\n\n")
        for i, (k, t) in enumerate(tabs.items()):
            fh.write("## T%d. %s\n\n%s\n\n" % (i + 1, TITLES[k], t))
    tpl = open(TPL).read()

    def rep(mm):
        kind, body = mm.group(1), mm.group(2)
        if kind == "t":
            return tabs[body]
        if kind == "x":
            return X[body]
        key, _, fmt = body.partition("~")
        return f(get(key), fmt or "%.4g")
    lines_ = []
    for line in tpl.split("\n"):
        if line.startswith("|"):
            lines_.append(re.sub(r"\{\{([vx]):([^}]+)\}\}", lambda mm: _esc(rep(mm)), line))
        else:
            lines_.append(line)
    out = re.sub(r"\{\{([vtx]):([^}]+)\}\}", rep, "\n".join(lines_))
    with open(OUT_R, "w") as fh:
        fh.write(out)
    left = re.findall(r"\{\{[^}]*\}\}", out)
    print("tables -> %s; report -> %s; unresolved placeholders %d; missing keys %d %s" % (
        OUT_T, OUT_R, len(left), len(set(MISSING)), sorted(set(MISSING))[:20]))


if __name__ == "__main__":
    main()
