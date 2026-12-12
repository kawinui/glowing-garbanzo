#!/usr/bin/env python3
"""verify_v2_1_provenance.py -- Module 1 of Working Paper v2.1 (Milestone v2.1 Assembly).

Builds the v2.1 master registry ``v2_1_master_metrics.json`` from read-only sources only:

  * the audited v2.0 registry (inputs/v2_0_snapshot/11_working_paper_v2/v2_master_metrics.json,
    byte-identical to the copies consumed by M13 and M14),
  * the M13 results (12_phase4b_fp2_audit/results/M13_results.json),
  * the M14 results (13_phase4b_oh8_unpolarized_bkl/results/M14_results.json),
  * the Module-0 reconciliation (results/reconcile_m12_m13.json).

No simulation is re-run.  Every registered metric carries a source path, every cross-check is
recomputed from stored values (max rel. diff = max_i |v_i - v_0| / |v_0|, as in v2.0), the
acceptance gates are evaluated, and the script writes

  v2_1_master_metrics.json   registry (metrics, sources, tables, cross-checks, gates, notes)
  PROVENANCE_MANIFEST.md     human-readable provenance (gates, cross-checks, notes, hashes)
  SHA256SUMS.txt             sha256 of every input file and every v2.1 source file

Usage:  python verify_v2_1_provenance.py
"""
from __future__ import annotations

import hashlib
import json
import math
import platform
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SNAP_DIR = HERE / "inputs" / "v2_0_snapshot"
SNAP = SNAP_DIR / "11_working_paper_v2"
P_V20 = SNAP / "v2_master_metrics.json"
P_SNAPSRC = SNAP_DIR / "SNAPSHOT_SOURCE.json"
D13 = ROOT / "12_phase4b_fp2_audit"
D14 = ROOT / "13_phase4b_oh8_unpolarized_bkl"
P_M13 = D13 / "results" / "M13_results.json"
P_M14 = D14 / "results" / "M14_results.json"
P_REC = HERE / "results" / "reconcile_m12_m13.json"
OUT_REG = HERE / "v2_1_master_metrics.json"
OUT_MAN = HERE / "PROVENANCE_MANIFEST.md"
OUT_SUM = HERE / "SHA256SUMS.txt"

V20_SHA = "65dcac48e5d671242d2215ba6d386ad44f349836802cfef8eab9a72515b65562"
M13_SHA = "9185424112c9e2db965eb0073e73e9888e01ed0bc0fdd7c2d1d718eb8f70a99e"
M14_SHA = "299a8db4a0d8125dda7e8b7fca979306ba4b7fbee91d96b66141374e8f5b5c67"

REL = lambda p: Path(p).resolve().relative_to(ROOT).as_posix()


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(p: Path):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


# --------------------------------------------------------------------------------------------
# 0. inputs
# --------------------------------------------------------------------------------------------
V20 = load(P_V20)
R13 = load(P_M13)
R14 = load(P_M14)
REC = load(P_REC)
SNAPSRC = load(P_SNAPSRC)
MV = V20["metrics"]
SV = V20["sources"]
TV = V20["tables"]

# source aliases (resolved in source_modes): "M13:<json path>", "M14:<json path>", "M0:<json path>"
SRC13, SRC14, SRCREC = "M13", "M14", "M0"

# --------------------------------------------------------------------------------------------
# 1. flattening of M13 / M14 / reconcile results into registry keys
# --------------------------------------------------------------------------------------------
KEY_OK = re.compile(r"[^A-Za-z0-9_.+\-]+")
BAD_STR = {"nan", "-nan", "inf", "-inf", "+inf", "none", "null", ""}
# bulk per-run records: summarised by their length (<key>.n), not registered element-wise
BULK = {"evals", "records", "runs", "pixels", "run", "series", "Omg_max_series", "P_h_series",
        "fwhm_series", "tau_series", "cons_at"}


def skey(k: str) -> str:
    s = KEY_OK.sub("_", str(k)).strip("_")
    return s or "_"


def flatten(obj, key: str, path: str, src: str, metrics: dict, sources: dict, stats: dict, depth: int = 0,
            maxd: int | None = None):
    """Register scalar leaves of ``obj`` under ``key``; ``path`` is the JSON path in ``src``.

    Containers deeper than ``maxd`` levels below a top-level result key (per-run diagnostics) are summarised
    by their length ``<key>.n``; they remain available in the hashed source file."""
    def put(k, v, p):
        if k in metrics:
            raise SystemExit(f"key collision while flattening: {k}")
        metrics[k] = v
        sources[k] = f"{src}:{p}"
        stats["registered"] += 1

    if isinstance(obj, bool):
        put(key, obj, path)
    elif isinstance(obj, int):
        put(key, obj, path)
    elif isinstance(obj, float):
        if math.isfinite(obj):
            put(key, obj, path)
        else:
            stats["nonfinite"] += 1
    elif obj is None:
        stats["null"] += 1
    elif isinstance(obj, str):
        if obj.strip().lower() in BAD_STR:
            stats["nan_string"] += 1
            stats["nan_string_paths"].append(path)
        elif len(obj) <= 400:
            put(key, obj, path)
        else:
            stats["long_string"] += 1
    elif isinstance(obj, (dict, list)) and maxd is not None and depth >= maxd:
        put(f"{key}.n", len(obj), f"{path} (len)")
        stats["bulk"] += 1
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if str(k) in BULK and isinstance(v, (list, dict)):
                put(f"{key}.{skey(k)}.n", len(v), f"{path}/{k} (len)")
                stats["bulk"] += 1
                continue
            flatten(v, f"{key}.{skey(k)}", f"{path}/{k}", src, metrics, sources, stats, depth + 1, maxd)
    elif isinstance(obj, list):
        scal = all(isinstance(x, (bool, int, float, str)) or x is None for x in obj)
        if scal and len(obj) <= 12:
            for i, v in enumerate(obj):
                flatten(v, f"{key}.{i}", f"{path}[{i}]", src, metrics, sources, stats, depth + 1, maxd)
        else:
            put(f"{key}.n", len(obj), f"{path} (len)")
            stats["bulk"] += 1
    else:
        stats["other"] += 1


def new_stats():
    return dict(registered=0, nonfinite=0, null=0, nan_string=0, nan_string_paths=[],
                long_string=0, bulk=0, other=0)


METRICS: dict = {}
SOURCES: dict = {}
LAYER: dict = {}

# v2.0 layer: copied verbatim (value and original source path)
for k, v in MV.items():
    METRICS[k] = v
    SOURCES[k] = SV[k]
    LAYER[k] = "v2.0"
N_V20 = len(MV)

ST13, ST14, STREC = new_stats(), new_stats(), new_stats()
m13: dict = {}
s13: dict = {}
for k, v in R13.items():
    flatten(v, "m13." + skey(k), k, SRC13, m13, s13, ST13)
m14: dict = {}
s14: dict = {}
for k, v in R14.items():
    flatten(v, "m14." + skey(k), k, SRC14, m14, s14, ST14, 0, 2)
mrec: dict = {}
srec: dict = {}
for k, v in REC.items():
    if k in ("inputs", "engines"):
        continue
    flatten(v, "rec." + skey(k), k, SRCREC, mrec, srec, STREC)
for blk, lay in ((m13, "M13"), (m14, "M14"), (mrec, "reconcile")):
    for k in blk:
        if k in METRICS:
            raise SystemExit(f"key collision with v2.0 layer: {k}")
    METRICS.update(blk)
for blk in (s13, s14, srec):
    SOURCES.update(blk)
for k in m13:
    LAYER[k] = "M13"
for k in m14:
    LAYER[k] = "M14"
for k in mrec:
    LAYER[k] = "reconcile"


# --------------------------------------------------------------------------------------------
# 2. derived values (formula recorded as the source)
# --------------------------------------------------------------------------------------------
def dput(k, v, formula):
    if k in METRICS:
        raise SystemExit(f"derived key collision: {k}")
    if isinstance(v, float) and not math.isfinite(v):
        raise SystemExit(f"non-finite derived value {k}")
    METRICS[k] = v
    SOURCES[k] = "derived: " + formula
    LAYER[k] = "derived"


g = METRICS.__getitem__
cmp = R14["p2.cmp"]
# v2.0 derived values (kept under the same names as the v2.0 build)
dput("d.robust_pct", g("m12.robust.pass") / g("m12.robust.n"), "m12.robust.pass / m12.robust.n")
dput("d.EB_ratio_M11", g("m12.ratio_EBwindow_M11"), "m12.ratio_EBwindow_M11 (E_B,max(M11) / E_B,max(FP-1))")
dput("d.EB_frac_M11", 1.0 / g("m12.ratio_EBwindow_M11"), "1 / m12.ratio_EBwindow_M11 (FP-1 window as a fraction of M11)")
dput("d.EB_frac_M11_direct", g("m12.EBmax") / g("m12.EBmax_M11"), "m12.EBmax / m12.EBmax_M11")
dput("d.window_ratio_1e15", g("m12.so.Lambda_sc_min_over_HB.1e15") / g("m12.MH_min_over_HB"),
     "m12.so.Lambda_sc_min_over_HB.1e15 / m12.MH_min_over_HB")
# f_NL reconciliation
f12, f13 = g("m12.fnl_equil_inf"), R13["p5.fnl_eq.fp1_M13"]
dput("d.fnl.fp1.diff", f13 - f12, "m13.p5.fnl_eq.fp1_M13 - m12.fnl_equil_inf")
dput("d.fnl.fp1.diff_sigma", (f13 - f12) / g("obs.fnl_eq.err"), "(f_NL(M13) - f_NL(M12)) / obs.fnl_eq.err")
dput("d.fnl.fp1.abs_ratio", abs(f13 / f12), "|f_NL(M13) / f_NL(M12)|")
dput("d.fnl.max_abs_z", max(abs(g("z2.fp1.fnl_eq")), abs(R13["p5.z.fnl_eq.fp1_M13"]), abs(R13["p5.z.fnl_eq.fp2"])),
     "max(|z| FP-1 M12, FP-1 M13, FP-2 M13)")
dput("d.fnl.fp2b.z", (R13["p5.fnl_eq.fp2b"] - g("obs.fnl_eq.val")) / g("obs.fnl_eq.err"),
     "(m13.p5.fnl_eq.fp2b - obs.fnl_eq.val) / obs.fnl_eq.err")
# M13 window / normalisation
dput("d.m13.EB_window_gain_fp2", R13["p5.EBmax_transferred.fp2"] / R13["p5.EBmax_transferred.fp1"],
     "m13.p5.EBmax_transferred.fp2 / m13.p5.EBmax_transferred.fp1 (M12 normalisation)")
dput("d.m13.EB_window_gain_fp2b", R13["p5.EBmax_transferred.fp2b"] / R13["p5.EBmax_transferred.fp1"],
     "m13.p5.EBmax_transferred.fp2b / m13.p5.EBmax_transferred.fp1 (M12 normalisation)")
dput("d.m13.L3sq", R13["p5.norm.L3"] ** 2, "m13.p5.norm.L3^2 (E_B,max scales as Lambda^2)")
dput("d.m13.L3tB_suppression", R13["p5.L3tB_ratio_fp2_fp1"], "m13.p5.L3tB_ratio_fp2_fp1 (Lambda_3(t_B), FP-2 / FP-1)")
dput("d.m13.score_str", f"{R13['p5.score']['PASS']}/{R13['p5.score.total']}", "m13.p5.score.PASS / m13.p5.score.total")
dput("d.m13.criteria_str", f"{R13['p5.criteria_pass']}/{R13['p5.criteria_n']}", "m13.p5.criteria_pass / m13.p5.criteria_n")
ef = R13["p5.edges_fine"]
dput("d.m13.width.fp1_V0_pct", 100 * ef["fp1.V0"]["rel_width"], "100 x m13.p5.edges_fine.fp1.V0.rel_width")
dput("d.m13.width.fp2_mu0_pct", 100 * ef["fp2.mu0"]["rel_width"], "100 x m13.p5.edges_fine.fp2.mu0.rel_width")
dput("d.m13.width.fp2_h0_pct", 100 * ef["fp2.h0"]["rel_width"], "100 x m13.p5.edges_fine.fp2.h0.rel_width")
dput("d.m13.box5_frac", R13["p2.box5.pass"] / R13["p2.box5.total"], "m13.p2.box5.pass / m13.p2.box5.total")
# M14 basin shrink and bounce thresholds
shr = [cmp["c4.GS"]["d_f1"], cmp["c4.GS"]["d_f2"], cmp["c5.GS"]["d_f1"], cmp["c5.GS"]["d_f2"]]
dput("d.m14.gs_shrink_min_abs", min(abs(x) for x in shr), "min |d| over c = 4, 5 and f = 1, 2 (m14.p2.cmp.*.GS.d_f*)")
dput("d.m14.gs_shrink_max_abs", max(abs(x) for x in shr), "max |d| over c = 4, 5 and f = 1, 2 (m14.p2.cmp.*.GS.d_f*)")
dput("d.m14.gs_shrink_least", max(shr), "least negative shift (m14.p2.cmp.*.GS.d_f*)")
dput("d.m14.gs_shrink_most", min(shr), "most negative shift (m14.p2.cmp.*.GS.d_f*)")
cb = R14["p4.crit_bounce"]
dput("d.m14.crit_gap_pol_u1", cb["POL_c5_f0.fp1"]["thr"] - cb["U1_c5_f1.fp1"]["thr"],
     "m14 crit,bounce POL_c5_f0 - U1_c5_f1")
dput("d.m14.onset_minus_crit_u1", R14["p4.onset"]["U1_c5_f1"]["onset"] - cb["U1_c5_f1.fp1"]["thr"],
     "m14 onset(U1_c5_f1) - crit,bounce(U1_c5_f1)")
dput("d.m14.score_str", f"{R14['p5.n_pass']}/{R14['p5.n_criteria']}", "m14.p5.n_pass / m14.p5.n_criteria")
dput("d.m14.ul_frac", R14["p2.ul"]["class_agree"] / R14["p2.ul"]["n"], "m14.p2.ul.class_agree / m14.p2.ul.n")
co = {(r["case"], r["q"]): r for r in R14["p5.conv_orders"]}
dput("d.m14.caseA_order_CM2", co[("A", "CM_2_max")]["order"], "m14.p5.conv_orders case A, CM_2_max")
dput("d.m14.caseA_order_min", min(r["order"] for r in R14["p5.conv_orders"] if r["case"] == "A"), "min case-A order")
dput("d.m14.caseA_order_max", max(r["order"] for r in R14["p5.conv_orders"] if r["case"] == "A"), "max case-A order")
dput("d.m14.caseB_order_min", min(r["order"] for r in R14["p5.conv_orders"] if r["case"] == "B"), "min case-B order")
dput("d.m14.caseB_order_max", max(r["order"] for r in R14["p5.conv_orders"] if r["case"] == "B"), "max case-B order")
sc14 = {i + 1: r for i, r in enumerate(R14["p5.scorecard"])}
beta16 = sc14[16]["value"]
for prof, val in beta16.items():
    dput(f"d.m14.beta.{skey(prof)}", float(val), f"m14.p5.scorecard[16].value[{prof}] (|beta| of the profile)")
dput("d.m14.beta.NONGS", float(re.search(r"NONGS ([0-9.eE+-]+)", sc14[16]["note"]).group(1)),
     "m14.p5.scorecard[16].note (NONGS reference profile)")
dput("d.oh8.status_v2_1",
     "1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL (SP obstruction above Omega_sigma ~ 0.961; 3+1D unpolarized open)",
     "M14 verdict (m14.p5.verdict) mapped onto the OH ledger")
dput("d.oh8.status_v2_0", [r for r in TV["oh_ledger"] if r["oh"] == "OH-8"][0]["status"], "v2.0 oh_ledger OH-8 status")


# --------------------------------------------------------------------------------------------
# 3. tables (v2.0 tables carried over with the v2.1 fixes, plus the new M13 / M14 tables)
# --------------------------------------------------------------------------------------------
TABLES: dict = {}
FIXLOG: list = []

for name in ("head_to_head5", "scorecard_M12", "zscores", "fp1_edges", "scale_ordering",
             "phase3_scorecard", "lattice_oh6", "v1"):
    TABLES[name] = json.loads(json.dumps(TV[name]))

# (a) M11 verdict cell: truncated at 120 characters in v2.0 -> restored from m11.headline
h12 = json.loads(json.dumps(TV["head_to_head_M12"]))
for r in h12:
    if r["item"] == "verdict":
        old = r["M11"]
        full = MV["m11.headline"]
        if not full.startswith(old):
            raise SystemExit("m11.headline does not extend the truncated v2.0 cell")
        r["M11"] = full
        FIXLOG.append(dict(table="head_to_head_M12", row="verdict", col="M11",
                           before=f"{len(old)} characters, unbalanced parenthesis",
                           after=f"{len(full)} characters (m11.headline)"))
TABLES["head_to_head_M12"] = h12

# (b) code identifiers rendered as code spans (`...`) instead of raw underscores
conv12 = json.loads(json.dumps(TV["convergence_M12"]))
for r in conv12:
    for tok in ("centres_hp", "centres"):
        pat = f"({tok})"
        if pat in r["item"]:
            r["item"] = r["item"].replace(pat, f"(`{tok}`)")
            FIXLOG.append(dict(table="convergence_M12", row=r["item"], col="item",
                               before=("identifier typeset as a math subscript" if "_" in tok else "plain word"),
                               after=f"code span (`{tok}`)"))
            break
TABLES["convergence_M12"] = conv12

# (c) M12 criteria: readable labels (the raw key is kept for traceability)
CRIT_LABEL = {
    "zero_reconstruction": "zero reconstruction (closed-form action, forward integration)",
    "ghost_free": "ghost-free (G_S > 0)",
    "gradient_stable": "gradient-stable (F_S > 0)",
    "subluminal_50digit": "subluminal at 50 digits (c_s^2 < 1)",
    "positive_cs2": "positive sound speed (c_s^2 > 0)",
    "no_constraint_pole": "no pole of the constraint determinant",
    "no_clock_fold": "no fold of the cuscuton clock",
    "no_cusp": "no cusp of the cuscuton clock",
    "no_tachyon_at_bounce": "no tachyon at the bounce",
    "S3_S4_regular": "S_3 / S_4 regular at the bounce",
    "covariant_FD": "covariant 50-digit finite-difference check",
    "Ward": "Ward identity of the cubic vertex",
    "EB_window": "E_B window (E_B,max >= 1e15 GeV)",
    "technically_natural": "technically natural (one-loop)",
    "scale_ordering_1e15": "scale ordering H_B < M_H <= Lambda_sc at 1e15 GeV",
    "matter_regular": "minimal matter coupling regular",
    "fNL_planck": "f_NL^equil within Planck (|z| <= 2)",
    "plugin": "20-cycle plug-in (constraint-exact)",
    "basin": "basin of attraction (forward initial data)",
    # M13 additions
    "ghost_gradient_subluminal_50digit": "ghost-free, gradient-stable, subluminal at 50 digits",
    "S3_S4_regular_96": "S_3 / S_4 regular (96-node contour)",
    "covariant_FD_50digit": "covariant 50-digit finite-difference check",
    "EB_window_1e15": "E_B window (E_B,max >= 1e15 GeV)",
    "EB_window_not_narrower_than_FP1": "E_B window not narrower than FP-1 (M12 window)",
    "heavy_mediator_R42": "heavy mediator: dropped-term ratio R_4/2 << 1",
    "heavy_mediator_MHeff2": "heavy mediator: M_H,eff^2 >= 0",
    "heavy_mediator_X3_radiative": "heavy mediator: radiative X^3 << 1",
    "heavy_mediator_chiH": "heavy mediator: chi_H << 1",
    "UV_luminal_ghost_free": "UV completion luminal and ghost-free",
    "plugin_20_cycles": "20-cycle plug-in (constraint-exact)",
}
TABLES["M12_criteria"] = [dict(criterion=CRIT_LABEL[r["name"]], key=r["name"], passed=r["passed"])
                          for r in TV["M12_criteria"]]
FIXLOG.append(dict(table="M12_criteria", row="19 rows", col="name",
                   before="raw keys with underscores replaced by blanks", after="readable labels (raw key kept in the registry)"))
TABLES["M13_criteria"] = [dict(criterion=CRIT_LABEL[n], key=n, passed=bool(ok)) for n, ok in R13["p5.criteria_list"]]


# (d) gate details: never a raw dict / tuple / empty container
def fmt_num(x):
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float):
        return f"{x:.3g}" if (abs(x) >= 1e-3 and abs(x) < 1e5) or x == 0 else f"{x:.2e}"
    return str(x)


def fmt_detail(name: str, d) -> str:
    if isinstance(d, str):
        s = d.strip()
        if s in ("{}", "[]", "()", "set()"):
            return "0 mismatches" if "reproduces" in name else "none"
        if s.startswith("{") and s.endswith("}"):
            try:
                obj = eval(s, {"__builtins__": {}}, {})  # noqa: S307 (literal produced by the v2.0 builder)
            except Exception:
                obj = None
            if isinstance(obj, dict):
                return ", ".join(f"{v} {k}" for k, v in obj.items()) if obj else "none"
        if s.startswith("(") and s.endswith(")") and "'" in s:
            try:
                obj = eval(s, {"__builtins__": {}}, {})  # noqa: S307
            except Exception:
                obj = None
            if isinstance(obj, tuple) and len(obj) == 3 and isinstance(obj[0], float):
                loc = obj[1].replace(",", ", ").replace("=", " = ")
                return f"max |local order| = {obj[0]:.2e} at {loc}, {obj[2].replace('=', ' = ')}"
        try:
            v = float(s)
            return fmt_num(int(v)) if v.is_integer() and abs(v) < 1e9 else fmt_num(v)
        except ValueError:
            return s
    if isinstance(d, dict):
        return ", ".join(f"{fmt_num(v)} {k}" for k, v in d.items()) if d else "none"
    if isinstance(d, (list, tuple)):
        return "; ".join(fmt_num(x) for x in d) if d else "none"
    return fmt_num(d)


gates20 = []
for r in V20["gates"]:
    det = fmt_detail(r["name"], r["detail"])
    name = r["name"].replace("(pass_all,", "(`pass_all`,").replace(" — ", "; ")
    if det != r["detail"]:                    # full strings: the fix log itself is never truncated
        FIXLOG.append(dict(table="gates (v2.0)", row=name, col="detail", before=str(r["detail"]), after=det))
    if "(pass_all," in r["name"]:
        FIXLOG.append(dict(table="gates (v2.0)", row=name, col="name",
                           before="identifier typeset as a math subscript", after="code span `pass_all`"))
    if " — " in r["name"]:
        FIXLOG.append(dict(table="gates (v2.0)", row=name, col="name", before="em dash", after="semicolon"))
    gates20.append(dict(name=name, ok=r["ok"], detail=det))
TABLES["gates_v2_0"] = gates20

# (e) OH ledger v2.1
ohl = json.loads(json.dumps(TV["oh_ledger"]))
for r in ohl:
    if r["oh"] == "OH-7":
        r["phase"] = "Phase 3, M6, M9-M13"
        r["numbers"] += "; FP-2 (M13): identical Regime A rows (m = 7/28)"
    if r["oh"] == "OH-8":
        r["phase"] = "Phase 2 (P2-D1), Phase 3, M14"
        r["status"] = METRICS["d.oh8.status_v2_1"]
        r["evidence"] = "VC, EJ, CA, OL"
        r["numbers"] = (f"GS threshold shift {METRICS['d.m14.gs_shrink_least']:.4f} to {METRICS['d.m14.gs_shrink_most']:.4f}; "
                        f"SP apices {R14['p5.sp_summary']['n_unpol_apex_ultralocal']}/{R14['p5.sp_summary']['n_sp_strong_unpol']} ultralocal; "
                        f"Omega_crit,bounce {cb['U1_c5_f1.fp1']['thr']:.4f} (U1) / {cb['U2_c5_v1.5.fp1']['thr']:.4f} (U2) / "
                        f"{cb['POL_c5_f0.fp1']['thr']:.4f} (pol.); entry bound Omega_sigma < "
                        f"{R14['p4.cmb']['fp1']['Om_s_crit']:.2e} (FP-1) / {R14['p4.cmb']['fp2']['Om_s_crit']:.2e} (FP-2); "
                        f"BIX {R14['p4.bix.summary']['smoothed']}/{R14['p4.bix.summary']['n']} smoothed")
    if r["oh"] == "OH-10":
        r["phase"] = "Phase 2-4 (M8-M13)"
        r["status"] = "FP-1 VERIFIED (first principles); FP-2/FP-2b VERIFIED (heavy-mediator completion, conditional)"
        r["evidence"] = "PT, VC, EJ, CA"
        p2s = R13["p2.s2.16001x241"]
        r["numbers"] = (f"FP-1 c_s^2 in [{MV['m12.s2.8001x121.cs2_min']:.4f}, {MV['m12.s2.8001x121.cs2_max']:.4f}], "
                        f"{MV['m12.criteria_pass']}/{MV['m12.criteria_n']}; FP-2 c_s^2 in [{p2s['cs2_min']:.4f}, {p2s['cs2_max']:.4f}], "
                        f"{R13['p5.criteria_pass']}/{R13['p5.criteria_n']}, {R13['p5.score']['PASS']}/{R13['p5.score.total']}; "
                        f"E_B,max {MV['m12.EBmax']:.3e} / {R13['p5.EBmax_transferred.fp2']:.3e} GeV")
TABLES["oh_ledger"] = ohl

# (f) Master errata and reconciliation ledger
err = json.loads(json.dumps(TV["errata"]))
for r in err:
    r["origin"] = "v2.0"
nrm = REC["normalisation"]
err += [
    dict(item="f_NL^equil of FP-1: M12 vs M13 in-in engines",
         before=f"M12: {f12:.4f} (z = {MV['z2.fp1.fnl_eq']:.3f})",
         after=f"M13 recomputation: {f13:+.4f} (z = {R13['p5.z.fnl_eq.fp1_M13']:.3f}); difference "
               f"{f13 - f12:.3f} = {(f13 - f12) / MV['obs.fnl_eq.err']:.3f} sigma; M12 engine not in the workspace: [OPEN LIMIT]",
         effect="Planck verdict unchanged (both PASS); both values reported with the band "
                f"[{f12:.3f}, {f13:.3f}]; leading hypothesis: initial-state regularisation", origin="v2.1 (M13, Module 0)"),
    dict(item="Lambda_sc normalisation (M13 vs M12 definitions)",
         before=f"M13 definition: E_B,max^(3) / E_B,max^(4) of FP-1 = {R13['p3.sc.fp1.g1.EBmax3']:.4e} / "
                f"{R13['p3.sc.fp1.g1.EBmax4']:.4e} GeV",
         after=f"transfer factors E3 = {nrm['E3']:.4f}, E4 = {nrm['E4']:.4f} reproduce the M12 FP-1 value "
               f"{MV['m12.EBmax']:.4e} GeV exactly; FP-2 {R13['p5.EBmax_transferred.fp2']:.4e} GeV (M12 normalisation)",
         effect=f"window comparisons quoted in one normalisation; FP-2/FP-1 = x{R13['p5.EB_ratio_fp2_fp1']:.3f} "
                f"(|t| <= 2 window) but x{R13['p5.EB_tBonly_ratio_fp2_fp1']:.3f} (t_B-only criterion)", origin="v2.1 (M13)"),
    dict(item="v2.0 head-to-head table: M11 verdict cell",
         before="truncated at 120 characters (unbalanced parenthesis)",
         after="full M11 headline restored from the registry key m11.headline",
         effect="text only; no number changes", origin="v2.1 (typesetting)"),
    dict(item="v2.0 typesetting defects (5)",
         before="'a factor 1.973 of the M11 value'; Figs. 4-7 printed after the References; raw *italics*; "
                "tolerances printed with 1 significant figure; raw identifiers, empty dicts and tuples in table cells",
         after="'a factor 1.973 below the M11 value (0.507 of M11)'; [htbp] floats with FloatBarrier; \\textit; "
               "tolerances with 2 significant figures; code spans and formatted details",
         effect="no change of any number", origin="v2.1 (typesetting)"),
    dict(item="OH-8 ledger status",
         before=METRICS["d.oh8.status_v2_0"],
         after=METRICS["d.oh8.status_v2_1"],
         effect=f"OH-8 is not closed: unpolarized GS basin shifts by {METRICS['d.m14.gs_shrink_least']:.4f} to "
                f"{METRICS['d.m14.gs_shrink_most']:.4f}; spike-punctured obstruction above Omega_sigma ~ "
                f"{cb['U1_c5_f1.fp1']['thr']:.3f}", origin="v2.1 (M14)"),
    dict(item="Phase 3 polarized Gowdy boundaries (M14 benchmark 1B)",
         before=f"suppressed <= {MV['p3.oh8.sup_max']}, trapped >= {MV['p3.oh8.trapped_min']} (Phase 3)",
         after=f"not reproduced: the suppression boundary is window-dependent (Delta tau = 4..20 gives "
               f"{R14['p1.1B.thr']['supp100.T4']:.3f}..{R14['p1.1B.thr']['supp100.T20']:.3f}); no Kasner-trapped run on the grid "
               f"(worst-pixel definition {R14['p1.1B.thr']['KT_worst']:.4f})",
         effect="Phase 3 OH-8 numbers kept as quoted values only; the M14 thresholds define the 1+1D phase diagram",
         origin="v2.1 (M14)"),
    dict(item="M13 Part-1 zero-reconstruction flag",
         before=f"Part 1 audit reported clean = false ({len(R13['p5.part1_audit_name_hit'])} hits)",
         after="all hits are the audit function's own name; final Part-5 audit CLEAN (0 hits, 0 bad imports)",
         effect="none (false positive of the self-audit)", origin="v2.1 (M13)"),
]
TABLES["errata"] = err

# (g) six-way head-to-head: LQC / DHOST Ia / cuscuton / B1+K / FP-1 / FP-2 (FP-2b)
p2s = R13["p2.s2.16001x241"]
fp2b_s2 = R13["p5.fp2b.s2.8001x121"]
FP2COL = {
    "bounce mechanism": "cuscuton + heavy-mediator Phi + portal (closed form)",
    "action": "closed form: heavy-mediator image of FP-1 (P_phiX cross term, 8 constants)",
    "zero-reconstruction": "YES (M13 audit CLEAN)",
    "c_s^2 range": f"[{p2s['cs2_min']:.4f}, {p2s['cs2_max']:.6f}] (FP-2b [{fp2b_s2['cs2_min']:.4f}, {fp2b_s2['cs2_max']:.4f}])",
    "E_B,max [GeV]": f"{R13['p5.EBmax_transferred.fp2']:.3e} (FP-2b {R13['p5.EBmax_transferred.fp2b']:.3e})",
    "S3/S4 at the bounce": f"analytic ({R13['p3.reg.fp2.max_96']:.1e}, 96 nodes)",
    "minimal matter": "REGULAR",
    "f_NL^equil (t_e -> inf)": f"{R13['p5.fnl_eq.fp2']:.4f} (FP-2b {R13['p5.fnl_eq.fp2b']:.4f})",
    "basin / robustness": f"basin {R13['p2.basin.pass_all']}/60 (FP-2b {R13['p5.fp2b.basin20']}/{R13['p5.fp2b.basin_n']}); "
                          f"5D box {R13['p2.box5.pass']}/{R13['p2.box5.total']}",
    "N_eff z (Planck)": f"+{[r for r in R13['p5.scorecard'] if r['quantity'].startswith('N_eff vs Planck')][0]['z']:.2f}",
    "verdict": f"VERIFIED (heavy-mediator completion; {R13['p5.criteria_pass']}/{R13['p5.criteria_n']}, conditional)",
}
h6 = []
for r in TV["head_to_head5"]:
    rr = dict(r)
    rr["FP2"] = FP2COL[r["item"]]
    h6.append(rr)
h6.insert(6, dict(item="UV status", LQC="polymer quantisation", DHOST="no completion specified",
                  cuscuton="no completion specified", B1K="P_XX >= 0 (no completion specified)",
                  FP1="DBI (c_Phi <= 1)",
                  FP2=f"heavy mediator required (eps_X = {R13['p3.hm.fp2.audit']['epsX']:.2f} >= 1)"))
h6.insert(10, dict(item="OH-8 (1+1D unpolarized spikes)", LQC="not mapped", DHOST="not mapped", cuscuton="not mapped",
                   B1K="not mapped", FP1="every GS pixel bounces; entry Omega_sigma < "
                   f"{R14['p4.cmb']['fp1']['Om_s_crit']:.2e}",
                   FP2="every GS pixel bounces; entry Omega_sigma < " f"{R14['p4.cmb']['fp2']['Om_s_crit']:.2e}"))
TABLES["head6"] = h6

# (h) twin FP-1 / FP-2 / FP-2b table (M13 Part 5 head-to-head, M11 column dropped)
TWIN_KEEP = ["min G_S (8001x121)", "min F_S (8001x121)", "c_s^2 range (8001x121)", "c_Phi^2(t_B)",
             "screened m_eff^2(t_B) (bare V_PhiPhi)", "thinnest 1D pass window (refined; relative width of the parameter)",
             "basin (pass / tried)", "E_B,max (M13 definition) [GeV]", "E_B,max (M12 normalisation) [GeV]",
             "Lambda_min/H_B at 1e15 (cubic, quartic; M13 def.)", "M_H,min/H_B",
             "E_B where H_B < M_H <= Lambda_sc closes [GeV] (M13 def.)", "R_4/2 sup (heavy mediator)",
             "one-loop max at 1e15", "f_NL^equil (kappa = 0.003, t_e -> inf)", "tensor I3", "plug-in cycles / stress",
             "M12 / M13 scorecard"]
TABLES["twin_fp"] = [dict(item=r["item"], FP1_M12=r["FP1_M12"], FP1_M13=r["FP1_M13"], FP2=r["FP2"], FP2b=r["FP2b"],
                          note=r["note"]) for r in R13["p5.h2h"] if r["item"] in TWIN_KEEP]
if len(TABLES["twin_fp"]) != len(TWIN_KEEP):
    raise SystemExit("twin_fp: missing rows in m13 p5.h2h")

# (i) M13 tables
TABLES["scorecard_M13"] = json.loads(json.dumps(R13["p5.scorecard"]))
TABLES["convergence_M13"] = json.loads(json.dumps(R13["p5.convergence"]))
hm = []
for m, lab in (("fp1", "FP-1"), ("fp2", "FP-2"), ("fp2b", "FP-2b")):
    a = R13[f"p3.hm.{m}.audit"]
    mm = a["MH"]["M_H,min"]
    lam = a["MH"]["Lambda_sc,min(1e+15)"]
    hm.append(dict(model=lab, MH_min=R13[f"p3.hm.{m}.MH_min_global"], L3_1e15=R13[f"p3.sc.{m}.g1.L3min.1e+15"],
                   L4_1e15=R13[f"p3.sc.{m}.g1.L4min.1e+15"], EB_close=R13[f"p3.hm.{m}.EB_close.global"],
                   EBmax_M13=R13[f"p5.EBmax_M13.{m}"], EBmax_tB=R13[f"p5.EBmax_tBonly.{m}"],
                   EBmax_M12norm=R13[f"p5.EBmax_transferred.{m}"],
                   R42_sup=mm["R42_sup"], R42_pt=mm["R42_pt"], chiH=mm["chiH_max"],
                   MHeff2_at_L=lam["MHeff2_min"],
                   epsX=(a["epsX"] if isinstance(a["epsX"], float) else None),
                   Kuv_min=(R13[f"p3.uv.{m}"]["Kuv_min"] if f"p3.uv.{m}" in R13 else None)))
TABLES["m13_heavy_mediator"] = hm
TABLES["m13_fine_tuning"] = [dict(param=k, fiducial=v["fiducial"], window=v["window"], rel_width=v["rel_width"],
                                  class_lo=v["class_lo"], class_hi=v["class_hi"], n_eval=v["n_eval"])
                             for k, v in ef.items() if isinstance(v, dict)]

# z-score rows of M13 (FP-2 and the recomputed FP-1 f_NL^equil)
OBSMAP = [("n_s (entropic module tuned to 0.9743) vs P-ACT-LB", "CMB", "n_s (P-ACT-LB)", "ns_pact", "fit"),
          ("n_s (entropic module tuned to 0.9649) vs Planck 2018", "CMB", "n_s (Planck 2018)", "ns_planck", "fit"),
          ("alpha_s vs P-ACT-LB", "CMB", "alpha_s (P-ACT-LB)", "as_pact", "prediction"),
          ("alpha_s vs Planck 2018", "CMB", "alpha_s (Planck 2018)", "as_planck", "prediction"),
          ("f_NL^local (entropic conversion, r_dec -> 1)", "CMB", "f_NL^local", "fnl_loc", "prediction"),
          ("f_NL^equil (bounce, kappa = 0.003", "CMB", "f_NL^equil", "fnl_eq", "prediction"),
          ("PPN gamma - 1 today", "Gravity/PPN/WEP", "PPN gamma - 1", "gamma_ppn", "prediction"),
          ("PPN beta - 1 today", "Gravity/PPN/WEP", "PPN beta - 1", "beta_ppn", "prediction"),
          ("WEP eta today", "Gravity/PPN/WEP", "WEP eta", "eta_wep", "prediction"),
          ("N_eff vs Planck 2018", "N_eff", "N_eff (Planck 2018)", "neff_planck", "prediction"),
          ("N_eff vs P-ACT-LB 2025", "N_eff", "N_eff (P-ACT-LB 2025)", "neff_pact", "prediction")]
zm13 = []
for pref, grp, obs, okey, kind in OBSMAP:
    rows = [r for r in R13["p5.scorecard"] if r["quantity"].startswith(pref)]
    if len(rows) != 1:
        raise SystemExit(f"z row not unique: {pref}")
    r = rows[0]
    zm13.append(dict(group=grp, obs=obs, model="FP-2 (M13)", pred=float(r["prediction"]),
                     obs_val=MV[f"obs.{okey}.val"], obs_err=MV[f"obs.{okey}.err"], z=float(r["z"]), kind=kind,
                     status=r["status"], note=r["source"]))
zm13.insert(6, dict(group="CMB", obs="f_NL^equil", model="FP-1 (M13 recomputed)", pred=f13,
                    obs_val=MV["obs.fnl_eq.val"], obs_err=MV["obs.fnl_eq.err"], z=R13["p5.z.fnl_eq.fp1_M13"],
                    kind="prediction", status="PASS" if abs(R13["p5.z.fnl_eq.fp1_M13"]) <= 2 else "TENSION",
                    note="M13 i-epsilon in-in engine, t_e -> inf, eps -> 0 (engine difference: Appendix B)"))
TABLES["zscores_M13"] = zm13
TABLES["zscores_all"] = json.loads(json.dumps(TV["zscores"])) + json.loads(json.dumps(zm13))

# (j) M14 tables
TABLES["scorecard_M14"] = [dict(n=i + 1, criterion=r["criterion"], ok=r["ok"], note=r["note"]) for i, r in
                           enumerate(R14["p5.scorecard"])]
gst = []
for c in ("c4", "c5"):
    d = cmp[f"{c}.GS"]
    gst.append(dict(c=int(c[1]), POL=d["POL"], POL_status=d["POL_status"], U1_f1=d["U1_f1"], U1_f2=d["U1_f2"],
                    U2=d["U2"], U2_status=d["U2_status"], d_f1=d["d_f1"], d_f2=d["d_f2"]))
TABLES["m14_gs_thresholds"] = gst
TABLES["m14_crit_bounce"] = [dict(family=v["family"], model=v["model"], key=v["key"], thr=v["thr"], lo=v["lo"],
                                  hi=v["hi"], Om_crit=v["Om_crit"], status=v["status"]) for v in cb.values()]
TABLES["m14_onset"] = [dict(family=k, onset=v["onset"], lo=v["lo"], hi=v["hi"], status=v["status"])
                       for k, v in R14["p4.onset"].items()]
pm = []
for k, v in R14["p4.pixmap"].items():
    pm.append(dict(profile=k, N=v["N"], n_pix=v["n_pix"], Sig2_max=v["Sig2_max"], Omg_max=v["Omg_max"],
                   beta=METRICS[f"d.m14.beta.{skey(k)}"],
                   cmb_ok=METRICS[f"d.m14.beta.{skey(k)}"] < R14["p4.cmb"]["fp1"]["beta_bound"]))
TABLES["m14_pixmap"] = pm
TABLES["m14_conv_orders"] = [dict(case=r["case"], q=r["q"], order=r["order"], status=r["status"], ok=r["ok"],
                                  values=r["values"], floor=r["floor"], at_floor=r["at_floor"])
                             for r in R14["p5.conv_orders"]]
TABLES["m14_bix"] = json.loads(json.dumps(R14["p4.bix.table"]))
TABLES["m14_cmb"] = [dict(model=m.upper().replace("FP", "FP-"), Om_s_crit=v["Om_s_crit"], beta_at_crit=v["beta_at_crit"],
                          beta_bound=v["beta_bound"], k=v["k"]) for m, v in R14["p4.cmb"].items()]
TABLES["fixlog"] = FIXLOG

# --------------------------------------------------------------------------------------------
# 4. cross-checks
# --------------------------------------------------------------------------------------------
XC: list = []


def xc(group, name, values: dict, tol: float, note: str = "", origin: str = "v2.1"):
    labels = list(values)
    v = [float(values[lab]) for lab in labels]
    v0 = v[0]
    diffs = [abs(x - v0) for x in v[1:]]
    if v0 != 0:
        mrd = max(diffs) / abs(v0)
    else:
        mrd = max(diffs)
        note = (note + "; " if note else "") + "absolute difference (reference value 0)"
    ok = bool(math.isfinite(mrd) and mrd <= tol)
    XC.append(dict(id=len(XC) + 1, group=group, name=name, values={lab: values[lab] for lab in labels},
                   max_rel_diff=mrd, tol=float(tol), ok=ok, note=note, origin=origin))


# 4.1 inherited v2.0 checks: recompute and compare
reverify = []
for r in TV["cross_checks"]:
    vals = r["values"]
    labs = list(vals)
    v0 = float(vals[labs[0]])
    dd = max(abs(float(vals[lab]) - v0) for lab in labs[1:])
    mrd = dd / abs(v0) if v0 != 0 else dd
    agree = abs(mrd - r["max_rel_diff"]) <= 1e-12 * max(1.0, abs(r["max_rel_diff"]))
    reverify.append(agree and mrd <= r["tol"] and r["ok"])
    XC.append(dict(id=len(XC) + 1, group="v2.0 inherited (recomputed)", name=r["name"], values=vals,
                   max_rel_diff=mrd, tol=float(r["tol"]), ok=bool(agree and mrd <= r["tol"] and r["ok"]),
                   note=r["note"], origin="v2.0"))
N_INH = len(reverify)

# 4.2 M12 <-> M13, FP-1 background and quadratic action
G1 = "M12 vs M13: FP-1"
f1s2 = R13["p2.fp1.s2.8001x121"]
xc(G1, "FP-1 min G_S (8001x121)", {"M12": MV["m12.s2.8001x121.GS_min"], "M13": f1s2["GS_min"]}, 1e-6)
xc(G1, "FP-1 min F_S (8001x121)", {"M12": MV["m12.s2.8001x121.FS_min"], "M13": f1s2["FS_min"]}, 1e-6)
xc(G1, "FP-1 max c_s^2 (8001x121)", {"M12": MV["m12.s2.8001x121.cs2_max"], "M13": f1s2["cs2_max"]}, 1e-6)
xc(G1, "FP-1 min c_s^2 (8001x121)", {"M12": MV["m12.s2.8001x121.cs2_min"], "M13": f1s2["cs2_min"]}, 1e-6)
xc(G1, "FP-1 min 1 - c_s^2 (M12 50 digits vs M13 double precision)",
   {"M12": MV["m12.s2.8001x121.mp50_min_one_minus_cs2"], "M13": f1s2["omc_min"]}, 1e-6)
xc(G1, "FP-1 phi_B: M12 vs M13 vs M14 port",
   {"M12": MV["m12.fid.phi_B"], "M13": R13["p2.fp1.phiB"], "M14": R14["p4.port"]["fp1"]["xB"]}, 1e-8)
xc(G1, "FP-1 screened m_eff^2(t_B)", {"M12": MV["m12.tach.meff2_tB"], "M13": R13["p3.hess.fp1.meff2_tB"]}, 1e-4,
   "Hessian at t_B from two background integrations")
xc(G1, "FP-1 bare V_PhiPhi(t_B)", {"M12": MV["m12.tach.VPP_tB"], "M13": R13["p3.hess.fp1.VPP_tB"]}, 1e-4)
xc(G1, "FP-1 tensor integral I_3 (120 k)", {"M12": MV["m12.I3"], "M13": R13["p4.tensor.fp1"]["120"]["I3"]}, 2e-4,
   "different k quadrature nodes")
xc(G1, "FP-1 min phi_c' (whole forward run)", {"M12": MV["m12.fid.phidot_min"], "M13": R13["p5.min_pd_fullrun.fp1"]["min"]},
   1e-9)
xc(G1, "FP-1 M_H,min / H_B at the bounce", {"M12": MV["m12.MH_min_over_HB"], "M13": R13["p3.hm.fp1.MH_min_bounce"]}, 1e-6)
xc(G1, "FP-1 E_B,max: M12 vs M13 transferred", {"M12": MV["m12.EBmax"], "M13": R13["p5.EBmax_transferred.fp1"]}, 1e-12)
xc(G1, "normalisation E3 = E_B,max^(3) M12 / M13 (FP-1)",
   {"M13 p5.norm.E3": R13["p5.norm.E3"], "recomputed": MV["m12.EBmax3"] / R13["p3.sc.fp1.g1.EBmax3"]}, 1e-12)
xc(G1, "normalisation E4 = E_B,max^(4) M12 / M13 (FP-1)",
   {"M13 p5.norm.E4": R13["p5.norm.E4"], "recomputed": MV["m12.EBmax4"] / R13["p3.sc.fp1.g1.EBmax4"]}, 1e-12)
xc(G1, "normalisation L3 = Lambda_min M12 / M13 at 1e15 GeV",
   {"M13 p5.norm.L3": R13["p5.norm.L3"],
    "recomputed": MV["m12.so.Lambda_sc_min_over_HB.1e15"] / R13["p3.sc.fp1.g1.L3min.1e+15"]}, 1e-12)
xc(G1, "E_B,max scales as Lambda^2: E3 vs L3^2", {"E3": R13["p5.norm.E3"], "L3^2": R13["p5.norm.L3"] ** 2}, 1e-3,
   "argmin of Lambda over |t| <= 2 shifts slightly with E_B")
xc(G1, "FP-1 f_NL^equil (M12) as quoted by M13", {"registry": MV["m12.fnl_equil_inf"], "M13": R13["p5.fnl_eq.fp1_M12"]},
   1e-12)
xc(G1, "FP-1 f_NL^equil (M13): Part 4 vs Part 5", {"Part4": R13["p4.fnl.fp1.equil.k0.003.eps0.inf"],
                                                    "Part5": R13["p5.fnl_eq.fp1_M13"]}, 1e-12)
xc(G1, "FP-1 f_NL^local: M12 vs M13 scorecard", {"M12": MV["m12.fnl_local"],
                                                 "M13": [r for r in R13["p5.scorecard"] if r["quantity"].startswith("f_NL^local")][0]["prediction"]},
   1e-12)
xc(G1, "FP-1 one-loop maximum at 1e15 GeV: M12 as quoted by M13 vs the v2.0 scale table",
   {"M13 quote": float([r for r in R13["p5.h2h"] if r["item"] == "one-loop max at 1e15"][0]["FP1_M12"]),
    "v2.0 table": [r for r in TV["scale_ordering"] if r["E_B"] == 1e15][0]["loop"]}, 1e-12)

# 4.3 M12 <-> M13, FP-2 (quadratic order in M12, full nonlinear in M13)
G2 = "M12 vs M13: FP-2"
for q, mk in (("kap", "kap"), ("c2", "c2"), ("lam", "lam"), ("h0", "h0"), ("V0", "V0")):
    xc(G2, f"FP-2 constant {q}", {"M12": MV[f"m12.fp2.par.{mk}"], "M13": R13["p5.pv.fp2"][q]}, 1e-14)
xc(G2, "FP-2 min G_S (16001x241)", {"M12": MV["m12.fp2.GS_min"], "M13": p2s["GS_min"]}, 1e-6)
xc(G2, "FP-2 min F_S (16001x241)", {"M12": MV["m12.fp2.FS_min"], "M13": p2s["FS_min"]}, 1e-5,
   "minimum over the k grid; M12 and M13 place the k nodes differently")
xc(G2, "FP-2 max c_s^2 (16001x241)", {"M12": MV["m12.fp2.cs2_max"], "M13": p2s["cs2_max"]}, 1e-6)
xc(G2, "FP-2 min c_s^2 (16001x241)", {"M12": MV["m12.fp2.cs2_min"], "M13": p2s["cs2_min"]}, 1e-5,
   "minimum over the k grid")
xc(G2, "FP-2 min 1 - c_s^2 at 50 digits", {"M12": MV["m12.fp2.min_one_minus_cs2"],
                                           "M13": float([r for r in R13["p5.h2h"] if r["item"].startswith("min 1 - c_s^2")][0]["FP2"])},
   1e-9)

# 4.4 M13 transfers through the M12 outer embedding
G3 = "M13 transfers (M12 x ratio)"
I3r = R13["p4.tensor.fp2"]["120"]["I3"] / R13["p4.tensor.fp1"]["120"]["I3"]
Lr = R13["p3.sc.fp1.g1.L3min.1e+15"] / R13["p3.sc.fp2.g1.L3min.1e+15"]
SC13 = {i + 1: r for i, r in enumerate(R13["p5.scorecard"])}
xc(G3, "tensor ratio I_3(FP-2) / I_3(FP-1)", {"M13 p5.I3_ratio": R13["p5.I3_ratio"], "recomputed": I3r}, 1e-12)
xc(G3, "Lambda ratio FP-1 / FP-2 at 1e15 GeV", {"M13 p5.Lambda_ratio_fp1_fp2": R13["p5.Lambda_ratio_fp1_fp2"],
                                                 "recomputed": Lr}, 1e-12)
xc(G3, "Omega_GW h^2 (E_B = 1e14), FP-2", {"M13": SC13[61]["prediction"], "I3 ratio x M12": I3r * MV["m12.OmGW.1e14"]},
   1e-12)
xc(G3, "Omega_GW h^2 (E_B = 1e15), FP-2", {"M13": SC13[66]["prediction"], "I3 ratio x M12": I3r * MV["m12.OmGW.1e15"]},
   1e-12)
xc(G3, "relic tensor ratio r, FP-2", {"M13": SC13[73]["prediction"], "I3 ratio x M12": I3r * MV["m12.relic_r"]}, 1e-12)
xc(G3, "T_rh / Lambda_min (E_B = 1e14), FP-2", {"M13": SC13[64]["prediction"],
                                                "Lambda ratio x M12": Lr * MV["m12.TrhLambda.1e14"]}, 1e-12)
xc(G3, "T_rh / Lambda_min (E_B = 1e15), FP-2", {"M13": SC13[69]["prediction"],
                                                "Lambda ratio x M12": Lr * MV["m12.TrhLambda.1e15"]}, 1e-12)
xc(G3, "Delta N_cyc (E_B = 1e14), FP-2 inherited", {"M13": SC13[65]["prediction"], "M12": MV["m12.cyc.dN_cycle_mean.1e14"]},
   1e-12)
xc(G3, "Delta N_cyc (E_B = 1e15), FP-2 inherited", {"M13": SC13[70]["prediction"], "M12": MV["m12.cyc.dN_cycle_mean.1e15"]},
   1e-12)
xc(G3, "lambda_past (E_B = 1e14), FP-2 inherited", {"M13": SC13[63]["prediction"], "M12": MV["m12.lambda_past.1e14"]}, 1e-12)
xc(G3, "lambda_past (E_B = 1e15), FP-2 inherited", {"M13": SC13[68]["prediction"], "M12": MV["m12.lambda_past.1e15"]}, 1e-12)
xc(G3, "Regime A failure cycle (E_B = 1e14)", {"M13": SC13[62]["prediction"], "M12": MV["m12.regimeA_m.1e14"]}, 0.0)
xc(G3, "Regime A failure cycle (E_B = 1e15)", {"M13": SC13[67]["prediction"], "M12": MV["m12.regimeA_m.1e15"]}, 0.0)
xc(G3, "n_s after the FP-2 bounce (target 0.9743) vs FP-1", {"FP-1 (M12)": MV["m12.ns_after.0.9743"],
                                                              "FP-2 (M13)": SC13[50]["prediction"]}, 1e-5,
   "entropic kappa fitted: n_s is an input of the module")
xc(G3, "n_s after the FP-2 bounce (target 0.9649) vs FP-1", {"FP-1 (M12)": MV["m12.ns_after.0.9649"],
                                                              "FP-2 (M13)": SC13[51]["prediction"]}, 1e-5,
   "entropic kappa fitted: n_s is an input of the module")
xc(G3, "E_B,max^(3) of FP-2 in the M12 normalisation", {"M13": SC13[22]["prediction"],
                                                         "E3 x M13 def.": R13["p5.norm.E3"] * R13["p3.sc.fp2.g1.EBmax3"]}, 1e-12)
xc(G3, "E_B,max^(4) of FP-2 in the M12 normalisation", {"M13": SC13[24]["prediction"],
                                                         "E4 x M13 def.": R13["p5.norm.E4"] * R13["p3.sc.fp2.g1.EBmax4"]}, 1e-12)
xc(G3, "E_B,max of FP-2 (M12 normalisation) = min(cubic, quartic)",
   {"M13": R13["p5.EBmax_transferred.fp2"],
    "min": min(R13["p5.norm.E3"] * R13["p3.sc.fp2.g1.EBmax3"], R13["p5.norm.E4"] * R13["p3.sc.fp2.g1.EBmax4"])}, 1e-12)
xc(G3, "E_B,max of FP-2b (M12 normalisation) = min(cubic, quartic)",
   {"M13": R13["p5.EBmax_transferred.fp2b"],
    "min": min(R13["p5.norm.E3"] * R13["p3.sc.fp2b.g1.EBmax3"], R13["p5.norm.E4"] * R13["p3.sc.fp2b.g1.EBmax4"])}, 1e-12)
xc(G3, "E_B window ratio FP-2 / FP-1 (|t| <= 2, M13 definition)",
   {"M13": R13["p5.EB_ratio_fp2_fp1"], "recomputed": R13["p5.EBmax_M13.fp2"] / R13["p5.EBmax_M13.fp1"]}, 1e-12)
xc(G3, "E_B window ratio FP-2 / FP-1 (t_B-only criterion)",
   {"M13": R13["p5.EB_tBonly_ratio_fp2_fp1"], "recomputed": R13["p5.EBmax_tBonly.fp2"] / R13["p5.EBmax_tBonly.fp1"]}, 1e-12)
xc(G3, "Lambda_3(t_B) ratio FP-2 / FP-1 at 1e15 GeV",
   {"M13": R13["p5.L3tB_ratio_fp2_fp1"], "recomputed": R13["p3.sc.fp2.g1.L3_tB.1e+15"] / R13["p3.sc.fp1.g1.L3_tB.1e+15"]},
   1e-12)

# 4.5 z-scores
G4 = "z-scores (recomputed)"
zf = lambda pred, key: (pred - MV[f"obs.{key}.val"]) / MV[f"obs.{key}.err"]
xc(G4, "z f_NL^equil FP-1 (M12)", {"registry": MV["z2.fp1.fnl_eq"], "recomputed": zf(f12, "fnl_eq")}, 1e-12)
xc(G4, "z f_NL^equil FP-1 (M13)", {"M13": R13["p5.z.fnl_eq.fp1_M13"], "recomputed": zf(f13, "fnl_eq")}, 1e-12)
xc(G4, "z f_NL^equil FP-2 (M13)", {"M13": R13["p5.z.fnl_eq.fp2"], "scorecard": SC13[55]["z"],
                                   "recomputed": zf(R13["p5.fnl_eq.fp2"], "fnl_eq")}, 1e-12)
xc(G4, "z N_eff (Planck 2018): FP-2 vs FP-1", {"FP-1 (v2.0)": MV["z2.fp1.neff_planck"], "FP-2 (M13)": SC13[71]["z"]}, 1e-9,
   "same N_eff = 3.044 + Delta N_eff (Regime B)")
xc(G4, "z N_eff (P-ACT-LB 2025): FP-2 vs FP-1", {"FP-1 (v2.0)": MV["z2.fp1.neff_pact"], "FP-2 (M13)": SC13[72]["z"]}, 1e-9,
   "same N_eff = 3.044 + Delta N_eff (Regime B)")
xc(G4, "z PPN gamma: FP-2 vs FP-1", {"FP-1 (v2.0)": MV["z2.fp1.ppn_gamma"], "FP-2 (M13)": SC13[58]["z"]}, 1e-12)
xc(G4, "z PPN beta: FP-2 vs FP-1", {"FP-1 (v2.0)": MV["z2.fp1.ppn_beta"], "FP-2 (M13)": SC13[59]["z"]}, 1e-12)
xc(G4, "z WEP eta: FP-2 vs FP-1", {"FP-1 (v2.0)": MV["z2.fp1.wep_eta"], "FP-2 (M13)": SC13[60]["z"]}, 1e-12)
xc(G4, "z f_NL^local: FP-2 vs FP-1", {"FP-1 (v2.0)": MV["z2.fp1.fnl_loc"], "FP-2 (M13)": SC13[54]["z"]}, 1e-12)
xc(G4, "M13 max |z| (scorecard recount)", {"M13": R13["p5.score.max_abs_z"],
                                           "recount": max(abs(r["z"]) for r in R13["p5.scorecard"] if r["z"] is not None)},
   1e-12)

# 4.6 M13 internal counts and heavy-mediator entries
G5 = "M13 internal"
crit_true = sum(1 for _, ok in R13["p5.criteria_list"] if ok)
xc(G5, "M13 criteria passed (22)", {"p5.criteria_pass": R13["p5.criteria_pass"], "recount": crit_true,
                                    "p5.criteria_n": R13["p5.criteria_n"]}, 0.0)
st = {}
for r in R13["p5.scorecard"]:
    st[r["status"]] = st.get(r["status"], 0) + 1
xc(G5, "M13 scorecard PASS count (66)", {"p5.score": R13["p5.score"]["PASS"], "recount": st.get("PASS", 0)}, 0.0)
xc(G5, "M13 scorecard total (73)", {"p5.score.total": R13["p5.score.total"], "rows": len(R13["p5.scorecard"]),
                                    "PASS+COND+FALS": sum(R13["p5.score"].values())}, 0.0)
xc(G5, "FP-2 basin on 3 grids (60/60)", {"801x41": R13["p2.basin.pass_801x41"], "8001x121": R13["p2.basin.pass_8001x121"],
                                        "16001x241": R13["p2.basin.pass_16001x241"], "all": R13["p2.basin.pass_all"]}, 0.0)
for kk in ("fp1.V0", "fp2.h0", "fp2.mu0"):
    e = ef[kk]
    xc(G5, f"refined 1D pass width {kk}", {"stored": e["rel_width"],
                                           "recomputed": (e["window"][1] - e["window"][0]) / e["fiducial"]}, 1e-12)
a2 = R13["p3.hm.fp2.audit"]
xc(G5, "eps_X of FP-2: scorecard vs heavy-mediator audit", {"scorecard": SC13[44]["prediction"], "audit": a2["epsX"]}, 0.0)
xc(G5, "R_4/2 (sup) of FP-2: scorecard vs audit", {"scorecard": SC13[38]["prediction"], "audit": a2["MH"]["M_H,min"]["R42_sup"]},
   0.0)
xc(G5, "R_4/2 (pointwise) of FP-2: scorecard vs audit", {"scorecard": SC13[39]["prediction"],
                                                          "audit": a2["MH"]["M_H,min"]["R42_pt"]}, 0.0)
xc(G5, "chi_H of FP-2: scorecard vs audit", {"scorecard": SC13[40]["prediction"], "audit": a2["MH"]["M_H,min"]["chiH_max"]}, 0.0)
xc(G5, "K_UV min of FP-2: scorecard vs UV audit", {"scorecard": SC13[45]["prediction"], "audit": R13["p3.uv.fp2"]["Kuv_min"]},
   0.0)
xc(G5, "radiative X^3 of FP-2: scorecard vs Part 5", {"scorecard": SC13[43]["prediction"], "p5": R13["p5.X3_radiative"]}, 0.0)
xc(G5, "E_B where the FP-2 scale ordering closes: scorecard vs Part 3",
   {"scorecard": SC13[37]["prediction"], "p3": R13["p3.hm.fp2.EB_close.global"]}, 0.0)

# 4.7 M13 -> M14 port of the FP-1 / FP-2 backgrounds
G6 = "M13 vs M14 port"
pf1, pf2 = R14["p4.port"]["fp1"], R14["p4.port"]["fp2"]
xc(G6, "FP-1 min phi_c' (|t - t_B| <= 20)", {"M13": R13["p5.min_pd_fullrun.fp1"]["min_w20"], "M14": pf1["min_pd"]}, 1e-3,
   "M14 RK4 port sampled on the PDE time grid")
xc(G6, "FP-1 min G_S (port)", {"M13": f1s2["GS_min"], "M14": pf1["s2"]["GS_min"]}, 1e-6)
xc(G6, "FP-1 min F_S (port)", {"M13": f1s2["FS_min"], "M14": pf1["s2"]["FS_min"]}, 1e-6)
xc(G6, "FP-1 max c_s^2 (port)", {"M13": f1s2["cs2_max"], "M14": pf1["s2"]["cs2_max"]}, 1e-6)
xc(G6, "FP-2 x_B (bounce value of Phi)", {"M13": R13["p2.fid.phiB"], "M14": pf2["xB"]}, 1e-10)
xc(G6, "FP-2 c_Phi^2(t_B)", {"M13": R13["p2.fid.cphi2_tB"], "M14": pf2["cphi2_tB"]}, 1e-8)
xc(G6, "FP-2 min D-hat (constraint determinant)", {"M13": R13["p2.fid.min_Dhat"], "M14": pf2["min_Dhat"]}, 1e-6)
xc(G6, "FP-2 min phi_c' (|t - t_B| <= 20)", {"M13": R13["p2.fid.min_phidot"], "M14": pf2["min_pd"]}, 1e-3,
   "M14 RK4 port sampled on the PDE time grid")
for q in ("GS_min", "FS_min", "cs2_max", "cs2_min"):
    xc(G6, f"FP-2 {q} (port vs M13 801x41)", {"M13": R13["p2.s2.801x41"][q], "M14": pf2["s2"][q]}, 1e-5)

# 4.8 M14 inputs taken from the v2.0 registry
G7 = "v2.0 registry vs M14 inputs"
for k, v in R14.items():
    if k.startswith("ref."):
        xc(G7, f"{k[4:]} consumed by M14", {"v2.0": MV[k[4:]], "M14": v}, 0.0)
xc(G7, "CMB beta bound used by M14 (FP-1 / FP-2)", {"v2.0 m6.beta_bound": MV["m6.beta_bound"],
                                                     "M14 fp1": R14["p4.cmb"]["fp1"]["beta_bound"],
                                                     "M14 fp2": R14["p4.cmb"]["fp2"]["beta_bound"]}, 0.0)

# 4.9 M14 internal consistency
G8 = "M14 internal"
for m in ("fp1", "fp2"):
    c = R14["p4.cmb"][m]
    xc(G8, f"beta at the critical entry Omega_sigma ({m.upper()}) = CMB bound",
       {"bound": c["beta_bound"], "beta(Om_crit)": c["beta_at_crit"]}, 1e-5, "bisection resolution of Omega_sigma,crit")
    xc(G8, f"Omega_sigma,crit ({m.upper()}) identical across the four bounce families",
       dict([("p4.cmb", c["Om_s_crit"])] + [(f"{v['family']}", v["Om_crit"]) for v in cb.values() if v["model"] == m]), 0.0)
for c in ("c4", "c5"):
    d = cmp[f"{c}.GS"]
    xc(G8, f"GS shift U1 (f = 1) - polarized, {c}", {"stored": d["d_f1"], "recomputed": d["U1_f1"] - d["POL"]}, 1e-12)
    xc(G8, f"GS shift U1 (f = 2) - polarized, {c}", {"stored": d["d_f2"], "recomputed": d["U1_f2"] - d["POL"]}, 1e-12)
for c in ("c4", "c5"):
    a1 = R14[f"p1.1A.{c}.dt0.0005"]
    xc(G8, f"benchmark 1A ({c}): PDE vs ODE Sigma^2 at the end", {"ODE": a1["Sig2_end_ode"], "PDE": a1["Sig2_end_pde"]},
       1e-8, f"Sigma^2 ~ {a1['Sig2_end_ode']:.1e} at the end amplifies the ~1e-13 absolute state-vector agreement; "
             f"the M14 criterion is the state vector, max|PDE - ODE| / max|ODE| = {a1['rel']:.1e} < 1e-10")
xc(G8, "benchmark 1A: worst state-vector rel. diff (Part 1 maximum vs per-run recount)",
   {"p1.1A.rel_max": R14["p1.1A.rel_max"], "recount": max(R14["p1.1A.c4.dt0.001"]["rel"], R14["p1.1A.c5.dt0.001"]["rel"])}, 0.0)
C1 = R14["p1.1C"]
xc(G8, "benchmark 1C spike height: dt vs dt/2 (N = 1024)", {"dt": C1["VAC_N1024"]["P_spike_h"],
                                                           "dt/2": C1["VAC_N1024_dt2"]["P_spike_h"]}, 1e-8)
xc(G8, "benchmark 1C spike height: N = 1024 vs 2048", {"1024": C1["VAC_N1024"]["P_spike_h"],
                                                      "2048": C1["VAC_N2048"]["P_spike_h"]}, 1e-5)
xc(G8, "benchmark 1C spike velocity v*: N = 1024 vs 2048", {"1024": C1["VAC_N1024"]["v_spike"],
                                                           "2048": C1["VAC_N2048"]["v_spike"]}, 1e-4)
xc(G8, "benchmark 1C spike width: N = 1024 vs 2048", {"1024": C1["VAC_N1024"]["P_spike_fwhm"],
                                                     "2048": C1["VAC_N2048"]["P_spike_fwhm"]}, 1e-3)
xc(G8, "onset of local bounce failure (U1, c = 5): Part 4 vs Part 5", {"Part 4": R14["p4.onset"]["U1_c5_f1"]["onset"],
                                                                       "Part 5": R14["p5.flags"]["onset_unpol"]["U1_c5_f1"]}, 0.0)
xc(G8, "near-critical case A amplitude vs GS threshold (U1, c = 5, f = 1)",
   {"GS threshold": cmp["c5.GS"]["U1_f1"], "case A Omega0": R14["p3.case_A"]["cfg"]["Om0"]}, 1e-3,
   "case A sits at the bisected threshold")
xc(G8, "critical bounce amplitude: DBI vs canonical (U2, c = 5)", {"canonical": cb["U2_c5_v1.5.fp1"]["thr"],
                                                                     "DBI": cb["U2_c5_v1.5_DBI.fp1"]["thr"]}, 0.0)
for r in R14["p5.conv_orders"]:
    if r["case"] == "A":
        xc(G8, f"case A convergence order of {r['q']} vs nominal 4", {"nominal": 4.0, "measured": r["order"]}, 0.05,
           "FD4 + RK4 scheme")
bx = R14["p4.bix.summary"]
xc(G8, "Bianchi IX (c = 5): runs smoothed (200/200)", {"n": bx["n"], "n_ok": bx["n_ok"], "smoothed": bx["smoothed"]}, 0.0)
sp = R14["p5.sp_summary"]
xc(G8, "strong SP runs = polarized + unpolarized (24 = 5 + 19)", {"total": sp["n_sp_strong"],
                                                                 "pol + unpol": sp["n_sp_strong_pol"] + sp["n_sp_strong_unpol"],
                                                                 "list": len(R14["p2.sp_strong_runs"])}, 0.0)
xc(G8, "unpolarized SP apices ultralocal (19/19)", {"unpolarized SP": sp["n_sp_strong_unpol"],
                                                   "ultralocal": sp["n_unpol_apex_ultralocal"],
                                                   "list": len(R14["p2.sp_strong_runs_unpol"])}, 0.0)
xc(G8, "ultralocal class agreement + disagreements = evolved runs", {"evolved": R14["p2.n_runs_evolved"],
                                                                      "n": R14["p2.ul"]["n"],
                                                                      "agree + disagree": R14["p2.ul"]["class_agree"] + len(R14["p2.ul_disagree"])},
   0.0)
xc(G8, "M14 scorecard passes (10/19 recount)", {"p5.n_pass": R14["p5.n_pass"],
                                               "recount": sum(1 for r in R14["p5.scorecard"] if r["ok"])}, 0.0)
xc(G8, "M14 scorecard criteria (19)", {"p5.n_criteria": R14["p5.n_criteria"], "rows": len(R14["p5.scorecard"])}, 0.0)
n_sym = sum(1 for grp in R14["p1.sympy"].values() if isinstance(grp, dict) for v in grp.values()
            if isinstance(v, dict) and v.get("zero") is True)
xc(G8, "SymPy identities with zero residual (22)", {"p1.sympy.n_identities": R14["p1.sympy.n_identities"], "recount": n_sym,
                                                    "scorecard": R14["p5.scorecard"][0]["value"]}, 0.0)
xc(G8, "40-digit check points (16)", {"p1.mp40.n_points": R14["p1.mp40.n_points"], "entries": len(R14["p1.mp40"])}, 0.0)
xc(G8, "40-digit worst residual: Part 1 vs scorecard", {"p1.mp40.worst": R14["p1.mp40.worst"],
                                                        "scorecard": R14["p5.scorecard"][1]["value"]}, 0.0)
# reconcile (Module 0) vs registry
G9 = "Module 0 vs registry"
xc(G9, "reconcile z f_NL FP-1 (M12)", {"registry": MV["z2.fp1.fnl_eq"], "Module 0": REC["fnl"]["planck"]["z_fp1_M12"]}, 1e-12)
xc(G9, "reconcile z f_NL FP-1 (M13)", {"M13": R13["p5.z.fnl_eq.fp1_M13"], "Module 0": REC["fnl"]["planck"]["z_fp1_M13"]}, 1e-12)
xc(G9, "reconcile E3 / E4 normalisation", {"M13 E3": R13["p5.norm.E3"], "Module 0 E3": REC["normalisation"]["E3"]}, 0.0)
xc(G9, "reconcile difference f_NL(M13) - f_NL(M12)", {"Module 0": REC["fnl"]["difference"],
                                                      "registry": METRICS["d.fnl.fp1.diff"]}, 1e-12)

N_XC = len(XC)
N_NEW = N_XC - N_INH

# --------------------------------------------------------------------------------------------
# 5. z-rule over every z row (v2.0 + M13)
# --------------------------------------------------------------------------------------------
def zstat(z):
    a = abs(z)
    return "PASS" if a <= 2 else ("TENSION" if a <= 5 else "FALSIFIED")


zbad = []
for r in TABLES["zscores_all"]:
    zr = (r["pred"] - r["obs_val"]) / r["obs_err"]
    if abs(zr - r["z"]) > 1e-9 * max(1.0, abs(r["z"])) or zstat(r["z"]) != r["status"]:
        zbad.append(r["obs"] + " / " + r["model"])
ZCOUNT = {}
for r in TABLES["zscores_all"]:
    ZCOUNT[r["status"]] = ZCOUNT.get(r["status"], 0) + 1


# --------------------------------------------------------------------------------------------
# 6. gates
# --------------------------------------------------------------------------------------------
GATES: list = []


def gate(name, ok, detail=""):
    GATES.append(dict(name=name, ok=bool(ok), detail=str(detail)))


# snapshot integrity
snap_ok, snap_n, snap_listed_ok = True, 0, True
for f in SNAPSRC["files"]:
    p = SNAP_DIR / f["path"]
    snap_n += 1
    if not p.exists() or sha(p) != f["sha256"] or p.stat().st_size != f["bytes"]:
        snap_ok = False
v20sums = {}
for line in (SNAP / "SHA256SUMS.txt").read_text().splitlines():
    hh, pp = line.split(None, 1)
    v20sums[pp.strip()] = hh
n_listed = 0
for f in SNAPSRC["files"]:
    if f["path"] in v20sums:
        n_listed += 1
        snap_listed_ok &= (v20sums[f["path"]] == f["sha256"])
gate("v2.0 snapshot: every file matches SNAPSHOT_SOURCE.json (path, bytes, sha256)", snap_ok, f"{snap_n} files")
gate("v2.0 snapshot: files listed in the v2.0 SHA256SUMS.txt match it", snap_listed_ok and n_listed >= 6,
     f"{n_listed} listed files")
same_reg = [sha(P_V20), sha(D13 / "inputs" / "v2_master_metrics.json"), sha(D14 / "inputs" / "v2_master_metrics.json")]
gate("v2.0 registry identical in the snapshot and in the M13 / M14 inputs", len(set(same_reg)) == 1 and same_reg[0] == V20_SHA,
     f"sha256 prefix {same_reg[0][:16]}")
gate("M13 results identical in 12_ and in the M14 inputs", sha(P_M13) == sha(D14 / "inputs" / "M13_results.json") == M13_SHA,
     f"sha256 prefix {M13_SHA[:16]}")
gate("M14 results hash recorded by Module 0 unchanged", sha(P_M14) == M14_SHA == REC["inputs"]["M14_results.json"]["sha256"],
     f"sha256 prefix {M14_SHA[:16]}")
fin = all((not isinstance(v, float)) or math.isfinite(v) for v in MV.values())
gate("v2.0 registry: 1120 metrics, all finite, each with a source", fin and N_V20 == 1120 and set(MV) == set(SV), N_V20)
gate("v2.0 cross-checks: 67/67 recomputed (stored max rel. diff reproduced, within tolerance)",
     N_INH == 67 and all(reverify), f"{sum(reverify)}/{N_INH}")
gate(">= 85 cross-phase checks (67 inherited + new M12/M13/M14), all passed", N_XC >= 85 and all(r["ok"] for r in XC),
     f"{sum(r['ok'] for r in XC)}/{N_XC} ({N_INH} inherited + {N_NEW} new)")
gate("M13 verdict: 22/22 specification criteria, FP-2 FULL NONLINEAR VERIFIED",
     R13["p5.criteria_pass"] == R13["p5.criteria_n"] == 22 and R13["p5.verdict"] == "FP-2 FULL NONLINEAR VERIFIED",
     f"{R13['p5.criteria_pass']}/{R13['p5.criteria_n']}")
gate("M13 Grand Scorecard: 66/73 PASS, 0 TENSION (5 CONDITIONAL, 2 FALSIFIED = inherited Regime A)",
     R13["p5.score"] == {"CONDITIONAL": 5, "FALSIFIED": 2, "PASS": 66} and R13["p5.score.total"] == 73,
     ", ".join(f"{v} {k}" for k, v in sorted(R13["p5.score"].items())))
gate("M13 code audit CLEAN (Part 5); Part-1 flag is a self-name hit only",
     R13["p5.audit"]["clean"] and not R13["p5.audit"]["hits"]
     and all(h == "part1_zero_reconstruction_audit" for h in R13["p5.part1_audit_name_hit"]),
     f"{len(R13['p5.part1_audit_name_hit'])} self-name hits")
gate("FP-2 limits recorded: eps_X >= 1 (heavy mediator required) and Lambda_3(t_B) suppressed",
     a2["epsX"] >= 1 and SC13[44]["status"] == "CONDITIONAL" and R13["p5.L3tB_ratio_fp2_fp1"] < 1,
     f"eps_X = {a2['epsX']:.2f}; Lambda_3(t_B) ratio {R13['p5.L3tB_ratio_fp2_fp1']:.3f}")
gate("FP-2 1D fine-tuning narrower than FP-1 (recorded as a limitation)",
     max(ef["fp2.mu0"]["rel_width"], ef["fp2.h0"]["rel_width"]) < ef["fp1.V0"]["rel_width"],
     f"mu0 {ef['fp2.mu0']['rel_width']:.3f}, h0 {ef['fp2.h0']['rel_width']:.3f} vs V0 {ef['fp1.V0']['rel_width']:.3f}")
gate("M14 symbolic layer: 22 SymPy identities zero; 40-digit worst residual < 1e-38",
     R14["p1.sympy.allzero"] and R14["p1.sympy.n_identities"] == 22 and R14["p1.mp40.worst"] < 1e-38 and R14["p1.mp40.pass"],
     f"22/22; {R14['p1.mp40.worst']:.2e}")
gate("M14 benchmarks: 1A and 1C pass; 1B non-reproduction of 0.263 / 0.96 recorded",
     R14["p1.1A.pass"] and R14["p1.1C.pass"] and R14["p1.1C.spike_formed"] and R14["p1.1B.window_match_sup"] is None
     and R14["p1.1B.thr"]["KT"] is None and not R14["p5.scorecard"][3]["ok"] and not R14["p5.scorecard"][4]["ok"],
     "1A, 1C pass; 1B: 2 scorecard rows fail")
gate("M14 verdict 10/19: UNPOLARIZED SPIKE OBSTRUCTION / REDUCED BASIN",
     R14["p5.n_pass"] == 10 and R14["p5.n_criteria"] == 19 and R14["p5.verdict"] == "UNPOLARIZED SPIKE OBSTRUCTION / REDUCED BASIN",
     "10/19")
gate("M14 spikes: 24 strong SP = 5 polarized + 19 unpolarized; 19/19 unpolarized apices ultralocal, 0 gradient-driven",
     sp["n_sp_strong"] == 24 and sp["n_sp_strong_pol"] == 5 and sp["n_sp_strong_unpol"] == 19
     and sp["n_unpol_apex_ultralocal"] == 19 and sp["n_unpol_apex_gradient"] == 0, "19/19")
gate("M14 unpolarized GS basin reduced at c = 4 and 5 (all four shifts < 0)", all(x < 0 for x in shr),
     f"{METRICS['d.m14.gs_shrink_least']:.4f} to {METRICS['d.m14.gs_shrink_most']:.4f}")
gate("M14 Bianchi IX (c = 5): 200/200 smoothed, 0 trapped", bx["n"] == bx["n_ok"] == bx["smoothed"] == 200 and bx["trapped"] == 0
     and R14["p4.bix.sympy"]["all_zero"], "200/200")
gate("M14 port of FP-1 / FP-2 from M13 passes", R14["p4.port.pass"] and pf1["ok"] and pf2["ok"], "fp1, fp2")
gate("bounce thresholds ordered: crit,bounce(U1) <= onset(U1) <= crit,bounce(polarized)",
     cb["U1_c5_f1.fp1"]["thr"] <= R14["p4.onset"]["U1_c5_f1"]["onset"] <= cb["POL_c5_f0.fp1"]["thr"],
     f"{cb['U1_c5_f1.fp1']['thr']:.4f} <= {R14['p4.onset']['U1_c5_f1']['onset']:.4f} <= {cb['POL_c5_f0.fp1']['thr']:.4f}")
gate("CMB-critical entry anisotropy Omega_sigma,entry < 1e-4 for FP-1 and FP-2",
     R14["p4.cmb"]["fp1"]["Om_s_crit"] < 1e-4 and R14["p4.cmb"]["fp2"]["Om_s_crit"] < 1e-4,
     f"{R14['p4.cmb']['fp1']['Om_s_crit']:.2e} / {R14['p4.cmb']['fp2']['Om_s_crit']:.2e}")
gate("GS is not CMB-safe: near-critical GS profiles violate |beta| < bound, deep-GS profile passes",
     METRICS["d.m14.beta.GS"] < R14["p4.cmb"]["fp1"]["beta_bound"] < METRICS["d.m14.beta.NC_U1"],
     f"GS {METRICS['d.m14.beta.GS']:.2e}, NC_U1 {METRICS['d.m14.beta.NC_U1']:.2e}")
gate("Module 0: both FP-1 f_NL^equil values PASS (|z| <= 2); engine difference recorded as [OPEN LIMIT]",
     abs(REC["fnl"]["planck"]["z_fp1_M12"]) <= 2 and abs(REC["fnl"]["planck"]["z_fp1_M13"]) <= 2
     and "OPEN LIMIT" in REC["verdict"]["fnl_engine"], f"z = {REC['fnl']['planck']['z_fp1_M12']:.3f} / "
                                                      f"{REC['fnl']['planck']['z_fp1_M13']:.3f}")
gate("Module 0: outer cyclic embedding of FP-2 recorded as [CONDITIONAL ASSUMPTION] (transferred rows)",
     "CONDITIONAL ASSUMPTION" in REC["outer_cycle"]["mode"] and REC["outer_cycle"]["n_transferred"] == 21,
     f"{REC['outer_cycle']['n_transferred']} transferred rows")
gate("z-rule (|z| <= 2 PASS, 2 < |z| <= 5 TENSION, |z| > 5 FALSIFIED) on every z row (v2.0 + M13)",
     not zbad and len(TABLES["zscores_all"]) == 48 + len(zm13),
     f"{len(TABLES['zscores_all'])} rows: " + ", ".join(f"{v} {k}" for k, v in sorted(ZCOUNT.items())))

# registry-level gates (evaluated on the final registry below)


def all_cells(tables):
    for tn, t in tables.items():
        rows = t if isinstance(t, list) else ([t] if isinstance(t, dict) else [])
        for r in rows:
            if isinstance(r, dict):
                for kk, v in r.items():
                    yield tn, kk, v


def balanced(s: str) -> bool:
    depth = 0
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth < 0:
                return False
    return depth == 0


unbal = [(tn, kk) for tn, kk, v in all_cells(TABLES) if isinstance(v, str) and not balanced(v)]
gate("every text cell of the registry tables has balanced parentheses (M11 verdict repaired)", not unbal,
     f"{len(unbal)} unbalanced")
REPR = re.compile(r"^\s*(\{\}|\[\]|\(\)|set\(\))\s*$|\{'|'\}|\('|',\s*'|^\(.*'.*\)$")
rawc = [(tn, kk) for tn, kk, v in all_cells({k: v for k, v in TABLES.items() if k.startswith("gates") or k in
                                             ("M12_criteria", "M13_criteria", "errata", "oh_ledger", "head6")})
        if isinstance(v, str) and REPR.search(v)]
gate("no raw Python repr (empty dict, tuple, quoted dict) in detail / criteria / ledger cells", not rawc,
     f"{len(rawc)} raw cells")

# --------------------------------------------------------------------------------------------
# 7. registry
# --------------------------------------------------------------------------------------------
NOTES = list(V20["notes"]) + [
    "M12 engine absent: the FP-1 f_NL^equil differs between M12 (-1.467) and the M13 i-epsilon engine (+3.190); "
    "both pass Planck (|z| = 0.522 / 0.621). Diagnosis in results/RECONCILE_M12_M13.md; the engine comparison is an [OPEN LIMIT].",
    "Outer cyclic embedding of FP-2 (Delta N_cyc, T_rh, lambda_past, Regime A/B, n_s module, GW/N_eff amplitudes) is "
    "transferred from the M12 registry (21 rows of the M13 scorecard, [CONDITIONAL ASSUMPTION]); the direct FP-2 bounce "
    "segment (20 cycles, 7 stress runs, Friedmann 1.2e-14) is computed in M13.",
    "M13 stores eps_X of FP-1 as the string 'nan' (FP-1 has a DBI branch, no heavy-mediator image); it is not registered.",
    "M13 Part 1 zero-reconstruction audit reports clean = false only because the hits are the audit function's own name; "
    "the final Part 5 audit is CLEAN (0 hits, 0 bad imports).",
    "M14 benchmark 1B does not reproduce the Phase 3 polarized boundaries 0.263 / 0.96: the suppression boundary depends on "
    "the window Delta tau and no run is Kasner-trapped on the grid (worst-pixel definition 0.9488).",
    "M14 case B (U1, c = 5, Omega0 = 0.98) is a spike-punctured run whose constraint norms do not converge (orders 0.37 to -0.58); "
    "it is quoted as evidence of an under-resolved spike, not as a converged result.",
    "M14 is 1+1D (Gowdy T^3) plus ultralocal Bianchi IX: 3D twists and colliding spikes are not captured (3+1D unpolarized open).",
    "The v2.0 table head_to_head_M12 truncated the M11 verdict at 120 characters; v2.1 restores it from m11.headline.",
]
SOURCE_MODES = dict(V20["source_modes"])
SOURCE_MODES.update({
    "v2_0_registry": f"read-only snapshot {REL(P_V20)} (sha256 prefix {V20_SHA[:16]}), extracted from the v2.0 bundle; "
                     "byte-identical to the copies consumed by M13 and M14",
    "M13": f"source alias 'M13:<path>' = {REL(P_M13)} (sha256 prefix {M13_SHA[:16]}), JSON path after the colon",
    "M14": f"source alias 'M14:<path>' = {REL(P_M14)} (sha256 prefix {M14_SHA[:16]}), JSON path after the colon",
    "M0": f"source alias 'M0:<path>' = {REL(P_REC)} (Module 0, reconcile_m12_m13.py), JSON path after the colon",
    "derived": "source 'derived: <formula>' = computed in verify_v2_1_provenance.py from registered keys",
    "absent_from_workspace": "; ".join(SNAPSRC["absent_from_workspace"]),
})
ENV = {"python": platform.python_version(), "platform": f"{platform.system()} {platform.machine()} ({' '.join(platform.libc_ver())})"}
for mod in ("numpy", "scipy", "sympy", "mpmath", "matplotlib", "pypdf"):
    try:
        ENV[mod] = __import__(mod).__version__
    except Exception:
        ENV[mod] = "not installed"

gate("registry v2.1: every numeric metric finite, every metric with a source, no NaN strings",
     all((not isinstance(v, float)) or math.isfinite(v) for v in METRICS.values())
     and set(METRICS) == set(SOURCES)
     and not any(isinstance(v, str) and v.strip().lower() in BAD_STR for v in METRICS.values()),
     f"{len(METRICS)} metrics")


def fmt_val(v):
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, int):
        return str(v)
    return f"{float(v):.12g}"


def mdcell(x) -> str:
    return str(x).replace("|", "\\|")


def xc_rows_md():
    out = ["| # | group | check | values | max rel. diff | tolerance | note |", "|:---:|:---|:---|:---|:---:|:---:|:---|"]
    for r in XC:
        vals = "; ".join(f"{k} = {fmt_val(v)}" for k, v in r["values"].items())
        out.append(f"| {r['id']} | {mdcell(r['group'])} | {mdcell(r['name'])} | {mdcell(vals)} | {r['max_rel_diff']:.1e} | "
                   f"{r['tol']:.1e} | {mdcell(r['note'])} |")
    return out


def split_md_row(line: str):
    return [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]


# display gate: parse the rendered table text back and compare
parsed_bad = 0
for line in xc_rows_md()[2:]:
    cells = split_md_row(line)
    mrd_s, tol_s = cells[4], cells[5]
    if not (re.fullmatch(r"\d\.\de[+-]\d\d", mrd_s) and re.fullmatch(r"\d\.\de[+-]\d\d", tol_s)) or float(mrd_s) > float(tol_s):
        parsed_bad += 1
gate("cross-check table text: tolerance and max rel. diff printed with 2 significant figures, max rel. diff <= tolerance "
     "parsed row by row", parsed_bad == 0, f"{len(XC)} rows, {parsed_bad} violations")

# read-only discipline (12_ / 13_ untouched by v2.1)
try:
    gs = subprocess.run(["git", "status", "--porcelain", "--", "12_phase4b_fp2_audit", "13_phase4b_oh8_unpolarized_bkl"],
                        cwd=ROOT, capture_output=True, text=True, timeout=60)
    clean = gs.returncode == 0 and gs.stdout.strip() == ""
    det = "git status clean" if clean else gs.stdout.strip()[:120]
except Exception as e:  # pragma: no cover
    clean, det = False, f"git unavailable: {e}"
gate("12_ (M13) and 13_ (M14) folders unmodified (git status clean)", clean, det)

REG = dict(
    schema="v2_1_master_metrics/1",
    n_metrics=len(METRICS),
    layers={lay: sum(1 for v in LAYER.values() if v == lay) for lay in ("v2.0", "M13", "M14", "reconcile", "derived")},
    metrics=METRICS,
    sources=SOURCES,
    tables=TABLES,
    cross_checks=XC,
    gates=GATES,
    notes=NOTES,
    source_modes=SOURCE_MODES,
    environment=ENV,
    flatten_stats={"M13": {k: v for k, v in ST13.items()}, "M14": {k: v for k, v in ST14.items()},
                   "reconcile": {k: v for k, v in STREC.items()}},
)

# --------------------------------------------------------------------------------------------
# 8. SHA256SUMS and manifest
# --------------------------------------------------------------------------------------------
def tracked(paths):
    out = []
    for p in paths:
        p = Path(p)
        if p.is_file():
            out.append(p)
    return out


hash_files = []
hash_files += sorted(SNAP_DIR.rglob("*"))
for d, pats in ((D13, ["M13_fp2_full_nonlinear_audit.py", "M13_report_tables.py", "M13_report_template.md",
                       "REPORT_M13_FP2_FULL_AUDIT.md", "inputs/v2_master_metrics.json", "results/M13_results.json",
                       "results/M13_tables.md", "results/M13_log.txt"]),
                (D14, ["M14_OH8_unpolarized_bkl_ekpyrotic.py", "M14_report_tables.py", "M14_report_template.md",
                       "REPORT_M14_OH8_UNPOLARIZED_BKL.md", "inputs/v2_master_metrics.json", "inputs/M13_results.json",
                       "results/M14_results.json", "results/M14_tables.md", "results/M14_log.txt"])):
    hash_files += [d / x for x in pats]
# v2.1 sources, documentation and the committed outputs (the outputs are sealed again by the final provenance pass of
# reproduce_v2_1.py after the figures and the paper have been regenerated; this registry and the manifest are not hashed)
V21_FILES = ["reconcile_m12_m13.py", "verify_v2_1_provenance.py", "make_paper_figures_v2_1.py", "build_paper_v2_1.py",
             "paper_engine_v2_1.py", "reproduce_v2_1.py", "tools/extract_v2_0_bundle.py", "tools/regress_engine_v2_0.py",
             "README_REPRODUCE_V2_1.md", "CHANGELOG_V2_1.md", ".gitignore",
             "results/reconcile_m12_m13.json", "results/RECONCILE_M12_M13.md",
             "paper_v2_1_en.tex", "paper_v2_1_en.pdf", "paper_v2_1_en.md", "paper_v2_1_complete_th.md",
             "build/build_report.json", "build/figures_report.json", "build/engine_regression_v2_0.json"]
V21_GLOBS = [("templates", "*.tmpl"), ("figures", "fig*.pdf"), ("figures", "fig*.png"), ("build/engine_regression", "*"),
             ("build", "*__v2_0_part.pdf"), ("build", "*__v2_1_row.pdf")]
hash_files += [HERE / x for x in V21_FILES]
for d, pat in V21_GLOBS:
    hash_files += sorted((HERE / d).glob(pat))
missing = [x for x in V21_FILES if not (HERE / x).is_file()]
hash_files = [p for p in tracked(hash_files) if "__pycache__" not in p.parts]
HASHES = {REL(p): sha(p) for p in hash_files}
REG["checksums"] = HASHES
n_fig = sum(1 for p in HASHES if p.startswith("14_working_paper_v2_1/figures/fig"))
gate("every hashed source exists and is listed in SHA256SUMS.txt (v2.1 sources, documentation, the 9 figures and the outputs)",
     len(HASHES) >= 35 and not missing and n_fig == 18, f"{len(HASHES)} files" if not missing else f"missing {missing}")

n_ok = sum(g_["ok"] for g_ in GATES)
REG["n_gates"] = len(GATES)
REG["n_gates_ok"] = n_ok
OUT_REG.write_text(json.dumps(REG, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
OUT_SUM.write_text("".join(f"{h}  {p}\n" for p, h in sorted(HASHES.items())), encoding="utf-8")

L = []
L.append("# PROVENANCE MANIFEST — Working Paper v2.1 (auto-generated by `verify_v2_1_provenance.py`)")
L.append("")
L.append(f"- registry: **{len(METRICS)}** metrics, each with its source path (`v2_1_master_metrics.json` → `sources`); "
         f"layers: " + ", ".join(f"{k} {v}" for k, v in REG["layers"].items()))
L.append(f"- cross-phase consistency checks: **{N_XC}** ({N_INH} inherited from v2.0 and recomputed + {N_NEW} new "
         f"M12/M13/M14 checks), {sum(r['ok'] for r in XC)} passed")
L.append(f"- acceptance gates: **{len(GATES)}**, {n_ok} passed")
L.append("- no simulation was re-run: every value is read from the audited v2.0 registry, the M13 / M14 result files or "
         "the Module-0 reconciliation, and every cross-check is recomputed from those stored values")
L.append("")
L.append("## Source modes")
L.append("")
for k, v in SOURCE_MODES.items():
    L.append(f"- **{k}**: {v}")
L.append("")
L.append("## Acceptance gates")
L.append("")
L.append("| # | gate | ok | detail |")
L.append("|:---:|:---|:---:|:---|")
for i, g_ in enumerate(GATES, 1):
    L.append(f"| {i} | {mdcell(g_['name'])} | {'PASS' if g_['ok'] else 'FAIL'} | {mdcell(g_['detail'])} |")
L.append("")
L.append("## Cross-phase checks")
L.append("")
L.append("Max rel. diff = max_i |v_i − v_0| / |v_0| relative to the first value (absolute when v_0 = 0); both columns are "
         "printed with two significant figures.")
L.append("")
L += xc_rows_md()
L.append("")
L.append("## v2.1 corrections applied to inherited tables")
L.append("")
L.append("| table | row | column | before | after |")
L.append("|:---|:---|:---|:---|:---|")
for f in FIXLOG:
    L.append(f"| {mdcell(f['table'])} | {mdcell(f['row'])} | {mdcell(f['col'])} | {mdcell(f['before'])} | {mdcell(f['after'])} |")
L.append("")
L.append("## Auditor notes (anomalies and caveats, not hidden)")
L.append("")
for n in NOTES:
    L.append(f"- {n}")
L.append("")
L.append("## Flattening statistics (M13 / M14 / Module 0 → registry)")
L.append("")
for k, v in REG["flatten_stats"].items():
    vv = {kk: vv_ for kk, vv_ in v.items() if kk != "nan_string_paths"}
    L.append(f"- {k}: " + ", ".join(f"{kk} {vv_}" for kk, vv_ in vv.items())
             + (f"; NaN strings at {', '.join(v['nan_string_paths'])}" if v["nan_string_paths"] else ""))
L.append("")
L.append("## Environment")
L.append("")
L.append("```")
L.append(json.dumps(ENV, indent=1))
L.append("```")
L.append("")
L.append(f"## Hashed sources ({len(HASHES)} files; see SHA256SUMS.txt)")
L.append("")
for p, h in sorted(HASHES.items()):
    L.append(f"- `{p}`  `{h[:16]}…`")
OUT_MAN.write_text("\n".join(L) + "\n", encoding="utf-8")

bad = [g_["name"] for g_ in GATES if not g_["ok"]]
badx = [r["name"] for r in XC if not r["ok"]]
print(f"[verify v2.1] metrics {len(METRICS)} ({', '.join(f'{k} {v}' for k, v in REG['layers'].items())}); "
      f"cross-checks {sum(r['ok'] for r in XC)}/{N_XC} ({N_INH} inherited + {N_NEW} new); gates {n_ok}/{len(GATES)}; "
      f"hashed files {len(HASHES)}")
if bad or badx:
    for b in bad:
        print("  GATE FAIL:", b)
    for b in badx:
        print("  CHECK FAIL:", b)
    sys.exit(1)
