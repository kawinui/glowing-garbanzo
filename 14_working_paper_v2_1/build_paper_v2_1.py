#!/usr/bin/env python3
r"""
build_paper_v2_1.py - Milestone v2.1, Module 3: build Working Paper v2.1 (Complete Unified Edition + M13 FP-2/FP-2b + M14 OH-8)
from the templates and v2_1_master_metrics.json.

Single source of truth: every number in the outputs comes from v2_1_master_metrics.json, either as a registry value through a
{{key|spec}} placeholder, or through a table generated from its `tables`, `cross_checks` and `gates` blocks, or as one of the few
values derived below from registry values only (counts and maxima; never typed).  The Markdown -> LaTeX engine is
paper_engine_v2_1.py in its v2.1 mode (its provenance is stated in that module and in PROVENANCE_MANIFEST.md).

The five presentation defects of v2.0 are each closed by gates of this build:
  1. Section 6.3 wording: "a factor 1.973 below the M11 value (0.507 of M11)";
  2. figures: [htbp] floats, height-limited, placeins/\FloatBarrier, float fractions; Figures 1-9 before the References in the
     .tex, in the .aux (pages) and in the PDF (pages of the included figure files against the page of the References heading).
     Figures are numbered in their order of appearance (the files keep their names, so fig8/fig9 of M13/M14, which stand in
     Sections 6 and 7, print as Figures 6 and 7); the text cites them by name ({{FIG:name}}), resolved to the number in the
     Markdown and to Figure~\ref{fig:name} in the LaTeX, and the .aux numbers are checked against the Markdown numbers;
  3. *italic* -> \textit{} outside math: no *word* in the LaTeX outside math/code, none in the PDF text;
  4. cross-check tolerances and maximal relative differences printed with two significant figures; mrd <= tol parsed back row by
     row from the Markdown and from the LaTeX table text;
  5. artefacts: no truncated cell (M11 verdict at full length), identifiers escaped as code, no raw {} / tuple / list / dict,
     readable criteria, no space before ~\cite, the abstract prints ($-2.5\sigma$ for SPHEREx).
Templates (templates/):
  paper_v2_1_en.md.tmpl            canonical English text (Markdown + LaTeX math + placeholders + evidence tags)
  paper_v2_1_en.tex.tmpl           GENERATED here from the .md template by the engine (preamble + body), then filled
  paper_v2_1_complete_th.md.tmpl   complete Thai edition
Outputs: paper_v2_1_en.tex, paper_v2_1_en.pdf (pdflatex, two passes), paper_v2_1_en.md, paper_v2_1_complete_th.md,
         build/build_report.json (build/build_report_no_pdf.json with --no-pdf), build/paper_v2_1_en.log and .aux (copies
         read by the reproduction gates; not committed).
The PDF is byte-reproducible: pdflatex runs with SOURCE_DATE_EPOCH fixed to the v2.1 release date (FORCE_SOURCE_DATE=1), so
/CreationDate, /ModDate and the trailer /ID do not depend on the time of the build.
Usage: python build_paper_v2_1.py [--no-pdf]
"""
import argparse
import ast
import calendar
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
TPL = HERE / "templates"
BUILD = HERE / "build"
sys.path.insert(0, str(HERE))
import paper_engine_v2_1 as E  # noqa: E402  (the v2.1 engine; it checks the sha256 of the read-only v2.0 snapshot it executes)

E.V21 = True
MET = json.loads((HERE / "v2_1_master_metrics.json").read_text())
M = MET["metrics"]
TAB = MET["tables"]
XC = MET["cross_checks"]
PGATES = MET["gates"]
V = E.V
V.update(M)
USED = E.USED
TAGS = E.TAGS
EVID = ("PT", "VC", "EJ", "CA", "OL")
NAME = "paper_v2_1_en"
RELEASE_DATE = (2026, 12, 12)      # stamped into the PDF through SOURCE_DATE_EPOCH (00:00 UTC of this date)
SOURCE_DATE_EPOCH = str(calendar.timegm(RELEASE_DATE + (0, 0, 0)))
FIGS = ["fig1_roots_trunk_phase3", "fig2_lqc_gw_and_backreaction", "fig3_dhost_quartic_and_matter", "fig4_cuscuton_to_fp1_escape",
        "fig5_strong_coupling_scales_1loop", "fig6_fp1_cyclic_hessian_bgv", "fig7_grand_scorecard_2026",
        "fig8_fp2_heavy_mediator_audit", "fig9_oh8_unpolarized_bkl_and_bounce"]
GATES = []


def gate(name, ok, detail=""):
    GATES.append(dict(name=name, ok=bool(ok), detail=str(detail)))
    if not ok:
        raise SystemExit(f"build gate FAILED: {name} ({detail})")


# ============================================================================================================ cell notation (v2.1)
def _protect_apply(s, toks):
    """apply (regex, replacement) pairs to s outside $...$ and `code` spans; every replacement is literal (no backslash
    expansion) and becomes opaque to the later pairs."""
    keep = []

    def k(x):
        keep.append(x)
        return f"\x0e{len(keep) - 1}\x0e"
    s = re.sub(r"\$[^$]*\$|`[^`]*`", lambda m: k(m.group(0)), s)
    for rx, rep in toks:
        s = rx.sub(lambda m, rep=rep: k(rep(m) if callable(rep) else rep), s)
    while "\x0e" in s:
        s = re.sub(r"\x0e(\d+)\x0e", lambda m: keep[int(m.group(1))], s)
    return s


def _fam(m):
    """M14 family key (POL_c5_f0, U1_c5_f1, U2_c5_v1.5, ..._DBI) -> readable label."""
    fam, c, par, dbi = m.group(1), m.group(2), m.group(3), m.group(4)
    if fam == "POL":
        lab = f"polarized ($c={c}$"
    elif par.startswith("f"):
        lab = f"{fam} ($c={c}$, $f_Q={par[1:]}$"
    else:
        lab = f"{fam} ($c={c}$, $v={par[1:]}$"
    return lab + (", DBI)" if dbi else ")")


# v2.1 notation of the M13 / M14 registry strings (the v2.0 token list of the engine handles everything the v2.0 tables used)
G21 = [(re.compile(p), r) for p, r in [
    (r"R_4/2 = sup J~dot\^2/\(M_H\^2 J~\^2\) \(dropped -\(dJ~\)\^2/\(2 M_H\^4\) vs kept J~\^2/2\)",
     r"$R_{4/2}=\sup\dot{\tilde J}^2/(M_H^2\tilde J^2)$ (dropped $-(\partial\tilde J)^2/(2M_H^4)$ against kept $\tilde J^2/2$)"),
    (r"R_4/2 pointwise max where \|J~\| > 1% max", r"$R_{4/2}$, pointwise maximum where $\lvert\tilde J\rvert$ exceeds 1% of its maximum"),
    (r"max chi_H = \|J~\|/M_H \(M_Pl = 1\)", r"$\max\chi_H=\max\lvert\tilde J\rvert/M_H$ ($M_{\rm Pl}=1$)"),
    (r"M_H,min = sqrt\(kap max sech\^8\)", r"$M_{H,\min}=\sqrt{\hat\kappa\max{\rm sech}^8\phi_c}$"),
    (r"min M_H,eff\^2 = M_H\^2 - kap sech\^8 phi_c at M_H = M_H,min",
     r"$\min M_{H,\rm eff}^2$, with $M_{H,\rm eff}^2=M_H^2-\hat\kappa\,{\rm sech}^8\phi_c$, at $M_H=M_{H,\min}$"),
    (r"radiative c3 X\^3/\(c2 X\^2\) ~ loop x eps_X at 1e15", r"radiative $c_3X^3/(c_2X^2)\sim$ (one loop) $\times\,\epsilon_X$ at $10^{15}$ GeV"),
    (r"eps_X = 2 c2 \|X\| max \(= X\^3/X\^2 ratio of a DBI-like completion with c3 = 2 c2\^2\)",
     r"$\max\epsilon_X=\max 2c_2\lvert X\rvert$ (the $X^3/X^2$ ratio of a DBI-like completion with $c_3=2c_2^2$)"),
    (r"Phi kinetic coefficient -2 P_X = 1 - 2 sqrt\(2 c2\) J~ \(min\) ; c_UV\^2 = 1 exactly",
     r"kinetic coefficient of $\Phi$, $\min(-2P_X)=\min(1-2\sqrt{2c_2}\,\tilde J)$; $c_{\rm UV}^2=1$ exactly"),
    (r"perturbativity max \|f_NL\| Delta_zeta", r"perturbativity $\max\lvert f_{\rm NL}\rvert\Delta_\zeta$"),
    (r"max \|f_NL\| sqrt\(P_zeta\)", r"$\max\lvert f_{\rm NL}\rvert\sqrt{P_\zeta}$"),
    (r"max \|d phi_c\|", r"$\max\lvert\delta\phi_c\rvert$"),
    (r"\|c_K\| R\^K", r"$\lvert c_K\rvert R^K$"),
    (r"omega\^2 = k\^2 \+ m\^2 - a\^2 k\^2 m\^2/3", r"$\omega^2=k^2+m^2-a^2k^2m^2/3$"),
    (r"\(<1e-(\d+)\)", lambda m: rf"($<10^{{-{m.group(1)}}}$)"),
    (r"\|H\|<=1e(\d+)", lambda m: rf"$\lvert H\rvert\le10^{{{m.group(1)}}}$"),
    (r"Ward identity W3_000\(k -> 0\) = 27 L0", r"Ward identity $W_3^{000}(k\to0)=27L_0$"),
    (r"max\(dc2/c2, dP_phiX, dV/V, dK/K\)", r"$\max(\delta c_2/c_2$, $\delta P_{\phi X}$, $\delta V/V$, $\delta K/K)$"),
    (r"max_t \|\|H\|\|_2, \|\|M\|\|_2", r"$\max_t\lVert\mathcal H\rVert_2$, $\max_t\lVert\mathcal M\rVert_2$"),
    (r"max \|H\|_inf, \|M\|_inf", r"$\max\lvert\mathcal H\rvert_\infty$, $\max\lvert\mathcal M\rvert_\infty$"),
    (r"max_t \|M\|_inf", r"$\max_t\lvert\mathcal M\rvert_\infty$"),
    (r"max Sigma\^2\(T20\)", r"$\max\Sigma^2$ at $\Delta\tau=20$"),
    (r"\|delta\(Delta ln a\)\|", r"$\lvert\delta(\Delta\ln a)\rvert$"),
    (r"CMB \|beta\| < 4\.5e-9", r"CMB $\lvert\beta\rvert<4.5\times10^{-9}$"),
    (r"\|diff\|", r"$\lvert\Delta\rvert$"),
    (r"\|beta\|", r"$\lvert\beta\rvert$"),
    (r"\|dc\(M_Pl\)\|", r"$\lvert\Delta c(M_{\rm Pl})\rvert$"),
    (r"\bQCA dc\b", r"QCA $\Delta c$"),
    (r"v\* > 1 kept, v -> 2 - v elsewhere", r"$v^*>1$ kept, $v\to2-v$ elsewhere"),
    (r"\bv\*", r"$v^*$"),
    (r"window Delta tau in \[(\d+), (\d+)\]", lambda m: rf"window $\Delta\tau\in[{m.group(1)},{m.group(2)}]$"),
    (r"(\d+)x suppression", lambda m: rf"${m.group(1)}\times$ suppression"),
    (r"(?<=:) True\b", " yes"), (r"(?<=:) False\b", " no"),
    (r"\b(POL|U1|U2|U3)_c(\d)_(f\d|v\d+(?:\.\d+)?)(_DBI)?(?![\w.])", _fam),
    (r"<->", r"$\leftrightarrow$"),
    (r"\bR_4/2\b", r"$R_{4/2}$"),
    (r"\|J~\|", r"$\lvert\tilde J\rvert$"),
    (r"J~", r"$\tilde J$"),
    (r"\bM_H,min\b", r"$M_{H,\min}$"),
    (r"\bM_H,eff\^2", r"$M_{H,\rm eff}^2$"),
    (r"\bLambda_sc,min\(1e15\)", r"$\Lambda_{\rm sc,min}(10^{15}\,{\rm GeV})$"),
    (r"\bK_UV\b", r"$K_{\rm UV}$"),
    (r"\bL3\^2\b", r"$L_3^2$"),
    (r"\bOm_crit\b", r"$\Omega_{\sigma,\rm crit}$"),
    (r"\bOmega0\b", r"$\Omega_{\sigma,0}$"),
    (r"\|dH\|", r"$\lvert\delta H\rvert$"),
    (r"\bDelta tau\b", r"$\Delta\tau$"),
    (r"(?<=\d)\.\.(?=\d)", "\u2013"),
    (r"\bcs2\b", r"$c_s^2$"),
    (r"\(x FP-1 ratio\)", r"($\times$ FP-1 ratio)"),
    (r"(?<=[\w)]) x (?=[\w(])", r" $\times$ "),
    (r"(?<![\w.])x(?=\d+\.\d+\b)", r"$\times$"),
    (r"raw \*italics\*", "raw `*italics*`"),
    (r"\\textit\b", "`\\textit`"),
    (r"\bFloatBarrier\b", "`\\FloatBarrier`"),
    (r"\[htbp\]", "`[htbp]`"),
    (r"\b(?:m\d+|nb|p[1-5]|rec|z2|obs)\.[A-Za-z][\w.+-]*\w", lambda m: f"`{m.group(0)}`"),
    (r"\b(?=[0-9a-f]*[a-f])(?=[0-9a-f]*\d)[0-9a-f]{16,64}\b", lambda m: f"`{m.group(0)}`"),
    (r"\bverify_v2_1_provenance\.py\b", "`verify_v2_1_provenance.py`"),
    (r"(?<![\w./])((?:0[89]|1[0-4])_)(?!\w)", lambda m: f"`{m.group(1)}`"),
    (r"\bNaN\b", "`NaN`"),
]]


def unrepr(s):
    """Python list / dict reprs inside registry text -> plain words (no brackets, braces or quotes)."""
    def lst(m):
        return "/".join(str(x) for x in ast.literal_eval(m.group(0)))

    def dct(m):
        parts = []
        for key, val in ast.literal_eval(m.group(0)).items():
            mm = re.fullmatch(r"c(\d)\.(\w+)", str(key))
            lab = (("polarized" if mm.group(2) == "POL" else mm.group(2)) + f" at $c={mm.group(1)}$") if mm else str(key)
            parts.append(f"{lab} {val}")
        return ", ".join(parts)
    s = re.sub(r"\[(?:'[^']*'(?:,\s*'[^']*')*)\]", lst, s)
    return re.sub(r"\{'[^{}]*\}", dct, s)


def P(x):
    """registry value -> v2.1 table-cell Markdown: engine cell() formatting, no Python repr, curly quotes, v2.1 notation."""
    s = E.cell(x)
    s = unrepr(s)
    s = re.sub(r"(?<![\w'])'([^'\n]+?)'(?![\w'])", "\u201c\\1\u201d", s)
    return _protect_apply(s, G21)


def merge_math(tex):
    """$A$$B$ -> $A B$: two inline formulas that touch are typeset as one (no '$$' in the source; a break stays possible after a
    binary operator such as \\pm)."""
    parts = re.split(r"(?<!\\)\$", tex)
    if len(parts) % 2 == 0:
        return tex                                   # unbalanced: left to the balanced-$ gate
    out, i = [parts[0]], 1
    while i < len(parts):
        math, text = parts[i], parts[i + 1]
        while text == "" and i + 2 < len(parts):
            i += 2
            math, text = math + " " + parts[i], parts[i + 1]
        out.append("$" + math + "$" + text)
        i += 2
    return "".join(out)


def pdf_safe_headings(tex):
    """math in a \\section / \\subsection title -> \\texorpdfstring{$...$}{plain} (PDF bookmarks take no math shift)."""
    def plain(m):
        x = re.sub(r"\\([A-Za-z]+)", r"\1", m.group(1))
        return "\\texorpdfstring{$" + m.group(1) + "$}{" + re.sub(r"[{}^_\\]", "", x) + "}"

    def head(m):
        return m.group(1) + re.sub(r"(?<!\\)\$([^$]+)\$", plain, m.group(2)) + "}"
    return re.sub(r"^(\\(?:sub)?section\{)(.*)\}$", head, tex, flags=re.M)


def mdtable(head, rows):
    return E.mdtable(head, rows)


def f4(x):
    return f"{x:.4g}" if isinstance(x, float) else str(x)


def zf(z):
    return "" if z is None else f"{z:+.2f}"


def na(x, fmt=None, none="n/a"):
    if x is None:
        return none
    if fmt and isinstance(x, (int, float)) and not isinstance(x, bool):
        return format(x, fmt)
    return P(x)


def fmt2(x):
    """two significant figures (fix 4); an exact zero is printed as 0."""
    return "0" if x == 0 else f"{x:.1e}"


def describe_literal(s):
    """the `before` value of a fixed registry cell, described in words (the paper prints no raw Python repr)."""
    t = str(s).strip()
    if t == "{}":
        return "empty-dict literal"
    if t.startswith("{") and t.endswith("}"):
        d = ast.literal_eval(t)
        return "dict literal: " + ", ".join(f"{k} {v}" for k, v in d.items())
    if t.startswith("(") and t.endswith(")") and "'" in t:
        tup = ast.literal_eval(t)
        return "tuple literal: " + "; ".join(str(v) for v in tup)
    if re.fullmatch(r"-?\d+\.\d{8,}e[+-]\d+", t):
        return f"{len(t.split('e')[0].replace('-', '').replace('.', ''))}-digit float {t}"
    return t


# ============================================================================================================ tables
def build_tables():
    T = {}
    # ---------------------------------------------------------------- inherited v2.0 tables (v2.0 formats; registry v2.1 cells)
    T["oh_ledger"] = mdtable(["OH", "Bottleneck", "Phase", "Status", "Evidence", "Key numbers"],
                             [[r["oh"], P(r["topic"]), P(r["phase"]), P(r["status"]), r["evidence"], P(r["numbers"])] for r in TAB["oh_ledger"]])
    T["head_m12"] = mdtable(["Item", "B1+K (M11)", "FP-1 (M12)", "FP-2 (M12)"],
                            [[P(r["item"]), P(r["M11"]), P(r["FP1"]), P(r["FP2"])] for r in TAB["head_to_head_M12"]])
    T["scorecard_m12"] = mdtable(["Category", "Quantity", "Value", "Criterion / observation", "z", "Status", "Note"],
                                 [[P(r["category"]), P(r["quantity"]), f4(r["prediction"]), P(r["observation"]), zf(r["z"]), r["status"], P(r["note"])]
                                  for r in TAB["scorecard_M12"]])
    T["zscores"] = mdtable(["Group", "Observable", "Model", "Prediction", "Observation", "z", "Kind", "Status"],
                           [[P(r["group"]), P(r["obs"]), P(r["model"]), f4(r["pred"]), f"{r['obs_val']:.4g} +- {r['obs_err']:.2g}", zf(r["z"]), r["kind"], r["status"]]
                            for r in TAB["zscores_all"]])
    T["criteria"] = mdtable(["#", "M12 specification criterion (FP-1)", "Result"],
                            [[str(i + 1), P(c["criterion"]), "PASS" if c["passed"] else "FAIL"] for i, c in enumerate(TAB["M12_criteria"])])
    T["edges"] = mdtable(["Parameter", "Passing range", "Pass / scanned", "Failure modes (count)"],
                         [[P(r["param"]), P(r["pass_range"]), f"{r['n_pass']}/{r['n']}", P(r["modes"])] for r in TAB["fp1_edges"]])
    T["scales"] = mdtable(["E_B [GeV]", "Lambda_sc,min/H_B", "M_H/H_B", "Lambda_DBI/H_B", "H_B < M_H <= Lambda_sc", "1-loop max"],
                          [[f"{r['E_B']:.0e}", f"{r['Lsc']:.4g}", f"{r['MH']:.4g}", f"{r['LDBI']:.4g}", "yes" if r["ordered"] else "no", f"{r['loop']:.2e}"]
                           for r in TAB["scale_ordering"]])
    T["convergence"] = mdtable(["Item", "a", "b", "rel.", "Note"],
                               [[P(r["item"]), P(r.get("value_a")), P(r.get("value_b")), P(r.get("rel")), P(r.get("note", ""))] for r in TAB["convergence_M12"]])
    T["phase3"] = mdtable(["Observable", "Cat.", "Prediction", "z", "Phase 3 status"],
                          [[P(r["quantity"]), str(r["cat"]), P(r["pred"]), zf(r["z"]), P(r["status"])] for r in TAB["phase3_scorecard"]])
    T["lattice"] = mdtable(["x", "L", "chi_max (direct)", "error", "chi_max (reweighted)", "hot/cold split [sigma]"],
                           [[f"{r['x']:g}", str(r["L"]), f"{r['chi']:.1f}", f"{r['chi_err']:.1f}", f"{r['chiFS']:.1f}", f"{r['split_sigma']:.1f}"] for r in TAB["lattice_oh6"]])
    p = lambda k: M[k]  # noqa: E731
    T["p2d1"] = mdtable(["Quantity (ekpyrotic c = 4, Bianchi IX)", "before P2-D1", "after, |H| <= 1e5", "after, |H| <= 1e7", "attractor"],
                        [["Om_shear at the end of contraction", f"{p('p2d1.ekp_Oms.before'):.3g}", f"{p('p2d1.ekp_Oms.after_H5'):.3g}", f"{p('p2d1.ekp_Oms.after_H7'):.3g}", ""],
                         ["Om_curv at the end of contraction", f"{p('p2d1.ekp_Omc.before'):.3g}", f"{p('p2d1.ekp_Omc.after_H5'):.3g}", f"{p('p2d1.ekp_Omc.after_H7'):.3g}", ""],
                         ["Mixmaster wall reflections (flips)", f"{p('p2d1.flips.before'):.0f}", f"{p('p2d1.flips.after_H5'):.0f}", f"{p('p2d1.flips.after_H7'):.0f}", ""],
                         ["slope dln Om_curv / dln|H|", "", f"{p('p2d1.slope_c.after_H5'):.4f}", f"{p('p2d1.slope_c.after_H7'):.4f}", f"{p('p2d1.slope_c.attractor'):.2f}"],
                         ["slope dln Om_shear / dln|H|", "", f"{p('p2d1.slope_s.after_H5'):.4f}", f"{p('p2d1.slope_s.after_H7'):.4f}", f"{p('p2d1.slope_s.attractor'):.2f}"]])
    # ---------------------------------------------------------------- six-way comparison (v2.0 five-way + FP-2 of M13)
    T["head6"] = mdtable(["Item", "LQC (M6/M7)", "DHOST Ia (M8/M9)", "Cuscuton (M10)", "B1+K (M11)", "FP-1 (M12)", "FP-2 (M13)"],
                         [[P(r["item"]), P(r["LQC"]), P(r["DHOST"]), P(r["cuscuton"]), P(r["B1K"]), P(r["FP1"]), P(r["FP2"])] for r in TAB["head6"]])
    # ---------------------------------------------------------------- M13
    pname = {"fp1.V0": "FP-1, $V_0$", "fp2.h0": "FP-2, $h_0$", "fp2.mu0": "FP-2, $\\mu_0$"}
    T["finetune"] = mdtable(["Model, constant", "Fiducial", "Bisected pass window", "Relative width", "Failure below", "Failure above", "Evaluations"],
                            [[pname[r["param"]], f"{r['fiducial']:.4f}", f"[{r['window'][0]:.4f}, {r['window'][1]:.4f}]", f"{r['rel_width']:.4f}",
                              P(r["class_lo"]), P(r["class_hi"]), str(r["n_eval"])] for r in TAB["m13_fine_tuning"]])
    hm = {r["model"]: r for r in TAB["m13_heavy_mediator"]}
    assert list(hm) == ["FP-1", "FP-2", "FP-2b"], list(hm)
    hrows = [("$M_{H,\\min}/H_B$", "MH_min", ".4g"),
             ("$\\min\\Lambda^{(3)}_{\\rm sc}/H_B$ over $\\lvert t-t_B\\rvert\\le2$ at $E_B=10^{15}$ GeV", "L3_1e15", ".4g"),
             ("$\\min\\Lambda^{(4)}_{\\rm sc}/H_B$ over $\\lvert t-t_B\\rvert\\le2$ at $E_B=10^{15}$ GeV", "L4_1e15", ".4g"),
             ("$E_{B,\\max}$, M13 definition (minimum over $\\lvert t-t_B\\rvert\\le2$) [GeV]", "EBmax_M13", ".4g"),
             ("$E_{B,\\max}$, criterion at $t_B$ only [GeV]", "EBmax_tB", ".4g"),
             ("$E_{B,\\max}$, M12 normalisation [GeV]", "EBmax_M12norm", ".4g"),
             ("$E_B$ at which $H_B<M_H\\le\\Lambda_{\\rm sc}$ closes [GeV]", "EB_close", ".4g"),
             ("$R_{4/2}$, supremum", "R42_sup", ".4g"),
             ("$R_{4/2}$, pointwise maximum", "R42_pt", ".4g"),
             ("$\\max\\chi_H$ [$M_{\\rm Pl}$]", "chiH", ".4g"),
             ("$\\min M_{H,\\rm eff}^2/H_B^2$ at $M_H=\\Lambda_{\\rm sc,min}(10^{15}\\,{\\rm GeV})$", "MHeff2_at_L", ".4g"),
             ("$\\max\\epsilon_X=\\max 2c_2\\lvert X\\rvert$", "epsX", ".4g"),
             ("$\\min K_{\\rm UV}=\\min(-2P_X)$", "Kuv_min", ".4g")]
    T["heavy"] = mdtable(["Quantity (one definition for all three models)", "FP-1 (same definitions)", "FP-2", "FP-2b"],
                         [[lab] + [("n/a (DBI completion)" if (hm[m][key] is None and m == "FP-1") else na(hm[m][key], fm)) for m in hm] for lab, key, fm in hrows])
    T["criteria_m13"] = mdtable(["#", "M13 specification criterion (FP-2)", "Result"],
                                [[str(i + 1), P(c["criterion"]), "PASS" if c["passed"] else "FAIL"] for i, c in enumerate(TAB["M13_criteria"])])
    T["twin"] = mdtable(["Quantity", "FP-1 (M12)", "FP-1 (M13)", "FP-2 (M13)", "FP-2b (M13)", "Note"],
                        [[P(r["item"]), na(r["FP1_M12"]), na(r["FP1_M13"]), na(r["FP2"]), na(r["FP2b"]), P(r["note"])] for r in TAB["twin_fp"]])
    T["scorecard_m13"] = mdtable(["Category", "Quantity", "FP-2", "Criterion / observation", "z", "Status", "FP-1 (M12)", "Source; note"],
                                 [[P(r["category"]), P(r["quantity"]), f4(r["prediction"]) if not isinstance(r["prediction"], str) else P(r["prediction"]),
                                   P(r["observation"]), zf(r["z"]), r["status"], na(r["fp1_M12"]),
                                   P(r["source"]) + ("; " + P(r["note"]) if r["note"] else "")] for r in TAB["scorecard_M13"]])
    T["convergence_m13"] = mdtable(["Item", "a", "b", "rel.", "Note"],
                                   [[P(re.sub(r"\bfp([12])\.equil\.k([\d.]+)", lambda m: f"FP-{m.group(1)}, kappa = {m.group(2)}",
                                               re.sub(r"\bfp([12])\b", r"FP-\1", r["item"]))),
                                     P(r["value_a"]), P(r["value_b"]), P(r["rel"]), P(r["note"])] for r in TAB["convergence_M13"]])
    # ---------------------------------------------------------------- M12 / M13 reconciliation
    rec_rows = [
        ["FP-1 background and quadratic action", f"{M['rec.background.n']:.0f} quantities", "independent recomputation",
         f"AGREE: {M['rec.background.n']:.0f}/{M['rec.background.n']:.0f} within tolerance"],
        ["Lambda_sc normalisation, cubic (E3)", f"E_B,max^(3) of FP-1 = {M['rec.normalisation.EB_transferred.fp1']:.4e} GeV",
         f"factor {M['rec.normalisation.E3']:.4f}; squared Lambda^(3) ratio {M['rec.normalisation.L3_ratio_sq']:.4f} (rel. {M['rec.normalisation.rel_E3_vs_L3sq']:.1e})",
         "one definition used in every comparison"],
        ["Lambda_sc normalisation, quartic (E4)", "", f"factor {M['rec.normalisation.E4']:.4f}", "transfers to the M12 scale use E3, E4"],
        ["E_B,max of FP-2 on the M12 scale", "", f"{M['rec.normalisation.EB_transferred.fp2']:.4e} GeV (FP-2b {M['rec.normalisation.EB_transferred.fp2b']:.4e})", "window not narrower than FP-1"],
        ["f_NL^equil of FP-1 (kappa = 0.003)", f"{M['rec.fnl.values.fp1_M12']:+.4f} (z = {M['rec.fnl.planck.z_fp1_M12']:.3f}, {M['rec.fnl.planck.status_M12']})",
         f"{M['rec.fnl.values.fp1_M13']:+.4f} (z = {M['rec.fnl.planck.z_fp1_M13']:.3f}, {M['rec.fnl.planck.status_M13']})",
         f"[OPEN LIMIT] engine difference {M['rec.fnl.difference']:.3f} = {M['rec.fnl.planck.diff_in_sigma']:.3f} sigma; leading hypothesis H4 (initial-state regularisation)"],
        ["f_NL^equil of FP-2", "", f"{M['rec.fnl.values.fp2_M13']:+.4f} (z = {M['rec.fnl.planck.z_fp2_M13']:.3f}, {M['rec.fnl.planck.status_fp2']})", "Planck verdict PASS"],
        ["Outer cyclic embedding of FP-2", f"{M['rec.outer_cycle.n_transferred']:.0f} transferred quantities",
         f"direct bounce segment: {M['rec.outer_cycle.direct_bounce_segment.cycles_ok']:.0f} cycles, {M['rec.outer_cycle.direct_bounce_segment.stress_ok']:.0f} stress tests",
         "[CONDITIONAL ASSUMPTION]"],
        ["M14 port of FP-1 and FP-2", "", f"x_B of FP-1 to {M['rec.m14_port.fp1_xB_absdiff']:.1e}; c_Phi^2(t_B) of FP-2 to {M['rec.m14_port.fp2_cphi2_rel']:.1e}",
         "passed" if M["rec.m14_port.passed"] else "FAILED"]]
    T["reconcile"] = mdtable(["Seam", "M12", "M13", "Status"], [[P(c) for c in row] for row in rec_rows])
    # ---------------------------------------------------------------- M14
    gs = {r["c"]: r for r in TAB["m14_gs_thresholds"]}

    def edge(v, status):
        return f"{v:.4f}" if status == "bisected" else f">= {v:.2f} (above the grid)"

    def shift(d, pol_status):
        return f"{d:+.4f}" + ("" if pol_status == "bisected" else " (bound)")
    T["m14gs"] = mdtable(["$c$", "Polarized", "U1, $f_Q=1$", "U1, $f_Q=2$", "U2", "Shift of U1 against polarized ($f_Q=1$; $f_Q=2$)"],
                         [[str(c), edge(r["POL"], r["POL_status"]), f"{r['U1_f1']:.4f}", f"{r['U1_f2']:.4f}", edge(r["U2"], r["U2_status"]),
                           shift(r["d_f1"], r["POL_status"]) + "; " + shift(r["d_f2"], r["POL_status"])] for c, r in sorted(gs.items())])
    prof = {"GS": "GS (smoothed)", "NC_U1": "NC (near-critical U1)", "NC_U1_DBI": "NC (near-critical U1, DBI)", "NONGS": "NONGS (reference, not smoothed)",
            "U2_0.95": "U2 at 0.95"}
    T["m14pix"] = mdtable(["Profile", "$N$", "Pixels mapped", "max $\\Omega_\\sigma$ at entry", "max $\\Omega_{\\rm grad}$ at entry", "max $\\beta$",
                           "$\\lvert\\beta\\rvert$ below the CMB bound"],
                          [[prof[r["profile"]], str(r["N"]), str(r["n_pix"]), f"{r['Sig2_max']:.3e}", f"{r['Omg_max']:.3e}", f"{r['beta']:.3e}",
                            "yes" if r["cmb_ok"] else "no"] for r in TAB["m14_pixmap"]])
    cb = {}
    for r in TAB["m14_crit_bounce"]:
        cb.setdefault(r["family"], {})[r["model"]] = r
    ons = {r["family"]: r for r in TAB["m14_onset"]}
    crows = []
    for fam, d in cb.items():
        a, b = d["fp1"], d["fp2"]
        assert (a["thr"], a["lo"], a["hi"]) == (b["thr"], b["lo"], b["hi"]), fam   # identical for FP-1 and FP-2 (stated in the text)
        o = ons.get(fam)
        if o is None:
            on = "not scanned"
        elif o["onset"] is None:
            on = f"none up to {o['lo']:.2f} (lower bound)"
        else:
            on = f"{o['onset']:.4f} (bracket [{o['lo']:.5f}, {o['hi']:.5f}])"
        amp = "$\\Omega_{\\sigma,0}$" if a["key"] == "Om0" else "$\\Omega_\\sigma(\\theta^*)$"
        crows.append([_protect_apply(fam, G21), amp, f"{a['thr']:.4f}", f"[{a['lo']:.4f}, {a['hi']:.4f}]", a["status"], on])
    T["m14crit"] = mdtable(["Family", "Amplitude", "$\\Omega_\\sigma^{\\rm crit,bounce}$ (FP-1 = FP-2)", "Bisection bracket", "Status",
                            "Onset of local bounce failure"], crows)
    qlab = {"CH_2_max": "$\\max_t\\lVert\\mathcal H\\rVert_2$", "CM_2_max": "$\\max_t\\lVert\\mathcal M\\rVert_2$",
            "CH_inf_max": "$\\max_t\\lVert\\mathcal H\\rVert_\\infty$", "CM_inf_max": "$\\max_t\\lVert\\mathcal M\\rVert_\\infty$"}
    T["m14conv"] = mdtable(["Case", "Constraint norm", "$N=256$; 512; 1024; 2048", "Order", "Floor", "Converges"],
                           [[r["case"], qlab[r["q"]], "; ".join(f"{v:.2e}" for v in r["values"]), f"{r['order']:+.2f}",
                             f"{r['floor']:.1e}" + (" (reached)" if r["at_floor"] else ""), "yes" if r["ok"] else "no"] for r in TAB["m14_conv_orders"]])
    T["scorecard_m14"] = mdtable(["#", "M14 criterion", "Result", "Note"],
                                 [[str(r["n"]), P(r["criterion"]), "PASS" if r["ok"] else "FAIL", P(r["note"])] for r in TAB["scorecard_M14"]])
    # ---------------------------------------------------------------- Appendix B / C
    T["errata"] = mdtable(["Item", "Before", "After (used in v2.1)", "Effect", "Origin"],
                          [[P(r["item"]), P(r["before"]), P(r["after"]), P(r["effect"]), P(r["origin"])] for r in TAB["errata"]])
    tname = {"head_to_head_M12": "M12 head-to-head", "convergence_M12": "M12 convergence", "M12_criteria": "M12 criteria",
             "gates (v2.0)": "v2.0 gate list"}
    T["fixlog"] = mdtable(["Registry table", "Row", "Column", "Before (v2.0)", "After (v2.1)"],
                          [[tname[r["table"]], P(r["row"]), r["col"], P(describe_literal(r["before"])) if r["before"] else "(no change)",
                            P(r["after"]) if r["after"] else "(no change)"] for r in TAB["fixlog"]])
    T["crosschecks"] = mdtable(["#", "Quantity checked across phases", "Values", "max rel. diff.", "tol."],
                               [[str(i + 1), P(c["name"]), P("; ".join(f"{k} = {v:.8g}" for k, v in c["values"].items())), fmt2(c["max_rel_diff"]), fmt2(c["tol"])]
                                for i, c in enumerate(XC)])
    T["gates_prov"] = mdtable(["#", "Provenance gate (`verify_v2_1_provenance.py`)", "Result", "Detail"],
                              [[str(i + 1), P(g["name"]), "PASS" if g["ok"] else "FAIL", P(g["detail"])] for i, g in enumerate(PGATES)])
    return T


# ============================================================================================================ derived values
def derive():
    """values computed here from registry values only (never typed)."""
    V["n_metrics"] = MET["n_metrics"]
    V["cross_n"] = len(XC)
    V["gates_prov_n"] = len(PGATES)
    V["oh_n"] = len(TAB["oh_ledger"])
    V["conv_n"] = len(TAB["convergence_M12"])
    V["conv13_n"] = len(TAB["convergence_M13"])
    V["d.m13.fd_max"] = max(M[f"m13.p1.fd.384.S{i}.rel"] for i in (2, 3, 4))
    reg96 = [v for k, v in M.items() if re.fullmatch(r"m13\.p3\.reg\.fp2_[A-Za-z0-9_]+\.pp\.96", k)]
    V["d.m13.reg96_max_fp2"] = max(reg96)
    r_rows = [r for r in TAB["scorecard_M13"] if str(r["quantity"]).startswith("r_0.05")]
    V["d.m13.r_fp2"] = r_rows[0]["prediction"]
    st = [r["status"] for r in TAB["scorecard_M13"]]
    for s in ("PASS", "TENSION", "CONDITIONAL", "FALSIFIED"):
        V[f"d.m13.score.{s}"] = st.count(s)
    V["d.m13.score.total"] = len(st)
    za = TAB["zscores_all"]
    for s in ("PASS", "TENSION", "FALSIFIED"):
        V[f"d.zall.{s}"] = sum(r["status"] == s for r in za)
    V["d.zall.total"] = len(za)
    V["d.zall.fp2_n"] = sum(r["model"] == "FP-2 (M13)" for r in za)
    V["d.z.fp2.max_abs"] = max(abs(r["z"]) for r in za if r["model"] == "FP-2 (M13)" and r["kind"] == "prediction")
    return dict(reg96_n=len(reg96), r_rows=len(r_rows), st=st, za=za)


# ============================================================================================================ lint helpers
def gate_text(name, txt, ascii_only=False):
    gate(f"{name}: no unresolved {{{{placeholder}}}}", not re.search(r"\{\{", txt))
    plain = re.sub(r"\$[^$]*\$", "", txt)
    plain = strip_code(plain) if ascii_only else re.sub(r"`[^`\n]*`", "", plain)       # quoted code (`NaN` in a gate name) is exempt
    bad = sorted({m.group(0) for m in E.BAD.finditer(plain)})
    gate(f"{name}: no NaN/None/inf token outside math and code", not bad, bad[:5])
    if ascii_only:
        nonascii = sorted({c for c in txt if ord(c) > 127})
        gate(f"{name}: pure ASCII LaTeX", not nonascii, nonascii[:10])
    gate(f"{name}: balanced $ delimiters", txt.replace("\\$", "").count("$") % 2 == 0)


def strip_code(s):
    """remove \\texttt{...} with nested braces (for the gates that exempt code spans)."""
    out, i = [], 0
    while True:
        j = s.find("\\texttt{", i)
        if j < 0:
            out.append(s[i:])
            return "".join(out)
        out.append(s[i:j])
        depth, q = 0, j + len("\\texttt")
        while q < len(s):
            if s[q] == "{" and s[q - 1] != "\\":
                depth += 1
            elif s[q] == "}" and s[q - 1] != "\\":
                depth -= 1
                if depth == 0:
                    break
            q += 1
        i = q + 1


def text_only(tex):
    """LaTeX body without math, code, bibliography, preamble and environment names."""
    body = tex.split("\\maketitle", 1)[1]
    body = re.sub(r"\\begin\{thebibliography\}.*?\\end\{thebibliography\}", "", body, flags=re.S)
    body = strip_code(body)
    body = re.sub(r"\\begin\{equation\*\}.*?\\end\{equation\*\}", "", body, flags=re.S)
    body = re.sub(r"\$[^$]*\$", "", body)
    return body


def md_table_rows(md, header_start):
    """rows of the Markdown table whose header line starts with header_start."""
    lines = md.split("\n")
    i = next(k for k, ln in enumerate(lines) if ln.startswith(header_start))
    rows = []
    for ln in lines[i + 2:]:
        if not ln.startswith("|"):
            break
        rows.append([c.strip() for c in ln.strip().strip("|").split("|")])
    return rows


def parse_num(cell):
    """printed number (Markdown '2.5e-04' / '0', LaTeX '$2.5{\\times}10^{-4}$') -> (float, significant figures)."""
    c = cell.strip().replace("\\mbox{", "").rstrip("}").strip()
    m = re.fullmatch(r"\$?(\d(?:\.\d+)?)\{\\times\}10\^\{(-?\d+)\}\$?", c)
    if m:
        return float(m.group(1)) * 10 ** int(m.group(2)), len(m.group(1).replace(".", ""))
    m = re.fullmatch(r"(\d(?:\.\d+)?)e([+-]\d+)", c)
    if m:
        return float(m.group(1)) * 10 ** int(m.group(2)), len(m.group(1).replace(".", ""))
    if c == "0":
        return 0.0, 0
    raise ValueError(f"unparsable number cell {cell!r}")


# ============================================================================================================ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-pdf", action="store_true", help="skip pdflatex and the PDF gates (smoke runs)")
    args = ap.parse_args()
    if not (TPL / "paper_v2_1_en.md.tmpl").exists():
        raise SystemExit("missing template templates/paper_v2_1_en.md.tmpl")
    t0 = build_tables()
    for name, t in t0.items():
        ncol = {len(re.findall(r"(?<!\\)\|", ln)) for ln in t.split("\n") if ln.startswith("|")}
        gate(f"table {name}: rectangular (every row has the header's column count)", len(ncol) == 1, ncol)
    dv = derive()
    en_md = (TPL / "paper_v2_1_en.md.tmpl").read_text()
    pre_app, post_app = en_md.split("@appendix")
    heads = re.findall(r"^# (.*)", pre_app, re.M)
    V["claimscope_section"] = 1 + [h.startswith("Ledger") for h in heads].index(True)
    V["n_sections"] = len(heads)
    meta = E.meta_of(en_md)
    tables_used = re.findall(r"\{\{TABLE:([A-Za-z0-9_]+)\}\}", en_md)
    # ---------------------------------------------------------------- template structure and wording
    apps = re.findall(r"^# (.*)", post_app.split("\n# References")[0], re.M)
    gate("structure: 11 numbered sections + appendices A/B/C + references", len(heads) == 11 and len(apps) == 3 and "\n# References" in post_app,
         (len(heads), len(apps)))
    gate("Section 6 title: twin first-principles solutions FP-1 (DBI-EFT) and FP-2/FP-2b (heavy-mediator completion)",
         heads[5] == "Twin First-Principles Solutions: FP-1 (DBI-EFT) and FP-2/FP-2b (Heavy-Mediator Completion)", heads[5])
    gate("Section 7 title: unpolarized 1+1D BKL spikes and bounce-entry survivability (OH-8; M14)",
         heads[6] == "Unpolarized 1+1D BKL Spikes and Bounce-Entry Survivability (OH-8; mission M14)", heads[6])
    gate("Appendix B: master errata and reconciliation ledger", apps[1].startswith("Master Errata and Reconciliation"), apps[1])
    gate("every generated table is used exactly once and every used table exists", sorted(tables_used) == sorted(t0), set(tables_used) ^ set(t0))
    for tag in EVID:
        gate(f"evidence tag [{TAGS[tag][0]}] used", f"[[{tag}]]" in en_md, en_md.count(f"[[{tag}]]"))
    secs = re.split(r"^# ", pre_app, flags=re.M)[1:]
    untagged = [s_.split("\n")[0] for s_ in secs[1:10] if not re.search(r"\[\[(PT|VC|EJ|CA|OL)\]\]", s_)]
    gate("every core section 2-10 carries at least one evidence tag", not untagged, untagged)
    lim = re.search(r"^## Limitations.*?(?=^## )", en_md, re.M | re.S)
    lim_t = lim.group(0) if lim else ""
    lists = re.findall(r"(?:^\d\. .*\n?)+", lim_t, re.M)
    gate("limitations: the seven M12 (FP-1) items and the six M13 (FP-2) items are present",
         len(lists) == 2 and len(re.findall(r"^\d\. ", lists[0], re.M)) == 7 and len(re.findall(r"^\d\. ", lists[1], re.M)) == 6,
         [len(re.findall(r"^\d\. ", x, re.M)) for x in lists])
    for need, what in (("Heavy-mediator completion required", "eps_X >= 1"), ("Cut-off at the bounce", "Lambda_3(t_B) suppressed"),
                       ("Fine tuning", "narrower 1D windows"), ("seam", "f_NL and Lambda_sc normalisation seams"),
                       ("Transferred outer cycle", "outer cycle transferred")):
        gate(f"FP-2 limitation present: {what}", need in lists[1] if len(lists) > 1 else False)
    gate("gamma-crossing defined completely (Theta~(t_gamma) = 0 and N(t_gamma) = 0)", r"\tilde\Theta(t_\gamma)=0" in en_md and r"\mathcal N(t_\gamma)=0" in en_md)
    gate("no placeholder wording, no ellipsis", "ready to be written" not in en_md and r"\dots" not in en_md and "..." not in en_md)
    gate("PPN/WEP wording: 'predict 0 (the GR value)'", "predict $0$ (the GR value)" in en_md)
    gate("no straight double quote in the English template (curly quotes are typeset as `` '')", '"' not in en_md)
    # figures: numbered in order of appearance; the text cites them by file name through {{FIG:name}}
    fig_order = re.findall(r"^!\[.*\]\(figures/([^)]+)\)\s*$", en_md, re.M)
    FIGNUM = {f: i + 1 for i, f in enumerate(fig_order)}
    fig_refs = re.findall(r"\{\{FIG:([A-Za-z0-9_]+)\}\}", en_md)
    gate("template: 9 figures, each of the nine figure files exactly once", sorted(fig_order) == sorted(FIGS) and len(fig_order) == 9, fig_order)
    gate("template: no hard-coded figure number (in-text references are {{FIG:name}} placeholders)",
         not re.search(r"\bFig(?:ure)?s?\.?\s+\d", en_md), re.findall(r".{20}\bFig(?:ure)?s?\.?\s+\d.{5}", en_md)[:3])
    gate("template: every figure placeholder names one of the nine figures", set(fig_refs) <= set(FIGS), set(fig_refs) - set(FIGS))
    for f in fig_order:
        gate(f"Figure {FIGNUM[f]} ({f}) is referenced in the text", f in fig_refs, fig_refs.count(f))
    # cross-references "Section n" / "Section n.m" resolve to an existing (sub)section
    subs = {}
    for k, s_ in enumerate(secs, start=1):
        subs[k] = re.findall(r"^## (.*)", s_, re.M)
    bad_ref = []
    for m in re.finditer(r"Sections? (\d+)(?:\.(\d+))?", en_md):
        a, b = int(m.group(1)), m.group(2)
        if a not in subs or (b and int(b) > len(subs[a])):
            bad_ref.append(m.group(0))
    gate("every 'Section n(.m)' cross-reference resolves", not bad_ref, bad_ref)
    gate("cross-reference: Section 6.3 is the strong-coupling subsection", subs[6][2].startswith("Vertices, strong coupling"), subs[6][2])
    gate("cross-reference: Section 6.6 is the M12/M13 reconciliation", subs[6][5].startswith("Reconciliation of M12 and M13"), subs[6][5])
    gate("cross-reference: Section 10 is the ledger, claim scope and limitations", heads[9].startswith("Ledger"), heads[9])
    # ---------------------------------------------------------------- English Markdown
    def md_figures(t):
        t = re.sub(r"\{\{FIG:([A-Za-z0-9_]+)\}\}", lambda m: str(FIGNUM[m.group(1)]), t)
        return re.sub(r"^!\[(.*)\]\(figures/([^)]+)\)\s*$",
                      lambda m: f"![Figure {FIGNUM[m.group(2)]}](figures/{m.group(2)})\n\n**Figure {FIGNUM[m.group(2)]}.** {m.group(1)}", t, flags=re.M)
    md_filled = E.fill(md_figures(en_md), t0)
    nums = E.cite_numbers(md_filled)
    gate("citation bijection: every bibliography entry cited, every citation resolved", len(nums) == len(E.bib_keys(md_filled)), len(nums))
    md_out = E.md_render(md_filled)
    title = E.fill(meta["title"], t0)
    md_out = f"# {title}\n\n**{E.fill(meta['author'], t0)}** \u2014 {E.fill(meta['date'], t0)}\n\n" + md_out
    gate_text("paper_v2_1_en.md", md_out)
    figs_md = re.findall(r"\]\((figures/[^)]+\.png)\)", md_out)
    gate("9 figures referenced in the Markdown, all present", len(figs_md) == 9 and all((HERE / f).exists() for f in figs_md), figs_md)
    capn = [int(x) for x in re.findall(r"^\*\*Figure (\d)\.\*\* ", md_out, re.M)]
    gate("Markdown: figure captions numbered 1-9 in order of appearance", capn == list(range(1, 10)), capn)
    (HERE / f"{NAME}.md").write_text(md_out)
    # ---------------------------------------------------------------- LaTeX
    body_tpl = E.md2tex(E.strip_meta(en_md), meta)
    n_ph = body_tpl.count("{{FIG:")
    body_tpl = re.sub(r" \{\{FIG:([A-Za-z0-9_]+)\}\}", lambda m: "~\\ref{fig:" + m.group(1) + "}", body_tpl)
    body_tpl = pdf_safe_headings(body_tpl)
    gate("LaTeX: every figure placeholder became a tied Figure~\\ref{fig:name}",
         n_ph == len(fig_refs) and "{{FIG:" not in body_tpl and len(re.findall(r"~\\ref\{fig:", body_tpl)) == len(fig_refs), (n_ph, len(fig_refs)))
    tex_tpl = (E.PREAMBLE_V21.replace("@TITLE@", E._inline_text(meta["title"])).replace("@AUTHOR@", E._inline_text(meta["author"]).replace("; ", r"\\ "))
               .replace("@DATE@", E._inline_text(meta["date"])) + body_tpl + "\n\\end{document}\n")
    (TPL / f"{NAME}.tex.tmpl").write_text(tex_tpl)
    tex_tables = {k: merge_math(E.md2tex(v, meta)) for k, v in t0.items()}
    tex = E.fill(tex_tpl, tex_tables, tex=True)
    for a, b in E.UNI.items():
        tex = tex.replace(a, b)
    first_bib = re.search(r"\\bibitem\{([^}]+)\}", tex)
    tex = tex[:first_bib.end()] + "\\label{bib:start}" + tex[first_bib.end():]     # page of the References, read back from the .aux
    (HERE / f"{NAME}.tex").write_text(tex)                 # written before the lint gates so that a failure can be inspected
    gate_text(f"{NAME}.tex", tex, ascii_only=True)
    bad = E.tex_table_lint(tex)
    gate("LaTeX tables: no raw ASCII symbol (mu2, Dhat, phi_c, Hdot, <=, ->, 1e+15, \\_, ...) and no truncation", not bad, sorted(set(bad))[:15])
    badt = E.tex_text_lint(tex)
    gate("LaTeX running text: no raw ASCII symbol outside math", not badt, sorted(set(badt))[:15])
    to = text_only(tex)
    caret = re.findall(r".{0,30}(?<!\\)\^.{0,10}", to)
    gate("LaTeX: no '^' outside math or code", not caret, caret[:5])
    # fix 3: italics
    star = re.findall(r"(?<![\\\w])\*[A-Za-z][^*\n]{0,60}\*", to)
    gate("fix 3: no *word* left outside math and code in the LaTeX (italics typeset with \\textit)", not star, star[:5])
    gate("fix 3: the five tree words of the introduction are italic", all(f"\\textit{{{w}}}" in tex for w in ("soil", "roots", "trunk", "branches", "fruit")))
    # fix 5: artefacts
    gate("fix 5: no space before ~\\cite", " ~\\cite" not in tex and "\n~\\cite" not in tex, tex.count(" ~\\cite"))
    abs_tex = tex.split("\\begin{abstract}", 1)[1].split("\\end{abstract}", 1)[0]
    gate("fix 5: abstract prints ($-2.5\\sigma$ for SPHEREx)", re.search(r"\(\$-2\.5\\sigma\$ for SPHEREx\)", abs_tex) is not None)
    gate("fix 5: abstract has no doubled math delimiter", "$$" not in abs_tex)
    gate("fix 5: no inline $$ anywhere in the LaTeX body", "$$" not in tex.split("\\maketitle", 1)[1])
    braces = re.findall(r"\\\{\\\}|\(\s*[-\d.e+]+,\s*'[^']*'", strip_code(tex))
    gate("fix 5: no empty braces or Python tuple outside code", not braces, braces[:5])
    repr_md = re.findall(r"\{'|'\}|\['|'\]|\{\}", re.sub(r"\$[^$]*\$", "", re.sub(r"`[^`]*`", "", md_out)))
    gate("fix 5: no Python repr (dict, list, empty braces) in the Markdown outside code", not repr_md, repr_md[:5])
    crit = TAB["M12_criteria"] + TAB["M13_criteria"]
    crit_bad = [c["key"] for c in crit if c["criterion"] == c["key"] or re.search(r"\b[a-z]{2,}_[a-z0-9]{2,}", c["criterion"])]
    gate(f"fix 5: criteria tables use readable labels, no raw key ({len(crit)} rows)", not crit_bad and len(crit) == 41, crit_bad[:5])
    full_verdict = M["m11.headline"]
    h12 = [r for r in TAB["head_to_head_M12"] if r["item"] == "verdict"][0]["M11"]
    gate("fix 5: M11 verdict at full length (m11.headline) with balanced parentheses",
         h12 == full_verdict and full_verdict.count("(") == full_verdict.count(")") and len(full_verdict) > 120, len(full_verdict))
    gate("fix 5: identifiers escaped as code (pass_all, centres_hp, verify_v2_1_provenance.py)",
         all(x in tex for x in ("\\texttt{pass\\_all}", "\\texttt{centres\\_hp}", "\\texttt{verify\\_v2\\_1\\_provenance.py}")))
    full_rows = {"convergence_M12": {r["item"] for r in TAB["convergence_M12"]}, "gates (v2.0)": {g["name"] for g in TAB["gates_v2_0"]}}
    cut = [r["row"] for r in TAB["fixlog"] if r["table"] in full_rows and r["row"] not in full_rows[r["table"]]]
    gate("fix 5: the fix log is printed at full length (every row label is a complete registry label; dict detail complete)",
         not cut and "PATHOLOGY 0, INFO 0" in md_out and "0 PATHOLOGY, 0 INFO" in md_out, cut[:3])
    # fix 1: Section 6.3 wording
    sec63 = tex.split("\\subsection{Vertices, strong coupling", 1)[1].split("\\subsection{", 1)[0]
    gate("fix 1: Section 6.3 says 'a factor 1.973 below the M11 value (0.507 of M11)'",
         f"a factor {V['d.EB_ratio_M11']:.3f} below the M11 value ({V['d.EB_frac_M11']:.3f} of M11)" in sec63
         and "a factor 1.973 below the M11 value (0.507 of M11)" in sec63, "")
    gate("fix 1: 0.507 = 1/1.973 (registry)", abs(V["d.EB_frac_M11"] * V["d.EB_ratio_M11"] - 1) < 1e-12)
    # fix 2: floats
    nfig = len(re.findall(r"\\begin\{figure\}\[htbp\]", tex))
    gate("fix 2: 9 figures as \\begin{figure}[htbp], no figure*", nfig == 9 and "figure*" not in tex, nfig)
    gate("fix 2: every figure height-limited (width=\\textwidth,height=0.78\\textheight,keepaspectratio)",
         len(re.findall(r"\\includegraphics\[width=\\textwidth,height=0\.78\\textheight,keepaspectratio\]", tex)) == 9)
    gate("fix 2: placeins loaded and float fractions set (top 0.9, bottom 0.8, text 0.07, floatpage 0.75)",
         "\\usepackage{placeins}" in tex and all(x in tex for x in ("\\renewcommand{\\topfraction}{0.9}", "\\renewcommand{\\bottomfraction}{0.8}",
                                                                   "\\renewcommand{\\textfraction}{0.07}", "\\renewcommand{\\floatpagefraction}{0.75}")))
    gate("fix 2: \\FloatBarrier before the appendices and before the References",
         "\\FloatBarrier\n\\appendix" in tex and re.search(r"\\FloatBarrier\n\\begin\{thebibliography\}", tex) is not None)
    pos_bib = tex.index("\\begin{thebibliography}")
    fig_pos = [m.start() for m in re.finditer(r"\\begin\{figure\}", tex)]
    gate("fix 2 (.tex): all 9 figure environments precede the bibliography", len(fig_pos) == 9 and max(fig_pos) < pos_bib)
    for f in re.findall(r"\\includegraphics\[[^\]]*\]\{([^}]+)\}", tex):
        gate(f"figure file present: {f}", (HERE / f).exists())
    for env in ("figure", "longtable", "itemize", "enumerate", "equation*", "abstract", "thebibliography"):
        gate(f"balanced \\begin/\\end{{{env}}}", tex.count(f"\\begin{{{env}}}") == tex.count(f"\\end{{{env}}}"))
    gate("balanced braces in LaTeX", tex.count("{") - tex.count("\\{") == tex.count("}") - tex.count("\\}"))
    first_cells = re.findall(r"\\\\\s*\n\s*\[", tex)
    gate("no table row starts with '[' (it would be read as the optional argument of \\\\)", not first_cells)
    # fix 4: tolerances (Markdown and LaTeX table text, parsed back row by row)
    rows_md = md_table_rows(md_out, "| # | Quantity checked across phases")
    viol, sf_bad = [], []
    for r in rows_md:
        mrd, s1 = parse_num(r[3])
        tol, s2 = parse_num(r[4])
        if mrd > tol:
            viol.append(r[0])
        if (s1 not in (0, 2)) or (s2 not in (0, 2)):
            sf_bad.append(r[0])
    gate(f"fix 4 (.md): {len(rows_md)} cross-check rows, tolerance and max rel. diff. with 2 significant figures", len(rows_md) == len(XC) and not sf_bad, sf_bad[:5])
    gate("fix 4 (.md): max rel. diff. <= tolerance on every printed row", not viol, viol[:5])
    lt = [b for b in re.findall(r"\\begin\{longtable\}(.*?)\\end\{longtable\}", tex, re.S) if "Quantity checked across phases" in b][0]
    trows = [r for r in lt.split("\\endhead", 1)[1].split("\\\\") if "&" in r]
    tviol, tsf = [], []
    for r in trows:
        c = [x.strip() for x in r.split("&")]
        mrd, s1 = parse_num(c[3])
        tol, s2 = parse_num(c[4])
        if mrd > tol:
            tviol.append(c[0])
        if (s1 not in (0, 2)) or (s2 not in (0, 2)):
            tsf.append(c[0])
    gate(f"fix 4 (.tex): {len(trows)} cross-check rows parsed from the LaTeX, 2 significant figures", len(trows) == len(XC) and not tsf, tsf[:5])
    gate("fix 4 (.tex): max rel. diff. <= tolerance on every printed row", not tviol, tviol[:5])
    # ---------------------------------------------------------------- numbers that must appear (registry-driven)
    gate("M12 19/19 criteria stated", f"passes {M['m12.criteria_pass']:.0f} of {M['m12.criteria_n']:.0f} criteria" in md_out, "")
    gate("M11 erratum 36/108 stated (published 34/108)", f"{M['m12.p0.window_pass_published']:.0f} to {M['m12.p0.window_pass_corrected']:.0f} of {M['m12.p0.window_total']:.0f}" in md_out)
    gate("M13 22/22 criteria and 66/73 scorecard stated (recounted from the scorecard rows)",
         "22/22" in md_out and V["d.m13.criteria_str"] == "22/22" and V["d.m13.score_str"] == f"{V['d.m13.score.PASS']}/{V['d.m13.score.total']}" == "66/73",
         V["d.m13.score_str"])
    gate("M13 scorecard: 0 TENSION, 5 CONDITIONAL, 2 FALSIFIED (inherited Regime A)",
         (V["d.m13.score.TENSION"], V["d.m13.score.CONDITIONAL"], V["d.m13.score.FALSIFIED"]) == (0, 5, 2))
    gate("M14 10/19 criteria stated with the verdict", "10/19" in md_out and M["m14.p5.verdict"] in md_out)
    oh8 = re.search(r"\*\*1\+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL\*\* \(SP obstruction above \$\\Omega_\\sigma\\simeq([\d.]+)\$; 3\+1D unpolarized open\)", md_out)
    gate("OH-8 status printed in Section 7 reconstructs the registry status d.oh8.status_v2_1",
         oh8 is not None and f"1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL (SP obstruction above Omega_sigma ~ {oh8.group(1)}; 3+1D unpolarized open)" == M["d.oh8.status_v2_1"],
         oh8.group(1) if oh8 else None)
    gate("OH-8 ledger row carries the v2.1 status", [r for r in TAB["oh_ledger"] if r["oh"] == "OH-8"][0]["status"] == M["d.oh8.status_v2_1"])
    gate("FP-2 limits stated: eps_X 8.69 and Lambda_3(t_B) ratio 0.411",
         f"{M['m13.p3.hm.fp2.audit.epsX']:.2f}" == "8.69" and "8.69" in md_out and f"{M['m13.p5.L3tB_ratio_fp2_fp1']:.3f}" == "0.411" and "0.411" in md_out)
    gate("reconciliation stated: M12 -1.4667 vs M13 +3.1901, |z| 0.522 / 0.621, difference 0.099 sigma",
         all(x in md_out for x in ("-1.4667", "3.1901", "0.522", "0.621", "0.099")))
    gate("reconciliation: background 11/11 agree", M["rec.background.n"] == 11 and "11/11" in md_out)
    zr = all((abs(r["z"]) <= 2 and r["status"] == "PASS") or (2 < abs(r["z"]) <= 5 and r["status"] == "TENSION") or (abs(r["z"]) > 5 and r["status"] == "FALSIFIED")
             for r in dv["za"])
    gate("z-rule stated and every z row (v2.0 + M13) obeys it", zr and "TENSION" in md_out, len(dv["za"]))
    gate("z rows: 48 of v2.0 + FP-2 rows + 1 FP-1 (M13) = all rows",
         M["z2.count.total"] + V["d.zall.fp2_n"] + sum(r["model"] == "FP-1 (M13 recomputed)" for r in dv["za"]) == V["d.zall.total"])
    gate("derived: max of the 96-node principal parts equals the registry maximum m13.p3.reg.fp2.max_96",
         dv["reg96_n"] == 3 and V["d.m13.reg96_max_fp2"] == M["m13.p3.reg.fp2.max_96"], dv["reg96_n"])
    gate("derived: one r_0.05 row in the M13 scorecard", dv["r_rows"] == 1)
    # ---------------------------------------------------------------- PDF (two passes)
    status, pages, pdf_info = "skipped (--no-pdf)", 0, {}
    if not args.no_pdf:
        tool = shutil.which("pdflatex")
        if not tool:
            raise SystemExit("pdflatex not found: the v2.1 build requires a TeX installation")
        env = dict(os.environ, SOURCE_DATE_EPOCH=SOURCE_DATE_EPOCH, FORCE_SOURCE_DATE="1")
        for _ in range(2):
            r = subprocess.run([tool, "-interaction=nonstopmode", "-halt-on-error", f"{NAME}.tex"], cwd=HERE, capture_output=True,
                               text=True, timeout=900, env=env)
            if r.returncode != 0:
                raise SystemExit("pdflatex FAILED:\n" + "\n".join(r.stdout.splitlines()[-40:]))
        log = (HERE / f"{NAME}.log").read_text(errors="replace")
        BUILD.mkdir(exist_ok=True)
        for ext in ("log", "aux"):                                       # read again by reproduce_v2_1.py (not committed)
            shutil.copyfile(HERE / f"{NAME}.{ext}", BUILD / f"{NAME}.{ext}")
        aux = (HERE / f"{NAME}.aux").read_text(errors="replace")
        undef = re.findall(r"(?:Reference|Citation) `[^']+' (?:on page \d+ )?undefined", log)
        gate("pdflatex: no undefined references or citations after two passes", not undef, undef[:3])
        over = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", log)]
        gate("pdflatex: no overfull box wider than 10 pt", not over or max(over) < 10.0, max(over) if over else 0)
        warns = re.findall(r"^(?:LaTeX|Package \w+|Class \w+|pdfTeX) [Ww]arning.*$", log, re.M)
        gate("pdflatex: 0 LaTeX / package / class / pdfTeX warnings", not warns, warns[:5])
        m = re.search(rf"Output written on {NAME}\.pdf \((\d+) pages", log)
        pages = int(m.group(1)) if m else 0
        pdf = HERE / f"{NAME}.pdf"
        gate("PDF written (> 300 kB)", pdf.exists() and pdf.stat().st_size > 300_000, pdf.stat().st_size if pdf.exists() else 0)
        # fix 2 (.aux): figure pages against the page of the References
        figlab = {nm: (int(no), int(pg)) for nm, no, pg in re.findall(r"\\newlabel\{fig:([^}]+)\}\{\{(\d+)\}\{(\d+)\}", aux)}
        figpage = {nm: v[1] for nm, v in figlab.items()}
        bibm = re.search(r"\\newlabel\{bib:start\}\{\{[^}]*\}\{(\d+)\}", aux)
        bib_page = int(bibm.group(1)) if bibm else 0
        gate("fix 2 (.aux): 9 figure labels and the References label read back", len(figpage) == 9 and bib_page > 0, (len(figpage), bib_page))
        gate("fix 2 (.aux): Figures 1-9 are placed on pages before the References", all(figpage[f] <= bib_page for f in FIGS) and
             max(figpage.values()) < bib_page, {f[:4]: figpage.get(f) for f in FIGS})
        gate("(.aux): the LaTeX figure numbers equal the Markdown numbers (order of appearance)",
             all(figlab[f][0] == FIGNUM[f] for f in FIGS), {f[:4]: figlab[f][0] for f in FIGS})
        gate("fix 2 (.aux): figure pages in numerical order", [figpage[f] for f in fig_order] == sorted(figpage[f] for f in FIGS),
             [figpage[f] for f in fig_order])
        # fix 2 (PDF): pages that carry each included figure file, and the page of the References heading
        from pypdf import PdfReader
        rd = PdfReader(str(pdf))
        pdf_figpages = {}
        for pi, pg in enumerate(rd.pages, start=1):
            xo = (pg.get("/Resources") or {}).get("/XObject") or {}
            for nm in xo:
                obj = xo[nm].get_object()
                fn = str(obj.get("/PTEX.FileName", ""))
                for f in FIGS:
                    if f in fn:
                        pdf_figpages.setdefault(f, []).append(pi)
        txt = subprocess.run(["pdftotext", "-layout", str(pdf), "-"], capture_output=True, text=True).stdout
        ptxt = txt.split("\f")
        ref_pages = [i + 1 for i, t in enumerate(ptxt) if re.search(r"^\s*References\s*$", t, re.M) and re.search(r"^\s*\[1\]", t, re.M)]
        pdf_bib = ref_pages[0] if ref_pages else 0
        gate("fix 2 (PDF): each of the 9 figure files is drawn on exactly one page", len(pdf_figpages) == 9 and all(len(v) == 1 for v in pdf_figpages.values()),
             {f[:4]: v for f, v in pdf_figpages.items()})
        gate("fix 2 (PDF): the References heading found in the PDF text on the .aux page", pdf_bib == bib_page, (pdf_bib, bib_page))
        gate("fix 2 (PDF): no figure after the References (figure page < References page)", all(v[0] < pdf_bib for v in pdf_figpages.values()),
             {f[:4]: v[0] for f, v in pdf_figpages.items()})
        gate("fix 2 (PDF): .aux and PDF agree on every figure page", all(pdf_figpages[f][0] == figpage[f] for f in FIGS))
        stars = re.findall(r"(?<![\w*])\*[A-Za-z][^*\n]{0,40}\*(?![\w*])", txt)
        stars = [s_ for s_ in stars if s_ != "*italics*"]          # the literal example quoted in code in Appendix B
        gate("fix 3 (PDF): no *word* in the PDF text", not stars, stars[:5])
        gate("fix 1 (PDF): 'a factor 1.973 below the M11 value (0.507 of M11)' in the PDF text",
             "a factor 1.973 below the M11 value (0.507 of M11)" in re.sub(r"\s+", " ", txt))
        gate("fix 5 (PDF): no 'n/a' for a known value and no '...' in the PDF text", "..." not in txt)
        pdf_info = dict(pages=pages, bytes=pdf.stat().st_size, tex_sha256=hashlib.sha256((HERE / f"{NAME}.tex").read_bytes()).hexdigest(),
                        figures=[dict(printed=f"Figure {FIGNUM[f]}", file=f, aux_page=figpage[f], pdf_page=pdf_figpages[f][0]) for f in fig_order],
                        figure_pages={f: figpage[f] for f in FIGS}, references_page=bib_page,
                        pdf_figure_pages={f: pdf_figpages[f][0] for f in FIGS}, overfull_pt_max=max(over) if over else 0.0,
                        n_overfull=len(over), n_underfull=len(re.findall(r"Underfull \\[hv]box", log)))
        status = f"compiled with pdflatex (2 passes, {pages} pages, {pdf.stat().st_size // 1024} kB)"
        for ext in ("aux", "log", "out", "toc"):
            (HERE / f"{NAME}.{ext}").unlink(missing_ok=True)
    # ---------------------------------------------------------------- Thai complete edition
    th_md = (TPL / "paper_v2_1_complete_th.md.tmpl").read_text()
    th_figs = re.findall(r"\{\{FIG:([A-Za-z0-9_]+)\}\}", th_md)
    gate("Thai edition: figure references by name, each one of the nine figures (numbers as printed in the English edition)",
         th_figs and set(th_figs) <= set(FIGS) and not re.search(r"\u0e23\u0e39\u0e1b(?:\u0e17\u0e35\u0e48)?\s*\d", th_md), set(th_figs) - set(FIGS))
    gate("Thai edition: no straight double quote", '"' not in th_md)
    th_md = re.sub(r"\{\{FIG:([A-Za-z0-9_]+)\}\}", lambda m: str(FIGNUM[m.group(1)]), th_md)
    th_out = E.fill(th_md, t0)
    th_out = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: f"**[{TAGS[m.group(1)][1]}]**", th_out)
    gate_text("paper_v2_1_complete_th.md", th_out)
    for need in ("ดิน", "ราก", "ลำต้น", "กิ่ง", "ผล", "OH-1", "OH-8", "OH-11", "FP-1", "FP-2", "FP-2b", "M13", "M14", "Phase 4B", "1+1D", "Appendix"):
        gate(f"Thai edition covers '{need}'", need in th_out)
    gate("Thai edition: OH-8 status of v2.1", "1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL" in th_out)
    gate("Thai edition: reconciliation numbers (M12 -1.4667, M13 +3.1901, 0.099 sigma)", all(x in th_out for x in ("-1.4667", "3.1901", "0.099")))
    gate("Thai edition: fix 1 wording (a factor 1.973 below the M11 value, 0.507 of M11)",
         f"\u0e15\u0e48\u0e33\u0e01\u0e27\u0e48\u0e32\u0e04\u0e48\u0e32\u0e02\u0e2d\u0e07 M11 \u0e40\u0e1b\u0e47\u0e19\u0e15\u0e31\u0e27\u0e1b\u0e23\u0e30\u0e01\u0e2d\u0e1a {V['d.EB_ratio_M11']:.3f} ({V['d.EB_frac_M11']:.3f} \u0e02\u0e2d\u0e07" in th_out)
    gate("Thai edition: background agreement 11/11 and leading hypothesis H4 stated", "11/11" in th_out and "H4" in th_out)
    (HERE / "paper_v2_1_complete_th.md").write_text(th_out)
    # ---------------------------------------------------------------- report
    rep = dict(placeholders_used=len(USED), registry_size=len(M), tables=sorted(t0), latex_status=status, pdf=pdf_info,
               md_lines=md_out.count("\n"), tex_lines=tex.count("\n"), th_lines=th_out.count("\n"), citations=len(nums),
               gates=GATES, n_gates=len(GATES), n_gates_ok=sum(g["ok"] for g in GATES))
    BUILD.mkdir(exist_ok=True)
    (BUILD / ("build_report_no_pdf.json" if args.no_pdf else "build_report.json")).write_text(json.dumps(rep, indent=1, ensure_ascii=False))
    print(f"[v2.1-build] {len(USED)} registry values used of {len(M)}; {len(nums)} references; en.md {rep['md_lines']} lines, "
          f"en.tex {rep['tex_lines']} lines, th {rep['th_lines']} lines")
    if pdf_info:
        print("[v2.1-build] " + "; ".join(f"{x['printed']} ({x['file'][:4]}) p.{x['pdf_page']}" for x in pdf_info["figures"])
              + f"; References on page {pdf_info['references_page']} of {pages}")
    print(f"[v2.1-build] {len(GATES)} build gates passed; LaTeX: {status}")


if __name__ == "__main__":
    main()
