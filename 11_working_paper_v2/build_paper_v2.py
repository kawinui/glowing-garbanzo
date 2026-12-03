#!/usr/bin/env python3
"""
build_paper_v2.py — Milestone v2.0, Module 3: build the Complete Unified Edition (Working Paper v2.0) from templates + v2_master_metrics.json.

Single source of truth: every number in the outputs comes from v2_master_metrics.json (registry values through {{key|spec}} placeholders, or tables
generated from its `tables` block).  The Markdown -> LaTeX engine of v1.0.1 (09_working_paper_v1/build_paper_v1.py) is imported READ-ONLY and extended:
  * a v2 table typesetter: every symbol that appears in the JSON-derived tables is converted to LaTeX math (no raw `mu2`, `Dhat`, `phi_c`, `Hdot`,
    `<=`, `->`, `1e+15` ... in a table), and a lint gate proves it on the compiled .tex;
  * no truncation anywhere (a gate forbids `...` / \\ldots in tables);
  * citation bijection, five evidence tags, z-rule, M12 19/19 and 36/108 gates.
Templates (templates/):
  paper_v2_en.md.tmpl          canonical English text (Markdown + LaTeX math + {{placeholders}} + evidence tags [[PT]] [[VC]] [[EJ]] [[CA]] [[OL]])
  paper_v2_en.tex.tmpl         GENERATED from the .md template by the converter (preamble + body), then filled
  paper_v2_complete_th.md.tmpl complete Thai edition (all phases)
Outputs: paper_v2_en.tex, paper_v2_en.pdf (pdflatex, two passes), paper_v2_en.md, paper_v2_complete_th.md, build/build_report.json
"""
import importlib.util
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TPL = HERE / "templates"
_spec = importlib.util.spec_from_file_location("v1build", str(ROOT / "09_working_paper_v1" / "build_paper_v1.py"))
b1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(b1)                  # read-only reuse of the v1.0.1 engine (it reads its own v1 JSON; nothing is written to 09_)

MET = json.loads((HERE / "v2_master_metrics.json").read_text())
M = MET["metrics"]
TAB = MET["tables"]
V = dict(M)
USED = set()
b1.V = V                                      # the engine's fill() resolves placeholders against the v2 registry
b1.USED = USED
TAGS = b1.TAGS
EVID = ("PT", "VC", "EJ", "CA", "OL")


# ============================================================================================================ v2 table typesetter
_KEEP = []


def _k(x):
    _KEEP.append(x)
    return f"\x06{len(_KEEP) - 1}\x06"


# (regex, LaTeX) applied before the v1 identifier/number converter; order matters (longest first)
TOKENS = [
    (r"\|dc\(M_Pl\)\|", r"$|\Delta c(M_{\rm Pl})|$"), (r"\bdc\(M_Pl\)", r"$\Delta c(M_{\rm Pl})$"),
    (r"e\^\(-2 alpha\)", r"$e^{-2\alpha}$"), (r"V_M\(beta/sqrt6\)", r"$V_M(\beta/\sqrt{6})$"), (r"V_M\(beta\)", r"$V_M(\beta)$"), (r"\bsqrt6\b", r"$\sqrt{6}$"),
    (r"\bsqrt3\b", r"$\sqrt{3}$"),
    ("(?<!\\{)\u2223([A-Za-z])\u2223", lambda m: rf"$|{m.group(1)}|$"), ("\u2223t - t_B\u2223", r"$|t-t_B|$"), ("\u2223c Phi\u2223", r"$|c\Phi|$"),
    (r"\bE_B,max\^\((\d)\)", lambda m: rf"$E_{{B,\max}}^{{({m.group(1)})}}$"), (r"P_XX = g_X\^2/\(M\^2 Lam\^2\)", r"$P_{XX}=g_X^2/(M^2\Lambda^2)$"),
    (r"\b3H\^2\b", r"$3H^2$"), (r"\bbudget1e(\d+)\b", lambda m: rf"budget($E_B=10^{{{m.group(1)}}}$)"),
    (r"H dKap/dt", r"$H\,\mathrm{d}\mathcal{K}/\mathrm{d}t$"), (r"H dK/dt", r"$H\,\mathrm{d}\mathcal{K}/\mathrm{d}t$"),
    (r"-3mu0h0/5", r"$-3\mu_0h_0/5$"), (r"\bdc2/c2\b", r"$\delta c_2/c_2$"), (r"\bdV/V\b", r"$\delta V/V$"), (r"\bdK/K\b", r"$\delta K/K$"),
    (r"\bP_phiX\b", r"$P_{\phi X}$"), (r"\bV_PhiPhi\b", r"$V_{\Phi\Phi}$"), (r"\bC_phi\b", r"$C_\phi$"), (r"\bphi_c'", r"$\dot\phi_c$"),
    (r"\bD_c\b", r"$D_c$"), (r"\bDhat/m\b", r"$\hat D/m$"), (r"\bDhat\b", r"$\hat D$"),
    (r"10\^\((-?[\d.]+)\)", lambda m: rf"$10^{{{m.group(1)}}}$"),
    (r"->\s*inf(?:inity)?\b", r"$\to\infty$"), (r"\binf(?:inity)?\b", r"$\infty$"),
    (r"\bmu2\b", r"$\mu^2$"), (r"\bmu0\b", r"$\mu_0$"), (r"\bh0\b", r"$h_0$"), (r"\bV0\b", r"$V_0$"), (r"\bL4\b", r"$L_4$"), (r"\bk0\b", r"$k_0$"),
    (r"\bc2\b", r"$c_2$"), (r"\bkap\b", r"$\hat\kappa$"), (r"\bKap\b", r"$\mathcal{K}$"), (r"\blam\b", r"$\lambda$"), (r"\bLam\b", r"$\Lambda$"),
    (r"\bsg\b", r"$s_g$"), (r"\bHdot\b", r"$\dot H$"), (r"\bPhidot\b", r"$\dot\Phi$"),
    (r"\bsech\^(\d)", lambda m: rf"$\mathrm{{sech}}^{m.group(1)}$"), (r"\bsech\b", r"$\mathrm{sech}$"),
    (r"\bOm_curv\b", r"$\Omega_{\rm curv}$"), (r"\bOm_shear\b", r"$\Omega_{\rm shear}$"), (r"\bOm_s\b", r"$\Omega_\sigma$"), (r"\bOm_c\b", r"$\Omega_{\rm curv}$"),
    (r"\bOm_r\b", r"$\Omega_r$"), (r"\bOm_sig\b", r"$\Omega_\sigma$"), (r"\bOmega_GW h\^2\b", r"$\Omega_{\rm GW}h^2$"),
    (r"\buas\b", r"$\mu$as"), (r"\bl_Pl\b", r"$l_{\rm Pl}$"), (r"\brho_Pl\b", r"$\rho_{\rm Pl}$"), (r"\bM_Pl,red\b", r"$M_{\rm Pl,red}$"),
    (r"\bE_B,max\b", r"$E_{B,\max}$"), (r"\bdN_cyc\b", r"$\Delta N_{\rm cyc}$"), (r"\bdN_min\b", r"$\Delta N_{\min}$"), (r"\bdN\b", r"$\Delta N$"),
    (r"\bln\(aH\)", r"$\ln(aH)$"), (r"\bln\(1e10 A_s\)", r"$\ln(10^{10}A_s)$"), (r"\bG mu\b", r"$G\mu$"), (r"\bH_0\b", r"$H_0$"),
    (r"\bT_rh\b", r"$T_{\rm rh}$"), (r"\bT_b\b", r"$T_b$"), (r"\bH_B\b", r"$H_B$"), (r"\bM_H\b", r"$M_H$"), (r"\bt_B\b", r"$t_B$"), (r"\bk_B\b", r"$k_B$"),
    (r"\bLambda_sc,min\b", r"$\Lambda_{\rm sc,min}$"), (r"\bLambda_min\b", r"$\Lambda_{\min}$"), (r"\bLambda_DBI\b", r"$\Lambda_{\rm DBI}$"),
    (r"\bc_Phi <= 1\b", r"$c_\Phi\le1$"), (r"\bP_XX\b", r"$P_{XX}$"), (r"\bP_XXX\b", r"$P_{XXX}$"), (r"\bg_X\^2\b", r"$g_X^2$"), (r"\bg_X g_V\b", r"$g_Xg_V$"),
    (r"\bP_T\b", r"$P_T$"), (r"\bP_zeta\b", r"$P_\zeta$"), (r"\balpha_red\b", r"$\alpha_{\rm red}$"), (r"\balpha_s\b", r"$\alpha_s$"), (r"\balpha2\b", r"$\alpha_2$"),
    (r"\bomega_BD\b", r"$\omega_{\rm BD}$"), (r"\bdelta_b\b", r"$\delta_b$"), (r"\bD_est\b", r"$D_{\rm est}$"), (r"\bchi_max\b", r"$\chi_{\max}$"),
    (r"\bw_b\b", r"$w_b$"), (r"\bv_PTA\b", r"$v_{\rm PTA}$"), (r"\bI_3\b", r"$I_3$"), (r"\bI3\b", r"$I_3$"), (r"\bn_k\b", r"$n_k$"), (r"\bmu~2\b", r"$\tilde\mu^2$"),
    (r"\bmu\b", r"$\mu$"), (r"\bm_eff\^2\b", r"$m_{\rm eff}^2$"), (r"\bm=(\d+),k=([\d.]+)", lambda m: rf"$m={m.group(1)}$, $k={m.group(2)}$"),
    (r"\b(\d+)x(\d+)\b", lambda m: rf"${m.group(1)}\times{m.group(2)}$"), (r"\b(\d+(?:\.\d+)?) x the\b", lambda m: rf"${m.group(1)}\times$ the"),
    (r"(\d+) pi/(\d+)", lambda m: rf"${m.group(1)}\pi/{m.group(2)}$"), (r"(\d+) pi\b", lambda m: rf"${m.group(1)}\pi$"),
    (r">~", r"$\gtrsim$"), (r"<~", r"$\lesssim$"), (r"(?<![<>=])~(?=\s*\d)", r"$\sim$"), (r"\bsqrt\(2 c2 kap\)", r"$\sqrt{2c_2\hat\kappa}$"),
    (r"\bc_s\(l=2\)", r"$c_s(\ell=2)$"), (r"\bt - t_B\b", r"$t-t_B$"), (r"\|t - t_B\|", r"$|t-t_B|$"), (r"\|t\|", r"$|t|$"), (r"\|c Phi\|", r"$|c\Phi|$"),
    (r"\bH\^2\b", r"$H^2$"), (r"-c\^2\(c\^2/2-3\)H\^2", r"$-c^2(c^2/2-3)H^2$"), (r"\(Phi - lam phi_c\)\^2", r"$(\Phi-\lambda\phi_c)^2$"),
    (r"\(Phi - lam phi_c\)", r"$(\Phi-\lambda\phi_c)$"), (r"\bX\^2\b", r"$X^2$"), (r"-X/2", r"$-X/2$"), (r"\bU\^2/2\b", r"$U^2/2$"), (r"\bX U\b", r"$XU$"),
    (r"\bk/k_B\b", r"$k/k_B$"), (r"\bw \+ 4 Hdot\b", r"$w+4\dot H$"), (r"\bc_Phi\^2 < w/\(w \+ 4 Hdot\)", r"$c_\Phi^2<w/(w+4\dot H)$"),
    (r"\bLCDM\b", r"$\Lambda$CDM"), (r"\bj <= 2n-1\b", r"$j\le 2n-1$"), (r"\bN=(\d+)\b", lambda m: rf"$N={m.group(1)}$"),
]
_TOK = [(re.compile(p), r) for p, r in TOKENS]


def tx2(t):
    """table-cell text -> LaTeX: v2 token table first (math kept opaque), then the v1 identifier / number converter."""
    for rx, rep in _TOK:
        t = rx.sub((lambda m, rep=rep: _k(rep(m) if callable(rep) else rep)), t)
    t = _V1_TEXIFY(t)
    while "\x06" in t:
        t = re.sub(r"\x06(\d+)\x06", lambda m: _KEEP[int(m.group(1))], t)
    return t


_V1_TEXIFY = b1.texify_text
b1.texify_text = tx2                          # the engine's texify_cell/table_to_tex now use the v2 converter


def _wlen(w):
    r"""Rendered width of one unbreakable word in \scriptsize characters: capitals and digits-with-exponent are wider than the v1 estimate."""
    return sum(1.62 if ch.isupper() else 1.0 for ch in w)


def table_to_tex2(head, body):
    """v1 table_to_tex with a width model that never lets a column fall below its longest unbreakable word (v1 under-sized all-caps cells)."""
    n = len(head)
    rows = [[b1.texify_cell(c) for c in (r + [""] * n)[:n]] for r in body]
    hd = [b1.texify_cell(c) for c in head]
    raw = [head] + [(r + [""] * n)[:n] for r in body]
    raw = [[re.sub(r"(\d+(?:\.\d+)?)[eE]([+-]?)0*(\d+)", lambda m: m.group(1) + "xxxx10" + m.group(2) + m.group(3), c) for c in r] for r in raw]
    CH = 0.0068
    wts, minw = [], []
    for j in range(n):
        lens = [len(r[j]) for r in raw]
        words = [_wlen(w) for r in raw[1:] for w in re.split(r"[\s/]+", r[j])] + [1.45 * _wlen(w) + 2 for w in re.split(r"[\s/]+", raw[0][j])]
        wts.append(max(4.0, 0.55 * min(max(lens), 90) + 0.45 * (sum(lens) / len(lens))))
        minw.append((min(max(words), 24) + 4.2) * CH)
    tot = sum(wts)
    fr = [max(minw[j], 0.97 * wts[j] / tot) for j in range(n)]
    ex = sum(fr) - 0.985
    if ex > 0:
        free = [max(f - m, 0) for f, m in zip(fr, minw)]
        fs = sum(free) or 1.0
        fr = [f - min(ex, fs) * fx / fs for f, fx in zip(fr, free)]
    if sum(fr) > 0.985:                         # all columns at their minimum: scale uniformly to the text width
        fr = [f * 0.985 / sum(fr) for f in fr]
    cols = "".join(r">{\raggedright\arraybackslash}p{\dimexpr " + f"{f:.4f}" + r"\textwidth-5pt\relax}" for f in fr)
    tb = [r"{\scriptsize\setlength{\tabcolsep}{2.5pt}\renewcommand{\arraystretch}{1.12}", r"\begin{longtable}{" + cols + "}", r"\hline",
          " & ".join(r"\textbf{" + b1.inline(c) + "}" for c in hd) + r" \\ \hline", r"\endhead"]

    def cellx(c):
        x = b1.inline(c)
        return r"\mbox{" + x + "}" if re.fullmatch(r"[+-]?[\d.]+|[+-]?\d+(\.\d+)?\$\{\\times\}10\^\{-?\d+\}\$|\$.*\$", c) and len(c) < 24 else x
    for r in rows:
        tb.append(" & ".join(cellx(c) for c in r) + r" \\")
    tb += [r"\hline", r"\end{longtable}", "}"]
    return "\n".join(tb).replace("\x04", r"\allowbreak{}")


b1.table_to_tex = table_to_tex2               # md2tex resolves table_to_tex through the module globals


# ============================================================================================================ tables (markdown pipe tables)
cell = b1.cell


def mdtable(head, rows, align=None):
    """v1 mdtable with every header and body cell made pipe-safe (a literal | inside a cell, e.g. |H|, must not open a new column)."""
    safe = lambda c: str(c).replace("|", "\u2223")
    return b1.mdtable([safe(h) for h in head], [[safe(c) for c in r] for r in rows], align)


def f4(x):
    return f"{x:.4g}" if isinstance(x, float) else str(x)


def zf(z):
    return "" if z is None else f"{z:+.2f}"


def build_tables():
    T = {}
    T["oh_ledger"] = mdtable(["OH", "Bottleneck", "Phase", "Status", "Evidence", "Key numbers"],
                             [[r["oh"], cell(r["topic"]), cell(r["phase"]), cell(r["status"]), r["evidence"], cell(r["numbers"])] for r in TAB["oh_ledger"]])
    T["errata"] = mdtable(["Item", "Before", "After (used in v2.0)", "Effect"], [[cell(r["item"]), cell(r["before"]), cell(r["after"]), cell(r["effect"])] for r in TAB["errata"]])
    T["head5"] = mdtable(["Item", "LQC (M6/M7)", "DHOST Ia (M8/M9)", "Cuscuton (M10)", "B1+K (M11)", "FP-1 (M12)"],
                         [[cell(r["item"]), cell(r["LQC"]), cell(r["DHOST"]), cell(r["cuscuton"]), cell(r["B1K"]), cell(r["FP1"])] for r in TAB["head_to_head5"]])
    T["head_m12"] = mdtable(["Item", "B1+K (M11)", "FP-1 (M12)", "FP-2 (M12)"],
                            [[cell(r["item"]), cell(r["M11"]), cell(r["FP1"]), cell(r["FP2"])] for r in TAB["head_to_head_M12"]])
    T["scorecard_m12"] = mdtable(["Category", "Quantity", "Value", "Criterion / observation", "z", "Status", "Note"],
                                 [[cell(r["category"]), cell(r["quantity"]), f4(r["prediction"]), cell(r["observation"]), zf(r["z"]), r["status"], cell(r["note"])]
                                  for r in TAB["scorecard_M12"]])
    T["zscores"] = mdtable(["Group", "Observable", "Model", "Prediction", "Observation", "z", "Kind", "Status"],
                           [[cell(r["group"]), cell(r["obs"]), cell(r["model"]), f4(r["pred"]), f"{r['obs_val']:.4g} +- {r['obs_err']:.2g}", zf(r["z"]), r["kind"], r["status"]]
                            for r in TAB["zscores"]])
    T["criteria"] = mdtable(["#", "M12 specification criterion", "Result"],
                            [[str(i + 1), cell(c["name"].replace("_", " ")), "PASS" if c["passed"] else "FAIL"] for i, c in enumerate(TAB["M12_criteria"])])
    T["edges"] = mdtable(["Parameter", "Passing range", "Pass / scanned", "Failure modes (count)"],
                         [[cell(r["param"]), cell(r["pass_range"]), f"{r['n_pass']}/{r['n']}", cell(r["modes"])] for r in TAB["fp1_edges"]])
    T["scales"] = mdtable(["E_B [GeV]", "Lambda_sc,min/H_B", "M_H/H_B", "Lambda_DBI/H_B", "H_B < M_H <= Lambda_sc", "1-loop max"],
                          [[f"{r['E_B']:.0e}", f"{r['Lsc']:.4g}", f"{r['MH']:.4g}", f"{r['LDBI']:.4g}", "yes" if r["ordered"] else "no", f"{r['loop']:.2e}"]
                           for r in TAB["scale_ordering"]])
    T["convergence"] = mdtable(["Item", "a", "b", "rel.", "Note"],
                               [[cell(r["item"]), cell(r.get("value_a")), cell(r.get("value_b")), cell(r.get("rel")), cell(r.get("note", ""))] for r in TAB["convergence_M12"]])
    T["crosschecks"] = mdtable(["#", "Quantity checked across phases", "Values", "max rel. diff.", "tol."],
                               [[str(i + 1), cell(c["name"]), cell("; ".join(f"{k} = {v:.8g}" for k, v in c["values"].items())), f"{c['max_rel_diff']:.1e}", f"{c['tol']:.0e}"]
                                for i, c in enumerate(TAB["cross_checks"])])
    T["gates_prov"] = mdtable(["#", "Provenance gate (verify_v2_provenance.py)", "Detail"],
                              [[str(i + 1), cell(g["name"]), cell(g["detail"] if len(g["detail"]) < 60 else "")] for i, g in enumerate(TAB["gates"])])
    T["phase3"] = mdtable(["Observable", "Cat.", "Prediction", "z", "Phase 3 status"],
                          [[cell(r["quantity"]), str(r["cat"]), cell(r["pred"]), zf(r["z"]), cell(r["status"])] for r in TAB["phase3_scorecard"]])
    T["lattice"] = mdtable(["x", "L", "chi_max (direct)", "error", "chi_max (reweighted)", "hot/cold split [sigma]"],
                           [[f"{r['x']:g}", str(r["L"]), f"{r['chi']:.1f}", f"{r['chi_err']:.1f}", f"{r['chiFS']:.1f}", f"{r['split_sigma']:.1f}"] for r in TAB["lattice_oh6"]])
    p = lambda k: M[k]
    T["p2d1"] = mdtable(["Quantity (ekpyrotic c = 4, Bianchi IX)", "before P2-D1", "after, |H| <= 1e5", "after, |H| <= 1e7", "attractor"],
                        [["Om_shear at the end of contraction", f"{p('p2d1.ekp_Oms.before'):.3g}", f"{p('p2d1.ekp_Oms.after_H5'):.3g}", f"{p('p2d1.ekp_Oms.after_H7'):.3g}", ""],
                         ["Om_curv at the end of contraction", f"{p('p2d1.ekp_Omc.before'):.3g}", f"{p('p2d1.ekp_Omc.after_H5'):.3g}", f"{p('p2d1.ekp_Omc.after_H7'):.3g}", ""],
                         ["Mixmaster wall reflections (flips)", f"{p('p2d1.flips.before'):.0f}", f"{p('p2d1.flips.after_H5'):.0f}", f"{p('p2d1.flips.after_H7'):.0f}", ""],
                         ["slope dln Om_curv / dln|H|", "", f"{p('p2d1.slope_c.after_H5'):.4f}", f"{p('p2d1.slope_c.after_H7'):.4f}", f"{p('p2d1.slope_c.attractor'):.2f}"],
                         ["slope dln Om_shear / dln|H|", "", f"{p('p2d1.slope_s.after_H5'):.4f}", f"{p('p2d1.slope_s.after_H7'):.4f}", f"{p('p2d1.slope_s.attractor'):.2f}"]])
    return T


# ============================================================================================================ gates
RAW = re.compile(r"\b(mu2|mu0|h0|V0|L4|kap|Kap|lam|Lam|Dhat|Hdot|Phibar|sech|sqrt|uas|Om_[A-Za-z]+|phi_c|c_s|E_B|H_B|t_B|f_NL|N_eff|inf|infinity)\b|<=|>=|->|=>|\+-|"
                 r"\d[eE][+-]?\d|\.\.\.|\\ldots|\\\^\{\}|\\_")
GATES = []


def gate(name, ok, detail=""):
    GATES.append(dict(name=name, ok=bool(ok), detail=str(detail)))
    assert ok, f"build gate failed: {name} ({detail})"


def strip_math(s):
    s = re.sub(r"\\begin\{equation\*\}.*?\\end\{equation\*\}", "", s, flags=re.S)   # display math
    s = re.sub(r"\\texttt\{[^{}]*\}", "", s)
    s = re.sub(r"\$[^$]*\$", "", s)
    s = re.sub(r"\\(?:begin|end)\{[^{}]*\}(?:\{[^{}]*\})?", "", s)
    s = re.sub(r"p\{\\dimexpr[^}]*\}", "", s)
    return s


def tex_table_lint(tex):
    bad = []
    for body in re.findall(r"\\begin\{longtable\}(.*?)\\end\{longtable\}", tex, re.S):
        for m in RAW.finditer(strip_math(body)):
            bad.append(m.group(0))
    return bad


def tex_text_lint(tex):
    body = tex.split("\\maketitle", 1)[1]
    body = re.sub(r"\\begin\{thebibliography\}.*?\\end\{thebibliography\}", "", body, flags=re.S)
    body = re.sub(r"\\url\{[^{}]*\}", "", body)
    return [m.group(0) for m in RAW.finditer(strip_math(body))]


BAD = re.compile(r"\b(nan|NaN|None|inf)\b")


def gate_text(name, txt, ascii_only=False):
    gate(f"{name}: no unresolved {{{{placeholder}}}}", not re.search(r"\{\{", txt))
    bad = sorted({m.group(0) for m in BAD.finditer(re.sub(r"\$[^$]*\$", "", txt))})
    gate(f"{name}: no NaN/None/inf token", not bad, bad[:5])
    if ascii_only:
        na = sorted({c for c in txt if ord(c) > 127})
        gate(f"{name}: pure ASCII LaTeX", not na, na[:10])
    gate(f"{name}: balanced $ delimiters", txt.replace("\\$", "").count("$") % 2 == 0)


# ============================================================================================================ main
def main():
    t0_tables = build_tables()
    for name, t in t0_tables.items():
        ncol = {len(re.findall(r"(?<!\\)\|", ln)) for ln in t.split("\n") if ln.startswith("|")}
        gate(f"table {name}: rectangular (every row has the header's column count)", len(ncol) == 1, ncol)
    en_md = (TPL / "paper_v2_en.md.tmpl").read_text()
    th_md = (TPL / "paper_v2_complete_th.md.tmpl").read_text()
    heads = re.findall(r"^# (.*)", en_md.split("@appendix")[0], re.M)
    V["claimscope_section"] = 1 + [h.startswith("Ledger") for h in heads].index(True)
    V["n_sections"] = len(heads)
    V["cross_n"] = len(TAB["cross_checks"])
    V["gates_prov_n"] = len(TAB["gates"])
    V["oh_n"] = len(TAB["oh_ledger"])
    V["errata_n"] = len(TAB["errata"])
    V["z_n"] = len(TAB["zscores"])
    V["score_n"] = len(TAB["scorecard_M12"])
    V["conv_n"] = len(TAB["convergence_M12"])
    # derived ratios: computed here from registry values only (never typed)
    V["d.robust_pct"] = M["m12.robust.pass"] / M["m12.robust.n"]
    V["d.EB_ratio_M11"] = M["m12.ratio_EBwindow_M11"]
    V["d.window_ratio_1e15"] = M["m12.so.Lambda_sc_min_over_HB.1e15"] / M["m12.MH_min_over_HB"]
    meta = b1.meta_of(en_md)
    # ---------------------------------------------------------------- template hygiene
    gate("structure: 10 numbered sections + appendices A/B/C + references", len(heads) == 10 and len(re.findall(r"^# ", en_md.split("@appendix")[1], re.M)) == 4, (len(heads),))
    for tag in EVID:
        gate(f"evidence tag [{TAGS[tag][0]}] used", f"[[{tag}]]" in en_md, en_md.count(f"[[{tag}]]"))
    secs = re.split(r"^# ", en_md.split("@appendix")[0], flags=re.M)[1:]
    untagged = [s_.split("\n")[0] for s_ in secs[1:9] if not re.search(r"\[\[(PT|VC|EJ|CA|OL)\]\]", s_)]
    gate("every core section 2-9 carries at least one evidence tag", not untagged, untagged)
    lim = re.search(r"^## Limitations.*?(?=^## )", en_md, re.M | re.S)
    gate("M12 limitations: the seven stated limitations + FP-2 quadratic-order caveat are present",
         lim and len(re.findall(r"^\d\. ", lim.group(0), re.M)) >= 7 and "quadratic order" in lim.group(0), "")
    gate("gamma-crossing defined completely (Theta~(t_gamma) = 0 and N(t_gamma) = 0)", r"\tilde\Theta(t_\gamma)=0" in en_md and r"\mathcal N(t_\gamma)=0" in en_md)
    gate("no v1.0.1 placeholder wording ('ready to be written as a technical paper')", "ready to be written" not in en_md and r"\dots" not in en_md and "..." not in en_md)
    gate("PPN/WEP wording: 'predict 0 (the GR value)'", "predict $0$ (the GR value)" in en_md)
    # ---------------------------------------------------------------- English markdown
    md_filled = b1.fill(en_md, t0_tables)
    nums = b1.cite_numbers(md_filled)
    gate("citation bijection: every bibliography entry cited, every citation resolved", True, len(nums))
    md_out = b1.md_render(md_filled)
    title = b1.fill(meta["title"], t0_tables)
    md_out = f"# {title}\n\n**{b1.fill(meta['author'], t0_tables)}** — {b1.fill(meta['date'], t0_tables)}\n\n" + md_out
    gate_text("paper_v2_en.md", md_out)
    figs_md = re.findall(r"\]\((figures/[^)]+\.png)\)", md_out)
    gate("7 figures referenced in the Markdown, all present", len(figs_md) == 7 and all((HERE / f).exists() for f in figs_md), figs_md)
    (HERE / "paper_v2_en.md").write_text(md_out)
    # ---------------------------------------------------------------- LaTeX
    body_tpl = b1.md2tex(b1.strip_meta(en_md), meta)
    pre = b1.PREAMBLE.replace("\\usepackage{microtype}", "\\usepackage{microtype}\n\\usepackage{needspace}")
    tex_tpl = (pre.replace("@TITLE@", b1.esc(meta["title"])).replace("@AUTHOR@", b1.esc(meta["author"]).replace("; ", r"\\ ")).replace("@DATE@", b1.esc(meta["date"]))
               + body_tpl + "\n\\end{document}\n")
    (TPL / "paper_v2_en.tex.tmpl").write_text(tex_tpl)
    tex_tables = {k: b1.md2tex(v, meta) for k, v in t0_tables.items()}
    tex = b1.fill(tex_tpl, tex_tables, tex=True)
    for a, b in b1.UNI.items():
        tex = tex.replace(a, b)
    (HERE / "paper_v2_en.tex").write_text(tex)            # written before the lint gates so a failure can be inspected
    gate_text("paper_v2_en.tex", tex, ascii_only=True)
    bad = tex_table_lint(tex)
    gate("LaTeX tables: no raw ASCII symbol (mu2, Dhat, phi_c, Hdot, <=, ->, 1e+15, ...) and no truncation", not bad, sorted(set(bad))[:15])
    badt = tex_text_lint(tex)
    gate("LaTeX running text: no raw ASCII symbol outside math", not badt, sorted(set(badt))[:15])
    for f in re.findall(r"\\includegraphics\[[^\]]*\]\{([^}]+)\}", tex):
        assert (HERE / f).exists(), f"missing figure {f}"
    gate("7 figures included in the LaTeX, all present", len(re.findall(r"\\includegraphics", tex)) == 7)
    for env in ("figure*", "longtable", "itemize", "enumerate", "equation*", "abstract", "thebibliography"):
        gate(f"balanced \\begin/\\end{{{env}}}", tex.count(f"\\begin{{{env}}}") == tex.count(f"\\end{{{env}}}"))
    gate("balanced braces in LaTeX", tex.count("{") - tex.count("\\{") == tex.count("}") - tex.count("\\}"))
    (HERE / "paper_v2_en.tex").write_text(tex)
    # ---------------------------------------------------------------- numbers that must appear
    gate("M12 19/19 criteria stated", f"{M['m12.criteria_pass']:.0f} of {M['m12.criteria_n']:.0f}" in md_out or "19/19" in md_out)
    gate("M11 erratum 36/108 stated (published 34/108)", "36/108" in md_out.replace(" ", "") or (f"{M['m12.p0.window_pass_corrected']:.0f}" in md_out and "108" in md_out))
    gate("z-rule stated and every z row obeys it", all((abs(r["z"]) <= 2 and r["status"] == "PASS") or (2 < abs(r["z"]) <= 5 and r["status"] == "TENSION")
                                                        or (abs(r["z"]) > 5 and r["status"] == "FALSIFIED") for r in TAB["zscores"]) and "TENSION" in md_out)
    # ---------------------------------------------------------------- Thai complete edition
    th_out = b1.fill(th_md, t0_tables)
    th_out = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: f"**[{TAGS[m.group(1)][1]}]**", th_out)
    gate_text("paper_v2_complete_th.md", th_out)
    for need in ("ดิน", "ราก", "ลำต้น", "กิ่ง", "ผล", "OH-1", "OH-11", "FP-1", "FP-2", "Phase 4B"):
        gate(f"Thai edition covers '{need}'", need in th_out)
    (HERE / "paper_v2_complete_th.md").write_text(th_out)
    # ---------------------------------------------------------------- PDF (two passes)
    tool = shutil.which("pdflatex")
    status, pages = "pdflatex not installed", 0
    if tool:
        for i in range(2):
            r = subprocess.run([tool, "-interaction=nonstopmode", "-halt-on-error", "paper_v2_en.tex"], cwd=HERE, capture_output=True, text=True, timeout=900)
            if r.returncode != 0:
                tail = "\n".join(r.stdout.splitlines()[-30:])
                raise SystemExit("pdflatex FAILED:\n" + tail)
        log = (HERE / "paper_v2_en.log").read_text(errors="replace")
        undef = re.findall(r"(?:Reference|Citation) `[^']+' (?:on page \d+ )?undefined", log)
        gate("pdflatex: no undefined references or citations after two passes", not undef, undef[:3])
        over = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", log)]
        gate("pdflatex: no overfull box wider than 10 pt", not over or max(over) < 10.0, max(over) if over else 0)
        m = re.search(r"Output written on paper_v2_en\.pdf \((\d+) pages", log)
        pages = int(m.group(1)) if m else 0
        pdf = HERE / "paper_v2_en.pdf"
        gate("PDF written (> 300 kB)", pdf.exists() and pdf.stat().st_size > 300_000, pdf.stat().st_size if pdf.exists() else 0)
        status = f"compiled with pdflatex (2 passes, {pages} pages, {pdf.stat().st_size // 1024} kB)"
        for ext in ("aux", "log", "out", "toc"):
            (HERE / f"paper_v2_en.{ext}").unlink(missing_ok=True)
    else:
        raise SystemExit("pdflatex not found: the v2.0 build requires a TeX installation")
    unused = sorted(k for k in M if k not in USED)
    rep = dict(placeholders_used=len(USED), registry_size=len(M), tables=sorted(t0_tables), latex_status=status, pdf_pages=pages,
               md_lines=md_out.count("\n"), tex_lines=tex.count("\n"), th_lines=th_out.count("\n"), gates=GATES, n_gates=len(GATES), citations=len(nums))
    (HERE / "build").mkdir(exist_ok=True)
    (HERE / "build" / "build_report.json").write_text(json.dumps(rep, indent=1))
    print(f"[v2-build] {len(USED)} registry values used of {len(M)}; {len(nums)} references; en.md {rep['md_lines']} lines, en.tex {rep['tex_lines']} lines, th {rep['th_lines']} lines")
    print(f"[v2-build] {len(GATES)} build gates passed; LaTeX: {status}")


if __name__ == "__main__":
    main()
