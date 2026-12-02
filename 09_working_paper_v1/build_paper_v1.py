#!/usr/bin/env python3
"""
build_paper_v1.py — Milestone v1.0, Module 3: build Technical Working Paper v1.0 from templates + v1_master_metrics.json.

Single source of truth: every number in the output comes from v1_master_metrics.json (registry values or auto-generated tables).
Templates (templates/):
  paper_v1_en.md.tmpl         canonical English text (Markdown + LaTeX math + {{placeholders}} + claim tags)
  paper_v1_en.tex.tmpl        GENERATED from the .md template by the converter in this file (preamble + body), then filled
  paper_v1_summary_th.md.tmpl Thai technical summary (Markdown)
Placeholder syntax:  {{key}} (4 significant digits) | {{key|e3}} sci, 3 decimals | {{key|f3}} fixed | {{key|g3}} | {{key|int}} | {{key|pct1}} | {{key|s}} raw string
                     {{TABLE:name}} auto-generated table | claim tags [[PT]] [[VC]] [[EJ]] [[CA]] [[OL]]
Outputs: paper_v1_en.tex (+ paper_v1_en.pdf when pdflatex is installed), paper_v1_en.md, paper_v1_summary_th.md, build_report.json
Hard gates (AssertionError): unresolved placeholder, missing registry key, NaN/None/inf in the output, non-ASCII character left in the .tex,
unbalanced math delimiters, missing figure file, missing claim-scope section, missing claim tags in Sections 2-6.
"""
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TPL = HERE / "templates"
MET = json.loads((HERE / "v1_master_metrics.json").read_text())
M = MET["metrics"]
TAB = MET["tables"]
USED = set()
V = dict(M)          # registry + structural values added in main()

TAGS = {"PT": ("PROVEN THEOREM", "PROVEN THEOREM"), "VC": ("VERIFIED CONSTRUCTION", "VERIFIED CONSTRUCTION"),
        "EJ": ("EXACT-JET NUMERICAL EVIDENCE", "EXACT-JET NUMERICAL EVIDENCE"), "CA": ("CONDITIONAL ASSUMPTION", "CONDITIONAL ASSUMPTION"),
        "OL": ("OPEN LIMIT", "OPEN LIMIT")}


# ============================================================================================================ number formatting
def sci_math(v, d, inmath=False):
    if v == 0:
        return "0"
    e = int(math.floor(math.log10(abs(v))))
    m = v / 10**e
    if round(abs(m), d) >= 10:
        m /= 10; e += 1
    s = f"{m:.{d}f}"
    inner = f"{s}\\times10^{{{e}}}" if e != 0 else s
    return inner if inmath else f"${inner}$"


def fmt(v, spec="g4", tex=False, inmath=False):
    if spec == "s" or isinstance(v, str):
        return esc(str(v)) if tex else str(v)
    if isinstance(v, bool):
        return "yes" if v else "no"
    assert isinstance(v, (int, float)) and math.isfinite(v), f"non-finite value {v}"
    m = re.fullmatch(r"([egf])(\d+)", spec)
    if spec == "int":
        return str(int(round(v)))
    if spec.startswith("pct"):
        return f"{100 * v:.{int(spec[3:])}f}" + ("\\%" if (tex or inmath) else "%")
    assert m, f"bad format spec {spec}"
    kind, d = m.group(1), int(m.group(2))
    if kind == "e":
        return sci_math(v, d, inmath)
    if kind == "f":
        s = f"{v:.{d}f}"
    else:
        s = f"{v:.{d}g}"
        if "e" in s:
            return sci_math(v, max(d - 1, 0), inmath)
    return f"${s}$" if (s.startswith("-") and not inmath) else s


PH = re.compile(r"\{\{\s*([^{}|]+?)\s*(?:\|\s*([^{}]+?)\s*)?\}\}")


def fill(text, tables, tex=False):
    def rep(m):
        key, spec = m.group(1), m.group(2) or "g4"
        inmath = len(re.findall(r"(?<!\\)\$", text[: m.start()])) % 2 == 1
        if key.startswith("TABLE:"):
            name = key[6:]
            assert name in tables, f"unknown table {name}"
            return tables[name]
        assert key in V, f"template placeholder {{{{{key}}}}} has no registry entry"
        USED.add(key)
        return fmt(V[key], spec, tex, inmath)
    return PH.sub(rep, text)


# ============================================================================================================ auto tables (markdown pipe tables)
def cell(x, n=70):
    if isinstance(x, float):
        s = f"{x:.4g}"
    else:
        s = "" if x is None else str(x)
    s = s.replace("|", "\u2223").replace("\n", " ")
    s = re.sub(r"\binf\b", "infinity", s)  # source labels use 'inf' for infinity; keep the NaN/inf lint strict
    return s  # never truncate: tables wrap in LaTeX instead (the width argument is kept only for call-site compatibility)


def mdtable(head, rows, align=None):
    L = ["| " + " | ".join(head) + " |", "|" + "|".join((align or ["---"] * len(head))) + "|"]
    for r in rows:
        L.append("| " + " | ".join(r) + " |")
    return "\n".join(L)


def build_tables():
    T = {}
    sc = TAB["scorecard_M11"]
    T["scorecard"] = mdtable(["Category", "Quantity", "Prediction", "Observation / criterion", "z", "Status"],
                             [[cell(r["category"], 20), cell(r["quantity"], 80), cell(r["prediction"], 22), cell(r["observation"], 40),
                               "" if r["z"] is None else f"{r['z']:+.2f}", cell(r["status"], 14)] for r in sc])
    hh = TAB["head_to_head"]
    T["head2head"] = mdtable(["Item", "LQC (M6/M7)", "DHOST Ia (M8/M9)", "Canonical cuscuton (M10)", "B1+K (M11)"],
                             [[cell(r["item"], 40), cell(r["LQC"], 60), cell(r["DHOST"], 60), cell(r["cuscuton"], 60), cell(r.get("subluminal_M11", ""), 70)] for r in hh])
    T["crosschecks"] = mdtable(["Quantity checked across missions", "Values", "max rel. diff.", "tol."],
                               [[cell(c["name"], 60), cell("; ".join(f"{k}={v:.8g}" for k, v in c["values"].items()), 90), f"{c['max_rel_diff']:.1e}", f"{c['tol']:.0e}"] for c in TAB["cross_checks"]])
    T["zscores"] = mdtable(["Observable", "Model", "Prediction", "z", "Status", "Note"],
                           [[cell(r["label"], 32), cell(r["model"], 30), f"{r['pred']:.4g}", f"{r['z']:+.2f}", r["status"], cell(r["note"], 60)] for r in TAB["zscores"]])
    cv = TAB["convergence_M11"]
    T["convergence"] = mdtable(["Item", "a", "b", "rel.", "Note"],
                               [[cell(r["item"], 80), cell(r.get("value_a"), 14), cell(r.get("value_b"), 14), cell(r.get("rel"), 10), cell(r.get("note", ""), 50)] for r in cv])
    T["criteria"] = mdtable(["#", "Criterion (specification)", "Result"],
                            [[str(i + 1), cell(c["name"].replace("_", " "), 40), "PASS" if c["passed"] else "FAIL"] for i, c in enumerate(TAB["M11_criteria"])])
    cs = TAB["cross_scan"]["backgrounds"]
    T["crossscan"] = mdtable(["Exact background (seed)", "P-dot", "H-dot", "points", "healthy", "healthy and subluminal", "min c_s^2(UV) over healthy"],
                             [[str(k), cell(v["Pd"]), cell(v["Hdot"]), str(v["n"]), str(v["n_healthy"]), str(v["n_subluminal_healthy"]), f"{v['min_cs2_UV_healthy']:.4f}"] for k, v in cs.items()])
    sc_ = TAB["sc_EB"]
    EBs = sorted(sc_["M11"], key=float)
    T["lambda_window"] = mdtable(["E_B [GeV]", "Lambda_min M10 [GeV]", "Lambda_min M11 [GeV]", "T_b [GeV]", "T_b/Lambda_min (M11)", "min L3/H_B (M10)", "min L3/H_B (M11)"],
                                 [[f"{float(e):.0e}", f"{sc_['M10'][e]['Lambda_min_GeV']:.3e}", f"{sc_['M11'][e]['Lambda_min_GeV']:.3e}", f"{sc_['M11'][e]['T_b_GeV']:.3e}",
                                   f"{sc_['M11'][e]['T_b_over_Lambda']:.2f}", f"{sc_['M10'][e]['min_L3_bounce']:.2f}", f"{sc_['M11'][e]['min_L3_bounce']:.2f}"] for e in EBs])
    return T


# ============================================================================================================ markdown -> LaTeX converter
UNI = {"\u00d7": r"$\times$", "\u00b1": r"$\pm$", "\u2264": r"$\le$", "\u2265": r"$\ge$", "\u2192": r"$\to$", "\u2190": r"$\leftarrow$", "\u2248": r"$\approx$",
       "\u2260": r"$\ne$", "\u03b3": r"$\gamma$", "\u03b2": r"$\beta$", "\u03b1": r"$\alpha$", "\u03b5": r"$\epsilon$", "\u03b7": r"$\eta$", "\u03ba": r"$\kappa$",
       "\u03bb": r"$\lambda$", "\u03bc": r"$\mu$", "\u03c0": r"$\pi$", "\u03c3": r"$\sigma$", "\u03c4": r"$\tau$", "\u03c6": r"$\phi$", "\u03a6": r"$\Phi$",
       "\u03a8": r"$\Psi$", "\u03b6": r"$\zeta$", "\u03c7": r"$\chi$", "\u0394": r"$\Delta$", "\u039b": r"$\Lambda$", "\u03a9": r"$\Omega$", "\u03c9": r"$\omega$",
       "\u2223": r"$\mid$", "\u2026": r"\ldots{}", "\u2013": "--", "\u2014": "---", "\u2018": "`", "\u2019": "'", "\u201c": "``", "\u201d": "''", "\u00a0": "~",
       "\u2208": r"$\in$", "\u221e": r"$\infty$", "\u2202": r"$\partial$", "\u00b2": r"$^2$", "\u00b3": r"$^3$", "\u2260": r"$\ne$", "\u223c": r"$\sim$",
       "\u22c5": r"$\cdot$", "\u2212": r"$-$", "\u2113": r"$\ell$", "\u2211": r"$\sum$", "\u221a": r"$\surd$", "\u2243": r"$\simeq$", "\u00b7": r"$\cdot$", "\u2032": "'",
       "\u2260": r"$\ne$", "\u00e9": r"\'e", "\u00f6": r'\"o', "\u00fc": r'\"u', "\u00e1": r"\'a", "\u2020": r"$^\dagger$", "\u2192": r"$\to$", "\u21d2": r"$\Rightarrow$",
       "\u03b4": r"$\delta$", "\u03c1": r"$\rho$", "\u03bd": r"$\nu$", "\u03b8": r"$\theta$", "\u2207": r"$\nabla$", "\u2260": r"$\ne$", "\u00ab": "<<", "\u00bb": ">>"}


def esc(t):
    for a, b in (("\\", "\x01"), ("{", r"\{"), ("}", r"\}"), ("&", r"\&"), ("%", r"\%"), ("#", r"\#"), ("_", r"\_"), ("^", r"\^{}"), ("~", r"\~{}"), ("<", r"$<$"), (">", r"$>$")):
        t = t.replace(a, b)
    return t.replace("\x01", r"\textbackslash{}")


def inline(t):
    """markdown inline -> latex (math protected)."""
    mats = []

    def keep(m):
        mats.append(m.group(0)); return f"\x00{len(mats) - 1}\x00"

    def raw_keep(x):
        mats.append(x); return f"\x00{len(mats) - 1}\x00"
    t = re.sub(r"\{\{[^{}]*\}\}", keep, t)
    t = re.sub(r"\$(?:[^$\\]|\\.)+\$", keep, t)
    t = CITE.sub(lambda m: raw_keep("~\\cite{" + ",".join(re.split(r"\s*;\s*@", m.group(1))) + "}"), t)
    codes = []

    def kc(m):
        codes.append(m.group(1)); return f"\x02{len(codes) - 1}\x02"
    t = re.sub(r"`([^`]+)`", kc, t)
    t = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: f"\x03{m.group(1)}\x03", t)
    t = esc(t)
    t = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", t)
    t = re.sub(r"\x03(PT|VC|EJ|CA|OL)\x03", lambda m: r"\claim{" + TAGS[m.group(1)][0] + "}", t)
    t = re.sub(r"\x02(\d+)\x02", lambda m: r"\texttt{" + esc(codes[int(m.group(1))]) + "}", t)
    while "\x00" in t:
        t = re.sub(r"\x00(\d+)\x00", lambda m: mats[int(m.group(1))], t)
    for a, b in UNI.items():
        t = t.replace(a, b)
    return t



# ============================================================================================================ table typesetting
GREEK_W = {w: "\\" + w for w in ("alpha beta gamma delta epsilon zeta eta theta kappa lambda mu nu xi pi rho sigma tau phi chi psi omega "
                                 "Gamma Delta Theta Lambda Xi Pi Sigma Phi Psi Omega").split()}
BASE_SPECIAL = {"dN": r"\mathrm{d}N", "Dhat": r"\hat{D}", "Hdot": r"\dot H", "Pdot": r"\dot P"}


def _subscript(sub):
    parts = []
    for q in sub.split(","):
        if re.fullmatch(r"[A-Za-z]|\d+(\.\d+)?", q):
            parts.append(q)
        elif q in GREEK_W:
            parts.append(GREEK_W[q])
        else:
            parts.append(r"\mathrm{" + q + "}")
    return ",".join(parts)


def _ident(m):
    base, subs, sup = m.group(1), m.group(2) or "", m.group(3) or ""
    b = BASE_SPECIAL.get(base) or GREEK_W.get(base) or (base if len(base) == 1 else r"\mathrm{" + base + "}")
    out = b
    sub = "".join(x[1:] for x in re.findall(r"_[^_^]+", subs)) if subs else ""
    if sub:
        out += "_{" + _subscript(sub) + "}"
    if sup:
        e = sup[1:].strip("()")
        e = e if re.fullmatch(r"\d+", e) else r"\mathrm{" + e + "}"
        out += "^{" + (("(" + e + ")") if sup[1:].startswith("(") else e) + "}"
    return "$" + out + "$"


IDENT = re.compile(r"(?<![\\\w$])([A-Za-z]+)((?:_(?:[A-Za-z0-9]+(?:\.\d+)?)(?:,[a-z]{2,})?)+)?(\^(?:\([^)\s]*\)|[A-Za-z0-9]+))?(?![\w])")


def texify_text(t):
    """plain-text cell fragment (no $) -> fragment with LaTeX math for the symbols that appear in the JSON-derived tables."""
    keep = []

    def K(x):
        keep.append(x); return f"\x05{len(keep) - 1}\x05"

    def sci(m):
        mant, ex = m.group(1), int(m.group(2))
        if float(mant) == 0:
            return "0"
        return K(rf"${'' if float(mant) == 1 else mant + r'{\times}'}10^{{{ex}}}$")
    t = re.sub(r"min_\{([^{}]*)\}", lambda m: K(r"$\min_{" + m.group(1).replace("\u2223", "|").replace("<=", r"\le ").replace(">=", r"\ge ") + "}$"), t)
    t = re.sub(r"\bHdot~", lambda m: K(r"$\dot{\tilde H}$"), t)
    t = re.sub(r"\b(Theta|[A-Za-z])~", lambda m: K(r"$\tilde " + ("\\Theta" if m.group(1) == "Theta" else m.group(1)) + "$"), t)
    t = re.sub(r"10\^(-?\d+(?:\.\d+)?)[eE]([+-]?\d+)", lambda m: K(rf"$10^{{{m.group(1)}\times10^{{{int(m.group(2))}}}}}$"), t)
    t = re.sub(r"(?<![A-Za-z_\d.])(\d+(?:\.\d+)?)[eE]([+-]?\d+)(?![\w.])", sci, t)
    t = re.sub(r"\)[eE]([+-]?\d+)(?![\w.])", lambda m: ")" + K(rf"$\times10^{{{int(m.group(1))}}}$"), t)
    t = re.sub(r"(\d+)\*sqrt\((\d+)\)/(\d+)", lambda m: K(rf"${m.group(1)}\sqrt{{{m.group(2)}}}/{m.group(3)}$"), t)
    t = re.sub(r"sqrt\(([^()]*)\)", lambda m: K(r"$\sqrt{" + texify_text(m.group(1)).replace("$", "") + "}$"), t)
    for a, b in (("<=", r"$\le$"), (">=", r"$\ge$"), ("=>", r"$\Rightarrow$"), ("->", r"$\to$"), ("+-", r"$\pm$"), ("<<", r"$\ll$"), (">>", r"$\gg$")):
        t = t.replace(a, K(b))
    t = re.sub(r"\bPhibar\b", lambda m: K(r"$\bar\Phi$"), t)
    t = re.sub(r"\bDhat\b", lambda m: K(r"$\hat D$"), t)
    t = re.sub(r"(?<=\))\^2", lambda m: K(r"$^2$"), t)
    t = re.sub(r"\b([A-Z])-?dot\b", lambda m: K(rf"$\dot {m.group(1)}$"), t)
    t = IDENT.sub(lambda m: K(_ident(m)) if (m.group(2) or m.group(3)) else m.group(0), t)
    t = re.sub(r"\b(" + "|".join(sorted(GREEK_W, key=len, reverse=True)) + r")\b", lambda m: K("$" + GREEK_W[m.group(1)] + "$"), t)
    t = re.sub(r"(?<=[A-Za-z0-9)])/(?=[A-Za-z(])", "/\x04", t)       # allow a line break after '/'
    while "\x05" in t:
        t = re.sub(r"\x05(\d+)\x05", lambda m: keep[int(m.group(1))], t)
    return t


def texify_cell(c):
    return "".join(p if i % 2 else texify_text(p) for i, p in enumerate(re.split(r"(\$[^$]*\$)", c)))


def table_to_tex(head, body):
    n = len(head)
    rows = [[texify_cell(c) for c in (r + [""] * n)[:n]] for r in body]
    hd = [texify_cell(c) for c in head]
    raw = [head] + [(r + [""] * n)[:n] for r in body]
    # width estimate of the rendered text: a scientific number "1.469e-12" typesets as "1.469x10^-12" (wider than its source)
    raw = [[re.sub(r"(\d+(?:\.\d+)?)[eE]([+-]?)0*(\d+)", lambda m: m.group(1) + "xxxx10" + m.group(2) + m.group(3), c) for c in r] for r in raw]
    CH = 0.0068                                            # width of one \scriptsize character in units of \textwidth
    wts, minw = [], []
    for j in range(n):
        lens = [len(r[j]) for r in raw]
        words = [len(w) for r in raw[1:] for w in re.split(r"[\s/]+", r[j])] + [1.45 * len(w) + 2 for w in re.split(r"[\s/]+", raw[0][j])]
        wts.append(max(4.0, 0.55 * min(max(lens), 90) + 0.45 * (sum(lens) / len(lens))))
        minw.append((min(max(words), 22) + 2.6) * CH)
    tot = sum(wts)
    fr = [max(minw[j], 0.97 * wts[j] / tot) for j in range(n)]
    ex = sum(fr) - 0.985
    if ex > 0:                                             # shave the columns that exceed their minimum
        free = [max(f - m, 0) for f, m in zip(fr, minw)]
        fs = sum(free) or 1.0
        fr = [f - ex * fx / fs for f, fx in zip(fr, free)]
    cols = "".join(r">{\raggedright\arraybackslash}p{\dimexpr " + f"{f:.4f}" + r"\textwidth-5pt\relax}" for f in fr)
    tb = [r"{\scriptsize\setlength{\tabcolsep}{2.5pt}\renewcommand{\arraystretch}{1.12}", r"\begin{longtable}{" + cols + "}", r"\hline",
          " & ".join(r"\textbf{" + inline(c) + "}" for c in hd) + r" \\ \hline", r"\endhead"]
    def cellx(c):
        x = inline(c)
        return r"\mbox{" + x + "}" if re.fullmatch(r"[+-]?[\d.]+|[+-]?\d+(\.\d+)?\$\{\\times\}10\^\{-?\d+\}\$|\$.*\$", c) and len(c) < 24 else x
    for r in rows:
        tb.append(" & ".join(cellx(c) for c in r) + r" \\")
    tb += [r"\hline", r"\end{longtable}", "}"]
    return "\n".join(tb).replace("\x04", r"\allowbreak{}")


def md2tex(md, meta):
    out = []
    lines = md.split("\n")
    i = 0
    app = False
    sec = {1: 0, 2: 0}
    in_abs = False
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("@"):
            if ln.startswith("@abstract"):
                out.append(r"\begin{abstract}"); in_abs = True
            elif ln.startswith("@endabstract"):
                out.append(r"\end{abstract}"); in_abs = False
            elif ln.startswith("@appendix"):
                out.append(r"\appendix"); app = True
            i += 1; continue
        if ln.startswith("$$") and ln.strip().endswith("$$") and len(ln.strip()) > 4:
            out.append(r"\begin{equation*}" + "\n" + ln.strip()[2:-2].rstrip(",.") + "\n" + r"\end{equation*}"); i += 1; continue
        if ln.startswith("$$"):
            body = []
            if ln.strip() != "$$":
                body.append(ln.strip()[2:])
            i += 1
            while not lines[i].startswith("$$"):
                body.append(lines[i]); i += 1
            out.append(r"\begin{equation*}" + "\n" + "\n".join(body) + "\n" + r"\end{equation*}"); i += 1; continue
        m = re.match(r"(#{1,3}) (.*)", ln)
        if m and m.group(2) == "References":
            i += 1; continue                      # thebibliography prints its own heading
        if m:
            lvl = len(m.group(1)); cmd = {1: "section", 2: "subsection", 3: "subsubsection"}[lvl]
            out.append("\\" + cmd + "{" + inline(m.group(2)) + "}"); i += 1; continue
        m = re.match(r"!\[(.*)\]\((.*?)\)", ln)
        if m:
            out.append("\\begin{figure*}[t]\n\\centering\n\\includegraphics[width=\\textwidth]{" + m.group(2) + ".pdf}\n\\caption{" + inline(m.group(1)) + "}\n\\end{figure*}"); i += 1; continue
        if re.fullmatch(r"\{\{TABLE:[A-Za-z0-9_]+\}\}", ln.strip()):
            out.append(ln.strip()); i += 1; continue
        if ln.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")]); i += 1
            out.append(table_to_tex(rows[0], [r for r in rows[2:]])); continue
        if re.match(r"[-*] \[@", ln):
            bib = []
            while i < len(lines) and re.match(r"[-*] \[@", lines[i]):
                mm = re.match(r"[-*] \[@([A-Za-z0-9_]+)\]\s*(.*)", lines[i]); bib.append((mm.group(1), mm.group(2))); i += 1
            out.append("\\begin{thebibliography}{99}\n" + "\n".join("\\bibitem{" + k + "} " + inline(v) for k, v in bib) + "\n\\end{thebibliography}"); continue
        if re.match(r"\s*[-*] ", ln):
            items = []
            while i < len(lines) and re.match(r"\s*[-*] ", lines[i]):
                cur = re.sub(r"^\s*[-*] ", "", lines[i]); i += 1
                while i < len(lines) and lines[i].startswith("  ") and not re.match(r"\s*[-*] ", lines[i]) and lines[i].strip():
                    cur += " " + lines[i].strip(); i += 1
                items.append(cur)
            out.append("\\begin{itemize}\n" + "\n".join("\\item " + inline(x) for x in items) + "\n\\end{itemize}"); continue
        if re.match(r"\d+\. ", ln):
            items = []
            while i < len(lines) and re.match(r"\d+\. ", lines[i]):
                cur = re.sub(r"^\d+\. ", "", lines[i]); i += 1
                while i < len(lines) and lines[i].startswith("   ") and lines[i].strip():
                    cur += " " + lines[i].strip(); i += 1
                items.append(cur)
            out.append("\\begin{enumerate}\n" + "\n".join("\\item " + inline(x) for x in items) + "\n\\end{enumerate}"); continue
        if ln.strip() == "---":
            i += 1; continue
        if ln.strip() == "":
            out.append(""); i += 1; continue
        para = [ln]; i += 1
        while i < len(lines) and lines[i].strip() and not re.match(r"(#|\||!\[|@|\$\$|\s*[-*] |\d+\. )", lines[i]):
            para.append(lines[i]); i += 1
        out.append(inline(" ".join(para)))
    return "\n".join(out)


PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{longtable}
\usepackage{array}
\usepackage[margin=2.2cm]{geometry}
\usepackage{xcolor}
\usepackage{microtype}
\usepackage[colorlinks=true,linkcolor=blue!50!black,citecolor=blue!50!black,urlcolor=blue!50!black]{hyperref}
\newcommand{\claim}[1]{\textsc{\small[\,#1\,]}}
\setlength{\parskip}{0.45em}\setlength{\parindent}{0pt}
\title{@TITLE@}
\author{@AUTHOR@}
\date{@DATE@}
\begin{document}
\maketitle
"""


def meta_of(md):
    meta = {}
    for ln in md.split("\n"):
        m = re.match(r"@(title|author|date) (.*)", ln)
        if m:
            meta[m.group(1)] = m.group(2).strip()
    return meta


def strip_meta(md):
    return "\n".join(l for l in md.split("\n") if not re.match(r"@(title|author|date) ", l))


# ============================================================================================================ md rendering (claim tags, heading numbers, figures)
CITE = re.compile(r"\[@([A-Za-z0-9_]+(?:\s*;\s*@[A-Za-z0-9_]+)*)\]")


def bib_keys(text):
    return re.findall(r"^[-*] \[@([A-Za-z0-9_]+)\]", text, re.M)


def cite_numbers(text):
    keys = bib_keys(text)
    cited = [k for g in CITE.findall(text) for k in re.split(r"\s*;\s*@", g)]
    assert keys, "no bibliography entries"
    assert len(keys) == len(set(keys)), "duplicate bibliography keys"
    miss = sorted(set(cited) - set(keys))
    assert not miss, f"citation keys without bibliography entry: {miss}"
    unused = sorted(set(keys) - set(cited))
    assert not unused, f"bibliography entries never cited: {unused}"
    return {k: i + 1 for i, k in enumerate(keys)}


def md_render(text):
    nums = cite_numbers(text)
    text = re.sub(r"^[-*] \[@([A-Za-z0-9_]+)\] ", lambda m: f"- [{nums[m.group(1)]}] ", text, flags=re.M)
    text = CITE.sub(lambda m: "[" + ", ".join(str(nums[k]) for k in re.split(r"\s*;\s*@", m.group(1))) + "]", text)
    text = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: f"**[{TAGS[m.group(1)][1]}]**", text)
    sec = [0, 0]; app = False; out = []
    for ln in text.split("\n"):
        if ln.startswith("@abstract"):
            out.append("## Abstract"); continue
        if ln.startswith(("@endabstract", "@title", "@author", "@date")):
            continue
        if ln.startswith("@appendix"):
            app = True; sec = [0, 0]; continue
        m = re.match(r"(#{1,3}) (.*)", ln)
        if m:
            lv = len(m.group(1))
            if lv == 1 and m.group(2) == "References":
                out.append("## References"); continue
            if lv == 1:
                sec[0] += 1; sec[1] = 0
                num = chr(64 + sec[0]) if app else str(sec[0])
                out.append(f"## {'Appendix ' if app else ''}{num}. {m.group(2)}"); continue
            if lv == 2:
                sec[1] += 1
                num = (chr(64 + sec[0]) if app else str(sec[0])) + f".{sec[1]}"
                out.append(f"### {num} {m.group(2)}"); continue
            out.append(f"#### {m.group(2)}"); continue
        mm = re.match(r"!\[(.*)\]\((.*?)\)$", ln)
        if mm:
            out.append(f"![{mm.group(1)}]({mm.group(2)}.png)"); continue
        out.append(ln)
    return "\n".join(out)


# ============================================================================================================ gates
BAD = re.compile(r"\b(nan|NaN|None|inf)\b")


def gate_text(name, txt, ascii_only=False):
    assert "{{" not in txt and "}}" not in txt.replace("}}}", "").replace("\\}\\}", "") or re.search(r"\{\{", txt) is None, f"{name}: unresolved placeholder"
    assert not re.search(r"\{\{", txt), f"{name}: unresolved placeholder"
    bad = [m.group(0) for m in BAD.finditer(re.sub(r"\$[^$]*\$", "", txt))]
    assert not bad, f"{name}: forbidden tokens {sorted(set(bad))[:5]}"
    if ascii_only:
        na = sorted({c for c in txt if ord(c) > 127})
        assert not na, f"{name}: non-ASCII characters left in LaTeX: {na[:10]}"
    # balanced $ (ignoring escaped \$)
    stripped = txt.replace("\\$", "")
    assert stripped.count("$") % 2 == 0, f"{name}: unbalanced math delimiters"


def main():
    TPL.mkdir(exist_ok=True)
    tables = build_tables()
    en_md = (TPL / "paper_v1_en.md.tmpl").read_text()
    heads = re.findall(r"^# (.*)", en_md.split("@appendix")[0], re.M)
    V["claimscope_section"] = 1 + [h.startswith("Claim Scope") for h in heads].index(True)
    V["cross_n"] = len(TAB["cross_checks"])
    th_md = (TPL / "paper_v1_summary_th.md.tmpl").read_text()
    meta = meta_of(en_md)
    # claim-scope hygiene on the TEMPLATE
    assert re.search(r"^# Claim Scope", en_md, re.M), "dedicated Claim Scope section missing"
    secs = re.split(r"^# ", en_md, flags=re.M)
    for s_ in secs:
        if re.match(r"(Planckian|Sub-Planckian|Zero-DOF|Explicit|Bounded)", s_):
            assert re.search(r"\[\[(PT|VC|EJ)\]\]", s_), f"section without claim tag: {s_[:40]}"
    for tag in ("PT", "VC", "EJ", "CA", "OL"):
        assert f"[[{tag}]]" in en_md, f"claim tag {tag} never used"
    # ---------------------------------------------------------------- English markdown
    md_filled = fill(en_md, tables)
    md_out = md_render(md_filled)
    title = fill(meta["title"], tables)
    md_out = f"# {title}\n\n**{fill(meta['author'], tables)}** — {fill(meta['date'], tables)}\n\n" + md_out
    gate_text("paper_v1_en.md", md_out)
    for f in re.findall(r"\]\((figures/[^)]+\.png)\)", md_out):
        assert (HERE / f).exists(), f"missing figure {f}"
    (HERE / "paper_v1_en.md").write_text(md_out)
    # ---------------------------------------------------------------- LaTeX: generate the .tex template from the .md template, fill, check
    body_tpl = md2tex(strip_meta(en_md), meta)
    tex_tpl = PREAMBLE.replace("@TITLE@", esc(meta["title"])).replace("@AUTHOR@", esc(meta["author"]).replace("; ", r"\\ ")).replace("@DATE@", esc(meta["date"])) + body_tpl + "\n\\end{document}\n"
    (TPL / "paper_v1_en.tex.tmpl").write_text(tex_tpl)
    # fill placeholders AFTER conversion: tables are converted separately (so cells are escaped)
    tex_tables = {k: md2tex(v, meta) for k, v in tables.items()}
    tex_filled = fill(tex_tpl, tex_tables, tex=True)
    for a, b in UNI.items():
        tex_filled = tex_filled.replace(a, b)
    tex_filled = tex_filled.replace("\\textbackslash{}x00", "")
    gate_text("paper_v1_en.tex", tex_filled, ascii_only=True)
    for f in re.findall(r"\\includegraphics\[[^\]]*\]\{([^}]+)\}", tex_filled):
        assert (HERE / f).exists(), f"missing figure {f}"
    for env in ("figure*", "longtable", "itemize", "enumerate", "equation*", "abstract", "thebibliography"):
        assert tex_filled.count(f"\\begin{{{env}}}") == tex_filled.count(f"\\end{{{env}}}"), f"unbalanced {env}"
    assert tex_filled.count("{") - tex_filled.count("\\{") == tex_filled.count("}") - tex_filled.count("\\}"), "unbalanced braces in LaTeX"
    (HERE / "paper_v1_en.tex").write_text(tex_filled)
    # ---------------------------------------------------------------- Thai summary
    th_out = fill(th_md, tables)
    th_out = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: f"**[{TAGS[m.group(1)][1]}]**", th_out)
    gate_text("paper_v1_summary_th.md", th_out)
    (HERE / "paper_v1_summary_th.md").write_text(th_out)
    # ---------------------------------------------------------------- PDF
    status = "pdflatex not installed: LaTeX syntax gates passed; compile with `pdflatex paper_v1_en.tex` (twice)"
    pdf = None
    tool = shutil.which("pdflatex")
    if tool:
        ok = True
        for _ in range(2):
            r = subprocess.run([tool, "-interaction=nonstopmode", "-halt-on-error", "paper_v1_en.tex"], cwd=HERE, capture_output=True, text=True, timeout=600)
            if r.returncode != 0:
                ok = False
                tail = "\n".join(r.stdout.splitlines()[-25:])
                status = "pdflatex FAILED:\n" + tail
                break
        if ok:
            pdf = HERE / "paper_v1_en.pdf"
            assert pdf.exists() and pdf.stat().st_size > 100_000, "pdf missing or too small"
            status = f"compiled with pdflatex ({pdf.stat().st_size // 1024} kB)"
            for ext in ("aux", "log", "out", "toc"):
                (HERE / f"paper_v1_en.{ext}").unlink(missing_ok=True)
    unused = sorted(k for k in M if k not in USED)
    rep = dict(placeholders_used=len(USED), registry_size=len(M), tables=sorted(tables), latex_status=status, pdf=bool(pdf),
               md_lines=md_out.count("\n"), tex_lines=tex_filled.count("\n"), th_lines=th_out.count("\n"))
    (HERE / "build_report.json").write_text(json.dumps(rep, indent=1))
    print(f"[v1-build] {len(USED)} registry values used of {len(M)}; en.md {rep['md_lines']} lines, en.tex {rep['tex_lines']} lines, th {rep['th_lines']} lines")
    print(f"[v1-build] LaTeX: {status.splitlines()[0]}")
    assert not status.startswith("pdflatex FAILED"), status


if __name__ == "__main__":
    main()
