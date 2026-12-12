#!/usr/bin/env python3
r"""
paper_engine_v2_1.py - Markdown -> LaTeX / Markdown engine of Working Paper v2.1.

Provenance (stated in PROVENANCE_MANIFEST.md, section "Build engine")
---------------------------------------------------------------------
Working Paper v2.0 (11_working_paper_v2/build_paper_v2.py) imported the v1.0.1 engine 09_working_paper_v1/build_paper_v1.py
read-only and layered a v2 table typesetter on top of it.  Neither 09_ nor 11_ is present in this workspace.  11_ survives as the
byte-exact snapshot inputs/v2_0_snapshot/11_working_paper_v2/, which contains build_paper_v2.py but not build_paper_v1.py.
This module therefore
  (1) executes, unchanged, the v2.0 layer that the snapshot contains: the table-token list TOKENS, the converter tx2, the
      column-width model _wlen/table_to_tex2, the pipe-safe mdtable, the lint regex RAW and strip_math/tex_table_lint/
      tex_text_lint (AST-extracted from the snapshot after its sha256 is checked; no line is copied or edited);
  (2) re-implements the v1.0.1 layer that the v2.0 build called through `b1.` (meta parsing, placeholder filling, citation
      numbering, Markdown rendering, Markdown -> LaTeX, and the identifier/number converter of table cells) from the
      conventions visible in the v2.0 outputs;
  (3) is validated by tools/regress_engine_v2_0.py, which drives the v2.0 build steps with this engine on the v2.0 template
      and registry and compares the result with the delivered v2.0 paper_v2_en.tex / paper_v2_en.md.
Mode flag `V21` (default True) switches on the five v2.1 corrections; `V21 = False` reproduces the v2.0 conventions for the
regression only.  v2.1 corrections handled here:
  * figures: \begin{figure}[htbp], width=\textwidth,height=0.78\textheight,keepaspectratio, \label{fig:<name>};
  * *italic* outside math -> \textit{...} (v2.0 printed the asterisks);
  * no space before ~\cite (v2.0 printed " ~\cite");
  * \FloatBarrier before \appendix and before the bibliography (placeins), float fractions in the preamble;
  * table numbers keep a printed unit mantissa ("1.0e-12" -> 1.0x10^-12, two significant figures; v2.0 dropped it);
  * multi-letter identifiers with underscores (pass_all, centres_hp) are set as escaped code, not as math subscripts;
  * a sign in front of a number in a table cell is a math minus (v2.0 printed a hyphen).
"""
import ast
import hashlib
import json
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SNAP = HERE / "inputs" / "v2_0_snapshot" / "11_working_paper_v2"
V20_BUILD = SNAP / "build_paper_v2.py"
V21 = True

TAGS = {"PT": ("PROVEN THEOREM", "PROVEN THEOREM"), "VC": ("VERIFIED CONSTRUCTION", "VERIFIED CONSTRUCTION"),
        "EJ": ("EXACT-JET NUMERICAL EVIDENCE", "EXACT-JET NUMERICAL EVIDENCE"), "CA": ("CONDITIONAL ASSUMPTION", "CONDITIONAL ASSUMPTION"),
        "OL": ("OPEN LIMIT", "OPEN LIMIT")}
V = {}            # registry values (+ build-derived values) resolved by fill()
USED = set()      # registry keys used by fill()

PREAMBLE_V20 = r"""\documentclass[11pt,a4paper]{article}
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
\usepackage{needspace}
\usepackage[colorlinks=true,linkcolor=blue!50!black,citecolor=blue!50!black,urlcolor=blue!50!black]{hyperref}
\newcommand{\claim}[1]{\textsc{\small[\,#1\,]}}
\setlength{\parskip}{0.45em}\setlength{\parindent}{0pt}
\title{@TITLE@}
\author{@AUTHOR@}
\date{@DATE@}
\begin{document}
\maketitle
"""
# v2.1: float placement (fix 2) - placeins for \FloatBarrier, generous float fractions so that tall figures are placed early
PREAMBLE_V21 = PREAMBLE_V20.replace(r"\usepackage{needspace}", "\\usepackage{needspace}\n\\usepackage{placeins}").replace(
    r"\setlength{\parskip}", "\\renewcommand{\\topfraction}{0.9}\\renewcommand{\\bottomfraction}{0.8}\n"
    "\\renewcommand{\\textfraction}{0.07}\\renewcommand{\\floatpagefraction}{0.75}\n\\setlength{\\parskip}")

# characters that may reach the LaTeX file through registry strings or templates; the .tex is gated to pure ASCII
UNI = {"\u2223": "$|$", "\u2014": "---", "\u2013": "--", "\u201c": "``", "\u201d": "''", "\u2019": "'", "\u2018": "`", "\u2212": "-",
       "\u00d7": r"$\times$", "\u2264": r"$\le$", "\u2265": r"$\ge$", "\u2248": r"$\approx$", "\u2192": r"$\to$", "\u00b1": r"$\pm$",
       "\u03c3": r"$\sigma$", "\u2260": r"$\neq$", "\u00b5": r"$\mu$", "\u00a0": "~", "\u2009": r"\,", "\u2026": "..."}


# ====================================================================================================== v2.0 layer (snapshot)
def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _v20_layer():
    """Exec the v2.0 table layer exactly as written in the read-only snapshot of build_paper_v2.py (sha256 checked against the
    snapshot manifest), with this module bound to the name `b1` that the v2.0 code uses for the v1.0.1 engine."""
    man = json.loads((HERE / "inputs" / "v2_0_snapshot" / "SNAPSHOT_SOURCE.json").read_text())
    want = {f["path"]: f["sha256"] for f in man["files"]}
    assert _sha(V20_BUILD) == want["11_working_paper_v2/build_paper_v2.py"], "v2.0 build snapshot altered"
    src = V20_BUILD.read_text()
    tree = ast.parse(src)
    wanted_fn = {"_k", "tx2", "_wlen", "table_to_tex2", "mdtable", "strip_math", "tex_table_lint", "tex_text_lint"}
    wanted_as = {"_KEEP", "TOKENS", "_TOK", "RAW", "BAD"}
    parts = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in wanted_fn:
            parts.append(ast.get_source_segment(src, node))
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in wanted_as for t in node.targets):
            parts.append(ast.get_source_segment(src, node))
    ns = {"re": re, "b1": sys.modules[__name__], "__name__": "v20_layer"}
    exec(compile("\n\n".join(parts), str(V20_BUILD), "exec"), ns)
    missing = (wanted_fn | wanted_as) - set(ns)
    assert not missing, missing
    return ns


# ====================================================================================================== v1-level helpers
def esc(s):
    """Escape LaTeX specials in plain text (titles, code spans, bibliography)."""
    s = str(s)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("#", r"\#"), ("_", r"\_"), ("{", r"\{"), ("}", r"\}"),
                 ("^", r"\^{}"), ("~", r"\~{}")):
        s = s.replace(a, b)
    return s.replace(r"\textbackslash\{\}", r"\textbackslash{}")


def cell(x):
    """Registry value -> Markdown table-cell text (floats at 4 significant figures, None empty)."""
    if x is None:
        return ""
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, float):
        if x != x:
            return "n/a"
        if x in (float("inf"), float("-inf")):
            return ("-" if x < 0 else "") + "infinity"
        return f"{x:.4g}"
    if isinstance(x, (list, tuple)):
        return "; ".join(cell(v) for v in x)
    if isinstance(x, dict):
        return "; ".join(f"{k} = {cell(v)}" for k, v in x.items())
    return re.sub(r"\binf\b", "infinity", str(x).replace("\n", " "))


def _mdtable_v1(head, rows, align=None):
    out = ["| " + " | ".join(str(h) for h in head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


GREEK = ("alpha beta gamma delta epsilon zeta eta theta iota kappa lambda mu nu xi pi rho sigma tau upsilon phi chi psi omega "
         "Gamma Delta Theta Lambda Xi Pi Sigma Upsilon Phi Psi Omega").split()
_GREEK_RE = "|".join(sorted(GREEK, key=len, reverse=True))
_SPECIAL = {"Phibar": r"\bar\Phi", "phibar": r"\bar\phi", "eps": r"\epsilon", "varphi": r"\varphi", "ell": r"\ell", "hbar": r"\hbar",
            "chi2": r"\chi^2", "nabla": r"\nabla", "partial": r"\partial"}


def _sym(tok):
    """identifier token -> LaTeX symbol (no $)."""
    if tok in _SPECIAL:
        return _SPECIAL[tok]
    if tok in GREEK:
        return "\\" + tok
    return tok


def _sub(s):
    parts = [p for p in s.split(",")]
    out = []
    for p in parts:
        if p in GREEK or p in _SPECIAL:
            out.append(_sym(p))
        elif re.fullmatch(r"[A-Za-z]{2,}", p):
            out.append(r"\mathrm{" + p + "}")
        else:
            out.append(p)
    return ",".join(out)


_NUM = re.compile(r"(?<![\w.])(\d+(?:\.\d+)?)[eE]([+-]?)0*(\d+)\b")
_ID = re.compile(r"(?<![\\\w$])(" + _GREEK_RE + r"|Phibar|phibar|eps|ell)(?:_(\{[^}]*\}|[A-Za-z0-9]+(?:,[A-Za-z0-9]+)?))?(?:\^(\{[^}]*\}|\([^()]*\)|\d+|[A-Za-z]+))?(?![\w])"
                 r"|(?<![\\\w$])([A-Za-z])_(\{[^}]*\}|\d+\.\d+|[A-Za-z0-9]+(?:,[A-Za-z0-9]+)?)(?:\^(\{[^}]*\}|\([^()]*\)|\d+|[A-Za-z]+))?(?![\w])"
                 r"|(?<![\\\w$])([A-Za-z])\^(\{[^}]*\}|\([^()]*\)|\d+|[A-Za-z]+)(?![\w])")


def _brk(s, i):
    """allow a line break after '/' between two words (n/a, ghost/gradient, M6/M7, w/(w), not between digits, spaces or symbols."""
    a = s[i - 1] if i > 0 else " "
    b = s[i + 1] if i + 1 < len(s) else " "
    return a.isalnum() and (b.isalpha() or b == "(")


def _idtex(m):
    if m.group(1):
        base, sub_, sup = _sym(m.group(1)), m.group(2), m.group(3)
    elif m.group(4):
        base, sub_, sup = m.group(4), m.group(5), m.group(6)
    else:
        base, sub_, sup = m.group(7), None, m.group(8)
    r = base
    if sub_:
        r += "_{" + _sub(sub_.strip("{}")) + "}"
    if sup:
        sp = sup.strip("{}")
        r += "^{" + (sup if sup.startswith("(") else (_sym(sp) if sp in GREEK else r"\mathrm{" + sp + "}") if sp.isalpha() else _sub(sp)) + "}"
    return r


def _multi_id(m):
    """v2.0 printed code identifiers as math ($\\mathrm{pass}_{\\mathrm{all}}$); v2.1 prints them as code (\\texttt{pass\\_all}),
    except min_x / max_x, which are operators."""
    base, sub_ = m.group(1), m.group(2)
    if V21:
        if base in ("min", "max") and "_" not in sub_:
            return "$\\" + base + "_{" + sub_ + "}$"
        return "\\texttt{" + esc(m.group(0)) + "}"
    sb = sub_.replace("_", "")
    return "$\\mathrm{" + base + "}_{" + (sb if len(sb) == 1 else "\\mathrm{" + sb + "}") + "}$"


def _texify_v1(t):
    """v1-level identifier / number converter for table cells (registry strings are plain ASCII): numbers with exponents,
    sqrt(...), Greek names, subscripted / superscripted identifiers, ^n after a bracket, allow-breaks after '/'.  Comparison
    operators are converted later, in inline().  Math spans `$...$` already present are left untouched."""
    segs = re.split(r"(\$[^$]*\$)", t)
    out = []
    for s in segs:
        if s.startswith("$") and s.endswith("$") and len(s) >= 2:
            out.append(s)
            continue
        keep = []

        def k(x):
            keep.append(x)
            return f"\x07{len(keep) - 1}\x07"
        # v2.0 dropped a unit mantissa ("1.0e-12" -> 10^{-12}); v2.1 keeps a printed "1.0" so that two significant figures survive (fix 4)
        s = _NUM.sub(lambda m: "0" if float(m.group(1)) == 0.0 else k("$" + ("" if (float(m.group(1)) == 1.0 and not (V21 and "." in m.group(1)))
                                                                             else m.group(1).lstrip("+") + "{\\times}") + "10^{" + ("-" if m.group(2) == "-" else "")
                                 + m.group(3) + "}$"), s)

        def unwrap(x):
            x = re.sub(r"\x06(\d+)\x06", lambda q: _KEEP[int(q.group(1))].strip("$"), x)
            return re.sub(r"\x07(\d+)\x07", lambda q: keep[int(q.group(1))].strip("$"), x)
        s = re.sub(r"\b(min|max)_\{([^{}]*)\}", lambda m: k("$\\" + m.group(1) + "_{" + m.group(2).replace("\u2223", "|").replace("<=", "\\le ").replace(">=", "\\ge ") + "}$"), s)
        s = re.sub(r"\bsqrt\(([^()]*)\)", lambda m: k("$\\sqrt{" + unwrap(_ID.sub(lambda q: k("$" + _idtex(q) + "$"), m.group(1))) + "}$"), s)

        def ident(m):
            return k("$" + _idtex(m) + "$")

        s = _ID.sub(ident, s)
        s = re.sub(r"(?<![\\\w$\x07])([A-Za-z][A-Za-z0-9]+)_([A-Za-z0-9]+(?:_[A-Za-z0-9]+)*)(?![\w])", lambda m: k(_multi_id(m)), s)
        s = re.sub(r"\)\^(\d+)", lambda m: ")" + k("$^" + m.group(1) + "$"), s)
        s = s.replace("\u2223", k(r"$\mid$"))
        s = re.sub(r"/", lambda m: "/\x04" if _brk(s, m.start()) else "/", s)
        while "\x07" in s:
            s = re.sub(r"\x07(\d+)\x07", lambda m: keep[int(m.group(1))], s)
        out.append(s)
    return "".join(out)


def _esc_text(s):
    """escape LaTeX specials of running text outside math / code / placeholders (backslash commands are kept)."""
    return s.replace("&", r"\&").replace("%", r"\%").replace("#", r"\#").replace("_", r"\_")


def texify_cell(c):
    """table cell (Markdown) -> LaTeX text: protect math and code spans, escape, then the v2 token list + v1 converter."""
    c = str(c)
    parts = re.split(r"(\$[^$]*\$|`[^`]*`)", c)
    out = []
    for p in parts:
        if p.startswith("$") and p.endswith("$") and len(p) >= 2:
            out.append(p)
        elif p.startswith("`") and p.endswith("`") and len(p) >= 2:
            out.append(r"\texttt{" + esc(p[1:-1]) + "}")
        else:
            out.append(_escape_cell(texify_text(p)))
    return "".join(out)


def _escape_cell(s):
    """escape &, %, #, _ outside $...$ (the converter emits $...$ for every symbol).  v2.1: a sign in front of a number is a
    math minus (v2.0 printed a hyphen): -12.3 -> $-$12.3, -$4{\\times}10^{-5}$ -> $-4{\\times}10^{-5}$; the minus of a '+-' pair
    is left to the \\pm operator."""
    if V21:
        s = re.sub(r"(?<![\w$\\.+])-\$(?=\d)", "$-", s)
    segs = re.split(r"(\$[^$]*\$|\\texttt\{(?:[^{}]|\{\})*\}|\\allowbreak\{\})", s)
    out = []
    for x in segs:
        if x.startswith("$") or x.startswith("\\texttt") or x.startswith("\\allowbreak"):
            out.append(x)
            continue
        x = _esc_text(x).replace("{", "\\{").replace("}", "\\}")
        if V21:
            x = re.sub(r"(?<![\w$\\.+])-(?=\d)", "$-$", x)
        out.append(x)
    return "".join(out)


def _ops(x):
    for a, b in (("+-", r"$\pm$"), ("<<", r"$\ll$"), (">>", r"$\gg$"), ("<=", r"$\le$"), (">=", r"$\ge$"), ("->", r"$\to$"), ("=>", r"$\Rightarrow$"), ("!=", r"$\neq$"), ("<", "$<$"), (">", "$>$")):
        x = x.replace(a, "\x05" + b.replace("$", "\x03") + "\x05")
    return x.replace("\x05", "").replace("\x03", "$")


def inline(c):
    """inline Markdown of an already texified cell: comparison operators and arrows outside math, **bold**, *italic* (v2.1)."""
    c = "".join(x if (x.startswith("$") and x.endswith("$") and len(x) > 1) else _ops(x) for x in re.split(r"(\$[^$]*\$)", c))
    c = re.sub(r"\*\*([^*]+)\*\*", r"\\textbf{\1}", c)
    if V21:
        c = _italic(c)
    return c


def _italic(s):
    """*word* -> \\textit{word} outside math and code (fix 3); bold markers were converted before.  A code span keeps its
    asterisks (Appendix B quotes the v2.0 defect as `*italics*`)."""
    segs = re.split(r"(\$[^$]*\$|\\texttt\{(?:[^{}]|\{\})*\})", s)
    return "".join(x if x.startswith(("$", "\\texttt")) else
                   re.sub(r"(?<![\w*\\])\*(?![\s*])([^*\n]+?)(?<![\s*])\*(?![\w*])", r"\\textit{\1}", x) for x in segs)


# ====================================================================================================== placeholders
def _fmt(v, spec, in_math, tex):
    def mathy(s):
        return s if in_math else f"${s}$"
    if spec == "s":
        return esc(v) if tex else str(v)
    if spec == "int":
        return str(int(round(float(v))))
    if spec == "pct1":
        return f"{100 * float(v):.1f}" + ("\\%" if tex else "%")
    m = re.fullmatch(r"([efg])(\d)", spec)
    assert m, f"unknown placeholder spec {spec}"
    kind, n = m.group(1), int(m.group(2))
    v = float(v)
    if kind == "f":
        s = f"{v:.{n}f}"
        return mathy(s) if s.startswith("-") else s
    if kind == "e":
        mant, ex = f"{v:.{n}e}".split("e")
        return mathy(f"{mant}\\times10^{{{int(ex)}}}")
    s = f"{v:.{n}g}"
    if "e" in s:
        mant, ex = s.split("e")
        return mathy(f"{mant}\\times10^{{{int(ex)}}}")
    return mathy(s) if s.startswith("-") else s


def _math_mask(text):
    """boolean per character: inside $...$, $$...$$ or a LaTeX display environment."""
    mask = bytearray(len(text))
    for m in re.finditer(r"\\begin\{(equation\*|align\*)\}.*?\\end\{\1\}", text, re.S):
        mask[m.start():m.end()] = b"\x01" * (m.end() - m.start())
    inm = False
    i = 0
    while i < len(text):
        if mask[i] and not inm:
            i += 1
            continue
        ch = text[i]
        if ch == "\\" and i + 1 < len(text) and text[i + 1] == "$":
            i += 2
            continue
        if ch == "$":
            inm = not inm
            if i + 1 < len(text) and text[i + 1] == "$":
                i += 1
            i += 1
            continue
        if inm:
            mask[i] = 1
        i += 1
    return mask


def fill(text, tables, tex=False):
    """{{TABLE:name}} -> table; {{key|spec}} -> formatted registry value (math-aware: a value that needs math outside $...$ is
    wrapped in $...$)."""
    mask = _math_mask(text)
    out, last = [], 0
    for m in re.finditer(r"\{\{([^{}|]+)\|([a-z0-9]+)\}\}", text):
        key, spec = m.group(1), m.group(2)
        assert key in V, f"placeholder key not in registry: {key}"
        val = V[key]
        assert val is not None, f"placeholder value is None: {key}"
        USED.add(key)
        out.append(text[last:m.start()])
        out.append(_fmt(val, spec, bool(mask[m.start()]), tex))
        last = m.end()
    out.append(text[last:])
    return re.sub(r"\{\{TABLE:([A-Za-z0-9_]+)\}\}", lambda m: tables[m.group(1)], "".join(out))


# ====================================================================================================== meta, citations
def meta_of(md):
    meta = {}
    for k in ("title", "author", "date"):
        m = re.search(rf"^@{k} (.*)$", md, re.M)
        meta[k] = m.group(1).strip() if m else ""
    m = re.search(r"^@abstract\n(.*?)\n@endabstract", md, re.M | re.S)
    meta["abstract"] = m.group(1) if m else ""
    return meta


def strip_meta(md):
    return re.sub(r"^@(title|author|date) .*\n", "", md, flags=re.M)


def bib_keys(md):
    ref = md.split("\n# References", 1)[1] if "\n# References" in md else ""
    return re.findall(r"^- \[@([A-Za-z0-9_:+-]+)\]", ref, re.M)


def cite_numbers(md):
    """number the bibliography in its listed order and prove the bijection: every listed entry is cited in the text and
    every citation in the text resolves to a listed entry."""
    body, _, ref = md.partition("\n# References")
    keys = bib_keys(md)
    assert len(keys) == len(set(keys)), "duplicate bibliography key"
    cited = []
    for grp in re.findall(r"\[@([^\]]+)\]", body):
        for k in re.split(r";\s*", grp):
            cited.append(k.strip().lstrip("@"))
    unresolved = sorted(set(cited) - set(keys))
    uncited = sorted(set(keys) - set(cited))
    assert not unresolved, f"unresolved citations: {unresolved}"
    assert not uncited, f"bibliography entries never cited: {uncited}"
    return {k: i + 1 for i, k in enumerate(keys)}


# ====================================================================================================== Markdown output
def md_render(md):
    """template Markdown (filled) -> reader Markdown: numbered headings, tag labels, numbered citations, figure PNGs."""
    nums = cite_numbers(md)
    body, _, ref = md.partition("\n# References")
    out, sec, sub, app = [], 0, 0, None
    lines = strip_meta(body).lstrip("\n").split("\n")
    for ln in lines:
        if ln == "@abstract":
            out.append("\n## Abstract")
            continue
        if ln == "@endabstract":
            continue
        if ln == "@appendix":
            app = "@"
            continue
        m = re.match(r"^(#{1,2}) (.*)$", ln)
        if m:
            if len(m.group(1)) == 1:
                if app is None:
                    sec += 1
                    sub = 0
                    out.append(f"## {sec}. {m.group(2)}")
                else:
                    app = chr(ord(app) + 1)
                    sub = 0
                    out.append(f"## Appendix {app}. {m.group(2)}")
            else:
                sub += 1
                out.append(f"### {sec if app is None else app}.{sub} {m.group(2)}")
            continue
        out.append(ln)
    txt = "\n".join(out)
    txt = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: f"**[{TAGS[m.group(1)][0]}]**", txt)
    txt = re.sub(r"\[@([^\]]+)\]", lambda m: "[" + ", ".join(str(nums[k.strip().lstrip('@')]) for k in re.split(r";\s*", m.group(1))) + "]", txt)
    txt = re.sub(r"\]\((figures/[^)]+?)\)", lambda m: "](" + (m.group(1) if m.group(1).endswith(".png") else m.group(1) + ".png") + ")", txt)
    refs = "\n".join(f"- [{nums[k]}] {t}" for k, t in re.findall(r"^- \[@([A-Za-z0-9_:+-]+)\] (.*)$", ref, re.M))
    return txt.rstrip("\n") + "\n\n## References\n\n" + refs + "\n"


# ====================================================================================================== Markdown -> LaTeX
def _inline_text(s, cite_space=None):
    """running text -> LaTeX: math, code spans and placeholders are protected; **bold**, *italic*, evidence tags, citations;
    LaTeX specials escaped."""
    keep = []

    def k(x):
        keep.append(x)
        return f"\x07{len(keep) - 1}\x07"
    s = re.sub(r"(?m)^\$\$(.*?)\$\$[ \t]*$", lambda m: k("\\begin{equation*}\n" + m.group(1).rstrip().rstrip(",.").rstrip() + "\n\\end{equation*}"), s)
    s = re.sub(r"\{\{[^{}]+\}\}", lambda m: k(m.group(0)), s)
    s = re.sub(r"\$\$.*?\$\$|\$[^$]*\$", lambda m: k(m.group(0)), s, flags=re.S)
    s = re.sub(r"`([^`]*)`", lambda m: k(r"\texttt{" + esc(m.group(1)) + "}"), s)
    s = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: k(r"\claim{" + TAGS[m.group(1)][0] + "}"), s)
    sp = (not V21) if cite_space is None else cite_space

    def cite(m):
        keys = ",".join(x.strip().lstrip("@") for x in re.split(r";\s*", m.group(2)))
        return k((m.group(1) if sp else "") + r"~\cite{" + keys + "}")
    s = re.sub(r"(\s*)\[@([^\]]+)\]", cite, s)
    s = _esc_text(s)
    s = re.sub(r"\*\*([^*]+)\*\*", r"\\textbf{\1}", s)
    if V21:
        s = re.sub(r"(?<![\w*\\])\*(?![\s*])([^*\n]+?)(?<![\s*])\*(?![\w*])", r"\\textit{\1}", s)
    while "\x07" in s:
        s = re.sub(r"\x07(\d+)\x07", lambda m: keep[int(m.group(1))], s)
    return s


def _figure(cap, path):
    name = path.rsplit("/", 1)[-1].replace(".png", "").replace(".pdf", "")
    if V21:
        return ("\\begin{figure}[htbp]\n\\centering\n\\includegraphics[width=\\textwidth,height=0.78\\textheight,keepaspectratio]{figures/"
                + name + ".pdf}\n\\caption{" + _inline_text(cap) + "}\\label{fig:" + name + "}\n\\end{figure}")
    return ("\\begin{figure*}[t]\n\\centering\n\\includegraphics[width=\\textwidth]{figures/" + name + ".pdf}\n\\caption{"
            + _inline_text(cap) + "}\n\\end{figure*}")


def _table_block(lines):
    rows = []
    for ln in lines:
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", ln.strip())[1:-1]]
        rows.append(cells)
    head, body = rows[0], [r for r in rows[2:]]
    return (table_to_tex_v21 if V21 else table_to_tex)(head, body)


# v2.1 column-width model.  The v2.0 model (table_to_tex2 of the snapshot, used unchanged in v2.0 mode) measures the Markdown
# source: a formula counted its LaTeX commands letter by letter and was split at the spaces inside it, so math-heavy columns of
# the 7- and 8-column scorecards were given too much minimum width, the minima summed above the text width and every column was
# scaled down below its longest word ("CONDITIONAL", "MICROSCOPE" overfull).  v2.1 measures printed glyphs instead.
_REL = {"=", "<", ">", "+", "-", "\\le", "\\ge", "\\pm", "\\to", "\\sim", "\\approx", "\\simeq", "\\ll", "\\gg", "\\neq"}


def _glyphs(w):
    """printed glyphs of a piece of cell source: a command is one glyph (formatting commands none), braces, script markers and
    $ none; capitals count 1.62 (the v2.0 weight)."""
    w = re.sub(r"\\(?:rm|mathrm|text|left|right|displaystyle)(?![A-Za-z])|\\[,!;: ]", "", w)
    w = re.sub(r"\\[A-Za-z]+", "x", w)
    w = re.sub(r"[{}$^_`]", "", w)
    return sum(1.62 if ch.isupper() else 1.0 for ch in w)


def _words21(c):
    """unbreakable pieces of a cell as TeX sets them: text breaks at spaces, '/' and after '+-' (a break after \\pm); a formula
    breaks only after a top-level relation or binary operator; numbers in e-notation keep the v2.0 allowance for the exponent."""
    words = []
    for seg in re.split(r"(\$[^$]*\$)", c):
        if len(seg) > 1 and seg.startswith("$") and seg.endswith("$"):
            depth, cur = 0, ""
            for t in re.findall(r"\\[A-Za-z]+|\\.|.", seg[1:-1]):
                depth += (t == "{") - (t == "}")
                cur += t
                if depth == 0 and t in _REL:
                    words.append(cur)
                    cur = ""
            words.append(cur)
        else:
            seg = re.sub(r"(\d+(?:\.\d+)?)[eE]([+-]?)0*(\d+)", lambda m: m.group(1) + "xxxx10" + m.group(2) + m.group(3), seg)
            words += re.split(r"[\s/]+|(?<=\+-)", seg)
    return [w for w in words if w] or [""]


def table_to_tex_v21(head, body):
    """table_to_tex2 of v2.0 with the v2.1 width measure (_glyphs/_words21); layout, fonts, \\mbox rule and output otherwise
    the same."""
    n = len(head)
    rows = [[texify_cell(c) for c in (r + [""] * n)[:n]] for r in body]
    hd = [texify_cell(c) for c in head]
    raw = [head] + [(r + [""] * n)[:n] for r in body]
    CH = 0.0068
    wts, minw = [], []
    for j in range(n):
        lens = [sum(_glyphs(w) for w in _words21(r[j])) + max(len(_words21(r[j])) - 1, 0) for r in raw]
        words = [_glyphs(w) for r in raw[1:] for w in _words21(r[j])] + [1.45 * _glyphs(w) + 2 for w in _words21(raw[0][j])]
        wts.append(max(4.0, 0.55 * min(max(lens), 90) + 0.45 * (sum(lens) / len(lens))))
        minw.append((min(max(words), 24) + 4.2) * CH)
    tot = sum(wts)
    fr = [max(minw[j], 0.97 * wts[j] / tot) for j in range(n)]
    ex = sum(fr) - 0.985
    if ex > 0:
        free = [max(f - m, 0) for f, m in zip(fr, minw)]
        fs = sum(free) or 1.0
        fr = [f - min(ex, fs) * fx / fs for f, fx in zip(fr, free)]
    if sum(fr) > 0.985:
        fr = [f * 0.985 / sum(fr) for f in fr]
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
    """template body (after strip_meta) -> LaTeX body (placeholders kept for fill(tex=True))."""
    lines = md.split("\n")
    out, i, in_app = [], 0, False
    while i < len(lines):
        ln = lines[i]
        if ln == "@abstract":
            j = lines.index("@endabstract", i)
            out.append("\\begin{abstract}\n" + _inline_text("\n".join(lines[i + 1:j])) + "\n\\end{abstract}")
            i = j + 1
            continue
        if ln == "@appendix":
            out.append(("\\FloatBarrier\n" if V21 else "") + "\\appendix")
            in_app = True
            i += 1
            continue
        if ln.startswith("# References"):
            refs = re.findall(r"^- \[@([A-Za-z0-9_:+-]+)\] (.*)$", "\n".join(lines[i + 1:]), re.M)
            out.append("\n" + ("\\FloatBarrier\n" if V21 else "") + "\\begin{thebibliography}{99}\n"
                       + "\n".join(f"\\bibitem{{{k_}}} {_inline_text(t)}" for k_, t in refs) + "\n\\end{thebibliography}\n")
            break
        m = re.match(r"^(#{1,2}) (.*)$", ln)
        if m:
            out.append(("\\section{" if len(m.group(1)) == 1 else "\\subsection{") + _inline_text(m.group(2)) + "}")
            i += 1
            continue
        if ln.strip() == "$$":
            j = lines.index("$$", i + 1)
            out.append("\\begin{equation*}\n" + "\n".join(lines[i + 1:j]) + "\n\\end{equation*}")
            i = j + 1
            continue
        mf = re.match(r"^!\[(.*)\]\((figures/[^)]+)\)\s*$", ln)
        if mf:
            out.append(_figure(mf.group(1), mf.group(2)))
            i += 1
            continue
        if ln.startswith("|"):
            j = i
            while j < len(lines) and lines[j].startswith("|"):
                j += 1
            out.append(_table_block(lines[i:j]))
            i = j
            continue
        if re.match(r"^(- |\d+\. )", ln):
            enum = not ln.startswith("- ")
            items = []
            while i < len(lines) and re.match(r"^(- |\d+\. )", lines[i]):
                items.append(re.sub(r"^(- |\d+\. )", "", lines[i]))
                i += 1
            env = "enumerate" if enum else "itemize"
            out.append(f"\\begin{{{env}}}\n" + "\n".join("\\item " + _inline_text(t) for t in items) + f"\n\\end{{{env}}}")
            continue
        if ln.strip() == "":
            out.append("")
            i += 1
            continue
        if ln.startswith("{{TABLE:"):
            out.append(ln)
            i += 1
            continue
        para = [ln]
        i += 1
        while i < len(lines) and lines[i].strip() and not re.match(r"^(#{1,2} |- |\d+\. |\||!\[|\$\$\s*$|@|\{\{TABLE:)", lines[i]):
            para.append(lines[i])
            i += 1
        out.append(_inline_text("\n".join(para)))
    return "\n".join(out)


# ====================================================================================================== v2.0 layer bound here
_L = _v20_layer()
_KEEP, _k, TOKENS, _TOK = _L["_KEEP"], _L["_k"], _L["TOKENS"], _L["_TOK"]
RAW, BAD, strip_math, tex_table_lint, tex_text_lint = _L["RAW"], _L["BAD"], _L["strip_math"], _L["tex_table_lint"], _L["tex_text_lint"]
_L["_V1_TEXIFY"] = _texify_v1
texify_text = _L["tx2"]                   # v2.0 converter: TOKENS first, then the v1-level converter of this module
table_to_tex = _L["table_to_tex2"]        # v2.0 column-width model
mdtable = _L["mdtable"]                   # v2.0 pipe-safe table (calls b1.mdtable -> _mdtable_v1 below)
_v1_mdtable = _mdtable_v1


class _B1Shim:
    """what the v2.0 code reaches through `b1.`: the v1-level functions of this module."""


def _bind():
    shim = sys.modules[__name__]
    _L["b1"] = _B1Shim
    for nm in ("texify_cell", "inline", "cell"):
        setattr(_B1Shim, nm, staticmethod(getattr(shim, nm)))
    _B1Shim.mdtable = staticmethod(_mdtable_v1)


_bind()
