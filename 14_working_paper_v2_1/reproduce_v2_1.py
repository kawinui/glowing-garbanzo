#!/usr/bin/env python3
"""One-command reproduction of Working Paper v2.1 (Complete Unified Edition + M13 FP-2/FP-2b + M14 OH-8).

  python reproduce_v2_1.py --from-cache   checksums -> sources and history folders -> Module 0 reconciliation -> provenance audit
                                          -> 9 figures -> regression of the build engine against v2.0 -> paper build (md, tex,
                                          Thai, pdflatex x2) -> provenance pass that seals the regenerated files -> output gates
                                          -> byte-for-byte comparison of every file with its state before the run
  python reproduce_v2_1.py --smoke        quick check without TeX: the same chain without the figures and without pdflatex; the
                                          committed figures and PDF are reused and still checked (pages, placement, text)

Nothing heavy is re-run.  The M13 and M14 values are read from 12_phase4b_fp2_audit/results/M13_results.json and
13_phase4b_oh8_unpolarized_bkl/results/M14_results.json, every v2.0 value from the read-only snapshot of the audited
v2_master_metrics.json (the folders 08_ to 11_ are not in this workspace; inputs/v2_0_snapshot/SNAPSHOT_SOURCE.json records
where the snapshot comes from).  The history folders 12_ and 13_ (and 08_ to 11_, if present) are only read: gates check them
before and after the run.
Exit code 0 only if every gate passes.  The summary counts the failed gates (errors) and every warning printed by a step or
by LaTeX (warnings); Python warnings are switched on for every step (PYTHONWARNINGS=default).
Report: build/reproduce_report.json (--from-cache; committed) or build/reproduce_report_smoke.json (--smoke; not committed).
The reports carry no timings, so a repeated run on the same toolchain leaves them byte-identical.
"""
import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BUILD = HERE / "build"
SNAP = HERE / "inputs" / "v2_0_snapshot"
PY = sys.executable
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONWARNINGS="default")
NAME = "paper_v2_1_en"
D12, D13 = "12_phase4b_fp2_audit", "13_phase4b_oh8_unpolarized_bkl"
FIGS = ["fig1_roots_trunk_phase3", "fig2_lqc_gw_and_backreaction", "fig3_dhost_quartic_and_matter", "fig4_cuscuton_to_fp1_escape",
        "fig5_strong_coupling_scales_1loop", "fig6_fp1_cyclic_hessian_bgv", "fig7_grand_scorecard_2026",
        "fig8_fp2_heavy_mediator_audit", "fig9_oh8_unpolarized_bkl_and_bounce"]
TAGS = ["PROVEN THEOREM", "VERIFIED CONSTRUCTION", "EXACT-JET NUMERICAL EVIDENCE", "CONDITIONAL ASSUMPTION", "OPEN LIMIT"]
V20_REFS = ["kostelecky02", "collins04", "weinbergwitten", "donofrio16", "deser70", "silversteintong04", "ast04"]
NEW_REFS = ["bergermoncrief93", "garfinkle04", "lim08", "ericksonetal04", "garfinkleetal08"]
# acceptance targets of the v2.1 assembly brief; each one is also recomputed from v2_1_master_metrics.json below
ACCEPT = dict(fix1="a factor 1.973 below the M11 value (0.507 of M11)", abstract=r"($-2.5\sigma$ for SPHEREx)",
              fnl_M12="-1.4667", fnl_M13="3.1901", z_M12="0.522", z_M13="0.621", dsigma="0.099", background="11/11")
# outputs that do not depend on the toolchain (compared byte for byte even when the toolchain differs from the committed run)
TEXT_OUTPUTS = ["paper_v2_1_en.tex", "paper_v2_1_en.md", "paper_v2_1_complete_th.md", "templates/paper_v2_1_en.tex.tmpl",
                "results/reconcile_m12_m13.json", "results/RECONCILE_M12_M13.md"]
REPORT_FULL, REPORT_SMOKE = BUILD / "reproduce_report.json", BUILD / "reproduce_report_smoke.json"
IGNORED = re.compile(r"(^|/)__pycache__/|\.pyc$|^paper_v2_1_en\.(aux|log|out|toc)$|^build/[^/]*\.(log|aux)$"
                     r"|^build/(build_report_no_pdf|reproduce_report_smoke)\.json$|^build/debug_[^/]*\.png$")
WARN = re.compile(r"warning", re.I)
HAVE_GIT = shutil.which("git") is not None and (ROOT / ".git").exists()
RESULTS = []
STATS = dict(step_warnings=0, latex_warnings=0)
T0 = time.time()


# ================================================================================================================ helpers
def gate(name, ok, detail=""):
    ok = bool(ok)
    RESULTS.append(dict(name=name, ok=ok, detail=str(detail)))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if str(detail) != "" else ""), flush=True)
    return ok


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def git(*args, cwd=ROOT):
    return subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)


def run(args, label, success):
    """run one step of the chain; gates: exit code 0 with its success line, nothing on stderr that is a warning."""
    t = time.time()
    p = subprocess.run([PY, *args], cwd=HERE, capture_output=True, text=True, env=ENV)
    print(f"  -- {label}: {time.time() - t:.1f} s", flush=True)
    lines = p.stdout.strip().splitlines()
    hit = next((ln for ln in lines if re.search(success, ln)), "")
    gate(f"run {label}: exit code 0 and success line", p.returncode == 0 and hit, (hit or (lines or [""])[-1])[:170])
    warn = [ln for ln in p.stderr.splitlines() if WARN.search(ln)]
    STATS["step_warnings"] += len(warn)
    gate(f"{label}: 0 warnings on stderr", not warn, "; ".join(warn[:2]))
    if p.returncode != 0:
        print(p.stdout[-3000:], p.stderr[-3000:])
    return p


def deliverable_files():
    """files of 14_working_paper_v2_1/ that belong to the deliverable (tracked or not ignored); the run's own report excluded."""
    if HAVE_GIT:
        out = git("ls-files", "-z", "--cached", "--others", "--exclude-standard", "--", ".", cwd=HERE).stdout
        names = [x for x in out.split("\0") if x]
    else:
        names = [p.relative_to(HERE).as_posix() for p in HERE.rglob("*") if p.is_file()]
        names = [x for x in names if not IGNORED.search(x)]
    skip = {REPORT_FULL.relative_to(HERE).as_posix(), REPORT_SMOKE.relative_to(HERE).as_posix()}
    return sorted(n for n in set(names) if (HERE / n).is_file() and n not in skip)


def snapshot():
    return {n: sha(HERE / n) for n in deliverable_files()}


def toolchain():
    """versions that determine the bytes of the figures, the PDF and the environment block of the registry."""
    fp = {"python": platform.python_version(), "platform": f"{platform.system()} {platform.machine()} ({' '.join(platform.libc_ver())})"}
    for mod in ("numpy", "scipy", "sympy", "mpmath", "matplotlib", "pypdf"):
        try:
            fp[mod] = importlib.metadata.version(mod)
        except importlib.metadata.PackageNotFoundError:
            fp[mod] = "not installed"
    tex = shutil.which("pdflatex")
    fp["pdftex"] = (subprocess.run([tex, "--version"], capture_output=True, text=True).stdout.splitlines() or ["?"])[0] if tex else "not installed"
    return fp


def read(fn):
    p = HERE / fn
    return p.read_text(encoding="utf-8") if p.exists() else ""


def strip_code(s):
    """remove \\texttt{...} (nested braces allowed)."""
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


def tex_text_only(tex):
    """LaTeX body without preamble, bibliography, code, display and inline math."""
    body = tex.split("\\maketitle", 1)[-1]
    body = re.sub(r"\\begin\{thebibliography\}.*?\\end\{thebibliography\}", "", body, flags=re.S)
    body = strip_code(body)
    body = re.sub(r"\\begin\{equation\*\}.*?\\end\{equation\*\}", "", body, flags=re.S)
    return re.sub(r"\$[^$]*\$", "", body)


def md_text_only(md):
    return re.sub(r"`[^`\n]*`", "", re.sub(r"\$[^$\n]*\$", "", md))


def md_rows(md, header_start):
    """rows (cell lists) of the Markdown table whose header line starts with header_start."""
    lines = md.split("\n")
    i = next((k for k, ln in enumerate(lines) if ln.startswith(header_start)), None)
    if i is None:
        return None
    rows = []
    for ln in lines[i + 2:]:
        if not ln.startswith("|"):
            break
        rows.append([c.strip() for c in ln.strip().strip("|").split("|")])
    return rows


def md_block(md, start):
    """text of a Markdown section from the heading line `start` to the next heading of the same or a higher level."""
    i = md.find("\n" + start)
    if i < 0:
        return ""
    level = len(start) - len(start.lstrip("#"))
    m = re.compile(r"^#{2,%d} " % level, re.M).search(md, i + len(start) + 1)
    return md[i:m.start() if m else len(md)]


def tex_subsection(tex, section_start, n):
    """n-th \\subsection (1-based) of the \\section whose title starts with section_start."""
    i = tex.find("\\section{" + section_start)
    if i < 0:
        return ""
    j = tex.find("\\section{", i + 1)
    parts = tex[i:j if j > 0 else len(tex)].split("\\subsection{")
    return parts[n] if len(parts) > n else ""


def printed(cell):
    """printed number (LaTeX '\\mbox{$5.9{\\times}10^{-5}$}', Markdown '5.9e-05', '0') -> (value, significant figures)."""
    c = re.sub(r"^\\mbox\{(.*)\}$", r"\1", cell.strip()).strip().strip("$")
    m = re.fullmatch(r"(\d(?:\.\d+)?)\{\\times\}10\^\{(-?\d+)\}", c) or re.fullmatch(r"(\d(?:\.\d+)?)e([+-]?\d+)", c)
    if m:
        return float(m.group(1)) * 10.0 ** int(m.group(2)), len(m.group(1).replace(".", ""))
    if re.fullmatch(r"\d+(?:\.\d+)?", c):
        return float(c), (0 if float(c) == 0 else len(c.replace(".", "").lstrip("0")))
    raise ValueError(f"unparsable number {cell!r}")


def nonfinite(o, path=""):
    if isinstance(o, float) and not math.isfinite(o):
        return [path]
    if isinstance(o, dict):
        return [x for k, v in o.items() for x in nonfinite(v, f"{path}/{k}")]
    if isinstance(o, list):
        return [x for i, v in enumerate(o) for x in nonfinite(v, f"{path}[{i}]")]
    return []


# ================================================================================================= before the chain
def check_checksums():
    """the committed SHA256SUMS.txt against the files on disk, before the provenance pass rewrites it."""
    p = HERE / "SHA256SUMS.txt"
    if not gate("SHA256SUMS.txt present", p.exists()):
        return
    n, bad, per = 0, [], {}
    for ln in p.read_text().splitlines():
        m = re.match(r"([0-9a-f]{64})  (\S.*)$", ln)
        if not m:
            continue
        n += 1
        top = m.group(2).split("/")[0]
        per[top] = per.get(top, 0) + 1
        f = ROOT / m.group(2)
        if not f.is_file() or sha(f) != m.group(1):
            bad.append(m.group(2))
    gate("checksums: every file listed in SHA256SUMS.txt matches the file on disk (sealed by the last full run)", n >= 70 and not bad,
         f"{n} files, {len(bad)} mismatches" + (f": {bad[:3]}" if bad else ""))
    gate("checksums cover the M13 and M14 sources and results (12_, 13_) and the v2.1 folder", per.get(D12, 0) >= 8 and per.get(D13, 0) >= 9,
         ", ".join(f"{k} {v}" for k, v in sorted(per.items())))


def check_sources():
    for d, f in ((D12, "results/M13_results.json"), (D13, "results/M14_results.json")):
        try:
            J = json.loads((ROOT / d / f).read_text())
        except (OSError, ValueError):
            J = {}
        gate(f"{d}/{f} loads with its Part-5 verdict (cached result; no simulation is re-run)", isinstance(J.get("p5.verdict"), str),
             f"{len(J)} keys; {J.get('p5.verdict', '')[:50]}")
    for d, f in ((D12, "REPORT_M13_FP2_FULL_AUDIT.md"), (D13, "REPORT_M14_OH8_UNPOLARIZED_BKL.md")):
        gate(f"{d}/{f} present (mission report, read only)", (ROOT / d / f).is_file())
    base = SNAP / "11_working_paper_v2" / "v2_master_metrics.json"
    h = sha(base)
    copies = [ROOT / d / "inputs" / "v2_master_metrics.json" for d in (D12, D13)]
    gate("single v2.0 base registry: the snapshot v2_master_metrics.json is byte-identical to the copies used by M13 and M14",
         all(c.is_file() and sha(c) == h for c in copies), f"sha256 {h[:16]}")
    src = json.loads((SNAP / "SNAPSHOT_SOURCE.json").read_text())
    listed = {f["path"] for f in src["files"]}
    bad = [f["path"] for f in src["files"] if not (SNAP / f["path"]).is_file() or (SNAP / f["path"]).stat().st_size != f["bytes"]
           or sha(SNAP / f["path"]) != f["sha256"]]
    extra = sorted(p.relative_to(SNAP).as_posix() for p in (SNAP / "11_working_paper_v2").rglob("*") if p.is_file()
                   and p.relative_to(SNAP).as_posix() not in listed)
    gate("v2.0 snapshot: every file matches SNAPSHOT_SOURCE.json (path, bytes, sha256), none added", not bad and not extra,
         f"{len(listed)} files" + (f"; bad {bad[:2]} extra {extra[:2]}" if bad or extra else ""))
    py = [HERE / x for x in ("reconcile_m12_m13.py", "verify_v2_1_provenance.py", "make_paper_figures_v2_1.py", "paper_engine_v2_1.py",
                             "build_paper_v2_1.py", "reproduce_v2_1.py", "tools/extract_v2_0_bundle.py", "tools/regress_engine_v2_0.py")]
    py += sorted((ROOT / D12).glob("*.py")) + sorted((ROOT / D13).glob("*.py"))
    bad = []
    for f in py:
        try:
            compile(f.read_text(encoding="utf-8"), str(f), "exec")
        except (SyntaxError, OSError, ValueError):
            bad.append(f.name)
    gate("Python sources compile (the v2.1 chain and the read-only M13/M14 scripts)", not bad, f"{len(py)} files" + (f"; {bad}" if bad else ""))
    return src


def check_history(when, src=None):
    present = sorted(d.name for d in ROOT.iterdir() if d.is_dir() and d.name.startswith(("08_", "09_", "10_", "11_")))
    if when == "before":
        recorded = [x.split("/")[0] + "/" for x in src["absent_from_workspace"] if re.match(r"(08|09|10|11)_", x)]
        gate("history folders 08_ to 11_: not in the workspace, as recorded in SNAPSHOT_SOURCE.json (the v2.0 snapshot stands in)"
             if not present else "history folders 08_ to 11_ present (checked unmodified below)",
             (not present and len(recorded) == 4) or bool(present), ", ".join(recorded) if not present else ", ".join(present))
    if not HAVE_GIT:
        gate(f"git available for the history checks ({when} the run)", False, "no git repository")
        return
    for d in present + [D12, D13, "14_working_paper_v2_1/inputs"]:
        p = git("status", "--porcelain", "--untracked-files=all", "--", d)
        gate(f"{d}/ unmodified {when} the run (no change, no new file)", p.returncode == 0 and not p.stdout.strip(), p.stdout.strip()[:120])
    if when == "before":
        final = (git("log", "--format=%H", "--fixed-strings", "--grep", "M14 (Phase 4B, Mission 9)").stdout.split() or [""])[0]
        later = git("log", "--format=%h", f"{final}..HEAD", "--", D12, D13).stdout.split() if final else ["?"]
        same = final and git("diff", "--quiet", final, "--", D12, D13).returncode == 0
        gate("12_ and 13_: no commit after the final M14 commit touches them, and the files equal that commit",
             final and not later and same, f"final M14 commit {final[:7]}, {len(later)} later commits touching them")


def check_tools(full):
    if full:
        gate("pdflatex available", shutil.which("pdflatex"), TOOLCHAIN["pdftex"])
    gate("pdftotext available (PDF text gates)", shutil.which("pdftotext"))
    miss = [m for m in ("numpy", "matplotlib", "pypdf") if importlib.util.find_spec(m) is None]
    gate("Python modules of the chain importable (numpy, matplotlib, pypdf)", not miss, ", ".join(miss))


# ================================================================================================= output gates
def pdf_facts(pdf):
    from pypdf import PdfReader
    rd = PdfReader(str(pdf))
    figpages = {}
    for i, pg in enumerate(rd.pages, start=1):
        xo = (pg.get("/Resources") or {}).get("/XObject") or {}
        for k in xo:
            fn = str(xo[k].get_object().get("/PTEX.FileName", ""))
            for f in FIGS:
                if fn.endswith(f"{f}.pdf"):
                    figpages.setdefault(f, []).append(i)
    txt = subprocess.run(["pdftotext", "-layout", str(pdf), "-"], capture_output=True, text=True).stdout
    ptxt = txt.split("\f")
    refp = [i + 1 for i, t in enumerate(ptxt) if re.search(r"^\s*References\s*$", t, re.M) and re.search(r"^\s*\[1\]", t, re.M)]
    return dict(pages=len(rd.pages), figpages=figpages, refpage=refp[0] if refp else 0, nref=len(refp), text=txt, ptxt=ptxt,
                meta={k: str(v) for k, v in (rd.metadata or {}).items()})


def check_figures(full):
    miss = [f"{f}.{e}" for f in FIGS for e in ("pdf", "png") if not (HERE / "figures" / f"{f}.{e}").is_file()
            or (HERE / "figures" / f"{f}.{e}").stat().st_size < 20_000]
    gate("9 figures present (pdf + png, > 20 kB each)", not miss, ", ".join(miss))
    fr = json.loads((BUILD / "figures_report.json").read_text())
    gate("figure overlap audit: all 9 figures audited, 0 overlaps", sorted(fr) == sorted(FIGS) and all(v.get("boxes_audited", 0) > 0
         and v.get("overlaps", 1) == 0 for v in fr.values()), f"{sum(v.get('boxes_audited', 0) for v in fr.values())} text/legend boxes")
    gate("figures_report.json: the recorded sha256 of every figure equals the file", all(
         fr[f].get("sha256_pdf") == sha(HERE / "figures" / f"{f}.pdf") and fr[f].get("sha256_png") == sha(HERE / "figures" / f"{f}.png") for f in FIGS))
    if full:
        gate("figures regenerated in this run", all((HERE / "figures" / f"{f}.pdf").stat().st_mtime >= T0 for f in FIGS))


def check_texts(md, tex, th):
    for fn, t, kind in (("paper_v2_1_en.md", md, "md"), ("paper_v2_1_en.tex", tex, "tex"), ("paper_v2_1_complete_th.md", th, "md")):
        gate(f"{fn}: exists and every placeholder resolved, no raw evidence tag", t and not re.search(r"\{\{|\[\[(PT|VC|EJ|CA|OL)\]\]", t))
        plain = tex_text_only(t) if kind == "tex" else md_text_only(t)
        bad = sorted(set(re.findall(r"\b(?:nan|NaN|None|inf|Infinity)\b", plain)))
        gate(f"{fn}: no NaN/None/inf token outside math and code", not bad, bad[:4])
        gate(f"{fn}: no truncation ('...' or an ellipsis)", "..." not in t and "\u2026" not in t)
    gate("paper_v2_1_en.tex: pure ASCII", all(ord(c) < 128 for c in tex), sorted({c for c in tex if ord(c) > 127})[:5])
    gate("the five evidence classes are used in the English paper (md labels and LaTeX \\claim)",
         all(f"**[{t}]**" in md and f"\\claim{{{t}}}" in tex for t in TAGS), ", ".join(f"{t.split()[0]} {tex.count(chr(92) + 'claim{' + t + '}')}" for t in TAGS))
    nsec = len(re.findall(r"^\\section\{", tex, re.M))
    gate("structure: 11 numbered sections, appendices A, B, C and the References (tex and md)",
         nsec == 14 and tex.count("\\appendix") == 1 and len(re.findall(r"^## \d+\. ", md, re.M)) == 11
         and len(re.findall(r"^## Appendix [ABC]\. ", md, re.M)) == 3 and "\n## References" in md, f"{nsec} \\section")
    cited = {k.strip() for g in re.findall(r"\\cite\{([^}]*)\}", tex) for k in g.split(",")}
    bib = re.findall(r"\\bibitem\{([^}]*)\}", tex)
    mdrefs = re.findall(r"^- \[(\d+)\] ", md.split("\n## References", 1)[-1], re.M)
    gate("bibliography bijection: every \\cite has a \\bibitem, every \\bibitem is cited, md lists the same number",
         bib and cited == set(bib) and len(bib) == len(set(bib)) and [int(x) for x in mdrefs] == list(range(1, len(bib) + 1)), f"{len(bib)} references")
    gate("v2.0 references kept (Kostelecky, Collins, Weinberg-Witten, D'Onofrio, Deser, Silverstein-Tong, AST)",
         all(k in bib and k in cited for k in V20_REFS))
    for k in NEW_REFS:
        m = re.search(r"\\bibitem\{" + k + r"\}(?:\\label\{[^}]*\})?\s*(.*)", tex)
        gate(f"new v2.1 reference {k}: listed and cited", k in bib and k in cited, (m.group(1)[:72] if m else ""))


def check_fix1(md, tex, pdf):
    r, f = MV["d.EB_ratio_M11"], MV["d.EB_frac_M11"]
    phrase = f"a factor {r:.3f} below the M11 value ({f:.3f} of M11)"
    gate("fix 1: phrase recomputed from the registry (E_B,max of M11 over FP-1, and its inverse) equals the required wording",
         phrase == ACCEPT["fix1"] and abs(r * f - 1) < 1e-12 and r == MV["m12.ratio_EBwindow_M11"], phrase)
    s63 = tex_subsection(tex, "Twin First-Principles", 3)
    gate("fix 1 (tex): Section 6.3 says 'a factor 1.973 below the M11 value (0.507 of M11)'",
         s63.startswith("Vertices, strong coupling") and phrase in " ".join(s63.split()))
    m63 = md_block(md, "### 6.3 ")
    gate("fix 1 (md): Section 6.3 carries the same wording", phrase in " ".join(m63.split()))
    old = "a factor 1.973 of the M11 value"
    gate("fix 1: the v2.0 wording survives only as a quotation in the errata of Appendix B",
         old not in s63 and old not in m63 and all("Appendix B" in md[:i].rsplit("\n## ", 1)[-1][:40] for i in [m.start() for m in re.finditer(re.escape(old), md)]))
    if pdf:
        gate("fix 1 (PDF): the wording is in the PDF text", phrase in " ".join(pdf["text"].split()))


def check_fix2(md, tex, pdf, aux):
    gate("fix 2 (tex): 9 figure floats, all [htbp], none figure* or [t]",
         len(re.findall(r"\\begin\{figure\}\[htbp\]", tex)) == 9 and "figure*" not in tex and len(re.findall(r"\\begin\{figure", tex)) == 9)
    inc = re.findall(r"\\includegraphics\[([^\]]*)\]\{figures/([^}]+)\.pdf\}", tex)
    gate("fix 2 (tex): every figure height-limited (width=\\textwidth,height=0.78\\textheight,keepaspectratio)",
         len(inc) == 9 and all(o == r"width=\textwidth,height=0.78\textheight,keepaspectratio" for o, _ in inc) and sorted(n for _, n in inc) == FIGS)
    fr = {k: re.search(r"\\renewcommand\{\\" + k + r"\}\{([\d.]+)\}", tex) for k in ("topfraction", "bottomfraction", "textfraction", "floatpagefraction")}
    vals = {k: (v.group(1) if v else None) for k, v in fr.items()}
    gate("fix 2 (tex): float fractions 0.9 / 0.8 / 0.07 / 0.75", list(vals.values()) == ["0.9", "0.8", "0.07", "0.75"], vals)
    gate("fix 2 (tex): placeins loaded, \\FloatBarrier immediately before \\appendix and before the References",
         "\\usepackage{placeins}" in tex and "\\FloatBarrier\n\\appendix" in tex and "\\FloatBarrier\n\\begin{thebibliography}" in tex)
    pos = [m.start() for m in re.finditer(r"\\begin\{figure\}", tex)]
    gate("fix 2 (tex): all 9 figure environments stand before the appendices and the References in the source",
         pos and max(pos) < tex.index("\\appendix") < tex.index("\\begin{thebibliography}"))
    order_tex = [n for _, n in inc]
    order_md = re.findall(r"^!\[Figure \d+\]\(figures/([^)]+)\.png\)", md, re.M)
    num = {f: i + 1 for i, f in enumerate(order_md)}
    caps = [int(x) for x in re.findall(r"^\*\*Figure (\d+)\.\*\* ", md, re.M)]
    gate("figure numbering: order of appearance identical in md and tex; md captions numbered 1-9",
         order_tex == order_md and sorted(order_md) == FIGS and caps == list(range(1, 10)), " ".join(f[3] for f in order_md))
    labels = re.findall(r"\\label\{fig:([^}]+)\}", tex)
    unref = [f for f in FIGS if not re.search(r"\\ref\{fig:" + f + r"\}", tex)]
    gate("figure references: each figure labelled once and cited in the text by \\ref (no hard-coded number)",
         sorted(labels) == FIGS and not unref and not re.search(r"Figures? \d", tex_text_only(tex)), f"{len(re.findall(r'ref.fig:', tex))} references")
    facts = {}
    if aux is not None:
        lab = {nm: (int(no), int(pg)) for nm, no, pg in re.findall(r"\\newlabel\{fig:([^}]+)\}\{\{(\d+)\}\{(\d+)\}", aux)}
        bm = re.search(r"\\newlabel\{bib:start\}\{\{[^}]*\}\{(\d+)\}", aux)
        bp = int(bm.group(1)) if bm else 0
        gate("fix 2 (.aux): 9 figure labels and the References label read back", len(lab) == 9 and bp > 0, f"References p.{bp}")
        gate("fix 2 (.aux): LaTeX figure numbers equal the order of appearance", all(lab[f][0] == num[f] for f in FIGS))
        gate("fix 2 (.aux): Figures 1-9 on pages before the References, in numerical order",
             max(v[1] for v in lab.values()) < bp and [lab[f][1] for f in order_md] == sorted(v[1] for v in lab.values()),
             ", ".join(f"{num[f]}:p{lab[f][1]}" for f in order_md))
        facts["aux"] = {f: lab[f][1] for f in FIGS}
        facts["aux_ref"] = bp
    if pdf:
        fp, rp = pdf["figpages"], pdf["refpage"]
        gate("fix 2 (PDF): each of the 9 figure files is drawn on exactly one page", sorted(fp) == FIGS and all(len(v) == 1 for v in fp.values()),
             ", ".join(f"{num[f]}:p{fp[f][0]}" for f in order_md if f in fp))
        gate("fix 2 (PDF): the References heading found once in the PDF text", pdf["nref"] == 1 and rp > 0, f"p.{rp} of {pdf['pages']}")
        gate("fix 2 (PDF): no figure after the References (every figure page < References page)", fp and all(v[0] < rp for v in fp.values()),
             f"last figure p.{max(v[0] for v in fp.values()) if fp else 0}, References p.{rp}")
        gate("fix 2 (PDF): each figure page prints its caption number ('Figure n:') in order of appearance",
             all(re.search(rf"\bFigure {num[f]}:", pdf["ptxt"][fp[f][0] - 1]) for f in FIGS if f in fp) and len(fp) == 9)
        if aux is not None:
            gate("fix 2: .aux and PDF agree on every figure page and on the References page",
                 all(fp[f][0] == facts["aux"][f] for f in FIGS) and rp == facts["aux_ref"])
        else:
            br = json.loads((BUILD / "build_report.json").read_text())["pdf"]
            gate("fix 2: the committed build report and the PDF agree on every figure page and on the References page",
                 all(fp[f][0] == br["pdf_figure_pages"][f] for f in FIGS) and rp == br["references_page"])
        facts["pdf"] = {f: fp[f][0] for f in FIGS if f in fp}
        facts["ref"] = rp
    facts["num"] = num
    facts["order"] = order_md
    return facts


def check_fix3(md, tex, pdf):
    star = re.findall(r"(?<![\w*\\])\*[A-Za-z][^*\n]{0,60}\*(?![\w*])", tex_text_only(tex))
    gate("fix 3 (tex): no *word* outside math and code; emphasis typeset with \\textit", not star and tex.count("\\textit{") >= 5,
         f"{tex.count(chr(92) + 'textit{')} \\textit" if not star else star[:3])
    gate("fix 3 (tex): the quoted v2.0 defect is code with its asterisks (\\texttt{*italics*}), no math or italics inside code",
         "\\texttt{*italics*}" in tex and not re.search(r"\\texttt\{[^}]*(\$|\\textit)", tex))
    if pdf:
        s = [x for x in re.findall(r"(?<![\w*])\*[A-Za-z][^*\n]{0,40}\*(?![\w*])", pdf["text"]) if x != "*italics*"]
        gate("fix 3 (PDF): no *word* in the PDF text apart from the quoted example", not s, s[:3])


def check_fix4(md, tex):
    XC = MET["cross_checks"]
    i = tex.find("\\textbf{Quantity checked across phases}")
    j = tex.find("\\end{longtable}", i)
    trows = [re.split(r"(?<!\\)&", ln.rstrip()[:-2]) for ln in tex[i:j].split("\n") if ln.startswith("\\mbox{")]
    mrows = md_rows(md, "| # | Quantity checked across phases") or []
    for label, rows in (("tex", trows), ("md", mrows)):
        bad_sf, bad_le, bad_reg, n = [], [], [], 0
        for k, r in enumerate(rows):
            try:
                idx = int(re.sub(r"\D", "", r[0]))
                mrd, smrd = printed(r[-2])
                tol, stol = printed(r[-1])
            except (ValueError, IndexError):
                bad_sf.append(k + 1)
                continue
            n += 1
            x = XC[idx - 1]
            exact = x["tol"] == 0 and tol == 0 and mrd == 0          # exact-equality checks print tolerance 0
            if (stol != 2 and not exact) or smrd not in (0, 2):
                bad_sf.append(idx)
            if mrd > tol:
                bad_le.append(idx)
            if idx != x["id"] or abs(tol - x["tol"]) > 0.051 * x["tol"] or abs(mrd - x["max_rel_diff"]) > 0.051 * abs(x["max_rel_diff"]) or (mrd == 0) != (x["max_rel_diff"] == 0):
                bad_reg.append(idx)
        gate(f"fix 4 ({label}): {len(XC)} consistency rows, tolerances and max rel. diffs printed with 2 significant figures (exact checks: 0)",
             n == len(XC) == len(rows) and not bad_sf, f"{n} rows" + (f"; bad {bad_sf[:5]}" if bad_sf else ""))
        gate(f"fix 4 ({label}): printed max rel. diff <= printed tolerance on every row (parsed from the table text)", n and not bad_le, bad_le[:5])
        gate(f"fix 4 ({label}): printed values equal the registry values to 2 significant figures", n and not bad_reg, bad_reg[:5])
    gate("fix 4: every cross-check of the registry passed (ok on all rows)", all(x["ok"] for x in XC), f"{sum(x['ok'] for x in XC)}/{len(XC)}")


def check_fix5(md, tex):
    h = MV["m11.headline"]
    row = next((ln for ln in tex.split("\n") if "SUBLUMINAL ESCAPE FOUND" in ln), "")
    cell = next((c for c in re.split(r"(?<!\\)&", row) if "SUBLUMINAL ESCAPE FOUND" in c), "")
    gate("fix 5: B1+K (M11) verdict printed at full length (md verbatim; tex cell with balanced parentheses, no cut)",
         h in md and cell and cell.count("(") == cell.count(")") and "..." not in cell, f"{len(h)} characters")
    ids = ["\\texttt{verify\\_v2\\_1\\_provenance.py}", "\\texttt{pass\\_all}", "\\texttt{centres\\_hp}"]
    gate("fix 5: identifiers typeset as code (verify_v2_1_provenance.py, pass_all, centres_hp), never as subscripted math",
         all(x in tex for x in ids) and not re.search(r"\\mathrm\{(pass|centres|verify)\}|pass_\{|centres_\{", tex))
    gate("fix 5: no escaped underscore outside code in the LaTeX body (every identifier is code)", not re.search(r"\\_", tex_text_only(tex)))
    trow = [ln for ln in tex.split("\n") if " & " in ln and ln.rstrip().endswith("\\\\")]
    mrow = [ln for ln in md.split("\n") if ln.startswith("|")]
    raw = re.compile(r"\\\{\\\}|\{\}|\(\s*'|\[\s*'|\\\{\s*'|\{\s*'|\(\s*\"|'\s*,\s*'|\(\d[\d.e+-]*,\s*'")
    tclean = [re.sub(r"\\[A-Za-z]+\{\}", "", re.sub(r"\$[^$]*\$", "", strip_code(x))) for x in trow]   # \allowbreak{} is markup
    mclean = [re.sub(r"`[^`]*`|\$[^$]*\$", "", x) for x in mrow]
    hits = [x[:60] for x in tclean + mclean if raw.search(x)]
    gate("fix 5: no raw {} / tuple / list / dict in any table cell (tex and md)", not hits,
         f"{len(trow)} tex rows, {len(mrow)} md rows" if not hits else hits[:2])
    bad = []
    for hdr, tn in (("| # | M12 specification criterion (FP-1)", "M12_criteria"), ("| # | M13 specification criterion (FP-2)", "M13_criteria")):
        rows = md_rows(md, hdr) or []
        reg = TAB[tn]
        if len(rows) != len(reg):
            bad.append(f"{tn}: {len(rows)} rows")
        for r, x in zip(rows, reg):
            c, k = r[1], x["key"]
            if c in (k, k.replace("_", " ")) or ("_" in k and k in c) or len(c.split()) < 2:
                bad.append(k)
    gate("fix 5: criteria tables print readable labels, not registry keys (M12: 19, M13: 22 rows)", not bad, bad[:4])
    gate("fix 5: no space before ~\\cite", not re.search(r"\s~\\cite", tex), f"{tex.count(chr(126) + chr(92) + 'cite')} citations")
    ab = tex[tex.find("\\begin{abstract}"):tex.find("\\end{abstract}")]
    gate("fix 5: the abstract prints ($-2.5\\sigma$ for SPHEREx); no doubled $$ anywhere in the LaTeX", ACCEPT["abstract"] in ab and "$$" not in tex)
    sys.path.insert(0, str(HERE))
    import paper_engine_v2_1 as E                      # noqa: E402  (lint regexes of the engine; sha256-checked snapshot code)
    b1, b2 = E.tex_table_lint(tex), E.tex_text_lint(tex)
    gate("RAW lint of the engine: 0 raw identifiers / ASCII operators in table cells and in the running text", not b1 and not b2,
         (b1 or b2 or [""])[:2])
    asc = sorted(set(re.findall(r"<=|>=|\+-|->|=>|!=|\^|\*\*|\bsqrt\(", tex_text_only(tex))))
    gate("no raw ASCII math outside math and code (<=, >=, +-, ->, ^, **, sqrt()", not asc, asc)


def check_log(full):
    log = (BUILD / f"{NAME}.log").read_text(errors="replace")
    gate("pdflatex log of this run read (build/paper_v2_1_en.log, written by the build)", (BUILD / f"{NAME}.log").stat().st_mtime >= T0)
    undef = re.findall(r"(?:Reference|Citation) `[^']+' (?:on page \d+ )?undefined", log)
    gate("LaTeX: no undefined reference or citation, no 'Rerun' request after two passes", not undef and "Rerun to get" not in log, undef[:3])
    over = [float(x) for x in re.findall(r"Overfull \\[hv]box \(([\d.]+)pt too (?:wide|high)\)", log)]
    gate("LaTeX: 0 overfull boxes wider than 10 pt", not [o for o in over if o > 10.0], f"{len(over)} boxes, max {max(over) if over else 0:.2f} pt")
    warns = re.findall(r"^(?:LaTeX|Package \w+|Class \w+|pdfTeX) [Ww]arning.*$", log, re.M)
    STATS["latex_warnings"] = len(warns)
    gate("LaTeX: 0 LaTeX / package / class / pdfTeX warnings", not warns, warns[:3])
    m = re.search(rf"Output written on {NAME}\.pdf \((\d+) pages", log)
    return int(m.group(1)) if m else 0


def check_pdf(pdf, log_pages, full):
    br = json.loads((BUILD / "build_report.json").read_text())
    if full:
        gate("PDF regenerated in this run", (HERE / f"{NAME}.pdf").stat().st_mtime >= T0)
        gate("PDF page count: PDF file = pdflatex log = build report", pdf["pages"] == log_pages == br["pdf"]["pages"], f"{pdf['pages']} pages")
    else:
        gate("PDF page count: PDF file = committed build report", pdf["pages"] == br["pdf"]["pages"], f"{pdf['pages']} pages")
    src = (HERE / "build_paper_v2_1.py").read_text()
    d = re.search(r"RELEASE_DATE = \((\d+), (\d+), (\d+)\)", src)
    want = "D:%04d%02d%02d000000Z" % tuple(int(x) for x in d.groups()) if d else "?"
    gate("PDF reproducible metadata: /CreationDate = /ModDate = the v2.1 release date (SOURCE_DATE_EPOCH)",
         pdf["meta"].get("/CreationDate") == pdf["meta"].get("/ModDate") == want, want)
    gate("paper build gates all passed (build_report.json)", br["n_gates"] == br["n_gates_ok"] and br["n_gates"] >= 150, f"{br['n_gates']} build gates")
    gate("the PDF was compiled from the current LaTeX source (sha256 of paper_v2_1_en.tex recorded by the build)",
         br["pdf"].get("tex_sha256") == sha(HERE / f"{NAME}.tex"), br["pdf"].get("tex_sha256", "")[:16])
    return br


def check_content(md, tex, th):
    gate("v2_1_master_metrics.json: no NaN/inf anywhere", not nonfinite(MET), nonfinite(MET)[:3])
    gate("provenance audit: every acceptance gate and every cross-phase check passed",
         MET["n_gates_ok"] == MET["n_gates"] == len(MET["gates"]) and all(x["ok"] for x in MET["cross_checks"]),
         f"gates {MET['n_gates_ok']}/{MET['n_gates']}, cross-checks {sum(x['ok'] for x in MET['cross_checks'])}/{len(MET['cross_checks'])}")
    for tn in ("zscores", "zscores_M13", "zscores_all"):
        bad = [f"{r.get('obs')} / {r.get('model')}" for r in TAB[tn] if not ((abs(r["z"]) <= 2 and r["status"] == "PASS")
               or (2 < abs(r["z"]) <= 5 and r["status"] == "TENSION") or (abs(r["z"]) > 5 and r["status"] == "FALSIFIED"))]
        gate(f"z-rule on every row of {tn} (|z|<=2 PASS, 2<|z|<=5 TENSION, |z|>5 FALSIFIED)", not bad, "; ".join(bad[:2]) or f"{len(TAB[tn])} rows")
    # reconciliation of M12 and M13 (Module 0)
    f12, f13 = MV["rec.fnl.values.fp1_M12"], MV["rec.fnl.values.fp1_M13"]
    z12, z13, ds = MV["rec.fnl.planck.z_fp1_M12"], MV["rec.fnl.planck.z_fp1_M13"], MV["d.fnl.fp1.diff_sigma"]
    bg = json.loads((HERE / "results" / "reconcile_m12_m13.json").read_text())["background"]
    agree = sum(1 for r in bg if r["ok"] and abs(r["m12"] - r["m13"]) <= r["tol"] * abs(r["m12"]))      # recomputed, not read
    got = dict(fnl_M12=f"{f12:.4f}", fnl_M13=f"{f13:.4f}", z_M12=f"{abs(z12):.3f}", z_M13=f"{abs(z13):.3f}", dsigma=f"{ds:.3f}",
               background=f"{agree}/{len(bg)}")
    gate("reconciliation (registry): f_NL^equil of FP-1 M12 -1.4667 vs M13 +3.1901, |z| 0.522 / 0.621 (both PASS), difference 0.099 sigma, background 11/11",
         all(got[k] == ACCEPT[k] for k in got) and abs(z12) <= 2 and abs(z13) <= 2, got)
    v = MV["rec.verdict.fnl_engine"]
    gate("reconciliation: the engine difference is an [OPEN LIMIT] with leading hypothesis H4 (initial-state regularisation)",
         "OPEN LIMIT" in v and "H4" in v and "initial-state" in v, v[:90])
    for fn, t in (("md", md), ("tex", tex), ("Thai", th)):
        gate(f"reconciliation numbers stated in the {fn} edition (-1.4667, 3.1901, 0.522, 0.621, 0.099, 11/11, H4)",
             all(x in t for x in (ACCEPT["fnl_M12"], ACCEPT["fnl_M13"], ACCEPT["z_M12"], ACCEPT["z_M13"], ACCEPT["dsigma"], ACCEPT["background"], "H4")))
    # limitations, M13 and M14 results kept
    lim = md_block(md, "### 10.3 ")
    a, _, b = lim.partition("The verdict on FP-2")
    n1, n2 = len(re.findall(r"^\d\. \*\*\[", a, re.M)), len(re.findall(r"^\d\. \*\*\[", b, re.M))
    gate("limitations kept: 7 of FP-1 (M12) and 6 of FP-2 (M13), each with its evidence class", n1 == 7 and n2 == 6, f"{n1} + {n2}")
    gate("M13 verdict kept: FP-2 FULL NONLINEAR VERIFIED", MV["m13.p5.verdict"] in md and MV["m13.p5.verdict"] in tex, MV["m13.p5.verdict"])
    gate("M14 verdict and OH-8 status of v2.1 kept (md and tex)", MV["m14.p5.verdict"] in md and MV["d.oh8.status_v2_1"] in md
         and MV["m14.p5.verdict"] in tex, MV["d.oh8.status_v2_1"][:60])
    sc = md_rows(md, "| # | M14 criterion | Result | Note |") or []
    npass = sum(r[2] == "PASS" for r in sc)
    gate("M14 scorecard kept: 19 criteria, 10 PASS = the registry score", len(sc) == len(TAB["scorecard_M14"]) == 19
         and f"{npass}/{len(sc)}" == MV["d.m14.score_str"] and MV["d.m14.score_str"] in md, f"{npass}/{len(sc)}")
    tables = [("| # | M12 specification criterion (FP-1)", "M12_criteria"), ("| # | M13 specification criterion (FP-2)", "M13_criteria"),
              ("| Quantity | FP-1 (M12) | FP-1 (M13) | FP-2 (M13) | FP-2b (M13)", "twin_fp"),
              ("| Category | Quantity | Value | Criterion / observation | z | Status | Note |", "scorecard_M12"),
              ("| Category | Quantity | FP-2 | Criterion / observation", "scorecard_M13"), ("| $c$ | Polarized |", "m14_gs_thresholds"),
              ("| Profile | $N$ | Pixels mapped", "m14_pixmap"), ("| Case | Constraint norm |", "m14_conv_orders"),
              ("| Group | Observable | Model | Prediction | Observation | z |", "zscores_all"), ("| OH | Bottleneck |", "oh_ledger"),
              ("| # | Provenance gate", None)]
    short = []
    for hdr, tn in tables:
        rows = md_rows(md, hdr)
        want = len(TAB[tn]) if tn else len(MET["gates"])
        if rows is None or len(rows) != want:
            short.append(f"{tn or 'gates'} {None if rows is None else len(rows)}/{want}")
    gate("registry tables printed in full (M12/M13 criteria, twin, M12/M13 scorecards, M14 thresholds, pixel map, convergence, z, ledger, gates)",
         not short, short or f"{len(tables)} tables")
    # Thai edition
    need = ("ดิน", "ราก", "ลำต้น", "กิ่ง", "ผล", "OH-1", "OH-8", "OH-11", "FP-1", "FP-2", "FP-2b", "M13", "M14", "Phase 4B", "1+1D", "Appendix")
    miss = [w for w in need if w not in th]
    gate("Thai edition covers the tree (soil, roots, trunk, branches, fruit), OH-1/8/11, FP-1/FP-2/FP-2b, M13, M14 and the appendices", not miss, miss)
    r, f = MV["d.EB_ratio_M11"], MV["d.EB_frac_M11"]
    gate("Thai edition: fix 1 wording, OH-8 status of v2.1, figure numbers resolved",
         f"ต่ำกว่าค่าของ M11 เป็นตัวประกอบ {r:.3f} ({f:.3f} ของ" in th and MV["d.oh8.status_v2_1"].split(" (")[0] in th and "{{FIG" not in th)


def check_hygiene():
    left = [str(p.relative_to(ROOT)) for d in (HERE, ROOT / D12, ROOT / D13) for p in d.rglob("*.pyc") if p.stat().st_mtime >= T0]
    gate("no bytecode written by this run (14_, 12_, 13_)", not left, ", ".join(left[:3]))
    left = [p.name for p in HERE.glob(f"{NAME}.*") if p.suffix in (".aux", ".log", ".out", ".toc")]
    gate("LaTeX auxiliary files removed from the paper folder", not left, ", ".join(left))


def check_identity(before, after, same_tc):
    changed = sorted(k for k in before.keys() & after.keys() if before[k] != after[k])
    new, gone = sorted(after.keys() - before.keys()), sorted(before.keys() - after.keys())
    gate("no file of the deliverable added or removed by the run (transient files are covered by .gitignore)", not new and not gone,
         f"new {new[:3]}, removed {gone[:3]}" if new or gone else f"{len(after)} files")
    if same_tc:
        gate(f"byte-identical reproduction: all {len(after)} files of 14_working_paper_v2_1/ (figures, PDF, registry, checksums) unchanged by the run",
             not changed, changed[:5] if changed else "0 changed")
    else:
        bad = [k for k in changed if k in TEXT_OUTPUTS]
        gate("different toolchain than the committed run: the paper texts and the reconciliation are byte-identical (figures and PDF re-rendered)",
             not bad, f"{len(changed)} re-rendered files; text changes {bad[:3]}")
    return changed


# ================================================================================================================== main
def main():
    global MET, MV, TAB, TOOLCHAIN
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--from-cache", action="store_true", help="full chain from the cached mission results (figures, pdflatex)")
    g.add_argument("--smoke", action="store_true", help="quick chain without figures and pdflatex")
    a = ap.parse_args()
    full = a.from_cache
    mode = "from-cache" if full else "smoke"
    TOOLCHAIN = toolchain()
    prev = json.loads(REPORT_FULL.read_text()) if REPORT_FULL.exists() else {}
    same_tc = not prev or prev.get("toolchain") == TOOLCHAIN
    print(f"== reproduce_v2_1 ({mode}) ==")
    print("-- sources, checksums and history folders")
    check_checksums()
    src = check_sources()
    check_history("before", src)
    check_tools(full)
    before = snapshot()
    print("-- chain")
    run(["reconcile_m12_m13.py"], "reconcile_m12_m13.py (Module 0)", r"^\[reconcile\] f_NL FP-1: .*both PASS.*background 11/11 agree")
    run(["verify_v2_1_provenance.py"], "verify_v2_1_provenance.py (provenance audit)", r"cross-checks (\d+)/\1 .*gates (\d+)/\2;")
    if full:
        run(["make_paper_figures_v2_1.py"], "make_paper_figures_v2_1.py (9 figures)", r"OK: 9 figure\(s\)")
    run(["tools/regress_engine_v2_0.py"], "tools/regress_engine_v2_0.py (engine against v2.0, byte for byte)", r"byte-identical .* -> OK$")
    run(["build_paper_v2_1.py"] + ([] if full else ["--no-pdf"]), "build_paper_v2_1.py" + (" (md, tex, Thai, pdflatex x2)" if full else " --no-pdf (md, tex, Thai)"),
        r"build gates passed; LaTeX: compiled with pdflatex \(2 passes" if full else r"build gates passed; LaTeX: skipped")
    run(["verify_v2_1_provenance.py"], "verify_v2_1_provenance.py (seal: checksums of the regenerated files)", r"cross-checks (\d+)/\1 .*gates (\d+)/\2;")
    print("-- outputs")
    MET = json.loads((HERE / "v2_1_master_metrics.json").read_text())
    MV, TAB = MET["metrics"], MET["tables"]
    md, tex, th = read(f"{NAME}.md"), read(f"{NAME}.tex"), read("paper_v2_1_complete_th.md")
    er = json.loads((BUILD / "engine_regression_v2_0.json").read_text())
    gate("engine regression: v2.0 tex, md and Thai rebuilt byte-identically by the v2.1 engine in v2.0 mode",
         er.get("byte_identical") and all(er["byte_identical"].values()), ", ".join(er.get("byte_identical", {})))
    check_figures(full)
    check_texts(md, tex, th)
    pdf = pdf_facts(HERE / f"{NAME}.pdf")
    aux = (BUILD / f"{NAME}.aux").read_text(errors="replace") if full else None
    if full:
        gate("LaTeX .aux of this run read (build/paper_v2_1_en.aux)", (BUILD / f"{NAME}.aux").stat().st_mtime >= T0)
    check_fix1(md, tex, pdf)
    facts = check_fix2(md, tex, pdf, aux)
    check_fix3(md, tex, pdf)
    check_fix4(md, tex)
    check_fix5(md, tex)
    log_pages = check_log(full) if full else 0
    br = check_pdf(pdf, log_pages, full)
    check_content(md, tex, th)
    print("-- history, hygiene and byte identity")
    check_history("after")
    check_hygiene()
    after = snapshot()
    changed = check_identity(before, after, same_tc)
    nf = [r for r in RESULTS if not r["ok"]]
    warnings = STATS["step_warnings"] + STATS["latex_warnings"]
    figs = [dict(printed=f"Figure {facts['num'][f]}", file=f, page=facts["pdf"].get(f)) for f in facts["order"]]
    rep = dict(schema="reproduce_v2_1/1", mode=mode, toolchain=TOOLCHAIN, toolchain_matches_committed_run=same_tc,
               n_gates=len(RESULTS), n_pass=len(RESULTS) - len(nf), errors=len(nf), warnings=warnings,
               pdf=dict(pages=pdf["pages"], references_page=pdf["refpage"], figures=figs, bytes=(HERE / f"{NAME}.pdf").stat().st_size),
               registry=dict(metrics=MET["n_metrics"], gates=f"{MET['n_gates_ok']}/{MET['n_gates']}",
                             cross_checks=f"{sum(x['ok'] for x in MET['cross_checks'])}/{len(MET['cross_checks'])}"),
               build_gates=br["n_gates"], files_compared=len(after), files_changed=changed, gates=RESULTS)
    out = REPORT_FULL if full else REPORT_SMOKE
    out.write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    pages = ", ".join(f"{x['printed'].split()[1]}:p{x['page']}" for x in figs)
    print(f"== {len(RESULTS) - len(nf)}/{len(RESULTS)} gates passed in {time.time() - T0:.0f} s: {'ALL PASS' if not nf else 'FAILED'}; "
          f"{len(nf)} errors, {warnings} warnings; PDF {pdf['pages']} pages, Figures {pages}, References p.{pdf['refpage']}; "
          f"registry {MET['n_metrics']} metrics; {br['n_gates']} build gates; {len(after) - len(changed)}/{len(after)} files byte-identical ==")
    sys.exit(1 if nf or warnings else 0)


if __name__ == "__main__":
    main()
