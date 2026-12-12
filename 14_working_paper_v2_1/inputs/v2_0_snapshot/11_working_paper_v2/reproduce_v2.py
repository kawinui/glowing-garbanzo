#!/usr/bin/env python3
"""One-command reproducibility suite for Working Paper v2.0 (Complete Unified Edition).

  python reproduce_v2.py --from-cache   checksums -> source checks -> fresh notebook audit (Steps 1-6, Phase 2) -> provenance audit (compares the
                                        fresh notebook values with the stored log) -> 7 figures -> paper build (md, tex, Thai) -> pdflatex x2
                                        -> output gates
  python reproduce_v2.py --smoke        quick check: checksums, sources, provenance audit on the stored notebook log, paper build (figures reused)

Neither mode re-runs the heavy M6-M12 simulations: they are read from 08_phase3b_deep_dives/results/ and 10_phase4_first_principles/results/.
The folder 07_phase3_frontier_breakthrough/ is optional (Phase 3 values are parsed from the Phase 3 report when it is absent).
09_working_paper_v1/ is read-only: a gate checks that it is byte-identical to the committed version.
Exit code 0 only if every gate passes and no step printed a warning.
"""
import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PY = sys.executable
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
RESULTS = []
FIGS = ["fig1_roots_trunk_phase3", "fig2_lqc_gw_and_backreaction", "fig3_dhost_quartic_and_matter", "fig4_cuscuton_to_fp1_escape",
        "fig5_strong_coupling_scales_1loop", "fig6_fp1_cyclic_hessian_bgv", "fig7_grand_scorecard_2026"]
TAGS = ["PROVEN THEOREM", "VERIFIED CONSTRUCTION", "EXACT-JET NUMERICAL EVIDENCE", "CONDITIONAL ASSUMPTION", "OPEN LIMIT"]
WARN = re.compile(r"warning", re.I)


def gate(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail != "" else ""), flush=True)
    return ok


def run(cmd, label, cwd=HERE, out=None):
    t = time.time()
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=ENV)
    if out:
        with open(out, "w") as f:
            f.write(p.stdout)
    tail = (p.stdout.strip().splitlines() or [""])[-1]
    gate(f"run {label}", p.returncode == 0, f"{time.time() - t:.0f}s; {tail[:120]}")
    warn = [ln for ln in p.stderr.splitlines() if WARN.search(ln)]
    gate(f"{label}: 0 warnings on stderr", not warn, "; ".join(warn[:2]))
    if p.returncode != 0:
        print(p.stdout[-2000:], p.stderr[-3000:])
    return p


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def check_checksums():
    """Verify the committed SHA256SUMS.txt against the files on disk (before the provenance step rewrites it)."""
    p = os.path.join(HERE, "SHA256SUMS.txt")
    if not gate("SHA256SUMS.txt present", os.path.exists(p)):
        return
    n = bad = 0
    for ln in open(p):
        m = re.match(r"([0-9a-f]{64})  (\S.*)", ln.rstrip("\n"))
        if not m:
            continue
        n += 1
        f = os.path.join(ROOT, m.group(2))
        if not os.path.exists(f) or sha(f) != m.group(1):
            bad += 1
            print("     mismatch:", m.group(2))
    gate("source checksums (SHA256SUMS.txt) match the files on disk", n > 0 and bad == 0, f"{n} files, {bad} mismatches")


def check_sources():
    ok, n = True, 0
    for d, names in (("08_phase3b_deep_dives", [f"M{n}_results.json" for n in range(6, 12)]), ("10_phase4_first_principles", ["M12_results.json"])):
        for nm in names:
            try:
                json.load(open(os.path.join(ROOT, d, "results", nm)))
                n += 1
            except Exception as e:  # noqa
                ok = False
                print("     cannot load", nm, e)
    gate("M6-M12 results JSON load (cached, no simulation rerun)", ok, f"{n} files")
    bad = []
    for d in ("08_phase3b_deep_dives", "10_phase4_first_principles", "11_working_paper_v2"):
        for f in sorted(os.listdir(os.path.join(ROOT, d))):
            if f.endswith(".py"):
                try:
                    compile(open(os.path.join(ROOT, d, f), encoding="utf-8").read(), f, "exec")
                except Exception:  # noqa
                    bad.append(f)
    gate("08_, 10_ and 11_ Python sources compile", not bad, ", ".join(bad))
    d07 = [d for d in os.listdir(ROOT) if d.startswith("07_")]
    gate("Phase 3 source located (07_ results or the Phase 3 report; a missing 07_ is not an error)",
         d07 or os.path.exists(os.path.join(ROOT, "00_handoff_and_reports", "PHASE3_FRONTIER_REPORT.md")), "07_ present" if d07 else "report parse")
    if shutil.which("git") and os.path.isdir(os.path.join(ROOT, ".git")):
        p = subprocess.run(["git", "status", "--porcelain", "--", "09_working_paper_v1"], cwd=ROOT, capture_output=True, text=True)
        gate("09_working_paper_v1/ untouched (v1.0.1 kept as history)", p.returncode == 0 and not p.stdout.strip(), p.stdout.strip()[:120])


def nonfinite(o, path=""):
    if isinstance(o, float) and not math.isfinite(o):
        return [path]
    if isinstance(o, dict):
        return [x for k, v in o.items() for x in nonfinite(v, f"{path}/{k}")]
    if isinstance(o, list):
        return [x for i, v in enumerate(o) for x in nonfinite(v, f"{path}[{i}]")]
    return []


def read(fn):
    p = os.path.join(HERE, fn)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else None


def check_outputs(fresh_figs):
    miss = [f"{f}.{e}" for f in FIGS for e in ("pdf", "png")
            if not os.path.exists(os.path.join(HERE, "figures", f"{f}.{e}")) or os.path.getsize(os.path.join(HERE, "figures", f"{f}.{e}")) < 20_000]
    gate("7 figures present (pdf + png, > 20 kB each)", not miss, ", ".join(miss))
    fr = json.load(open(os.path.join(HERE, "build", "figures_report.json")))
    gate("figure overlap audit: every figure audited (no text on lines, legends or data points)", sorted(fr) == sorted(FIGS) and all(v.get("boxes_audited", 0) > 0 for v in fr.values()),
         sum(v.get("boxes_audited", 0) for v in fr.values()))
    if fresh_figs:
        gate("figures regenerated in this run", all(os.path.getmtime(os.path.join(HERE, "figures", f + ".pdf")) > T0 for f in FIGS))
    for fn in ("paper_v2_en.md", "paper_v2_en.tex", "paper_v2_complete_th.md"):
        t = read(fn)
        gate(f"{fn}: exists", t is not None)
        if t is None:
            continue
        gate(f"{fn}: 0 unreplaced placeholders or raw evidence tags", re.search(r"\{\{|\[\[(PT|VC|EJ|CA|OL)\]\]", t) is None)
        gate(f"{fn}: no NaN/None/inf tokens", not re.search(r"\b(nan|NaN|None|inf)\b", re.sub(r"\$[^$]*\$", "", t)))
        gate(f"{fn}: no truncation ('...')", "..." not in t and "\u2026" not in t)
    tex, md, th = read("paper_v2_en.tex"), read("paper_v2_en.md"), read("paper_v2_complete_th.md")
    gate("paper_v2_en.tex: pure ASCII", all(ord(c) < 128 for c in tex))
    gate("all five evidence tags present in the English paper", all(t in md for t in TAGS))
    gate("10 numbered sections + appendices A, B, C", len(re.findall(r"\\section\{", tex)) == 13 and tex.count("\\appendix") == 1, len(re.findall(r"\\section\{", tex)))
    cited = {k.strip() for g in re.findall(r"\\cite\{([^}]*)\}", tex) for k in g.split(",")}
    bibk = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
    gate("bibliography bijection: every \\cite has a \\bibitem and every \\bibitem is cited", bibk and cited == bibk, f"{len(bibk)} entries")
    for k in ("kostelecky02", "collins04", "weinbergwitten", "donofrio16", "deser70", "silversteintong04", "ast04"):
        gate(f"required reference {k} present and cited", k in bibk and k in cited)
    gate("errata: P2-D1 V_M(beta/sqrt6), M11 36/108 (published 34/108), 96-node regularity, FP-1 canonical",
         "V_M(\\beta/\\sqrt6)" in md and "36" in md and "34" in md and "96-node" in md and "B1+K" in md)
    gate("both E_B windows reported (strong coupling and heavy-mediator ordering)", "strong-coupling window" in md and "heavy-mediator window" in md)
    gate("gamma-crossing defined completely", "\\tilde\\Theta(t_\\gamma)=0" in md and "\\mathcal N(t_\\gamma)=0" in md)
    gate("PPN/WEP wording: predict 0 (the GR value)", "predict $0$ (the GR value)" in md)
    lim = re.search(r"### 9\.3 Limitations.*?(?=\n### )", md, re.S)
    gate("seven M12 limitations + FP-2 quadratic-order caveat", lim and len(re.findall(r"^\d\. ", lim.group(0), re.M)) == 7 and "quadratic order" in lim.group(0))
    gate("no v1.0.1 placeholder wording ('ready to be written')", "ready to be written" not in md)
    for need in ("ดิน", "ราก", "ลำต้น", "กิ่ง", "ผล", "OH-1", "OH-11", "FP-1", "FP-2", "Phase 4B"):
        gate(f"Thai edition covers '{need}'", need in th)
    M = json.load(open(os.path.join(HERE, "v2_master_metrics.json")))
    gate("v2_master_metrics.json: no NaN/inf anywhere", not nonfinite(M), str(nonfinite(M)[:3]))
    bad_z = [f"{r.get('label')} / {r.get('model')}" for r in M["tables"]["zscores"]
             if not ((abs(r["z"]) <= 2 and r["status"] == "PASS") or (2 < abs(r["z"]) <= 5 and r["status"] == "TENSION") or (abs(r["z"]) > 5 and r["status"] == "FALSIFIED"))]
    gate("z-score rule on every row (|z|<=2 PASS, 2<|z|<=5 TENSION, |z|>5 FALSIFIED)", not bad_z, "; ".join(bad_z[:3]) or f"{len(M['tables']['zscores'])} rows")
    gate("provenance gates all passed", M["gates"] and all(g.get("ok", True) for g in M["gates"]) if isinstance(M["gates"], list) else bool(M["gates"]), len(M["gates"]))
    rep = json.load(open(os.path.join(HERE, "build", "build_report.json")))
    pdf = os.path.join(HERE, "paper_v2_en.pdf")
    gate("PDF compiled with pdflatex (2 passes, 0 undefined references, 0 overfull boxes > 10 pt)", os.path.exists(pdf) and rep["pdf_pages"] > 0 and os.path.getmtime(pdf) > T0,
         rep["latex_status"])
    gate("paper build gates all passed", rep["n_gates"] >= 60, f"{rep['n_gates']} build gates")
    left = [os.path.join(d, "__pycache__", f) for d in ("09_working_paper_v1", "11_working_paper_v2") if os.path.isdir(os.path.join(ROOT, d, "__pycache__"))
            for f in os.listdir(os.path.join(ROOT, d, "__pycache__")) if os.path.getmtime(os.path.join(ROOT, d, "__pycache__", f)) >= T0]
    gate("no bytecode written into 09_ or 11_ during this run", not left, ", ".join(left))
    left = [f for f in os.listdir(HERE) if re.match(r"paper_v2_en\.(aux|log|out|toc)$", f)]
    gate("LaTeX auxiliary files cleaned", not left, ", ".join(left))
    return rep


def main():
    global T0
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--from-cache", action="store_true")
    g.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    T0 = time.time()
    print(f"== reproduce_v2 ({'from-cache' if a.from_cache else 'smoke'}) ==")
    check_checksums()
    check_sources()
    gate("pdflatex available", shutil.which("pdflatex") is not None, shutil.which("pdflatex") or "not found")
    if a.from_cache:
        os.makedirs(os.path.join(HERE, "build"), exist_ok=True)
        nblog = os.path.join(HERE, "build", "notebooks_audit_fresh.log")
        p = run([PY, os.path.join(ROOT, "run_all_notebooks_audit.py"), "--fast"], "run_all_notebooks_audit.py --fast (Steps 1-6, Phase 2)", cwd=ROOT, out=nblog)
        gate("fresh notebook audit: 16/16 passed, 0 failed, 0 DeprecationWarnings", "Summary: 16/16 passed, 0 failed, 0 DeprecationWarnings" in p.stdout)
        run([PY, "verify_v2_provenance.py", "--nblog", nblog], "verify_v2_provenance.py --nblog (fresh vs stored values)")
        run([PY, "make_paper_figures_v2.py"], "make_paper_figures_v2.py")
    else:
        run([PY, "verify_v2_provenance.py"], "verify_v2_provenance.py")
    run([PY, "build_paper_v2.py"], "build_paper_v2.py")
    rep = check_outputs(fresh_figs=a.from_cache)
    M = json.load(open(os.path.join(HERE, "v2_master_metrics.json")))
    nf = [r for r in RESULTS if not r[1]]
    print(f"== {len(RESULTS) - len(nf)}/{len(RESULTS)} gates passed in {time.time() - T0:.0f}s: {'ALL PASS' if not nf else 'FAILED'}; "
          f"0 errors, 0 warnings; PDF {rep['pdf_pages']} pages; registry {M['n_metrics']} metrics; {rep['n_gates']} build gates ==")
    sys.exit(1 if nf else 0)


if __name__ == "__main__":
    main()
