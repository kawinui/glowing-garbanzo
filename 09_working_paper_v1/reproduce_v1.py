#!/usr/bin/env python3
"""One-command reproducibility suite for Working Paper v1.0.1.

  python reproduce_v1.py --from-cache   provenance audit -> figures -> paper build -> lint / placeholder / checksum gates
  python reproduce_v1.py --smoke        quick check: sources compile, results JSON load, provenance + paper rebuild (figures reused)

--from-cache never re-runs the heavy M6-M11 simulations: it reads 08_phase3b_deep_dives/results/M{6..11}_results.json.
Exit code 0 only if every gate passes.
"""
import argparse, hashlib, json, math, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "08_phase3b_deep_dives")
PY = sys.executable
RESULTS = []


def gate(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""), flush=True)
    return ok


def run(script, *args):
    t = time.time()
    p = subprocess.run([PY, os.path.join(HERE, script), *args], cwd=HERE, capture_output=True, text=True)
    tail = (p.stdout.strip().splitlines() or [""])[-1]
    gate(f"run {script} {' '.join(args)}".strip(), p.returncode == 0, f"{time.time() - t:.0f}s; {tail[:110]}")
    if p.returncode != 0:
        print(p.stdout[-1500:], p.stderr[-2500:])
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
    if not os.path.exists(p):
        return gate("SHA256SUMS.txt present", False)
    n = bad = 0
    for ln in open(p):
        m = re.match(r"([0-9a-f]{64})  (\S.*)", ln.rstrip("\n"))
        if not m:
            continue
        n += 1
        f = os.path.join(ROOT, m.group(2))
        if not os.path.exists(f) or sha(f) != m.group(1):
            bad += 1; print("     mismatch:", m.group(2))
    return gate("source checksums (SHA256SUMS.txt) match files on disk", n > 0 and bad == 0, f"{n} files, {bad} mismatches")


def check_sources():
    ok = True
    for n in range(6, 12):
        f = os.path.join(SRC, "results", f"M{n}_results.json")
        try:
            json.load(open(f))
        except Exception as e:
            ok = False; print("     cannot load", f, e)
    gate("M6-M11 results JSON load", ok)
    bad = []
    for f in sorted(os.listdir(SRC)):
        if f.endswith(".py"):
            try:
                compile(open(os.path.join(SRC, f), encoding="utf-8").read(), f, "exec")
            except Exception as e:
                bad.append(f)
    gate("08_phase3b_deep_dives/*.py compile", not bad, ", ".join(bad))


def nonfinite(o, path=""):
    if isinstance(o, float) and not math.isfinite(o):
        return [path]
    if isinstance(o, dict):
        return [x for k, v in o.items() for x in nonfinite(v, f"{path}/{k}")]
    if isinstance(o, list):
        return [x for i, v in enumerate(o) for x in nonfinite(v, f"{path}[{i}]")]
    return []


def check_outputs(pdf_required):
    figs = ["fig1_lqc_gw_and_backreaction", "fig2_dhost_quartic_obstruction", "fig3_cuscuton_subluminal_escape",
            "fig4_strong_coupling_eb_window", "fig5_cyclic_regime_and_bgv", "fig6_observational_scorecard_2026"]
    miss = [f"{f}.{e}" for f in figs for e in ("pdf", "png")
            if not os.path.exists(os.path.join(HERE, "figures", f"{f}.{e}")) or os.path.getsize(os.path.join(HERE, "figures", f"{f}.{e}")) < 20_000]
    gate("6 figures present (pdf + png, > 20 kB)", not miss, ", ".join(miss))
    for fn in ("paper_v1_en.md", "paper_v1_en.tex", "paper_v1_summary_th.md"):
        p = os.path.join(HERE, fn)
        t = open(p, encoding="utf-8").read() if os.path.exists(p) else None
        gate(f"{fn}: exists", t is not None)
        if t is None:
            continue
        gate(f"{fn}: 0 unreplaced placeholders", re.search(r"\{\{|\[\[(PT|VC|EJ|CA|OL)\]\]", t) is None)
        gate(f"{fn}: no NaN/None/inf tokens", not re.search(r"\b(nan|NaN|None|inf)\b", re.sub(r"\$[^$]*\$", "", t)))
    tex = open(os.path.join(HERE, "paper_v1_en.tex"), encoding="utf-8").read()
    gate("paper_v1_en.tex: pure ASCII", all(ord(c) < 128 for c in tex))
    md = open(os.path.join(HERE, "paper_v1_en.md"), encoding="utf-8").read()
    tags = ["PROVEN THEOREM", "VERIFIED CONSTRUCTION", "EXACT-JET NUMERICAL EVIDENCE", "CONDITIONAL ASSUMPTION", "OPEN LIMIT"]
    gate("claim-scope tags all present", all(t in md for t in tags))
    gate("Claim Scope section present", re.search(r"^#+ .*Claim Scope", md, re.M) is not None)
    rep = json.load(open(os.path.join(HERE, "build_report.json")))
    gate("PDF compiled", rep.get("pdf") or not pdf_required, rep.get("latex_status", ""))
    M = json.load(open(os.path.join(HERE, "v1_master_metrics.json")))
    zr = M["tables"]["zscores"]
    bad_z = [r["label"] + " / " + r["model"] for r in zr if r["status"] not in ("FIT",) and ((abs(r["z"]) > 5) != (r["status"] == "FALSIFIED") or (2 < abs(r["z"]) <= 5) != (r["status"] == "TENSION"))]
    gate("z-score status rule (|z|<=2 PASS, <=5 TENSION, >5 FALSIFIED)", not bad_z, "; ".join(bad_z[:3]))
    bibn = len(re.findall(r"\\bibitem\{", tex)); cited = {k for g in re.findall(r"\\cite\{([^}]*)\}", tex) for k in g.split(",")}
    bibk = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
    gate("bibliography: every \\cite has a \\bibitem and every \\bibitem is cited", bibn > 0 and cited == bibk, f"{bibn} entries")
    gate("no manual 'to be verified' notes left in the paper", "re-verified before submission" not in md and "Boruah" not in md)
    gate("v1_master_metrics.json: no NaN/inf", not nonfinite(M), str(nonfinite(M)[:3]))


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--from-cache", action="store_true")
    g.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    print(f"== reproduce_v1 ({'from-cache' if a.from_cache else 'smoke'}) ==")
    check_checksums()
    check_sources()
    run("verify_v1_provenance.py")
    if a.from_cache:
        run("make_paper_figures.py")
    run("build_paper_v1.py")
    have_tex = subprocess.run(["which", "pdflatex"], capture_output=True).returncode == 0
    check_outputs(pdf_required=have_tex)
    nf = [r for r in RESULTS if not r[1]]
    print(f"== {len(RESULTS) - len(nf)}/{len(RESULTS)} gates passed in {time.time() - t0:.0f}s: {'ALL PASS' if not nf else 'FAILED'} ==")
    sys.exit(1 if nf else 0)


if __name__ == "__main__":
    main()
