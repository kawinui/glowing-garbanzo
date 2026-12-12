#!/usr/bin/env python3
"""Concatenate the M15 deliverables into ONE markdown file (report, tables, log, scripts, JSON), each under a
"FILE n/N" heading; non-markdown files are wrapped in ~~~~~ fences.  Usage:
    python3 tools/make_bundle.py <out.md>
"""
import glob
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ORDER = (["REPORT_M15_OH6_LATTICE_CONTINUUM.md", "results/M15_tables.md", "results/M15_log.txt",
          "M15_OH6_lattice_continuum.py", "M15_report_tables.py", "M15_report_template.md",
          "m15_part1.py", "m15_part2.py", "m15_part3.py", "m15_part45.py", "m15_analysis.py", "m15_stats.py",
          "m15_dr.py", "m15_lattice_map.py", "m15_kernel.py", "m15_mc.py", "src/su2u1_higgs_3d.c"]
         + sorted(os.path.relpath(p, HERE) for p in glob.glob(os.path.join(HERE, "tools", "*.py")))
         + [".gitignore", "results/M15_results.json", "results/preregistration_M15.json"]
         + sorted(os.path.relpath(p, HERE) for p in glob.glob(os.path.join(HERE, "results", "partials", "*.json")))
         + sorted(os.path.relpath(p, HERE) for p in glob.glob(os.path.join(HERE, "inputs", "*.json"))))
LANG = {".py": "python", ".c": "c", ".json": "json", ".txt": "text", "": "text"}


def main(out):
    files = [f for f in ORDER if os.path.isfile(os.path.join(HERE, f))]
    parts = ["# M15 deliverables bundle (15_phase4b_oh6_lattice_continuum/)\n",
             "| # | file | bytes | sha256 |", "|---|---|---|---|"]
    for i, f in enumerate(files, 1):
        b = open(os.path.join(HERE, f), "rb").read()
        parts.append("| %d | `%s` | %d | `%s` |" % (i, f, len(b), hashlib.sha256(b).hexdigest()))
    parts.append("")
    for i, f in enumerate(files, 1):
        txt = open(os.path.join(HERE, f), encoding="utf-8").read()
        parts.append("\n---\n\n## FILE %d/%d: `%s`\n" % (i, len(files), f))
        if f.endswith(".md"):
            parts.append(txt)
        else:
            parts.append("~~~~~" + LANG.get(os.path.splitext(f)[1], "text"))
            parts.append(txt.rstrip("\n"))
            parts.append("~~~~~")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(parts) + "\n")
    print("bundle: %s (%d files, %d bytes)" % (out, len(files), os.path.getsize(out)))


if __name__ == "__main__":
    main(sys.argv[1])
