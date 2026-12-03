# Working Paper v2.0 (Complete Unified Edition): reproducibility guide

Folder `11_working_paper_v2/` assembles the whole programme (Steps 1-6, Phase 2, Phase 3 OH-1..OH-11, Phase 3B missions M6-M11 and
the Phase 4 mission M12: FP-1 and FP-2) into one Technical Working Paper, seven figures, a complete Thai edition and an automated audit.
**No number in the paper is typed by hand.** Every value is read from `v2_master_metrics.json`, built by `verify_v2_provenance.py` from the
stored results of every phase. The heavy simulations (M6-M12, lattice, PDE runs) are never re-run.
`09_working_paper_v1/` (v1.0.1) is kept unchanged as the previous edition and is only imported read-only.

## Requirements

Python 3.10+ with `numpy`, `scipy`, `mpmath`, `sympy`, `matplotlib`, `nbformat`/`nbclient` (for the notebook audit), and `pdflatex`
(TeX Live; the v2.0 build requires it).

## Commands

Run from this folder.

| Command | What it does |
|:---|:---|
| `python reproduce_v2.py --from-cache` | Full chain: checksums of all sources, source checks (results JSON load, scripts compile, `09_` untouched), fresh notebook audit of Steps 1-6 and Phase 2 (`run_all_notebooks_audit.py --fast`, about one minute), provenance audit comparing every fresh notebook value with the stored log, the seven figures with their overlap audit, the paper build (md, tex, Thai) and two pdflatex passes, then the output gates. Exit code 0 only if every gate passes and no step wrote a warning. |
| `python reproduce_v2.py --smoke` | Quick check: checksums, sources, provenance audit on the stored notebook log, paper build. Figures are reused. |
| `python verify_v2_provenance.py [--nblog PATH]` | Module 1: registry, cross-phase consistency checks, provenance gates, z-score table; writes `v2_master_metrics.json`, `PROVENANCE_MANIFEST.md`, `SHA256SUMS.txt`. |
| `python make_paper_figures_v2.py` | Module 2: `fig1`..`fig7` as vector PDF and PNG; every rendered canvas passes an overlap audit (no text on lines, legends or data points); writes `build/figures_report.json`. |
| `python build_paper_v2.py` | Module 3: fills the templates, converts Markdown to LaTeX with the v1 engine plus the v2 typesetter, compiles twice with pdflatex, runs the build gates; writes `build/build_report.json`. |

## Files

| File | Role |
|:---|:---|
| `verify_v2_provenance.py` | Module 1. Steps 1-6 and Phase 2 from the notebook audit log; Phase 3 from `07_*/results` if present, otherwise from `00_handoff_and_reports/PHASE3_FRONTIER_REPORT.md` (a missing `07_` folder is not an error); P2-D1 from the M6 report; M6-M11 via the frozen v1 auditor (outputs in `build/v1_carry/`); M12 from `10_phase4_first_principles/results/M12_results.json`; benchmarks from `OBSERVATIONAL_BENCHMARKS_2026.md`. |
| `sources/notebooks_audit_fast.log` | Stored notebook-audit log (after the P2-D1 fix); `--from-cache` regenerates it into `build/notebooks_audit_fresh.log` and compares value by value. |
| `v2_master_metrics.json` | Flat registry (`key -> value`) with the source path of every value, tables, gates, notes, environment and checksums. |
| `PROVENANCE_MANIFEST.md`, `SHA256SUMS.txt` | Human-readable audit; SHA-256 of every source (notebooks, mission scripts, results, reports, templates, v1 engine). |
| `make_paper_figures_v2.py`, `figures/` | Module 2 and its seven figures. |
| `build_paper_v2.py` | Module 3. Imports `09_working_paper_v1/build_paper_v1.py` read-only and extends it: symbol typesetter for tables, pipe-safe tables, width model without overfull boxes, lint gates. |
| `templates/paper_v2_en.md.tmpl` | The one English source text; `paper_v2_en.tex.tmpl` is generated from it. |
| `templates/paper_v2_complete_th.md.tmpl` | Complete Thai edition (soil, roots, trunk, branches, fruit; OH table; five-way table; revision ledger; claim scope; Phase 4B). |
| `paper_v2_en.pdf/.tex/.md`, `paper_v2_complete_th.md` | Generated outputs. |
| `reproduce_v2.py` | Module 4: the gates described above. |
| `CHANGELOG_V2.md` | Changes from v1.0.1 to v2.0. |

## Template syntax

`{{key}}` fills 4 significant digits; `{{key|e3}}` scientific; `|f3` fixed; `|g3` general; `|int`; `|pct1` percent; `|s` raw string.
`{{TABLE:name}}` inserts a generated table (`oh_ledger`, `errata`, `head5`, `head_m12`, `scorecard_m12`, `zscores`, `criteria`, `edges`,
`scales`, `convergence`, `crosschecks`, `gates_prov`, `phase3`, `lattice`, `p2d1`). Evidence tags `[[PT]] [[VC]] [[EJ]] [[CA]] [[OL]]` expand to
[PROVEN THEOREM], [VERIFIED CONSTRUCTION], [EXACT-JET NUMERICAL EVIDENCE], [CONDITIONAL ASSUMPTION], [OPEN LIMIT].
Derived ratios (`d.*`) are computed in `build_paper_v2.py` from registry values only. A missing key, a leftover `{{`, a NaN/None/inf token,
a raw ASCII symbol in the LaTeX (`mu2`, `phi_c`, `<=`, `1e+15`, ...), a truncation (`...`), an unbalanced environment, an uncited or
unresolved reference, or an overfull box wider than 10 pt aborts the build.

## Where each part comes from

| Paper part | Registry keys | Source |
|:---|:---|:---|
| Sec. 1, App. A conventions | `conv.*`, `obs.*` | `OBSERVATIONAL_BENCHMARKS_2026.md` |
| Sec. 2.1 (Steps 3.3-3.9, OH-1, OH-2) | `nb.s33.*`, `nb.s36.*`, `nb.s37A.*`, `nb.s39.*`, `nb.oh1.*`, `nb.oh2.*` | notebook audit log |
| Sec. 2.2 (OH-3, OH-4/5) | `p3.oh3.*`, `p3.oh45.*` | Phase 3 report |
| Sec. 2.3 (Step 4, OH-6) | `nb.s4.*`, `p3.oh6.*` | notebook log, Phase 3 report |
| Sec. 2.4 (Steps 5-6, OH-8, OH-9, OH-11, P2-D1) | `nb.s5A.*`, `nb.s5B.*`, `nb.s6.*`, `nb.oh8.*`, `p2d1.*`, `p3.oh8.*`, `p3.oh9.*`, `p3.oh11.*` | notebook log, M6 report, Phase 3 report |
| Sec. 3 (M6, M7) | `m6.*`, `m7.*` | `M6_results.json`, `M7_results.json` |
| Sec. 4 (M8, M9) | `m8.*`, `m9.*` | `M8_results.json`, `M9_results.json` |
| Sec. 5 (M10, M11, erratum) | `m10.*`, `m11.*`, `m12.p0.*` | `M10_results.json`, `M11_results.json`, `M12_results.json` |
| Sec. 6-7 (FP-1, FP-2, cycles, BGV) | `m12.*` | `M12_results.json` |
| Sec. 8 (confrontation) | `z2.*`, `m12.score.*`, tables `head5`, `zscores`, `scorecard_m12`, `phase3` | all of the above |
| Sec. 9, App. B, App. C | tables `oh_ledger`, `errata`, `crosschecks`, `gates_prov`, `convergence`; `audit.*` | `verify_v2_provenance.py` |
