# Working Paper v1.0.1: reproducibility guide

Folder `09_working_paper_v1/` assembles the Phase 3B results (missions M6-M11) into one Technical Working Paper,
six figures and an automated audit. **No number in the paper is typed by hand.** Every value is read from
`v1_master_metrics.json`, which `verify_v1_provenance.py` builds from
`08_phase3b_deep_dives/results/M{6..11}_results.json` and `OBSERVATIONAL_BENCHMARKS_2026.md`.
The heavy M6-M11 simulations are not re-run.

## Requirements

Python 3.10+, `numpy`, `scipy`, `mpmath`, `sympy`, `matplotlib`. For the PDF: `pdflatex` (TeX Live). Without it the build
still writes `.tex`, `.md` and the Thai summary and reports `latex_status` accordingly.

## Commands

Run from this folder.

| Command | What it does |
|:---|:---|
| `python reproduce_v1.py --from-cache` | Full chain: checksum check of the sources, provenance audit, six figures, paper build (tex/pdf/md/th), lint gates. Exit 0 only if every gate passes. |
| `python reproduce_v1.py --smoke` | Quick check: checksums, results JSON load, source scripts compile, provenance and paper rebuild. Figures are reused. |
| `python verify_v1_provenance.py` | Module 1 only: registry, 24 cross-mission checks, M11 gates; writes the three provenance files below. |
| `python make_paper_figures.py [--only fig3,fig6]` | Module 2 only: regenerates figures (`--only` takes a comma-separated list of `fig1`..`fig6`). |
| `python build_paper_v1.py` | Module 3 only: fills templates, converts md to LaTeX, compiles twice with pdflatex. |

## Files

| File | Role |
|:---|:---|
| `verify_v1_provenance.py` | Module 1. Loads results, parses the benchmark table, runs the cross-mission audit, asserts the M11 gates. |
| `v1_master_metrics.json` | Single flat registry (`key -> value`) plus source map, tables, auditor notes, environment. |
| `PROVENANCE_MANIFEST.md`, `SHA256SUMS.txt` | Human-readable audit report; SHA-256 of the code and JSON in `08_phase3b_deep_dives/` and of the handoff report. |
| `make_paper_figures.py`, `figures/` | Module 2. `fig1..fig6` as vector PDF and 300 dpi PNG. |
| `build_paper_v1.py` | Module 3. Template engine, table builders, md-to-LaTeX converter, gates. |
| `templates/paper_v1_en.md.tmpl` | The one English source text. `paper_v1_en.tex.tmpl` is generated from it. |
| `templates/paper_v1_summary_th.md.tmpl` | Thai technical summary and OH-1..OH-11 status table. |
| `paper_v1_en.tex/.pdf/.md`, `paper_v1_summary_th.md`, `build_report.json` | Generated outputs. |
| `reproduce_v1.py` | Module 4: the gates described above. |

## Template syntax

`{{key}}` fills 4 significant digits; `{{key|e3}}` scientific; `|f3` fixed; `|g3` general; `|int`; `|pct1` percent; `|s` raw string.
`{{TABLE:name}}` inserts an auto-built table. Claim tags `[[PT]] [[VC]] [[EJ]] [[CA]] [[OL]]` expand to
[PROVEN THEOREM], [VERIFIED CONSTRUCTION], [EXACT-JET NUMERICAL EVIDENCE], [CONDITIONAL ASSUMPTION], [OPEN LIMIT].
Inside `$...$` a filled value drops its own `$`. A missing key, a leftover `{{`, or a NaN/None/inf token aborts the build.

## Where each result comes from

| Paper part | Registry keys (prefix) | Source JSON | Producing code |
|:---|:---|:---|:---|
| Sec. 1 Introduction, benchmarks | `obs.*` | `OBSERVATIONAL_BENCHMARKS_2026.md` | `parse_bench()` in `verify_v1_provenance.py` |
| Sec. 2.1 Macroscopic Janus (M6) | `m6.*` | `M6_results.json` | `M6_OH7_macroscopic_janus_bianchiIX.py` |
| Sec. 2.2-2.3, Fig. 1 (M7) | `m7.*` | `M7_results.json` | `M7_OH9_nonlinear_gw_bounce_backreaction.py` |
| Sec. 3, Fig. 2 (M8, M9) | `m8.*`, `m9.*` | `M8_results.json`, `M9_results.json` | `M8_OH10_...py`, `M9_OH10_OH7_...py` |
| Sec. 4, Fig. 3 (M10, M11 screening) | `m10.*`, `m11.B1.*`, `m11.cross.*` | `M10_results.json`, `M11_results.json` | `M10_OH10_...py`, `M11_b2_gf_reductions.py` |
| Sec. 5, Figs. 3-5 (B1+K) | `m11.*` | `M11_results.json` | `M11_OH10_subluminal_cuscuton_escape_audit.py` |
| Sec. 6, Fig. 5 (cycles, BGV) | `m9.*`, `m11.plugin.*`, `m11.sc.*` | `M9_results.json`, `M11_results.json` | same, plus `fig5()` in `make_paper_figures.py` |
| Sec. 7, Fig. 6, tables `head2head`, `scorecard`, `zscores` | `z.*`, `m11.score.*` | `M11_results.json` | `build_tables()` in `build_paper_v1.py` |
| Sec. 8 Claim Scope | structural; tags asserted by `build_paper_v1.py` | n/a | `main()` in `build_paper_v1.py` |
| App. B tables `criteria`, `crosschecks`, `convergence`, `crossscan`, `lambda_window` | `audit.*`, `m11.*` | all | `verify_v1_provenance.py` (`check()`), `build_tables()` |

Exact line numbers drift as the scripts evolve; search for the table name (`T["scorecard"]`) or figure function (`def fig3`).

## Gates (all must pass)

Checksums of the sources match `SHA256SUMS.txt`; M6-M11 JSON load; 24 cross-mission checks (I_3, Omega_GW h^2, dN_cyc, f_NL^local,
lambda_past, n_s, signature and units); M11 criteria 12/12 with 0 PATHOLOGY and 0 TENSION; six figures (pdf + png, > 20 kB, no warnings);
0 unreplaced placeholders; no NaN/None/inf; `.tex` is pure ASCII with balanced math, braces and environments; all five claim tags and a
Claim Scope section are present; PDF compiled when `pdflatex` exists.

## Claim scope

Read Section 8 of the paper before citing a result. The reconstruction origin of the functions of B1+K, c_pi = infinity, the
cold bounce with delayed reheating, and the BGV past-incompleteness of Regime B are conditional assumptions. The 3D lattice
continuum limit (OH-6) and unpolarized 3+1D BKL (OH-8) are not done. The B2 result with `f_X != 0` is exact-jet numerical evidence, not a theorem.
