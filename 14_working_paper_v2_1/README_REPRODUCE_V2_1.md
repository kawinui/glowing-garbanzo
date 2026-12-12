# Working Paper v2.1 (Complete Unified Edition + M13 FP-2/FP-2b + M14 OH-8): reproducibility guide

Folder `14_working_paper_v2_1/` assembles Working Paper v2.1: the complete v2.0 edition, the full nonlinear audit of FP-2 and FP-2b
(M13, Phase 4B Mission 8), the unpolarized 1+1D BKL study of OH-8 (M14, Phase 4B Mission 9), the reconciliation of M12 with M13, and
the five presentation corrections of v2.0. It contains one Technical Working Paper (PDF, LaTeX, Markdown), nine figures, a complete
Thai edition and an automated audit.

**No number in the paper is typed by hand.** Every value is read from `v2_1_master_metrics.json`. `verify_v2_1_provenance.py` builds
that registry from four sources, and the heavy simulations are never re-run:

- the audited v2.0 registry;
- the M13 and M14 result files;
- the Module-0 reconciliation;
- a few derived ratios, each with its formula recorded.

**History folders are read-only.**

- `08_` to `11_` are not in this workspace. The v2.0 deliverables are read from the byte-exact snapshot
  `inputs/v2_0_snapshot/11_working_paper_v2/`; `SNAPSHOT_SOURCE.json` records its origin, sizes and sha256.
- `12_phase4b_fp2_audit/` and `13_phase4b_oh8_unpolarized_bkl/` are only read. Gates check them before and after every run.

## Requirements

- Python 3.10 or later, with `numpy`, `scipy`, `sympy`, `mpmath`, `matplotlib` and `pypdf`.
- `pdflatex` (TeX Live, with `placeins`, `longtable`, `hyperref`, `microtype` and `lmodern`).
- `pdftotext` (poppler).
- `git`, for the history gates.

The committed run used Python 3.13.18, numpy 2.5.3, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0, matplotlib 3.11.2, pypdf 6.17.0,
pdfTeX 1.40.25 (TeX Live 2023) and pdftotext 24.02.0. The toolchain is also recorded in `build/reproduce_report.json`.

## Commands

Run every command from this folder.

| Command | What it does |
|:---|:---|
| `python reproduce_v2_1.py --from-cache` | Full chain: 127 gates, about 20 s. Order: checksums; sources and history folders; Module 0; provenance audit; the nine figures; engine regression against v2.0; paper build (md, tex, Thai, two pdflatex passes); a second provenance pass that seals the checksums of the regenerated files; the output gates; a byte-for-byte comparison of every file with its state before the run. Exit code 0 only if every gate passes and no step or LaTeX printed a warning. Writes `build/reproduce_report.json`. |
| `python reproduce_v2_1.py --smoke` | Quick chain without TeX: 114 gates, about 3 s; the same steps without the figures and without pdflatex. The committed figures and PDF are reused and still checked (pages, placement, text, and that the PDF was compiled from the current `.tex`). Writes `build/reproduce_report_smoke.json` (not committed). |
| `python reconcile_m12_m13.py` | Module 0. Reconciles M12 with M13: $f_{\rm NL}^{\rm equil}$ of FP-1 and its engine seam, the 11 background quantities, the $\Lambda_{\rm sc}$ normalisation, and the 21 transferred outer-cycle quantities. Writes `results/reconcile_m12_m13.json` and `results/RECONCILE_M12_M13.md`. |
| `python verify_v2_1_provenance.py` | Module 1. Builds the registry (4337 metrics, each with its source), runs 206 cross-phase checks and 32 acceptance gates, and writes `v2_1_master_metrics.json`, `PROVENANCE_MANIFEST.md` and `SHA256SUMS.txt`. |
| `python make_paper_figures_v2_1.py [--only NAME]` | Module 2. Writes `fig1` to `fig9` as vector PDF and 300-dpi PNG. Every newly drawn canvas passes an overlap audit (no text on lines, legends or data points). Writes `build/figures_report.json`. |
| `python tools/regress_engine_v2_0.py` | Rebuilds the v2.0 paper with `paper_engine_v2_1.py` in v2.0 mode and requires `paper_v2_en.tex`, `paper_v2_en.md` and `paper_v2_complete_th.md` to be byte-identical to the delivered v2.0 files. |
| `python build_paper_v2_1.py [--no-pdf]` | Module 3. Fills the templates, converts Markdown to LaTeX, compiles twice with pdflatex and runs 174 build gates. Writes `build/build_report.json`; with `--no-pdf` it writes `build/build_report_no_pdf.json` and leaves the PDF untouched. |

After editing a template or a script, run `verify_v2_1_provenance.py`, `build_paper_v2_1.py` and `verify_v2_1_provenance.py` again,
in that order. This updates the hashed-file count printed in Appendix C and seals the new checksums. Then run
`reproduce_v2_1.py --from-cache`.

## What the gates check

1. **Sources and history.**
   - Every file in `SHA256SUMS.txt` matches the disk, before anything is rewritten.
   - The M13 and M14 result files load and carry their verdicts.
   - One v2.0 base registry: the snapshot `v2_master_metrics.json` is byte-identical to the copies used by M13 and M14.
   - The snapshot matches `SNAPSHOT_SOURCE.json`.
   - All scripts compile.
   - `08_` to `11_` are absent, as recorded.
   - `12_`, `13_` and `inputs/` have no change and no new file, before and after the run.
   - No commit after the final M14 commit touches `12_` or `13_`.
2. **Chain.** Each step must exit with code 0, print its success line and write no warning on stderr; Python warnings are switched
   on with `PYTHONWARNINGS=default`. The engine regression must be byte-identical.
3. **Outputs.**
   - Nine figures with their overlap audit and recorded sha256.
   - No unresolved placeholder, NaN, None, inf or truncation; pure-ASCII LaTeX.
   - The five evidence classes are used.
   - Eleven sections plus Appendices A to C.
   - Citation bijection with 41 references, including the five new ones.
4. **The five v2.0 defects.**
   1. §6.3 reads "a factor 1.973 below the M11 value (0.507 of M11)" in the tex, the md and the PDF, recomputed from the registry.
   2. Figures:
      - every float is `[htbp]` with `height=0.78\textheight,keepaspectratio`;
      - float fractions 0.9 / 0.8 / 0.07 / 0.75;
      - `\FloatBarrier` before the appendices and before the References;
      - figure numbers follow the order of appearance and are cited by `\ref`;
      - every figure page precedes the References page, in the `.aux` and in the PDF; the PDF pages are read from the included
        figure files, and each figure page prints its own caption number.
   3. No `*word*` outside math and code, in the LaTeX or in the PDF text.
   4. Every tolerance and maximal relative difference of the 206 consistency rows has 2 significant figures (exact checks print 0).
      The printed `mrd <= tol` holds row by row, parsed from the tex and md tables, and the printed values agree with the registry.
   5. Artefacts:
      - the M11 verdict appears at full length;
      - identifiers are typeset as code, and no escaped underscore appears outside code;
      - no raw `{}`, tuple, list or dict in a table cell;
      - criteria tables print readable labels;
      - no space before `~\cite`;
      - the abstract prints `($-2.5\sigma$ for SPHEREx)` and the LaTeX contains no `$$`;
      - the RAW lint of the engine is clean, and no raw ASCII math remains.
5. **LaTeX and PDF.**
   - No undefined reference and no rerun request.
   - 0 overfull boxes wider than 10 pt, and 0 LaTeX, package, class or pdfTeX warnings.
   - The page count is the same in the PDF, the log and the build report.
   - The PDF dates equal the release date.
   - The PDF was compiled from the current `.tex`.
6. **Content.**
   - The registry is finite; every gate and every cross-check passed.
   - The z-rule holds on every z row.
   - The reconciliation numbers are present in the registry and in all three editions: M12 −1.4667 against M13 +3.1901, $|z|$ 0.522 and 0.621 (both PASS), a difference of 0.099σ, background agreement 11/11 recomputed from the stored pairs, and the engine difference classed [OPEN LIMIT] with leading hypothesis H4.
   - The limitations are kept: seven for FP-1 and six for FP-2.
   - The M13 and M14 verdicts, the OH-8 status and the M14 scorecard (10/19) are kept.
   - The registry tables are printed in full.
   - The Thai edition covers every section.
7. **Byte identity.**
   - No bytecode is written and no LaTeX auxiliary file is left behind.
   - No file of the deliverable is added or removed.
   - Every file of this folder is byte-identical after the run, the figures, the PDF, the registry and the checksums included.

## Byte-for-byte reproducibility

- **PDF.** pdflatex runs with `SOURCE_DATE_EPOCH` set to the v2.1 release date, 2026-12-12 00:00 UTC (`RELEASE_DATE` in `build_paper_v2_1.py`), and with `FORCE_SOURCE_DATE=1`. As a result `/CreationDate`, `/ModDate` and the trailer `/ID` do not depend on when the build runs.
- **Figures.** matplotlib writes no creation date, and the composites of Figures 4 and 5 are assembled by pypdf with fixed metadata.
- **Registry.** The registry records the platform as system, machine and libc, without the kernel version.
- **Toolchain.** The comparison is strict when the toolchain equals the one recorded in `build/reproduce_report.json`. On another toolchain, the figures and the PDF may be re-rendered with different bytes. The gate then requires only the paper texts and the reconciliation to be byte-identical, and the next run on that toolchain is strict again.
- **Transient files.** The pdflatex log and `.aux` copies in `build/`, the quick-mode reports, bytecode and overlap-audit diagnostics are listed in `.gitignore`. They are never committed.

## Files

| File | Role |
|:---|:---|
| `reconcile_m12_m13.py`, `results/` | Module 0 and its JSON and Markdown results. |
| `verify_v2_1_provenance.py` | Module 1. Takes v2.0 values from the snapshot registry, M13 and M14 values from their result files (source aliases `M13:` and `M14:`), the reconciliation (`M0:`), and derived values with their formula. |
| `v2_1_master_metrics.json` | Flat registry (`key -> value`) with the source of every value, tables, cross-checks, gates, notes, environment and checksums. |
| `PROVENANCE_MANIFEST.md`, `SHA256SUMS.txt` | Human-readable audit, and the SHA-256 of every source, template, figure and output (84 files). |
| `make_paper_figures_v2_1.py`, `figures/` | Module 2 and the nine figures. |
| `paper_engine_v2_1.py` | Markdown-to-LaTeX engine. It executes the v2.0 layer from the sha256-checked snapshot, re-implements the v1.0.1 layer (whose source, `09_`, is absent), and adds the v2.1 corrections and a glyph-based column-width model. |
| `tools/regress_engine_v2_0.py`, `build/engine_regression/` | Regression of the engine against the delivered v2.0 outputs. |
| `tools/extract_v2_0_bundle.py`, `inputs/v2_0_snapshot/` | Byte-exact extraction of the v2.0 deliverables, read only. |
| `build_paper_v2_1.py` | Module 3, with 174 build gates. |
| `templates/paper_v2_1_en.md.tmpl` | The one English source text. `paper_v2_1_en.tex.tmpl` is generated from it. |
| `templates/paper_v2_1_complete_th.md.tmpl` | Complete Thai edition, 15 sections plus Appendices A to C. |
| `paper_v2_1_en.pdf`, `.tex`, `.md`; `paper_v2_1_complete_th.md` | Generated outputs: 53 pages; Figures 1 to 9 on pages 6 to 27; the References from page 51. |
| `reproduce_v2_1.py`, `build/reproduce_report.json` | Module 4 and its report, which holds every gate and its detail and no timings. |
| `CHANGELOG_V2_1.md` | Changes from v2.0 to v2.1. |

## Template syntax

**Placeholders.**

- `{{key}}` fills 4 significant digits.
- Format specs: `|eN` scientific, `|fN` fixed, `|gN` general, `|int` integer, `|pct1` percent, `|s` string.
- `{{TABLE:name}}` inserts a generated table.
- `{{FIG:file_name}}` cites a figure by its file name. It resolves to the figure's number in order of appearance in the Markdown
  and the Thai edition, and to `Figure~\ref{fig:file_name}` in the LaTeX.

**Evidence tags.** `[[PT]] [[VC]] [[EJ]] [[CA]] [[OL]]` expand to [PROVEN THEOREM], [VERIFIED CONSTRUCTION],
[EXACT-JET NUMERICAL EVIDENCE], [CONDITIONAL ASSUMPTION] and [OPEN LIMIT].

**Build aborts.** Each of the following stops the build:

- a missing key or a leftover `{{`;
- a NaN, None or inf token;
- a raw ASCII symbol in the LaTeX;
- a `*word*` outside math;
- a truncation;
- a hard-coded figure number;
- an uncited or unresolved reference;
- an overfull box wider than 10 pt.

## Where each part comes from

| Paper part | Registry keys | Source |
|:---|:---|:---|
| Sec. 1 to 5 (roots, trunk, M6 to M11) | `nb.*`, `p3.*`, `p2d1.*`, `m6.*` to `m11.*`, `obs.*` | v2.0 registry (snapshot) |
| Sec. 6 (FP-1, FP-2, FP-2b, reconciliation) | `m12.*`, `m13.*`, `rec.*`, `d.*` | v2.0 registry, `M13_results.json`, `results/reconcile_m12_m13.json` |
| Sec. 7 (OH-8, unpolarized BKL) | `m14.*`, `d.m14.*`, `d.oh8.*` | `M14_results.json` |
| Sec. 8 (cycles, plug-in, BGV) | `m12.*` | v2.0 registry |
| Sec. 9 (2026 confrontation) | `z2.*`, `d.zall.*`; tables `head6`, `zscores`, `scorecard_m12`, `scorecard_m13`, `phase3` | all of the above |
| Sec. 10, App. B, App. C | tables `oh_ledger`, `errata`, `fixlog`, `crosschecks`, `gates_prov`, `convergence`, `convergence_m13`, `m14conv` | `verify_v2_1_provenance.py` |

## Figure numbering

Figures are numbered in order of appearance; the files keep their names.

| Printed | File | Section | PDF page |
|:---|:---|:---|:---:|
| Figure 1 | `fig1_roots_trunk_phase3` | 2 | 6 |
| Figure 2 | `fig2_lqc_gw_and_backreaction` | 3 | 7 |
| Figure 3 | `fig3_dhost_quartic_and_matter` | 4 | 8 |
| Figure 4 | `fig4_cuscuton_to_fp1_escape` | 6 | 13 |
| Figure 5 | `fig5_strong_coupling_scales_1loop` | 6 | 14 |
| Figure 6 | `fig8_fp2_heavy_mediator_audit` | 6 | 19 |
| Figure 7 | `fig9_oh8_unpolarized_bkl_and_bounce` | 7 | 23 |
| Figure 8 | `fig6_fp1_cyclic_hessian_bgv` | 8 | 24 |
| Figure 9 | `fig7_grand_scorecard_2026` | 9 | 27 |

The References begin on page 51 of 53.
