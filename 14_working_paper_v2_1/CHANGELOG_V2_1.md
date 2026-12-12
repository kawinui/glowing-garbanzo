# Changelog: Working Paper v2.0 → v2.1 (Complete Unified Edition + M13 FP-2/FP-2b + M14 OH-8)

v2.0 (folder `11_working_paper_v2/`) is not in this workspace. It survives as the byte-exact, read-only snapshot
`inputs/v2_0_snapshot/11_working_paper_v2/`, and none of its files is edited.

Nothing in `08_`, `09_working_paper_v1/`, `10_`, `11_working_paper_v2/`, `12_phase4b_fp2_audit/` or
`13_phase4b_oh8_unpolarized_bkl/` was changed. The reproduction chain gates this before and after every run.

## Scope

- **Added M13 (Phase 4B, Mission 8): the full nonlinear audit of FP-2.**
  - Covers FP-2 and its variant FP-2b: the 22 M13 specification criteria, the twin comparison FP-1 / FP-2 / FP-2b on one set of definitions, the heavy-mediator table, the fine-tuning windows, the M13 grand scorecard (73 rows) and 12 new $z$ rows.
  - In total 60 $z$ rows are confronted with the 2026 benchmarks.
  - The quadratic-order caveat of v2.0 is superseded: the verdict is FP-2 FULL NONLINEAR VERIFIED.
- **Added M14 (Phase 4B, Mission 9): unpolarized 1+1D BKL spikes and bounce-entry survivability (new Section 7).**
  - Content: benchmarks 1A to 1C, the unpolarized phase diagram (U1, U2, U3), convergence and its limits, and the bounce-entry map of FP-1 and FP-2.
  - The M14 scorecard is 10/19, verdict UNPOLARIZED SPIKE OBSTRUCTION / REDUCED BASIN.
  - The OH-8 status changes from "1+1D polarized CLOSED; 3+1D unpolarized open" to "1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL (SP obstruction above Omega_sigma ~ 0.961; 3+1D unpolarized open)".
  - All M14 results are kept: the GS thresholds, the pixel map, the critical bounce anisotropy, the convergence orders and the full scorecard.
- **Added the reconciliation of M12 and M13 (Section 6.6; Module 0, `reconcile_m12_m13.py`).**
  - The 11 background and quadratic-action quantities agree (11/11).
  - The equilateral non-Gaussianity of FP-1 is $f_{\rm NL}^{\rm equil}=-1.4667$ in M12 and $+3.1901$ in M13. Both PASS against Planck, with $|z|$ 0.522 and 0.621; the difference is 4.657, or 0.099σ.
  - The M12 engine is not in the workspace, so the cause is an [OPEN LIMIT]. The leading hypothesis is H4, initial-state regularisation.
  - The $\Lambda_{\rm sc}$ normalisation seam (transfer factors 4.438 and 2.300 for FP-1) and the 21 transferred outer-cycle quantities are stated as conditional assumptions.
- **New structure.**
  - Eleven sections plus Appendices A, B and C; v2.0 had ten.
  - A six-way comparison table, now with FP-2.
  - Limitations: seven for FP-1 and six for FP-2, each with its evidence class.
  - Errata ledger extended with the v2.1 entries; a fix log of the cell-level corrections; the M13 and M14 convergence tables in Appendix C.
- **Complete Thai edition extended** (`paper_v2_1_complete_th.md`): 15 sections plus Appendices A to C. It covers M13, M14, the reconciliation, the fix-1 wording, the OH-8 status and the figure numbers of the English edition.

## The five presentation defects of v2.0, corrected and gated

1. **Section 6.3** stated the FP-1 window as "a factor 1.973 of the M11 value". It now reads "a factor 1.973 below the M11 value (0.507 of M11)". Both numbers are generated from `m12.ratio_EBwindow_M11` and its inverse.
2. **Figures 4 to 7 were printed after the References.**
   - Every figure is now an ordinary `[htbp]` float with `height=0.78\textheight,keepaspectratio`.
   - The float fractions are 0.9 / 0.8 / 0.07 / 0.75, and `placeins` adds a `\FloatBarrier` before the appendices and before the References.
   - Figures are numbered in order of appearance. The text cites them by file name (`{{FIG:name}}`), resolved to the number in the Markdown and to `\ref` in the LaTeX.
   - The pages are checked in the `.tex`, in the `.aux` and in the PDF. In the PDF the check reads the pages that draw each figure file and the page of the References heading.
3. **Emphasis written as `*italics*` was printed literally.** It is now `\textit{}` outside math and code. The quoted example in Appendix B keeps its asterisks inside code: v2.1 fixed an engine case where code inside a table cell was italicised.
4. **Tolerances were printed with one significant figure**, so a difference could look larger than its rounded tolerance. Tolerances and maximal relative differences now carry two significant figures, and exact-equality checks print 0. `mrd <= tol` is parsed back row by row from the tex and md tables.
5. **Table artefacts were removed:**
   - the M11 (B1+K) verdict cut at 120 characters, now restored from `m11.headline` (227 characters);
   - identifiers such as `pass_all`, `centres_hp` and `verify_v2_1_provenance.py` typeset as subscripted math, now code;
   - empty dicts and Python tuples in gate details;
   - raw criterion keys, now readable labels;
   - a space before `~\cite`;
   - a doubled math delimiter in the abstract, which now prints `($-2.5\sigma$ for SPHEREx)`.

## Build engine (`paper_engine_v2_1.py`)

- **Provenance.** v2.0 imported the v1.0.1 engine `09_working_paper_v1/build_paper_v1.py`, which is not in this workspace. The v2.1 engine:
  - executes the v2.0 layer from the snapshot unchanged, after checking its sha256;
  - re-implements the v1.0.1 layer from the conventions visible in the v2.0 outputs;
  - is validated by `tools/regress_engine_v2_0.py`: in v2.0 mode it rebuilds `paper_v2_en.tex`, `paper_v2_en.md` and `paper_v2_complete_th.md` byte-identically to the delivered v2.0 files.
- **Column widths.** v2.1 replaces the width model, which measured LaTeX source length, with a measure of printed glyphs:
  - formatting commands count 0 glyphs, symbols 1 and capitals 1.62;
  - words break only at spaces, slashes and top-level relations.
  The PDF has no overfull box wider than 10 pt; the largest is 4.1 pt, in the eight-column M13 scorecard.
- **Cell rules.** A sign in front of a number is a math minus, and `+-` pairs become `\pm`. Touching inline formulas are merged, and math in section titles gets a PDF-safe bookmark string.

## Figures

- Figures 1, 2, 3 and 8 (files `fig1`, `fig2`, `fig3`, `fig6`) are the v2.0 vector figures, unchanged.
- Figures 4 and 5 are composites: the v2.0 figure on top, unchanged, and a v2.1 panel row below.
- Figures 6, 7 and 9 (files `fig8`, `fig9`, `fig7`) are newly drawn for v2.1. Each passes an overlap audit of every text and legend box.
- File names are unchanged, so `fig8`/`fig9` print as Figures 6 and 7, and `fig6`/`fig7` as Figures 8 and 9.
- Page map of the 53-page PDF:

  | Figure | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | References |
  |:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
  | Page | 6 | 7 | 8 | 13 | 14 | 19 | 23 | 24 | 27 | 51 |

## Bibliography

Five references were added, all for M14. Each was checked on 2026-12-12 against Crossref (DOI: authors, title, journal, volume,
page, year) and the arXiv API (identifier, title, journal reference). No page or arXiv number is guessed.

| Key | Reference | Check |
|:---|:---|:---|
| `bergermoncrief93` | B. K. Berger and V. Moncrief, Phys. Rev. D 48, 4676 (1993), arXiv:gr-qc/9307032 | Crossref and arXiv agree |
| `garfinkle04` | D. Garfinkle, Phys. Rev. Lett. 93, 161101 (2004), arXiv:gr-qc/0312117 | Crossref and arXiv agree |
| `lim08` | W. C. Lim, Class. Quantum Grav. 25, 045014 (2008), arXiv:0710.0628 | Crossref and arXiv agree |
| `ericksonetal04` | J. K. Erickson, D. H. Wesley, P. J. Steinhardt and N. Turok, Phys. Rev. D 69, 063514 (2004), arXiv:hep-th/0312009 | Crossref and arXiv agree; the title now follows the journal version ($w\gtrsim1$; the preprint title has $w\ge1$) |
| `garfinkleetal08` | D. Garfinkle, W. C. Lim, F. Pretorius and P. J. Steinhardt, Phys. Rev. D 78, 083537 (2008), arXiv:0808.0542 | Crossref and arXiv agree |

Every entry is cited and every citation resolves; a gate enforces this over all 41 references.

## Provenance and reproducibility

- **Registry.** `verify_v2_1_provenance.py` writes `v2_1_master_metrics.json`: 4337 metrics, each with its source (v2.0 1120, M13 1391, M14 1701, reconcile 85, derived 40). It also runs 206 cross-phase checks (67 inherited from v2.0 and recomputed, 139 new) and 32 acceptance gates. `SHA256SUMS.txt` now also covers the figures, the documentation and the outputs (84 files).
- **Reproduction.** `reproduce_v2_1.py` offers two modes, `--from-cache` and `--smoke` (see `README_REPRODUCE_V2_1.md`). On the recorded toolchain it reproduces every file of this folder byte for byte, the PDF included, because pdflatex runs with a fixed `SOURCE_DATE_EPOCH`. A final provenance pass seals the checksums of the regenerated files.
- **Transient files.** Transient outputs are listed in `.gitignore`. Overlap-audit diagnostics left over from development runs were removed from `build/`; they are written only when a figure audit fails.
