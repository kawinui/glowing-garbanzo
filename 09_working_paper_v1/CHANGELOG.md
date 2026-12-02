# Changelog

## v1.0.1 (typesetting and consistency fixes after page-by-page review)

- Section 7.3 and Fig. 6(a): PPN/WEP rows now say "predict 0 (GR value)" and quote the computed z-scores from the registry (`z.ppn_gamma`, `z.ppn_beta`, `z.wep_eta`) instead of "z = 0".
- z-score status rule is now |z| <= 2 PASS, 2 < |z| <= 5 TENSION, |z| > 5 FALSIFIED (the LQC N_eff rows at z = +72 and +95 are FALSIFIED). Enforced by a gate in `reproduce_v1.py`.
- Title block: author line breaks instead of running off the page; version string updated.
- Tables: cells are converted to LaTeX math (subscripts, Greek letters, scientific notation, relations); no truncation with "..."; column widths computed from the content; long tokens such as Cassini/LLR/MICROSCOPE break at "/".
- Figures: overlaps removed in Fig. 1(a,b), Fig. 4(b), Fig. 6(a), Fig. 3(b-i); Fig. 3 caption now says "fail (orange)"; the hand-typed exponent in Fig. 6(a) now comes from the registry.
- References: a real `thebibliography` with numbered in-text citations; the unverifiable "Boruah et al." entry and the "to be verified" note were removed; NANOGrav and Tristram et al. entries are cited by journal reference only. Gates check that every citation has an entry and every entry is cited.
- `reproduce_v1.py` now has 24 gates.
