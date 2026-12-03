# Changelog: Working Paper v1.0.1 → v2.0 (Complete Unified Edition)

v1.0.1 (folder `09_working_paper_v1/`) is kept unchanged as the previous edition.

## Scope

- **Added the roots and trunk:** Steps 1-6 and Phase 2 (notebook audit re-executed and parsed value by value), Phase 3 (OH-1 to OH-11:
  QCA light cone, RGG metric, Lorentz-universality running, spin-2/PPN/2PN, SU(2)-Higgs lattice crossover, corrected Bianchi IX and
  Gowdy PDE, polymer bounce, single-field no-go).
- **Added Phase 4 (M12):** the first-principles models FP-1 (canonical) and FP-2 (heavy-mediator image, quadratic order), with the M12
  criteria, parameter edges, scale ordering, one loop, plug-in, Hessian screening, Regime A/B and BGV.
- **New structure:** ten sections plus Appendices A (conventions and identities), B (master errata ledger) and C (consistency, M12
  convergence and reproducibility); five-way comparison (LQC, DHOST, cuscuton, B1+K, FP-1); OH ledger; explicit list of the seven M12
  limitations plus the FP-2 quadratic-order caveat; earlier open limits (OH-3, OH-4/5, OH-6 continuum and T_c, OH-8 3+1D BKL); Phase 4B
  roadmap; monograph-style conclusions.
- **Complete Thai edition** (`paper_v2_complete_th.md`) replacing the v1 Thai summary.

## Corrections carried into the text (Appendix B)

- P2-D1: Bianchi IX wall potential $V_M(\beta/\sqrt6)$ (earlier Phase 3 values superseded; two pre-registered criteria now fail and are reported).
- M11 erratum: $F_S$ term $H\,\mathrm{d}\mathcal K/\mathrm{d}t$; window 36/108 instead of the published 34/108; fiducial verdict unchanged.
- M12 regularity: the 96-node contour bound is reported; the 48-node value is identified as contour aliasing.
- M12 plug-in: constraint-exact form is canonical; the free four-equation drift is kept as a cross-check.
- FP-1 is the canonical first-principles construction; B1+K is its reconstructed predecessor.

## Fixes of v1.0.1 leftovers

- No raw ASCII symbols in LaTeX tables or text (`mu2`, `Dhat`, `phi_c`, `Hdot`, `<=`, `->`, `1e+15`): enforced by lint gates.
- No truncation (`...`) anywhere; tables wrap instead.
- Full definition of the DHOST $\gamma$-crossing: $\tilde\Theta(t_\gamma)=0$ and $\mathcal N(t_\gamma)=0$ simultaneously.
- PPN/WEP rows worded as "predict 0 (the GR value)".
- Removed the v1 closing remark about a future technical paper; Section 10 is a monograph conclusion.
- Table width model never lets a column fall below its longest word; the PDF compiles with no overfull box.

## Bibliography

Added (verified journal references only, no guessed arXiv numbers): Kostelecký-Lane-Pickering 2002, Collins et al. 2004,
Weinberg-Witten 1980, Deser 1970, Fierz-Pauli 1939, Lieb-Robinson 1972, Kibble 1976, Zurek 1985, Kajantie et al. 1996,
D'Onofrio-Rummukainen 2016, Gowdy 1971, Belinskii-Khalatnikov-Lifshitz 1970, Tolman 1934, Silverstein-Tong 2004,
Alishahiha-Silverstein-Tong 2004. Every entry is cited and every citation resolves (gate).

## Tooling

- `verify_v2_provenance.py` (Module 1), `make_paper_figures_v2.py` (Module 2, seven figures with overlap audit),
  `build_paper_v2.py` (Module 3, reuses the v1 engine read-only), `reproduce_v2.py` (Module 4, `--from-cache` and `--smoke`).
