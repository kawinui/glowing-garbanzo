# Audit Guide (v3 Group-2 Release): Observable-First / Relational / Non-identical Cyclic Cosmology

## 1. Release Summary (24 Reproducible `.ipynb` Notebooks)
- **v2 Clean Release:** Fixed all 15 Group-1 defects (`LIB-1`..`3`, `MAJ-1`..`6`, `MIN-1`..`6`) from `Audit_Report_Claude_Code_v1.md`.
- **v3 Group-2 Additions (`06_phase2_onhold_workarounds/`):** Added 4 new formal notebooks providing structural workarounds/extensions for Group-2 `ON HOLD` items:
  1. `phase2_OH1_formal_dirac_and_brickwall_qca.ipynb` (`OH-1`: 1+1D Dirac QCA + symbolic 4-qubit + 10-qubit brick-wall strict causal cone)
  2. `phase2_OH2_formal_poisson_rgg_and_causal_set.ipynb` (`OH-2`: 2D Poisson RGG breaking Schoenberg $L_1$ + Myrheim–Meyer causal set dimension estimator $D=2,3,4$)
  3. `phase2_OH8_formal_bianchiIX_and_inhom_ekpyrotic.ipynb` (`OH-8`: Exact SymPy + `DOP853` Bianchi IX Mixmaster + 1+1D inhomogeneous contracting Ekpyrotic PDE)
  4. `phase2_OH10_formal_beyond_horndeski_and_conversion.ipynb` (`OH-10`: Kobayashi No-Go + exact Beyond-Horndeski $F_S(t)=(2t^2+1)/(t^2+1)\ge 1$ + symplectic ghost-free 2-field conversion)

## 2. Quick Verification Commands
```bash
# Fast symbolic + ODE + PDE + Step 6 + 3.4 + all 4 Phase-2 notebooks (16/24 notebooks, ~1.5 min):
python run_all_notebooks_audit.py --fast

# Complete 24/24 notebook audit including 3.4B (40k MC) & heavy 6-10 qubit matrix runs (~9-10 min):
python run_all_notebooks_audit.py --all
```
