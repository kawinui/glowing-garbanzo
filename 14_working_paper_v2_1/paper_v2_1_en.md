# Observable-First Cyclic Cosmology from Quantum Foundations to Twin First-Principles Subluminal Bounces: Complete Audits, No-Go Theorems, Unpolarized BKL Spikes and Observational Confrontation (Working Paper v2.1)

**Technical Working Paper v2.1, Complete Unified Edition; Steps 1-6, Phase 2, Phase 3, Phase 3B (M6-M11), Phase 4 (M12), Phase 4B (M13, M14); derivations and numerics assembled with Claude Code** — Supersedes v2.0; every number is generated from `v2_1_master_metrics.json`


## Abstract
We present the complete record of an observable-first research programme on non-identical cyclic cosmology, from its quantum and geometric roots to two first-principles bounces, with every number regenerated from one audited registry (4337 values, 206 cross-phase consistency checks, 32 provenance gates). **Roots.** A brick-wall quantum cellular automaton has an exact causal cone (commutators vanish outside $j\le2n-1$ for all 4 audited steps) and a Lorentz-covariant dispersion; weighted random geometric graphs recover a metric of the correct dimension. Lorentz universality by renormalization-group flow fails (it keeps 76% and 21% of a Planck-scale offset, against a required $|\Delta c|\le1.3\times10^{-20}$), and a massive Fierz-Pauli graviton is excluded ($z=-21740$), so the light-bending coefficient $\gamma=1$ and the 2PN coefficient require an exact spin-2 sector. The electroweak transition at $m_H=125$ GeV is a crossover on the lattice ($\chi_{\max}$ saturates, finite-size exponent $-0.16$). **Trunk.** Corrected Bianchi IX dynamics (P2-D1, walls $V_M(\beta/\sqrt6)$) give ekpyrotic curvature and shear slopes $-1.7486$ and $-1.2491$, on the attractor. **Branches.** Planck-scale polymer bounces are falsified by the BBN budget and back-reaction ($N_{\rm eff}$ at $z=72$ and $95$); DHOST Ia bounces fail at quartic order (residual floor $1.8\times10^{-7}$); zero-DOF cuscuton bounces are superluminal by theorem, $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$; the reconstructed B1+K escape survives an erratum (window 36/108, published 34/108). **Fruit: FP-1.** A closed-form covariant action with seven constants (cuscuton clock, DBI ekpyrotic field, heavy-exchange portal) integrated forward only passes 19 of 19 specification criteria: $c_s^2\in[0.2183,0.9996]$ on $16001\times241$ points, ghost and gradient free, analytic cubic and quartic vertices (principal parts $\le9.4\times10^{-53}$), basin 60/60, one-loop corrections $\le1.3\times10^{-11}$ at $E_B=10^{15}$ GeV, and a 20-cycle forward plug-in with Friedmann constraint $\le1.5\times10^{-15}$; its strong-coupling window is $E_{B,\max}=6.273\times10^{15}$ GeV. **Fruit: FP-2.** The heavy-mediator completion of the same bounce passes the full nonlinear audit of mission M13 (22/22 criteria, scorecard 66/73 PASS): principal parts $\le3.9\times10^{-60}$ on a 96-node contour, 50-digit covariant finite differences $\le1.1\times10^{-16}$, regular minimal matter, $f_{\rm NL}^{\rm equil}$ at $|z|=0.50$ and a 20-cycle plug-in. It is valid only as a heavy-mediator completion ($\epsilon_X=8.69\ge1$), its cubic cut-off at the bounce is suppressed to 0.411 of FP-1, and it is more finely tuned along one-dimensional directions. **OH-8.** In unpolarized 1+1D dynamics with a back-reacting ekpyrotic field (mission M14) the smooth-entry basin shrinks by 0.0116 to 0.0199 in the initial shear fraction, spike-punctured pixels appear above $\Omega_\sigma\simeq0.961$, and the CMB requires a bounce-entry shear $\Omega_{\sigma,\rm entry}<3.33\times10^{-5}$ (FP-1) and $1.84\times10^{-5}$ (FP-2); OH-8 is a reduced, conditional basin in 1+1D and open in 3+1D. Against the 2026 benchmarks FP-1 has $\max|z|=1.42$ and FP-2 $\max|z|=1.42$; both predict a negligible relic $r$ and $f_{\rm NL}^{\rm local}=-1.25$ ($-2.5\sigma$ for SPHEREx). The price is a cold bounce with delayed reheating and a Regime B cycle that is past-incomplete in the Borde-Guth-Vilenkin sense ($\lambda_{\rm past}=1.24\times10^{49}$ s). Each statement carries one of five evidence tags, and the open limits are listed explicitly.

## 1. Introduction and Methodology

**The programme.** The question is whether a non-identical cyclic cosmology, with no first cause and no external observer, can be built so that every step is tested against data rather than against internal consistency alone. The programme is organised as a tree. The *soil* (Steps 1 and 2) fixes the ontology (relational observables, no external clock, cycles that are not identical copies) and the benchmark table. The *roots* (Step 3) derive quantum-to-geometry relations: commutator light cones, emergent distance and curvature, redshift and light bending from quantum clocks. The *trunk* (Steps 4 and 5) adds symmetry breaking, the Kibble-Zurek branch and the cyclic background with its perturbations. The *branches* are eleven open bottlenecks (OH-1 to OH-11) registered at the end of Step 6 and attacked in Phase 2 and Phase 3. The *fruit* are the bounce constructions of Phase 3B (missions M6 to M11), Phase 4 (mission M12) and Phase 4B (missions M13 and M14), confronted with the 2026 data.

**What is new in v2.1.** Version 2.0 covered Steps 1 to 6, Phase 2, Phase 3 and missions M6 to M12. This edition adds Phase 4B: the full nonlinear audit of the heavy-mediator model FP-2 and of the search point FP-2b (mission M13), which turns the M12 pair FP-1 and FP-2 into twin first-principles solutions (Section 6), and the unpolarized 1+1D Belinskii-Khalatnikov-Lifshitz problem with a back-reacting ekpyrotic field and the bounce-entry survivability of both solutions (OH-8, mission M14, Section 7). It reconciles the FP-1 numbers of M12 and M13 (Section 6 and Appendix B), replaces the five-way comparison by a six-way one, and corrects five presentation defects of v2.0 (Appendix B). Every number is taken from `v2_1_master_metrics.json`, assembled by `verify_v2_1_provenance.py` from the verified v2.0 registry and the stored M13 and M14 results; the reproduction chain is described in Appendix C. Where a value was corrected after publication, the corrected value is used and the correction is listed in Appendix B: the Bianchi IX wall potential (P2-D1), the M11 window (erratum, 34 to 36 of 108), the M12 regularity bound (96-node contour), the M12 plug-in drift (constraint-exact form) and the FP-2 basin of M12 (superseded by the three-grid basin of M13).

**Judging criteria.** Every construction is confronted with the 2026 benchmark table: Planck 2018 [1, 2], ACT DR6 P-ACT-LB 2025 [3, 4], BICEP/Keck BK18 [5, 6], MICROSCOPE [7], Cassini [8], GW170817 [9, 10], BBN and pulsar timing [11, 12], and the forecast sensitivities of Simons Observatory, LiteBIRD and SPHEREx; the bounce-entry anisotropy is bounded by the CMB requirement $|\beta|<4.49\times10^{-9}$ used since M6. Quantities are compared through $z=(\text{prediction}-\text{observation})/\sigma_{\rm obs}$ with a fixed rule: $|z|\le2$ is PASS, $2<|z|\le5$ is TENSION and $|z|>5$ is FALSIFIED. Rows whose prediction was fitted to the same datum are marked as fits and are not counted as predictions.

**Evidence classes.** Each result carries one of five tags:

- **[PROVEN THEOREM]** a proven theorem: a symbolic derivation whose residual is exactly zero in SymPy;
- **[VERIFIED CONSTRUCTION]** a verified construction: a numerical construction cross-checked at 50 digits (covariant finite differences with Richardson extrapolation), by two independent integrators (DOP853 and Radau) and on doubled grids;
- **[EXACT-JET NUMERICAL EVIDENCE]** exact-jet numerical evidence: exact rational background jets evaluated at 120 digits over a finite scan, which is evidence and not a proof;
- **[CONDITIONAL ASSUMPTION]** a conditional assumption, stated as such;
- **[OPEN LIMIT]** an open limit, a question that this work does not settle (Section 10).

**Conventions.** Signature (-,+,+,+), $X\equiv g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi<0$ for timelike gradients, $t_B=1$ and $M_{\rm Pl,red}=1$ with $M_{\rm Pl,red}=2.4353\times10^{18}$ GeV, identical in all missions. The bounce scale enters through $\mu=M/H_B=(\sqrt3/2)(M/E_B)^2$. For a k-essence scalar $P(X)$ the SymPy derivation gives $\rho+p=2XP_X$, $c^2=P_X/(P_X+2XP_{XX})$ and, for $P_X<0$ and $X<0$, $c^2\le1\Leftrightarrow P_{XX}\ge0$.

## 2. Roots and Trunk: Quantum Foundations, Emergent Geometry and the Phase 2-3 Audits

The notebooks of Steps 3 to 6 and Phase 2 were re-executed for this edition: 16 of 16 pass with 0 failures and 0 deprecation warnings, and their printed results are parsed into the registry. Phase 3 values are parsed from the Phase 3 frontier report.

### 2.1 Quantum-to-geometry roots (Steps 3.3-3.9, 3.5A/B, OH-1, OH-2)

**[PROVEN THEOREM]** The curvature algebra of Step 3.3 is exact: the space of algebraic curvature tensors in four dimensions has dimension 20 and all 256 components of the first Bianchi identity vanish identically. **[PROVEN THEOREM]** Steps 3.5A and 3.5B establish the operational content of a commutator light cone on a six-qubit interaction graph: the Baker-Campbell-Hausdorff expansion gives $[Z_i(t),Z_j]=-4it(J^XY_iY_j+J^YX_iX_j)+O(t^2)$, the state-dependent response obeys $|\chi^{(\rho)}_{ij}|\le C_{ij}$, and the couplings are recovered from responses up to a gauge ambiguity $2^{N-c}$ for a graph with $c$ connected components. **[PROVEN THEOREM]** Step 3.5C proves the obstruction that opens OH-1: on a finite-dimensional Hilbert space with continuous time, $[O_i(t),O_j]$ is an entire function of $t$, so by the identity theorem it cannot vanish on an interval outside a cone. A sharp light cone is therefore impossible in that setting; Lieb-Robinson bounds give only an effective cone [13].

**[PROVEN THEOREM]** **OH-1 resolution (Phase 2).** Discrete time removes the obstruction. The brick-wall Dirac quantum cellular automaton has the exact dispersion $\omega^2=k^2+m^2-a^2k^2m^2/3$ (SymPy), Lorentz covariant to $O(a^2)$, and **[VERIFIED CONSTRUCTION]** on a 10-qubit many-body brick wall the commutators $[Z_0(n),Z_j]$ vanish to machine precision outside $j\le2n-1$ for all 4 steps, while a continuous-time Heisenberg chain shows the nonzero tail predicted by the identity theorem ($1.33\times10^{-6}$ at $j=5$). OH-1 is closed in 1+1 dimensions.

**[PROVEN THEOREM]** Step 3.6 shows that an $L_1$ (taxicab) graph metric does not embed isometrically in a Euclidean space: the Schoenberg matrix of the $L_1$ square has negative eigenvalues ($\lambda_{\min}=-4$ and $-8$ for the two aspect ratios tested), which is OH-2. **[VERIFIED CONSTRUCTION]** **OH-2 resolution (Phase 2).** A weighted random geometric graph of $N=600$ points has 97.00% of its classical multidimensional-scaling variance in two dimensions and recovers the aspect ratio 2.0076 of a $1{:}2$ domain (unweighted hop distance: 1.9593); a causal-set sprinkling gives Myrheim-Meyer dimensions 1.9862, 3.0125 and 4.0274 for $D=2,3,4$.

**[VERIFIED CONSTRUCTION]** Steps 3.7 to 3.9 derive redshift and light bending from relational quantum clocks: the Lipkin-Meshkov-Glick tunnelling gap at $N=80$ is $4.551\times10^{-15}>0$ at 50 digits, and the light-bending audit of Step 3.9 fixes $\gamma=1$ uniquely. At second post-Newtonian order the Schwarzschild coefficient of $\epsilon^2$ is $15\pi/4$, whereas an exponential (scalar-type) metric gives $4\pi$: the 2PN term distinguishes a spin-2 sector from its scalar imitation (OH-5).

### 2.2 Lorentz universality and the spin-2 sector (OH-3, OH-4/5)

**[VERIFIED CONSTRUCTION]** **OH-3.** Whether a Lorentz-violating offset generated at the Planck scale relaxes under renormalization-group flow was computed with the one-loop running of the Standard-Model-Extension coefficients [14]. The flow keeps 76% of an electron-photon offset and 21% of a quark offset at 1 GeV, so the low-energy bound requires $|\Delta c(M_{\rm Pl})|\le1.3\times10^{-20}$, and the gravitational-wave bound requires $|\Delta c_T(M_{\rm Pl})|<4.2\times10^{-15}$. An interacting quantum cellular automaton has an irreducible floor $\delta c\ge3.9\times10^{-4}$. **[OPEN LIMIT]** Lorentz universality therefore cannot emerge by flow from a generic discrete substrate; this is the fine-tuning problem of Collins et al. [15], and OH-3 remains an open limit: exact Lorentz invariance of the substrate is an input.

**[PROVEN THEOREM]** **OH-4/5.** Given Lorentz invariance and a massless spin-2 field coupled universally, Weinberg-Witten [16] and Deser's self-coupling argument [17] fix the theory to general relativity at low energy, with $\gamma=\beta=1$ and the 2PN coefficient $15\pi/4$. **[VERIFIED CONSTRUCTION]** The alternatives are excluded quantitatively: a massive Fierz-Pauli graviton [18] gives $z=-21740$ against Cassini (van Dam-Veltman-Zakharov discontinuity), Nordstrom scalar gravity gives $z=-87000$, and Brans-Dicke requires $\omega_{\rm BD}\ge3.0\times10^{4}$. General relativity sits at $z=-0.91$ (Cassini $\gamma-1$) and $z=0.53$ ($\beta-1$); the 2PN difference between the spin-2 and the exponential metric is 0.7 $\mu$as at the solar limb (2PN term 10.9 $\mu$as), a target for future astrometry. **[CONDITIONAL ASSUMPTION]** WEP and $\gamma=1$ are closed **given** spin-2 and Lorentz invariance; **[OPEN LIMIT]** the emergence of the graviton itself from the quantum substrate is open.

### 2.3 The electroweak branch: Kibble-Zurek and the lattice (Step 4, OH-6)

**[VERIFIED CONSTRUCTION]** Step 4 separates laws, states and conditions; its Kibble-Zurek audit [19, 20] of a full nonlinear stochastic 1+1D Ginzburg-Landau quench gives a defect-density exponent $-0.2339$ against the model-A value $-0.25$. The branch selected after a bounce depends on the electroweak transition, and whether that transition is first order (relevant to a branch memory and to gravitational waves) is decided non-perturbatively (Linde's infrared problem, OH-6).

**[VERIFIED CONSTRUCTION]** **OH-6.** The 3D lattice SU(2)-Higgs theory was simulated (116 runs, $L=12,16,20$). At $x=0.30$, the value corresponding to $m_H=125$ GeV at leading order, the peak susceptibility saturates ($\chi_{\max}=176$, 165, 163; finite-size exponent $-0.16$, against $3$ for a first-order transition): a crossover, in agreement with Kajantie et al. [21] and D'Onofrio-Rummukainen [22]. The control at $x=0.0675$ grows ($\chi_{\max}$ up to 6053 after reweighting, hot/cold split 10.6$\sigma$ at $L=20$), as a first-order transition should (Figure 1b).

| x | L | chi_max (direct) | error | chi_max (reweighted) | hot/cold split [sigma] |
|---|---|---|---|---|---|
| 0.0675 | 12 | 2130.6 | 749.2 | 2077.7 | 3.5 |
| 0.0675 | 16 | 3963.8 | 893.3 | 3975.2 | 3.8 |
| 0.0675 | 20 | 3388.6 | 1736.0 | 6052.9 | 10.6 |
| 0.3 | 12 | 176.0 | 18.8 | 173.1 | 2.3 |
| 0.3 | 16 | 164.9 | 20.7 | 222.0 | 2.9 |
| 0.3 | 20 | 162.5 | 16.4 | 372.3 | 1.6 |

**[OPEN LIMIT]** The continuum extrapolation and the transition temperature $T_c$ (which needs the 4D to 3D matching) are not computed; the benchmark $T_c^{\rm EW}=159.5\pm1.5$ GeV is quoted, not predicted.

### 2.4 The cyclic trunk: Steps 5-6, anisotropy, scale invariance (OH-8, OH-9, OH-11)

**[VERIFIED CONSTRUCTION]** Step 5A integrates five nonsingular cycles (maximum Friedmann residual $2.13\times10^{-13}$) with Tolman entropy growth $T_5/T_1=1.626$ against $1.6261$ in closed form. Step 5B shows that inside the ekpyrotic basin the shear is crushed to $\Omega_\sigma=9.65\times10^{-34}$, the entropic scalar has $n_s-1=-0.03492$ (theory $-0.0351$) and the primordial tensor tilt is blue, $n_T=2.2695$ (theory $2.28571$). Step 6 fixes the bounce parameter $\delta_b=0.01536\pm0.00184$ (Planck) or $0.01124\pm0.00149$ (P-ACT-LB), predicts $r(0.05)=8.58\times10^{-59}$ and $\Omega_{\rm GW}h^2=5.65\times10^{-22}$ for $E_B=10^{15}$ GeV, and falsifies three options: a post-bounce stretch of $k_B$ to CMB scales (quadrupole $D_2/D_2^{\Lambda{\rm CDM}}=5.59$), potential-driven ekpyrotic non-Gaussianity ($f_{\rm NL}=-24$, 4.53$\sigma$), and stable GUT-scale strings after the bounce ($G\mu=2.11\times10^{-6}$; any post-bounce $U(1)$ scale must satisfy $v\le6.89\times10^{13}$ GeV).

**[VERIFIED CONSTRUCTION]** **OH-8 and the P2-D1 correction.** The Phase 2 Bianchi IX notebook used walls $3k_0e^{-2\alpha}V_M(\beta)$, steeper by $\sqrt6$ than the $G_{00}$ component of the metric. With the corrected potential $V_M(\beta/\sqrt6)$ (SymPy residual 0) the Mixmaster run without ekpyrosis ends at $\Omega_{\rm shear}=0.8569$ (no isotropization) while the $c=4$ ekpyrotic run has curvature and shear slopes $-1.7486$ and $-1.2491$ in $|H|$, on the attractor values $-1.75$ and $-1.25$ (Figure 1c). Exactly 2 pre-registered criteria fail after the correction (they had been passed with the steep walls) and are reported, not hidden; the earlier Phase 3 values were not reproducible and are superseded (Appendix B).

| Quantity (ekpyrotic c = 4, Bianchi IX) | before P2-D1 | after, ∣H∣ <= 1e5 | after, ∣H∣ <= 1e7 | attractor |
|---|---|---|---|---|
| Om_shear at the end of contraction | 7.48e-06 | 1.07e-05 | 3.42e-08 |  |
| Om_curv at the end of contraction | 7.47e-10 | 1.1e-08 | 3.51e-12 |  |
| Mixmaster wall reflections (flips) | 4 | 2 | 2 |  |
| slope dln Om_curv / dln∣H∣ |  | -1.7240 | -1.7486 | -1.75 |
| slope dln Om_shear / dln∣H∣ |  | -1.2340 | -1.2491 | -1.25 |

**[VERIFIED CONSTRUCTION]** The 1+1D polarized Gowdy PDE with back-reaction [23] maps the amplitude boundary: initial shear $\Omega_\sigma^{\max,0}\le0.263$ is suppressed, $0.47$-$0.83$ is partial, and $\ge0.96$ stays Kasner-trapped (for $c=6$: $\le0.26$ and $\ge0.995$); the ultralocal Bianchi I criterion agrees with the PDE to 0.06 dex. These edges depend on the time window and on the initial-data family: the benchmark 1B of M14 does not reproduce them (Section 7). The unpolarized 1+1D problem is treated in Section 7; **[OPEN LIMIT]** the unpolarized 3+1D BKL problem [24] remains open.

**[PROVEN THEOREM]** **OH-11.** A single field with a general $P(X)$ cannot convert a contracting background into a scale-invariant spectrum compatible with the CMB: at $\ell=2$ it needs $c_s\le2.3\times10^{-5}$, far below the lower limit $c_s\ge0.052$ from Planck non-Gaussianity, and the matter-bounce alternative gives $z=-3064$ on $f_{\rm NL}$. An entropic second field is required; the entropic module is used, with its tilt fitted, in every later construction. **[VERIFIED CONSTRUCTION]** **OH-9.** The effective polymer bounce has $\rho_c=0.4094\,\rho_{\rm Pl}$ and a curvature radius of 0.156 Planck lengths at the bounce: it is a Planck-scale event, and Section 3 tests it.

![Figure 1](figures/fig1_roots_trunk_phase3.png)

**Figure 1.** (a) OH-3: fraction of a Planck-scale Lorentz-violating offset that survives renormalization-group running to 1 GeV, against the required offsets and the floor of an interacting quantum cellular automaton. (b) OH-6: peak susceptibility $\chi_{\max}(L)$ of the 3D SU(2)-Higgs lattice at $x=0.30$ ($m_H=125$ GeV, crossover) and the first-order control $x=0.0675$, with the $L^3$ scaling of a first-order transition. (c) OH-8: end-of-contraction curvature and shear in corrected Bianchi IX (P2-D1) with the attractor slopes, and the suppressed, partial and Kasner-trapped amplitude bands of the 1+1D Gowdy PDE.
## 3. Planckian Polymer Bounces (OH-7 and OH-9; missions M6 and M7)

Loop-quantum-cosmology bounces [25] embedded in ekpyrotic and cyclic scenarios [26, 27] are the Planck-scale benchmark; the Borde-Guth-Vilenkin theorem [28] frames the question of past completeness that returns in Section 8.

### 3.1 Macroscopic Janus polymer Bianchi IX

**[VERIFIED CONSTRUCTION]** M6 integrates polymer Bianchi IX cycles (22 ensembles, $\gamma=0.2375$, a 1.4 h production run). Shear grows by a median $\Delta\ln R=1.96$ per cycle at $M_r=10^5$ and 2.75 at $M_r=10^{12}$. The CMB anisotropy requirement $|\beta|<4.5\times10^{-9}$ is missed by the median $|\beta|=0.207$ and by every threshold-scan setting, by factors 76 to $2.2\times10^{8}$. A flat universe today ($\Omega_K=0.0007\pm0.0019$) needs a curvature radius above 79.9 Gpc, i.e. $M_r\gtrsim10^{123.2}$, whereas the largest simulated closed universe ($M_r=1\times10^{30}$) recollapses at $T=1.48\times10^{11}$ GeV.

**[VERIFIED CONSTRUCTION]** With a sharp tensor cutoff, one bounce at the polymer scale gives $\Omega_{\rm GW}h^2=1.47\times10^{-6}$ and $N_{\rm eff}=3.306$ ($z=1.86$ for Planck, $z=3.43$ for P-ACT-LB); the exact power-law scalar tilts of the contracting phases are blue ($n_s=4.00$, 3.00, 3.286 for stiff, radiation and $c=4$ ekpyrotic contraction), the OH-11 obstruction again.

### 3.2 Exact smooth-bounce gravitational waves

**[VERIFIED CONSTRUCTION]** M7 solves the tensor mode equation exactly on four smooth bounce backgrounds (BG-1: radiation-like, BG-2, BG-3: ekpyrotic to radiation, BG-4: DHOST-like), with Wronskian violations below $6.4\times10^{-12}$ and DOP853 against Radau agreement to $7.9\times10^{-11}$. The sharp-cutoff spectrum of M6 underestimates the exact integrated spectrum by factors 46.5 (BG-1), 110.8 (BG-2) and 315.4 (BG-3); the peak of $x^4n$ lies at $x=1.39$, 2.62, 5.50, above the sharp-cutoff edge (Figure 2a). The ultraviolet tail is exponential with the closed-form Stokes constant $\kappa=4\sqrt\pi\,\Gamma(3/4)/\Gamma(1/4)=2.396$ for BG-1. At the LQC bounce scale ($\gamma=0.2375$, $E_B=9.77\times10^{18}$ GeV) the exact spectrum gives $\Omega_{\rm GW}h^2=6.83\times10^{-5}$, $\Delta N_{\rm eff}=12.2$, 55.4 times the BBN ceiling ($z=72.1$ against Planck and $95.2$ against P-ACT-LB: FALSIFIED). Smoothing the bounce does not help.

![Figure 2](figures/fig2_lqc_gw_and_backreaction.png)

**Figure 2.** (a) Exact smooth-bounce tensor spectra (BG-1, BG-2, BG-3) at the LQC scale against the sharp-cutoff formula of M6, with the BBN ceiling, the peaks of $x^4n$ and the Stokes tail of BG-1. (b) Semiclassical back-reaction (Picard iteration): converged for $\epsilon\le0.5$, not converged at $\epsilon=1$, divergent for $\epsilon\ge2$; LQC sits at $\epsilon=56.1$ and $86.2$.
### 3.3 Back-reaction and the sub-Planckian bound

**[VERIFIED CONSTRUCTION]** The Picard iteration for the self-consistent tensor energy density converges for $\epsilon=H_{\rm cl}^2/M^2\in\{0.01, 0.1, 0.5\}$, is not converged at $\epsilon=1$ and runs away for $\epsilon\ge2$. The LQC bounce lies deep in the runaway region ($\epsilon=56.1$ and $86.2$ for $\gamma=0.274$ and $0.2375$). Requiring a perturbative primordial tensor spectrum ($P_T\le10^{-2}$) bounds the effective bounce scale by $E_B\lesssim1.09\times10^{18}$ GeV (BG-1; the other backgrounds are lower). **Conclusion:** a Planck-scale polymer bounce is falsified by the BBN budget and by the loss of control of back-reaction; viable constructions are sub-Planckian effective-field-theory bounces.

## 4. Sub-Planckian Covariant DHOST Class Ia (OH-10; missions M8 and M9)

DHOST theories [30], restricted by the gravitational-wave decay constraint [31], provide the covariant framework for the first sub-Planckian bounce.

### 4.1 Covariant action, tensor sector and the $\gamma$-crossing

**[PROVEN THEOREM]** The covariant DHOST Ia action $f(\phi,X)R+P(\phi,X)+Q(\phi,X)\Box\phi+\sum_iA_iL_i$ with $A_1=A_2=A_3=0$ has $c_T^2=1$ identically and $\alpha_H+2\beta_1=0$, so GW170817 and the graviton-decay bound hold for all times. **[PROVEN THEOREM]** Its unitary-gauge reduction reproduces the covariant action up to a total derivative (40-digit check on generic finite-amplitude metrics). **[PROVEN THEOREM]** **The $\gamma$-crossing cannot be avoided.** In unitary gauge the linear constraints are $\delta N=\dot{\tilde\zeta}/\tilde\Theta$ and $\psi=-(\mathcal N/\tilde\Theta)\tilde\zeta-a^2G_S\partial^{-2}\dot{\tilde\zeta}$, with $\tilde\Theta=H(1+2f_1)-q_1$ and $\mathcal N=1+2f_X$. Because $\tilde\Theta\to H$ for $|t|\to\infty$ (recovery of general relativity) and $H$ changes sign through the bounce, there is an instant $t_\gamma$ with $\tilde\Theta(t_\gamma)=0$, and $F_S=a^{-1}\,\mathrm{d}(a\mathcal N/\tilde\Theta)/\mathrm{d}t-1$ is regular there only if $\mathcal N(t_\gamma)=0$ exactly. The $\gamma$-crossing is the simultaneous zero $\tilde\Theta(t_\gamma)=0$ and $\mathcal N(t_\gamma)=0$; here $t_\gamma=-0.5742$ in units $t_B=1$. It can be moved but not removed, and every vertex carries powers of $\tilde\Theta^{-1}$ from $\delta N$.

### 4.2 Cubic vertex: a removable pole; quartic vertex: an obstruction

**[VERIFIED CONSTRUCTION]** The minimal cubic action has a residual after integration by parts at $t_\gamma$ of $6.80\times10^{-3}$. One tuned function, $P_{XXX}(t_\gamma)=0.3985$ together with its first two derivatives, reduces it to $1.81\times10^{-49}$: the cubic vertex becomes regular, and its strong-coupling scale limits the bounce energy to $E_{B,\max}^{(3)}=1.44\times10^{15}$ GeV. **[VERIFIED CONSTRUCTION]** At fourth order the pole cannot be removed. In the $\zeta_n$ basis, integration by parts alone leaves $4.2\times10^{-3}$; adding $P_{XXXX}$, $f_{XXXX}$ and $Q_{XXXX}$, in either basis and for the three independent quadrilateral shapes, leaves a residual that never falls below $1.77\times10^{-7}$ (Figure 3a). A single shape alone can be cleared to $2\times10^{-46}$, but no choice of free functions clears all three. The obstruction is numerical (rank and residual analysis), not a symbolic theorem; its consequence is that the tuned DHOST bounce has no consistent effective-field-theory window at $t_\gamma$.

**[VERIFIED CONSTRUCTION]** **Minimal matter.** For a minimally coupled test fluid the comoving density contrast has a simple pole at $t_\gamma$ (local order 1.0000); the Bardeen potentials $\Phi$ and $\Psi$ have poles of order 1.0000 with opposite residues, while the Weyl combination $\Phi+\Psi$ stays regular (order $3.7\times10^{-11}$). Coupling matter to $X$ through $C=e^{-(X+1)}$ removes the pole (order $4.2\times10^{-7}$). For comparison, minimal matter is regular at the B1+K and FP-1 bounces (Figure 3b; FP-1: $|{\rm order}|\le3.4\times10^{-5}$ over 12 probes).

![Figure 3](figures/fig3_dhost_quartic_and_matter.png)

**Figure 3.** (a) Residual of the integration-by-parts reduction at $t_\gamma$: cubic action minimal and with the tuned $P_{XXX}$, quartic action in the $\zeta_n$ and cubic-consistent bases as the quartic functions are opened; dashed: quartic floor. (b) Order of the singularity of the potentials and of the minimal-matter density contrast at $t_*$ ($t_\gamma$ for DHOST, $t_B$ and $\dot H=0$ for the cuscuton family): DHOST minimal and $X$-coupled matter, B1+K (M11) and FP-1 (M12, maximum over all probes).
## 5. Zero-DOF Cuscuton, B1+K and the M11 Erratum (OH-10; missions M10 and M11)

The cuscuton [32] and its extended version [33] have no propagating degree of freedom of their own, so a cuscuton bounce has no $\gamma$-crossing and no extra mode.

### 5.1 Superluminality theorems and the Adams sign

**[VERIFIED CONSTRUCTION]** The canonical cuscuton bounce has $c_T=1$, regular minimal matter and analytic cubic and quartic vertices, with windows $E_{B,\max}^{(3)}=9.90\times10^{15}$ GeV and $E_{B,\max}^{(4)}=1.13\times10^{16}$ GeV. **[PROVEN THEOREM]** It is superluminal: with the exact zero-DOF condition, $c_s^2(k\to\infty)-1=4\dot H/(\mu^2-2\dot H)>0$ at $H=0$, and every bounce has $\dot H>0$ there. On the $8001\times121$ grid $\max c_s^2=3.103$ (Figure 4a). **[PROVEN THEOREM]** For any theory $R/2+P_c(\phi_c,X_c)+P_\Phi(\phi_c,\Phi,X_\Phi)$ with a zero-DOF cuscuton-like $\phi_c$ and no cross coupling or braiding,
$$c_s^2(k\to\infty,H\to0)=c_\Phi^2\left(1+\frac{4\dot H}{w}\right),\qquad c_\Phi^2=\frac{P_X}{P_X+2XP_{XX}},\quad w=2XP_X,$$
so subluminality at the bounce requires $P_{XX}>0$, the sign that positivity of the forward $2\to2$ amplitude demands [34]. **[PROVEN THEOREM]** The strict ekpyrotic pathway (B1) obeys $c_s^2(\infty)\ge1+2\sqrt2/3=1.9428$ whenever $c_s^2(0)\ge0$, and the $G_4=f(\phi_c)$ extension (B2) is superluminal through its Einstein-frame image. **[EXACT-JET NUMERICAL EVIDENCE]** With $f_X\ne0$, an exact-jet scan of 2568 points at 120 digits finds 368 healthy points, none subluminal (minimum $c_s^2(\infty)=2.0151$); this is evidence over a finite scan, not a theorem.

### 5.2 The B1+K escape and its erratum

**[VERIFIED CONSTRUCTION]** B1+K adds a non-canonical ekpyrotic field with $\beta(\Phi)\ge0$ (the Adams sign) and a direct coupling $\tfrac{\kappa(\phi_c)}2(\Phi-\bar\Phi(\phi_c))^2$ to the cuscuton bounce, keeping its background exactly. On the $8001\times121$ and $16001\times241$ grids it is ghost-free and gradient-stable with $c_s^2<1$ everywhere ($\min(1-c_s^2)=2.60\times10^{-44}$ in the cancellation-free closed form), its cubic and quartic vertices are analytic (principal parts $\le4.5\times10^{-46}$) and its window is $E_{B,\max}^{(3)}=1.24\times10^{16}$ GeV. **[CONDITIONAL ASSUMPTION]** Its functions $\Psi(\Phi)$, $\beta(\Phi)$ and $\kappa(\phi_c)$ are reconstructed from the desired background, which is what M12 removes.

**[VERIFIED CONSTRUCTION]** **Erratum.** The M11 expression for $F_S$ omitted a term proportional to $H\,\mathrm{d}\mathcal K/\mathrm{d}t$. With the corrected $F_S$ (M12 Part 0) the B1+K parameter window passes 36 of 108 configurations instead of the published 34 (2 configurations change verdict). The fiducial verdict is unchanged, because the extrema of $c_s^2$ sit where $H\,\mathrm{d}\mathcal K/\mathrm{d}t=0$: the corrected fiducial has $\min G_S=2.689$, $\min F_S=0.679$ and $\max c_s^2=0.99991$ in the bounce region.

## 6. Twin First-Principles Solutions: FP-1 (DBI-EFT) and FP-2/FP-2b (Heavy-Mediator Completion)

Missions M12 and M13 (OH-10) built two closed-form actions for the same subluminal cuscuton bounce. FP-1 realizes the Adams sign with a Dirac-Born-Infeld kinetic term, an effective theory at small $X$; FP-2 realizes it with the tree-level exchange of a heavy scalar, verified at quadratic order in M12 and through the full nonlinear audit in M13. Subsections 6.1 to 6.3 describe FP-1, subsections 6.4 to 6.6 FP-2, FP-2b and the reconciliation of the two missions.

### 6.1 Zero reconstruction and the FP-1 action

**[VERIFIED CONSTRUCTION]** “First principles” here means **no reconstruction**: the action is a closed form and the background is obtained only by integrating the equations of motion forward from ekpyrotic initial data. A source audit of the 27 functions that enter the M12 pipeline finds 0 uses of the 9 forbidden reconstruction routines. The FP-1 action is
$$\begin{aligned}S=\int d^4x\sqrt{-g}\Big[&\tfrac R2-\mu_0\,{\rm sech}^4\phi_c\sqrt{-X_c}-L_4\big(\sqrt{1+X/L_4}-1\big)+\tfrac35\mu_0h_0\,{\rm sech}^5\phi_c\\&+V_0\,{\rm sech}(c\Phi)+\tfrac{\hat\kappa}2\,{\rm sech}^6\phi_c\,(\Phi-\lambda\phi_c)^2\Big]\end{aligned}$$
a cuscuton clock, a Dirac-Born-Infeld ekpyrotic field [35, 36] ($c_\Phi\le1$ and $P_{XX}>0$ by construction) and a portal with the sign of tree-level heavy-scalar exchange. The fiducial constants are $\mu_0=1.5$, $h_0=0.1667$, $V_0=1$, $c=5$, $L_4=1$, $\hat\kappa=200$, $\lambda=0.3333$. **[PROVEN THEOREM]** Every cuscuton and portal term decays exponentially for $|\phi_c|\to\infty$, so the theory returns to an ekpyrotic potential plus general relativity; the tensor sector is Einstein-Hilbert ($c_T^2=1$ exactly), and the covariant-to-ADM identity holds to $1.4\times10^{-40}$ at 40 digits. **[CONDITIONAL ASSUMPTION]** The hyperbolic-secant profiles are chosen by hand: DBI and the portal sign have a UV motivation, but FP-1 is not a UV completion.

### 6.2 Stability, subluminality, basin and parameter edges

**[VERIFIED CONSTRUCTION]** On the specification grids ($|t-t_B|\le20$, $10^{-4}\le k/k_B\le10^2$) FP-1 has $\min G_S=3.1549$, $\min F_S=3.1516$ and $0.2183\le c_s^2\le0.99961$, identical on $8001\times121$ and $16001\times241$ points; 0 points have $c_s^2\ge1$, and the cancellation-free minimum of $1-c_s^2$ is $3.872\times10^{-4}$ at 50 digits (Figure 4a). The constraint determinant stays positive ($\min\hat D/m=9.14\times10^{-8}$), the clock never stops ($\min\dot\phi_c=8.59\times10^{-9}>0$) and never folds. The independent Euler-Lagrange equations hold to $8.0\times10^{-41}$ at 40 digits at $t_B$ and at both $\dot H=0$ instants.

**[VERIFIED CONSTRUCTION]** **Basin and robustness.** Of 60 random ekpyrotic initial data, 60 bounce smoothly and pass every criterion on the specification grid (60/60 on the larger grid). A five-dimensional $\pm25$% box around the fiducial constants passes 105 of 243 points (43.2%). One-dimensional sweeps (Figure 4c) show wide directions ($h_0$: 15/15) and narrow ones ($V_0$: 1/15, $\lambda$: 3/15, $L_4$: 3/15). Outside the window FP-1 fails by superluminality, by a clock stop or by reaching the DBI speed limit; all 86 clock stops are folds of the clock (confirmed 86/86 by the constraint-exact reduced system), none is a cusp.

| # | M12 specification criterion (FP-1) | Result |
|---|---|---|
| 1 | zero reconstruction (closed-form action, forward integration) | PASS |
| 2 | ghost-free (G_S > 0) | PASS |
| 3 | gradient-stable (F_S > 0) | PASS |
| 4 | subluminal at 50 digits (c_s^2 < 1) | PASS |
| 5 | positive sound speed (c_s^2 > 0) | PASS |
| 6 | no pole of the constraint determinant | PASS |
| 7 | no fold of the cuscuton clock | PASS |
| 8 | no cusp of the cuscuton clock | PASS |
| 9 | no tachyon at the bounce | PASS |
| 10 | S_3 / S_4 regular at the bounce | PASS |
| 11 | covariant 50-digit finite-difference check | PASS |
| 12 | Ward identity of the cubic vertex | PASS |
| 13 | E_B window (E_B,max >= 1e15 GeV) | PASS |
| 14 | technically natural (one-loop) | PASS |
| 15 | scale ordering H_B < M_H <= Lambda_sc at 1e15 GeV | PASS |
| 16 | minimal matter coupling regular | PASS |
| 17 | f_NL^equil within Planck (∣z∣ <= 2) | PASS |
| 18 | 20-cycle plug-in (constraint-exact) | PASS |
| 19 | basin of attraction (forward initial data) | PASS |

| Parameter | Passing range | Pass / scanned | Failure modes (count) |
|---|---|---|---|
| h0 | [0.05, 0.45] | 15/15 | pass: 15 |
| kap | [65.18, 1304] | 8/15 | superluminal+ghost/gradient: 5; superluminal: 1; pass: 8; ghost/gradient: 1 |
| V0 | [1, 1] | 1/15 | superluminal+ghost/gradient: 4; superluminal: 3; pass: 1; cusp / clock stop: 7 |
| lam | [0.3, 0.4] | 3/15 | superluminal: 5; pass: 3; unclassified (wall budget, DBI speed-limit regime): 7 |
| L4 | [0.6314, 1] | 3/15 | cusp / clock stop: 4; ∣t - t_B∣ <= 20 window not reached: 1; pass: 3; superluminal: 7 |
| c | [5, 6] | 3/13 | cusp / clock stop: 4; pass: 3; superluminal: 1; unclassified (wall budget, DBI speed-limit regime): 5 |
| mu0 | [1.4, 2] | 4/13 | cusp / clock stop: 4; pass: 4; superluminal: 1; superluminal+ghost/gradient: 4 |

![Figure 4](figures/fig4_cuscuton_to_fp1_escape.png)

**Figure 4.** (a) Scalar sound speed $c_s^2(t,k)$ for the canonical cuscuton (M10; superluminal, maximum 3.103) and FP-1 (M12; subluminal everywhere, $0.218\le c_s^2\le0.9996$), evaluated on the figure grid by the stored routines and checked against the stored extrema. (b) The strict-B1 bound, the B2 minimum, the corrected B1+K fiducial, FP-2 and FP-1; right: the corrected M11 window (36/108, published 34), the FP-1 basin and robustness and the FP-2 basin of M12 (56/60 on one grid, superseded by panel d). (c) One-dimensional parameter sweeps around FP-1, with the failure mode of every point; clock stops are folds (86/86). (d) M13: sound-speed ranges of FP-1, FP-2 and FP-2b on the $8001\times121$ grid with $\min(1-c_s^2)$ and the basins (FP-2: 60/60 on three grids). (e) M13: one-dimensional sweeps around FP-2 with the failure mode of every point and the bisected windows of $\mu_0$ and $h_0$ (12.4% and 16.9% wide, against 31.2% for $V_0$ of FP-1).
### 6.3 Vertices, strong coupling, scale ordering and one loop

**[VERIFIED CONSTRUCTION]** The covariant 50-digit finite differences of $S^{(2)}$, $S^{(3)}$ and $S^{(4)}$ (Richardson in $h$ and $h/2$) agree with the SymPy vertices to $1.7\times10^{-20}$, $1.0\times10^{-16}$ and $4.1\times10^{-16}$, unchanged on doubled nodes. **[VERIFIED CONSTRUCTION]** The cubic and quartic vertices and the constraint solutions are analytic at $t_B$ and at both $\dot H=0$ instants: on a 96-node contour at 50 digits the relative principal parts are $\le9.4\times10^{-53}$. The 48-node contour gives $3.0\times10^{-38}$, unchanged at 70 digits ($3.0\times10^{-38}$), which identifies it as an aliasing floor of the contour, not a pole; the 96-node value is the reported bound. The Ward identity for constant $\zeta$ holds to $1.7\times10^{-9}$.

**[VERIFIED CONSTRUCTION]** **Strong coupling.** Requiring $\Lambda^{(3,4)}\ge10H_B$ in the bounce region gives $E_{B,\max}^{(3)}=6.286\times10^{15}$ GeV and $E_{B,\max}^{(4)}=6.273\times10^{15}$ GeV (identical on the doubled grid), a factor 1.973 below the M11 value (0.507 of M11). **[CONDITIONAL ASSUMPTION]** **Scale ordering.** Read as the exchange of a heavy scalar with mixing at most one, the portal implies a mediator mass $M_H\ge14.0\,H_B$. The ordering $H_B<M_H\le\Lambda_{\rm sc}$ holds up to $E_B=3.100\times10^{15}$ GeV, with a factor-3 hierarchy up to $E_B=3.562\times10^{14}$ GeV; at $E_B=10^{15}$ GeV the margin is $\Lambda_{\rm sc,min}/M_{H,\min}=1.79$. Two windows are therefore reported: the strong-coupling window $E_B\le E_{B,\max}=6.273\times10^{15}$ GeV and the heavy-mediator window $E_B\lesssim3.100\times10^{15}$ GeV (Figure 5b). **[VERIFIED CONSTRUCTION]** **One loop.** Power counting of the one-loop corrections to $c_2$, $V$ and the portal, with cut-off $\Lambda_{\rm sc,min}$, gives at most $1.3\times10^{-11}$ at $E_B=10^{15}$ GeV and $1.2\times10^{-19}$ at $10^{11}$ GeV (gravitational part $1.5\times10^{-13}$): FP-1 is technically natural in its window.

| E_B [GeV] | Lambda_sc,min/H_B | M_H/H_B | Lambda_DBI/H_B | H_B < M_H <= Lambda_sc | 1-loop max |
|---|---|---|---|---|---|
| 1e+11 | 2507 | 14 | 2.266e+07 | yes | 1.19e-19 |
| 1e+12 | 792.8 | 14 | 2.266e+06 | yes | 1.19e-17 |
| 1e+13 | 250.7 | 14 | 2.266e+05 | yes | 1.19e-15 |
| 1e+14 | 79.28 | 14 | 2.266e+04 | yes | 1.19e-13 |
| 1e+15 | 25.07 | 14 | 2266 | yes | 1.32e-11 |
| 1e+16 | 7.661 | 14 | 226.6 | no | 1.23e-08 |
| 1e+17 | 2.058 | 14 | 22.66 | no | 9.99e-06 |

![Figure 5](figures/fig5_strong_coupling_scales_1loop.png)

**Figure 5.** (a) Strong-coupling scales $\Lambda^{(3)}(t)/H_B$ and $\Lambda^{(4)}(t)/H_B$ at $E_B=10^{15}$ GeV for the tuned DHOST Ia bounce (M8, M9), the canonical cuscuton (M10), B1+K (M11) and FP-1 (M12), against $10H_B$. (b) FP-1 scale ordering against $E_B$: $H_B$, $M_{H,\min}=14.0\,H_B$, $\Lambda_{\rm sc,min}$, $\Lambda_{\rm DBI}$ and the hot-bounce temperature $T_b$; the ordering closes at $3.10\times10^{15}$ GeV, below $E_{B,\max}=6.27\times10^{15}$ GeV, and $T_b>\Lambda_{\rm sc,min}$ makes the bounce cold. Inset: maximal one-loop correction. Panels (a) and (b) use the M12 definition of $\Lambda_{\rm sc}$. (c) M13 definition (minimum over $|t-t_B|\le2$): $\Lambda_{\rm sc,min}$ and $M_{H,\min}$ of FP-1, FP-2 and FP-2b against $E_B$; the ordering closes at $7.09\times10^{14}$, $2.14\times10^{16}$ and $5.48\times10^{16}$ GeV. The two definitions differ by a constant factor (Section 6.6).
### 6.4 FP-2: from the quadratic-order image of M12 to the full nonlinear audit of M13

**[VERIFIED CONSTRUCTION]** Integrating out a heavy scalar coupled to $X$ and to the portal yields FP-2: $P=-X/2+c_2X^2+s_g\sqrt{2c_2\hat\kappa}\,XU$ and $V\supset-\tfrac{\hat\kappa}2U^2$ with $U={\rm sech}^4\phi_c(\Phi-\lambda\phi_c)$; the cross term $XU$ is mandatory and the Adams sign is automatic. At its best point ($\hat\kappa=9.31$, $c_2=16.1$, $\lambda=0.838$, $s_g=+1$) FP-2 is ghost-free and gradient-stable with $c_s^2\in[0.0461,0.9799]$ on $16001\times241$ points, and its basin passed 56 of 60 on one grid. In M12 its cubic and quartic vertices, strong-coupling scales and observational modules were not run, because the $P_{\phi X}$ cross term lay outside the vertex engine; the M12 comparison of B1+K, FP-1 and FP-2 is kept below.

| Item | B1+K (M11) | FP-1 (M12) | FP-2 (M12) |
|---|---|---|---|
| action | reconstructed: V_ek(Phi), mu2(phi_c), V_c(phi_c), Phibar(phi_c) from a chosen a(t) + profiles c_Phi^2(t), Kap(t) | closed form: mu0 sech^4, DBI(L4), -3mu0h0/5 sech^5 - V0 sech(c Phi) - kap/2 sech^6 (Phi - lam phi_c)^2 | closed form: heavy-mediator image -X/2 + c2 X^2 + sg sqrt(2 c2 kap) X U - kap U^2/2 |
| constant parameters | 4 profile constants + 4 reconstructed functions | 7 (mu0, h0, V0, c, L4, kap, lam) + E_B | 8 (mu0, h0, V0, c, c2, kap, lam, sg) + E_B |
| zero-reconstruction | NO (inverse problem) | YES (forward ODE from ekpyrotic initial data) | YES |
| UV / Adams sign | P_XX = beta >= 0 (no completion specified) | DBI (c_Phi <= 1, P_XX > 0) + tree-level heavy-exchange portal sign | Adams sign automatic (P_XX = g_X^2/(M^2 Lam^2)); cross term mandatory |
| basin fraction (all criteria, spec grids) | n/a (single reconstructed trajectory) | 60/60 (801x41: 60/60) | 56/60 (801x41 only) |
| parameter robustness | 36/108 (corrected F_S; published 34) | 105/243 | sg=+1: margin +0.032; sg=-1: margin -0.217 |
| c_s^2 range | [0.0971, 1 - 2.60e-44] | [0.2183, 0.999613] | [0.0461, 0.979884] (verified point, 16001x241; min 1 - c_s^2 at 50 digits 2.01e-02) |
| E_B,max (cubic / quartic) | 1.2378e+16 / 1.3172e+16 GeV | 6.2863e+15 / 6.2735e+15 GeV | not computed (P_phiX outside the vertex engine) |
| S3/S4 principal parts (t_B, Hdot = 0) | 4.5e-46 | 9.4e-53 | n/a |
| 1-loop (power counting) | not audited | E_B=1e+11: max 1.2e-19; E_B=1e+12: max 1.2e-17; E_B=1e+13: max 1.2e-15; E_B=1e+14: max 1.2e-13; E_B=1e+15: max 1.3e-11; E_B=1e+16: max 1.2e-08; E_B=1e+17: max 1.0e-05 | n/a |
| f_NL^equil (super-horizon, t_e -> infinity) | -1.9755 | -1.4667 | n/a |
| plug-in constraint (max over cycles) | 1e+14: 2.8e-12; 1e+15: 3.4e-12 | 1e+14: 1.6e-15 (constraint-exact); 1e+15: 1.5e-15 (constraint-exact) | n/a |
| verdict | SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling kappa(phi_c)(Phi - Phibar(phi_c))^2) passes every criterion; strict B1 and B2[f(phi_c)] are NO-GO theorems | FIRST-PRINCIPLES UPGRADE VERIFIED (FP-1: 7-constant closed-form covariant action, forward integration only) | FP-2 VERIFIED AT QUADRATIC ORDER on the specification grids (G_S, F_S > 0, 0 < c_s^2 < 1 at 50 digits, no fold/cusp) under: sg = sign(g_X g_V) = +1, U = sech^4 phi_c (Phi - lam phi_c) (sech^3 has no GR limit), kap = 9.31 (M_H >= sqrt(kap) H_B = 3.05 H_B), c2 = 16.1, lam = 0.838, h0 = 0.318, V0 = 0.223; S3/S4, Lambda_sc and Part 4 were NOT run for FP-2 (the P_phiX cross term is outside the P(X) vertex engine) |

**[VERIFIED CONSTRUCTION]** **The full nonlinear audit (M13).** M13 extends the vertex engine to a general $P(\phi_c,\Phi,X_\Phi)$ in $\Phi$-comoving gauge, where the cuscuton clock enters a $3\times3$ constraint kernel with one vanishing diagonal entry and the quartic action contains the constraint exchange $-BK^{-1}B$. In heavy-mediator form
$$P=-\frac X2+\frac12\tilde J^2,\qquad\tilde J=\sqrt{2c_2}\,X+s_g\sqrt{\hat\kappa}\,U,$$
the tree-level image of $\mathcal L_{\rm UV}=-X/2-\tfrac12(\partial\chi)^2-\tfrac12M_H^2\chi^2+M_H\chi\tilde J$ on the branch $\chi=\tilde J/M_H$. **[PROVEN THEOREM]** The 15 Faa di Bruno identities of the jet engine and the zero-DOF structure of the kernel hold with residual 0 in SymPy. **[VERIFIED CONSTRUCTION]** The Taylor-mode jets agree with SymPy series to $5.7\times10^{-36}$, the covariant-to-ADM identity holds to $3.1\times10^{-52}$ at 40 digits, and a static audit of 57344 syntax-tree nodes of the final source finds no reconstruction routine. The fiducial constants are those of M12: $\mu_0=1.5$, $h_0=0.3185$, $V_0=0.2226$, $c=5$, $c_2=16.10$, $\hat\kappa=9.310$, $\lambda=0.8381$ and $s_g=+1$, with $c_\Phi^2(t_B)=0.04439$.

**[VERIFIED CONSTRUCTION]** **Stability, subluminality and basin.** On $16001\times241$ points ($|t-t_B|\le20$, $10^{-4}\le k/k_B\le10^2$) FP-2 has $\min G_S=2.1915$, $\min F_S=0.1177$ and $0.0461\le c_s^2\le0.9799$, with 0 ghost, 0 gradient-unstable and 0 superluminal points; the cancellation-free minimum of $1-c_s^2$ at 50 digits is 0.0201. The basin passes 60 of 60 forward initial data on all three grids ($801\times41$, $8001\times121$ and $16001\times241$); the M12 value 56/60 on one grid is superseded (Appendix B). The five-dimensional $\pm25$% box passes 57 of 243 points (23.5%; FP-1: 43.2%). The one-dimensional sweeps (Figure 4e) end in 35 folds of the clock and 0 cusps, and the bisected edges give pass windows 12.4% wide for $\mu_0$ and 16.9% for $h_0$, against 31.2% for $V_0$, the thinnest direction of FP-1 (Figure 6d). **[CONDITIONAL ASSUMPTION]** FP-2 is therefore more finely tuned than FP-1 along one-dimensional directions.

| Model, constant | Fiducial | Bisected pass window | Relative width | Failure below | Failure above | Evaluations |
|---|---|---|---|---|---|---|
| FP-1, $V_0$ | 1.0000 | [0.8424, 1.1541] | 0.3116 | superluminal | window ∣t - t_B∣ <= 20 not reached | 51 |
| FP-2, $h_0$ | 0.3185 | [0.2992, 0.3529] | 0.1686 | ghost/gradient+negative $c_s^2$ | fold (D_c -> 0) | 51 |
| FP-2, $\mu_0$ | 1.5000 | [1.3723, 1.5580] | 0.1238 | fold (D_c -> 0) | ghost/gradient+negative $c_s^2$ | 51 |

**[VERIFIED CONSTRUCTION]** **Vertices, regularity and the Ward identity.** For a test family that contains every $P_{\phi X}$ term of FP-2, the 50-digit covariant finite differences of $S^{(2)}$, $S^{(3)}$ and $S^{(4)}$ (Richardson in $h$ and $h/2$) agree with the extended engine to $\le1.1\times10^{-16}$, unchanged between 192 and 384 Gauss-Legendre nodes. On a 96-node contour at 50 digits the relative principal parts of the cubic and quartic vertices and of the constraint solutions at $t_B$ and at both $\dot H=0$ instants are $\le3.9\times10^{-60}$: there is no pole. The Ward identity for constant $\zeta$ holds to $5.9\times10^{-15}$, the Euler-Lagrange equations hold to $3.3\times10^{-45}$ at 40 digits, and minimal matter is regular ($|{\rm order}|\le1.8\times10^{-4}$).

**[VERIFIED CONSTRUCTION]** **Strong coupling.** M13 defines $E_{B,\max}$ as the bounce scale at which the minimum of $\Lambda_{\rm sc}=\min(\Lambda^{(3)},\Lambda^{(4)})$ over $|t-t_B|\le2$ equals $10H_B$, and applies this one definition to both models (Figure 6b). It gives $E_{B,\max}=1.417\times10^{15}$ GeV for FP-1 and $1.764\times10^{15}$ GeV for FP-2: the large $c_2$ does not narrow the window (FP-2/FP-1 $=1.2454$), and at $E_B=10^{15}$ GeV $\min\Lambda_{\rm sc}/H_B=13.24$ against 11.90. **[CONDITIONAL ASSUMPTION]** At the bounce itself the cut-off is suppressed: $\Lambda^{(3)}(t_B)$ of FP-2 is 0.4111 of that of FP-1, and a criterion imposed at $t_B$ only would give an FP-2/FP-1 window ratio of 0.2244. The window is fixed by the edge $|t-t_B|=2$, where FP-2 is the higher; both readings are reported. On the scale of the M12 definition (Section 6.6) FP-2 reaches $7.536\times10^{15}$ GeV.

| Quantity (one definition for all three models) | FP-1 (same definitions) | FP-2 | FP-2b |
|---|---|---|---|
| $M_{H,\min}/H_B$ | 14.14 | 3.051 | 2.124 |
| $\min\Lambda^{(3)}_{\rm sc}/H_B$ over $\lvert t-t_B\rvert\le2$ at $E_B=10^{15}$ GeV | 11.9 | 13.24 | 14.03 |
| $\min\Lambda^{(4)}_{\rm sc}/H_B$ over $\lvert t-t_B\rvert\le2$ at $E_B=10^{15}$ GeV | 17.76 | 19.61 | 20.94 |
| $E_{B,\max}$, M13 definition (minimum over $\lvert t-t_B\rvert\le2$) [GeV] | 1.417e+15 | 1.764e+15 | 1.982e+15 |
| $E_{B,\max}$, criterion at $t_B$ only [GeV] | 2.943e+16 | 6.604e+15 | 7.276e+15 |
| $E_{B,\max}$, M12 normalisation [GeV] | 6.273e+15 | 7.536e+15 | 8.456e+15 |
| $E_B$ at which $H_B<M_H\le\Lambda_{\rm sc}$ closes [GeV] | 7.089e+14 | 2.135e+16 | 5.484e+16 |
| $R_{4/2}$, supremum | 0.166 | 0.06928 | 0.1035 |
| $R_{4/2}$, pointwise maximum | 1121 | 0.1467 | 0.2076 |
| $\max\chi_H$ [$M_{\rm Pl}$] | 0.007396 | 0.05907 | 0.1084 |
| $\min M_{H,\rm eff}^2/H_B^2$ at $M_H=\Lambda_{\rm sc,min}(10^{15}\,{\rm GeV})$ | -58.26 | 166.1 | 192.4 |
| $\max\epsilon_X=\max 2c_2\lvert X\rvert$ | n/a (DBI completion) | 8.69 | 5.53 |
| $\min K_{\rm UV}=\min(-2P_X)$ | n/a (DBI completion) | 1.036 | 1.025 |

**[CONDITIONAL ASSUMPTION]** **Heavy mediator.** The kept term $\tilde J^2/2$ dominates the first dropped one, $-(\partial\tilde J)^2/(2M_H^4)$: the ratio $R_{4/2}=\dot{\tilde J}^2/(M_H^2\tilde J^2)$ is 0.0693 at its supremum and 0.1467 pointwise. Positivity of $M_{H,\rm eff}^2=M_H^2-\hat\kappa\,{\rm sech}^8\phi_c$ requires $M_H\ge M_{H,\min}=3.0512\,H_B$; at $M_H=\Lambda_{\rm sc,min}$ for $E_B=10^{15}$ GeV the minimum of $M_{H,\rm eff}^2/H_B^2$ is 166.1, and the mediator amplitude stays below $\chi_H=0.0591\,M_{\rm Pl}$. The ordering $H_B<M_H\le\Lambda_{\rm sc}$ holds up to $E_B=2.135\times10^{16}$ GeV, against $7.089\times10^{14}$ GeV for FP-1 under the same definition (Figures 5c and 6a), so the heavy-mediator window of FP-2 contains $E_B=10^{15}$ GeV with $\Lambda_{\rm sc,min}/M_{H,\min}=4.340$ (FP-1: 0.842). The completion has no $X^3$ term at tree level, since $\tilde J$ is linear in $X$, and the radiative one has relative size $1.1\times10^{-9}$. But $\epsilon_X=2c_2|X|$ reaches 8.69: FP-2 is **not** a small-$X$ effective theory, and a DBI-like ultraviolet with $c_3=2c_2^2$ at tree level would make the $X^3$ term larger than the $X^2$ term by $\epsilon_X$. FP-2 is valid in its heavy-mediator completion only. **[VERIFIED CONSTRUCTION]** Above $M_H$ the ultraviolet kinetic function $K_{\rm UV}=1-2\sqrt{2c_2}\,\tilde J=-2P_X$ stays $\ge1.0362$ (identity to $7.1\times10^{-15}$) with $c_{\rm UV}^2=1$: the completion has no ghost and no superluminality.

**[VERIFIED CONSTRUCTION]** **Hessian, one loop, observables and plug-in.** The bare Hessian at the bounce is $V_{\Phi\Phi}(t_B)=-9.27$ and the screened one $m_{\rm eff}^2=0.3333>0$, positive on $t-t_B\in(-1.614,0.402)$. One-loop corrections with cut-off $\Lambda_{\rm sc,min}$ are $\le1.3\times10^{-10}$ at $E_B=10^{15}$ GeV. The tensor integral of FP-2 is 0.0309 of that of FP-1, so its relic tensor ratio, $r=5.6\times10^{-73}$, is smaller still. The in-in equilateral non-Gaussianity, computed with an explicit $i\epsilon$ prescription and Richardson extrapolation $\epsilon\to0$ at CMB scales, is $f_{\rm NL}^{\rm equil}=-2.30$ ($z=0.50$ against Planck). A coupled-constraint forward plug-in passes 20 consecutive cycles and 7 of 7 stress tests with Friedmann constraint $\le1.2\times10^{-14}$. **[CONDITIONAL ASSUMPTION]** The bounce is cold ($T_b/\Lambda_{\min}=65.4$ at $10^{15}$ GeV), and the outer cyclic embedding, the $n_s$ module and the gravitational-wave amplitudes are transferred from M12 through ratios computed in M13.

**[VERIFIED CONSTRUCTION]** **Verdict.** **FP-2 FULL NONLINEAR VERIFIED**: FP-2 passes all 22/22 specification criteria and 66 of 73 scorecard rows (5 CONDITIONAL; the 2 FALSIFIED rows are the inherited Regime A rows, identical for FP-1). **[CONDITIONAL ASSUMPTION]** The verdict is conditional on the heavy-mediator completion, on the cold bounce with delayed reheating, on the transferred outer cycle and on Regime B.

| # | M13 specification criterion (FP-2) | Result |
|---|---|---|
| 1 | zero reconstruction (closed-form action, forward integration) | PASS |
| 2 | ghost-free, gradient-stable, subluminal at 50 digits | PASS |
| 3 | no pole of the constraint determinant | PASS |
| 4 | no fold of the cuscuton clock | PASS |
| 5 | no cusp of the cuscuton clock | PASS |
| 6 | no tachyon at the bounce | PASS |
| 7 | S_3 / S_4 regular (96-node contour) | PASS |
| 8 | covariant 50-digit finite-difference check | PASS |
| 9 | Ward identity of the cubic vertex | PASS |
| 10 | E_B window (E_B,max >= 1e15 GeV) | PASS |
| 11 | E_B window not narrower than FP-1 (M12 window) | PASS |
| 12 | scale ordering H_B < M_H <= Lambda_sc at 1e15 GeV | PASS |
| 13 | heavy mediator: dropped-term ratio $R_{4/2}$ << 1 | PASS |
| 14 | heavy mediator: $M_{H,\rm eff}^2$ >= 0 | PASS |
| 15 | heavy mediator: radiative X^3 << 1 | PASS |
| 16 | heavy mediator: chi_H << 1 | PASS |
| 17 | UV completion luminal and ghost-free | PASS |
| 18 | technically natural (one-loop) | PASS |
| 19 | minimal matter coupling regular | PASS |
| 20 | f_NL^equil within Planck (∣z∣ <= 2) | PASS |
| 21 | 20-cycle plug-in (constraint-exact) | PASS |
| 22 | basin of attraction (forward initial data) | PASS |

### 6.5 FP-2b and the twin comparison

**[VERIFIED CONSTRUCTION]** A search over the FP-2 family in M13 found FP-2b ($c_2=11.219$, $\hat\kappa=4.511$, $\lambda=0.7268$, $h_0=0.3250$, $V_0=0.1892$, the other constants as for FP-2). It is ghost-free and subluminal on the $8001\times121$ grid, its basin passes 20 of 20, it reaches $E_{B,\max}=1.982\times10^{15}$ GeV and it keeps the ordering up to $5.484\times10^{16}$ GeV with $\Lambda_{\rm sc,min}/M_{H,\min}=6.607$ at $10^{15}$ GeV: on these measures it improves on both FP-1 and FP-2. Its $\epsilon_X=5.53$ is still above one. **[CONDITIONAL ASSUMPTION]** FP-2b is a supplementary point found by a search; FP-2 remains the reported fiducial point in every table.

| Quantity | FP-1 (M12) | FP-1 (M13) | FP-2 (M13) | FP-2b (M13) | Note |
|---|---|---|---|---|---|
| min G_S (8001x121) | 3.155 | 3.155 | 2.192 | 2.071 |  |
| min F_S (8001x121) | 3.152 | 3.152 | 0.1177 | 0.05539 |  |
| c_s^2 range (8001x121) | [n/a, 0.9996] | [0.2183, 0.99961284] | [0.04612, 0.97988425] | [0.02343, 0.96724387] |  |
| c_Phi^2(t_B) | n/a | n/a | 0.04439 | 0.07291 |  |
| screened m_eff^2(t_B) (bare V_PhiPhi) | 30.56 | 30.56 (-172.1) | 0.3333 (-9.269) | 1.022 (-4.751) |  |
| thinnest 1D pass window (refined; relative width of the parameter) | V0 1/15 coarse | V0: 0.3116 | mu0: 0.1238 | n/a | fine-tuning measure, not a pass/fail criterion |
| basin (pass / tried) | pass (M12) | n/a | 60/60 | 20/20 |  |
| E_B,max (M13 definition) [GeV] | n/a | 1.417e+15 | 1.764e+15 | 1.982e+15 |  |
| E_B,max (M12 normalisation) [GeV] | 6.273e+15 | 6.273e+15 | 7.536e+15 | 8.456e+15 | M13 values $\times$ (M12/M13 on FP-1) |
| Lambda_min/H_B at 1e15 (cubic, quartic; M13 def.) | 25.07, 28.56 | 11.9, 17.76 | 13.24, 19.61 | 14.03, 20.94 | M12 column in the M12 definition |
| $M_{H,\min}$/H_B | 14 | 14.14 | 3.051 | 2.124 |  |
| E_B where H_B < M_H <= Lambda_sc closes [GeV] (M13 def.) | 3.1e+15 | 7.089e+14 | 2.135e+16 | 5.484e+16 | M12 column in the M12 definition |
| $R_{4/2}$ sup (heavy mediator) | n/a | 0.166 | 0.06928 | 0.1035 |  |
| one-loop max at 1e15 | 1.32e-11 | 6.804e-12 | 1.278e-10 | 1.047e-10 |  |
| f_NL^equil (kappa = 0.003, t_e -> infinity) | -1.467 | 3.19 | -2.3 | -0.07386 | M11/M12 engines vs M13 i-epsilon engine |
| tensor I3 | 0.2873 | 0.2873 | 0.008882 | 0.007596 |  |
| plug-in cycles / stress | 20/7 | 20/7 | 20/7 | n/a |  |
| M12 / M13 scorecard | 62/69 PASS | n/a | 66/73 PASS | n/a |  |

![Figure 6](figures/fig8_fp2_heavy_mediator_audit.png)

**Figure 6.** (a) M13 strong-coupling minima $\min\Lambda^{(3)}_{\rm sc}$ (solid) and $\min\Lambda^{(4)}_{\rm sc}$ (dashed) over $|t-t_B|\le2$ for FP-1, FP-2 and FP-2b against $E_B$, with $M_{H,\min}$ (dotted) and $10H_B$; open circles mark where the ordering $H_B<M_H\le\Lambda_{\rm sc}$ closes. (b) $E_{B,\max}$ under three definitions: the minimum over $|t-t_B|\le2$ (M13), the bounce instant $t_B$ only (hatched), and the M12 normalisation. (c) Heavy-mediator diagnostics at $M_H=M_{H,\min}$: $R_{4/2}$, $\chi_H$, $\epsilon_X$ and $K_{\rm UV}$; $\epsilon_X\ge1$ for FP-2 and FP-2b. (d) Bisected one-dimensional pass windows with their relative widths and the failure class at each edge: $\mu_0$ and $h_0$ of FP-2 against $V_0$ of FP-1.
### 6.6 Reconciliation of M12 and M13

**[VERIFIED CONSTRUCTION]** M13 recomputed FP-1 with an independent engine, because the M12 code is not in the workspace. All 11 background and quadratic-action quantities that were compared agree within tolerance, so any difference sits in the cubic in-in engine and not in the background. Three seams remain and are reported.

1. **[VERIFIED CONSTRUCTION]** **Normalisation of $\Lambda_{\rm sc}$.** The M13 cut-off definition differs from that of M12 by a constant factor: on FP-1 the ratio of the M12 to the M13 value is 4.4378 for $E_{B,\max}^{(3)}$ and 2.3004 for $E_{B,\max}^{(4)}$. Because $\Lambda/H_B\propto E_B^{-1/2}$, the cubic factor must equal the square of the ratio of the cubic cut-offs, 4.4355; it does, to $5.2\times10^{-4}$. Every comparison of FP-1 with FP-2 in this paper uses one definition.
2. **[OPEN LIMIT]** **$f_{\rm NL}^{\rm equil}$ of FP-1.** M12 reported $-1.4667$; the M13 $i\epsilon$ engine gives $3.1901$, a difference of 4.657, or 0.099 Planck standard deviations. The cause cannot be traced without the M12 engine; the leading hypothesis is the regularisation of the initial state (a tanh switch-on did not converge when the initial time was moved, the explicit $i\epsilon$ does). **[VERIFIED CONSTRUCTION]** The observational verdict does not depend on it: against Planck $f_{\rm NL}^{\rm equil}=-26\pm47$ [2] the two FP-1 values give $|z|=0.522$ (M12) and 0.621 (M13) and FP-2 gives 0.504, all PASS; separating the two FP-1 values at $2\sigma$ would need $\sigma\le2.33$. Both FP-1 values are reported with their $z$.
3. **[CONDITIONAL ASSUMPTION]** **Outer cycle.** 21 quantities of the outer cyclic embedding ($\Delta N_{\rm cyc}$, $T_{\rm rh}$, $\lambda_{\rm past}$, Regime A and B, $n_s$ and the gravitational-wave and $N_{\rm eff}$ amplitudes of FP-2) are transferred from M12 and are not recomputed.

| Seam | M12 | M13 | Status |
|---|---|---|---|
| FP-1 background and quadratic action | 11 quantities | independent recomputation | AGREE: 11/11 within tolerance |
| Lambda_sc normalisation, cubic (E3) | E_B,max^(3) of FP-1 = 6.2735e+15 GeV | factor 4.4378; squared Lambda^(3) ratio 4.4355 (rel. 5.2e-04) | one definition used in every comparison |
| Lambda_sc normalisation, quartic (E4) |  | factor 2.3004 | transfers to the M12 scale use E3, E4 |
| E_B,max of FP-2 on the M12 scale |  | 7.5361e+15 GeV (FP-2b 8.4562e+15) | window not narrower than FP-1 |
| f_NL^equil of FP-1 (kappa = 0.003) | -1.4667 (z = 0.522, PASS) | +3.1901 (z = 0.621, PASS) | [OPEN LIMIT] engine difference 4.657 = 0.099 sigma; leading hypothesis H4 (initial-state regularisation) |
| f_NL^equil of FP-2 |  | -2.2996 (z = 0.504, PASS) | Planck verdict PASS |
| Outer cyclic embedding of FP-2 | 21 transferred quantities | direct bounce segment: 20 cycles, 7 stress tests | [CONDITIONAL ASSUMPTION] |
| M14 port of FP-1 and FP-2 |  | x_B of FP-1 to 6.9e-17; c_Phi^2(t_B) of FP-2 to 9.2e-10 | passed |

## 7. Unpolarized 1+1D BKL Spikes and Bounce-Entry Survivability (OH-8; mission M14)

Near a singularity a generic inhomogeneous contraction is expected to become ultralocal and oscillatory [24]; numerical studies of Gowdy spacetimes found spikes, narrow regions whose local dynamics differs from that of their neighbours [37, 38, 39], and an ekpyrotic equation of state $w>1$ suppresses the oscillations and smooths the contraction [40, 41]. Section 2 left OH-8 open beyond the polarized 1+1D case. Mission M14 asks whether unpolarized spikes shrink the smoothed basin of an ekpyrotic contraction with a back-reacting scalar field, and whether the profiles that reach the bounce survive the FP-1 and FP-2 bounces and the CMB bound.

### 7.1 Equations, gauge and exact checks

**[PROVEN THEOREM]** The metric is $T^2$-symmetric,
$$ds^2=-N^2dt^2+e^{2\alpha}d\theta^2+R\left[e^P(dx+Q\,dy)^2+e^{-P}dy^2\right],\qquad R=e^\lambda,$$
and unpolarized for $Q\ne0$. The matter is a scalar with $P_K(X)-V(\Phi)$, $V=-V_0e^{-c\Phi}$, and either a canonical kinetic term $P_K=-X/2$ or the DBI term of FP-1, $P_K=-L_4(\sqrt{1+X/L_4}-1)$ with $c_\Phi^2=1+X/L_4$. The slicing has constant mean curvature, $K=3|H|=3e^\tau$, zero shift and a lapse from the elliptic CMC equation at every Runge-Kutta stage; the variables are normalized by $H$, with $\Sigma^2=\Omega_\sigma$. On the ekpyrotic attractor $x=c/\sqrt6$ and the shear decays as $d\ln\Omega_\sigma/d\tau=12/c^2-2$. All 22 symbolic identities (canonical and DBI field equations, the CMC lapse equation, the constraints, the geometry and the Weyl invariant) have residual 0 in SymPy, and the pointwise check at 40 digits leaves at most $5.94\times10^{-60}$ over 16 points. **[VERIFIED CONSTRUCTION]** The system is integrated with fourth-order finite differences, Kreiss-Oliger dissipation and RK4 over a contraction window $\Delta\tau=20$; the constraints are monitored, not projected. Every initial-data set solves both constraints (maxima $2.75\times10^{-15}$ and $1.53\times10^{-14}$); during free evolution they reach $3.26\times10^{-3}$ and $1.65\times10^{-1}$, which is reported and not used as a gate. A run is smoothed (GS) if $\max_\theta\Omega_\sigma<10^{-4}$ at bounce entry, spike-punctured (SP) if at least 95% of the volume is suppressed but not every pixel, Kasner-trapped (KT) if at least half of the volume keeps $\Omega_\sigma\ge0.3$, and PARTIAL otherwise.

### 7.2 Benchmarks 1A, 1B and 1C

**[VERIFIED CONSTRUCTION]** **1A**, the homogeneous limit, agrees with an ODE integration (DOP853) to $1.43\times10^{-13}$. **1C**, a vacuum unpolarized spike, forms and persists: at $N=2048$ the spike point keeps $v(\theta^*)=1.4914>1$ while the velocity elsewhere bounces to $2-v$ (maximum 0.5277 outside the spike, median residual of the bounce law 0.0324), with spike height 4.256; halving the time step changes the height by $3.9\times10^{-10}$ (Figure 7a). **[CONDITIONAL ASSUMPTION]** **1B does not reproduce the polarized edges of Phase 3.** For the polarized $c=4$ benchmark the edge of 100-fold suppression depends on the window: it is 0.372 for $\Delta\tau=4$, 0.897 for $\Delta\tau=8$ and 0.943 for $\Delta\tau=20$, and no amplitude reaches it for $\Delta\tau=2$, where the best suppression is of the order of the attractor rate $e^{\Delta\tau(12/c^2-2)}$. The Phase 3 edge 0.263 used another time variable and window and is not reproduced. No run reaches a Kasner-trapped volume fraction of one half, so the Phase 3 trapped edge $\ge0.96$ is not reproduced either; with a worst-pixel definition ($\max\Omega_\sigma\ge0.3$) the edge is 0.9488, within 0.03 of Phase 3. Both 1B criteria are reported as failed.

### 7.3 The unpolarized phase diagram

**[VERIFIED CONSTRUCTION]** Three families of unpolarized data were evolved (218 of 238 runs; the others cannot satisfy the momentum constraint and are recorded as infeasible): U1, multi-mode unpolarized gravitational waves with $f_Q=1$ or $2$ ($f_Q=0$ is polarized); U2, a formed spike with $Q_\theta(\theta^*)=0$ and $v(\theta^*)>1$; and U3, an inhomogeneous scalar field, limited by the shear floor that the momentum constraint imposes on the flux $x\Phi'$. Bisection of the GS edge (Figure 7b) gives at $c=4$ 0.9418 for polarized data against 0.9219 and 0.9282 for U1 and 0.9373 for U2; at $c=5$ the polarized edge lies above the scanned range ($\ge0.98$), against 0.9612 and 0.9684 for U1. **[VERIFIED CONSTRUCTION]** The unpolarized basin is therefore smaller: the GS edge moves by $-0.0116$ to $-0.0199$ in $\Omega_{\sigma,0}$, beyond the tolerance 0.01; at $c=5$ these shifts are lower bounds.

| $c$ | Polarized | U1, $f_Q=1$ | U1, $f_Q=2$ | U2 | Shift of U1 against polarized ($f_Q=1$; $f_Q=2$) |
|---|---|---|---|---|---|
| 4 | 0.9418 | 0.9219 | 0.9282 | 0.9373 | -0.0199; -0.0137 |
| 5 | >= 0.98 (above the grid) | 0.9612 | 0.9684 | >= 0.95 (above the grid) | -0.0188 (bound); -0.0116 (bound) |

**[VERIFIED CONSTRUCTION]** **Spike-punctured runs.** 24 runs are spike-punctured with an apex that stays Kasner-like ($\Omega_\sigma(\theta^*)\ge0.3$): 19 unpolarized and 5 polarized, and the first SP amplitude on the U1 grid is the same with and without polarization (0.95 at $c=4$, 0.98 at $c=5$). For 19 of the 19 unpolarized SP runs the apex stays Kasner-trapped also in an ultralocal evolution without spatial gradients, and for 0 is it trapped because of the gradient: the SP apices are pixels outside the basin of the homogeneous attractor, not structures created by the spike. The ultralocal Bianchi I classification agrees with the PDE in 212 of 218 runs (97.2%). The specific effect of unpolarized data is the shift of the GS edge. **[VERIFIED CONSTRUCTION]** **DBI.** With the DBI kinetic term of FP-1 at $|X|/L_4=0.5$ the ratio of the maximal shear to that of the canonical run lies in $[1.0000,1.0721]$, against decision thresholds of 0.5 (helps) and 2 (worsens): **NO SIGNIFICANT DIFFERENCE**.

### 7.4 Convergence and its limits

**[VERIFIED CONSTRUCTION]** Two runs were repeated at $N=256$, 512, 1024 and 2048 and with the time step halved (Figure 7c, inset). Case A, a near-critical U1 run at $c=5$ ($\Omega_{\sigma,0}=0.9612$), is SP at $N=256$ and GS at every finer grid; its momentum-constraint norm converges at order 3.96 (range 3.92 to 4.13 over the norms) before reaching the round-off and time-step floor. Case B ($\Omega_{\sigma,0}=0.98$) is SP at every resolution, and its constraint norms do not converge (orders between $-0.58$ and 0.37). **[CONDITIONAL ASSUMPTION]** Fourth-order convergence is demonstrated in the smoothed regime only; in the spike-punctured regime the constraint violation is resolution-limited, and the pre-registered criterion (order $\ge3$ for both cases) fails. The orders are listed in Appendix C.

### 7.5 Bounce-entry survivability of FP-1 and FP-2

**[VERIFIED CONSTRUCTION]** The forward models of FP-1 and FP-2 were ported from M13 and checked against it (bounce position of FP-1 to $6.9\times10^{-17}$, $c_\Phi^2(t_B)$ of FP-2 to $9.2\times10^{-10}$). Every pixel of a late-contraction profile then crosses a homogeneous FP-1 or FP-2 bounce on its own (separate universe), with its shear, its gradient energy (as radiation or as stiff matter) and its field offset as entry data. All pixels of the smoothed profile (GS), of the near-critical unpolarized profiles (NC, with and without DBI) and of the U2 profile at 0.95 cross both bounces; the non-smoothed reference profile (NONGS) contains Kasner-like pixels, and its worst pixel ends in a fold of the clock (FP-1) or an integration failure (FP-2).

| Profile | $N$ | Pixels mapped | max $\Omega_\sigma$ at entry | max $\Omega_{\rm grad}$ at entry | max $\beta$ | $\lvert\beta\rvert$ below the CMB bound |
|---|---|---|---|---|---|---|
| GS (smoothed) | 512 | 34 | 8.789e-13 | 5.191e-17 | 9.825e-13 | yes |
| NC (near-critical U1) | 512 | 33 | 8.863e-05 | 2.458e-09 | 9.917e-09 | no |
| NC (near-critical U1, DBI) | 512 | 33 | 9.501e-05 | 2.517e-09 | 1.047e-08 | no |
| NONGS (reference, not smoothed) | 512 | 35 | 9.519e-01 | 9.247e-05 | 2.559e-07 | no |
| U2 at 0.95 | 512 | 32 | 4.823e-12 | 1.032e-15 | 2.302e-12 | yes |

**[CONDITIONAL ASSUMPTION]** **CMB bound.** With the conditional proxy $\beta:=\Sigma(t_B+20)$ for the anisotropy carried through the bounce, the bound $|\beta|<4.49\times10^{-9}$ requires a bounce-entry shear $\Omega_{\sigma,\rm entry}<3.33\times10^{-5}$ for FP-1 and $1.84\times10^{-5}$ for FP-2. The GS profile has $\beta=9.83\times10^{-13}$, but the near-critical unpolarized profiles, although smoothed by the $10^{-4}$ criterion, reach $\beta=9.92\times10^{-9}$ and $1.05\times10^{-8}$, above the bound: a smoothed entry is not the same as a CMB-safe one. Their e-fold scatter across the bounce, $|\delta(\Delta\ln a)|=1.73\times10^{-3}$ (GS: $6.66\times10^{-8}$), also exceeds the curvature-perturbation scale $10^{-5}$. **[VERIFIED CONSTRUCTION]** Bisecting the largest initial amplitude for which a profile survives both the bounce and the CMB bound gives $\Omega_\sigma^{\rm crit,bounce}=0.9813$ for polarized data at $c=5$, 0.9611 for U1 and 0.9788 for U2 (also with DBI), identical for FP-1 and FP-2: unpolarized data lower it by 0.0202. Local bounce failure (a fold, a cusp, superluminality or an integration failure) sets in at 0.9632 for U1, 0.0021 above its critical amplitude, while polarized and U2 data show none up to the largest amplitudes tested (0.98 and 0.95). **[VERIFIED CONSTRUCTION]** As a 3+1D cross-check, ultralocal Bianchi IX with ekpyrosis at $c=5$ and the corrected P2-D1 walls smooths 200 of 200 initial data, none trapped (symbolic wall identities with residual 0).

| Family | Amplitude | $\Omega_\sigma^{\rm crit,bounce}$ (FP-1 = FP-2) | Bisection bracket | Status | Onset of local bounce failure |
|---|---|---|---|---|---|
| polarized ($c=5$) | $\Omega_{\sigma,0}$ | 0.9813 | [0.9808, 0.9817] | bisected | none up to 0.98 (lower bound) |
| U1 ($c=5$, $f_Q=1$) | $\Omega_{\sigma,0}$ | 0.9611 | [0.9606, 0.9615] | bisected | 0.9632 (bracket [0.96310, 0.96325]) |
| U2 ($c=5$, $v=1.5$) | $\Omega_\sigma(\theta^*)$ | 0.9788 | [0.9785, 0.9791] | bisected | none up to 0.95 (lower bound) |
| U2 ($c=5$, $v=1.5$, DBI) | $\Omega_\sigma(\theta^*)$ | 0.9788 | [0.9785, 0.9791] | bisected | not scanned |

![Figure 7](figures/fig9_oh8_unpolarized_bkl_and_bounce.png)

**Figure 7.** (a) Benchmark 1C: convergence of the vacuum unpolarized spike with resolution ($N=256$ to $2048$, reference slope $N^{-4}$); at $N=2048$ the spike keeps $v(\theta^*)>1$, and halving the time step changes its height by less than $10^{-9}$. (b) Phase boundaries in the initial shear fraction $\Omega_{\sigma,0}$ for polarized, U1 ($f_Q=1,2$) and U2 data at $c=4$ and $c=5$: GS edges (circles, with the unpolarized shifts $\Delta$ in the row labels), critical bounce amplitudes $\Omega_\sigma^{\rm crit,bounce}$ (diamonds) and the onset of local bounce failure (triangles; lower bounds where no failure occurs), offset vertically within each row for legibility. (c) Bounce-entry anisotropy $\beta$ against the entry shear $\Omega_{\sigma,\rm entry}$ for FP-1 and FP-2 with the CMB bound and the critical entry values, and the pixel-map profiles; inset: momentum-constraint convergence of case A (smoothed, order close to 4) against case B (spike-punctured, no convergence).
### 7.6 Verdict and claim scope

**[VERIFIED CONSTRUCTION]** The M14 verdict is **UNPOLARIZED SPIKE OBSTRUCTION / REDUCED BASIN**, with 10/19 scorecard criteria passed; every failed criterion is reported. **[CONDITIONAL ASSUMPTION]** The verdict depends on the CMB proxy $\beta$, on the classification window $\Delta\tau=20$, on the constraint-satisfying initial-data families U1, U2 and U3, and on the convergence of the smoothed regime only. OH-8 therefore changes from “1+1D polarized closed” (v2.0) to **1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL** (SP obstruction above $\Omega_\sigma\simeq0.961$; 3+1D unpolarized open). **[OPEN LIMIT]** The result is a 1+1D, $T^2$-symmetric one and not a proof about 3+1D BKL dynamics: the 3D twist and colliding spikes are not covered, and the transfer of the bounce-entry anisotropy to last scattering is not computed.

| # | M14 criterion | Result | Note |
|---|---|---|---|
| 1 | SymPy residual 0 (all identities, canonical + DBI + geometry + Weyl) | PASS |  |
| 2 | 40-digit pointwise check < 1e-38 | PASS |  |
| 3 | Benchmark 1A homogeneous limit rel. diff < 1e-10 | PASS |  |
| 4 | Benchmark 1B polarized suppression boundary: Phase 3 value 0.263 reproduced at some window $\Delta\tau\in[2,20]$ | FAIL | window-dependent (>= $100\times$ suppression) |
| 5 | Benchmark 1B polarized Kasner-trapped threshold (f_K >= 0.5) vs Phase 3 ($\lvert\Delta\rvert$ <= 0.03) | FAIL | Phase 3: 0.96; worst-pixel definition (max Omega_sigma >= 0.3): 0.9488, $\lvert\Delta\rvert$ <= 0.03: yes |
| 6 | Benchmark 1C vacuum unpolarized spike ($v^*>1$ kept, $v\to2-v$ elsewhere) | PASS |  |
| 7 | 4-resolution convergence of $\max_t\lVert\mathcal H\rVert_2$, $\max_t\lVert\mathcal M\rVert_2$ (order >= 3 above the round-off / time-step floor) | FAIL | case A: class SP/GS/GS/GS, $\max\Sigma^2$ at $\Delta\tau=20$ rel. diff N1024/N2048 2.9e-02, $\max_t\lvert\mathcal M\rvert_\infty$ finest/coarsest 0.00049; case B: class SP/SP/SP/SP, $\max\Sigma^2$ at $\Delta\tau=20$ rel. diff N1024/N2048 2.2e-09, $\max_t\lvert\mathcal M\rvert_\infty$ finest/coarsest 1.6 |
| 8 | Initial data constraint-consistent (< 1e-11) | PASS |  |
| 9 | Free-evolution constraints monitored (no projection), $\max\lvert\mathcal H\rvert_\infty$, $\max\lvert\mathcal M\rvert_\infty$ | PASS | reported, not a pass/fail gate |
| 10 | Unpolarized GS basin not reduced vs polarized (tolerance 0.01) | FAIL |  |
| 11 | No spec-literal spike-punctured unpolarized run (apex Omega_sigma >= 0.3 or curvature not suppressed) | FAIL | weak SP (1e-4 <= max < 0.3, curvature suppressed): 0 |
| 12 | Spike-punctured apex not caused by spikes / gradients (unpolarized SP apex also Kasner-trapped ultralocally) | PASS | first SP amplitude on the U1 grid: polarized at $c=4$ 0.95, U1 at $c=4$ 0.95, polarized at $c=5$ 0.98, U1 at $c=5$ 0.98 |
| 13 | DBI comparison (c = 5) | PASS | reported |
| 14 | FP-1 & FP-2: every pixel of the GS / near-critical profiles crosses the bounce | PASS |  |
| 15 | Worst spike pixel: no local fold / cusp / superluminality (all mapped cases) | FAIL |  |
| 16 | CMB $\lvert\beta\rvert<4.5\times10^{-9}$ for the GS / near-critical profiles | FAIL | non-GS reference profile: NONGS 2.559e-07 |
| 17 | Spike apex vs background e-folds $\lvert\delta(\Delta\ln a)\rvert$ < 1e-5 (GS / near-critical profiles) | FAIL | curvature-perturbation scale 1e-5 |
| 18 | 3+1D honesty: 1+1D + ultralocal Bianchi IX do not capture 3D twists or colliding spikes | PASS | stated |
| 19 | Local bounce failure not over a wider amplitude range than polarized (onset of fold / cusp / superluminality) | FAIL | onset bisection: polarized 0.9800 (lower bound) vs unpolarized U1 ($c=5$, $f_Q=1$) 0.9632 (onset), U2 ($c=5$, $v=1.5$) 0.9500 (lower bound) |

## 8. Cycles, Plug-In, Hessian Screening and the BGV Trade-Off (OH-7; missions M9-M12)

Ekpyrotic contraction [26] in a cyclic setting [27] is integrated over many cycles; Tolman's entropy argument [29] and the Borde-Guth-Vilenkin theorem [28] govern its past.

**[VERIFIED CONSTRUCTION]** **Forward plug-in.** The full nonlinear $(a,\Phi,\phi_c)$ system of FP-1 was integrated through 20 consecutive cycles at $E_B=10^{15}$ GeV with their actual entry states, plus 7 stress tests with shear and radiation fractions up to 0.3. Every cycle bounces, the clock velocity stays in $\dot\phi_c\in[0.0285,2.53]$ (no cusp, no fold), and the Friedmann constraint stays below $1.5\times10^{-15}$ (DOP853) and $1.8\times10^{-15}$ (Radau); the integrators agree on $\Delta\ln a$ to $3.5\times10^{-13}$. **[CONDITIONAL ASSUMPTION]** These numbers use the constraint-exact form. A free integration of all four equations, monitoring the constraint, drifts to $6.8\times10^{-8}$ relative to $3H^2$ (an absolute $1.6\times10^{-11}$ in units of the bounce energy), round-off amplified by the stiff portal during kination; it is kept as a cross-check (Appendix B).

**[VERIFIED CONSTRUCTION]** **Hessian screening.** The bare Hessian of the potential is tachyonic at the bounce, $V_{\Phi\Phi}(t_B)=-172.1$. Because $\phi_c$ is a constraint field, the physical curvature is the screened Hessian on the constraint surface, $m_{\rm eff}^2=V_{\Phi\Phi}+V_{\phi\Phi}^2/C_\phi=30.56>0$ at $t_B$, positive on $t-t_B\in(-0.224,0.317)$ (Figure 8a). Outside it $m_{\rm eff}^2<0$ at no more than 0.99997 of the curvature of the scaling attractor: the time-shift direction of the ekpyrotic solution, not a new instability, since the only scalar mode $\zeta$ has $G_S,F_S>0$.

**[VERIFIED CONSTRUCTION]** **Cycles.** At $E_B=10^{15}$ GeV each cycle has $\Delta N_{\rm cyc}=63.18$ e-folds (cycle-to-cycle spread $2.8\times10^{-12}$), $\ln(aH)$ growth 105.2 per contraction, shear suppression $\ln\Omega_\sigma=-173.9$, a period of 208.3 Gyr and an outer constraint $\le5.2\times10^{-12}$. Because $T_b/\Lambda_{\min}=34.6>1$ the bounce cannot be hot: **[CONDITIONAL ASSUMPTION]** it is a **cold bounce with delayed reheating**, $T_{\rm rh}/\Lambda_{\min}=0.420$. Late-time deviations from general relativity are bounded by $10^{-103.7}$ today, so the PPN and WEP parameters predict $0$ (the GR value).

**[VERIFIED CONSTRUCTION]** **Regime A against Regime B.** Without net expansion per cycle (Regime A, $\Delta N_{\rm cyc}=0$), Tolman radiation and stimulated gravitational-wave growth destroy the bounce after $m=28$ cycles at $E_B=10^{15}$ GeV (7 at $10^{14}$ GeV): Regime A is FALSIFIED. With net expansion (Regime B) the accumulated spectrum reaches a steady state $\Omega_{\rm GW}^\infty h^2=6.78\times10^{-17}$ for $\Delta N_{\rm cyc}\ge\Delta N_{\min}=0.391$ (GW part 0.153, Tolman part 0.391), far below the BBN ceiling. **[CONDITIONAL ASSUMPTION]** **BGV price.** Net expansion makes the average Hubble rate positive, so the past null affine length is finite: $\lambda_{\rm past}=1.24\times10^{49}$ s at the actual $\Delta N_{\rm cyc}$ and $3.83\times10^{49}$ s at $\Delta N_{\min}$. The Regime B cycle is past-incomplete; the proper time into the past is infinite but null geodesics are not complete. This is the OH-7 dilemma in its final form.

![Figure 8](figures/fig6_fp1_cyclic_hessian_bgv.png)

**Figure 8.** (a) FP-1 forward plug-in at $E_B=10^{15}$ GeV: $\dot\phi_c$ per cycle (filled: 20 cycles; open: stress tests), the Friedmann constraint (DOP853 and Radau), and the bare against the screened Hessian of the potential through the bounce. (b) Regime A growth of the stimulated spectrum and destruction of the bounce; Regime B steady state $\Omega_{\rm GW}^\infty h^2$ against $\Delta N_{\rm cyc}$ with $\Delta N_{\min}$ and the BGV affine length $\lambda_{\rm past}(\Delta N_{\rm cyc})$.
## 9. Grand Observational Confrontation (2026) and Decisive Tests

### 9.1 Six-way comparison

The six constructions are compared on the quantities that decided each audit. M10 to M13 share the bounded cyclic embedding, so their cyclic numbers coincide where the same module is used; the FP-2 column is the fiducial point of M13.

| Item | LQC (M6/M7) | DHOST Ia (M8/M9) | Cuscuton (M10) | B1+K (M11) | FP-1 (M12) | FP-2 (M13) |
|---|---|---|---|---|---|---|
| bounce mechanism | polymer (holonomy) Friedmann | DHOST Ia braiding (gamma-crossing) | zero-DOF cuscuton | cuscuton + non-canonical Phi + coupling | cuscuton + DBI Phi + portal (closed form) | cuscuton + heavy-mediator Phi + portal (closed form) |
| action | effective minisuperspace | reconstructed functions | reconstructed background | reconstructed: V_ek(Phi), mu2(phi_c), V_c(phi_c), Phibar(phi_c) from a chosen a(t) + profiles c_Phi^2(t), Kap(t) | closed form: mu0 sech^4, DBI(L4), -3mu0h0/5 sech^5 - V0 sech(c Phi) - kap/2 sech^6 (Phi - lam phi_c)^2 | closed form: heavy-mediator image of FP-1 (P_phiX cross term, 8 constants) |
| zero-reconstruction | n/a | NO | NO | NO (inverse problem) | YES (forward ODE from ekpyrotic initial data) | YES (M13 audit CLEAN) |
| c_s^2 range | n/a (tensor audit) | 1 (c_s = c_T = 1) | [0.200, 3.103] superluminal | [0.0971, 1 - 2.60e-44] | [0.2183, 0.999613] | [0.0461, 0.979884] (FP-2b [0.0234, 0.9672]) |
| E_B,max [GeV] | <= 1.09e+18 (P_T <= 1e-2) | 1.44e+15 | 9.90e+15 | 1.238e+16 | 6.273e+15 | 7.536e+15 (FP-2b 8.456e+15) |
| S3/S4 at the bounce | n/a | quartic pole (floor 1.8e-07) | analytic | analytic (4.5e-46) | analytic (9.4e-53, 96 nodes) | analytic (3.9e-60, 96 nodes) |
| UV status | polymer quantisation | no completion specified | no completion specified | P_XX >= 0 (no completion specified) | DBI (c_Phi <= 1) | heavy mediator required (eps_X = 8.69 >= 1) |
| minimal matter | n/a | simple pole at t_gamma | regular | REGULAR | REGULAR | REGULAR |
| f_NL^equil (t_e -> infinity) | n/a | 29.918 | -2.189 | -1.9755 | -1.4667 | -2.2996 (FP-2b -0.0739) |
| basin / robustness | n/a | n/a | n/a | 36/108 (corrected; published 34) | basin 60/60; robustness 105/243 | basin 60/60 (FP-2b 20/20); 5D box 57/243 |
| OH-8 (1+1D unpolarized spikes) | not mapped | not mapped | not mapped | not mapped | every GS pixel bounces; entry Omega_sigma < 3.33e-05 | every GS pixel bounces; entry Omega_sigma < 1.84e-05 |
| N_eff z (Planck) | +72.1 FALSIFIED | +0.32 | +0.32 | +0.32 | +0.32 | +0.32 |
| verdict | FALSIFIED (BBN, back-reaction) | FALSIFIED (quartic pole) | FALSIFIED (superluminal) | escape (reconstructed) | VERIFIED (first principles) | VERIFIED (heavy-mediator completion; 22/22, conditional) |

### 9.2 z-scores against the 2026 benchmarks

Each row applies the rule $|z|\le2$ PASS, $2<|z|\le5$ TENSION, $|z|>5$ FALSIFIED (56 PASS, 1 TENSION, 3 FALSIFIED out of 60: the 48 rows of v2.0, 11 rows of FP-2 and the M13 value of $f_{\rm NL}^{\rm equil}$ for FP-1; Figure 9a). **[VERIFIED CONSTRUCTION]** The PPN and WEP rows of every sub-Planckian construction predict $0$ (the GR value), giving $z=-0.91$, $0.53$ and $0.55$ for $\gamma-1$, $\beta-1$ and $\eta$. The electroweak $\rho_0$ row is common to all constructions ($z=-1.90$). The only TENSION is the DHOST $n_s$ against Planck ($z=2.24$, the entropic tilt being fitted to P-ACT-LB); the three FALSIFIED rows are the LQC tilt ($z=680$) and $N_{\rm eff}$ ($z=72.1$, $95.2$). **[CONDITIONAL ASSUMPTION]** The $n_s$ rows of the cuscuton family are fits of the entropic spectator and are not predictions. FP-1 has $\max|z|=1.42$ and FP-2 $\max|z|=1.42$ over their prediction rows; FP-2 inherits the fitted $n_s$ rows of the cuscuton family.

| Group | Observable | Model | Prediction | Observation | z | Kind | Status |
|---|---|---|---|---|---|---|---|
| Gravity/PPN/WEP | PPN gamma - 1 | DHOST Ia (M8/M9) | 0 | 2.1e-05 +- 2.3e-05 | -0.91 | prediction | PASS |
| Gravity/PPN/WEP | PPN beta - 1 | DHOST Ia (M8/M9) | 0 | -4.1e-05 +- 7.8e-05 | +0.53 | prediction | PASS |
| Gravity/PPN/WEP | WEP eta | DHOST Ia (M8/M9) | 0 | -1.5e-15 +- 2.7e-15 | +0.55 | prediction | PASS |
| Gravity/PPN/WEP | PPN gamma - 1 | cuscuton (M10) | 0 | 2.1e-05 +- 2.3e-05 | -0.91 | prediction | PASS |
| Gravity/PPN/WEP | PPN beta - 1 | cuscuton (M10) | 0 | -4.1e-05 +- 7.8e-05 | +0.53 | prediction | PASS |
| Gravity/PPN/WEP | WEP eta | cuscuton (M10) | 0 | -1.5e-15 +- 2.7e-15 | +0.55 | prediction | PASS |
| Gravity/PPN/WEP | PPN gamma - 1 | B1+K (M11) | 0 | 2.1e-05 +- 2.3e-05 | -0.91 | prediction | PASS |
| Gravity/PPN/WEP | PPN beta - 1 | B1+K (M11) | 0 | -4.1e-05 +- 7.8e-05 | +0.53 | prediction | PASS |
| Gravity/PPN/WEP | WEP eta | B1+K (M11) | 0 | -1.5e-15 +- 2.7e-15 | +0.55 | prediction | PASS |
| Gravity/PPN/WEP | PPN gamma - 1 | FP-1 (M12) | 0 | 2.1e-05 +- 2.3e-05 | -0.91 | prediction | PASS |
| Gravity/PPN/WEP | PPN beta - 1 | FP-1 (M12) | 0 | -4.1e-05 +- 7.8e-05 | +0.53 | prediction | PASS |
| Gravity/PPN/WEP | WEP eta | FP-1 (M12) | 0 | -1.5e-15 +- 2.7e-15 | +0.55 | prediction | PASS |
| EW | rho_0 (custodial) | all (SM sector) | 1 | 1 +- 0.0002 | -1.90 | prediction | PASS |
| CMB | n_s (P-ACT-LB) | LQC (M6/M7) | 3.286 | 0.9743 +- 0.0034 | +679.82 | prediction | FALSIFIED |
| CMB | n_s (P-ACT-LB) | DHOST Ia (M8/M9) | 0.9743 | 0.9743 +- 0.0034 | -0.00 | fit | PASS |
| CMB | n_s (Planck 2018) | DHOST Ia (M8/M9) | 0.9743 | 0.9649 +- 0.0042 | +2.24 | prediction | TENSION |
| CMB | n_s (P-ACT-LB) | cuscuton (M10) | 0.9743 | 0.9743 +- 0.0034 | -0.00 | fit | PASS |
| CMB | n_s (Planck 2018) | cuscuton (M10) | 0.9649 | 0.9649 +- 0.0042 | -0.00 | fit | PASS |
| CMB | n_s (P-ACT-LB) | B1+K (M11) | 0.9743 | 0.9743 +- 0.0034 | -0.00 | fit | PASS |
| CMB | n_s (Planck 2018) | B1+K (M11) | 0.9649 | 0.9649 +- 0.0042 | -0.00 | fit | PASS |
| CMB | n_s (P-ACT-LB) | FP-1 (M12) | 0.9743 | 0.9743 +- 0.0034 | -0.00 | fit | PASS |
| CMB | n_s (Planck 2018) | FP-1 (M12) | 0.9649 | 0.9649 +- 0.0042 | -0.00 | fit | PASS |
| CMB | alpha_s (P-ACT-LB) | DHOST Ia (M8/M9) | 0 | 0.0062 +- 0.0052 | -1.19 | prediction | PASS |
| CMB | alpha_s (Planck 2018) | DHOST Ia (M8/M9) | 0 | -0.0045 +- 0.0067 | +0.67 | prediction | PASS |
| CMB | f_NL^local | DHOST Ia (M8/M9) | -1.25 | -0.9 +- 5.1 | -0.07 | prediction | PASS |
| CMB | alpha_s (P-ACT-LB) | cuscuton (M10) | 0 | 0.0062 +- 0.0052 | -1.19 | prediction | PASS |
| CMB | alpha_s (Planck 2018) | cuscuton (M10) | 0 | -0.0045 +- 0.0067 | +0.67 | prediction | PASS |
| CMB | f_NL^local | cuscuton (M10) | -1.25 | -0.9 +- 5.1 | -0.07 | prediction | PASS |
| CMB | alpha_s (P-ACT-LB) | B1+K (M11) | 0 | 0.0062 +- 0.0052 | -1.19 | prediction | PASS |
| CMB | alpha_s (Planck 2018) | B1+K (M11) | 0 | -0.0045 +- 0.0067 | +0.67 | prediction | PASS |
| CMB | f_NL^local | B1+K (M11) | -1.25 | -0.9 +- 5.1 | -0.07 | prediction | PASS |
| CMB | alpha_s (P-ACT-LB) | FP-1 (M12) | 0 | 0.0062 +- 0.0052 | -1.19 | prediction | PASS |
| CMB | alpha_s (Planck 2018) | FP-1 (M12) | 0 | -0.0045 +- 0.0067 | +0.67 | prediction | PASS |
| CMB | f_NL^local | FP-1 (M12) | -1.25 | -0.9 +- 5.1 | -0.07 | prediction | PASS |
| CMB | f_NL^equil | DHOST Ia (M8/M9) | 29.92 | -26 +- 47 | +1.19 | prediction | PASS |
| CMB | f_NL^equil | cuscuton (M10) | -2.189 | -26 +- 47 | +0.51 | prediction | PASS |
| CMB | f_NL^equil | B1+K (M11) | -1.975 | -26 +- 47 | +0.51 | prediction | PASS |
| CMB | f_NL^equil | FP-1 (M12) | -1.467 | -26 +- 47 | +0.52 | prediction | PASS |
| N_eff | N_eff (Planck 2018) | LQC (M6/M7) | 15.24 | 2.99 +- 0.17 | +72.05 | prediction | FALSIFIED |
| N_eff | N_eff (P-ACT-LB 2025) | LQC (M6/M7) | 15.24 | 2.86 +- 0.13 | +95.22 | prediction | FALSIFIED |
| N_eff | N_eff (Planck 2018) | DHOST Ia (M8/M9) | 3.044 | 2.99 +- 0.17 | +0.32 | prediction | PASS |
| N_eff | N_eff (P-ACT-LB 2025) | DHOST Ia (M8/M9) | 3.044 | 2.86 +- 0.13 | +1.42 | prediction | PASS |
| N_eff | N_eff (Planck 2018) | cuscuton (M10) | 3.044 | 2.99 +- 0.17 | +0.32 | prediction | PASS |
| N_eff | N_eff (P-ACT-LB 2025) | cuscuton (M10) | 3.044 | 2.86 +- 0.13 | +1.42 | prediction | PASS |
| N_eff | N_eff (Planck 2018) | B1+K (M11) | 3.044 | 2.99 +- 0.17 | +0.32 | prediction | PASS |
| N_eff | N_eff (P-ACT-LB 2025) | B1+K (M11) | 3.044 | 2.86 +- 0.13 | +1.42 | prediction | PASS |
| N_eff | N_eff (Planck 2018) | FP-1 (M12) | 3.044 | 2.99 +- 0.17 | +0.32 | prediction | PASS |
| N_eff | N_eff (P-ACT-LB 2025) | FP-1 (M12) | 3.044 | 2.86 +- 0.13 | +1.42 | prediction | PASS |
| CMB | n_s (P-ACT-LB) | FP-2 (M13) | 0.9743 | 0.9743 +- 0.0034 | -0.00 | fit | PASS |
| CMB | n_s (Planck 2018) | FP-2 (M13) | 0.9649 | 0.9649 +- 0.0042 | -0.00 | fit | PASS |
| CMB | alpha_s (P-ACT-LB) | FP-2 (M13) | 0 | 0.0062 +- 0.0052 | -1.19 | prediction | PASS |
| CMB | alpha_s (Planck 2018) | FP-2 (M13) | 0 | -0.0045 +- 0.0067 | +0.67 | prediction | PASS |
| CMB | f_NL^local | FP-2 (M13) | -1.25 | -0.9 +- 5.1 | -0.07 | prediction | PASS |
| CMB | f_NL^equil | FP-2 (M13) | -2.3 | -26 +- 47 | +0.50 | prediction | PASS |
| CMB | f_NL^equil | FP-1 (M13 recomputed) | 3.19 | -26 +- 47 | +0.62 | prediction | PASS |
| Gravity/PPN/WEP | PPN gamma - 1 | FP-2 (M13) | 0 | 2.1e-05 +- 2.3e-05 | -0.91 | prediction | PASS |
| Gravity/PPN/WEP | PPN beta - 1 | FP-2 (M13) | 0 | -4.1e-05 +- 7.8e-05 | +0.53 | prediction | PASS |
| Gravity/PPN/WEP | WEP eta | FP-2 (M13) | 0 | -1.5e-15 +- 2.7e-15 | +0.55 | prediction | PASS |
| N_eff | N_eff (Planck 2018) | FP-2 (M13) | 3.044 | 2.99 +- 0.17 | +0.32 | prediction | PASS |
| N_eff | N_eff (P-ACT-LB 2025) | FP-2 (M13) | 3.044 | 2.86 +- 0.13 | +1.42 | prediction | PASS |

![Figure 9](figures/fig7_grand_scorecard_2026.png)

**Figure 9.** (a) $z$-scores of the six constructions against the 2026 benchmarks (60 rows; open markers: fitted inputs; arrows: off scale, LQC $n_s$ and $N_{\rm eff}$), grouped as gravity/PPN/WEP, electroweak, CMB and $N_{\rm eff}$, with the PASS and TENSION bands; the FP-2 rows of M13 and the M13 value of $f_{\rm NL}^{\rm equil}$ for FP-1 are included. (b) Relic tensor ratio of FP-1 and FP-2 against BK18 and the Simons Observatory/LiteBIRD sensitivity. (c) $f_{\rm NL}^{\rm local}$ of FP-1 and FP-2 (equal, the entropic module being shared) against the SPHEREx forecast and Planck. (d) The 2PN light-bending coefficient of the spin-2 sector against the exponential metric.
### 9.3 Grand scorecards of FP-1 and FP-2

**[VERIFIED CONSTRUCTION]** The full machine-generated scorecard of FP-1 has 62 PASS, 0 TENSION, 0 PATHOLOGY, 5 CONDITIONAL and 2 FALSIFIED rows out of 69. The two FALSIFIED rows are Regime A at $10^{14}$ and $10^{15}$ GeV, which selects Regime B; the CONDITIONAL rows are the cold bounce, the heavy-mediator ordering and the BGV incompleteness.

| Category | Quantity | Value | Criterion / observation | z | Status | Note |
|---|---|---|---|---|---|---|
| theory | ghost-free: min G_S (8001x121, ∣t∣ <= 20, k/k_B in [1e-4, 1e2]) | 3.155 | > 0 |  | PASS |  |
| theory | gradient-stable: min F_S (8001x121) | 3.152 | > 0 |  | PASS |  |
| theory | max c_s^2 (8001x121; 50-digit min 1 - c_s^2 = 3.872e-04) | 0.9996 | < 1 (Adams positivity / subluminal) |  | PASS | points with c_s^2 >= 1: 0 |
| theory | constraint determinant min Dhat/m (8001x121) | 9.137e-08 | > 0 (no pole of the constraints) |  | PASS |  |
| theory | ghost-free: min G_S (16001x241, ∣t∣ <= 20, k/k_B in [1e-4, 1e2]) | 3.155 | > 0 |  | PASS |  |
| theory | gradient-stable: min F_S (16001x241) | 3.152 | > 0 |  | PASS |  |
| theory | max c_s^2 (16001x241; 50-digit min 1 - c_s^2 = 3.872e-04) | 0.9996 | < 1 (Adams positivity / subluminal) |  | PASS | points with c_s^2 >= 1: 0 |
| theory | constraint determinant min Dhat/m (16001x241) | 9.137e-08 | > 0 (no pole of the constraints) |  | PASS |  |
| theory | clock: min phi_c' (cusp test) | 8.588e-09 | > 0 |  | PASS |  |
| theory | clock fold: C_phi sign changes over the whole forward run | 0 | 0 |  | PASS | min D_c = 8.93e-43 > 0 |
| theory | screened Hessian m_eff^2 at t_B (bare V_PhiPhi = -172.1) | 30.56 | > 0 |  | PASS | phi_c is a constraint field; m_eff^2 > 0 on t - t_B in (-0.224, 0.317); outside it (Phi beyond the inflection points of the well, ∣c Phi∣ >~ 1) m_eff^2 < 0 at <= 0.99997 $\times$ the scaling-attractor curvature -c^2(c^2/2-3)H^2 (time-shift direction; zeta healthy) |
| theory | S3/S4/constraint principal parts at t_B and both Hdot = 0 (50 digits, 96-node contour) | 9.368e-53 | 0 (no pole) |  | PASS |  |
| theory | covariant 50-digit FD vs SymPy: S2 | 1.695e-20 | < 1e-12 |  | PASS | single h: 1.3e-10 |
| theory | covariant 50-digit FD vs SymPy: S3 | 1.024e-16 | < 1e-12 |  | PASS | single h: 1.4e-08 |
| theory | covariant 50-digit FD vs SymPy: S4 | 4.119e-16 | < 1e-12 |  | PASS | single h: 3.3e-08 |
| theory | covariant 50-digit FD vs SymPy: S2 (2x nodes) | 1.695e-20 | < 1e-12 |  | PASS | single h: 1.3e-10 |
| theory | covariant 50-digit FD vs SymPy: S3 (2x nodes) | 1.024e-16 | < 1e-12 |  | PASS | single h: 1.4e-08 |
| theory | covariant 50-digit FD vs SymPy: S4 (2x nodes) | 4.119e-16 | < 1e-12 |  | PASS | single h: 3.3e-08 |
| strong coupling | E_B,max^(3) (min_{∣t∣<=2} Lambda^(3) >= 10 H_B) | 6.286e+15 | >= 1e15 GeV |  | PASS |  |
| strong coupling | E_B,max^(4) | 6.273e+15 | >= 1e15 GeV |  | PASS |  |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV | 109.3 | <= 1 (hot bounce) |  | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV | 34.56 | <= 1 (hot bounce) |  | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+11 (power counting) | 1.186e-19 | << 1 |  | PASS | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+12 (power counting) | 1.186e-17 | << 1 |  | PASS | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+13 (power counting) | 1.186e-15 | << 1 |  | PASS | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+14 (power counting) | 1.186e-13 | << 1 |  | PASS | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+15 (power counting) | 1.32e-11 | << 1 |  | PASS | cut-off Lambda_sc,min |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+11 (heavy-mediator reading of the portal) | 1 < 14.0 <= 2.51e+03 | ordered |  | PASS |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+12 (heavy-mediator reading of the portal) | 1 < 14.0 <= 793 | ordered |  | PASS |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+13 (heavy-mediator reading of the portal) | 1 < 14.0 <= 251 | ordered |  | PASS |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+14 (heavy-mediator reading of the portal) | 1 < 14.0 <= 79.3 | ordered |  | PASS |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+15 (heavy-mediator reading of the portal) | 1 < 14.0 <= 25.1 | ordered |  | PASS |  |
| scales | E_B where H_B < M_H <= Lambda_sc closes (heavy-mediator reading) | 3.1e+15 | vs E_B,max = 6.273e+15 |  | CONDITIONAL | portal as a plain EFT operator is inside Lambda_sc; factor-3 hierarchy up to 3.56e+14 GeV |
| matter coupling | minimal test fluid m=2,k=1: Delta at t_B, Hdot = 0 | 5.939e-06 | finite (order 0) |  | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=1: Delta at t_B, Hdot = 0 | 2.863e-06 | finite (order 0) |  | PASS | REGULAR |
| matter coupling | minimal test fluid m=2,k=0.01: Delta at t_B, Hdot = 0 | 2.801e-06 | finite (order 0) |  | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=0.01: Delta at t_B, Hdot = 0 | 3.359e-05 | finite (order 0) |  | PASS | REGULAR |
| matter coupling | Weyl Phi + Psi (k=1), max over t | 6.335 | finite |  | PASS |  |
| matter coupling | Weyl Phi + Psi (k=0.01), max over t | 141.8 | finite |  | PASS |  |
| CMB | n_s (entropic chi tuned to 0.9743) vs P-ACT-LB 2025 | 0.9743 | 0.9743+-0.0034 | -0.00 | PASS | transfer through the forward FP-1 bounce |
| CMB | n_s (entropic chi tuned to 0.9649) vs Planck 2018 | 0.9649 | 0.9649+-0.0042 | -0.00 | PASS | transfer through the forward FP-1 bounce |
| CMB | f_NL^local (entropic conversion, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | PASS |  |
| CMB | f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> infinity) | -1.467 | -26+-47 | +0.52 | PASS |  |
| theory | perturbativity $\max\lvert f_{\rm NL}\rvert\sqrt{P_\zeta}$ at E_B,max | 0.0008923 | << 1 |  | PASS |  |
| GW170817 | c_T^2 - 1 | 0 | (-3e-15, +7e-16) on c_T - 1 | +0.00 | PASS | the FP-1 action is GR + P(X_Phi) + cuscuton + V: no operator couples to the tensor modes beyond minimal coupling => c_T^2 = 1 exactly |
| Cassini/LLR/MICROSCOPE | gamma_PPN - 1 today (∣deviation∣ <= 10^(-103.7)) | 0 | 2.1e-05+-2.3e-05 | -0.91 | PASS |  |
| Cassini/LLR/MICROSCOPE | beta_PPN - 1 today (∣deviation∣ <= 10^(-103.7)) | 0 | -4.1e-05+-7.8e-05 | +0.53 | PASS |  |
| Cassini/LLR/MICROSCOPE | eta_WEP today (∣deviation∣ <= 10^(-103.7)) | 0 | -1.5e-15+-2.7e-15 | +0.55 | PASS | WEP exact (minimal matter coupling) |
| cycles | dN_cyc (E_B = 1e+14) | 61.65 | > 0 (Regime B) |  | PASS |  |
| cycles | ln(aH) growth per contraction (E_B = 1e+14) | 101 | >= 60 |  | PASS |  |
| cycles | T_rh/Lambda_min (E_B = 1e+14) | 0.399 | <= 1 |  | PASS |  |
| cycles | outer Hamiltonian constraint (E_B = 1e+14) | 6.589e-12 | < 1e-11 |  | PASS |  |
| cycles | dN_cyc (E_B = 1e+15) | 63.18 | > 0 (Regime B) |  | PASS |  |
| cycles | ln(aH) growth per contraction (E_B = 1e+15) | 105.2 | >= 60 |  | PASS |  |
| cycles | T_rh/Lambda_min (E_B = 1e+15) | 0.4196 | <= 1 |  | PASS |  |
| cycles | outer Hamiltonian constraint (E_B = 1e+15) | 5.179e-12 | < 1e-11 |  | PASS |  |
| cycles | plug-in Friedmann constraint (constraint-exact form, E_B = 1e+14, 20 cycles + 7 stress tests) | 1.573e-15 | < 1e-11 |  | PASS | Radau 1.7e-15; DOP853 vs Radau Delta ln a 3.7e-13 |
| cycles | plug-in phi_c' > 0, no fold (E_B = 1e+14) | 0.02848 | > 0 |  | PASS | min C_phi 2.05e-10 |
| cycles | plug-in Friedmann constraint (constraint-exact form, E_B = 1e+15, 20 cycles + 7 stress tests) | 1.46e-15 | < 1e-11 |  | PASS | Radau 1.8e-15; DOP853 vs Radau Delta ln a 3.5e-13 |
| cycles | plug-in phi_c' > 0, no fold (E_B = 1e+15) | 0.02848 | > 0 |  | PASS | min C_phi 2.05e-10 |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+14) | 1.485e-21 | <= 1.232e-6 |  | PASS | f_peak = 2.90e+07 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m -> infinity (E_B = 1e+14) | 1.485e-21 | <= 1.232e-6 |  | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> infinity |  | FALSIFIED | Tolman radiation + stimulated GW destroy the bounce (Regime B required) |
| BGV | lambda_past (E_B = 1e+14) | 1.851e+48 | finite => past-incomplete |  | CONDITIONAL |  |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+15) | 6.785e-17 | <= 1.232e-6 |  | PASS | f_peak = 4.25e+08 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m -> infinity (E_B = 1e+15) | 6.785e-17 | <= 1.232e-6 |  | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 28 | bounce must survive m -> infinity |  | FALSIFIED | Tolman radiation + stimulated GW destroy the bounce (Regime B required) |
| BGV | lambda_past (E_B = 1e+15) | 1.239e+49 | finite => past-incomplete |  | CONDITIONAL |  |
| CMB | r_0.05 (relic tensors) | 1.819e-71 | < 0.036 (BK18) |  | PASS |  |

**[VERIFIED CONSTRUCTION]** The scorecard of FP-2 (M13) has 66 PASS, 0 TENSION, 5 CONDITIONAL and 2 FALSIFIED rows out of 73, with the FP-1 value of M12 for comparison in every row; the FALSIFIED rows are again the inherited Regime A rows.

| Category | Quantity | FP-2 | Criterion / observation | z | Status | FP-1 (M12) | Source; note |
|---|---|---|---|---|---|---|---|
| theory | ghost-free: min G_S (8001x121, ∣t∣ <= 20, k/k_B in [1e-4, 1e2]) | 2.192 | > 0 |  | PASS | 3.155 (PASS) | M13 |
| theory | gradient-stable: min F_S (8001x121) | 0.1177 | > 0 |  | PASS | 3.152 (PASS) | M13 |
| theory | max c_s^2 (8001x121; 50-digit min 1 - c_s^2 = 2.0116e-02) | 0.9799 | < 1 (subluminal) |  | PASS | 0.9996 (PASS) | M13 |
| theory | min c_s^2 (8001x121) | 0.04612 | > 0 |  | PASS | n/a | M13 |
| theory | ghost-free: min G_S (16001x241, ∣t∣ <= 20, k/k_B in [1e-4, 1e2]) | 2.192 | > 0 |  | PASS | 3.155 (PASS) | M13 |
| theory | gradient-stable: min F_S (16001x241) | 0.1177 | > 0 |  | PASS | 3.152 (PASS) | M13 |
| theory | max c_s^2 (16001x241; 50-digit min 1 - c_s^2 = 2.0116e-02) | 0.9799 | < 1 (subluminal) |  | PASS | 0.9996 (PASS) | M13 |
| theory | min c_s^2 (16001x241) | 0.04612 | > 0 |  | PASS | n/a | M13 |
| theory | constraint determinant min Dhat (∣t∣ <= 20) | 0.7827 | > 0 (no pole of the constraint) |  | PASS | 9.137e-08 (PASS) | M13 |
| theory | clock: min phi_c' over the whole forward run (cusp test; M12 definition) | 1.641e-08 | > 0 |  | PASS | 8.588e-09 (PASS) | M13; minimum at the initial point t - t_B = -6.093e+07; FP-1 recomputed by M13: 8.588047e-09; ∣t - t_B∣ <= 20: FP-2 0.07568 |
| theory | clock fold: min D_c over the whole forward run | 7.727e-07 | > 0 |  | PASS | 0 (PASS) | M13 |
| theory | screened Hessian m_eff^2 at t_B (bare V_PhiPhi = -9.269) | 0.3333 | > 0 |  | PASS | 30.56 (PASS) | M13 |
| theory | S3/S4/constraint principal parts at t_B and both Hdot = 0 (50 digits, 96-node contour) | 3.885e-60 | 0 (no pole) |  | PASS | 9.368e-53 (PASS) | M13 |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S2 (192 GL nodes) | 5.535e-23 | < 1e-12 |  | PASS | 1.695e-20 (PASS) | M13 |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S3 (192 GL nodes) | 9.001e-17 | < 1e-12 |  | PASS | 1.024e-16 (PASS) | M13 |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S4 (192 GL nodes) | 1.075e-16 | < 1e-12 |  | PASS | 4.119e-16 (PASS) | M13 |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S2 (384 GL nodes) | 5.535e-23 | < 1e-12 |  | PASS | 1.695e-20 (PASS) | M13 |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S3 (384 GL nodes) | 9.001e-17 | < 1e-12 |  | PASS | 1.024e-16 (PASS) | M13 |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S4 (384 GL nodes) | 1.075e-16 | < 1e-12 |  | PASS | 4.119e-16 (PASS) | M13 |
| theory | Ward identity $W_3^{000}(k\to0)=27L_0$ | 5.88e-15 | < 1e-10 |  | PASS | n/a | M13 |
| strong coupling | E_B,max^(3) (min_{∣t∣<=2} Lambda^(3) >= 10 H_B), M13 definition | 1.764e+15 | >= 1e15 GeV |  | PASS | 1.4165e+15 (M13 def.) | M13 |
| strong coupling | E_B,max^(3), transferred to the M12 normalisation ($\times$ FP-1 ratio) | 7.829e+15 | >= 1e15 GeV |  | PASS | 6.286e+15 (PASS) | M13 $\times$ ratio |
| strong coupling | E_B,max^(4) (min_{∣t∣<=2} Lambda^(4) >= 10 H_B), M13 definition | 3.276e+15 | >= 1e15 GeV |  | PASS | 2.7271e+15 (M13 def.) | M13 |
| strong coupling | E_B,max^(4), transferred to the M12 normalisation ($\times$ FP-1 ratio) | 7.536e+15 | >= 1e15 GeV |  | PASS | 6.273e+15 (PASS) | M13 $\times$ ratio |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV (M13 definition) | 207.6 | <= 1 (hot bounce) |  | CONDITIONAL | 109.3 (CONDITIONAL) | M13; cold bounce + delayed reheating T_rh <= Lambda_min |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV (M13 definition) | 65.42 | <= 1 (hot bounce) |  | CONDITIONAL | 34.56 (CONDITIONAL) | M13; cold bounce + delayed reheating T_rh <= Lambda_min |
| 1-loop | $\max(\delta c_2/c_2$, $\delta P_{\phi X}$, $\delta V/V$, $\delta K/K)$ at E_B = 1e+11 (power counting) | 1.259e-18 | << 1 |  | PASS | 1.186e-19 (PASS) | M13 |
| 1-loop | $\max(\delta c_2/c_2$, $\delta P_{\phi X}$, $\delta V/V$, $\delta K/K)$ at E_B = 1e+12 (power counting) | 1.259e-16 | << 1 |  | PASS | 1.186e-17 (PASS) | M13 |
| 1-loop | $\max(\delta c_2/c_2$, $\delta P_{\phi X}$, $\delta V/V$, $\delta K/K)$ at E_B = 1e+13 (power counting) | 1.259e-14 | << 1 |  | PASS | 1.186e-15 (PASS) | M13 |
| 1-loop | $\max(\delta c_2/c_2$, $\delta P_{\phi X}$, $\delta V/V$, $\delta K/K)$ at E_B = 1e+14 (power counting) | 1.261e-12 | << 1 |  | PASS | 1.186e-13 (PASS) | M13 |
| 1-loop | $\max(\delta c_2/c_2$, $\delta P_{\phi X}$, $\delta V/V$, $\delta K/K)$ at E_B = 1e+15 (power counting) | 1.278e-10 | << 1 |  | PASS | 1.32e-11 (PASS) | M13 |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+11 (heavy-mediator UV completion) | 1 < 3.05 <= 1.32e+03 | ordered |  | PASS | 1 < 14.0 <= 2.51e+03 (PASS) | M13 |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+12 (heavy-mediator UV completion) | 1 < 3.05 <= 417 | ordered |  | PASS | 1 < 14.0 <= 793 (PASS) | M13 |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+13 (heavy-mediator UV completion) | 1 < 3.05 <= 132 | ordered |  | PASS | 1 < 14.0 <= 251 (PASS) | M13 |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+14 (heavy-mediator UV completion) | 1 < 3.05 <= 41.7 | ordered |  | PASS | 1 < 14.0 <= 79.3 (PASS) | M13 |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+15 (heavy-mediator UV completion) | 1 < 3.05 <= 13.2 | ordered |  | PASS | 1 < 14.0 <= 25.1 (PASS) | M13 |
| scales | E_B where H_B < M_H <= Lambda_sc closes (M13 definition) | 2.135e+16 | vs E_B,max = 1.7642e+15 (M13) |  | PASS | 7.0889e+14 (M13 def.) | M13 |
| heavy mediator | $R_{4/2}=\sup\dot{\tilde J}^2/(M_H^2\tilde J^2)$ (dropped $-(\partial\tilde J)^2/(2M_H^4)$ against kept $\tilde J^2/2$) | 0.06928 | << 1 |  | PASS | n/a | M13 |
| heavy mediator | $R_{4/2}$, pointwise maximum where $\lvert\tilde J\rvert$ exceeds 1% of its maximum | 0.1467 | < 1 |  | PASS | n/a | M13 |
| heavy mediator | $\max\chi_H=\max\lvert\tilde J\rvert/M_H$ ($M_{\rm Pl}=1$) | 0.05907 | << 1 |  | PASS | n/a | M13 |
| heavy mediator | $\min M_{H,\rm eff}^2$, with $M_{H,\rm eff}^2=M_H^2-\hat\kappa\,{\rm sech}^8\phi_c$, at $M_H=M_{H,\min}$ (lower edge of the allowed M_H window) | 1.776e-15 | >= 0 |  | PASS | n/a | M13; zero by construction: $M_{H,\min}=\sqrt{\hat\kappa\max{\rm sech}^8\phi_c}$ |
| heavy mediator | min $M_{H,\rm eff}^2$ at M_H = $\Lambda_{\rm sc,min}(10^{15}\,{\rm GeV})$ (upper edge of the window) | 166.1 | > 0 |  | PASS | n/a | M13 |
| heavy mediator | tree-level X^3: absent in the heavy-mediator completion ($\tilde J$ linear in X); radiative $c_3X^3/(c_2X^2)\sim$ (one loop) $\times\,\epsilon_X$ at $10^{15}$ GeV | 1.111e-09 | << 1 |  | PASS | n/a | M13 |
| heavy mediator | $\max\epsilon_X=\max 2c_2\lvert X\rvert$ (the $X^3/X^2$ ratio of a DBI-like completion with $c_3=2c_2^2$) | 8.69 | < 1 (only if not heavy-mediator) |  | CONDITIONAL | n/a | M13; FP-2 is not a small-X EFT: it is valid only in the heavy-mediator completion, not as a truncated DBI/X-expansion |
| heavy mediator | UV (E > M_H): kinetic coefficient of $\Phi$, $\min(-2P_X)=\min(1-2\sqrt{2c_2}\,\tilde J)$; $c_{\rm UV}^2=1$ exactly | 1.036 | > 0 (ghost-free, luminal) |  | PASS | n/a | M13 |
| matter coupling | minimal test fluids (w = 1/3, 1/15; k = 1, 0.01): local order at t_B and Hdot = 0 | 0.0001784 | finite (order 0) |  | PASS | 0.00136 (M13 recomputed) | M13 |
| cycles | plug-in Friedmann constraint (constraint-exact, 20 cycles + 7 stress tests) | 1.202e-14 | < 1e-11 |  | PASS | 1.46e-15 (PASS) | M13 |
| cycles | plug-in phi_c' > 0, no fold (20 cycles + 7 stress) | 0.07568 | > 0 |  | PASS | 0.02848 (PASS) | M13; cycles 20/20, stress 7/7 |
| theory | basin: 60 Halton initial data on 3 grids + 50 digits | 60 | 60/60 |  | PASS | n/a | M13 |
| CMB | n_s (entropic module tuned to 0.9743) vs P-ACT-LB | 0.9743 | 0.9743+-0.0034 | -0.00 | PASS | 0.974294 (PASS) | transfer through the forward FP-2 bounce (k^2 coefficient ratio $\times$ M12 shift); kind: fit |
| CMB | n_s (entropic module tuned to 0.9649) vs Planck 2018 | 0.9649 | 0.9649+-0.0042 | -0.00 | PASS | 0.964894 (PASS) | transfer through the forward FP-2 bounce (k^2 coefficient ratio $\times$ M12 shift); kind: fit |
| CMB | alpha_s vs P-ACT-LB | 0 | 0.0062+-0.0052 | -1.19 | PASS | 0 (PASS) | inherited (exact power law of the entropic module) |
| CMB | alpha_s vs Planck 2018 | 0 | -0.0045+-0.0067 | +0.67 | PASS | 0 (PASS) | inherited (exact power law of the entropic module) |
| CMB | f_NL^local (entropic conversion, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | PASS | -1.25 (PASS) | inherited (bounce-independent conversion) |
| CMB | f_NL^equil (bounce, kappa = 0.003, t_e -> infinity, eps -> 0; M13 i-epsilon in-in) | -2.3 | -26+-47 | +0.50 | PASS | -1.467 (PASS) | M13; FP-1 with the same M13 engine: 3.19 (z = 0.621) |
| theory | perturbativity $\max\lvert f_{\rm NL}\rvert\Delta_\zeta$ at E_B,max (kappa = 0.003) | 7.204e-09 | << 1 |  | PASS | 0.0008923 (PASS) | M13 |
| GW170817 | c_T^2 - 1 | 0 | (-3e-15, +7e-16) on c_T - 1 | +0.00 | PASS | 0 (PASS) | exact: no tensor operator in the FP-2 action |
| Cassini/LLR/MICROSCOPE | PPN gamma - 1 today (GR value; slowest non-GR operator sech^4 phi_c as in FP-1) | 0 | 2.1e-05+-2.3e-05 | -0.91 | PASS | 0 (PASS) | inherited late-time bound (M12 10^(-103.7)) |
| Cassini/LLR/MICROSCOPE | PPN beta - 1 today (GR value; slowest non-GR operator sech^4 phi_c as in FP-1) | 0 | -4.1e-05+-7.8e-05 | +0.53 | PASS | 0 (PASS) | inherited late-time bound (M12 10^(-103.7)) |
| Cassini/LLR/MICROSCOPE | WEP eta today (GR value; slowest non-GR operator sech^4 phi_c as in FP-1) | 0 | -1.5e-15+-2.7e-15 | +0.55 | PASS | 0 (PASS) | inherited late-time bound (M12 10^(-103.7)) |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+14), I3-ratio transfer | 4.59e-23 | <= 1.232e-06 |  | PASS | 1.485e-21 (PASS) | M13 I3 ratio $\times$ M12; f_peak = 8.09e+06 Hz |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> infinity |  | FALSIFIED | 7 (FALSIFIED) | inherited (cyclic embedding, model-independent) |
| BGV | lambda_past (E_B = 1e+14) | 1.851e+48 | finite => past-incomplete |  | CONDITIONAL | 1.851e+48 (CONDITIONAL) | inherited |
| cycles | T_rh/Lambda_min (E_B = 1e+14), Lambda-ratio transfer | 0.3587 | <= 1 |  | PASS | 0.399 (PASS) | M12 $\times$ Lambda_FP1/Lambda_FP2 (M13) |
| cycles | dN_cyc (E_B = 1e+14) | 61.65 | > 0 (Regime B) |  | PASS | 61.65 (PASS) | inherited |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+15), I3-ratio transfer | 2.097e-18 | <= 1.232e-06 |  | PASS | 6.785e-17 (PASS) | M13 I3 ratio $\times$ M12; f_peak = 1.18e+08 Hz |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 28 | bounce must survive m -> infinity |  | FALSIFIED | 28 (FALSIFIED) | inherited (cyclic embedding, model-independent) |
| BGV | lambda_past (E_B = 1e+15) | 1.239e+49 | finite => past-incomplete |  | CONDITIONAL | 1.239e+49 (CONDITIONAL) | inherited |
| cycles | T_rh/Lambda_min (E_B = 1e+15), Lambda-ratio transfer | 0.3772 | <= 1 |  | PASS | 0.4196 (PASS) | M12 $\times$ Lambda_FP1/Lambda_FP2 (M13) |
| cycles | dN_cyc (E_B = 1e+15) | 63.18 | > 0 (Regime B) |  | PASS | 63.18 (PASS) | inherited |
| N_eff | N_eff vs Planck 2018 (Regime B, E_B = 1e15, one bounce) | 3.044 | 2.99+-0.17 | +0.32 | PASS | 3.044 (PASS) | M13 I3 ratio $\times$ M12 dN_eff |
| N_eff | N_eff vs P-ACT-LB 2025 (Regime B, E_B = 1e15, one bounce) | 3.044 | 2.86+-0.13 | +1.42 | PASS | 3.044 (PASS) | M13 I3 ratio $\times$ M12 dN_eff |
| CMB | r_0.05 (relic tensors) | 5.622e-73 | < 0.036 (BK18) |  | PASS | 1.819e-71 (PASS) | M13 I3 ratio $\times$ M12 |

### 9.4 The Phase 3 benchmark scorecard

**[VERIFIED CONSTRUCTION]** The Phase 3 scorecard confronts the Standard-Model sector and the cyclic module with the benchmark table; masses and $H_0$ are inputs, the $n_s$ row against P-ACT-LB fixes $\delta_b$, and the BBN row at the bounce scale of Phase 3 is the TENSION that M7 later resolved by moving to sub-Planckian bounces.

| Observable | Cat. | Prediction | z | Phase 3 status |
|---|---|---|---|---|
| WEP eta(Ti,Pt) [MICROSCOPE] | 1 | 0 | +0.55 | CONSISTENT |
| Grav. redshift alpha_red [Galileo 5/6] | 1 | 0 |  | CONSISTENT (0 < 2.5e-5) |
| Grav. redshift alpha_red [GP-A] | 1 | 0 |  | CONSISTENT (0 < 7e-5) |
| PPN gamma - 1 [Cassini] | 1 | 0 | -0.91 | CONSISTENT |
| PPN beta - 1 [perihelion/LLR/MESSENGER] | 1 | 0 | +0.53 | CONSISTENT |
| c_T - 1 [GW170817] | 1 | 0 |  | CONSISTENT (0 in [-3e-15, 7e-16]) |
| Lorentz ∣dc/c∣ photon-matter [SME] | 1 | 0 |  | INPUT (consistent only if exact LI is assumed) |
| rho_0 (custodial) | 2 | 1 | -1.90 | CONSISTENT |
| m_H | 2 | — |  | INPUT (not predicted) |
| m_W | 2 | — |  | INPUT (not predicted) |
| m_Z | 2 | — |  | INPUT (not predicted) |
| EW transition nature (m_H = 125 GeV) | 2 | crossover |  | CONSISTENT (crossover) |
| EW T_c | 2 | — |  | NOT PREDICTED (needs 4D->3D matching) |
| n_s [P-ACT-LB 2025] | 3 | 0.9743 | +0.00 | FIT (delta_b fixed by this row) |
| n_s [Planck 2018] | 3 | 0.9743 | +2.24 | TENSION (2-3 sigma) |
| alpha_s [Planck 2018] | 3 | 0 | +0.67 | CONSISTENT |
| alpha_s [P-ACT-LB 2025] | 3 | 0 | -1.19 | CONSISTENT |
| ln(1e10 A_s) | 3 | 3.044 | +0.00 | FIT (sets V0 / bounce-scale normalisation) |
| r_0.05 [BK18] | 3 | 9.46e-53 |  | CONSISTENT (9.5e-53 < 0.036) |
| r_0.05 [BK18+Planck+BAO] | 3 | 9.46e-53 |  | CONSISTENT (< 0.035) |
| f_NL^local [Planck 2018] | 3 | -1.25 | -0.07 | CONSISTENT |
| f_NL^equil [Planck 2018] | 3 | 0 | +0.55 | CONSISTENT |
| Omega_K [Planck+BAO] | 3 | 0 | -0.37 | CONSISTENT |
| BBN Delta N_eff <= 0.22 (GW at bounce) | 3 | 1.28e-06 |  | TENSION: exceeds 95% bound at face value (P_T(k_B) > 1, linear theory invalid) |
| N_eff [Planck 2018] | 3 | 3.044 | +0.32 | CONSISTENT |
| N_eff [P-ACT-LB 2025] | 3 | 3.044 | +1.42 | CONSISTENT |
| H_0 [Planck] | 3 | — |  | INPUT (late-time LCDM, not predicted) |
| H_0 [P-ACT+DESI] | 3 | — |  | INPUT |
| G mu [Planck CMB] | 3 | 0 |  | CONSISTENT (no stable strings in SM; post-bounce U(1) scale <= 6.9e13 GeV if any) |
| G mu [NANOGrav 15-yr] | 3 | 0 |  | CONSISTENT |

### 9.5 Decisive tests

The relic tensor ratio of FP-1 is $r=1.8\times10^{-71}$, a factor $1.8\times10^{-68}$ of the Simons Observatory/LiteBIRD sensitivity $\sigma(r)\sim1\times10^{-3}$, and that of FP-2 is smaller still ($r=5.6\times10^{-73}$): a detection of primordial $B$ modes at $r\gtrsim10^{-3}$ would falsify the whole cyclic family. The local non-Gaussianity of the entropic conversion, $f_{\rm NL}^{\rm local}=-1.25$, corresponds to $f_{\rm NL}^{\rm local}/\sigma=-2.5$ for the SPHEREx forecast error $\sigma=0.5$. The 2PN light-bending term separates an exact spin-2 sector from its scalar imitation by 0.7 $\mu$as at the solar limb. The entropic module, and hence $f_{\rm NL}^{\rm local}$, is shared by FP-1 and FP-2. A fourth, indirect test is the bounce-entry anisotropy: an unpolarized contraction that reaches the bounce with $\Omega_{\sigma,\rm entry}\gtrsim1.8\times10^{-5}$ violates the CMB bound for FP-2 (Section 7). No current data set reaches any of these tests.

## 10. Ledger, Claim Scope, Limitations and the Roadmap beyond Phase 4B

### 10.1 Open-bottleneck ledger

**[VERIFIED CONSTRUCTION]** The status of the eleven bottlenecks registered after Step 6 (10 rows, OH-4 and OH-5 combined), with OH-8 updated by M14:

| OH | Bottleneck | Phase | Status | Evidence | Key numbers |
|---|---|---|---|---|---|
| OH-1 | Lorentz-invariant causal cone from a QCA | Phase 2 | CLOSED (1+1D) | PT, VC | $\omega^2=k^2+m^2-a^2k^2m^2/3$; commutators 0 ($<10^{-15}$) outside j <= 2n-1 (4 steps); Heisenberg tail 1.33e-06 |
| OH-2 | metric from relations (RGG, causal set) | Phase 2 | CLOSED (weighted RGG, MM dimension) | VC | N=600 weighted 2D variance 97.00%; aspect 2.0076 (true 2); D_est 1.9862/3.0125/4.0274 |
| OH-3 | Lorentz universality via RG | Phase 3 | FALSIFIED as a mechanism (open limit) | VC, OL | RG keeps 76% (e-gamma) / 21% (quark); needs $\lvert\Delta c(M_{\rm Pl})\rvert$ <= 1.3e-20; QCA $\Delta c$ >= 3.9e-04 |
| OH-4/5 | WEP, spin-2, gamma = 1, 2PN | Phase 3 | CLOSED given spin-2 + LI; emergent graviton open | PT, CA, OL | massive FP z = -21740; Cassini z = -0.91; 2PN 15 pi/4 vs 4 pi (0.7 uas) |
| OH-6 | Linde barrier / EW transition | Phase 3 | CROSSOVER at m_H = 125 GeV; continuum and T_c open | VC, OL | x=0.30 chi_max 176, 165, 163 (FSS -0.16); x=0.0675 FS 6053 |
| OH-7 | Tolman / BGV in cycles | Phase 3, M6, M9-M13 | Regime A FALSIFIED; Regime B BGV-incomplete | VC, CA | Regime A fails at m = 7/28; dN_min = 0.391; lambda_past = 1.24e+49 s; FP-2 (M13): identical Regime A rows (m = 7/28) |
| OH-8 | BKL / anisotropy (Bianchi IX, 1+1D Gowdy) | Phase 2 (P2-D1), Phase 3, M14 | 1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL (SP obstruction above Omega_sigma ~ 0.961; 3+1D unpolarized open) | VC, EJ, CA, OL | GS threshold shift -0.0116 to -0.0199; SP apices 19/19 ultralocal; Omega_crit,bounce 0.9611 (U1) / 0.9788 (U2) / 0.9813 (pol.); entry bound Omega_sigma < 3.33e-05 (FP-1) / 1.84e-05 (FP-2); BIX 200/200 smoothed |
| OH-9 | microscopic origin of the LQC bounce | Phase 3, M6, M7 | EFT-level; Planck bounce FALSIFIED by N_eff | PT, VC | rho_c = 0.4094 rho_Pl; curvature radius 0.156 l_Pl; Delta N_eff = 12.2 |
| OH-10 | stable bounce and perturbations | Phase 2-4 (M8-M13) | FP-1 VERIFIED (first principles); FP-2/FP-2b VERIFIED (heavy-mediator completion, conditional) | PT, VC, EJ, CA | FP-1 c_s^2 in [0.2183, 0.9996], 19/19; FP-2 c_s^2 in [0.0461, 0.9799], 22/22, 66/73; E_B,max 6.273e+15 / 7.536e+15 GeV |
| OH-11 | single-field P(X) scale invariance | Phase 3 | FALSIFIED / NO-GO (entropic field needed) | PT | c_s(l=2) <= 2.3e-05 << 0.052; matter bounce z = -3064 |

### 10.2 Claim scope by evidence class

- **[PROVEN THEOREM]** Proven theorems: the QCA dispersion and the identity-theorem obstruction (OH-1); the non-embeddability of $L_1$ (OH-2); the single-field $P(X)$ no-go (OH-11); the necessity of the DHOST $\gamma$-crossing; the superluminality theorem of the canonical and extended cuscuton; the generalized theorem $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$ and the B1 bound $1+2\sqrt2/3$; $c_T=1$ for every sub-Planckian construction; the covariant-to-ADM identities; the Faa di Bruno and zero-DOF kernel identities of the M13 engine; the 22 identities of the unpolarized $T^2$ system of M14.
- **[VERIFIED CONSTRUCTION]** Verified constructions: the brick-wall QCA cone, the RGG metric, the OH-3 running, the OH-6 lattice crossover, the corrected Bianchi IX and Gowdy runs, the exact LQC spectra and back-reaction, the DHOST quartic obstruction, the B1+K escape and its corrected window, FP-1 (stability, vertices, strong coupling, one loop, matter, transfers, 20-cycle plug-in, basin), FP-2 (the full nonlinear audit of M13, 22/22 criteria) and FP-2b, the M14 benchmarks 1A and 1C, the unpolarized GS edges and the bounce-entry maps, each cross-checked at 50 digits, by two integrators, on doubled grids or at four resolutions.
- **[EXACT-JET NUMERICAL EVIDENCE]** Exact-jet evidence only: B2 with $f_X\ne0$ (2568 points, none healthy and subluminal).
- **[CONDITIONAL ASSUMPTION]** Conditional assumptions: the reconstructed functions of B1+K; the hand-chosen hyperbolic-secant profiles; the heavy-mediator reading of the portal and the heavy-mediator completion of FP-2 ($\epsilon_X\ge1$); the cold bounce, Regime B and the transferred outer cycle; the CMB proxy $\beta:=\Sigma(t_B+20)$ and the separate-universe crossing of M14.
- **[OPEN LIMIT]** Open limits: OH-3, OH-4/5, OH-6 and OH-8 in 3+1D; the $f_{\rm NL}^{\rm equil}$ seam of FP-1 between M12 and M13; the ultraviolet origin of the portal and of the profiles; the status of $c_\pi=\infty$.

### 10.3 Limitations of the first-principles constructions

The verdict on FP-1 must be read together with the following limitations.

1. **[CONDITIONAL ASSUMPTION]** **Narrow parameter directions.** The initial-data basin is wide (60/60), but the constants are not generic in every direction: $V_0$ passes 1/15, $\lambda$ 3/15 and $L_4$ 3/15 of their one-dimensional sweeps, and the $\pm25$% box 105/243. FP-1 is a chosen working point.
2. **[VERIFIED CONSTRUCTION]** **Clock folds.** Outside the window the clock stops; all 86/86 stops are folds of the cuscuton clock ($D_c\to0$), a boundary of the theory space and not a cusp of the solution.
3. **[CONDITIONAL ASSUMPTION]** **Heavy-mediator ordering.** Read as heavy exchange, the portal requires $M_H\ge14.0\,H_B$, and $H_B<M_H\le\Lambda_{\rm sc}$ closes at $E_B=3.100\times10^{15}$ GeV, below $E_{B,\max}=6.273\times10^{15}$ GeV.
4. **[CONDITIONAL ASSUMPTION]** **Instantaneous constraint mode.** The cuscuton constraint has $c_\pi=\infty$ (elliptic). That it transmits no information, having no independent degree of freedom, is assumed; above $M_H$ a luminal UV theory would restore the M11-type superluminality for $k\gg M_H$ (a structural argument, not a theorem).
5. **[VERIFIED CONSTRUCTION]** **Bare against screened Hessian.** The bare Hessian is tachyonic at $t_B$ ($-172.1$); only the screened Hessian on the constraint surface ($30.56$) is positive, and only in a finite interval around $t_B$.
6. **[VERIFIED CONSTRUCTION]** **Free against constraint-exact drift.** The background results use the constraint-exact form; the free four-equation integration drifts to $6.8\times10^{-8}$ relative to $3H^2$ after the bounce.
7. **[CONDITIONAL ASSUMPTION]** **Regime B and BGV.** Regime A is falsified, and Regime B is past-incomplete ($\lambda_{\rm past}=1.24\times10^{49}$ s).

The verdict on FP-2 (M13) carries its own limitations.

1. **[CONDITIONAL ASSUMPTION]** **Heavy-mediator completion required.** $\epsilon_X=2c_2|X|$ reaches 8.69 (FP-2b: 5.53), so FP-2 has no small-$X$ or DBI-like reading; its validity rests on the tree-level exchange of a heavy scalar with $M_H\ge3.05\,H_B$.
2. **[CONDITIONAL ASSUMPTION]** **Cut-off at the bounce.** $\Lambda^{(3)}(t_B)$ is suppressed to 0.411 of its FP-1 value; with a strong-coupling criterion at $t_B$ only, the FP-2 window would be 0.224 of that of FP-1 instead of 1.245 times it.
3. **[CONDITIONAL ASSUMPTION]** **Fine tuning.** The one-dimensional pass windows are narrower than for FP-1: $\mu_0$ 12.4% and $h_0$ 16.9% wide, against 31.2% for $V_0$ of FP-1; the $\pm25$% box passes 57/243.
4. **[OPEN LIMIT]** **The $f_{\rm NL}$ seam.** $f_{\rm NL}^{\rm equil}$ of FP-1 is $-1.47$ in M12 and $3.19$ in M13; the cause is unresolved, the Planck verdict is not affected ($|z|\le0.621$).
5. **[CONDITIONAL ASSUMPTION]** **The $\Lambda_{\rm sc}$ normalisation seam.** M12 and M13 normalise the cut-off differently (factors 4.438 and 2.300 on FP-1); comparisons use one definition, and transfers to the M12 scale use these factors.
6. **[CONDITIONAL ASSUMPTION]** **Transferred outer cycle.** 21 quantities of the cyclic embedding are taken from M12.

**[OPEN LIMIT]** In addition, the hyperbolic-secant profiles of FP-1 and FP-2 are not derived from a UV theory.

### 10.4 Earlier open limits

- **[OPEN LIMIT]** OH-3: Lorentz universality is an input (fine tuning $|\Delta c(M_{\rm Pl})|\le1.3\times10^{-20}$).
- **[OPEN LIMIT]** OH-4/5: the emergence of a universally coupled massless spin-2 field from the substrate.
- **[OPEN LIMIT]** OH-6: the continuum limit of the lattice and the electroweak $T_c$.
- **[OPEN LIMIT]** OH-8: unpolarized 3+1D BKL dynamics with 3D twist and colliding spikes, and the transfer of the bounce-entry anisotropy to last scattering. In 1+1D the unpolarized basin is reduced and conditional (Section 7); the plug-in stress tests reach shear fractions of 0.3.

### 10.5 Roadmap beyond Phase 4B

Phase 4B carried out item (3) of the v2.0 roadmap (FP-2 beyond quadratic order, M13) and the unpolarized 1+1D part of item (5) (OH-8, M14). The open items are: (1) an unpolarized 3+1D evolution with 3D twist and colliding spikes, and a transfer of the bounce-entry anisotropy to last scattering that replaces the proxy $\beta$; (2) a UV completion of the portal with $M_H\gg\sqrt{\hat\kappa}\,H_B$ without tuning, for FP-1, and an origin of the heavy mediator of FP-2; (3) a derivation of the hyperbolic-secant profiles from a deeper structure, for example a brane or modulus; (4) the $f_{\rm NL}^{\rm equil}$ seam of FP-1, by an independent re-derivation of the M12 in-in computation or a test of the initial-state regularisation; (5) the status of $c_\pi=\infty$ beyond the effective theory; (6) the OH-6 continuum limit and $T_c$; (7) confrontation with Simons Observatory, LiteBIRD and SPHEREx data when available.

## 11. Conclusions

The quantum roots of the programme hold where they could be tested: a discrete-time quantum cellular automaton has an exact light cone, relational graphs recover a metric of the right dimension, and a spin-2 sector with Lorentz invariance fixes $\gamma=1$ and the 2PN coefficient. Lorentz universality itself does not emerge by renormalization-group flow and remains an input, and the electroweak branch is a crossover. Planck-scale polymer bounces are falsified by the BBN budget and back-reaction, DHOST Ia bounces fail at quartic order, and zero-DOF cuscuton bounces are superluminal by theorems that fix the cure, $P_{XX}>0$. The reconstructed B1+K escape survives its erratum. Two first-principles actions, integrated forward only, realize the cure. FP-1, with a DBI ekpyrotic field, is subluminal and stable on every grid point, has analytic vertices, is technically natural, has regular minimal matter and a 20-cycle plug-in, and passes 19 of 19 criteria with $\max|z|=1.42$. FP-2, its heavy-mediator completion, passes the full nonlinear audit (22/22) with a window that is not narrower under one common definition, but only as a heavy-mediator completion ($\epsilon_X=8.69$), with a suppressed cut-off at the bounce and narrower parameter windows. In 1+1D, unpolarized spikes shrink the smoothed basin of the ekpyrotic contraction by up to 0.020 in the initial shear fraction, and a smoothed entry is not automatically CMB-safe: the bounce-entry shear must stay below $1.84\times10^{-5}$ for FP-2. The surviving cosmology is a sub-Planckian, cold-bounce, delayed-reheating, BGV-incomplete Regime B cycle, valid for $E_B\lesssim3.10\times10^{15}$ GeV in the heavy-mediator reading of FP-1 and up to $2.14\times10^{16}$ GeV for FP-2 under the M13 definition. It is falsified by a primordial tensor signal at $r\gtrsim10^{-3}$, and tested by SPHEREx and by 2PN astrometry. Its open problems are the 3+1D unpolarized BKL dynamics, the ultraviolet origin of the portal, of the heavy mediator and of the hyperbolic-secant profiles, the meaning of $c_\pi=\infty$, the $f_{\rm NL}$ seam between M12 and M13, and the open limits OH-3 to OH-8.


## Appendix A. Conventions, Exact Symbolic Identities and Covariant-to-ADM Checks

**Conventions.** Signature (-,+,+,+); $X<0$ timelike; $t_B=1$, $M_{\rm Pl,red}=1$; $\rho+p=2XP_X$ and $c_\Phi^2=P_X/(P_X+2XP_{XX})$ (SymPy). Unitary gauge is used for DHOST and the extended cuscuton, $\Phi$-comoving gauge for the cuscuton family; the Fourier-mode quadratic action is reduced by eliminating the lapse and shift constraints exactly.

**Identities (SymPy residual 0).** (i) $\rho+p=2XP_X$, $c_\Phi^2$ and the forward amplitude $4c_2s^2$; (ii) the DHOST degeneracy with $\beta=-f_1/f_0$, $\tilde\Theta=H(1+2f_1)-q_1$ and the $\gamma$-crossing conditions; (iii) the exact zero-DOF conditions (3 cases, rank-1 kinetic matrix verified); (iv) the identity $c_s^2(\infty)=1+(w^2+8\dot H^2)/(6\dot Hw)+c_s^2(0)(w+4\dot H)/(2\dot H)$ and its minimum $1+2\sqrt2/3$; (v) the generalized theorem; (vi) the QCA dispersion $\omega^2=k^2+m^2-a^2k^2m^2/3$; (vii) the Bianchi IX wall potential $V_M(\beta/\sqrt6)$ from $G_{00}$; (viii) M13: the 15 Faa di Bruno identities of the jet engine, the total-derivative identity of the cuscuton term, the tadpole identities and the zero-DOF kernel ($K_{22}=0$, no $\dot\pi^2$ in the quadratic action), and the heavy-mediator identity $K_{\rm UV}=-2P_X$; (ix) M14: the 22 identities of the unpolarized $T^2$ system (canonical and DBI field equations, CMC lapse, constraints, geometry, Weyl invariant) and the Bianchi IX wall identities of the ultralocal cross-check.

**Covariant-to-ADM checks (40 digits, generic finite-amplitude metrics).** DHOST Ia and cuscuton: $1.4\times10^{-40}$; the B1+K terms: $7.2\times10^{-43}$; the FP-1 action (GR, cuscuton and the new terms): $1.4\times10^{-40}$; the general $P(\phi_c,\Phi,X_\Phi)$ action of M13: $3.1\times10^{-52}$.

## Appendix B. Master Errata and Reconciliation Ledger

Every correction made after a result was first published is listed here; v2.1 uses the corrected value throughout. No correction changed a verdict of the programme except the two pre-registered BKL criteria of P2-D1, which now fail and are reported. The last column gives the edition or mission in which each correction was made.

| Item | Before | After (used in v2.1) | Effect | Origin |
|---|---|---|---|---|
| P2-D1 (Phase 2 OH-8 notebook) | W_curv = 3 k0 e^(-2 alpha) V_M(beta): walls sqrt6 too steep; flips 4; Om_curv 7.47e-10 | V_M(beta/sqrt6) (G_00 of the metric, residual 0); flips 2; slopes -1.7486/-1.2491 | 2 pre-registered BKL-2 criteria fail and are reported; Phase 3 values 2.27e-07/4.98e-10 not reproducible, superseded | v2.0 |
| M11 F_S formula (missing H dK/dt term) | window 34/108 | window 36/108 (corrected F_S, M12 Part 0) | M11 fiducial verdict unchanged (extrema sit where H dK/dt = 0) | v2.0 |
| v1.0.1 typesetting/status/citation gates | raw ASCII tokens in LaTeX tables; truncated cells; v1 status words | v2 table typesetter + lint gates | no change of any number | v2.0 |
| M12 regularity contour | 48 nodes: 3.0e-38 (unchanged at 70 digits: aliasing) | 96 nodes: 9.4e-53 | 96-node value is the reported principal-part bound | v2.0 |
| M12 plug-in drift (free vs constraint-exact) | free form: Friedmann 6.8e-08 (rel. to bounce energy 1.6e-11) | constraint-exact form: 1.5e-15 | reported number is the constraint-exact one; the free-form drift is round-off amplified by the stiff portal | v2.0 |
| f_NL^equil of FP-1: M12 vs M13 in-in engines | M12: -1.4667 (z = 0.522) | M13 recomputation: +3.1901 (z = 0.621); difference 4.657 = 0.099 sigma; M12 engine not in the workspace: [OPEN LIMIT] | Planck verdict unchanged (both PASS); both values reported with the band [-1.467, 3.190]; leading hypothesis: initial-state regularisation | v2.1 (M13, Module 0) |
| Lambda_sc normalisation (M13 vs M12 definitions) | M13 definition: E_B,max^(3) / E_B,max^(4) of FP-1 = 1.4165e+15 / 2.7271e+15 GeV | transfer factors E3 = 4.4378, E4 = 2.3004 reproduce the M12 FP-1 value 6.2735e+15 GeV exactly; FP-2 7.5361e+15 GeV (M12 normalisation) | window comparisons quoted in one normalisation; FP-2/FP-1 = $\times$1.245 (∣t∣ <= 2 window) but $\times$0.224 (t_B-only criterion) | v2.1 (M13) |
| v2.0 head-to-head table: M11 verdict cell | truncated at 120 characters (unbalanced parenthesis) | full M11 headline restored from the registry key `m11.headline` | text only; no number changes | v2.1 (typesetting) |
| v2.0 typesetting defects (5) | “a factor 1.973 of the M11 value”; Figs. 4-7 printed after the References; raw `*italics*`; tolerances printed with 1 significant figure; raw identifiers, empty dicts and tuples in table cells | “a factor 1.973 below the M11 value (0.507 of M11)”; `[htbp]` floats with `\FloatBarrier`; `\textit`; tolerances with 2 significant figures; code spans and formatted details | no change of any number | v2.1 (typesetting) |
| OH-8 ledger status | 1+1D polarized CLOSED; 3+1D unpolarized open | 1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL (SP obstruction above Omega_sigma ~ 0.961; 3+1D unpolarized open) | OH-8 is not closed: unpolarized GS basin shifts by -0.0116 to -0.0199; spike-punctured obstruction above Omega_sigma ~ 0.961 | v2.1 (M14) |
| Phase 3 polarized Gowdy boundaries (M14 benchmark 1B) | suppressed <= 0.263, trapped >= 0.96 (Phase 3) | not reproduced: the suppression boundary is window-dependent ($\Delta\tau$ = 4–20 gives 0.372–0.943); no Kasner-trapped run on the grid (worst-pixel definition 0.9488) | Phase 3 OH-8 numbers kept as quoted values only; the M14 thresholds define the 1+1D phase diagram | v2.1 (M14) |
| M13 Part-1 zero-reconstruction flag | Part 1 audit reported clean = false (4 hits) | all hits are the audit function's own name; final Part-5 audit CLEAN (0 hits, 0 bad imports) | none (false positive of the self-audit) | v2.1 (M13) |

**Presentation defects of v2.0 corrected in v2.1.** (1) Section 6.3 stated the FP-1 window as “a factor 1.973 of the M11 value”; it is a factor 1.973 below the M11 value (0.507 of M11). (2) Wide floats were placed at the top of a page only and drifted behind the bibliography; every figure is now an ordinary float with a height limit and float barriers before the appendices and the references. (3) Emphasis written with asterisks was printed literally; it is now typeset in italics. (4) The tolerances of the consistency table were printed with one significant figure, so a difference could appear larger than its rounded tolerance; they now carry two significant figures and every row is checked against the printed values. (5) Table artefacts were removed: a verdict cut at 120 characters, identifiers typeset as subscripted mathematics, empty braces and Python tuples in detail cells, raw criterion keys, a space before citations and a doubled math delimiter in the abstract. The cell-level corrections of the registry tables are:

| Registry table | Row | Column | Before (v2.0) | After (v2.1) |
|---|---|---|---|---|
| M12 head-to-head | verdict | M11 | 120 characters, unbalanced parenthesis | 227 characters (`m11.headline`) |
| M12 convergence | 50-digit series centres (`centres`): truncation $\lvert c_K\rvert R^K$ at R = 0.05 (H, mu~2) | item | plain word | code span (`centres`) |
| M12 convergence | 50-digit series centres (`centres_hp`): truncation $\lvert c_K\rvert R^K$ at R = 0.05 (H, mu~2) | item | identifier typeset as a math subscript | code span (`centres_hp`) |
| M12 criteria | 19 rows | name | raw keys with underscores replaced by blanks | readable labels (raw key kept in the registry) |
| v2.0 gate list | fresh notebook rerun reproduces every parsed Step 1-6 / Phase 2 value exactly | detail | empty-dict literal | 0 mismatches |
| v2.0 gate list | M12 Grand Scorecard: 62/69 PASS, 0 TENSION, 0 PATHOLOGY (5 CONDITIONAL, 2 FALSIFIED = Regime A) | detail | dict literal: PASS 62, CONDITIONAL 5, FALSIFIED 2, TENSION 0, PATHOLOGY 0, INFO 0 | 62 PASS, 5 CONDITIONAL, 2 FALSIFIED, 0 TENSION, 0 PATHOLOGY, 0 INFO |
| v2.0 gate list | FP-2 verified at quadratic order on 16001x241 (`pass_all`, c_s^2 < 1); quadratic order only | name | identifier typeset as a math subscript | code span `pass_all` |
| v2.0 gate list | FP-2 verified at quadratic order on 16001x241 (`pass_all`, c_s^2 < 1); quadratic order only | name | em dash | semicolon |
| v2.0 gate list | M12 regularity: 96-node contour principal parts <= 9.4e-53 (48-node 3.0e-38 is aliasing, unchanged at 70 digits) | detail | 16-digit float 9.`367523650573145e`-53 | 9.37e-53 |
| v2.0 gate list | FP-1 minimal matter REGULAR at t_B and both Hdot = 0 (∣local order∣ <= 3.4e-5) | detail | tuple literal: 3.`3591250174960416e`-05; m=8,k=0.01; t=0 | max ∣local order∣ = 3.36e-05 at m = 8, k = 0.01, t = 0 |

**M12 and M13.** The reconciliation of Section 6.6 is summarized in its table; the three seams (the $\Lambda_{\rm sc}$ normalisation, the $f_{\rm NL}^{\rm equil}$ engine and the transferred outer cycle) are carried as limitations of FP-2 in Section 10.

## Appendix C. Consistency, Convergence and Reproducibility

**Cross-phase consistency.** The following 206 quantities are shared between phases or missions and were checked by `verify_v2_1_provenance.py`; each maximal relative difference lies within the stated tolerance, printed with two significant figures (for values reported with rounding the tolerance is half a unit of the last reported digit):

| # | Quantity checked across phases | Values | max rel. diff. | tol. |
|---|---|---|---|---|
| 1 | benchmark table vs M7 constants: n_s (Planck) | bench = 0.9649; M7 = 0.9649 | 0 | 1.0e-12 |
| 2 | benchmark table vs M7 constants: N_eff (Planck) | bench = 2.99; M7 = 2.99 | 0 | 1.0e-12 |
| 3 | benchmark table vs M7 constants: N_eff (P-ACT-LB) | bench = 2.86; M7 = 2.86 | 0 | 1.0e-12 |
| 4 | benchmark table vs M7 constants: Delta N_eff (BBN) | bench = 0.22; M7 = 0.22 | 0 | 1.0e-12 |
| 5 | I_3 (tensor spectrum integral) | M9 = 0.030060349; M10 = 0.030060349; M11 = 0.030060349 | 0 | 1.0e-12 |
| 6 | I_3 grid 60 vs 120 (M9) | 60 = 0.030060349; 120 = 0.030058578 | 5.9e-05 | 1.0e-03 |
| 7 | Omega_GW h^2 (one bounce, E_B=1e+14) | M9 = 2.7611558e-23; M10 = 2.7611558e-23; M11 = 2.7611558e-23 | 0 | 1.0e-12 |
| 8 | Delta N_cyc (E_B=1e+14) | M9 = 56.591987; M10 = 56.591987; M11 = 56.591987 | 0 | 1.0e-12 |
| 9 | lambda_past (E_B=1e+14) | M9 = 1.9232999e+48; M10 = 1.9232999e+48; M11 = 1.9232999e+48 | 0 | 1.0e-12 |
| 10 | T_rh (E_B=1e+14) | M9 = 1.5e+11; M10 = 1.5e+11; M11 = 1.5e+11 | 0 | 1.0e-12 |
| 11 | Omega_GW h^2 (one bounce, E_B=1e+15) | M9 = 1.2574985e-18; M10 = 1.2574985e-18; M11 = 1.2574985e-18 | 0 | 1.0e-12 |
| 12 | Delta N_cyc (E_B=1e+15) | M9 = 57.917605; M10 = 57.917605; M11 = 57.917605 | 0 | 1.0e-12 |
| 13 | lambda_past (E_B=1e+15) | M9 = 1.2875245e+49; M10 = 1.2875245e+49; M11 = 1.2875245e+49 | 0 | 1.0e-12 |
| 14 | T_rh (E_B=1e+15) | M9 = 4.9917477e+12; M10 = 4.9917477e+12; M11 = 4.9917477e+12 | 0 | 1.0e-12 |
| 15 | f_NL^local (entropic conversion, r -> 1) | M8 = -1.25; M10 = -1.25; M11 = -1.25 | 0 | 1.0e-12 |
| 16 | n_s after the bounce (target 0.9743) | M10 = 0.97429707; M11 = 0.97429707 | 0 | 1.0e-12 |
| 17 | n_s after the bounce (target 0.9649) | M10 = 0.96489707; M11 = 0.96489707 | 0 | 1.0e-12 |
| 18 | n_s after the bounce (target 0.9743), M8 vs M10 (different mode grids) | M8 = 0.97429833; M10 = 0.97429707 | 1.3e-06 | 1.0e-05 |
| 19 | relic tensor ratio r (M9 vs M11) | M9 = 5.1411004e-62; M11 = 5.1411004e-62 | 0 | 1.0e-12 |
| 20 | E_B,max (M8) as used by M9 | M8 = 1.4363927e+15; M9 = 1.4363927e+15 | 0 | 1.0e-12 |
| 21 | M_Pl,red [GeV] | M7 = 2.4353232e+18; M8 = 2.4353232e+18; M10 = 2.4353232e+18; M11 = 2.4353232e+18 | 0 | 1.0e-12 |
| 22 | exact LQC GW: Omega_GW h^2 gamma=0.2375 (M7 part1 vs part5) | part1 = 6.8293271e-05; part5 = 6.8293271e-05 | 0 | 1.0e-12 |
| 23 | sharp-cutoff Omega_GW h^2 gamma=0.2375: M6 vs M7 | M6 = 1.4681117e-06; M7 = 1.4681117e-06 | 0 | 1.0e-06 |
| 24 | c_s^2 max M10 grid 1x vs 2x | 1x = 3.1029051; 2x = 3.1029097 | 1.5e-06 | 1.0e-03 |
| 25 | P2-D1 Om_curv attractor slope $\lvert H\rvert\le10^{7}$: M6 report vs notebook rerun | reported = -1.7486; source = -1.7486 | 0 | 2.9e-05 |
| 26 | P2-D1 Om_shear attractor slope $\lvert H\rvert\le10^{7}$: M6 report vs notebook rerun | reported = -1.2491; source = -1.2491 | 0 | 4.0e-05 |
| 27 | P2-D1 Om_shear $\lvert H\rvert\le10^{7}$: M6 report vs notebook rerun | reported = 3.42e-08; source = 3.415e-08 | 1.5e-03 | 1.5e-03 |
| 28 | P2-D1 Om_curv $\lvert H\rvert\le10^{5}$: M6 report vs notebook rerun | reported = 1.1e-08; source = 1.103e-08 | 2.7e-03 | 4.5e-03 |
| 29 | P2-D1 Mixmaster wall reflections $\lvert H\rvert\le10^{5}$: M6 report vs notebook rerun | report = 2; notebook = 2 | 0 | 0 |
| 30 | Phase 3 z(rho_0) vs benchmark table (SM tree level 1) | reported = -1.9; source = -1.9 | 1.2e-13 | 2.6e-03 |
| 31 | Phase 3 z(PPN gamma) vs benchmark table | reported = -0.91; source = -0.91304348 | 3.3e-03 | 5.5e-03 |
| 32 | Phase 3 z(PPN beta) vs benchmark table | reported = 0.53; source = 0.52564103 | 8.2e-03 | 9.4e-03 |
| 33 | Phase 3 z(WEP eta) vs benchmark table | reported = 0.55; source = 0.54626778 | 6.8e-03 | 9.1e-03 |
| 34 | Phase 3 z(n_s, Planck) vs benchmark table | reported = 2.24; source = 2.2380952 | 8.5e-04 | 2.2e-03 |
| 35 | Phase 3 z(alpha_s, Planck) vs benchmark table | reported = 0.67; source = 0.67164179 | 2.5e-03 | 7.5e-03 |
| 36 | Phase 3 z(alpha_s, P-ACT-LB) vs benchmark table | reported = -1.19; source = -1.1923077 | 1.9e-03 | 4.2e-03 |
| 37 | Phase 3 z(f_NL^local) vs benchmark table | reported = -0.07; source = -0.068627451 | 2.0e-02 | 7.1e-02 |
| 38 | Phase 3 z(f_NL^equil) vs benchmark table | reported = 0.55; source = 0.55319149 | 5.8e-03 | 9.1e-03 |
| 39 | Phase 3 z(N_eff, Planck) vs benchmark table and M7 N_eff^SM | reported = 0.32; source = 0.31764706 | 7.4e-03 | 1.6e-02 |
| 40 | Phase 3 z(N_eff, P-ACT-LB) vs benchmark table | reported = 1.42; source = 1.4153846 | 3.3e-03 | 3.5e-03 |
| 41 | Phase 3 z(Omega_K) vs benchmark table | reported = -0.37; source = -0.36842105 | 4.3e-03 | 1.4e-02 |
| 42 | delta_b (c=4, P-ACT-LB): Phase 3 OH-10 vs Step 6 notebook | reported = 0.01124; source = 0.01124 | 0 | 4.4e-04 |
| 43 | 2PN light bending: Phase 3 OH-4/5 (15 pi/4) vs Step 3.9 notebook | Phase3 = 11.780972; notebook = 11.780972 | 0 | 1.0e-15 |
| 44 | 2PN exponential metric: Phase 3 OH-4/5 (4 pi) vs Step 3.9 notebook | Phase3 = 12.566371; notebook = 12.566371 | 0 | 1.0e-15 |
| 45 | OH-10 G_S = F_S lower bound: Phase 3 vs Phase 2 notebook min_t F_S (w_b = 1) | Phase3 = 1; notebook = 1 | 0 | 1.0e-12 |
| 46 | post-bounce U(1) scale v_PTA: M9 scorecard (3 s.f.) vs Step 6 notebook | reported = 6.89e+13; source = 6.888e+13 | 2.9e-04 | 7.3e-04 |
| 47 | OH-6 chi_max x=0.30 L=12: Phase 3 executive summary vs lattice table | reported = 176; source = 176 | 0 | 2.8e-03 |
| 48 | OH-6 chi_max x=0.30 L=16: Phase 3 executive summary vs lattice table | reported = 165; source = 164.9 | 6.1e-04 | 3.0e-03 |
| 49 | OH-6 chi_max x=0.30 L=20: Phase 3 executive summary vs lattice table | reported = 163; source = 162.5 | 3.1e-03 | 3.1e-03 |
| 50 | OH-6 FSS exponent x=0.30: executive summary vs lattice section | summary = -0.16; section = -0.16 | 0 | 1.0e-12 |
| 51 | I_3 (FP-1 tensor spectrum): M12 transfer module vs GW budget at E_B = 1e14 and 1e15 | transfer = 0.28727931; budget1e14 = 0.28727931; budget1e15 = 0.28727931 | 0 | 1.0e-12 |
| 52 | f_NL^local (entropic conversion, r -> 1): M11 vs M12 | M11 = -1.25; M12 = -1.25 | 0 | 1.0e-12 |
| 53 | M11 window (published F_S): M11 JSON vs M12 Part 0 audit | M11 = 34; M12 = 34 | 0 | 0 |
| 54 | M11 fiducial min c_s^2: M11 scan vs M12 corrected-F_S audit (verdict unchanged) | M11 = 0.097058032; M12 = 0.097058032 | 0 | 1.0e-06 |
| 55 | E_B,max of M11 as quoted by M12 | M11 = 1.2378328e+16; M12 = 1.2378328e+16 | 0 | 1.0e-12 |
| 56 | M_Pl,red [GeV]: M7 constants vs M12 (from mu = (sqrt3/2)(M/E_B)^2) | M7 = 2.4353232e+18; M12@1e14 = 2.4353232e+18; M12@1e15 = 2.4353232e+18 | 0 | 1.0e-12 |
| 57 | H_B = M_Pl,red/mu: M12 strong-coupling rows | stored = 4.7414673e+11; M/mu = 4.7414673e+11 | 1.3e-16 | 1.0e-12 |
| 58 | benchmark constants Phase 3 -> M12: z(PPN gamma) | M12 = -0.91304348; bench = -0.91304348; Phase3 = -0.91304348 | 1.2e-16 | 1.0e-12 |
| 59 | benchmark constants -> M12: z(PPN beta) | M12 = 0.52564103; bench = 0.52564103 | 0 | 1.0e-12 |
| 60 | benchmark constants -> M12: z(WEP eta) | M12 = 0.54626778; bench = 0.54626778 | 2.0e-16 | 1.0e-12 |
| 61 | benchmark constants -> M12: z(f_NL^local) | M12 = -0.068627451; bench = -0.068627451 | 0 | 1.0e-12 |
| 62 | benchmark constants -> M12: z(n_s, P-ACT-LB) | M12 = -0.0017499409; bench = -0.0017499409 | 0 | 1.0e-12 |
| 63 | M12 E_B,max: strong coupling 1x vs 2x grids | 1x = 6.273457e+15; 2x = 6.273457e+15 | 0 | 1.0e-12 |
| 64 | M12 FP-1 c_s^2 max: 8001x121 vs 16001x241 | 8001x121 = 0.99961284; 16001x241 = 0.99961284 | 0 | 1.0e-09 |
| 65 | M12 regularity 48 nodes: 50 vs 70 digits (aliasing, not precision) | dps50 = 3.0006469e-38; dps70 = 3.0006469e-38 | 8.7e-16 | 1.0e-06 |
| 66 | M12 S4 covariant FD: 1x vs 2x nodes | 1x = 4.1187723e-16; 2x = 4.1187723e-16 | 1.9e-10 | 1.0e-06 |
| 67 | M12 tensor integral I_3: 60 vs 120 nodes | 60 = 0.28727931; 120 = 0.28727931 | 3.4e-12 | 1.0e-09 |
| 68 | FP-1 min G_S (8001x121) | M12 = 3.1549095; M13 = 3.1549095 | 4.7e-09 | 1.0e-06 |
| 69 | FP-1 min F_S (8001x121) | M12 = 3.1516334; M13 = 3.1516334 | 4.6e-09 | 1.0e-06 |
| 70 | FP-1 max c_s^2 (8001x121) | M12 = 0.99961284; M13 = 0.99961284 | 2.4e-12 | 1.0e-06 |
| 71 | FP-1 min c_s^2 (8001x121) | M12 = 0.21829126; M13 = 0.21829125 | 4.3e-08 | 1.0e-06 |
| 72 | FP-1 min 1 - c_s^2 (M12 50 digits vs M13 double precision) | M12 = 0.00038716055; M13 = 0.00038716055 | 6.3e-09 | 1.0e-06 |
| 73 | FP-1 phi_B: M12 vs M13 vs M14 port | M12 = -0.081352121; M13 = -0.081352121; M14 = -0.081352121 | 3.0e-11 | 1.0e-08 |
| 74 | FP-1 screened m_eff^2(t_B) | M12 = 30.560075; M13 = 30.560326 | 8.2e-06 | 1.0e-04 |
| 75 | FP-1 bare V_PhiPhi(t_B) | M12 = -172.12614; M13 = -172.12668 | 3.1e-06 | 1.0e-04 |
| 76 | FP-1 tensor integral I_3 (120 k) | M12 = 0.28727931; M13 = 0.28730214 | 7.9e-05 | 2.0e-04 |
| 77 | FP-1 min phi_c' (whole forward run) | M12 = 8.5880469e-09; M13 = 8.5880469e-09 | 1.9e-16 | 1.0e-09 |
| 78 | FP-1 $M_{H,\min}$ / H_B at the bounce | M12 = 14.002591; M13 = 14.002591 | 5.9e-13 | 1.0e-06 |
| 79 | FP-1 E_B,max: M12 vs M13 transferred | M12 = 6.273457e+15; M13 = 6.273457e+15 | 0 | 1.0e-12 |
| 80 | normalisation E3 = E_B,max^(3) M12 / M13 (FP-1) | M13 `p5.norm.E3` = 4.4378283; recomputed = 4.4378283 | 0 | 1.0e-12 |
| 81 | normalisation E4 = E_B,max^(4) M12 / M13 (FP-1) | M13 `p5.norm.E4` = 2.3003969; recomputed = 2.3003969 | 0 | 1.0e-12 |
| 82 | normalisation L3 = Lambda_min M12 / M13 at 1e15 GeV | M13 `p5.norm.L3` = 2.1060694; recomputed = 2.1060694 | 0 | 1.0e-12 |
| 83 | E_B,max scales as Lambda^2: E3 vs $L_3^2$ | E3 = 4.4378283; $L_3^2$ = 4.4355283 | 5.2e-04 | 1.0e-03 |
| 84 | FP-1 f_NL^equil (M12) as quoted by M13 | registry = -1.466704; M13 = -1.466704 | 0 | 1.0e-12 |
| 85 | FP-1 f_NL^equil (M13): Part 4 vs Part 5 | Part4 = 3.1900958; Part5 = 3.1900958 | 0 | 1.0e-12 |
| 86 | FP-1 f_NL^local: M12 vs M13 scorecard | M12 = -1.25; M13 = -1.25 | 0 | 1.0e-12 |
| 87 | FP-1 one-loop maximum at 1e15 GeV: M12 as quoted by M13 vs the v2.0 scale table | M13 quote = 1.3203822e-11; v2.0 table = 1.3203822e-11 | 0 | 1.0e-12 |
| 88 | FP-2 constant kap | M12 = 9.3100239; M13 = 9.3100239 | 0 | 1.0e-14 |
| 89 | FP-2 constant c2 | M12 = 16.101164; M13 = 16.101164 | 0 | 1.0e-14 |
| 90 | FP-2 constant lam | M12 = 0.83810229; M13 = 0.83810229 | 0 | 1.0e-14 |
| 91 | FP-2 constant h0 | M12 = 0.31849134; M13 = 0.31849134 | 0 | 1.0e-14 |
| 92 | FP-2 constant V0 | M12 = 0.22264432; M13 = 0.22264432 | 0 | 1.0e-14 |
| 93 | FP-2 min G_S (16001x241) | M12 = 2.1915329; M13 = 2.1915329 | 1.3e-12 | 1.0e-06 |
| 94 | FP-2 min F_S (16001x241) | M12 = 0.11771884; M13 = 0.11771865 | 1.6e-06 | 1.0e-05 |
| 95 | FP-2 max c_s^2 (16001x241) | M12 = 0.97988428; M13 = 0.97988429 | 6.2e-09 | 1.0e-06 |
| 96 | FP-2 min c_s^2 (16001x241) | M12 = 0.046119518; M13 = 0.04611945 | 1.5e-06 | 1.0e-05 |
| 97 | FP-2 min 1 - c_s^2 at 50 digits | M12 = 0.020115719; M13 = 0.020115719 | 4.1e-15 | 1.0e-09 |
| 98 | tensor ratio I_3(FP-2) / I_3(FP-1) | M13 `p5.I3_ratio` = 0.030914404; recomputed = 0.030914404 | 0 | 1.0e-12 |
| 99 | Lambda ratio FP-1 / FP-2 at 1e15 GeV | M13 `p5.Lambda_ratio_fp1_fp2` = 0.89891474; recomputed = 0.89891474 | 0 | 1.0e-12 |
| 100 | Omega_GW h^2 (E_B = 1e14), FP-2 | M13 = 4.5897579e-23; I3 ratio $\times$ M12 = 4.5897579e-23 | 0 | 1.0e-12 |
| 101 | Omega_GW h^2 (E_B = 1e15), FP-2 | M13 = 2.0974705e-18; I3 ratio $\times$ M12 = 2.0974705e-18 | 0 | 1.0e-12 |
| 102 | relic tensor ratio r, FP-2 | M13 = 5.6222e-73; I3 ratio $\times$ M12 = 5.6222e-73 | 0 | 1.0e-12 |
| 103 | T_rh / Lambda_min (E_B = 1e14), FP-2 | M13 = 0.35868597; Lambda ratio $\times$ M12 = 0.35868597 | 0 | 1.0e-12 |
| 104 | T_rh / Lambda_min (E_B = 1e15), FP-2 | M13 = 0.37715595; Lambda ratio $\times$ M12 = 0.37715595 | 0 | 1.0e-12 |
| 105 | Delta N_cyc (E_B = 1e14), FP-2 inherited | M13 = 61.645675; M12 = 61.645675 | 0 | 1.0e-12 |
| 106 | Delta N_cyc (E_B = 1e15), FP-2 inherited | M13 = 63.178525; M12 = 63.178525 | 0 | 1.0e-12 |
| 107 | lambda_past (E_B = 1e14), FP-2 inherited | M13 = 1.8514382e+48; M12 = 1.8514382e+48 | 0 | 1.0e-12 |
| 108 | lambda_past (E_B = 1e15), FP-2 inherited | M13 = 1.2394176e+49; M12 = 1.2394176e+49 | 0 | 1.0e-12 |
| 109 | Regime A failure cycle (E_B = 1e14) | M13 = 7; M12 = 7 | 0 | 0 |
| 110 | Regime A failure cycle (E_B = 1e15) | M13 = 28; M12 = 28 | 0 | 0 |
| 111 | n_s after the FP-2 bounce (target 0.9743) vs FP-1 | FP-1 (M12) = 0.97429405; FP-2 (M13) = 0.97429503 | 1.0e-06 | 1.0e-05 |
| 112 | n_s after the FP-2 bounce (target 0.9649) vs FP-1 | FP-1 (M12) = 0.96489406; FP-2 (M13) = 0.96489504 | 1.0e-06 | 1.0e-05 |
| 113 | E_B,max^(3) of FP-2 in the M12 normalisation | M13 = 7.8291271e+15; E3 $\times$ M13 def. = 7.8291271e+15 | 0 | 1.0e-12 |
| 114 | E_B,max^(4) of FP-2 in the M12 normalisation | M13 = 7.5361102e+15; E4 $\times$ M13 def. = 7.5361102e+15 | 0 | 1.0e-12 |
| 115 | E_B,max of FP-2 (M12 normalisation) = min(cubic, quartic) | M13 = 7.5361102e+15; min = 7.5361102e+15 | 0 | 1.0e-12 |
| 116 | E_B,max of FP-2b (M12 normalisation) = min(cubic, quartic) | M13 = 8.4561671e+15; min = 8.4561671e+15 | 0 | 1.0e-12 |
| 117 | E_B window ratio FP-2 / FP-1 (∣t∣ <= 2, M13 definition) | M13 = 1.2454259; recomputed = 1.2454259 | 0 | 1.0e-12 |
| 118 | E_B window ratio FP-2 / FP-1 (t_B-only criterion) | M13 = 0.22436395; recomputed = 0.22436395 | 0 | 1.0e-12 |
| 119 | Lambda_3(t_B) ratio FP-2 / FP-1 at 1e15 GeV | M13 = 0.41108852; recomputed = 0.41108852 | 0 | 1.0e-12 |
| 120 | z f_NL^equil FP-1 (M12) | registry = 0.52198502; recomputed = 0.52198502 | 0 | 1.0e-12 |
| 121 | z f_NL^equil FP-1 (M13) | M13 = 0.62106587; recomputed = 0.62106587 | 0 | 1.0e-12 |
| 122 | z f_NL^equil FP-2 (M13) | M13 = 0.50426478; scorecard = 0.50426478; recomputed = 0.50426478 | 0 | 1.0e-12 |
| 123 | z N_eff (Planck 2018): FP-2 vs FP-1 | FP-1 (v2.0) = 0.31764706; FP-2 (M13) = 0.31764706 | 2.2e-10 | 1.0e-09 |
| 124 | z N_eff (P-ACT-LB 2025): FP-2 vs FP-1 | FP-1 (v2.0) = 1.4153846; FP-2 (M13) = 1.4153846 | 6.4e-11 | 1.0e-09 |
| 125 | z PPN gamma: FP-2 vs FP-1 | FP-1 (v2.0) = -0.91304348; FP-2 (M13) = -0.91304348 | 0 | 1.0e-12 |
| 126 | z PPN beta: FP-2 vs FP-1 | FP-1 (v2.0) = 0.52564103; FP-2 (M13) = 0.52564103 | 0 | 1.0e-12 |
| 127 | z WEP eta: FP-2 vs FP-1 | FP-1 (v2.0) = 0.54626778; FP-2 (M13) = 0.54626778 | 0 | 1.0e-12 |
| 128 | z f_NL^local: FP-2 vs FP-1 | FP-1 (v2.0) = -0.068627451; FP-2 (M13) = -0.068627451 | 0 | 1.0e-12 |
| 129 | M13 max ∣z∣ (scorecard recount) | M13 = 1.4153846; recount = 1.4153846 | 0 | 1.0e-12 |
| 130 | M13 criteria passed (22) | `p5.criteria_pass` = 22; recount = 22; `p5.criteria_n` = 22 | 0 | 0 |
| 131 | M13 scorecard PASS count (66) | `p5.score` = 66; recount = 66 | 0 | 0 |
| 132 | M13 scorecard total (73) | `p5.score.total` = 73; rows = 73; PASS+COND+FALS = 73 | 0 | 0 |
| 133 | FP-2 basin on 3 grids (60/60) | 801x41 = 60; 8001x121 = 60; 16001x241 = 60; all = 60 | 0 | 0 |
| 134 | refined 1D pass width fp1.V0 | stored = 0.31163237; recomputed = 0.31163237 | 0 | 1.0e-12 |
| 135 | refined 1D pass width fp2.h0 | stored = 0.16855821; recomputed = 0.16855821 | 4.9e-16 | 1.0e-12 |
| 136 | refined 1D pass width fp2.mu0 | stored = 0.12375969; recomputed = 0.12375969 | 3.4e-16 | 1.0e-12 |
| 137 | eps_X of FP-2: scorecard vs heavy-mediator audit | scorecard = 8.6895936; audit = 8.6895936 | 0 | 0 |
| 138 | $R_{4/2}$ (sup) of FP-2: scorecard vs audit | scorecard = 0.06928453; audit = 0.06928453 | 0 | 0 |
| 139 | $R_{4/2}$ (pointwise) of FP-2: scorecard vs audit | scorecard = 0.14674; audit = 0.14674 | 0 | 0 |
| 140 | chi_H of FP-2: scorecard vs audit | scorecard = 0.05907404; audit = 0.05907404 | 0 | 0 |
| 141 | $K_{\rm UV}$ min of FP-2: scorecard vs UV audit | scorecard = 1.0361574; audit = 1.0361574 | 0 | 0 |
| 142 | radiative X^3 of FP-2: scorecard vs Part 5 | scorecard = 1.1109271e-09; p5 = 1.1109271e-09 | 0 | 0 |
| 143 | E_B where the FP-2 scale ordering closes: scorecard vs Part 3 | scorecard = 2.1354083e+16; p3 = 2.1354083e+16 | 0 | 0 |
| 144 | FP-1 min phi_c' (∣t - t_B∣ <= 20) | M13 = 0.045842584; M14 = 0.045851005 | 1.8e-04 | 1.0e-03 |
| 145 | FP-1 min G_S (port) | M13 = 3.1549095; M14 = 3.1549095 | 2.0e-11 | 1.0e-06 |
| 146 | FP-1 min F_S (port) | M13 = 3.1516334; M14 = 3.1516333 | 3.4e-08 | 1.0e-06 |
| 147 | FP-1 max c_s^2 (port) | M13 = 0.99961284; M14 = 0.99961283 | 7.1e-09 | 1.0e-06 |
| 148 | FP-2 x_B (bounce value of Phi) | M13 = 0.12615974; M14 = 0.12615974 | 1.2e-14 | 1.0e-10 |
| 149 | FP-2 c_Phi^2(t_B) | M13 = 0.044393105; M14 = 0.044393105 | 9.2e-10 | 1.0e-08 |
| 150 | FP-2 min D-hat (constraint determinant) | M13 = 0.78267555; M14 = 0.7826757 | 1.9e-07 | 1.0e-06 |
| 151 | FP-2 min phi_c' (∣t - t_B∣ <= 20) | M13 = 0.07568412; M14 = 0.075706754 | 3.0e-04 | 1.0e-03 |
| 152 | FP-2 GS_min (port vs M13 801x41) | M13 = 2.1915488; M14 = 2.1915488 | 2.2e-12 | 1.0e-05 |
| 153 | FP-2 FS_min (port vs M13 801x41) | M13 = 0.11771865; M14 = 0.11771891 | 2.3e-06 | 1.0e-05 |
| 154 | FP-2 cs2_max (port vs M13 801x41) | M13 = 0.97988425; M14 = 0.97988426 | 5.4e-09 | 1.0e-05 |
| 155 | FP-2 cs2_min (port vs M13 801x41) | M13 = 0.046190094; M14 = 0.046190191 | 2.1e-06 | 1.0e-05 |
| 156 | `m12.plugin.stress_max.1e15` consumed by M14 | v2.0 = 0.3; M14 = 0.3 | 0 | 0 |
| 157 | `m6.beta_bound` consumed by M14 | v2.0 = 4.4948297e-09; M14 = 4.4948297e-09 | 0 | 0 |
| 158 | `m6.sigH0_per_beta` consumed by M14 | v2.0 = 0.0090826198; M14 = 0.0090826198 | 0 | 0 |
| 159 | `nb.oh8.ekp.H7.slope_c` consumed by M14 | v2.0 = -1.7486; M14 = -1.7486 | 0 | 0 |
| 160 | `nb.oh8.ekp.H7.slope_s` consumed by M14 | v2.0 = -1.2491; M14 = -1.2491 | 0 | 0 |
| 161 | `nb.oh8.mix.H7.Om_s` consumed by M14 | v2.0 = 0.8569; M14 = 0.8569 | 0 | 0 |
| 162 | `p3.oh8.c6_sup` consumed by M14 | v2.0 = 0.26; M14 = 0.26 | 0 | 0 |
| 163 | `p3.oh8.c6_trapped` consumed by M14 | v2.0 = 0.995; M14 = 0.995 | 0 | 0 |
| 164 | `p3.oh8.grad_fail_eps` consumed by M14 | v2.0 = 0.5; M14 = 0.5 | 0 | 0 |
| 165 | `p3.oh8.grad_fail_factor` consumed by M14 | v2.0 = 3.3; M14 = 3.3 | 0 | 0 |
| 166 | `p3.oh8.partial_hi` consumed by M14 | v2.0 = 0.83; M14 = 0.83 | 0 | 0 |
| 167 | `p3.oh8.partial_lo` consumed by M14 | v2.0 = 0.47; M14 = 0.47 | 0 | 0 |
| 168 | `p3.oh8.sup_max` consumed by M14 | v2.0 = 0.263; M14 = 0.263 | 0 | 0 |
| 169 | `p3.oh8.trapped_min` consumed by M14 | v2.0 = 0.96; M14 = 0.96 | 0 | 0 |
| 170 | `p3.oh8.ultralocal_dex` consumed by M14 | v2.0 = 0.06; M14 = 0.06 | 0 | 0 |
| 171 | CMB beta bound used by M14 (FP-1 / FP-2) | v2.0 `m6.beta_bound` = 4.4948297e-09; M14 fp1 = 4.4948297e-09; M14 fp2 = 4.4948297e-09 | 0 | 0 |
| 172 | beta at the critical entry Omega_sigma (FP1) = CMB bound | bound = 4.4948297e-09; beta($\Omega_{\sigma,\rm crit}$) = 4.4948353e-09 | 1.2e-06 | 1.0e-05 |
| 173 | Omega_sigma,crit (FP1) identical across the four bounce families | `p4.cmb` = 3.3306375e-05; polarized ($c=5$) = 3.3306375e-05; U1 ($c=5$, $f_Q=1$) = 3.3306375e-05; U2 ($c=5$, $v=1.5$) = 3.3306375e-05; U2 ($c=5$, $v=1.5$, DBI) = 3.3306375e-05 | 0 | 0 |
| 174 | beta at the critical entry Omega_sigma (FP2) = CMB bound | bound = 4.4948297e-09; beta($\Omega_{\sigma,\rm crit}$) = 4.4948327e-09 | 6.8e-07 | 1.0e-05 |
| 175 | Omega_sigma,crit (FP2) identical across the four bounce families | `p4.cmb` = 1.8396558e-05; polarized ($c=5$) = 1.8396558e-05; U1 ($c=5$, $f_Q=1$) = 1.8396558e-05; U2 ($c=5$, $v=1.5$) = 1.8396558e-05; U2 ($c=5$, $v=1.5$, DBI) = 1.8396558e-05 | 0 | 0 |
| 176 | GS shift U1 (f = 1) - polarized, c4 | stored = -0.019921875; recomputed = -0.019921875 | 0 | 1.0e-12 |
| 177 | GS shift U1 (f = 2) - polarized, c4 | stored = -0.013671875; recomputed = -0.013671875 | 0 | 1.0e-12 |
| 178 | GS shift U1 (f = 1) - polarized, c5 | stored = -0.018779297; recomputed = -0.018779297 | 0 | 1.0e-12 |
| 179 | GS shift U1 (f = 2) - polarized, c5 | stored = -0.011630859; recomputed = -0.011630859 | 0 | 1.0e-12 |
| 180 | benchmark 1A (c4): PDE vs ODE Sigma^2 at the end | ODE = 2.7628038e-07; PDE = 2.7628038e-07 | 3.1e-10 | 1.0e-08 |
| 181 | benchmark 1A (c5): PDE vs ODE Sigma^2 at the end | ODE = 7.9576033e-09; PDE = 7.9576033e-09 | 2.0e-09 | 1.0e-08 |
| 182 | benchmark 1A: worst state-vector rel. diff (Part 1 maximum vs per-run recount) | p1.1A.rel_max = 1.4292375e-13; recount = 1.4292375e-13 | 0 | 0 |
| 183 | benchmark 1C spike height: dt vs dt/2 (N = 1024) | dt = 4.256246; dt/2 = 4.256246 | 9.2e-11 | 1.0e-08 |
| 184 | benchmark 1C spike height: N = 1024 vs 2048 | 1024 = 4.256246; 2048 = 4.2562438 | 5.4e-07 | 1.0e-05 |
| 185 | benchmark 1C spike velocity $v^*$: N = 1024 vs 2048 | 1024 = 1.4914187; 2048 = 1.4913949 | 1.6e-05 | 1.0e-04 |
| 186 | benchmark 1C spike width: N = 1024 vs 2048 | 1024 = 0.25921388; 2048 = 0.25923926 | 9.8e-05 | 1.0e-03 |
| 187 | onset of local bounce failure (U1, c = 5): Part 4 vs Part 5 | Part 4 = 0.96317513; Part 5 = 0.96317513 | 0 | 0 |
| 188 | near-critical case A amplitude vs GS threshold (U1, c = 5, f = 1) | GS threshold = 0.9612207; case A $\Omega_{\sigma,0}$ = 0.96119141 | 3.0e-05 | 1.0e-03 |
| 189 | critical bounce amplitude: DBI vs canonical (U2, c = 5) | canonical = 0.97878906; DBI = 0.97878906 | 0 | 0 |
| 190 | case A convergence order of CH_2_max vs nominal 4 | nominal = 4; measured = 3.9423066 | 1.4e-02 | 5.0e-02 |
| 191 | case A convergence order of CM_2_max vs nominal 4 | nominal = 4; measured = 3.9590215 | 1.0e-02 | 5.0e-02 |
| 192 | case A convergence order of CH_inf_max vs nominal 4 | nominal = 4; measured = 4.134669 | 3.4e-02 | 5.0e-02 |
| 193 | case A convergence order of CM_inf_max vs nominal 4 | nominal = 4; measured = 3.9241101 | 1.9e-02 | 5.0e-02 |
| 194 | Bianchi IX (c = 5): runs smoothed (200/200) | n = 200; n_ok = 200; smoothed = 200 | 0 | 0 |
| 195 | strong SP runs = polarized + unpolarized (24 = 5 + 19) | total = 24; pol + unpol = 24; list = 24 | 0 | 0 |
| 196 | unpolarized SP apices ultralocal (19/19) | unpolarized SP = 19; ultralocal = 19; list = 19 | 0 | 0 |
| 197 | ultralocal class agreement + disagreements = evolved runs | evolved = 218; n = 218; agree + disagree = 218 | 0 | 0 |
| 198 | M14 scorecard passes (10/19 recount) | `p5.n_pass` = 10; recount = 10 | 0 | 0 |
| 199 | M14 scorecard criteria (19) | `p5.n_criteria` = 19; rows = 19 | 0 | 0 |
| 200 | SymPy identities with zero residual (22) | `p1.sympy.n_identities` = 22; recount = 22; scorecard = 22 | 0 | 0 |
| 201 | 40-digit check points (16) | `p1.mp40.n_points` = 16; entries = 16 | 0 | 0 |
| 202 | 40-digit worst residual: Part 1 vs scorecard | `p1.mp40.worst` = 5.9397203e-60; scorecard = 5.9397203e-60 | 0 | 0 |
| 203 | reconcile z f_NL FP-1 (M12) | registry = 0.52198502; Module 0 = 0.52198502 | 0 | 1.0e-12 |
| 204 | reconcile z f_NL FP-1 (M13) | M13 = 0.62106587; Module 0 = 0.62106587 | 0 | 1.0e-12 |
| 205 | reconcile E3 / E4 normalisation | M13 E3 = 4.4378283; Module 0 E3 = 4.4378283 | 0 | 0 |
| 206 | reconcile difference f_NL(M13) - f_NL(M12) | Module 0 = 4.6567997; registry = 4.6567997 | 0 | 1.0e-12 |

**Provenance gates.**

| # | Provenance gate (`verify_v2_1_provenance.py`) | Result | Detail |
|---|---|---|---|
| 1 | v2.0 snapshot: every file matches SNAPSHOT_SOURCE.json (path, bytes, sha256) | PASS | 18 files |
| 2 | v2.0 snapshot: files listed in the v2.0 SHA256SUMS.txt match it | PASS | 6 listed files |
| 3 | v2.0 registry identical in the snapshot and in the M13 / M14 inputs | PASS | sha256 prefix `65dcac48e5d67124` |
| 4 | M13 results identical in `12_` and in the M14 inputs | PASS | sha256 prefix `9185424112c9e2db` |
| 5 | M14 results hash recorded by Module 0 unchanged | PASS | sha256 prefix `299a8db4a0d8125d` |
| 6 | v2.0 registry: 1120 metrics, all finite, each with a source | PASS | 1120 |
| 7 | v2.0 cross-checks: 67/67 recomputed (stored max rel. diff reproduced, within tolerance) | PASS | 67/67 |
| 8 | >= 85 cross-phase checks (67 inherited + new M12/M13/M14), all passed | PASS | 206/206 (67 inherited + 139 new) |
| 9 | M13 verdict: 22/22 specification criteria, FP-2 FULL NONLINEAR VERIFIED | PASS | 22/22 |
| 10 | M13 Grand Scorecard: 66/73 PASS, 0 TENSION (5 CONDITIONAL, 2 FALSIFIED = inherited Regime A) | PASS | 5 CONDITIONAL, 2 FALSIFIED, 66 PASS |
| 11 | M13 code audit CLEAN (Part 5); Part-1 flag is a self-name hit only | PASS | 4 self-name hits |
| 12 | FP-2 limits recorded: eps_X >= 1 (heavy mediator required) and Lambda_3(t_B) suppressed | PASS | eps_X = 8.69; Lambda_3(t_B) ratio 0.411 |
| 13 | FP-2 1D fine-tuning narrower than FP-1 (recorded as a limitation) | PASS | mu0 0.124, h0 0.169 vs V0 0.312 |
| 14 | M14 symbolic layer: 22 SymPy identities zero; 40-digit worst residual < 1e-38 | PASS | 22/22; 5.94e-60 |
| 15 | M14 benchmarks: 1A and 1C pass; 1B non-reproduction of 0.263 / 0.96 recorded | PASS | 1A, 1C pass; 1B: 2 scorecard rows fail |
| 16 | M14 verdict 10/19: UNPOLARIZED SPIKE OBSTRUCTION / REDUCED BASIN | PASS | 10/19 |
| 17 | M14 spikes: 24 strong SP = 5 polarized + 19 unpolarized; 19/19 unpolarized apices ultralocal, 0 gradient-driven | PASS | 19/19 |
| 18 | M14 unpolarized GS basin reduced at c = 4 and 5 (all four shifts < 0) | PASS | -0.0116 to -0.0199 |
| 19 | M14 Bianchi IX (c = 5): 200/200 smoothed, 0 trapped | PASS | 200/200 |
| 20 | M14 port of FP-1 / FP-2 from M13 passes | PASS | fp1, fp2 |
| 21 | bounce thresholds ordered: crit,bounce(U1) <= onset(U1) <= crit,bounce(polarized) | PASS | 0.9611 <= 0.9632 <= 0.9813 |
| 22 | CMB-critical entry anisotropy Omega_sigma,entry < 1e-4 for FP-1 and FP-2 | PASS | 3.33e-05 / 1.84e-05 |
| 23 | GS is not CMB-safe: near-critical GS profiles violate $\lvert\beta\rvert$ < bound, deep-GS profile passes | PASS | GS 9.83e-13, NC_U1 9.92e-09 |
| 24 | Module 0: both FP-1 f_NL^equil values PASS (∣z∣ <= 2); engine difference recorded as [OPEN LIMIT] | PASS | z = 0.522 / 0.621 |
| 25 | Module 0: outer cyclic embedding of FP-2 recorded as [CONDITIONAL ASSUMPTION] (transferred rows) | PASS | 21 transferred rows |
| 26 | z-rule (∣z∣ <= 2 PASS, 2 < ∣z∣ <= 5 TENSION, ∣z∣ > 5 FALSIFIED) on every z row (v2.0 + M13) | PASS | 60 rows: 3 FALSIFIED, 56 PASS, 1 TENSION |
| 27 | every text cell of the registry tables has balanced parentheses (M11 verdict repaired) | PASS | 0 unbalanced |
| 28 | no raw Python repr (empty dict, tuple, quoted dict) in detail / criteria / ledger cells | PASS | 0 raw cells |
| 29 | registry v2.1: every numeric metric finite, every metric with a source, no `NaN` strings | PASS | 4337 metrics |
| 30 | cross-check table text: tolerance and max rel. diff printed with 2 significant figures, max rel. diff <= tolerance parsed row by row | PASS | 206 rows, 0 violations |
| 31 | `12_` (M13) and `13_` (M14) folders unmodified (git status clean) | PASS | git status clean |
| 32 | every hashed source exists and is listed in SHA256SUMS.txt (v2.1 sources, documentation, the 9 figures and the outputs) | PASS | 84 files |

**M12 convergence (DOP853 against Radau, 1x against 2x, 50-digit finite differences; 54 rows).**

| Item | a | b | rel. | Note |
|---|---|---|---|---|
| covariant -> ADM (40 digits, generic finite amplitudes): GR + cuscuton, FP terms | 1.378e-40 | 1.148e-41 | 1.378e-40 |  |
| edge sweeps: first serial pass (stopped) vs parallel budgeted rerun, common points with the same verdict | 83 | 83 | 0 | rel = max ∣d margin3∣ (bit-identical) |
| clock stops (robustness map + edges): pole of phi_c' free form vs constraint-exact form (folds confirmed / stops) | 86 | 86 | 0.0004328 | rel = $\max\lvert\delta\phi_c\rvert$; reruns bit-identical 86/86 |
| forward run: DOP853 vs Radau in ∣t - t_B∣ <= 25 (Phi; H) | 1.903e-10 | 1.041e-09 | 1.041e-09 | rtol 1e-13 |
| forward run: free vs constraint-exact (Phi; H) | 5.003e-10 | 1.139e-09 | 1.139e-09 |  |
| independent EL equations at 40 digits (t_B, both Hdot = 0) | 8.03e-41 |  | 8.03e-41 | < 1e-38 required |
| S2 scan max c_s^2: 8001x121 vs 16001x241 | 0.9996 | 0.9996 | 0 |  |
| S2 scan min G_S: 1x vs 2x | 3.155 | 3.155 | 0 |  |
| long double vs 50 digits, 1 - c_s^2 (400 points per grid) | 6.744e-12 | 7.948e-13 | 6.744e-12 |  |
| S2: covariant 50-digit FD (Richardson h, h/2) vs SymPy | 20.51 | 20.51 | 1.695e-20 | h = 1e-06, 192 nodes; single h 1.3e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) vs SymPy | 105.8 | 105.8 | 1.024e-16 | h = 1e-06, 192 nodes; single h 1.4e-08 |
| S4: covariant 50-digit FD (Richardson h, h/2) vs SymPy | 2.951e+04 | 2.951e+04 | 4.119e-16 | h = 1e-06, 192 nodes; single h 3.3e-08 |
| S2: covariant 50-digit FD (Richardson h, h/2) 2x nodes vs SymPy | 20.51 | 20.51 | 1.695e-20 | h = 1e-06, 384 nodes; single h 1.3e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) 2x nodes vs SymPy | 105.8 | 105.8 | 1.024e-16 | h = 1e-06, 384 nodes; single h 1.4e-08 |
| S4: covariant 50-digit FD (Richardson h, h/2) 2x nodes vs SymPy | 2.951e+04 | 2.951e+04 | 4.119e-16 | h = 1e-06, 384 nodes; single h 3.3e-08 |
| vertex-engine quadratic sector vs corrected generic G_S, F_S (12 random points, 30 digits) | 2.929e-29 |  | 2.929e-29 |  |
| 50-digit series centres (`centres`): truncation $\lvert c_K\rvert R^K$ at R = 0.05 (H, mu~2) | 4.477e-63 | 1.421e-61 | 1.421e-61 | K = 72, radius ~ 0.373 |
| 50-digit series centres (`centres_hp`): truncation $\lvert c_K\rvert R^K$ at R = 0.05 (H, mu~2) | 4.477e-63 | 1.421e-61 | 1.421e-61 | K = 72, radius ~ 0.373 |
| Ward identity (zeta = const) | 1.692e-09 |  | 1.692e-09 | FD in t (h = 1e-5) |
| E_B,max^(3): 1x vs 2x (t, E) grid | 6.286e+15 | 6.286e+15 | 0 |  |
| E_B,max^(4): 1x vs 2x (t, E) grid | 6.273e+15 | 6.273e+15 | 0 |  |
| f_NL (equil, kappa = 1, t_e = 20): DOP853 vs Radau | 499 | 499 | 1.668e-11 |  |
| f_NL (kappa = 1): 1x vs 2x quadrature | 499 | 499 | 2.394e-06 |  |
| f_NL (kappa = 1): mode rtol 1e-12 vs 1e-13 | 499 | 499 | 1.442e-10 |  |
| f_NL (equil, kappa = 0.003, t_e = 20): DOP853 vs Radau | -0.5897 | -0.5897 | 5.941e-12 |  |
| f_NL (kappa = 0.003): 1x vs 2x quadrature | -0.5897 | -0.5897 | 1.096e-10 |  |
| f_NL (kappa = 0.003): mode rtol 1e-12 vs 1e-13 | -0.5897 | -0.5897 | 3.871e-12 |  |
| matter Delta (m=2,k=1) DOP853 vs Radau |  |  | 5.669e-12 |  |
| matter Delta (m=8,k=1) DOP853 vs Radau |  |  | 1.178e-10 |  |
| matter Delta (m=2,k=0.01) DOP853 vs Radau |  |  | 1.056e-11 |  |
| matter Delta (m=8,k=0.01) DOP853 vs Radau |  |  | 5.465e-12 |  |
| matter Delta (m=2, k=1): source grid 40001 vs 80001 | -267.2 | -267.2 | 4.234e-12 |  |
| chi n_s (target 0.9743): DOP853 vs Radau | 0.9743 | 0.9743 | 8.95e-12 |  |
| chi n_s (target 0.9649): DOP853 vs Radau | 0.9649 | 0.9649 | 8.487e-11 |  |
| zeta transfer T (k = 0.001): DOP853 vs Radau | 0.9994 | 0.9994 | 1.11e-15 | Wronskian 4.4e-16 |
| zeta transfer T (k = 0.01): DOP853 vs Radau | 0.9439 | 0.9439 | 4.563e-14 | Wronskian 1.1e-14 |
| zeta transfer T (k = 0.1): DOP853 vs Radau | -2.046 | -2.046 | 1.308e-13 | Wronskian 7.2e-14 |
| I3 = int k^3 n dk: 60 vs 120 k-points | 0.2873 | 0.2873 | 3.438e-12 |  |
| tensor n_k (k = 0.01): DOP853 vs Radau | 1.531 | 1.531 | 5.987e-10 |  |
| tensor n_k (k = 0.3): DOP853 vs Radau | 0.1219 | 0.1219 | 6.5e-12 |  |
| tensor n_k (k = 1): DOP853 vs Radau | 0.04692 | 0.04692 | 1.191e-11 |  |
| tensor n_k (k = 3): DOP853 vs Radau | 0.003009 | 0.003009 | 2.677e-13 |  |
| cycles E_B=1e+14: dN_cyc DOP853 vs Radau (3 cycles) | 61.65 | 61.65 | 2.535e-12 |  |
| cycles E_B=1e+14: dN_cyc rtol 1e-13 (20 cycles) vs rtol 1e-12 (3 cycles) | 61.65 | 61.65 | 1.798e-11 | outer constraint at rtol 1e-12: 6.9e-12 |
| cycles E_B=1e+14: outer Hamiltonian constraint max | 6.589e-12 |  | 6.589e-12 | < 1e-11 required |
| cycles E_B=1e+15: dN_cyc DOP853 vs Radau (3 cycles) | 63.18 | 63.18 | 5.234e-12 |  |
| cycles E_B=1e+15: dN_cyc rtol 1e-13 (20 cycles) vs rtol 1e-12 (3 cycles) | 63.18 | 63.18 | 2.374e-11 | outer constraint at rtol 1e-12: 6.5e-12 |
| cycles E_B=1e+15: outer Hamiltonian constraint max | 5.179e-12 |  | 5.179e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Delta ln a DOP853 vs Radau (cycles 1, 10, 20 + stress) |  |  | 3.701e-13 |  |
| plug-in E_B=1e+14: Friedmann constraint (constraint-exact) | 1.573e-15 | 1.652e-15 | 1.652e-15 | < 1e-11 required |
| plug-in E_B=1e+14: free 4-equation integration, Friedmann drift (rel. to 3H^2 / to the bounce energy) | 6.845e-08 | 1.605e-11 | 1.605e-11 | Delta ln a free vs exact 7.5e-09 |
| plug-in E_B=1e+15: Delta ln a DOP853 vs Radau (cycles 1, 10, 20 + stress) |  |  | 3.455e-13 |  |
| plug-in E_B=1e+15: Friedmann constraint (constraint-exact) | 1.46e-15 | 1.761e-15 | 1.761e-15 | < 1e-11 required |
| plug-in E_B=1e+15: free 4-equation integration, Friedmann drift (rel. to 3H^2 / to the bounce energy) | 6.845e-08 | 1.605e-11 | 1.605e-11 | Delta ln a free vs exact 7.5e-09 |

**M13 convergence (33 rows).**

| Item | a | b | rel. | Note |
|---|---|---|---|---|
| 50-digit covariant FD rel. error S2: 192 vs 384 GL nodes | 5.535e-23 | 5.535e-23 | 0 | Richardson (h, h/2); both << 1e-12 |
| S2: single h vs Richardson (384 nodes) | 1.577e-16 | 5.535e-23 | 1 |  |
| 50-digit covariant FD rel. error S3: 192 vs 384 GL nodes | 9.001e-17 | 9.001e-17 | 0 | Richardson (h, h/2); both << 1e-12 |
| S3: single h vs Richardson (384 nodes) | 4.515e-11 | 9.001e-17 | 1 |  |
| 50-digit covariant FD rel. error S4: 192 vs 384 GL nodes | 1.075e-16 | 1.075e-16 | 0 | Richardson (h, h/2); both << 1e-12 |
| S4: single h vs Richardson (384 nodes) | 7.696e-11 | 1.075e-16 | 1 |  |
| covariant $\leftrightarrow$ ADM pointwise identity (40 digits) | 3.105e-52 | 0 | 1 |  |
| jets vs SymPy series (35 digits) | 5.725e-36 | 0 | 1 |  |
| background DOP853 vs Radau: max $\lvert\delta H\rvert$ | 5.426e-09 | 0 | 1 |  |
| minisuperspace EL residual (40 digits, 52 checks) | 3.251e-45 | 0 | 1 |  |
| min G_S: 8001x121 vs 16001x241 | 2.192 | 2.192 | 0 |  |
| min F_S: 8001x121 vs 16001x241 | 0.1177 | 0.1177 | 0 |  |
| max c_s^2: 8001x121 vs 16001x241 | 0.9799 | 0.9799 | 3.665e-08 |  |
| 50-digit min 1 - c_s^2: top-20 vs top-400 | 0.02012 | 0.02012 | 0 |  |
| basin pass: 801x41 vs 16001x241 | 60 | 60 | 0 |  |
| FP-2 principal parts: 96 vs 48 nodes (absolute) | 3.885e-60 | 2.661e-33 | 1 |  |
| FP-2 E_B,max^(3): 1x vs 2x strong-coupling grid | 1.764e+15 | 1.764e+15 | 0.000279 |  |
| FP-2 E_B,max^(4): 1x vs 2x strong-coupling grid | 3.276e+15 | 3.275e+15 | 0.00034 |  |
| FP-2 tensor I3: 60 vs 120 k | 0.008882 | 0.008882 | 5.629e-06 |  |
| FP-2 plug-in: clock vs 2x2-Newton integrator, max $\lvert\delta H\rvert$ | 9.613e-10 | 0 | 1 |  |
| FP-1 principal parts: 96 vs 48 nodes (absolute) | 4.531e-46 | 3.983e-21 | 1 |  |
| FP-1 E_B,max^(3): 1x vs 2x strong-coupling grid | 1.417e+15 | 1.417e+15 | 1.303e-05 |  |
| FP-1 E_B,max^(4): 1x vs 2x strong-coupling grid | 2.727e+15 | 2.727e+15 | 0.0001168 |  |
| FP-1 tensor I3: 60 vs 120 k | 0.2873 | 0.2873 | 2.526e-06 |  |
| FP-1 plug-in: clock vs 2x2-Newton integrator, max $\lvert\delta H\rvert$ | 1.789e-08 | 0 | 1 |  |
| f_NL^equil FP-2 kappa = 1, t_e = 20: DOP853 vs Radau | -171.4 | -171.4 | 8.288e-09 |  |
| f_NL^equil FP-2 kappa = 1, t_e = 20: 1x vs 2x source grid | -171.4 | -171.4 | 2.814e-08 |  |
| f_NL^equil FP-2 kappa = 1, t_e = 20: 40 vs 60 damping e-folds | -171.4 | -171.4 | 3.442e-07 |  |
| f_NL^equil FP-2 kappa = 0.003, t_e = 20: 40 vs 60 damping e-folds | 8.358 | 8.358 | 7.36e-06 |  |
| FP-2.equil.k1, t_e = 20: eps = 0.1 vs eps -> 0 | -171.4 | -172 | 0.003965 | eps-extrapolation uncertainty 2.1e-01 |
| FP-2.equil.k0.003, t_e = 20: eps = 0.1 vs eps -> 0 | 8.358 | 1.836 | 0.7804 | eps-extrapolation uncertainty 4.0e-01 |
| FP-1.equil.k1, t_e = 20: eps = 0.1 vs eps -> 0 | -467.5 | -458.8 | 0.01861 | eps-extrapolation uncertainty 5.3e-01 |
| FP-1.equil.k0.003, t_e = 20: eps = 0.1 vs eps -> 0 | 20.66 | 9.536 | 0.5385 | eps-extrapolation uncertainty 5.3e-02 |

**M14 convergence orders (four resolutions; floors are round-off and time-step limits).**

| Case | Constraint norm | $N=256$; 512; 1024; 2048 | Order | Floor | Converges |
|---|---|---|---|---|---|
| A | $\max_t\lVert\mathcal H\rVert_2$ | 3.61e-08; 2.35e-09; 1.93e-10; 1.82e-10 | +3.94 | 3.4e-10 (reached) | yes |
| A | $\max_t\lVert\mathcal M\rVert_2$ | 1.66e-05; 1.38e-06; 9.57e-08; 6.15e-09 | +3.96 | 1.0e-10 | yes |
| A | $\max_t\lVert\mathcal H\rVert_\infty$ | 3.00e-07; 2.27e-08; 1.29e-09; 2.54e-10 | +4.13 | 3.4e-10 (reached) | yes |
| A | $\max_t\lVert\mathcal M\rVert_\infty$ | 1.41e-04; 1.30e-05; 1.04e-06; 6.85e-08 | +3.92 | 1.0e-10 | yes |
| B | $\max_t\lVert\mathcal H\rVert_2$ | 1.27e-04; 9.48e-05; 8.53e-05; 6.60e-05 | +0.37 | 1.0e-10 | no |
| B | $\max_t\lVert\mathcal M\rVert_2$ | 7.28e-03; 6.13e-03; 4.14e-03; 3.28e-03 | +0.34 | 6.0e-10 | no |
| B | $\max_t\lVert\mathcal H\rVert_\infty$ | 1.96e-03; 2.14e-03; 2.69e-03; 2.99e-03 | -0.15 | 7.9e-10 | no |
| B | $\max_t\lVert\mathcal M\rVert_\infty$ | 9.40e-02; 1.38e-01; 9.90e-02; 1.48e-01 | -0.58 | 2.7e-08 | no |

**Reproducibility.** The paper is regenerated from the stored results by `python reproduce_v2_1.py --from-cache`: checksums, the provenance audit, the M12 and M13 reconciliation, the nine figures (with an overlap audit of every newly drawn canvas), the regression of the build engine against v2.0, the paper build with its lint gates, two pdflatex passes and the placement checks of every figure, then a second provenance pass that seals the checksums of the regenerated files; every regenerated file, the PDF included, is compared byte for byte with the committed one (the PDF carries a fixed creation date). The numbers come from `v2_1_master_metrics.json`; SHA-256 sums of all sources are in `SHA256SUMS.txt`, and the source of every value is listed in `PROVENANCE_MANIFEST.md`. The mission scripts of M13 and M14 in `12_phase4b_fp2_audit/` and `13_phase4b_oh8_unpolarized_bkl/` regenerate the result files (hours of compute) and are not rerun by the reproduction chain.

## References

- [1] Planck Collaboration (N. Aghanim et al.), Planck 2018 results. VI. Cosmological parameters, Astron. Astrophys. 641, A6 (2020), arXiv:1807.06209.
- [2] Planck Collaboration (Y. Akrami et al.), Planck 2018 results. IX. Constraints on primordial non-Gaussianity, Astron. Astrophys. 641, A9 (2020), arXiv:1905.05697.
- [3] T. Louis et al. (Atacama Cosmology Telescope), The Atacama Cosmology Telescope: DR6 power spectra, likelihoods and LCDM parameters, arXiv:2503.14452 (2025).
- [4] E. Calabrese et al. (Atacama Cosmology Telescope), The Atacama Cosmology Telescope: DR6 constraints on extended cosmological models, arXiv:2503.14454 (2025).
- [5] BICEP/Keck Collaboration (P. A. R. Ade et al.), Improved constraints on primordial gravitational waves using Planck, WMAP and BICEP/Keck observations through the 2018 observing season, Phys. Rev. Lett. 127, 151301 (2021), arXiv:2110.00483.
- [6] M. Tristram et al., Improved limits on the tensor-to-scalar ratio using BICEP and Planck data, Phys. Rev. D 105, 083524 (2022).
- [7] P. Touboul et al. (MICROSCOPE Collaboration), MICROSCOPE mission: final results of the test of the equivalence principle, Phys. Rev. Lett. 129, 121102 (2022), arXiv:2209.15487.
- [8] B. Bertotti, L. Iess and P. Tortora, A test of general relativity using radio links with the Cassini spacecraft, Nature 425, 374 (2003).
- [9] B. P. Abbott et al. (LIGO Scientific and Virgo Collaborations), GW170817: observation of gravitational waves from a binary neutron star inspiral, Phys. Rev. Lett. 119, 161101 (2017).
- [10] B. P. Abbott et al., Gravitational waves and gamma-rays from a binary neutron star merger: GW170817 and GRB 170817A, Astrophys. J. 848, L13 (2017).
- [11] G. Agazie et al. (NANOGrav Collaboration), The NANOGrav 15 yr data set: evidence for a gravitational-wave background, Astrophys. J. Lett. 951, L8 (2023).
- [12] A. Afzal et al. (NANOGrav Collaboration), The NANOGrav 15 yr data set: search for signals from new physics, Astrophys. J. Lett. 951, L11 (2023).
- [13] E. H. Lieb and D. W. Robinson, The finite group velocity of quantum spin systems, Commun. Math. Phys. 28, 251 (1972).
- [14] V. A. Kostelecky, C. D. Lane and A. G. M. Pickering, One-loop renormalization of Lorentz-violating electrodynamics, Phys. Rev. D 65, 056006 (2002).
- [15] J. Collins, A. Perez, D. Sudarsky, L. Urrutia and H. Vucetich, Lorentz invariance and quantum gravity: an additional fine-tuning problem?, Phys. Rev. Lett. 93, 191301 (2004).
- [16] S. Weinberg and E. Witten, Limits on massless particles, Phys. Lett. B 96, 59 (1980).
- [17] S. Deser, Self-interaction and gauge invariance, Gen. Rel. Grav. 1, 9 (1970).
- [18] M. Fierz and W. Pauli, On relativistic wave equations for particles of arbitrary spin in an electromagnetic field, Proc. R. Soc. Lond. A 173, 211 (1939).
- [19] T. W. B. Kibble, Topology of cosmic domains and strings, J. Phys. A 9, 1387 (1976).
- [20] W. H. Zurek, Cosmological experiments in superfluid helium?, Nature 317, 505 (1985).
- [21] K. Kajantie, M. Laine, K. Rummukainen and M. Shaposhnikov, Is there a hot electroweak phase transition at $m_H\gtrsim m_W$?, Phys. Rev. Lett. 77, 2887 (1996).
- [22] M. D'Onofrio and K. Rummukainen, Standard model cross-over on the lattice, Phys. Rev. D 93, 025003 (2016).
- [23] R. H. Gowdy, Gravitational waves in closed universes, Phys. Rev. Lett. 27, 826 (1971).
- [24] V. A. Belinskii, I. M. Khalatnikov and E. M. Lifshitz, Oscillatory approach to a singular point in the relativistic cosmology, Adv. Phys. 19, 525 (1970).
- [25] A. Ashtekar and P. Singh, Loop quantum cosmology: a status report, Class. Quantum Grav. 28, 213001 (2011).
- [26] J. Khoury, B. A. Ovrut, P. J. Steinhardt and N. Turok, The ekpyrotic universe: colliding branes and the origin of the hot big bang, Phys. Rev. D 64, 123522 (2001).
- [27] P. J. Steinhardt and N. Turok, A cyclic model of the universe, Science 296, 1436 (2002).
- [28] A. Borde, A. H. Guth and A. Vilenkin, Inflationary spacetimes are not past-complete, Phys. Rev. Lett. 90, 151301 (2003).
- [29] R. C. Tolman, Relativity, Thermodynamics and Cosmology (Clarendon Press, Oxford, 1934).
- [30] D. Langlois and K. Noui, Degenerate higher derivative theories beyond Horndeski: evading the Ostrogradski instability, J. Cosmol. Astropart. Phys. 02, 034 (2016).
- [31] P. Creminelli, M. Lewandowski, G. Tambalo and F. Vernizzi, Gravitational wave decay into dark energy, J. Cosmol. Astropart. Phys. 12, 025 (2018).
- [32] N. Afshordi, D. J. H. Chung and G. Geshnizjani, Cuscuton: a causal field theory with an infinite speed of sound, Phys. Rev. D 75, 083513 (2007).
- [33] N. Iyonaga, K. Takahashi and T. Kobayashi, Extended cuscuton: formulation, J. Cosmol. Astropart. Phys. 12, 002 (2018).
- [34] A. Adams, N. Arkani-Hamed, S. Dubovsky, A. Nicolis and R. Rattazzi, Causality, analyticity and an IR obstruction to UV completion, J. High Energy Phys. 10, 014 (2006).
- [35] E. Silverstein and D. Tong, Scalar speed limits and cosmology: acceleration from D-cceleration, Phys. Rev. D 70, 103505 (2004).
- [36] M. Alishahiha, E. Silverstein and D. Tong, DBI in the sky, Phys. Rev. D 70, 123505 (2004).
- [37] B. K. Berger and V. Moncrief, Numerical investigation of cosmological singularities, Phys. Rev. D 48, 4676 (1993), arXiv:gr-qc/9307032.
- [38] D. Garfinkle, Numerical simulations of generic singularities, Phys. Rev. Lett. 93, 161101 (2004), arXiv:gr-qc/0312117.
- [39] W. C. Lim, New explicit spike solutions — non-local component of the generalized Mixmaster attractor, Class. Quantum Grav. 25, 045014 (2008), arXiv:0710.0628.
- [40] J. K. Erickson, D. H. Wesley, P. J. Steinhardt and N. Turok, Kasner and mixmaster behavior in universes with equation of state $w\gtrsim1$, Phys. Rev. D 69, 063514 (2004), arXiv:hep-th/0312009.
- [41] D. Garfinkle, W. C. Lim, F. Pretorius and P. J. Steinhardt, Evolution to a smooth universe in an ekpyrotic contracting phase with $w>1$, Phys. Rev. D 78, 083537 (2008), arXiv:0808.0542.
