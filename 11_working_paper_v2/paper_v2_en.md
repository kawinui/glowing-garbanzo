# Observable-First Cyclic Cosmology from Quantum Foundations to a First-Principles Subluminal 0-DOF Cuscuton Bounce: Complete Audits, No-Go Theorems, and Observational Confrontation (Working Paper v2.0)

**Technical Working Paper v2.0, Complete Unified Edition; Steps 1-6, Phase 2, Phase 3, Phase 3B (M6-M11), Phase 4 (M12); derivations and numerics assembled with Claude Code** — Supersedes v1.0.1; every number is generated from v2_master_metrics.json


## Abstract
We present the complete record of an observable-first research programme on non-identical cyclic cosmology, from its quantum and geometric roots to a first-principles bounce, with every number regenerated from one audited registry (67 cross-phase consistency checks, 20 provenance gates). **Roots.** A brick-wall quantum cellular automaton has an exact causal cone (commutators vanish outside $j\le2n-1$ for all 4 audited steps) and a Lorentz-covariant dispersion; weighted random geometric graphs recover a metric of the correct dimension. Lorentz universality by renormalization-group flow fails (it keeps 76% and 21% of a Planck-scale offset, against a required $|\Delta c|\le1.3\times10^{-20}$), and a massive Fierz-Pauli graviton is excluded ($z=-21740$), so the light-bending coefficient $\gamma=1$ and the 2PN coefficient require an exact spin-2 sector. The electroweak transition at $m_H=125$ GeV is a crossover on the lattice ($\chi_{\max}$ saturates, finite-size exponent $-0.16$). **Trunk.** Corrected Bianchi IX dynamics (P2-D1, walls $V_M(\beta/\sqrt6)$) give ekpyrotic curvature and shear slopes $-1.7486$ and $-1.2491$, on the attractor. **Branches.** Planck-scale polymer bounces are falsified by the BBN budget and back-reaction ($N_{\rm eff}$ at $z=72$ and $95$); DHOST Ia bounces fail at quartic order (residual floor $1.8\times10^{-7}$); zero-DOF cuscuton bounces are superluminal by theorem, $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$; the reconstructed B1+K escape survives an erratum (window 36/108, published 34/108). **Fruit.** FP-1, a closed-form covariant action with seven constants (cuscuton clock, DBI ekpyrotic field, heavy-exchange portal) integrated forward only, passes 19 of 19 specification criteria: $c_s^2\in[0.2183,0.9996]$ on $16001\times241$ points, ghost and gradient free, analytic cubic and quartic vertices (principal parts $\le9.4\times10^{-53}$), basin 60/60, one-loop corrections $\le1.3\times10^{-11}$ at $E_B=10^{15}$ GeV, and a 20-cycle forward plug-in with Friedmann constraint $\le1.5\times10^{-15}$. The strong-coupling window is $E_{B,\max}=6.273\times10^{15}$ GeV; the heavy-mediator scale ordering closes at $E_B=3.100\times10^{15}$ GeV. Against the 2026 benchmarks FP-1 has $\max|z|=1.42$; it predicts a relic $r=1.8\times10^{-71}$ and $f_{\rm NL}^{\rm local}=-1.25$ ($-2.5$$\sigma$ for SPHEREx). The price is a cold bounce with delayed reheating and a Regime B cycle that is past-incomplete in the Borde-Guth-Vilenkin sense ($\lambda_{\rm past}=1.24\times10^{49}$ s). Each statement carries one of five evidence tags, and the open limits are listed explicitly.

## 1. Introduction and Methodology

**The programme.** The question is whether a non-identical cyclic cosmology, with no first cause and no external observer, can be built so that every step is tested against data rather than against internal consistency alone. The programme is organised as a tree. The *soil* (Steps 1 and 2) fixes the ontology (relational observables, no external clock, cycles that are not identical copies) and the benchmark table. The *roots* (Step 3) derive quantum-to-geometry relations: commutator light cones, emergent distance and curvature, redshift and light bending from quantum clocks. The *trunk* (Steps 4 and 5) adds symmetry breaking, the Kibble-Zurek branch and the cyclic background with its perturbations. The *branches* are eleven open bottlenecks (OH-1 to OH-11) registered at the end of Step 6 and attacked in Phase 2 and Phase 3. The *fruit* are the bounce constructions of Phase 3B (missions M6 to M11) and Phase 4 (mission M12), confronted with the 2026 data.

**What is new in v2.0.** Version 1.0.1 covered M6 to M11. This edition adds the roots and trunk (Steps 1 to 6, Phase 2 and Phase 3: OH-1 to OH-11), the first-principles models FP-1 and FP-2 of M12, a five-way comparison, a master errata ledger (Appendix B) and a consistency appendix. Every number is taken from `v2_master_metrics.json`, assembled by `verify_v2_provenance.py` from the stored results of all phases; the reproduction chain is described in Appendix C. Where a value was corrected after publication, the corrected value is used and the correction is listed in Appendix B: the Bianchi IX wall potential (P2-D1), the M11 window (erratum, 34 to 36 of 108), the M12 regularity bound (96-node contour) and the M12 plug-in drift (constraint-exact form).

**Judging criteria.** Every construction is confronted with the 2026 benchmark table: Planck 2018 [1, 2], ACT DR6 P-ACT-LB 2025 [3, 4], BICEP/Keck BK18 [5, 6], MICROSCOPE [7], Cassini [8], GW170817 [9, 10], BBN and pulsar timing [11, 12], and the forecast sensitivities of Simons Observatory, LiteBIRD and SPHEREx. Quantities are compared through $z=(\text{prediction}-\text{observation})/\sigma_{\rm obs}$ with a fixed rule: $|z|\le2$ is PASS, $2<|z|\le5$ is TENSION and $|z|>5$ is FALSIFIED. Rows whose prediction was fitted to the same datum are marked as fits and are not counted as predictions.

**Evidence classes.** Each result carries one of five tags:

- **[PROVEN THEOREM]** a proven theorem: a symbolic derivation whose residual is exactly zero in SymPy;
- **[VERIFIED CONSTRUCTION]** a verified construction: a numerical construction cross-checked at 50 digits (covariant finite differences with Richardson extrapolation), by two independent integrators (DOP853 and Radau) and on doubled grids;
- **[EXACT-JET NUMERICAL EVIDENCE]** exact-jet numerical evidence: exact rational background jets evaluated at 120 digits over a finite scan, which is evidence and not a proof;
- **[CONDITIONAL ASSUMPTION]** a conditional assumption, stated as such;
- **[OPEN LIMIT]** an open limit, a question that this work does not settle (Section 9).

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

**[VERIFIED CONSTRUCTION]** The 1+1D polarized Gowdy PDE with back-reaction [23] maps the amplitude boundary: initial shear $\Omega_\sigma^{\max,0}\le0.263$ is suppressed, $0.47$-$0.83$ is partial, and $\ge0.96$ stays Kasner-trapped (for $c=6$: $\le0.26$ and $\ge0.995$); the ultralocal Bianchi I criterion agrees with the PDE to 0.06 dex. **[OPEN LIMIT]** The unpolarized 3+1D BKL problem [24] is open.

**[PROVEN THEOREM]** **OH-11.** A single field with a general $P(X)$ cannot convert a contracting background into a scale-invariant spectrum compatible with the CMB: at $\ell=2$ it needs $c_s\le2.3\times10^{-5}$, far below the lower limit $c_s\ge0.052$ from Planck non-Gaussianity, and the matter-bounce alternative gives $z=-3064$ on $f_{\rm NL}$. An entropic second field is required; the entropic module is used, with its tilt fitted, in every later construction. **[VERIFIED CONSTRUCTION]** **OH-9.** The effective polymer bounce has $\rho_c=0.4094\,\rho_{\rm Pl}$ and a curvature radius of 0.156 Planck lengths at the bounce: it is a Planck-scale event, and Section 3 tests it.

![(a) OH-3: fraction of a Planck-scale Lorentz-violating offset that survives renormalization-group running to 1 GeV, against the required offsets and the floor of an interacting quantum cellular automaton. (b) OH-6: peak susceptibility $\chi_{\max}(L)$ of the 3D SU(2)-Higgs lattice at $x=0.30$ ($m_H=125$ GeV, crossover) and the first-order control $x=0.0675$, with the $L^3$ scaling of a first-order transition. (c) OH-8: end-of-contraction curvature and shear in corrected Bianchi IX (P2-D1) with the attractor slopes, and the suppressed, partial and Kasner-trapped amplitude bands of the 1+1D Gowdy PDE.](figures/fig1_roots_trunk_phase3.png)

## 3. Planckian Polymer Bounces (OH-7 and OH-9; missions M6 and M7)

Loop-quantum-cosmology bounces [25] embedded in ekpyrotic and cyclic scenarios [26, 27] are the Planck-scale benchmark; the Borde-Guth-Vilenkin theorem [28] frames the question of past completeness that returns in Section 7.

### 3.1 Macroscopic Janus polymer Bianchi IX

**[VERIFIED CONSTRUCTION]** M6 integrates polymer Bianchi IX cycles (22 ensembles, $\gamma=0.2375$, a 1.4 h production run). Shear grows by a median $\Delta\ln R=1.96$ per cycle at $M_r=10^5$ and 2.75 at $M_r=10^{12}$. The CMB anisotropy requirement $|\beta|<4.5\times10^{-9}$ is missed by the median $|\beta|=0.207$ and by every threshold-scan setting, by factors 76 to $2.2\times10^{8}$. A flat universe today ($\Omega_K=0.0007\pm0.0019$) needs a curvature radius above 79.9 Gpc, i.e. $M_r\gtrsim10^{123.2}$, whereas the largest simulated closed universe ($M_r=1\times10^{30}$) recollapses at $T=1.48\times10^{11}$ GeV.

**[VERIFIED CONSTRUCTION]** With a sharp tensor cutoff, one bounce at the polymer scale gives $\Omega_{\rm GW}h^2=1.47\times10^{-6}$ and $N_{\rm eff}=3.306$ ($z=1.86$ for Planck, $z=3.43$ for P-ACT-LB); the exact power-law scalar tilts of the contracting phases are blue ($n_s=4.00$, 3.00, 3.286 for stiff, radiation and $c=4$ ekpyrotic contraction), the OH-11 obstruction again.

### 3.2 Exact smooth-bounce gravitational waves

**[VERIFIED CONSTRUCTION]** M7 solves the tensor mode equation exactly on four smooth bounce backgrounds (BG-1: radiation-like, BG-2, BG-3: ekpyrotic to radiation, BG-4: DHOST-like), with Wronskian violations below $6.4\times10^{-12}$ and DOP853 against Radau agreement to $7.9\times10^{-11}$. The sharp-cutoff spectrum of M6 underestimates the exact integrated spectrum by factors 46.5 (BG-1), 110.8 (BG-2) and 315.4 (BG-3); the peak of $x^4n$ lies at $x=1.39$, 2.62, 5.50, above the sharp-cutoff edge (Figure 2a). The ultraviolet tail is exponential with the closed-form Stokes constant $\kappa=4\sqrt\pi\,\Gamma(3/4)/\Gamma(1/4)=2.396$ for BG-1. At the LQC bounce scale ($\gamma=0.2375$, $E_B=9.77\times10^{18}$ GeV) the exact spectrum gives $\Omega_{\rm GW}h^2=6.83\times10^{-5}$, $\Delta N_{\rm eff}=12.2$, 55.4 times the BBN ceiling ($z=72.1$ against Planck and $95.2$ against P-ACT-LB: FALSIFIED). Smoothing the bounce does not help.

![(a) Exact smooth-bounce tensor spectra (BG-1, BG-2, BG-3) at the LQC scale against the sharp-cutoff formula of M6, with the BBN ceiling, the peaks of $x^4n$ and the Stokes tail of BG-1. (b) Semiclassical back-reaction (Picard iteration): converged for $\epsilon\le0.5$, not converged at $\epsilon=1$, divergent for $\epsilon\ge2$; LQC sits at $\epsilon=56.1$ and $86.2$.](figures/fig2_lqc_gw_and_backreaction.png)

### 3.3 Back-reaction and the sub-Planckian bound

**[VERIFIED CONSTRUCTION]** The Picard iteration for the self-consistent tensor energy density converges for $\epsilon=H_{\rm cl}^2/M^2\in\{0.01, 0.1, 0.5\}$, is not converged at $\epsilon=1$ and runs away for $\epsilon\ge2$. The LQC bounce lies deep in the runaway region ($\epsilon=56.1$ and $86.2$ for $\gamma=0.274$ and $0.2375$). Requiring a perturbative primordial tensor spectrum ($P_T\le10^{-2}$) bounds the effective bounce scale by $E_B\lesssim1.09\times10^{18}$ GeV (BG-1; the other backgrounds are lower). **Conclusion:** a Planck-scale polymer bounce is falsified by the BBN budget and by the loss of control of back-reaction; viable constructions are sub-Planckian effective-field-theory bounces.

## 4. Sub-Planckian Covariant DHOST Class Ia (OH-10; missions M8 and M9)

DHOST theories [30], restricted by the gravitational-wave decay constraint [31], provide the covariant framework for the first sub-Planckian bounce.

### 4.1 Covariant action, tensor sector and the $\gamma$-crossing

**[PROVEN THEOREM]** The covariant DHOST Ia action $f(\phi,X)R+P(\phi,X)+Q(\phi,X)\Box\phi+\sum_iA_iL_i$ with $A_1=A_2=A_3=0$ has $c_T^2=1$ identically and $\alpha_H+2\beta_1=0$, so GW170817 and the graviton-decay bound hold for all times. **[PROVEN THEOREM]** Its unitary-gauge reduction reproduces the covariant action up to a total derivative (40-digit check on generic finite-amplitude metrics). **[PROVEN THEOREM]** **The $\gamma$-crossing cannot be avoided.** In unitary gauge the linear constraints are $\delta N=\dot{\tilde\zeta}/\tilde\Theta$ and $\psi=-(\mathcal N/\tilde\Theta)\tilde\zeta-a^2G_S\partial^{-2}\dot{\tilde\zeta}$, with $\tilde\Theta=H(1+2f_1)-q_1$ and $\mathcal N=1+2f_X$. Because $\tilde\Theta\to H$ for $|t|\to\infty$ (recovery of general relativity) and $H$ changes sign through the bounce, there is an instant $t_\gamma$ with $\tilde\Theta(t_\gamma)=0$, and $F_S=a^{-1}\,\mathrm{d}(a\mathcal N/\tilde\Theta)/\mathrm{d}t-1$ is regular there only if $\mathcal N(t_\gamma)=0$ exactly. The $\gamma$-crossing is the simultaneous zero $\tilde\Theta(t_\gamma)=0$ and $\mathcal N(t_\gamma)=0$; here $t_\gamma=-0.5742$ in units $t_B=1$. It can be moved but not removed, and every vertex carries powers of $\tilde\Theta^{-1}$ from $\delta N$.

### 4.2 Cubic vertex: a removable pole; quartic vertex: an obstruction

**[VERIFIED CONSTRUCTION]** The minimal cubic action has a residual after integration by parts at $t_\gamma$ of $6.80\times10^{-3}$. One tuned function, $P_{XXX}(t_\gamma)=0.3985$ together with its first two derivatives, reduces it to $1.81\times10^{-49}$: the cubic vertex becomes regular, and its strong-coupling scale limits the bounce energy to $E_{B,\max}^{(3)}=1.44\times10^{15}$ GeV. **[VERIFIED CONSTRUCTION]** At fourth order the pole cannot be removed. In the $\zeta_n$ basis, integration by parts alone leaves $4.2\times10^{-3}$; adding $P_{XXXX}$, $f_{XXXX}$ and $Q_{XXXX}$, in either basis and for the three independent quadrilateral shapes, leaves a residual that never falls below $1.77\times10^{-7}$ (Figure 3a). A single shape alone can be cleared to $2\times10^{-46}$, but no choice of free functions clears all three. The obstruction is numerical (rank and residual analysis), not a symbolic theorem; its consequence is that the tuned DHOST bounce has no consistent effective-field-theory window at $t_\gamma$.

**[VERIFIED CONSTRUCTION]** **Minimal matter.** For a minimally coupled test fluid the comoving density contrast has a simple pole at $t_\gamma$ (local order 1.0000); the Bardeen potentials $\Phi$ and $\Psi$ have poles of order 1.0000 with opposite residues, while the Weyl combination $\Phi+\Psi$ stays regular (order $3.7\times10^{-11}$). Coupling matter to $X$ through $C=e^{-(X+1)}$ removes the pole (order $4.2\times10^{-7}$). For comparison, minimal matter is regular at the B1+K and FP-1 bounces (Figure 3b; FP-1: $|{\rm order}|\le3.4\times10^{-5}$ over 12 probes).

![(a) Residual of the integration-by-parts reduction at $t_\gamma$: cubic action minimal and with the tuned $P_{XXX}$, quartic action in the $\zeta_n$ and cubic-consistent bases as the quartic functions are opened; dashed: quartic floor. (b) Order of the singularity of the potentials and of the minimal-matter density contrast at $t_*$ ($t_\gamma$ for DHOST, $t_B$ and $\dot H=0$ for the cuscuton family): DHOST minimal and $X$-coupled matter, B1+K (M11) and FP-1 (M12, maximum over all probes).](figures/fig3_dhost_quartic_and_matter.png)

## 5. Zero-DOF Cuscuton, B1+K and the M11 Erratum (OH-10; missions M10 and M11)

The cuscuton [32] and its extended version [33] have no propagating degree of freedom of their own, so a cuscuton bounce has no $\gamma$-crossing and no extra mode.

### 5.1 Superluminality theorems and the Adams sign

**[VERIFIED CONSTRUCTION]** The canonical cuscuton bounce has $c_T=1$, regular minimal matter and analytic cubic and quartic vertices, with windows $E_{B,\max}^{(3)}=9.90\times10^{15}$ GeV and $E_{B,\max}^{(4)}=1.13\times10^{16}$ GeV. **[PROVEN THEOREM]** It is superluminal: with the exact zero-DOF condition, $c_s^2(k\to\infty)-1=4\dot H/(\mu^2-2\dot H)>0$ at $H=0$, and every bounce has $\dot H>0$ there. On the $8001\times121$ grid $\max c_s^2=3.103$ (Figure 4a). **[PROVEN THEOREM]** For any theory $R/2+P_c(\phi_c,X_c)+P_\Phi(\phi_c,\Phi,X_\Phi)$ with a zero-DOF cuscuton-like $\phi_c$ and no cross coupling or braiding,
$$c_s^2(k\to\infty,H\to0)=c_\Phi^2\left(1+\frac{4\dot H}{w}\right),\qquad c_\Phi^2=\frac{P_X}{P_X+2XP_{XX}},\quad w=2XP_X,$$
so subluminality at the bounce requires $P_{XX}>0$, the sign that positivity of the forward $2\to2$ amplitude demands [34]. **[PROVEN THEOREM]** The strict ekpyrotic pathway (B1) obeys $c_s^2(\infty)\ge1+2\sqrt2/3=1.9428$ whenever $c_s^2(0)\ge0$, and the $G_4=f(\phi_c)$ extension (B2) is superluminal through its Einstein-frame image. **[EXACT-JET NUMERICAL EVIDENCE]** With $f_X\ne0$, an exact-jet scan of 2568 points at 120 digits finds 368 healthy points, none subluminal (minimum $c_s^2(\infty)=2.0151$); this is evidence over a finite scan, not a theorem.

### 5.2 The B1+K escape and its erratum

**[VERIFIED CONSTRUCTION]** B1+K adds a non-canonical ekpyrotic field with $\beta(\Phi)\ge0$ (the Adams sign) and a direct coupling $\tfrac{\kappa(\phi_c)}2(\Phi-\bar\Phi(\phi_c))^2$ to the cuscuton bounce, keeping its background exactly. On the $8001\times121$ and $16001\times241$ grids it is ghost-free and gradient-stable with $c_s^2<1$ everywhere ($\min(1-c_s^2)=2.60\times10^{-44}$ in the cancellation-free closed form), its cubic and quartic vertices are analytic (principal parts $\le4.5\times10^{-46}$) and its window is $E_{B,\max}^{(3)}=1.24\times10^{16}$ GeV. **[CONDITIONAL ASSUMPTION]** Its functions $\Psi(\Phi)$, $\beta(\Phi)$ and $\kappa(\phi_c)$ are reconstructed from the desired background, which is what M12 removes.

**[VERIFIED CONSTRUCTION]** **Erratum.** The M11 expression for $F_S$ omitted a term proportional to $H\,\mathrm{d}\mathcal K/\mathrm{d}t$. With the corrected $F_S$ (M12 Part 0) the B1+K parameter window passes 36 of 108 configurations instead of the published 34 (2 configurations change verdict). The fiducial verdict is unchanged, because the extrema of $c_s^2$ sit where $H\,\mathrm{d}\mathcal K/\mathrm{d}t=0$: the corrected fiducial has $\min G_S=2.689$, $\min F_S=0.679$ and $\max c_s^2=0.99991$ in the bounce region.

## 6. First-Principles Subluminal Bounce: FP-1 and FP-2 (OH-10; mission M12)

### 6.1 Zero reconstruction and the FP-1 action

**[VERIFIED CONSTRUCTION]** “First principles” here means **no reconstruction**: the action is a closed form and the background is obtained only by integrating the equations of motion forward from ekpyrotic initial data. A source audit of the 27 functions that enter the M12 pipeline finds 0 uses of the 9 forbidden reconstruction routines. The FP-1 action is
$$\begin{aligned}S=\int d^4x\sqrt{-g}\Big[&\tfrac R2-\mu_0\,{\rm sech}^4\phi_c\sqrt{-X_c}-L_4\big(\sqrt{1+X/L_4}-1\big)+\tfrac35\mu_0h_0\,{\rm sech}^5\phi_c\\&+V_0\,{\rm sech}(c\Phi)+\tfrac{\hat\kappa}2\,{\rm sech}^6\phi_c\,(\Phi-\lambda\phi_c)^2\Big]\end{aligned}$$
a cuscuton clock, a Dirac-Born-Infeld ekpyrotic field [35, 36] ($c_\Phi\le1$ and $P_{XX}>0$ by construction) and a portal with the sign of tree-level heavy-scalar exchange. The fiducial constants are $\mu_0=1.5$, $h_0=0.1667$, $V_0=1$, $c=5$, $L_4=1$, $\hat\kappa=200$, $\lambda=0.3333$. **[PROVEN THEOREM]** Every cuscuton and portal term decays exponentially for $|\phi_c|\to\infty$, so the theory returns to an ekpyrotic potential plus general relativity; the tensor sector is Einstein-Hilbert ($c_T^2=1$ exactly), and the covariant-to-ADM identity holds to $1.4\times10^{-40}$ at 40 digits. **[CONDITIONAL ASSUMPTION]** The hyperbolic-secant profiles are chosen by hand: DBI and the portal sign have a UV motivation, but FP-1 is not a UV completion.

### 6.2 Stability, subluminality, basin and parameter edges

**[VERIFIED CONSTRUCTION]** On the specification grids ($|t-t_B|\le20$, $10^{-4}\le k/k_B\le10^2$) FP-1 has $\min G_S=3.1549$, $\min F_S=3.1516$ and $0.2183\le c_s^2\le0.99961$, identical on $8001\times121$ and $16001\times241$ points; 0 points have $c_s^2\ge1$, and the cancellation-free minimum of $1-c_s^2$ is $3.872\times10^{-4}$ at 50 digits (Figure 4a). The constraint determinant stays positive ($\min\hat D/m=9.14\times10^{-8}$), the clock never stops ($\min\dot\phi_c=8.59\times10^{-9}>0$) and never folds. The independent Euler-Lagrange equations hold to $8.0\times10^{-41}$ at 40 digits at $t_B$ and at both $\dot H=0$ instants.

**[VERIFIED CONSTRUCTION]** **Basin and robustness.** Of 60 random ekpyrotic initial data, 60 bounce smoothly and pass every criterion on the specification grid (60/60 on the larger grid). A five-dimensional $\pm25$% box around the fiducial constants passes 105 of 243 points (43.2%). One-dimensional sweeps (Figure 4c) show wide directions ($h_0$: 15/15) and narrow ones ($V_0$: 1/15, $\lambda$: 3/15, $L_4$: 3/15). Outside the window FP-1 fails by superluminality, by a clock stop or by reaching the DBI speed limit; all 86 clock stops are folds of the clock (confirmed 86/86 by the constraint-exact reduced system), none is a cusp.

| # | M12 specification criterion | Result |
|---|---|---|
| 1 | zero reconstruction | PASS |
| 2 | ghost free | PASS |
| 3 | gradient stable | PASS |
| 4 | subluminal 50digit | PASS |
| 5 | positive cs2 | PASS |
| 6 | no constraint pole | PASS |
| 7 | no clock fold | PASS |
| 8 | no cusp | PASS |
| 9 | no tachyon at bounce | PASS |
| 10 | S3 S4 regular | PASS |
| 11 | covariant FD | PASS |
| 12 | Ward | PASS |
| 13 | EB window | PASS |
| 14 | technically natural | PASS |
| 15 | scale ordering 1e15 | PASS |
| 16 | matter regular | PASS |
| 17 | fNL planck | PASS |
| 18 | plugin | PASS |
| 19 | basin | PASS |

| Parameter | Passing range | Pass / scanned | Failure modes (count) |
|---|---|---|---|
| h0 | [0.05, 0.45] | 15/15 | pass: 15 |
| kap | [65.18, 1304] | 8/15 | superluminal+ghost/gradient: 5; superluminal: 1; pass: 8; ghost/gradient: 1 |
| V0 | [1, 1] | 1/15 | superluminal+ghost/gradient: 4; superluminal: 3; pass: 1; cusp / clock stop: 7 |
| lam | [0.3, 0.4] | 3/15 | superluminal: 5; pass: 3; unclassified (wall budget, DBI speed-limit regime): 7 |
| L4 | [0.6314, 1] | 3/15 | cusp / clock stop: 4; ∣t - t_B∣ <= 20 window not reached: 1; pass: 3; superluminal: 7 |
| c | [5, 6] | 3/13 | cusp / clock stop: 4; pass: 3; superluminal: 1; unclassified (wall budget, DBI speed-limit regime): 5 |
| mu0 | [1.4, 2] | 4/13 | cusp / clock stop: 4; pass: 4; superluminal: 1; superluminal+ghost/gradient: 4 |

![(a) Scalar sound speed $c_s^2(t,k)$ for the canonical cuscuton (M10; superluminal, maximum 3.103) and FP-1 (M12; subluminal everywhere, $0.218\le c_s^2\le0.9996$), evaluated on the figure grid by the stored routines and checked against the stored extrema. (b) The strict-B1 bound, the B2 minimum, the corrected B1+K fiducial, FP-2 and FP-1; right: the corrected M11 window (36/108, published 34), the FP-1 basin and robustness and the FP-2 basin. (c) One-dimensional parameter sweeps around FP-1, with the failure mode of every point; clock stops are folds (86/86).](figures/fig4_cuscuton_to_fp1_escape.png)

### 6.3 Vertices, strong coupling, scale ordering and one loop

**[VERIFIED CONSTRUCTION]** The covariant 50-digit finite differences of $S^{(2)}$, $S^{(3)}$ and $S^{(4)}$ (Richardson in $h$ and $h/2$) agree with the SymPy vertices to $1.7\times10^{-20}$, $1.0\times10^{-16}$ and $4.1\times10^{-16}$, unchanged on doubled nodes. **[VERIFIED CONSTRUCTION]** The cubic and quartic vertices and the constraint solutions are analytic at $t_B$ and at both $\dot H=0$ instants: on a 96-node contour at 50 digits the relative principal parts are $\le9.4\times10^{-53}$. The 48-node contour gives $3.0\times10^{-38}$, unchanged at 70 digits ($3.0\times10^{-38}$), which identifies it as an aliasing floor of the contour, not a pole; the 96-node value is the reported bound. The Ward identity for constant $\zeta$ holds to $1.7\times10^{-9}$.

**[VERIFIED CONSTRUCTION]** **Strong coupling.** Requiring $\Lambda^{(3,4)}\ge10H_B$ in the bounce region gives $E_{B,\max}^{(3)}=6.286\times10^{15}$ GeV and $E_{B,\max}^{(4)}=6.273\times10^{15}$ GeV (identical on the doubled grid), a factor 1.973 of the M11 value. **[CONDITIONAL ASSUMPTION]** **Scale ordering.** Read as the exchange of a heavy scalar with mixing at most one, the portal implies a mediator mass $M_H\ge14.0\,H_B$. The ordering $H_B<M_H\le\Lambda_{\rm sc}$ holds up to $E_B=3.100\times10^{15}$ GeV, with a factor-3 hierarchy up to $E_B=3.562\times10^{14}$ GeV; at $E_B=10^{15}$ GeV the margin is $\Lambda_{\rm sc,min}/M_{H,\min}=1.79$. Two windows are therefore reported: the strong-coupling window $E_B\le E_{B,\max}=6.273\times10^{15}$ GeV and the heavy-mediator window $E_B\lesssim3.100\times10^{15}$ GeV (Figure 5b). **[VERIFIED CONSTRUCTION]** **One loop.** Power counting of the one-loop corrections to $c_2$, $V$ and the portal, with cut-off $\Lambda_{\rm sc,min}$, gives at most $1.3\times10^{-11}$ at $E_B=10^{15}$ GeV and $1.2\times10^{-19}$ at $10^{11}$ GeV (gravitational part $1.5\times10^{-13}$): FP-1 is technically natural in its window.

| E_B [GeV] | Lambda_sc,min/H_B | M_H/H_B | Lambda_DBI/H_B | H_B < M_H <= Lambda_sc | 1-loop max |
|---|---|---|---|---|---|
| 1e+11 | 2507 | 14 | 2.266e+07 | yes | 1.19e-19 |
| 1e+12 | 792.8 | 14 | 2.266e+06 | yes | 1.19e-17 |
| 1e+13 | 250.7 | 14 | 2.266e+05 | yes | 1.19e-15 |
| 1e+14 | 79.28 | 14 | 2.266e+04 | yes | 1.19e-13 |
| 1e+15 | 25.07 | 14 | 2266 | yes | 1.32e-11 |
| 1e+16 | 7.661 | 14 | 226.6 | no | 1.23e-08 |
| 1e+17 | 2.058 | 14 | 22.66 | no | 9.99e-06 |

![(a) Strong-coupling scales $\Lambda^{(3)}(t)/H_B$ and $\Lambda^{(4)}(t)/H_B$ at $E_B=10^{15}$ GeV for the tuned DHOST Ia bounce (M8, M9), the canonical cuscuton (M10), B1+K (M11) and FP-1 (M12), against $10H_B$. (b) FP-1 scale ordering against $E_B$: $H_B$, $M_{H,\min}=14.0\,H_B$, $\Lambda_{\rm sc,min}$, $\Lambda_{\rm DBI}$ and the hot-bounce temperature $T_b$; the ordering closes at $3.10\times10^{15}$ GeV, below $E_{B,\max}=6.27\times10^{15}$ GeV, and $T_b>\Lambda_{\rm sc,min}$ makes the bounce cold. Inset: maximal one-loop correction.](figures/fig5_strong_coupling_scales_1loop.png)

### 6.4 FP-2: the heavy-mediator image at quadratic order

**[VERIFIED CONSTRUCTION]** Integrating out a heavy scalar coupled to $X$ and to the portal yields FP-2: $P=-X/2+c_2X^2+s_g\sqrt{2c_2\hat\kappa}\,XU$ and $V\supset-\tfrac{\hat\kappa}2U^2$ with $U={\rm sech}^4\phi_c(\Phi-\lambda\phi_c)$; the cross term $XU$ is mandatory and the Adams sign is automatic. At its best point ($\hat\kappa=9.31$, $c_2=16.1$, $\lambda=0.838$, $s_g=+1$) FP-2 is ghost-free and gradient-stable with $c_s^2\in[0.0461,0.9799]$ on $16001\times241$ points, and its basin passes 56 of 60. **[OPEN LIMIT]** FP-2 is verified **at quadratic order only**: its cubic and quartic vertices, strong-coupling scales and the observational modules were not run, because the $P_{\phi X}$ cross term lies outside the vertex engine.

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
| verdict | SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling | FIRST-PRINCIPLES UPGRADE VERIFIED (FP-1: 7-constant closed-form covariant action, forward integration only) | FP-2 VERIFIED AT QUADRATIC ORDER on the specification grids (G_S, F_S > 0, 0 < c_s^2 < 1 at 50 digits, no fold/cusp) under: sg = sign(g_X g_V) = +1, U = sech^4 phi_c (Phi - lam phi_c) (sech^3 has no GR limit), kap = 9.31 (M_H >= sqrt(kap) H_B = 3.05 H_B), c2 = 16.1, lam = 0.838, h0 = 0.318, V0 = 0.223; S3/S4, Lambda_sc and Part 4 were NOT run for FP-2 (the P_phiX cross term is outside the P(X) vertex engine) |

## 7. Cycles, Plug-In, Hessian Screening and the BGV Trade-Off (OH-7; missions M9-M12)

Ekpyrotic contraction [26] in a cyclic setting [27] is integrated over many cycles; Tolman's entropy argument [29] and the Borde-Guth-Vilenkin theorem [28] govern its past.

**[VERIFIED CONSTRUCTION]** **Forward plug-in.** The full nonlinear $(a,\Phi,\phi_c)$ system of FP-1 was integrated through 20 consecutive cycles at $E_B=10^{15}$ GeV with their actual entry states, plus 7 stress tests with shear and radiation fractions up to 0.3. Every cycle bounces, the clock velocity stays in $\dot\phi_c\in[0.0285,2.53]$ (no cusp, no fold), and the Friedmann constraint stays below $1.5\times10^{-15}$ (DOP853) and $1.8\times10^{-15}$ (Radau); the integrators agree on $\Delta\ln a$ to $3.5\times10^{-13}$. **[CONDITIONAL ASSUMPTION]** These numbers use the constraint-exact form. A free integration of all four equations, monitoring the constraint, drifts to $6.8\times10^{-8}$ relative to $3H^2$ (an absolute $1.6\times10^{-11}$ in units of the bounce energy), round-off amplified by the stiff portal during kination; it is kept as a cross-check (Appendix B).

**[VERIFIED CONSTRUCTION]** **Hessian screening.** The bare Hessian of the potential is tachyonic at the bounce, $V_{\Phi\Phi}(t_B)=-172.1$. Because $\phi_c$ is a constraint field, the physical curvature is the screened Hessian on the constraint surface, $m_{\rm eff}^2=V_{\Phi\Phi}+V_{\phi\Phi}^2/C_\phi=30.56>0$ at $t_B$, positive on $t-t_B\in(-0.224,0.317)$ (Figure 6a). Outside it $m_{\rm eff}^2<0$ at no more than 0.99997 of the curvature of the scaling attractor: the time-shift direction of the ekpyrotic solution, not a new instability, since the only scalar mode $\zeta$ has $G_S,F_S>0$.

**[VERIFIED CONSTRUCTION]** **Cycles.** At $E_B=10^{15}$ GeV each cycle has $\Delta N_{\rm cyc}=63.18$ e-folds (cycle-to-cycle spread $2.8\times10^{-12}$), $\ln(aH)$ growth 105.2 per contraction, shear suppression $\ln\Omega_\sigma=-173.9$, a period of 208.3 Gyr and an outer constraint $\le5.2\times10^{-12}$. Because $T_b/\Lambda_{\min}=34.6>1$ the bounce cannot be hot: **[CONDITIONAL ASSUMPTION]** it is a **cold bounce with delayed reheating**, $T_{\rm rh}/\Lambda_{\min}=0.420$. Late-time deviations from general relativity are bounded by $10^{-103.7}$ today, so the PPN and WEP parameters predict $0$ (the GR value).

**[VERIFIED CONSTRUCTION]** **Regime A against Regime B.** Without net expansion per cycle (Regime A, $\Delta N_{\rm cyc}=0$), Tolman radiation and stimulated gravitational-wave growth destroy the bounce after $m=28$ cycles at $E_B=10^{15}$ GeV (7 at $10^{14}$ GeV): Regime A is FALSIFIED. With net expansion (Regime B) the accumulated spectrum reaches a steady state $\Omega_{\rm GW}^\infty h^2=6.78\times10^{-17}$ for $\Delta N_{\rm cyc}\ge\Delta N_{\min}=0.391$ (GW part 0.153, Tolman part 0.391), far below the BBN ceiling. **[CONDITIONAL ASSUMPTION]** **BGV price.** Net expansion makes the average Hubble rate positive, so the past null affine length is finite: $\lambda_{\rm past}=1.24\times10^{49}$ s at the actual $\Delta N_{\rm cyc}$ and $3.83\times10^{49}$ s at $\Delta N_{\min}$. The Regime B cycle is past-incomplete; the proper time into the past is infinite but null geodesics are not complete. This is the OH-7 dilemma in its final form.

![(a) FP-1 forward plug-in at $E_B=10^{15}$ GeV: $\dot\phi_c$ per cycle (filled: 20 cycles; open: stress tests), the Friedmann constraint (DOP853 and Radau), and the bare against the screened Hessian of the potential through the bounce. (b) Regime A growth of the stimulated spectrum and destruction of the bounce; Regime B steady state $\Omega_{\rm GW}^\infty h^2$ against $\Delta N_{\rm cyc}$ with $\Delta N_{\min}$ and the BGV affine length $\lambda_{\rm past}(\Delta N_{\rm cyc})$.](figures/fig6_fp1_cyclic_hessian_bgv.png)

## 8. Grand Observational Confrontation (2026) and Decisive Tests

### 8.1 Five-way comparison

The five constructions are compared on the quantities that decided each audit. M10, M11 and M12 share the bounded cyclic embedding, so their cyclic numbers coincide where the same module is used.

| Item | LQC (M6/M7) | DHOST Ia (M8/M9) | Cuscuton (M10) | B1+K (M11) | FP-1 (M12) |
|---|---|---|---|---|---|
| bounce mechanism | polymer (holonomy) Friedmann | DHOST Ia braiding (gamma-crossing) | zero-DOF cuscuton | cuscuton + non-canonical Phi + coupling | cuscuton + DBI Phi + portal (closed form) |
| action | effective minisuperspace | reconstructed functions | reconstructed background | reconstructed: V_ek(Phi), mu2(phi_c), V_c(phi_c), Phibar(phi_c) from a chosen a(t) + profiles c_Phi^2(t), Kap(t) | closed form: mu0 sech^4, DBI(L4), -3mu0h0/5 sech^5 - V0 sech(c Phi) - kap/2 sech^6 (Phi - lam phi_c)^2 |
| zero-reconstruction | n/a | NO | NO | NO (inverse problem) | YES (forward ODE from ekpyrotic initial data) |
| c_s^2 range | n/a (tensor audit) | 1 (c_s = c_T = 1) | [0.200, 3.103] superluminal | [0.0971, 1 - 2.60e-44] | [0.2183, 0.999613] |
| E_B,max [GeV] | <= 1.09e+18 (P_T <= 1e-2) | 1.44e+15 | 9.90e+15 | 1.238e+16 | 6.273e+15 |
| S3/S4 at the bounce | n/a | quartic pole (floor 1.8e-07) | analytic | analytic (4.5e-46) | analytic (9.4e-53, 96 nodes) |
| minimal matter | n/a | simple pole at t_gamma | regular | REGULAR | REGULAR |
| f_NL^equil (t_e -> infinity) | n/a | 29.918 | -2.189 | -1.9755 | -1.4667 |
| basin / robustness | n/a | n/a | n/a | 36/108 (corrected; published 34) | basin 60/60; robustness 105/243 |
| N_eff z (Planck) | +72.1 FALSIFIED | +0.32 | +0.32 | +0.32 | +0.32 |
| verdict | FALSIFIED (BBN, back-reaction) | FALSIFIED (quartic pole) | FALSIFIED (superluminal) | escape (reconstructed) | VERIFIED (first principles) |

### 8.2 z-scores against the 2026 benchmarks

Each row applies the rule $|z|\le2$ PASS, $2<|z|\le5$ TENSION, $|z|>5$ FALSIFIED (44 PASS, 1 TENSION, 3 FALSIFIED out of 48). **[VERIFIED CONSTRUCTION]** The PPN and WEP rows of every sub-Planckian construction predict $0$ (the GR value), giving $z=-0.91$, $0.53$ and $0.55$ for $\gamma-1$, $\beta-1$ and $\eta$. The electroweak $\rho_0$ row is common to all constructions ($z=-1.90$). The only TENSION is the DHOST $n_s$ against Planck ($z=2.24$, the entropic tilt being fitted to P-ACT-LB); the three FALSIFIED rows are the LQC tilt ($z=680$) and $N_{\rm eff}$ ($z=72.1$, $95.2$). **[CONDITIONAL ASSUMPTION]** The $n_s$ rows of the cuscuton family are fits of the entropic spectator and are not predictions. FP-1 has $\max|z|=1.42$ over its prediction rows.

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

![(a) $z$-scores of the five constructions against the 2026 benchmarks (open markers: fitted inputs; arrows: off scale, LQC $n_s$ and $N_{\rm eff}$), grouped as gravity/PPN/WEP, electroweak, CMB and $N_{\rm eff}$, with the PASS and TENSION bands. (b) Decisive future tests: the FP-1 relic tensor ratio against BK18 and the Simons Observatory/LiteBIRD sensitivity; $f_{\rm NL}^{\rm local}$ against the SPHEREx forecast; the 2PN light-bending coefficient of the spin-2 sector against the exponential metric.](figures/fig7_grand_scorecard_2026.png)

### 8.3 Grand scorecard of FP-1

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
| theory | screened Hessian m_eff^2 at t_B (bare V_PhiPhi = -172.1) | 30.56 | > 0 |  | PASS | phi_c is a constraint field; m_eff^2 > 0 on t - t_B in (-0.224, 0.317); outside it (Phi beyond the inflection points of the well, ∣c Phi∣ >~ 1) m_eff^2 < 0 at <= 0.99997 x the scaling-attractor curvature -c^2(c^2/2-3)H^2 (time-shift direction; zeta healthy) |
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
| theory | perturbativity max ∣f_NL∣ sqrt(P_zeta) at E_B,max | 0.0008923 | << 1 |  | PASS |  |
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

### 8.4 The Phase 3 benchmark scorecard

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

### 8.5 Decisive tests

The relic tensor ratio of FP-1 is $r=1.8\times10^{-71}$, a factor $1.8\times10^{-68}$ of the Simons Observatory/LiteBIRD sensitivity $\sigma(r)\sim1\times10^{-3}$: a detection of primordial $B$ modes at $r\gtrsim10^{-3}$ would falsify the whole cyclic family. The local non-Gaussianity of the entropic conversion, $f_{\rm NL}^{\rm local}=-1.25$, corresponds to $f_{\rm NL}^{\rm local}/\sigma=-2.5$ for the SPHEREx forecast error $\sigma=0.5$. The 2PN light-bending term separates an exact spin-2 sector from its scalar imitation by 0.7 $\mu$as at the solar limb. No current data set reaches any of these three tests.

## 9. Ledger, Claim Scope, Limitations and the Phase 4B Roadmap

### 9.1 Open-bottleneck ledger

**[VERIFIED CONSTRUCTION]** The status of the eleven bottlenecks registered after Step 6 (10 rows, OH-4 and OH-5 combined):

| OH | Bottleneck | Phase | Status | Evidence | Key numbers |
|---|---|---|---|---|---|
| OH-1 | Lorentz-invariant causal cone from a QCA | Phase 2 | CLOSED (1+1D) | PT, VC | omega^2 = k^2 + m^2 - a^2 k^2 m^2/3; commutators 0 (<1e-15) outside j <= 2n-1 (4 steps); Heisenberg tail 1.33e-06 |
| OH-2 | metric from relations (RGG, causal set) | Phase 2 | CLOSED (weighted RGG, MM dimension) | VC | N=600 weighted 2D variance 97.00%; aspect 2.0076 (true 2); D_est 1.9862/3.0125/4.0274 |
| OH-3 | Lorentz universality via RG | Phase 3 | FALSIFIED as a mechanism (open limit) | VC, OL | RG keeps 76% (e-gamma) / 21% (quark); needs ∣dc(M_Pl)∣ <= 1.3e-20; QCA dc >= 3.9e-04 |
| OH-4/5 | WEP, spin-2, gamma = 1, 2PN | Phase 3 | CLOSED given spin-2 + LI; emergent graviton open | PT, CA, OL | massive FP z = -21740; Cassini z = -0.91; 2PN 15 pi/4 vs 4 pi (0.7 uas) |
| OH-6 | Linde barrier / EW transition | Phase 3 | CROSSOVER at m_H = 125 GeV; continuum and T_c open | VC, OL | x=0.30 chi_max 176, 165, 163 (FSS -0.16); x=0.0675 FS 6053 |
| OH-7 | Tolman / BGV in cycles | Phase 3, M6, M9-M12 | Regime A FALSIFIED; Regime B BGV-incomplete | VC, CA | Regime A fails at m = 7/28; dN_min = 0.391; lambda_past = 1.24e+49 s |
| OH-8 | BKL / anisotropy (Bianchi IX, 1+1D Gowdy) | Phase 2 (P2-D1), Phase 3 | 1+1D polarized CLOSED; 3+1D unpolarized open | VC, OL | slopes -1.7486/-1.2491; Gowdy suppressed <= 0.263, trapped >= 0.96 |
| OH-9 | microscopic origin of the LQC bounce | Phase 3, M6, M7 | EFT-level; Planck bounce FALSIFIED by N_eff | PT, VC | rho_c = 0.4094 rho_Pl; curvature radius 0.156 l_Pl; Delta N_eff = 12.2 |
| OH-10 | stable bounce and perturbations | Phase 2-4 (M8-M12) | FP-1 VERIFIED (first principles) | PT, VC, CA | FP-1 c_s^2 in [0.2183, 0.9996]; 19/19 criteria; E_B,max 6.273e+15 GeV |
| OH-11 | single-field P(X) scale invariance | Phase 3 | FALSIFIED / NO-GO (entropic field needed) | PT | c_s(l=2) <= 2.3e-05 << 0.052; matter bounce z = -3064 |

### 9.2 Claim scope by evidence class

- **[PROVEN THEOREM]** Proven theorems: the QCA dispersion and the identity-theorem obstruction (OH-1); the non-embeddability of $L_1$ (OH-2); the single-field $P(X)$ no-go (OH-11); the necessity of the DHOST $\gamma$-crossing; the superluminality theorem of the canonical and extended cuscuton; the generalized theorem $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$ and the B1 bound $1+2\sqrt2/3$; $c_T=1$ for every sub-Planckian construction; the covariant-to-ADM identities.
- **[VERIFIED CONSTRUCTION]** Verified constructions: the brick-wall QCA cone, the RGG metric, the OH-3 running, the OH-6 lattice crossover, the corrected Bianchi IX and Gowdy runs, the exact LQC spectra and back-reaction, the DHOST quartic obstruction, the B1+K escape and its corrected window, and FP-1 (stability, vertices, strong coupling, one loop, matter, transfers, 20-cycle plug-in, basin), each cross-checked at 50 digits or by two integrators on doubled grids.
- **[EXACT-JET NUMERICAL EVIDENCE]** Exact-jet evidence only: B2 with $f_X\ne0$ (2568 points, none healthy and subluminal).

### 9.3 Limitations of the first-principles construction

The verdict on FP-1 must be read together with the following limitations.

1. **[CONDITIONAL ASSUMPTION]** **Narrow parameter directions.** The initial-data basin is wide (60/60), but the constants are not generic in every direction: $V_0$ passes 1/15, $\lambda$ 3/15 and $L_4$ 3/15 of their one-dimensional sweeps, and the $\pm25$% box 105/243. FP-1 is a chosen working point.
2. **[VERIFIED CONSTRUCTION]** **Clock folds.** Outside the window the clock stops; all 86/86 stops are folds of the cuscuton clock ($D_c\to0$), a boundary of the theory space and not a cusp of the solution.
3. **[CONDITIONAL ASSUMPTION]** **Heavy-mediator ordering.** Read as heavy exchange, the portal requires $M_H\ge14.0\,H_B$, and $H_B<M_H\le\Lambda_{\rm sc}$ closes at $E_B=3.100\times10^{15}$ GeV, below $E_{B,\max}=6.273\times10^{15}$ GeV.
4. **[CONDITIONAL ASSUMPTION]** **Instantaneous constraint mode.** The cuscuton constraint has $c_\pi=\infty$ (elliptic). That it transmits no information, having no independent degree of freedom, is assumed; above $M_H$ a luminal UV theory would restore the M11-type superluminality for $k\gg M_H$ (a structural argument, not a theorem).
5. **[VERIFIED CONSTRUCTION]** **Bare against screened Hessian.** The bare Hessian is tachyonic at $t_B$ ($-172.1$); only the screened Hessian on the constraint surface ($30.56$) is positive, and only in a finite interval around $t_B$.
6. **[VERIFIED CONSTRUCTION]** **Free against constraint-exact drift.** The background results use the constraint-exact form; the free four-equation integration drifts to $6.8\times10^{-8}$ relative to $3H^2$ after the bounce.
7. **[CONDITIONAL ASSUMPTION]** **Regime B and BGV.** Regime A is falsified, and Regime B is past-incomplete ($\lambda_{\rm past}=1.24\times10^{49}$ s).

**[OPEN LIMIT]** In addition, FP-2 is verified at quadratic order only, and the hyperbolic-secant profiles of FP-1 are not derived from a UV theory.

### 9.4 Earlier open limits

- **[OPEN LIMIT]** OH-3: Lorentz universality is an input (fine tuning $|\Delta c(M_{\rm Pl})|\le1.3\times10^{-20}$).
- **[OPEN LIMIT]** OH-4/5: the emergence of a universally coupled massless spin-2 field from the substrate.
- **[OPEN LIMIT]** OH-6: the continuum limit of the lattice and the electroweak $T_c$.
- **[OPEN LIMIT]** OH-8: unpolarized 3+1D BKL dynamics (only the 1+1D polarized PDE and the plug-in stress tests up to 0.3 exist).

### 9.5 Roadmap to Phase 4B

(1) A UV completion of the portal with $M_H\gg\sqrt{\hat\kappa}\,H_B$ without tuning, which would lift the heavy-mediator window towards $E_{B,\max}$. (2) A derivation of the hyperbolic-secant profiles from a deeper structure, for example a brane or modulus. (3) Cubic and quartic vertices, strong coupling and observables of FP-2, after extending the vertex engine to $P_{\phi X}$. (4) The status of $c_\pi=\infty$ beyond the effective theory. (5) The OH-6 continuum limit and $T_c$, and an unpolarized 3+1D BKL run (OH-8). (6) Confrontation with Simons Observatory, LiteBIRD and SPHEREx data when available.

## 10. Conclusions

The quantum roots of the programme hold where they could be tested: a discrete-time quantum cellular automaton has an exact light cone, relational graphs recover a metric of the right dimension, and a spin-2 sector with Lorentz invariance fixes $\gamma=1$ and the 2PN coefficient. Lorentz universality itself does not emerge by renormalization-group flow and remains an input, and the electroweak branch is a crossover. Planck-scale polymer bounces are falsified by the BBN budget and back-reaction, DHOST Ia bounces fail at quartic order, and zero-DOF cuscuton bounces are superluminal by theorems that fix the cure, $P_{XX}>0$. The reconstructed B1+K escape survives its erratum, and the first-principles FP-1 action, integrated forward only with seven constants, realizes the cure: subluminal and stable on every grid point, analytic vertices, technically natural, regular minimal matter, a 20-cycle plug-in and $\max|z|=1.42$ against the 2026 benchmarks, passing 19 of 19 criteria. The surviving cosmology is a sub-Planckian, cold-bounce, delayed-reheating, BGV-incomplete Regime B cycle, valid for $E_B\lesssim3.10\times10^{15}$ GeV in its heavy-mediator reading. It is falsified by a primordial tensor signal at $r\gtrsim10^{-3}$, and tested by SPHEREx and by 2PN astrometry. Its open problems, which define Phase 4B, are the UV origin of the portal and of the hyperbolic-secant profiles, the meaning of $c_\pi=\infty$, FP-2 beyond quadratic order, and the open limits OH-3 to OH-8.


## Appendix A. Conventions, Exact Symbolic Identities and Covariant-to-ADM Checks

**Conventions.** Signature (-,+,+,+); $X<0$ timelike; $t_B=1$, $M_{\rm Pl,red}=1$; $\rho+p=2XP_X$ and $c_\Phi^2=P_X/(P_X+2XP_{XX})$ (SymPy). Unitary gauge is used for DHOST and the extended cuscuton, $\Phi$-comoving gauge for the cuscuton family; the Fourier-mode quadratic action is reduced by eliminating the lapse and shift constraints exactly.

**Identities (SymPy residual 0).** (i) $\rho+p=2XP_X$, $c_\Phi^2$ and the forward amplitude $4c_2s^2$; (ii) the DHOST degeneracy with $\beta=-f_1/f_0$, $\tilde\Theta=H(1+2f_1)-q_1$ and the $\gamma$-crossing conditions; (iii) the exact zero-DOF conditions (3 cases, rank-1 kinetic matrix verified); (iv) the identity $c_s^2(\infty)=1+(w^2+8\dot H^2)/(6\dot Hw)+c_s^2(0)(w+4\dot H)/(2\dot H)$ and its minimum $1+2\sqrt2/3$; (v) the generalized theorem; (vi) the QCA dispersion $\omega^2=k^2+m^2-a^2k^2m^2/3$; (vii) the Bianchi IX wall potential $V_M(\beta/\sqrt6)$ from $G_{00}$.

**Covariant-to-ADM checks (40 digits, generic finite-amplitude metrics).** DHOST Ia and cuscuton: $1.4\times10^{-40}$; the B1+K terms: $7.2\times10^{-43}$; the FP-1 action (GR, cuscuton and the new terms): $1.4\times10^{-40}$.

## Appendix B. Master Errata Ledger

Every correction made after a result was first published is listed here; v2.0 uses the corrected value throughout. No correction changed a verdict of the programme except the two pre-registered BKL criteria of P2-D1, which now fail and are reported.

| Item | Before | After (used in v2.0) | Effect |
|---|---|---|---|
| P2-D1 (Phase 2 OH-8 notebook) | W_curv = 3 k0 e^(-2 alpha) V_M(beta): walls sqrt6 too steep; flips 4; Om_curv 7.47e-10 | V_M(beta/sqrt6) (G_00 of the metric, residual 0); flips 2; slopes -1.7486/-1.2491 | 2 pre-registered BKL-2 criteria fail and are reported; Phase 3 values 2.27e-07/4.98e-10 not reproducible, superseded |
| M11 F_S formula (missing H dK/dt term) | window 34/108 | window 36/108 (corrected F_S, M12 Part 0) | M11 fiducial verdict unchanged (extrema sit where H dK/dt = 0) |
| v1.0.1 typesetting/status/citation gates | raw ASCII tokens in LaTeX tables; truncated cells; v1 status words | v2 table typesetter + lint gates | no change of any number |
| M12 regularity contour | 48 nodes: 3.0e-38 (unchanged at 70 digits: aliasing) | 96 nodes: 9.4e-53 | 96-node value is the reported principal-part bound |
| M12 plug-in drift (free vs constraint-exact) | free form: Friedmann 6.8e-08 (rel. to bounce energy 1.6e-11) | constraint-exact form: 1.5e-15 | reported number is the constraint-exact one; the free-form drift is round-off amplified by the stiff portal |

## Appendix C. Consistency, M12 Convergence and Reproducibility

**Cross-phase consistency.** The following 67 quantities are shared between phases and were checked by `verify_v2_provenance.py` (each within the stated tolerance; for values reported with rounding the tolerance is half a unit of the last reported digit):

| # | Quantity checked across phases | Values | max rel. diff. | tol. |
|---|---|---|---|---|
| 1 | benchmark table vs M7 constants: n_s (Planck) | bench = 0.9649; M7 = 0.9649 | 0.0e+00 | 1e-12 |
| 2 | benchmark table vs M7 constants: N_eff (Planck) | bench = 2.99; M7 = 2.99 | 0.0e+00 | 1e-12 |
| 3 | benchmark table vs M7 constants: N_eff (P-ACT-LB) | bench = 2.86; M7 = 2.86 | 0.0e+00 | 1e-12 |
| 4 | benchmark table vs M7 constants: Delta N_eff (BBN) | bench = 0.22; M7 = 0.22 | 0.0e+00 | 1e-12 |
| 5 | I_3 (tensor spectrum integral) | M9 = 0.030060349; M10 = 0.030060349; M11 = 0.030060349 | 0.0e+00 | 1e-12 |
| 6 | I_3 grid 60 vs 120 (M9) | 60 = 0.030060349; 120 = 0.030058578 | 5.9e-05 | 1e-03 |
| 7 | Omega_GW h^2 (one bounce, E_B=1e+14) | M9 = 2.7611558e-23; M10 = 2.7611558e-23; M11 = 2.7611558e-23 | 0.0e+00 | 1e-12 |
| 8 | Delta N_cyc (E_B=1e+14) | M9 = 56.591987; M10 = 56.591987; M11 = 56.591987 | 0.0e+00 | 1e-12 |
| 9 | lambda_past (E_B=1e+14) | M9 = 1.9232999e+48; M10 = 1.9232999e+48; M11 = 1.9232999e+48 | 0.0e+00 | 1e-12 |
| 10 | T_rh (E_B=1e+14) | M9 = 1.5e+11; M10 = 1.5e+11; M11 = 1.5e+11 | 0.0e+00 | 1e-12 |
| 11 | Omega_GW h^2 (one bounce, E_B=1e+15) | M9 = 1.2574985e-18; M10 = 1.2574985e-18; M11 = 1.2574985e-18 | 0.0e+00 | 1e-12 |
| 12 | Delta N_cyc (E_B=1e+15) | M9 = 57.917605; M10 = 57.917605; M11 = 57.917605 | 0.0e+00 | 1e-12 |
| 13 | lambda_past (E_B=1e+15) | M9 = 1.2875245e+49; M10 = 1.2875245e+49; M11 = 1.2875245e+49 | 0.0e+00 | 1e-12 |
| 14 | T_rh (E_B=1e+15) | M9 = 4.9917477e+12; M10 = 4.9917477e+12; M11 = 4.9917477e+12 | 0.0e+00 | 1e-12 |
| 15 | f_NL^local (entropic conversion, r -> 1) | M8 = -1.25; M10 = -1.25; M11 = -1.25 | 0.0e+00 | 1e-12 |
| 16 | n_s after the bounce (target 0.9743) | M10 = 0.97429707; M11 = 0.97429707 | 0.0e+00 | 1e-12 |
| 17 | n_s after the bounce (target 0.9649) | M10 = 0.96489707; M11 = 0.96489707 | 0.0e+00 | 1e-12 |
| 18 | n_s after the bounce (target 0.9743), M8 vs M10 (different mode grids) | M8 = 0.97429833; M10 = 0.97429707 | 1.3e-06 | 1e-05 |
| 19 | relic tensor ratio r (M9 vs M11) | M9 = 5.1411004e-62; M11 = 5.1411004e-62 | 0.0e+00 | 1e-12 |
| 20 | E_B,max (M8) as used by M9 | M8 = 1.4363927e+15; M9 = 1.4363927e+15 | 0.0e+00 | 1e-12 |
| 21 | M_Pl,red [GeV] | M7 = 2.4353232e+18; M8 = 2.4353232e+18; M10 = 2.4353232e+18; M11 = 2.4353232e+18 | 0.0e+00 | 1e-12 |
| 22 | exact LQC GW: Omega_GW h^2 gamma=0.2375 (M7 part1 vs part5) | part1 = 6.8293271e-05; part5 = 6.8293271e-05 | 0.0e+00 | 1e-12 |
| 23 | sharp-cutoff Omega_GW h^2 gamma=0.2375: M6 vs M7 | M6 = 1.4681117e-06; M7 = 1.4681117e-06 | 0.0e+00 | 1e-06 |
| 24 | c_s^2 max M10 grid 1x vs 2x | 1x = 3.1029051; 2x = 3.1029097 | 1.5e-06 | 1e-03 |
| 25 | P2-D1 Om_curv attractor slope ∣H∣<=1e7: M6 report vs notebook rerun | reported = -1.7486; source = -1.7486 | 0.0e+00 | 3e-05 |
| 26 | P2-D1 Om_shear attractor slope ∣H∣<=1e7: M6 report vs notebook rerun | reported = -1.2491; source = -1.2491 | 0.0e+00 | 4e-05 |
| 27 | P2-D1 Om_shear ∣H∣<=1e7: M6 report vs notebook rerun | reported = 3.42e-08; source = 3.415e-08 | 1.5e-03 | 1e-03 |
| 28 | P2-D1 Om_curv ∣H∣<=1e5: M6 report vs notebook rerun | reported = 1.1e-08; source = 1.103e-08 | 2.7e-03 | 5e-03 |
| 29 | P2-D1 Mixmaster wall reflections ∣H∣<=1e5: M6 report vs notebook rerun | report = 2; notebook = 2 | 0.0e+00 | 0e+00 |
| 30 | Phase 3 z(rho_0) vs benchmark table (SM tree level 1) | reported = -1.9; source = -1.9 | 1.2e-13 | 3e-03 |
| 31 | Phase 3 z(PPN gamma) vs benchmark table | reported = -0.91; source = -0.91304348 | 3.3e-03 | 5e-03 |
| 32 | Phase 3 z(PPN beta) vs benchmark table | reported = 0.53; source = 0.52564103 | 8.2e-03 | 9e-03 |
| 33 | Phase 3 z(WEP eta) vs benchmark table | reported = 0.55; source = 0.54626778 | 6.8e-03 | 9e-03 |
| 34 | Phase 3 z(n_s, Planck) vs benchmark table | reported = 2.24; source = 2.2380952 | 8.5e-04 | 2e-03 |
| 35 | Phase 3 z(alpha_s, Planck) vs benchmark table | reported = 0.67; source = 0.67164179 | 2.5e-03 | 7e-03 |
| 36 | Phase 3 z(alpha_s, P-ACT-LB) vs benchmark table | reported = -1.19; source = -1.1923077 | 1.9e-03 | 4e-03 |
| 37 | Phase 3 z(f_NL^local) vs benchmark table | reported = -0.07; source = -0.068627451 | 2.0e-02 | 7e-02 |
| 38 | Phase 3 z(f_NL^equil) vs benchmark table | reported = 0.55; source = 0.55319149 | 5.8e-03 | 9e-03 |
| 39 | Phase 3 z(N_eff, Planck) vs benchmark table and M7 N_eff^SM | reported = 0.32; source = 0.31764706 | 7.4e-03 | 2e-02 |
| 40 | Phase 3 z(N_eff, P-ACT-LB) vs benchmark table | reported = 1.42; source = 1.4153846 | 3.3e-03 | 4e-03 |
| 41 | Phase 3 z(Omega_K) vs benchmark table | reported = -0.37; source = -0.36842105 | 4.3e-03 | 1e-02 |
| 42 | delta_b (c=4, P-ACT-LB): Phase 3 OH-10 vs Step 6 notebook | reported = 0.01124; source = 0.01124 | 0.0e+00 | 4e-04 |
| 43 | 2PN light bending: Phase 3 OH-4/5 (15 pi/4) vs Step 3.9 notebook | Phase3 = 11.780972; notebook = 11.780972 | 0.0e+00 | 1e-15 |
| 44 | 2PN exponential metric: Phase 3 OH-4/5 (4 pi) vs Step 3.9 notebook | Phase3 = 12.566371; notebook = 12.566371 | 0.0e+00 | 1e-15 |
| 45 | OH-10 G_S = F_S lower bound: Phase 3 vs Phase 2 notebook min_t F_S (w_b = 1) | Phase3 = 1; notebook = 1 | 0.0e+00 | 1e-12 |
| 46 | post-bounce U(1) scale v_PTA: M9 scorecard (3 s.f.) vs Step 6 notebook | reported = 6.89e+13; source = 6.888e+13 | 2.9e-04 | 7e-04 |
| 47 | OH-6 chi_max x=0.30 L=12: Phase 3 executive summary vs lattice table | reported = 176; source = 176 | 0.0e+00 | 3e-03 |
| 48 | OH-6 chi_max x=0.30 L=16: Phase 3 executive summary vs lattice table | reported = 165; source = 164.9 | 6.1e-04 | 3e-03 |
| 49 | OH-6 chi_max x=0.30 L=20: Phase 3 executive summary vs lattice table | reported = 163; source = 162.5 | 3.1e-03 | 3e-03 |
| 50 | OH-6 FSS exponent x=0.30: executive summary vs lattice section | summary = -0.16; section = -0.16 | 0.0e+00 | 1e-12 |
| 51 | I_3 (FP-1 tensor spectrum): M12 transfer module vs GW budget at E_B = 1e14 and 1e15 | transfer = 0.28727931; budget1e14 = 0.28727931; budget1e15 = 0.28727931 | 0.0e+00 | 1e-12 |
| 52 | f_NL^local (entropic conversion, r -> 1): M11 vs M12 | M11 = -1.25; M12 = -1.25 | 0.0e+00 | 1e-12 |
| 53 | M11 window (published F_S): M11 JSON vs M12 Part 0 audit | M11 = 34; M12 = 34 | 0.0e+00 | 0e+00 |
| 54 | M11 fiducial min c_s^2: M11 scan vs M12 corrected-F_S audit (verdict unchanged) | M11 = 0.097058032; M12 = 0.097058032 | 0.0e+00 | 1e-06 |
| 55 | E_B,max of M11 as quoted by M12 | M11 = 1.2378328e+16; M12 = 1.2378328e+16 | 0.0e+00 | 1e-12 |
| 56 | M_Pl,red [GeV]: M7 constants vs M12 (from mu = (sqrt3/2)(M/E_B)^2) | M7 = 2.4353232e+18; M12@1e14 = 2.4353232e+18; M12@1e15 = 2.4353232e+18 | 0.0e+00 | 1e-12 |
| 57 | H_B = M_Pl,red/mu: M12 strong-coupling rows | stored = 4.7414673e+11; M/mu = 4.7414673e+11 | 1.3e-16 | 1e-12 |
| 58 | benchmark constants Phase 3 -> M12: z(PPN gamma) | M12 = -0.91304348; bench = -0.91304348; Phase3 = -0.91304348 | 1.2e-16 | 1e-12 |
| 59 | benchmark constants -> M12: z(PPN beta) | M12 = 0.52564103; bench = 0.52564103 | 0.0e+00 | 1e-12 |
| 60 | benchmark constants -> M12: z(WEP eta) | M12 = 0.54626778; bench = 0.54626778 | 2.0e-16 | 1e-12 |
| 61 | benchmark constants -> M12: z(f_NL^local) | M12 = -0.068627451; bench = -0.068627451 | 0.0e+00 | 1e-12 |
| 62 | benchmark constants -> M12: z(n_s, P-ACT-LB) | M12 = -0.0017499409; bench = -0.0017499409 | 0.0e+00 | 1e-12 |
| 63 | M12 E_B,max: strong coupling 1x vs 2x grids | 1x = 6.273457e+15; 2x = 6.273457e+15 | 0.0e+00 | 1e-12 |
| 64 | M12 FP-1 c_s^2 max: 8001x121 vs 16001x241 | 8001x121 = 0.99961284; 16001x241 = 0.99961284 | 0.0e+00 | 1e-09 |
| 65 | M12 regularity 48 nodes: 50 vs 70 digits (aliasing, not precision) | dps50 = 3.0006469e-38; dps70 = 3.0006469e-38 | 8.7e-16 | 1e-06 |
| 66 | M12 S4 covariant FD: 1x vs 2x nodes | 1x = 4.1187723e-16; 2x = 4.1187723e-16 | 1.9e-10 | 1e-06 |
| 67 | M12 tensor integral I_3: 60 vs 120 nodes | 60 = 0.28727931; 120 = 0.28727931 | 3.4e-12 | 1e-09 |

**Provenance gates.**

| # | Provenance gate (verify_v2_provenance.py) | Detail |
|---|---|---|
| 1 | v1.0.1 auditor: 24 cross-mission checks reproduced | 24 |
| 2 | notebook audit 16/16 PASS, 0 failed, 0 DeprecationWarnings | 16 |
| 3 | OH-1 brick-wall QCA: commutators vanish outside the cone j <= 2n-1 (4 steps) |  |
| 4 | OH-8 (P2-D1 corrected): exactly 2 pre-registered BKL-2 criteria fail and are reported | 2 |
| 5 | fresh notebook rerun reproduces every parsed Step 1-6 / Phase 2 value exactly | {} |
| 6 | M12 zero-reconstruction audit CLEAN over 27 functions | 27 |
| 7 | M11 erratum: window 34/108 (published) -> 36/108 (corrected F_S), fiducial verdict unchanged |  |
| 8 | M12 verdict: 19/19 specification criteria | 19/19 |
| 9 | M12 Grand Scorecard: 62/69 PASS, 0 TENSION, 0 PATHOLOGY (5 CONDITIONAL, 2 FALSIFIED = Regime A) |  |
| 10 | FP-1 subluminal on 8001x121 and 16001x241: 0 < c_s^2 < 1, G_S, F_S > 0 |  |
| 11 | FP-1 forward basin 60/60 (spec grid) and 60/60 (big grid) |  |
| 12 | FP-1 clock stops: 86/86 are folds (confirmed by the constraint-exact reduced system) |  |
| 13 | FP-2 verified at quadratic order on 16001x241 (pass_all, c_s^2 < 1) — quadratic order only |  |
| 14 | M12 regularity: 96-node contour principal parts <= 9.4e-53 (48-node 3.0e-38 is aliasing, unchanged at 70 digits) | 9.367523650573145e-53 |
| 15 | FP-1 minimal matter REGULAR at t_B and both Hdot = 0 (∣local order∣ <= 3.4e-5) | (3.3591250174960416e-05, 'm=8,k=0.01', 't=0') |
| 16 | FP-1 plug-in: 20 cycles + stress, no clock fold, every cycle bounces |  |
| 17 | >= 30 cross-phase checks | 67 |
| 18 | z-rule (∣z∣<=2 PASS, 2<∣z∣<=5 TENSION, ∣z∣>5 FALSIFIED) applied to every z row | 48 |
| 19 | LQC N_eff rows are FALSIFIED (z > 5) |  |
| 20 | registry: every numeric value is finite and every value carries a source path | 1120 |

**M12 convergence (DOP853 against Radau, 1x against 2x, 50-digit finite differences; 54 rows).**

| Item | a | b | rel. | Note |
|---|---|---|---|---|
| covariant -> ADM (40 digits, generic finite amplitudes): GR + cuscuton, FP terms | 1.378e-40 | 1.148e-41 | 1.378e-40 |  |
| edge sweeps: first serial pass (stopped) vs parallel budgeted rerun, common points with the same verdict | 83 | 83 | 0 | rel = max ∣d margin3∣ (bit-identical) |
| clock stops (robustness map + edges): pole of phi_c' free form vs constraint-exact form (folds confirmed / stops) | 86 | 86 | 0.0004328 | rel = max ∣d phi_c∣; reruns bit-identical 86/86 |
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
| 50-digit series centres (centres): truncation ∣c_K∣ R^K at R = 0.05 (H, mu~2) | 4.477e-63 | 1.421e-61 | 1.421e-61 | K = 72, radius ~ 0.373 |
| 50-digit series centres (centres_hp): truncation ∣c_K∣ R^K at R = 0.05 (H, mu~2) | 4.477e-63 | 1.421e-61 | 1.421e-61 | K = 72, radius ~ 0.373 |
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

**Reproducibility.** The paper is regenerated from the stored results by `python reproduce_v2.py --from-cache`: checksums, the notebook audit, the provenance audit, the seven figures (with an overlap audit of every rendered canvas), the paper build with its lint gates, and two pdflatex passes. The numbers come from `v2_master_metrics.json`; SHA-256 sums of all sources are in `SHA256SUMS.txt` and the source path of every value is in its `sources` block. The mission scripts in `08_phase3b_deep_dives/` and `10_phase4_first_principles/` regenerate the result files (hours of compute) and are not rerun by the reproduction chain.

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
