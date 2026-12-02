# Nonlinear and Observational Obstructions to Nonsingular Cyclic Cosmology: Exact Audits of LQC, DHOST Ia, and an Explicit Subluminal 0-DOF Cuscuton Escape

**Technical Working Paper v1.0.1 (Phase 3B, missions M6-M11); derivations and numerics assembled with Claude Code** — Draft for internal and preprint review; every number is generated from v1_master_metrics.json


## Abstract
We audit three families of nonsingular, observable-first cyclic-cosmology constructions against the 2026 benchmark table, using exact symbolic derivations (SymPy residual 0), 50-digit covariant finite-difference checks of the quadratic, cubic and quartic actions, DOP853/Radau cross-integration and doubled grids. **(i) Polymer (LQC) bounces.** Exact smooth-bounce tensor spectra exceed the sharp-cutoff estimate by factors 46.5, 110.8, 315.4; at the LQC bounce scale the integrated $\Omega_{\rm GW}h^2=6.83\times10^{-5}$ is 55.4 times the BBN ceiling and the Picard back-reaction iteration diverges for $\epsilon\ge2$ (LQC: $\epsilon=56.1$-$86.2$). Sub-Planckian effective bounces survive only for $E_B\lesssim1.09\times10^{18}$ GeV. **(ii) DHOST Ia.** A $c_T=1$ DHOST Ia bounce needs a $\gamma$-crossing; its cubic pole is removable by a tuned $P_{XXX}$ (residual $6.8\times10^{-3}$ to $1.8\times10^{-49}$), but the quartic pole is not (residual floor $1.8\times10^{-7}$), and minimal matter develops a simple pole. **(iii) Zero-DOF cuscuton.** The canonical and extended cuscuton bounces are superluminal, $c_s^2(\infty)-1=4\dot H/(\mu^2-2\dot H)>0$ at $H=0$ (maximum $c_s^2=3.103$ on 52% of the $(t,k)$ grid). We prove a generalized theorem, $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$, which turns the strict ekpyrotic-field pathway (B1, bound $1+2\sqrt2/3=1.943$) and the $f(\phi_c)$ extension (B2) into no-go results, and identifies the Adams sign $P_{XX}>0$ as the only way out. An explicit escape, B1+K (non-canonical ekpyrotic field plus a direct coupling), has $c_s^2\in[0.097,1)$ at every point of $8001\times121$ and $16001\times241$ grids ($\min(1-c_s^2)=2.60\times10^{-44}$), $G_S,F_S,\hat\Delta>0$, analytic cubic and quartic vertices without tuning (principal parts $\le4.5\times10^{-46}$), $E_{B,\max}=1.24\times10^{16}$ GeV, regular minimal-matter perturbations, $f_{\rm NL}^{\rm equil}=-1.98$, and a 20-cycle bounded ekpyrotic plug-in with Friedmann constraint $\le3.4\times10^{-12}$. The price is a cold bounce with delayed reheating ($T_{\rm rh}\le\Lambda_{\min}$) and BGV past-incompleteness of the Regime B cycle ($\lambda_{\rm past}=1.29\times10^{49}$ s). We state precisely which results are theorems, verified constructions, exact-jet numerical evidence and conditional assumptions.

## 1. Introduction and Methodology

The research programme asks whether a non-identical cyclic cosmology (no first cause, no external observer) can be built so that every step is checked against data rather than against internal consistency alone. Earlier phases fixed the framework and a register of eleven open bottlenecks (OH-1 to OH-11). Phase 3B (missions M6 to M11) attacks the cosmological ones, OH-7, OH-9 and OH-10, with exact derivations and high-precision numerics. This paper assembles those results into one document and keeps the evidential status of each statement explicit.

**Judging criteria.** Every construction is confronted with the 2026 benchmark table (Planck 2018 [1, 2], ACT DR6 P-ACT-LB 2025 [3, 4], BICEP/Keck BK18 [5, 6], MICROSCOPE [7], Cassini [8] and lunar laser ranging, GW170817 [9, 10], BBN and pulsar-timing bounds [11, 12], and the forecast sensitivities of Simons Observatory, LiteBIRD and SPHEREx). Quantities are compared through $z=(\text{prediction}-\text{observation})/\sigma_{\rm obs}$. The benchmark numbers used here are parsed from the table, not retyped, and agree with the constants stored in the M7 run.

**Evidence classes.** Each result carries one tag:

- **[PROVEN THEOREM]** a proven theorem: a symbolic derivation whose residual is exactly zero in SymPy;
- **[VERIFIED CONSTRUCTION]** a verified construction: a numerical or semi-analytic construction cross-checked at 50 digits (covariant finite differences with Richardson extrapolation), by two independent integrators (DOP853 and Radau) and on doubled grids;
- **[EXACT-JET NUMERICAL EVIDENCE]** exact-jet numerical evidence: exact rational background jets evaluated at 120 digits over a finite scan, which is evidence and not a symbolic proof;
- **[CONDITIONAL ASSUMPTION]** a conditional assumption, and **[OPEN LIMIT]** an open limit (Section 8).

**Conventions.** Metric signature (-,+,+,+), $X\equiv g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi<0$ for timelike gradients, units $t_B=1$ and $M_{\rm Pl,red}=1$ with $M_{\rm Pl,red}=2.4353\times10^{18}$ GeV (identical in all missions, checked). The bounce scale enters through $\mu=M/H_B=(\sqrt3/2)(M/E_B)^2$. For a k-essence scalar $P(X)$ the SymPy derivation gives $\rho+p=2XP_X$ (a specification written as $-2XP_X$ carries the opposite sign in this signature), $c^2=P_X/(P_X+2XP_{XX})$ and $c^2\le1\Leftrightarrow P_{XX}\ge0$ for $P_X<0$, $X<0$.

**Verification stack.** (a) covariant-to-ADM identities of the full Lagrangians at 40 digits on generic finite-amplitude metrics (residuals $1.4\times10^{-40}$ and $7.2\times10^{-43}$); (b) covariant 50-digit finite differences of $S^{(2)}$, $S^{(3)}$, $S^{(4)}$ with Richardson extrapolation against the SymPy vertices; (c) $\hat\Delta>0$ and principal-part audits at the singular instants; (d) DOP853 against Radau and 1x against 2x grids everywhere; (e) 24 cross-mission consistency checks on shared quantities (Appendix B).

## 2. Planckian Polymer Bounces (OH-7 and OH-9; missions M6 and M7)

Loop-quantum-cosmology bounces [13] embedded in ekpyrotic and cyclic scenarios [14, 15] are the Planck-scale benchmark of this section; the Borde-Guth-Vilenkin theorem [16] frames the question of past completeness that returns in Section 6.

### 2.1 Macroscopic Janus polymer Bianchi IX

**[VERIFIED CONSTRUCTION]** M6 integrates polymer Bianchi IX cycles (22 ensembles, $\gamma=0.2375$, a 1.4 h production run). Shear grows by a median $\Delta\ln R=1.96$ per cycle at $M_r=10^5$ and 2.75 at $M_r=10^{12}$. The CMB anisotropy requirement $|\beta|<4.5\times10^{-9}$ is missed by the cycles' median $|\beta|=0.207$ and by every threshold-scan setting, by factors 76 to $2.2\times10^{8}$. A flat universe today ($\Omega_K=0.0007\pm0.0019$) needs a curvature radius above 79.9 Gpc, i.e. $M_r\gtrsim10^{123.2}$, whereas the largest simulated closed universe ($M_r=1\times10^{30}$) recollapses at $T=1.48\times10^{11}$ GeV.

**[VERIFIED CONSTRUCTION]** With a sharp tensor cutoff, one bounce at the polymer scale gives $\Omega_{\rm GW}h^2=1.47\times10^{-6}$ and $N_{\rm eff}=3.306$ ($z=1.86$ for Planck, $z=3.43$ for P-ACT-LB); the exact power-law scalar tilts of the contracting phases are blue ($n_s=4.00$, 3.00, 3.286 for stiff, radiation and $c=4$ ekpyrotic contraction; $z=680$ against P-ACT-LB for the last). A second, entropic field is therefore required to reach $n_s\simeq0.97$ (OH-11).

### 2.2 Exact smooth-bounce gravitational waves

**[VERIFIED CONSTRUCTION]** M7 solves the tensor mode equation exactly on four smooth bounce backgrounds (BG-1: radiation-like, BG-2, BG-3: ekpyrotic to radiation, BG-4: DHOST-like), with Wronskian violations below $6.4\times10^{-12}$ and DOP853 against Radau agreement to $7.9\times10^{-11}$. The sharp-cutoff spectrum of M6, $n=n_{\rm IR}/x^2$ for $x<1/2$, underestimates the exact integrated spectrum by factors 46.5 (BG-1), 110.8 (BG-2) and 315.4 (BG-3); the peak of $x^4n$ lies at $x=1.39$, 2.62, 5.50, above the sharp-cutoff edge (Figure 1a). The ultraviolet tail is exponential with the closed-form Stokes constant $\kappa=4\sqrt\pi\,\Gamma(3/4)/\Gamma(1/4)=2.396$ for BG-1 (the measured slope agrees within 3%). At the LQC bounce scale ($\gamma=0.2375$, $E_B=9.77\times10^{18}$ GeV) the exact spectrum gives $\Omega_{\rm GW}h^2=6.83\times10^{-5}$, $\Delta N_{\rm eff}=12.2$, 55.4 times the BBN ceiling ($z=72$ against Planck). Smoothing the bounce does not help.

![(a) Exact smooth-bounce tensor spectra (BG-1, BG-2, BG-3) at the LQC scale against the sharp-cutoff formula of M6, with the BBN ceiling, the peaks of $x^4n$ and the Stokes tail of BG-1. (b) Semiclassical back-reaction (Picard iteration): converged for $\epsilon\le0.5$, not converged at $\epsilon=1$, divergent for $\epsilon\ge2$; LQC sits at $\epsilon=56.1$ and $86.2$.](figures/fig1_lqc_gw_and_backreaction.png)

### 2.3 Back-reaction and the sub-Planckian bound

**[VERIFIED CONSTRUCTION]** The Picard iteration for the self-consistent tensor energy density converges for $\epsilon=H_{\rm cl}^2/M^2\in\{0.01, 0.1, 0.5\}$ (back-reaction shift of $r_{\rm GW}(0)$ of $2.0\times10^{-3}$ at $\epsilon=0.01$), is not converged at $\epsilon=1$ and runs away for $\epsilon\ge2$. The LQC bounce lies deep in the runaway region ($\epsilon=56.1$ and $86.2$ for $\gamma=0.274$ and $0.2375$; nonlinearity parameter $\epsilon_{\rm nl}=6.5$ and $8.0$). Requiring a perturbative primordial tensor spectrum ($P_T\le10^{-2}$) bounds the effective bounce scale by $E_B\lesssim1.09\times10^{18}$ GeV (BG-1; the other backgrounds are lower), and the converged iteration reaches $E_B=2.70\times10^{18}$ GeV at $\epsilon=0.5$. A DHOST-type effective bounce at $E_B=10^{15}$ GeV gives $\Omega_{\rm GW}h^2=7.51\times10^{-21}$, far below the ceiling. **Conclusion:** a Planck-scale polymer bounce is falsified by the BBN budget and by the loss of control of back-reaction; viable constructions are sub-Planckian effective-field-theory bounces.

## 3. Sub-Planckian Covariant DHOST Class Ia (OH-10; missions M8 and M9)

DHOST theories [17], restricted by the gravitational-wave decay constraint [18], provide the covariant framework for the sub-Planckian bounce.

### 3.1 Covariant action, tensor sector, necessity of the $\gamma$-crossing

**[PROVEN THEOREM]** The explicit covariant DHOST Ia action $f(\phi,X)R+P(\phi,X)+Q(\phi,X)\Box\phi+\sum_iA_iL_i$ with $A_1=A_2=A_3=0$ has $c_T^2=f/(f-A_1X)=1$ identically and $\alpha_H+2\beta_1=0$ (derived effective-field-theory map, residual 0), so GW170817 and the graviton-decay bound are satisfied for all times and all $X$. **[PROVEN THEOREM]** Its unitary-gauge reduction reproduces the covariant action up to a total derivative (40-digit check on generic finite-amplitude metrics). **[PROVEN THEOREM]** A DHOST Ia bounce that is stable for all $t$ requires a crossing of $\gamma\equiv\Theta/\dots=0$ at $t_\gamma=-0.5742$ (in units $t_B=1$): the crossing can be moved but not removed, and the constraint solutions develop simple poles there.

### 3.2 Cubic vertex: a removable pole

**[VERIFIED CONSTRUCTION]** The minimal cubic action has a nonremovable-looking residual after integration by parts at $t_\gamma$ of $6.80\times10^{-3}$ (equilateral; $8.95\times10^{-3}$ over all shapes). One tuned function, $P_{XXX}(t_\gamma)=0.3985$ together with its first two derivatives, reduces it to $1.81\times10^{-49}$ (equilateral) and $5.26\times10^{-49}$ (all shapes): the cubic vertex becomes regular. The covariant finite-difference checks of $S^{(2)}$ and $S^{(3)}$ agree with the SymPy vertices to $5.9\times10^{-16}$-$1.2\times10^{-12}$ and $1.9\times10^{-7}$-$3.9\times10^{-6}$. The cubic strong-coupling scale limits the bounce energy to $E_{B,\max}^{(3)}=1.44\times10^{15}$ GeV (criterion $\Lambda_{\rm sc}\ge10H_B$ in the bounce region). The entropic conversion module gives $f_{\rm NL}^{\rm local}=-1.25$ for complete conversion, and stays within the 2$\sigma$ Planck window for conversion fractions $r\ge0.113$.

### 3.3 Quartic obstruction

**[VERIFIED CONSTRUCTION]** At fourth order the pole at $t_\gamma$ cannot be removed. In the $\zeta_n$ basis, integration by parts alone leaves $4.2\times10^{-3}$; adding the quartic functions $P_{XXXX}$, $f_{XXXX}$ and $Q_{XXXX}$, in either basis and for the set of three independent quadrilateral shapes, leaves a residual that never falls below $1.77\times10^{-7}$ (Figure 2a). A single shape $Q_1$ alone can be cleared to $2\times10^{-46}$ in the $\zeta_n$ basis, but no choice of free functions clears all three shapes: the obstruction is a statement about the shape-independent vertex, and it is numerical (rank and residual analysis), not a symbolic theorem. The covariant 50-digit check of $S^{(4)}$ agrees with the formula to $1.4\times10^{-18}$. The practical consequence is that the tuned DHOST bounce has no consistent effective-field-theory window at the bounce: the quartic strong-coupling scale collapses near $t_\gamma$ (Figure 4a).

### 3.4 Minimal matter coupling

**[VERIFIED CONSTRUCTION]** For a minimally coupled test fluid ($w=1/3$ and $1/15$), the comoving density contrast has a simple pole at $t_\gamma$, $\Delta\times\delta\to-34.32$ with local order 1.0000; the Bardeen potentials $\Phi$ and $\Psi$ have poles of order 1.0000 with opposite residues, while the Weyl combination $\Phi+\Psi$ stays regular (order $3.7\times10^{-11}$). Coupling the matter to $X$ through $C=e^{-(X+1)}$ removes the pole (order $4.2\times10^{-7}$). Physical matter would have to be non-minimally coupled to the bounce clock; this is the DHOST-specific cost that the cuscuton avoids.

![(a) Residual of the integration-by-parts reduction at $t_\gamma$: cubic action minimal and with the tuned $P_{XXX}$ (blue), quartic action in the $\zeta_n$ and cubic-consistent bases as quartic functions are opened (red, orange); dashed line: quartic floor. (b) Order of the singularity at the bounce of the potentials and density contrast: DHOST minimal matter against the X-coupled case, and the cuscuton (M11).](figures/fig2_dhost_quartic_obstruction.png)

## 4. Zero-DOF Cuscuton and Extended Cuscuton (OH-10; missions M10 and M11)

The cuscuton [19] and its extended version [20] are the zero-DOF candidates examined here.

### 4.1 Standard cuscuton: clock, tensors, superluminality at $H=0$

**[VERIFIED CONSTRUCTION]** The cuscuton field $\phi_c$ has no kinetic term, so it adds no degree of freedom; its constraint fixes $\phi_c$ algebraically and the bounce clock is $\phi_c=t+\pi$ with $\dot\phi_c=1$ along the reconstructed background (no cusp, no $\gamma$-crossing: the constraint determinant $\hat\Delta$ stays positive). The tensor action is exactly Einstein-Hilbert ($c_T=1$, derived to all orders), minimal matter is regular at $t=0$ and at both $\dot H=0$ instants, and the covariant checks of $S^{(2)},S^{(3)},S^{(4)}$ agree to $6.1\times10^{-20}$, $2.0\times10^{-16}$, $6.4\times10^{-16}$. The canonical cuscuton window is $E_{B,\max}^{(3)}=9.90\times10^{15}$ GeV and $E_{B,\max}^{(4)}=1.13\times10^{16}$ GeV.

**[PROVEN THEOREM]** **Superluminality theorem.** With the exact zero-DOF condition derived symbolically, the scalar sound speed at $H=0$ satisfies
$$c_s^2(k\to\infty)-1=\frac{4\dot H}{\mu^2-2\dot H}>0,$$
for every $\mu^2>2\dot H$ (positivity of $\dot\Phi^2$), and $c_s^2(\infty)=2$ at the edge of the stability window. Any bounce has $\dot H>0$ at $H=0$, so the canonical cuscuton bounce, and its extended version with the same zero-DOF structure, is superluminal. **[VERIFIED CONSTRUCTION]** On the $8001\times121$ grid, $0.200\le c_s^2\le3.103$ and 52% of the points (76% for $|t|\le2$) have $c_s^2>1$; the maximum is unchanged on the doubled grid.

### 4.2 Generalized theorem and the Adams sign

The sign condition below is the positivity bound of Adams et al. [21].

**[PROVEN THEOREM]** For any theory $\mathcal L=R/2+P_c(\phi_c,X_c)+P_\Phi(\phi_c,\Phi,X_\Phi)$ with a zero-DOF cuscuton-like $\phi_c$ and no $X_c$-$X_\Phi$ cross coupling or braiding, the exact leading terms at $H\to0$ give
$$c_s^2(k\to\infty,H\to0)=c_\Phi^2\left(1+\frac{4\dot H}{w}\right),\qquad c_\Phi^2=\frac{P_X}{P_X+2XP_{XX}},\quad w=\rho_\Phi+p_\Phi=2XP_X,$$
independent of any coupling to $\phi_c$ (SymPy residual 0; the canonical case reproduces the superluminality theorem). Subluminality at the bounce therefore requires $c_\Phi^2\le w/(w+4\dot H)<1$, i.e. $P_{XX}>0$. **[PROVEN THEOREM]** This is the same sign demanded by positivity of the forward $2\to2$ amplitude (Adams et al. 2006): the amplitude of $c_2X^2$ is $4c_2s^2$ (SymPy), so $P_{XX}(0)>0$ is both a UV-completion condition and the condition for subluminality.

**[PROVEN THEOREM]** **B1 no-go (strict ekpyrotic non-canonical field, $\phi_c$ standard, no coupling).** At $H=0$ one finds $c_s^2(\infty)=c_\Phi^2(w+4\dot H)/w$ and $c_s^2(0)=(6c_\Phi^2\dot H-\mu^2)/(3w)$; eliminating $c_\Phi^2$ gives the identity
$$c_s^2(\infty)=1+\frac{w^2+8\dot H^2}{6\dot Hw}+c_s^2(0)\,\frac{w+4\dot H}{2\dot H},$$
so $c_s^2(0)\ge0$ implies $c_s^2(\infty)\ge1+2\sqrt2/3=1.9428$ for every $c_\Phi^2$ and every $w>0$ (minimum at $w=2.828\,\dot H$, i.e. $\mu^2/\dot H=4.828$). The strict pathway cannot cure superluminality; it can only move the failure to the infrared.

**[PROVEN THEOREM]** **B2 with $G_4=f(\phi_c)$ no-go.** In the unitary gauge the zero-DOF extended cuscuton has a degenerate kinetic matrix ($\beta=-f_1/f_0$) and an auxiliary determinant $-k^4\Theta^2/f_0^2$ with $\Theta=a[2f_0(f_0+f_1)H+(f_0-2f_1)\dot f_0-f_0q_1]$. For $f_1=q_1=0$, $\Theta=2af_0^2\tilde H$, with $\tilde H$ the Hubble rate of the Einstein frame $\tilde g=2fg$. The conformal image is a member of the family above with $\tilde c_\Phi=1$, hence $c_s^2(\infty)=1+4\dot{\tilde H}/\tilde w>1$ at $\tilde H=0$, which every bounce crosses ($c_s^2$ is frame independent).

### 4.3 B2 with $f_X\neq0$: exact-jet evidence

**[EXACT-JET NUMERICAL EVIDENCE]** With $f_X\ne0$ the Einstein-frame image has a cross coupling $C_{110}\,y_c\,\delta X_\Phi$ ($y_c=1+X_c$) and an exact zero-DOF compensator $2C_{110}^2\dot\Phi^2y_c^2$ (rank-1 kinetic matrix verified symbolically; $Z=\zeta-\lambda\pi$ with $\lambda=4C_{110}\dot a/[(4C_{110}+1)a]$). The elimination of the auxiliary mode was then evaluated on exact rational background jets at 120 digits: over 2568 (background, $C_{110}$) points on 4 backgrounds, 368 points are healthy ($G_S,F_S>0$ at $q=10^{-12},1,10^{10}$), the minimum of $c_s^2(\infty,H\to0)$ among them is 2.0151, and the number of healthy and subluminal points is 0 (validation: $C_{110}=0$ reproduces $1+4\dot H/\dot\Phi^2$ exactly). This is a trade-off analogous to the B1 theorem, supported by a finite scan; it is **not** a closed symbolic theorem, and time-dependent $C_{110}(t)$, the $X_c\Phi$ coupling and braiding terms were not scanned.

### 4.4 What the cuscuton does not change

**[CONDITIONAL ASSUMPTION]** The cuscuton constraint mode is elliptic and instantaneous: its formal propagation speed is $c_\pi=\infty$ and no pathway considered here changes that. The statement that this infinite speed carries no information because there is no independent degree of freedom is a physical assumption, not a computed result. The sound speed that is controlled in this paper is that of the single dynamical mode.

## 5. Explicit Subluminal Escape: the B1+K Model (mission M11)

### 5.1 Covariant action

**[PROVEN THEOREM]** The escape is
$$S=\int d^4x\sqrt{-g}\Big[\tfrac R2-\mu^2(\phi_c)\sqrt{-X_c}-V_c(\phi_c)-\tfrac{X_\Phi}2-V_{\rm ek}(\Phi)+\tfrac{\beta(\Phi)}2\big(X_\Phi+\Psi(\Phi)\big)^2-\tfrac{\kappa(\phi_c)}2\big(\Phi-\bar\Phi(\phi_c)\big)^2\Big],$$
with $\Psi=\dot{\bar\Phi}^2$ along the background, $\beta=(1/c_\Phi^2-1)/(4\dot{\bar\Phi}^2)\ge0$ (over the whole integration range $\beta\in[0,1.346]$: the Adams sign) and $\kappa=-\mathcal K/\dot{\bar\Phi}^2$ with $\mathcal K\equiv P_{\phi\phi}$ ($\mathcal K\in[0,6.0]$). Both new terms are quadratic in quantities that vanish on the background, so all first variations vanish (symbolic) and the background is exactly that of the canonical cuscuton bounce (40-digit residuals $\le3.5\times10^{-41}$ including $t=0$ and both $\dot H=0$ instants). The fiducial profiles are $c_\Phi^2(t)=1-(1-c_{\min})e^{-(t/\tau_c)^2}$ and $\mathcal K(t)=K_0e^{-(t/\tau_k)^2}$ with $c_{\min}=0.3$, $\tau_c=2$, $K_0=6$, $\tau_k=1.5$ ($\min c_\Phi^2=0.300$), so the early (CMB-scale) and late (GR) epochs are canonical: today $\log_{10}(1-c_\Phi^2)=-1.07\times10^{106}$, $\log_{10}\mathcal K=-1.90\times10^{106}$, $\log_{10}\mu^2=-6.68\times10^{106}$. **[PROVEN THEOREM]** The new terms depend only on $(\Phi,X_\Phi,\phi_c)$, so the tensor action stays Einstein-Hilbert and $c_T\equiv1$, $\alpha_H+2\beta_1\equiv0$. **[PROVEN THEOREM]** The covariant-to-ADM identity with the exact inverse metric holds with residuals $1.4\times10^{-40}$ (canonical part) and $7.2\times10^{-43}$ (new terms). The coupling does not change the ultraviolet sound speed (Section 4.2) but is what makes $F_S(k\to0)>0$ possible: the window at $H=0$ is $c_\Phi^2\le w/(w+4\dot H)$ with $\mathcal K$ above an explicit lower bound.

The sign of $\kappa$ is negative ($\mathcal K>0$), so the potential $\tfrac\kappa2(\Phi-\bar\Phi)^2$ is a negative-curvature direction; this direction is not dynamical because $\phi_c$ is a cuscuton and is fixed by the constraint, so no tachyon arises.

### 5.2 Subluminality, stability and robustness

**[VERIFIED CONSTRUCTION]** On the $8001\times121$ and $16001\times241$ grids ($|t|\le20$, $10^{-4}\le k/k_B\le10^2$) the minima are $G_S=2.689$ and $F_S=0.679$, $c_s^2\ge0.0971$, $\hat\Delta/\mu^2\ge0.633$. In the GR tail a direct ratio $F_S/G_S$ in extended precision cannot separate $c_s^2$ from 1 (a fraction 9.1% of the points sit within round-off); the strict statement is therefore made with the cancellation-free closed form of $1-c_s^2=(G_S-F_S)/G_S$, which is positive at every grid point with minimum $2.60\times10^{-44}$ (1x) and $2.60\times10^{-44}$ (2x), zero points with $c_s^2\ge1$, and agreement with 50-digit arithmetic to $6.1\times10^{-15}$. Over $|t|\le6$, $\max c_s^2=0.99991$ (Figure 3a). **[VERIFIED CONSTRUCTION]** The result is not a single tuned point: 34 of 108 configurations of $(c_{\min},\tau_c,K_0,\tau_k)$ pass all criteria (Figure 3b).

![(a) Scalar sound speed $c_s^2(t,k)$ for the canonical cuscuton (M10; superluminal region, maximum 3.103) and for B1+K (M11; subluminal everywhere). (b-i) Lower bound of the strict-B1 theorem, the healthy points of the B2 ($f_X\ne0$) exact-jet scan per background (only per-background minima are stored), and the B1+K maximum. (b-ii) Pass (green) and fail (orange) map of the B1+K parameter window.](figures/fig3_cuscuton_subluminal_escape.png)

### 5.3 Cubic and quartic vertices, regularity, strong coupling

**[VERIFIED CONSTRUCTION]** The covariant 50-digit finite differences (Richardson in $h$ and $h/2$) of $S^{(2)}$, $S^{(3)}$, $S^{(4)}$ agree with the SymPy vertices to $1.5\times10^{-20}$, $5.5\times10^{-17}$ and $3.0\times10^{-16}$ (doubled time nodes: $3.0\times10^{-16}$). The second-order constraint fields were eliminated exactly. The cubic and quartic vertices are analytic at $t=0$ and at both $\dot H=0$ instants with relative principal parts $\le9.6\times10^{-47}$ (cubic) and $\le4.5\times10^{-46}$ (quartic), with no tuned function; the Ward identity for $\zeta=$ const holds to $4.0\times10^{-10}$ (finite-difference limited). The strong-coupling windows are $E_{B,\max}^{(3)}=1.24\times10^{16}$ GeV and $E_{B,\max}^{(4)}=1.32\times10^{16}$ GeV (doubled grid: $1.24\times10^{16}$ and $1.32\times10^{16}$), above the canonical cuscuton values $9.90\times10^{15}$ and $1.13\times10^{16}$ GeV. At $E_B=10^{15}$ GeV, $\Lambda_{\min}=1.67\times10^{13}$ GeV and $T_b/\Lambda_{\min}=24.6$ (Figure 4).

![(a) Strong-coupling scales $\Lambda^{(3)}(t)/H_B$ and $\Lambda^{(4)}(t)/H_B$ at $E_B=10^{16}$ GeV for the tuned DHOST Ia bounce (M8, M9), the canonical cuscuton (M10) and B1+K (M11; M10 and M11 are sampled at 13 times), against $10H_B$ and $10|H|$. (b) Surviving $E_B$ windows, minimum scale $\Lambda_{\min}(E_B)$, hot-bounce temperature $T_b(E_B)$, the cold-bounce ceiling, $T_c^{\rm EW}=159.5$ GeV and $v_{\rm PTA,max}=6.89\times10^{13}$ GeV.](figures/fig4_strong_coupling_eb_window.png)

### 5.4 Matter, non-Gaussianity and transfers

**[VERIFIED CONSTRUCTION]** Minimal matter ($w=1/3$ and $1/15$, $k=1$ and $0.01$) is REGULAR at $t=0$ and at both $\dot H=0$ instants (local order $-2.9\times10^{-7}$, DOP853 and Radau agree); $\max|\Phi+\Psi|=3.42$ for $k=1$ with all potentials finite. **[VERIFIED CONSTRUCTION]** The absolute in-in $f_{\rm NL}^{\rm equil}$ (boundary terms included, DOP853, Radau, $2\times$ quadrature) for the super-horizon mode $\kappa=0.003$ is $-1.461$ at $t_e=20$ and extrapolates to $f_\infty=-1.975$ ($z=0.51$ against Planck); $\max|f_{\rm NL}|\sqrt{P_\zeta}=3.8\times10^{-3}$ at $E_{B,\max}$, so the expansion is perturbative. The bounce-scale mode $\kappa=1$ has $f_{\rm NL}^{\rm equil}=-357.8$ at $t_e=20$ and still evolves with $t_e$; it is not an observable (the modes that re-enter after the bounce are far from CMB scales). The curvature transfer is $T_\zeta-1\propto k^2$ (slope 2.00) and the entropic spectator keeps its tilt, $n_s=0.9743$ and 0.9649; the tilt is an input of the entropic module ($\kappa_\chi$ is fitted), not a prediction, and the conversion gives $f_{\rm NL}^{\rm local}=-1.25$.

## 6. Bounded Cyclic Ekpyrotic Integration and the BGV-Dilution Trade-Off (OH-7; missions M9 and M11)

Ekpyrotic contraction [14] in a cyclic setting [15] is integrated over many cycles; the Borde-Guth-Vilenkin theorem [16] governs the past completeness of the resulting expansion history.

**[VERIFIED CONSTRUCTION]** The bounce module is inserted into the bounded ekpyrotic cycle and integrated for 20 cycles. At $E_B=10^{15}$ GeV (delayed reheating to $T_{\rm rh}=4.99\times10^{12}$ GeV) each cycle has $\Delta N_{\rm cyc}=57.9176$ e-folds (cycle-to-cycle spread $1.4\times10^{-12}$), a contraction phase with $\ln(aH)$ growth 100.5 and shear suppression $\ln\Omega_\sigma=-143.8$, a period of 207.6 Gyr and a Hamiltonian constraint $\le7.5\times10^{-12}$ (at $10^{14}$ GeV: $\Delta N_{\rm cyc}=56.5920$). These numbers are identical in M9, M10 and M11 (same $a(t)$; Appendix B). Because $T_b/\Lambda_{\min}=24.6>1$ the bounce cannot be hot: the construction is a **cold bounce with delayed reheating**, and the reheating temperature must stay below the strong-coupling floor ($T_{\rm rh}/\Lambda_{\min}=0.299$ at $10^{15}$ GeV).

**[VERIFIED CONSTRUCTION]** **Plug-in of B1+K.** The full nonlinear $(a,\Phi,\phi_c)$ system of B1+K (minisuperspace equations derived with SymPy) was integrated through the bounce with the cuscuton constraint solved algebraically at every step (the constraint $3H\mu^2=V_c'+\partial_\phi V_{\rm int}$ is not integrated, because integrating its derivative lets round-off grow as $e^{(t/\tau_k)^2}$ after the bounce). For all 20 cycles with their actual entry states and for 7 stress tests with shear and radiation fractions up to 0.3, the bounce proceeds, $\dot\phi_c\in[0.9589,1.0237]>0$ (no cusp), the physical clock branch is kept (no fold, the clock denominator never changes sign), and the Friedmann constraint stays at or below $3.4\times10^{-12}$ (DOP853, rtol $10^{-14}$) and $6.8\times10^{-14}$ (Radau); the two integrators agree on $\Delta\ln a$ to $3.5\times10^{-13}$. The canonical cuscuton plug-in of M10 reached $1.19\times10^{-11}$ with Radau, above the $10^{-11}$ target, a numerical limitation of that implementation (Figure 5a).

**[VERIFIED CONSTRUCTION]** **Regime A against Regime B.** If the cycle has $\Delta N_{\rm cyc}=0$ (Regime A), Tolman radiation and stimulated gravitational-wave growth destroy the bounce after $m=25$ cycles at $E_B=10^{15}$ GeV (7 at $10^{14}$ GeV). With net expansion $\Delta N_{\rm cyc}>0$ (Regime B) the accumulated spectrum converges to a steady state, $\Omega_{\rm GW}^\infty h^2=1.26\times10^{-18}$ for $\Delta N_{\rm cyc}\ge\Delta N_{\min}=0.416$ (GW part 0.220, Tolman part 0.416; at $10^{14}$ GeV: 0.755), far below the BBN ceiling.

**[VERIFIED CONSTRUCTION]** **BGV price.** Net expansion makes the average Hubble rate positive, $\lambda_{\rm past}=\Delta\lambda_{\rm cycle}/(1-e^{-\Delta N_{\rm cyc}})$: the past null affine length is finite, $\lambda_{\rm past}=1.29\times10^{49}$ s at the actual $\Delta N_{\rm cyc}$ and $3.79\times10^{49}$ s at $\Delta N_{\min}$ (Figure 5b). The Regime B cycle is therefore past-incomplete in the sense of Borde-Guth-Vilenkin; the proper time into the past is infinite but the geodesics are not complete. This is a price of the construction, not an unresolved numerical issue.

![(a) B1+K plug-in through the bounce: $\dot\phi_c(t)$ and the Friedmann constraint for no stress and for shear and radiation up to $0.3$ (DOP853). (b) At $E_B=10^{15}$ GeV: Regime A growth of the stimulated spectrum and destruction of the bounce; Regime B steady-state $\Omega_{\rm GW}^\infty h^2$ against $\Delta N_{\rm cyc}$ with $\Delta N_{\min}$ and the BBN ceiling; BGV affine length $\lambda_{\rm past}(\Delta N_{\rm cyc})$.](figures/fig5_cyclic_regime_and_bgv.png)

## 7. Grand Observational Confrontation (2026) and Decisive Future Tests

### 7.1 Four-way comparison

The table compares the four constructions on the quantities that decided each audit. M10 and M11 share the same bounce module and cyclic embedding, so their cyclic numbers coincide.

| Item | LQC (M6/M7) | DHOST Ia (M8/M9) | Canonical cuscuton (M10) | B1+K (M11) |
|---|---|---|---|---|
| bounce mechanism | quantum geometry (holonomy), rho <= rho_c | DHOST Ia, NEC violation via P(X), gamma-crossing (Theta~ = 0) | cuscuton (0 DOF, s_c = -1) + ekpyrotic Phi, no gamma-crossing | cuscuton (0 DOF) + ekpyrotic Phi with c_Phi^2 = 0.3 at the bounce + kappa(phi_c)(Phi - Phibar(phi_c))^2 |
| bounce scale E_B | 9.766e+18 GeV (gamma = 0.2375), 8.773e+18 (0.274) | free (EFT) | free (EFT) | free (EFT) |
| constraint pole (gamma-crossing) | n/a | YES (simple pole of delta N at t_gamma) | NO (min Dhat = 1.465e-07 > 0) | NO (min Dhat/mu2 = 6.332e-01 > 0) |
| c_s^2 range | 1 (tensor test fields) | 1 (M2a/M9 module, by construction) | [0.1998, 3.1029] (superluminal; > 1 unavoidable at H = 0) | [0.0971, 1 - 2.60e-44] (subluminal at every grid point) |
| S3 at the bounce | n/a | poles at t_gamma, removable by P_XXX tuning (M8) | analytic (no tuning) | analytic (principal part <= 9.6e-47, no tuning) |
| S4 at the bounce | n/a | poles NOT removable (residual 1.8e-7): QUARTIC NO-GO | analytic (no tuning) | analytic (principal part <= 4.5e-46, no tuning) |
| E_B,max (Lambda >= 10 H_B, bounce region) | n/a (Planck-scale; EFT invalid: rho_GW^ren ~ rho_c) | 1.436e+15 GeV (cubic, M8); 0 with quartic pole (M9) | 9.901e+15 (cubic), 1.135e+16 GeV (quartic) | 1.238e+16 (cubic), 1.317e+16 GeV (quartic) |
| minimal matter coupling (w = 1/3, 1/15) | regular (GR-like matter) | DIVERGENT (simple pole) (Delta simple pole at t_gamma) | REGULAR | REGULAR |
| f_NL^equil (super-horizon kappa = 0.003, t_e -> infinity) | n/a | +29.918 | -2.1892 | -1.9755 |
| Omega_GW h^2 (one bounce) | 6.829e-05 (FALSIFIED, BBN x55) | 1.257e-18 (E_B = 1e15) | 1.257e-18 (E_B = 1e15, same a(t)) | 1.257e-18 (E_B = 1e15, same a(t)) |
| cyclic dN_cyc (E_B = 1e15) | Janus/shear runaway (M6) | 57.917605 | 57.917605 | 57.917605 |
| BGV | past-complete only on shear-runaway wing | past-incomplete (Regime B) | past-incomplete (Regime B) | past-incomplete (Regime B) |
| verdict | FALSIFIED (Omega_GW, N_eff) + NO-GO (back-reaction) | QUARTIC STRONG-COUPLING NO-GO | CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes | SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling kappa(phi_c)(Phi - Phibar(phi_c))^2) passes every criterion; strict B1 and B2[f(phi_c)] are NO-GO theorems |

### 7.2 Scorecard

The full machine-generated scorecard of the final model (B1+K, M11) follows. Status PASS means consistent with the benchmark or the stated criterion; FALSIFIED rows are the no-go results and the Regime A failure; CONDITIONAL rows are the price paid in Section 6.

| Category | Quantity | Prediction | Observation / criterion | z | Status |
|---|---|---|---|---|---|
| theory | ghost-free: min G_S over t in [-20,20], k/k_B in [1e-4,1e2] | 2.689 | > 0 |  | PASS |
| theory | gradient-stable: min F_S | 0.6794 | > 0 |  | PASS |
| theory | max c_s^2 (scalar sound speed squared) | 1 - 2.604e-44 | <= 1 (causal/positivity, UV completion) |  | PASS |
| theory | constraint determinant Dhat (gamma-crossing analogue) | 0.6332 | > 0 for all t, k |  | PASS |
| theory | S3 principal parts at t = 0 and Hdot = 0 | 9.608e-47 | 0 (no pole) |  | PASS |
| theory | S4 principal parts at t = 0 and Hdot = 0 | 4.451e-46 | 0 (no pole) |  | PASS |
| strong coupling | E_B,max^(3) (min_{∣t∣<=2} Lambda^(3) >= 10 H_B) | 1.238e+16 | E_B window |  | INFO |
| strong coupling | E_B,max^(4) | 1.317e+16 | E_B window |  | INFO |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV (hot bounce allowed iff <= 1) | 77.86 | <= 1 for a hot bounce |  | CONDITIONAL |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV (hot bounce allowed iff <= 1) | 24.62 | <= 1 for a hot bounce |  | CONDITIONAL |
| strong coupling | T_b/Lambda_min at E_B = 1e+16 GeV (hot bounce allowed iff <= 1) | 7.787 | <= 1 for a hot bounce |  | CONDITIONAL |
| matter coupling | minimal test fluid m=2,k=1: Delta at t = 0, Hdot = 0 | 3.81e-06 | finite (order 0) |  | PASS |
| matter coupling | minimal test fluid m=8,k=1: Delta at t = 0, Hdot = 0 | 1.876e-05 | finite (order 0) |  | PASS |
| matter coupling | minimal test fluid m=2,k=0.01: Delta at t = 0, Hdot = 0 | 1.237e-06 | finite (order 0) |  | PASS |
| matter coupling | minimal test fluid m=8,k=0.01: Delta at t = 0, Hdot = 0 | 9.75e-06 | finite (order 0) |  | PASS |
| matter coupling | Weyl ~ Phi + Psi (k=1), max over t | 3.416 | finite |  | PASS |
| matter coupling | Weyl ~ Phi + Psi (k=0.01), max over t | 85.12 | finite |  | PASS |
| CMB | n_s (entropic chi, kappa for 0.9743) vs P-ACT-LB | 0.9743 | 0.9743+-0.0034 | -0.00 | PASS |
| CMB | n_s (entropic chi, kappa for 0.9649) vs Planck 2018 | 0.9649 | 0.9649+-0.0042 | -0.00 | PASS |
| CMB | f_NL^local (entropic conversion C2, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | PASS |
| CMB | f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> infinity) | -1.975 | -26+-47 | +0.51 | PASS |
| theory | perturbativity max ∣f_NL∣ sqrt(P_zeta) (E_B,max) | 0.003825 | << 1 |  | PASS |
| GW170817 | c_T - 1 | 0 | (-3e-15, +7e-16) |  | PASS |
| Cassini/LLR/MICROSCOPE | log10 bound on G_eff/G_N - 1, gamma-1, beta-1 today | -6.678e+106 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 |  | PASS |
| cycles | dN_cyc (E_B = 1e+14) | 56.59 | > 0 (Regime B) |  | PASS |
| cycles | ln(aH) growth per contraction (E_B = 1e+14) | 96.51 | >= 60 |  | PASS |
| cycles | T_rh / Lambda_min (E_B = 1e+14) | 0.2843 | <= 1 |  | PASS |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+14) | 9.404e+08 | >> 4 |  | PASS |
| cycles | dN_cyc (E_B = 1e+15) | 57.92 | > 0 (Regime B) |  | PASS |
| cycles | ln(aH) growth per contraction (E_B = 1e+15) | 100.5 | >= 60 |  | PASS |
| cycles | T_rh / Lambda_min (E_B = 1e+15) | 0.2992 | <= 1 |  | PASS |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+15) | 3.13e+10 | >> 4 |  | PASS |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+14, 20 cycles + stress) | 2.789e-12 | < 1e-11 |  | PASS |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+14) | 6.769e-14 | < 1e-11 |  | PASS |
| cycles | phi_c' range through every bounce (E_B = 1e+14) | 0.9589 | > 0 (no cusp) |  | PASS |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+15, 20 cycles + stress) | 3.377e-12 | < 1e-11 |  | PASS |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+15) | 6.769e-14 | < 1e-11 |  | PASS |
| cycles | phi_c' range through every bounce (E_B = 1e+15) | 0.9589 | > 0 (no cusp) |  | PASS |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 |  | PASS |
| BBN/N_eff | Regime B Omega_GW h^2 after m = infinity (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 |  | PASS |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> infinity |  | FALSIFIED |
| BGV | lambda_past (E_B = 1e+14) | 1.923e+48 | finite => past-incomplete |  | CONDITIONAL |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 |  | PASS |
| BBN/N_eff | Regime B Omega_GW h^2 after m = infinity (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 |  | PASS |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 25 | bounce must survive m -> infinity |  | FALSIFIED |
| BGV | lambda_past (E_B = 1e+15) | 1.288e+49 | finite => past-incomplete |  | CONDITIONAL |
| CMB | r_0.05 (current + relic tensors) | 5.141e-62 | < 0.036 (BK18) |  | PASS |
| theory | fraction of (t, k) with c_s^2 >= 1 (resolved closed form) | 0 | 0 |  | PASS |
| theory | Adams et al. positivity sign: P_XX(Phi) = beta >= 0 on the bounce | 0 | >= 0 |  | PASS |
| theory | cuscuton constraint mode speed c_pi | infinite | (no propagating pi) |  | INFO |
| theory | strict B1 (P_Phi(Phi, X_Phi) + standard cuscuton) | 2*sqrt(2)/3 + 1 | c_s^2(UV, H=0) >= this |  | FALSIFIED |
| theory | B2 with G4 = f(phi_c) | 1 + 4 Hdot~/w~ | > 1 at H~ = 0 |  | FALSIFIED |

Counts: 40 PASS, 4 FALSIFIED, 0 PATHOLOGY, 0 TENSION, 5 CONDITIONAL, 3 INFO out of 52 rows. Of the four FALSIFIED rows, two are the no-go theorems for B1 and B2 ($f(\phi_c)$) that motivate the escape, and two are the Regime A failure at $E_B=10^{14}$ and $10^{15}$ GeV that selects Regime B.

### 7.3 z-scores against the 2026 table

| Observable | Model | Prediction | z | Status | Note |
|---|---|---|---|---|---|
| n_s (P-ACT-LB) | B1+K (M11) | 0.9743 | -0.00 | FIT | kappa fitted: input, not a prediction |
| n_s (Planck 2018) | B1+K (M11) | 0.9649 | -0.00 | FIT | kappa fitted: input, not a prediction |
| alpha_s (P-ACT-LB) | B1+K (M11) | 0 | -1.19 | PASS | exact power law in the entropic module |
| alpha_s (Planck 2018) | B1+K (M11) | 0 | +0.67 | PASS | exact power law in the entropic module |
| f_NL^local | DHOST Ia (M8/M9) | -1.25 | -0.07 | PASS | entropic conversion, r -> 1 |
| f_NL^local | canonical cuscuton (M10) | -1.25 | -0.07 | PASS | entropic conversion, r -> 1 |
| f_NL^local | B1+K (M11) | -1.25 | -0.07 | PASS | entropic conversion, r -> 1 |
| f_NL^equil (super-horizon) | DHOST Ia (M9) | 29.92 | +1.19 | PASS |  |
| f_NL^equil (super-horizon) | canonical cuscuton (M10) | -2.189 | +0.51 | PASS |  |
| f_NL^equil (super-horizon) | B1+K (M11) | -1.975 | +0.51 | PASS |  |
| N_eff (Planck 2018) | LQC gamma=0.2375 (M7) | 15.24 | +72.05 | FALSIFIED |  |
| N_eff (P-ACT-LB 2025) | LQC gamma=0.2375 (M7) | 15.24 | +95.22 | FALSIFIED |  |
| N_eff (Planck 2018) | DHOST Ia (M9) | 3.044 | +0.32 | PASS | Regime B, E_B = 1e15 GeV, one bounce |
| N_eff (P-ACT-LB 2025) | DHOST Ia (M9) | 3.044 | +1.42 | PASS | Regime B, E_B = 1e15 GeV, one bounce |
| N_eff (Planck 2018) | canonical cuscuton (M10) | 3.044 | +0.32 | PASS | Regime B, E_B = 1e15 GeV, one bounce |
| N_eff (P-ACT-LB 2025) | canonical cuscuton (M10) | 3.044 | +1.42 | PASS | Regime B, E_B = 1e15 GeV, one bounce |
| N_eff (Planck 2018) | B1+K (M11) | 3.044 | +0.32 | PASS | Regime B, E_B = 1e15 GeV, one bounce |
| N_eff (P-ACT-LB 2025) | B1+K (M11) | 3.044 | +1.42 | PASS | Regime B, E_B = 1e15 GeV, one bounce |
| PPN gamma - 1 | B1+K (M11) | 0 | -0.91 | PASS | deviation <= mu^2(t0) = 10^-6.678e+106 |
| PPN beta - 1 | B1+K (M11) | 0 | +0.53 | PASS | deviation <= mu^2(t0) |
| WEP eta | B1+K (M11) | 0 | +0.55 | PASS | minimal matter coupling: eta = 0 identically |

The values $n_s=0.9743$ and $0.9649$ are inputs ($\kappa_\chi$ is fitted) and are marked FIT; they are not predictions. The PPN and WEP rows predict $0$ (the GR value), because the deviations are bounded by $\mu^2(t_0)$, of order $10^{-6.7\times10^{106}}$, and matter is minimally coupled; against the measured central values this gives $z=-0.91$, $z=0.53$ and $z=0.55$ for $\gamma-1$, $\beta-1$ and $\eta$. $N_{\rm eff}$ for the sub-Planckian cyclic construction is $3.044$ plus a negligible $\Delta N_{\rm eff}=2.2\times10^{-13}$.

![(a) $z$-scores of the four constructions against the 2026 benchmarks (open markers: fitted inputs; arrows: off scale, LQC $N_{\rm eff}$). (b) Decisive future tests: the relic tensor-to-scalar ratio $r=5.1\times10^{-62}$ against BK18 and the Simons Observatory/LiteBIRD sensitivity, and $f_{\rm NL}^{\rm local}=-1.25$ against SPHEREx.](figures/fig6_observational_scorecard_2026.png)

### 7.4 Decisive tests

The relic tensor-to-scalar ratio is $r=5.1\times10^{-62}$, a factor $5.1\times10^{-59}$ of the Simons Observatory/LiteBIRD sensitivity $\sigma(r)\sim1\times10^{-3}$: a detection of primordial $B$ modes at $r\gtrsim10^{-3}$ would falsify the entire cyclic family (inflation-like tensor amplitude is not generated). The local non-Gaussianity of the entropic conversion, $f_{\rm NL}^{\rm local}=-1.25$, lies $-2.5$ SPHEREx standard deviations ($\sigma=0.5$) from zero, so a measurement of $|f_{\rm NL}^{\rm local}|\ll1$ or of $|f_{\rm NL}^{\rm local}|\gg1$ at that precision tests the conversion class. Neither test is within current data.

## 8. Claim Scope, Honest Limitations and Roadmap to Phase 4

**What is claimed, by evidence class.**

- **[PROVEN THEOREM]** Proven theorems: the k-essence signs and Adams positivity ($P_{XX}>0\Leftrightarrow c_\Phi^2<1$); the B1 no-go $c_s^2(\infty)\ge1+2\sqrt2/3$; the B2 ($f(\phi_c)$) no-go; the generalized theorem $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$; the superluminality theorem of the canonical and extended cuscuton; the exact zero-DOF conditions; $c_T=1$ and $\alpha_H+2\beta_1=0$ of the DHOST Ia and cuscuton families; the covariant-to-ADM identities. All with SymPy residual 0 (the B1+K covariant identity at 40 digits).
- **[VERIFIED CONSTRUCTION]** Verified constructions: the exact smooth-bounce LQC spectra and back-reaction iteration, the DHOST Ia cubic repair and quartic obstruction (numerical rank and residual), the minimal-matter pole, the B1+K background, quadratic, cubic and quartic actions, strong-coupling windows, in-in $f_{\rm NL}$ and transfers, and the 20-cycle bounded ekpyrotic plug-in, each cross-checked at 50 digits or by two integrators and doubled grids.
- **[EXACT-JET NUMERICAL EVIDENCE]** Exact-jet numerical evidence only: B2 with $f_X\ne0$ (2568 points, 368 healthy, 0 healthy and subluminal). This is not a symbolic theorem, and $C_{110}(t)$, $C_{101}$ and braiding terms are unexplored.

**Conditional assumptions.**

- **[CONDITIONAL ASSUMPTION]** B1+K is outside the strict B1 pathway of the specification: it adds the coupling $\kappa(\phi_c)(\Phi-\bar\Phi(\phi_c))^2$ and a $\phi_c$-dependent $P$. The functions $\Psi(\Phi)$, $\beta(\Phi)$ and $\kappa(\phi_c)$ are obtained by reconstruction from the desired background, as in M8 to M10; no first-principles origin is claimed.
- **[CONDITIONAL ASSUMPTION]** The cuscuton constraint mode has $c_\pi=\infty$ (instantaneous, elliptic). Absence of information transfer is assumed, not derived.
- **[CONDITIONAL ASSUMPTION]** The bounce is cold with delayed reheating, $T_{\rm rh}\le\Lambda_{\min}$, because $T_b/\Lambda_{\min}>1$; a hot bounce is excluded by strong coupling.
- **[CONDITIONAL ASSUMPTION]** Regime B is past-incomplete (BGV, finite $\lambda_{\rm past}$); Regime A is falsified. The price of avoiding the dilution/Tolman destruction of the bounce is BGV incompleteness.
- **[CONDITIONAL ASSUMPTION]** The $n_s$ entries of the scorecard are fits of the entropic spectator ($\kappa_\chi$), and the entropic conversion fraction is an assumption of the module.

**Open limits (not done here).**

- **[OPEN LIMIT]** OH-6: the continuum limit of the 3D lattice; OH-8: unpolarized 3+1D BKL dynamics (only the 1+1D polarized PDE and the plug-in stress tests with shear up to 0.3 exist).
- **[OPEN LIMIT]** A first-principles derivation of B1+K, and the remaining bottlenecks OH-3 (Lorentz universality), OH-4/5 (WEP and spin-2 emergence).
- **[OPEN LIMIT]** A symbolic proof for B2 with $f_X\ne0$; a hot-bounce construction; consistency of the cuscuton as a full effective theory (UV completion respecting the Adams sign).

**Roadmap to Phase 4.** (1) Derive $\Psi(\Phi)$, $\beta(\Phi)$, $\kappa(\phi_c)$ from a UV-motivated action that respects positivity. (2) Symbolic treatment of $f_X\ne0$ and braiding in the generalized family. (3) OH-6 continuum lattice and OH-8 3+1D BKL runs. (4) Confront the construction with the forecast SO/LiteBIRD and SPHEREx data when available.

## 9. Conclusions

Planck-scale polymer bounces are excluded by the BBN budget and back-reaction, and DHOST Ia bounces fail at quartic order, with a minimal-matter pole besides. The zero-DOF cuscuton removes the pole and the quartic obstruction but is superluminal at $H=0$ for the canonical, strict-B1 and $f(\phi_c)$ constructions, by theorems that fix the sign of the cure, $P_{XX}>0$. The B1+K model realizes that cure: $c_s^2<1$ at all 8001$\times$121 and 16001$\times$241 grid points, ghost-free, gradient-stable, analytic cubic and quartic vertices, regular minimal matter, $f_{\rm NL}^{\rm equil}=-1.98$, and a 20-cycle plug-in, passing 12 of 12 specification criteria. The surviving construction is a sub-Planckian, cold-bounce, delayed-reheating, BGV-incomplete cycle with an explicit but reconstructed field content. It is ready to be written as a technical paper within the claim scope above; the main next step is to give B1+K a first-principles origin.


## Appendix A. Conventions, Exact Symbolic Identities and Covariant-to-ADM Checks

**Conventions.** Signature (-,+,+,+); $X<0$ timelike; $t_B=1$, $M_{\rm Pl,red}=1$; $\rho+p=2XP_X$ and $c_\Phi^2=P_X/(P_X+2XP_{XX})$ (SymPy). Unitary-gauge (DHOST, extended cuscuton) and $\Phi$-comoving (cuscuton, B1+K) gauges are used; the Fourier-mode quadratic action is reduced by eliminating the lapse and shift constraints exactly.

**Identities (SymPy residual 0).** (i) $\rho+p=2XP_X$, $c_\Phi^2$ and the forward amplitude $4c_2s^2$; (ii) the DHOST degeneracy $K_{\alpha\alpha}K_{\zeta\zeta}-K_{\alpha\zeta}^2=0$ with $\beta=-f_1/f_0$; (iii) the auxiliary determinant $-k^4\Theta^2/f_0^2$ and $\Theta=2af_0^2\tilde H$ for $f_1=q_1=0$; (iv) the exact zero-DOF conditions (extended cuscuton, B2 and the generalized family: 3 cases, rank-1 kinetic matrix verified); (v) the identity $c_s^2(\infty)=1+(w^2+8\dot H^2)/(6\dot Hw)+c_s^2(0)(w+4\dot H)/(2\dot H)$ and its minimum $1+2\sqrt2/3$; (vi) the generalized theorem (verified: True).

**Covariant-to-ADM checks (40 digits, generic finite-amplitude metric).** DHOST Ia/cuscuton parts: residual $1.4\times10^{-40}$; the two new terms of B1+K with the exact inverse metric: $7.2\times10^{-43}$; the B2 scalar sector with $\delta\Phi\ne0$: $1.1\times10^{-41}$.

**M11 specification criteria.**

| # | Criterion (specification) | Result |
|---|---|---|
| 1 | subluminal | PASS |
| 2 | ghost free | PASS |
| 3 | gradient stable | PASS |
| 4 | positive cs2 | PASS |
| 5 | no gamma crossing | PASS |
| 6 | zero extra dof | PASS |
| 7 | cT one | PASS |
| 8 | S3 S4 regular | PASS |
| 9 | matter regular | PASS |
| 10 | fNL planck | PASS |
| 11 | plugin | PASS |
| 12 | EB window | PASS |

## Appendix B. Convergence, Cross-Checks and Reproducibility

**Cross-mission consistency.** The following shared quantities were checked across missions (all within the stated tolerance; the tolerance is exact identity for quantities computed from the same module):

| Quantity checked across missions | Values | max rel. diff. | tol. |
|---|---|---|---|
| benchmark table vs M7 constants: n_s (Planck) | bench=0.9649; M7=0.9649 | 0.0e+00 | 1e-12 |
| benchmark table vs M7 constants: N_eff (Planck) | bench=2.99; M7=2.99 | 0.0e+00 | 1e-12 |
| benchmark table vs M7 constants: N_eff (P-ACT-LB) | bench=2.86; M7=2.86 | 0.0e+00 | 1e-12 |
| benchmark table vs M7 constants: Delta N_eff (BBN) | bench=0.22; M7=0.22 | 0.0e+00 | 1e-12 |
| I_3 (tensor spectrum integral) | M9=0.030060349; M10=0.030060349; M11=0.030060349 | 0.0e+00 | 1e-12 |
| I_3 grid 60 vs 120 (M9) | 60=0.030060349; 120=0.030058578 | 5.9e-05 | 1e-03 |
| Omega_GW h^2 (one bounce, E_B=1e+14) | M9=2.7611558e-23; M10=2.7611558e-23; M11=2.7611558e-23 | 0.0e+00 | 1e-12 |
| Delta N_cyc (E_B=1e+14) | M9=56.591987; M10=56.591987; M11=56.591987 | 0.0e+00 | 1e-12 |
| lambda_past (E_B=1e+14) | M9=1.9232999e+48; M10=1.9232999e+48; M11=1.9232999e+48 | 0.0e+00 | 1e-12 |
| T_rh (E_B=1e+14) | M9=1.5e+11; M10=1.5e+11; M11=1.5e+11 | 0.0e+00 | 1e-12 |
| Omega_GW h^2 (one bounce, E_B=1e+15) | M9=1.2574985e-18; M10=1.2574985e-18; M11=1.2574985e-18 | 0.0e+00 | 1e-12 |
| Delta N_cyc (E_B=1e+15) | M9=57.917605; M10=57.917605; M11=57.917605 | 0.0e+00 | 1e-12 |
| lambda_past (E_B=1e+15) | M9=1.2875245e+49; M10=1.2875245e+49; M11=1.2875245e+49 | 0.0e+00 | 1e-12 |
| T_rh (E_B=1e+15) | M9=4.9917477e+12; M10=4.9917477e+12; M11=4.9917477e+12 | 0.0e+00 | 1e-12 |
| f_NL^local (entropic conversion, r -> 1) | M8=-1.25; M10=-1.25; M11=-1.25 | 0.0e+00 | 1e-12 |
| n_s after the bounce (target 0.9743) | M10=0.97429707; M11=0.97429707 | 0.0e+00 | 1e-12 |
| n_s after the bounce (target 0.9649) | M10=0.96489707; M11=0.96489707 | 0.0e+00 | 1e-12 |
| n_s after the bounce (target 0.9743), M8 vs M10 (different mode grids) | M8=0.97429833; M10=0.97429707 | 1.3e-06 | 1e-05 |
| relic tensor ratio r (M9 vs M11) | M9=5.1411004e-62; M11=5.1411004e-62 | 0.0e+00 | 1e-12 |
| E_B,max (M8) as used by M9 | M8=1.4363927e+15; M9=1.4363927e+15 | 0.0e+00 | 1e-12 |
| M_Pl,red [GeV] | M7=2.4353232e+18; M8=2.4353232e+18; M10=2.4353232e+18; M11=2.4353232e+18 | 0.0e+00 | 1e-12 |
| exact LQC GW: Omega_GW h^2 gamma=0.2375 (M7 part1 vs part5) | part1=6.8293271e-05; part5=6.8293271e-05 | 0.0e+00 | 1e-12 |
| sharp-cutoff Omega_GW h^2 gamma=0.2375: M6 vs M7 | M6=1.4681117e-06; M7=1.4681117e-06 | 0.0e+00 | 1e-06 |
| c_s^2 max M10 grid 1x vs 2x | 1x=3.1029051; 2x=3.1029097 | 1.5e-06 | 1e-03 |

**Lambda windows (M10 against M11).**

| E_B [GeV] | Lambda_min M10 [GeV] | Lambda_min M11 [GeV] | T_b [GeV] | T_b/Lambda_min (M11) | min L3/H_B (M10) | min L3/H_B (M11) |
|---|---|---|---|---|---|---|
| 1e+11 | 1.492e+07 | 1.668e+07 | 4.108e+10 | 2462.28 | 3146.81 | 3518.54 |
| 1e+12 | 4.718e+08 | 5.276e+08 | 4.108e+11 | 778.64 | 995.11 | 1112.66 |
| 1e+13 | 1.492e+10 | 1.668e+10 | 4.108e+12 | 246.23 | 314.68 | 351.85 |
| 1e+14 | 4.718e+11 | 5.276e+11 | 4.108e+13 | 77.86 | 99.51 | 111.27 |
| 1e+15 | 1.492e+13 | 1.668e+13 | 4.108e+14 | 24.62 | 31.47 | 35.19 |
| 1e+16 | 4.718e+14 | 5.275e+14 | 4.108e+15 | 7.79 | 9.95 | 11.13 |
| 1e+17 | 1.370e+16 | 1.492e+16 | 4.108e+16 | 2.75 | 3.15 | 3.52 |

**B2 exact-jet scan per background.**

| Exact background (seed) | P-dot | H-dot | points | healthy | healthy and subluminal | min c_s^2(UV) over healthy |
|---|---|---|---|---|---|---|
| 1 | 4/7 | 1/16 | 642 | 31 | 0 | 2.0151 |
| 2 | 2/3 | 9/10 | 642 | 154 | 0 | 3.0317 |
| 3 | 5/7 | 1/4 | 642 | 87 | 0 | 2.0879 |
| 4 | 1 | 9/14 | 642 | 96 | 0 | 2.1647 |

**M11 convergence table (DOP853 against Radau, 1x against 2x, 50-digit finite differences).**

| Item | a | b | rel. | Note |
|---|---|---|---|---|
| covariant -> ADM full Lagrangian (40 digits, 4 points) | 1.378e-40 |  | 1.378e-40 |  |
| background residuals (40 digits, incl. Hdot = 0 roots) | 3.514e-41 |  | 3.514e-41 | < 1e-38 required |
| S2: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 35.06 | 35.06 | 1.469e-20 | h = 1e-06, 192 nodes; single h: 1.3e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | -362.9 | -362.9 | 5.476e-17 | h = 1e-06, 192 nodes; single h: 6.0e-09 |
| S4: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 9.247e+04 | 9.247e+04 | 3.022e-16 | h = 1e-06, 192 nodes; single h: 2.0e-08 |
| S4 FD with 2x time nodes | 9.247e+04 | 9.247e+04 | 3.022e-16 | 384 nodes |
| Ward identity (zeta = const) | 3.998e-10 |  | 3.998e-10 | FD in t (h = 1e-5) |
| S2 scan: max c_s^2, 1x vs 2x grid | 1 | 1 | 0 |  |
| S2 scan: min G_S, 1x vs 2x grid | 2.689 | 2.689 | 3.165e-06 |  |
| E_B,max^(3): 1x vs 2x (t, E) grid | 1.238e+16 | 1.238e+16 | 0 |  |
| E_B,max^(4): 1x vs 2x (t, E) grid | 1.317e+16 | 1.317e+16 | 0 |  |
| f_NL (equil, kappa = 1, t_e = 20): DOP853 vs Radau | -357.8 | -357.8 | 6.424e-12 |  |
| f_NL (kappa = 1): 1x vs 2x quadrature | -357.8 | -357.8 | 2.448e-07 |  |
| f_NL (kappa = 1): mode rtol 1e-12 vs 1e-13 | -357.8 | -357.8 | 6.632e-13 |  |
| f_NL (equil, kappa = 0.003, t_e = 20): DOP853 vs Radau | -1.461 | -1.461 | 5.667e-12 |  |
| f_NL (kappa = 0.003): 1x vs 2x quadrature | -1.461 | -1.461 | 9.537e-11 |  |
| f_NL (kappa = 0.003): mode rtol 1e-12 vs 1e-13 | -1.461 | -1.461 | 5.621e-12 |  |
| matter Delta (m=2,k=1) DOP853 vs Radau |  |  | 1.025e-11 |  |
| matter Delta (m=8,k=1) DOP853 vs Radau |  |  | 7.945e-11 |  |
| matter Delta (m=2,k=0.01) DOP853 vs Radau |  |  | 1.881e-12 |  |
| matter Delta (m=8,k=0.01) DOP853 vs Radau |  |  | 1.461e-10 |  |
| matter Delta (m=2, k=1): source grid 40001 vs 80001 | -116.2 | -116.2 | 2.302e-12 |  |
| chi n_s (target 0.9743): DOP853 vs Radau | 0.9743 | 0.9743 | 8.952e-11 |  |
| chi n_s (target 0.9649): DOP853 vs Radau | 0.9649 | 0.9649 | 9.212e-09 |  |
| zeta transfer T (k = 0.001): DOP853 vs Radau | 0.9996 | 0.9996 | 1.248e-13 | Wronskian 8.9e-16 |
| zeta transfer T (k = 0.01): DOP853 vs Radau | 0.9565 | 0.9565 | 1.632e-13 | Wronskian 1.1e-15 |
| zeta transfer T (k = 0.1): DOP853 vs Radau | -1.997 | -1.997 | 1.31e-13 | Wronskian 3.3e-14 |
| I3 = int k^3 n dk: 60 vs 120 k-points | 0.03006 | 0.03006 | 5.892e-05 |  |
| tensor n_k (k = 0.01): DOP853 vs Radau | 3.128 | 3.128 | 4.446e-10 |  |
| tensor n_k (k = 0.3): DOP853 vs Radau | 0.6129 | 0.6129 | 8.018e-12 |  |
| tensor n_k (k = 1): DOP853 vs Radau | 0.01466 | 0.01466 | 2.755e-11 |  |
| tensor n_k (k = 3): DOP853 vs Radau | 1.217e-06 | 1.217e-06 | 7.328e-09 |  |
| cycles E_B=1e+14: dN_cyc DOP853 vs Radau | 56.59 | 56.59 | 1.796e-11 |  |
| cycles E_B=1e+14: dN_cyc rtol 1e-12 vs 1e-13 | 56.59 | 56.59 | 1.577e-11 |  |
| cycles E_B=1e+14: Hamiltonian constraint max (outer) | 6.714e-12 |  | 6.714e-12 | < 1e-11 required |
| cycles E_B=1e+15: dN_cyc DOP853 vs Radau | 57.92 | 57.92 | 3.607e-11 |  |
| cycles E_B=1e+15: dN_cyc rtol 1e-12 vs 1e-13 | 57.92 | 57.92 | 3.28e-11 |  |
| cycles E_B=1e+15: Hamiltonian constraint max (outer) | 7.539e-12 |  | 7.539e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Delta ln a DOP853 vs Radau (20 cycles) |  |  | 8.66e-14 |  |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 2.789e-12 |  | 2.789e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, Radau rtol 5e-14) | 6.769e-14 |  | 6.769e-14 | < 1e-11 required |
| plug-in E_B=1e+15: Delta ln a DOP853 vs Radau (20 cycles) |  |  | 3.366e-13 |  |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 3.377e-12 |  | 3.377e-12 | < 1e-11 required |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, Radau rtol 5e-14) | 6.769e-14 |  | 6.769e-14 | < 1e-11 required |
| s2: GR-tail 1 - c_s^2 at 50 digits (400 unresolved grid points) | 2.60405309674083e-44 |  |  | (1 - c_s^2)/(1 - c_Phi^2) in [0.9999999538066766, 1.0000000513184966] |
| s2_2x: GR-tail 1 - c_s^2 at 50 digits (400 unresolved grid points) | 2.60405309674083e-44 |  |  | (1 - c_s^2)/(1 - c_Phi^2) in [0.9999999624529632, 1.0000000513184966] |
| S2 scan: max c_s^2 over ∣t∣ <= 6, 1x vs 2x | 0.9999 | 0.9999 | 0 |  |

**Reproducibility.** Everything in this paper is regenerated from the stored results by `python reproduce_v1.py --from-cache` (provenance audit, figures, paper build, lint and checksum checks). The numbers come from `v1_master_metrics.json`, assembled by `verify_v1_provenance.py` from `M6`-`M11_results.json` and the benchmark table; SHA-256 sums of the sources are in `SHA256SUMS.txt`. The mission scripts in `08_phase3b_deep_dives/` regenerate the JSON files (hours of compute; the M11 pipeline took 5286 s for its slowest block and several parallel resumed runs).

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
- [13] A. Ashtekar and P. Singh, Loop quantum cosmology: a status report, Class. Quantum Grav. 28, 213001 (2011).
- [14] J. Khoury, B. A. Ovrut, P. J. Steinhardt and N. Turok, The ekpyrotic universe: colliding branes and the origin of the hot big bang, Phys. Rev. D 64, 123522 (2001).
- [15] P. J. Steinhardt and N. Turok, A cyclic model of the universe, Science 296, 1436 (2002).
- [16] A. Borde, A. H. Guth and A. Vilenkin, Inflationary spacetimes are not past-complete, Phys. Rev. Lett. 90, 151301 (2003).
- [17] D. Langlois and K. Noui, Degenerate higher derivative theories beyond Horndeski: evading the Ostrogradski instability, J. Cosmol. Astropart. Phys. 02, 034 (2016).
- [18] P. Creminelli, M. Lewandowski, G. Tambalo and F. Vernizzi, Gravitational wave decay into dark energy, J. Cosmol. Astropart. Phys. 12, 025 (2018).
- [19] N. Afshordi, D. J. H. Chung and G. Geshnizjani, Cuscuton: a causal field theory with an infinite speed of sound, Phys. Rev. D 75, 083513 (2007).
- [20] N. Iyonaga, K. Takahashi and T. Kobayashi, Extended cuscuton: formulation, J. Cosmol. Astropart. Phys. 12, 002 (2018).
- [21] A. Adams, N. Arkani-Hamed, S. Dubovsky, A. Nicolis and R. Rattazzi, Causality, analyticity and an IR obstruction to UV completion, J. High Energy Phys. 10, 014 (2006).
