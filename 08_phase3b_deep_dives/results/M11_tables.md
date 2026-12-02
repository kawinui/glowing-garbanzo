# M11 tables (auto-generated from results/M11_results.json by M11_report_tables.py)

## SA

| ปริมาณ (SymPy, $(-,+,+,+)$, $X<0$) | ผล | หมายเหตุ |
|:---|:---|:---|
| $\rho$, $p$ (minisuperspace $L=Na^3P(-\dot\Phi^2/N^2)$) | $2\,X\,P_X - P$, $P$ | |
| $\rho+p$ | $2XP_X$ | spec เขียน $-2XP_X$: **เครื่องหมายผิด** ใน signature นี้ |
| สัมประสิทธิ์จลน์ / gradient ของ $\delta\Phi$ | $A$ = $-P_X + 2\,P_{XX}\,\dot\Phi^2$, $B$ = $-P_X$ | ghost-free $\Leftrightarrow A>0$ |
| $c_\Phi^2$ | $P_X/(P_X - 2\,P_{XX}\,\dot\Phi^2)$ | $c_\Phi^2-1$ = $2\,P_{XX}\,\dot\Phi^2/(P_X - 2\,P_{XX}\,\dot\Phi^2)$ |
| forward amplitude ของ $c_2X^2$ | $4\,c_2\,s^2$ | positivity (Adams et al. 2006) $\Leftrightarrow c_2=P_{XX}(0)/2>0$ |
| สรุป | P_XX > 0 <=> c_Phi^2 < 1 (given P_X < 0, X < 0) | เครื่องหมายเดียวกับ subluminality |

## TH

| ปริมาณที่ $H=0$ | B1 (P_Φ(Φ,X_Φ) + cuscuton มาตรฐาน) | B1+K (+ $\mathcal K=P_{\phi\phi}$, $P_{\phi X}=0$) |
|:---|:---|:---|
| $c_s^2(k\to\infty)$ | $c_\Phi^2\,(4\,\dot H + w)/w$ | $c_\Phi^2\,(4\,\dot H + w)/w$ (ไม่ขึ้นกับ coupling) |
| $c_s^2(k\to0)$ | $-(-6\,\dot H\,c_\Phi^2 + 2\,\dot H + w)/(3\,w)$ | ขึ้นกับ $\mathcal K$ |
| $F_S(k\to0)>0$ | — | $\mathcal K>$ $w\,(2\,\dot H + w)\,(-6\,\dot H\,c_\Phi^2 + 2\,\dot H + w)/(4\,\dot H\,c_\Phi^2)$ |
| $G_S(k\to0)>0$ | — | $\mathcal K>$ $-3\,w\,(2\,\dot H + w)/2$ |
| $c_s^2(\infty)\le1$ | เป็นไปไม่ได้เมื่อ $c_s^2(0)\ge0$ | $c_\Phi^2\le$ $w/(4\,\dot H + w)$ |
| ในตัวแปร $(\mu^2,\dot H)$ ($w=\mu^2-2\dot H$) | $c_s^2(\infty)$ = $-c_\Phi^2\,(2\,\dot H + \mu^2)/(2\,\dot H - \mu^2)$, $c_s^2(0)$ = $-(6\,\dot H\,c_\Phi^2 - \mu^2)/(3\,(2\,\dot H - \mu^2))$; ขอบล่างที่ $\mu^2/\dot H=2+2\sqrt2$ | $c_\Phi^2\le$ $-(2\,\dot H - \mu^2)/(2\,\dot H + \mu^2)$; $\mathcal K>$ $\mu^2\,(2\,\dot H - \mu^2)\,(6\,\dot H\,c_\Phi^2 - \mu^2)/(4\,\dot H\,c_\Phi^2)$ |
| identity (SymPy, residual 0) | $c_{UV} = 1 + (w^2 + 8 \dot H^2)/(6 \dot H w) + c_{IR} (w + 4 \dot H)/(2 \dot H)$ | — |
| ขอบล่าง (AM–GM, `sp.minimum`) | $c_s^2(\infty)\ge1+2\sqrt2/3$ = **1.942809** ที่ $w=2.828427\dot H$ | หนีได้ |

## B2GF

| ปริมาณ | ผลที่แน่นอน (SymPy) | หมายเหตุ |
|:---|:---|:---|
| DHOST degeneracy ของ $(\dot\alpha,\dot\zeta)$ | $K_{\alpha\alpha}K_{\zeta\zeta}-K_{\alpha\zeta}^2=0$, $\beta$ = $-f_1/f_0$ | $\zeta=\tilde\zeta+\beta\alpha$ |
| det kernel $(\alpha,\psi)$ (unitary gauge) | $-k^4\Theta^2/f_0^2$ (residual 0: True) | $\Theta=a[2f_0(f_0+f_1)H+(f_0-2f_1)\dot f_0-f_0q_1]$ |
| $\Theta$ เมื่อ $f_1=q_1=0$ | $2af_0^2\tilde H$, $\tilde H\sqrt{2f_0}=H+\dot f_0/(2f_0)$ | Hubble ใน Einstein frame (residual 0) |
| เงื่อนไข 0-DOF ($\det K=0\;\forall k$), กรณี G4phi | $P_{yy}=p_2^*$ (ยาว 350 อักขระ; ดู JSON) | rank-1 ของ $(\dot{\tilde\zeta},\dot\chi)$ ยืนยันแล้ว |
| เงื่อนไข 0-DOF ($\det K=0\;\forall k$), กรณี fX_noQ | $P_{yy}=p_2^*$ (ยาว 926 อักขระ; ดู JSON) | rank-1 ของ $(\dot{\tilde\zeta},\dot\chi)$ ยืนยันแล้ว |
| เงื่อนไข 0-DOF ($\det K=0\;\forall k$), กรณี full | $P_{yy}=p_2^*$ (ยาว 1312 อักขระ; ดู JSON) | rank-1 ของ $(\dot{\tilde\zeta},\dot\chi)$ ยืนยันแล้ว |
| GF[B1canon]: $c_s^2(k\to\infty, H\to0)$ | $(4\,\dot H + \dot\Phi^2)/\dot\Phi^2$ | standard cuscuton + canonical Phi (M10 C1 check) |
| GF[B1]: $c_s^2(k\to\infty, H\to0)$ | $(2\,\dot H - \dot\Phi^2\,P_X)/(\dot\Phi^2\,(2\,\dot\Phi^2\,P_{XX} - P_X))$ | P_c(phi_c, X_c) + P_Phi(phi_c, Phi, X_Phi): no X_c-Phi cross couplings, no braiding (contains B1, B1+K and the Einstein frame of B2 with f = f(phi_c)) |
| GF[crosslite] | not run (exceeds the session budget; see report) | |
| B2 ($f_X\neq0$): Einstein-frame image, cross coupling $C_{110}y_c\delta X_\Phi$ + compensator | $\det K=0$, $\lambda$ = $4\,C110\,\dot a/((4\,C110 + 1)\,a)$; healthy 368/2568, healthy+subluminal **0**, $\min c_s^2(\infty)$ (healthy) = 2.015 | **TRADE-OFF BLOCKED** (exact jets, 120 หลัก) |
| &nbsp;&nbsp;background 1: $\dot\Phi$ = 4/7, $\dot H$ = 1/16 | healthy 31/642, $\min c_s^2(\infty)$ = 2.0151, healthy+subluminal 0 | |
| &nbsp;&nbsp;background 2: $\dot\Phi$ = 2/3, $\dot H$ = 9/10 | healthy 154/642, $\min c_s^2(\infty)$ = 3.0317, healthy+subluminal 0 | |
| &nbsp;&nbsp;background 3: $\dot\Phi$ = 5/7, $\dot H$ = 1/4 | healthy 87/642, $\min c_s^2(\infty)$ = 2.0879, healthy+subluminal 0 | |
| &nbsp;&nbsp;background 4: $\dot\Phi$ = 1, $\dot H$ = 9/14 | healthy 96/642, $\min c_s^2(\infty)$ = 2.1647, healthy+subluminal 0 | |
| ทฤษฎีบททั่วไป GF[B1] | c_s^2(UV, H -> 0) = c_Phi^2 (1 + 4 Hdot/w), w = rho + p of Phi = -2 PH^2 P_X, c_Phi^2 = P_X/(P_X + 2X P_XX) | ยืนยัน: True |
| B2 กับ $f=f(\phi_c)$ | conformal image (g~ = 2 f g): c_Phi~ = 1 (P~ linear in X~_Phi) => c_s^2(UV, H~ = 0) = 1 + 4 Hdot~/w~ > 1 | **FALSIFIED** |

## B0

| $t$ | C1 part: $\lvert\sqrt{-g}L_{\rm cov}-L_{\rm ADM}-\partial_\mu J^\mu\rvert$ | new terms: $\lvert\sqrt{-g}L_{\rm new}-L^{\rm ADM}_{\rm new}\rvert$ | $\sqrt{-g}L_{\rm new}$ |
|:---:|:---:|:---:|:---:|
| +0.370 | 4.6e-41 | **0.0e+00** | +0.03375987 |
| -1.200 | 1.4e-40 | **1.8e-43** | +0.00210464 |
| +0.050 | 2.3e-41 | **0.0e+00** | +0.02130094 |
| -0.574 | 6.9e-41 | **7.2e-43** | +0.01235752 |

## B1

| $t/t_B$ | Friedmann | Raychaudhuri | cuscuton constraint | Φ-EOM | $\dot H$ | $\dot\Phi^2$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| -15.000000 | 0.0e+00 | 1.0e-41 | 0.0e+00 | 0.0e+00 | -0.00056 | 0.00111 |
| -3.000000 | 4.7e-42 | 0.0e+00 | 0.0e+00 | 0.0e+00 | -0.03780 | 0.07561 |
| -0.996945 | 4.5e-42 | 9.0e-42 | 0.0e+00 | 9.9e-42 | +0.00000 | 0.31765 |
| -0.300000 | 1.1e-42 | 4.4e-42 | 0.0e+00 | 3.5e-41 | +0.25514 | 0.79321 |
| +0.000000 | 0.0e+00 | 3.8e-42 | 0.0e+00 | 0.0e+00 | +0.33326 | 0.83347 |
| +0.300000 | 1.7e-42 | 4.4e-42 | 0.0e+00 | 1.2e-41 | +0.25530 | 0.79235 |
| +1.000057 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 9.9e-42 | +0.00000 | 0.31415 |
| +3.000000 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 5.2e-42 | -0.02667 | 0.05333 |
| +15.000000 | 0.0e+00 | 7.6e-42 | 0.0e+00 | 1.8e-41 | -0.00148 | 0.00296 |

## PROF

| ปริมาณ | ค่า | หมายเหตุ |
|:---|:---:|:---|
| $c_\Phi^2(t)$ | 1 - (1 - c_min) exp(-(t/tau_c)^2) | $c_{\min}$ = 0.3, $\tau_c$ = 2 |
| $\mathcal K(t)=P_{\phi\phi}$ | K0 exp(-(t/tau_k)^2) | $K_0$ = 6, $\tau_k$ = 1.5 |
| $\beta=P_{XX}$ บน $[-40,40]$ | [0.0e+00, 1.3455] | $\ge0$: เครื่องหมาย Adams |
| $\min c_\Phi^2$ | 0.3000 | ที่ $t=0$ |
| $\mathcal K$ min / max | 8.8e-309 / 6.000 | $\ge 0$ |
| first variations ของเทอมใหม่บน background | N: 0, a: 0, Phi: 0, Phidot: 0, phic: 0, phicdot: 0 | background = M10 ทุกประการ |

## S2

| grid ($t\times k$) | $\min G_S$ | $\min F_S$ | $\min c_s^2$ ($t$, $k$) | $\max c_s^2$ ($t$, $k$) | $\max_{\lvert t\rvert\le6}c_s^2$ | สัดส่วน $c_s^2>1$ | $\min\hat\Delta/\mu^2$ | จุด GR-tail ($\lvert c_s^2-1\rvert<10^{-15}$) | $\min(1-c_s^2)$ ที่ 50 หลัก |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 8001×121 | 2.689488 | 0.679433 | 0.09706 (+0.00, 1.0e-04) | **1.000000000000000** (-19.58, 1.0e-04) | 0.999914 | **9.1%** | 0.6332 | 402204 | 2.60405309 (400 จุด) |
| 16001×241 | 2.689480 | 0.679433 | 0.09706 (+0.00, 1.0e-04) | **1.000000000000000** (-19.98, 1.0e-04) | 0.999914 | **8.8%** | 0.6332 | 1601686 | 2.60405309 (400 จุด) |

## GAP

| grid | $\min(1-c_s^2)$ (closed form, ทุกจุด) | ที่ $(t,k)$ | จำนวนจุดที่ $c_s^2\ge1$ | long double เทียบ 50 หลัก (max rel) | $\max(1-c_s^2)$ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 8001×121 | **2.6041e-44** | (-20.00, 1.0e-04) | **0** | 6.1e-15 (225 จุด) | 0.90294 |
| 16001×241 | **2.6041e-44** | (-20.00, 1.0e-04) | **0** | 1.5e-14 (225 จุด) | 0.90294 |

## WIN

| $c_{\min}$ | $\tau_c$ | $K_0$ | $\tau_k$ | $\min G_S$ | $\min F_S$ | $\min c_s^2$ | $\max c_s^2$ | ผ่านทุกเกณฑ์ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0.2 | 1 | 2 | 1 | 2.36 | -0.449 | -0.13 | 1.884941 | ไม่ |
| 0.2 | 1 | 2 | 1.5 | 2.36 | -0.449 | -0.13 | 1.564169 | ไม่ |
| 0.2 | 1 | 2 | 2.5 | 2.36 | -0.449 | -0.13 | 1.442062 | ไม่ |
| 0.2 | 1 | 6 | 1 | 2.36 | 0.12 | 0.0171 | 1.126835 | ไม่ |
| 0.2 | 1 | 6 | 1.5 | 2.36 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 1 | 6 | 2.5 | 2.36 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 1 | 12 | 1 | 2.36 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 1 | 12 | 1.5 | 2.36 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 1 | 12 | 2.5 | 2.36 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 2 | 2 | 1 | 2.69 | -0.449 | -0.13 | 1.464276 | ไม่ |
| 0.2 | 2 | 2 | 1.5 | 2.69 | -0.449 | -0.13 | 1.171273 | ไม่ |
| 0.2 | 2 | 2 | 2.5 | 2.69 | -0.449 | -0.13 | 1.062346 | ไม่ |
| 0.2 | 2 | 6 | 1 | 2.69 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 2 | 6 | 1.5 | 2.69 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 2 | 6 | 2.5 | 2.69 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 2 | 12 | 1 | 2.69 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 2 | 12 | 1.5 | 2.69 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 2 | 12 | 2.5 | 2.69 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 3 | 2 | 1 | 2.69 | -0.449 | -0.13 | 1.247829 | ไม่ |
| 0.2 | 3 | 2 | 1.5 | 2.69 | -0.449 | -0.13 | 1.000000 | ไม่ |
| 0.2 | 3 | 2 | 2.5 | 2.69 | -0.449 | -0.13 | 1.000000 | ไม่ |
| 0.2 | 3 | 6 | 1 | 2.69 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 3 | 6 | 1.5 | 2.69 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 3 | 6 | 2.5 | 2.69 | 0.12 | 0.0171 | 1.000000 | ใช่ |
| 0.2 | 3 | 12 | 1 | 2.69 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 3 | 12 | 1.5 | 2.69 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.2 | 3 | 12 | 2.5 | 2.69 | 0.973 | 0.0789 | 1.000000 | ใช่ |
| 0.3 | 1 | 2 | 1 | 2.35 | -0.174 | -0.0504 | 1.885409 | ไม่ |
| 0.3 | 1 | 2 | 1.5 | 2.35 | -0.174 | -0.0504 | 1.565530 | ไม่ |
| 0.3 | 1 | 2 | 2.5 | 2.35 | -0.174 | -0.0504 | 1.445016 | ไม่ |
| 0.3 | 1 | 6 | 1 | 2.35 | 0.679 | 0.0971 | 1.121951 | ไม่ |
| 0.3 | 1 | 6 | 1.5 | 2.35 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 1 | 6 | 2.5 | 2.35 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 1 | 12 | 1 | 2.35 | 1.75 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 1 | 12 | 1.5 | 2.35 | 1.42 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 1 | 12 | 2.5 | 2.35 | 1.25 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 2 | 2 | 1 | 2.69 | -0.174 | -0.0504 | 1.535352 | ไม่ |
| 0.3 | 2 | 2 | 1.5 | 2.69 | -0.174 | -0.0504 | 1.245992 | ไม่ |
| 0.3 | 2 | 2 | 2.5 | 2.69 | -0.174 | -0.0504 | 1.136035 | ไม่ |
| 0.3 | 2 | 6 | 1 | 2.69 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 2 | 6 | 1.5 | 2.69 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 2 | 6 | 2.5 | 2.69 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 2 | 12 | 1 | 2.69 | 1.89 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 2 | 12 | 1.5 | 2.69 | 1.59 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 2 | 12 | 2.5 | 2.69 | 1.44 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 3 | 2 | 1 | 2.69 | -0.174 | -0.0504 | 1.372406 | ไม่ |
| 0.3 | 3 | 2 | 1.5 | 2.69 | -0.174 | -0.0504 | 1.109621 | ไม่ |
| 0.3 | 3 | 2 | 2.5 | 2.69 | -0.174 | -0.0504 | 1.011247 | ไม่ |
| 0.3 | 3 | 6 | 1 | 2.69 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 3 | 6 | 1.5 | 2.69 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 3 | 6 | 2.5 | 2.69 | 0.679 | 0.0971 | 1.000000 | ใช่ |
| 0.3 | 3 | 12 | 1 | 2.69 | 1.96 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 3 | 12 | 1.5 | 2.69 | 1.66 | 0.159 | 1.000000 | ใช่ |
| 0.3 | 3 | 12 | 2.5 | 2.69 | 1.51 | 0.159 | 1.000000 | ใช่ |
| 0.5 | 1 | 2 | 1 | 2.34 | 0.377 | 0.11 | 1.886430 | ไม่ |
| 0.5 | 1 | 2 | 1.5 | 2.34 | 0.377 | 0.11 | 1.577953 | ไม่ |
| 0.5 | 1 | 2 | 2.5 | 2.34 | 0.377 | 0.11 | 1.458156 | ไม่ |
| 0.5 | 1 | 6 | 1 | 2.34 | 1.8 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 1 | 6 | 1.5 | 2.34 | 1.63 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 1 | 6 | 2.5 | 2.34 | 1.48 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 1 | 12 | 1 | 2.34 | 1.73 | 0.319 | 1.298792 | ไม่ |
| 0.5 | 1 | 12 | 1.5 | 2.34 | 1.39 | 0.286 | 1.298792 | ไม่ |
| 0.5 | 1 | 12 | 2.5 | 2.34 | 1.21 | 0.227 | 1.298792 | ไม่ |
| 0.5 | 2 | 2 | 1 | 2.69 | 0.377 | 0.11 | 1.661849 | ไม่ |
| 0.5 | 2 | 2 | 1.5 | 2.69 | 0.377 | 0.11 | 1.371315 | ไม่ |
| 0.5 | 2 | 2 | 2.5 | 2.69 | 0.377 | 0.11 | 1.299391 | ไม่ |
| 0.5 | 2 | 6 | 1 | 2.69 | 1.8 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 2 | 6 | 1.5 | 2.69 | 1.72 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 2 | 6 | 2.5 | 2.69 | 1.57 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 2 | 12 | 1 | 2.69 | 1.83 | 0.319 | 1.298792 | ไม่ |
| 0.5 | 2 | 12 | 1.5 | 2.69 | 1.51 | 0.257 | 1.298792 | ไม่ |
| 0.5 | 2 | 12 | 2.5 | 2.69 | 1.34 | 0.207 | 1.298792 | ไม่ |
| 0.5 | 3 | 2 | 1 | 2.69 | 0.377 | 0.11 | 1.570296 | ไม่ |
| 0.5 | 3 | 2 | 1.5 | 2.69 | 0.377 | 0.11 | 1.299391 | ไม่ |
| 0.5 | 3 | 2 | 2.5 | 2.69 | 0.377 | 0.11 | 1.299391 | ไม่ |
| 0.5 | 3 | 6 | 1 | 2.69 | 1.8 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 3 | 6 | 1.5 | 2.69 | 1.75 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 3 | 6 | 2.5 | 2.69 | 1.61 | 0.257 | 1.299151 | ไม่ |
| 0.5 | 3 | 12 | 1 | 2.69 | 1.87 | 0.319 | 1.298792 | ไม่ |
| 0.5 | 3 | 12 | 1.5 | 2.69 | 1.55 | 0.242 | 1.298792 | ไม่ |
| 0.5 | 3 | 12 | 2.5 | 2.69 | 1.39 | 0.196 | 1.298792 | ไม่ |
| 0.7 | 1 | 2 | 1 | 2.33 | 0.928 | 0.269 | 1.894077 | ไม่ |
| 0.7 | 1 | 2 | 1.5 | 2.33 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 1 | 2 | 2.5 | 2.33 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 1 | 6 | 1 | 2.33 | 1.93 | 0.417 | 1.818842 | ไม่ |
| 0.7 | 1 | 6 | 1.5 | 2.33 | 1.62 | 0.417 | 1.818842 | ไม่ |
| 0.7 | 1 | 6 | 2.5 | 2.33 | 1.46 | 0.356 | 1.818842 | ไม่ |
| 0.7 | 1 | 12 | 1 | 2.33 | 1.72 | 0.452 | 1.818338 | ไม่ |
| 0.7 | 1 | 12 | 1.5 | 2.33 | 1.36 | 0.288 | 1.818338 | ไม่ |
| 0.7 | 1 | 12 | 2.5 | 2.33 | 1.18 | 0.226 | 1.818338 | ไม่ |
| 0.7 | 2 | 2 | 1 | 2.62 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 2 | 2 | 1.5 | 2.62 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 2 | 2 | 2.5 | 2.62 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 2 | 6 | 1 | 2.62 | 1.97 | 0.417 | 1.818842 | ไม่ |
| 0.7 | 2 | 6 | 1.5 | 2.62 | 1.67 | 0.4 | 1.818842 | ไม่ |
| 0.7 | 2 | 6 | 2.5 | 2.62 | 1.52 | 0.329 | 1.818842 | ไม่ |
| 0.7 | 2 | 12 | 1 | 2.62 | 1.78 | 0.423 | 1.818338 | ไม่ |
| 0.7 | 2 | 12 | 1.5 | 2.62 | 1.43 | 0.274 | 1.818338 | ไม่ |
| 0.7 | 2 | 12 | 2.5 | 2.62 | 1.25 | 0.218 | 1.818338 | ไม่ |
| 0.7 | 3 | 2 | 1 | 2.69 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 3 | 2 | 1.5 | 2.69 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 3 | 2 | 2.5 | 2.69 | 0.928 | 0.269 | 1.819177 | ไม่ |
| 0.7 | 3 | 6 | 1 | 2.69 | 1.99 | 0.417 | 1.818842 | ไม่ |
| 0.7 | 3 | 6 | 1.5 | 2.69 | 1.69 | 0.385 | 1.818842 | ไม่ |
| 0.7 | 3 | 6 | 2.5 | 2.69 | 1.54 | 0.319 | 1.818842 | ไม่ |
| 0.7 | 3 | 12 | 1 | 2.69 | 1.8 | 0.41 | 1.818338 | ไม่ |
| 0.7 | 3 | 12 | 1.5 | 2.69 | 1.45 | 0.267 | 1.818338 | ไม่ |
| 0.7 | 3 | 12 | 2.5 | 2.69 | 1.27 | 0.213 | 1.818338 | ไม่ |

## PLX

| $E_B$ | $\min\dot\Phi^2$ | $\min$ สัมประสิทธิ์จลน์ของ Φ ($1-2\beta\delta+4\beta\dot\Phi^2$) | $\max\lvert\Phi-\bar\Phi(\phi_c)\rvert$ | ตัวส่วนนาฬิกา $C_\phi$ เปลี่ยนเครื่องหมาย | Radau cross-check (วัฏจักร) | DOP853 vs Radau ($\Delta\ln a$) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 2.7778e-04 | 1.000000 | 4.75e-03 | ไม่ | 1, 10, 20 + stress 7 | 3.5e-13 |
| 1e+15 | 2.7778e-04 | 1.000000 | 4.75e-03 | ไม่ | 1, 10, 20 + stress 7 | 3.5e-13 |

## FD

| อันดับ | configuration | time nodes × spatial | $h$ | FD covariant ($h$) | FD ($h/2$) | Richardson | สูตร SymPy | rel. ($h$) | rel. (Richardson) |
|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $S^{(2)}$ | หนึ่งโหมด $k=1$ | 192 × 3² | 1e-06 | 35.063982196218419 | 35.063982192811126 | 35.063982191675362 | 35.063982191675362 | 1.3e-10 | **1.5e-20** |
| $S^{(3)}$ | สามเหลี่ยม (1,0,0),(0,1,0),(−1,−1,0) | 192 × 5² | 1e-06 | -362.9099240990534 | -362.9099257415683 | -362.9099262890733 | -362.9099262890733 | 6.0e-09 | **5.5e-17** |
| $S^{(4)}$ | quadrilateral Q1 + ฟิลด์ constraint ชั้นสอง | 192 × 5² | 1e-06 | 92468.725659518063 | 92468.724300509375 | 92468.723847506479 | 92468.723847506507 | 2.0e-08 | **3.0e-16** |
| $S^{(4)}$ | Q1, time nodes ×2 | 384 × 5² | 1e-06 | 92468.725659518063 | 92468.724300509375 | 92468.723847506479 | 92468.723847506507 | 2.0e-08 | **3.0e-16** |

## REG

| จุด | vertex | $\lvert V\rvert$ scale | principal part สูงสุด (ลำดับ 1..6) | สัมพัทธ์ | local slope ต่ำสุด (1 = analytic) |
|:---|:---:|:---:|:---:|:---:|:---:|
| t=0 ($t$ = 0.0) | S3 | 1.02e+01 | 1.9e-51 | 1.8e-52 | +1.000 |
| Hdot=0 (-) ($t$ = -0.996944881) | S3 | 1.34e+03 | 1.3e-43 | 9.6e-47 | +1.000 |
| Hdot=0 (+) ($t$ = 1.0000567447) | S3 | 1.30e+03 | 1.1e-43 | 8.7e-47 | +1.000 |
| t=0 ($t$ = 0.0) | S4 (Q1) | 1.50e+04 | 2.1e-48 | 1.4e-52 | +0.999 |
| Hdot=0 (-) ($t$ = -0.996944881) | S4 (Q1) | 1.04e+05 | 4.6e-41 | 4.5e-46 | +1.000 |
| Hdot=0 (+) ($t$ = 1.0000567447) | S4 (Q1) | 1.02e+05 | 3.6e-41 | 3.5e-46 | +1.000 |
| t=0 | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 4.3e-24 | — |
| Hdot=0 (-) | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 1.3e-48 | — |
| Hdot=0 (+) | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 1.1e-48 | — |

## W

| $t$ | $3c_0$ | $\dot c_1$ | $\ddot c_2$ | $\lvert3c_0-\dot c_1+\ddot c_2\rvert/\max$ |
|:---:|:---:|:---:|:---:|:---:|
| -5.00 | 7.9631e+00 | 7.9631e+00 | -4.2221e-24 | 2.2e-11 |
| -1.00 | -1.8910e+01 | -3.1081e+02 | -2.9190e+02 | 4.0e-10 |
| -0.30 | -4.7420e+01 | 2.1416e+01 | 6.8836e+01 | 3.3e-10 |
| +0.00 | -5.3989e+01 | -4.7530e+01 | 6.4582e+00 | 2.2e-10 |
| +0.40 | -4.3221e+01 | 8.9474e+01 | 1.3270e+02 | 1.5e-10 |
| +1.00 | -1.9093e+01 | -3.1159e+02 | -2.9250e+02 | 4.0e-10 |
| +3.00 | -1.7076e+00 | -1.7076e+00 | -7.4911e-07 | 1.7e-11 |

## LAM

| $E_B$ [GeV] | $\mu=M/H_B$ | $H_B$ [GeV] | $\min_{\lvert t\rvert\le2}\Lambda^{(3)}/H_B$ (t) | $\min\Lambda^{(4)}/H_B$ (t) | $\Lambda^{(3)}(0)/H_B$ | $\Lambda_{\min}$ [GeV] | $T_b/\Lambda_{\min}$ | $\ge10H_B$ | นอก bounce $\Lambda\ge10\lvert H\rvert$ | $E_{\rm IR}/H_B$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+11 | 5.14e+14 | 4.74e+03 | 3518.542 (+2.00) | 5736.624 (+0.00) | 10873.95 | 1.67e+07 | 2.46e+03 | PASS | PASS | 1.1e-16 |
| 1e+12 | 5.14e+12 | 4.74e+05 | 1112.661 (+2.00) | 1814.080 (+0.00) | 3438.65 | 5.28e+08 | 779 | PASS | PASS | 1.1e-14 |
| 1e+13 | 5.14e+10 | 4.74e+07 | 351.854 (+2.00) | 573.663 (+0.00) | 1087.40 | 1.67e+10 | 246 | PASS | PASS | 1.1e-12 |
| 1e+14 | 5.14e+08 | 4.74e+09 | 111.266 (+2.00) | 162.608 (+2.00) | 343.86 | 5.28e+11 | 77.9 | PASS | PASS | 1.1e-10 |
| 1e+15 | 5.14e+06 | 4.74e+11 | 35.185 (+2.00) | 43.623 (+2.00) | 108.74 | 1.67e+13 | 24.6 | PASS | PASS | 1.1e-08 |
| 1e+16 | 5.14e+04 | 4.74e+13 | 11.126 (+2.00) | 11.704 (+2.00) | 34.39 | 5.28e+14 | 7.79 | PASS | PASS | 1.1e-06 |
| 1e+17 | 5.14e+02 | 4.74e+15 | 3.516 (+2.00) | 3.146 (+2.00) | 10.87 | 1.49e+16 | 2.75 | **FAIL** | PASS | 1.1e-04 |

## LAM2

| ปริมาณ | grid 1× | grid 2× |
|:---|:---:|:---:|
| grid ($t\times E$) | 801×221 | 1601×441 |
| $E_{B,\max}^{(3)}$ [GeV] ($\min_{\lvert t\rvert\le2}\Lambda^{(3)}\ge10H_B$) | **1.2378e+16** | 1.2378e+16 |
| $E_{B,\max}^{(4)}$ [GeV] | **1.3172e+16** | 1.3172e+16 |
| นอก bounce ($\Lambda\ge10\lvert H(t)\rvert$): $E_{B,\max}^{(3)}$, $E_{B,\max}^{(4)}$ | 7.12e+17, 4.71e+17 | 7.02e+17, 4.66e+17 |
| ตามตัวอักษร $\min_{t\in[-20,20]}\Lambda\ge10H_B$: (3), (4) | 2.53e+14, 4.58e+14 | 2.53e+14, 4.58e+14 |
| slope IR / UV ของ $g_3(E)$ | -1.000 / +4.000 | -1.000 / +4.000 |
| slope IR / UV ของ $g_4(E)$ | +0.000 / +8.000 | +0.000 / +8.000 |
| $C_3^{\rm IR}$ ($g_3\to C_3/E$), $C_4^{\rm IR}$ ($g_4\to C_4$) | 5.7255e-02, 1.1476e-02 | 5.7255e-02, 1.1476e-02 |
| $C_3^{\rm UV}$ ($g_3\to C E^{4}$), $C_4^{\rm UV}$ ($g_4\to CE^8$) | 3.3511e+00, 2.2492e-01 | 3.3511e+00, 2.2492e-01 |

## LAMt

| $t/t_B$ | -20 | -10 | -5 | -2 | -1 | -0.5 | 0 | 0.5 | 1 | 2 | 5 | 10 | 20 |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\Lambda^{(3)}/H_B$ | 1.59 | 2.65 | 6.58 | 11.4 | 22.2 | 33.8 | 34.4 | 33.8 | 22.1 | 11.1 | 6.22 | 3.82 | 2.3 |
| $\Lambda^{(4)}/H_B$ | 1.72 | 2.79 | 6.3 | 11.9 | 20.4 | 27.2 | 18.2 | 27.2 | 20.4 | 11.7 | 6.77 | 4.25 | 2.62 |
| $10\lvert H\rvert/H_B$ | 0.0625 | 0.124 | 0.288 | 1.32 | 1.66 | 1.33 | 0 | 1.33 | 1.67 | 1.33 | 0.641 | 0.33 | 0.167 |

## MA

| ของไหลทดสอบ | $k$ | จุด | $\Delta$ (DOP853) | $\Delta$ (Radau) | local order | $\lvert\Delta(t_*+10^{-6})-\Delta(t_*-10^{-6})\rvert$ | $\max_t\lvert\Delta\rvert$ | สถานะ |
|:---|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | t=0 | -1.16179314e+02 | -1.16179314e+02 | -2.9e-07 | 1.7e-05 | 2.03e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | Hdot=0 (-) | -8.58338006e+01 | -8.58338006e+01 | +3.8e-06 | 1.7e-04 | 2.03e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | Hdot=0 (+) | -1.52613092e+02 | -1.52613092e+02 | +1.6e-06 | 1.3e-04 | 2.03e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | t=0 | +3.51304496e+01 | +3.51304496e+01 | +7.7e-07 | 1.4e-05 | 3.54e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | Hdot=0 (-) | -2.16210985e+01 | -2.16210985e+01 | -1.9e-05 | 2.1e-04 | 3.54e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | Hdot=0 (+) | +8.99069005e+01 | +8.99069005e+01 | +4.2e-06 | 1.9e-04 | 3.54e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | t=0 | -1.33450043e-01 | -1.33450043e-01 | -2.6e-07 | 1.8e-08 | 2.71e-01 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | Hdot=0 (-) | -1.47427586e-01 | -1.47427586e-01 | +2.1e-08 | 1.6e-09 | 2.71e-01 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | Hdot=0 (+) | -1.67113245e-01 | -1.67113245e-01 | +1.2e-06 | 1.1e-07 | 2.71e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | t=0 | -1.07030986e-01 | -1.07030986e-01 | -9.7e-06 | 5.3e-07 | 2.36e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | Hdot=0 (-) | -2.35563929e-01 | -2.35563929e-01 | +2.1e-07 | 2.5e-08 | 2.36e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | Hdot=0 (+) | +1.47809014e-02 | +1.47809014e-02 | -5.1e-06 | 3.9e-08 | 2.36e-01 | REGULAR |

## POT

| $k$ | $\max\lvert\Phi\rvert$ | $\max\lvert\Psi\rvert$ | $\max\lvert\Phi+\Psi\rvert$ (Weyl) | $\max\lvert\delta N\rvert$ | $\max\lvert\zeta\rvert$ | $\Phi,\Psi$ ที่ $t=0$ | $\Phi,\Psi$ ที่ $\dot H=0$ (+) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1 | 1.708e+00 | 1.708e+00 | 3.416e+00 | 7.303e+01 | 2.249e+00 | +8.2151e-01, +8.2151e-01 | +1.6605e+00, +1.6605e+00 |
| 0.01 | 4.256e+01 | 4.256e+01 | 8.512e+01 | 3.940e-02 | 1.000e+00 | -9.8667e-01, -9.8667e-01 | -4.2060e+01, -4.2060e+01 |

## FN

| รูปทรง | $\kappa=k/k_B$ | $t_e$=10 | $t_e$=20 | $t_e$=40 | boundary term (max) | rel. spread | $\hat P_\zeta(t_e=20)$ | $\max\lvert f\rvert\sqrt{A_s}$ |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| equilateral | 1 | +7.71609 | -357.755 | -850.156 | 5.3e-117 | 1.0e+00 | 2.951e-03 | 3.9e-02 |
| squeezed | 1 | -7.57949 | +35.8613 | +85.1059 | 5.3e-117 | 1.1e+00 | 2.951e-03 | 3.9e-03 |
| folded | 1 | -7.78929 | -78.1071 | -154.073 | 5.3e-117 | 9.5e-01 | 2.951e-03 | 7.1e-03 |
| equilateral | 0.003 | -1.32497 | -1.46074 | -1.57694 | 5.3e-117 | 1.6e-01 | 5.701e-09 | 7.2e-05 |
| squeezed | 0.003 | -1.55231 | -1.68956 | -1.80783 | 5.3e-117 | 1.4e-01 | 5.701e-09 | 8.3e-05 |
| folded | 0.003 | -2.69437 | -2.79021 | -2.86718 | 5.3e-117 | 6.0e-02 | 5.701e-09 | 1.3e-04 |

## FNA

| $t_e$ | 10 | 20 | 40 | 80 | 160 | fit $f_\infty$ | Richardson (คู่สุดท้าย) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $f_{\rm NL}^{\rm equil}(\kappa=0.003)$ | -1.32497 | -1.46074 | -1.57694 | -1.67722 | -1.76232 | **-1.97549** | -1.96778 |

## TR

| ปริมาณ | ค่า | Radau | หมายเหตุ |
|:---|:---:|:---:|:---|
| $T_\zeta-1$ ($k$ = 0.001, $t$: −20 → +20) | -4.36e-04 | -4.36e-04 | $(T_\zeta-1)/k^2$ = -436.2; Wronskian 8.9e-16 |
| $T_\zeta-1$ ($k$ = 0.01, $t$: −20 → +20) | -4.35e-02 | -4.35e-02 | $(T_\zeta-1)/k^2$ = -434.6; Wronskian 1.1e-15 |
| $T_\zeta-1$ ($k$ = 0.1, $t$: −20 → +20) | -3.00e+00 | -3.00e+00 | $(T_\zeta-1)/k^2$ = -299.7; Wronskian 3.3e-14 |
| χ: $n_s$ ก่อน / หลัง bounce (เป้า 0.9743, κ = 1.654641) | 0.97430 / **0.97430** | 0.97430 | Wronskian 3.2e-04; $\nu^2$ = $64\,\kappa/49 + 25/196$ |
| χ: $n_s$ ก่อน / หลัง bounce (เป้า 0.9649, κ = 1.665546) | 0.96490 / **0.96490** | 0.96490 | Wronskian 8.3e-04; $\nu^2$ = $64\,\kappa/49 + 25/196$ |
| $f_{\rm NL}^{\rm local}$ (conversion C2, $r\to1$) | -1.2500 | — | $-5\,r/6 - 5/3 + 5/(4\,r)$ |
| $I_3=\int k^3n_k\,dk$ (60 / 120 จุด) | 3.00603491e-02 | — | 120 จุด: 3.00585779e-02 |
| $n_k$ ($k$ = 0.01) | 3.12845e+00 | 3.12845e+00 | rel 4.4e-10 |
| $n_k$ ($k$ = 0.3) | 6.12918e-01 | 6.12918e-01 | rel 8.0e-12 |
| $n_k$ ($k$ = 1) | 1.46606e-02 | 1.46606e-02 | rel 2.8e-11 |
| $n_k$ ($k$ = 3) | 1.21688e-06 | 1.21688e-06 | rel 7.3e-09 |

## CY

| $E_B$ [GeV] | $T_{\rm rh}$ [GeV] | $\Lambda_{\min}$ [GeV] | วัฏจักร | $\Delta N_{\rm cyc}$ | spread | Radau rel | rtol 1e-13 rel | constraint max | ln(aH) โต | ln shear | คาบ [Gyr] | $T_{\rm rh}/T_c^{\rm EW}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 1.500e+11 | 5.28e+11 | 20 | 56.59198727 | 8.0e-13 | 1.8e-11 | 1.6e-11 | 6.7e-12 | 96.51 | -138.1 | 207.6 | 9.40e+08 |
| 1e+15 | 4.992e+12 | 1.67e+13 | 20 | 57.91760488 | 1.4e-12 | 3.6e-11 | 3.3e-11 | 7.5e-12 | 100.54 | -143.8 | 207.6 | 3.13e+10 |

## PL

| $E_B$ | วัฏจักร | $\max\Omega_{\rm fluids}$ ที่ทางเข้า | $\max\Omega_\sigma$ | constraint max DOP853 (rtol 1e-14) / Radau (rtol 5e-14; cycles 1, 10, 20 + stress) | $\dot\phi_c$ min / max | $\max\lvert\Delta\ln a/\Delta\ln a_{\rm module}-1\rvert$ | bounce ทุกวัฏจักร |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 20 | 2.3e-95 | 1.1e-60 | 2.8e-12 / 6.8e-14 | 0.9588721848 / 1.0236789267 | 8.3e-13 | ใช่ |
| 1e+15 | 20 | 1.2e-98 | 3.4e-63 | 3.4e-12 / 6.8e-14 | 0.9588721848 / 1.0236789267 | 9.6e-13 | ใช่ |

## PLS

| $\Omega_r$ ที่ทางเข้า | $\Omega_\sigma$ ที่ทางเข้า | bounce | $\dot\phi_c$ min / max | constraint max DOP853 / Radau | $\Delta\ln a$ (DOP853 / Radau) | $\Omega_\sigma$ ที่ทางออก | $\dot\Phi_{\rm exit}/\dot\Phi_{\rm bg}-1$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0 | 0 | ใช่ | 1.000000 / 1.000000 | 1.2e-13 / 6.8e-14 | 0.4188094717 / 0.4188094717 | 0.000e+00 | 2.953e-14 |
| 0 | 1e-06 | ใช่ | 1.000000 / 1.000000 | 6.0e-13 / 5.7e-15 | 0.4188093504 / 0.4188093504 | 1.140e-08 | -1.175e-07 |
| 0 | 0.01 | ใช่ | 0.998740 / 1.000822 | 1.4e-12 / 1.5e-14 | 0.4175982412 / 0.4175982412 | 1.150e-04 | -1.178e-03 |
| 0 | 0.3 | ใช่ | 0.958872 / 1.023679 | 1.7e-13 / 1.2e-14 | 0.3838453999 / 0.3838453999 | 4.542e-03 | -3.867e-02 |
| 0.01 | 0 | ใช่ | 0.999194 / 1.000743 | 2.4e-13 / 2.0e-15 | 0.4178561219 / 0.4178561219 | 0.000e+00 | -8.064e-04 |
| 0.3 | 0 | ใช่ | 0.975284 / 1.021209 | 1.8e-13 / 3.3e-14 | 0.3919219506 / 0.3919219506 | 0.000e+00 | -2.472e-02 |
| 0.1 | 0.1 | ใช่ | 0.978719 / 1.015179 | 1.7e-12 / 3.0e-15 | 0.3978616726 / 0.3978616726 | 1.341e-03 | -2.059e-02 |

## GW

| $E_B$ | $\Omega_{\rm GW}h^2$ (1 bounce) | $f_{\rm peak}$ [Hz] | Regime A: bounce พังที่ m | Regime B: $\Omega^\infty/\Omega_1$ | Regime B $\Omega^\infty h^2$ | $\Delta N_{\min}$ (GW / Tolman) | $\lambda_{\rm past}$ [s] | $r_{\rm relic}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 2.76e-23 | 4.92e+06 | 7 | 1.000000000000 | 2.76e-23 | 0.755 (0.181 / 0.755) | 1.92e+48 | 9.1e-65 |
| 1e+15 | 1.26e-18 | 7.19e+07 | 25 | 1.000000000000 | 1.26e-18 | 0.416 (0.220 / 0.416) | 1.29e+49 | 5.1e-62 |

## LT

| $E_B$ [GeV] | $H_B$ [GeV] | $t_0/t_B$ | $\log_{10}\mu^2(t_0)$ | ขอบเขต $\lvert G_{\rm eff}/G_N-1\rvert,\lvert\gamma-1\rvert,\lvert\beta-1\rvert$ | $\eta_{\rm WEP}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 4.74e+09 | 3.14e+51 | -6.6783e+102 | $<10^{-6.678e+102}$ | 0 (minimal) |
| 1e+15 | 4.74e+11 | 3.14e+53 | -6.6783e+106 | $<10^{-6.678e+106}$ | 0 (minimal) |
| 1e+16 | 4.74e+13 | 3.14e+55 | -6.6783e+110 | $<10^{-6.678e+110}$ | 0 (minimal) |

| $t/t_B$ | 10 | 20 | 24 | 30 |
|:---:|:---:|:---:|:---:|:---:|
| $\log_{10}(\mu^2/H^2)$ | -64.7 | -267.7 | -387.0 | -606.7 |
| $V_c/3H^2$ (quadrature 40 หลัก) | 3.1e-41 | 1.2e-40 | 1.7e-40 | 2.7e-40 |

## H2H

| ประเด็น | LQC (M6/M7) | DHOST Ia + γ-crossing (M8/M9) | Cuscuton C1/C2 (M10) | **Subluminal B1+K (M11)** |
|:---|:---|:---|:---|:---|
| bounce mechanism | quantum geometry (holonomy), rho <= rho_c | DHOST Ia, NEC violation via P(X), gamma-crossing (Theta~ = 0) | cuscuton (0 DOF, s_c = -1) + ekpyrotic Phi, no gamma-crossing | cuscuton (0 DOF) + ekpyrotic Phi with c_Phi^2 = 0.3 at the bounce + kappa(phi_c)(Phi - Phibar(phi_c))^2 |
| bounce scale E_B | 9.766e+18 GeV (gamma = 0.2375), 8.773e+18 (0.274) | free (EFT) | free (EFT) | free (EFT) |
| constraint pole (gamma-crossing) | n/a | YES (simple pole of delta N at t_gamma) | NO (min Dhat = 1.465e-07 > 0) | NO (min Dhat/mu2 = 6.332e-01 > 0) |
| c_s^2 range | 1 (tensor test fields) | 1 (M2a/M9 module, by construction) | [0.1998, 3.1029] (superluminal; > 1 unavoidable at H = 0) | [0.0971, 1 - 2.60e-44] (subluminal at every grid point) |
| S3 at the bounce | n/a | poles at t_gamma, removable by P_XXX tuning (M8) | analytic (no tuning) | analytic (principal part <= 9.6e-47, no tuning) |
| S4 at the bounce | n/a | poles NOT removable (residual 1.8e-7): QUARTIC NO-GO | analytic (no tuning) | analytic (principal part <= 4.5e-46, no tuning) |
| E_B,max (Lambda >= 10 H_B, bounce region) | n/a (Planck-scale; EFT invalid: rho_GW^ren ~ rho_c) | 1.436e+15 GeV (cubic, M8); 0 with quartic pole (M9) | 9.901e+15 (cubic), 1.135e+16 GeV (quartic) | 1.238e+16 (cubic), 1.317e+16 GeV (quartic) |
| minimal matter coupling (w = 1/3, 1/15) | regular (GR-like matter) | DIVERGENT (simple pole) (Delta simple pole at t_gamma) | REGULAR | REGULAR |
| f_NL^equil (super-horizon kappa = 0.003, t_e -> inf) | n/a | +29.918 | -2.1892 | -1.9755 |
| Omega_GW h^2 (one bounce) | 6.829e-05 (FALSIFIED, BBN x55) | 1.257e-18 (E_B = 1e15) | 1.257e-18 (E_B = 1e15, same a(t)) | 1.257e-18 (E_B = 1e15, same a(t)) |
| cyclic dN_cyc (E_B = 1e15) | Janus/shear runaway (M6) | 57.917605 | 57.917605 | 57.917605 |
| BGV | past-complete only on shear-runaway wing | past-incomplete (Regime B) | past-incomplete (Regime B) | past-incomplete (Regime B) |
| verdict | FALSIFIED (Omega_GW, N_eff) + NO-GO (back-reaction) | QUARTIC STRONG-COUPLING NO-GO | CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes | SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling kappa(phi_c)(Phi - Phibar(phi_c))^2) passes every criterion; strict B1 and B2[f(phi_c)] are NO-GO theorems |

## SC

| หมวด | ปริมาณ | ทำนาย | ข้อมูล / เกณฑ์ | z | สถานะ | หมายเหตุ |
|:---|:---|:---:|:---:|:---:|:---:|:---|
| theory | ghost-free: min G_S over t in [-20,20], k/k_B in [1e-4,1e2] | 2.689 | > 0 | — | PASS |  |
| theory | gradient-stable: min F_S | 0.6794 | > 0 | — | PASS |  |
| theory | max c_s^2 (scalar sound speed squared) | 1 - 2.604e-44 | <= 1 (causal/positivity, UV completion) | — | PASS | B1+K: cancellation-free 1 - c_s^2 > 0 at every point of the 8001x121 and 16001x241 grids (min 2.604e-44, GR tail; long double vs 50 digits: 1.5e-14) |
| theory | constraint determinant Dhat (gamma-crossing analogue) | 0.6332 | > 0 for all t, k | — | PASS | no pole of delta N, psi, pi anywhere |
| theory | S3 principal parts at t = 0 and Hdot = 0 | 9.608e-47 | 0 (no pole) | — | PASS |  |
| theory | S4 principal parts at t = 0 and Hdot = 0 | 4.451e-46 | 0 (no pole) | — | PASS |  |
| strong coupling | E_B,max^(3) (min_{|t|<=2} Lambda^(3) >= 10 H_B) | 1.238e+16 | E_B window | — | INFO |  |
| strong coupling | E_B,max^(4) | 1.317e+16 | E_B window | — | INFO |  |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV (hot bounce allowed iff <= 1) | 77.86 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV (hot bounce allowed iff <= 1) | 24.62 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| strong coupling | T_b/Lambda_min at E_B = 1e+16 GeV (hot bounce allowed iff <= 1) | 7.787 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| matter coupling | minimal test fluid m=2,k=1: Delta at t = 0, Hdot = 0 | 3.81e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=1: Delta at t = 0, Hdot = 0 | 1.876e-05 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=2,k=0.01: Delta at t = 0, Hdot = 0 | 1.237e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=0.01: Delta at t = 0, Hdot = 0 | 9.75e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | Weyl ~ Phi + Psi (k=1), max over t | 3.416 | finite | — | PASS |  |
| matter coupling | Weyl ~ Phi + Psi (k=0.01), max over t | 85.12 | finite | — | PASS |  |
| CMB | n_s (entropic chi, kappa for 0.9743) vs P-ACT-LB | 0.9743 | 0.9743+-0.0034 | -0.00 | PASS | transfer through the cuscuton bounce |
| CMB | n_s (entropic chi, kappa for 0.9649) vs Planck 2018 | 0.9649 | 0.9649+-0.0042 | -0.00 | PASS | transfer through the cuscuton bounce |
| CMB | f_NL^local (entropic conversion C2, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | PASS |  |
| CMB | f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> inf) | -1.975 | -26+-47 | +0.51 | PASS | on CMB scales (kappa ~ 1e-50) the bounce contribution is further suppressed |
| theory | perturbativity max |f_NL| sqrt(P_zeta) (E_B,max) | 0.003825 | << 1 | — | PASS |  |
| GW170817 | c_T - 1 | 0 | (-3e-15, +7e-16) | — | PASS | tensor action = Einstein-Hilbert to all orders (derived) |
| Cassini/LLR/MICROSCOPE | log10 bound on G_eff/G_N - 1, gamma-1, beta-1 today | -6.678e+106 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | PASS | all cuscuton terms ~ mu2(t0); matter minimally coupled (eta = 0) |
| cycles | dN_cyc (E_B = 1e+14) | 56.59 | > 0 (Regime B) | — | PASS | period 207.6 Gyr |
| cycles | ln(aH) growth per contraction (E_B = 1e+14) | 96.51 | >= 60 | — | PASS |  |
| cycles | T_rh / Lambda_min (E_B = 1e+14) | 0.2843 | <= 1 | — | PASS |  |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+14) | 9.404e+08 | >> 4 | — | PASS |  |
| cycles | dN_cyc (E_B = 1e+15) | 57.92 | > 0 (Regime B) | — | PASS | period 207.6 Gyr |
| cycles | ln(aH) growth per contraction (E_B = 1e+15) | 100.5 | >= 60 | — | PASS |  |
| cycles | T_rh / Lambda_min (E_B = 1e+15) | 0.2992 | <= 1 | — | PASS |  |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+15) | 3.13e+10 | >> 4 | — | PASS |  |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+14, 20 cycles + stress) | 2.789e-12 | < 1e-11 | — | PASS |  |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+14) | 6.769e-14 | < 1e-11 | — | PASS | independent implicit integration; trajectory agrees with DOP853 to 3.5e-13 |
| cycles | phi_c' range through every bounce (E_B = 1e+14) | 0.9589 | > 0 (no cusp) | — | PASS | max 1.0237; shear/radiation stress up to 0.3: bounce = True |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+15, 20 cycles + stress) | 3.377e-12 | < 1e-11 | — | PASS |  |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+15) | 6.769e-14 | < 1e-11 | — | PASS | independent implicit integration; trajectory agrees with DOP853 to 3.5e-13 |
| cycles | phi_c' range through every bounce (E_B = 1e+15) | 0.9589 | > 0 (no cusp) | — | PASS | max 1.0237; shear/radiation stress up to 0.3: bounce = True |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 | — | PASS | f_peak = 4.92e+06 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 | — | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce |
| BGV | lambda_past (E_B = 1e+14) | 1.923e+48 | finite => past-incomplete | — | CONDITIONAL | Regime B dilution forces H_avg > 0 |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 | — | PASS | f_peak = 7.19e+07 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 | — | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 25 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce |
| BGV | lambda_past (E_B = 1e+15) | 1.288e+49 | finite => past-incomplete | — | CONDITIONAL | Regime B dilution forces H_avg > 0 |
| CMB | r_0.05 (current + relic tensors) | 5.141e-62 | < 0.036 (BK18) | — | PASS |  |
| theory | fraction of (t, k) with c_s^2 >= 1 (resolved closed form) | 0 | 0 | — | PASS | raw long-double F_S/G_S - 1 <= 2.2e-19 (2 ulp) in the GR tail is round-off |
| theory | Adams et al. positivity sign: P_XX(Phi) = beta >= 0 on the bounce | 0 | >= 0 | — | PASS | forward amplitude 4 c2 s^2 (SymPy): positivity <=> subluminal |
| theory | cuscuton constraint mode speed c_pi | infinite | (no propagating pi) | — | INFO | instantaneous elliptic mode; unchanged by B1, B1+K, B2 |
| theory | strict B1 (P_Phi(Phi, X_Phi) + standard cuscuton) | 2*sqrt(2)/3 + 1 | c_s^2(UV, H=0) >= this | — | **FALSIFIED** | exact theorem |
| theory | B2 with G4 = f(phi_c) | 1 + 4 Hdot~/w~ | > 1 at H~ = 0 | — | **FALSIFIED** | conformal image in GF[B1] (exact UV formula) |

## CV

| รายการ | ค่า a | ค่า b | rel. | หมายเหตุ |
|:---|:---:|:---:|:---:|:---|
| covariant -> ADM full Lagrangian (40 digits, 4 points) | 1.377532442e-40 | — | 1.4e-40 |  |
| background residuals (40 digits, incl. Hdot = 0 roots) | 3.513662006e-41 | — | 3.5e-41 | < 1e-38 required |
| S2: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 35.06398219 | 35.06398219 | 1.5e-20 | h = 1e-06, 192 nodes; single h: 1.3e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | -362.9099263 | -362.9099263 | 5.5e-17 | h = 1e-06, 192 nodes; single h: 6.0e-09 |
| S4: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 92468.72385 | 92468.72385 | 3.0e-16 | h = 1e-06, 192 nodes; single h: 2.0e-08 |
| S4 FD with 2x time nodes | 92468.72385 | 92468.72385 | 3.0e-16 | 384 nodes |
| Ward identity (zeta = const) | 3.998195636e-10 | — | 4.0e-10 | FD in t (h = 1e-5) |
| S2 scan: max c_s^2, 1x vs 2x grid | 1 | 1 | 0.0e+00 |  |
| S2 scan: min G_S, 1x vs 2x grid | 2.689488275 | 2.689479763 | 3.2e-06 |  |
| E_B,max^(3): 1x vs 2x (t, E) grid | 1.237832759e+16 | 1.237832759e+16 | 0.0e+00 |  |
| E_B,max^(4): 1x vs 2x (t, E) grid | 1.3171982e+16 | 1.3171982e+16 | 0.0e+00 |  |
| f_NL (equil, kappa = 1, t_e = 20): DOP853 vs Radau | -357.755058 | -357.755058 | 6.4e-12 |  |
| f_NL (kappa = 1): 1x vs 2x quadrature | -357.755058 | -357.7549705 | 2.4e-07 |  |
| f_NL (kappa = 1): mode rtol 1e-12 vs 1e-13 | -357.755058 | -357.755058 | 6.6e-13 |  |
| f_NL (equil, kappa = 0.003, t_e = 20): DOP853 vs Radau | -1.460744871 | -1.460744871 | 5.7e-12 |  |
| f_NL (kappa = 0.003): 1x vs 2x quadrature | -1.460744871 | -1.460744871 | 9.5e-11 |  |
| f_NL (kappa = 0.003): mode rtol 1e-12 vs 1e-13 | -1.460744871 | -1.460744871 | 5.6e-12 |  |
| matter Delta (m=2,k=1) DOP853 vs Radau | — | — | 1.0e-11 |  |
| matter Delta (m=8,k=1) DOP853 vs Radau | — | — | 7.9e-11 |  |
| matter Delta (m=2,k=0.01) DOP853 vs Radau | — | — | 1.9e-12 |  |
| matter Delta (m=8,k=0.01) DOP853 vs Radau | — | — | 1.5e-10 |  |
| matter Delta (m=2, k=1): source grid 40001 vs 80001 | -116.1793144 | -116.1793144 | 2.3e-12 |  |
| chi n_s (target 0.9743): DOP853 vs Radau | 0.9742970736 | 0.9742970737 | 9.0e-11 |  |
| chi n_s (target 0.9649): DOP853 vs Radau | 0.9648970685 | 0.9648970777 | 9.2e-09 |  |
| zeta transfer T (k = 0.001): DOP853 vs Radau | 0.9995638162 | 0.9995638162 | 1.2e-13 | Wronskian 8.9e-16 |
| zeta transfer T (k = 0.01): DOP853 vs Radau | 0.9565379438 | 0.9565379438 | 1.6e-13 | Wronskian 1.1e-15 |
| zeta transfer T (k = 0.1): DOP853 vs Radau | -1.997161476 | -1.997161476 | 1.3e-13 | Wronskian 3.3e-14 |
| I3 = int k^3 n dk: 60 vs 120 k-points | 0.03006034914 | 0.03005857788 | 5.9e-05 |  |
| tensor n_k (k = 0.01): DOP853 vs Radau | 3.128445427 | 3.128445426 | 4.4e-10 |  |
| tensor n_k (k = 0.3): DOP853 vs Radau | 0.6129176964 | 0.6129176964 | 8.0e-12 |  |
| tensor n_k (k = 1): DOP853 vs Radau | 0.01466062668 | 0.01466062668 | 2.8e-11 |  |
| tensor n_k (k = 3): DOP853 vs Radau | 1.216878185e-06 | 1.216878194e-06 | 7.3e-09 |  |
| cycles E_B=1e+14: dN_cyc DOP853 vs Radau | 56.59198727 | 56.59198726 | 1.8e-11 |  |
| cycles E_B=1e+14: dN_cyc rtol 1e-12 vs 1e-13 | 56.59198727 | 56.59198726 | 1.6e-11 |  |
| cycles E_B=1e+14: Hamiltonian constraint max (outer) | 6.714406808e-12 | — | 6.7e-12 | < 1e-11 required |
| cycles E_B=1e+15: dN_cyc DOP853 vs Radau | 57.91760488 | 57.91760488 | 3.6e-11 |  |
| cycles E_B=1e+15: dN_cyc rtol 1e-12 vs 1e-13 | 57.91760488 | 57.91760488 | 3.3e-11 |  |
| cycles E_B=1e+15: Hamiltonian constraint max (outer) | 7.539080471e-12 | — | 7.5e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Delta ln a DOP853 vs Radau (20 cycles) | — | — | 8.7e-14 |  |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 2.789321508e-12 | — | 2.8e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, Radau rtol 5e-14) | 6.768797921e-14 | — | 6.8e-14 | < 1e-11 required |
| plug-in E_B=1e+15: Delta ln a DOP853 vs Radau (20 cycles) | — | — | 3.4e-13 |  |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 3.377278925e-12 | — | 3.4e-12 | < 1e-11 required |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, Radau rtol 5e-14) | 6.768797921e-14 | — | 6.8e-14 | < 1e-11 required |
| s2: GR-tail 1 - c_s^2 at 50 digits (400 unresolved grid points) | 2.604053097e-44 | — | — | (1 - c_s^2)/(1 - c_Phi^2) in [0.9999999538066766, 1.0000000513184966] |
| s2_2x: GR-tail 1 - c_s^2 at 50 digits (400 unresolved grid points) | 2.604053097e-44 | — | — | (1 - c_s^2)/(1 - c_Phi^2) in [0.9999999624529632, 1.0000000513184966] |
| S2 scan: max c_s^2 over |t| <= 6, 1x vs 2x | 0.9999136131 | 0.9999136131 | 0.0e+00 |  |
