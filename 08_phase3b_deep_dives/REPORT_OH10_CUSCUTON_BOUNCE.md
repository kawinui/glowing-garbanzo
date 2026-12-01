# รายงาน Phase 3B — Deep Dive Mission 5: Sub-Planckian Cuscuton & Extended Cuscuton Bounce (ไร้ γ-Crossing) — Exact $S^{(2)}/S^{(3)}/S^{(4)}$ Audit, Minimal Matter Coupling และ Full Plug-In Integration กับ Bounded Cyclic Ekpyrotic (`OH-10` + `OH-7`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M10_OH10_cuscuton_bounce_full_audit.py` (ทุกการคำนวณ; นำเข้า M8/M9 ผ่าน import ไม่พิมพ์สูตรซ้ำ), `results/M10_results.json` + `results/M10_log.txt`, `M10_report_tables.py` สร้าง **ทุกตาราง** ใน `results/M10_tables.md` **และทุกตัวเลขผลลัพธ์ในเนื้อความรายงานนี้** จาก JSON ผ่าน `M10_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ
**ขอบเขต:** ไม่ทำ 3D lattice (`OH-6`) และไม่ทำ unpolarized 3+1D BKL ในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** เมื่อเปลี่ยนกลไก bounce จาก DHOST Ia (ซึ่งพังที่ระดับ quartic เพราะ γ-crossing ใน M9) มาเป็น cuscuton (สนามไม่มีองศาอิสระ, $s_c\mu^2(\phi_c)\sqrt{-X_c}$) และ extended cuscuton (Horndeski $G_2+G_3\Box\phi$) — (i) pole ของ constraint หายไปจริงหรือไม่ และมี pathology ใหม่ของ cuscuton เอง [(ก) cusp $\dot\phi_c=0$ ที่ $\dot H=0$, (ข) ตัวหารของ constraint เป็นศูนย์, (ค) $c_s^2<0$ หรือ $>1$, (ง) พจน์ non-local $1/\nabla^2$ ทำลาย $\Lambda_{\rm sc}$ ใน IR/UV] หรือไม่; (ii) $S^{(3)},S^{(4)}$ ปกติโดยไม่ต้อง tune และหน้าต่าง $E_B$ จริงเป็นเท่าใด; (iii) matter ที่ couple แบบ minimal รอดหรือไม่ และ $f_{\rm NL}$ สัมบูรณ์เท่าใด; (iv) เสียบเข้าจักรวาลวัฏจักร bounded ekpyrotic ของ M9 ได้สอดคล้องทุกวัฏจักรหรือไม่

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert`; ทุกสูตรอนุมานด้วย SymPy จาก action โคแวเรียนต์ (signature $(-,+,+,+)$, $X<0$ timelike) และตรวจไขว้อิสระด้วย action โคแวเรียนต์เต็มบนเมตริกรบกวน (mpmath 50 หลัก, finite difference $h,h/2$ + Richardson); ODE ทุกตัวรันทั้ง DOP853 (rtol 1e-12, atol 1e-13 หรือเข้มกว่า) และ Radau และตรวจด้วยความละเอียด 2 เท่า; เกณฑ์ตัดสินใช้ตามคำสั่งภารกิจทุกข้อ — **ไม่มีการปรับเกณฑ์ภายหลัง**

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบสั้น: CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes.** cuscuton แก้ปัญหาของ DHOST ได้ **ทุกข้อที่เป็นเหตุให้ M9 ล้ม** — ไม่มี γ-crossing (ตัวหารของ constraint $\hat\Delta=a^4[4q^2H^2+\dot\Phi^2(\mu^2+6H^2)]$ ไม่เป็นศูนย์ที่ใด: $\min\hat\Delta$ = 1.46e-07), $S^{(3)}$ และ $S^{(4)}$ เป็นฟังก์ชัน analytic ที่ $t=0$ และที่ $\dot H=0$ ทั้งสองจุด **โดยไม่ต้อง tune** (principal part สัมพัทธ์ ≤ 1.7e-47), ของไหลทดสอบที่ couple แบบ minimal **ปกติ** และหน้าต่าง $E_B$ ที่รอดจริงคือ $E_{B,\max}^{(3)}$ = 9.901e+15 GeV, $E_{B,\max}^{(4)}$ = 1.135e+16 GeV — **แต่** ทั้ง C1 และ C2 มี pathology (ค) ที่หลีกเลี่ยงไม่ได้: ณ จุด bounce ($H=0$) ทฤษฎีบทแม่นตรง (SymPy) ให้ $c_s^2(k\to\infty)$ = $(2\,\dot H + \mu^2)/(-2\,\dot H + \mu^2)$ ⇒ $c_s^2-1$ = $4\,\dot H/(-2\,\dot H + \mu^2)$ $>0$ **สำหรับทุก** $\mu^2$ ที่ทำให้ $\dot\Phi^2=\mu^2-2\dot H>0$ (และ $\ge2$ ถ้าต้องการเสถียรทุก $k$); C2 ให้สูตรเดียวกันโดยแทน $\mu^2\to\mu^2_{\rm eff}$ ($(-2\,\dot H - \mu^2_{\rm eff})/(2\,\dot H - \mu^2_{\rm eff})$) — การ scan เต็มให้ $c_s^2\in$ [0.1998, 3.1029] ตามเกณฑ์ที่ภารกิจกำหนด (ถ้า C1 และ C2 พังทั้งคู่ ⇒ ประกาศ NO-GO) จึงเป็น **CUSCUTON NO-GO** ที่มาจากเกณฑ์ superluminality เพียงข้อเดียว

| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| covariant → ADM ถูกต้อง? | ใช่ — identity เต็มของ Lagrangian (รวม $\sqrt{-X_c}$ แม่นตรงและ divergence) ที่ 40 หลัก: residual 1.4e-40 | ตาราง B0 |
| $s_c$? φ_c เป็น 0 DOF? | $\dot H=-(\dot\Phi^2+s_c\mu^2)/2$ ⇒ bounce ได้เฉพาะ $s_c=-1$; สมการ cuscuton ไม่มี $\ddot\phi_c$ | ส่วน 2 |
| พื้นหลัง (40 หลัก) | residual ≤ 3.5e-41 ที่ 9 จุดรวม $\dot H=0$ ทั้งสอง ($t$ = -0.996944881, 1.0000567447); $\min\dot\Phi^2$ = 1.562e-04 > 0 | ตาราง B1 |
| (ก) cusp $\dot\phi_c=0$ ที่ $\dot H=0$? | **ไม่มี** — ทฤษฎีบท H-clock: $\dot\phi_c$ = $w_o/(-2\,\dot H_{\rm bg} + \mu^2)$ ซึ่ง $>0$ เสมอเมื่อ $w_o=\rho+p$ ของสสารอื่น $>0$; บน reconstruction $\min\dot\phi_c$ = 1.000000000000; ใน plug-in ที่ใส่ shear/รังสีถึง 0.3 ก็ยัง $\dot\phi_c\ge$ 0.7916 (bounce ทุกกรณี: ใช่) | ตาราง B2, PLS |
| (ข) ตัวหาร constraint เป็นศูนย์? | **ไม่** ($\min\hat\Delta$ = 1.46e-07); det ของ kernel $3\times3$ มีตัวประกอบ $\mu^2$ ซึ่งตัดกันหมดในทุกสัมประสิทธิ์ทางฟิสิกส์ (assert: ไม่มี $1/\mu^2$ เปล่า) | ตาราง Q, REG |
| (ค) $c_s^2<0$ หรือ $>1$? | $G_S\ge$ 1.66695 > 0, $F_S\ge$ 0.33305 > 0 (ไม่มี ghost/gradient instability) **แต่** $\max c_s^2$ = 3.1029 ที่ $t$ = +1.41 ⇒ **superluminal** (75.5% ของจุด grid ใน $\lvert t\rvert\le2$) — หลีกเลี่ยงไม่ได้ (ทฤษฎีบท) ทั้ง C1, C2 | ตาราง Q, S2 |
| (ง) non-local ทำลาย $\Lambda_{\rm sc}$? | ไม่ทำลาย UV: $g_3\propto E^{ +4.000 }$, $g_4\propto E^{ +8.000 }$ (irrelevant ปกติ); IR มีสาขา relevant $g_3\to C_3/E$ (slope -1.000, $C_3$ = 4.927e-01) ซึ่งแข็งแรงเฉพาะที่ $E\lesssim C_3/\mu\ll H_B$ (super-horizon: เป็น non-linearity คลาสสิก ไม่ใช่ unitarity) | ตาราง LAM, LAM2 |
| $S^{(3)},S^{(4)}$ ที่ $t=0$, $\dot H=0$ | analytic, ไม่ต้อง tune (principal part ≤ 1.7e-47); FD โคแวเรียนต์: $S^{(2)}$ 6.1e-20, $S^{(3)}$ 2.0e-16, $S^{(4)}$ 6.4e-16 (2× nodes 6.4e-16); Ward 1.1e-10 | ตาราง FD, REG, W |
| $E_{B,\max}$ จริง | **9.901e+15 GeV** (cubic) / **1.135e+16 GeV** (quartic); grid 2×: 9.901e+15 / 1.135e+16; ที่ $E_B$ = 1e+16: $T_b/\Lambda_{\min}$ = 8.71 ⇒ hot bounce ไม่ได้ ต้อง cold bounce + delayed reheating | ตาราง LAM |
| minimal matter ($w$ = 1/3, 1/15) | **REGULAR** — Δ จำกัดทุกจุด (local order ≤ 2.3e-05); Weyl $\max\lvert\Phi+\Psi\rvert$ = 8.479e+01 | ตาราง MA, POT |
| $f_{\rm NL}$ สัมบูรณ์ | super-horizon: $f^{\rm equil}_{\rm NL}\to$ -2.1892 ($t_e\to\infty$); ที่ $k_B$ แกว่งตาม $t_e$ (sub-horizon); $\max\lvert f\rvert\sqrt{P_\zeta}$ = 3.94e-04 ≪ 1 | ตาราง FN, FNA |
| ζ / entropic χ / tensor | $T_\zeta-1$ = -7.53e-04 ที่ $k=10^{-3}k_B$ และสเกลเป็น $k^2$ ($(T-1)/k^2$ = -753, -750) ⇒ ζ อนุรักษ์ที่อันดับนำ; $n_s$ = 0.97430 (เป้า P-ACT 0.9743), 0.96490 (Planck); $f^{\rm local}_{\rm NL}$ = -1.2500; $c_T^2=1$ แม่นตรง | ตาราง TR |
| Plug-in 20 วัฏจักร | สอดคล้องทุกวัฏจักร: constraint (DOP853) ≤ 9.8e-12 / 9.8e-12 ($E_B$ = 1e14 / 1e15; Radau cross-check ≤ 7.6e-12 / 1.2e-11 = TENSION เชิงตัวเลขที่พื้น round-off), $\dot\phi_c\in$ [0.791577, 1.066657]; $\Delta N_{\rm cyc}$ = 57.917605 ($E_B$=1e15), ln(aH) โต 100.54 ≥ 60; $T_{\rm rh}$ = 4.992e+12 ≤ $\Lambda_{\min}$ = 1.49e+13 GeV | ตาราง CY, PL |
| GW / BGV | Regime B: $\Omega_{\rm GW}h^2$ = 1.26e-18; Regime A พังที่ m = 25; $\lambda_{\rm past}$ = 1.29e+49 s (past-incomplete) | ตาราง GW |
| GR ปลายทาง | $\log_{10}\mu^2(t_0)$ = -6.678e+102 … -6.415e+110 ⇒ PPN/G_eff/WEP เบี่ยงน้อยกว่าที่วัดได้ใด ๆ | ตาราง LT |

### ตาราง H2H — เปรียบเทียบสามกลไก bounce

| ประเด็น | LQC (M6/M7) | DHOST Ia + γ-crossing (M8/M9) | Cuscuton C1/C2 (M10) |
|:---|:---|:---|:---|
| bounce mechanism | quantum geometry (holonomy), rho <= rho_c | DHOST Ia, NEC violation via P(X), gamma-crossing (Theta~ = 0) | cuscuton (0 DOF, s_c = -1) + ekpyrotic Phi, no gamma-crossing |
| bounce scale E_B | 9.766e+18 GeV (gamma = 0.2375), 8.773e+18 (0.274) | free (EFT) | free (EFT) |
| constraint pole (gamma-crossing) | n/a | YES (simple pole of delta N at t_gamma) | NO (min Dhat = 1.465e-07 > 0) |
| c_s^2 range | 1 (tensor test fields) | 1 (M2a/M9 module, by construction) | [0.1998, 3.1029] (superluminal; > 1 unavoidable at H = 0) |
| S3 at the bounce | n/a | poles at t_gamma, removable by P_XXX tuning (M8) | analytic (no tuning) |
| S4 at the bounce | n/a | poles NOT removable (residual 1.8e-7): QUARTIC NO-GO | analytic (no tuning) |
| E_B,max (Lambda >= 10 H_B, bounce region) | n/a (Planck-scale; EFT invalid: rho_GW^ren ~ rho_c) | 1.436e+15 GeV (cubic, M8); 0 with quartic pole (M9) | 9.901e+15 (cubic), 1.135e+16 GeV (quartic) |
| minimal matter coupling (w = 1/3, 1/15) | regular (GR-like matter) | DIVERGENT (simple pole) (Delta simple pole at t_gamma) | REGULAR |
| f_NL^equil (super-horizon kappa = 0.003, t_e -> inf) | n/a | +29.918 | -2.1892 |
| Omega_GW h^2 (one bounce) | 6.829e-05 (FALSIFIED, BBN x55) | 1.257e-18 (E_B = 1e15) | 1.257e-18 (E_B = 1e15, same a(t)) |
| cyclic dN_cyc (E_B = 1e15) | Janus/shear runaway (M6) | 57.917605 | 57.917605 |
| BGV | past-complete only on shear-runaway wing | past-incomplete (Regime B) | past-incomplete (Regime B) |
| verdict | FALSIFIED (Omega_GW, N_eff) + NO-GO (back-reaction) | QUARTIC STRONG-COUPLING NO-GO | CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes |

**สถานะใหม่:** `OH-10` (cuscuton) → **C1: PATHOLOGY (c_s^2 > 1); C2: PATHOLOGY (c_s^2 > 1, same theorem with mu2_eff)** ⇒ **CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes**. ถ้าผ่อนเกณฑ์ (ค) (ยอมรับ superluminality บนพื้นหลังที่ทำลาย Lorentz — ซึ่ง cuscuton เองมี $c_\pi=\infty$ อยู่แล้ว) แบบจำลองนี้ **รอดเกณฑ์อื่นทั้งหมด** ภายใต้ $E_B\lesssim$ 9.901e+15 GeV — ส่วน 7 อภิปรายราคาทางทฤษฎีของทางเลือกนี้

---

## 1. Conventions, แบบจำลอง และการสร้างพื้นหลัง

* C1: $S=\int\sqrt{-g}\,[R/2+s_c\mu^2(\phi_c)\sqrt{-X_c}-V_c(\phi_c)-\tfrac12(\partial\Phi)^2-V_{\rm ek}(\Phi)]$; C2: C1 $+\,g_1y+g_2y^2+G_3\Box\phi_c$, $G_3=c_1y+c_2y^2$, $y=X_c+1$ (Horndeski: $G_4=1/2$, $G_5=0$)
* gauge: Φ-comoving ($\delta\Phi=0$, $\zeta$ = curvature perturbation ของสนาม ekpyrotic), $\phi_c=t+\pi$, $N=1+\alpha$, $N_i=\partial_i\psi$, $h_{ij}=a^2e^{2\zeta}\delta_{ij}$; หน่วย $t_B=1$, $M=1$; $\mu_B=M/H_B=(\sqrt3/2)(M/E_B)^2$
* พื้นหลัง: $a(t)$ ของ bounce module ของ M9 (ekpyrosis $a\propto\lvert t\rvert^{1/8}$ → bounce → kination); $\mu^2(t)=\tfrac32e^{-(t/0.8)^2+c_1t}$ โดย $c_1$ = -0.00068413035 แก้จาก $\int3\mu^2H\,dt=0$ ⇒ $V_c(+\infty)$ = 1.0e-43; $\dot\Phi^2=\mu^2-2\dot H$, $V_c'=3\mu^2H$, $V_{\rm ek}=3H^2-\dot\Phi^2/2-V_c$
* ทฤษฎีบท H-clock (SymPy, ส่วน 2): ข้อจำกัดของ cuscuton $V_c'(\phi_c)=3\mu^2H$ ทำให้ $H=F(\phi_c)/3$ ($F=V_c'/\mu^2$) และ $\dot\phi_c=3w_o/(3\mu^2-2F')$ — cuscuton เป็น "นาฬิกาของ H"

## 2. Part 1 — covariant → ADM, พื้นหลัง, cusp, เทนเซอร์, GR

**Identity เต็ม (ตาราง B0):** บนการรบกวนแอมพลิจูดจำกัดทั่วไปของ $N,\psi,\zeta,\pi$ (ฟังก์ชันของ $t,x,y$) และฟังก์ชันทดสอบทั่วไป $\mu^2,V_c,\dot\Phi,V_{\rm ek}$ — $\sqrt{-g}L_{\rm cov}$ (Christoffel/Riemann จากอนุพันธ์แม่นตรง, $X_c$ จาก inverse metric เต็ม) เท่ากับ $L_{\rm ADM}+\partial_\mu J^\mu$ ที่ใช้ในทุกการขยาย (residual สูงสุด 1.4e-40)

| $t$ | $\lvert R-(R_3+K_{ij}K^{ij}-K^2+2\nabla(nK)-2\nabla a)\rvert$ | $\lvert -X_c-(u^2-N^2w)/N^2\rvert$ | $\lvert\sqrt{-g}-N\sqrt h\rvert$ | $\lvert\sqrt{-g}L_{\rm cov}-L_{\rm ADM}-\partial_\mu J^\mu\rvert$ | $\sqrt{-g}L_{\rm cov}$ | $-X_c$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| +0.370 | 4.6e-41 | 2.3e-41 | 0.0e+00 | **4.6e-41** | +0.078932 | 0.747047 |
| -1.200 | 4.6e-41 | 4.6e-41 | 0.0e+00 | **1.4e-40** | +1.049267 | 1.075721 |
| +0.050 | 0.0e+00 | 0.0e+00 | 1.1e-41 | **2.3e-41** | -0.343365 | 1.040592 |
| -0.574 | 2.3e-41 | 1.1e-41 | 2.3e-41 | **6.9e-41** | -1.663715 | 0.964218 |

**พื้นหลัง (ตาราง B1, B2):**

| $t/t_B$ | Friedmann | Raychaudhuri | cuscuton constraint | Φ-EOM | $\dot H$ | $\dot\Phi^2$ | $\dot\phi_c$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| -15.000000 | 0.0e+00 | 1.0e-41 | 0.0e+00 | 0.0e+00 | -0.00056 | 0.00111 | 1.000000000000 |
| -3.000000 | 4.7e-42 | 0.0e+00 | 0.0e+00 | 0.0e+00 | -0.03780 | 0.07561 | 1.000000000000 |
| -0.996945 | 4.5e-42 | 9.0e-42 | 0.0e+00 | 9.9e-42 | +0.00000 | 0.31765 | 1.000000000000 |
| -0.300000 | 1.1e-42 | 4.4e-42 | 0.0e+00 | 3.5e-41 | +0.25514 | 0.79321 | 1.000000000000 |
| +0.000000 | 0.0e+00 | 3.8e-42 | 0.0e+00 | 0.0e+00 | +0.33326 | 0.83347 | 1.000000000000 |
| +0.300000 | 1.7e-42 | 4.4e-42 | 0.0e+00 | 1.2e-41 | +0.25530 | 0.79235 | 1.000000000000 |
| +1.000057 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 9.9e-42 | +0.00000 | 0.31415 | 1.000000000000 |
| +3.000000 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 5.2e-42 | -0.02667 | 0.05333 | 1.000000000000 |
| +15.000000 | 0.0e+00 | 7.6e-42 | 0.0e+00 | 1.8e-41 | -0.00148 | 0.00296 | 1.000000000000 |

| กรณี | $t/t_B$ | $\dot\phi_c$ | $X_c$ | หมายเหตุ |
|:---|:---:|:---:|:---:|:---|
| reconstruction ($\phi_c=t$), $\dot H=0$ | -0.99694488160 | 1.000000000000 | −1 | $\dot\Phi^2$ = 0.31765, $\mu^2$ = 0.31765 |
| reconstruction ($\phi_c=t$), $\dot H=0$ | 1.000056744759 | 1.000000000000 | −1 | $\dot\Phi^2$ = 0.31415, $\mu^2$ = 0.31415 |
| reconstruction, min บน $[-20,20]$ | — | 1.000000000000 | — | ไม่มี cusp |
| $\mu$ คงที่ (Boruah et al.) | 0 | 1.00e+00 | -1.00e+00 | $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) |
| $\mu$ คงที่ (Boruah et al.) | 1 | 2.09e-01 | -4.39e-02 | $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) |
| $\mu$ คงที่ (Boruah et al.) | 3 | 7.80e-07 | -6.08e-13 | $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) |
| $\mu$ คงที่ (Boruah et al.) | 6 | 3.71e-25 | -1.38e-49 | $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) |
| $\mu$ คงที่ (Boruah et al.) | 10 | 1.38e-68 | -1.89e-136 | $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) |
| $\mu$ คงที่ (Boruah et al.) | 20 | 3.63e-272 | -0.00e+00 | $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) |

การ reconstruct ให้ $\dot\phi_c=1$ ตลอด (รวมจุด $\dot H=0$) — ไม่ใช่การ tune เฉพาะจุด: ทฤษฎีบท H-clock แสดงว่าสำหรับประวัติใด ๆ $\dot\phi_c=w_o/\dot\Phi^2_{\rm bg}(\phi_c)$ ซึ่งจะเป็นศูนย์ได้ก็ต่อเมื่อ $\rho+p$ ของสสารอื่นทั้งหมดเป็นศูนย์ (ตรวจเชิงตัวเลขในส่วน 5 ด้วย shear/รังสีสูงถึง 0.3 ของความหนาแน่น); ในทางตรงข้าม cuscuton แบบ $\mu$ คงที่ (Boruah et al.) มี $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) — แถวท้ายตาราง B2

**เทนเซอร์:** $\sqrt{-g},X_c,X_\Phi,\Box\phi_c,y$ ไม่ขึ้นกับ $\gamma$ ทุกอันดับ ⇒ action ของเทนเซอร์คือ Einstein–Hilbert: $\ddot\gamma+3H\dot\gamma+k^2\gamma/a^2=0$, $c_T^2=1$ แม่นตรง, $\alpha_M=\alpha_T=\alpha_H=0$ (ไม่มี operator ของการสลาย GW → ππ)

**GR ปลายทาง (ตาราง LT):** ทุกพจน์ของ cuscuton ใน action แปรผันตาม $\mu^2$ หรือ $V_c^{(n)}=d^{n-1}(3\mu^2H)$; วันนี้ $\phi_c-\phi_B=t_0H_B$

| $E_B$ [GeV] | $H_B$ [GeV] | $t_0/t_B$ | $\log_{10}\mu^2(t_0)$ | ขอบเขต $\lvert G_{\rm eff}/G_N-1\rvert,\lvert\gamma-1\rvert,\lvert\beta-1\rvert$ | $\eta_{\rm WEP}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 4.74e+09 | 3.14e+51 | -6.6783e+102 | $<10^{-6.678e+102}$ | 0 (minimal) |
| 1e+15 | 4.74e+11 | 3.14e+53 | -6.6783e+106 | $<10^{-6.678e+106}$ | 0 (minimal) |
| 9.9e+15 | 4.65e+13 | 3.07e+55 | -6.4151e+110 | $<10^{-6.415e+110}$ | 0 (minimal) |

| $t/t_B$ | 10 | 20 | 24 | 30 |
|:---:|:---:|:---:|:---:|:---:|
| $\log_{10}(\mu^2/H^2)$ | -64.7 | -267.7 | -387.0 | -606.7 |
| $V_c/3H^2$ (quadrature 40 หลัก) | 3.1e-41 | 1.2e-40 | 1.7e-40 | 2.7e-40 |

## 3. Part 2 — $S^{(2)}$, ทฤษฎีบท superluminality, $S^{(3)}/S^{(4)}$, FD, Ward, $\Lambda_{\rm sc}$

**Quadratic sector และ C2 (ตาราง Q):** constraint $(\alpha,\psi,\pi)$ เป็นพีชคณิต (kernel สมมาตร $3\times3$); สำหรับ C2 เงื่อนไข "ไม่มีองศาอิสระเพิ่ม" **อนุมานได้** (ไม่ใช่สมมติ): $c_1 = 0$, $g_1 = 4\,g_2 - 12\,c_2\,H$; ภายใต้เงื่อนไขนี้ $G_S^{\rm C2}=G_S^{\rm C1}(\mu^2\to\mu^2_{\rm eff})$ แม่นตรง และ $F_S$ ต่างกันเพียง $192\,H\,P^2\,c_2\,(3\,P^2 + 2\,q^2)\,(3\,H\,c_2 - g_2)/(6\,H^2\,P^2 + 4\,H^2\,q^2 - 24\,H\,P^2\,c_2 + 8\,P^2\,g_2 + P^2\,\mu^2)^2$ ซึ่งหายไปที่ $H=0$

| ปริมาณ | C1 (cuscuton มาตรฐาน) | C2 (extended, หลังเงื่อนไข 0-DOF) |
|:---|:---|:---|
| det ของ kernel constraint $3\times3$ | $-k^4\,(4\,k^2\,\dot a^2 + \dot\Phi^2\,a^4\,\mu^2 + 6\,\dot\Phi^2\,a^2\,\dot a^2)\,a\,\mu^2/8$ | $k^4\,(-8\,a\,g_2 - a\,\mu^2 + 24\,c_2\,\dot a)\,(4\,k^2\,\dot a^2 + 8\,\dot\Phi^2\,a^4\,g_2 + \dot\Phi^2\,a^4\,\mu^2 - 24\,\dot\Phi^2\,a^3\,c_2\,\dot a + 6\,\dot\Phi^2\,a^2\,\dot a^2)/8$ |
| $G_S$ | $P^2\,(3\,P^2 + 2\,q^2)/(6\,H^2\,P^2 + 4\,H^2\,q^2 + P^2\,\mu^2)$ | $G_S^{\rm C1}(\mu^2\to\mu^2_{\rm eff})$ (ผลต่าง = $0$) |
| $F_S$ ที่ $H=0$ | $-3\,P^2/\mu^2 + 2 - 2\,q^2/\mu^2 + 4\,q^2/P^2$ | $F_S^{\rm C1}(\mu^2_{\rm eff})$ + $192\,H\,P^2\,c_2\,(3\,P^2 + 2\,q^2)\,(3\,H\,c_2 - g_2)/(6\,H^2\,P^2 + 4\,H^2\,q^2 - 24\,H\,P^2\,c_2 + 8\,P^2\,g_2 + P^2\,\mu^2)^2$ |
| $c_s^2(k\to0)$ ที่ $H=0$ | $(-6\,\dot H + \mu^2)/(3\,(2\,\dot H - \mu^2))$ | $(-6\,\dot H + \mu^2_{\rm eff})/(3\,(2\,\dot H - \mu^2_{\rm eff}))$ |
| $c_s^2(k\to\infty)$ ที่ $H=0$ | $(2\,\dot H + \mu^2)/(-2\,\dot H + \mu^2)$ | $(-2\,\dot H - \mu^2_{\rm eff})/(2\,\dot H - \mu^2_{\rm eff})$ |
| $c_s^2(\infty)-1$ ที่ $H=0$ | $4\,\dot H/(-2\,\dot H + \mu^2)$ $>0$ | $-4\,\dot H/(2\,\dot H - \mu^2_{\rm eff})$ $>0$ |
| $c_s^2(\infty)$ ที่ขอบหน้าต่างเสถียร ($\mu^2\to6\dot H$) | 2 (ค่าต่ำสุด) | เท่ากัน |
| เงื่อนไข 0 extra DOF | อัตโนมัติ | $c_1 = 0$, $g_1 = 4\,g_2 - 12\,c_2\,H$ |

ที่ $H=0$: $c_s^2(k\to0)$ = $(-6\,\dot H + \mu^2)/(3\,(2\,\dot H - \mu^2))$ — เสถียรทุก $k$ ต้องการ $2\dot H<\mu^2<6\dot H$ ซึ่งบังคับ $c_s^2(k\to\infty)>2$; แม้ยอมให้ IR ไม่เสถียร ก็ยังได้ $c_s^2(\infty)-1$ = $4\,\dot H/(-2\,\dot H + \mu^2)$ > 0 — **superluminality ไม่ขึ้นกับการเลือก $\mu^2(\phi)$, $V_c$ หรือ $g_2,c_2$**

**การ scan เสถียรภาพ (ตาราง S2):**

| grid ($t\times k$) | $\min G_S$ | $\min F_S$ | $\min c_s^2$ (ที่ $t,k$) | $\max c_s^2$ (ที่ $t,k$) | สัดส่วน $c_s^2>1$ (ทั้งหมด / $\lvert t\rvert\le2$) | $\min\hat\Delta$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 8001×121 | 1.666946 | 0.333054 | 0.19980 (+0.00, 1.0e-04) | **3.10291** (+1.405, 1.1e-04) | 0.524 / 0.755 | 1.46e-07 |
| 16001×241 | 1.666946 | 0.333052 | 0.19980 (-0.00, 1.1e-04) | **3.10291** (+1.402, 1.0e-04) | 0.526 / 0.755 | 1.46e-07 |

| $k/k_B$ | 1e-04 | 1e-03 | 1e-02 | 1e-01 | 1e+00 | 1e+01 | 1e+02 |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $c_s^2(t=0)$ | 0.19980 | 0.19980 | 0.19999 | 0.21884 | 1.26619 | 2.56977 | 2.59910 |

**FD โคแวเรียนต์ 50 หลัก (ตาราง FD):** บนพื้นหลังทดสอบรูปปิด $a=(1+t^2)^{1/4}$, $\mu^2=\tfrac32e^{-(t/0.8)^2}$; ฝั่งสูตรใช้ vertex ที่ **ไม่** reduce on-shell (ขา off-shell แบบ Gaussian) พร้อมฟิลด์ constraint ชั้นสอง (คู่ $\alpha_{ab},\psi_{ab},\pi_{ab}$) สำหรับ $S^{(4)}$

| อันดับ | configuration | time nodes × spatial | $h$ | FD covariant ($h$) | FD ($h/2$) | Richardson | สูตร SymPy | rel. ($h$) | rel. (Richardson) |
|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $S^{(2)}$ | หนึ่งโหมด $k=1$ | 192 × 3² | 1e-06 | 9.7550102240311768 | 9.7550102221386818 | 9.7550102215078501 | 9.7550102215078501 | 2.6e-10 | **6.1e-20** |
| $S^{(3)}$ | สามเหลี่ยม (1,0,0),(0,1,0),(−1,−1,0) | 192 × 5² | 1e-06 | 95.592559698032404 | 95.592558452155790 | 95.592558036863585 | 95.592558036863604 | 1.7e-08 | **2.0e-16** |
| $S^{(4)}$ | quadrilateral Q1 + ฟิลด์ constraint ชั้นสอง | 192 × 5² | 1e-06 | 27683.714616559466 | 27683.713626089306 | 27683.713295932586 | 27683.713295932604 | 4.8e-08 | **6.4e-16** |
| $S^{(4)}$ | Q1, time nodes ×2 | 384 × 5² | 1e-06 | 27683.714616559466 | 27683.713626089306 | 27683.713295932586 | 27683.713295932604 | 4.8e-08 | **6.4e-16** |

**ความปกติที่ $t=0$ และ $\dot H=0$ (ตาราง REG) และ Ward identity (ตาราง W):**

| จุด | vertex | $\lvert V\rvert$ scale | principal part สูงสุด (ลำดับ 1..6) | สัมพัทธ์ | local slope ต่ำสุด (1 = analytic) |
|:---|:---:|:---:|:---:|:---:|:---:|
| t=0 ($t$ = 0.0) | S3 | 6.63e+01 | 8.2e-51 | 1.2e-52 | +1.000 |
| Hdot=0 (-) ($t$ = -0.996944881) | S3 | 9.54e+01 | 1.5e-49 | 1.6e-51 | +1.000 |
| Hdot=0 (+) ($t$ = 1.0000567447) | S3 | 9.67e+01 | 1.8e-49 | 1.9e-51 | +1.000 |
| t=0 ($t$ = 0.0) | S4 (Q1) | 1.67e+04 | 2.8e-43 | 1.7e-47 | +0.997 |
| Hdot=0 (-) ($t$ = -0.996944881) | S4 (Q1) | 8.35e+03 | 1.7e-48 | 2.1e-52 | +1.000 |
| Hdot=0 (+) ($t$ = 1.0000567447) | S4 (Q1) | 8.26e+03 | 2.3e-48 | 2.8e-52 | +1.000 |
| t=0 | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 2.2e-24 | — |
| Hdot=0 (-) | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 9.1e-53 | — |
| Hdot=0 (+) | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 3.3e-52 | — |

| $t$ | $3c_0$ | $\dot c_1$ | $\ddot c_2$ | $\lvert3c_0-\dot c_1+\ddot c_2\rvert/\max$ |
|:---:|:---:|:---:|:---:|:---:|
| -5.00 | 7.9631e+00 | 7.9631e+00 | -1.6157e-10 | 2.2e-11 |
| -1.00 | -1.8910e+01 | 9.3527e+01 | 1.1244e+02 | 9.7e-11 |
| -0.30 | -4.7420e+01 | -5.1550e+01 | -4.1302e+00 | 8.6e-11 |
| +0.00 | -5.3989e+01 | -5.9997e+01 | -6.0088e+00 | 3.7e-11 |
| +0.40 | -4.3221e+01 | -4.1455e+01 | 1.7660e+00 | 1.1e-10 |
| +1.00 | -1.9093e+01 | 9.3787e+01 | 1.1288e+02 | 9.7e-11 |
| +3.00 | -1.7076e+00 | -1.9395e+00 | -2.3183e-01 | 7.1e-11 |

**Strong coupling (ตาราง LAM, LAM2):** vertex ของ cuscuton ไม่ใช่พหุนามในโมเมนตัม (มี $1/\nabla^2$ ผ่าน $\psi,\pi$) จึงคำนวณ $g_3(E,t)$, $g_4(E,t)$ จาก vertex แม่นตรงทั้งก้อนที่สเกลพลังงาน $E$ (สามรูปทรงสามเหลี่ยม, quadrilateral Q1–Q4) แยกสาขา IR (relevant) ออกจากสาขา UV (ที่นิยาม cutoff); เกณฑ์ $\min_{\lvert t\rvert\le2}\Lambda\ge10H_B$ และนอก bounce $\Lambda\ge10\lvert H(t)\rvert$ (เหมือน M8)

| $E_B$ [GeV] | $\mu=M/H_B$ | $H_B$ [GeV] | $\min_{\lvert t\rvert\le2}\Lambda^{(3)}/H_B$ (t) | $\min\Lambda^{(4)}/H_B$ (t) | $\Lambda^{(3)}(0)/H_B$ | $\Lambda_{\min}$ [GeV] | $T_b/\Lambda_{\min}$ | $\ge10H_B$ | นอก bounce $\Lambda\ge10\lvert H\rvert$ | $E_{\rm IR}/H_B$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+11 | 5.14e+14 | 4.74e+03 | 3146.810 (+2.00) | 4245.577 (+0.00) | 8047.63 | 1.49e+07 | 2.75e+03 | PASS | PASS | 9.6e-16 |
| 1e+12 | 5.14e+12 | 4.74e+05 | 995.109 (+2.00) | 1342.570 (+0.00) | 2544.88 | 4.72e+08 | 871 | PASS | PASS | 9.6e-14 |
| 1e+13 | 5.14e+10 | 4.74e+07 | 314.681 (+2.00) | 424.559 (+0.00) | 804.76 | 1.49e+10 | 275 | PASS | PASS | 9.6e-12 |
| 1e+14 | 5.14e+08 | 4.74e+09 | 99.511 (+2.00) | 134.261 (+0.00) | 254.49 | 4.72e+11 | 87.1 | PASS | PASS | 9.6e-10 |
| 1e+15 | 5.14e+06 | 4.74e+11 | 31.468 (+2.00) | 40.066 (+2.00) | 80.48 | 1.49e+13 | 27.5 | PASS | PASS | 9.6e-08 |
| 1e+16 | 5.14e+04 | 4.74e+13 | 9.950 (+2.00) | 10.750 (+2.00) | 25.47 | 4.72e+14 | 8.71 | **FAIL** | PASS | 9.6e-06 |
| 1e+17 | 5.14e+02 | 4.74e+15 | 3.146 (+2.00) | 2.890 (+2.00) | 8.11 | 1.37e+16 | 3 | **FAIL** | PASS | 9.6e-04 |

| ปริมาณ | grid 1× | grid 2× |
|:---|:---:|:---:|
| grid ($t\times E$) | 801×221 | 1601×441 |
| $E_{B,\max}^{(3)}$ [GeV] ($\min_{\lvert t\rvert\le2}\Lambda^{(3)}\ge10H_B$) | **9.9012e+15** | 9.9012e+15 |
| $E_{B,\max}^{(4)}$ [GeV] | **1.1350e+16** | 1.1350e+16 |
| นอก bounce ($\Lambda\ge10\lvert H(t)\rvert$): $E_{B,\max}^{(3)}$, $E_{B,\max}^{(4)}$ | 5.89e+17, 4.15e+17 | 5.84e+17, 4.12e+17 |
| ตามตัวอักษร $\min_{t\in[-20,20]}\Lambda\ge10H_B$: (3), (4) | 2.53e+14, 4.58e+14 | 2.53e+14, 4.58e+14 |
| slope IR / UV ของ $g_3(E)$ | -1.000 / +4.000 | -1.000 / +4.000 |
| slope IR / UV ของ $g_4(E)$ | +0.000 / +8.000 | +0.000 / +8.000 |
| $C_3^{\rm IR}$ ($g_3\to C_3/E$), $C_4^{\rm IR}$ ($g_4\to C_4$) | 4.9272e-01, 2.0239e-01 | 4.9272e-01, 2.0239e-01 |
| $C_3^{\rm UV}$ ($g_3\to C E^{4}$), $C_4^{\rm UV}$ ($g_4\to CE^8$) | 5.2380e+00, 2.4992e+00 | 5.2380e+00, 2.4992e+00 |

| $t/t_B$ | -20 | -10 | -5 | -2 | -1 | -0.5 | 0 | 0.5 | 1 | 2 | 5 | 10 | 20 |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\Lambda^{(3)}/H_B$ | 1.59 | 2.65 | 6.58 | 10.2 | 16.5 | 22.5 | 25.5 | 22.5 | 16.5 | 9.95 | 6.22 | 3.82 | 2.3 |
| $\Lambda^{(4)}/H_B$ | 1.72 | 2.79 | 6.3 | 10.9 | 16.3 | 19.9 | 13.5 | 19.9 | 16.3 | 10.8 | 6.77 | 4.25 | 2.62 |
| $10\lvert H\rvert/H_B$ | 0.0625 | 0.124 | 0.288 | 1.32 | 1.66 | 1.33 | 0 | 1.33 | 1.67 | 1.33 | 0.641 | 0.33 | 0.167 |

ข้อสังเกต: (0) ค่าต่ำสุดใน $\lvert t\rvert\le2$ อยู่ที่ขอบ $\lvert t\rvert=2$ (ตาราง LAMt: $\Lambda/H_B$ ลดลงเมื่อออกจาก bounce พร้อมกับ $\lvert H\rvert$) ⇒ $E_{B,\max}$ ขึ้นกับนิยาม bounce region $\lvert t\rvert\le2$ ของ M8 (ใช้เหมือนกันเพื่อเทียบตรง) — นอกช่วงนี้เกณฑ์ที่มีความหมายคือ $\Lambda\ge10\lvert H(t)\rvert$ ซึ่งผ่านทุก $E_B$ ในตาราง; (1) ในสาขา UV $\Lambda^{(3)}\simeq(\mu/C_3^{\rm UV})^{1/4}$ และ $\Lambda^{(4)}\simeq(\mu^2/C_4^{\rm UV})^{1/8}$ ⇒ ทั้งคู่ $\propto\mu^{1/4}$; quartic **ไม่** เข้มกว่า cubic (เทียบ DHOST ใน M9 ที่ quartic เข้มกว่า); (2) เกณฑ์ตามตัวอักษร $\min_{t\in[-20,20]}\Lambda\ge10H_B$ ให้ 2.53e+14 / 4.58e+14 GeV — นอก bounce $H\ll H_B$ จึงต้องเทียบกับ $\lvert H(t)\rvert$ ท้องถิ่น ซึ่งผ่านถึง 5.89e+17 / 4.15e+17 GeV; (3) $T_b/\Lambda_{\min}>1$ ทุก $E_B$ ในตาราง ⇒ hot bounce ไม่ได้ ต้อง cold bounce + reheating หลัง bounce ที่ $T_{\rm rh}\le\Lambda_{\min}$ (ใช้ในส่วน 5)

## 4. Part 3 — minimal matter coupling, $f_{\rm NL}$ สัมบูรณ์, การส่งผ่าน χ และเทนเซอร์

**ของไหลทดสอบ $P=\hat Y^m$, $C=1$ (minimal), $w$ = 1/3 และ 1/15 (ตาราง MA, POT):** ใช้สมการของ M9 (อนุมานจาก action ของของไหลบนเมตริกรบกวน) กับ $\alpha,\psi,\zeta$ ของ cuscuton; Δ คือ density contrast แบบ comoving; DOP853 และ Radau; source grid 40001 vs 80001 ต่างกัน 8.8e-14

| ของไหลทดสอบ | $k$ | จุด | $\Delta$ (DOP853) | $\Delta$ (Radau) | local order | $\lvert\Delta(t_*+10^{-6})-\Delta(t_*-10^{-6})\rvert$ | $\max_t\lvert\Delta\rvert$ | สถานะ |
|:---|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | t=0 | -1.24076843e+02 | -1.24076843e+02 | +5.9e-10 | 3.8e-08 | 1.99e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | Hdot=0 (-) | -8.72691677e+01 | -8.72691677e+01 | +3.9e-06 | 1.8e-04 | 1.99e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | Hdot=0 (+) | -1.64792735e+02 | -1.64792735e+02 | +1.4e-06 | 1.2e-04 | 1.99e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | t=0 | +2.59279642e+01 | +2.59279642e+01 | +3.8e-09 | 5.0e-08 | 3.76e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | Hdot=0 (-) | -2.37678800e+01 | -2.37678800e+01 | -1.6e-05 | 1.9e-04 | 3.76e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | Hdot=0 (+) | +7.72185033e+01 | +7.72185033e+01 | +5.0e-06 | 2.0e-04 | 3.76e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | t=0 | -7.05910086e-02 | -7.05910086e-02 | -5.6e-06 | 2.0e-07 | 1.44e-01 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | Hdot=0 (-) | -1.39928003e-01 | -1.39928003e-01 | -6.5e-07 | 4.7e-08 | 1.44e-01 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | Hdot=0 (+) | -2.64848870e-02 | -2.64848870e-02 | +6.5e-07 | 8.8e-09 | 1.44e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | t=0 | -5.65575873e-02 | -5.65575873e-02 | -2.3e-05 | 6.7e-07 | 2.30e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | Hdot=0 (-) | -2.29353217e-01 | -2.29353217e-01 | -1.3e-07 | 1.5e-08 | 2.30e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | Hdot=0 (+) | +1.12609259e-01 | +1.12609259e-01 | +1.3e-07 | 7.5e-09 | 2.30e-01 | REGULAR |

| $k$ | $\max\lvert\Phi\rvert$ | $\max\lvert\Psi\rvert$ | $\max\lvert\Phi+\Psi\rvert$ (Weyl) | $\max\lvert\delta N\rvert$ | $\max\lvert\zeta\rvert$ | $\Phi,\Psi$ ที่ $t=0$ | $\Phi,\Psi$ ที่ $\dot H=0$ (+) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1 | 1.471e+00 | 1.471e+00 | 2.941e+00 | 7.303e+01 | 2.399e+00 | -1.1302e+00, -1.1302e+00 | -1.4280e+00, -1.4280e+00 |
| 0.01 | 4.239e+01 | 4.239e+01 | 8.479e+01 | 4.211e-02 | 1.000e+00 | -9.7098e-01, -9.7098e-01 | -4.1879e+01, -4.1879e+01 |

ต่างจาก DHOST (M9: Δ มี simple pole ที่ $t_\gamma$) — ที่นี่ไม่มีจุดเอกฐานใด ๆ เพราะ $\delta N=\alpha$ มีตัวหาร $\hat\Delta>0$

**$f_{\rm NL}$ สัมบูรณ์ (ตาราง FN, FNA):** in-in tree level ด้วย vertex ที่ reduce on-shell + boundary term ของ field redefinition ที่ $t_e$ (vertex ที่ไม่ reduce; ขนาดสูงสุด 4.8e-62 — พจน์ $\ddot\zeta$ มาจาก $\dot\pi$ จึง $\propto\mu^2(t_e)\to0$); อินทิเกรตผ่าน $t=0$ ตรง ๆ ไม่มีการตัด; DOP853 vs Radau 1.3e-11, quadrature 2× 2.0e-06, mode rtol 1e-13 1.4e-11

| รูปทรง | $\kappa=k/k_B$ | $t_e$=10 | $t_e$=20 | $t_e$=40 | boundary term (max) | rel. spread | $\hat P_\zeta(t_e=20)$ | $\max\lvert f\rvert\sqrt{A_s}$ |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| equilateral | 1 | -111.914 | -35.1446 | -193.102 | 3.6e-62 | 8.2e-01 | 6.289e-03 | 8.8e-03 |
| squeezed | 1 | -1.9078 | +7.72374 | +20.4473 | 4.8e-62 | 1.1e+00 | 6.289e-03 | 9.4e-04 |
| folded | 1 | +6.13272 | -8.37937 | -28.5717 | 1.2e-62 | 1.2e+00 | 6.289e-03 | 1.3e-03 |
| equilateral | 0.003 | -1.90083 | -1.96358 | -2.01638 | 1.2e-63 | 5.7e-02 | 7.681e-09 | 9.2e-05 |
| squeezed | 0.003 | -2.08061 | -2.15073 | -2.21092 | 1.1e-63 | 5.9e-02 | 7.681e-09 | 1.0e-04 |
| folded | 0.003 | -2.81384 | -2.8688 | -2.91367 | 1.3e-63 | 3.4e-02 | 7.681e-09 | 1.3e-04 |

| $t_e$ | 10 | 20 | 40 | 80 | 160 | fit $f_\infty$ | Richardson (คู่สุดท้าย) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $f_{\rm NL}^{\rm equil}(\kappa=0.003)$ | -1.90083 | -1.96358 | -2.01638 | -2.06091 | -2.09707 | **-2.18923** | -2.18437 |

**การส่งผ่าน (ตาราง TR):** $T_\zeta-1\propto k^2$ (สัมประสิทธิ์ -753 ที่ $k=10^{-3}$ และ -750 ที่ $10^{-2}$) — ζ super-horizon อนุรักษ์ผ่าน bounce ที่อันดับนำ (แถว $k=0.1$ เป็นโหมด sub-horizon ที่ $t=-20$ จึงไม่ใช่การทดสอบ super-horizon; M8 ได้พฤติกรรมเดียวกันบนพื้นหลัง ekpyrotic–DHOST); Wronskian ของ χ เบี่ยง 8.3e-04 เพราะการลบกันของผลคูณขนาดใหญ่ในช่วง growing mode (ไม่ใช่การละเมิดการอนุรักษ์) — $n_s$ ของ DOP853 และ Radau ต่างกัน ≤ 9.2e-09; spectator χ ที่มี $m^2=-\kappa/t^2$ (κ แก้จาก $\nu^2$ ที่อนุมานด้วย SymPy สำหรับ $a\propto\lvert t\rvert^{1/8}$) รักษา $n_s$; เทนเซอร์ใช้ Bogoliubov solver ของ M7 บน $a(t)$ เดียวกัน

| ปริมาณ | ค่า | Radau | หมายเหตุ |
|:---|:---:|:---:|:---|
| $T_\zeta-1$ ($k$ = 0.001, $t$: −20 → +20) | -7.53e-04 | -7.53e-04 | $(T_\zeta-1)/k^2$ = -753.5; Wronskian 6.7e-16 |
| $T_\zeta-1$ ($k$ = 0.01, $t$: −20 → +20) | -7.50e-02 | -7.50e-02 | $(T_\zeta-1)/k^2$ = -750.3; Wronskian 1.3e-15 |
| $T_\zeta-1$ ($k$ = 0.1, $t$: −20 → +20) | -4.82e+00 | -4.82e+00 | $(T_\zeta-1)/k^2$ = -482.2; Wronskian 2.4e-14 |
| χ: $n_s$ ก่อน / หลัง bounce (เป้า 0.9743, κ = 1.654641) | 0.97430 / **0.97430** | 0.97430 | Wronskian 3.2e-04; $\nu^2$ = $64\,\kappa/49 + 25/196$ |
| χ: $n_s$ ก่อน / หลัง bounce (เป้า 0.9649, κ = 1.665546) | 0.96490 / **0.96490** | 0.96490 | Wronskian 8.3e-04; $\nu^2$ = $64\,\kappa/49 + 25/196$ |
| $f_{\rm NL}^{\rm local}$ (conversion C2, $r\to1$) | -1.2500 | — | $-5\,r/6 - 5/3 + 5/(4\,r)$ |
| $I_3=\int k^3n_k\,dk$ (60 / 120 จุด) | 3.00603491e-02 | — | 120 จุด: 3.00585779e-02 |
| $n_k$ ($k$ = 0.01) | 3.12845e+00 | 3.12845e+00 | rel 4.4e-10 |
| $n_k$ ($k$ = 0.3) | 6.12918e-01 | 6.12918e-01 | rel 8.0e-12 |
| $n_k$ ($k$ = 1) | 1.46606e-02 | 1.46606e-02 | rel 2.8e-11 |
| $n_k$ ($k$ = 3) | 1.21688e-06 | 1.21688e-06 | rel 7.3e-09 |

## 5. Part 4 — Full plug-in กับ bounded cyclic ekpyrotic (`OH-7`)

**วัฏจักรรอบนอก (ตาราง CY):** ใช้ `run_cycles` ของ M9 (GR + Φ + modulus + รังสี) กับ module ที่ตอนนี้ถูก realise โดย cuscuton; $E_B\le E_{B,\max}$ ของ M10 และ $T_{\rm rh}\le\Lambda_{\min}(E_B)$

| $E_B$ [GeV] | $T_{\rm rh}$ [GeV] | $\Lambda_{\min}$ [GeV] | วัฏจักร | $\Delta N_{\rm cyc}$ | spread | Radau rel | rtol 1e-13 rel | constraint max | ln(aH) โต | ln shear | คาบ [Gyr] | $T_{\rm rh}/T_c^{\rm EW}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 1.500e+11 | 4.72e+11 | 20 | 56.59198727 | 8.0e-13 | 1.8e-11 | 1.6e-11 | 6.7e-12 | 96.51 | -138.1 | 207.6 | 9.40e+08 |
| 1e+15 | 4.992e+12 | 1.49e+13 | 20 | 57.91760488 | 1.4e-12 | 3.6e-11 | 3.3e-11 | 7.5e-12 | 100.54 | -143.8 | 207.6 | 3.13e+10 |

**Plug-in แบบไม่เชิงเส้นเต็ม (ตาราง PL, PLS):** ระบบ $(a,\Phi,\phi_c)$ + ของไหล + shear พร้อม $V_{\rm ek}(\Phi),\mu^2(\phi_c),V_c(\phi_c)$ ที่สร้างไว้ — $H=H_{\rm bg}(\phi_c)$, $\ddot\Phi=-3H\dot\Phi-V_{\rm ek}'$, $\dot\phi_c=w_o/\dot\Phi^2_{\rm bg}(\phi_c)$; Hamiltonian constraint **ติดตาม** (ไม่บังคับ; $V_c$ แม่นตรงด้วย Gauss–Legendre) ด้วย DOP853 (rtol 1e-14; ผ่าน < 1e-11 ทุกวัฏจักร) และ Radau (rtol 5e-14, atol 1e-16) เป็น cross-check อิสระ (วิถีของสองวิธีตรงกันถึง 5.9e-12); นาฬิกา $s$ และ $\phi_c$ ถูกอินทิเกรตเป็น **ส่วนเบี่ยงจาก $t$** ($u=s-t$, $v=\phi_c-t$) — รุ่นแรกที่อินทิเกรต $s,\phi_c$ ตรง ๆ ให้ constraint ถึง 1.0e-11 (DOP853) และ 3.7e-11 (Radau) เพราะ round-off ของตัวแปรขนาด ~30 (rtol ต่ำสุดของ scipy ≈ 2.2e-14) ; หลังแก้แล้ว DOP853 ผ่านทุกรัน (≤ 9.8e-12) แต่ Radau ให้ค่าสูงสุด 1.2e-11 — ที่ rtol 1e-13 ได้ 1.05e-11 และที่ 5e-14 ได้ค่าข้างต้น: ค่ากระจายไม่มีแนวโน้มตาม tolerance = **พื้น round-off ของ float64** ไม่ใช่การไม่ลู่เข้า จึงรายงานเป็น **TENSION เชิงตัวเลข** ตามจริง (ไม่ปรับ tolerance ต่อเพื่อให้ผ่าน); ทุกวัฏจักรใช้สถานะทางเข้าจริงจากการอินทิเกรตรอบนอก (shear: สมมติ $\Omega_\sigma=1$ ที่ต้นการหดตัว แล้วกดด้วย ln shear ที่วัดได้) และ stress test ที่ shear/รังสีสูงถึง 0.3

| $E_B$ | วัฏจักร | $\max\Omega_{\rm fluids}$ ที่ทางเข้า | $\max\Omega_\sigma$ | constraint max DOP853 (rtol 1e-14) / Radau (rtol 5e-14) | $\dot\phi_c$ min / max | $\max\lvert\Delta\ln a/\Delta\ln a_{\rm module}-1\rvert$ | bounce ทุกวัฏจักร |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 20 | 2.3e-95 | 1.1e-60 | 9.8e-12 / 7.6e-12 | 0.7915765175 / 1.0666574481 | 3.6e-12 | ใช่ |
| 1e+15 | 20 | 1.2e-98 | 3.4e-63 | 9.8e-12 / 1.2e-11 | 0.7915765175 / 1.0666574481 | 3.8e-12 | ใช่ |

| $\Omega_r$ ที่ทางเข้า | $\Omega_\sigma$ ที่ทางเข้า | bounce | $\dot\phi_c$ min / max | constraint max DOP853 / Radau | $\Delta\ln a$ (DOP853 / Radau) | $\Omega_\sigma$ ที่ทางออก | $\dot\Phi_{\rm exit}/\dot\Phi_{\rm bg}-1$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0 | 0 | ใช่ | 1.000000 / 1.000000 | 1.8e-12 / 3.9e-12 | 0.4188094717 / 0.4188094717 | 0.000e+00 | 9.148e-13 |
| 0 | 1e-06 | ใช่ | 0.999999 / 1.000001 | 9.8e-12 / 3.5e-12 | 0.4188094152 / 0.4188094152 | 1.140e-08 | -5.703e-09 |
| 0 | 0.01 | ใช่ | 0.987488 / 1.005610 | 5.4e-12 / 2.2e-12 | 0.4182454066 / 0.4182454066 | 1.143e-04 | -5.717e-05 |
| 0 | 0.3 | ใช่ | 0.791577 / 1.066657 | 3.5e-13 / 7.2e-12 | 0.4029924706 / 0.4029924706 | 3.759e-03 | -1.881e-03 |
| 0.01 | 0 | ใช่ | 0.988977 / 1.004460 | 3.1e-12 / 6.4e-12 | 0.4183356546 / 0.4183356546 | 0.000e+00 | -1.319e-04 |
| 0.3 | 0 | ใช่ | 0.817244 / 1.040081 | 7.1e-13 / 2.1e-12 | 0.4056912050 / 0.4056912050 | 0.000e+00 | -4.172e-03 |
| 0.1 | 0.1 | ใช่ | 0.847178 / 1.037124 | 6.3e-12 / 3.0e-12 | 0.4089285919 / 0.4089285919 | 1.209e-03 | -1.976e-03 |

ข้อสังเกต: cuscuton bounce **ทนต่อ shear/รังสีอย่างยิ่ง** — H ถูกบังคับเป็น $H_{\rm bg}(\phi_c)$ และ $\dot\phi_c$ ปรับตัว (เร่งขึ้นเมื่อ $w_o$ มากขึ้น) โดย bounce เกิดทุกกรณี; ราคาคือการถ่ายพลังงานไปยังส่วน $V_{\rm ek}$ ที่เป็นลบ — ไม่ใช่ข้อจำกัดเชิงพลวัต

**GW, Regime A/B, BGV (ตาราง GW):**

| $E_B$ | $\Omega_{\rm GW}h^2$ (1 bounce) | $f_{\rm peak}$ [Hz] | Regime A: bounce พังที่ m | Regime B: $\Omega^\infty/\Omega_1$ | Regime B $\Omega^\infty h^2$ | $\Delta N_{\min}$ (GW / Tolman) | $\lambda_{\rm past}$ [s] | $r_{\rm relic}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 2.76e-23 | 4.92e+06 | 7 | 1.000000000000 | 2.76e-23 | 0.755 (0.181 / 0.755) | 1.92e+48 | 9.1e-65 |
| 1e+15 | 1.26e-18 | 7.19e+07 | 25 | 1.000000000000 | 1.26e-18 | 0.416 (0.220 / 0.416) | 1.29e+49 | 5.1e-62 |

## 6. Part 5 — Scorecard และ Convergence

47 แถว: PASS 36, PATHOLOGY 1, FALSIFIED 2, CONDITIONAL 5

| หมวด | ปริมาณ | ทำนาย | ข้อมูล / เกณฑ์ | z | สถานะ | หมายเหตุ |
|:---|:---|:---:|:---:|:---:|:---:|:---|
| theory | ghost-free: min G_S over t in [-20,20], k/k_B in [1e-4,1e2] | 1.667 | > 0 | — | PASS |  |
| theory | gradient-stable: min F_S | 0.3331 | > 0 | — | PASS |  |
| theory | max c_s^2 (scalar sound speed squared) | 3.103 | <= 1 (causal/positivity, UV completion) | — | **PATHOLOGY** | c_s^2(UV, H = 0) = (mu2 + 2Hdot)/(mu2 - 2Hdot) > 1 for ANY mu2 (theorem); > 2 if stable for all k |
| theory | constraint determinant Dhat (gamma-crossing analogue) | 1.465e-07 | > 0 for all t, k | — | PASS | no pole of delta N, psi, pi anywhere |
| theory | S3 principal parts at t = 0 and Hdot = 0 | 1.876e-51 | 0 (no pole) | — | PASS |  |
| theory | S4 principal parts at t = 0 and Hdot = 0 | 1.688e-47 | 0 (no pole) | — | PASS |  |
| strong coupling | E_B,max^(3) (min_{|t|<=2} Lambda^(3) >= 10 H_B) | 9.901e+15 | E_B window | — | INFO |  |
| strong coupling | E_B,max^(4) | 1.135e+16 | E_B window | — | INFO |  |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV (hot bounce allowed iff <= 1) | 87.06 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV (hot bounce allowed iff <= 1) | 27.53 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| strong coupling | T_b/Lambda_min at E_B = 1e+16 GeV (hot bounce allowed iff <= 1) | 8.707 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| matter coupling | minimal test fluid m=2,k=1: Delta at t = 0, Hdot = 0 | 3.942e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=1: Delta at t = 0, Hdot = 0 | 1.581e-05 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=2,k=0.01: Delta at t = 0, Hdot = 0 | 5.626e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=0.01: Delta at t = 0, Hdot = 0 | 2.313e-05 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | Weyl ~ Phi + Psi (k=1), max over t | 2.941 | finite | — | PASS |  |
| matter coupling | Weyl ~ Phi + Psi (k=0.01), max over t | 84.79 | finite | — | PASS |  |
| CMB | n_s (entropic chi, kappa for 0.9743) vs P-ACT-LB | 0.9743 | 0.9743+-0.0034 | -0.00 | PASS | transfer through the cuscuton bounce |
| CMB | n_s (entropic chi, kappa for 0.9649) vs Planck 2018 | 0.9649 | 0.9649+-0.0042 | -0.00 | PASS | transfer through the cuscuton bounce |
| CMB | f_NL^local (entropic conversion C2, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | PASS |  |
| CMB | f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> inf) | -2.189 | -26+-47 | +0.51 | PASS | on CMB scales (kappa ~ 1e-50) the bounce contribution is further suppressed |
| theory | perturbativity max |f_NL| sqrt(P_zeta) (E_B,max) | 0.0003942 | << 1 | — | PASS |  |
| GW170817 | c_T - 1 | 0 | (-3e-15, +7e-16) | — | PASS | tensor action = Einstein-Hilbert to all orders (derived) |
| Cassini/LLR/MICROSCOPE | log10 bound on G_eff/G_N - 1, gamma-1, beta-1 today | -6.678e+106 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | PASS | all cuscuton terms ~ mu2(t0); matter minimally coupled (eta = 0) |
| cycles | dN_cyc (E_B = 1e+14) | 56.59 | > 0 (Regime B) | — | PASS | period 207.6 Gyr |
| cycles | ln(aH) growth per contraction (E_B = 1e+14) | 96.51 | >= 60 | — | PASS |  |
| cycles | T_rh / Lambda_min (E_B = 1e+14) | 0.3179 | <= 1 | — | PASS |  |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+14) | 9.404e+08 | >> 4 | — | PASS |  |
| cycles | dN_cyc (E_B = 1e+15) | 57.92 | > 0 (Regime B) | — | PASS | period 207.6 Gyr |
| cycles | ln(aH) growth per contraction (E_B = 1e+15) | 100.5 | >= 60 | — | PASS |  |
| cycles | T_rh / Lambda_min (E_B = 1e+15) | 0.3346 | <= 1 | — | PASS |  |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+15) | 3.13e+10 | >> 4 | — | PASS |  |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+14, 20 cycles + stress) | 9.771e-12 | < 1e-11 | — | PASS |  |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+14) | 7.601e-12 | < 1e-11 | — | PASS | independent implicit integration; trajectory agrees with DOP853 to 4.5e-12 |
| cycles | phi_c' range through every bounce (E_B = 1e+14) | 0.7916 | > 0 (no cusp) | — | PASS | max 1.0667; shear/radiation stress up to 0.3: bounce = True |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+15, 20 cycles + stress) | 9.771e-12 | < 1e-11 | — | PASS |  |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+15) | 1.19e-11 | < 1e-11 | — | TENSION | independent implicit integration; trajectory agrees with DOP853 to 5.9e-12 |
| cycles | phi_c' range through every bounce (E_B = 1e+15) | 0.7916 | > 0 (no cusp) | — | PASS | max 1.0667; shear/radiation stress up to 0.3: bounce = True |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 | — | PASS | f_peak = 4.92e+06 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 | — | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce |
| BGV | lambda_past (E_B = 1e+14) | 1.923e+48 | finite => past-incomplete | — | CONDITIONAL | Regime B dilution forces H_avg > 0 |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 | — | PASS | f_peak = 7.19e+07 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 | — | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 25 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce |
| BGV | lambda_past (E_B = 1e+15) | 1.288e+49 | finite => past-incomplete | — | CONDITIONAL | Regime B dilution forces H_avg > 0 |
| CMB | r_0.05 (current + relic tensors) | 5.141e-62 | < 0.036 (BK18) | — | PASS |  |

| รายการ | ค่า a | ค่า b | rel. | หมายเหตุ |
|:---|:---:|:---:|:---:|:---|
| covariant -> ADM full Lagrangian (40 digits, 4 points) | 1.377532442e-40 | — | 1.4e-40 |  |
| background residuals (40 digits, incl. Hdot = 0 roots) | 3.513662006e-41 | — | 3.5e-41 | < 1e-38 required |
| S2: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 9.755010222 | 9.755010222 | 6.1e-20 | h = 1e-06, 192 nodes; single h: 2.6e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 95.59255804 | 95.59255804 | 2.0e-16 | h = 1e-06, 192 nodes; single h: 1.7e-08 |
| S4: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 27683.7133 | 27683.7133 | 6.4e-16 | h = 1e-06, 192 nodes; single h: 4.8e-08 |
| S4 FD with 2x time nodes | 27683.7133 | 27683.7133 | 6.4e-16 | 384 nodes |
| Ward identity (zeta = const) | 1.059603931e-10 | — | 1.1e-10 | FD in t (h = 1e-5) |
| S2 scan: max c_s^2, 1x vs 2x grid | 3.102905067 | 3.102909658 | 1.5e-06 |  |
| S2 scan: min G_S, 1x vs 2x grid | 1.666946138 | 1.666946138 | 0.0e+00 |  |
| E_B,max^(3): 1x vs 2x (t, E) grid | 9.901189528e+15 | 9.901189528e+15 | 0.0e+00 |  |
| E_B,max^(4): 1x vs 2x (t, E) grid | 1.134973357e+16 | 1.134973357e+16 | 0.0e+00 |  |
| f_NL (equil, kappa = 1, t_e = 20): DOP853 vs Radau | -35.14461612 | -35.14461612 | 1.6e-12 |  |
| f_NL (kappa = 1): 1x vs 2x quadrature | -35.14461612 | -35.14468475 | 2.0e-06 |  |
| f_NL (kappa = 1): mode rtol 1e-12 vs 1e-13 | -35.14461612 | -35.14461612 | 1.0e-11 |  |
| f_NL (equil, kappa = 0.003, t_e = 20): DOP853 vs Radau | -1.963578652 | -1.963578652 | 1.3e-11 |  |
| f_NL (kappa = 0.003): 1x vs 2x quadrature | -1.963578652 | -1.963578652 | 1.0e-10 |  |
| f_NL (kappa = 0.003): mode rtol 1e-12 vs 1e-13 | -1.963578652 | -1.963578652 | 1.4e-11 |  |
| matter Delta (m=2,k=1) DOP853 vs Radau | — | — | 1.7e-11 |  |
| matter Delta (m=8,k=1) DOP853 vs Radau | — | — | 9.0e-11 |  |
| matter Delta (m=2,k=0.01) DOP853 vs Radau | — | — | 2.2e-10 |  |
| matter Delta (m=8,k=0.01) DOP853 vs Radau | — | — | 2.6e-11 |  |
| matter Delta (m=2, k=1): source grid 40001 vs 80001 | -124.0768433 | -124.0768433 | 8.8e-14 |  |
| chi n_s (target 0.9743): DOP853 vs Radau | 0.9742970736 | 0.9742970737 | 9.0e-11 |  |
| chi n_s (target 0.9649): DOP853 vs Radau | 0.9648970685 | 0.9648970777 | 9.2e-09 |  |
| zeta transfer T (k = 0.001): DOP853 vs Radau | 0.9992465083 | 0.9992465083 | 1.3e-15 | Wronskian 6.7e-16 |
| zeta transfer T (k = 0.01): DOP853 vs Radau | 0.9249690708 | 0.9249690708 | 1.9e-13 | Wronskian 1.3e-15 |
| zeta transfer T (k = 0.1): DOP853 vs Radau | -3.822247476 | -3.822247476 | 1.2e-12 | Wronskian 2.4e-14 |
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
| plug-in E_B=1e+14: Delta ln a DOP853 vs Radau (20 cycles) | — | — | 4.5e-12 |  |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 9.771041398e-12 | — | 9.8e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, Radau rtol 5e-14) | 7.601470774e-12 | — | 7.6e-12 | < 1e-11 required |
| plug-in E_B=1e+15: Delta ln a DOP853 vs Radau (20 cycles) | — | — | 5.9e-12 |  |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 9.771041398e-12 | — | 9.8e-12 | < 1e-11 required |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, Radau rtol 5e-14) | 1.190371165e-11 | — | 1.2e-11 | < 1e-11 required |

## 7. คำตัดสินเชิงกลยุทธ์ — พร้อมสำหรับ Technical Working Paper หรือไม่

1. **ตามเกณฑ์ของภารกิจ: CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes.** pathology ที่เหลือมีข้อเดียวคือ (ค) และเป็นทฤษฎีบท (ไม่ใช่ผลของการเลือก profile): ณ $H=0$, $c_s^2(\infty)-1=4\dot H/\dot\Phi^2>0$ สำหรับ C1 และ $4\dot H/(\mu^2_{\rm eff}-2\dot H)>0$ สำหรับ C2 ทุกค่าพารามิเตอร์ที่ยอมให้ $\dot\Phi$ เป็นจริง — ผลลัพธ์นี้ทั่วไปกว่าตัวอย่างที่ scan ($\max c_s^2$ = 3.1029)
2. **ความหมายทางฟิสิกส์ของ (ค):** บนพื้นหลังที่ทำลาย Lorentz ($\dot\phi_c\neq0$) การแพร่ที่เร็วกว่าแสงของ perturbation ไม่ได้ทำให้ EFT ขัดแย้งในตัวทันที (ข้อถกเถียงแบบ k-essence: Babichev–Mukhanov–Vikman 2008) แต่ **ขัดกับ positivity bounds** (Adams et al. 2006) ที่จำเป็นสำหรับ UV completion แบบ Lorentz-invariant/local — รายงานนี้ไม่ได้คำนวณ positivity bound เอง จึงใช้เกณฑ์ (ค) ของภารกิจตามตัวอักษร — ดังนั้นการ "ยอมรับ" (ค) เท่ากับการวางเดิมพันว่า UV completion ไม่ใช่แบบมาตรฐาน (เช่นเดียวกับที่ cuscuton เองมี $c_\pi=\infty$)
3. **ถ้ายอมรับเดิมพันนั้น:** แบบจำลองผ่านทุกข้อที่ DHOST ล้ม (ไม่มี pole, $S^{(4)}$ ปกติ, minimal matter ปกติ) และให้หน้าต่าง $E_B\lesssim$ 9.901e+15 GeV ที่ค่อนข้างกว้าง พร้อม $f_{\rm NL}^{\rm equil}$ super-horizon ≈ -2.1892, $\Omega_{\rm GW}h^2$ (1e15) = 1.26e-18, $n_s$ ตามข้อมูล — แต่ภาค cyclic (`OH-7`) ยังคง **past-incomplete ตาม BGV** (Regime B) เช่นเดียวกับ M9
4. **ข้อเสนอ:** ยังไม่พร้อมเขียน Technical Working Paper ฉบับ "bounce ที่สอดคล้องสมบูรณ์" — พร้อมเพียง **note เชิงลบ/ทฤษฎีบท** ("no-go ของ superluminality สำหรับ cuscuton/extended-cuscuton bounce ที่ $H=0$" + การเปรียบเทียบสามกลไก) ซึ่งตัวเลขทุกตัวในรายงานนี้สนับสนุนได้ทันที; งานถัดไปที่ทำให้ทางเลือกนี้อยู่รอดต้องออกนอก class Horndeski $G_2+G_3$ (เช่น $G_4(\phi,X)$ ที่ทำให้ $c_s^2$ ลดลง — ซึ่งจะเปิด $c_T\neq1$/GW decay ใหม่) หรือแสดง UV completion ที่ยอมรับ superluminality

## 8. ข้อจำกัดและความซื่อตรง

* ทฤษฎีบท superluminality พิสูจน์ที่ $H=0$ (จุด bounce) — ทั้ง C1 และ C2 ใน class ที่กำหนด (C2: $G_2=g_1y+g_2y^2$, $G_3=c_1y+c_2y^2$ หลังเงื่อนไข 0-DOF) ไม่ครอบคลุม $G_3$ ที่เป็นอนุกรมอันดับสูงกว่า $y^2$ (ที่พื้นหลัง $y=0$ พจน์ $y^n$, $n\ge3$ ไม่เข้าสู่ $S^{(2)}$ จึงไม่เปลี่ยนข้อสรุป) และไม่ครอบคลุม $G_4,G_5$
* $E_{B,\max}$ ขึ้นกับขอบเขต bounce region ($\lvert t\rvert\le2t_B$ ตาม M8) เพราะ $\min\Lambda/H_B$ อยู่ที่ขอบ; ถ้าใช้เกณฑ์ตามตัวอักษรทุก $t\in[-20,20]$ จะได้ 2.53e+14 / 4.58e+14 GeV (เข้มกว่ามาก แต่เทียบ $\Lambda$ กับ $H_B$ ในช่วงที่ $\lvert H\rvert\ll H_B$)
* $\Lambda_{\rm sc}$ ใช้เกณฑ์ coupling ไร้มิติจาก vertex แม่นตรง (เหมือน M8/M9) ไม่ใช่ partial-wave unitarity เต็ม; ค่าจริงอาจต่างด้วยตัวประกอบ O(1) ซึ่งเลื่อน $E_{B,\max}$ ด้วยตัวประกอบ O(1)
* ผลระดับวัฏจักร (ΔN, $\Omega_{\rm GW}$, BGV) เหมือน M9 เพราะ cuscuton realise $a(t)$ ของ module เดียวกันแม่นตรง — ความต่างของ M10 อยู่ที่ภาค perturbation ($c_s^2$, $\Lambda$, $f_{\rm NL}$, matter)
* constraint ของ plug-in อยู่ที่พื้น round-off ของ float64: DOP853 ≤ 9.8e-12 / 9.8e-12 (ผ่าน < 1e-11) แต่ Radau cross-check ≤ 7.6e-12 / 1.2e-11 ($E_B$ = 1e14 / 1e15) — เกินเกณฑ์ในบางรัน ⇒ **TENSION เชิงตัวเลข** (วิถีของสองวิธีตรงกันถึง 5.9e-12); การยืนยันที่ < 1e-11 อย่างเคร่งครัดสำหรับ Radau ต้องใช้ ODE แบบความแม่นยำขยาย (ยังไม่ได้ทำ)
