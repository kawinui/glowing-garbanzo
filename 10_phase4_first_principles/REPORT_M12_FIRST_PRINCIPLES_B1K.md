# Phase 4 Mission 7 (M12): ยกระดับ B1+K จาก "reconstruction" สู่ First-Principles Forward Lagrangian
### Cuscuton bounce แบบ 0-DOF ที่ตั้งจาก covariant action แบบ closed form ที่มีค่าคงที่ไม่กี่ตัว แล้วอินทิเกรตไปข้างหน้าจากเฟส ekpyrotic เท่านั้น

> ไฟล์นี้สร้างจาก `M12_report_template.md` ด้วย `M12_report_tables.py` และอ่านค่าจาก `results/M12_results.json` ตัวเลขทุกตัวในเนื้อความและในตารางมาจาก placeholder ไม่มีตัวเลขที่พิมพ์เอง
> โค้ดหลักอยู่ที่ `M12_first_principles_B1K.py` ตารางทั้งหมดอยู่ใน `results/M12_tables.md` และ log อยู่ใน `results/M12_log.txt`
> บางส่วนรันขนานกันเป็นไฟล์ย่อย (`--out`) แล้วรวมเข้า `M12_results.json` ใน Part 5 โดยไม่แก้ตัวเลข (ดู `meta.merged_from`)

---

## 0. คำตัดสินผู้บริหาร (Executive verdict)

**FIRST-PRINCIPLES UPGRADE VERIFIED (FP-1: 7-constant closed-form covariant action, forward integration only)**

**FP-2:** FP-2 VERIFIED AT QUADRATIC ORDER on the specification grids (G_S, F_S > 0, 0 < c_s^2 < 1 at 50 digits, no fold/cusp) under: sg = sign(g_X g_V) = +1, U = sech^4 phi_c (Phi - lam phi_c) (sech^3 has no GR limit), kap = 9.31 (M_H >= sqrt(kap) H_B = 3.05 H_B), c2 = 16.1, lam = 0.838, h0 = 0.318, V0 = 0.223; S3/S4, Lambda_sc and Part 4 were NOT run for FP-2 (the P_phiX cross term is outside the P(X) vertex engine)

| เกณฑ์ | ผล |
|:---|:---|
| zero_reconstruction | **PASS** |
| ghost_free | **PASS** |
| gradient_stable | **PASS** |
| subluminal_50digit | **PASS** |
| positive_cs2 | **PASS** |
| no_constraint_pole | **PASS** |
| no_clock_fold | **PASS** |
| no_cusp | **PASS** |
| no_tachyon_at_bounce | **PASS** |
| S3_S4_regular | **PASS** |
| covariant_FD | **PASS** |
| Ward | **PASS** |
| EB_window | **PASS** |
| technically_natural | **PASS** |
| scale_ordering_1e15 | **PASS** |
| matter_regular | **PASS** |
| fNL_planck | **PASS** |
| plugin | **PASS** |
| basin | **PASS** |

เกณฑ์ที่ผ่าน: 19/19 (ไม่ผ่าน: ไม่มี)
Grand Scorecard 2026: PASS 62/69, TENSION 0, FALSIFIED 2, PATHOLOGY 0, CONDITIONAL 5, INFO 0
รายการที่ไม่ใช่ PASS: Regime A (dN = 0) (E_B = 1e+14) (FALSIFIED); Regime A (dN = 0) (E_B = 1e+15) (FALSIFIED)

**ตัวเลขหลัก (FP-1, ค่าคงที่ 7 ตัว + สเกล $E_B$):**
- ไม่มีผีและไม่มี gradient instability: $\min G_S$ = 3.154910 / 3.154910, $\min F_S$ = 3.151633 / 3.151633 บนกริด 8001×121 / 16001×241 ($|t-t_B|\le20$, $k/k_B\in[10^{-4},10^2]$)
- subluminal ทุกจุด: $c_s^2\in[0.21829,\,0.9996128395]$, จุดที่ $c_s^2\ge1$ มี 0 / 0 จุด, และ $\min(1-c_s^2)$ ที่ 50 หลักแบบไม่มี cancellation = 3.872e-04 / 3.872e-04
- $E_{B,\max}^{(3)}$ = 6.2863e+15 GeV, $E_{B,\max}^{(4)}$ = 6.2735e+15 GeV (กริด 2×: 6.2863e+15 / 6.2735e+15) เทียบกับ M11 ที่ 1.2378e+16 / 1.3172e+16 GeV ได้อัตราส่วน 0.507
- S3/S4 ไม่มีขั้ว: principal part สัมพัทธ์สูงสุด 9.4e-53 (50 หลัก/contour 96 จุด) ที่ $t_B$ และที่ $\dot H=0$ ทั้งสองจุด โดยไม่ต้องจูน (ที่ 50 หรือ 70 หลักกับ contour 48 จุดได้ 3.0e-38 ซึ่งเป็นพื้นจาก aliasing §5.2)
- basin ของ initial data: bounce เรียบ 60/60 และผ่านทุกเกณฑ์บนกริดของ spec 60/60 (100.0%) ส่วน robustness ของพารามิเตอร์ได้ 105/243 (43.2%)
- $f_{\rm NL}^{\rm equil}$ (super-horizon, $t_e\to\infty$) = -1.4667 ($z$ = +0.522 เทียบ Planck $-26\pm47$); M11 ได้ -1.9755
- plug-in 20 วัฏจักร + stress 0.3: Friedmann (constraint-exact) 1.5e-15 (Radau 1.8e-15) ที่ $E_B=10^{15}$, $\min\dot\phi_c$ = 0.02848, fold: ไม่

**ข้อจำกัดที่ต้องอ่านคู่กัน (zero sycophancy):**
1. "First principles" ในงานนี้หมายถึง **ไม่มี reconstruction**: action เป็น closed form และ background ได้จากการอินทิเกรต ODE ไปข้างหน้าเท่านั้น (ตรวจ source แล้ว ดูตาราง ZR) แต่ profile แบบ sech ของ FP-1 **เลือกด้วยมือ** มันไม่ได้มาจากทฤษฎี UV ที่ derive ได้ ส่วน DBI และเครื่องหมายของ portal มีที่มาจากโครงสร้าง UV (brane, heavy exchange) แต่ FP-1 ยังไม่ใช่ UV completion
2. **Portal ใหญ่ ($\hat\kappa=200$)**: ถ้าตีความเป็นการแลก heavy scalar ที่ mixing $\epsilon\le1$ จะได้ $M_H\ge\sqrt{\hat\kappa s_B}\,H_B$ = 14.00 $H_B$ ลำดับสเกล $H_B\ll M_H\le\Lambda_{\rm sc}$ จึง**แคบลงเมื่อ $E_B$ สูงขึ้น** (ตาราง SCALES): ที่ $E_B=10^{15}$ GeV หน้าต่างกว้างเพียง $\Lambda_{\rm sc,min}/M_{H,\min}$ = 1.79 เท่า และปิดที่ $E_B\approx$ 3.10e+15 GeV ก่อนถึง $E_{B,\max}$ ส่วน hierarchy 3 เท่าอยู่ได้ถึง $E_B\approx$ 3.56e+14 GeV ส่วน FP-2 ที่จุดดีที่สุดใช้ portal เล็กกว่ามาก ($\hat\kappa$ = 9.31 ทำให้ $M_H\ge$ 3.05 $H_B$) แต่ผลนี้ตรวจแล้วเฉพาะระดับ quadratic
3. **Cuscuton ยังมี $c_\pi=\infty$** (โหมด constraint แบบ elliptic) และเหนือ $M_H$ ทฤษฎี UV ที่ luminal จะคืน superluminality ของ M11 กลับมาสำหรับ $k\gg M_H$ (ข้อโต้แย้งเชิงโครงสร้าง ยังไม่ใช่ทฤษฎีบท SymPy, §3 แถว heavy mediator)
4. bare Hessian ของศักย์มีทิศ tachyonic ($V_{\Phi\Phi}$ = -172.13 ที่ $t_B$) แต่ $\phi_c$ เป็น constraint field ค่า Hessian บน constraint surface จึงเป็น $m_{\rm eff}^2$ = +30.560 > 0 ที่ $t_B$ และบวกตลอดช่วง $t-t_B\in$(-0.224, +0.317) นอกช่วงนี้ (ทั้งก่อนและหลัง bounce) $\Phi$ ออกจากก้นของ well ($|c\Phi|\gtrsim1$ ซึ่ง $V_{\rm ek}''<0$) และ $m_{\rm eff}^2<0$ ในระดับไม่เกิน 0.99997 เท่าของความโค้งของ scaling attractor (§5.6)
5. การอินทิเกรตแบบ free (สมการครบ 4 ตัว โดยมอนิเตอร์ Friedmann) มี drift สัมบูรณ์คงที่ระดับ 1.6e-11 (หน่วยของพลังงานที่ bounce, $E_B=10^{15}$ GeV) หลัง bounce ซึ่ง portal ทำให้ stiff ค่านี้กลายเป็นค่าสัมพัทธ์ $O(1)$ เมื่อ $3H^2$ ลดลงหลายอันดับใน kination ผลทาง background ทั้งหมดในรายงานจึงใช้รูปแบบ constraint-exact และเก็บรูปแบบ free ไว้เป็น cross-check (§6.6)
6. **หน้าต่างพารามิเตอร์ไม่กว้างทุกทิศ**: กล่อง ±25% (5 มิติ) ผ่าน 105/243 (43.2%) และ sweep 1 มิติชี้ว่าทิศที่แคบที่สุดคือ V0 ∈ [1, 1] (1/15); lam ∈ [0.3, 0.4] (3/15); L4 ∈ [0.631, 1] (3/15) (§4.5) FP-1 จึงเป็นจุดทำงานที่ต้องเลือกค่าคงที่ ไม่ใช่ผลแบบ generic ในทุกทิศของพารามิเตอร์ นอกหน้าต่างจะล้มด้วย clock fold ($D_c\to0$), superluminality หรือ DBI ชน speed limit (§4.5) ส่วน basin ของ initial data กว้าง (60/60)
7. Scorecard มี FALSIFIED 2 แถว ทั้งหมดคือ Regime A ($\Delta N=0$) ของ GW หลายวัฏจักร: bounce พังที่วัฏจักร $m$ = 7 / 28 (1e+14 / 1e+15 GeV) จึงต้องใช้ Regime B เหมือน M9–M11 (เป็นคุณสมบัติของการฝังในจักรวาลวงจร ไม่ใช่ของ action FP-1 โดยตรง; §6.7)

---

## 1. นิยาม อนุสัญญา และ action

Signature $(-,+,+,+)$, $X\equiv g^{\mu\nu}\partial_\mu\Phi\partial_\nu\Phi<0$, $\rho+p=2XP_X$ (spec เขียน $-2XP_X$ ซึ่ง**เครื่องหมายผิด**ใน signature นี้ ตรวจด้วย SymPy แล้ว §2.1), $c_\Phi^2=P_X/(P_X+2XP_{XX})$, และเงื่อนไข Adams $P_{XX}>0\Leftrightarrow c_\Phi^2<1$
หน่วย: $M_{\rm Pl,red}=1$ และเวลามีหน่วย $1/H_B$ ภายใต้นิยาม $E_B^4=\tfrac34M^2H_B^2$ (ใช้เหมือน M8–M11) ดังนั้น $\mu=M/H_B$

**FP-1 (closed form, ค่าคงที่ 7 ตัว):**
$$S=\int d^4x\sqrt{-g}\Big[\tfrac R2-\mu_0\,{\rm sech}^4\phi_c\,\sqrt{-X_c}-L_4\big(\sqrt{1+X/L_4}-1\big)+\tfrac35\mu_0h_0\,{\rm sech}^5\phi_c+V_0\,{\rm sech}(c\Phi)+\tfrac{\hat\kappa}2\,{\rm sech}^6\phi_c\,(\Phi-\lambda\phi_c)^2\Big]$$
ประกอบด้วย cuscuton clock ($H_b=h_0\tanh\phi_c\,{\rm sech}\,\phi_c$ ไกลจาก bounce), ekpyrotic well ที่ชันและมีทางออก ($c=5$), DBI สำหรับ $\Phi$ ($c_\Phi\le1$ โดยโครงสร้าง) และ portal ที่มีเครื่องหมายแบบการแลก heavy scalar ระดับ tree ทุกเทอมของ cuscuton และ portal หายไปแบบ exponential เมื่อ $|\phi_c|\to\infty$ จึงกลับไปเป็น $V_{\rm ek}$ + GR
**FP-2 (heavy-mediator image):** $P=-X/2+c_2X^2+{\rm sg}\sqrt{2c_2\hat\kappa}\,XU$, $V\supset-\tfrac{\hat\kappa}2U^2$, $U={\rm sech}^n\phi_c(\Phi-\lambda\phi_c)$ โดยใช้ $n=4$ (ค่าคงที่ 8 ตัว; $n=3$ ซึ่งเป็น profile เดียวกับ portal ของ FP-1 ไม่มี GR limit, §4.6) cross term $XU$ **บังคับต้องมี**เมื่อ integrate out $\chi_H$ (§3)

Background คำนวณไปข้างหน้าเท่านั้น โดยใช้ $\phi_c$ เป็น clock ($\dot\phi_c>0$), ได้ $H$ จาก cuscuton constraint แบบ exact, $\dot\phi_c$ จากอนุพันธ์ของ constraint, $\ddot\Phi$ จากสมการของ $\Phi$, และเริ่มบน attractor เชิงวิเคราะห์ของโมเดลเองที่ $\phi_c=-20$ ($H<0$, $|\phi_c|\gg\sigma$) **ไม่มี** $a(t)$, $\bar\Phi(\phi_c)$, $\Psi(\Phi)$ หรือ $H(t)$ ใดถูกป้อนเข้าไป
| ปริมาณ | ค่า |
|:---|:---|
| ฟังก์ชันใน pipeline ที่ตรวจ source | 27 |
| token ต้องห้าม | `B1KBackground`, `CuscutonBackground`, `sc_from_bounce`, `M10.TestBackground`, `B1KTestBackground`, `M11.FID`, `cycle_module_forms`, `CycleModuleBackground`, `M9.module_data` |
| พบ | ไม่พบ |
| ผล | **CLEAN** |
| หมายเหตุ | FPTestBackground (closed-form, used only for the covariant FD identity check of the vertex engine) is not a model background |

---

## 2. Part 0 — Audit สูตร generic ของ M11 (erratum)

| รายการ | ค่า | หมายเหตุ |
|:---|:---|:---|
| สูตร F_S แบบ generic ที่ M11 ตีพิมพ์ vs การ derive แบบ function-form | ต่างกันสูงสุด 10.8% | เทอมที่หายเป็นเชิงเส้นใน $\dot{\mathcal K}$: ใช่ |
| สูตรที่แก้แล้ว (เก็บ $\mathcal K(t)$ ไว้ก่อนอนุพันธ์) vs function-form | 0.0e+00 | ตรงกันแบบ exact |
| fiducial M11 (8001×121): $\min F_S$ | 0.679433 → 0.679433 | ค่าสุดขั้วอยู่ที่ $H\dot{\mathcal K}=0$ |
| fiducial M11: $\max c_s^2$ ($\|t\|\le6$) | 0.999914 → 0.999914 | $\max\|\delta c_s^2\|$ = 7.49e-02 |
| หน้าต่าง robustness ของ M11 | 34/108 → **36/108** | configuration ที่เปลี่ยนผล: 2 |
| ข้อสรุป | M11 fiducial verdict unchanged (extrema sit where H dKap/dt = 0); window 34/108 -> 36/108 | erratum ของ M11 |

สูตร $F_S$ แบบ generic ที่ M11 ใช้สแกนตกเทอมที่เป็นเชิงเส้นใน $\dot{\mathcal K}$ เพราะแทน $\mathcal K$ เป็นค่าคงที่**หลัง**การหาอนุพันธ์ ทำให้ค่าต่างกันได้ถึง 10.8% แต่คำตัดสินของ fiducial M11 ไม่เปลี่ยน เพราะค่าสุดขั้วอยู่ที่ $H\dot{\mathcal K}=0$ ส่วนหน้าต่าง robustness เปลี่ยนเป็น 34/108 → 36/108 สูตรที่แก้แล้วถูกใช้ทุกที่ใน M12 และตรวจกับการ derive แบบ function-form แบบ exact แล้ว

---

## 3. Part 1 — Anatomy เชิงสัญลักษณ์แบบ exact (SymPy residual 0)

| ปริมาณ (SymPy, residual 0) | ผล | หมายเหตุ |
|:---|:---|:---|
| $\rho$, $p$ ของ $P(X)$ ใน $(-,+,+,+)$ | $2\,X\,P_X - P$, $P$ | $\rho+p=2XP_X$ (spec เขียน $-2XP_X$: เครื่องหมายผิด) |
| $c_\Phi^2$ | $P1/(P1 - 2\,P2\,\dot\Phi^2)$ (P1 = $P_X$, P2 = $P_{XX}$) | $c_\Phi^2-1$ = $2\,P2\,\dot\Phi^2/(P1 - 2\,P2\,\dot\Phi^2)$ |
| forward amplitude ของ $c_2X^2$ | $4\,c_\Phi^2\,s^2$ | P_XX > 0 <=> c_Phi^2 < 1 (given P_X < 0, X < 0) |
| minisuperspace: EL ของ $\phi_c$ = constraint $3\mu^2H+\mu^2_\Phi\dot\Phi=V_\phi$ | residual 0 (ไม่มี $\ddot\phi_c$, $\dot\phi_c$: ใช่) | ครอบคลุม $\mu^2(\phi_c,\Phi)$ |
| $\frac{d}{dt}(3\mu^2H)=V_{\phi\phi}\dot\phi_c+V_{\phi\Phi}\dot\Phi$ | residual 0 | Raychaudhuri บน Friedmann surface: residual 0 |
| forward clock: phi_c' [ (3/2) mu2^2 + 3 mu2' H - V_phiphi ] = (3/2) mu2 w + V_phiPhi Phi' | residual 0 | สมการที่ engine ใช้ |
| decoupling identity (canonical frame) | G_S symbolic residual 0, exact residual 0 ที่ 12 จุดสุ่ม | $m=\mu^2\dot\phi_c$, $\mathcal K=V_{\phi\Phi}\dot\phi_c\dot\Phi$ |
| $c_s^2(k\to\infty)\|_{H=0}$ | $c_\Phi^2\,(4\,\dot H + w)/w$ | ไม่ขึ้นกับ $\mathcal K$ และ $P_{\phi X}$ |
| $c_s^2(k\to0)\|_{H=0}$ | $-(-12\,\dot H^2\,c_\Phi^2\,w + 4\,\dot H^2\,w - 4\,\dot H\,\mathcal K\,c_\Phi^2 - 6\,\dot H\,c_\Phi^2\,w^2 + 4\,\dot H\,w^2 + w^3)/(w\,(6\,\dot H\,w + 2\,\mathcal K + 3\,w^2))$ | |
| $F_S(k\to0)>0$ | $\mathcal K>$ $w\,(2\,\dot H + w)\,(-6\,\dot H\,c_\Phi^2 + 2\,\dot H + w)/(4\,\dot H\,c_\Phi^2)$ | $G_S(k\to0)>0$: $\mathcal K>$ $-3\,w\,(2\,\dot H + w)/2$ |
| $c_s^2(\infty)\le1$ | $c_\Phi^2\le$ $w/(4\,\dot H + w)$ | threshold ต่ำสุด $\mathcal K^*$ = $(2\,\dot H + w)\,(8\,\dot H^2 + w^2)/(4\,\dot H)$ |
| เครื่องหมาย/ขอบล่างของ $V_{\phi_c\Phi}$ | V_(phi Phi) Phi' > mu2 (w^2 + 8 Hdot^2)/(4 Hdot) >= sqrt(2) mu2 w | AM–GM: $\sqrt2\,w$ |
| clock: $D_c$ | D_c = 3 mu2 w/(2 phi_c') + Kap/phi_c'^2 | $\mathcal K\ge0$, $\dot\phi_c>0\Rightarrow D_c>0$ |
| fold Jacobian ที่ $H=0$ | C_phi = (Kap - 3 mu2 phi_c' Hdot)/phi_c'^2 | ที่ threshold: $\mathcal K^*-3m\dot H$ = $(-2\,\dot H + w)\,(2\,\dot H + w)^2/(4\,\dot H)$ > 0 iff $w>2\dot H$ |
| heavy mediator (tree) | $\chi$ = J/M^2 - J''/M^4 + J''''/M^6; $L_{\rm eff}$ = J^2/(2M^2) + J'^2/(2M^4) + O(M^-6)  (covariant: J^2/(2M^2) - (dJ)^2/(2M^4)) | $P_{XX}$ = $g_X^2/(Lambda_H^2\,M^2)$ > 0 อัตโนมัติ |
| induced potential / cross term | $-U^2\,g_V^2/(2\,M^2)$; cross = $g_V\,g_X/(Lambda_H\,M^2)$ = $\sqrt2\,sqrt(c_2)\,sqrt(kappa_hat)$ | V_φΦ > 0 ได้ แต่ V_ΦΦ < 0 (ทิศ tachyonic ของ U) |
| covariant → ADM (40 หลัก, finite amplitude) | max residual 1.4e-40 | เทอม FP: 1.1e-41 |

**สรุปทฤษฎีบท ($H=0$):**
- $c_s^2(\infty)=c_\Phi^2(1+4\dot H/w)$ ไม่ขึ้นกับ $\mathcal K$ หรือ $P_{\phi X}$ ดังนั้น subluminality ใน UV ต้องการ $c_\Phi^2\le w/(w+4\dot H)$ **ที่ bounce** ซึ่ง FP-1 ทำได้ด้วย DBI ใกล้ speed limit
- IR ($F_S(k\to0)>0$) ต้องการ $\mathcal K$ เกินค่า threshold จึงบังคับให้ $V_{\phi_c\Phi}\dot\Phi>\mu^2(w^2+8\dot H^2)/(4\dot H)\ge\sqrt2\mu^2w$ (เครื่องหมายบวก)
- Clock: $D_c=3\mu^2w/(2\dot\phi_c)+\mathcal K/\dot\phi_c^2>0$ เมื่อ $\mathcal K\ge0$ ไม่มี fold แบบไดนามิก และที่ threshold จะได้ $C_\phi>0\Leftrightarrow w>2\dot H$ (เข้ากันได้กับ IR stability)
- Heavy mediator: integrate out $\chi_H$ แล้วได้ $P_{XX}=g_X^2/(M^2\Lambda^2)>0$ อัตโนมัติ, $V_{\rm ind}=-g_V^2U^2/(2M^2)$ ให้เครื่องหมาย $V_{\phi\Phi}>0$ ที่ต้องการ (เมื่อ $\lambda>0$) แต่ต้องแลกกับ $V_{\Phi\Phi}<0$ (§5.6) และ cross term $\sqrt{2c_2\hat\kappa}XU$ ต้องมีเสมอ

---

## 4. Part 2 — โมเดล forward, การอินทิเกรต, basin, robustness

### 4.1 Fiducial forward run
| ปริมาณ | ค่า | หมายเหตุ |
|:---|:---|:---|
| พารามิเตอร์คงที่ (7) | mu0 = 1.5, h0 = 0.166667, V0 = 1, c = 5, L4 = 1, kap = 200, lam = 0.333333 | + สเกล $E_B$ |
| เริ่ม (forward) | $\phi_{c,i}$ = -20, $\Phi_i$ = -8.127816 (attractor เชิงวิเคราะห์ของโมเดล) | $H_i<0$, $\|\phi_c\|\gg\sigma$ |
| bounce | $\phi_c$ = -0.081352, $t$ = 1.1644e+08 หลังจุดเริ่ม | |
| $\dot H=0$ | $t-t_B$ = -0.3187, +0.3641 | |
| DOP853 vs Radau ($\|t-t_B\|\le25$) | Φ 1.9e-10, H 1.0e-09 | rtol 1e-13 |
| free vs constraint-exact | ΔΦ 5.0e-10, ΔH 1.1e-09 | |
| Friedmann (free form) ในหน้าต่าง | rel 3.6e-09, abs 2.5e-11 | drift คงที่ (neutral) |
| $\min\dot\phi_c$ (cusp) | 8.59e-09 | > 0 |
| $\min D_c$; การเปลี่ยนเครื่องหมาย $C_\phi$ | 8.93e-43; 0 ครั้ง | ไม่มี fold |
| EL อิสระ (40 หลัก) ที่ $t_B$, $\dot H=0$ ทั้งสอง | max residual 8.0e-41 | < 1e-38 |

### 4.2 Profiles ผ่าน bounce
| $t-t_B$ | $H$ | $\dot H$ | $w$ | $c_\Phi^2$ | $m=\mu^2\dot\phi_c$ | $\mathcal K$ | $\mathcal K/\mathcal K_{\min}$ | $\dot\phi_c$ | $C_\phi$ | $\min_k G_S$ | $\min_k F_S$ | $\max_k c_s^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| -20.00 | -4.02e-03 | -2.02e-04 | 4.05e-04 | 0.9996 | 2.19e-09 | 1.76e-12 | — | 4.58e-02 | 1.47e-09 | 12.503 | 12.498 | 0.9996 |
| -10.00 | -8.09e-03 | -8.18e-04 | 1.64e-03 | 0.9984 | 6.11e-08 | 2.80e-10 | — | 9.57e-02 | 4.69e-08 | 12.513 | 12.494 | 0.9985 |
| -6.00 | -1.36e-02 | -2.30e-03 | 4.60e-03 | 0.9954 | 7.76e-07 | 1.31e-08 | — | 1.66e-01 | 6.70e-07 | 12.538 | 12.483 | 0.9958 |
| -3.00 | -2.76e-02 | -9.44e-03 | 1.89e-02 | 0.9813 | 2.82e-05 | 2.92e-06 | — | 3.52e-01 | 2.99e-05 | 12.653 | 12.433 | 0.9834 |
| -2.00 | -4.19e-02 | -2.15e-02 | 4.33e-02 | 0.9576 | 2.48e-04 | 7.66e-05 | — | 5.47e-01 | 3.09e-04 | 12.851 | 12.359 | 0.9636 |
| -1.50 | -5.62e-02 | -3.82e-02 | 7.76e-02 | 0.9254 | 1.18e-03 | 8.01e-04 | — | 7.42e-01 | 1.70e-03 | 13.134 | 12.273 | 0.9374 |
| -1.00 | -8.42e-02 | -8.09e-02 | 1.72e-01 | 0.8421 | 1.03e-02 | 2.10e-02 | — | 1.11e+00 | 1.90e-02 | 13.958 | 12.074 | 0.8718 |
| -0.60 | -1.30e-01 | -1.51e-01 | 4.20e-01 | 0.6590 | 1.18e-01 | 8.46e-01 | — | 1.68e+00 | 3.20e-01 | 16.459 | 11.737 | 0.7412 |
| -0.30 | -1.64e-01 | 3.83e-02 | 9.51e-01 | 0.3991 | 1.03e+00 | 2.18e+01 | 1.45 | 2.25e+00 | 4.30e+00 | 22.103 | 12.461 | 0.6521 |
| -0.13 | -1.14e-01 | 6.15e-01 | 1.41e+00 | 0.2685 | 2.64e+00 | 8.75e+01 | 9.39 | 2.46e+00 | 1.36e+01 | 23.558 | 9.093 | 0.6576 |
| +0.00 | -4.42e-09 | 1.03e+00 | 1.67e+00 | 0.2185 | 3.74e+00 | 1.46e+02 | 8.84 | 2.53e+00 | 2.10e+01 | 22.184 | 4.999 | 0.7572 |
| +0.17 | 1.59e-01 | 7.19e-01 | 1.54e+00 | 0.2414 | 2.98e+00 | 1.08e+02 | 8.39 | 2.49e+00 | 1.64e+01 | 21.449 | 6.984 | 0.5322 |
| +0.30 | 2.18e-01 | 1.78e-01 | 1.20e+00 | 0.3204 | 1.56e+00 | 4.30e+01 | 4.32 | 2.36e+00 | 7.59e+00 | 19.351 | 8.805 | 0.5301 |
| +0.60 | 1.91e-01 | -1.87e-01 | 5.58e-01 | 0.5764 | 1.85e-01 | 1.94e+00 | — | 1.82e+00 | 6.19e-01 | 12.021 | 7.292 | 0.6286 |
| +1.00 | 1.31e-01 | -1.07e-01 | 2.28e-01 | 0.7962 | 1.39e-02 | 4.40e-02 | — | 1.19e+00 | 3.43e-02 | 8.229 | 6.596 | 0.8076 |
| +1.50 | 9.36e-02 | -5.13e-02 | 1.04e-01 | 0.9013 | 1.41e-03 | 1.59e-03 | — | 7.75e-01 | 3.00e-03 | 6.551 | 5.916 | 0.9045 |
| +2.00 | 7.42e-02 | -2.95e-02 | 5.94e-02 | 0.9424 | 2.79e-04 | 1.52e-04 | — | 5.61e-01 | 5.62e-04 | 5.715 | 5.390 | 0.9436 |
| +3.00 | 5.41e-02 | -1.37e-02 | 2.75e-02 | 0.9729 | 3.03e-05 | 6.21e-06 | — | 3.55e-01 | 5.93e-05 | 4.829 | 4.698 | 0.9731 |
| +6.00 | 3.23e-02 | -3.97e-03 | 7.95e-03 | 0.9921 | 8.31e-07 | 3.53e-08 | — | 1.64e-01 | 1.67e-06 | 3.848 | 3.817 | 0.9921 |
| +10.00 | 2.21e-02 | -1.67e-03 | 3.33e-03 | 0.9967 | 6.67e-08 | 9.35e-10 | — | 9.50e-02 | 1.41e-07 | 3.437 | 3.426 | 0.9967 |
| +20.00 | 1.28e-02 | -5.20e-04 | 1.04e-03 | 0.9990 | 2.43e-09 | 7.66e-12 | — | 4.59e-02 | 5.44e-09 | 3.155 | 3.152 | 0.9990 |

### 4.3 Scan $(t,k)$ บนกริดของ spec + ตรวจ 50 หลัก
| กริด | $\min G_S$ | $\min F_S$ | $c_s^2$ range | จุด $c_s^2\ge1$ | $\min(1-c_s^2)$ 50 หลัก | long double vs 50 หลัก | $\min(1-c_s^2)/(1-c_\Phi^2)$ | $\min\hat\Delta/m$ |
|:---|---:|---:|:---|---:|---:|---:|---:|---:|
| 8001x121 | 3.154910 | 3.151633 | [0.21829, 0.9996128395] | 0 | 3.872e-04 (400 จุด) | 6.7e-12 | 0.31070 | 9.14e-08 |
| 16001x241 | 3.154910 | 3.151633 | [0.21829, 0.9996128395] | 0 | 3.872e-04 (400 จุด) | 7.9e-13 | 0.31070 | 9.14e-08 |

### 4.4 Basin ของ initial data
| ปริมาณ | ค่า |
|:---|:---|
| จำนวน trajectory | 60 ($\phi_{c,i}$ × $\Delta\Phi_i$ × $(\Omega_r,\Omega_\sigma)$ ≤ 0.3) |
| initial data ที่ admissible (Friedmann มีคำตอบจริง) | 60 |
| bounce เรียบ (กริด 801×41 bounce-dense) | 60 |
| ผ่านทุกเกณฑ์ (801×41) | 60 (100.0%) |
| bounce เรียบ (ไม่มี cusp/fold, $D_c>0$) | **60/60** (100.0%) |
| ผ่านทุกเกณฑ์บน 8001×121 **และ** 16001×241 (+ 50 หลัก) | **60/60** (100.0%) |
| สัดส่วนของไหลสูงสุดที่ bounce | 1.11e+05 |

เพราะ cuscuton เป็น 0-DOF ที่ clock $\phi_{c,i}$ ค่า $(\Phi_i,\dot\Phi_i)$ จึงสัมพันธ์กันผ่าน Friedmann ที่ $H_i=H_b(\phi_{c,i},\Phi_i)$ ดังนั้นการเลื่อน $\Phi_i$ ออกจาก attractor และการใส่ของไหล ($\Omega_r,\Omega_\sigma\le0.3$) ก็คือการสแกน $\dot\Phi_i$ ที่อนุญาต ของไหลถูกเจือจางมากโดย ekpyrosis ก่อนถึง bounce (ตาราง BASIN) จึงใช้ quadratic action แบบ $\Phi$ + cuscuton ได้ที่ bounce

### 4.5 Robustness ของพารามิเตอร์
กล่อง ±25% (5 มิติ, 243 จุด) รอบ fiducial:
| แกนพารามิเตอร์ | ค่า | ผ่าน (ต่อค่า) |
|:---|:---|:---|
| kap | 100, 200, 300 | 37, 35, 33 |
| lam | 0.28, 0.3333, 0.39 | 26, 34, 45 |
| L4 | 0.8, 1, 1.25 | 53, 37, 15 |
| h0 | 0.15, 0.1667, 0.2 | 33, 35, 37 |
| V0 | 0.8, 1, 1.25 | 36, 69, 0 |
| **รวม** | 243 configuration | **105/243** (43.2%) |

รูปแบบของความล้มเหลว:
- 57 configuration เป็น **superluminal** (V0 = 0.8: 45, V0 = 1: 12; L4 = 0.8: 1, L4 = 1: 17, L4 = 1.25: 39) ส่วนใหญ่เมื่อ $V_0$ เล็กลงหรือ $L_4$ ใหญ่ขึ้น ใน sweep 1 มิติสองทิศนี้ทำให้ $\Phi$ relativistic น้อยลง ($\gamma_{\max}$ ของจุด superluminal = [1.23, 1.98] เทียบกับ 2.15 ที่ fiducial) คือ $c_\Phi^2=1/\gamma^2$ เข้าใกล้ 1 ซึ่งสอดคล้องกับเงื่อนไข UV ที่ bounce $c_\Phi^2\le w/(w+4\dot H)$ (§3) ส่วนในทิศ $\hat\kappa,\lambda,c,\mu_0$ superluminality เกิดโดย $\gamma$ ไม่ลดลง ($\gamma_{\max}\in$[2.15, 3.75]) จึงไม่ได้มาจาก $c_\Phi^2\to1$ อย่างเดียว (ตำแหน่ง $(t,k)$ ของค่าสูงสุดไม่ได้บันทึกใน map นี้)
- 67 configuration ไปชน **clock fold หลัง bounce** ที่ $\phi_c\in$ [1.80, 4.21] ($t-t_B\in$[0.84, 4.92]; หลัง bounce 67/67) ทั้งหมดอยู่ที่ $V_0$ = 1.25 (well ลึกขึ้น): $D_c\to0$ ทำให้ $|\dot\phi_c|\to\infty$ แล้วเปลี่ยนเครื่องหมาย คือ constraint surface ของ cuscuton พับและนาฬิกาต้องเดินถอยหลัง ไม่ใช่ cusp ($\dot\phi_c\to0$) ตามที่ label ของ event เดิมเขียนไว้ (ตาราง STOPS)
- 14 configuration bounce แล้วแต่ไปไม่ถึงหน้าต่าง $|t-t_B|\le20$ ก่อน $\phi_c=8$
- ค่าที่ไม่มี configuration ใดผ่านเลย: V0 = 1.25


Sweep 1 มิติ (ตัวอื่นคงที่ที่ fiducial) เพื่อหาขอบของหน้าต่าง:
| พารามิเตอร์ (ตัวอื่นคงที่ที่ fiducial) | ค่า fiducial | ช่วงที่สแกน | ช่วงที่ผ่านทุกเกณฑ์ | จำนวนที่ผ่าน | จุดที่ไม่ผ่าน: สาเหตุ (จำนวน) |
|:---|---:|:---|:---|---:|:---|
| kap | 200 | [5, 2e+03] (15 จุด) | [65.2, 1.3e+03] | 8/15 | superluminal+ghost/gradient 5; superluminal 1; ghost/gradient 1 |
| lam | 0.3333 | [0.1, 0.8] (15 จุด) | [0.3, 0.4] | 3/15 | จัดประเภทไม่ได้ในงบเวลา (DBI ชน speed limit) 7; superluminal 5 |
| L4 | 1 | [0.2, 5] (15 จุด) | [0.631, 1] | 3/15 | superluminal 7; clock fold หลัง bounce 3; clock fold ก่อน bounce 1; ไปไม่ถึงหน้าต่าง $\|t-t_B\|\le20$ 1 |
| h0 | 0.1667 | [0.05, 0.45] (15 จุด) | [0.05, 0.45] | 15/15 | — |
| V0 | 1 | [0.2, 5] (15 จุด) | [1, 1] | 1/15 | clock fold ก่อน bounce 5; superluminal+ghost/gradient 4; superluminal 3; clock fold หลัง bounce 2 |
| c | 5 | [3, 9] (13 จุด) | [5, 6] | 3/13 | จัดประเภทไม่ได้ในงบเวลา (DBI ชน speed limit) 5; clock fold ก่อน bounce 2; clock fold หลัง bounce 2; superluminal 1 |
| mu0 | 1.5 | [0.6, 3] (13 จุด) | [1.4, 2] | 4/13 | superluminal+ghost/gradient 4; clock fold ก่อน bounce 3; clock fold หลัง bounce 1; superluminal 1 |

เรียงจากหน้าต่างแคบไปกว้าง (สัดส่วนจุดที่ผ่าน): V0 ∈ [1, 1] (1/15); lam ∈ [0.3, 0.4] (3/15); L4 ∈ [0.631, 1] (3/15); c ∈ [5, 6] (3/13); mu0 ∈ [1.4, 2] (4/13); kap ∈ [65.2, 1.3e+03] (8/15); h0 ∈ [0.05, 0.45] (15/15)

วิธีการ: 101 จุดรันขนาน 4 process แต่ละจุดใช้ DOP853 (rtol $10^{-11}$ เหมือน robustness map) ภายในงบเวลา 300 วินาที ถ้าเกินงบจะรันใหม่ด้วย Radau (rtol $10^{-10}$) ภายในงบเท่ากัน
(เวลามัธยฐานต่อจุด 0.6 วินาที; ใช้ Radau 0 จุด) จุดที่ยังไม่จบในงบทั้งสองนับเป็น**ไม่ผ่าน**เสมอ (ไม่ถูกนับว่าผ่านหรือ falsified): มี 12 จุด (lam = 0.5, lam = 0.55, lam = 0.6, lam = 0.65, lam = 0.7, lam = 0.75, lam = 0.8, c = 7, c = 7.5, c = 8, c = 8.5, c = 9) ซึ่งสนาม $\Phi$ ถูกดันเข้าหา speed limit ของ DBI: ณ จุดที่หยุด $\gamma=1/\sqrt{1+X/L_4}\ge5.39e+03$ (คือ $c_\Phi^2=1/\gamma^2\le3.4e-08$) เทียบกับ $\gamma\le2.82$ ตลอด trajectory ของทุกจุดที่ผ่าน
รอบแรกแบบ serial ซึ่งไม่มีงบเวลาค้างอยู่ที่ c = 7 นาน 3.6 ชั่วโมงจึงถูกหยุด แถวที่คำนวณเสร็จแล้วถูกดึงออกจากหน่วยความจำของ process ก่อนหยุด (`results/M12_edges_firstpass_partial.json`)
และให้ผลตัดสินตรงกับรอบใหม่ 83/83 จุด ($|\Delta\,{\rm margin}_3|\le$0.0e+00)

**การจำแนกการหยุดของนาฬิกา (fold หรือ cusp):** event ของ forward run คือการเปลี่ยนเครื่องหมายของ $\dot\phi_c$ ซึ่งเกิดได้ทั้งผ่านศูนย์ (cusp) และผ่าน pole (fold) จึงนำการหยุดทั้ง 86 กรณีจาก robustness map และ edge sweeps มารันซ้ำ แล้วไล่เข้าหาจุดหยุดบนคำตอบ ($10^{-2}\to10^{-6}$ ก่อนจุดหยุด): $|D_c|$ ลดลงอย่างน้อย 9.4e+03 เท่า และ $|\dot\phi_c|$ เพิ่มขึ้นอย่างน้อย 7.2e+03 เท่า ทุกกรณี จึงเป็น **fold 86 กรณี, cusp 0 กรณี** และรูปแบบ constraint-exact จากข้อมูลเริ่มต้นเดียวกันให้ pole ของ $\dot\phi_c$ ที่ $\phi_c$ เดียวกัน 86/86 กรณี (max $|\Delta\phi_c|$ = 4.3e-04) ส่วน fiducial, basin ทั้งหมด และ plug-in ไม่มี fold ($\min D_c>0$, $C_\phi$ ไม่เปลี่ยนเครื่องหมาย)
| แหล่ง | จำนวนการหยุด | fold ($D_c\to0$, $\|\dot\phi_c\|\to\infty$) | cusp ($\dot\phi_c\to0$) | หลัง bounce ($t-t_B$ ของ fold) | ก่อน bounce | pole เดียวกันในรูปแบบ constraint-exact | rerun bit-identical |
|:---|---:|---:|---:|:---|:---|:---|---:|
| robustness map (±25%) | 67 | 67 | 0 | 67 ([0.84, 4.92]) | 0 | 67/67 (max $\|\Delta\phi_c\|$ = 4.3e-04) | 67/67 |
| edge sweeps 1 มิติ | 19 | 19 | 0 | 8 ([0.39, 2.18]) | 11 (L4 = 0.2, V0 = 1.99, V0 = 2.51, V0 = 3.16, V0 = 3.97, V0 = 5, c = 3, c = 3.5, mu0 = 0.6, mu0 = 0.8, mu0 = 1) | 19/19 (max $\|\Delta\phi_c\|$ = 1.9e-04) | 19/19 |

### 4.6 FP-2 (heavy-mediator image)
การ integrate out $\chi_H$ ทำให้ได้ cross term $\sqrt{2c_2\hat\kappa}\,XU$ ซึ่ง**ตัดทิ้งไม่ได้** และมันเพิ่ม $P_{\phi_c}\propto X\,\partial_{\phi_c}U$ เข้าไปใน cuscuton constraint $3\mu^2H=(V-P)_{\phi_c}$
เมื่อ $U\propto{\rm sech}^n\phi_c$ และ $\mu^2\propto{\rm sech}^4\phi_c$ ส่วนแบ่งของ cross term ใน $H$ จะโตตาม $X\,{\rm sech}^{n-4}\phi_c$
- กรณี $n=3$ (profile เดียวกับ portal ของ FP-1 คือ $\hat\kappa U^2\propto{\rm sech}^6$): ส่วนแบ่งนี้โตเป็น $\cosh\phi_c$ จึง**ไม่มี GR limit** และ Friedmann ไม่มีรากเลยบน attractor (ตรวจด้วยการสแกนหาการเปลี่ยนเครื่องหมาย ไม่ใช่แค่ bracket ที่ปลาย)
- กรณี $n\ge4$: ใช้ได้ งานนี้ใช้ $n=4$ (เป็นค่าที่ลดลงช้าที่สุดที่ยังใช้ได้) สำหรับการค้นหาแบบ global
| profile ของ portal ใน FP-2: $U={\rm sech}^n\phi_c(\Phi-\lambda\phi_c)$ | Friedmann มีรากบน ekpyrotic attractor ($\phi_c=-8,-12$; $c_2\in\{0.1,1,10\}$; ${\rm sg}=\pm1$) | ผล |
|:---|---:|:---|
| n=3 | 0% (0/12) | ไม่มี GR limit: cross term ครอบ cuscuton constraint |
| n=4 | 100% (12/12) | GR limit ปกติ |
| n=5 | 100% (12/12) | GR limit ปกติ |

การค้นหาแบบ differential evolution บน $(h_0,V_0,c_2,\hat\kappa,\lambda)$ แยกเครื่องหมาย $g_Xg_V$ (กริด bounce-dense 401×21):
| เครื่องหมาย $g_Xg_V$ | best tail-normalised margin | best parameters | $M_{H,\min}/H_B=\sqrt{\hat\kappa}$ | $c_\Phi^2(t_B)$ | $c_{2,\max}=w/(w+4\dot H)$ | $\mathcal K/\mathcal K_{\min}$ ($P_{\phi X}=0$ formula) | $P_{\phi X}\dot\phi_c$ |
|:---|---:|:---|---:|---:|---:|---:|---:|
| sg=+1 | +0.0321 | h0=0.3185, V0=0.2226, c2=16.1, kap=9.31, lam=0.8381 | 3.05 | 0.0443 | 0.4284 | 0.311 | -9.07e+00 |
| sg=-1 | -0.2168 | h0=0.1081, V0=0.6396, c2=19.38, kap=380.2, lam=0.4067 | 19.50 | 0.0282 | 0.2994 | 7.703 | 4.40e+01 |

จุดที่ดีที่สุดถูกตรวจซ้ำด้วยขั้นตอนเดียวกับ FP-1 (forward run จาก $\phi_c=-20$, Radau, EL 40 หลัก และกริดของ spec ที่ 50 หลัก) ยกเว้นการเทียบกับรูปแบบ constraint-exact ซึ่งใช้ไม่ได้กับ FP-2 เพราะ cross term ทำให้ $H$ จาก cuscuton constraint ขึ้นกับ $\dot\Phi$:
| ปริมาณ (FP-2 ที่จุดดีที่สุดของการค้นหา) | ค่า |
|:---|:---|
| พารามิเตอร์ | mu0 = 1.5, h0 = 0.31849, V0 = 0.22264, c = 5, c2 = 16.101, kap = 9.31, lam = 0.8381, sg = 1 (profile $n$ = 4) |
| forward run: bounce ที่ $\phi_c$ | 0.12616; $\dot H=0$ ที่ $t-t_B$ = -1.1075, +1.5572 |
| DOP853 vs Radau (Φ, H) | 1.1e-12, 4.5e-11 |
| EL อิสระ 40 หลัก | 2.7e-44 |
| $\min\dot\phi_c$, $\min D_c$, การเปลี่ยนเครื่องหมาย $C_\phi$ | 1.64e-08, 1.71e-42, 0 |
| scan 8001x121 | $\min G_S$ = 2.19153, $\min F_S$ = 0.11772, $c_s^2\in$[0.04612, 0.97988428], จุด $c_s^2\ge1$: 0, $\min(1-c_s^2)$ 50 หลัก = 2.012e-02, $\min\hat\Delta/m$ = 4.92e-07 |
| scan 16001x241 | $\min G_S$ = 2.19153, $\min F_S$ = 0.11772, $c_s^2\in$[0.04612, 0.97988428], จุด $c_s^2\ge1$: 0, $\min(1-c_s^2)$ 50 หลัก = 2.012e-02, $\min\hat\Delta/m$ = 4.92e-07 |

เงื่อนไขของ FP-2: sg = sign(g_X g_V) = +1, U = sech^4 phi_c (Phi - lam phi_c) (sech^3 has no GR limit), kap = 9.31 (M_H >= sqrt(kap) H_B = 3.05 H_B), c2 = 16.1, lam = 0.838, h0 = 0.318, V0 = 0.223

---

## 5. Part 3 — S2/S3/S4 แบบ covariant 50 หลัก, ขั้ว, $\Lambda_{\rm sc}$, ลำดับสเกล, 1-loop

### 5.1 FD แบบ covariant 50 หลัก (Richardson $h,\,h/2$ และ 2× time nodes)
Test background แบบ closed form ของโครงสร้าง FP ($a=(1+t^2)^{1/4}$, $\dot\Phi^2=1-e^{-t^2}/2$, DBI $L=2$, $\mathcal K=3e^{-((t-1/5)/1.1)^2}$, $\tilde\mu^2=w+2\dot H$) ทำให้ทุกฟังก์ชันใน ADM Lagrangian ($w,c_\Phi^2,\mathcal K,P_{XXX}\dot\Phi^6,P_{XXXX}\dot\Phi^8,V_3,V_4,\tilde\mu^2$) มี profile ที่ไม่ใช่ค่าคงที่
| อันดับ | nodes ($t$) | FD covariant (Richardson $h$, $h/2$) | สูตร SymPy (vertex engine) | rel. diff | rel. diff ($h$ เดียว) |
|:---|---:|:---|:---|---:|---:|
| S2 | 192 | 20.507099624461360547832 | 20.507099624461360548179 | 1.7e-20 | 1.3e-10 |
| S3 | 192 | 105.82906340820792843577 | 105.82906340820793927352 | 1.0e-16 | 1.4e-08 |
| S4 | 192 | 29514.787772455450435841 | 29514.787772455462592310 | 4.1e-16 | 3.3e-08 |
| S2 (2× nodes) | 384 | 20.507099624461360547832 | 20.507099624461360548179 | 1.7e-20 | 1.3e-10 |
| S3 (2× nodes) | 384 | 105.82906340820792843577 | 105.82906340820793927352 | 1.0e-16 | 1.4e-08 |
| S4 (2× nodes) | 384 | 29514.787772455450435841 | 29514.787772455462592310 | 4.1e-16 | 3.3e-08 |
| S2 (engine) vs สูตร generic ที่แก้แล้ว | 12 จุดสุ่ม | — | — | 2.9e-29 | — |

### 5.2 ขั้วที่ $t_B$ และ $\dot H=0$ ทั้งสอง (Taylor jets ของ forward ODE)
Background ที่จุดซับซ้อน $t_*+Re^{i\theta}$ ได้จาก jet อันดับสูงของ ODE เดียวกันที่ 50+ หลัก ผ่าน state บน constraint surface จึงเป็นคำตอบ exact ในบริเวณนั้นของโมเดลเดียวกัน (ค่า truncation วัดจริง ไม่ได้สมมติ):
| จุดศูนย์กลาง series | radius ~ | tail $\|c_K\|R^K$ (H, $R=0.05$) | tail ($\tilde\mu^2$) | $V_\phi=3mH$ | Friedmann |
|:---|---:|---:|---:|---:|---:|
| t_B (H=0) | 0.373 | 4.5e-63 | 1.4e-61 | 1.6e-80 | 3.7e-81 |
| Hdot=0 (-) | 0.502 | 5.0e-73 | 1.7e-70 | 3.2e-80 | 2.4e-81 |
| Hdot=0 (+) | 0.493 | 1.2e-71 | 7.4e-70 | 4.9e-80 | 7.9e-82 |
| order $K$ | 72 | | | | |

**50 หลัก, contour 48 จุด (ตั้งค่าเดียวกับ M10/M11):**
| จุด | $t-t_B$ (exact บน series) | S3 principal (rel) | S4 principal (rel) | constraint coeff. (rel ต่อ contour) | slope ขั้นต่ำ |
|:---|:---|---:|---:|---:|---:|
| t_B (H=0) | 4.2778400030337359768e | 2.6e-38 | 1.7e-38 | 6.1e-41 | +1.0000 |
| Hdot=0 (-) | -0.3187301993981974298 | 9.0e-40 | 3.0e-38 | 1.8e-40 | +1.0000 |
| Hdot=0 (+) | 0.36413220782417460512 | 3.5e-40 | 4.5e-39 | 1.7e-41 | +1.0000 |
| **สูงสุด** | 50 หลัก, contour 48 จุด | | | **3.0e-38** | |

**70 หลัก, contour 48 จุด:** ได้พื้นของ principal part เท่าเดิมทุกหลัก (3.0e-38 เทียบกับ 3.0e-38) แสดงว่าพื้นนี้**ไม่ได้มาจาก working precision**
| จุด | $t-t_B$ (exact บน series) | S3 principal (rel) | S4 principal (rel) | constraint coeff. (rel ต่อ contour) | slope ขั้นต่ำ |
|:---|:---|---:|---:|---:|---:|
| t_B (H=0) | 4.2778400030337359768e | 2.6e-38 | 1.7e-38 | 6.1e-41 | +1.0000 |
| Hdot=0 (-) | -0.3187301993981974298 | 9.0e-40 | 3.0e-38 | 1.8e-40 | +1.0000 |
| Hdot=0 (+) | 0.36413220782417460512 | 3.5e-40 | 4.5e-39 | 1.7e-41 | +1.0000 |
| **สูงสุด** | 70 หลัก, contour 48 จุด | | | **3.0e-38** | |

**50 หลัก, contour 96 จุด:** quadrature แบบ trapezoid บนวงกลมรัศมี $R$ ที่มี $N_P$ จุดจะ alias สัมประสิทธิ์ Taylor $c_{N_P-q}R^{N_P}$ เข้าไปในค่า "principal part" อันดับ $q$ เมื่อ vertex มี complex singularity ใกล้แกนจริง (รัศมีลู่เข้าของ background ที่วัดจาก jet คือ 0.37–0.50 และตัวส่วนของ vertex อาจใกล้กว่านั้น) พื้นที่ $N_P=48$ จึงเป็น aliasing ไม่ใช่ขั้ว การเพิ่มเป็น $N_P=96$ ทำให้พื้นลดเป็น 9.4e-53 ซึ่งขั้วจริงจะไม่ลดตามแบบนี้
| จุด | $t-t_B$ (exact บน series) | S3 principal (rel) | S4 principal (rel) | constraint coeff. (rel ต่อ contour) | slope ขั้นต่ำ |
|:---|:---|---:|---:|---:|---:|
| t_B (H=0) | 4.2778400030337359768e | 9.4e-53 | 3.1e-53 | 5.9e-53 | +1.0000 |
| Hdot=0 (-) | -0.3187301993981974298 | 5.2e-53 | 4.6e-53 | 3.4e-53 | +1.0000 |
| Hdot=0 (+) | 0.36413220782417460512 | 3.6e-53 | 3.0e-53 | 9.1e-53 | +1.0000 |
| **สูงสุด** | 50 หลัก, contour 96 จุด | | | **9.4e-53** | |

### 5.3 Ward identity ($\zeta$ = const)
| $t$ | $3c_0$ | $\dot c_1$ | $\ddot c_2$ | rel |
|---:|---:|---:|---:|---:|
| -5.00 | 8.7939e-01 | 8.6612e-01 | -1.3269e-02 | 1.2e-12 |
| -1.00 | 1.3841e+01 | -7.9898e+00 | -2.1830e+01 | 1.6e-10 |
| -0.30 | -2.1235e+01 | -2.5672e+02 | -2.3548e+02 | 1.7e-09 |
| +0.00 | -1.6755e+02 | 3.3502e+02 | 5.0257e+02 | 8.2e-10 |
| +0.40 | -1.5346e+01 | -4.1383e+02 | -3.9848e+02 | 6.8e-10 |
| +1.00 | 1.4911e+01 | -5.2778e+00 | -2.0189e+01 | 2.3e-10 |
| +3.00 | 2.1379e+00 | 2.0787e+00 | -5.9242e-02 | 9.6e-12 |

### 5.4 Strong coupling และหน้าต่าง $E_B$
| ปริมาณ | FP-1 กริด 1× (801×221) | FP-1 กริด 2× (1601×441) | M11 (reconstructed B1+K) |
|:---|---:|---:|---:|
| $E_{B,\max}^{(3)}$ ($\min_{\|t\|\le2}\Lambda^{(3)}\ge10H_B$) | **6.2863e+15** GeV | 6.2863e+15 GeV | 1.2378e+16 GeV |
| $E_{B,\max}^{(4)}$ | **6.2735e+15** GeV | 6.2735e+15 GeV | 1.3172e+16 GeV |
| นอก bounce ($\Lambda\ge10\|H\|$) | 1.384e+18 / 8.348e+17 GeV | 1.384e+18 / 8.348e+17 GeV | 7.115e+17 / 4.710e+17 GeV |
| เกณฑ์ตามตัวอักษร $\min_{\|t\|\le20}\Lambda\ge10H_B$ | 1.829e+14 / 3.305e+14 GeV | — | 2.534e+14 / 4.584e+14 GeV |
| slope IR/UV ของ $G_3$, $G_4$ | -1.000/+4.000, +0.000/+7.000 | | |

| $E_B$ [GeV] | $H_B$ [GeV] | $\min_{\|t\|\le2}\Lambda^{(3)}/H_B$ | $\min\Lambda^{(4)}/H_B$ | $t$ ของค่าต่ำสุด | $\Lambda_{\min}$ [GeV] | $T_b/\Lambda_{\min}$ (FP-1) | $T_b/\Lambda_{\min}$ (M11) | ผ่าน 10$H_B$ / นอก 10$\|H\|$ |
|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| 1e+11 | 4.741e+03 | 2507 | 5513 | -2.00 | 1.189e+07 | 3456 | 2462 | ใช่ / ใช่ |
| 1e+12 | 4.741e+05 | 792.8 | 1479 | -2.00 | 3.759e+08 | 1093 | 778.6 | ใช่ / ใช่ |
| 1e+13 | 4.741e+07 | 250.7 | 396.8 | -2.00 | 1.189e+10 | 345.6 | 246.2 | ใช่ / ใช่ |
| 1e+14 | 4.741e+09 | 79.28 | 106.4 | -2.00 | 3.759e+11 | 109.3 | 77.86 | ใช่ / ใช่ |
| 1e+15 | 4.741e+11 | 25.07 | 28.56 | -2.00 | 1.189e+13 | 34.56 | 24.62 | ใช่ / ใช่ |
| 1e+16 | 4.741e+13 | 7.929 | 7.661 | -2.00 | 3.633e+14 | 11.31 | 7.787 | ไม่ / ใช่ |
| 1e+17 | 4.741e+15 | 2.509 | 2.058 | -2.00 | 9.758e+15 | 4.21 | 2.754 | ไม่ / ใช่ |

ค่าต่ำสุดของ $\Lambda$ ใน bounce region อยู่ที่**ขอบ** $t-t_B$ = -2.00 (ขาเข้าแบบ ekpyrotic) ไม่ได้อยู่ที่ $t_B$ โดย $\Lambda^{(3)}(t_B)$ = 157 $H_B$ ที่ $E_B=10^{15}$ GeV
ที่ $E_B=10^{15}$ GeV ได้ $T_b/\Lambda_{\min}$ = 34.56 (M11: 24.62) จึงต้องเป็น cold bounce ตามด้วย delayed reheating $T_{\rm rh}\le\Lambda_{\min}$ = 1.189e+13 GeV

### 5.5 ลำดับสเกล
| $E_B$ | $\mu=M/H_B$ | $M_H/H_B\ge\sqrt{\hat\kappa s_B}$ | $\Lambda_{\rm sc,min}/H_B$ | $\Lambda_{\rm DBI}/H_B$ | $H_B\ll M_H\le\Lambda_{\rm sc}$ | $\Lambda_{\rm sc}\le\Lambda_{\rm DBI}$ |
|:---|---:|---:|---:|---:|:---|:---|
| 1e+11 | 5.136e+14 | 14.00 | 2507 | 2.266e+07 | ใช่ | ใช่ |
| 1e+12 | 5.136e+12 | 14.00 | 792.8 | 2.266e+06 | ใช่ | ใช่ |
| 1e+13 | 5.136e+10 | 14.00 | 250.7 | 2.266e+05 | ใช่ | ใช่ |
| 1e+14 | 5.136e+08 | 14.00 | 79.28 | 2.266e+04 | ใช่ | ใช่ |
| 1e+15 | 5.136e+06 | 14.00 | 25.07 | 2266 | ใช่ | ใช่ |
| 1e+16 | 5.136e+04 | 14.00 | 7.661 | 226.6 | ไม่ | ใช่ |
| 1e+17 | 5.136e+02 | 14.00 | 2.058 | 22.66 | ไม่ | ใช่ |

### 5.6 Tachyon / vacuum audit (ข้อ ค)
| ปริมาณ | ค่า | หมายเหตุ |
|:---|:---|:---|
| bare $V_{\Phi\Phi}$ ต่ำสุด | -175.01 ที่ $t-t_B$ = +0.033 | จาก portal $-\hat\kappa\,{\rm sech}^6$ |
| Hessian บน constraint surface $m_{\rm eff}^2=V_{\Phi\Phi}+V_{\phi\Phi}^2/C_\phi$ ที่ $t_B$ | **+30.5601** | screening ของค่า bare: 0.8225 |
| ช่วงของ $m_{\rm eff}^2$ ($\|t-t_B\|\le20$) | [-5.1339, +32.0216] | ค่าต่ำสุดที่ $t$ = -0.404 |
| ช่วงรอบ $t_B$ ที่ $m_{\rm eff}^2>0$ ($t-t_B$) | (-0.2241, +0.3167) | บวกทุกจุดในช่วง: ใช่ |
| ก่อน bounce: $m_{\rm eff}^2<0$ บน $t-t_B\in$ | [-19.999, -0.224] | ค่าต่ำสุด -5.1339; อัตราส่วนต่อความโค้งของ scaling attractor $-c^2(c^2/2-3)H^2$: [4.62e-04, 0.99997] |
| หลัง bounce: $m_{\rm eff}^2<0$ บน $t-t_B\in$ | [+0.317, +20.000] | ค่าต่ำสุด -4.1979; อัตราส่วนต่อความโค้งของ scaling attractor $-c^2(c^2/2-3)H^2$: [1.42e-04, 0.44774] |
| $\min C_\phi$ | 1.47e-09 | > 0 ตลอด (ไม่มี fold) |

นอกช่วงรอบ $t_B$ ค่า $m_{\rm eff}^2<0$ เกิดเมื่อ $\Phi$ ออกจากก้นของ well เกินจุดเปลี่ยนเว้า ($|c\Phi|\gtrsim1$; ก้น well ของ $-V_0{\rm sech}(c\Phi)$ เว้าขึ้นเฉพาะ $|c\Phi|<{\rm arcsech}(1/\sqrt2)$ และบน tail จะได้ $V''\simeq c^2V<0$) ซึ่งเป็นทิศ time-shift ของ scaling attractor (อัตราส่วนต่อความโค้งของ attractor ไม่เกิน 0.99997 ในตาราง) ไม่ใช่ทิศใหม่ของสุญญากาศ: โหมดสเกลาร์ทางฟิสิกส์มีตัวเดียวคือ $\zeta$ ซึ่ง $G_S,F_S>0$ และ $c_s^2>0$ ทุกจุดของกริด (§4.3) และ $\zeta$ = const เป็นคำตอบ (Ward identity §5.3) ส่วนเครื่องหมาย $V_{\phi\Phi}>0$ ถูกบังคับโดยทฤษฎีบท IR (§3) และ $\hat\kappa>0$ คือเครื่องหมายของการแลก heavy scalar ระดับ tree

### 5.7 1-loop radiative stability (power counting)
| $E_B$ | cut-off $\Lambda/H_B$ | $\delta c_2/c_2$ (DBI) | $\delta V/V$ (CW) | $\delta\mathcal K_{\rm eff}/\mathcal K_{\rm eff}$ | graviton loop | technically natural |
|:---|---:|---:|---:|---:|---:|:---|
| 1e+11 | 2507 | 1.19e-19 | 1.32e-23 | 9.99e-30 | 1.51e-25 | ใช่ |
| 1e+12 | 792.8 | 1.19e-17 | 1.32e-20 | 9.99e-26 | 1.51e-22 | ใช่ |
| 1e+13 | 250.7 | 1.19e-15 | 1.32e-17 | 9.99e-22 | 1.51e-19 | ใช่ |
| 1e+14 | 79.28 | 1.19e-13 | 1.32e-14 | 9.99e-18 | 1.51e-16 | ใช่ |
| 1e+15 | 25.07 | 1.19e-11 | 1.32e-11 | 9.99e-14 | 1.51e-13 | ใช่ |
| 1e+16 | 7.661 | 1.03e-09 | 1.23e-08 | 9.99e-10 | 1.41e-10 | ใช่ |
| 1e+17 | 2.058 | 5.38e-08 | 8.90e-06 | 9.99e-06 | 1.02e-07 | ใช่ |

---

## 6. Part 4 — Matter, $f_{\rm NL}$, transfers, plug-in, GR ปัจจุบัน

### 6.1 Minimal matter ($C=1$, $w=1/3$, $1/15$; $k=1$, $0.01$)
| ของไหลทดสอบ | $k$ | $\max\|\Delta\|$ | $\Delta(t_B)$ | $\Delta(\dot H=0^-)$ | $\Delta(\dot H=0^+)$ | local order | ผล |
|:---|---:|---:|---:|---:|---:|---:|:---|
| $P=Y^2$ ($w$ = 0.3333) | 1 | 3.996e+02 | -2.6715e+02 | -2.3611e+02 | -3.5263e+02 | 5.9e-06 | REGULAR |
| $P=Y^8$ ($w$ = 0.0667) | 1 | 8.050e+02 | 5.5757e+02 | 6.0068e+02 | 4.9869e+02 | 2.9e-06 | REGULAR |
| $P=Y^2$ ($w$ = 0.3333) | 0.01 | 6.128e-01 | -3.4772e-01 | -4.0111e-01 | -3.2571e-01 | 2.8e-06 | REGULAR |
| $P=Y^8$ ($w$ = 0.0667) | 0.01 | 6.590e-01 | -2.7845e-01 | -6.5901e-01 | 2.3400e-01 | 3.4e-05 | REGULAR |
| Bardeen (k=1) | | $\max\|\Phi\|$ = 3.168e+00 | $\max\|\Psi\|$ = 3.168e+00 | Weyl $\max\|\Phi+\Psi\|$ = 6.335e+00 | $\max\|\delta N\|$ = 1.561e+02 | | finite |
| Bardeen (k=0.01) | | $\max\|\Phi\|$ = 7.090e+01 | $\max\|\Psi\|$ = 7.090e+01 | Weyl $\max\|\Phi+\Psi\|$ = 1.418e+02 | $\max\|\delta N\|$ = 1.286e-01 | | finite |

### 6.2 $f_{\rm NL}$ แบบ in-in สัมบูรณ์
| shape @ $\kappa$ | $t_e$ = 10 | 20 | 40 | rel. spread | $\|f_{\rm NL}\|\sqrt{A_s}$ |
|:---|---:|---:|---:|---:|---:|
| equilateral@kappa=1 | -529.92 | +499.01 | -3359 | 1.1e+00 | 1.5e-01 |
| squeezed@kappa=1 | -29.813 | -28.113 | -8.7986 | 7.0e-01 | 1.4e-03 |
| folded@kappa=1 | -0.65542 | -10.061 | +3.2764 | 1.3e+00 | 4.6e-04 |
| equilateral@kappa=0.003 | -0.44511 | -0.58975 | -0.75532 | 4.1e-01 | 3.5e-05 |
| squeezed@kappa=0.003 | -0.57803 | -0.73412 | -0.90864 | 3.6e-01 | 4.2e-05 |
| folded@kappa=0.003 | -1.761 | -1.9698 | -2.1796 | 1.9e-01 | 1.0e-04 |
| super-horizon ($\kappa=0.003$) $t_e$ = [10.0, 20.0, 40.0, 80.0, 160.0] | -0.44511, -0.58975, -0.75532, -0.92062, -1.06923 | fit $f_\infty$ = **-1.46670** (max dev 7.1e-03) | |
| perturbativity $\max\|f_{\rm NL}\|\sqrt{P_\zeta}$ ($E_B$ = 1e+14) | 2.27e-07 | | | | |
| perturbativity $\max\|f_{\rm NL}\|\sqrt{P_\zeta}$ ($E_B$ = 1e+15) | 2.27e-05 | | | | |
| perturbativity $\max\|f_{\rm NL}\|\sqrt{P_\zeta}$ ($E_B$ = EBmax) | 8.92e-04 | | | | |

### 6.3 Transfers
| ปริมาณ | ค่า | cross-check |
|:---|:---|:---|
| $T_\zeta-1$ ($k$ = 0.001) | -5.6375e-04 | Radau -5.6375e-04, Wronskian 4.4e-16 |
| $T_\zeta-1$ ($k$ = 0.01) | -5.6053e-02 | Radau -5.6053e-02, Wronskian 1.1e-14 |
| $T_\zeta-1$ ($k$ = 0.1) | -3.0463e+00 | Radau -3.0463e+00, Wronskian 7.2e-14 |
| $d\ln\|T-1\|/d\ln k$ | 1.9975 ($k$ = 1e-3 → 1e-2); 1.8663 (1e-3 → 1e-1) | คาด 2 ($k^2$) เมื่อ $\|T-1\|\ll1$ |
| $n_s$ ของ $\chi$ (target 0.9743) | ก่อน 0.97430, หลัง **0.97429** | Radau 0.97429 |
| $n_s$ ของ $\chi$ (target 0.9649) | ก่อน 0.96490, หลัง **0.96489** | Radau 0.96489 |
| $f_{\rm NL}^{\rm local}$ (conversion, $r\to1$) | -1.2500 | |
| $c_T^2$ | 1 (exact) | the FP-1 action is GR + P(X_Phi) + cuscuton + V: no operator couples to the tensor modes beyond minimal coupling => c_T^2 = 1 exactly |
| $I_3=\int x^3 n\,dx$ | 2.872793e-01 | 120 จุด: 2.872793e-01 |
| tensor $n_k$ ($k$ = 0.01) | 1.5307e+00 | Radau rel 6.0e-10 |
| tensor $n_k$ ($k$ = 0.3) | 1.2185e-01 | Radau rel 6.5e-12 |
| tensor $n_k$ ($k$ = 1) | 4.6918e-02 | Radau rel 1.2e-11 |
| tensor $n_k$ ($k$ = 3) | 3.0087e-03 | Radau rel 2.7e-13 |

### 6.4 Bounce module จาก forward solution
| ปริมาณ | entry ($t_B-30$) | exit ($t_B+30$) |
|:---|---:|---:|
| $H$ | -2.677058e-03 | 9.177191e-03 |
| $\sqrt{-2\dot H}$ | 1.338490e-02 | 2.276704e-02 |
| $V=\dot H+3H^2$ | -6.8078e-05 | -6.5066e-06 |
| $\Delta\ln a$, $\int a\,dt$ | 0.4293748329 | 65.079199 |

### 6.5 20 วัฏจักร (bounded cyclic ekpyrotic, cliff $c=5$ เท่ากับ well ของ FP-1)
| $E_B$ | $T_{\rm rh}$ [GeV] | $T_{\rm rh}/\Lambda_{\min}$ | $\Delta N_{\rm cyc}$ (DOP853) | Radau | rtol 1e-13 | $N_{\rm ek}$ | $\ln(aH)$ growth | outer constraint | attractor mismatch |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e+14 | 1.500e+11 | 0.399 | 61.64567518 | 61.64567518 | 61.64567518 | 8.9070 | 100.998 | 6.6e-12 | 2.4e-04 |
| 1e+15 | 4.988e+12 | 0.420 | 63.17852536 | 63.17852536 | 63.17852536 | 9.2754 | 105.235 | 5.2e-12 | 2.4e-04 |

### 6.6 Forward plug-in (สถานะ entry จริงของทุกวัฏจักร + stress)
| $E_B$ | Friedmann (constraint-exact) DOP853 / Radau | $\Delta\ln a$ DOP853 vs Radau | $\dot\phi_c$ range | fold | $\min C_\phi$ | bounce ทุกกรณี | free-form drift (rel 3H² / rel bounce energy) |
|:---|:---|---:|:---|:---|---:|:---|:---|
| 1e+14 | 1.6e-15 / 1.7e-15 | 3.7e-13 | [0.02848, 2.5297] | ไม่ | 2.05e-10 | ใช่ | 6.8e-08 / 1.6e-11 |
| 1e+15 | 1.5e-15 / 1.8e-15 | 3.5e-13 | [0.02848, 2.5297] | ไม่ | 2.05e-10 | ใช่ | 6.8e-08 / 1.6e-11 |
| stress (Ω_r, Ω_σ) | (0, 0): Δln a = 0.429375; (0, 1e-06): Δln a = 0.429375; (0, 0.01): Δln a = 0.428697; (0, 0.3): Δln a = 0.409748; (0.01, 0): Δln a = 0.428792; (0.3, 0): Δln a = 0.412761; (0.1, 0.1): Δln a = 0.417132 | | | | | | |

### 6.7 GW / Regime A–B / BGV
| $E_B$ | $\Omega_{\rm GW}h^2$ (1 bounce) | $f_{\rm peak}$ [Hz] | Regime A: bounce พังที่ $m$ | Regime B: $\Omega_{\rm GW}h^2(m\to\infty)$ | $\Delta N_{\min}$ | $\lambda_{\rm past}$ [s] |
|:---|---:|---:|---:|---:|---:|---:|
| 1e+14 | 1.485e-21 | 2.90e+07 | 7 | 1.485e-21 | 0.7263 | 1.851e+48 |
| 1e+15 | 6.785e-17 | 4.25e+08 | 28 | 6.785e-17 | 0.3911 | 1.239e+49 |
| relic $r_{0.05}$ | 1.82e-71 | | | | | |

### 6.8 GR/PPN/WEP ณ $t_0$
| $E_B$ [GeV] | $H_0/H_B$ | $\log_{10}\mu^2(t_0)$ | $\log_{10}(\mu^2/H_0^2)$ | $\log_{10}$ portal | $\eta_{\rm WEP}$ | $c_T^2-1$ |
|:---|---:|---:|---:|---:|---:|---:|
| 1e+14 | 3.037e-52 | -202.8 | -99.7 | -302.1 | 0 | 0 |
| 1e+15 | 3.037e-54 | -210.8 | -103.7 | -314.1 | 0 | 0 |
| 6.27e+15 | 7.717e-56 | -217.2 | -106.9 | -323.7 | 0 | 0 |

---

## 7. Part 5 — Head-to-head, Grand Scorecard 2026, convergence

### 7.1 M11 vs FP-1 vs FP-2
| รายการ | M11 (reconstructed B1+K) | FP-1 (forward, DBI + portal) | FP-2 (heavy-mediator image) |
|:---|:---|:---|:---|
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
| f_NL^equil (super-horizon, t_e -> inf) | -1.9755 | -1.4667 | n/a |
| plug-in constraint (max over cycles) | 1e+14: 2.8e-12; 1e+15: 3.4e-12 | 1e+14: 1.6e-15 (constraint-exact); 1e+15: 1.5e-15 (constraint-exact) | n/a |
| verdict | SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling | FIRST-PRINCIPLES UPGRADE VERIFIED (FP-1: 7-constant closed-form covariant action, forward integration only) | FP-2 VERIFIED AT QUADRATIC ORDER on the specification grids (G_S, F_S > 0, 0 < c_s^2 < 1 at 50 digits, no fold/cusp) under: sg = sign(g_X g_V) = +1, U = sech^4 phi_c (Phi - lam phi_c) (sech^3 has no GR limit), kap = 9.31 (M_H >= sqrt(kap) H_B = 3.05 H_B), c2 = 16.1, lam = 0.838, h0 = 0.318, V0 = 0.223; S3/S4, Lambda_sc and Part 4 were NOT run for FP-2 (the P_phiX cross term is outside the P(X) vertex engine) |

### 7.2 Grand Scorecard 2026 (stat ⊕ syst; $|z|\le2$ PASS, $2<|z|\le5$ TENSION, $|z|>5$ FALSIFIED)
| หมวด | ปริมาณ | การทำนาย | การสังเกต/เกณฑ์ | $z$ | สถานะ | หมายเหตุ |
|:---|:---|:---|:---|---:|:---|:---|
| theory | ghost-free: min G_S (8001x121, \|t\| <= 20, k/k_B in [1e-4, 1e2]) | 3.15491 | > 0 | — | **PASS** |  |
| theory | gradient-stable: min F_S (8001x121) | 3.15163 | > 0 | — | **PASS** |  |
| theory | max c_s^2 (8001x121; 50-digit min 1 - c_s^2 = 3.872e-04) | 0.999613 | < 1 (Adams positivity / subluminal) | — | **PASS** | points with c_s^2 >= 1: 0 |
| theory | constraint determinant min Dhat/m (8001x121) | 9.137e-08 | > 0 (no pole of the constraints) | — | **PASS** |  |
| theory | ghost-free: min G_S (16001x241, \|t\| <= 20, k/k_B in [1e-4, 1e2]) | 3.15491 | > 0 | — | **PASS** |  |
| theory | gradient-stable: min F_S (16001x241) | 3.15163 | > 0 | — | **PASS** |  |
| theory | max c_s^2 (16001x241; 50-digit min 1 - c_s^2 = 3.872e-04) | 0.999613 | < 1 (Adams positivity / subluminal) | — | **PASS** | points with c_s^2 >= 1: 0 |
| theory | constraint determinant min Dhat/m (16001x241) | 9.137e-08 | > 0 (no pole of the constraints) | — | **PASS** |  |
| theory | clock: min phi_c' (cusp test) | 8.588e-09 | > 0 | — | **PASS** |  |
| theory | clock fold: C_phi sign changes over the whole forward run | 0 | 0 | — | **PASS** | min D_c = 8.93e-43 > 0 |
| theory | screened Hessian m_eff^2 at t_B (bare V_PhiPhi = -172.1) | 30.5601 | > 0 | — | **PASS** | phi_c is a constraint field; m_eff^2 > 0 on t - t_B in (-0.224, 0.317); outside it (Phi beyond the inflection points of the well, \|c Phi\| >~ 1) m_eff^2 < 0 at <= 0.99997 x the scaling-attractor curvature -c^2(c^2/2-3)H^2 (time-shift direction; zeta healthy) |
| theory | S3/S4/constraint principal parts at t_B and both Hdot = 0 (50 digits, 96-node contour) | 9.368e-53 | 0 (no pole) | — | **PASS** |  |
| theory | covariant 50-digit FD vs SymPy: S2 | 1.695e-20 | < 1e-12 | — | **PASS** | single h: 1.3e-10 |
| theory | covariant 50-digit FD vs SymPy: S3 | 1.024e-16 | < 1e-12 | — | **PASS** | single h: 1.4e-08 |
| theory | covariant 50-digit FD vs SymPy: S4 | 4.119e-16 | < 1e-12 | — | **PASS** | single h: 3.3e-08 |
| theory | covariant 50-digit FD vs SymPy: S2 (2x nodes) | 1.695e-20 | < 1e-12 | — | **PASS** | single h: 1.3e-10 |
| theory | covariant 50-digit FD vs SymPy: S3 (2x nodes) | 1.024e-16 | < 1e-12 | — | **PASS** | single h: 1.4e-08 |
| theory | covariant 50-digit FD vs SymPy: S4 (2x nodes) | 4.119e-16 | < 1e-12 | — | **PASS** | single h: 3.3e-08 |
| strong coupling | E_B,max^(3) (min_{\|t\|<=2} Lambda^(3) >= 10 H_B) | 6.286e+15 | >= 1e15 GeV | — | **PASS** |  |
| strong coupling | E_B,max^(4) | 6.273e+15 | >= 1e15 GeV | — | **PASS** |  |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV | 109.274 | <= 1 (hot bounce) | — | **CONDITIONAL** | cold bounce + delayed reheating T_rh <= Lambda_min |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV | 34.5554 | <= 1 (hot bounce) | — | **CONDITIONAL** | cold bounce + delayed reheating T_rh <= Lambda_min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+11 (power counting) | 1.186e-19 | << 1 | — | **PASS** | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+12 (power counting) | 1.186e-17 | << 1 | — | **PASS** | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+13 (power counting) | 1.186e-15 | << 1 | — | **PASS** | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+14 (power counting) | 1.186e-13 | << 1 | — | **PASS** | cut-off Lambda_sc,min |
| 1-loop | max(dc2/c2, dV/V, dK/K) at E_B = 1e+15 (power counting) | 1.320e-11 | << 1 | — | **PASS** | cut-off Lambda_sc,min |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+11 (heavy-mediator reading of the portal) | 1 < 14.0 <= 2.51e+03 | ordered | — | **PASS** |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+12 (heavy-mediator reading of the portal) | 1 < 14.0 <= 793 | ordered | — | **PASS** |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+13 (heavy-mediator reading of the portal) | 1 < 14.0 <= 251 | ordered | — | **PASS** |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+14 (heavy-mediator reading of the portal) | 1 < 14.0 <= 79.3 | ordered | — | **PASS** |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+15 (heavy-mediator reading of the portal) | 1 < 14.0 <= 25.1 | ordered | — | **PASS** |  |
| scales | E_B where H_B < M_H <= Lambda_sc closes (heavy-mediator reading) | 3.100e+15 | vs E_B,max = 6.273e+15 | — | **CONDITIONAL** | portal as a plain EFT operator is inside Lambda_sc; factor-3 hierarchy up to 3.56e+14 GeV |
| matter coupling | minimal test fluid m=2,k=1: Delta at t_B, Hdot = 0 | 5.939e-06 | finite (order 0) | — | **PASS** | REGULAR |
| matter coupling | minimal test fluid m=8,k=1: Delta at t_B, Hdot = 0 | 2.863e-06 | finite (order 0) | — | **PASS** | REGULAR |
| matter coupling | minimal test fluid m=2,k=0.01: Delta at t_B, Hdot = 0 | 2.801e-06 | finite (order 0) | — | **PASS** | REGULAR |
| matter coupling | minimal test fluid m=8,k=0.01: Delta at t_B, Hdot = 0 | 3.359e-05 | finite (order 0) | — | **PASS** | REGULAR |
| matter coupling | Weyl Phi + Psi (k=1), max over t | 6.33509 | finite | — | **PASS** |  |
| matter coupling | Weyl Phi + Psi (k=0.01), max over t | 141.794 | finite | — | **PASS** |  |
| CMB | n_s (entropic chi tuned to 0.9743) vs P-ACT-LB 2025 | 0.974294 | 0.9743+-0.0034 | -0.00 | **PASS** | transfer through the forward FP-1 bounce |
| CMB | n_s (entropic chi tuned to 0.9649) vs Planck 2018 | 0.964894 | 0.9649+-0.0042 | -0.00 | **PASS** | transfer through the forward FP-1 bounce |
| CMB | f_NL^local (entropic conversion, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | **PASS** |  |
| CMB | f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> inf) | -1.4667 | -26+-47 | +0.52 | **PASS** |  |
| theory | perturbativity max \|f_NL\| sqrt(P_zeta) at E_B,max | 8.923e-04 | << 1 | — | **PASS** |  |
| GW170817 | c_T^2 - 1 | 0 | (-3e-15, +7e-16) on c_T - 1 | +0.00 | **PASS** | the FP-1 action is GR + P(X_Phi) + cuscuton + V: no operator couples to the tensor modes beyond minimal coupling => c_T^2 = 1 exactly |
| Cassini/LLR/MICROSCOPE | gamma_PPN - 1 today (\|deviation\| <= 10^(-103.7)) | 0 | 2.1e-05+-2.3e-05 | -0.91 | **PASS** |  |
| Cassini/LLR/MICROSCOPE | beta_PPN - 1 today (\|deviation\| <= 10^(-103.7)) | 0 | -4.1e-05+-7.8e-05 | +0.53 | **PASS** |  |
| Cassini/LLR/MICROSCOPE | eta_WEP today (\|deviation\| <= 10^(-103.7)) | 0 | -1.5e-15+-2.7e-15 | +0.55 | **PASS** | WEP exact (minimal matter coupling) |
| cycles | dN_cyc (E_B = 1e+14) | 61.6457 | > 0 (Regime B) | — | **PASS** |  |
| cycles | ln(aH) growth per contraction (E_B = 1e+14) | 100.998 | >= 60 | — | **PASS** |  |
| cycles | T_rh/Lambda_min (E_B = 1e+14) | 0.399021 | <= 1 | — | **PASS** |  |
| cycles | outer Hamiltonian constraint (E_B = 1e+14) | 6.589e-12 | < 1e-11 | — | **PASS** |  |
| cycles | dN_cyc (E_B = 1e+15) | 63.1785 | > 0 (Regime B) | — | **PASS** |  |
| cycles | ln(aH) growth per contraction (E_B = 1e+15) | 105.235 | >= 60 | — | **PASS** |  |
| cycles | T_rh/Lambda_min (E_B = 1e+15) | 0.419568 | <= 1 | — | **PASS** |  |
| cycles | outer Hamiltonian constraint (E_B = 1e+15) | 5.179e-12 | < 1e-11 | — | **PASS** |  |
| cycles | plug-in Friedmann constraint (constraint-exact form, E_B = 1e+14, 20 cycles + 7 stress tests) | 1.573e-15 | < 1e-11 | — | **PASS** | Radau 1.7e-15; DOP853 vs Radau Delta ln a 3.7e-13 |
| cycles | plug-in phi_c' > 0, no fold (E_B = 1e+14) | 0.0284762 | > 0 | — | **PASS** | min C_phi 2.05e-10 |
| cycles | plug-in Friedmann constraint (constraint-exact form, E_B = 1e+15, 20 cycles + 7 stress tests) | 1.460e-15 | < 1e-11 | — | **PASS** | Radau 1.8e-15; DOP853 vs Radau Delta ln a 3.5e-13 |
| cycles | plug-in phi_c' > 0, no fold (E_B = 1e+15) | 0.0284762 | > 0 | — | **PASS** | min C_phi 2.05e-10 |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+14) | 1.485e-21 | <= 1.232e-6 | — | **PASS** | f_peak = 2.90e+07 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m -> inf (E_B = 1e+14) | 1.485e-21 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce (Regime B required) |
| BGV | lambda_past (E_B = 1e+14) | 1.851e+48 | finite => past-incomplete | — | **CONDITIONAL** |  |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+15) | 6.785e-17 | <= 1.232e-6 | — | **PASS** | f_peak = 4.25e+08 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m -> inf (E_B = 1e+15) | 6.785e-17 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 28 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce (Regime B required) |
| BGV | lambda_past (E_B = 1e+15) | 1.239e+49 | finite => past-incomplete | — | **CONDITIONAL** |  |
| CMB | r_0.05 (relic tensors) | 1.819e-71 | < 0.036 (BK18) | — | **PASS** |  |

### 7.3 Convergence
| การตรวจ | ค่า A | ค่า B | rel/residual | หมายเหตุ |
|:---|---:|---:|---:|:---|
| covariant -> ADM (40 digits, generic finite amplitudes): GR + cuscuton, FP terms | 1.3775e-40 | 1.1479e-41 | 1.4e-40 |  |
| edge sweeps: first serial pass (stopped) vs parallel budgeted rerun, common points with the same verdict | 83 | 83 | 0.0e+00 | rel = max \|d margin3\| (bit-identical) |
| clock stops (robustness map + edges): pole of phi_c' free form vs constraint-exact form (folds confirmed / stops) | 86 | 86 | 4.3e-04 | rel = max \|d phi_c\|; reruns bit-identical 86/86 |
| forward run: DOP853 vs Radau in \|t - t_B\| <= 25 (Phi; H) | 1.9026e-10 | 1.0408e-09 | 1.0e-09 | rtol 1e-13 |
| forward run: free vs constraint-exact (Phi; H) | 5.0027e-10 | 1.1391e-09 | 1.1e-09 |  |
| independent EL equations at 40 digits (t_B, both Hdot = 0) | 8.0304e-41 | — | 8.0e-41 | < 1e-38 required |
| S2 scan max c_s^2: 8001x121 vs 16001x241 | 9.9961e-01 | 9.9961e-01 | 0.0e+00 |  |
| S2 scan min G_S: 1x vs 2x | 3.1549e+00 | 3.1549e+00 | 0.0e+00 |  |
| long double vs 50 digits, 1 - c_s^2 (400 points per grid) | 6.7439e-12 | 7.9483e-13 | 6.7e-12 |  |
| S2: covariant 50-digit FD (Richardson h, h/2) vs SymPy | 2.0507e+01 | 2.0507e+01 | 1.7e-20 | h = 1e-06, 192 nodes; single h 1.3e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) vs SymPy | 1.0583e+02 | 1.0583e+02 | 1.0e-16 | h = 1e-06, 192 nodes; single h 1.4e-08 |
| S4: covariant 50-digit FD (Richardson h, h/2) vs SymPy | 2.9515e+04 | 2.9515e+04 | 4.1e-16 | h = 1e-06, 192 nodes; single h 3.3e-08 |
| S2: covariant 50-digit FD (Richardson h, h/2) 2x nodes vs SymPy | 2.0507e+01 | 2.0507e+01 | 1.7e-20 | h = 1e-06, 384 nodes; single h 1.3e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) 2x nodes vs SymPy | 1.0583e+02 | 1.0583e+02 | 1.0e-16 | h = 1e-06, 384 nodes; single h 1.4e-08 |
| S4: covariant 50-digit FD (Richardson h, h/2) 2x nodes vs SymPy | 2.9515e+04 | 2.9515e+04 | 4.1e-16 | h = 1e-06, 384 nodes; single h 3.3e-08 |
| vertex-engine quadratic sector vs corrected generic G_S, F_S (12 random points, 30 digits) | 2.9286e-29 | — | 2.9e-29 |  |
| 50-digit series centres (centres): truncation \|c_K\| R^K at R = 0.05 (H, mu~2) | 4.4775e-63 | 1.4209e-61 | 1.4e-61 | K = 72, radius ~ 0.373 |
| 50-digit series centres (centres_hp): truncation \|c_K\| R^K at R = 0.05 (H, mu~2) | 4.4775e-63 | 1.4209e-61 | 1.4e-61 | K = 72, radius ~ 0.373 |
| Ward identity (zeta = const) | 1.6925e-09 | — | 1.7e-09 | FD in t (h = 1e-5) |
| E_B,max^(3): 1x vs 2x (t, E) grid | 6.2863e+15 | 6.2863e+15 | 0.0e+00 |  |
| E_B,max^(4): 1x vs 2x (t, E) grid | 6.2735e+15 | 6.2735e+15 | 0.0e+00 |  |
| f_NL (equil, kappa = 1, t_e = 20): DOP853 vs Radau | 4.9901e+02 | 4.9901e+02 | 1.7e-11 |  |
| f_NL (kappa = 1): 1x vs 2x quadrature | 4.9901e+02 | 4.9901e+02 | 2.4e-06 |  |
| f_NL (kappa = 1): mode rtol 1e-12 vs 1e-13 | 4.9901e+02 | 4.9901e+02 | 1.4e-10 |  |
| f_NL (equil, kappa = 0.003, t_e = 20): DOP853 vs Radau | -5.8975e-01 | -5.8975e-01 | 5.9e-12 |  |
| f_NL (kappa = 0.003): 1x vs 2x quadrature | -5.8975e-01 | -5.8975e-01 | 1.1e-10 |  |
| f_NL (kappa = 0.003): mode rtol 1e-12 vs 1e-13 | -5.8975e-01 | -5.8975e-01 | 3.9e-12 |  |
| matter Delta (m=2,k=1) DOP853 vs Radau | — | — | 5.7e-12 |  |
| matter Delta (m=8,k=1) DOP853 vs Radau | — | — | 1.2e-10 |  |
| matter Delta (m=2,k=0.01) DOP853 vs Radau | — | — | 1.1e-11 |  |
| matter Delta (m=8,k=0.01) DOP853 vs Radau | — | — | 5.5e-12 |  |
| matter Delta (m=2, k=1): source grid 40001 vs 80001 | -2.6715e+02 | -2.6715e+02 | 4.2e-12 |  |
| chi n_s (target 0.9743): DOP853 vs Radau | 9.7429e-01 | 9.7429e-01 | 8.9e-12 |  |
| chi n_s (target 0.9649): DOP853 vs Radau | 9.6489e-01 | 9.6489e-01 | 8.5e-11 |  |
| zeta transfer T (k = 0.001): DOP853 vs Radau | 9.9944e-01 | 9.9944e-01 | 1.1e-15 | Wronskian 4.4e-16 |
| zeta transfer T (k = 0.01): DOP853 vs Radau | 9.4395e-01 | 9.4395e-01 | 4.6e-14 | Wronskian 1.1e-14 |
| zeta transfer T (k = 0.1): DOP853 vs Radau | -2.0463e+00 | -2.0463e+00 | 1.3e-13 | Wronskian 7.2e-14 |
| I3 = int k^3 n dk: 60 vs 120 k-points | 2.8728e-01 | 2.8728e-01 | 3.4e-12 |  |
| tensor n_k (k = 0.01): DOP853 vs Radau | 1.5307e+00 | 1.5307e+00 | 6.0e-10 |  |
| tensor n_k (k = 0.3): DOP853 vs Radau | 1.2185e-01 | 1.2185e-01 | 6.5e-12 |  |
| tensor n_k (k = 1): DOP853 vs Radau | 4.6918e-02 | 4.6918e-02 | 1.2e-11 |  |
| tensor n_k (k = 3): DOP853 vs Radau | 3.0087e-03 | 3.0087e-03 | 2.7e-13 |  |
| cycles E_B=1e+14: dN_cyc DOP853 vs Radau (3 cycles) | 6.1646e+01 | 6.1646e+01 | 2.5e-12 |  |
| cycles E_B=1e+14: dN_cyc rtol 1e-13 (20 cycles) vs rtol 1e-12 (3 cycles) | 6.1646e+01 | 6.1646e+01 | 1.8e-11 | outer constraint at rtol 1e-12: 6.9e-12 |
| cycles E_B=1e+14: outer Hamiltonian constraint max | 6.5890e-12 | — | 6.6e-12 | < 1e-11 required |
| cycles E_B=1e+15: dN_cyc DOP853 vs Radau (3 cycles) | 6.3179e+01 | 6.3179e+01 | 5.2e-12 |  |
| cycles E_B=1e+15: dN_cyc rtol 1e-13 (20 cycles) vs rtol 1e-12 (3 cycles) | 6.3179e+01 | 6.3179e+01 | 2.4e-11 | outer constraint at rtol 1e-12: 6.5e-12 |
| cycles E_B=1e+15: outer Hamiltonian constraint max | 5.1785e-12 | — | 5.2e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Delta ln a DOP853 vs Radau (cycles 1, 10, 20 + stress) | — | — | 3.7e-13 |  |
| plug-in E_B=1e+14: Friedmann constraint (constraint-exact) | 1.5730e-15 | 1.6521e-15 | 1.7e-15 | < 1e-11 required |
| plug-in E_B=1e+14: free 4-equation integration, Friedmann drift (rel. to 3H^2 / to the bounce energy) | 6.8447e-08 | 1.6047e-11 | 1.6e-11 | Delta ln a free vs exact 7.5e-09 |
| plug-in E_B=1e+15: Delta ln a DOP853 vs Radau (cycles 1, 10, 20 + stress) | — | — | 3.5e-13 |  |
| plug-in E_B=1e+15: Friedmann constraint (constraint-exact) | 1.4603e-15 | 1.7614e-15 | 1.8e-15 | < 1e-11 required |
| plug-in E_B=1e+15: free 4-equation integration, Friedmann drift (rel. to 3H^2 / to the bounce energy) | 6.8447e-08 | 1.6047e-11 | 1.6e-11 | Delta ln a free vs exact 7.5e-09 |

---

## 8. Checklist zero sycophancy (ก)–(จ)

| ข้อ | การตรวจ | ผล |
|:---|:---|:---|
| (ก) clock fold $\partial C/\partial\phi_c=0$ | การเปลี่ยนเครื่องหมายของ $C_\phi$ และ $\min D_c$ ทั้ง run, ทุกวัฏจักร และ stress; นอกหน้าต่างพารามิเตอร์ fold คือรูปแบบความล้มเหลวหลัก (86 กรณี ยืนยันด้วยรูปแบบ constraint-exact) | ตาราง FID, PLUG, STOPS |
| (ข) cusp $\dot\phi_c=0$ | $\min\dot\phi_c$ ทั้ง run, basin และ plug-in; การหยุดทุกกรณีนอกหน้าต่างเป็น fold ไม่ใช่ cusp (0 cusp) | ตาราง FID, BASIN, PLUG, STOPS |
| (ค) tachyon / vacuum ($\kappa<0$, เครื่องหมาย $V_{\phi\Phi}$, $\chi_H$) | screened Hessian, เครื่องหมายจากทฤษฎีบท IR, ทิศ $U$ ใน UV | §5.6, §3 |
| (ง) superluminality | $1-c_s^2$ แบบไม่มี cancellation ที่ 50 หลักบน 8001×121 และ 16001×241 | ตาราง SCAN |
| (จ) 1-loop | power counting ที่ $\Lambda_{\rm sc,min}$ | ตาราง LOOP |

---

## 9. ข้อแนะนำ

**แนะนำ Working Paper v2.0** ทุกเกณฑ์ของ spec ผ่านสำหรับ FP-1 ซึ่งเป็น action แบบ closed form ที่มีค่าคงที่ 7 ตัว อินทิเกรตไปข้างหน้าอย่างเดียว และแทน B1+K แบบ reconstructed ของ M11 ได้ v2.0 ควรระบุหน้าต่าง $E_B\lesssim$ 3.10e+15 GeV (ขอบล่างของ $E_{B,\max}$ จาก strong coupling และจุดที่ลำดับสเกลของ heavy mediator ปิด) และระบุข้อจำกัด 1–7 ในหัวข้อ 0 ให้ชัด โดยเฉพาะหน้าต่างพารามิเตอร์ที่แคบในบางทิศ (ข้อ 6) และการต้องใช้ Regime B ของจักรวาลวงจร (ข้อ 7) Mission 8 (OH-8/OH-6) ควรเริ่มหลัง v2.0 โดยมีโจทย์ค้างคือ (i) UV completion ของ portal ที่มี $M_H\gg\sqrt{\hat\kappa}H_B$ แบบไม่จูน (ii) $c_\pi=\infty$ ของ cuscuton (iii) การ derive profile แบบ sech จากโครงสร้างที่ลึกกว่า และ (iv) S3/S4, $\Lambda_{\rm sc}$ และ Part 4 ของ FP-2 (ต้องขยาย vertex engine ให้รองรับ $P_{\phi X}$) **งานนี้ไม่ได้ทำ OH-6 หรือ OH-8**

---

## 10. Reproducibility
```
python3 M12_first_principles_B1K.py --parts 0,1,2          # Part 0-2 (results/M12_results.json)
python3 M12_first_principles_B1K.py --parts 3 --workers 3  # Part 3
python3 M12_first_principles_B1K.py --parts 4              # Part 4
python3 M12_first_principles_B1K.py --parts 5              # merge + verdict + scorecard + head-to-head + convergence
python3 M12_report_tables.py                               # results/M12_tables.md + รายงานนี้
```
การรันจริงแบ่งเป็นหลาย process (`--only ... --out M12_results_pXX.json`) แล้วรวมใน Part 5 โดยไม่แก้ตัวเลข: `M12_results_p3t.json`: test_background, tachyon, loop_inputs; `M12_results_p3.json`: centres, regularity, ward, strong_coupling, strong_coupling_2x, scale_ordering, loops, vs_M11; `M12_results_p3fd.json`: quad_check, fd2, fd3, fd4, fd2_2x, fd3_2x, fd4_2x; `M12_results_p3hp.json`: centres_hp, regularity_hp, regularity_np96; `M12_results_p4.json`: background, matter, matter_2x, fnl, transfers, module, cycles_rtol12_firstpass, cycles, plugin, gw, late_time; `M12_results_p2b.json`: fp1_basin_x1_12, fp1_basin, fp1_basin_big, fp1_robust; `M12_results_p2c.json`: fp1_basin_drift_check; `M12_results_p2e.json`: fp1_edges; `M12_results_p2f.json`: fp1_cusp_check; `M12_results_p1b.json`: dt_identity
