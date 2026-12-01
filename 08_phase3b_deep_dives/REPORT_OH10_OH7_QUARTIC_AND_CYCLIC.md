# รายงาน Phase 3B — Deep Dive Mission 4: Quartic DHOST Audit ($S^{(4)}[\tilde\zeta]$, $P_{XXXX}$ & Convergence), Complete Boundary-Term $f_{\rm NL}(k_B)$ และ Bounded Cyclic Ekpyrotic Cosmology พร้อมการเจือจาง GW/Entropy ข้ามวัฏจักร (`OH-10` + `OH-7`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M9_OH10_OH7_quartic_dhost_and_bounded_cyclic.py` (ทุกการคำนวณ, ต่อยอดจาก M8 ผ่าน import ไม่พิมพ์สูตรซ้ำ), `results/M9_results.json` + `results/M9_log.txt`, `M9_report_tables.py` สร้าง **ทุกตาราง** ใน `results/M9_tables.md` **และทุกตัวเลขผลลัพธ์ในเนื้อความรายงานนี้** จาก JSON ผ่าน `M9_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ
**ขอบเขต:** ไม่ทำ 3D lattice (`OH-6`) และไม่ทำ unpolarized 3+1D BKL ในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** (i) DHOST Ia ที่ซ่อมระดับ cubic แล้ว (M8: เงื่อนไขแม่นตรงสามข้อบน $P_{XXX}$ ที่ $t_\gamma$) รอดที่ระดับ quartic หรือไม่ — $P_{XXXX}$ ลบ pole ของ $S^{(4)}$ ที่ γ-crossing ได้หรือไม่ และ $E_B^{\max}$ ลดลงเท่าใด; (ii) $f_{\rm NL}(k_B)$ สัมบูรณ์ (รวม boundary term ของ field redefinition) และ matter ที่ couple กับ metric รอด $\delta X\to\infty$ ที่ $t_\gamma$ หรือไม่; (iii) จักรวาลวัฏจักร ekpyrotic แบบมีขอบเขต (bounded potential) แก้ Planck trapping ได้หรือไม่ และ (iv) GW/entropy เจือจางได้ด้วย $\Delta N_{\rm cyc}=0$ (Regime A) หรือบังคับให้ $\Delta N_{\rm cyc}>0$ (Regime B, BGV)

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert`; $S^{(4)}$ อนุมานด้วย SymPy จาก action โคแวเรียนต์ (constraint ชั้นที่หนึ่งยกกำลังสี่ **และ** constraint ชั้นที่สอง $\delta N^{(2)},\psi^{(2)}$ ซึ่งพิสูจน์ว่าเป็น auxiliary แท้) และตรวจไขว้อิสระด้วย action โคแวเรียนต์เต็มบนเมตริกรบกวน (mpmath 50 หลัก, finite difference 16 จุดในแอมพลิจูด); Laurent ที่ $\lvert t-t_\gamma\rvert$ = 1e-6, 1e-9, 1e-12 + principal part ด้วย Cauchy contour (64 จุด, รัศมี 0.08, 50 หลัก); DOP853 (`rtol=1e-12`, `atol=1e-13`) ตรวจซ้ำด้วย Radau และ `rtol=1e-13`; z-score เทียบ `OBSERVATIONAL_BENCHMARKS_2026.md` (stat ⊕ syst); เมื่อไม่ผ่านรายงานว่าไม่ผ่าน (zero sycophancy)

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบสั้น: DHOST Ia bounce ที่มี γ-crossing พังที่ระดับ quartic — QUARTIC STRONG-COUPLING NO-GO.** pole ของ $S^{(4)}$ ที่ $t_\gamma$ (ลำดับสูงสุด 8 ใน basis $\zeta_n$ ของ M8 และ 6 ใน basis ที่สอดคล้องกับ cubic vertex ที่ regularise แล้ว) **ลบไม่ได้** ด้วย $P_{XXXX}$ (และไม่ได้แม้เพิ่ม $f_{XXXX}$, $Q_{XXXX}$ และ total derivative ทุกแบบ): residual ร่วม Q1–Q3 ดีที่สุด 1.8e-07 เทียบกับ 6.2e-49 ของเงื่อนไข cubic ใน M8 ⇒ $\Lambda^{(4)}\to0$ ที่ $t_\gamma$ สำหรับ **ทุก** $E_B$ (ไม่มีหน้าต่าง $E_B$ ใดผ่าน) ส่วน **ภาค cyclic (OH-7) รอดแบบมีเงื่อนไข**: bounded ekpyrotic ไม่มี Planck trapping, Regime A ($\Delta N_{\rm cyc}=0$) ถูก falsify (Tolman + stimulated GW runaway) และ Regime B ($\Delta N_{\rm cyc}\approx$ 57.917605) เจือจางได้สมบูรณ์แต่ **past-incomplete ตาม BGV** ($\lambda_{\rm past}$ = 1.29e+49 s)

1. **$S^{(4)}$ แม่นตรง (SymPy) — โครงสร้าง:** vertex quartic ต่อ quadrilateral ราว 744 kB (codegen); $\delta N^{(2)},\psi^{(2)}$ เป็น auxiliary (สมการไม่มีอนุพันธ์เวลาของมัน, kernel สมมาตร $2\times2$); $P_{XXXX}$ ปรากฏ **เพียงพจน์เดียว** $384a^3p_4\dot{\tilde\zeta}^4/\tilde\Theta^4$ ($p_4=P_{XXXX}/24$, assert ผ่านทั้ง 4 quadrilateral); $V_4$ เป็น Laurent polynomial แม่นตรงในสเกลโมเมนตัม (กำลังคู่ −8…12, residual 3.7e-46)
2. **ตรวจไขว้อิสระ (action โคแวเรียนต์บนเมตริกรบกวน, 50 หลัก):** $\partial^4S/\partial\epsilon_1\cdots\partial\epsilon_4$ (16 จุด, $h$ = 1e-07 และ $h/2$ + Richardson, 192 time nodes) เทียบสูตร: rel. diff = 1.4e-18 (ผ่าน; ตาราง F4) — ที่ $h$ เดียวไม่ extrapolate: 1.6e-08 (truncation $O(h^2)$ ของ FD เอง, ลดตาม $h^2$)
3. **Laurent audit:** ใน basis $\tilde\zeta$ และ $\zeta_n$ pole มีลำดับสูงสุด 8 (ตาราง L1); basis ที่ "ถูกต้องทางฟิสิกส์" คือ basis ที่ cubic vertex เป็น $V_{\rm reg}$ ของ M8 — การ regularise ด้วย IBP ใน M8 แฝง **field redefinition เอกฐาน** $\delta_c=-(bw)_{(1,q)}\zeta_q/(2a^3G_S)$ ซึ่งต้องพาไปถึง quartic (ทำแล้ว, normalisation ตรวจกับ M8 ถึง 1.8e-24, residual IBP ของ cubic บน 24 สามเหลี่ยมคู่ ≤ 6.0e-45)
4. **ลบ pole ไม่ได้ (ตาราง L3):** basis $\zeta_n$: IBP อย่างเดียว 3.8e-03, + $P_{XXXX}$ 3.0e-04, + $P_{XXXX}+f_{XXXX}+Q_{XXXX}$ 6.9e-05; basis cubic-consistent: IBP 4.8e-04, + $P_{XXXX}$ 2.5e-07 (Q1 เดี่ยว 1.7e-07), + $f_{XXXX}$ 2.0e-07, + $Q_{XXXX}$ 1.8e-07; out-of-sample Q4 9.7e-07; ไม่ไวต่อ window ของ redefinition ($w\equiv1$: 2.5e-07) — สัมประสิทธิ์ $f_{XXXX}$ อันดับ ≥4 วิ่งไปถึง 2e+45 (ทิศทางไร้ผล = **fine-tuning wall**) โดย residual ไม่ลด
5. **$\Lambda^{(4)}$ เทียบ $\Lambda^{(3)}$ (ตาราง S):** ประเมินแบบ operator-by-operator ในสอง basis (ζ_n ของ M8 และ ζ̃ ของเมตริกที่ไม่ redefine — ค่าเชิง operator ขึ้นกับ basis จึงรายงานทั้งคู่เป็นช่วง). ในบริเวณ bounce ($\lvert t\rvert\le2$) นอกหน้าต่าง γ ($\lvert t-t_\gamma\rvert>0.6$): $\min\Lambda^{(4)}/H_B$ = 9.13e+00 / 2.16e+01 ($E_B$=1e14, ζ_n / ζ̃), 4.24e+00 / 8.60e+00 (1e15) เทียบ $\Lambda^{(3)}$ ของ M8 = 4.18e+01, 1.26e+01 ⇒ **quartic เข้มกว่า cubic**: แม้ไม่นับ pole เกณฑ์ $\Lambda^{(4)}\ge10H_B$ ให้ $E_B^{\max}$ เพียง 7.62e+13 – 6.86e+14 GeV (ζ_n – ζ̃) ต่ำกว่า 1.44e+15 GeV ของ M8; **และรอบ $t_\gamma$ $\Lambda^{(4)}\to0$** — ครึ่งความกว้างของหน้าต่าง $\Lambda^{(4)}<10H_B$ = 1.00e-03 / 1.00e-04 $t_B$ ที่ $E_B$ = 1e11 GeV และ 3.16e-02 / 3.16e-03 $t_B$ ที่ 1e13 GeV ⇒ เมื่อรวม pole ไม่มี $E_B$ ใดผ่านเกณฑ์ทุกเวลา: **$E_B^{\max}\to0$** ตราบใดที่ไม่มีกลไกลบ pole quartic
6. **อนุกรม $P(\phi_\gamma,X)$ (ตาราง TR):** $p_0..p_3$ = -0.518915495, 1.0378309912, -1.027810121, 0.3985143881; $p_4$ (best fit, ไม่ใช่คำตอบแม่นตรง) = 1.0583193359; อัตราส่วน $\lvert p_{n+1}/p_n\rvert$ = 2.000, 0.990, 0.388, 2.656 เป็น O(1) (รัศมีใน $y$ ประมาณ 0.377) — ไม่มีสัญญาณการลู่ออกแบบ factorial แต่ $p_4$ **ไม่ถูกกำหนดเฉพาะตัว** (best fit 0.126025 เมื่อใช้ $P_{XXXX}$ อย่างเดียว เทียบ 1.058319 เมื่อเพิ่ม $f_{XXXX}$) ⇒ ปัญหาเป็น **โครงสร้าง** (ไม่มีคำตอบที่อันดับ 4) ไม่ใช่การลู่ออกของ Taylor series
7. **$f_{\rm NL}$ สัมบูรณ์ (ตาราง FN):** boundary term ของ field redefinition มีขนาด ≤ 1.30% ($\kappa=1$) และ ≤ 0.060% ($\kappa=0.003$); ที่ $k_B$ ($\kappa=1$) $f_{\rm NL}$ แกว่งตาม $t_e$ (โหมด sub-horizon: equilateral -257.7 เฉลี่ย, max $\lvert f\rvert$ 1047); super-horizon ($\kappa=0.003$) ลู่เข้าตาม $t_e^{-1/2}$ (decaying mode ของ $\tilde\zeta$ ในช่วง $a\propto t^{1/2}$) ไปที่ $f_{\rm NL}^\infty$ = +29.918; ความ perturbative $\max f_{\rm NL}\sqrt{P_\zeta}$ ≤ 1.41e-05 ≪ 1
8. **Matter coupling ที่ $t_\gamma$ (ตาราง MA1–MA2):** $\Phi$, $\Psi$ มี simple pole ที่ residue ตรงข้ามกันพอดี (-8.5793, +8.5793) ⇒ **Weyl ปกติ** ($\Phi+\Psi$ ลำดับ 3.7e-11) — ส่วนเอกฐานเป็นโหมด conformal; แต่ของไหลทดสอบที่ couple แบบ **minimal ไดเวอร์จ** ($\Delta\cdot\delta$ → -34.32 สำหรับ $w=1/3$, -27.45 สำหรับ $w=1/15$) ⇒ **minimal matter coupling: FALSIFIED**; coupling แบบ $\hat g=e^{-(X+1)}g$ ลบส่วน conformal ได้แม่นตรง ⇒ Δ ปกติ (+45.1, -9.63 ที่ δ = 1e-6)
9. **Bounded cyclic ekpyrotic (ตาราง CY, CS):** 20 วัฏจักรต่อ $E_B$; $\Delta N_{\rm cyc}$ = 56.591987 ($E_B$=1e14, $T_{\rm rh}$ = 1.500e+11 GeV) และ 57.917605 (1e15, 4.992e+12 GeV); คงที่ระดับ 1.4e-12; DOP853 vs Radau 3.6e-11; Hamiltonian constraint ≤ 7.5e-12; ekpyrosis ให้ ln(aH) โต 100.54 ≥ 60 ที่ CMB ต้องการ, shear ถูกกด exp(-143.8), ของไหลจากวัฏจักรก่อนถูกกดเหลือ 5e-98 ที่ทางเข้า bounce; **ไม่มี Planck trapping** (สนามกลับสู่ plateau ของ cell ถัดไปทุกวัฏจักร, คาบ 207.6 Gyr)
10. **Regime A vs B (ตาราง RA, RB, DN, BG):** Regime A: Tolman radiation ทำลาย bounce ที่วัฏจักร m = 7 (1e14) / 25 (1e15), $\max_xn^{(50)}$ = 1.69e+72 ⇒ **FALSIFIED**; Regime B: $\Omega^\infty/\Omega_1$ = 1.000000000000, $\Omega_{\rm GW}h^2$ = 2.76e-23 / 1.26e-18 ≪ 1.232e-6; $\Delta N_{\min}$ = 0.755 / 0.416 (ถูกกำหนดโดย Tolman ไม่ใช่ GW); **BGV:** $H_{\rm avg}>0$ ⇒ $\lambda_{\rm past}$ จำกัด (1.92e+48 / 1.29e+49 s; ที่ $\Delta N_{\min}$: 3.79e+49 s) ⇒ ไม่มี free lunch: การเจือจางบังคับ past-incompleteness

| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| $S^{(4)}$ ถูกต้อง? | อนุมานครบ (constraint ชั้น 1 และ 2), FD โคแวเรียนต์ 1.4e-18 | ตาราง S1, F4 |
| pole quartic ที่ $t_\gamma$ ลบด้วย $P_{XXXX}$ ได้? | **ไม่ได้** — residual ร่วม 2.5e-07 ($P_{XXXX}$), 1.8e-07 (ทุกฟังก์ชัน) | ตาราง L1, L3, L4 |
| $E_B^{\max}$ ใหม่ | **ไม่มีหน้าต่าง** ($\Lambda^{(4)}\to0$ ที่ $t_\gamma$); ถ้าไม่นับ pole: 7.62e+13 – 6.86e+14 GeV (ต่ำกว่า M8 1.44e+15 GeV) | ตาราง S |
| อนุกรม $p_n$ ลู่เข้า? | ไม่มีสัญญาณลู่ออก (อัตราส่วน O(1)) แต่ไม่มีคำตอบแม่นตรงที่ $n=4$ = fine-tuning wall | ตาราง TR, L4 |
| minimal matter รอด $\delta X\to\infty$? | **ไม่** (Δ simple pole); X-coupled $C=e^{-(X+1)}$ รอด; Weyl ปกติเสมอ | ตาราง MA1, MA2 |
| bounded cyclic แก้ Planck trapping? | **ใช่** — ทุกวัฏจักรกลับสู่ plateau, $E_B\ll M_{\rm Pl}$ | ตาราง CY, CS |
| Regime A ($\Delta N=0$) | **FALSIFIED** — Tolman + stimulated runaway | ตาราง RA |
| Regime B ($\Delta N>0$) | ผ่านข้อมูล แต่ **past-incomplete (BGV)** | ตาราง RB, DN, BG, O |
| พร้อม Technical Working Paper? | ภาค OH-7 (cyclic, Regime B): พร้อม **แบบมีเงื่อนไข**; ภาค bounce (OH-10): **ยังไม่พร้อม** — ส่วน 7 | ส่วน 7 |

**สถานะใหม่:** `OH-10` → **FALSIFIED ที่ระดับ quartic สำหรับ DHOST Ia + γ-crossing** (ภายใน function space ที่ทดสอบ: Taylor data ของ $P,Q,f$ ที่ $t_\gamma$, total derivative ทุกแบบ, basis ที่สอดคล้องกับ cubic); `OH-7` → **CONDITIONAL-SURVIVES (Regime B)** โดยมีราคาเป็น past-incompleteness

---

## 1. Conventions และสิ่งที่นำเข้าจาก M8

ใช้ convention เดิมทั้งหมดของ M8 (import โมดูล ไม่พิมพ์ซ้ำ): signature $(-,+,+,+)$, $X=g^{\mu\nu}\phi_\mu\phi_\nu$, unitary gauge $\phi=t/t_B$, $t_B=M=1$, $\mu=M/H_B=(\sqrt3/2)(M/E_B)^2$, $y=X+1$, $P=\sum p_ny^n$, $Q=\sum q_ny^n$, $f=\tfrac12+\sum f_ny^n$, DHOST Ia ($A_1=A_2=A_3=A_5=0$, $A_4=6f_X^2/f$, $c_T=1$ ทุก $X$). พื้นหลัง M2a ($a=(1+t^2)^{1/4}$, $\tilde\Theta=H+e^{-4t^2/9}/4$, $G_S=F_S=(2t^2+1)/(1+t^2)$), $t_\gamma$ = -0.5742375185981345609 $t_B$, เงื่อนไข cubic ของ M8 ($p_3,p_3',p_3''/2$ ที่ $t_\gamma$) = 0.3985143881, 0.6562109198, 0.9829217330…

**Normalisation ของ Fourier multilinear (M8):** สำหรับโหมดต่างกัน สัมประสิทธิ์ multilinear $V_n$ เป็นอนุพันธ์ผสมเต็ม ⇒ Lagrangian เฉลี่ยของ $\tilde\zeta=g(t)\sum_a\cos(\mathbf k_a\cdot\mathbf x)$ คือ $V_3/4$ (cubic) และ $V_4/8$ (quartic)

---

## 2. Part 1 — Quartic action $S^{(4)}[\tilde\zeta]$, $P_{XXXX}$ และ $\Lambda^{(4)}$

### 2.1 การอนุมาน
action โคแวเรียนต์ถูกลดเป็น ADM (M8) แล้วขยายถึงอันดับสี่บน quadrilateral เชิงตัวเลข $\mathbf k_a\lambda$ (4 slot + 6 pair slot): ขา (slot เดี่ยว) ใช้ constraint ชั้นหนึ่ง $\delta N=\dot{\tilde\zeta}/\tilde\Theta$, $\psi=Z_c\tilde\zeta+\Xi\dot{\tilde\zeta}/k^2$; คู่ (pair slot) ถือ $\delta N^{(2)}_{ab}$, $\psi^{(2)}_{ab}$ ไว้เป็นตัวแปร — สมการของมันเป็นพีชคณิต (VERIFIED) จึงกำจัดได้แม่นตรง $L_4=L_0-\sum_{\rm pairings}J_1^TM^{-1}J_2$ (kernel $M(q)$ สมมาตร); basis $\zeta_n$ ของ M8 ($\tilde\zeta=\zeta_n+\delta$, $\delta$ จาก ζ̈-probe ของ $V_3$) ถูกพาไปถึง quartic ผ่าน $\zeta_{\rm pair}=\beta_1\delta N^{(2)}+\delta$ แบบ abstract แล้วประกอบเชิงตัวเลขใน codegen

| quadrilateral | $k_1,k_2,k_3,k_4$ | vertex (kB) | $P_{XXXX}$ ปรากฏเป็น | ลำดับอนุพันธ์สูงสุดของ δ |
|:---:|:---:|:---:|:---:|:---:|
| Q1 | (1,0,0) (0,1,0) (−2,1,0) (1,−2,0) | 745 | $384a^3p_4\dot\zeta^4/\tilde\Theta^4$ เท่านั้น | 1 |
| Q2 | (1,0,0) (0,1,0) (0,0,1) (−1,−1,−1) | 740 | $384a^3p_4\dot\zeta^4/\tilde\Theta^4$ เท่านั้น | 1 |
| Q3 | (2,0,0) (−1,1,0) (0,−2,1) (−1,1,−1) | 746 | $384a^3p_4\dot\zeta^4/\tilde\Theta^4$ เท่านั้น | 1 |
| Q4 (out-of-sample) | (1,1,0) (−2,0,1) (0,−1,−2) (1,0,1) | 746 | $384a^3p_4\dot\zeta^4/\tilde\Theta^4$ เท่านั้น | 1 |

### 2.2 ตรวจไขว้อิสระด้วย action โคแวเรียนต์เต็ม
ความหนาแน่นโคแวเรียนต์ $\sqrt{-g}L_{\rm cov}$ ถูกประเมินผ่านเอกลักษณ์ $\sqrt{-g}L_{\rm cov}=\sqrt{-g}\mathcal L_{\rm ADM}+\partial_\mu J^\mu$ ที่ M8 พิสูจน์แบบ pointwise (40 หลัก) บนเมตริก finite-amplitude ทั่วไป ($\int\partial J=0$ บนหน้าต่าง compact และ torus) — เมตริก $g_{\mu\nu}$ สร้างจาก $N=1+\delta N+\delta N^{(2)}$, $N_i=\partial_i(\psi+\psi^{(2)})$, $h_{ij}=a^2e^{2\zeta}\delta_{ij}$ (ζ ของเมตริกรวม $\beta_1\delta N$) บนหน้าต่างเวลา compact (ไม่มี boundary term), ฟังก์ชันโคแวเรียนต์ทดสอบที่มี $p_3,p_4\neq0$; $K_{ij}$, $R^{(3)}$, $\delta N$-gradients และฟังก์ชัน $P,Q,F,f,A_4$ คำนวณเชิงตัวเลขจากสนามที่ประกอบแล้ว (mpmath 50 หลัก; ฟังก์ชันพื้นหลังถูกส่งเป็นตัวเลขต่อ node) แล้วหา $\partial^4S/\partial\epsilon^4$ ด้วย central difference 16 จุดที่สอง step + Richardson:

| หน้าต่าง $(t_c,\sigma)$ | time nodes × spatial | $h$ | FD ($h$) | FD ($h/2$) | Richardson $(4D_{h/2}-D_h)/3$ | สูตร SymPy (constraint ชั้น 1+2) | rel. diff ($h$ / $h/2$ / Richardson) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| (1.5, 0.15) | 192 × 5² | 1e-07 | -8195.01838921646830 | -8195.01848656636978 | -8195.01851901633694 | -8195.01851901633693 | 1.6e-08 / 4.0e-09 / **1.4e-18** |

### 2.3 Laurent audit และ principal part
| pattern | ζ̃ (ไม่ redefinition): slope 1e-6→1e-9 / 1e-9→1e-12 | ζ_n (basis M8 on-shell): slope | ลำดับ pole จาก contour: basis Y | basis X (cubic-consistent) |
|:---:|:---:|:---:|:---:|:---:|
| ζζζζ | -0.0000 / -0.0000 | 4.0000 / 4.0000 | 4 | 0 |
| ζζζζ̇ | 2.0000 / 2.0000 | 5.0000 / 5.0000 | 5 | 2 |
| ζζζ̇ζ | 2.0000 / 2.0000 | 5.0000 / 5.0000 | 5 | 2 |
| ζζζ̇ζ̇ | 4.0000 / 3.8055 | 6.0000 / 6.0000 | 6 | 4 |
| ζζ̇ζζ | 2.0000 / 2.0000 | 5.0000 / 5.0000 | 5 | 2 |
| ζζ̇ζζ̇ | 4.0000 / 3.9899 | 6.0000 / 6.0000 | 6 | 4 |
| ζζ̇ζ̇ζ | 4.0000 / 3.9899 | 6.0000 / 6.0000 | 6 | 4 |
| ζζ̇ζ̇ζ̇ | 5.0000 / 5.0000 | 7.0000 / 7.0000 | 7 | 5 |
| ζ̇ζζζ | 2.0000 / 2.0000 | 5.0000 / 5.0000 | 5 | 2 |
| ζ̇ζζζ̇ | 4.0000 / 3.9899 | 6.0000 / 6.0000 | 6 | 4 |
| ζ̇ζζ̇ζ | 4.0000 / 3.9899 | 6.0000 / 6.0000 | 6 | 4 |
| ζ̇ζζ̇ζ̇ | 5.0000 / 5.0000 | 7.0000 / 7.0000 | 7 | 5 |
| ζ̇ζ̇ζζ | 4.0000 / 3.9954 | 6.0000 / 6.0000 | 6 | 4 |
| ζ̇ζ̇ζζ̇ | 5.0000 / 5.0000 | 7.0000 / 7.0000 | 7 | 5 |
| ζ̇ζ̇ζ̇ζ | 5.0000 / 5.0000 | 7.0000 / 7.0000 | 7 | 5 |
| ζ̇ζ̇ζ̇ζ̇ | 6.0000 / 6.0000 | 8.0000 / 8.0000 | 8 | 6 |

**Basis ที่สอดคล้องกับ cubic (X):** M8 regularise $V_3$ ด้วย $V_{\rm reg}=V-D[bw]$; $D$ คือ total derivative **บวก** การแทน $\ddot{\tilde\zeta}$ บน shell — ส่วนหลังคือ field redefinition $\delta_c=-(bw)_{(1,q)}{\rm legs}_q/(2a^3G_S)$ ที่มี pole ถึงอันดับ MMAX ของ M8 จึงต้องรวมใน quartic (คลาส `PairIBPRedefinition`); normalisation ของ probe ตรวจกับ M8 unreduced vertex: |ratio − 1| ≤ 1.8e-24

### 2.4 ทดสอบการลบ pole: $P_{XXXX}$, $f_{XXXX}$, $Q_{XXXX}$ + total derivative
ระบบเชิงเส้น (vertex affine ใน $p_4,f_4$) ต่อ quadrilateral: principal part ทุก pattern ทุกอันดับ = principal part ของ $d/dt[b_P(t)\,{\rm legs}_P]$ บน shell + ผลของ Taylor data ($p_4$ คำนวณเชิงวิเคราะห์จาก $384a^3/\tilde\Theta^4$); ร่วม Q1–Q3 และทดสอบ out-of-sample บน Q4 ($Q_{XXXX}$ ติด (*) เพราะ $q_4$ เข้าถึง cubic ผ่าน $F(A)=\sum q_n\int_0^A(1-s^2)^nds$ — ใส่เพื่อความครบเท่านั้น)

| basis | อิสระที่ใช้ | Q1 เท่านั้น: residual (rank) | ร่วม Q1–Q3: residual (rank) | out-of-sample Q4 (Taylor data คงที่) |
|:---:|:---|:---:|:---:|:---:|
| ζ_n (M8 on-shell, ไม่รวม δ_b) | IBP only | 4.2e-03 (128/128) | 3.8e-03 (384/384) | — |
| ζ_n (M8 on-shell, ไม่รวม δ_b) | $P_{XXXX}$ | 2.0e-04 (132/132) | 3.0e-04 (388/388) | 3.6e-04 |
| ζ_n (M8 on-shell, ไม่รวม δ_b) | $P_{XXXX}$+$f_{XXXX}$ | 2.0e-04 (134/138) | 2.2e-04 (390/394) | 4.8e-04 |
| ζ_n (M8 on-shell, ไม่รวม δ_b) | $P_{XXXX}$+$f_{XXXX}$+$Q_{XXXX}$(*) | 1.6e-46 (140/144) | 6.9e-05 (396/400) | 4.7e-05 |
| cubic-consistent (รวม δ_b จาก IBP ของ S3) | IBP only | 2.6e-04 (208/208) | 4.8e-04 (624/624) | — |
| cubic-consistent (รวม δ_b จาก IBP ของ S3) | $P_{XXXX}$ | 1.7e-07 (212/212) | 2.5e-07 (628/628) | 3.3e-07 |
| cubic-consistent (รวม δ_b จาก IBP ของ S3) | $P_{XXXX}$+$f_{XXXX}$ | 1.7e-08 (216/220) | 2.0e-07 (632/636) | 9.7e-07 |
| cubic-consistent (รวม δ_b จาก IBP ของ S3) | $P_{XXXX}$+$f_{XXXX}$+$Q_{XXXX}$(*) | 1.4e-08 (219/226) | 1.8e-07 (636/642) | 1.7e-06 |

Taylor data ที่ fit ได้ดีที่สุด (40 หลักใน JSON; **ไม่ใช่คำตอบแม่นตรง** เพราะ residual ไม่เป็นศูนย์ และเปลี่ยนตามชุดฟังก์ชันที่ใช้ ⇒ ไม่มีเงื่อนไข $P_{XXXX}$ ที่มีความหมาย):

| สัมประสิทธิ์ | fit ร่วม basis X: $P_{XXXX}$ เท่านั้น | fit ร่วม basis X: $P_{XXXX}+f_{XXXX}$ | fit Q1 เท่านั้น basis X: $P_{XXXX}$ |
|:---:|:---:|:---:|:---:|
| $p_4^{(0)}(t_\gamma)/0!$ | 0.12602520859310253562 | 1.05831933599557086594 | 0.11462737592438006641 |
| $p_4^{(1)}(t_\gamma)/1!$ | 0.73450636485078661764 | 0.37211999372672036806 | 0.71408202293798865520 |
| $p_4^{(2)}(t_\gamma)/2!$ | -7.6927585609821530294 | -5.5206378524061605742 | -7.7182454559341356552 |
| $p_4^{(3)}(t_\gamma)/3!$ | 6.63711445024370824673 | -9.3922868954069065264 | 6.61873546206876774548 |
| $f_4^{(0)}(t_\gamma)/0!$ | — | -0.5483491345757047549 | — |
| $f_4^{(1)}(t_\gamma)/1!$ | — | 1.16275184722410120699 | — |
| $f_4^{(2)}(t_\gamma)/2!$ | — | -2.8809056210538611185 | — |
| $f_4^{(3)}(t_\gamma)/3!$ | — | 12.8529331542999220439 | — |
| $f_4^{(4)}(t_\gamma)/4!$ | — | -9.0232901167427929296 | — |
| $f_4^{(5)}(t_\gamma)/5!$ | — | -1.3187748090436107878 | — |
| $f_4^{(6)}(t_\gamma)/6!$ | — | 8.43674651853331534166 | — |
| $f_4^{(7)}(t_\gamma)/7!$ | — | 6.14861599511376778365 | — |

### 2.5 Strong-coupling scale $\Lambda^{(4)}$
นอก $\lvert t-t_\gamma\rvert<0.6$ basis X และ ζ_n ตรงกันแม่นตรง (window $w<e^{-64}$); operator $(P,d)$: $n$ = จำนวน $\dot\zeta$ + $d$, field canonical $\zeta=\chi/(\mu\sqrt{2G_S})$ ⇒ $g_4=\lvert c_{P,d}\rvert/4!\,a^{d-3}/(2G_S)^2/\mu^2$, $\Lambda^{(4)}/H_B=(\mu^2/g_4')^{1/n}$ (แยก $d$ ด้วย DFT แม่นตรงบน $\lvert\lambda^2\rvert=1$)

| basis | $E_B$ [GeV] | $\mu=M/H_B$ | $\min\Lambda^{(4)}/H_B$, bounce region $|t|\le2$, $|t-t_\gamma|>0.6$ | $\Lambda^{(4)}(t=0)/H_B$ | $\min_{|t-t_\gamma|>0.6}\Lambda^{(4)}/H_B$ (t) | หน้าต่าง $\Lambda^{(4)}<10H_B$ รอบ $t_\gamma$ | $\Lambda^{(4)}/H_B$ ที่ $|t-t_\gamma|$=1e-4 | M8: $\min_t\Lambda^{(3)}/H_B$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| ζ_n (Q1–Q3) | 1e+11 | 5.14e+14 | 9.13e+01 | 3.28e+02 | 6.91e+01 (-10.00) | 1.00e-03 $t_B$ | 3.32e-02 | — |
| ζ_n (Q1–Q3) | 1e+12 | 5.14e+12 | 4.24e+01 | 1.74e+02 | 3.21e+01 (-10.00) | 1.00e-02 $t_B$ | 1.81e-03 | — |
| ζ_n (Q1–Q3) | 1e+13 | 5.14e+10 | 1.97e+01 | 6.91e+01 | 1.49e+01 (-10.00) | 3.16e-02 $t_B$ | 1.52e-05 | 1.32e+02 |
| ζ_n (Q1–Q3) | 1e+14 | 5.14e+08 | 9.13e+00 | 2.75e+01 | 6.91e+00 (-10.00) | 3.16e-02 $t_B$ | 1.52e-09 | 4.18e+01 |
| ζ_n (Q1–Q3) | 1e+15 | 5.14e+06 | 4.24e+00 | 1.09e+01 | 3.21e+00 (-10.00) | 3.16e-02 $t_B$ | 1.52e-13 | 1.26e+01 |
| ζ_n (Q1–Q3) | 1e+16 | 5.14e+04 | 1.83e+00 | 4.36e+00 | 1.49e+00 (-10.00) | 3.16e-02 $t_B$ | 1.52e-17 | 2.71e+00 |
| ζ̃ ไม่ redefinition (Q1) | 1e+11 | 5.14e+14 | 2.68e+02 | 3.55e+02 | 1.88e+02 (-9.85) | 1.00e-04 $t_B$ | 7.78e+00 | — |
| ζ̃ ไม่ redefinition (Q1) | 1e+12 | 5.14e+12 | 1.36e+02 | 1.99e+02 | 1.06e+02 (-9.85) | 3.16e-04 $t_B$ | 7.78e-01 | — |
| ζ̃ ไม่ redefinition (Q1) | 1e+13 | 5.14e+10 | 5.43e+01 | 7.93e+01 | 5.43e+01 (-1.20) | 3.16e-03 $t_B$ | 7.78e-02 | 1.32e+02 |
| ζ̃ ไม่ redefinition (Q1) | 1e+14 | 5.14e+08 | 2.16e+01 | 3.16e+01 | 2.16e+01 (-1.20) | 3.16e-02 $t_B$ | 7.70e-03 | 4.18e+01 |
| ζ̃ ไม่ redefinition (Q1) | 1e+15 | 5.14e+06 | 8.60e+00 | 1.26e+01 | 8.60e+00 (-1.20) | 3.16e-02 $t_B$ | 7.70e-05 | 1.26e+01 |
| ζ̃ ไม่ redefinition (Q1) | 1e+16 | 5.14e+04 | 3.42e+00 | 5.01e+00 | 3.15e+00 (-10.00) | 3.16e-02 $t_B$ | 7.70e-07 | 2.71e+00 |

### 2.6 อนุกรม $P(\phi_\gamma,X)$
| n | $p_n(t_\gamma)$ (40 หลัก) | ที่มา |
|:---:|:---|:---|
| 0 | -0.518915495609871507973179726015443869225 | สมการพื้นหลัง (M8) |
| 1 | 1.03783099121974301594635945203088773845 | สมการพื้นหลัง (M8) |
| 2 | -1.027810121227022174074884718049270011513 | $G_S$ (M8) |
| 3 | 0.3985143881690756917056618429095836775658 | เงื่อนไขแม่นตรง cubic (M8) |
| 4 | 1.058319335995570865940989759364928476093 | best fit quartic (ไม่มีคำตอบแม่นตรง) |

| อัตราส่วน | ค่า |
|:---:|:---:|
| |p1/p0| | 2.0000 |
| |p2/p1| | 0.9903 |
| |p3/p2| | 0.3877 |
| |p4/p3| | 2.6557 |

**คำตัดสิน Part 1: QUARTIC STRONG-COUPLING NO-GO.** ที่ระดับ cubic เงื่อนไขปิดด้วยฟังก์ชันเดียว ($P_{XXX}$, สามเงื่อนไข) แต่ระดับ quartic ไม่มีคำตอบใน function space ที่เป็นไปได้ทั้งหมดของ DHOST Ia ที่อันดับนี้ — pole ที่เหลือหลัง fit ที่ดีที่สุดยังมีอันดับถึง 6 ⇒ in-in integral ของ trispectrum และ 1-loop correction ของ $P_\zeta$ ไดเวอร์จ ไม่ว่า $E_B$ เท่าใด ช่องโหว่เดียวที่ยังไม่ปิด: การ retune ฟังก์ชันระดับ cubic ($Q_{XXX},f_{XXX},Q_{XX},f_{XX}$) **ร่วม** กับ quartic (ปัญหา nonlinear เพราะ vertex quartic ไม่ affine ในข้อมูลเหล่านั้น) — ส่วน 7

---

## 3. Part 2 — $f_{\rm NL}(k_B)$ สัมบูรณ์ และ matter coupling ที่ $t_\gamma$

### 3.1 Boundary term ของ field redefinition
$\langle\tilde\zeta^3\rangle=\langle\zeta_n^3\rangle_{\rm in-in}+\sum_aV_3^{(a'')}(k)[C_b,C_c](t_e)/(2a^3G_S)$, $C=(\lvert u\rvert^2,{\rm Re}\,\dot uu^*,{\rm Re}\,\ddot uu^*)$ บน shell; in-in ใช้ vertex ที่ regularise แล้ว (M8 tuned)

| รูป | $\kappa=k/k_B$ | $t_e$ | $f_{\rm NL}^{\rm in-in}$ | boundary (field redefinition) | $f_{\rm NL}$ รวม | $\hat P_\zeta$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| equilateral | 1 | 10 | -539.882 | +4.364 | -535.518 | 1.12e-03 |
| equilateral | 1 | 20 | +810.034 | -0.9496 | +809.085 | 1.05e-03 |
| equilateral | 1 | 40 | -1045.86 | -0.8984 | -1046.75 | 2.62e-04 |
| squeezed | 1 | 10 | +53.2127 | +0.7021 | +53.9148 | 1.12e-03 |
| squeezed | 1 | 20 | +73.005 | +0.1012 | +73.1062 | 1.05e-03 |
| squeezed | 1 | 40 | +55.8316 | +0.09634 | +55.9279 | 2.62e-04 |
| folded | 1 | 10 | -517.438 | -3.035 | -520.473 | 1.12e-03 |
| folded | 1 | 20 | -760.816 | -1.438 | -762.254 | 1.05e-03 |
| folded | 1 | 40 | -908.428 | -3.497 | -911.925 | 2.62e-04 |
| equilateral | 0.003 | 10 | +36.7747 | -0.02186 | +36.7528 | 5.17e-07 |
| equilateral | 0.003 | 20 | +34.5161 | -0.003807 | +34.5122 | 5.50e-07 |
| equilateral | 0.003 | 40 | +33.0465 | -0.0006657 | +33.0458 | 5.73e-07 |
| squeezed | 0.003 | 10 | +36.6897 | -0.02187 | +36.6679 | 5.17e-07 |
| squeezed | 0.003 | 20 | +34.4269 | -0.003813 | +34.4231 | 5.50e-07 |
| squeezed | 0.003 | 40 | +32.9521 | -0.0006686 | +32.9514 | 5.73e-07 |
| folded | 0.003 | 10 | +36.9074 | -0.02184 | +36.8855 | 5.17e-07 |
| folded | 0.003 | 20 | +34.6379 | -0.003799 | +34.6341 | 5.50e-07 |
| folded | 0.003 | 40 | +33.1606 | -0.0006612 | +33.1599 | 5.73e-07 |

| รูป | κ | ค่าเฉลี่ย $t_e$=10/20/40 | rel. spread | สถานะ |
|:---:|:---:|:---:|:---:|:---:|
| equilateral | 1 | -257.73 | 1.8e+00 | แกว่งตาม $t_e$ (sub-horizon, ไม่ใช่ปริมาณอนุรักษ์) |
| squeezed | 1 | +60.983 | 2.6e-01 | แกว่งตาม $t_e$ (sub-horizon, ไม่ใช่ปริมาณอนุรักษ์) |
| folded | 1 | -731.55 | 4.3e-01 | แกว่งตาม $t_e$ (sub-horizon, ไม่ใช่ปริมาณอนุรักษ์) |
| equilateral | 0.003 | +34.77 | 1.0e-01 | super-horizon: ลู่เข้าแบบ $t_e^{-1/2}$ (decaying mode) — ดู $f_{\rm NL}^\infty$ |
| squeezed | 0.003 | +34.681 | 1.0e-01 | super-horizon: ลู่เข้าแบบ $t_e^{-1/2}$ (decaying mode) — ดู $f_{\rm NL}^\infty$ |
| folded | 0.003 | +34.893 | 1.0e-01 | super-horizon: ลู่เข้าแบบ $t_e^{-1/2}$ (decaying mode) — ดู $f_{\rm NL}^\infty$ |

super-horizon ($\kappa=0.003$, equilateral) ที่ $t_e$ = 10, 20, 40, 80, 160: fit $f_\infty+ct_e^{-1/2}+dt_e^{-1}$ ให้ $f_{\rm NL}^\infty$ = +29.918 (max dev 2.3e-03); Richardson คู่สุดท้าย +29.826 — การพึ่ง $t_e$ ที่เหลือมาจาก decaying mode $\propto t^{-1/2}$ ของ $\tilde\zeta$ ในช่วง $a\propto t^{1/2}$ (ไม่ใช่ gauge artefact: boundary term ลดลงตาม $t_e$, ตาราง FN); DOP853 vs Radau 6.9e-13, กริด 2× 2.4e-11

| $E_B$ [GeV] | $\max|f_{\rm NL}|\sqrt{P_\zeta}$ | ≪ 1 ? |
|:---:|:---:|:---:|
| 1e+14 | 6.83e-08 | PASS |
| 1e+15 | 6.83e-06 | PASS |
| 1.44e+15 | 1.41e-05 | PASS |

### 3.2 Bardeen potentials, Weyl tensor และของไหลทดสอบ
SymPy: $\Phi=A+\dot B$, $\Psi=C-HB$ (gauge transformation แม่นตรง); unitary gauge $A=\delta N$, $B=\psi$, $C=-\zeta$ ⇒ ส่วนเอกฐาน $\Phi_s=+\dot{\tilde\zeta}/\tilde\Theta$, $\Psi_s=-\beta_1\dot{\tilde\zeta}/\tilde\Theta$ และ $\beta_1(t_\gamma)=1$ แม่นตรง ⇒ $\Phi_s+\Psi_s=0$ (SymPy: สัมประสิทธิ์ = 0, $Z_c=-2t$ ปกติ) — เอกฐานเป็นโหมด conformal $(1+2\delta N_s)(-dt^2+a^2d\mathbf x^2)$

| ปริมาณที่ $t_\gamma$ | ลำดับ pole ($+$: 1e-6→1e-9, 1e-9→1e-12) | ลำดับ pole ($-$) | residue × δ |
|:---:|:---:|:---:|:---:|
| $\delta N=\dot{\tilde\zeta}/\tilde\Theta$ | 1.000000, 1.000000 | 1.000000, 1.000000 | — |
| $\Phi=\delta N+\dot\psi$ | 1.000000, 1.000000 | 1.000000, 1.000000 | -8.579344e+00 |
| $\Psi=-\zeta-H\psi$ | 1.000000, 1.000000 | 1.000000, 1.000000 | +8.579344e+00 |
| $\Phi+\Psi$ (Weyl $E_{ij}\propto\partial_i\partial_j(\Phi+\Psi)$) | 0.000000, 0.000000 | -0.000000, -0.000000 | — |

| ของไหลทดสอบ $P(\hat Y)=\hat Y^m$ | $w$ | coupling | ลำดับ pole ของ Δ | Δ·δ ที่ δ=1e-6 | Δ(δ=1e-6) | คำตัดสิน |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| m = 2 | 0.3333 | minimal ($C=1$) | +1.0000 | -3.4317e+01 | -3.4317e+07 | **DIVERGENT (simple pole)** |
| m = 2 | 0.3333 | $C=e^{-1(X+1)}$ | +0.0000 | +4.5061e-05 | +4.5061e+01 | **REGULAR** |
| m = 8 | 0.0667 | minimal ($C=1$) | +1.0000 | -2.7454e+01 | -2.7454e+07 | **DIVERGENT (simple pole)** |
| m = 8 | 0.0667 | $C=e^{-1(X+1)}$ | -0.0000 | -9.6344e-06 | -9.6344e+00 | **REGULAR** |

**คำตัดสิน Part 2:** $f_{\rm NL}$ สัมบูรณ์จำกัดและ perturbative ทุก $E_B\le E_B^{\max}$(M8); Weyl tensor ปกติ; **matter แบบ minimal coupling ไม่รอด** $\delta X\to\infty$ (simple pole ของ Δ ไม่ขึ้นกับ $w$) — ต้องใช้ matter metric $\hat g=e^{-(X+1)}g$ (localised ด้วย $c_X(\phi)$ เพื่อไม่ชน PPN/WEP)

---

## 4. Part 3 — Bounded cyclic ekpyrotic cosmology

**แบบจำลอง:** (a) **bounce module** (DHOST Ia, $\lvert t\rvert\le30t_B$): $H=ts/(2(t^2+1-\chi))$, $s$: $1/4$ (ekpyrotic, $w$ = 4.3333, $c$ = 4) → $2/3$ (kination), GR แม่นตรงนอก $\lvert t\rvert\le$ 30 $t_B$, $\Delta\ln a$ ข้าม module = 0.4188; (b) **ภาคนอก** GR + สนาม canonical $\Phi$, $V=V_+[1-e^{4(\Phi-\Phi_c)}]$ ต่อ cell ($V_+=\rho_\Lambda$ = 2.5e-47 GeV⁴ plateau, cliff ชัน $c$ = 4 ถูกตัดโดย module ที่จุด ekpyrotic entry) ⇒ **มีขอบเขตบน** ทุกที่; (c) modulus $\sigma$ ($w=0$) สร้างที่ bounce ด้วย $f_\sigma$ = 1e-02, สลายด้วย $\Gamma$ ที่ calibrate ให้ $T_{\rm rh}\le\Lambda_{\rm sc}$(M8) → รังสี SM ($g_*$ = 106.75) + DM; ช่วง DE plateau 10 e-fold; พลังงานรวมอนุรักษ์ (identity ≤ 3.6e-15); สามช่วงการอินทิเกรต: ขยาย (N, Friedmann บังคับแม่นตรง), turnaround (เวลาจักรวาล), หด ($u=\ln(-H)$)

| วัฏจักร | $N_{\max}-N_{\rm exit}$ | $\Delta N_{\rm cyc}$ | $N_{\rm ek}$ (ln a หด) | ln(aH) โต (ekpyrosis) | $T_{\rm rh}$ [GeV] | $N_{\rm DE}$ onset | constraint II / III | $\Omega_{\rm fluids}$ (entry) | ln S (comoving) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.0e-13 / 2.7e-12 | 1e-98 | -31.468 |
| 1 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.0e-13 / 4.6e-12 | 1e-98 | 142.284 |
| 2 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.0e-13 / 6.0e-12 | 5e-99 | 316.037 |
| 3 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.0e-13 / 4.6e-12 | 5e-99 | 489.790 |
| 4 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.0e-13 / 3.1e-12 | 1e-98 | 663.543 |
| 17 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.1e-13 / 5.8e-12 | 1e-98 | 2922.330 |
| 18 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.0e-13 / 2.6e-12 | 1e-98 | 3096.082 |
| 19 | 72.014914 | 57.9176048774 | 14.516119 | 100.5419 | 4.991748e+12 | 61.0205 | 6.0e-13 / 3.9e-12 | 6e-99 | 3269.835 |

| วัฏจักร | $N_{\max}-N_{\rm exit}$ | $\Delta N_{\rm cyc}$ | $N_{\rm ek}$ (ln a หด) | ln(aH) โต (ekpyrosis) | $T_{\rm rh}$ [GeV] | $N_{\rm DE}$ onset | constraint II / III | $\Omega_{\rm fluids}$ (entry) | ln S (comoving) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0 | 70.113650 | 56.5919872655 | 13.940472 | 96.5124 | 1.500000e+11 | 59.1192 | 6.0e-13 / 3.1e-12 | 2e-95 | -37.239 |
| 1 | 70.113650 | 56.5919872655 | 13.940473 | 96.5124 | 1.500000e+11 | 59.1192 | 6.0e-13 / 5.0e-12 | 1e-95 | 132.537 |
| 2 | 70.113650 | 56.5919872655 | 13.940473 | 96.5124 | 1.500000e+11 | 59.1192 | 6.0e-13 / 5.2e-12 | 2e-95 | 302.313 |
| 3 | 70.113650 | 56.5919872655 | 13.940473 | 96.5124 | 1.500000e+11 | 59.1192 | 6.0e-13 / 4.5e-12 | 2e-94 | 472.089 |
| 4 | 70.113650 | 56.5919872655 | 13.940473 | 96.5124 | 1.500000e+11 | 59.1192 | 6.0e-13 / 4.5e-12 | 2e-95 | 641.865 |
| 17 | 70.113650 | 56.5919872655 | 13.940473 | 96.5124 | 1.500000e+11 | 59.1192 | 5.9e-13 / 4.4e-12 | 1e-95 | 2848.952 |
| 18 | 70.113650 | 56.5919872655 | 13.940473 | 96.5124 | 1.500000e+11 | 59.1192 | 6.0e-13 / 4.3e-12 | 8e-96 | 3018.728 |
| 19 | 70.113650 | 56.5919872655 | 13.940473 | 96.5124 | 1.500000e+11 | 59.1192 | 6.0e-13 / 5.2e-12 | 2e-95 | 3188.504 |

| $E_B$ [GeV] | วัฏจักร | $\langle\Delta N_{\rm cyc}\rangle$ | spread | DOP853 vs Radau | rtol 1e-12 vs 1e-13 | $T_{\rm rh}$ [GeV] | คาบ [Gyr] | constraint max | energy identity | ln(Ω_σ) ต่อ contraction | ln(aH) โต |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 20 | 56.5919872655 | 8.0e-13 | 1.8e-11 | 1.6e-11 | 1.5000e+11 | 207.6 | 6.7e-12 | 3.2e-15 | -138.08 | 96.51 |
| 1e+15 | 20 | 57.9176048774 | 1.4e-12 | 3.6e-11 | 3.3e-11 | 4.9917e+12 | 207.6 | 7.5e-12 | 3.6e-15 | -143.84 | 100.54 |

**คำตัดสิน Part 3:** วัฏจักรเป็น limit cycle (spread ของ $\Delta N_{\rm cyc}$ ≤ 1.4e-12); ekpyrosis ได้ 14.516 e-fold ใน $a$ แต่ ln(aH) โต 100.54 (พอสำหรับ $n_s$ และ flatness: $\Omega_K$ ถูกกด $e^{-2\Delta N}$ ต่อวัฏจักร); shear (OH-8) ถูกกด exp(-143.8) ต่อการหด; ไม่มี Planck trapping เพราะ (i) $E_B\ll M_{\rm Pl}$ ถูกกำหนดโดย module และ (ii) $V$ มีขอบเขตบน $V_+$ สนามจึงกลับสู่ plateau ของ cell ถัดไปเสมอ (คาบใน $\Phi$ = 66.077949 $M_{\rm Pl}$ ต่อวัฏจักร, ความแปรปรวนระหว่างวัฏจักร 1.1e-13)

---

## 5. Part 4 — GW และ entropy ข้ามวัฏจักร: Regime A vs Regime B, BGV

### 5.1 สเปกตรัม Bogoliubov ของ tensor ข้าม module ($c_T=1$, $G_T=M^2$)
| $k/(a_BH_B)$ | $n_k=|\beta_k|^2$ | Wronskian | $k^4n_k$ |
|:---:|:---:|:---:|:---:|
| 1.00e-03 | 1.3611e+01 | 8.3e-12 | 1.36e-11 |
| 2.74e-03 | 6.9536e+00 | 5.2e-11 | 3.91e-10 |
| 7.50e-03 | 3.7024e+00 | 1.1e-12 | 1.17e-08 |
| 2.05e-02 | 2.1240e+00 | 5.6e-12 | 3.77e-07 |
| 5.62e-02 | 1.3568e+00 | 5.8e-11 | 1.35e-05 |
| 1.54e-01 | 9.2151e-01 | 7.8e-12 | 5.16e-04 |
| 4.21e-01 | 4.0532e-01 | 8.5e-12 | 1.27e-02 |
| 1.15e+00 | 7.7204e-03 | 2.1e-11 | 1.36e-02 |
| 3.16e+00 | 8.9076e-07 | 1.5e-11 | 8.84e-05 |
| 8.64e+00 | 3.0667e-12 | 1.2e-11 | 1.71e-08 |

| $E_B$ [GeV] | $I_3=\int k^3n_kdk$ | $\Omega_{\rm GW}$ ที่ module exit | $D_{\rm rh}$ (exit → radiation) | $\rho_{\rm GW}/\rho_r$ | $\Omega_{\rm GW}h^2$ วันนี้ | $\Delta N_{\rm eff}$ | $f_{\rm peak}$ [Hz] | $n_{\rm peak}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 3.0060e-02 | 3.33e-19 | 5.140 | 1.71e-18 | 2.76e-23 | 4.93e-18 | 4.92e+06 | 0.1023 |
| 1e+15 | 3.0060e-02 | 3.33e-15 | 23.409 | 7.79e-14 | 1.26e-18 | 2.25e-13 | 7.19e+07 | 0.1023 |

### 5.2 Regime A ($\Delta N_{\rm cyc}=0$)
เมื่อวัฏจักรสมมาตรเวลา การเจือจางช่วง $w\approx0$ ($D_{\rm rh}$) ถูกหักล้างพอดีโดย blueshift ขาหด ⇒ โหมด comoving เดิมเจอ bounce ทุกรอบ: $n^{(m)}=\tfrac12[(1+2n_1)^m-1]$ (random phase; ตัวคูณต่อรอบสูงสุด ที่ปลาย IR ของกริด ×28.222) และ entropy สะสม (Tolman) $\rho_{r,\rm old}/\rho_{\rm exit}=(m-1)R_{\rm ref}$ ($R_{\rm ref}$ = 0.1946 / 0.0427)

| m | $E_B$=1e+14: $I_3^{(m)}/I_3^{(1)}$ | $\max_xn^{(m)}$ (IR end) | $\rho_{r,\rm old}/\rho_{\rm exit}$ | $E_B$=1e+15: $I_3^{(m)}/I_3^{(1)}$ | $\max_xn^{(m)}$ (IR end) | $\rho_{r,\rm old}/\rho_{\rm exit}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1 | 1.00e+00 | 1.36e+01 | 0.000 | 1.00e+00 | 1.36e+01 | 0.000 |
| 2 | 2.35e+00 | 3.98e+02 | 0.195 | 2.35e+00 | 3.98e+02 | 0.043 |
| 3 | 4.34e+00 | 1.12e+04 | 0.389 | 4.34e+00 | 1.12e+04 | 0.085 |
| 5 | 1.35e+01 | 8.95e+06 | 0.778 | 1.35e+01 | 8.95e+06 | 0.171 |
| 7 | 5.14e+01 | 7.13e+09 | 1.167 ⚠ | 5.14e+01 | 7.13e+09 | 0.256 |
| 10 | 2.97e+03 | 1.60e+14 | 1.751 ⚠ | 2.97e+03 | 1.60e+14 | 0.384 |
| 20 | 2.24e+17 | 5.14e+28 | 3.697 ⚠ | 2.24e+17 | 5.14e+28 | 0.812 |
| 25 | 3.31e+24 | 9.20e+35 | 4.669 ⚠ | 3.31e+24 | 9.20e+35 | 1.025 ⚠ |
| 30 | 5.32e+31 | 1.65e+43 | 5.642 ⚠ | 5.32e+31 | 1.65e+43 | 1.239 ⚠ |
| 50 | 4.80e+60 | 1.69e+72 | 9.533 ⚠ | 4.80e+60 | 1.69e+72 | 2.093 ⚠ |

### 5.3 Regime B ($\Delta N_{\rm cyc}>0$)
quanta ที่สร้างที่ $x$ ไปถึง bounce ถัดไปที่ $xe^{-\Delta N}$: steady state ของ recursion แบบ stimulated $n^\infty(x)=\sum_jn_1(xe^{j\Delta N})\prod_{i<j}(1+2n_1(xe^{i\Delta N}))$; Tolman (แบบมองร้าย: ขาหดเป็นรังสี) $\rho_{r,\rm old}/\rho_{\rm exit}=R_{\rm ref}/(e^{4\Delta N}-1)$

| $\Delta N_{\rm cyc}$ | $E_B$=1e+14: $\Omega^\infty/\Omega_1$ | $\Omega^\infty_{\rm GW}h^2$ | $\rho_{r,\rm old}/\rho_{\rm exit}$ | $E_B$=1e+15: $\Omega^\infty/\Omega_1$ | $\Omega^\infty_{\rm GW}h^2$ | $\rho_{r,\rm old}/\rho_{\rm exit}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0.001 | — | — | 4.85e+01 | — | — | 1.07e+01 |
| 0.01 | ∞ | ∞ | 4.77e+00 | ∞ | ∞ | 1.05e+00 |
| 0.03 | 9.96e+149 | 2.75e+127 | 1.53e+00 | 9.96e+149 | 1.25e+132 | 3.35e-01 |
| 0.1 | 1.65e+37 | 4.55e+14 | 3.96e-01 | 1.65e+37 | 2.07e+19 | 8.69e-02 |
| 0.3 | 182918.474446111213 | 5.05e-18 | 8.39e-02 | 182918.474446111213 | 2.30e-13 | 1.84e-02 |
| 1 | 1.044840788215 | 2.88e-23 | 3.63e-03 | 1.044840788215 | 1.31e-18 | 7.97e-04 |
| 3 | 1.000027101177 | 2.76e-23 | 1.20e-06 | 1.000027101177 | 1.26e-18 | 2.62e-07 |
| 56.59 | 1.000000000000 | 2.76e-23 | 9.52e-100 | 1.000000000000 | 1.26e-18 | 1.04e-102 |

| $E_B$ [GeV] | $T_{\rm rh}$ [GeV] | $R_{\rm ref}=\rho_r a^4/(\rho a^4)_{\rm exit}$ | $\Delta N_{\min}^{\rm GW}$ ($\Omega^\infty\le0.1\times$BBN) | $\Delta N_{\min}^{\rm Tolman}$ (≤1%) | $\Delta N_{\min}$ | $\Delta N_{\rm cyc}$ จริง | $T_{\rm rh}/T_c^{\rm EW}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 1e+09 | 144.8744 | 1.63e-01 | 2.3953 | 2.3953 | 58.2622 | 6.27e+06 |
| 1e+14 | 1e+10 | 6.7282 | 1.71e-01 | 1.6282 | 1.6282 | 57.4947 | 6.27e+07 |
| 1e+14 | 1e+11 | 0.3244 | 1.80e-01 | 0.8774 | 0.8774 | 56.7271 | 6.27e+08 |
| 1e+14 | 1.98e+11 | 0.1377 | 1.82e-01 | 0.6732 | 0.6732 | 56.4993 | 1.24e+09 |
| 1e+15 | 1e+09 | 3121.2056 | 1.80e-01 | 3.1628 | 3.1628 | 60.7567 | 6.27e+06 |
| 1e+15 | 1e+10 | 144.8744 | 1.89e-01 | 2.3953 | 2.3953 | 59.9891 | 6.27e+07 |
| 1e+15 | 1e+11 | 6.7282 | 2.00e-01 | 1.6282 | 1.6282 | 59.2216 | 6.27e+08 |
| 1e+15 | 5.97e+12 | 0.0340 | 2.21e-01 | 0.3707 | 0.3707 | 57.8584 | 3.73e+10 |

### 5.4 BGV trade-off
| $E_B$ [GeV] | $H_{\rm avg}=\Delta N/\Delta t$ [Planck] | คาบ $\Delta t_{\rm cyc}$ [Gyr] | $\Delta\lambda_{\rm cyc}$ [Planck] | $\lambda_{\rm past}$ ($\Delta N$ จริง) [s] | $\lambda_{\rm past}$ ($\Delta N_{\min}$) [s] | proper time อดีต | geodesically complete? |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 2.33e-60 | 207.6 | 7.12e+90 | 1.92e+48 | 3.63e+48 | ∞ | **ไม่** (BGV) |
| 1e+15 | 2.39e-60 | 207.6 | 4.76e+91 | 1.29e+49 | 3.79e+49 | ∞ | **ไม่** (BGV) |

relic tensor จากวัฏจักรก่อนที่สเกล CMB วันนี้:

| $E_B$ [GeV] | ln $x_{\rm CMB}$ (bounce ปัจจุบัน) | ln x ที่ bounce ก่อน | $n_1$ ที่นั่น | r (ไม่มี decay) | e-fold sub-horizon decay | r relic |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | -58.273 | -1.681 | 0.8430 | 2.5e-09 | 63.82 | 9.1e-65 |
| 1e+15 | -60.954 | -3.037 | 1.4448 | 4.2e-05 | 65.53 | 5.1e-62 |

**คำตัดสิน Part 4 (OH-7):** การเจือจางด้วย $w\approx0$ อย่างเดียว (Regime A) **แพ้** blueshift + stimulated amplification + Tolman ⇒ **FALSIFIED**; ต้องมี $\Delta N_{\rm cyc}\ge\Delta N_{\min}$ (0.755 / 0.416 สำหรับ $T_{\rm rh}$ สูงสุด, ใหญ่ขึ้นเมื่อ $T_{\rm rh}$ ต่ำ — ตาราง DN) ซึ่งเท่ากับ $H_{\rm avg}>0$ ⇒ BGV: past-incomplete ($\lambda_{\rm past}$ จำกัดแม้ที่ $\Delta N_{\min}$) แม้ proper time ในอดีตไม่จำกัด; แบบจำลองจริงให้ $\Delta N_{\rm cyc}$ = 57.917605 ≫ $\Delta N_{\min}$ (ekpyrosis บังคับ: ขาขยาย $\approx\tfrac12\ln(H_B/H_\Lambda)$ แต่ขาหดได้เพียง $\tfrac18\ln(H_B/H_\Lambda)$)

---

## 6. Part 5 — Grand Observational Scorecard และ convergence

| หมวด | ปริมาณ | ทำนาย | ข้อมูล 2026 | z | สถานะ | หมายเหตุ |
|:---|:---|:---:|:---:|:---:|:---:|:---|
| GW170817 | c_T - 1 (bounce module and cycles) | 0 | (-3e-15, +7e-16) | — | **PASS** | DHOST Ia with A1 = A2 = 0 at all orders in X |
| Cassini/LLR/MICROSCOPE | late-time DHOST deviations | 0 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | **PASS** | module functions vanish exponentially outside |t| < 24 t_B (exact GR + canonical field); any matter X-coupling must be localised (c_X(phi)) |
| strong coupling | quartic t_gamma poles removable (P_XXXX, f_XXXX, total derivatives) | 2.03e-07 | residual < 1e-30 required | — | **FALSIFIED** | joint fit on Q1-Q3 (cubic-consistent basis): non-removable => Lambda^(4) -> 0 at t_gamma |
| matter coupling | test fluid m=2,c_X=0: comoving Delta at t_gamma | 1 | finite (order 0) | — | **FALSIFIED** | DIVERGENT (simple pole) |
| matter coupling | test fluid m=2,c_X=-1: comoving Delta at t_gamma | 4.25e-07 | finite (order 0) | — | **PASS** | REGULAR |
| matter coupling | test fluid m=8,c_X=0: comoving Delta at t_gamma | 1 | finite (order 0) | — | **FALSIFIED** | DIVERGENT (simple pole) |
| matter coupling | test fluid m=8,c_X=-1: comoving Delta at t_gamma | -2.45e-06 | finite (order 0) | — | **PASS** | REGULAR |
| matter coupling | Weyl tensor ~ Phi + Psi at t_gamma (local pole order) | 3.67e-11 | 0 (regular) | — | **PASS** | singular parts of Phi and Psi are equal and opposite (conformal) |
| CMB | n_s vs P-ACT-LB (entropic, M8 kappa) | 0.9743 | 0.9743+-0.0034 | -0.00 | **PASS** | cycles supply ln(aH) growth 100.5 >= ~60 required |
| CMB | n_s vs Planck 2018 | 0.9743 | 0.9649+-0.0042 | +2.24 | **TENSION** |  |
| CMB | alpha_s vs P-ACT-LB | 0 | 0.0062+-0.0052 | -1.19 | **PASS** |  |
| CMB | alpha_s vs Planck | 0 | -0.0045+-0.0067 | +0.67 | **PASS** |  |
| CMB | f_NL^local (entropic conversion, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | **PASS** |  |
| future | f_NL^local vs SPHEREx sigma ~ 0.5 (forecast) | -1.25 | 0 +- 0.5 | -2.50 | **TARGET** | distinguishable from 0 at |z| = 2.5 |
| CMB | f_NL^equil | 0 | -26+-47 | +0.55 | **PASS** | bounce part ~ kappa^n suppressed on CMB scales; at kappa = 0.003: +34.8 |
| CMB | r_0.05 (current + relic tensors) | 5.14e-62 | < 0.036 (BK18) | — | **PASS** | blue ekpyrotic tensors; relic of previous cycle ~0 |
| future | r vs SO/LiteBIRD sigma(r) ~ 1e-3 | 5.14e-62 | detection threshold ~3e-3 | — | **TARGET** | null prediction (r << 1e-3) |
| Omega_K | ln(Omega_K suppression) per cycle (E_B=1e+14) | -113.2 | |Omega_K| < 2e-3 | — | **PASS** | ln factor e^(-2 dN) per cycle; ekpyrotic ln(aH) growth 96.5 |
| KZ/EW | T_rh/T_c(EW) (E_B=1e+14) | 9.40e+08 | >> 4 | — | **PASS** | EW symmetry restored every cycle (non-identical microscopic cycles) |
| PTA/U(1) | T_rh vs v_PTA,max = 6.89e13 GeV (E_B=1e+14) | 0.002177 | < 1: no restoration of U(1) with v > T_rh | — | **PASS** | strings only from v < T_rh: G mu ~ (v/M_Pl)^2 < 1e-11 |
| Omega_K | ln(Omega_K suppression) per cycle (E_B=1e+15) | -115.8 | |Omega_K| < 2e-3 | — | **PASS** | ln factor e^(-2 dN) per cycle; ekpyrotic ln(aH) growth 100.5 |
| KZ/EW | T_rh/T_c(EW) (E_B=1e+15) | 3.13e+10 | >> 4 | — | **PASS** | EW symmetry restored every cycle (non-identical microscopic cycles) |
| PTA/U(1) | T_rh vs v_PTA,max = 6.89e13 GeV (E_B=1e+15) | 0.07245 | < 1: no restoration of U(1) with v > T_rh | — | **PASS** | strings only from v < T_rh: G mu ~ (v/M_Pl)^2 < 1e-11 |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B=1e+14) | 2.76e-23 | <= 1.232e-6 | — | **PASS** | z(Planck) = +0.32, z(P-ACT) = +1.42; f_peak = 4.92e+06 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = 1 (E_B=1e+14) | 2.76e-23 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime B Omega_GW h^2 after m = 10 (E_B=1e+14) | 2.76e-23 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime B Omega_GW h^2 after m = 1000 (E_B=1e+14) | 2.76e-23 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B=1e+14) | 2.76e-23 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = 1 (E_B=1e+14) | 2.76e-23 | <= 1.232e-6 | — | **PASS** | stimulated amplification + Tolman entropy |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = 10 (E_B=1e+14) | 8.21e-21 | <= 1.232e-6 | — | **FALSIFIED** | stimulated amplification + Tolman entropy; bounce destroyed by old radiation at m = 7 |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = 1000 (E_B=1e+14) | nan | <= 1.232e-6 | — | **FALSIFIED** | stimulated amplification + Tolman entropy; bounce destroyed by old radiation at m = 7 |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = inf (E_B=1e+14) | inf | <= 1.232e-6 | — | **FALSIFIED** | stimulated amplification + Tolman entropy; bounce destroyed by old radiation at m = 7 |
| future | f_peak (E_B=1e+14, T_rh) | 4.92e+06 | LISA/ET/CE bands 1e-4 .. 1e3 Hz | — | **TARGET** | ultra-high-frequency: out of planned bands |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B=1e+15) | 1.26e-18 | <= 1.232e-6 | — | **PASS** | z(Planck) = +0.32, z(P-ACT) = +1.42; f_peak = 7.19e+07 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = 1 (E_B=1e+15) | 1.26e-18 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime B Omega_GW h^2 after m = 10 (E_B=1e+15) | 1.26e-18 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime B Omega_GW h^2 after m = 1000 (E_B=1e+15) | 1.26e-18 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B=1e+15) | 1.26e-18 | <= 1.232e-6 | — | **PASS** |  |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = 1 (E_B=1e+15) | 1.26e-18 | <= 1.232e-6 | — | **PASS** | stimulated amplification + Tolman entropy |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = 10 (E_B=1e+15) | 3.74e-16 | <= 1.232e-6 | — | **PASS** | stimulated amplification + Tolman entropy |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = 1000 (E_B=1e+15) | nan | <= 1.232e-6 | — | **FALSIFIED** | stimulated amplification + Tolman entropy; bounce destroyed by old radiation at m = 25 |
| BBN/N_eff | Regime A (dN = 0) Omega_GW h^2 after m = inf (E_B=1e+15) | inf | <= 1.232e-6 | — | **FALSIFIED** | stimulated amplification + Tolman entropy; bounce destroyed by old radiation at m = 25 |
| future | f_peak (E_B=1e+15, T_rh) | 7.19e+07 | LISA/ET/CE bands 1e-4 .. 1e3 Hz | — | **TARGET** | ultra-high-frequency: out of planned bands |

สรุป: PASS 30, TENSION 1, FALSIFIED 8 จาก 43 แถว

| การตรวจ | ค่า A | ค่า B | rel. / residual | หมายเหตุ |
|:---|:---:|:---:|:---:|:---|
| S4: covariant 50-digit FD (Richardson h, h/2) vs formula (Q1) | -8195.018519016336943698014 | -8195.01851901633693222118 | 1.4e-18 | h = 1e-07, 192 nodes; single-h rel. diff 1.6e-08 |
| out-of-sample Q4 (Y: p4) | 3.559243e-04 | — | 3.6e-04 | Taylor data fixed from Q1-Q3 |
| out-of-sample Q4 (Y: p4+f4) | 4.799903e-04 | — | 4.8e-04 | Taylor data fixed from Q1-Q3 |
| out-of-sample Q4 (Y: p4+f4+q4(*)) | 4.651535e-05 | — | 4.7e-05 | Taylor data fixed from Q1-Q3 |
| out-of-sample Q4 (X: p4) | 3.289563e-07 | — | 3.3e-07 | Taylor data fixed from Q1-Q3 |
| out-of-sample Q4 (X: p4+f4) | 9.678012e-07 | — | 9.7e-07 | Taylor data fixed from Q1-Q3 |
| out-of-sample Q4 (X: p4+f4+q4(*)) | 1.669805e-06 | — | 1.7e-06 | Taylor data fixed from Q1-Q3 |
| cubic IBP residuals on the 24 pair triangles | 5.968503e-45 | — | 6.0e-45 | pre-condition of the cubic-consistent basis |
| f_NL (equil, kappa=0.003, t_e=20): DOP853 vs Radau | 3.451225e+01 | 3.451225e+01 | 6.9e-13 |  |
| f_NL: 1x vs 2x resolution | 3.451225e+01 | 3.451225e+01 | 2.4e-11 |  |
| f_NL t_e dependence (equil, kappa = 0.003, t_e = 10/20/40) | 3.477030e+01 | — | 1.0e-01 | decaying mode ~ t_e^-1/2 (see next row) |
| f_NL^inf: fit f_inf + c t^-1/2 + d t^-1 (t_e = 10..160) vs last Richardson pair | 2.991803e+01 | 2.982617e+01 | 3.1e-03 | fit max deviation 2.3e-03 |
| S4 FD (single h = 1e-05, no Richardson) vs formula, 48 time nodes | -7245.203801866796328056119 | -8247.208211980065087955727 | 1.2e-01 | time-quadrature study: 192 and 384 nodes identical => remainder is the O(h^2) FD truncation |
| S4 FD (single h = 1e-05, no Richardson) vs formula, 192 time nodes | -8193.72051573979563647547 | -8195.01851901633693222118 | 1.6e-04 | time-quadrature study: 192 and 384 nodes identical => remainder is the O(h^2) FD truncation |
| S4 FD (single h = 1e-05, no Richardson) vs formula, 384 time nodes | -8193.720515739795636475534 | -8195.018519016336932221177 | 1.6e-04 | time-quadrature study: 192 and 384 nodes identical => remainder is the O(h^2) FD truncation |
| cubic probe (redefinition) vs M8 unreduced vertex | 1.839835e-24 | — | 1.8e-24 | fixes the normalisation of delta_b |
| quartic residual (basis X, P_XXXX): window sigma_b = 0.3 vs w = 1 | 2.506119e-07 | 2.506119e-07 | 2.2e-16 | obstruction independent of the redefinition window |
| cycles E_B=1e+14: dN_cyc DOP853 vs Radau | 5.659199e+01 | 5.659199e+01 | 1.8e-11 |  |
| cycles E_B=1e+14: T_rh DOP853 vs Radau | 1.500000e+11 | 1.500000e+11 | 2.1e-12 |  |
| cycles E_B=1e+14: dN_cyc rtol 1e-12 vs 1e-13 | 5.659199e+01 | 5.659199e+01 | 1.6e-11 |  |
| cycles E_B=1e+14: Hamiltonian constraint max | 6.714407e-12 | — | 6.7e-12 | < 1e-11 required |
| cycles E_B=1e+14: energy-conservation identity | 3.197442e-15 | — | 3.2e-15 |  |
| cycles E_B=1e+15: dN_cyc DOP853 vs Radau | 5.791760e+01 | 5.791760e+01 | 3.6e-11 |  |
| cycles E_B=1e+15: T_rh DOP853 vs Radau | 4.991748e+12 | 4.991748e+12 | 4.9e-12 |  |
| cycles E_B=1e+15: dN_cyc rtol 1e-12 vs 1e-13 | 5.791760e+01 | 5.791760e+01 | 3.3e-11 |  |
| cycles E_B=1e+15: Hamiltonian constraint max | 7.539080e-12 | — | 7.5e-12 | < 1e-11 required |
| cycles E_B=1e+15: energy-conservation identity | 3.552714e-15 | — | 3.6e-15 |  |
| tensor n_k (k = 0.01): DOP853 vs Radau / rtol 1e-13 | 3.128445e+00 | 3.128445e+00 | 4.4e-10 |  |
| tensor n_k (k = 0.3): DOP853 vs Radau / rtol 1e-13 | 6.129177e-01 | 6.129177e-01 | 1.1e-11 |  |
| tensor n_k (k = 1): DOP853 vs Radau / rtol 1e-13 | 1.466063e-02 | 1.466063e-02 | 5.2e-11 |  |
| tensor n_k (k = 3): DOP853 vs Radau / rtol 1e-13 | 1.216878e-06 | 1.216878e-06 | 8.2e-09 |  |
| I3 = int k^3 n dk: 60 vs 120 k-points | 3.006035e-02 | 3.005858e-02 | 5.9e-05 |  |

---

## 7. ข้อสรุปเชิงกลยุทธ์: พร้อม Technical Working Paper หรือไม่

1. **OH-10 (bounce):** DHOST Ia ที่มี γ-crossing **ไม่พร้อม** — M8 ซ่อม cubic ได้แม่นตรง แต่ M9 แสดงว่า quartic มี obstruction เชิงโครงสร้าง (ไม่ใช่ fine-tuning ที่ยาก แต่ **ไม่มีคำตอบ** ใน Taylor data ของ $P,Q,f$ ที่อันดับนี้) — tower ของเงื่อนไขไม่ปิด (fine-tuning wall ที่ $n=4$)
2. **ทางเลือกที่ต้องทดสอบใน Mission ถัดไป (ห้ามประกาศรอดก่อนพิสูจน์):** (a) retune ร่วม cubic+quartic ด้วย $Q_{XXX},f_{XXX},Q_{XX},f_{XX}$ (nonlinear least squares บน vertex ทั้งสองระดับ); (b) bounce ที่ **ไม่มี** γ-crossing — ต้องละเมิดสมมติฐานของ no-go (เช่น cuscuton/extended cuscuton ที่ $\tilde\Theta$ ไม่ผ่านศูนย์เพราะ scalar ไม่ dynamical, หรือ "strong gravity in the past" ที่ไม่มี GR asymptotics ด้านหนึ่ง); (c) ถือ γ-crossing เป็นสัญญาณว่า EFT ต้อง UV-complete ที่ $t_\gamma$ (ไม่ใช่ทางออกเชิงคำนวณ)
3. **Matter sector:** minimal coupling ใช้ไม่ได้กับ γ-crossing; ต้องใช้ $\hat g=e^{-(X+1)}g$ (localised) — เป็นข้อเสนอที่ต้องตรวจ PPN/fifth force เมื่อมี completion ที่ผ่าน quartic
4. **OH-7 (cyclic):** พร้อมเขียนเป็น working paper **แบบมีเงื่อนไข** ("ถ้ามี bounce module ที่ consistent"): (i) bounded ekpyrotic ตัด Planck trapping, (ii) Regime A falsified เชิงตัวเลข, (iii) Regime B ผ่านข้อมูล 2026 ทั้งหมดที่ทดสอบ และ (iv) BGV trade-off เป็นผลลัพธ์ที่แข็งแรง — ต้องการ initial condition/อดีตที่ไม่ cyclic
5. **ข้อสรุป:** โครงการยังไม่ถึงจุด Technical Working Paper ฉบับรวม เพราะชิ้นส่วน bounce (OH-10) ถูก falsify ที่ quartic; ควรออก working paper เฉพาะ OH-7 (cyclic + BGV) แบบมีเงื่อนไข และเปิด Mission 5 ที่ (a)/(b) ข้างต้น
