# รายงาน Phase 3B — Deep Dive Mission 4: Quartic DHOST Audit ($S^{(4)}[\tilde\zeta]$, $P_{XXXX}$ & Convergence), Complete Boundary-Term $f_{\rm NL}(k_B)$ และ Bounded Cyclic Ekpyrotic Cosmology พร้อมการเจือจาง GW/Entropy ข้ามวัฏจักร (`OH-10` + `OH-7`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M9_OH10_OH7_quartic_dhost_and_bounded_cyclic.py` (ทุกการคำนวณ, ต่อยอดจาก M8 ผ่าน import ไม่พิมพ์สูตรซ้ำ), `results/M9_results.json` + `results/M9_log.txt`, `M9_report_tables.py` สร้าง **ทุกตาราง** ใน `results/M9_tables.md` **และทุกตัวเลขผลลัพธ์ในเนื้อความรายงานนี้** จาก JSON ผ่าน `M9_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ
**ขอบเขต:** ไม่ทำ 3D lattice (`OH-6`) และไม่ทำ unpolarized 3+1D BKL ในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** (i) DHOST Ia ที่ซ่อมระดับ cubic แล้ว (M8: เงื่อนไขแม่นตรงสามข้อบน $P_{XXX}$ ที่ $t_\gamma$) รอดที่ระดับ quartic หรือไม่ — $P_{XXXX}$ ลบ pole ของ $S^{(4)}$ ที่ γ-crossing ได้หรือไม่ และ $E_B^{\max}$ ลดลงเท่าใด; (ii) $f_{\rm NL}(k_B)$ สัมบูรณ์ (รวม boundary term ของ field redefinition) และ matter ที่ couple กับ metric รอด $\delta X\to\infty$ ที่ $t_\gamma$ หรือไม่; (iii) จักรวาลวัฏจักร ekpyrotic แบบมีขอบเขต (bounded potential) แก้ Planck trapping ได้หรือไม่ และ (iv) GW/entropy เจือจางได้ด้วย $\Delta N_{\rm cyc}=0$ (Regime A) หรือบังคับให้ $\Delta N_{\rm cyc}>0$ (Regime B, BGV)

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert`; $S^{(4)}$ อนุมานด้วย SymPy จาก action โคแวเรียนต์ (constraint ชั้นที่หนึ่งยกกำลังสี่ **และ** constraint ชั้นที่สอง $\delta N^{(2)},\psi^{(2)}$ ซึ่งพิสูจน์ว่าเป็น auxiliary แท้) และตรวจไขว้อิสระด้วย action โคแวเรียนต์เต็มบนเมตริกรบกวน (mpmath 50 หลัก, finite difference 16 จุดในแอมพลิจูด); Laurent ที่ $\lvert t-t_\gamma\rvert$ = 1e-6, 1e-9, 1e-12 + principal part ด้วย Cauchy contour (64 จุด, รัศมี 0.08, 50 หลัก); DOP853 (`rtol=1e-12`, `atol=1e-13`) ตรวจซ้ำด้วย Radau และ `rtol=1e-13`; z-score เทียบ `OBSERVATIONAL_BENCHMARKS_2026.md` (stat ⊕ syst); เมื่อไม่ผ่านรายงานว่าไม่ผ่าน (zero sycophancy)

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบสั้น: DHOST Ia bounce ที่มี γ-crossing พังที่ระดับ quartic — {{S4_verdict}}.** pole ของ $S^{(4)}$ ที่ $t_\gamma$ (ลำดับสูงสุด {{ordY_max}} ใน basis $\zeta_n$ ของ M8 และ {{ordX_max}} ใน basis ที่สอดคล้องกับ cubic vertex ที่ regularise แล้ว) **ลบไม่ได้** ด้วย $P_{XXXX}$ (และไม่ได้แม้เพิ่ม $f_{XXXX}$, $Q_{XXXX}$ และ total derivative ทุกแบบ): residual ร่วม Q1–Q3 ดีที่สุด {{res_min_joint}} เทียบกับ {{p3res_M8}} ของเงื่อนไข cubic ใน M8 ⇒ $\Lambda^{(4)}\to0$ ที่ $t_\gamma$ สำหรับ **ทุก** $E_B$ (ไม่มีหน้าต่าง $E_B$ ใดผ่าน) ส่วน **ภาค cyclic (OH-7) รอดแบบมีเงื่อนไข**: bounded ekpyrotic ไม่มี Planck trapping, Regime A ($\Delta N_{\rm cyc}=0$) ถูก falsify (Tolman + stimulated GW runaway) และ Regime B ($\Delta N_{\rm cyc}\approx$ {{dN_1e+15}}) เจือจางได้สมบูรณ์แต่ **past-incomplete ตาม BGV** ($\lambda_{\rm past}$ = {{lam_1e+15}} s)

1. **$S^{(4)}$ แม่นตรง (SymPy) — โครงสร้าง:** vertex quartic ต่อ quadrilateral ราว {{v4_kB}} kB (codegen); $\delta N^{(2)},\psi^{(2)}$ เป็น auxiliary (สมการไม่มีอนุพันธ์เวลาของมัน, kernel สมมาตร $2\times2$); $P_{XXXX}$ ปรากฏ **เพียงพจน์เดียว** $384a^3p_4\dot{\tilde\zeta}^4/\tilde\Theta^4$ ($p_4=P_{XXXX}/24$, assert ผ่านทั้ง 4 quadrilateral); $V_4$ เป็น Laurent polynomial แม่นตรงในสเกลโมเมนตัม (กำลังคู่ −8…12, residual {{lam_res}})
2. **ตรวจไขว้อิสระ (action โคแวเรียนต์บนเมตริกรบกวน, 50 หลัก):** $\partial^4S/\partial\epsilon_1\cdots\partial\epsilon_4$ (16 จุด, $h$ = {{fd_h}} และ $h/2$ + Richardson, {{fd_nodes}} time nodes) เทียบสูตร: rel. diff = {{fd_rel}} ({{fd_status}}; ตาราง F4) — ที่ $h$ เดียวไม่ extrapolate: {{fd_rel_h}} (truncation $O(h^2)$ ของ FD เอง, ลดตาม $h^2$)
3. **Laurent audit:** ใน basis $\tilde\zeta$ และ $\zeta_n$ pole มีลำดับสูงสุด {{ordY_max}} (ตาราง L1); basis ที่ "ถูกต้องทางฟิสิกส์" คือ basis ที่ cubic vertex เป็น $V_{\rm reg}$ ของ M8 — การ regularise ด้วย IBP ใน M8 แฝง **field redefinition เอกฐาน** $\delta_c=-(bw)_{(1,q)}\zeta_q/(2a^3G_S)$ ซึ่งต้องพาไปถึง quartic (ทำแล้ว, normalisation ตรวจกับ M8 ถึง {{probe_norm}}, residual IBP ของ cubic บน 24 สามเหลี่ยมคู่ ≤ {{dx_res_max}})
4. **ลบ pole ไม่ได้ (ตาราง L3):** basis $\zeta_n$: IBP อย่างเดียว {{resY_ibp}}, + $P_{XXXX}$ {{resY_p4}}, + $P_{XXXX}+f_{XXXX}+Q_{XXXX}$ {{resY_all}}; basis cubic-consistent: IBP {{resX_ibp}}, + $P_{XXXX}$ {{resX_p4}} (Q1 เดี่ยว {{resX_p4_Q1}}), + $f_{XXXX}$ {{resX_p4f4}}, + $Q_{XXXX}$ {{resX_all}}; out-of-sample Q4 {{oos_X}}; ไม่ไวต่อ window ของ redefinition ($w\equiv1$: {{win_inf}}) — สัมประสิทธิ์ $f_{XXXX}$ อันดับ ≥4 วิ่งไปถึง {{f4_wall}} (ทิศทางไร้ผล = **fine-tuning wall**) โดย residual ไม่ลด
5. **$\Lambda^{(4)}$ เทียบ $\Lambda^{(3)}$ (ตาราง S):** ประเมินแบบ operator-by-operator ในสอง basis (ζ_n ของ M8 และ ζ̃ ของเมตริกที่ไม่ redefine — ค่าเชิง operator ขึ้นกับ basis จึงรายงานทั้งคู่เป็นช่วง). ในบริเวณ bounce ($\lvert t\rvert\le2$) นอกหน้าต่าง γ ($\lvert t-t_\gamma\rvert>0.6$): $\min\Lambda^{(4)}/H_B$ = {{L4br_1e+14}} / {{L4nbr_1e+14}} ($E_B$=1e14, ζ_n / ζ̃), {{L4br_1e+15}} / {{L4nbr_1e+15}} (1e15) เทียบ $\Lambda^{(3)}$ ของ M8 = {{L3_1e+14}}, {{L3_1e+15}} ⇒ **quartic เข้มกว่า cubic**: แม้ไม่นับ pole เกณฑ์ $\Lambda^{(4)}\ge10H_B$ ให้ $E_B^{\max}$ เพียง {{EBmax4_Y}} – {{EBmax4_n}} GeV (ζ_n – ζ̃) ต่ำกว่า {{EBmax_M8}} GeV ของ M8; **และรอบ $t_\gamma$ $\Lambda^{(4)}\to0$** — ครึ่งความกว้างของหน้าต่าง $\Lambda^{(4)}<10H_B$ = {{dscn_1e+11}} / {{dscnn_1e+11}} $t_B$ ที่ $E_B$ = 1e11 GeV และ {{dscn_1e+13}} / {{dscnn_1e+13}} $t_B$ ที่ 1e13 GeV ⇒ เมื่อรวม pole ไม่มี $E_B$ ใดผ่านเกณฑ์ทุกเวลา: **$E_B^{\max}\to0$** ตราบใดที่ไม่มีกลไกลบ pole quartic
6. **อนุกรม $P(\phi_\gamma,X)$ (ตาราง TR):** $p_0..p_3$ = {{tay_p0}}, {{tay_p1}}, {{tay_p2}}, {{tay_p3}}; $p_4$ (best fit, ไม่ใช่คำตอบแม่นตรง) = {{tay_p4}}; อัตราส่วน $\lvert p_{n+1}/p_n\rvert$ = {{ratio_p1_p0}}, {{ratio_p2_p1}}, {{ratio_p3_p2}}, {{ratio_p4_p3}} เป็น O(1) (รัศมีใน $y$ ประมาณ {{RX_last}}) — ไม่มีสัญญาณการลู่ออกแบบ factorial แต่ $p_4$ **ไม่ถูกกำหนดเฉพาะตัว** (best fit {{p4a}} เมื่อใช้ $P_{XXXX}$ อย่างเดียว เทียบ {{p4b}} เมื่อเพิ่ม $f_{XXXX}$) ⇒ ปัญหาเป็น **โครงสร้าง** (ไม่มีคำตอบที่อันดับ 4) ไม่ใช่การลู่ออกของ Taylor series
7. **$f_{\rm NL}$ สัมบูรณ์ (ตาราง FN):** boundary term ของ field redefinition มีขนาด ≤ {{bnd_k1}}% ($\kappa=1$) และ ≤ {{bnd_k3}}% ($\kappa=0.003$); ที่ $k_B$ ($\kappa=1$) $f_{\rm NL}$ แกว่งตาม $t_e$ (โหมด sub-horizon: equilateral {{fnl_equilateral_1}} เฉลี่ย, max $\lvert f\rvert$ {{fnlmax_equilateral_1}}); super-horizon ($\kappa=0.003$) ลู่เข้าตาม $t_e^{-1/2}$ (decaying mode ของ $\tilde\zeta$ ในช่วง $a\propto t^{1/2}$) ไปที่ $f_{\rm NL}^\infty$ = {{fnl_inf}}; ความ perturbative $\max f_{\rm NL}\sqrt{P_\zeta}$ ≤ {{pert_max}} ≪ 1
8. **Matter coupling ที่ $t_\gamma$ (ตาราง MA1–MA2):** $\Phi$, $\Psi$ มี simple pole ที่ residue ตรงข้ามกันพอดี ({{phi_res}}, {{psi_res}}) ⇒ **Weyl ปกติ** ($\Phi+\Psi$ ลำดับ {{phipsi_ord}}) — ส่วนเอกฐานเป็นโหมด conformal; แต่ของไหลทดสอบที่ couple แบบ **minimal ไดเวอร์จ** ($\Delta\cdot\delta$ → {{D2min}} สำหรับ $w=1/3$, {{D8min}} สำหรับ $w=1/15$) ⇒ **minimal matter coupling: FALSIFIED**; coupling แบบ $\hat g=e^{-(X+1)}g$ ลบส่วน conformal ได้แม่นตรง ⇒ Δ ปกติ ({{D2x}}, {{D8x}} ที่ δ = 1e-6)
9. **Bounded cyclic ekpyrotic (ตาราง CY, CS):** {{ncyc_1e+15}} วัฏจักรต่อ $E_B$; $\Delta N_{\rm cyc}$ = {{dN_1e+14}} ($E_B$=1e14, $T_{\rm rh}$ = {{Trh_1e+14}} GeV) และ {{dN_1e+15}} (1e15, {{Trh_1e+15}} GeV); คงที่ระดับ {{dNsp_1e+15}}; DOP853 vs Radau {{rad_1e+15}}; Hamiltonian constraint ≤ {{cons_1e+15}}; ekpyrosis ให้ ln(aH) โต {{aH_1e+15}} ≥ 60 ที่ CMB ต้องการ, shear ถูกกด exp({{shear_1e+15}}), ของไหลจากวัฏจักรก่อนถูกกดเหลือ {{flu_1e+15}} ที่ทางเข้า bounce; **ไม่มี Planck trapping** (สนามกลับสู่ plateau ของ cell ถัดไปทุกวัฏจักร, คาบ {{per_1e+15}} Gyr)
10. **Regime A vs B (ตาราง RA, RB, DN, BG):** Regime A: Tolman radiation ทำลาย bounce ที่วัฏจักร m = {{mfail_1e+14}} (1e14) / {{mfail_1e+15}} (1e15), $\max_xn^{(50)}$ = {{n50_1e+15}} ⇒ **FALSIFIED**; Regime B: $\Omega^\infty/\Omega_1$ = {{Binf_1e+15}}, $\Omega_{\rm GW}h^2$ = {{Om_1e+14}} / {{Om_1e+15}} ≪ 1.232e-6; $\Delta N_{\min}$ = {{dNmin_1e+14}} / {{dNmin_1e+15}} (ถูกกำหนดโดย Tolman ไม่ใช่ GW); **BGV:** $H_{\rm avg}>0$ ⇒ $\lambda_{\rm past}$ จำกัด ({{lam_1e+14}} / {{lam_1e+15}} s; ที่ $\Delta N_{\min}$: {{lammin_1e+15}} s) ⇒ ไม่มี free lunch: การเจือจางบังคับ past-incompleteness

| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| $S^{(4)}$ ถูกต้อง? | อนุมานครบ (constraint ชั้น 1 และ 2), FD โคแวเรียนต์ {{fd_rel}} | ตาราง S1, F4 |
| pole quartic ที่ $t_\gamma$ ลบด้วย $P_{XXXX}$ ได้? | **{{S4_short}}** — residual ร่วม {{resX_p4}} ($P_{XXXX}$), {{resX_all}} (ทุกฟังก์ชัน) | ตาราง L1, L3, L4 |
| $E_B^{\max}$ ใหม่ | **ไม่มีหน้าต่าง** ($\Lambda^{(4)}\to0$ ที่ $t_\gamma$); ถ้าไม่นับ pole: {{EBmax4_Y}} – {{EBmax4_n}} GeV (ต่ำกว่า M8 {{EBmax_M8}} GeV) | ตาราง S |
| อนุกรม $p_n$ ลู่เข้า? | ไม่มีสัญญาณลู่ออก (อัตราส่วน O(1)) แต่ไม่มีคำตอบแม่นตรงที่ $n=4$ = fine-tuning wall | ตาราง TR, L4 |
| minimal matter รอด $\delta X\to\infty$? | **ไม่** (Δ simple pole); X-coupled $C=e^{-(X+1)}$ รอด; Weyl ปกติเสมอ | ตาราง MA1, MA2 |
| bounded cyclic แก้ Planck trapping? | **ใช่** — ทุกวัฏจักรกลับสู่ plateau, $E_B\ll M_{\rm Pl}$ | ตาราง CY, CS |
| Regime A ($\Delta N=0$) | **FALSIFIED** — Tolman + stimulated runaway | ตาราง RA |
| Regime B ($\Delta N>0$) | ผ่านข้อมูล แต่ **past-incomplete (BGV)** | ตาราง RB, DN, BG, O |
| พร้อม Technical Working Paper? | ภาค OH-7 (cyclic, Regime B): พร้อม **แบบมีเงื่อนไข**; ภาค bounce (OH-10): **ยังไม่พร้อม** — ส่วน 7 | ส่วน 7 |

**สถานะใหม่:** `OH-10` → **FALSIFIED ที่ระดับ quartic สำหรับ DHOST Ia + γ-crossing** (ภายใน function space ที่ทดสอบ: Taylor data ของ $P,Q,f$ ที่ $t_\gamma$, total derivative ทุกแบบ, basis ที่สอดคล้องกับ cubic); `OH-7` → **CONDITIONAL-SURVIVES (Regime B)** โดยมีราคาเป็น past-incompleteness

---

## 1. Conventions และสิ่งที่นำเข้าจาก M8

ใช้ convention เดิมทั้งหมดของ M8 (import โมดูล ไม่พิมพ์ซ้ำ): signature $(-,+,+,+)$, $X=g^{\mu\nu}\phi_\mu\phi_\nu$, unitary gauge $\phi=t/t_B$, $t_B=M=1$, $\mu=M/H_B=(\sqrt3/2)(M/E_B)^2$, $y=X+1$, $P=\sum p_ny^n$, $Q=\sum q_ny^n$, $f=\tfrac12+\sum f_ny^n$, DHOST Ia ($A_1=A_2=A_3=A_5=0$, $A_4=6f_X^2/f$, $c_T=1$ ทุก $X$). พื้นหลัง M2a ($a=(1+t^2)^{1/4}$, $\tilde\Theta=H+e^{-4t^2/9}/4$, $G_S=F_S=(2t^2+1)/(1+t^2)$), $t_\gamma$ = {{tg}} $t_B$, เงื่อนไข cubic ของ M8 ($p_3,p_3',p_3''/2$ ที่ $t_\gamma$) = {{p3c}}…

**Normalisation ของ Fourier multilinear (M8):** สำหรับโหมดต่างกัน สัมประสิทธิ์ multilinear $V_n$ เป็นอนุพันธ์ผสมเต็ม ⇒ Lagrangian เฉลี่ยของ $\tilde\zeta=g(t)\sum_a\cos(\mathbf k_a\cdot\mathbf x)$ คือ $V_3/4$ (cubic) และ $V_4/8$ (quartic)

---

## 2. Part 1 — Quartic action $S^{(4)}[\tilde\zeta]$, $P_{XXXX}$ และ $\Lambda^{(4)}$

### 2.1 การอนุมาน
action โคแวเรียนต์ถูกลดเป็น ADM (M8) แล้วขยายถึงอันดับสี่บน quadrilateral เชิงตัวเลข $\mathbf k_a\lambda$ (4 slot + 6 pair slot): ขา (slot เดี่ยว) ใช้ constraint ชั้นหนึ่ง $\delta N=\dot{\tilde\zeta}/\tilde\Theta$, $\psi=Z_c\tilde\zeta+\Xi\dot{\tilde\zeta}/k^2$; คู่ (pair slot) ถือ $\delta N^{(2)}_{ab}$, $\psi^{(2)}_{ab}$ ไว้เป็นตัวแปร — สมการของมันเป็นพีชคณิต (VERIFIED) จึงกำจัดได้แม่นตรง $L_4=L_0-\sum_{\rm pairings}J_1^TM^{-1}J_2$ (kernel $M(q)$ สมมาตร); basis $\zeta_n$ ของ M8 ($\tilde\zeta=\zeta_n+\delta$, $\delta$ จาก ζ̈-probe ของ $V_3$) ถูกพาไปถึง quartic ผ่าน $\zeta_{\rm pair}=\beta_1\delta N^{(2)}+\delta$ แบบ abstract แล้วประกอบเชิงตัวเลขใน codegen

{{TABLE:S1}}

### 2.2 ตรวจไขว้อิสระด้วย action โคแวเรียนต์เต็ม
ความหนาแน่นโคแวเรียนต์ $\sqrt{-g}L_{\rm cov}$ ถูกประเมินผ่านเอกลักษณ์ $\sqrt{-g}L_{\rm cov}=\sqrt{-g}\mathcal L_{\rm ADM}+\partial_\mu J^\mu$ ที่ M8 พิสูจน์แบบ pointwise (40 หลัก) บนเมตริก finite-amplitude ทั่วไป ($\int\partial J=0$ บนหน้าต่าง compact และ torus) — เมตริก $g_{\mu\nu}$ สร้างจาก $N=1+\delta N+\delta N^{(2)}$, $N_i=\partial_i(\psi+\psi^{(2)})$, $h_{ij}=a^2e^{2\zeta}\delta_{ij}$ (ζ ของเมตริกรวม $\beta_1\delta N$) บนหน้าต่างเวลา compact (ไม่มี boundary term), ฟังก์ชันโคแวเรียนต์ทดสอบที่มี $p_3,p_4\neq0$; $K_{ij}$, $R^{(3)}$, $\delta N$-gradients และฟังก์ชัน $P,Q,F,f,A_4$ คำนวณเชิงตัวเลขจากสนามที่ประกอบแล้ว (mpmath 50 หลัก; ฟังก์ชันพื้นหลังถูกส่งเป็นตัวเลขต่อ node) แล้วหา $\partial^4S/\partial\epsilon^4$ ด้วย central difference 16 จุดที่สอง step + Richardson:

{{TABLE:F4}}

### 2.3 Laurent audit และ principal part
{{TABLE:L1}}

**Basis ที่สอดคล้องกับ cubic (X):** M8 regularise $V_3$ ด้วย $V_{\rm reg}=V-D[bw]$; $D$ คือ total derivative **บวก** การแทน $\ddot{\tilde\zeta}$ บน shell — ส่วนหลังคือ field redefinition $\delta_c=-(bw)_{(1,q)}{\rm legs}_q/(2a^3G_S)$ ที่มี pole ถึงอันดับ MMAX ของ M8 จึงต้องรวมใน quartic (คลาส `PairIBPRedefinition`); normalisation ของ probe ตรวจกับ M8 unreduced vertex: |ratio − 1| ≤ {{probe_norm}}

### 2.4 ทดสอบการลบ pole: $P_{XXXX}$, $f_{XXXX}$, $Q_{XXXX}$ + total derivative
ระบบเชิงเส้น (vertex affine ใน $p_4,f_4$) ต่อ quadrilateral: principal part ทุก pattern ทุกอันดับ = principal part ของ $d/dt[b_P(t)\,{\rm legs}_P]$ บน shell + ผลของ Taylor data ($p_4$ คำนวณเชิงวิเคราะห์จาก $384a^3/\tilde\Theta^4$); ร่วม Q1–Q3 และทดสอบ out-of-sample บน Q4 ($Q_{XXXX}$ ติด (*) เพราะ $q_4$ เข้าถึง cubic ผ่าน $F(A)=\sum q_n\int_0^A(1-s^2)^nds$ — ใส่เพื่อความครบเท่านั้น)

{{TABLE:L3}}

Taylor data ที่ fit ได้ดีที่สุด (40 หลักใน JSON; **ไม่ใช่คำตอบแม่นตรง** เพราะ residual ไม่เป็นศูนย์ และเปลี่ยนตามชุดฟังก์ชันที่ใช้ ⇒ ไม่มีเงื่อนไข $P_{XXXX}$ ที่มีความหมาย):

{{TABLE:L4}}

### 2.5 Strong-coupling scale $\Lambda^{(4)}$
นอก $\lvert t-t_\gamma\rvert<0.6$ basis X และ ζ_n ตรงกันแม่นตรง (window $w<e^{-64}$); operator $(P,d)$: $n$ = จำนวน $\dot\zeta$ + $d$, field canonical $\zeta=\chi/(\mu\sqrt{2G_S})$ ⇒ $g_4=\lvert c_{P,d}\rvert/4!\,a^{d-3}/(2G_S)^2/\mu^2$, $\Lambda^{(4)}/H_B=(\mu^2/g_4')^{1/n}$ (แยก $d$ ด้วย DFT แม่นตรงบน $\lvert\lambda^2\rvert=1$)

{{TABLE:S}}

### 2.6 อนุกรม $P(\phi_\gamma,X)$
{{TABLE:TR}}

**คำตัดสิน Part 1: {{S4_verdict}}.** ที่ระดับ cubic เงื่อนไขปิดด้วยฟังก์ชันเดียว ($P_{XXX}$, สามเงื่อนไข) แต่ระดับ quartic ไม่มีคำตอบใน function space ที่เป็นไปได้ทั้งหมดของ DHOST Ia ที่อันดับนี้ — pole ที่เหลือหลัง fit ที่ดีที่สุดยังมีอันดับถึง {{irr_min}} ⇒ in-in integral ของ trispectrum และ 1-loop correction ของ $P_\zeta$ ไดเวอร์จ ไม่ว่า $E_B$ เท่าใด ช่องโหว่เดียวที่ยังไม่ปิด: การ retune ฟังก์ชันระดับ cubic ($Q_{XXX},f_{XXX},Q_{XX},f_{XX}$) **ร่วม** กับ quartic (ปัญหา nonlinear เพราะ vertex quartic ไม่ affine ในข้อมูลเหล่านั้น) — ส่วน 7

---

## 3. Part 2 — $f_{\rm NL}(k_B)$ สัมบูรณ์ และ matter coupling ที่ $t_\gamma$

### 3.1 Boundary term ของ field redefinition
$\langle\tilde\zeta^3\rangle=\langle\zeta_n^3\rangle_{\rm in-in}+\sum_aV_3^{(a'')}(k)[C_b,C_c](t_e)/(2a^3G_S)$, $C=(\lvert u\rvert^2,{\rm Re}\,\dot uu^*,{\rm Re}\,\ddot uu^*)$ บน shell; in-in ใช้ vertex ที่ regularise แล้ว (M8 tuned)

{{TABLE:FN}}

{{TABLE:FN2}}

super-horizon ($\kappa=0.003$, equilateral) ที่ $t_e$ = {{fnl_te_list}}: fit $f_\infty+ct_e^{-1/2}+dt_e^{-1}$ ให้ $f_{\rm NL}^\infty$ = {{fnl_inf}} (max dev {{fnl_inf_dev}}); Richardson คู่สุดท้าย {{fnl_rich}} — การพึ่ง $t_e$ ที่เหลือมาจาก decaying mode $\propto t^{-1/2}$ ของ $\tilde\zeta$ ในช่วง $a\propto t^{1/2}$ (ไม่ใช่ gauge artefact: boundary term ลดลงตาม $t_e$, ตาราง FN); DOP853 vs Radau {{fnl_rad}}, กริด 2× {{fnl_res2}}

{{TABLE:PB}}

### 3.2 Bardeen potentials, Weyl tensor และของไหลทดสอบ
SymPy: $\Phi=A+\dot B$, $\Psi=C-HB$ (gauge transformation แม่นตรง); unitary gauge $A=\delta N$, $B=\psi$, $C=-\zeta$ ⇒ ส่วนเอกฐาน $\Phi_s=+\dot{\tilde\zeta}/\tilde\Theta$, $\Psi_s=-\beta_1\dot{\tilde\zeta}/\tilde\Theta$ และ $\beta_1(t_\gamma)=1$ แม่นตรง ⇒ $\Phi_s+\Psi_s=0$ (SymPy: สัมประสิทธิ์ = 0, $Z_c=-2t$ ปกติ) — เอกฐานเป็นโหมด conformal $(1+2\delta N_s)(-dt^2+a^2d\mathbf x^2)$

{{TABLE:MA1}}

{{TABLE:MA2}}

**คำตัดสิน Part 2:** $f_{\rm NL}$ สัมบูรณ์จำกัดและ perturbative ทุก $E_B\le E_B^{\max}$(M8); Weyl tensor ปกติ; **matter แบบ minimal coupling ไม่รอด** $\delta X\to\infty$ (simple pole ของ Δ ไม่ขึ้นกับ $w$) — ต้องใช้ matter metric $\hat g=e^{-(X+1)}g$ (localised ด้วย $c_X(\phi)$ เพื่อไม่ชน PPN/WEP)

---

## 4. Part 3 — Bounded cyclic ekpyrotic cosmology

**แบบจำลอง:** (a) **bounce module** (DHOST Ia, $\lvert t\rvert\le30t_B$): $H=ts/(2(t^2+1-\chi))$, $s$: $1/4$ (ekpyrotic, $w$ = {{w_ek}}, $c$ = {{c_ek}}) → $2/3$ (kination), GR แม่นตรงนอก $\lvert t\rvert\le$ {{Tm}} $t_B$, $\Delta\ln a$ ข้าม module = {{dlna_mod}}; (b) **ภาคนอก** GR + สนาม canonical $\Phi$, $V=V_+[1-e^{4(\Phi-\Phi_c)}]$ ต่อ cell ($V_+=\rho_\Lambda$ = {{rhoL}} GeV⁴ plateau, cliff ชัน $c$ = {{c_ek}} ถูกตัดโดย module ที่จุด ekpyrotic entry) ⇒ **มีขอบเขตบน** ทุกที่; (c) modulus $\sigma$ ($w=0$) สร้างที่ bounce ด้วย $f_\sigma$ = {{f_sigma}}, สลายด้วย $\Gamma$ ที่ calibrate ให้ $T_{\rm rh}\le\Lambda_{\rm sc}$(M8) → รังสี SM ($g_*$ = {{gstar}}) + DM; ช่วง DE plateau {{N_DE}} e-fold; พลังงานรวมอนุรักษ์ (identity ≤ {{eid_1e+15}}); สามช่วงการอินทิเกรต: ขยาย (N, Friedmann บังคับแม่นตรง), turnaround (เวลาจักรวาล), หด ($u=\ln(-H)$)

{{TABLE:CY_1e+15}}

{{TABLE:CY_1e+14}}

{{TABLE:CS}}

**คำตัดสิน Part 3:** วัฏจักรเป็น limit cycle (spread ของ $\Delta N_{\rm cyc}$ ≤ {{dNsp_1e+15}}); ekpyrosis ได้ {{Nek_1e+15}} e-fold ใน $a$ แต่ ln(aH) โต {{aH_1e+15}} (พอสำหรับ $n_s$ และ flatness: $\Omega_K$ ถูกกด $e^{-2\Delta N}$ ต่อวัฏจักร); shear (OH-8) ถูกกด exp({{shear_1e+15}}) ต่อการหด; ไม่มี Planck trapping เพราะ (i) $E_B\ll M_{\rm Pl}$ ถูกกำหนดโดย module และ (ii) $V$ มีขอบเขตบน $V_+$ สนามจึงกลับสู่ plateau ของ cell ถัดไปเสมอ (คาบใน $\Phi$ = {{Phip_1e+15}} $M_{\rm Pl}$ ต่อวัฏจักร, ความแปรปรวนระหว่างวัฏจักร {{Phisp_1e+15}})

---

## 5. Part 4 — GW และ entropy ข้ามวัฏจักร: Regime A vs Regime B, BGV

### 5.1 สเปกตรัม Bogoliubov ของ tensor ข้าม module ($c_T=1$, $G_T=M^2$)
{{TABLE:GW1}}

{{TABLE:GW2}}

### 5.2 Regime A ($\Delta N_{\rm cyc}=0$)
เมื่อวัฏจักรสมมาตรเวลา การเจือจางช่วง $w\approx0$ ($D_{\rm rh}$) ถูกหักล้างพอดีโดย blueshift ขาหด ⇒ โหมด comoving เดิมเจอ bounce ทุกรอบ: $n^{(m)}=\tfrac12[(1+2n_1)^m-1]$ (random phase; ตัวคูณต่อรอบสูงสุด ที่ปลาย IR ของกริด ×{{grow_1e+15}}) และ entropy สะสม (Tolman) $\rho_{r,\rm old}/\rho_{\rm exit}=(m-1)R_{\rm ref}$ ($R_{\rm ref}$ = {{Rref_1e+14}} / {{Rref_1e+15}})

{{TABLE:RA}}

### 5.3 Regime B ($\Delta N_{\rm cyc}>0$)
quanta ที่สร้างที่ $x$ ไปถึง bounce ถัดไปที่ $xe^{-\Delta N}$: steady state ของ recursion แบบ stimulated $n^\infty(x)=\sum_jn_1(xe^{j\Delta N})\prod_{i<j}(1+2n_1(xe^{i\Delta N}))$; Tolman (แบบมองร้าย: ขาหดเป็นรังสี) $\rho_{r,\rm old}/\rho_{\rm exit}=R_{\rm ref}/(e^{4\Delta N}-1)$

{{TABLE:RB}}

{{TABLE:DN}}

### 5.4 BGV trade-off
{{TABLE:BG}}

relic tensor จากวัฏจักรก่อนที่สเกล CMB วันนี้:

{{TABLE:RL}}

**คำตัดสิน Part 4 (OH-7):** การเจือจางด้วย $w\approx0$ อย่างเดียว (Regime A) **แพ้** blueshift + stimulated amplification + Tolman ⇒ **FALSIFIED**; ต้องมี $\Delta N_{\rm cyc}\ge\Delta N_{\min}$ ({{dNmin_1e+14}} / {{dNmin_1e+15}} สำหรับ $T_{\rm rh}$ สูงสุด, ใหญ่ขึ้นเมื่อ $T_{\rm rh}$ ต่ำ — ตาราง DN) ซึ่งเท่ากับ $H_{\rm avg}>0$ ⇒ BGV: past-incomplete ($\lambda_{\rm past}$ จำกัดแม้ที่ $\Delta N_{\min}$) แม้ proper time ในอดีตไม่จำกัด; แบบจำลองจริงให้ $\Delta N_{\rm cyc}$ = {{dN_1e+15}} ≫ $\Delta N_{\min}$ (ekpyrosis บังคับ: ขาขยาย $\approx\tfrac12\ln(H_B/H_\Lambda)$ แต่ขาหดได้เพียง $\tfrac18\ln(H_B/H_\Lambda)$)

---

## 6. Part 5 — Grand Observational Scorecard และ convergence

{{TABLE:O}}

สรุป: PASS {{n_pass}}, TENSION {{n_tension}}, FALSIFIED {{n_fail}} จาก {{n_rows}} แถว

{{TABLE:CV}}

---

## 7. ข้อสรุปเชิงกลยุทธ์: พร้อม Technical Working Paper หรือไม่

1. **OH-10 (bounce):** DHOST Ia ที่มี γ-crossing **ไม่พร้อม** — M8 ซ่อม cubic ได้แม่นตรง แต่ M9 แสดงว่า quartic มี obstruction เชิงโครงสร้าง (ไม่ใช่ fine-tuning ที่ยาก แต่ **ไม่มีคำตอบ** ใน Taylor data ของ $P,Q,f$ ที่อันดับนี้) — tower ของเงื่อนไขไม่ปิด (fine-tuning wall ที่ $n=4$)
2. **ทางเลือกที่ต้องทดสอบใน Mission ถัดไป (ห้ามประกาศรอดก่อนพิสูจน์):** (a) retune ร่วม cubic+quartic ด้วย $Q_{XXX},f_{XXX},Q_{XX},f_{XX}$ (nonlinear least squares บน vertex ทั้งสองระดับ); (b) bounce ที่ **ไม่มี** γ-crossing — ต้องละเมิดสมมติฐานของ no-go (เช่น cuscuton/extended cuscuton ที่ $\tilde\Theta$ ไม่ผ่านศูนย์เพราะ scalar ไม่ dynamical, หรือ "strong gravity in the past" ที่ไม่มี GR asymptotics ด้านหนึ่ง); (c) ถือ γ-crossing เป็นสัญญาณว่า EFT ต้อง UV-complete ที่ $t_\gamma$ (ไม่ใช่ทางออกเชิงคำนวณ)
3. **Matter sector:** minimal coupling ใช้ไม่ได้กับ γ-crossing; ต้องใช้ $\hat g=e^{-(X+1)}g$ (localised) — เป็นข้อเสนอที่ต้องตรวจ PPN/fifth force เมื่อมี completion ที่ผ่าน quartic
4. **OH-7 (cyclic):** พร้อมเขียนเป็น working paper **แบบมีเงื่อนไข** ("ถ้ามี bounce module ที่ consistent"): (i) bounded ekpyrotic ตัด Planck trapping, (ii) Regime A falsified เชิงตัวเลข, (iii) Regime B ผ่านข้อมูล 2026 ทั้งหมดที่ทดสอบ และ (iv) BGV trade-off เป็นผลลัพธ์ที่แข็งแรง — ต้องการ initial condition/อดีตที่ไม่ cyclic
5. **ข้อสรุป:** โครงการยังไม่ถึงจุด Technical Working Paper ฉบับรวม เพราะชิ้นส่วน bounce (OH-10) ถูก falsify ที่ quartic; ควรออก working paper เฉพาะ OH-7 (cyclic + BGV) แบบมีเงื่อนไข และเปิด Mission 5 ที่ (a)/(b) ข้างต้น
