# รายงาน Phase 3B — Deep Dive Mission 5: Sub-Planckian Cuscuton & Extended Cuscuton Bounce (ไร้ γ-Crossing) — Exact $S^{(2)}/S^{(3)}/S^{(4)}$ Audit, Minimal Matter Coupling และ Full Plug-In Integration กับ Bounded Cyclic Ekpyrotic (`OH-10` + `OH-7`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M10_OH10_cuscuton_bounce_full_audit.py` (ทุกการคำนวณ; นำเข้า M8/M9 ผ่าน import ไม่พิมพ์สูตรซ้ำ), `results/M10_results.json` + `results/M10_log.txt`, `M10_report_tables.py` สร้าง **ทุกตาราง** ใน `results/M10_tables.md` **และทุกตัวเลขผลลัพธ์ในเนื้อความรายงานนี้** จาก JSON ผ่าน `M10_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ
**ขอบเขต:** ไม่ทำ 3D lattice (`OH-6`) และไม่ทำ unpolarized 3+1D BKL ในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** เมื่อเปลี่ยนกลไก bounce จาก DHOST Ia (ซึ่งพังที่ระดับ quartic เพราะ γ-crossing ใน M9) มาเป็น cuscuton (สนามไม่มีองศาอิสระ, $s_c\mu^2(\phi_c)\sqrt{-X_c}$) และ extended cuscuton (Horndeski $G_2+G_3\Box\phi$) — (i) pole ของ constraint หายไปจริงหรือไม่ และมี pathology ใหม่ของ cuscuton เอง [(ก) cusp $\dot\phi_c=0$ ที่ $\dot H=0$, (ข) ตัวหารของ constraint เป็นศูนย์, (ค) $c_s^2<0$ หรือ $>1$, (ง) พจน์ non-local $1/\nabla^2$ ทำลาย $\Lambda_{\rm sc}$ ใน IR/UV] หรือไม่; (ii) $S^{(3)},S^{(4)}$ ปกติโดยไม่ต้อง tune และหน้าต่าง $E_B$ จริงเป็นเท่าใด; (iii) matter ที่ couple แบบ minimal รอดหรือไม่ และ $f_{\rm NL}$ สัมบูรณ์เท่าใด; (iv) เสียบเข้าจักรวาลวัฏจักร bounded ekpyrotic ของ M9 ได้สอดคล้องทุกวัฏจักรหรือไม่

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert`; ทุกสูตรอนุมานด้วย SymPy จาก action โคแวเรียนต์ (signature $(-,+,+,+)$, $X<0$ timelike) และตรวจไขว้อิสระด้วย action โคแวเรียนต์เต็มบนเมตริกรบกวน (mpmath 50 หลัก, finite difference $h,h/2$ + Richardson); ODE ทุกตัวรันทั้ง DOP853 (rtol 1e-12, atol 1e-13 หรือเข้มกว่า) และ Radau และตรวจด้วยความละเอียด 2 เท่า; เกณฑ์ตัดสินใช้ตามคำสั่งภารกิจทุกข้อ — **ไม่มีการปรับเกณฑ์ภายหลัง**

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบสั้น: {{headline}}.** cuscuton แก้ปัญหาของ DHOST ได้ **ทุกข้อที่เป็นเหตุให้ M9 ล้ม** — ไม่มี γ-crossing (ตัวหารของ constraint $\hat\Delta=a^4[4q^2H^2+\dot\Phi^2(\mu^2+6H^2)]$ ไม่เป็นศูนย์ที่ใด: $\min\hat\Delta$ = {{Dhmin}}), $S^{(3)}$ และ $S^{(4)}$ เป็นฟังก์ชัน analytic ที่ $t=0$ และที่ $\dot H=0$ ทั้งสองจุด **โดยไม่ต้อง tune** (principal part สัมพัทธ์ ≤ {{reg_max}}), ของไหลทดสอบที่ couple แบบ minimal **ปกติ** และหน้าต่าง $E_B$ ที่รอดจริงคือ $E_{B,\max}^{(3)}$ = {{EBmax3}} GeV, $E_{B,\max}^{(4)}$ = {{EBmax4}} GeV — **แต่** ทั้ง C1 และ C2 มี pathology (ค) ที่หลีกเลี่ยงไม่ได้: ณ จุด bounce ($H=0$) ทฤษฎีบทแม่นตรง (SymPy) ให้ $c_s^2(k\to\infty)$ = {{c1_uv}} ⇒ $c_s^2-1$ = {{c1_uvm1}} $>0$ **สำหรับทุก** $\mu^2$ ที่ทำให้ $\dot\Phi^2=\mu^2-2\dot H>0$ (และ $\ge2$ ถ้าต้องการเสถียรทุก $k$); C2 ให้สูตรเดียวกันโดยแทน $\mu^2\to\mu^2_{\rm eff}$ ({{c2_uv}}) — การ scan เต็มให้ $c_s^2\in$ [{{cs2min}}, {{cs2max}}] ตามเกณฑ์ที่ภารกิจกำหนด (ถ้า C1 และ C2 พังทั้งคู่ ⇒ ประกาศ NO-GO) จึงเป็น **CUSCUTON NO-GO** ที่มาจากเกณฑ์ superluminality เพียงข้อเดียว

| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| covariant → ADM ถูกต้อง? | ใช่ — identity เต็มของ Lagrangian (รวม $\sqrt{-X_c}$ แม่นตรงและ divergence) ที่ 40 หลัก: residual {{cov_res}} | ตาราง B0 |
| $s_c$? φ_c เป็น 0 DOF? | $\dot H=-(\dot\Phi^2+s_c\mu^2)/2$ ⇒ bounce ได้เฉพาะ $s_c=-1$; สมการ cuscuton ไม่มี $\ddot\phi_c$ | ส่วน 2 |
| พื้นหลัง (40 หลัก) | residual ≤ {{bg_res}} ที่ 9 จุดรวม $\dot H=0$ ทั้งสอง ($t$ = {{tr1}}, {{tr2}}); $\min\dot\Phi^2$ = {{Pd2min}} > 0 | ตาราง B1 |
| (ก) cusp $\dot\phi_c=0$ ที่ $\dot H=0$? | **ไม่มี** — ทฤษฎีบท H-clock: $\dot\phi_c$ = {{clock}} ซึ่ง $>0$ เสมอเมื่อ $w_o=\rho+p$ ของสสารอื่น $>0$; บน reconstruction $\min\dot\phi_c$ = {{phimin}}; ใน plug-in ที่ใส่ shear/รังสีถึง 0.3 ก็ยัง $\dot\phi_c\ge$ {{plsmin_1e+15}} (bounce ทุกกรณี: {{plsb_1e+15}}) | ตาราง B2, PLS |
| (ข) ตัวหาร constraint เป็นศูนย์? | **ไม่** ($\min\hat\Delta$ = {{Dhmin}}); det ของ kernel $3\times3$ มีตัวประกอบ $\mu^2$ ซึ่งตัดกันหมดในทุกสัมประสิทธิ์ทางฟิสิกส์ (assert: ไม่มี $1/\mu^2$ เปล่า) | ตาราง Q, REG |
| (ค) $c_s^2<0$ หรือ $>1$? | $G_S\ge$ {{GS_min}} > 0, $F_S\ge$ {{FS_min}} > 0 (ไม่มี ghost/gradient instability) **แต่** $\max c_s^2$ = {{cs2max}} ที่ $t$ = {{cs2max_t}} ⇒ **superluminal** ({{slfracb}}% ของจุด grid ใน $\lvert t\rvert\le2$) — หลีกเลี่ยงไม่ได้ (ทฤษฎีบท) ทั้ง C1, C2 | ตาราง Q, S2 |
| (ง) non-local ทำลาย $\Lambda_{\rm sc}$? | ไม่ทำลาย UV: $g_3\propto E^{ {{sl3UV}} }$, $g_4\propto E^{ {{sl4UV}} }$ (irrelevant ปกติ); IR มีสาขา relevant $g_3\to C_3/E$ (slope {{sl3IR}}, $C_3$ = {{C3IR}}) ซึ่งแข็งแรงเฉพาะที่ $E\lesssim C_3/\mu\ll H_B$ (super-horizon: เป็น non-linearity คลาสสิก ไม่ใช่ unitarity) | ตาราง LAM, LAM2 |
| $S^{(3)},S^{(4)}$ ที่ $t=0$, $\dot H=0$ | analytic, ไม่ต้อง tune (principal part ≤ {{reg_max}}); FD โคแวเรียนต์: $S^{(2)}$ {{fd2_rel}}, $S^{(3)}$ {{fd3_rel}}, $S^{(4)}$ {{fd4_rel}} (2× nodes {{fd4_2x_rel}}); Ward {{ward}} | ตาราง FD, REG, W |
| $E_{B,\max}$ จริง | **{{EBmax3}} GeV** (cubic) / **{{EBmax4}} GeV** (quartic); grid 2×: {{EBmax3_2x}} / {{EBmax4_2x}}; ที่ $E_B$ = 1e+16: $T_b/\Lambda_{\min}$ = {{TbL_1e+16}} ⇒ hot bounce ไม่ได้ ต้อง cold bounce + delayed reheating | ตาราง LAM |
| minimal matter ($w$ = 1/3, 1/15) | **{{matter_verdict}}** — Δ จำกัดทุกจุด (local order ≤ {{ord_max}}); Weyl $\max\lvert\Phi+\Psi\rvert$ = {{weyl_max}} | ตาราง MA, POT |
| $f_{\rm NL}$ สัมบูรณ์ | super-horizon: $f^{\rm equil}_{\rm NL}\to$ {{fnl_inf}} ($t_e\to\infty$); ที่ $k_B$ แกว่งตาม $t_e$ (sub-horizon); $\max\lvert f\rvert\sqrt{P_\zeta}$ = {{pert_max}} ≪ 1 | ตาราง FN, FNA |
| ζ / entropic χ / tensor | $T_\zeta-1$ = {{zt_1e-3}} ที่ $k=10^{-3}k_B$ และสเกลเป็น $k^2$ ($(T-1)/k^2$ = {{zt_k2}}, {{zt_k2b}}) ⇒ ζ อนุรักษ์ที่อันดับนำ; $n_s$ = {{ns_0.9743}} (เป้า P-ACT 0.9743), {{ns_0.9649}} (Planck); $f^{\rm local}_{\rm NL}$ = {{fnl_loc}}; $c_T^2=1$ แม่นตรง | ตาราง TR |
| Plug-in 20 วัฏจักร | สอดคล้องทุกวัฏจักร: constraint (DOP853) ≤ {{plc_1e+14}} / {{plc_1e+15}} ($E_B$ = 1e14 / 1e15; Radau cross-check ≤ {{plcR_1e+14}} / {{plcR_1e+15}} = TENSION เชิงตัวเลขที่พื้น round-off), $\dot\phi_c\in$ [{{plmin_1e+15}}, {{plmax_1e+15}}]; $\Delta N_{\rm cyc}$ = {{dN_1e+15}} ($E_B$=1e15), ln(aH) โต {{aH_1e+15}} ≥ 60; $T_{\rm rh}$ = {{Trh_1e+15}} ≤ $\Lambda_{\min}$ = {{Lc_1e+15}} GeV | ตาราง CY, PL |
| GW / BGV | Regime B: $\Omega_{\rm GW}h^2$ = {{Om_1e+15}}; Regime A พังที่ m = {{mfail_1e+15}}; $\lambda_{\rm past}$ = {{lam_1e+15}} s (past-incomplete) | ตาราง GW |
| GR ปลายทาง | $\log_{10}\mu^2(t_0)$ = {{lmu_t0}} … {{lmu_t0_hi}} ⇒ PPN/G_eff/WEP เบี่ยงน้อยกว่าที่วัดได้ใด ๆ | ตาราง LT |

### ตาราง H2H — เปรียบเทียบสามกลไก bounce

{{TABLE:H2H}}

**สถานะใหม่:** `OH-10` (cuscuton) → **C1: {{C1_status}}; C2: {{C2_status}}** ⇒ **{{headline}}**. ถ้าผ่อนเกณฑ์ (ค) (ยอมรับ superluminality บนพื้นหลังที่ทำลาย Lorentz — ซึ่ง cuscuton เองมี $c_\pi=\infty$ อยู่แล้ว) แบบจำลองนี้ **รอดเกณฑ์อื่นทั้งหมด** ภายใต้ $E_B\lesssim$ {{EBmax}} GeV — ส่วน 7 อภิปรายราคาทางทฤษฎีของทางเลือกนี้

---

## 1. Conventions, แบบจำลอง และการสร้างพื้นหลัง

* C1: $S=\int\sqrt{-g}\,[R/2+s_c\mu^2(\phi_c)\sqrt{-X_c}-V_c(\phi_c)-\tfrac12(\partial\Phi)^2-V_{\rm ek}(\Phi)]$; C2: C1 $+\,g_1y+g_2y^2+G_3\Box\phi_c$, $G_3=c_1y+c_2y^2$, $y=X_c+1$ (Horndeski: $G_4=1/2$, $G_5=0$)
* gauge: Φ-comoving ($\delta\Phi=0$, $\zeta$ = curvature perturbation ของสนาม ekpyrotic), $\phi_c=t+\pi$, $N=1+\alpha$, $N_i=\partial_i\psi$, $h_{ij}=a^2e^{2\zeta}\delta_{ij}$; หน่วย $t_B=1$, $M=1$; $\mu_B=M/H_B=(\sqrt3/2)(M/E_B)^2$
* พื้นหลัง: $a(t)$ ของ bounce module ของ M9 (ekpyrosis $a\propto\lvert t\rvert^{1/8}$ → bounce → kination); $\mu^2(t)=\tfrac32e^{-(t/0.8)^2+c_1t}$ โดย $c_1$ = {{c1}} แก้จาก $\int3\mu^2H\,dt=0$ ⇒ $V_c(+\infty)$ = {{Vend}}; $\dot\Phi^2=\mu^2-2\dot H$, $V_c'=3\mu^2H$, $V_{\rm ek}=3H^2-\dot\Phi^2/2-V_c$
* ทฤษฎีบท H-clock (SymPy, ส่วน 2): ข้อจำกัดของ cuscuton $V_c'(\phi_c)=3\mu^2H$ ทำให้ $H=F(\phi_c)/3$ ($F=V_c'/\mu^2$) และ $\dot\phi_c=3w_o/(3\mu^2-2F')$ — cuscuton เป็น "นาฬิกาของ H"

## 2. Part 1 — covariant → ADM, พื้นหลัง, cusp, เทนเซอร์, GR

**Identity เต็ม (ตาราง B0):** บนการรบกวนแอมพลิจูดจำกัดทั่วไปของ $N,\psi,\zeta,\pi$ (ฟังก์ชันของ $t,x,y$) และฟังก์ชันทดสอบทั่วไป $\mu^2,V_c,\dot\Phi,V_{\rm ek}$ — $\sqrt{-g}L_{\rm cov}$ (Christoffel/Riemann จากอนุพันธ์แม่นตรง, $X_c$ จาก inverse metric เต็ม) เท่ากับ $L_{\rm ADM}+\partial_\mu J^\mu$ ที่ใช้ในทุกการขยาย (residual สูงสุด {{cov_res}})

{{TABLE:B0}}

**พื้นหลัง (ตาราง B1, B2):**

{{TABLE:B1}}

{{TABLE:B2}}

การ reconstruct ให้ $\dot\phi_c=1$ ตลอด (รวมจุด $\dot H=0$) — ไม่ใช่การ tune เฉพาะจุด: ทฤษฎีบท H-clock แสดงว่าสำหรับประวัติใด ๆ $\dot\phi_c=w_o/\dot\Phi^2_{\rm bg}(\phi_c)$ ซึ่งจะเป็นศูนย์ได้ก็ต่อเมื่อ $\rho+p$ ของสสารอื่นทั้งหมดเป็นศูนย์ (ตรวจเชิงตัวเลขในส่วน 5 ด้วย shear/รังสีสูงถึง 0.3 ของความหนาแน่น); ในทางตรงข้าม cuscuton แบบ $\mu$ คงที่ (Boruah et al.) มี $\dot\phi_c\to0$ เมื่อกลับสู่ GR (cusp ของ $\sqrt{-X}$) — แถวท้ายตาราง B2

**เทนเซอร์:** $\sqrt{-g},X_c,X_\Phi,\Box\phi_c,y$ ไม่ขึ้นกับ $\gamma$ ทุกอันดับ ⇒ action ของเทนเซอร์คือ Einstein–Hilbert: $\ddot\gamma+3H\dot\gamma+k^2\gamma/a^2=0$, $c_T^2=1$ แม่นตรง, $\alpha_M=\alpha_T=\alpha_H=0$ (ไม่มี operator ของการสลาย GW → ππ)

**GR ปลายทาง (ตาราง LT):** ทุกพจน์ของ cuscuton ใน action แปรผันตาม $\mu^2$ หรือ $V_c^{(n)}=d^{n-1}(3\mu^2H)$; วันนี้ $\phi_c-\phi_B=t_0H_B$

{{TABLE:LT}}

## 3. Part 2 — $S^{(2)}$, ทฤษฎีบท superluminality, $S^{(3)}/S^{(4)}$, FD, Ward, $\Lambda_{\rm sc}$

**Quadratic sector และ C2 (ตาราง Q):** constraint $(\alpha,\psi,\pi)$ เป็นพีชคณิต (kernel สมมาตร $3\times3$); สำหรับ C2 เงื่อนไข "ไม่มีองศาอิสระเพิ่ม" **อนุมานได้** (ไม่ใช่สมมติ): {{c2_cond}}; ภายใต้เงื่อนไขนี้ $G_S^{\rm C2}=G_S^{\rm C1}(\mu^2\to\mu^2_{\rm eff})$ แม่นตรง และ $F_S$ ต่างกันเพียง {{c2_dF}} ซึ่งหายไปที่ $H=0$

{{TABLE:Q}}

ที่ $H=0$: $c_s^2(k\to0)$ = {{c1_ir}} — เสถียรทุก $k$ ต้องการ $2\dot H<\mu^2<6\dot H$ ซึ่งบังคับ $c_s^2(k\to\infty)>2$; แม้ยอมให้ IR ไม่เสถียร ก็ยังได้ $c_s^2(\infty)-1$ = {{c1_uvm1}} > 0 — **superluminality ไม่ขึ้นกับการเลือก $\mu^2(\phi)$, $V_c$ หรือ $g_2,c_2$**

**การ scan เสถียรภาพ (ตาราง S2):**

{{TABLE:S2}}

{{TABLE:S2b}}

**FD โคแวเรียนต์ 50 หลัก (ตาราง FD):** บนพื้นหลังทดสอบรูปปิด $a=(1+t^2)^{1/4}$, $\mu^2=\tfrac32e^{-(t/0.8)^2}$; ฝั่งสูตรใช้ vertex ที่ **ไม่** reduce on-shell (ขา off-shell แบบ Gaussian) พร้อมฟิลด์ constraint ชั้นสอง (คู่ $\alpha_{ab},\psi_{ab},\pi_{ab}$) สำหรับ $S^{(4)}$

{{TABLE:FD}}

**ความปกติที่ $t=0$ และ $\dot H=0$ (ตาราง REG) และ Ward identity (ตาราง W):**

{{TABLE:REG}}

{{TABLE:W}}

**Strong coupling (ตาราง LAM, LAM2):** vertex ของ cuscuton ไม่ใช่พหุนามในโมเมนตัม (มี $1/\nabla^2$ ผ่าน $\psi,\pi$) จึงคำนวณ $g_3(E,t)$, $g_4(E,t)$ จาก vertex แม่นตรงทั้งก้อนที่สเกลพลังงาน $E$ (สามรูปทรงสามเหลี่ยม, quadrilateral Q1–Q4) แยกสาขา IR (relevant) ออกจากสาขา UV (ที่นิยาม cutoff); เกณฑ์ $\min_{\lvert t\rvert\le2}\Lambda\ge10H_B$ และนอก bounce $\Lambda\ge10\lvert H(t)\rvert$ (เหมือน M8)

{{TABLE:LAM}}

{{TABLE:LAM2}}

{{TABLE:LAMt}}

ข้อสังเกต: (0) ค่าต่ำสุดใน $\lvert t\rvert\le2$ อยู่ที่ขอบ $\lvert t\rvert=2$ (ตาราง LAMt: $\Lambda/H_B$ ลดลงเมื่อออกจาก bounce พร้อมกับ $\lvert H\rvert$) ⇒ $E_{B,\max}$ ขึ้นกับนิยาม bounce region $\lvert t\rvert\le2$ ของ M8 (ใช้เหมือนกันเพื่อเทียบตรง) — นอกช่วงนี้เกณฑ์ที่มีความหมายคือ $\Lambda\ge10\lvert H(t)\rvert$ ซึ่งผ่านทุก $E_B$ ในตาราง; (1) ในสาขา UV $\Lambda^{(3)}\simeq(\mu/C_3^{\rm UV})^{1/4}$ และ $\Lambda^{(4)}\simeq(\mu^2/C_4^{\rm UV})^{1/8}$ ⇒ ทั้งคู่ $\propto\mu^{1/4}$; quartic {{q_vs_c}} cubic (เทียบ DHOST ใน M9 ที่ quartic เข้มกว่า); (2) เกณฑ์ตามตัวอักษร $\min_{t\in[-20,20]}\Lambda\ge10H_B$ ให้ {{EBmax3_glob}} / {{EBmax4_glob}} GeV — นอก bounce $H\ll H_B$ จึงต้องเทียบกับ $\lvert H(t)\rvert$ ท้องถิ่น ซึ่งผ่านถึง {{EBfar3}} / {{EBfar4}} GeV; (3) $T_b/\Lambda_{\min}>1$ {{hot_all}} ต้อง cold bounce + reheating หลัง bounce ที่ $T_{\rm rh}\le\Lambda_{\min}$ (ใช้ในส่วน 5)

## 4. Part 3 — minimal matter coupling, $f_{\rm NL}$ สัมบูรณ์, การส่งผ่าน χ และเทนเซอร์

**ของไหลทดสอบ $P=\hat Y^m$, $C=1$ (minimal), $w$ = 1/3 และ 1/15 (ตาราง MA, POT):** ใช้สมการของ M9 (อนุมานจาก action ของของไหลบนเมตริกรบกวน) กับ $\alpha,\psi,\zeta$ ของ cuscuton; Δ คือ density contrast แบบ comoving; DOP853 และ Radau; source grid 40001 vs 80001 ต่างกัน {{matter_2x}}

{{TABLE:MA}}

{{TABLE:POT}}

ต่างจาก DHOST (M9: Δ มี simple pole ที่ $t_\gamma$) — ที่นี่ไม่มีจุดเอกฐานใด ๆ เพราะ $\delta N=\alpha$ มีตัวหาร $\hat\Delta>0$

**$f_{\rm NL}$ สัมบูรณ์ (ตาราง FN, FNA):** in-in tree level ด้วย vertex ที่ reduce on-shell + boundary term ของ field redefinition ที่ $t_e$ (vertex ที่ไม่ reduce; ขนาดสูงสุด {{bnd_max}} — พจน์ $\ddot\zeta$ มาจาก $\dot\pi$ จึง $\propto\mu^2(t_e)\to0$); อินทิเกรตผ่าน $t=0$ ตรง ๆ ไม่มีการตัด; DOP853 vs Radau {{fnl_rad}}, quadrature 2× {{fnl_res2}}, mode rtol 1e-13 {{fnl_rtol}}

{{TABLE:FN}}

{{TABLE:FNA}}

**การส่งผ่าน (ตาราง TR):** $T_\zeta-1\propto k^2$ (สัมประสิทธิ์ {{zt_k2}} ที่ $k=10^{-3}$ และ {{zt_k2b}} ที่ $10^{-2}$) — ζ super-horizon อนุรักษ์ผ่าน bounce ที่อันดับนำ (แถว $k=0.1$ เป็นโหมด sub-horizon ที่ $t=-20$ จึงไม่ใช่การทดสอบ super-horizon; M8 ได้พฤติกรรมเดียวกันบนพื้นหลัง ekpyrotic–DHOST); Wronskian ของ χ เบี่ยง {{chiW}} เพราะการลบกันของผลคูณขนาดใหญ่ในช่วง growing mode (ไม่ใช่การละเมิดการอนุรักษ์) — $n_s$ ของ DOP853 และ Radau ต่างกัน ≤ {{chiDR}}; spectator χ ที่มี $m^2=-\kappa/t^2$ (κ แก้จาก $\nu^2$ ที่อนุมานด้วย SymPy สำหรับ $a\propto\lvert t\rvert^{1/8}$) รักษา $n_s$; เทนเซอร์ใช้ Bogoliubov solver ของ M7 บน $a(t)$ เดียวกัน

{{TABLE:TR}}

## 5. Part 4 — Full plug-in กับ bounded cyclic ekpyrotic (`OH-7`)

**วัฏจักรรอบนอก (ตาราง CY):** ใช้ `run_cycles` ของ M9 (GR + Φ + modulus + รังสี) กับ module ที่ตอนนี้ถูก realise โดย cuscuton; $E_B\le E_{B,\max}$ ของ M10 และ $T_{\rm rh}\le\Lambda_{\min}(E_B)$

{{TABLE:CY}}

**Plug-in แบบไม่เชิงเส้นเต็ม (ตาราง PL, PLS):** ระบบ $(a,\Phi,\phi_c)$ + ของไหล + shear พร้อม $V_{\rm ek}(\Phi),\mu^2(\phi_c),V_c(\phi_c)$ ที่สร้างไว้ — $H=H_{\rm bg}(\phi_c)$, $\ddot\Phi=-3H\dot\Phi-V_{\rm ek}'$, $\dot\phi_c=w_o/\dot\Phi^2_{\rm bg}(\phi_c)$; Hamiltonian constraint **ติดตาม** (ไม่บังคับ; $V_c$ แม่นตรงด้วย Gauss–Legendre) ด้วย DOP853 (rtol 1e-14; ผ่าน < 1e-11 ทุกวัฏจักร) และ Radau (rtol 5e-14, atol 1e-16) เป็น cross-check อิสระ (วิถีของสองวิธีตรงกันถึง {{plDR_1e+15}}); นาฬิกา $s$ และ $\phi_c$ ถูกอินทิเกรตเป็น **ส่วนเบี่ยงจาก $t$** ($u=s-t$, $v=\phi_c-t$) — รุ่นแรกที่อินทิเกรต $s,\phi_c$ ตรง ๆ ให้ constraint ถึง 1.0e-11 (DOP853) และ 3.7e-11 (Radau) เพราะ round-off ของตัวแปรขนาด ~30 (rtol ต่ำสุดของ scipy ≈ 2.2e-14) ; หลังแก้แล้ว DOP853 ผ่านทุกรัน (≤ {{plc_1e+14}}) แต่ Radau ให้ค่าสูงสุด {{plcR_1e+15}} — ที่ rtol 1e-13 ได้ 1.05e-11 และที่ 5e-14 ได้ค่าข้างต้น: ค่ากระจายไม่มีแนวโน้มตาม tolerance = **พื้น round-off ของ float64** ไม่ใช่การไม่ลู่เข้า จึงรายงานเป็น **TENSION เชิงตัวเลข** ตามจริง (ไม่ปรับ tolerance ต่อเพื่อให้ผ่าน); ทุกวัฏจักรใช้สถานะทางเข้าจริงจากการอินทิเกรตรอบนอก (shear: สมมติ $\Omega_\sigma=1$ ที่ต้นการหดตัว แล้วกดด้วย ln shear ที่วัดได้) และ stress test ที่ shear/รังสีสูงถึง 0.3

{{TABLE:PL}}

{{TABLE:PLS}}

ข้อสังเกต: cuscuton bounce **ทนต่อ shear/รังสีอย่างยิ่ง** — H ถูกบังคับเป็น $H_{\rm bg}(\phi_c)$ และ $\dot\phi_c$ ปรับตัว (เร่งขึ้นเมื่อ $w_o$ มากขึ้น) โดย bounce เกิดทุกกรณี; ราคาคือการถ่ายพลังงานไปยังส่วน $V_{\rm ek}$ ที่เป็นลบ — ไม่ใช่ข้อจำกัดเชิงพลวัต

**GW, Regime A/B, BGV (ตาราง GW):**

{{TABLE:GW}}

## 6. Part 5 — Scorecard และ Convergence

{{n_rows}} แถว: PASS {{n_pass}}, PATHOLOGY {{n_path}}, FALSIFIED {{n_fail}}, CONDITIONAL {{n_cond}}

{{TABLE:SC}}

{{TABLE:CV}}

## 7. คำตัดสินเชิงกลยุทธ์ — พร้อมสำหรับ Technical Working Paper หรือไม่

1. **ตามเกณฑ์ของภารกิจ: {{headline}}.** pathology ที่เหลือมีข้อเดียวคือ (ค) และเป็นทฤษฎีบท (ไม่ใช่ผลของการเลือก profile): ณ $H=0$, $c_s^2(\infty)-1=4\dot H/\dot\Phi^2>0$ สำหรับ C1 และ $4\dot H/(\mu^2_{\rm eff}-2\dot H)>0$ สำหรับ C2 ทุกค่าพารามิเตอร์ที่ยอมให้ $\dot\Phi$ เป็นจริง — ผลลัพธ์นี้ทั่วไปกว่าตัวอย่างที่ scan ($\max c_s^2$ = {{cs2max}})
2. **ความหมายทางฟิสิกส์ของ (ค):** บนพื้นหลังที่ทำลาย Lorentz ($\dot\phi_c\neq0$) การแพร่ที่เร็วกว่าแสงของ perturbation ไม่ได้ทำให้ EFT ขัดแย้งในตัวทันที (ข้อถกเถียงแบบ k-essence: Babichev–Mukhanov–Vikman 2008) แต่ **ขัดกับ positivity bounds** (Adams et al. 2006) ที่จำเป็นสำหรับ UV completion แบบ Lorentz-invariant/local — รายงานนี้ไม่ได้คำนวณ positivity bound เอง จึงใช้เกณฑ์ (ค) ของภารกิจตามตัวอักษร — ดังนั้นการ "ยอมรับ" (ค) เท่ากับการวางเดิมพันว่า UV completion ไม่ใช่แบบมาตรฐาน (เช่นเดียวกับที่ cuscuton เองมี $c_\pi=\infty$)
3. **ถ้ายอมรับเดิมพันนั้น:** แบบจำลองผ่านทุกข้อที่ DHOST ล้ม (ไม่มี pole, $S^{(4)}$ ปกติ, minimal matter ปกติ) และให้หน้าต่าง $E_B\lesssim$ {{EBmax}} GeV ที่ค่อนข้างกว้าง พร้อม $f_{\rm NL}^{\rm equil}$ super-horizon ≈ {{fnl_inf}}, $\Omega_{\rm GW}h^2$ (1e15) = {{Om_1e+15}}, $n_s$ ตามข้อมูล — แต่ภาค cyclic (`OH-7`) ยังคง **past-incomplete ตาม BGV** (Regime B) เช่นเดียวกับ M9
4. **ข้อเสนอ:** ยังไม่พร้อมเขียน Technical Working Paper ฉบับ "bounce ที่สอดคล้องสมบูรณ์" — พร้อมเพียง **note เชิงลบ/ทฤษฎีบท** ("no-go ของ superluminality สำหรับ cuscuton/extended-cuscuton bounce ที่ $H=0$" + การเปรียบเทียบสามกลไก) ซึ่งตัวเลขทุกตัวในรายงานนี้สนับสนุนได้ทันที; งานถัดไปที่ทำให้ทางเลือกนี้อยู่รอดต้องออกนอก class Horndeski $G_2+G_3$ (เช่น $G_4(\phi,X)$ ที่ทำให้ $c_s^2$ ลดลง — ซึ่งจะเปิด $c_T\neq1$/GW decay ใหม่) หรือแสดง UV completion ที่ยอมรับ superluminality

## 8. ข้อจำกัดและความซื่อตรง

* ทฤษฎีบท superluminality พิสูจน์ที่ $H=0$ (จุด bounce) — ทั้ง C1 และ C2 ใน class ที่กำหนด (C2: $G_2=g_1y+g_2y^2$, $G_3=c_1y+c_2y^2$ หลังเงื่อนไข 0-DOF) ไม่ครอบคลุม $G_3$ ที่เป็นอนุกรมอันดับสูงกว่า $y^2$ (ที่พื้นหลัง $y=0$ พจน์ $y^n$, $n\ge3$ ไม่เข้าสู่ $S^{(2)}$ จึงไม่เปลี่ยนข้อสรุป) และไม่ครอบคลุม $G_4,G_5$
* $E_{B,\max}$ ขึ้นกับขอบเขต bounce region ($\lvert t\rvert\le2t_B$ ตาม M8) เพราะ $\min\Lambda/H_B$ อยู่ที่ขอบ; ถ้าใช้เกณฑ์ตามตัวอักษรทุก $t\in[-20,20]$ จะได้ {{EBmax3_glob}} / {{EBmax4_glob}} GeV (เข้มกว่ามาก แต่เทียบ $\Lambda$ กับ $H_B$ ในช่วงที่ $\lvert H\rvert\ll H_B$)
* $\Lambda_{\rm sc}$ ใช้เกณฑ์ coupling ไร้มิติจาก vertex แม่นตรง (เหมือน M8/M9) ไม่ใช่ partial-wave unitarity เต็ม; ค่าจริงอาจต่างด้วยตัวประกอบ O(1) ซึ่งเลื่อน $E_{B,\max}$ ด้วยตัวประกอบ O(1)
* ผลระดับวัฏจักร (ΔN, $\Omega_{\rm GW}$, BGV) เหมือน M9 เพราะ cuscuton realise $a(t)$ ของ module เดียวกันแม่นตรง — ความต่างของ M10 อยู่ที่ภาค perturbation ($c_s^2$, $\Lambda$, $f_{\rm NL}$, matter)
* constraint ของ plug-in อยู่ที่พื้น round-off ของ float64: DOP853 ≤ {{plc_1e+14}} / {{plc_1e+15}} (ผ่าน < 1e-11) แต่ Radau cross-check ≤ {{plcR_1e+14}} / {{plcR_1e+15}} ($E_B$ = 1e14 / 1e15) — เกินเกณฑ์ในบางรัน ⇒ **TENSION เชิงตัวเลข** (วิถีของสองวิธีตรงกันถึง {{plDR_1e+15}}); การยืนยันที่ < 1e-11 อย่างเคร่งครัดสำหรับ Radau ต้องใช้ ODE แบบความแม่นยำขยาย (ยังไม่ได้ทำ)
