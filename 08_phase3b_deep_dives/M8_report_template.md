# รายงาน Phase 3B — Deep Dive Mission 3: Sub-Planckian Covariant DHOST Class Ia Lagrangian, Exact Cubic Action $S^{(3)}[\tilde\zeta]$, Strong-Coupling Audit ที่ γ-Crossing และ Ekpyrotic Bounce Matching (`OH-10`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M8_OH10_covariant_dhost_cubic_strong_coupling.py` (ทุกการคำนวณ), `results/M8_results.json` + `results/M8_log.txt` + `results/M8_stdout.txt`, `M8_report_tables.py` (+ `M8_report_values.py`) สร้าง **ทุกตาราง** ใน `results/M8_tables.md` **และทุกตัวเลขผลลัพธ์ในเนื้อความรายงานนี้** จาก JSON ผ่าน `M8_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ
**ขอบเขต:** ไม่ทำ 3D lattice (`OH-6`) และไม่ทำ bounded cyclic ekpyrotic หลายวัฏจักรในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** bounce แบบ DHOST Ia ระดับต่ำกว่าพลังค์ ($E_B\in[10^{13},10^{18}]$ GeV) มี Lagrangian โคแวเรียนต์ที่ไม่เอกฐาน ไม่เกิด strong coupling ที่ $t=0$ และที่ γ-crossing ($\Lambda_{\rm sc}\gg H_B$) และผ่านข้อมูลปี 2026 จริงหรือไม่ — หรือพังที่ระดับ cubic?

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert` (SymPy residual = 0 หรือเกณฑ์ตัวเลขที่ระบุ); ทุกแผนที่ covariant ↔ ADM ↔ EFT, สมการพื้นหลัง และ $S^{(3)}$ อนุมานด้วย SymPy แล้วตรวจไขว้แบบอิสระด้วย action โคแวเรียนต์เต็มบนเมตริกรบกวน (mpmath 50 หลัก, finite difference ในแอมพลิจูด); Laurent ที่ $\lvert t-t_\gamma\rvert$ = 1e-6, 1e-9, 1e-12 (mpmath) + principal part ด้วย Cauchy contour; DOP853 (`rtol=1e-12`, `atol=1e-13`/`1e-14`) ตรวจซ้ำด้วย Radau และกริด 2×; z-score เทียบ `OBSERVATIONAL_BENCHMARKS_2026.md` (stat ⊕ syst); เมื่อไม่ผ่านรายงานว่าไม่ผ่าน

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบสั้น: แบบจำลอง minimal พังที่ระดับ cubic (STRONG-COUPLING NO-GO ที่ γ-crossing) แต่ความพังนี้ถูกซ่อมได้อย่างแม่นตรงด้วยเงื่อนไขสามข้อบน $P_{XXX}(\phi)$ ที่ $\phi_\gamma$ — หลังซ่อม DHOST Ia รอดที่ระดับ cubic เฉพาะ $E_B\lesssim$ {{EBmax_br}} GeV (เกณฑ์ $\Lambda_{\rm sc}\ge10H_B$ ในบริเวณ bounce $\lvert t\rvert\le2t_B$ ซึ่งรวม $t=0$ และ $t_\gamma$; บนพื้นหลัง ekpyrotic → DHOST: {{EBmax_br_ekp}} GeV); ในหน้าต่างนี้ $T_b>\Lambda_{\rm sc}$ เสมอ ⇒ ต้องเป็น bounce "เย็น" แล้ว reheat หลัง bounce ที่ $T_{\rm rh}<\Lambda_{\rm sc}$**

1. **γ-crossing หลีกเลี่ยงไม่ได้ (ทฤษฎีบท):** $\tilde\Theta=H(1+2f_1)-q_1\to H$ เมื่อ $\lvert t\rvert\to\infty$ (GR recovery) และ $H$ เปลี่ยนเครื่องหมายผ่าน bounce ⇒ มี $t_\gamma$ ที่ $\tilde\Theta(t_\gamma)=0$ เสมอ (ที่นี่ $t_\gamma$ = {{tg}} $t_B$); $F_S=\tfrac1a\tfrac{d}{dt}(a\mathcal N/\tilde\Theta)-1$ ปกติได้ก็ต่อเมื่อ $\mathcal N(t_\gamma)=1+2f_X=0$ แม่นตรง (⇒ $\beta_1(t_\gamma)=1$)
2. **Action โคแวเรียนต์และพื้นหลัง: ผ่าน.** $P,Q,f,A_4$ แบบปิด, $c_T=1$ ทุกเวลาและทุก $X$, ไม่มี GW decay, degeneracy class Ia (residual 0), สมการพื้นหลังไม่เชิงเส้นเต็ม residual ≤ {{bg_res_max}} (40 หลัก รวม $t=0$ และ $t_\gamma$), กลับสู่ GR ($f_X,Q,A_i\propto t^{-2}$)
3. **$S^{(3)}$ แม่นตรง: ผ่านการตรวจไขว้อิสระ.** action โคแวเรียนต์เต็ม (50 หลัก) บนเมตริก $h_{ij}=a^2e^{2\zeta}\delta_{ij}$ ให้ $S_2$, $S_3$ ตรงกับสูตร SymPy ถึง {{fd_S2_max}} / {{fd_S3_max}}; Ward identity ($\tilde\zeta$ = const เป็นคำตอบแม่นตรง) ผ่านถึง {{ward_max}}
4. **minimal model (ข้อมูล cubic = 0): FALSIFIED — STRONG-COUPLING NO-GO.** มี pole จริงที่ $t_\gamma$ (ลำดับเฉพาะที่ของ $\dot{\tilde\zeta}^3$ = {{ord111}}, $\dot{\tilde\zeta}^2\tilde\zeta$ = {{ord110}}) ที่ **ลบด้วย total derivative ไม่ได้** (residual หลัง IBP เหมาะที่สุด {{ibp_min_min}}–{{ibp_min_max}}); in-in $f_{\rm NL}(k\sim k_B)\simeq C\,(t_B/\delta)^{p}$ เมื่อตัดช่วง $\lvert t-t_\gamma\rvert<\delta$ ออก โดย $p$ = {{p_eq}}, $C$ = {{C_eq}} (equilateral) ⇒ ไดเวอร์จ; $\Lambda_{\rm sc}\to0$ ที่ $t_\gamma$ สำหรับ **ทุก** $E_B$
5. **เงื่อนไขแม่นตรงที่ซ่อมได้ (พิสูจน์เชิงตัวเลข 50 หลัก):** $P_{XXX}$ ปรากฏใน vertex เพียงพจน์เดียว $48a^3p_3\dot{\tilde\zeta}^3/\tilde\Theta^3$ ($p_3=P_{XXX}/6$) และ pole ทั้งหมด (modulo total derivative) หายไปพร้อมกันทุกรูปสามเหลี่ยมก็ต่อเมื่อ
   $p_3(t_\gamma)$ = {{p3c0s}}…, $p_3'(t_\gamma)$ = {{p3c1s}}…, $p_3''(t_\gamma)$ = {{p3c2s}}… (40 หลักในตาราง L6; ระบบเกินกำหนด rank {{rank_p3}}, residual {{res_p3}}) — ตรวจบนฟังก์ชันจริง: residual {{ibp_tuned_max}} ทุก 5 รูป **รวมรูป `scalene-2` ที่ไม่ได้ใช้ในการ tune** ({{ibp_tuned_s2}})
6. **tuned model (minimal + $P_{XXX}$ ข้างต้น):** vertex ที่ regularise แล้วมีขอบเขตที่ $t_\gamma$ ({{rv_lo}}–{{rv_hi}} ที่ $\delta$ = 1e-3…1e-6), $f_{\rm NL}(k_B)$ จำกัดและลู่เข้า ({{fnlt_eq}} equilateral; กริด 2× {{fnlt_eq_r2}}, Radau {{fnlt_eq_radau}}); $\min_t\Lambda_{\rm sc}/H_B$ = {{Lt_1e13}}, {{Lt_1e14}}, {{Lt_1e15}}, {{Lt_1e16}}, {{Lt_1e17}}, {{Lt_1e18}} ที่ $E_B$ = 1e13…1e18 GeV ⇒ ผ่านเกณฑ์ ≥ 10 จำนวน {{n_pass}} จาก 7 ค่า; $T_b<\Lambda_{\rm sc}$ ผ่าน {{n_crit2}} จาก 7 ค่า
7. **ข้อมูล 2026 (ภายในหน้าต่าง):** $c_T$, no-decay, PPN/WEP ผ่านแบบแม่นตรง/โดยโครงสร้าง; $n_s$ หลัง bounce = {{ns_after}} (z = {{z_ns_pact}} P-ACT-LB: PASS; {{z_ns_planck}} Planck 2018: TENSION — $n_s$ เป็น input ที่ fit กับ P-ACT-LB ไม่ใช่คำทำนาย, bounce เลื่อนเพียง {{ns_shift}}); $f_{\rm NL}^{\rm local}$ (C2) = {{fnl_c2}} (z = {{z_fnl_loc}}); $f_{\rm NL}^{\rm equil}$ ส่วน bounce ถูกกด $\propto\kappa^{\,{{Ck_pow}}}$ บนสเกล CMB; BBN $\Omega_{\rm GW}h^2$ ผ่านที่ $E_B$ = {{Om_pass}} GeV

| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| Lagrangian โคแวเรียนต์ไม่เอกฐาน? | **ใช่** — ฟังก์ชันปิดทั้งหมด, พื้นหลัง residual ≤ {{bg_res_max}} | ตาราง C, I, E |
| $S^{(3)}$ ถูกต้อง? | **ใช่** — FD โคแวเรียนต์ {{fd_S3_max}}, Ward {{ward_max}} | ตาราง F, W |
| pole จริงที่ $t_\gamma$ (minimal)? | **ใช่** — ลบด้วย IBP ไม่ได้ ({{ibp_min_eq}}), $f_{\rm NL}\propto\delta^{-{{p_eq}}}$ | ตาราง L1–L3, B1 |
| ซ่อมได้? เงื่อนไข? | **ได้ แม่นตรง** — 3 เงื่อนไขบน $P_{XXX}$ ที่ $\phi_\gamma$ (residual {{res_p3}}) | ตาราง L4–L7 |
| $\Lambda_{\rm sc}\ge10H_B$ (tuned) | $E_B\lesssim$ {{EBmax_br}} GeV (M2a) / {{EBmax_br_ekp}} GeV (ekpyrotic); ความไวต่อรูปการขยาย $P_{XXX}$: ไม่ขยายเลย ({{EBmax_far}} GeV) | ตาราง S2, S4, S5 |
| $T_b<\Lambda_{\rm sc}$? | **ไม่ผ่านทุก $E_B$** ⇒ CONDITIONAL: reheat หลัง bounce ที่ $T_{\rm rh}\le\Lambda_{\rm sc}$ (เช่น $E_B$ = 1e15: $T_{\rm rh}\le$ {{Trh_1e15}} GeV) | ตาราง S5 |
| ข้อมูล 2026 | ผ่านทั้งหมดภายในหน้าต่าง ยกเว้น $n_s$ เทียบ Planck 2018 ที่ **TENSION** (z = {{z_ns_planck}}) เพราะ $\kappa$ ถูก fit กับ P-ACT-LB (z = {{z_ns_pact}}) — สองชุดข้อมูลนี้ต่างกันเองราว 1.7σ | ตาราง O |
| คำแนะนำ Mission 4 | ดำเนินต่อด้วย **tuned DHOST Ia** ที่ $E_B\lesssim$ {{EBmax_br_ekp}} GeV + reheating หลัง bounce — ส่วน 9 | ส่วน 9 |

**สถานะใหม่:** `OH-10` → **CONDITIONAL-SURVIVES (ระดับ cubic)**: minimal completion = **FALSIFIED (strong coupling ที่ γ-crossing)**; completion ที่มี $P_{XXX}$ ปรับแม่นตรง = รอดในหน้าต่าง $10^{13}\le E_B\lesssim$ {{EBmax_br}} GeV โดยต้อง reheat หลัง bounce; $E_B\ge10^{16}$ GeV (รวมขอบ BBN ของ M7 ที่ 1.09e18) **ไม่ผ่าน** เกณฑ์ strong coupling; ระดับ quartic ขึ้นไปยังเปิด (ส่วน 8)

---

## 1. Conventions และ action โคแวเรียนต์

- ลายเซ็น $(-,+,+,+)$; $X\equiv g^{\mu\nu}\phi_\mu\phi_\nu$ ($X<0$ เมื่อ $\phi$ เป็น timelike); unitary gauge $\phi=t/t_B$; หน่วยคลาสสิก $t_B=1$, $M^2=2f(X=-1)=1$; หน่วยควอนตัม $\mu=M/H_B=(\sqrt3/2)(M/E_B)^2$ จาก $E_B^4=\tfrac34M^2H_B^2$ (convention BG-4 ของ M7), $M$ = มวลพลังค์ลดรูป
- **Action:** $S=\int d^4x\sqrt{-g}\,\big[P(\phi,X)+Q(\phi,X)\Box\phi+f(\phi,X)R+\sum_{i=1}^5A_i(\phi,X)L_i\big]$ โดย $L_1=\phi_{\mu\nu}\phi^{\mu\nu}$, $L_2=(\Box\phi)^2$, $L_3=\Box\phi\,\phi^\mu\phi_{\mu\nu}\phi^\nu$, $L_4=\phi^\mu\phi_{\mu\rho}\phi^{\rho\nu}\phi_\nu$, $L_5=(\phi^\mu\phi_{\mu\nu}\phi^\nu)^2$
- **$c_T=1$** ($c_T^2=f/(f-XA_1)$) ⇒ $A_1=A_2=0$; **ไม่มี GW decay** ($\alpha_H+2\beta_1=0$) ⇒ $A_3=0$; **degeneracy (class Ia)** อนุมานจาก kinetic matrix ใน unitary gauge (SymPy) ⇒ $A_4=6f_X^2/f$, $A_5=0$
- **การลดรูป 3+1** ($A=1/N$, $V=n^\mu\partial_\mu A$, $a_i=\partial_i\ln N$, $Y=a_ia^i$): $\Box\phi=-AK-V$, $\phi^\mu\phi_{\mu\rho}\phi^{\rho\nu}\phi_\nu=A^4Y-A^2V^2$, $(\phi^\mu\phi_{\mu\nu}\phi^\nu)^2=A^4V^2$, $X=-A^2$, $R=R^{(3)}+K_{ij}K^{ij}-K^2+2\nabla_\mu(n^\mu K)-2\nabla_\mu a^\mu$ ⇒ หลัง IBP
  $$\mathcal L=P-QAK+FK+AF_t+f(R^{(3)}+K_{ij}K^{ij}-K^2)-2AKf_t+4AVKf_X+4A^2f_XY+A_4(A^4Y-A^2V^2),\quad F=\int_0^AQ(t,-s^2)ds$$
  ($\sqrt{-g}L_{\rm cov}=\sqrt{-g}\mathcal L+\partial_\mu J^\mu$) — ตรวจเชิงตัวเลข 40 หลักบนเมตริกรบกวนแอมพลิจูดจำกัด: ทุก identity ≤ {{id_max}} (ตาราง I)
- Taylor ใน $y=X+1$: $P=\sum p_ny^n$, $Q=\sum q_ny^n$, $f=\tfrac12+\sum f_ny^n$ ($p_n,q_n,f_n$ ฟังก์ชันของ $\phi=t$)

{{TABLE:I}}

### 1.1 Bounce M2a: ฟังก์ชันโคแวเรียนต์แบบปิด

$a=(1+t^2)^{1/4}$, $\tilde\Theta=H+e^{-4t^2/9}/4$, $G_S=F_S=(2t^2+1)/(t^2+1)$ ⇒ $c_s^2=c_T^2=1$; $\mathcal N=2t\tilde\Theta$ (แม่นตรง: $a(1+F_S)=\tfrac{d}{dt}(2ta)$); $\beta_1=-2f_1$, $\tilde\Theta=H(1+2f_1)-q_1$, $p_0=-(2\dot H+3H^2)$, $p_1$ จากสมการพื้นหลังที่สอง, $p_2$ จาก $G_S$ (เชิงเส้นใน $p_2$)

{{TABLE:C1}}
{{TABLE:C2}}
{{TABLE:C3}}
{{TABLE:C4}}

### 1.2 แผนที่ EFT (อนุมานจาก action โคแวเรียนต์โดยตรง)

action กำลังสองของ LMNV ถูกสร้างซ้ำแม่นตรง (Euler–Lagrange เหมือนกัน); $\alpha_L=\alpha_T=0$, $\alpha_H+2\beta_1=0$, $\beta_2=-6\beta_1^2$, $\beta_3=-2\beta_1[2(1+\alpha_H)+\beta_1(1+\alpha_T)]$ (residual 0 ทั้งหมด) และสูตร M2a $A_\zeta=2G_S$ กลับคืนมาแม่นตรง

{{TABLE:E}}

---

## 2. Exact cubic action $S^{(3)}[\tilde\zeta]$

- ADM: $N=1+\delta N$, $N_i=\partial_i\psi$, $h_{ij}=a^2e^{2\zeta}\delta_{ij}$; ตัวแปร degenerate $\zeta=\tilde\zeta+\beta_1\delta N$ ทำให้ $\delta N$ เป็นตัวแปรช่วย; constraint เชิงเส้น (residual 0): $\delta N=\dot{\tilde\zeta}/\tilde\Theta$, $\psi=-(\mathcal N/\tilde\Theta)\tilde\zeta-a^2G_S\partial^{-2}\dot{\tilde\zeta}$ (อันดับสองของ constraint ไม่เข้าที่ระดับ cubic)
- $S^{(3)}=\int dt\,\sum_{\triangle}\tfrac16\sum_{P\in\{0,1\}^3}c_P(t;k_1,k_2,k_3)\prod_a\tilde\zeta^{(P_a)}_{k_a}$ บนสามเหลี่ยมปิด (5362 พจน์ก่อนลดรูป); $\ddot{\tilde\zeta}$ ถูกกำจัดด้วยสมการเชิงเส้น (≡ field redefinition) ⇒ vertex on-shell 8 leg patterns, สร้างโค้ดอัตโนมัติ (`results/M8_cache/M8_vertex_gen.py`)
- **ตรวจไขว้แบบไม่เชิงเส้นอิสระ (ตาราง F):** action โคแวเรียนต์เต็ม ($\sqrt{-g}[P+Q\Box\phi+fR+A_4L_4]$ จาก Christoffel/Riemann ของเมตริก 4 มิติ, mpmath 50 หลัก) บนเมตริกที่สร้างจาก $\tilde\zeta=g(t)\sum_{a}\cos(\mathbf k_a\cdot\mathbf x)$ ($\mathbf k_1+\mathbf k_2+\mathbf k_3=0$) และคำตอบ constraint เชิงเส้น; ส่วน $O(\epsilon^2)$, $O(\epsilon^3)$ ของ $S(\epsilon)$ ด้วย central FD 5 จุด ($h=10^{-6}$) เทียบกับ $S_2[\tilde\zeta]$ จาก $(G_S,F_S)$ และ $S_3$ จาก vertex ที่ยังไม่ลดรูป: หน้าต่าง {{fd1_win}}: $S_2$ {{fd1_S2}}, $S_3$ {{fd1_S3}}, tadpole {{fd1_S1}}; หน้าต่าง {{fd2_win}} (คร่อม bounce): $S_2$ {{fd2_S2}}, $S_3$ {{fd2_S3}}
- **Ward identity (ตาราง W):** การขยายพิกัด $\mathbf x\to e^{-c}\mathbf x$ ทำให้ $\tilde\zeta$ = const เป็นคำตอบแม่นตรง ⇒ แหล่งกำเนิดเอกพันธ์ของ action cubic ที่ยังไม่ลดรูปต้องหาย: $3c_0-\dot c_1+\ddot c_2=0$ — ผ่านถึง {{ward_max}} (FD ในเวลา) ขณะที่แต่ละพจน์มีขนาด $O(10$–$10^2)$

{{TABLE:F}}
{{TABLE:W}}

---

## 3. Laurent audit ที่ γ-crossing และเงื่อนไขแม่นตรง

### 3.1 แบบจำลอง minimal: pole จริง

ทุกพจน์ของ vertex มี $\tilde\Theta^{-n}$ จาก $\delta N=\dot{\tilde\zeta}/\tilde\Theta$ และ $\zeta=\tilde\zeta+\beta_1\dot{\tilde\zeta}/\tilde\Theta$; ลำดับ pole เฉพาะที่ $-d\ln\lvert c_P\rvert/d\ln\lvert\delta\rvert$ ($\delta=t-t_\gamma$, mpmath 50 หลัก) และ principal part (Cauchy contour):

{{TABLE:L1}}
{{TABLE:L2}}

**ลบด้วย total derivative ได้หรือไม่?** ทุก total derivative $\tfrac{d}{dt}[b_P(t)\prod_a\tilde\zeta^{(P_a)}]$ ที่ $b_P=\sum_{j=1}^{4}b_{P,j}\delta^{-j}$ (ลดรูป on-shell) ถูกใช้ใน least squares ร่วมทุก leg pattern: residual ไม่หาย (คอลัมน์ minimal ในตาราง L3) ⇒ **pole จริง** — $f_{\rm NL}$ จาก in-in ไดเวอร์จ (ส่วน 5) และ $\Lambda_{\rm sc}\to0$ (ส่วน 4)

**ข้อสังเกตเชิงเส้น:** $\delta X=2\delta N=2\dot{\tilde\zeta}/\tilde\Theta$ (สเกลาร์เชิง relational ที่ไม่ขึ้นกับ gauge ที่อันดับหนึ่งเพราะ $\bar X=-1$ คงที่) ไดเวอร์จที่ $t_\gamma$ สำหรับ mode ทั่วไป — ตัวแปร $\tilde\zeta$ และ $S_2$ ปกติ แต่ lapse ใน unitary gauge ไม่ปกติ; นี่คือรากของ pole ระดับ cubic ($\delta N^3\sim\tilde\Theta^{-3}$)

### 3.2 ฟังก์ชันอิสระระดับ cubic และเงื่อนไขแม่นตรง

principal parts เป็นฟังก์ชัน affine ของข้อมูลระดับ cubic ($p_3,q_3,f_3$ และ $q_2,f_2$ โดยคง $G_S$ ด้วย $p_2$) ⇒ least squares เป็นปัญหาแม่นตรง (ไม่มีความคลาดจากการทำให้เป็นเชิงเส้น):

{{TABLE:L4}}
{{TABLE:L5}}

- **$P_{XXX}$ เพียงตัวเดียวพอ** (residual {{res_p3}}, rank {{rank_p3}}); เปิดฟังก์ชันอื่นเพิ่มให้ครอบครัวคำตอบที่สมมูล (residual {{res_all}}, rank {{rank_all}}) — อนุพันธ์ที่สามของ $p_3$ ไม่มีผล (คอลัมน์เป็นศูนย์) เพราะ $p_3$ เข้าเพียง $48a^3p_3\dot{\tilde\zeta}^3/\tilde\Theta^3$
- **เงื่อนไขแม่นตรง** (40 หลัก) และรูปฟังก์ชันที่ใช้: $p_3(\phi)=[c_0+c_1(\phi-\phi_\gamma)+c_2(\phi-\phi_\gamma)^2]\,e^{-((\phi-\phi_\gamma)/\sigma)^6}$, $\sigma$ = {{p3sigma}} (ข้อมูล Taylor ถึงอันดับ 5 แม่นตรง, $p_3\to0$ นอกบริเวณ bounce ⇒ GR recovery คงอยู่; $p_3$ ไม่เข้าพื้นหลังหรือ $S_2$ — residual พื้นหลังของ tuned model {{bg_res_tuned_max}})

{{TABLE:L6}}

- **ตรวจซ้ำบนฟังก์ชันจริง (ตาราง L3 คอลัมน์ขวา):** residual หลัง IBP ≤ {{ibp_tuned_max}} ทุก 5 รูป รวม `scalene-2` ({{ibp_tuned_s2}}) ซึ่งไม่ได้อยู่ในชุดที่ใช้แก้สมการ ⇒ การยกเลิกเป็นเอกลักษณ์ของ vertex ไม่ใช่ overfitting
- **vertex ที่ regularise:** $V_{\rm reg}=V-D[b\,w]$, $w=e^{-(\delta/0.3)^6}$ (ไม่เปลี่ยน principal part; total derivative ไม่เปลี่ยนพลวัต): $\max_P\lvert V_{\rm reg}\rvert$ อยู่ใน {{rv_lo}}–{{rv_hi}} ที่ $\delta$ = ±1e-3…±1e-6 (ตาราง L7) — ปกติที่ $t_\gamma$ (IBP residual ของทุก 40 สามเหลี่ยมที่ใช้ ≤ {{rv_ibp}})

{{TABLE:L2t}}
{{TABLE:L3}}
{{TABLE:L7}}

---

## 4. Strong coupling: $\Lambda_a(t)$, $\Lambda_{\rm sc}(t)$ และหน้าต่าง $E_B$

- canonical $\zeta_c=\sqrt{2G_S}\,M\tilde\zeta$; สัมประสิทธิ์ $c_P(t;\lambda\mathbf k)=\sum_dc_{P,d}\lambda^d$ (fit บน 7 ค่า $\lambda$, 5 รูป) ⇒ ตัวดำเนินการ $(P,d)$ มีอนุพันธ์ $n=\#\text{dots}+d$, $g_{P,d}=\tfrac{\lvert c_{P,d}\rvert}{6}a^{d-3}(2G_S)^{-3/2}\mu^{-1}$ (หน่วย $H_B$), $\Lambda_{P,d}=g^{-1/(n-1)}$ (power counting, $L_3/L_2\sim1$ ที่ $\omega\sim\Lambda$), และแบบ partial wave 2→2 ($\lvert a_0\rvert\le\tfrac12$): $\Lambda_{\rm pw}=(16\pi)^{1/(2(n-1))}\Lambda$; $\Lambda_{\rm sc}(t)=\min_{P,d}\Lambda_{P,d}$ บน $t\in[-10,10]t_B$ (2001 จุด + จุดใกล้ $t_\gamma$ ใน mpmath)
- $T_b=(30/\pi^2g_*)^{1/4}E_B$ ($g_*=106.75$); เกณฑ์: (1) $\min_t\Lambda_{\rm sc}\ge10H_B$, (2) $T_b<\Lambda_{\rm sc}$

**minimal:** $\Lambda_{\rm sc}\to0$ ที่ $t_\gamma$ ทุก $E_B$ (ค่าในตาราง = ค่าต่ำสุดบนกริด) ⇒ ไม่ผ่านทุก $E_B$; บริเวณปกติ $\lvert t-t_\gamma\rvert>0.3$: $\min\Lambda_{\rm sc}/H_B$ = {{Lfar_min}} ที่ $E_B$ = 1e16 GeV

{{TABLE:S1}}

**tuned $P_{XXX}$ (vertex regularise):**

{{TABLE:S2}}
{{TABLE:S3}}
{{TABLE:S4}}

**หน้าต่าง $E_B$ (ตาราง S5):** เกณฑ์ (1) ในบริเวณ bounce ($\lvert t\rvert\le2t_B$) ผ่านเมื่อ $E_B\lesssim$ {{EBmax_br}} GeV (M2a; interpolation log-log ระหว่างจุดสแกน, ตัวดำเนินการเดียวกันที่ทั้งสองปลาย; ทั้งกริด $[-10,10]t_B$ ให้ {{EBmax}} GeV) และ {{EBmax_br_ekp}} GeV บนพื้นหลัง ekpyrotic; จุดอ่อนที่สุดอยู่ที่ $t\approx$ {{tmin_1e15}} $t_B$ ($\lvert t-t_\gamma\rvert\approx0.35t_B$) ไม่ใช่ที่ $t_\gamma$ เอง ($\Lambda_{\rm sc}(t_\gamma)/H_B$ = {{Ltg_1e15}} ที่ $E_B$ = 1e15). ที่เวลาเดียวกัน minimal model (ไม่มี $P_{XXX}$) ให้ {{Lfar_1e15}} แทน {{Lt_1e15}} ⇒ รูปการขยาย $P_{XXX}$ นอก $\phi_\gamma$ เปลี่ยน $E_{B,\max}$ เพียง ~15% ({{EBmax_far}} vs {{EBmax}} GeV). นอกบริเวณ bounce เกณฑ์ที่เหมาะคือเทียบกับอัตราขยายท้องถิ่น: $\min\Lambda_{\rm sc}/\lvert H(t)\rvert$ = {{locH_1e16}} (M2a) / {{locHe_1e16}} (ekpyrotic) ที่ $E_B$ = 1e16 GeV ⇒ นอกบริเวณ bounce ผ่านเกณฑ์ (≥ 10) แม้ที่ $E_B$ = 1e16 GeV — ข้อจำกัดทั้งหมดมาจากบริเวณ bounce. เกณฑ์ (2) **ไม่ผ่านที่ $E_B$ ใด** ($T_b/H_B\propto\mu^{1/2}$ โตเร็วกว่า $\Lambda_{\rm sc}/H_B\propto\mu^{1/(n-1)}$, $n\ge3$) ⇒ ต้องเป็น bounce ที่ไม่มีพลาสมาร้อนระดับ $T_b$ และ reheat หลัง bounce ที่ $T_{\rm rh}\le\Lambda_{\rm sc}$ — ถ้าช่วงระหว่าง bounce กับ reheating เป็นแบบ $w=0$ ความถี่สเกล bounce วันนี้ลดจาก {{fBr_1e15}} Hz เป็น {{fBm_1e15}} Hz และ $\Omega_{\rm GW}$ ถูกเจือจาง ×{{dil_1e15}} (ที่ $E_B$ = 1e15 GeV); $k_B=a_BH_B$ เองไม่เปลี่ยน

{{TABLE:S5}}

**การรบกวนสเกลาร์ที่ $k_B$:** $\max_k\mu^2P_\zeta$ = {{Phat_max}} (ที่ $k/k_B$ = {{Phat_k}}) ⇒ $P_\zeta(k_B)=\hat P/\mu^2\ll1$ ทุก $E_B$ ในหน้าต่าง

{{TABLE:P}}

---

## 5. In-in bispectrum และ Ekpyrotic → DHOST → รังสี

- tree level: $B=-2\,{\rm Im}\big[\prod_au_{k_a}(t_e)\int dt\,V(t;u^*,\dot u^*)\big]$, $f_{\rm NL}=\tfrac56B/(P_1P_2+P_2P_3+P_3P_1)$ ($f_{\rm NL}$ ไม่ขึ้นกับ $\mu$ ที่ tree level); mode functions DOP853 จาก vacuum ใต้ขอบฟ้า ($t_i=-60t_B$, damping แบบ $i\epsilon$), composite Gauss–Legendre, ตรวจด้วย Radau และกริด 2×
- **minimal (ตาราง B1):** ตัดช่วง $\lvert t-t_\gamma\rvert<\delta$ ออก ⇒ $f_{\rm NL}\simeq C\,(t_B/\delta)^p$ ด้วย $p$ = {{p_eq}} / {{p_sq}} / {{p_fo}} และ $C$ = {{C_eq}} / {{C_sq}} / {{C_fo}} (equilateral / squeezed / folded); ลู่เข้าเชิงตัวเลข (กริด 2× {{inin_res2}}, Radau {{inin_radau}}) — **ไดเวอร์จจริง ไม่ใช่ artefact**
- **super-horizon แบบคลาสสิก (สเกล CMB, ตาราง B2):** สัมประสิทธิ์ของ $\delta^{-3}$ สเกลเป็น $C(\kappa)\propto\kappa^{\,{{Ck_pow}}}$ ($\kappa=k/k_B$) สอดคล้องกับ Ward identity ⇒ ส่วนของ bounce ต่อ $f_{\rm NL}$ บนสเกล CMB ($\kappa\sim e^{-50}$) ไม่มีนัยเชิงสังเกต **แต่** ใน minimal model สัมประสิทธิ์ไดเวอร์จ (ทฤษฎีไม่ถูกนิยาม)
- **tuned (ตาราง B3):** integrate ทะลุ $t_\gamma$ ได้โดยตรง: $f_{\rm NL}(k_B)$ = {{fnlt_eq}} / {{fnlt_sq}} / {{fnlt_fo}}; กริด 2× {{fnlt_eq_r2}}, Radau {{fnlt_eq_radau}}. ค่าสัมบูรณ์ที่ $t_e$ = 10 $t_B$ ยังไม่รวมพจน์ขอบเขตจาก field redefinition (ส่วน 8) — ใช้เป็นตัวชี้ว่าจำกัดและเป็นระดับ perturbative ($f_{\rm NL}\sqrt{P_\zeta}\ll1$)

{{TABLE:B1}}
{{TABLE:B2}}
{{TABLE:B3}}

**Ekpyrotic → DHOST Ia bounce → รังสี (ตาราง K):** $H=ts(t)/[2(1+t^2)]$, $s=\tfrac58+\tfrac38\tanh(t+4)$ ⇒ $w$ = {{w_early}} → {{w_late}}; $W=a\mathcal N/\tilde\Theta=2ta/s$ ⇒ $G_S=F_S$ ($c_s^2=c_T^2=1$) min = {{ekp_minGS}} > 0; $t_\gamma$ = {{tg_ekp}}; เงื่อนไข $P_{XXX}$ บนพื้นหลังนี้: {{ep3c0s}}…, {{ep3c1s}}…, {{ep3c2s}}… (residual {{ep3res}}; IBP residual ของ regular vertex {{ep3rv}}); $\min_t\Lambda_{\rm sc}/H_B$ = {{Le_1e14}} / {{Le_1e16}} / {{Le_1e18}} ที่ $E_B$ = 1e14 / 1e16 / 1e18 GeV ⇒ $E_{B,\max}$ = {{EBmax_ekp}} GeV; transfer ของ $\tilde\zeta$: $\lvert T-1\rvert\le$ {{zt_max}} (DOP853 − Radau ≤ {{zt_radau}}); สนาม entropic $\chi$ (tachyonic ekpyrotic, $\kappa$ fit ให้ $n_s$ ของ P-ACT-LB): $n_s$ {{ns_before}} → {{ns_after}} หลัง bounce (Radau {{ns_radau}}, เลื่อน {{ns_shift}}, Wronskian {{chi_wr}}); C2: $f_{\rm NL}^{\rm local}=$ `{{fnl_c2_expr}}` → {{fnl_c2}} ที่ $r\to1$

{{TABLE:K}}

---

## 6. Observational scorecard (2026)

{{TABLE:O}}

---

## 7. Convergence และ cross-check

| การตรวจ | ผล |
|:---|:---|
| identity 3+1 และ Lagrangian โคแวเรียนต์ ↔ unitary (40 หลัก) | ≤ {{id_max}} |
| สมการพื้นหลังไม่เชิงเส้น (minimal / tuned) | ≤ {{bg_res_max}} / ≤ {{bg_res_tuned_max}} |
| $S_2$, $S_3$: action โคแวเรียนต์ 50 หลัก (FD) vs SymPy | ≤ {{fd_S2_max}} / ≤ {{fd_S3_max}} |
| Ward identity (cubic ที่ยังไม่ลดรูป) | ≤ {{ward_max}} |
| Laurent: ลำดับ pole จาก δ = 1e-6→1e-9→1e-12 (สองด้าน) vs principal part จาก contour | ตาราง L1, L2 (สอดคล้อง) |
| IBP removability: minimal / tuned / รูปที่ไม่ได้ใช้ tune | {{ibp_min_eq}} / {{ibp_tuned_max}} / {{ibp_tuned_s2}} |
| $\Lambda_{\rm sc}$: กริด 1× vs 2× | ตาราง S4 |
| in-in minimal: 2× / Radau | {{inin_res2}} / {{inin_radau}} |
| in-in tuned: 2× / Radau | {{fnlt_eq_r2}} / {{fnlt_eq_radau}} |
| transfer $\tilde\zeta$, $\chi$, tensor: Wronskian และ DOP853 vs Radau | ตาราง K |

---

## 8. ข้อจำกัดและประเด็นเปิด (ไม่ประจบ)

1. **ระดับ quartic ขึ้นไป:** $\delta N^n\sim\tilde\Theta^{-n}$ จะสร้าง pole อันดับสูงขึ้นที่ทุกอันดับ $n$; แต่ละอันดับมีฟังก์ชันอิสระใหม่ $P_{X^n}(\phi)$ ที่เข้าแบบ $2^n n!\,a^3p_n\dot{\tilde\zeta}^n/\tilde\Theta^n$ — คาดว่าปรับได้ทีละอันดับ แต่ยังไม่ได้พิสูจน์ และการลู่เข้าของอนุกรม $P(\phi_\gamma,X)$ ที่ได้เป็นคำถามเปิด
2. **lapse เชิงเส้น:** $\delta X=2\dot{\tilde\zeta}/\tilde\Theta$ ไดเวอร์จที่ $t_\gamma$ แม้ใน tuned model — ไม่กระทบ observable ที่สร้างจาก $\tilde\zeta$ แต่สสารที่ couple กับ $X$ โดยตรงจะเห็น
3. **ค่าสัมบูรณ์ของ $f_{\rm NL}$:** vertex on-shell ได้มาจาก field redefinition; พจน์ขอบเขต $\langle\delta\tilde\zeta\,\tilde\zeta\tilde\zeta\rangle$ ที่ $t_e$ (และ $t_i$ สำหรับสถานะเริ่มต้นคลาสสิก) ยังไม่ได้ใส่ — ตรวจแล้วว่าส่วนจำกัดบนสเกล super-horizon ขึ้นกับ $(t_i,t_e)$ จึงไม่รายงานเป็นคำทำนาย; ส่วนไดเวอร์จ (minimal) เป็นท้องถิ่นที่ $t_\gamma$ ไม่ขึ้นกับเรื่องนี้
4. **ฐาน operator และรูปการขยาย:** $\Lambda_{\rm sc}$ ใกล้ $t_\gamma$ ใน tuned model ขึ้นกับการเลือก $w$ ($\sigma_b$ = 0.3) และรูปการขยาย $P_{XXX}$ ($\sigma$ = {{p3sigma}}) เพราะ total derivative เปลี่ยนการแยก operator (ไม่เปลี่ยนพลวัต) — การประมาณด้วยฐานใดฐานหนึ่งจึงเป็นค่าอนุรักษ์นิยม; ความไวที่วัดได้ ~15% ใน $E_{B,\max}$ (ส่วน 4); การหาค่าเหมาะที่สุดเหนือ $P_{XXX}(\phi)$ ทั้งฟังก์ชันยังไม่ได้ทำ

---

## 9. คำแนะนำ Mission 4

DHOST Ia **รอด** (แบบมีเงื่อนไข) ⇒ แนะนำ **Mission 4 = initial conditions สำหรับ Bounded Cyclic Ekpyrotic + การเจือจาง GW/entropy ต่อวัฏจักร (`OH-7`)** บนพื้นหลัง ekpyrotic → tuned DHOST Ia ที่ $E_B\lesssim$ {{EBmax_br_ekp}} GeV โดย:
1. ใช้ $P_{XXX}$ ที่ปรับแม่นตรงที่ $\phi_\gamma$ ของแต่ละวัฏจักร (เงื่อนไขขึ้นกับพื้นหลัง: ตาราง L6 แสดงทั้ง M2a และ ekpyrotic) และขยายการตรวจไปที่ quartic ($P_{XXXX}$) เป็นงานแรก
2. ใส่ช่วง reheating หลัง bounce ($T_{\rm rh}\le\Lambda_{\rm sc}$) อย่างชัดเจน — ช่วง $w\approx0$ ระหว่าง bounce กับ reheating ให้การเจือจาง GW ต่อวัฏจักร ×$(\rho_{\rm rh}/E_B^4)^{1/3}$ ซึ่งเป็นกลไกเจือจางตามธรรมชาติที่ M7 ต้องการสำหรับวัฏจักรจำนวนมาก
3. คำนวณ entropy ต่อวัฏจักรจาก $T_{\rm rh}$ (ไม่ใช่ $T_b$) และเงื่อนไข non-identicality ($T_{\rm rh}/T_c^{\rm EW}\gg4$ ผ่านทุก $E_B$ ในหน้าต่าง: ตาราง S5)
4. ใส่พจน์ขอบเขตจาก field redefinition เพื่อให้ $f_{\rm NL}(k_B)$ สัมบูรณ์ และตรวจ $f_{\rm NL}\sqrt{P_\zeta}\ll1$ ข้ามวัฏจักร
