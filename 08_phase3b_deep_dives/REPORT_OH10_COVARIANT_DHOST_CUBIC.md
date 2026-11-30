# รายงาน Phase 3B — Deep Dive Mission 3: Sub-Planckian Covariant DHOST Class Ia Lagrangian, Exact Cubic Action $S^{(3)}[\tilde\zeta]$, Strong-Coupling Audit ที่ γ-Crossing และ Ekpyrotic Bounce Matching (`OH-10`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M8_OH10_covariant_dhost_cubic_strong_coupling.py` (ทุกการคำนวณ), `results/M8_results.json` + `results/M8_log.txt` + `results/M8_stdout.txt`, `M8_report_tables.py` (+ `M8_report_values.py`) สร้าง **ทุกตาราง** ใน `results/M8_tables.md` **และทุกตัวเลขผลลัพธ์ในเนื้อความรายงานนี้** จาก JSON ผ่าน `M8_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ
**ขอบเขต:** ไม่ทำ 3D lattice (`OH-6`) และไม่ทำ bounded cyclic ekpyrotic หลายวัฏจักรในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** bounce แบบ DHOST Ia ระดับต่ำกว่าพลังค์ ($E_B\in[10^{13},10^{18}]$ GeV) มี Lagrangian โคแวเรียนต์ที่ไม่เอกฐาน ไม่เกิด strong coupling ที่ $t=0$ และที่ γ-crossing ($\Lambda_{\rm sc}\gg H_B$) และผ่านข้อมูลปี 2026 จริงหรือไม่ — หรือพังที่ระดับ cubic?

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert` (SymPy residual = 0 หรือเกณฑ์ตัวเลขที่ระบุ); ทุกแผนที่ covariant ↔ ADM ↔ EFT, สมการพื้นหลัง และ $S^{(3)}$ อนุมานด้วย SymPy แล้วตรวจไขว้แบบอิสระด้วย action โคแวเรียนต์เต็มบนเมตริกรบกวน (mpmath 50 หลัก, finite difference ในแอมพลิจูด); Laurent ที่ $\lvert t-t_\gamma\rvert$ = 1e-6, 1e-9, 1e-12 (mpmath) + principal part ด้วย Cauchy contour; DOP853 (`rtol=1e-12`, `atol=1e-13`/`1e-14`) ตรวจซ้ำด้วย Radau และกริด 2×; z-score เทียบ `OBSERVATIONAL_BENCHMARKS_2026.md` (stat ⊕ syst); เมื่อไม่ผ่านรายงานว่าไม่ผ่าน

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบสั้น: แบบจำลอง minimal พังที่ระดับ cubic (STRONG-COUPLING NO-GO ที่ γ-crossing) แต่ความพังนี้ถูกซ่อมได้อย่างแม่นตรงด้วยเงื่อนไขสามข้อบน $P_{XXX}(\phi)$ ที่ $\phi_\gamma$ — หลังซ่อม DHOST Ia รอดที่ระดับ cubic เฉพาะ $E_B\lesssim$ 1.44e+15 GeV (เกณฑ์ $\Lambda_{\rm sc}\ge10H_B$ ในบริเวณ bounce $\lvert t\rvert\le2t_B$ ซึ่งรวม $t=0$ และ $t_\gamma$; บนพื้นหลัง ekpyrotic → DHOST: 1.44e+15 GeV); ในหน้าต่างนี้ $T_b>\Lambda_{\rm sc}$ เสมอ ⇒ ต้องเป็น bounce "เย็น" แล้ว reheat หลัง bounce ที่ $T_{\rm rh}<\Lambda_{\rm sc}$**

1. **γ-crossing หลีกเลี่ยงไม่ได้ (ทฤษฎีบท):** $\tilde\Theta=H(1+2f_1)-q_1\to H$ เมื่อ $\lvert t\rvert\to\infty$ (GR recovery) และ $H$ เปลี่ยนเครื่องหมายผ่าน bounce ⇒ มี $t_\gamma$ ที่ $\tilde\Theta(t_\gamma)=0$ เสมอ (ที่นี่ $t_\gamma$ = -0.574237518598134560913 $t_B$); $F_S=\tfrac1a\tfrac{d}{dt}(a\mathcal N/\tilde\Theta)-1$ ปกติได้ก็ต่อเมื่อ $\mathcal N(t_\gamma)=1+2f_X=0$ แม่นตรง (⇒ $\beta_1(t_\gamma)=1$)
2. **Action โคแวเรียนต์และพื้นหลัง: ผ่าน.** $P,Q,f,A_4$ แบบปิด, $c_T=1$ ทุกเวลาและทุก $X$, ไม่มี GW decay, degeneracy class Ia (residual 0), สมการพื้นหลังไม่เชิงเส้นเต็ม residual ≤ 3.7e-40 (40 หลัก รวม $t=0$ และ $t_\gamma$), กลับสู่ GR ($f_X,Q,A_i\propto t^{-2}$)
3. **$S^{(3)}$ แม่นตรง: ผ่านการตรวจไขว้อิสระ.** action โคแวเรียนต์เต็ม (50 หลัก) บนเมตริก $h_{ij}=a^2e^{2\zeta}\delta_{ij}$ ให้ $S_2$, $S_3$ ตรงกับสูตร SymPy ถึง 1.2e-12 / 3.9e-06; Ward identity ($\tilde\zeta$ = const เป็นคำตอบแม่นตรง) ผ่านถึง 3.3e-11
4. **minimal model (ข้อมูล cubic = 0): FALSIFIED — STRONG-COUPLING NO-GO.** มี pole จริงที่ $t_\gamma$ (ลำดับเฉพาะที่ของ $\dot{\tilde\zeta}^3$ = 4.000, $\dot{\tilde\zeta}^2\tilde\zeta$ = 3.000) ที่ **ลบด้วย total derivative ไม่ได้** (residual หลัง IBP เหมาะที่สุด 6.09e-03–9.24e-03); in-in $f_{\rm NL}(k\sim k_B)\simeq C\,(t_B/\delta)^{p}$ เมื่อตัดช่วง $\lvert t-t_\gamma\rvert<\delta$ ออก โดย $p$ = 3.0000, $C$ = -1.0039e+02 (equilateral) ⇒ ไดเวอร์จ; $\Lambda_{\rm sc}\to0$ ที่ $t_\gamma$ สำหรับ **ทุก** $E_B$
5. **เงื่อนไขแม่นตรงที่ซ่อมได้ (พิสูจน์เชิงตัวเลข 50 หลัก):** $P_{XXX}$ ปรากฏใน vertex เพียงพจน์เดียว $48a^3p_3\dot{\tilde\zeta}^3/\tilde\Theta^3$ ($p_3=P_{XXX}/6$) และ pole ทั้งหมด (modulo total derivative) หายไปพร้อมกันทุกรูปสามเหลี่ยมก็ต่อเมื่อ
   $p_3(t_\gamma)$ = 0.3985143881…, $p_3'(t_\gamma)$ = 0.6562109198…, $p_3''(t_\gamma)$ = 1.9658434660… (40 หลักในตาราง L6; ระบบเกินกำหนด rank 132/132, residual 5.3e-49) — ตรวจบนฟังก์ชันจริง: residual 1.2e-48 ทุก 5 รูป **รวมรูป `scalene-2` ที่ไม่ได้ใช้ในการ tune** (1.2e-48)
6. **tuned model (minimal + $P_{XXX}$ ข้างต้น):** vertex ที่ regularise แล้วมีขอบเขตที่ $t_\gamma$ (1.407572e+04–1.408965e+04 ที่ $\delta$ = 1e-3…1e-6), $f_{\rm NL}(k_B)$ จำกัดและลู่เข้า (-5.3988e+02 equilateral; กริด 2× 2.4e-10, Radau 2.3e-13); $\min_t\Lambda_{\rm sc}/H_B$ = 1.32e+02, 4.18e+01, 1.26e+01, 2.71e+00, 3.86e-01, 1.58e-02 ที่ $E_B$ = 1e13…1e18 GeV ⇒ ผ่านเกณฑ์ ≥ 10 จำนวน 3 จาก 7 ค่า; $T_b<\Lambda_{\rm sc}$ ผ่าน 0 จาก 7 ค่า
7. **ข้อมูล 2026 (ภายในหน้าต่าง):** $c_T$, no-decay, PPN/WEP ผ่านแบบแม่นตรง/โดยโครงสร้าง; $n_s$ หลัง bounce = 0.97430 (z = -0.00 P-ACT-LB: PASS; +2.24 Planck 2018: TENSION — $n_s$ เป็น input ที่ fit กับ P-ACT-LB ไม่ใช่คำทำนาย, bounce เลื่อนเพียง -1.7e-06); $f_{\rm NL}^{\rm local}$ (C2) = -1.2500 (z = -0.07); $f_{\rm NL}^{\rm equil}$ ส่วน bounce ถูกกด $\propto\kappa^{\,4.55}$ บนสเกล CMB; BBN $\Omega_{\rm GW}h^2$ ผ่านที่ $E_B$ = 1e+14, 1e+15, 1e+16, 1e+17, 1e+18 GeV

| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| Lagrangian โคแวเรียนต์ไม่เอกฐาน? | **ใช่** — ฟังก์ชันปิดทั้งหมด, พื้นหลัง residual ≤ 3.7e-40 | ตาราง C, I, E |
| $S^{(3)}$ ถูกต้อง? | **ใช่** — FD โคแวเรียนต์ 3.9e-06, Ward 3.3e-11 | ตาราง F, W |
| pole จริงที่ $t_\gamma$ (minimal)? | **ใช่** — ลบด้วย IBP ไม่ได้ (6.80e-03), $f_{\rm NL}\propto\delta^{-3.0000}$ | ตาราง L1–L3, B1 |
| ซ่อมได้? เงื่อนไข? | **ได้ แม่นตรง** — 3 เงื่อนไขบน $P_{XXX}$ ที่ $\phi_\gamma$ (residual 5.3e-49) | ตาราง L4–L7 |
| $\Lambda_{\rm sc}\ge10H_B$ (tuned) | $E_B\lesssim$ 1.44e+15 GeV (M2a) / 1.44e+15 GeV (ekpyrotic); ความไวต่อรูปการขยาย $P_{XXX}$: ไม่ขยายเลย (1.22e+15 GeV) | ตาราง S2, S4, S5 |
| $T_b<\Lambda_{\rm sc}$? | **ไม่ผ่านทุก $E_B$** ⇒ CONDITIONAL: reheat หลัง bounce ที่ $T_{\rm rh}\le\Lambda_{\rm sc}$ (เช่น $E_B$ = 1e15: $T_{\rm rh}\le$ 5.97e+12 GeV) | ตาราง S5 |
| ข้อมูล 2026 | ผ่านทั้งหมดภายในหน้าต่าง ยกเว้น $n_s$ เทียบ Planck 2018 ที่ **TENSION** (z = +2.24) เพราะ $\kappa$ ถูก fit กับ P-ACT-LB (z = -0.00) — สองชุดข้อมูลนี้ต่างกันเองราว 1.7σ | ตาราง O |
| คำแนะนำ Mission 4 | ดำเนินต่อด้วย **tuned DHOST Ia** ที่ $E_B\lesssim$ 1.44e+15 GeV + reheating หลัง bounce — ส่วน 9 | ส่วน 9 |

**สถานะใหม่:** `OH-10` → **CONDITIONAL-SURVIVES (ระดับ cubic)**: minimal completion = **FALSIFIED (strong coupling ที่ γ-crossing)**; completion ที่มี $P_{XXX}$ ปรับแม่นตรง = รอดในหน้าต่าง $10^{13}\le E_B\lesssim$ 1.44e+15 GeV โดยต้อง reheat หลัง bounce; $E_B\ge10^{16}$ GeV (รวมขอบ BBN ของ M7 ที่ 1.09e18) **ไม่ผ่าน** เกณฑ์ strong coupling; ระดับ quartic ขึ้นไปยังเปิด (ส่วน 8)

---

## 1. Conventions และ action โคแวเรียนต์

- ลายเซ็น $(-,+,+,+)$; $X\equiv g^{\mu\nu}\phi_\mu\phi_\nu$ ($X<0$ เมื่อ $\phi$ เป็น timelike); unitary gauge $\phi=t/t_B$; หน่วยคลาสสิก $t_B=1$, $M^2=2f(X=-1)=1$; หน่วยควอนตัม $\mu=M/H_B=(\sqrt3/2)(M/E_B)^2$ จาก $E_B^4=\tfrac34M^2H_B^2$ (convention BG-4 ของ M7), $M$ = มวลพลังค์ลดรูป
- **Action:** $S=\int d^4x\sqrt{-g}\,\big[P(\phi,X)+Q(\phi,X)\Box\phi+f(\phi,X)R+\sum_{i=1}^5A_i(\phi,X)L_i\big]$ โดย $L_1=\phi_{\mu\nu}\phi^{\mu\nu}$, $L_2=(\Box\phi)^2$, $L_3=\Box\phi\,\phi^\mu\phi_{\mu\nu}\phi^\nu$, $L_4=\phi^\mu\phi_{\mu\rho}\phi^{\rho\nu}\phi_\nu$, $L_5=(\phi^\mu\phi_{\mu\nu}\phi^\nu)^2$
- **$c_T=1$** ($c_T^2=f/(f-XA_1)$) ⇒ $A_1=A_2=0$; **ไม่มี GW decay** ($\alpha_H+2\beta_1=0$) ⇒ $A_3=0$; **degeneracy (class Ia)** อนุมานจาก kinetic matrix ใน unitary gauge (SymPy) ⇒ $A_4=6f_X^2/f$, $A_5=0$
- **การลดรูป 3+1** ($A=1/N$, $V=n^\mu\partial_\mu A$, $a_i=\partial_i\ln N$, $Y=a_ia^i$): $\Box\phi=-AK-V$, $\phi^\mu\phi_{\mu\rho}\phi^{\rho\nu}\phi_\nu=A^4Y-A^2V^2$, $(\phi^\mu\phi_{\mu\nu}\phi^\nu)^2=A^4V^2$, $X=-A^2$, $R=R^{(3)}+K_{ij}K^{ij}-K^2+2\nabla_\mu(n^\mu K)-2\nabla_\mu a^\mu$ ⇒ หลัง IBP
  $$\mathcal L=P-QAK+FK+AF_t+f(R^{(3)}+K_{ij}K^{ij}-K^2)-2AKf_t+4AVKf_X+4A^2f_XY+A_4(A^4Y-A^2V^2),\quad F=\int_0^AQ(t,-s^2)ds$$
  ($\sqrt{-g}L_{\rm cov}=\sqrt{-g}\mathcal L+\partial_\mu J^\mu$) — ตรวจเชิงตัวเลข 40 หลักบนเมตริกรบกวนแอมพลิจูดจำกัด: ทุก identity ≤ 9.2e-41 (ตาราง I)
- Taylor ใน $y=X+1$: $P=\sum p_ny^n$, $Q=\sum q_ny^n$, $f=\tfrac12+\sum f_ny^n$ ($p_n,q_n,f_n$ ฟังก์ชันของ $\phi=t$)

| t | R = R₃+KK−K²+2∇(nK)−2∇·a | □φ = −AK−V | φ^μφ_μρφ^ρνφ_ν = A⁴Y−A²V² | (φ^μφ_μνφ^ν)² = A⁴V² | X = −A² | √−g L_cov − (√−g ℒ_unitary + ∂J) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| +0.370 | 4.6e-41 | 5.0e-42 | 1.1e-42 | 4.5e-44 | 9.8e-42 | 0.0e+00 |
| -1.200 | 9.2e-41 | 3.3e-41 | 3.6e-43 | 5.6e-44 | 1.0e-41 | 9.2e-41 |
| +0.050 | 0.0e+00 | 1.4e-42 | 3.6e-43 | 4.5e-44 | 3.0e-42 | 4.6e-41 |
| -0.574 | 2.3e-41 | 1.6e-41 | 2.9e-42 | 2.7e-43 | 1.7e-41 | 0.0e+00 |


### 1.1 Bounce M2a: ฟังก์ชันโคแวเรียนต์แบบปิด

$a=(1+t^2)^{1/4}$, $\tilde\Theta=H+e^{-4t^2/9}/4$, $G_S=F_S=(2t^2+1)/(t^2+1)$ ⇒ $c_s^2=c_T^2=1$; $\mathcal N=2t\tilde\Theta$ (แม่นตรง: $a(1+F_S)=\tfrac{d}{dt}(2ta)$); $\beta_1=-2f_1$, $\tilde\Theta=H(1+2f_1)-q_1$, $p_0=-(2\dot H+3H^2)$, $p_1$ จากสมการพื้นหลังที่สอง, $p_2$ จาก $G_S$ (เชิงเส้นใน $p_2$)

| ฟังก์ชัน (φ = t, y = X+1) | นิพจน์ปิด / ค่า |
|:---|:---|
| p0 | `(t**2 - 4)/(4*(t**2 + 1)**2)` |
| p1 | `(-4*t**4*exp(4*t**2/9) - 9*t**3 - 6*t**2*exp(4*t**2/9) - 9*t + 16*exp(4*t**2/9))*exp(-4*t**2/9)/(8*(t**6 + 3*t**4 + 3*t**2 + 1))` |
| q1 | `(-t**2 - 2*t*exp(4*t**2/9) - 1)*exp(-4*t**2/9)/(4*(t**4 + 2*t**2 + 1))` |
| f1 | `t*(t/(2*(t**2 + 1)) + exp(-4*t**2/9)/4) - 1/2` |
| p2 = P_XX/2 | จาก G_S เป้าหมาย: p2 = Θ̃²[G_S − G_S(p2 = 0)]/4 (นิพจน์เต็มใน JSON) |
| p3 = P_XXX/6 | minimal: 0 ; **tuned:** `P_XXX(phi) = [c0 + c1 (phi - phi_g) + c2 (phi - phi_g)^2] exp(-((phi - phi_g)/sigma)^6)`, σ = 0.5 t_B |
| q0, q2, q3, f2, f3 | 0 |
| A₁ = A₂ = A₃ = A₅ | 0 (c_T = 1, ไม่มี GW decay, degeneracy) ; A₄ = 6 f_X²/f |

| t/t_B | p₀ | p₁ | p₂ | q₁ | f₁ = f_X | A₄ = 6f_X²/f |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| -10.0000 | +2.3527e-03 | -4.9238e-03 | +1.3488e-04 | +4.9015e-04 | -4.9505e-03 | 2.9409e-04 |
| -3.0000 | +1.2500e-02 | -4.4632e-02 | +2.4040e-02 | +1.4542e-02 | -6.3737e-02 | 4.8748e-02 |
| -0.5742 | -5.1892e-01 | +1.0378e+00 | -1.0278e+00 | -3.7597e-18 | -5.0000e-01 | 3.0000e+00 |
| -0.3000 | -8.2274e-01 | +1.7620e+00 | -1.9351e+00 | -9.4113e-02 | -5.3077e-01 | 3.3807e+00 |
| +0.0000 | -1.0000e+00 | +2.0000e+00 | -2.1875e+00 | -2.5000e-01 | -5.0000e-01 | 3.0000e+00 |
| +0.3000 | -8.2274e-01 | +1.2162e+00 | -8.1550e-01 | -3.4662e-01 | -3.8666e-01 | 1.7940e+00 |
| +1.0000 | -1.8750e-01 | -8.6582e-02 | +3.0699e-01 | -2.0515e-01 | -8.9705e-02 | 9.6564e-02 |
| +3.0000 | +1.2500e-02 | -4.5868e-02 | +6.7697e-03 | -1.5458e-02 | -3.6263e-02 | 1.5780e-02 |
| +10.0000 | +2.3527e-03 | -4.9238e-03 | +1.3488e-04 | -4.9015e-04 | -4.9505e-03 | 2.9409e-04 |

| สมการ (Euler–Lagrange ของ action โคแวเรียนต์บน minisuperspace, 40 หลัก, 8 เวลารวม t = 0, t_γ) | minimal | tuned P_XXX |
|:---|:---:|:---:|
| Friedmann (N) | 6.9e-41 | 6.9e-41 |
| a-equation | 9.2e-41 | 9.2e-41 |
| phi-EOM | 3.7e-40 | 3.7e-40 |

| ฟังก์ชัน | t²×ค่า ที่ t → +∞ | t²×ค่า ที่ t → −∞ |
|:---|:---:|:---:|
| p0 | 1/4 | 1/4 |
| p1 | -1/2 | -1/2 |
| p2 | 0 | 0 |
| q1 | 0 | 0 |
| f1 | -1/2 | -1/2 |


### 1.2 แผนที่ EFT (อนุมานจาก action โคแวเรียนต์โดยตรง)

action กำลังสองของ LMNV ถูกสร้างซ้ำแม่นตรง (Euler–Lagrange เหมือนกัน); $\alpha_L=\alpha_T=0$, $\alpha_H+2\beta_1=0$, $\beta_2=-6\beta_1^2$, $\beta_3=-2\beta_1[2(1+\alpha_H)+\beta_1(1+\alpha_T)]$ (residual 0 ทั้งหมด) และสูตร M2a $A_\zeta=2G_S$ กลับคืนมาแม่นตรง

| ฟังก์ชัน EFT | อนุมานจาก action โคแวเรียนต์ (f_n, q_n, p_n: สัมประสิทธิ์ Taylor ใน y) |
|:---|:---|
| α_K | `2*(3*(q1(t) - 4*q2(t))*a(t)*Derivative(a(t), t) + (12*f1(t) + 24*f2(t) + 1)*Derivative(a(t), t)**2 - (-4*a(t)*p2(t) + a(t)*Derivative(q1(t), t) + 12*f1(t)*Derivative(a(t), (t, 2)) - 24*f2(t)*Derivative(a(t), (t, 2)) + Derivative(a(t), (t, 2)))*a(t))/Derivative(a(t), t)**2` |
| α_B | `(-a(t)*q1(t) - 2*a(t)*Derivative(f1(t), t) + 2*f1(t)*Derivative(a(t), t))/Derivative(a(t), t)` |
| α_L | `0` |
| α_T | `0` |
| α_H | `4*f1(t)` |
| β₁ | `-2*f1(t)` |
| β₂ | `-24*f1(t)**2` |
| β₃ | `8*(3*f1(t) + 1)*f1(t)` |


---

## 2. Exact cubic action $S^{(3)}[\tilde\zeta]$

- ADM: $N=1+\delta N$, $N_i=\partial_i\psi$, $h_{ij}=a^2e^{2\zeta}\delta_{ij}$; ตัวแปร degenerate $\zeta=\tilde\zeta+\beta_1\delta N$ ทำให้ $\delta N$ เป็นตัวแปรช่วย; constraint เชิงเส้น (residual 0): $\delta N=\dot{\tilde\zeta}/\tilde\Theta$, $\psi=-(\mathcal N/\tilde\Theta)\tilde\zeta-a^2G_S\partial^{-2}\dot{\tilde\zeta}$ (อันดับสองของ constraint ไม่เข้าที่ระดับ cubic)
- $S^{(3)}=\int dt\,\sum_{\triangle}\tfrac16\sum_{P\in\{0,1\}^3}c_P(t;k_1,k_2,k_3)\prod_a\tilde\zeta^{(P_a)}_{k_a}$ บนสามเหลี่ยมปิด (5362 พจน์ก่อนลดรูป); $\ddot{\tilde\zeta}$ ถูกกำจัดด้วยสมการเชิงเส้น (≡ field redefinition) ⇒ vertex on-shell 8 leg patterns, สร้างโค้ดอัตโนมัติ (`results/M8_cache/M8_vertex_gen.py`)
- **ตรวจไขว้แบบไม่เชิงเส้นอิสระ (ตาราง F):** action โคแวเรียนต์เต็ม ($\sqrt{-g}[P+Q\Box\phi+fR+A_4L_4]$ จาก Christoffel/Riemann ของเมตริก 4 มิติ, mpmath 50 หลัก) บนเมตริกที่สร้างจาก $\tilde\zeta=g(t)\sum_{a}\cos(\mathbf k_a\cdot\mathbf x)$ ($\mathbf k_1+\mathbf k_2+\mathbf k_3=0$) และคำตอบ constraint เชิงเส้น; ส่วน $O(\epsilon^2)$, $O(\epsilon^3)$ ของ $S(\epsilon)$ ด้วย central FD 5 จุด ($h=10^{-6}$) เทียบกับ $S_2[\tilde\zeta]$ จาก $(G_S,F_S)$ และ $S_3$ จาก vertex ที่ยังไม่ลดรูป: หน้าต่าง (1.5, 0.15): $S_2$ 5.9e-16, $S_3$ 1.9e-07, tadpole 4.9e-17; หน้าต่าง (0.2, 0.08) (คร่อม bounce): $S_2$ 1.2e-12, $S_3$ 3.9e-06
- **Ward identity (ตาราง W):** การขยายพิกัด $\mathbf x\to e^{-c}\mathbf x$ ทำให้ $\tilde\zeta$ = const เป็นคำตอบแม่นตรง ⇒ แหล่งกำเนิดเอกพันธ์ของ action cubic ที่ยังไม่ลดรูปต้องหาย: $3c_0-\dot c_1+\ddot c_2=0$ — ผ่านถึง 3.3e-11 (FD ในเวลา) ขณะที่แต่ละพจน์มีขนาด $O(10$–$10^2)$

| หน้าต่าง (t_c, σ) | S₁ (tadpole) | S₂: action โคแวเรียนต์ | S₂: สูตร G_S, F_S | rel. diff | S₃: action โคแวเรียนต์ | S₃: vertex | rel. diff | h ; จุด |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| (1.5, 0.15) | -4.9e-17 | 50.631322287134870 | 50.631322287134840 | 5.9e-16 | 328.43938546785661 | 328.43932445646452 | 1.9e-07 | 1e-06 ; 192×4² |
| (0.2, 0.08) | -3.3e-14 | 25.109716892060031 | 25.109716892029892 | 1.2e-12 | -10721.31725698369 | -10721.35875432033 | 3.9e-06 | 1e-06 ; 192×4² |

| t/t_B | 3c₀ | dc₁/dt | d²c₂/dt² | 3c₀ − ċ₁ + c̈₂ | สัมพัทธ์ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| -5.0 | -1.798005e+01 | -1.829030e+01 | -3.102499e-01 | 1.3e-11 | 7.0e-13 |
| -2.0 | -3.190738e+01 | -4.804038e+01 | -1.613300e+01 | 3.5e-11 | 7.3e-13 |
| -1.0 | -5.653611e+01 | -6.479477e+01 | -8.258652e+00 | -1.2e-10 | 1.8e-12 |
| +0.3 | -9.010723e+01 | -4.919189e+01 | +4.091534e+01 | -3.0e-09 | 3.3e-11 |
| +1.0 | -3.995675e+01 | -1.026487e+02 | -6.269198e+01 | -2.8e-10 | 2.7e-12 |
| +3.0 | -2.276276e+01 | -2.073420e+01 | +2.028562e+00 | 6.0e-12 | 2.6e-13 |
| +8.0 | -1.426915e+01 | -1.430775e+01 | -3.860737e-02 | 2.8e-12 | 2.0e-13 |


---

## 3. Laurent audit ที่ γ-crossing และเงื่อนไขแม่นตรง

### 3.1 แบบจำลอง minimal: pole จริง

ทุกพจน์ของ vertex มี $\tilde\Theta^{-n}$ จาก $\delta N=\dot{\tilde\zeta}/\tilde\Theta$ และ $\zeta=\tilde\zeta+\beta_1\dot{\tilde\zeta}/\tilde\Theta$; ลำดับ pole เฉพาะที่ $-d\ln\lvert c_P\rvert/d\ln\lvert\delta\rvert$ ($\delta=t-t_\gamma$, mpmath 50 หลัก) และ principal part (Cauchy contour):

| leg pattern | equilateral: ลำดับ pole เฉพาะที่ (+δ: 1e-6→1e-9 / 1e-9→1e-12 ; −δ เช่นเดียวกัน) | flattened | folded | scalene | \|c\| ที่ δ = +1e-6, +1e-9, +1e-12 |
|:---|:---:|:---:|:---:|:---:|:---|
| ζ̃ζ̃ζ̃ | -0.0000 / -0.0000 ; 0.0000 / 0.0000 | -0.000 | -0.000 | -0.000 | 18.858363, 18.858341, 18.858341 |
| ζ̃ζ̃ζ̃̇ | 2.0000 / 2.0000 ; 2.0000 / 2.0000 | 2.000 | 2.000 | 2.000 | 1.9341454e+14, 1.9341515e+20, 1.9341515e+26 |
| ζ̃ζ̃̇ζ̃ | 2.0000 / 2.0000 ; 2.0000 / 2.0000 | 2.000 | 2.000 | 2.000 | 1.9341454e+14, 1.9341515e+20, 1.9341515e+26 |
| ζ̃ζ̃̇ζ̃̇ | 3.0000 / 3.0000 ; 3.0000 / 3.0000 | 3.000 | 3.000 | 3.000 | 3.7352836e+19, 3.7352535e+28, 3.7352535e+37 |
| ζ̃̇ζ̃ζ̃ | 2.0000 / 2.0000 ; 2.0000 / 2.0000 | 2.000 | 2.000 | 2.000 | 1.9341454e+14, 1.9341515e+20, 1.9341515e+26 |
| ζ̃̇ζ̃ζ̃̇ | 3.0000 / 3.0000 ; 3.0000 / 3.0000 | 3.000 | 3.000 | 3.000 | 3.7352836e+19, 3.7352535e+28, 3.7352535e+37 |
| ζ̃̇ζ̃̇ζ̃ | 3.0000 / 3.0000 ; 3.0000 / 3.0000 | 3.000 | 3.000 | 3.000 | 3.7352836e+19, 3.7352535e+28, 3.7352535e+37 |
| ζ̃̇ζ̃̇ζ̃̇ | 4.0000 / 4.0000 ; 4.0000 / 4.0000 | 4.000 | 4.000 | 4.000 | 6.423577e+26, 6.4236174e+38, 6.4236174e+50 |

| leg pattern | principal part (Cauchy contour r = 0.08, 96 จุด, equilateral): สัมประสิทธิ์ของ δ⁻¹, δ⁻², δ⁻³, δ⁻⁴, δ⁻⁵ |
|:---|:---|
| ζ̃ζ̃ζ̃ | 3.014126878e-48, -2.331813201e-49, -3.635812646e-50, -1.770831689e-51, -1.932441729e-53 |
| ζ̃ζ̃ζ̃̇ | 619.4910629, -193.4151547, -1.406495655e-46, 8.707714298e-48, 6.318426215e-49 |
| ζ̃ζ̃̇ζ̃ | 619.4910629, -193.4151547, -1.079874899e-46, 6.907718631e-48, 4.799404938e-49 |
| ζ̃ζ̃̇ζ̃̇ | 1490.235756, -300.9781068, -37.35253485, -2.766344885e-47, 3.235019745e-49 |
| ζ̃̇ζ̃ζ̃ | 619.4910629, -193.4151547, -4.159044619e-47, 1.615812945e-47, 5.025215274e-49 |
| ζ̃̇ζ̃ζ̃̇ | 1490.235756, -300.9781068, -37.35253485, -3.974133847e-47, 1.794009788e-48 |
| ζ̃̇ζ̃̇ζ̃ | 1490.235756, -300.9781068, -37.35253485, -3.884685322e-47, 2.022510289e-48 |
| ζ̃̇ζ̃̇ζ̃̇ | -15520.28929, 9587.770218, -4044.828235, 642.3617419, 3.01309675e-48 |


**ลบด้วย total derivative ได้หรือไม่?** ทุก total derivative $\tfrac{d}{dt}[b_P(t)\prod_a\tilde\zeta^{(P_a)}]$ ที่ $b_P=\sum_{j=1}^{4}b_{P,j}\delta^{-j}$ (ลดรูป on-shell) ถูกใช้ใน least squares ร่วมทุก leg pattern: residual ไม่หาย (คอลัมน์ minimal ในตาราง L3) ⇒ **pole จริง** — $f_{\rm NL}$ จาก in-in ไดเวอร์จ (ส่วน 5) และ $\Lambda_{\rm sc}\to0$ (ส่วน 4)

**ข้อสังเกตเชิงเส้น:** $\delta X=2\delta N=2\dot{\tilde\zeta}/\tilde\Theta$ (สเกลาร์เชิง relational ที่ไม่ขึ้นกับ gauge ที่อันดับหนึ่งเพราะ $\bar X=-1$ คงที่) ไดเวอร์จที่ $t_\gamma$ สำหรับ mode ทั่วไป — ตัวแปร $\tilde\zeta$ และ $S_2$ ปกติ แต่ lapse ใน unitary gauge ไม่ปกติ; นี่คือรากของ pole ระดับ cubic ($\delta N^3\sim\tilde\Theta^{-3}$)

### 3.2 ฟังก์ชันอิสระระดับ cubic และเงื่อนไขแม่นตรง

principal parts เป็นฟังก์ชัน affine ของข้อมูลระดับ cubic ($p_3,q_3,f_3$ และ $q_2,f_2$ โดยคง $G_S$ ด้วย $p_2$) ⇒ least squares เป็นปัญหาแม่นตรง (ไม่มีความคลาดจากการทำให้เป็นเชิงเส้น):

| ฟังก์ชันอิสระ (ข้อมูล Taylor อันดับ 0–3 ที่ t_γ) | residual (equilateral) | residual (4 รูปพร้อมกัน) | rank / unknowns / สมการ |
|:---|:---:|:---:|:---:|
| ไม่มี (minimal) | 6.8e-03 | 9.0e-03 | 128 / 128 / 160 |
| p3 | 1.8e-49 | 5.3e-49 | 132 / 132 / 160 |
| p3,q3 | 3.0e-34 | 9.9e-20 | 132 / 136 / 160 |
| p3,q3,f3 | 5.6e-34 | 4.8e-20 | 133 / 140 / 160 |
| p3,q3,f3,q2 | 6.7e-34 | 1.0e-20 | 133 / 144 / 160 |
| p3,q3,f3,q2,f2 | 4.8e-34 | 9.8e-22 | 133 / 148 / 160 |

| ข้อมูล | max \|∂(principal parts)/∂x\| |
|:---|:---:|
| p3^(0) | 1.25e+04 |
| p3^(1) | 7.13e+03 |
| p3^(2) | 2.21e+03 |
| p3^(3) | 8.55e-46 |
| q3^(0) | 1.13e+04 |
| q3^(1) | 1.03e+04 |
| q3^(2) | 3.42e+03 |
| q3^(3) | 8.17e-14 |
| f3^(0) | 6.95e+04 |
| f3^(1) | 4.94e+04 |
| f3^(2) | 1.38e+04 |
| f3^(3) | 2.51e-44 |
| q2^(0) | 2.91e+04 |
| q2^(1) | 2.05e+04 |
| q2^(2) | 8.21e+03 |
| q2^(3) | 2.21e+03 |
| f2^(0) | 1.03e+05 |
| f2^(1) | 2.91e+04 |
| f2^(2) | 6.05e+04 |
| f2^(3) | 6.57e+04 |


- **$P_{XXX}$ เพียงตัวเดียวพอ** (residual 5.3e-49, rank 132/132); เปิดฟังก์ชันอื่นเพิ่มให้ครอบครัวคำตอบที่สมมูล (residual 9.8e-22, rank 133/148) — อนุพันธ์ที่สามของ $p_3$ ไม่มีผล (คอลัมน์เป็นศูนย์) เพราะ $p_3$ เข้าเพียง $48a^3p_3\dot{\tilde\zeta}^3/\tilde\Theta^3$
- **เงื่อนไขแม่นตรง** (40 หลัก) และรูปฟังก์ชันที่ใช้: $p_3(\phi)=[c_0+c_1(\phi-\phi_\gamma)+c_2(\phi-\phi_\gamma)^2]\,e^{-((\phi-\phi_\gamma)/\sigma)^6}$, $\sigma$ = 0.5 (ข้อมูล Taylor ถึงอันดับ 5 แม่นตรง, $p_3\to0$ นอกบริเวณ bounce ⇒ GR recovery คงอยู่; $p_3$ ไม่เข้าพื้นหลังหรือ $S_2$ — residual พื้นหลังของ tuned model 3.7e-40)

| เงื่อนไขแม่นตรง (P_XXX = 6 p3, φ = t) | ค่า (40 หลัก) |
|:---|:---|
| M2a: p3^(0)(t_gamma) | 0.3985143881690756917056618429095836775658 |
| M2a: p3^(1)(t_gamma) | 0.6562109198509482715183375229680194366567 |
| M2a: p3^(2)(t_gamma) | 1.965843466081180184158822493687660618582 |
| M2a: residual ร่วม 4 รูป ; rank | 6.2e-49 ; 131/131 unknowns, 160 สมการ |
| ekpyrotic → DHOST: p3^(0)(t_gamma) | 0.3971830434407228783810327132088219090802 |
| ekpyrotic → DHOST: p3^(1)(t_gamma) | 0.6568196768075473931593373909189960339513 |
| ekpyrotic → DHOST: p3^(2)(t_gamma) | 1.966014444603532027660673763495622503904 |
| ekpyrotic: residual ; max IBP residual ของ regular vertex | 3.0e-49 ; 6.0e-45 |


- **ตรวจซ้ำบนฟังก์ชันจริง (ตาราง L3 คอลัมน์ขวา):** residual หลัง IBP ≤ 1.2e-48 ทุก 5 รูป รวม `scalene-2` (1.2e-48) ซึ่งไม่ได้อยู่ในชุดที่ใช้แก้สมการ ⇒ การยกเลิกเป็นเอกลักษณ์ของ vertex ไม่ใช่ overfitting
- **vertex ที่ regularise:** $V_{\rm reg}=V-D[b\,w]$, $w=e^{-(\delta/0.3)^6}$ (ไม่เปลี่ยน principal part; total derivative ไม่เปลี่ยนพลวัต): $\max_P\lvert V_{\rm reg}\rvert$ อยู่ใน 1.407572e+04–1.408965e+04 ที่ $\delta$ = ±1e-3…±1e-6 (ตาราง L7) — ปกติที่ $t_\gamma$ (IBP residual ของทุก 40 สามเหลี่ยมที่ใช้ ≤ 1.1e-41)

| leg pattern (tuned, ก่อน IBP) | ลำดับ pole เฉพาะที่ equilateral (+δ ; −δ) |
|:---|:---:|
| ζ̃ζ̃ζ̃ | -0.000 ; 0.000 |
| ζ̃ζ̃ζ̃̇ | 2.000 ; 2.000 |
| ζ̃ζ̃̇ζ̃ | 2.000 ; 2.000 |
| ζ̃ζ̃̇ζ̃̇ | 3.000 ; 3.000 |
| ζ̃̇ζ̃ζ̃ | 2.000 ; 2.000 |
| ζ̃̇ζ̃ζ̃̇ | 3.000 ; 3.000 |
| ζ̃̇ζ̃̇ζ̃ | 3.000 ; 3.000 |
| ζ̃̇ζ̃̇ζ̃̇ | 4.000 ; 4.000 |

| รูปสามเหลี่ยม (\|k₁\|,\|k₂\|,\|k₃\|) | minimal: residual หลัง IBP เหมาะที่สุด | ขนาด principal part | tuned P_XXX: residual หลัง IBP |
|:---|:---:|:---:|:---:|
| equilateral (1, 1, 1) | 6.80e-03 | 1.55e+04 | 8.8e-49 |
| flattened (1, 0.502, 0.502) | 6.09e-03 | 1.57e+04 | 6.0e-49 |
| folded (1, 1, 2) | 9.24e-03 | 1.52e+04 | 6.8e-49 |
| scalene (1, 1.36, 1.91) | 8.35e-03 | 1.53e+04 | 7.9e-49 |
| scalene-2 (1.1, 1.08, 0.61) | 6.71e-03 | 1.55e+04 | 1.2e-48 (ไม่ได้ใช้ในการ tune) |

| รูป | δ = +1e-3 | δ = +1e-4 | δ = +1e-5 | δ = +1e-6 | δ = -1e-3 | δ = -1e-4 | δ = -1e-5 | δ = -1e-6 |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| equilateral: max_P \|V_reg\| | 1.407572e+04 | 1.408289e+04 | 1.408353e+04 | 1.408359e+04 | 1.408965e+04 | 1.408429e+04 | 1.408367e+04 | 1.408361e+04 |
| squeezed: max_P \|V_reg\| | 1.426168e+04 | 1.426900e+04 | 1.426965e+04 | 1.426971e+04 | 1.427592e+04 | 1.427042e+04 | 1.426979e+04 | 1.426972e+04 |


---

## 4. Strong coupling: $\Lambda_a(t)$, $\Lambda_{\rm sc}(t)$ และหน้าต่าง $E_B$

- canonical $\zeta_c=\sqrt{2G_S}\,M\tilde\zeta$; สัมประสิทธิ์ $c_P(t;\lambda\mathbf k)=\sum_dc_{P,d}\lambda^d$ (fit บน 7 ค่า $\lambda$, 5 รูป) ⇒ ตัวดำเนินการ $(P,d)$ มีอนุพันธ์ $n=\#\text{dots}+d$, $g_{P,d}=\tfrac{\lvert c_{P,d}\rvert}{6}a^{d-3}(2G_S)^{-3/2}\mu^{-1}$ (หน่วย $H_B$), $\Lambda_{P,d}=g^{-1/(n-1)}$ (power counting, $L_3/L_2\sim1$ ที่ $\omega\sim\Lambda$), และแบบ partial wave 2→2 ($\lvert a_0\rvert\le\tfrac12$): $\Lambda_{\rm pw}=(16\pi)^{1/(2(n-1))}\Lambda$; $\Lambda_{\rm sc}(t)=\min_{P,d}\Lambda_{P,d}$ บน $t\in[-10,10]t_B$ (2001 จุด + จุดใกล้ $t_\gamma$ ใน mpmath)
- $T_b=(30/\pi^2g_*)^{1/4}E_B$ ($g_*=106.75$); เกณฑ์: (1) $\min_t\Lambda_{\rm sc}\ge10H_B$, (2) $T_b<\Lambda_{\rm sc}$

**minimal:** $\Lambda_{\rm sc}\to0$ ที่ $t_\gamma$ ทุก $E_B$ (ค่าในตาราง = ค่าต่ำสุดบนกริด) ⇒ ไม่ผ่านทุก $E_B$; บริเวณปกติ $\lvert t-t_\gamma\rvert>0.3$: $\min\Lambda_{\rm sc}/H_B$ = 2.46 ที่ $E_B$ = 1e16 GeV

| E_B [GeV] | μ = M/H_B | min_t Λ_sc/H_B (minimal) | t ที่ min | ตัวดำเนินการ | Λ_sc/H_B ที่ t = 0 | Λ_sc/H_B ที่จุดกริดใกล้ t_γ ที่สุด | partial-wave min | T_b/H_B | min Λ_sc/T_b | ≥ 10 H_B | T_b < Λ_sc |
|:---:|:---:|:---:|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+13 | 5.14e+10 | 4.84e-04 | -0.57434 | ζ̃̇ζ̃̇ζ̃̇ · k^0 | 9.65e+02 | 4.84e-04 | 1.29e-03 | 8.66e+04 | 5.59e-09 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1e+14 | 5.14e+08 | 4.84e-05 | -0.57434 | ζ̃̇ζ̃̇ζ̃̇ · k^0 | 3.24e+02 | 4.84e-05 | 1.29e-04 | 8.66e+03 | 5.59e-09 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1e+15 | 5.14e+06 | 5.41e-07 | -0.57434 | ζ̃̇ζ̃̇ζ̃ · k^0 | 6.98e+01 | 5.41e-07 | 3.84e-06 | 8.66e+02 | 6.25e-10 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1e+16 | 5.14e+04 | 5.41e-09 | -0.57434 | ζ̃̇ζ̃̇ζ̃ · k^0 | 1.50e+01 | 5.41e-09 | 3.84e-08 | 8.66e+01 | 6.25e-11 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1e+17 | 5.14e+02 | 5.41e-11 | -0.57434 | ζ̃̇ζ̃̇ζ̃ · k^0 | 2.37e+00 | 5.41e-11 | 3.84e-10 | 8.66e+00 | 6.25e-12 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1e+18 | 5.14e+00 | 5.41e-13 | -0.57434 | ζ̃̇ζ̃̇ζ̃ · k^0 | 2.37e-01 | 5.41e-13 | 3.84e-12 | 8.66e-01 | 6.25e-13 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1.09e+18 | 4.32e+00 | 4.56e-13 | -0.57434 | ζ̃̇ζ̃̇ζ̃ · k^0 | 2.17e-01 | 4.56e-13 | 3.23e-12 | 7.95e-01 | 5.73e-13 | **ไม่ผ่าน** | **ไม่ผ่าน** |


**tuned $P_{XXX}$ (vertex regularise):**

| E_B [GeV] | μ = M/H_B | min_t Λ_sc/H_B (tuned P_XXX) | t ที่ min | ตัวดำเนินการ | Λ_sc/H_B ที่ t = 0 | Λ_sc/H_B ที่จุดกริดใกล้ t_γ ที่สุด | partial-wave min | T_b/H_B | min Λ_sc/T_b | ≥ 10 H_B | T_b < Λ_sc |
|:---:|:---:|:---:|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+13 | 5.14e+10 | 1.32e+02 | -0.91000 | ζ̃̇ζ̃ζ̃ · k^4 | 9.95e+02 | 1.72e+02 | 1.87e+02 | 8.66e+04 | 1.52e-03 | ผ่าน | **ไม่ผ่าน** |
| 1e+14 | 5.14e+08 | 4.18e+01 | -0.91000 | ζ̃̇ζ̃ζ̃ · k^4 | 3.24e+02 | 5.44e+01 | 6.82e+01 | 8.66e+03 | 4.82e-03 | ผ่าน | **ไม่ผ่าน** |
| 1e+15 | 5.14e+06 | 1.26e+01 | -0.93000 | ζ̃̇ζ̃̇ζ̃ · k^2 | 6.98e+01 | 1.72e+01 | 2.16e+01 | 8.66e+02 | 1.45e-02 | ผ่าน | **ไม่ผ่าน** |
| 1e+16 | 5.14e+04 | 2.71e+00 | -0.93000 | ζ̃̇ζ̃̇ζ̃ · k^2 | 1.50e+01 | 4.21e+00 | 5.21e+00 | 8.66e+01 | 3.13e-02 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1e+17 | 5.14e+02 | 3.86e-01 | -0.96000 | ζ̃̇ζ̃̇ζ̃̇ · k^0 | 2.68e+00 | 9.06e-01 | 1.03e+00 | 8.66e+00 | 4.45e-02 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1e+18 | 5.14e+00 | 1.58e-02 | -0.83000 | ζ̃̇ζ̃ζ̃̇ · k^0 | 2.68e-01 | 1.01e-01 | 1.03e-01 | 8.66e-01 | 1.83e-02 | **ไม่ผ่าน** | **ไม่ผ่าน** |
| 1.09e+18 | 4.32e+00 | 1.33e-02 | -0.83000 | ζ̃̇ζ̃ζ̃̇ · k^0 | 2.46e-01 | 9.30e-02 | 9.43e-02 | 7.95e-01 | 1.68e-02 | **ไม่ผ่าน** | **ไม่ผ่าน** |

| ตัวดำเนินการ (leg pattern · k^d) | n = #∂ | max_t g·μ (tuned) | g·μ ที่ t = 0 (tuned) | max_t g·μ บนกริด (minimal) |
|:---|:---:|:---:|:---:|:---:|
| ζ̃̇ζ̃̇ζ̃̇ · k^0 | 3 | 3.45e+03 | 7.14e+01 | 2.19e+17 |
| ζ̃̇ζ̃̇ζ̃ · k^2 | 4 | 2.57e+03 | 1.51e+01 | 3.79e+13 |
| ζ̃̇ζ̃ζ̃̇ · k^2 | 4 | 6.44e+02 | 3.78e+00 | 9.50e+12 |
| ζ̃ζ̃̇ζ̃̇ · k^2 | 4 | 6.42e+02 | 3.77e+00 | 9.47e+12 |
| ζ̃̇ζ̃ζ̃̇ · k^0 | 2 | 3.24e+02 | 3.95e+00 | 9.49e+12 |
| ζ̃ζ̃̇ζ̃̇ · k^0 | 2 | 3.24e+02 | 3.95e+00 | 9.49e+12 |
| ζ̃̇ζ̃̇ζ̃ · k^0 | 2 | 3.24e+02 | 3.95e+00 | 9.49e+12 |
| ζ̃̇ζ̃ζ̃ · k^2 | 3 | 3.06e+02 | 4.24e+01 | 2.37e+09 |
| ζ̃ζ̃̇ζ̃ · k^2 | 3 | 3.06e+02 | 4.24e+01 | 2.37e+09 |
| ζ̃̇ζ̃ζ̃ · k^4 | 5 | 1.69e+02 | 2.66e-12 | 8.65e+08 |
| ζ̃ζ̃̇ζ̃ · k^4 | 5 | 1.69e+02 | 2.91e-12 | 8.65e+08 |
| ζ̃̇ζ̃̇ζ̃̇ · k^2 | 5 | 1.26e+02 | 7.88e-12 | 6.49e+08 |
| ζ̃ζ̃ζ̃̇ · k^2 | 3 | 1.22e+02 | 1.70e+01 | 9.50e+08 |
| ζ̃ζ̃ζ̃̇ · k^4 | 5 | 1.06e+02 | 1.44e-12 | 2.17e+08 |

| E_B [GeV] | min Λ_sc/H_B กริด 1× (tuned) | กริด 2× (tuned) | rel. diff | min Λ_sc/H_B กริด 1× (minimal) | กริด 2× (minimal) |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+13 | 1.3211e+02 | 1.2722e+02 | 3.7e-02 | 4.839e-04 | 1.089e-03 |
| 1e+14 | 4.1775e+01 | 4.1767e+01 | 1.9e-04 | 4.839e-05 | 1.089e-04 |
| 1e+15 | 1.2596e+01 | 1.2592e+01 | 3.2e-04 | 5.413e-07 | 1.827e-06 |
| 1e+16 | 2.7138e+00 | 2.7129e+00 | 3.2e-04 | 5.413e-09 | 1.827e-08 |
| 1e+17 | 3.8584e-01 | 3.8565e-01 | 5.0e-04 | 5.413e-11 | 1.827e-10 |
| 1e+18 | 1.5829e-02 | 1.5829e-02 | 0.0e+00 | 5.413e-13 | 1.827e-12 |
| 1.09e+18 | 1.3323e-02 | 1.3323e-02 | 0.0e+00 | 4.556e-13 | 1.538e-12 |


**หน้าต่าง $E_B$ (ตาราง S5):** เกณฑ์ (1) ในบริเวณ bounce ($\lvert t\rvert\le2t_B$) ผ่านเมื่อ $E_B\lesssim$ 1.44e+15 GeV (M2a; interpolation log-log ระหว่างจุดสแกน, ตัวดำเนินการเดียวกันที่ทั้งสองปลาย; ทั้งกริด $[-10,10]t_B$ ให้ 1.41e+15 GeV) และ 1.44e+15 GeV บนพื้นหลัง ekpyrotic; จุดอ่อนที่สุดอยู่ที่ $t\approx$ -0.930 $t_B$ ($\lvert t-t_\gamma\rvert\approx0.35t_B$) ไม่ใช่ที่ $t_\gamma$ เอง ($\Lambda_{\rm sc}(t_\gamma)/H_B$ = 1.72e+01 ที่ $E_B$ = 1e15). ที่เวลาเดียวกัน minimal model (ไม่มี $P_{XXX}$) ให้ 1.14e+01 แทน 1.26e+01 ⇒ รูปการขยาย $P_{XXX}$ นอก $\phi_\gamma$ เปลี่ยน $E_{B,\max}$ เพียง ~15% (1.22e+15 vs 1.41e+15 GeV). นอกบริเวณ bounce เกณฑ์ที่เหมาะคือเทียบกับอัตราขยายท้องถิ่น: $\min\Lambda_{\rm sc}/\lvert H(t)\rvert$ = 2.86e+01 (M2a) / 2.95e+01 (ekpyrotic) ที่ $E_B$ = 1e16 GeV ⇒ นอกบริเวณ bounce ผ่านเกณฑ์ (≥ 10) แม้ที่ $E_B$ = 1e16 GeV — ข้อจำกัดทั้งหมดมาจากบริเวณ bounce. เกณฑ์ (2) **ไม่ผ่านที่ $E_B$ ใด** ($T_b/H_B\propto\mu^{1/2}$ โตเร็วกว่า $\Lambda_{\rm sc}/H_B\propto\mu^{1/(n-1)}$, $n\ge3$) ⇒ ต้องเป็น bounce ที่ไม่มีพลาสมาร้อนระดับ $T_b$ และ reheat หลัง bounce ที่ $T_{\rm rh}\le\Lambda_{\rm sc}$ — ถ้าช่วงระหว่าง bounce กับ reheating เป็นแบบ $w=0$ ความถี่สเกล bounce วันนี้ลดจาก 2.18e+07 Hz เป็น 5.31e+06 Hz และ $\Omega_{\rm GW}$ ถูกเจือจาง ×3.55e-03 (ที่ $E_B$ = 1e15 GeV); $k_B=a_BH_B$ เองไม่เปลี่ยน

| E_B [GeV] | H_B [GeV] | Λ_sc,min [GeV] (tuned) | T_b [GeV] | T_b/Λ_sc | T_rh,max = min(T_b, Λ_sc) [GeV] | T_rh,max/T_EW | สถานะ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---|
| 1e+13 | 4.74e+07 | 6.26e+09 | 4.11e+12 | 6.56e+02 | 6.26e+09 | 3.93e+07 | Λ_sc ≥ 10 H_B ผ่าน; ต้อง reheat หลัง bounce ที่ T_rh < Λ_sc |
| 1e+14 | 4.74e+09 | 1.98e+11 | 4.11e+13 | 2.07e+02 | 1.98e+11 | 1.24e+09 | Λ_sc ≥ 10 H_B ผ่าน; ต้อง reheat หลัง bounce ที่ T_rh < Λ_sc |
| 1e+15 | 4.74e+11 | 5.97e+12 | 4.11e+14 | 6.88e+01 | 5.97e+12 | 3.74e+10 | Λ_sc ≥ 10 H_B ผ่าน; ต้อง reheat หลัง bounce ที่ T_rh < Λ_sc |
| 1e+16 | 4.74e+13 | 1.29e+14 | 4.11e+15 | 3.19e+01 | 1.29e+14 | 8.07e+11 | **ไม่ผ่าน Λ_sc ≥ 10 H_B** |
| 1e+17 | 4.74e+15 | 1.83e+15 | 4.11e+16 | 2.25e+01 | 1.83e+15 | 1.15e+13 | **ไม่ผ่าน Λ_sc ≥ 10 H_B** |
| 1e+18 | 4.74e+17 | 7.51e+15 | 4.11e+17 | 5.47e+01 | 7.51e+15 | 4.71e+13 | **ไม่ผ่าน Λ_sc ≥ 10 H_B** |
| 1.09e+18 | 5.63e+17 | 7.51e+15 | 4.48e+17 | 5.97e+01 | 7.51e+15 | 4.71e+13 | **ไม่ผ่าน Λ_sc ≥ 10 H_B** |


**การรบกวนสเกลาร์ที่ $k_B$:** $\max_k\mu^2P_\zeta$ = 1.013e-02 (ที่ $k/k_B$ = 4) ⇒ $P_\zeta(k_B)=\hat P/\mu^2\ll1$ ทุก $E_B$ ในหน้าต่าง

| k/k_B | μ²P_ζ (vacuum, t_e = 10 t_B) | Wronskian |
|:---:|:---:|:---:|
| 0.25 | 1.8235e-03 | 1.0000000000 |
| 0.5 | 2.2258e-04 | 1.0000000000 |
| 1.0 | 1.1245e-03 | 1.0000000000 |
| 2.0 | 3.4122e-03 | 1.0000000000 |
| 4.0 | 1.0127e-02 | 1.0000000000 |


---

## 5. In-in bispectrum และ Ekpyrotic → DHOST → รังสี

- tree level: $B=-2\,{\rm Im}\big[\prod_au_{k_a}(t_e)\int dt\,V(t;u^*,\dot u^*)\big]$, $f_{\rm NL}=\tfrac56B/(P_1P_2+P_2P_3+P_3P_1)$ ($f_{\rm NL}$ ไม่ขึ้นกับ $\mu$ ที่ tree level); mode functions DOP853 จาก vacuum ใต้ขอบฟ้า ($t_i=-60t_B$, damping แบบ $i\epsilon$), composite Gauss–Legendre, ตรวจด้วย Radau และกริด 2×
- **minimal (ตาราง B1):** ตัดช่วง $\lvert t-t_\gamma\rvert<\delta$ ออก ⇒ $f_{\rm NL}\simeq C\,(t_B/\delta)^p$ ด้วย $p$ = 3.0000 / 3.0000 / 3.0000 และ $C$ = -1.0039e+02 / +7.2829e+00 / -1.4502e+02 (equilateral / squeezed / folded); ลู่เข้าเชิงตัวเลข (กริด 2× 1.5e-11, Radau 9.1e-13) — **ไดเวอร์จจริง ไม่ใช่ artefact**
- **super-horizon แบบคลาสสิก (สเกล CMB, ตาราง B2):** สัมประสิทธิ์ของ $\delta^{-3}$ สเกลเป็น $C(\kappa)\propto\kappa^{\,4.55}$ ($\kappa=k/k_B$) สอดคล้องกับ Ward identity ⇒ ส่วนของ bounce ต่อ $f_{\rm NL}$ บนสเกล CMB ($\kappa\sim e^{-50}$) ไม่มีนัยเชิงสังเกต **แต่** ใน minimal model สัมประสิทธิ์ไดเวอร์จ (ทฤษฎีไม่ถูกนิยาม)
- **tuned (ตาราง B3):** integrate ทะลุ $t_\gamma$ ได้โดยตรง: $f_{\rm NL}(k_B)$ = -5.3988e+02 / +5.3213e+01 / -5.1744e+02; กริด 2× 2.4e-10, Radau 2.3e-13. ค่าสัมบูรณ์ที่ $t_e$ = 10 $t_B$ ยังไม่รวมพจน์ขอบเขตจาก field redefinition (ส่วน 8) — ใช้เป็นตัวชี้ว่าจำกัดและเป็นระดับ perturbative ($f_{\rm NL}\sqrt{P_\zeta}\ll1$)

| รูป (k ~ k_B) | δ = 0.1 | δ = 0.03 | δ = 0.01 | δ = 0.003 | δ = 0.001 | δ = 0.0003 | δ = 0.0001 | p | C (f_NL ≈ C (t_B/δ)^p) |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| equilateral (1, 1, 1) | -1.19e+05 | -3.78e+06 | -1.01e+08 | -3.72e+09 | -1.00e+11 | -3.72e+12 | -1.00e+14 | 3.0000 | -1.0039e+02 |
| squeezed (1, 1, 0.05) | 9.13e+03 | 2.76e+05 | 7.30e+06 | 2.70e+08 | 7.28e+09 | 2.70e+11 | 7.28e+12 | 3.0000 | +7.2829e+00 |
| folded (1, 1, 2) | -1.71e+05 | -5.46e+06 | -1.45e+08 | -5.37e+09 | -1.45e+11 | -5.37e+12 | -1.45e+14 | 3.0000 | -1.4502e+02 |

| κ = k/k_B (classical super-horizon, equilateral) | f_NL ที่ δ = 1e-2 | δ = 1e-4 | p | C(κ) ของ δ⁻³ |
|:---:|:---:|:---:|:---:|:---:|
| 0.1 | -1.53e+07 | -1.54e+13 | 3.000 | -1.535e+01 |
| 0.03 | -1.05e+06 | -1.06e+12 | 3.000 | -1.058e+00 |
| 0.01 | -7.12e+03 | -7.17e+09 | 3.000 | -7.171e-03 |

| รูป (k ~ k_B), tuned | f_NL (DOP853, กริด 1×) | กริด 2× | Radau | rel. diff (2× ; Radau) | Wronskian |
|:---|:---:|:---:|:---:|:---:|:---:|
| equilateral | -5.398821e+02 | -5.398821e+02 | -5.398821e+02 | 2.4e-10 ; 2.3e-13 | 6.4e-13 |
| squeezed | +5.321267e+01 | +5.321267e+01 | ไม่ได้รัน | 1.5e-10 ; — | 6.4e-13 |
| folded | -5.174384e+02 | -5.174384e+02 | ไม่ได้รัน | 1.4e-10 ; — | 1.2e-12 |


**Ekpyrotic → DHOST Ia bounce → รังสี (ตาราง K):** $H=ts(t)/[2(1+t^2)]$, $s=\tfrac58+\tfrac38\tanh(t+4)$ ⇒ $w$ = 4.3333 → 0.3333; $W=a\mathcal N/\tilde\Theta=2ta/s$ ⇒ $G_S=F_S$ ($c_s^2=c_T^2=1$) min = 1.0005 > 0; $t_\gamma$ = -0.57480965625; เงื่อนไข $P_{XXX}$ บนพื้นหลังนี้: 0.3971830434…, 0.6568196768…, 1.9660144446… (residual 3.0e-49; IBP residual ของ regular vertex 6.0e-45); $\min_t\Lambda_{\rm sc}/H_B$ = 2.80e+01 / 2.71e+00 / 1.59e-02 ที่ $E_B$ = 1e14 / 1e16 / 1e18 GeV ⇒ $E_{B,\max}$ = 7.82e+14 GeV; transfer ของ $\tilde\zeta$: $\lvert T-1\rvert\le$ 7.3e+00 (DOP853 − Radau ≤ 1.2e-11); สนาม entropic $\chi$ (tachyonic ekpyrotic, $\kappa$ fit ให้ $n_s$ ของ P-ACT-LB): $n_s$ 0.97430 → 0.97430 หลัง bounce (Radau 0.97430, เลื่อน -1.7e-06, Wronskian 8.4e-04); C2: $f_{\rm NL}^{\rm local}=$ `-5*r/6 - 5/3 + 5/(4*r)` → -1.2500 ที่ $r\to1$

| ปริมาณ | ค่า |
|:---|:---:|
| w เฟสต้น (ekpyrotic, c = 4) / เฟสปลาย (รังสี) | 4.3333 / 0.3333 |
| min G_S = min F_S (c_s² = c_T² = 1 ทุก t) | 1.0005 |
| t_γ ; 𝒩(t_γ) | -0.57480965625 ; 3.2e-17 |
| tuned P_XXX: min_t Λ_sc/H_B ที่ E_B = 1e+14 GeV (t, ตัวดำเนินการ) | 2.80e+01 (-10.0000, ζ̃̇ζ̃ζ̃ · k^4) |
| tuned P_XXX: min_t Λ_sc/H_B ที่ E_B = 1e+16 GeV (t, ตัวดำเนินการ) | 2.71e+00 (-0.9250, ζ̃̇ζ̃̇ζ̃ · k^2) |
| tuned P_XXX: min_t Λ_sc/H_B ที่ E_B = 1e+18 GeV (t, ตัวดำเนินการ) | 1.59e-02 (-0.8250, ζ̃̇ζ̃ζ̃̇ · k^0) |
| ζ̃ transfer k/k_B = 0.001: T − 1 (DOP853 ; Radau), Wronskian | -9.211e-04 ; -9.211e-04, 3.3e-16 |
| ζ̃ transfer k/k_B = 0.01: T − 1 (DOP853 ; Radau), Wronskian | -9.191e-02 ; -9.191e-02, 1.6e-15 |
| ζ̃ transfer k/k_B = 0.1: T − 1 (DOP853 ; Radau), Wronskian | -7.343e+00 ; -7.343e+00, 8.0e-14 |
| χ entropic: κ (n_s เป้า 0.9743) | 1.65464 |
| n_s ก่อน bounce / หลัง bounce (DOP853) / หลัง (Radau) | 0.97430 / 0.97430 / 0.97430 |
| Wronskian χ (max dev) | 8.4e-04 |
| tensor (ตัวแก้ M7): I₃ = ∫x³n_x dx ; max Wronskian rel. | 9.5478e-02 ; 1.6e-11 |
| Ω_GW h² (E_B = 1e+14 GeV) | 7.89e-25 |
| Ω_GW h² (E_B = 1e+15 GeV) | 7.89e-21 |
| Ω_GW h² (E_B = 1e+16 GeV) | 7.89e-17 |
| Ω_GW h² (E_B = 1e+17 GeV) | 7.89e-13 |
| Ω_GW h² (E_B = 1e+18 GeV) | 7.89e-09 |
| C2 sudden decay (δN อันดับสอง, SymPy): f_NL^local(r) ; r → 1 | `-5*r/6 - 5/3 + 5/(4*r)` ; -1.2500 |


---

## 6. Observational scorecard (2026)

| หมวด | ปริมาณ | คำทำนาย | ค่าสังเกต / เกณฑ์ | z | สถานะ | หมายเหตุ |
|:---|:---|:---:|:---:|:---:|:---:|:---|
| GW170817 | c_T - 1 | 0 | (-3e-15, +7e-16) | — | **PASS** | A1 = A2 = 0 => c_T^2 = f/(f - A1 X) = 1 identically (all t, all X) |
| GW170817 | alpha_H + 2 beta_1 (GW decay) | 0 | = 0 required | — | **PASS** | A3 = 0 (derived EFT map, residual 0) |
| PPN/WEP | |beta_1(t_0)| (E_B=1e+14) | 1.02e-103 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | **PASS** | M2a DHOST functions decay as (t_B/t)^2 (P_XXX tuning term ~ exp(-(t/0.5 t_B)^6)); upper bound on any PPN/WEP deviation |
| strong coupling | minimal: min_t Lambda_sc/H_B (E_B=1e+14) | 4.84e-05 | >= 10 (t = 0 and t_gamma) | — | **FALSIFIED** | genuine t_gamma poles: Lambda_sc -> 0 as |t - t_gamma| -> 0 (grid minimum at t = -0.57434) |
| strong coupling | tuned P_XXX: min_t Lambda_sc/H_B (E_B=1e+14) | 41.775 | >= 10 | — | **PASS** | at t = -0.9100 (((1, 0, 0), 4)); Lambda(t=0)/H_B = 324, Lambda(t_gamma)/H_B = 54.4 |
| strong coupling | tuned: T_b/Lambda_sc (E_B=1e+14) | 207.39 | < 1 (else reheat after bounce) | — | **CONDITIONAL** | T_b = 4.11e+13 GeV, Lambda_min = 1.98e+11 GeV; T_rh <= 1.98e+11 GeV |
| KZ/non-identical | T_rh,max/T_c(EW) (E_B=1e+14) | 1.24e+09 | >> 4 | — | **PASS** | T_rh,max/(4 v_PTA,max) = 7.19e-04 (high-scale PT with v <= 6.89e13 GeV restored iff > 1) |
| BBN/N_eff | Omega_GW h^2 exact (E_B=1e+14) | 7.89e-25 | <= 1.232e-6 | — | **PASS** | dN_eff = 1.41e-19; z(Planck) = +0.32, z(P-ACT) = +1.42 (SM 3.044 itself gives +1.42 vs P-ACT) |
| PPN/WEP | |beta_1(t_0)| (E_B=1e+15) | 1.02e-107 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | **PASS** | M2a DHOST functions decay as (t_B/t)^2 (P_XXX tuning term ~ exp(-(t/0.5 t_B)^6)); upper bound on any PPN/WEP deviation |
| strong coupling | minimal: min_t Lambda_sc/H_B (E_B=1e+15) | 5.41e-07 | >= 10 (t = 0 and t_gamma) | — | **FALSIFIED** | genuine t_gamma poles: Lambda_sc -> 0 as |t - t_gamma| -> 0 (grid minimum at t = -0.57434) |
| strong coupling | tuned P_XXX: min_t Lambda_sc/H_B (E_B=1e+15) | 12.596 | >= 10 | — | **PASS** | at t = -0.9300 (((1, 1, 0), 2)); Lambda(t=0)/H_B = 69.8, Lambda(t_gamma)/H_B = 17.2 |
| strong coupling | tuned: T_b/Lambda_sc (E_B=1e+15) | 68.778 | < 1 (else reheat after bounce) | — | **CONDITIONAL** | T_b = 4.11e+14 GeV, Lambda_min = 5.97e+12 GeV; T_rh <= 5.97e+12 GeV |
| KZ/non-identical | T_rh,max/T_c(EW) (E_B=1e+15) | 3.74e+10 | >> 4 | — | **PASS** | T_rh,max/(4 v_PTA,max) = 2.17e-02 (high-scale PT with v <= 6.89e13 GeV restored iff > 1) |
| BBN/N_eff | Omega_GW h^2 exact (E_B=1e+15) | 7.89e-21 | <= 1.232e-6 | — | **PASS** | dN_eff = 1.41e-15; z(Planck) = +0.32, z(P-ACT) = +1.42 (SM 3.044 itself gives +1.42 vs P-ACT) |
| PPN/WEP | |beta_1(t_0)| (E_B=1e+16) | 1.02e-111 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | **PASS** | M2a DHOST functions decay as (t_B/t)^2 (P_XXX tuning term ~ exp(-(t/0.5 t_B)^6)); upper bound on any PPN/WEP deviation |
| strong coupling | minimal: min_t Lambda_sc/H_B (E_B=1e+16) | 5.41e-09 | >= 10 (t = 0 and t_gamma) | — | **FALSIFIED** | genuine t_gamma poles: Lambda_sc -> 0 as |t - t_gamma| -> 0 (grid minimum at t = -0.57434) |
| strong coupling | tuned P_XXX: min_t Lambda_sc/H_B (E_B=1e+16) | 2.7138 | >= 10 | — | **FALSIFIED** | at t = -0.9300 (((1, 1, 0), 2)); Lambda(t=0)/H_B = 15, Lambda(t_gamma)/H_B = 4.21 |
| strong coupling | tuned: T_b/Lambda_sc (E_B=1e+16) | 31.924 | < 1 (else reheat after bounce) | — | **CONDITIONAL** | T_b = 4.11e+15 GeV, Lambda_min = 1.29e+14 GeV; T_rh <= 1.29e+14 GeV |
| KZ/non-identical | T_rh,max/T_c(EW) (E_B=1e+16) | 8.07e+11 | >> 4 | — | **PASS** | T_rh,max/(4 v_PTA,max) = 4.67e-01 (high-scale PT with v <= 6.89e13 GeV restored iff > 1) |
| BBN/N_eff | Omega_GW h^2 exact (E_B=1e+16) | 7.89e-17 | <= 1.232e-6 | — | **PASS** | dN_eff = 1.41e-11; z(Planck) = +0.32, z(P-ACT) = +1.42 (SM 3.044 itself gives +1.42 vs P-ACT) |
| PPN/WEP | |beta_1(t_0)| (E_B=1e+17) | 1.02e-115 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | **PASS** | M2a DHOST functions decay as (t_B/t)^2 (P_XXX tuning term ~ exp(-(t/0.5 t_B)^6)); upper bound on any PPN/WEP deviation |
| strong coupling | minimal: min_t Lambda_sc/H_B (E_B=1e+17) | 5.41e-11 | >= 10 (t = 0 and t_gamma) | — | **FALSIFIED** | genuine t_gamma poles: Lambda_sc -> 0 as |t - t_gamma| -> 0 (grid minimum at t = -0.57434) |
| strong coupling | tuned P_XXX: min_t Lambda_sc/H_B (E_B=1e+17) | 0.38584 | >= 10 | — | **FALSIFIED** | at t = -0.9600 (((1, 1, 1), 0)); Lambda(t=0)/H_B = 2.68, Lambda(t_gamma)/H_B = 0.906 |
| strong coupling | tuned: T_b/Lambda_sc (E_B=1e+17) | 22.454 | < 1 (else reheat after bounce) | — | **CONDITIONAL** | T_b = 4.11e+16 GeV, Lambda_min = 1.83e+15 GeV; T_rh <= 1.83e+15 GeV |
| KZ/non-identical | T_rh,max/T_c(EW) (E_B=1e+17) | 1.15e+13 | >> 4 | — | **PASS** | T_rh,max/(4 v_PTA,max) = 6.64e+00 (high-scale PT with v <= 6.89e13 GeV restored iff > 1) |
| BBN/N_eff | Omega_GW h^2 exact (E_B=1e+17) | 7.89e-13 | <= 1.232e-6 | — | **PASS** | dN_eff = 1.41e-07; z(Planck) = +0.32, z(P-ACT) = +1.42 (SM 3.044 itself gives +1.42 vs P-ACT) |
| PPN/WEP | |beta_1(t_0)| (E_B=1e+18) | 1.02e-119 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | **PASS** | M2a DHOST functions decay as (t_B/t)^2 (P_XXX tuning term ~ exp(-(t/0.5 t_B)^6)); upper bound on any PPN/WEP deviation |
| strong coupling | minimal: min_t Lambda_sc/H_B (E_B=1e+18) | 5.41e-13 | >= 10 (t = 0 and t_gamma) | — | **FALSIFIED** | genuine t_gamma poles: Lambda_sc -> 0 as |t - t_gamma| -> 0 (grid minimum at t = -0.57434) |
| strong coupling | tuned P_XXX: min_t Lambda_sc/H_B (E_B=1e+18) | 0.015829 | >= 10 | — | **FALSIFIED** | at t = -0.8300 (((1, 0, 1), 0)); Lambda(t=0)/H_B = 0.268, Lambda(t_gamma)/H_B = 0.101 |
| strong coupling | tuned: T_b/Lambda_sc (E_B=1e+18) | 54.731 | < 1 (else reheat after bounce) | — | **CONDITIONAL** | T_b = 4.11e+17 GeV, Lambda_min = 7.51e+15 GeV; T_rh <= 7.51e+15 GeV |
| KZ/non-identical | T_rh,max/T_c(EW) (E_B=1e+18) | 4.71e+13 | >> 4 | — | **PASS** | T_rh,max/(4 v_PTA,max) = 2.72e+01 (high-scale PT with v <= 6.89e13 GeV restored iff > 1) |
| BBN/N_eff | Omega_GW h^2 exact (E_B=1e+18) | 7.89e-09 | <= 1.232e-6 | — | **PASS** | dN_eff = 1.41e-03; z(Planck) = +0.33, z(P-ACT) = +1.43 (SM 3.044 itself gives +1.42 vs P-ACT) |
| CMB | n_s (entropic chi, after the DHOST bounce) vs P-ACT-LB | 0.9743 | 0.9743+-0.0034 | -0.00 | **PASS** | kappa fitted to P-ACT-LB before the bounce (0.97430); bounce shifts n_s by -1.7e-06 |
| CMB | n_s vs Planck 2018 | 0.9743 | 0.9649+-0.0042 | +2.24 | **TENSION** | same prediction; the two data sets differ by 1.7 sigma |
| CMB | alpha_s | 0 | +0.0062+-0.0052 (P-ACT-LB) | -1.19 | **PASS** | power-law ekpyrotic tachyonic mass => scale-free tilt |
| CMB | f_NL^local (C2, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | **PASS** | bounce part on CMB scales: |C(kappa)| ~ kappa^4.5 (Ward identity verified), kappa = k_CMB/k_B ~ e^-50 => negligible if finite (tuned); formally divergent coefficient in the minimal model |
| CMB | f_NL^equil | 0 | -26+-47 | +0.55 | **PASS** | chi -> -chi symmetric ekpyrotic potential; bounce part kappa^4-suppressed |
| CMB | r_0.05 | 0 | < 0.036 (BK18) | — | **PASS** | blue tensor spectrum of the contracting phase (n_T ~ 2): r ~ (k_*/k_B)^2 ~ 0 |


---

## 7. Convergence และ cross-check

| การตรวจ | ผล |
|:---|:---|
| identity 3+1 และ Lagrangian โคแวเรียนต์ ↔ unitary (40 หลัก) | ≤ 9.2e-41 |
| สมการพื้นหลังไม่เชิงเส้น (minimal / tuned) | ≤ 3.7e-40 / ≤ 3.7e-40 |
| $S_2$, $S_3$: action โคแวเรียนต์ 50 หลัก (FD) vs SymPy | ≤ 1.2e-12 / ≤ 3.9e-06 |
| Ward identity (cubic ที่ยังไม่ลดรูป) | ≤ 3.3e-11 |
| Laurent: ลำดับ pole จาก δ = 1e-6→1e-9→1e-12 (สองด้าน) vs principal part จาก contour | ตาราง L1, L2 (สอดคล้อง) |
| IBP removability: minimal / tuned / รูปที่ไม่ได้ใช้ tune | 6.80e-03 / 1.2e-48 / 1.2e-48 |
| $\Lambda_{\rm sc}$: กริด 1× vs 2× | ตาราง S4 |
| in-in minimal: 2× / Radau | 1.5e-11 / 9.1e-13 |
| in-in tuned: 2× / Radau | 2.4e-10 / 2.3e-13 |
| transfer $\tilde\zeta$, $\chi$, tensor: Wronskian และ DOP853 vs Radau | ตาราง K |

---

## 8. ข้อจำกัดและประเด็นเปิด (ไม่ประจบ)

1. **ระดับ quartic ขึ้นไป:** $\delta N^n\sim\tilde\Theta^{-n}$ จะสร้าง pole อันดับสูงขึ้นที่ทุกอันดับ $n$; แต่ละอันดับมีฟังก์ชันอิสระใหม่ $P_{X^n}(\phi)$ ที่เข้าแบบ $2^n n!\,a^3p_n\dot{\tilde\zeta}^n/\tilde\Theta^n$ — คาดว่าปรับได้ทีละอันดับ แต่ยังไม่ได้พิสูจน์ และการลู่เข้าของอนุกรม $P(\phi_\gamma,X)$ ที่ได้เป็นคำถามเปิด
2. **lapse เชิงเส้น:** $\delta X=2\dot{\tilde\zeta}/\tilde\Theta$ ไดเวอร์จที่ $t_\gamma$ แม้ใน tuned model — ไม่กระทบ observable ที่สร้างจาก $\tilde\zeta$ แต่สสารที่ couple กับ $X$ โดยตรงจะเห็น
3. **ค่าสัมบูรณ์ของ $f_{\rm NL}$:** vertex on-shell ได้มาจาก field redefinition; พจน์ขอบเขต $\langle\delta\tilde\zeta\,\tilde\zeta\tilde\zeta\rangle$ ที่ $t_e$ (และ $t_i$ สำหรับสถานะเริ่มต้นคลาสสิก) ยังไม่ได้ใส่ — ตรวจแล้วว่าส่วนจำกัดบนสเกล super-horizon ขึ้นกับ $(t_i,t_e)$ จึงไม่รายงานเป็นคำทำนาย; ส่วนไดเวอร์จ (minimal) เป็นท้องถิ่นที่ $t_\gamma$ ไม่ขึ้นกับเรื่องนี้
4. **ฐาน operator และรูปการขยาย:** $\Lambda_{\rm sc}$ ใกล้ $t_\gamma$ ใน tuned model ขึ้นกับการเลือก $w$ ($\sigma_b$ = 0.3) และรูปการขยาย $P_{XXX}$ ($\sigma$ = 0.5) เพราะ total derivative เปลี่ยนการแยก operator (ไม่เปลี่ยนพลวัต) — การประมาณด้วยฐานใดฐานหนึ่งจึงเป็นค่าอนุรักษ์นิยม; ความไวที่วัดได้ ~15% ใน $E_{B,\max}$ (ส่วน 4); การหาค่าเหมาะที่สุดเหนือ $P_{XXX}(\phi)$ ทั้งฟังก์ชันยังไม่ได้ทำ

---

## 9. คำแนะนำ Mission 4

DHOST Ia **รอด** (แบบมีเงื่อนไข) ⇒ แนะนำ **Mission 4 = initial conditions สำหรับ Bounded Cyclic Ekpyrotic + การเจือจาง GW/entropy ต่อวัฏจักร (`OH-7`)** บนพื้นหลัง ekpyrotic → tuned DHOST Ia ที่ $E_B\lesssim$ 1.44e+15 GeV โดย:
1. ใช้ $P_{XXX}$ ที่ปรับแม่นตรงที่ $\phi_\gamma$ ของแต่ละวัฏจักร (เงื่อนไขขึ้นกับพื้นหลัง: ตาราง L6 แสดงทั้ง M2a และ ekpyrotic) และขยายการตรวจไปที่ quartic ($P_{XXXX}$) เป็นงานแรก
2. ใส่ช่วง reheating หลัง bounce ($T_{\rm rh}\le\Lambda_{\rm sc}$) อย่างชัดเจน — ช่วง $w\approx0$ ระหว่าง bounce กับ reheating ให้การเจือจาง GW ต่อวัฏจักร ×$(\rho_{\rm rh}/E_B^4)^{1/3}$ ซึ่งเป็นกลไกเจือจางตามธรรมชาติที่ M7 ต้องการสำหรับวัฏจักรจำนวนมาก
3. คำนวณ entropy ต่อวัฏจักรจาก $T_{\rm rh}$ (ไม่ใช่ $T_b$) และเงื่อนไข non-identicality ($T_{\rm rh}/T_c^{\rm EW}\gg4$ ผ่านทุก $E_B$ ในหน้าต่าง: ตาราง S5)
4. ใส่พจน์ขอบเขตจาก field redefinition เพื่อให้ $f_{\rm NL}(k_B)$ สัมบูรณ์ และตรวจ $f_{\rm NL}\sqrt{P_\zeta}\ll1$ ข้ามวัฏจักร
