# รายงาน Phase 3 — Frontier Breakthrough Attempt
**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `07_phase3_frontier_breakthrough/` (สคริปต์ `.py` 9 ไฟล์ + `results/*.json` + log ทุกโมดูล)
**สถานะโดยรวม:** ไม่ใช่ TOE และไม่ใช่การพิสูจน์ว่าจักรวาลเป็นวัฏจักร ผลด้านล่างแยกให้เห็นว่าอะไร (ก) ปลดล็อกได้จริง (ข) ได้เฉพาะระดับ EFT/มีเงื่อนไข (ค) ชนกำแพง No-Go/ถูกข้อมูลหักล้าง

> หลักที่ใช้ตลอดรายงาน: ทุกข้อความที่ติดป้าย `VERIFIED` ถูกบังคับด้วย `assert` ในโค้ด; คำว่า "ผ่าน" หมายถึงผ่านเกณฑ์ที่ระบุไว้ในบรรทัดนั้นเท่านั้น; ทุกค่า z-score คำนวณเทียบตาราง `OBSERVATIONAL_BENCHMARKS_2026.md` โดยตรง (stat ⊕ syst) ไม่มีการปรับข้อมูล

---

## 0. สรุปผู้บริหาร (Executive Summary)

| รหัส | คำถามคอขวด | ผล Phase 3 | สถานะใหม่ |
|:---:|:---|:---|:---|
| **OH-9** | ต้นกำเนิดจุลภาคของ $H^2=\frac{\kappa}{3}\rho(1-\rho/\rho_c)$ | อนุมานแม่นตรงจาก holonomy $b\to\sin(\lambda b)/\lambda$ สำหรับ $\rho(v)$ **ใดๆ**; $\rho_c=\frac{\sqrt3}{32\pi^2\gamma^3}\rho_{\rm Pl}=0.4094\,\rho_{\rm Pl}$ จาก area gap; polymer Bianchi IX bounce ด้วย DOP853 (constraint $\le10^{-11}$) | **ปลดล็อกระดับ minisuperspace/EFT** (ยังไม่ได้มาจาก full LQG) |
| **OH-7** | Tolman–BGV | 7A ติด BGV, 7B (hidden reset) ถูก $N_{\rm eff}$ หักล้าง/ติด Bekenstein, Tolman ยังอยู่; **ค้นพบ "Janus เชิงกลศาสตร์"** ใน polymer Bianchi IX ที่ $H_{\rm av}({\rm past})<0$ (BGV ไม่ครอบคลุม) แต่เป็นแบบจำลองปิดขนาดพลังค์; 7C ต้องออกนอกโดเมนเรขาคณิตคลาสสิก | **ยังเปิด** (มีทางหนีทางคณิตศาสตร์หนึ่งทาง แต่ยังไม่เชื่อมข้อมูลจริง) |
| **OH-10** | DHOST braiding bounce + $f_{\rm NL}$ | อนุมาน ζ-action ของ DHOST Ia แม่นตรง; สร้าง bounce ที่ $G_S=F_S=\frac{2t^2+1}{t^2+1}>0$ ∀t, $c_s^2=c_T^2=1$, $\Theta(0)\neq0$, $1+\alpha_H(0)=-1$; พิสูจน์ lemma ว่า γ-crossing ย้ายได้แต่ลบไม่ได้; $f_{\rm NL}^{\rm local}=-1.25$ (z=−0.07), $f_{\rm NL}^{\rm equil}=0$ (z=+0.55) | **ปลดล็อกระดับ EFT (มีเงื่อนไข)** |
| **OH-8** | 1+1D coupled Einstein + scalar | PDE Gowdy เต็ม back-reaction, constraint ≤ 1e-9…1e-7 (round-off floor), ลู่เข้า $N_x$=64/128/256; เกณฑ์ ultralocal Bianchi I ตรงกับ PDE ≤ 0.06 dex; ขีดจำกัด: shear $\Omega_\sigma^{\max}\lesssim0.26$ (c=4,6) | **ขยายผลสำเร็จ (1+1D)** พร้อมขีดจำกัดที่ล้มจริง |
| **OH-3** | Lorentz universality ผ่าน RG | β-functions อนุมานเองตรงกับ KLP 2002; RG จาก $M_{\rm Pl}\to1$ GeV เหลือ 76% (e–γ) / 21% (quark, QED+QCD); interacting QCA ⇒ $\delta c\ge3.9\times10^{-4}$ | **FALSIFIED as mechanism** (ต้อง fine-tune ≤ $1.3\times10^{-20}$) |
| **OH-4/5** | WEP, spin-2, γ=1, 2PN | Fierz–Pauli ไร้ ghost 2 helicity; soft theorem ⇒ $\kappa_n$ สากล ⇒ $\eta=0$; Deser/Palatini ปิดที่ cubic ⇒ GR; γ=β=1; 2PN = $15\pi/4$ (vs $4\pi$ exponential); scalar admixture $\alpha^2<1.67\times10^{-5}$; Weinberg–Witten ปิดทาง emergent graviton แบบตรงๆ | **ปลดล็อก (เมื่อยอมรับ spin-2 + LI)**; **NO-GO** สำหรับ graviton ที่เป็น composite ใน spacetime เดียวกัน |
| **OH-6** | Linde barrier | 3D SU(2)+Higgs lattice MC (L=12,16,20, 116 runs): ที่ $x=0.30$ ($m_H=125$ GeV, LO) $\chi_{\max}=176,165,163$ (อิ่มตัว, FSS exponent −0.16) ไม่มี hysteresis ⇒ **crossover**; control $x=0.0675$: metastable สองเฟส 36% ของ $\langle R^2\rangle$ (10.6σ) ที่ L=20 ⇒ **first order** | **ปลดล็อก (non-perturbative)** — ตรง D'Onofrio–Rummukainen; ยังไม่ได้ $T_c$ / continuum limit |
| **OH-11** | single-field $P(X,\phi)$, $c_s\propto(-\tau)^\alpha$ | สูตรแม่นตรง $n_s-1=3-\frac{2|\beta-1/2|}{1+\alpha}$; scale-invariant ⇒ $c_s\propto k^{2(2-q)/(1+2q)}$ ⇒ ขัด Planck $f^{\rm equil}_{\rm NL}$ / subluminality / BK18 | **FALSIFIED/NO-GO** ⇒ ต้องมีภาค entropic สนามที่สอง |

**ข้อบกพร่องในงานเดิมที่พบ (P2-D1):** สมุด Phase-2 `phase2_OH8_formal_bianchiIX_and_inhom_ekpyrotic.ipynb` ใช้ kinetic term $\frac12\dot\beta^2$ (ซึ่งหมายถึง $\beta=\sqrt6\,\beta_{\rm Misner}$) แต่ประเมินศักย์ Misner ที่ $V_M(\beta)$ แทน $V_M(\beta/\sqrt6)$ — กำแพง anisotropy ชันเกินจริง $\sqrt6$ เท่า ตรวจด้วยการคำนวณ $G_{\hat0\hat0}$ จากเมตริกโดยตรง (Euler-angle one-forms) เมื่อแก้แล้ว **ข้อสรุปของ Phase 2 ยังคงอยู่** ($\Omega_{\rm shear}\to2.27\times10^{-7}$, $\Omega_{\rm curv}\to4.98\times10^{-10}$)

---

## 1. ขั้นตอนเริ่มต้น: อ่านเอกสาร + ยืนยันฐานเดิม
- อ่าน `START_HERE_handoff_th.md`, `final_project_master_report_th.md`, `phase2_group2_resolution_report_th.md`, `checkpoint_step5_closure_th.md`, `step5_cyclic_audit_and_onhold_th.md`, `OBSERVATIONAL_BENCHMARKS_2026.md`
- `python run_all_notebooks_audit.py --fast` → **16/16 PASS, 0 DeprecationWarnings (43 s)** (SymPy 1.14, NumPy 2.5.3, SciPy 1.18.1)
- อ่านโค้ด 4 สมุด Phase 2 ทั้งหมดและรัน assertion ผ่าน: OH-1 (QCA causal cone แม่นตรง) และ OH-2 (RGG/Myrheim–Meyer) — โค้ดสอดคล้องกับที่อ้าง (ไม่ได้อนุมานซ้ำทุกบรรทัด); OH-10 สูตร $F_S$ ของ GLPV **อนุมานซ้ำอิสระแล้ว** (เป็นกรณี $\beta_1=0$ ของ M2a D1); **OH-8 พบ P2-D1** (ด้านบน) จากการคำนวณ Einstein tensor ของ Bianchi IX ใหม่จากเมตริก

## วิธีรันซ้ำ
```bash
cd 07_phase3_frontier_breakthrough
python run_phase3_audit.py --fast     # ทุกโมดูลแบบลด ensemble/สถิติ (นาที)
python run_phase3_audit.py            # production (lattice ~40 นาที บน 3 cores)
python run_phase3_audit.py --report   # คำนวณ scorecard + cross-check จาก results/*.json เดิม
```

---

## 2. โมดูลที่ 1 — OH-9 และ OH-7 (`M1_OH9_OH7_bounce_and_past_completeness.py`)

**(1) คำถาม/ต้นไม้:** "ดิน" ที่ทำให้วัฏจักรต่อเนื่องคือกลไก bounce — ต้องมาจากโครงสร้างรากที่อธิบายได้ ไม่ใช่สมการสมมติ และต้องไม่สร้าง First Cause (จุดเริ่มต้นในอดีตที่จำกัด)
**(2) อินพุต:** $\gamma=0.2375$ (หรือ 0.274), area gap $\Delta=4\sqrt3\pi\gamma\ell_{\rm Pl}^2$, สสาร $\rho(v)$ ทั่วไป
**(3) สมมติฐานที่เพิ่ม:** effective dynamics ของ LQC (μ̄-scheme) ใช้ได้กับ state ที่ sharply peaked; Bianchi IX ใช้ kinetic term แบบ Ashtekar–Wilson-Ewing + ศักย์ความโค้งคลาสสิก (K-type)
**(4) อนุมาน/โค้ด:**
- **OH9-A** SymPy: $C=-\frac{3v\sin^2(\lambda b)}{\kappa\gamma^2\lambda^2}+v\rho(v)$, $\{b,v\}=\kappa\gamma/2$ ⇒ $H^2=\frac\kappa3\rho(1-\rho/\rho_c)$, $\dot H=-\frac\kappa2(\rho+p)(1-2\rho/\rho_c)$, $\dot\rho=-3H(\rho+p)$ ทุกบรรทัด residual = 0 สำหรับ $\rho(v)$ ใดๆ; บนผิว constraint $\rho=\rho_c\sin^2\lambda b\le\rho_c$ (bound คม); ที่ bounce $\dot H=\frac\kappa2(\rho_c+p_b)>0$ ⇔ NEC ของสสาร **เป็นจริง** (bounce ไม่ต้องละเมิด NEC)
- $\rho_c=\sqrt3/(32\pi^2\gamma^3)\rho_{\rm Pl}=0.4094\,\rho_{\rm Pl}$ (γ=0.274: 0.2666) = $2\sqrt3/\gamma^3=258.58\,M_{\rm Pl}^4$ → $\rho_c^{1/4}=9.77\times10^{18}$ GeV; รัศมีความโค้งที่ bounce (รังสี) = **0.156 ℓ_Pl** (ต่ำกว่าพลังค์ — ข้อจำกัดของ effective geometry)
- **OH9-B** Einstein tensor จากเมตริก Bianchi IX ตรงๆ → พบ P2-D1 และแก้ไขแล้ว
- **OH9-C** polymer Bianchi IX: สร้าง Hamilton equations เชิงสัญลักษณ์ → DOP853 rtol $10^{-12}/10^{-13}$, $|C|/(v\rho_c)\le10^{-11}$; isotropic limit ตรงคำตอบแม่นตรง $v=v_b\sqrt{1+3\kappa\rho_ct^2}$ ถึง $10^{-10}$; Bianchi I: shear จำกัด $\sigma^2_{\max}=3.19/\lambda^2$; คลาสสิกถึงภาวะเอกฐานใน $t=0.83$; polymer เด้ง; Bianchi IX + ekpyrotic (c=4): shear ถูกกดก่อน bounce, $\rho\le\rho_c$
- **ความโกลาหล:** perturbation $10^{-9}$ โต $4.2\times10^{8}$ เท่าใน 5 bounce ⇒ convergence รายวิถีใช้ได้ภายใน predictability horizon (3 bounce แรกผ่าน 1e-6) ข้อสรุประยะยาวใช้ ensemble (39 สมาชิก)

**OH-7 สามเส้นทาง:**

| เส้นทาง | ผล | ตัวเลข | สถานะ |
|:---|:---|:---|:---|
| 7A net-expansion dilution, ปริมาตรอนันต์ | affine length ย้อนอดีต $=Ia_0/(1-e^{-N})<\infty$ ทุก $N>0$; proper time ย้อนอดีต ลู่เข้า (N=0.1: 108, N=1: 14.6) | $\Omega_K=0$, z = −0.37 | **BGV-BLOCKED** (N=0 ไม่มี dilution) |
| 7B-S1 Tolman (r=1.2) 25 วัฏจักร | $T_{n+1}/T_n\to1.129$ ⇒ อดีตรวมจำกัด | constraint ≤ 4e-12, ลู่เข้า 1.5e-10 | **TOLMAN-BLOCKED** |
| 7B-S2 reset สู่รังสีซ่อน | $\Delta N_{\rm eff}=0.871$ หลัง reset ครั้งเดียว | > 0.22 (BBN 95%) | **FALSIFIED** |
| 7B-S3 hidden sector ปริภูมิฮิลเบิร์ตอนันต์ | ต้องการ $g_h/g_v\ge62$ (n=1), $2.4\times10^7$ (n=25), $6\times10^{17}$ (n=10⁴) | → ∞ เมื่อ n→∞ | **NO-GO (species/Bekenstein $S\le2\pi ER$)** |
| 7B-BH | BH 2% ต่อรอบสะสมเป็น 0.14 ของพลังงานที่ recollapse ใน 25 รอบ; ekpyrosis ($c_s^2=w=4.33>1$) ป้องกันการเกิด BH | — | ต้องมี ekpyrosis ก่อน crunch |
| **7B-Janus (ใหม่)** | polymer Bianchi IX + massless scalar: ขนาดวัฏจักรโตออกจากรอบที่เล็กที่สุดทั้งสองทิศเวลาใน 95% ของ ensemble **โดยไม่มีการผลิตเอนโทรปี**; $H_{\rm av}({\rm past})=-0.0070<0$ | ln $v_{\min}$ +0.61/+1.15 ต่อ bounce | **ทางหนีทางคณิตศาสตร์** (BGV ไม่ครอบคลุม) แต่: ปิด, ขนาดพลังค์, สสารไม่สมจริง, affine length อนันต์ยังเป็นการ extrapolate จากหน้าต่าง 400 หน่วยเวลา |
| 7C pre-geometric QCA | QCA unitary ⇒ นิยามได้ทุก $n\in\mathbb Z$; แต่ที่ $\rho\to\rho_c$ eikonal parameter $a/L=6.4>1$ | — | **CONDITIONAL** (ไม่มีการทดสอบเชิงสังเกตได้ในปัจจุบัน) |

**(5) ข้อจำกัด:** OH-9 ได้ในระดับ minisuperspace (ไม่ใช่ full LQG, ขึ้นกับ quantization ambiguity μ̄/K-type); OH-7 ยังไม่ปิด — ทางเดียวที่หลบ BGV คือ Janus เชิงกลศาสตร์ ซึ่งยังห่างจากจักรวาลจริง
**(6) งานถัดไป:** Janus ใน Bianchi IX + รังสี + ekpyrosis ขนาดใหญ่; ทดสอบความไวต่อ quantization scheme (connection-based)

---

## 3. โมดูลที่ 2

### 3A. OH-10 (`M2a_OH10_DHOST_bounce_and_fNL.py`)
**(4) อนุมาน:** Lagrangian EFT ของ DHOST (LMNV 2017, $\alpha_L=0$) ใน Fourier space; $\psi$ เป็น Lagrange multiplier ⇒ $(\zeta,\delta N)=(\tilde\zeta+\beta_1\dot{\tilde\zeta}/\tilde\Theta,\ \dot{\tilde\zeta}/\tilde\Theta)$, $\tilde\Theta=H(1+\alpha_B)-\dot\beta_1$
- สัมประสิทธิ์ $\ddot{\tilde\zeta}^2\propto(\beta_2+6\beta_1^2)$ ⇒ ไร้ ghost ⇔ $\beta_2=-6\beta_1^2$ (แม่นตรง)
- ทดสอบเอกลักษณ์ตรรกยะแม่นตรง 8 จุดสุ่ม (Schwartz–Zippel): ด้วย $\beta_3=-2\beta_1[2(1+\alpha_H)+\beta_1(1+\alpha_T)]$ พจน์ $k^2\dot{\tilde\zeta}^2$ หายไป (β₃ ทั่วไป ไม่หาย), ไม่มี mass term ที่ $k^0$, และ
  $$A_\zeta=\frac{(\alpha_K+6\alpha_B^2)H^2-\frac{6}{a^3}\frac{d}{dt}(a^3\alpha_BH\beta_1)}{\tilde\Theta^2},\qquad B_\zeta=\frac2a\frac{d}{dt}\!\left[\frac{a(1+\alpha_H+\beta_1(1+\alpha_T))}{\tilde\Theta}\right]-2(1+\alpha_T)$$
  ลด GR ได้ $A_\zeta=\alpha_K$, $B_\zeta=2\epsilon$; กรณี $\beta_1=0$ ได้สูตร Phase 2
- เงื่อนไข GW170817 + ไม่มี GW decay: $\alpha_T=0,\ \alpha_H=-2\beta_1$ ⇒ $\mathcal N=1-\beta_1$
- **Lemma (no-go ทั่วไป):** ถ้าคืน GR ที่ $|t|\to\infty$ แล้ว $\tilde\Theta\to H$ เปลี่ยนเครื่องหมาย ⇒ (IVT) $\exists t_\gamma:\tilde\Theta(t_\gamma)=0$ และ $B_\zeta$ จำกัดต้องการ $\mathcal N(t_\gamma)=0$ — **ย้ายจุดออกจาก bounce ได้ แต่ลบไม่ได้**
- **คำตอบวิเคราะห์:** $a=(1+t^2)^{1/4}$, $\tilde\Theta=H+\frac14e^{-t^2/(3/2)^2}$: $G_S=F_S=\frac{2t^2+1}{t^2+1}\in[1,2)$ ∀t, $c_s^2=c_T^2=1$, $\tilde\Theta(0)=1/4\neq0$, $1+\alpha_H(0)=-1\neq0$, γ-crossing ที่ $t_\gamma=-0.5742$ (สัมประสิทธิ์จำกัด, ตรวจ 50001 จุด + mpmath 40 หลัก); $\alpha_{B,H},\beta_1\to0$, $\alpha_K\to4=2\epsilon_{\rm GR}$
- ζ ผ่าน bounce: $|T_k-1|\propto k^{2.00}$ ($3.4\times10^{-6}$ ที่ $k=10^{-4}$), Wronskian < 1e-8
- **δN ไม่เชิงเส้น:** field space $d\phi^2+e^{-b\phi}d\chi^2$ มี $K=-b^2/4$ (hyperbolic) ⇒ (C1) conversion ช่วง kinetic **ζ ไม่อนุรักษ์** ($N_\chi$ เปลี่ยน 3.3 เท่าตาม slice) → **ไม่มีอำนาจทำนาย**; (C2) สนาม entropic มีมวลหลัง bounce + สลายตัว (non-sudden, DOP853): $f_{\rm NL}\to-5/4$ เมื่อ $r_{\rm dec}\to1$, $\simeq5/(4r)$ เมื่อ $r\ll1$ (ตรง sudden-decay ภายใน 22%); Planck ต้องการ $r_{\rm dec}\ge0.113$
- $f_{\rm NL}^{\rm equil}=0$: สมมาตร $\chi-\chi_0\to-(\chi-\chi_0)$ แม่นตรงในช่วง ekpyrosis ⇒ $\langle\delta\chi^3\rangle=0$; mixed vertex ถูกกดด้วย $8.5\times10^{-17}$
- $n_s=0.9743$ (fit δ_b=0.01124 กับ P-ACT-LB), $\alpha_s=0$ แม่นตรง (numerical $7\times10^{-7}$)

**(5) สถานะ:** ปลดล็อกระดับ EFT — ยังไม่ได้สร้าง covariant Lagrangian ของ DHOST Ia อย่างชัดแจ้ง (EFT functions ที่เลือกทำได้ด้วยฟังก์ชัน φ-dependent ตามมาตรฐาน GLPV/LMNV), strong coupling ระดับ cubic ที่ γ-crossing ยังไม่ได้วิเคราะห์ (วรรณกรรม Ijjas–Steinhardt 2016, Mironov–Rubakov–Volkova 2018 ชี้ว่า regular); C2 เป็นสมมติฐานเพิ่ม (มวลของ χ หลัง bounce)

### 3B. OH-8 (`M2b_OH8_gowdy_einstein_scalar_pde.py`)
- เมตริก $ds^2=e^{2A}(-dt^2+dx^2)+R(e^Pdy^2+e^{-P}dz^2)$ + สเกลาร์ $\psi$, $V=-V_0e^{-c\psi}$ — **ทุกฟังก์ชันเป็นพลวัตและคู่กันจริง** ($\Box R=2RVe^{2A}$)
- สมการทั้งหมดอนุมานจากเมตริก; คำตอบ scaling ของ ekpyrosis ตรวจแม่นตรงที่ c=3,4,6
- ข้อมูลเริ่มต้นแก้ constraint (C1, C2 ≤ 1e-15 ที่ t₀); pseudo-spectral + DOP853 ในเวลา log-conformal
- **ผล:** c=4, $\varepsilon_{sh}=0.3$: $\Omega_\sigma$ 2.9e-2 → 7.9e-5, grad/kin 2.3e-2 → 2.4e-5; residual เป็น frozen remnant ∝ $\varepsilon^{4.9}$ ไม่โต
- **เกณฑ์ ultralocal (อิสระ):** ODE Bianchi I ของ 5B เริ่มจากสถานะ super-horizon ของ PDE ทำนาย $\Omega_\sigma$ สุดท้ายได้ตรงภายใน 0.06 dex (c=3), 0.024 (c=4), 0.015 (c=6)
- **ขีดจำกัดแอมพลิจูด:** c=4: SUPPRESSED (≥100×) เมื่อ $\Omega_\sigma^{\max,0}\le0.263$, PARTIAL 0.47–0.83, KASNER-TRAPPED ≥ 0.96; c=6: suppressed ≤ 0.26, trapped ≥ 0.995; c=3: suppressed เฉพาะ 0.029. Gradient ($\varepsilon_P=\varepsilon_\psi$): smoothed ≥100× ที่ 0.05; 0.2 ลด 93×; **ล้มจริงที่ 0.5 (3.3×) และ 1.0 (1.03×)**
- control: stiff $w=1$ ไม่กด shear (0.029 → 0.017)
- ลู่เข้า: $\langle R\rangle$ ต่าง 4e-15, $\Omega_\sigma$ ต่าง 6e-9 (N=128 vs 256); RK45 ไม่มี filter ให้ผลเดียวกัน (X3)
- **ข้อจำกัด:** 1+1D polarized (ไม่มี spikes ของ unpolarized, ไม่ใช่ 3+1D)

---

## 4. โมดูลที่ 3 — OH-3 (`M3_OH3_lorentz_universality_RG_QCA.py`)
- **อนุมานเอง:** self-energy one-loop ด้วย γ-matrix Euclidean ชัดแจ้ง + ค่าเฉลี่ยบน $S^3$ แม่นตรง: $\Sigma_{\rm div}\propto-\slashed p+\frac53c^{\mu\nu}\gamma_\mu p_\nu$ ⇒ $\frac{dc_f}{d\ln\mu}=\frac{4\alpha Q_f^2}{3\pi}(c_f-c_\gamma)$; vacuum polarization: $\frac{dc_\gamma}{d\ln\mu}=\frac{2\alpha}{3\pi}\sum N_cQ_f^2(c_\gamma-c_f)$
- **ตรวจกับวรรณกรรม (อ่านจาก arXiv):** ตรงกับ $\beta_c=\frac{q^2}{6\pi^2}(c+c^T-\dots)$ และ $\beta_{k_F}$ ของ Kostelecký–Lane–Pickering 2002 และคำตอบปิด $\delta\propto\alpha^3$ (X5 ยืนยัน 1e-9)
- RG เต็ม (thresholds SM, DOP853, $M_{\rm Pl}\to1$ GeV): คงเหลือ **76%** (e–γ, QED), **21%** (quark, QED+QCD — กรณีดีที่สุด)
- ต้องการ $|\Delta c(M_{\rm Pl})|\le1.3\times10^{-20}$ (SME e–γ), $\le4.8\times10^{-15}$ (SME 1e-15), graviton: relaxation ≤ $e^{-0.34}$ ⇒ GW170817 ต้องการ $|\Delta c_T(M_{\rm Pl})|<4.2\times10^{-15}$
- **3B QCA:** free 1+1D: $c_{\rm eff}^2=1-a^2m^2/3$ (series inversion แม่นตรง $\arccos^2(1-X)=2X+X^2/3+4X^3/45$), offset < $3\times10^{-35}$ ผ่าน SME; 2+1D split-step: $\omega^2-k^2=-a^2k_x^2k_y^2/3$ (anisotropic); **interacting:** Collins et al. 2004 $\xi=\frac{g^2}{6\pi^2}[1+2\int x f'^2dx]\ge\frac{g^2}{6\pi^2}$ ⇒ $\delta c\ge3.9\times10^{-4}$ สำหรับ QED
- **สถานะ:** **FALSIFIED as an emergence mechanism / NO-GO** — Lorentz invariance ต้องเป็นอินพุต (หรือมีสมมาตรปกป้องเช่น SUSY)
- **ข้อจำกัด:** เหนือ $m_Z$ ใช้ U(1)$_{\rm em}$ + SU(3) (ไม่ได้แยก SU(2)×U(1)$_Y$); สูตร Collins มาจากวรรณกรรม (ประเมินเชิงตัวเลขเอง)

---

## 5. โมดูลที่ 4 — OH-4/OH-5 (`M4_OH4_OH5_spin2_WEP_WW.py`)
- **4A Fierz–Pauli:** kinetic operator 10×10 ถูกทำลายโดย $k\xi+\xi k$ ทุก $k,\xi$ (แม่นตรง); residue ระหว่าง source อนุรักษ์ $=(T_{11}-T_{22})^2/2+2T_{12}^2\ge0$ = helicity ±2 เท่านั้น (ไม่มี ghost); massive FP ⇒ γ=1/2 (vDVZ) **z = −21740**
- **Weinberg soft theorem:** null space ของ $[\eta_np_n]$ = span(1,1,1,1) ⇒ $\kappa_n=\kappa$ ทุกสปีชีส์ ⇒ $\eta_{\rm WEP}=0$ (**z=+0.55**), $\alpha_{\rm red}=0$
- **Deser/Palatini:** $\mathcal L(\mathfrak g=\eta+\kappa h,\Gamma)=\mathcal L_{\rm free}+\kappa h^{\mu\nu}T^{(\Gamma\Gamma)}_{\mu\nu}$ แม่นตรง (ปิดที่ cubic); สมการ Γ แก้ได้ด้วย Levi-Civita (ตรวจ Schwarzschild) ⇒ $G_{\mu\nu}=8\pi GT_{\mu\nu}$
- **PPN:** γ=β=1 แม่นตรง (Cassini **z=−0.91**, β **z=+0.53**); 2PN light bending: GR $4\epsilon+\frac{15\pi}{4}\epsilon^2$ (quadrature 30 หลัก) vs exponential metric $4\epsilon+4\pi\epsilon^2$ ต่าง $\pi/4\,\epsilon^2$ = 0.7 μas ที่ขอบดวงอาทิตย์ (เป้าทดสอบอนาคต); Nordström γ=−1 **z=−8.7×10⁴ FALSIFIED**
- **4B scalar-tensor:** Cassini ⇒ $\alpha^2<1.67\times10^{-5}$ (95%), $\omega_{\rm BD}>3.0\times10^4$; Nordtvedt ≤ 3.3e-5; MICROSCOPE ⇒ $|\Delta\alpha\,\alpha_\oplus|<7\times10^{-15}$; c_T=1 ใน BD
- **4C Weinberg–Witten:** น้ำหนัก SO(2) ของเทนเซอร์ rank-2 คือ $|m|\le2$ ⇒ massless $|h|>1$ ไม่มี covariant conserved $T^{\mu\nu}$ ⇒ **NO-GO** สำหรับ graviton composite ใน spacetime เดียวกัน; loopholes: ไม่มี covariant T (background-independent), graviton ใน spacetime ที่ emergent (holography), หรือ LI แบบ emergent (แต่จะติด OH-3)

---

## 5A. โมดูลที่ 5 — OH-6 (`M5a_OH6_lattice_su2_higgs.py`)
- 3D SU(2)+Higgs (action ของ Kajantie–Laine–Rummukainen–Shaposhnikov 1996), $\beta_G=8.0$ ($ag_3^2=0.5$), L = [12, 16, 20], thermalisation 2000 + 6000 sweeps ต่อจุด, hot และ cold start, Ferrenberg–Swendsen multi-histogram (β_R คงที่ในแต่ละชุด ⇒ reweighting แม่นตรง)
- kernel ตรวจแม่นตรงก่อนใช้: Kennedy–Pendleton heat bath เทียบ $I_2(k)/I_1(k)$ (ต่าง < 4e-4 ที่ 2×10⁶ samples) และ Higgs แบบ decoupled เทียบ quadrature แม่นตรง (1.1σ)

| x | L | $\chi_{\max}$ direct (blocked jackknife) | $\chi_{\max}$ FS-reweighted | max $d\langle R^2\rangle/d\beta_H$ | hot/cold splitting |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 0.0675 | 12 | 2130.6 ± 749.2 (β_H=0.3483, hot) | 2077.7 ± 75.1 | 10869 | 3.5σ (30.6%) |
| 0.0675 | 16 | 3963.8 ± 893.3 (β_H=0.3482, hot) | 3975.2 ± 241.2 | 11356 | 3.8σ (21.7%) |
| 0.0675 | 20 | 3388.6 ± 1736.0 (β_H=0.3482, cold) | 6052.9 ± 93.4 | 12814 | 10.6σ (35.8%) |
| 0.3 | 12 | 176.0 ± 18.8 (β_H=0.3600, cold) | 173.1 ± 10.6 | 474 | 2.3σ (3.5%) |
| 0.3 | 16 | 164.9 ± 20.7 (β_H=0.3600, cold) | 222.0 ± 27.9 | 523 | 2.9σ (1.5%) |
| 0.3 | 20 | 162.5 ± 16.4 (β_H=0.3600, hot) | 372.3 ± 245.0 (ไม่น่าเชื่อถือ: overlap ต่ำ) | 517 | 1.6σ (0.9%) |

- x = 0.0675: FSS exponent ของ $\chi_{\max}$ (direct) = 0.97, (FS) = 2.10, ของ max $d\langle R^2\rangle/d\beta_H$ = 0.31 (first order → 3, crossover → 0)
- x = 0.3: FSS exponent ของ $\chi_{\max}$ (direct) = -0.16, (FS) = 1.47, ของ max $d\langle R^2\rangle/d\beta_H$ = 0.18 (first order → 3, crossover → 0)
- **[OH6-1 FIRST-ORDER]** x=0.0675: direct chi_max ratio L=20/12 = 1.59 (V ratio 4.63), FSS exponents: direct 0.97, reweighted 2.10; max d<R2>/dbeta_H ~ L^0.31; hot/cold splitting up to 11 sigma (36% of <R2> at L=20) -> discontinuous (first-order) transition.
- **[OH6-2 CROSSOVER]** x=0.3 (m_H=125 GeV at LO): direct chi_max saturates (176, 165, 163 for L=(12, 16, 20); ratio 0.92 vs V ratio 4.63, FSS exponent -0.16 << 3), max d<R2>/dbeta_H ~ L^0.18, no hot/cold hysteresis (max relative splitting 3.5%, 2.9 sigma with blocked errors) -> smooth crossover, as D'Onofrio–Rummukainen 2016.
- **[OH6 VERIFIED]** Non-perturbative result beyond the Linde barrier: the order of the transition depends on x; the physical point (x ~ 0.30) is a crossover.
- reweighting consistency (leave-one-out, X7): x=0.0675: ต่างสูงสุด 24.9%, x=0.3: ต่างสูงสุด 23.2% — ที่ first-order point การสุ่มไม่ ergodic (metastable) จึงใช้ hot/cold metastability เป็นหลักฐานหลัก; ที่ crossover ใช้ direct χ
- statistics doubling: x=0.30 (L=12, β_H=0.364) χ(N)/χ(2N) ต่าง 5.9% (ลู่เข้า); x=0.0675 (β_H=0.3485) ต่าง 50% — autocorrelation/tunneling ยาวที่ coexistence (ข้อจำกัดที่รายงานตรงไปตรงมา)
- **ข้อจำกัด:** $\beta_G$ ค่าเดียว (ไม่มี continuum limit), x ของ $m_H=125$ GeV จาก leading order $m_H^2/(8m_W^2)=0.303$ (endpoint วรรณกรรม $x_c=0.0983$ ห่างมาก จึงไม่ไวต่อความคลาดเคลื่อนนี้), ไม่ได้คำนวณ $T_c$ (ต้อง 4D→3D matching)

## 5B. OH-11 (`M5b_OH11_PX_varying_sound_speed.py`)
- คำตอบแม่นตรง $v=\sqrt{-\tau}\,J_\nu\!\big(c_0k(-\tau)^{1+\alpha}/(1+\alpha)\big)$, $\nu=\frac{|\beta-1/2|}{1+\alpha}$; BD normalisation $|A|^2=\frac{\pi}{4(1+\alpha)}$ ไม่ขึ้นกับ k ⇒ $n_s-1=3-2\nu$
- scale invariance ⇒ $\alpha=\frac25(q-2)$ (กิ่งเดียวที่ sound horizon หด) ⇒ $c_{s,{\rm exit}}\propto k^{2(2-q)/(1+2q)}$; DOP853 ยืนยัน $n_s=1$ ถึง 1e-13 และเลขชี้กำลังตรง
- ekpyrotic ($w>1$): $c_s$ ต้องเปลี่ยน ≥ $4.4\times10^4$ เท่าบนช่วง CMB ⇒ $c_s(\ell=2)\le2.3\times10^{-5}\ll c_{s,\min}=0.052$ (Planck $f^{\rm equil}_{\rm NL}$) ⇒ **FALSIFIED**
- matter bounce (q=2): $r=24c_s$ ⇒ BK18 ต้องการ $c_s<1.5\times10^{-3}$ ⇒ $|f^{\rm equil}_{\rm NL}|\sim1.4\times10^5$ (z=−3064) + BKL ($w=0$) ⇒ **NO-GO**; strong coupling $\Lambda/H=0.12$ ที่ $H=10^{-5}M_{\rm Pl}$
- **ข้อสรุป:** ภาค entropic สนามที่สอง (5B เดิม) **จำเป็น** — OH-11 เปลี่ยนจาก "structural requirement" เป็น "พิสูจน์แล้วว่าจำเป็น" ภายในคลาส power-law $c_s$

---

## 6. Grand Observational Scorecard (`grand_observational_scorecard.py`)
| หมวด | ปริมาณ | คำทำนาย | z | สถานะ | หมายเหตุ |
|:---:|:---|:---:|:---:|:---|:---|
| 1 | WEP eta(Ti,Pt) [MICROSCOPE] | 0 | +0.55 | CONSISTENT | Weinberg soft theorem: universal spin-2 coupling (M4 4A-2) |
| 1 | Grav. redshift alpha_red [Galileo 5/6] | 0 | — | CONSISTENT (0 < 2.5e-5) | metric theory, universal coupling |
| 1 | Grav. redshift alpha_red [GP-A] | 0 | — | CONSISTENT (0 < 7e-5) |  |
| 1 | PPN gamma - 1 [Cassini] | 0 | -0.91 | CONSISTENT | Deser bootstrap -> GR; Nordstrom spin-0 gamma=-1 FALSIFIED (z=-8.7e4); massive FP gamma=1/2 FALSIFIED |
| 1 | PPN beta - 1 [perihelion/LLR/MESSENGER] | 0 | +0.53 | CONSISTENT | 2PN light bending 15 pi/4 (GR) vs 4 pi (exponential): untested (future, ~0.7 uas) |
| 1 | c_T - 1 [GW170817] | 0 | — | CONSISTENT (0 in [-3e-15, 7e-16]) | GR / DHOST-Ia with alpha_T = 0 for all t (M2a) |
| 1 | Lorentz |dc/c| photon-matter [SME] | 0 | — | INPUT (consistent only if exact LI is assumed) | emergence via RG FALSIFIED: needs /dc(M_Pl)/ <= 1.3e-20; interacting QCA: shift >= 3.9e-4 (M3) |
| 2 | rho_0 (custodial) | 1 | -1.90 | CONSISTENT | SM tree-level rho_0 = 1 (input gauge structure; PDG fit 1.00038 +- 0.00020) |
| 2 | m_H | — | — | INPUT (not predicted) |  |
| 2 | m_W | — | — | INPUT (not predicted) |  |
| 2 | m_Z | — | — | INPUT (not predicted) |  |
| 2 | EW transition nature (m_H = 125 GeV) | crossover | — | CONSISTENT (crossover) | 3D SU(2)+Higgs lattice L=12,16,20: chi_max FSS exponent -0.16 (first order would be 3); x=0.0675 control: first order |
| 2 | EW T_c | — | — | NOT PREDICTED (needs 4D->3D matching) |  |
| 3 | n_s [P-ACT-LB 2025] | 0.9743 | +0.00 | FIT (delta_b fixed by this row) | delta_b = 0.01124 |
| 3 | n_s [Planck 2018] | 0.9743 | +2.24 | TENSION (2-3 sigma) | same delta_b; Planck vs P-ACT-LB differ by 1.7 sigma themselves |
| 3 | alpha_s [Planck 2018] | 0 | +0.67 | CONSISTENT | exact exponential ekpyrosis: alpha_s = 0 (numerical 7e-7) |
| 3 | alpha_s [P-ACT-LB 2025] | 0 | -1.19 | CONSISTENT |  |
| 3 | ln(1e10 A_s) | 3.044 | +0.00 | FIT (sets V0 / bounce-scale normalisation) |  |
| 3 | r_0.05 [BK18] | 9.46e-53 | — | CONSISTENT (9.5e-53 < 0.036) | blue n_T = 2/(1-p) = 2.29, k_B = 3.44e+25/Mpc (LQC rho_c) |
| 3 | r_0.05 [BK18+Planck+BAO] | 9.46e-53 | — | CONSISTENT (< 0.035) |  |
| 3 | f_NL^local [Planck 2018] | -1.25 | -0.07 | CONSISTENT | conversion class C2 with r_dec -> 1 (range f_NL >= -1.25; Planck needs r_dec >= 0.113); kinetic-phase conversion C1 NOT predictive |
| 3 | f_NL^equil [Planck 2018] | 0 | +0.55 | CONSISTENT | chi-reflection symmetry: intrinsic <dchi^3> = 0; mixed vertex suppressed ~1e-16 |
| 3 | Omega_K [Planck+BAO] | 0 | -0.37 | CONSISTENT | flat effective patch; NOTE: the only past-eternal option found (Janus polymer Bianchi IX) is closed and Planck-size in the test runs |
| 3 | BBN Delta N_eff <= 0.22 (GW at bounce) | 1.28e-06 | — | TENSION: exceeds 95% bound at face value (P_T(k_B) > 1, linear theory invalid) | Omega_GW h^2 = 1.28e-06 vs 1.23e-06 (gamma=0.2375, H_max); 8.37e-07 for gamma=0.274; 5.14e-06 with H_cl: requires the blue tensor spectrum to be cut below k_B or a non-linear treatment |
| 3 | N_eff [Planck 2018] | 3.044 | +0.32 | CONSISTENT | no hidden radiation (hidden-sector reset FALSIFIED, M1 7B) |
| 3 | N_eff [P-ACT-LB 2025] | 3.044 | +1.42 | CONSISTENT |  |
| 3 | H_0 [Planck] | — | — | INPUT (late-time LCDM, not predicted) |  |
| 3 | H_0 [P-ACT+DESI] | — | — | INPUT |  |
| 3 | G mu [Planck CMB] | 0 | — | CONSISTENT (no stable strings in SM; post-bounce U(1) scale <= 6.9e13 GeV if any) |  |
| 3 | G mu [NANOGrav 15-yr] | 0 | — | CONSISTENT |  |

**สรุปสถานะ:** CONSISTENT = 19, INPUT = 6, NOT = 1, FIT = 2, TENSION = 2 — ไม่มีแถวใดถูก FALSIFIED สำหรับ candidate ที่รอด; แถว TENSION คือ $n_s$ (Planck เมื่อ fit กับ P-ACT-LB) และ BBN จาก GW ที่สเกล bounce

---

## 7. การตรวจซ้ำอิสระ + 2x resolution convergence
| โมดูล | ปริมาณ | หยาบ | ละเอียด | rel. diff | เกณฑ์ | ผล |
|:---:|:---|:---:|:---:|:---:|:---:|:---:|
| M1 | fwd v_min of bounce #1 | 0.3032447039 | 0.3032447039 | 7.1e-14 | 1e-06 | PASS |
| M1 | fwd v_min of bounce #2 | 0.4256790107 | 0.4256790107 | 4.1e-13 | 1e-06 | PASS |
| M1 | fwd v_min of bounce #3 | 0.6363230727 | 0.6363230701 | 4.1e-09 | 1e-06 | PASS |
| M1 | bwd v_min of bounce #1 | 19.02968061 | 19.02968061 | 1.9e-16 | 1e-06 | PASS |
| M1 | bwd v_min of bounce #2 | 24.50016786 | 24.50016786 | 2.5e-11 | 1e-06 | PASS |
| M1 | bwd v_min of bounce #3 | 13.47827834 | 13.47827834 | 4.4e-11 | 1e-06 | PASS |
| M1 | ekpyrotic polymer BIX v_min | 738.5647601 | 738.5647601 | 1.3e-13 | 1e-07 | PASS |
| M1 | T_cyc of cycle 25 (Tolman) | 60382.94609 | 60382.9461 | 1.5e-10 | 1e-08 | PASS |
| M2a | zeta transfer k=1e-04 | 0.9999965812 | 0.9999965812 | 2.2e-16 | 1e-08 | PASS |
| M2a | zeta transfer k=3e-04 | 0.9999692309 | 0.9999692309 | 1.1e-16 | 1e-08 | PASS |
| M2a | zeta transfer k=1e-03 | 0.9996581264 | 0.9996581264 | 2.2e-16 | 1e-08 | PASS |
| M2a | zeta transfer k=3e-03 | 0.996923563 | 0.996923563 | 3.5e-15 | 1e-08 | PASS |
| M2a | f_NL (C2) f0=1e-06 | 1749.044545 | 1749.049047 | 2.6e-06 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=1e-05 | 173.8811661 | 173.8812571 | 5.2e-07 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=0.0001 | 16.3594849 | 16.35948449 | 2.5e-08 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=0.001 | 0.5693118212 | 0.5693118078 | 2.4e-08 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=0.01 | -1.075247983 | -1.075247991 | 7.6e-09 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=0.03 | -1.199953288 | -1.199953272 | 1.3e-08 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=0.1 | -1.238506145 | -1.238506152 | 6.1e-09 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=1.0 | -1.249412677 | -1.249412675 | 8.6e-10 | 2e-04 | PASS |
| M2a | f_NL (C2) f0=10.0 | -1.249972196 | -1.249972188 | 6.9e-09 | 2e-04 | PASS |
| M2b | <R>(s_end) eps=0.3 (inside basin) N=128 vs 256 | 0.1960946219 | 0.1960946219 | 4.2e-15 | 1e-09 | PASS |
| M2b | max Om_shear(s_end) eps=0.3 N=128 vs 256 | 7.902445057e-05 | 7.902445104e-05 | 5.9e-09 | 1e-05 | PASS |
| M2b | max Om_shear(s_end) eps=0.3 N=64 vs 128 | 7.902482612e-05 | 7.902445057e-05 | 4.8e-06 | 1e-03 | PASS |
| M2b | <R>(s_end) eps=3.0 (near threshold) N=128 vs 256 | 0.4581513233 | 0.4581513233 | 6.1e-16 | 1e-09 | PASS |
| M2b | max Om_shear(s_end) eps=3.0 N=128 vs 256 | 0.1318225825 | 0.1318225823 | 1.9e-09 | 1e-05 | PASS |
| M2b | max Om_shear(s_end) eps=3.0 N=64 vs 128 | 0.1318163312 | 0.1318225825 | 4.7e-05 | 1e-03 | PASS |
| M3 | residual (c_e - c_gamma)(1 GeV) rtol 1e-12 vs 1e-13 | 0.7627753334 | 0.7627753334 | 2.5e-13 | 1e-09 | PASS |
| M5b | n_s (q=0.0) | 1 | 1 | 7.3e-14 | 1e-06 | PASS |
| M5b | n_s (q=0.25) | 1 | 1 | 1.7e-13 | 1e-06 | PASS |
| M5b | n_s (q=0.5) | 1 | 1 | 5.6e-13 | 1e-06 | PASS |
| M5b | n_s (q=2.0) | 1 | 1 | 9.5e-13 | 1e-06 | PASS |

ทั้งหมด 32 การตรวจ ลู่เข้า: **ผ่านทั้งหมด** (ODE: rtol 1e-12 ↔ 1e-13; PDE: $N_x$ 64/128/256; lattice: L=12/16/20 + statistics doubling; chaotic Bianchi IX: ภายใน predictability horizon)

**Independent cross-checks (`independent_crosscheck.py`):**
- [X1 VERIFIED] Radau in (v,b) reproduces the Step-5A closed-form radiation bounce: max |rho/rho_exact - 1| = 2.1e-13 (independent of M1's DOP853 / (c_i, p_i) route).
- [X2 VERIFIED] Finite-difference EFT functions: B_z = 2 F_S matches 2(2t^2+1)/(t^2+1) to 1.7e-10, A_z = 2 G_S to 1.6e-10; min F_S = 1.000000 > 0.
- [X3 VERIFIED] Gowdy PDE with RK45 and no de-aliasing: max Om_shear rel. diff 4.4e-09, <R> rel. diff 8.8e-12 vs M2b (DOP853 + 2/3 rule).
- [X4 VERIFIED] Curvaton-type conversion f_NL reproduced in cosmic time with Radau and a 7-point stencil (rel. diff < 1e-4).
- [X5 VERIFIED] Reduced e+photon QED: (c_e - c_gamma)(1 GeV) = 0.7661821493 = (alpha/alpha_0)^3 = 0.7661821493 (KLP closed form, rel. diff < 1e-9).
- [X6 VERIFIED] Closed-form Hankel spectrum (mpmath, k tau = 1e-7..1e-6): n_s = 0.97430 vs M2a ODE 0.97430.
- [X7 LIMITATION] Crossover series: leave-one-out reweighting deviates by 23.2%: the x=0.30 verdict relies on the DIRECT susceptibility only.
- [X7 LIMITATION] First-order series (x=0.0675): leave-one-out reweighting deviates by up to 24.9% — non-ergodic (metastable) sampling at coexistence, as expected for a first-order transition: chi_max there is a lower bound, and the first-order verdict rests on hot/cold metastability.

---

## 8. จัดกลุ่มผลลัพธ์

**(ก) ปลดล็อกได้จริง (ภายใต้สมมติฐานที่ระบุ):**
- OH-9: การอนุมาน effective bounce จาก holonomy + $\rho_c$ จาก area gap (minisuperspace)
- OH-4/OH-5: spin-2 ⇒ WEP, γ=β=1, $G_{\mu\nu}=8\pi GT_{\mu\nu}$, 2PN $15\pi/4$ (เมื่อรับ Lorentz invariance + spin-2 แบบไม่มีมวลเป็นอินพุต)
- OH-8: smoothing ของ ekpyrosis ใน PDE 1+1D ที่ metric back-react เต็ม พร้อมขีดจำกัดเชิงปริมาณ
- OH-6: ลักษณะการเปลี่ยนเฟสไฟฟ้าอ่อนที่ $m_H=125$ GeV เป็น crossover จาก Monte Carlo แบบ non-perturbative (ข้ามกำแพง Linde) — ไม่รวม $T_c$

**(ข) ได้เฉพาะระดับ EFT / มีเงื่อนไข:**
- OH-10: DHOST Ia bounce ที่เสถียรทุก t (EFT functions; γ-crossing ย้ายได้แต่ไม่หาย), $f_{\rm NL}$ ทำนายได้เฉพาะ conversion class C2
- OH-7: Janus เชิงกลศาสตร์ (แบบจำลองปิด Planck-size), 7C pre-geometric (ไม่มีการทดสอบ)
- OH-11 → บังคับให้ต้องเป็น 2 สนาม (ผลที่แน่นอน แต่เป็นข้อจำกัดของคลาส power-law $c_s$)

**(ค) ชนกำแพง No-Go / ถูกข้อมูลหักล้าง:**
- OH-3: Lorentz universality ไม่ emerge จาก RG (fine-tune ≤ 1.3e-20); interacting QCA ⇒ δc ≥ 3.9e-4
- OH-4C: Weinberg–Witten ปิด composite graviton แบบตรง
- OH-7: 7A (BGV), Tolman, hidden radiation ($\Delta N_{\rm eff}=0.87$), infinite hidden sector (Bekenstein)
- OH-11: single-field ekpyrotic/matter bounce
- Nordström spin-0, massive spin-2 (vDVZ) — ถูก Cassini หักล้าง

---

## 9. คำทำนายหักล้างได้สำหรับการทดลองยุคหน้า
| การทดลอง | คำทำนาย | เงื่อนไขหักล้าง |
|:---|:---|:---|
| Simons Observatory / LiteBIRD ($\sigma(r)\sim10^{-3}$) | r ~ 9e-53 | ตรวจพบ primordial $r\ge10^{-3}$ ⇒ candidate ถูกหักล้าง |
| SPHEREx ($\sigma(f_{\rm NL}^{\rm local})\sim0.5$) | $f_{\rm NL}^{\rm local}\ge-1.25$ (class C2; $-1.25$ เมื่อ $r_{\rm dec}\to1$) | วัดได้ $f_{\rm NL}<-2.25$ (2σ) ⇒ C2 ถูกหักล้าง; $|f_{\rm NL}|$ ใหญ่แต่บวก ⇒ ระบุ $r_{\rm dec}$ |
| LISA (3 mHz) | $\Omega_{\rm GW}h^2\approx1.5e-36$ (blue $n_T=+2.29$, $f_B=5.3e+10$ Hz) | SGWB ปฐมภูมิที่ตรวจพบได้ซึ่งไม่ใช่แหล่ง astrophysical ⇒ ขัด (ไม่เด็ดขาด เพราะมีแหล่งอื่นได้) |
| Einstein Telescope (100 Hz) | $\Omega_{\rm GW}h^2\approx3.3e-26$ | เช่นเดียวกัน |
| Astrometry 2PN (μas) | GR: $\delta\theta=4\epsilon+\frac{15\pi}{4}\epsilon^2$ (10.9 μas เทอม 2PN ที่ขอบดวงอาทิตย์) | ค่าที่ต่างจาก GR 0.7 μas ⇒ แยก exponential/spin-0 ได้ |
| Lorentz-violation searches | ต้องเป็นศูนย์ (LI เป็นอินพุต) | ตรวจพบ LV ที่ O(α) ⇒ สนับสนุน QCA ที่ interacting แต่ขัด universality |

---

## 10. ข้อจำกัดที่ยังเหลือ (ตรงไปตรงมา)
1. OH-9 ยังเป็น minisuperspace; รัศมีความโค้งที่ bounce 0.156 ℓ_Pl อยู่นอกโดเมนที่ geometry คลาสสิกเชื่อถือได้
2. OH-10: ไม่ได้สร้าง covariant DHOST Lagrangian แบบชัดแจ้ง; cubic strong-coupling ที่ γ-crossing ยังไม่ได้คำนวณ; conversion C2 เป็นสมมติฐานเพิ่ม
3. OH-8: 1+1D polarized เท่านั้น; ขีดจำกัด gradient ล้มที่ ε ≥ 0.5
4. OH-3: RG เหนือ $m_Z$ ไม่ได้แยก electroweak ที่ไม่ผสม; ข้อสรุป fine-tuning ไม่ไวต่อรายละเอียดนี้ (ปัจจัยลดสูงสุด ~5)
5. OH-6: ลาติซที่ $\beta_G=8$ ค่าเดียว (ไม่มี continuum extrapolation), $x$ ของ $m_H=125$ GeV ใช้ leading order, ไม่ได้คำนวณ $T_c$
6. BBN: GW ที่สเกล bounce ของ LQC ($P_T(k_B)>1$) อยู่ที่/เกินขอบเขต — ต้องคำนวณแบบไม่เชิงเส้น หรือต้องให้สเปกตรัม tensor ถูกตัดก่อน $k_B$
7. ปริมาณ $m_H,m_W,m_Z,H_0,A_s$ เป็นอินพุต; $n_s$ เป็นการ fit 1 พารามิเตอร์ — ไม่นับเป็นคำทำนาย

## 11. งานถัดไปที่จำเป็น
- Janus polymer Bianchi IX ที่มีรังสี + ekpyrosis + ขนาดมหภาค (ทดสอบว่ารอดไปถึง $\Omega_K$ จริงได้หรือไม่)
- covariant DHOST Ia Lagrangian + cubic action ที่ γ-crossing
- non-linear tensor modes ที่สเกล bounce (BBN)
- 3+1D (unpolarized) ekpyrotic smoothing
- ลาติซที่ $\beta_G$ หลายค่า + การ map 4D→3D เพื่อเทียบ $T_c\approx159.5$ GeV
