# รายงาน Phase 3B — Deep Dive Mission 2: Non-Linear Gravitational Waves, Semiclassical Back-Reaction & Multi-Cycle GW Accumulation ที่สเกล Bounce (`OH-9` / BBN / P-ACT-LB $N_{\rm eff}$, เชื่อม `OH-7`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M7_OH9_nonlinear_gw_bounce_backreaction.py` (ทุกการคำนวณ), `results/M7_results.json` + `results/M7_log.txt`, `M7_report_tables.py` (สร้างทุกตารางใน `results/M7_tables.md` **และทุกตัวเลขในเนื้อความของรายงานนี้** จาก JSON ผ่าน `M7_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ)
**ขอบเขต:** ไม่ทำ DHOST cubic action และไม่ทำ 3D lattice ในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** ข้อห้ามจาก Mission 1 ($P_T(k_B)>1$, $\Delta N_{\rm eff}\approx0.26$ ต่อ bounce ที่ γ = 0.2375 ⇒ P-ACT-LB z = +3.43, $n_{\max}=0$–1 รอบ) เป็น **ข้อห้ามจริงของ bounce ระดับพลังค์** หรือเป็น **artefact ของสูตร sharp-cutoff เชิงเส้น**?

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert` (SymPy residual = 0 หรือเกณฑ์ตัวเลขที่ระบุ); สมการ mode, counterterm adiabatic อันดับ 0/2/4, สมการ back-reaction และ scaling ของปฏิสัมพันธ์อนุมานด้วย SymPy; DOP853 `rtol=1e-12`, `atol=1e-13` ตรวจซ้ำด้วย Radau และด้วยตัวแก้สมการในเวลาคอนฟอร์มัลที่เขียนแยก; z-score ทุกตัวเทียบ `OBSERVATIONAL_BENCHMARKS_2026.md` (stat ⊕ syst); เมื่อเกณฑ์ไม่ผ่านรายงานว่าไม่ผ่าน

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบ: ไม่ใช่ artefact — ข้อห้ามเป็นของจริงและรุนแรงกว่าที่ Mission 1 ประเมินไว้มาก.** สเปกตรัม Bogoliubov แม่นตรงบน bounce ที่เรียบ ให้ $\Omega_{\rm GW}$ **มากกว่า** สูตร sharp-cutoff ×47 (LQC รังสี), ×111 (LQC stiff), ×315 (ekpyrotic → รังสี). สาเหตุ: (1) สเปกตรัมที่มี $n_k=O(1)$ ทอดยาวเลยจุดตัด $k_c=a_bH_{\max}=k_B/2$ ของสูตร sharp-cutoff ไปถึง $x\sim$ 1–3 (ยอด $x^4n_k$ ที่ $x$ = 1.39) — ส่วน $x>1/2$ ให้ 88 % ของพลังงานทั้งหมด (BG-1) ก่อนจะถูกตัดแบบ exponential ด้วยหาง Stokes; (2) แอมพลิจูด IR แม่นตรง $\lvert\beta_k\rvert^2\to D^2(k_B/k)^2$ ($D^2$ = 1.718796, closed form) ใหญ่กว่าที่ sharp-cutoff สมมติ (0.25) ×6.9. ยิ่งไปกว่านั้น ที่ระดับ LQC การคำนวณทั้งหมด **หลุดจากโดเมนที่ทฤษฎีใช้ได้**: $H_{\rm cl}/M$ = 9.3, $\max P_T$ = 64, พลังงาน GW หลัง bounce = 4.2 เท่าของรังสี และ $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = +0.96 ($\mu_R=k_B$; ช่วง -0.72 … +2.64 ตาม ambiguity ของ counterterm $R^2$) ซึ่งโตต่อถึง 1.62 $\rho_c$ ที่ $t$ = +1.0 $t_B$ ⇒ $(\rho_{\rm rad}+\rho_{\rm GW})/\rho_c$ สูงสุด = 2.20 > 1 **ขัดกับขอบเขตความหนาแน่นของ LQC เอง** (คำตอบแบบ test-field ไม่สอดคล้องในตัว)

### ตาราง V — ตัวเลขชี้ขาด (LQC, พื้นหลังรังสี BG-1)

| ปริมาณ | γ = 0.2375 | γ = 0.274 |
|:---|:---:|:---:|
| $\epsilon=H_{\rm cl}^2/M^2$ ($E_B$) | 86.19 (9.77e+18 GeV) | 56.13 (8.77e+18 GeV) |
| $\Omega_{\rm GW}h^2$ แม่นตรง | 6.83e-05 | 4.45e-05 |
| $\Omega_{\rm GW}h^2$ sharp-cutoff (M6) | 1.47e-06 | 9.56e-07 |
| $\max_k P_T^{\rm prim}$ | 6.44e+01 | 4.20e+01 |
| $\Delta N_{\rm eff}$ (free-streaming) | 12.20 | 7.94 |
| z (Planck / P-ACT-LB) | +72.1 / +95.2 | +47.0 / +62.5 |
| $\rho_{\rm GW}^{\rm ren}(0)/\rho_c$ ($\mu_R$ = 0.1 / 1 / 10 $k_B$) | -0.72 / +0.96 / +2.64 | -0.47 / +0.63 / +1.72 |
| $\rho_{\rm GW}/\rho_{\rm rad}$ หลัง bounce | 4.23 | 2.76 |
| $\epsilon_{\rm nl}=\sqrt{\max P_T}$ ; $h_{\rm rms}$ | 8.0 ; 10.1 | 6.5 ; 8.1 |
| $H_{\rm cl}/M$ | 9.28 | 7.49 |
| $(\Delta S/S)_{\rm GW}$ ต่อ bounce | 0.90 | 0.65 |

| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| sharp-cutoff ประเมินต่ำหรือสูงเกิน? | **ต่ำเกิน** ×47 / ×111 / ×315 (BG-1/2/3) — การทำให้ bounce เรียบ **ไม่** ช่วย | ตาราง S, N |
| **LQC γ = 0.2375** | **FALSIFIED** (free-streaming): $\Omega_{\rm GW}h^2$ = 6.83e-05 (BBN ×55), $\Delta N_{\rm eff}$ = 12.2, z(Planck) = +72, z(P-ACT-LB) = +95 **และ NO-GO เชิงทฤษฎี** (semiclassical/เชิงเส้นใช้ไม่ได้: $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = +0.96, $h_{\rm rms}$ = 10) | ตาราง V, O, R, L |
| **LQC γ = 0.274** | **FALSIFIED** เช่นกัน: $\Omega_{\rm GW}h^2$ = 4.45e-05 (BBN ×36), $\Delta N_{\rm eff}$ = 7.9, z(P-ACT-LB) = +63; $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = +0.63 | ตาราง V, O |
| ทางหนีเดียวที่เหลือของ LQC | **CONDITIONAL (คำนวณไม่ได้ใน EFT):** ถ้ากราวิตอน thermalise กับพลาสมา SM ที่ bounce จะได้เพดาน $\Delta N_{\rm eff}^{\rm eq}$ = 0.054 (z P-ACT = +1.83, ผ่าน) — แต่ต้องการการกระเจิงที่ $T_b$ = 1.65 $M$ (trans-Planckian) และจำนวนปฏิสัมพันธ์ระหว่าง bounce อยู่ในช่วง 1.0e-01 … 2.0e+01 (ขึ้นกับ $c_\sigma$ ที่ไม่รู้) | ตาราง T |
| Back-reaction self-consistent | ลู่เข้า (Picard < 1e-8) จนถึง ε = 0.5 ($E_B$ = 2.70e+18 GeV) โดยการเลื่อนของ $r_{\rm GW}(0)$ เพียง +1.93 % ที่ ε = 0.1 (+9.0 % ที่ ε = 0.5); ไม่ลู่เข้าใน 30 รอบที่ ε = 1; **runaway (ไม่มี bounce)** ที่ ε ≥ 2 ($E_B$ ≥ 3.81e+18 GeV) — LQC อยู่ที่ ε = 56.13–86.19 ⇒ **NO-GO** | ตาราง B |
| **$E_{B,\max}$ (bounce เดียว)** | 1.09e+18 / 1.09e+18 / 1.09e+18 GeV สำหรับ $x_{\rm IR}$ = 1e-4 / 1e-2 / 1 (ข้อจำกัดรวม BBN + P-ACT 2σ + $\max P_T<10^{-2}$) | ตาราง M |
| **$E_{B,\max}$ (10 วัฏจักร)** | 5.80e+00 / 7.31e+08 / 1.19e+17 GeV สำหรับ $x_{\rm IR}=k_{\rm IR}/k_B$ = 1e-4 / 1e-2 / 1 | ตาราง M |
| **$E_{B,\max}$ (10³ วัฏจักร)** | 10^-2112 / 10^-1101 / 10^-84 GeV (identical decohered cycles; ต่ำกว่าสเกลฟิสิกส์ใด ๆ ⇒ **NO-GO สำหรับวัฏจักรซ้ำจำนวนมากที่ไม่มีการเจือจาง GW**) | ตาราง M, M2 |
| คำแนะนำ Mission 3 | **(ก) Sub-Planckian covariant DHOST Ia + cubic action (`OH-10`)** — เหตุผลในส่วน 9 | ส่วน 9 |

**สถานะใหม่:** `OH-9` (GW ที่สเกล bounce) → **CLOSED-NEGATIVE สำหรับ bounce ระดับ LQC** (ทั้งสอง γ, ทั้งสามพื้นหลังสสาร) และ **OPEN-CONSTRAINED** สำหรับ bounce ที่ $E_B\lesssim$ 1.09e+18 GeV (ต้องเป็นกลไกที่ปรับ $E_B$ ได้ เช่น DHOST); `OH-7` (Janus มหภาค) → ข้อจำกัด GW ที่ Mission 1 ระบุว่า "ผูกมัดที่สุด" **ยืนยันและเข้มขึ้น**: ไม่มีรอบใดผ่านแม้รอบเดียวที่ระดับ LQC

---

## 1. Setup, หน่วย และข้อสังเกตเรื่อง normalisation

- หน่วยเชิงตัวเลข $H_{\rm cl}=1$, $a_b=1$, $k_B=a_bH_{\rm cl}$ (ตาม Mission 1); สมการ mode ของ bounce แบนเป็น **scale-free** ⇒ $\lvert\beta_k\rvert^2$ เป็นฟังก์ชันของ $x=k/k_B$ ตามรูปทรงของพื้นหลังเท่านั้น; $E_B$ เข้ามาทาง $\epsilon=H_{\rm cl}^2/M^2=(E_B/M)^4/3$ เท่านั้น (ไม่มี back-reaction) — LQC: γ = 0.2375 ⇒ ε = 86.19 ($E_B$ = 9.77e+18 GeV), γ = 0.274 ⇒ ε = 56.13 ($E_B$ = 8.77e+18 GeV) ⇒ **ε > 1 หมายถึง $H_{\rm cl}>M$: bounce ของ LQC อยู่เหนือสเกลพลังค์แบบลดรูปเอง**
- $\mu=Ma h/\sqrt2$ ต่อ polarisation ($e\cdot e=2$) ⇒ $\mu''+(k^2-a''/a)\mu=0$ (SymPy, residual 0); $P_T=(4k^3/\pi^2M^2a^2)\lvert\mu\rvert^2$ ให้ de Sitter $2H^2/\pi^2M^2$ (มาตรฐาน, $r=16\epsilon_H$) — **ข้อสังเกต:** สัมประสิทธิ์ 2 ในโจทย์ให้ $H^2/\pi^2M^2$ (ต่ำไป 2 เท่า) จึงใช้ 4
- $\Omega_{\rm GW}(k)$ ต่อ $\ln k$ = $\epsilon x^4 n_k/3\pi^2$ = $P_T^{\rm prim}/24$ โดย $P_T^{\rm prim}=(8\epsilon/\pi^2)x^4n_k$ (ตรวจกับ Isaacson $(M^2/4)\langle\dot h^2\rangle$ แล้ว); วันนี้ $\Omega h^2=\Omega_{r0}h^2\,g_{\rm dil}\,\Omega_{\rm GW,b}$ ด้วยค่าคงที่เดียวกับ M6
- พื้นหลัง: **BG-1** LQC รังสี $a=(1+4t^2)^{1/4}$; **BG-2** LQC stiff $a=(1+9t^2)^{1/6}$; **BG-3** ekpyrosis $c=4$ ($w=13/3$) → รังสี ผ่าน $w(t)$ แบบ tanh ความกว้าง $t_w$ (แก้เชิงตัวเลข: ภาค bounce อินทิเกรต $(\ln a,H,\ln r)$ อิสระ ภาคไกลบังคับ constraint $H=\pm\sqrt{R(1-R)}$ ตรง ๆ — ดูส่วน 8); **BG-4** DHOST Ia $a=(1+t^2/t_B^2)^{1/4}$ ซึ่ง SymPy แสดงว่า **เท่ากับ BG-1 ทุกประการ** สำหรับ tensor modes ($c_T=1$, $\alpha_M=0$) เมื่อ $t_B=1/2H_{\rm cl}$ — จึงแก้ BG-4 ด้วย **ตัวแก้เวลาคอนฟอร์มัลแยกต่างหาก** เป็นการตรวจไขว้อิสระ และใช้ BG-4 สำหรับสแกน $E_B$ (DHOST ปรับ $E_B$ ได้ ต่างจาก LQC)
- Bogoliubov: เริ่มที่ WKB อันดับ 4 ($W=k-V/2k+(V''-V^2)/8k^3$) เมื่อ $\lvert V\rvert/k^2,\ \lvert V''-V^2\rvert/8k^4,\ \lvert V'\rvert/2k^3\le\eta=10^{-6}$ ทั้งสองฝั่ง แล้ว project $\beta=i(\mu f'-\mu'f)$

## 2. ส่วนที่ 1 — สเปกตรัม Bogoliubov แม่นตรงบน bounce ที่เรียบ

**ผลหลัก:**
1. **Stokes (UV):** SymPy หา singularity ซับซ้อนของ $a(t)$ ที่ $t_s=i/\sqrt C$ ⇒ $\kappa_{\rm stokes}=4\,{\rm Im}(\tau_s)k_B$ แบบ closed form: BG-1 $4\sqrt\pi\,\Gamma(3/4)/\Gamma(1/4)$ = 2.3963, BG-2 $2\sqrt\pi\,\Gamma(5/6)/\Gamma(1/3)$ = 1.4937; ค่าที่ fit จากหาง UV เชิงตัวเลข 2.4070 และ 1.4957 (ต่าง 0.45 % และ 0.14 %, assert < 2 %) — BG-3 ไม่มี closed form: κ = 0.751 ($t_w$=0.25) และ **ขึ้นกับความเรียบของการเปลี่ยน $w$**: 0.552 ($t_w$=0.1), 0.848 ($t_w$=1) ⇒ ยิ่งเปลี่ยนเร็ว หาง UV ยิ่งยาว
2. **IR แม่นตรง:** จาก zero modes $\mu_1=a$, $\mu_2=a\int d\tau/a^2$ (SymPy: transfer matrix det = 1) ⇒ $\lvert\beta_k\rvert^2\to D^2/x^2$, $D=\int_0^\infty dt/a^3=\sqrt\pi\,\Gamma(1/4)/4\Gamma(3/4)$ ⇒ $D^2$ = 1.718796; ตัวเลขตรงกับ closed form ถึง 1.9e-06 (จำกัดโดย η ของการ match WKB)
3. **Exact vs sharp:** $\Omega^{\rm exact}/\Omega^{\rm sharp}$ = 47 (BG-1), 111 (BG-2), 315 (BG-3); ยอด $x^4n_k$ อยู่ที่ $x$ = 1.39 (BG-1) — **เลย** จุดตัด $k_c=k_B/2$ ของสูตร sharp (88 % ของ $I_3$ อยู่ที่ $x>1/2$); $\max_kP_T^{\rm prim}$ ที่ γ = 0.2375 = 64 / 120 / 300 > 1 ทุกพื้นหลัง ⇒ **ข้อสรุปของ Mission 1 ว่า $P_T>1$ ไม่ใช่ artefact**

### ตาราง S — Sharp-Cutoff (M6) vs Exact Smooth-Bounce (γ = 0.2375)

| แบบจำลอง | $\kappa_{\rm stokes}$ (fit UV tail / closed form) | $\max_k P_T^{\rm prim}$ | $\Omega_{\rm GW}h^2$ | exact/sharp | IR $n_k x^2$ | $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ ($\mu_R=k_B$) [0.1 … 10 $k_B$] | $(\Delta S/S)_{\rm GW}$ |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| sharp cut-off M6 ($n_T$=2, คู่กับ BG-1) | ∞ (ตัดแข็ง) | 4.37 | 1.47e-06 | 1 | 0.250 | ไม่นิยาม (ไม่มีพลวัต) | 0.031 |
| **exact BG-1 LQC รังสี** | 2.4070 / 2.3963 | 64.4 | 6.83e-05 | 46.5 | 1.72 (slope -2.00) | +0.96 [-0.72 … +2.64] | 0.899 |
| sharp cut-off M6 ($n_T$=3, คู่กับ BG-2) | ∞ (ตัดแข็ง) | 4.37 | 9.79e-07 | 1 | — | ไม่นิยาม (ไม่มีพลวัต) | 0.026 |
| **exact BG-2 LQC stiff** | 1.4957 / 1.4937 | 119.8 | 1.08e-04 | 110.8 | 4.45e-07 (slope -0.20) | +0.91 [-2.86 … +4.68] | 1.531 |
| sharp cut-off M6 ($n_T$=2.29, คู่กับ BG-3) | ∞ (ตัดแข็ง) | 4.37 | 1.28e-06 | 1 | — | ไม่นิยาม (ไม่มีพลวัต) | 0.038 |
| **exact BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25)** | 0.7508 / (ไม่มี closed form) | 300.2 | 4.05e-04 | 315.4 | 0.0112 (slope -1.71) | +3.13 [-7.34 … +13.61] | 4.057 |
| exact BG-4 DHOST Ia (conformal solver) | 2.4070 | 64.4 | 6.83e-05 | 46.5 | = BG-1 | = BG-1 | = BG-1 |

### ตาราง N — สเปกตรัม Bogoliubov แม่นตรง $\lvert\beta_k\rvert^2$ (ตัวอย่างจากกริด $N_k$)

| พื้นหลัง | x=0.0001 | x=0.01 | x=0.1 | x=0.3 | x=1 | x=3 | x=10 | x=20 | $I_3=\int x^3n\,dx$ | $x_{\rm peak}$ ($x^4 n$) |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| BG-1 LQC รังสี | 1.72e+08 | 1.72e+04 | 1.70e+02 | 1.75e+01 | 8.09e-01 | 3.46e-03 | 1.32e-10 | 2.16e-21 | 1.4537 | 1.39 |
| BG-2 LQC stiff | 4.45e+01 | 1.40e+01 | 5.14e+00 | 2.39e+00 | 5.30e-01 | 2.00e-02 | 4.84e-07 | 1.51e-13 | 2.3088 | 2.62 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) | 1.12e+06 | 4.43e+02 | 1.08e+01 | 2.13e+00 | 3.45e-01 | 3.47e-02 | 1.57e-04 | 8.55e-08 | 6.0741 | 5.50 |
| BG-4 DHOST Ia (เวลาคอนฟอร์มัล) | 1.72e+08 | 1.72e+04 | 1.70e+02 | 1.75e+01 | 8.09e-01 | 3.46e-03 | 1.32e-10 | 2.16e-21 | 1.4537 | 1.39 |
| BG-3 ($t_w$ = 0.1) | 1.52e+06 | 5.95e+02 | 1.40e+01 | 2.66e+00 | 3.89e-01 | 2.91e-02 | 3.03e-04 | 1.22e-06 | 6.6302 | 6.80 |
| BG-3 ($t_w$ = 1.0) | 3.45e+05 | 1.42e+02 | 4.16e+00 | 1.01e+00 | 2.55e-01 | 4.05e-02 | 9.99e-05 | 2.06e-08 | 5.9181 | 4.45 |

### ตาราง K — หาง UV แบบ Stokes $\lvert\beta_k\rvert^2\simeq A\,x^p e^{-\kappa x}$ (fit ในหน้าต่าง $10^{-18}<n<10^{-3}$)

| พื้นหลัง | จุด | κ (2-par) | κ (3-par) [p] | κ (หาง) | κ closed form | ส่วนเบี่ยง (หาง) | A fit (2-par) | $A_{\rm pred}=4\cos^2\pi(q-\tfrac12)$ |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| BG-1 LQC รังสี | 16 | 2.4158 | 2.3835 [-0.29] | 2.4070 | 2.396280 | +4.5e-03 | 4.33 | 3.000 |
| BG-2 LQC stiff | 16 | 1.4987 | 1.4893 [-0.13] | 1.4957 | 1.493668 | +1.4e-03 | 1.61 | 1.382 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) | 14 | 0.7511 | 0.7504 [-0.01] | 0.7508 | — | — | 0.29 | — |
| BG-4 DHOST Ia (เวลาคอนฟอร์มัล) | 16 | 2.4158 | 2.3835 [-0.29] | 2.4070 | — | — | 4.33 | — |
| BG-3 ($t_w$=0.1) | 13 | 0.5520 | 0.5508 [-0.02] | 0.5522 | — | — | 0.08 | — |
| BG-3 ($t_w$=1.0) | 14 | 0.8481 | 0.8448 [-0.06] | 0.8472 | — | — | 0.49 | — |


## 3. ส่วนที่ 2 — Adiabatic regularisation อันดับ 4 และ back-reaction

**วิธี:** SymPy อนุมาน WKB อันดับ 4 จาก recursion แม่นตรง แล้วได้ counterterm ($\mathcal H=a'/a$, $'=d/d\tau$)
$E_\rho=k+\dfrac{\mathcal H^2}{2k}+\dfrac{3\mathcal H^4-2\mathcal H\mathcal H''+\mathcal H'^2}{8k^3}$, $E_p=\dfrac k3+\dfrac{\mathcal H^2-2\mathcal H'}{6k}+\dfrac{3\mathcal H^4-12\mathcal H^2\mathcal H'-2\mathcal H\mathcal H''+\mathcal H'^2+2\mathcal H'''}{24k^3}$;
ตรวจแล้ว: (i) รังสีแม่นตรง, (ii) Bunch–Davies ใน de Sitter เหลือ $O(k^{-5})$, (iii) **แต่ละอันดับอนุรักษ์แยกกัน** $E_n'=\mathcal H(E_n-3E^p_n)$ (residual 0). $\tilde\rho=\frac{1}{2\pi^2a^4}\big[\int_0^{k_{\max}}k^2(I_\rho-E_0-E_2)dk-e_4\ln(k_{\max}/\mu_R)+{\rm tail}\big]$ คือ ลบ $E_4=e_4/k^3$ เฉพาะ $k>\mu_R$ (พจน์ log-IR นี้คือ **ambiguity ของ counterterm แบบ $R^2$**: $d\tilde\rho/d\ln\mu_R=e_4/2\pi^2$ = 0.0253 ที่ bounce ของ BG-1)

**ผล:**
- $\tilde\rho_{\rm ren}(0)$ = +0.0334 $H_{\rm cl}^4$ (BG-1, $\mu_R=k_B$) ⇒ ที่ LQC $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = +0.96 (γ = 0.2375) / +0.63 (γ = 0.274); BG-2 +0.91, BG-3 +3.13 — **ความกำกวมของ $\mu_R$ มีขนาด O(1)** ที่ LQC ⇒ แม้แต่เครื่องหมายของพลังงาน GW ที่ bounce ก็ไม่ถูกกำหนดโดยทฤษฎี semiclassical
- พลังงาน GW เป็นลบชั่วคราว **ก่อน** bounce แล้วโตเป็นอนุภาคหลัง bounce: $a^4\tilde\rho$ ที่ 10 $t_B$ = 0.1564 เทียบกับค่าอนุภาค $I_3/\pi^2$ = 0.1473 (ส่วนต่างคือพจน์ vacuum-polarisation/interference ที่ยังสลายตาม $\mathcal H$)
- เกณฑ์ $\lvert\rho_{\rm GW}/\rho_c\rvert(0)<10^{-2}$: $E_B$ < 3.12e+18 GeV ($\mu_R=k_B$) หรือ < 2.42e+18 GeV (แย่สุดใน $\mu_R\in[0.1,10]k_B$) สำหรับ BG-1
- **Back-reaction (Picard):** พื้นหลัง LQC $H^2=R(1-R)$, $R=r_{\rm rad}+r_{\rm GW}$ กับ $r_{\rm GW}=\epsilon\tilde\rho_{\rm ren}/3$; พบว่า (ก) ถ้าใส่พจน์ local อันดับ 4 จากพื้นหลังปัจจุบัน การวนซ้ำจะเสียอนุพันธ์ทุกรอบ ($\ddot H$, $\dddot H$) จึงลู่ออก ⇒ ใช้ **reduction of order** (Parker–Simon: พจน์ $e_4$ จากพื้นหลังอันดับศูนย์ ซึ่งสอดคล้องถึง $O(\epsilon^2)$); (ข) พจน์ $-2\mathcal H'/6k$ ใน $E_p$ ป้อน $\dot H$ กลับทันทีด้วย gain ∝ $\epsilon k_{\max}^2$ — นี่คือ **runaway ที่ความถี่พลังค์ของ semiclassical gravity** ⇒ ฉายผลลัพธ์ลงบนคำตอบที่เรียบด้วย low-pass σ = $t_B/10$; ผลไม่กรอง: ε = 0.1: CONVERGED; ε = 0.5: DIVERGED (Picard runaway with under-relaxation down to 0.0625; r_GW(0) -> 0.00616)
- ผล: ลู่เข้าถึง ε = 0.5; ที่ ε = 0.1 $r_{\rm GW}(0)$: 1.0743e-03 (อันดับหนึ่ง หลังกรอง) → 1.0950e-03 (self-consistent, เลื่อน +1.93 %; ที่ ε = 0.5 เลื่อน +9.0 % ⇒ การเลื่อน ∝ ε ตามที่คาดสำหรับ back-reaction อันดับสอง); ε = 1: ไม่ลู่เข้าใน 30 รอบ (ขอบของโดเมน perturbative); **runaway ($r_{\rm GW}(0)\to\ge1$, bounce หายไป) ที่ ε ≥ 2** ⇒ ที่ LQC ไม่มีคำตอบ self-consistent แบบ perturbative

### ตาราง R — เทนเซอร์พลังงาน–ความเครียดที่ renormalise แบบ adiabatic อันดับ 4 (หน่วย $H_{\rm cl}^4$; $\rho/\rho_c=\epsilon\tilde\rho/3$)

| พื้นหลัง | $\tilde\rho(0)$ [$\mu_R$=0.1 / 1 / 10 $k_B$] | $\tilde p(0)$ ($\mu_R=k_B$) | $d\tilde\rho/d\ln\mu_R=e_4/2\pi^2$ | conservation (max rel) | UV tail | $a^4\tilde\rho$(10 $t_B$) vs $I_3/\pi^2$ | $E_B$ ที่ $\lvert\rho_{\rm GW}/\rho_c\rvert(0)<10^{-2}$ ($\mu_R=k_B$ / แย่สุด) |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| BG-1 LQC รังสี | -0.02491 / +0.03342 / +0.09174 | +0.14924 | 0.02533 | 4.4e-05 | 3.5e-03 | 0.1564 vs 0.1473 | 3.12e+18 / 2.42e+18 GeV |
| BG-2 LQC stiff | -0.09941 / +0.03182 / +0.16305 | +0.82104 | 0.05699 | 1.2e-05 | 2.3e-02 | 0.2301 vs 0.2339 | 3.16e+18 / 2.10e+18 GeV |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) | -0.25550 / +0.10903 / +0.47356 | +3.02765 | 0.15831 | 3.2e-05 | 9.5e-02 | 0.6249 vs 0.6154 | 2.32e+18 / 1.61e+18 GeV |

กริด k หนาแน่น (BG-1, $N_k$ = 2980): $\tilde\rho(0)$ = +0.0334184 (กริด log 120: +0.0334195); $a^4\tilde\rho$(10 $t_B$) = 0.15510; conservation 1.1e-06

### ตาราง R2 — โปรไฟล์เวลา $\rho_{\rm GW}^{\rm ren}(t)/\rho_c$ และ $p^{\rm ren}_{\rm GW}(t)/\rho_c$ ที่ LQC γ = 0.2375 (BG-1, $\mu_R=k_B$; $t_B=1/(2H_{\rm cl})$)

| $t/t_B$ | -10 | -4 | -2 | -1 | -0.5 | +0.0 | +0.5 | +1 | +2 | +4 | +10 |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\rho_{\rm GW}/\rho_c$ | +0.000 | -0.000 | -0.020 | -0.176 | +0.077 | +0.960 | +1.196 | +1.619 | +0.841 | +0.258 | +0.045 |
| $p_{\rm GW}/\rho_c$ | -0.000 | -0.001 | -0.058 | -0.108 | +2.944 | +4.288 | -4.101 | -1.176 | +0.207 | +0.078 | +0.020 |
| $\rho_{\rm rad}/\rho_c$ | 0.010 | 0.059 | 0.200 | 0.500 | 0.800 | 1.000 | 0.800 | 0.500 | 0.200 | 0.059 | 0.010 |

### ตาราง B — Back-reaction แบบ self-consistent (Picard; reduction of order สำหรับพจน์ local อันดับ 4; low-pass σ = $t_B$/10)

| ε | $E_B$ [GeV] | low-pass | สถานะ | รอบ | $\max\lvert\Delta r_{\rm GW}\rvert$ สุดท้าย | $r_{\rm GW}(0)$ อันดับหนึ่ง (กรองแล้ว) → self-consistent | การเลื่อนจาก back-reaction | constraint max | $\rho_{\rm GW}/\rho_{\rm tot}$ ($t$=10 $t_B$) |
|:---:|:---:|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| 0.01 | 1.01e+18 | σ=0.05 | CONVERGED | 2 | 2.6e-09 | +1.0743e-04 → +1.0764e-04 | +0.20 % | 9.7e-06 | 0.0005 |
| 0.1 | 1.80e+18 | σ=0.05 | CONVERGED | 4 | 8.2e-09 | +1.0743e-03 → +1.0950e-03 | +1.93 % | 9.6e-05 | 0.0052 |
| 0.5 | 2.70e+18 | σ=0.05 | CONVERGED | 25 | 6.2e-09 | +5.3714e-03 → +5.8527e-03 | +8.96 % | 4.7e-04 | 0.0258 |
| 1 | 3.21e+18 | σ=0.05 | not converged | 30 | 9.2e-05 | +1.0743e-02 → ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด +1.264e-02; สูงสุด 1.3e-02) | — | 9.5e-04 | 0.0513 |
| 2 | 3.81e+18 | σ=0.05 | DIVERGED (Picard runaway with under-relaxation down to 0.0625; r_GW(0) -> 1.01) | 15 | 6.7e-01 | +2.1486e-02 → ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด +4.075e-01; สูงสุด 1.0e+00) | — | 1.4e-02 | 0.7285 |
| 3 | 4.22e+18 | σ=0.05 | DIVERGED (Picard runaway with under-relaxation down to 0.25; r_GW(0) -> 1.66) | 3 | 1.3e+00 | +3.2228e-02 → ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด +4.048e-01; สูงสุด 1.7e+00) | — | 1.8e-02 | 0.8013 |
| 10 | 5.70e+18 | σ=0.05 | DIVERGED (Picard runaway with under-relaxation down to 1.0; r_GW(0) -> 20.7) | 1 | 2.1e+01 | +1.0743e-01 → ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด +1.074e-01; สูงสุด 2.1e+01) | — | 2.6e-02 | 0.9611 |
| 56.13 | 8.77e+18 | σ=0.05 | DIVERGED (Picard runaway with under-relaxation down to 1.0; r_GW(0) -> 1.68e+10) | 1 | 1.7e+10 | +6.0302e-01 → ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด +6.030e-01; สูงสุด 1.7e+10) | — | 4.2e-01 | 1.0000 |
| 86.19 | 9.77e+18 | σ=0.05 | DIVERGED (Picard runaway with under-relaxation down to 1.0; r_GW(0) -> 2.13e+13) | 1 | 4.1e+13 | +9.2596e-01 → ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด +9.260e-01; สูงสุด 2.1e+13) | — | 5.8e-01 | 1.0000 |
| 0.1 | 1.80e+18 | ไม่กรอง | CONVERGED | 20 | 7.8e-09 | +1.1140e-03 → +1.1399e-03 | +2.33 % | 3.6e-06 | 0.0052 |
| 0.5 | 2.70e+18 | ไม่กรอง | DIVERGED (Picard runaway with under-relaxation down to 0.0625; r_GW(0) -> 0.00616) | 7 | 2.0e-03 | +5.5699e-03 → ไม่มีคำตอบ (iterate สุดท้ายก่อนหยุด +6.114e-03; สูงสุด 6.2e-03) | — | 8.8e-05 | 0.0255 |


## 4. ส่วนที่ 3 — ความไม่เชิงเส้นและเพดาน thermalisation

- **SymPy (interaction scaling):** สำหรับคลื่นระนาบ collinear บน FLRW: polarisation เดียว ⇒ สมการ Euler–Lagrange ของ $\sqrt{-g}R$ **เป็นเชิงเส้นแม่นตรง**; สอง polarisation ($\det\gamma=1$) ⇒ **vertex อันดับสามหายไปแม่นตรง** ปฏิสัมพันธ์แรกเป็นอันดับสี่ — สำหรับคลื่นที่ไม่ collinear GR มี vertex $M^2h(\partial h)^2$ ⇒ ใช้ $\epsilon_{\rm nl}=h_{\rm rms}=\sqrt{P_T}$ (ประมาณแบบระมัดระวัง)
- ที่ LQC γ = 0.2375: $\epsilon_{\rm nl}$ ≫ 1, $h_{\rm rms}$ = 10, พลังงาน GW หลัง bounce = 4.2 × รังสี ⇒ **ทฤษฎีเชิงเส้น (และการนับ Bogoliubov) หมดความหมาย**; $E_{B,\max}^{\rm pert}$ ($\max P_T<10^{-2}$) = 1.09e+18 (BG-1), 9.33e+17 (BG-2), 7.42e+17 (BG-3) GeV
- **Thermalisation:** $T_b$ = 1.65 $M$ (γ = 0.2375) / 1.48 $M$ (γ = 0.274) — **trans-Planckian** ($s\sim T_b^2>M^2$) ⇒ หน้าตัด EFT $\sigma\sim c_\sigma s/M^4$ ใช้ไม่ได้; ช่วง $c_\sigma\in[1/64\pi,1]$ ให้จำนวนปฏิสัมพันธ์ระหว่าง bounce 1.0e-01 … 2.0e+01 ⇒ **ตัดสินไม่ได้** ว่ากราวิตอน thermalise หรือ free-stream. ถ้า thermalise: เพดาน $\Delta N^{\rm eq}_{\rm eff}=\frac87(\frac{11}{4})^{4/3}(\frac{g_{*s0}}{g_*})^{4/3}$ = 0.054 ⇒ z(Planck) = +0.63, z(P-ACT) = +1.83 (**ผ่าน**). หมายเหตุ: สูตรตามตัวอักษรในโจทย์ (ไม่มี $(11/4)^{4/3}$) ให้ 0.0139 ซึ่งผิดเพราะลืมการให้ความร้อน $e^\pm$ แก่โฟตอน

### ตาราง L — ความไม่เชิงเส้น (Isaacson / $\epsilon_{\rm nl}=\sqrt{P_T}$) ที่ LQC และ $E_{B,\max}^{\rm pert}$ ($\max_k P_T<10^{-2}$)

| พื้นหลัง | γ | $H_{\rm cl}/M$ | $\max P_T^{\rm prim}$ | $\epsilon_{\rm nl}$ | $h_{\rm rms}$ | $\rho_{\rm GW}/\rho_{\rm rad}$ หลัง bounce | $E_{B,\max}^{\rm pert}$ [GeV] |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| BG-1 LQC รังสี | 0.2375 | 9.28 | 64.4 | 8.03 | 10.08 | 4.23 | 1.09e+18 |
| BG-1 LQC รังสี | 0.274 | 7.49 | 42.0 | 6.48 | 8.13 | 2.76 | 1.09e+18 |
| BG-2 LQC stiff | 0.2375 | 9.28 | 119.8 | 10.95 | 12.70 | 6.72 | 9.33e+17 |
| BG-2 LQC stiff | 0.274 | 7.49 | 78.0 | 8.83 | 10.25 | 4.38 | 9.33e+17 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) | 0.2375 | 9.28 | 300.2 | 17.33 | 20.60 | 25.11 | 7.42e+17 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) | 0.274 | 7.49 | 195.5 | 13.98 | 16.62 | 16.35 | 7.42e+17 |
| BG-4 DHOST Ia (เวลาคอนฟอร์มัล) | 0.2375 | 9.28 | 64.4 | 8.03 | 10.08 | 4.23 | 1.09e+18 |
| BG-4 DHOST Ia (เวลาคอนฟอร์มัล) | 0.274 | 7.49 | 42.0 | 6.48 | 8.13 | 2.76 | 1.09e+18 |

### ตาราง T — Graviton thermalisation ที่ bounce (ช่วงความไม่แน่นอน $c_\sigma\in[1/64\pi,\,1]$)

| γ | $T_b/M$ ($T_b$ GeV) | trans-Planckian | $\Gamma_{gX}/H_{\rm cl}$ ที่ $T_b$ | $N_{\rm int}$ ตลอด bounce | $T_{\rm dec}$ [GeV] (GR) | thermalise? |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0.2375 | 1.647 (4.01e+18) | ใช่ | 8.4e-02 … 1.7e+01 | 1.0e-01 … 2.0e+01 | 1.56e+18 … 9.14e+18 | ไม่ (c_σ min) / ใช่ (c_σ max) |
| 0.274 | 1.480 (3.60e+18) | ใช่ | 6.1e-02 … 1.2e+01 | 7.3e-02 … 1.5e+01 | 1.56e+18 … 9.14e+18 | ไม่ (c_σ min) / ใช่ (c_σ max) |

เพดาน thermal: $\Delta N_{\rm eff}^{\rm eq}$ = 0.0535 (สูตรตามตัวอักษรที่ไม่มี $(11/4)^{4/3}$: 0.0139) ⇒ z(Planck) = +0.63, z(P-ACT-LB) = +1.83


## 5. ส่วนที่ 4 — การสะสมหลายวัฏจักร

- **SymPy:** (i) recursion decohered $n_{m+1}=(1+2\lvert\beta\rvert^2)n_m+\lvert\beta\rvert^2$ ⇔ $n_m=\frac12[(1+2\lvert\beta\rvert^2)^m-1]$; (ii) ค่าเฉลี่ยเฟสสุ่มของ composition แบบ coherent ให้ recursion เดียวกันแม่นตรง; (iii) วัฏจักร periodic เหมือนกันทุกประการ: $T^m=U_{m-1}(x)T-U_{m-2}(x)\mathbb 1$ ⇒ $\lvert\beta_m\rvert^2=\lvert\beta\rvert^2U_{m-1}(x)^2$, $x={\rm Re}(\alpha e^{-i\theta})$ (Chebyshev)
- **การโตแบบ stimulated ครอบงำโดย IR:** $n_k\propto x^{-2}$ ⇒ $\int x^3n_m\,dx\propto k_{\rm IR}^{4-2m}$ สำหรับ m ≥ 3 ⇒ $E_{B,\max}(m)$ ยุบแบบ exponential ตาม m: 10 วัฏจักร 5.80e+00 / 7.31e+08 / 1.19e+17 GeV, 10³ วัฏจักร 10^-2112 / 10^-1101 / 10^-84 GeV, 10⁶ วัฏจักร 10^-2134041 / 10^-1121457 / 10^-102386 GeV ($x_{\rm IR}$ = 1e-4 / 1e-2 / 1)
- **Coherent (Floquet):** ที่ $x$ ≈ 1.01: สัดส่วน band = 0.46, อัตราโตต่อรอบ decohered 0.94 vs coherent สูงสุด 1.60 (เฉลี่ยเฟส 1.52) ⇒ ความ coherent **ทำให้แย่ลง** ไม่ใช่ดีขึ้น
- $n_{\max}$ (เกณฑ์ BBN อย่างเดียว; ค่าในวงเล็บเรียงตาม $x_{\rm IR}$ = 1e-4 / 1e-2 / 1): $E_B$ = 1e16 GeV → (3 / 4 / 29); 1e17 GeV → (2 / 3 / 19); 1e18 GeV → (2 / 2 / 9) — ถ้ารวมเกณฑ์ perturbative ด้วย ให้ดูตาราง M
- **เอนโทรปี squeezing ต่อ bounce:** $(\Delta S/S)_{\rm GW}$ = 0.90 (BG-1), 1.53 (BG-2), 4.06 (BG-3) ที่ γ = 0.2375 (sharp-cutoff ให้ 0.031) — **O(1) ต่อ bounce ที่ LQC**: GW squeezing เพียงอย่างเดียวผลิตเอนโทรปีในระดับเดียวกับที่ Mission 1 ประเมินว่าต้องใช้ปิดปีกอดีต Tolman (≳ 1.6 ต่อ bounce) — แต่ในระบบที่ไม่เชิงเส้นและ semiclassical ใช้ไม่ได้ (ส่วน 3–4) จึงเป็นข้อบ่งชี้ ไม่ใช่ผลที่เชื่อถือได้

### ตาราง M — $E_{B,\max}(m)$ [GeV] หลัง $m$ วัฏจักร (decohered stimulated, BG-1); ข้อจำกัดรวม = min(BBN, P-ACT 2σ, $\max P_T<10^{-2}$)

| $x_{\rm IR}=k_{\rm IR}/k_B$ | เกณฑ์ | m=1 | m=2 | m=3 | m=5 | m=10 | m=20 | m=50 | m=100 | m=1000 | m=1e+06 |
|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e-4 | BBN | 3.58e+18 | 1.45e+18 | 2.20e+16 | 1.56e+12 | 4.23e+01 | 2.20e-20 | 10^-84 | 10^-190 | 10^-2111 | 10^-2134040 |
| 1e-4 | P-ACT 2σ | 2.74e+18 | 1.11e+18 | 1.69e+16 | 1.20e+12 | 3.24e+01 | 1.69e-20 | 10^-84 | 10^-190 | 10^-2111 | 10^-2134040 |
| 1e-4 | perturbative | 1.09e+18 | 6.85e+17 | 5.03e+15 | 2.71e+11 | 5.80e+00 | 2.65e-21 | 10^-85 | 10^-191 | 10^-2112 | 10^-2134041 |
| 1e-4 | **รวม** | 1.09e+18 | 6.85e+17 | 5.03e+15 | 2.71e+11 | 5.80e+00 | 2.65e-21 | 10^-85 | 10^-191 | 10^-2112 | 10^-2134041 |
| 1e-2 | BBN | 3.58e+18 | 1.73e+18 | 2.27e+17 | 1.70e+15 | 5.34e+09 | 3.70e-02 | 10^-35 | 10^-91 | 10^-1100 | 10^-1121456 |
| 1e-2 | P-ACT 2σ | 2.74e+18 | 1.33e+18 | 1.74e+17 | 1.31e+15 | 4.09e+09 | 2.84e-02 | 10^-35 | 10^-91 | 10^-1101 | 10^-1121456 |
| 1e-2 | perturbative | 1.09e+18 | 6.85e+17 | 5.18e+16 | 2.96e+14 | 7.31e+08 | 4.46e-03 | 10^-36 | 10^-92 | 10^-1101 | 10^-1121457 |
| 1e-2 | **รวม** | 1.09e+18 | 6.85e+17 | 5.18e+16 | 2.96e+14 | 7.31e+08 | 4.46e-03 | 10^-36 | 10^-92 | 10^-1101 | 10^-1121457 |
| 1 | BBN | 4.08e+18 | 3.28e+18 | 2.79e+18 | 2.08e+18 | 8.48e+17 | 9.31e+16 | 8.09e+13 | 6.14e+08 | 10^-83 | 10^-102385 |
| 1 | P-ACT 2σ | 3.13e+18 | 2.51e+18 | 2.14e+18 | 1.59e+18 | 6.50e+17 | 7.14e+16 | 6.20e+13 | 4.71e+08 | 10^-83 | 10^-102385 |
| 1 | perturbative | 1.09e+18 | 8.18e+17 | 6.30e+17 | 3.88e+17 | 1.19e+17 | 1.13e+16 | 9.54e+12 | 7.23e+07 | 10^-84 | 10^-102386 |
| 1 | **รวม** | 1.09e+18 | 8.18e+17 | 6.30e+17 | 3.88e+17 | 1.19e+17 | 1.13e+16 | 9.54e+12 | 7.23e+07 | 10^-84 | 10^-102386 |

| พื้นหลัง ($x_{\rm IR}=10^{-4}$, รวม) | m=1 | m=2 | m=3 | m=5 | m=10 | m=20 | m=50 | m=100 | m=1000 | m=1e+06 |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| BG-1 LQC รังสี | 1.09e+18 | 6.85e+17 | 5.03e+15 | 2.71e+11 | 5.80e+00 | 2.65e-21 | 10^-85 | 10^-191 | 10^-2112 | 10^-2134041 |
| BG-2 LQC stiff | 9.33e+17 | 7.76e+17 | 6.91e+17 | 4.64e+17 | 2.53e+16 | 2.11e+12 | 4.71e-03 | 1.74e-27 | 10^-467 | 10^-488600 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) | 7.42e+17 | 6.23e+17 | 2.19e+17 | 1.46e+14 | 1.67e+06 | 2.21e-10 | 10^-57 | 10^-137 | 10^-1566 | 10^-1587981 |

### ตาราง M2 — $n_{\max}(E_B)$: จำนวนวัฏจักรสูงสุดที่ผ่านเกณฑ์ (BG-1, decohered)

| $E_B$ [GeV] | BBN ($x_{\rm IR}$=1e-4 / 1e-2 / 1) | P-ACT 2σ ($x_{\rm IR}$=1e-4 / 1e-2 / 1) |
|:---:|:---:|:---:|
| 1e10 | 6 / 9 / 50 | 5 / 9 / 50 |
| 1e11 | 5 / 8 / 50 | 5 / 8 / 50 |
| 1e12 | 5 / 7 / 50 | 5 / 7 / 50 |
| 1e13 | 4 / 7 / 50 | 4 / 6 / 50 |
| 1e14 | 4 / 6 / 49 | 4 / 6 / 47 |
| 1e15 | 3 / 5 / 39 | 3 / 5 / 38 |
| 1e16 | 3 / 4 / 29 | 3 / 4 / 28 |
| 1e17 | 2 / 3 / 19 | 2 / 3 / 18 |
| 1e18 | 2 / 2 / 9 | 2 / 2 / 7 |
| 1e19 | 0 / 0 / 0 | 0 / 0 / 0 |

(ค่า 50 = ขอบบนของการสแกน m = 1…50 ก่อนช่วง 100…1e6; ค่าในตาราง M ใช้ตรวจ m ใหญ่)

### ตาราง M3 — วัฏจักรแบบ coherent (Floquet) vs decohered: อัตราการโตของ $n$ ต่อรอบ (BG-1)

(คอลัมน์สุดท้าย = $(1/m)\ln\langle U_{m-1}(x)^2\rangle_\theta$ ที่ m = 50: รวมการโตแบบ secular $\propto m^2$ ใกล้ขอบ band ด้วย จึงอาจเกินค่า max ของ band เมื่อ band แคบมาก — เปรียบเทียบกับ decohered ที่โต $\propto m$ ในกรณีเดียวกัน)

| $x$ | $\lvert\beta\rvert^2$ | band fraction $(2/\pi)\arccos(1/\lvert\alpha\rvert)$ | decohered $\ln(1+2\lvert\beta\rvert^2)$ | coherent max $2\ln(\lvert\alpha\rvert+\lvert\beta\rvert)$ | coherent เฉลี่ยเฟส (m=50) |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 0.00953 | 1.89e+04 | 0.995 | 10.5 | 11.2 | 11 |
| 0.0981 | 1.77e+02 | 0.952 | 5.87 | 6.56 | 6.38 |
| 0.315 | 1.58e+01 | 0.843 | 3.48 | 4.17 | 4.04 |
| 1.01 | 7.84e-01 | 0.461 | 0.943 | 1.6 | 1.52 |
| 1.91 | 5.89e-02 | 0.152 | 0.111 | 0.481 | 0.445 |
| 2.91 | 4.33e-03 | 0.042 | 0.00862 | 0.131 | 0.137 |
| 4.95 | 2.78e-05 | 0.003 | 5.56e-05 | 0.0105 | 0.0788 |

### ตาราง M4 — เอนโทรปี squeezing ต่อ bounce $(\Delta S/S)_{\rm GW}$ (∝ $\epsilon^{3/4}$)

| พื้นหลัง | $a^3 s_{\rm GW}$ [$k_B^3$] | γ=0.2375 | γ=0.274 | sharp-cutoff M6 (γ=0.2375) | ค่าที่ $E_B=10^{16}$ GeV |
|:---|:---:|:---:|:---:|:---:|:---:|
| BG-1 LQC รังสี | 0.2352 | 0.899 | 0.652 | 0.031 | 9.65e-10 |
| BG-2 LQC stiff | 0.4004 | 1.531 | 1.110 | 0.026 | 1.64e-09 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) | 0.8158 | 4.057 | 2.941 | 0.038 | 4.36e-09 |


## 6. ส่วนที่ 5 — เทียบค่าสังเกตการณ์จริง

- **LQC (ทั้งสอง γ, ทั้งสามพื้นหลัง): FALSIFIED** ที่ BBN, Planck $N_{\rm eff}$ และ P-ACT-LB (free-streaming) — ตาราง O; ทางรอดทางเดียวคือ thermalised ceiling ที่เป็น CONDITIONAL
- **DHOST Ia (BG-4) ที่ $E_B$ = 1e15–1e18 GeV: PASS** ทุกเกณฑ์ GW: $\Omega_{\rm GW}h^2$ = 7.5e-21 … 7.5e-09, $\max P_T$ = 7.1e-15 … 7.1e-03; z(P-ACT) = +1.43 มาจาก $N_{\rm eff}^{\rm SM}$ = 3.044 เทียบ 2.86 ± 0.13 เอง (ความตึงของ SM ไม่ใช่ของแบบจำลอง)
- $r_{0.05}$: สเปกตรัม IR $\propto k^2$ ทำให้ $r$ เล็กจนไม่มีความหมายทุกกรณี (PASS, ไม่ชี้ขาด)
- **ความถี่:** $f_{\rm peak}$ = 1.5e+07 … 1.5e+10 Hz สำหรับ $E_B$ = 1e15 … 1e18 GeV (แถบ MHz–GHz/HFGW) ⇒ LISA/ET/LVK เห็นเฉพาะหาง IR $\Omega\propto f^2$ ที่ต่ำกว่าความไวหลายสิบอันดับ — **ไม่มีลายเซ็นที่ตรวจได้ในอนาคตอันใกล้** (ตาราง D)

### ตาราง O — Observational scorecard (z = (pred − obs)/σ, σ = stat ⊕ syst ตาม OBSERVATIONAL_BENCHMARKS_2026.md)

| กรณี | $E_B$ [GeV] | $\Omega_{\rm GW}h^2$ (BBN ≤ 1.232e-6) | $\Delta N_{\rm eff}$ | z Planck (2.99±0.17) | z P-ACT-LB (2.86±0.13) | $r_{0.05}$ (BK18 < 0.036) | $f_{\rm peak}$ [Hz] |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| LQC gamma=0.2375 [BG-1] | 9.77e+18 | 6.83e-05 (×5.5e+01) **FALSIFIED** | 1.22e+01 | +72.05 **FALSIFIED** | +95.22 **FALSIFIED** | 3.0e-44 PASS | 1.48e+11 |
| LQC gamma=0.2375 [BG-2] | 9.77e+18 | 1.08e-04 (×8.8e+01) **FALSIFIED** | 1.94e+01 | +114.25 **FALSIFIED** | +150.41 **FALSIFIED** | 1.4e-92 PASS | 2.79e+11 |
| LQC gamma=0.2375 [BG-3] | 9.77e+18 | 4.05e-04 (×3.3e+02) **FALSIFIED** | 7.24e+01 | +425.97 **FALSIFIED** | +558.04 **FALSIFIED** | 4.4e-53 PASS | 5.85e+11 |
| LQC gamma=0.274 [BG-1] | 8.77e+18 | 4.45e-05 (×3.6e+01) **FALSIFIED** | 7.94e+00 | +47.04 **FALSIFIED** | +62.51 **FALSIFIED** | 2.4e-44 PASS | 1.33e+11 |
| DHOST Ia E_B=1e15 GeV [BG-4] | 1.00e+15 | 7.51e-21 (×6.1e-15) **PASS** | 1.34e-15 | +0.32 **PASS** | +1.42 **PASS** | 3.2e-52 PASS | 1.51e+07 |
| DHOST Ia E_B=1e16 GeV [BG-4] | 1.00e+16 | 7.51e-17 (×6.1e-11) **PASS** | 1.34e-11 | +0.32 **PASS** | +1.42 **PASS** | 3.2e-50 PASS | 1.51e+08 |
| DHOST Ia E_B=1e17 GeV [BG-4] | 1.00e+17 | 7.51e-13 (×6.1e-07) **PASS** | 1.34e-07 | +0.32 **PASS** | +1.42 **PASS** | 3.2e-48 PASS | 1.51e+09 |
| DHOST Ia E_B=1e18 GeV [BG-4] | 1.00e+18 | 7.51e-09 (×6.1e-03) **PASS** | 1.34e-03 | +0.33 **PASS** | +1.43 **PASS** | 3.2e-46 PASS | 1.51e+10 |
| LQC gamma=0.2375 [thermalised ceiling, CONDITIONAL] | 9.77e+18 | 3.00e-07 (×2.4e-01) **PASS** | 5.35e-02 | +0.63 **PASS** | +1.83 **PASS** | — | — |
| LQC gamma=0.274 [thermalised ceiling, CONDITIONAL] | 8.77e+18 | 3.00e-07 (×2.4e-01) **PASS** | 5.35e-02 | +0.63 **PASS** | +1.83 **PASS** | — | — |

### ตาราง D — $\Omega_{\rm GW}(f)h^2$ ที่แถบเครื่องวัด (ความไวเป็น INPUT ภายนอก benchmark file)

| กรณี | LISA (3 mHz) | ET (100 Hz) | LVK O3 (25 Hz) | HFGW (1 MHz) | HFGW (1 GHz) |
|:---|:---:|:---:|:---:|:---:|:---:|
| LQC gamma=0.2375 [BG-1] | 6.4e-32 (ไม่) | 7.1e-23 (ไม่) | 4.5e-24 (ไม่) | 7.1e-15 (ไม่) | 7.1e-09 (ไม่) |
| LQC gamma=0.2375 [BG-2] | 9.8e-56 (ไม่) | 1.6e-38 (ไม่) | 8.1e-41 (ไม่) | 2.6e-23 (ไม่) | 5.3e-12 (ไม่) |
| LQC gamma=0.2375 [BG-3] | 1.1e-36 (ไม่) | 2.4e-26 (ไม่) | 1.0e-27 (ไม่) | 3.4e-17 (ไม่) | 2.6e-10 (ไม่) |
| LQC gamma=0.274 [BG-1] | 5.2e-32 (ไม่) | 5.8e-23 (ไม่) | 3.6e-24 (ไม่) | 5.8e-15 (ไม่) | 5.8e-09 (ไม่) |
| DHOST Ia E_B=1e15 GeV [BG-4] | 6.7e-40 (ไม่) | 7.5e-31 (ไม่) | 4.7e-32 (ไม่) | 7.4e-23 (ไม่) | 2.1e-100 (ไม่) |
| DHOST Ia E_B=1e16 GeV [BG-4] | 6.7e-38 (ไม่) | 7.5e-29 (ไม่) | 4.7e-30 (ไม่) | 7.5e-21 (ไม่) | 3.5e-22 (ไม่) |
| DHOST Ia E_B=1e17 GeV [BG-4] | 6.7e-36 (ไม่) | 7.5e-27 (ไม่) | 4.7e-28 (ไม่) | 7.5e-19 (ไม่) | 3.9e-13 (ไม่) |
| DHOST Ia E_B=1e18 GeV [BG-4] | 6.7e-34 (ไม่) | 7.5e-25 (ไม่) | 4.7e-26 (ไม่) | 7.5e-17 (ไม่) | 7.4e-11 (ไม่) |

ความไวอ้างอิง: LISA (3 mHz): 1e-13 — LISA L3 PLS ~1e-13 (Caprini et al. 2016/2019); ET (100 Hz): 1e-12 — ET-D PLS ~1e-12 (ET design report 2020); LVK O3 (25 Hz): 1e-08 — LVK O3 isotropic bound Omega<5.8e-9 (h=0.68 -> 2.7e-9 h^2; conservative 1.2e-8); HFGW (1 MHz): 1e+20 — no competitive bound: proposals reach Omega >> 1 at MHz; HFGW (1 GHz): 1e+25 — no competitive bound at GHz (Aggarwal et al. 2021 review)

### ตาราง E — สแกน $E_B$ (DHOST Ia / BG-4: เฉพาะ ε ที่เปลี่ยน)

| $E_B$ [GeV] | ε | $\max P_T^{\rm prim}$ | $\Omega_{\rm GW}h^2$ exact | sharp M6 | $\Delta N_{\rm eff}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e10 | 9.48e-35 | 7.08e-35 | 7.51e-41 | 1.61e-42 | 1.34e-35 |
| 1e11 | 9.48e-31 | 7.08e-31 | 7.51e-37 | 1.61e-38 | 1.34e-31 |
| 1e12 | 9.48e-27 | 7.08e-27 | 7.51e-33 | 1.61e-34 | 1.34e-27 |
| 1e13 | 9.48e-23 | 7.08e-23 | 7.51e-29 | 1.61e-30 | 1.34e-23 |
| 1e14 | 9.48e-19 | 7.08e-19 | 7.51e-25 | 1.61e-26 | 1.34e-19 |
| 1e15 | 9.48e-15 | 7.08e-15 | 7.51e-21 | 1.61e-22 | 1.34e-15 |
| 1e16 | 9.48e-11 | 7.08e-11 | 7.51e-17 | 1.61e-18 | 1.34e-11 |
| 1e17 | 9.48e-07 | 7.08e-07 | 7.51e-13 | 1.61e-14 | 1.34e-07 |
| 1e18 | 9.48e-03 | 7.08e-03 | 7.51e-09 | 1.61e-10 | 1.34e-03 |
| 1e19 | 9.48e+01 | 7.08e+01 | 7.51e-05 | 1.61e-06 | 1.34e+01 |


## 7. Convergence & Cross-check

- Radau (Jacobian วิเคราะห์) vs DOP853 ที่ $k/k_B$ = 0.05, 1, 5 ทั้งสามพื้นหลัง: ต่างไม่เกิน 7.9e-11
- ตัวแก้เวลาคอนฟอร์มัล (BG-4) vs เวลาคอสมิก (BG-1): ต่าง ≤ 5.1e-10 ที่ $x\le10$
- $N_k$ 120 → 240: $\Delta I_3/I_3$ ≤ 6.9e-07, $\Delta\tilde\rho(0)/\tilde\rho(0)$ = 1.9e-05 (BG-1); $k_{\max}$ 30 → 40: $\Delta\tilde\rho(0)$ = 4.9e-05 (BG-1), 2.6e-02 (BG-3, adiabatic series ลู่เข้าช้าเพราะ $t_w$ เล็ก); rtol 1e-12 → 1e-11: $\Delta I_3$ ≤ 9.7e-10; η 1e-6 → 1e-7: $\Delta I_3$ ≤ 2.3e-09
- **Wronskian:** $\lvert W-i\rvert/(1+2n)$ ≤ 7.5e-11 ทุก mode ทุกพื้นหลัง; เกณฑ์ **สัมบูรณ์** $\lvert W-i\rvert<10^{-10}$ ผ่าน BG-1 117/120, BG-2 120/120, BG-3 84/120, BG-4 96/120 — mode IR ที่ $n\sim10^4$–$10^8$ มี floor ของ double precision $\sim10^{-16}\times2n$ จาก cancellation ใน ${\rm Im}(h\dot h^*)$ ⇒ **เกณฑ์สัมบูรณ์ไม่ผ่านสำหรับ mode เหล่านี้ (รายงานตามจริง)** ในขณะที่ความแม่นยำสัมพัทธ์ของ $n_k$ ยืนยันด้วย Radau และ closed form IR

### ตาราง X — Convergence & cross-check

| การทดสอบ | ผล |
|:---|:---|
| Wronskian BG-1 LQC รังสี (ทุก k) | max $\lvert W-i\rvert$ = 1.0e-10 (117/120 < 1e-10); max $\lvert W-i\rvert/(1+2n)$ = 6.4e-12 |
| Wronskian BG-2 LQC stiff (ทุก k) | max $\lvert W-i\rvert$ = 8.5e-11 (120/120 < 1e-10); max $\lvert W-i\rvert/(1+2n)$ = 7.5e-11 |
| Wronskian BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25) (ทุก k) | max $\lvert W-i\rvert$ = 5.0e-09 (84/120 < 1e-10); max $\lvert W-i\rvert/(1+2n)$ = 1.0e-11 |
| Wronskian BG-4 DHOST Ia (เวลาคอนฟอร์มัล) (ทุก k) | max $\lvert W-i\rvert$ = 1.4e-09 (96/120 < 1e-10); max $\lvert W-i\rvert/(1+2n)$ = 4.3e-12 |
| Radau vs DOP853 BG-1|x=0.05 | n = 6.856965540951e+02 vs 6.856965541009e+02 (rel 8.5e-12) |
| Radau vs DOP853 BG-1|x=1.0 | n = 8.096317512842e-01 vs 8.096317512849e-01 (rel 8.4e-13) |
| Radau vs DOP853 BG-1|x=5.0 | n = 2.465284693817e-05 vs 2.465284693780e-05 (rel 1.5e-11) |
| Radau vs DOP853 BG-2|x=0.05 | n = 7.365241006137e+00 vs 7.365241006656e+00 (rel 7.0e-11) |
| Radau vs DOP853 BG-2|x=1.0 | n = 5.304740320651e-01 vs 5.304740321069e-01 (rel 7.9e-11) |
| Radau vs DOP853 BG-2|x=5.0 | n = 9.313869787929e-04 vs 9.313869788539e-04 (rel 6.6e-11) |
| Radau vs DOP853 BG-3|x=0.05 | n = 3.167969317867e+01 vs 3.167969317893e+01 (rel 8.2e-12) |
| Radau vs DOP853 BG-3|x=1.0 | n = 3.448344687629e-01 vs 3.448344687661e-01 (rel 9.3e-12) |
| Radau vs DOP853 BG-3|x=5.0 | n = 6.882546492070e-03 vs 6.882546492120e-03 (rel 7.3e-12) |
| BG-1 LQC รังสี: N_k=240,kmax=30 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +9.1e-10; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -1.9e-05; max W rel 6.4e-12 |
| BG-1 LQC รังสี: N_k=120,kmax=20 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +1.4e-09; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = +2.8e-04; max W rel 6.4e-12 |
| BG-1 LQC รังสี: N_k=120,kmax=40 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +1.3e-09; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -4.9e-05; max W rel 6.4e-12 |
| BG-1 LQC รังสี: N_k=120,kmax=30,rtol=1e-11 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = -3.9e-11; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -2.4e-05; max W rel 6.8e-11 |
| BG-1 LQC รังสี: N_k=120,kmax=30,eta=1e-7 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +2.3e-09; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -2.2e-06; max W rel 1.2e-11 |
| BG-2 LQC stiff: N_k=240,kmax=30 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +4.9e-13; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -3.7e-04; max W rel 7.6e-11 |
| BG-2 LQC stiff: N_k=120,kmax=20 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = -6.9e-09; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = +6.6e-03; max W rel 7.6e-11 |
| BG-2 LQC stiff: N_k=120,kmax=40 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +4.5e-13; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -8.5e-04; max W rel 7.5e-11 |
| BG-2 LQC stiff: N_k=120,kmax=30,rtol=1e-11 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = -9.7e-10; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -1.3e-04; max W rel 1.0e-09 |
| BG-2 LQC stiff: N_k=120,kmax=30,eta=1e-7 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = -3.6e-10; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -3.9e-05; max W rel 4.3e-10 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25): N_k=240,kmax=30 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +6.9e-07; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -1.4e-02; max W rel 1.1e-11 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25): N_k=120,kmax=20 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = -2.0e-04; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = +1.4e-01; max W rel 1.1e-11 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25): N_k=120,kmax=40 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +1.0e-06; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -2.6e-02; max W rel 1.0e-11 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25): N_k=120,kmax=30,rtol=1e-11 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = -8.0e-11; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -1.2e-05; max W rel 1.1e-10 |
| BG-3 ekpyrotic c=4 → รังสี ($t_w$=0.25): N_k=120,kmax=30,eta=1e-7 vs N_k=120,kmax=30 | Δ$I_3$/$I_3$ (∝ $\Omega_{\rm GW}^{\rm exact}$) = +4.0e-10; Δ$\tilde\rho(0)$/$\tilde\rho(0)$ = -2.2e-06; max W rel 2.7e-11 |
| BG-4 (conformal τ) vs BG-1 (cosmic t) | max rel diff = 1.3e-05 (n>1e-18), 5.1e-10 (x ≤ 10) |
| BG-2 conformal τ cross-check | max rel diff = 7.0e-11 |
| IR closed form BG-1 ($n x^2\to D^2$ = 1.7187964545) | rel dev 1.9e-06 |


## 8. ข้อบกพร่อง/ข้อจำกัดที่พบระหว่างทาง (ซื่อตรง)

1. **เกณฑ์ Wronskian สัมบูรณ์ < 1e-10 ไม่ผ่านใน mode IR** (เหตุผลเชิง double precision ข้างต้น) — ใช้เกณฑ์สัมพัทธ์แทนและรายงานทั้งสองค่า
2. **Back-reaction ไม่ใช่ "Picard ล้วน":** ต้องใช้ reduction of order สำหรับพจน์ $e_4$ และ low-pass σ = $t_B/10$ จึงจะลู่เข้า; ถ้าไม่กรอง ε = 0.5 ลู่ออก (ตาราง B) — การกรองเป็นการเลือกคำตอบ perturbative (เรียบ) ไม่ใช่ผลของทฤษฎีเต็ม; constraint residual ของพื้นหลังที่ back-react แล้ว (ตาราง B) วัดความไม่สอดคล้องอันดับ $O(\epsilon^2)$ จาก reduction of order
3. **BG-3:** การแก้แบบ $(\ln a,H,\ln r)$ อิสระทั้งเส้นล้มเหลว — $\delta=H^2-R(1-R)$ เป็น first integral แม่นตรง ทำให้ round-off ~1e-14 ทำตัวเป็นค่าคงที่จักรวาลและแช่แข็ง $H$ ที่ $t\gtrsim10^7$ ⇒ แก้โดยบังคับ constraint ในภาคไกล; κ และ $\tilde\rho$ ของ BG-3 ขึ้นกับ $t_w$ (ตาราง K, N) และ adiabatic series ลู่เข้าช้า (UV tail ใหญ่กว่า BG-1)
4. **BG-2 normalisation:** ถือว่า stiff fluid reheat เป็นรังสีทันทีที่ bounce (กรณีดีที่สุด); ถ้าเฟส stiff ยาว $\Omega_{\rm GW}$ โตขึ้น $\propto(a_{\rm rh}/a_b)^2$
5. **IR cutoff ของหลายวัฏจักร:** ผลขึ้นกับ $k_{\rm IR}$ อย่างรุนแรง (ฟิสิกส์: mode ที่ใหญ่กว่า horizon ตลอดวัฏจักรไม่ใช่ "อนุภาค"); รายงานสามค่าแทนการเลือกค่าเดียว; สมมติวัฏจักรเหมือนกัน (comoving $k_B$ เท่าเดิม) และไม่มีการเจือจางจากการผลิตเอนโทรปี
6. **Thermalisation:** ใช้ EFT cross-section นอกโดเมน ($T_b>M$) ⇒ ตาราง T เป็นเพียง order-of-magnitude band
7. **ความไวของเครื่องวัด** (LISA/ET/LVK/HFGW) ไม่อยู่ใน `OBSERVATIONAL_BENCHMARKS_2026.md` ⇒ ใช้ค่าอ้างอิงภายนอกที่ระบุแหล่งในตาราง D (INPUT)

## 9. คำแนะนำชี้ขาดสำหรับ Mission 3

**เลือก (ก) Sub-Planckian covariant DHOST Ia + cubic action (`OH-10`)** ด้วยเหตุผลเชิงตัวเลขจากรอบนี้:
1. bounce ระดับ LQC ถูกตัดทิ้งโดยอิสระจากเนื้อสสาร (BG-1/2/3) และจากรายละเอียดของ cutoff — ทางเดียวที่เหลือคือ bounce ที่ $E_B\lesssim$ 1.09e+18 GeV (perturbative, $\max P_T<10^{-2}$) ซึ่งต้องการกลไกที่ **ปรับ $E_B$ ได้อย่างอิสระจาก $\rho_c$** — LQC ทำไม่ได้ (ε ถูกตรึงด้วย γ) แต่ DHOST Ia ทำได้ และ BG-4 แสดงว่า tensor sector ของ DHOST Ia ($c_T=1$) **ผ่านทุกเกณฑ์ GW** ที่ $E_B$ = 1e15–1e18 GeV
2. ภายใน $E_B\lesssim10^{18}$ GeV สิ่งที่ยังไม่ได้ทดสอบคือ scalar sector/cubic interactions ($f_{\rm NL}$, ghost/gradient stability, strong coupling ของ DHOST ที่ bounce) — ซึ่งคือ `OH-10` พอดี
3. **(ข) Bounded Cyclic Ekpyrotic ภายใน $E_{B,\max}$ ไม่แนะนำเป็นลำดับแรก:** $E_{B,\max}$ ยุบแบบ exponential ตามจำนวนวัฏจักร (10³ วัฏจักร ⇒ 10^-2112 … 10^-84 GeV) เพราะ stimulated amplification ของ mode IR — วัฏจักรจำนวนมากจะรอดได้ก็ต่อเมื่อมีการเจือจาง GW ต่อรอบ ≳ $\ln(1+2\lvert\beta_{\rm IR}\rvert^2)$ (เช่น entropy production หรือ thermalisation) ซึ่งเป็นกลไกเพิ่มที่ยังไม่มี — ควรกลับมาทำ (ข) หลังจาก (ก) กำหนด $E_B$ และกลไก bounce ได้แล้ว และต้องรวมการเจือจางต่อรอบเข้าไปตั้งแต่ต้น
