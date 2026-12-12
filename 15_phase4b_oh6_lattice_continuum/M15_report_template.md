# REPORT M15 — Phase 4B · Mission 10: OH-6 — Continuum Limit ของ 3D SU(2)-Higgs และ SU(2)×U(1)_Y-Higgs บน Lattice, Counterterm 2-loop แบบ Exact, DR 4D→3D และการทำนาย T_c^EW จากหลักการแรก

> ไฟล์นี้สร้างอัตโนมัติด้วย `M15_report_tables.py` จาก `results/M15_results.json`: ทุกตัวเลขในรายงานมาจาก JSON ไม่มีตัวเลขที่พิมพ์ด้วยมือ (ยกเว้นสัมประสิทธิ์ในสูตร)
> โค้ดหลัก `M15_OH6_lattice_continuum.py` (`--parts 1,2,3,4,5`) · ตารางทั้งหมด `results/M15_tables.md` · log `results/M15_log.txt` · pre-registration `results/preregistration_M15.json` (เขียนก่อนมีผล production)

---

## 0. คำตัดสิน (Executive Verdict)

**คำตัดสิน v2.2 (OH-6):** {{x:verdict}}

{{x:flags}}

| คำถามชี้ขาด | คำตอบ (ตัวเลขจาก JSON) |
|---|---|
| (1) x_phys หลัง DR 2-loop เทียบค่า LO ของ Phase 3 และ endpoint x_c | {{x:q1}} |
| (2) continuum transition เป็น crossover หรือไม่ (FSS exponent ≈ 0, B₄ → 2/3); y_c^cont และ χ²/dof ของ fit linear เทียบ quadratic ใน 1/β_G | {{x:q2}} |
| (3) U(1)_Y shift ที่ z_phys (B_i แบบ non-compact) | {{x:q3}} |
| (4) T_c^EW เทียบค่าอ้างอิงด้วย budget 6 แหล่ง และนัยต่อ FP-1/FP-2 | {{x:q4}} |

### Scorecard (OH-6)

{{t:score}}

---

## 1. ทฤษฎี 3D, lattice action และ counterterm 2-loop

### 1.1 ทฤษฎีสนามยังผล 3D (หลัง DR)

$$
S=\int d^3x\Big[\tfrac14F^a_{ij}F^a_{ij}+\tfrac14B_{ij}B_{ij}+(D_i\phi)^\dagger D_i\phi+m_3^2(\mu_3)\,\phi^\dagger\phi+\lambda_3(\phi^\dagger\phi)^2\Big],
\qquad x=\frac{\lambda_3}{g_3^2},\quad y=\frac{m_3^2(\mu_3=g_3^2)}{g_3^4},\quad z=\frac{g_3'^2}{g_3^2}
$$

DR (KLRS 1996, hep-ph/9508379): MS-bar couplings ที่ μ₀ จาก on-shell (1-loop) → running 2-loop ถึง μ_4D → superheavy (n ≠ 0) → heavy (A₀, B₀ ที่ m_D, m_D′ และ h₃, h₃′, h₃″) → light (x, y, z). μ_4D กลาง = 2πTe^{−γ_E} = {{v:part_2/mu4D_central_over_T~%.4f}} T (c_μ = {{v:part_2/c_mu_central~%.4f}}), สแกน c_μ ∈ [{{v:part_2/mu_scan_2loop/0/c_mu~%g}}, {{v:part_2/mu_scan_2loop/-1/c_mu~%g}}] (μ_4D ∈ [πT, 4πT]).

### 1.2 Lattice action (รูปแบบ DR16; U(1) แบบ non-compact)

$$
S=\beta_G\sum_{x,i<j}\big(1-\tfrac12{\rm Tr}P_{ij}\big)+\frac{\beta_Y}{2}\sum_{x,i<j}\alpha_{ij}^2-\beta_H\sum_{x,i}\tfrac12{\rm Tr}\big[\Phi^\dagger(x)U_i(x)\Phi(x+i)e^{-i\alpha_i(x)\sigma_3}\big]+\beta_2\sum_xR^2+\beta_4\sum_xR^4
$$

$$
\beta_G=\frac{4}{g_3^2a},\quad \beta_Y=\frac{\beta_G}{z},\quad \beta_H=\frac{8}{\beta_G},\quad \beta_4=\frac{x\,\beta_H^2}{\beta_G}=\frac{64x}{\beta_G^3},\quad \beta_2=\beta_H\Big(3+\frac{8\,y_{\rm bare}}{\beta_G^2}\Big)
$$

(DR16 พิมพ์ β₄ = β_H²/β_G โดยไม่มี x: SymPy residual เทียบสูตรที่พิมพ์ = `β_H²(x−1)/β_G` บันทึกไว้ใน Part 1(a))

### 1.3 Counterterm 2-loop แบบ exact (Laine 1995; Laine–Rajantie 1998) ที่ μ₃ = g₃²

$$
y=y_{\rm bare}+\frac{\Sigma\beta_G}{32\pi}(3+z+12x)+\frac{1}{16\pi^2}\Big[f_{2m}(x,z)\Big(\ln\frac{3\beta_G}{2}+\zeta\Big)+C(x,z)\Big],\qquad
f_{2m}=\frac{51}{16}-\frac{9z}{8}-\frac{5z^2}{16}+9x-12x^2+3xz
$$

$$
C=\tfrac32\Big(\tfrac{15\Sigma^2}{32}+\tfrac58+\tfrac{\pi\Sigma}{6}-\tfrac{11\delta}{4}-3\rho+2\kappa_1-\kappa_4\Big)+\tfrac38z\Big(\tfrac{\Sigma^2}{4}-1-2\delta\Big)+\tfrac1{16}z^2\Big(\tfrac{\Sigma^2}{4}-1-2\delta-8\rho\Big)+9x\Big(\tfrac{\Sigma^2}{4}-\delta\Big)+3xz\Big(\tfrac{\Sigma^2}{4}-\delta\Big)
$$

ที่ μ₃ = g₃² และ a = 4/(g₃²β_G): ln(6/(aμ₃)) = ln(3β_G/2) — log ของ lattice หักล้างกับ running ของ m₃²(μ₃) ซึ่งมีสัมประสิทธิ์ f_2m เดียวกัน (พิสูจน์ด้วย SymPy ใน Part 1(c)). Order parameter:

$$
\frac{\langle\phi^\dagger\phi\rangle}{g_3^2}=\langle R^2\rangle-\frac{\Sigma\beta_G}{8\pi}-\frac{3+z}{16\pi^2}\Big(\ln\frac{3\beta_G}{2}+\zeta+\frac{\Sigma^2}{4}-\delta\Big)
$$

{{t:consts}}

### 1.4 Observables และ normalisation

- O = R̄² = Σ_x R²_x / V; χ̃ = (4L/β_G)³ Var(R̄²) = V g₃⁶ Var(φ†φ/g₃²) (ไร้มิติ, normalise แบบ continuum); d⟨φ†φ/g₃²⟩/dy = −χ̃ (fluctuation–dissipation; ความชันถูกคำนวณด้วย finite difference แยกต่างหากเพื่อตรวจโค้ด)
- χ ในหน่วยของ DR16 (V T ⟨[(φ†φ)_V − ⟨φ†φ⟩]²⟩ ด้วยสนาม 3D) = χ̃ / (g₃²/T); d⟨φ†φ/T²⟩/dT = (g₃²/T) χ̃ dy/dT
- χ_L = (4L/β_G)³ Var(hop/3V) (hopping term); B₄ = 1 − ⟨O⁴⟩/(3⟨O²⟩²) (รูป Challa–Landau–Binder; → 2/3 สำหรับ crossover)
- reweighting ใน y: dS/dy = (64/β_G³) Σ_x R² (exact); Ferrenberg–Swendsen แบบ MBAR (Newton) ด้วยน้ำหนัก N_k/g_k, g_k = 2τ_int,k; error = blocked jackknife (ตัด block เดียวกันในทุก run พร้อมกัน)
- T_c: ตำแหน่ง peak ของ χ̃ → L → ∞ ต่อ β_G (fit c/(Lg₃²)³) → a → 0 (linear ใน 1/β_G; quadratic เป็น systematic) → แก้ y_DR(T_c) = y_c^cont

---

## 2. Part 1 — การพิสูจน์เชิงสัญลักษณ์, Watson Σ และการทดสอบ kernel

### 2.1 SymPy residuals (ต้องเป็น `0` ทุกตัว)

{{t:proofs}}

ส่วนเหลือของ ln μ_4D ที่อันดับ 2-loop (บันทึกแยก ไม่ใช่ residual ของเอกลักษณ์ เพราะถูกตัดที่อันดับนั้นโดยการสร้าง):

{{t:remainders}}

### 2.2 Watson Σ ถึง 30 หลัก

{{t:watson}}

### 2.3 External validation ของ map + counterterm (ข้อมูล lattice ที่ตีพิมพ์ ผ่านสูตรของเรา)

{{t:extval}}

### 2.4 Kernel tests 1A และ 1B

**1A — kernel C (C99 + OpenMP, xoshiro256++, Kennedy–Pendleton heatbath + overrelaxation ของ SU(2), Higgs และ U(1) non-compact) เทียบ Python reference ทีละ bit หลัง 1 HB + 1 OR sweep:**

{{t:t1a}}

**1B — Schwinger–Dyson identity (= 4 ต่อ site ทุกค่า parameter):**

{{t:t1b}}

---

## 3. Part 2 — Dimensional reduction 4D → 3D

### 3.1 SM inputs และ registry v2.1

{{t:inputs}}

registry: {{v:part_2/registry/verdict~%s}}; ค่าอ้างอิง T_EW ใน registry = {{v:part_2/registry/T_EW/val~%.1f}} ± {{v:part_2/registry/T_EW/err~%.1f}} GeV

### 3.2 MS-bar couplings

{{t:msbar}}

### 3.3 ตาราง DR สำหรับ T ∈ [{{v:part_2/table/0/T~%g}}, {{v:part_2/table/-1/T~%g}}] GeV (central chain)

{{t:drtable}}

**x_phys = x(T = {{v:part_2/at_160/T~%g}} GeV) = {{v:part_2/x_phys~%.5f}}**, z_phys = {{v:part_2/z_phys~%.5f}}, g₃²/T = {{v:part_2/user_hints/g3sq_over_T/value~%.5f}}, y(160) = {{v:part_2/user_hints/y/value~%+.5f}}; ค่า pre-registered x_phys = {{v:part_2/x_phys_prereg~%.4f}}, z_phys = {{v:part_2/z_phys_prereg~%.4f}} (สอดคล้อง: {{v:part_2/prereg_consistent}})

### 3.4 μ_4D invariance

{{t:muscan}}

### 3.5 Variants ของ DR และการแพร่ของ input

{{t:variants}}

{{t:inprop}}

### 3.6 เทียบกับ DR16 (digitized จาก `params.eps` ของ arXiv:1508.07161, parse เป็นข้อมูลเท่านั้น)

{{t:dr16cmp}}

### 3.7 ตรวจค่าที่ spec แนะนำ (ไม่ได้สมมติ)

{{t:hints}}

---

## 4. Part 3 — Monte Carlo

### 4.1 กริด production (pre-registered ก่อนมีผล)

{{t:grid}}

### 4.2 3A — first-order control (x = {{v:part_3/x_3A/0~%.4f}}, β_G = {{v:part_3/bG_3A/0~%g}})

{{t:a3}}

### 4.3 Convergence table ต่อ (β_G, L) (ตารางต่อ run อยู่ในภาคผนวก)

{{t:ens}}

### 4.4 L → ∞ ต่อ β_G

{{t:inf}}

### 4.5 Continuum limit a → 0 (z = 0)

{{t:cont}}

### 4.6 FSS และ B₄ — ทดสอบ crossover

{{t:fss}}

### 4.7 Phase 3 cross-check (x = {{v:part_3/x_P3x/0~%.2f}}, β_G = {{v:part_3/bG_P3x/0~%g}})

{{t:p3x}}

### 4.8 3C — U(1)_Y shift ที่ (x_phys, z_phys)

{{t:u1}}

### 4.9 Tests 1C, 1D และการตรวจ reweighting

{{t:tests}}

---

## 5. Part 4 — T_c^EW และนัยทางฟิสิกส์

### 5.1 Inversion และ budget 6 แหล่ง

{{t:tc}}

z_obs = (T_c − T_ref)/σ_M15, z_comb = (T_c − T_ref)/√(σ_M15² + σ_ref²) โดย T_ref = {{v:part_5/t_obs/val~%.1f}} ± {{v:part_5/t_obs/err~%.1f}} GeV (registry `obs.T_EW` = {{v:part_5/t_obs/registry_val~%.1f}} ± {{v:part_5/t_obs/registry_err~%.1f}}); PASS ≤ 2, TENSION 2–5, FALSIFIED > 5 (pre-registered)

### 5.2 T_c ตาม μ_4D (ช่วง [πT, 4πT])

{{t:tcmu}}

### 5.3 T_c ที่ β_G จำกัด เทียบ DR16

{{t:tcbeta}}

แยกส่วนต่างจาก DR16 เป็นส่วนที่มาจาก lattice (y_c ที่ x เดียวกัน) และส่วนที่มาจาก DR (การแปลง y ↔ T):

{{t:dr16dec}}

### 5.4 ความกว้างและความชันของ crossover

{{t:width}}

### 5.5 FP-1 / FP-2

{{t:fp}}

---

## 6. Part 5 — Head-to-head และคำตัดสิน

{{t:h2h}}

DR16 (อ้างจาก TeX): T_c = {{v:part_5/dr16_quoted/T_c~%.1f}} ± {{v:part_5/dr16_quoted/T_c_err~%.1f}} GeV (abstract); continuum fit ใน Sec. 4 = {{v:part_5/dr16_quoted/T_c_cont_fit~%.2f}} ± {{v:part_5/dr16_quoted/T_c_cont_fit_err~%.2f}} GeV; cross-over region {{v:part_5/dr16_quoted/region_lo_GeV~%g}}–{{v:part_5/dr16_quoted/region_hi_GeV~%g}} GeV; y = 0 ที่ T = {{v:part_5/dr16_quoted/T_at_y0_GeV~%.1f}} GeV

**คำตัดสิน:** {{x:verdict}}

---

## 7. ข้อจำกัดและความซื่อสัตย์ทางวิทยาศาสตร์

{{x:limits}}

---

## 8. เกณฑ์ตัดสินและการเปลี่ยนแปลงหลัง pre-registration

{{t:crit}}

{{t:dev}}

---

## 9. Provenance, การรันซ้ำ และเอกสารอ้างอิง

```
python3 M15_OH6_lattice_continuum.py --parts 1,2          # proofs, Watson, tests 1A/1B, DR
python3 m15_mc.py results/raw/plans/prodA.json --workers 4  # production MC (pre-registered plans)
python3 m15_mc.py results/raw/plans/prodB.json --workers 4
python3 M15_OH6_lattice_continuum.py --parts 3,4,5        # analysis, T_c, verdict
python3 M15_report_tables.py                              # tables + this report
```

{{x:meta}}

{{x:runlog}}

{{t:prov}}

{{t:refs}}

---

## ภาคผนวก A — Convergence table ต่อ run

{{t:runs}}
