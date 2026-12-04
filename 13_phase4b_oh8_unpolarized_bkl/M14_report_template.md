# REPORT M14 — Phase 4B · Mission 9: OH-8 Unpolarized BKL Spikes + Back-Reacting Ekpyrosis และ Bounce-Entry Survivability ของ FP-1/FP-2

> ไฟล์นี้สร้างอัตโนมัติด้วย `M14_report_tables.py` จาก `results/M14_results.json`: ทุกตัวเลขในรายงานมาจาก JSON ไม่มีตัวเลขที่พิมพ์ด้วยมือ
> โค้ดหลัก `M14_OH8_unpolarized_bkl_ekpyrotic.py` (Parts 1–5) · ตารางทั้งหมด `results/M14_tables.md` · log `results/M14_log.txt`

---

## 0. คำตัดสิน (Executive Verdict)

**คำตัดสิน:** {{x:verdict}}

**เงื่อนไขที่คำตัดสินพึ่งพา:** {{x:conditions}}

| คำถามชี้ขาด | คำตอบ (ตัวเลขจาก JSON) |
|---|---|
| (1) solver CMC ที่ Q ≠ 0 สร้าง unpolarized spike จริงหรือไม่ (vacuum benchmark) และสอดคล้องกับ Phase 3 polarized หรือไม่? | {{x:q1}} |
| (2) unpolarized spikes ทำให้ basin ที่ถูกกดเรียบหดลงเท่าไรที่ c = 4 และ c = 5 และมี SPIKE-PUNCTURED หรือไม่? | {{x:q2}} |
| (3) DBI (c_Φ² < 1) ช่วยหรือทำให้การกด spike แย่ลง? | {{x:q3}} |
| (4) โปรไฟล์ปลายช่วงหดตัว (รวม worst spike pixel) ข้าม FP-1/FP-2 ได้หรือไม่ ผ่าน CMB หรือไม่ และ Ω_σ^{crit,bounce} เท่าไร? | {{x:q4}} |

### Scorecard (OH-8 Survivability & 2026 Observational)

{{t:score}}

---

## 1. ระบบสมการ, gauge และตัวแปร

เมตริก T²-symmetric (Gowdy-type, unpolarized เมื่อ Q ≠ 0) ลายเซ็น (−,+,+,+), M_Pl,red = 1, θ ∈ [0, 2π):

$$
ds^2=-N^2dt^2+e^{2\alpha}d\theta^2+R\left[e^{P}(dx+Q\,dy)^2+e^{-P}dy^2\right],\qquad R=e^{\lambda}
$$

สสาร: $S_m=\int\sqrt{-g}\,[P_K(X)-V(\Phi)]$, $X=g^{\mu\nu}\partial_\mu\Phi\partial_\nu\Phi$, $V=-V_0e^{-c\Phi}$; canonical $P_K=-X/2$; DBI (kinetic term ของ FP-1) $P_K=-L_4(\sqrt{1+X/L_4}-1)$ ซึ่งให้ $c_\Phi^2=1+X/L_4$.

**Gauge:** shift เป็นศูนย์ และ slice มี mean curvature คงที่ (CMC) $K=3|H|=3e^{\tau}$, กล่าวคือ $\tau=\ln|K/3|$ (ช่วงหดตัว H < 0). lapse $N=N_n e^{-\tau}$ แก้จากสมการ elliptic ของ CMC ทุก stage ของ RK4. **ไม่ได้ใช้พิกัดสุญญากาศ $\det g_{AB}=t^2$** เพราะ V(Φ) ≠ 0.

ตัวแปร Hubble-normalized ($E=e^{-\alpha}/|H|$, $y^2=-V/(3H^2)$, $\Sigma^2=S_+^2+S_-^2+S_\times^2=\Omega_\sigma$):

$$
\alpha_\tau=N_n(2S_+-1),\quad \lambda_\tau=-2N_n(1+S_+),\quad P_\tau=-2\sqrt3N_nS_-,\quad Q_\tau=-2\sqrt3N_ne^{-P}S_\times,\quad \Phi_\tau=-\sqrt6N_nc_\Phi x
$$

constraint ที่ติดตามตลอด free evolution (ไม่มี constraint projection): $\mathcal C_H=1-\Sigma^2-\rho/3-\Omega_{\rm grav}$ และ $\mathcal C_M=E\,\mathcal M_\theta$; ความเร็ว Gowdy $v=-\sqrt3S_-/(1+S_+)$ และกฎ bounce $v\to2-v$ ที่ $Q_\theta\neq0$.

**Ekpyrotic attractor:** $x=c/\sqrt6$, $y^2=c^2/6-1$, $N_n=2/c^2$; อัตราการกด shear $d\ln\Omega_\sigma/d\tau=12/c^2-2$ และความโค้ง $4/c^2-2$.

**ตัวเลขสาร:** FD4 + Kreiss–Oliger (KO6, σ = {{v:p1.settings/sigma_ko|%g}}), RK4 (CFL {{v:p1.settings/cfl|%g}}, Δτ_max = {{v:p1.settings/dtmax|%g}}), หน้าต่างการหดตัว Δτ = {{v:p1.settings/TAU_END|%g}}, Ω_grad,0 = {{v:p1.settings/G0|%g}}. การจำแนก: GS ถ้า max_θ Ω_σ < {{v:p1.settings/OM_SMOOTH|%g}} ที่ทางเข้า bounce; SP ถ้า f_s ≥ 0.95 แต่ไม่ใช่ GS (SP ตามนิยาม spec: apex Ω_σ(θ*) ≥ {{v:p1.settings/OM_KASNER|%g}} หรือความโค้งไม่ถูกกด); KT ถ้า f_K ≥ 0.5 (สัดส่วนปริมาตรที่ Ω_σ ≥ {{v:p1.settings/OM_KASNER|%g}}); PARTIAL กรณีอื่น. ปริมาตรถ่วงด้วย $e^{\alpha+\lambda}$.

---

## 2. ความโปร่งใส (อ่านก่อนตีความตัวเลข)

1. **ค่าอ้างอิงอ่านอย่างเดียว:** `inputs/v2_master_metrics.json` และ `inputs/M13_results.json` (คัดลอกพร้อม provenance; SHA-256 อยู่ใน `p1.provenance`). FP-1/FP-2 ของ Part 4 เป็น port ของ forward model ของ M13 ซึ่งตรวจเทียบ M13 แล้ว (ตาราง 6.0).
2. **ข้อมูลเริ่มต้นทุกชุดแก้ Hamiltonian + momentum constraint** ก่อน integrate (max ‖C_H‖_∞(0) = {{v:p2.cons/CH_inf_0|%.1e}}, ‖C_M‖_∞(0) = {{v:p2.cons/CM_inf_0|%.1e}}). ข้อมูลที่สร้างไม่ได้ถูกบันทึกเป็น INFEASIBLE พร้อมเหตุผล ไม่ถูกแทนด้วยโปรไฟล์ที่ละเมิด constraint.
3. **U3 ถูกจำกัดด้วย momentum constraint:** flux ของสนาม $x\Phi'$ บังคับ $\partial_\theta S_+$ จึงมี shear floor; แอมพลิจูด δΦ ตามแผนเดิมที่ใหญ่เกิน floor ถูกรายงานเป็น "สร้างไม่ได้" และ U3 ถูก evolve ที่สัดส่วนของ δΦ_max แทน.
4. **β ของ CMB:** ใช้ proxy β := Σ(t_B + 20) ของ pixel (สมมติฐานเงื่อนไข). ขอบ |β| < {{v:ref.m6.beta_bound|%.4e}} มาจาก registry (m6.beta_bound).
5. **separate universe:** แต่ละ pixel ข้าม FP-1/FP-2 bounce แยกกัน (homogeneous bounce ต่อ pixel). ตัวแปรเข้า: Ω_σ(θ), Ω_grad(θ) (ส่งเป็น radiation หรือ stiff ทั้งสองแบบ) และ δΦ_entry = ln(y²(θ)/y²_att)/c.

---

## 3. Part 1 — SymPy residual-0, mpmath 40 หลัก และ benchmarks

{{t:proofs}}

### 3.1 Benchmark 1A — homogeneous limit (PDE N = 64 vs DOP853 rtol 10⁻¹³)

{{t:b1A}}

### 3.2 Benchmark 1B — polarized (Q = 0), c = 4 เทียบ Phase 3 OH-8

{{t:b1B}}

{{x:b1B_note}}

### 3.3 Benchmark 1C — vacuum unpolarized spike (V = 0, Q_θ(θ*) = 0, v₀ = 1.5)

{{t:b1C}}

---

## 4. Part 2 — Unpolarized phase diagram (U1 / U2 / U3, c = 4, c = 5, DBI)

### 4.1 U1: GW แบบ unpolarized หลายโหมด (f_Q = 0 คือ polarized)

{{t:u1}}

### 4.2 U2: spike ที่ก่อตัวแล้ว (Q_θ(θ*) = 0, v(θ*) > 1)

{{t:u2}}

### 4.3 U3: Φ(θ), Φ̇(θ) ไม่สม่ำเสมอ + unpolarized GW

{{t:u3}}

### 4.4 แถว DBI (c = 5)

{{t:dbi_rows}}

### 4.5 ขอบเขตระหว่าง regime (bisection 9 ขั้น)

{{t:thr}}

### 4.6 polarized vs unpolarized

{{t:cmp}}

{{t:counts}}

### 4.6b กลไกของ SP / PARTIAL / KT: PDE เทียบ ultralocal Bianchi I

โปรไฟล์เริ่มต้นเดียวกันถูก evolve แบบ ultralocal (แต่ละ pixel เป็น Bianchi I ไม่มี gradient) ที่หน้าต่างเดียวกัน. "apex ultralocal" = worst pixel ค้าง Kasner (Ω_σ ≥ 0.3) ทั้งใน PDE และ ultralocal → การค้างเป็นผลแบบ homogeneous ไม่ได้มาจาก spike/gradient; "gradient/spike เป็นตัวขัดขวาง" = ค้างเฉพาะใน PDE.

{{t:attr}}

### 4.7 constraint และ ultralocal Bianchi I

{{t:cons}}

---

## 5. Part 3 — การลู่เข้า (N = 256, 512, 1024, 2048 + Δτ/2) และ DBI

### 5.1 การลู่เข้า

{{t:conv}}

### 5.1b ตำแหน่งและเวลาของ constraint violation (rerun ข้อมูลเริ่มต้นเดียวกันด้วย snapshot ทุก Δτ = 0.25)

spectral tail = สัดส่วนกำลังใน 1/4 บนของ wavenumber ที่กริดแยกได้; tail ที่เกิน 10⁻⁸ คือสัญญาณว่าโครงสร้างเริ่มแคบกว่าที่กริดแยกได้.

{{t:convloc}}

### 5.2 DBI vs canonical

{{t:dbi_cmp}}

---

## 6. Part 4 — Bounce-entry survivability ของ FP-1 และ FP-2

### 6.0 Port validation

{{t:port}}

### 6.1 Homogeneous entry probes (fold / cusp / superluminal)

{{t:entry}}

### 6.2 β กับ shear ขาเข้า และขอบ CMB

{{t:cmb}}

### 6.3 แผนที่ pixel → bounce

{{t:pixmap}}

### 6.3b δ(Δ ln a(θ)) ข้าม bounce: apex เทียบพื้นหลังของโปรไฟล์เดียวกัน

พื้นหลัง = median ของ pixel ในโปรไฟล์เดียวกัน; คอลัมน์ "เทียบ fiducial" คือเทียบกับ attractor ที่เป็นเนื้อเดียวกัน (Ω_σ = 0, δΦ = 0).

{{t:ddlna}}

### 6.4 Worst pixel บนกริดละเอียด

{{t:fine}}

### 6.5 Ω_σ^{crit,bounce}

{{t:crit}}

### 6.6 จุดเริ่มเกิด local bounce failure: polarized vs unpolarized

{{t:onset}}

### 6.7 3+1D ultralocal Bianchi IX + ekpyrosis c = 5 (กำแพง V_M(β/√6), P2-D1)

{{t:bix}}

---

## 7. Part 5 — Head-to-head และขอบเขตของ claim

### 7.1 ตารางเปรียบเทียบหัวชนหัว

{{t:h2h}}

### 7.2 ขอบเขตของ claim OH-8

{{t:scope}}

---

## 8. ข้อจำกัดและงานเปิด

{{x:limits}}

## 9. ขั้นต่อไป

{{x:next}}

## 10. การรันซ้ำ

```
cd 13_phase4b_oh8_unpolarized_bkl
python3 M14_OH8_unpolarized_bkl_ekpyrotic.py --parts 1,2,3,4,5 --nproc 4   # แต่ละ part เขียน results/partials/part_part<n>.json
python3 M14_report_tables.py                                                # -> results/M14_tables.md และ REPORT_M14_OH8_UNPOLARIZED_BKL.md
```

{{x:runlog}}
