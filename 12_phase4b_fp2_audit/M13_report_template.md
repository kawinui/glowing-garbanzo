# REPORT M13 — Phase 4B · Mission 8: Full Nonlinear Audit ของ Heavy-Mediator FP-2

> ไฟล์นี้สร้างอัตโนมัติด้วย `M13_report_tables.py` จาก `results/M13_results.json`: ทุกตัวเลขในรายงานมาจากไฟล์ JSON นี้ ไม่มีตัวเลขที่พิมพ์ด้วยมือ
> โค้ดหลักคือ `M13_fp2_full_nonlinear_audit.py` (Parts 1–5), ตารางทั้งหมดอยู่ที่ `results/M13_tables.md` และ log อยู่ที่ `results/M13_log.txt`

---

## 0. คำตัดสิน (Executive Verdict) — รายงานจุด FP-2 fiducial ก่อน (Zero Sycophancy)

**คำตัดสิน:** {{x:verdict}}

**เงื่อนไขที่คำตัดสินพึ่งพา:** {{x:conditions}}

| คำถามชี้ขาด | คำตอบ (ตัวเลขจาก JSON) |
|---|---|
| (1) FP-2 ไม่มีขั้วที่ S3/S4 (contour 96 จุด) และผ่าน 50-digit covariant FD, minimal matter, Planck f_NL^equil และ 20-cycle plug-in หรือไม่? | {{x:q1}} |
| (2) c2 ≈ {{v:p5.pv.fp2/c2|%.4g}} กับ c_Φ²(t_B) = {{v:p2.fid.cphi2_tB|%.5f}} บี้ Λ_sc^(3,4) จนหน้าต่าง E_B แคบกว่า FP-1 หรือไม่? | {{x:q2}} |
| (2b) เทอมที่ทิ้ง −(∂J̃)²/(2M_H⁴) เล็กหรือไม่? | {{x:q2b}} |
| (3) มีจุด FP-2b ที่ชนะ FP-1 หรือไม่? | {{x:q3}} |

{{t:verdict}}

### กับดักทั้ง 5 ข้อ

| กับดัก | ผลตรวจ |
|---|---|
| (ก) Λ_sc ยุบ | {{x:trap_a}} |
| (ข) R_{4/2} และเทอม X³ ที่ทิ้ง | {{x:trap_b}} |
| (ค) M_H,eff² > 0 และ χ_H | {{x:trap_c}} |
| (ง) fold / cusp | {{x:trap_d}} |
| (จ) c_π = ∞ และ superluminality ใน UV เหนือ M_H | {{x:trap_e}} |

---

## 1. Action, สัญกรณ์ และค่าคงที่

ใช้ลายเซ็น (−,+,+,+), X < 0, ρ + p = 2XP_X และ c_Φ² = P_X/(P_X + 2XP_XX) ตลอดทั้งรายงาน:

$$
S=\int d^4x\sqrt{-g}\Big[\tfrac{R}{2}-\mu_0\,\mathrm{sech}^4\phi_c\sqrt{-X_c}-\tfrac{X}{2}+c_2X^2+s_g\sqrt{2c_2\hat\kappa}\,X\,U+\tfrac35\mu_0h_0\,\mathrm{sech}^5\phi_c+V_0\,\mathrm{sech}(c\Phi)+\tfrac{\hat\kappa}{2}U^2\Big],
\qquad U=\mathrm{sech}^4\phi_c\,(\Phi-\lambda\phi_c)
$$

ค่าคงที่ fiducial ของ FP-2 (อ่านจาก JSON):

| μ0 | h0 | V0 | c | c2 | κ̂ | λ | s_g | n |
|---|---|---|---|---|---|---|---|---|
| {{v:p5.pv.fp2/mu0|%.6g}} | {{v:p5.pv.fp2/h0|%.16g}} | {{v:p5.pv.fp2/V0|%.17g}} | {{v:p5.pv.fp2/c|%.6g}} | {{v:p5.pv.fp2/c2|%.16g}} | {{v:p5.pv.fp2/kap|%.15g}} | {{v:p5.pv.fp2/lam|%.16g}} | {{v:p5.pv.fp2/sg|%+.0f}} | {{v:p5.n.fp2}} |

**ภาพ heavy mediator:** เขียนได้ว่า $P=-X/2+\tilde J^2/2$ โดย $\tilde J=\sqrt{2c_2}\,X+s_g\sqrt{\hat\kappa}\,U$ ซึ่งได้ที่ tree level จาก
$\mathcal L_{UV}=-X/2-\tfrac12(\partial\chi)^2-\tfrac12M_H^2\chi^2+M_H\chi\tilde J$ บนกิ่ง $\chi=\tilde J/M_H$.
เทอมแรกที่ถูกทิ้งคือ $-(\partial\tilde J)^2/(2M_H^4)$ และวัดขนาดด้วย $R_{4/2}=\dot{\tilde J}^2/(M_H^2\tilde J^2)$.

**หน่วย:** $t_B=1$ และ $M_{\rm Pl}=1$; $\mu=M_{\rm Pl}/H_B=(\sqrt3/2)(M_{\rm Pl}/E_B)^2$ และ $T_b=(30/(\pi^2g_*))^{1/4}E_B$.

---

## 2. ความโปร่งใส (ต้องอ่านก่อนตีความตัวเลข)

1. **ไม่มีโค้ด M8–M12 ใน repository นี้:** repository มีเพียงโฟลเดอร์ `12_phase4b_fp2_audit/`. M13 จึงเขียนใหม่ทั้งหมดแบบ self-contained. ค่าอ้างอิงของ M11/M12 สกัดจาก `11_working_paper_v2/v2_master_metrics.json` ที่อยู่ในไฟล์แนบ `WORKING_PAPER_V2_ALL_FILES.md` แบบอัตโนมัติ (ไม่พิมพ์ด้วยมือ) แล้วเก็บไว้ที่ `inputs/v2_master_metrics.json` (อ่านอย่างเดียว). M13 ไม่ได้ import ฟังก์ชันใดของ M8–M12 จึงไม่มี reconstruction ให้เรียกใช้.
2. **Zero-Reconstruction Source Audit:** {{x:audit_note}}
3. **นิยาม Λ_sc ของ M13 ต่างจาก M12 ด้วยตัวคูณคงที่:** {{x:norm_note}}
4. **f_NL:** {{x:fnl_note}}
5. **สิ่งที่โอนมาจาก M12 (CONDITIONAL):** การฝังตัวแบบวัฏจักรด้านนอก (ΔN_cyc, T_rh, λ_past, Regime A/B), โมดูล entropic ของ n_s, α_s และ f_NL^local และแอมพลิจูด Ω_GW/N_eff/r. ปริมาณเหล่านี้โอนผ่านอัตราส่วนที่ M13 คำนวณเองบน FP-1 และ FP-2 (I3, k_peak, สัมประสิทธิ์ k² ของ T_ζ และ Λ_min). ส่วนที่ M13 คำนวณใหม่โดยตรงคือ bounce segment ทั้งหมด.
6. **ห้ามละทิ้งจุดเดิม:** FP-2 fiducial (ค่าคงที่ตาม mission) ถูกรายงานเป็นจุดหลักทุกตาราง. FP-2b เป็นจุดเสริมจากการค้นหาใน Part 2 และไม่ได้ใช้แทนจุดเดิม.

---

## 3. Part 1 — ขยาย vertex engine ไปยัง P(φ_c, Φ, X_Φ) และตรวจสอบ

ADM ใน Φ-comoving gauge มีสนาม ζ, α, ψ, π และ π เป็นนาฬิกา cuscuton (0 DOF). ส่วนประกอบหลักคือ:
- kernel 3×3 K ที่มี K₂₂ = 0;
- ขา (legs) ของ ζ และ ζ̇ ผ่าน $K^{-1}$;
- quartic ที่รวม constraint exchange $-B K^{-1} B$;
- M-trick: ทิ้ง total derivative $-\partial_t(\sqrt h M(t+\pi))$ ระดับ action แล้วนำกลับมาเป็น boundary term ใน in-in.

ความสัมพันธ์ covariant↔ADM ที่ตรวจที่ 40 หลัก คือ
$\mathcal L_{\rm cov}=\mathcal L_g+\mathcal L_c+\mathcal L_P+\partial_t(\sqrt hK)-\partial_i(\sqrt hKN^i)-\partial_i(\sqrt hh^{ij}\partial_jN)-\partial_t(\sqrt hM(t+\pi))$.

{{t:identities}}

**50-digit covariant FD:** test family $P=-X/2+c_2X^2+gXU+dX^2\mathrm{sech}^2\phi+V$ มีเทอม $P_{\phi X}$ ครบทุกชนิดที่ FP-2 มี. ใช้ Richardson (h, h/2) ที่ 192 และ 384 GL nodes บนกล่อง periodic 9×9.

{{t:fd}}

---

## 4. Part 2 — FP-2 fiducial, กริด, basin, กล่อง 5D, ขอบ และ FP-2b

**FP-2 fiducial (forward integration เท่านั้น):**
- φ_B = {{v:p2.fid.phiB|%.6f}}; Ḣ = 0 ที่ t − t_B = {{v:p2.fid.tHd0|%.4f}}.
- min φ̇_c = {{v:p2.fid.min_phidot|%.4e}}; min D̂ = {{v:p2.fid.min_Dhat|%.4f}}; min D_c (ตลอดการ integrate) = {{v:p2.fid.min_Dc|%.3e}}.
- DOP853 กับ Radau ต่างกัน max|ΔH| = {{v:p2.fid.DOP_vs_Radau_H|%.1e}}.
- Euler–Lagrange 40 หลัก ({{v:p2.fid.el40_n}} จุด): {{v:p2.fid.el40_max|%.1e}}.
- c_Φ²(t_B) = {{v:p2.fid.cphi2_tB|%.5f}}; X(t_B) = {{v:p2.fid.X_tB|%.4f}}; M_H,min = {{v:p2.fid.MH_min_sqrt_kap|%.4f}} H_B.

**S2 บนกริด specification:**

| กริด | min G_S | min F_S | c_s² min | c_s² max | 50-digit min(1 − c_s²) | ghost/gradient/superluminal |
|---|---|---|---|---|---|---|
| 801×41 | {{v:p2.s2.801x41/GS_min|%.10g}} | {{v:p2.s2.801x41/FS_min|%.10g}} | {{v:p2.s2.801x41/cs2_min|%.10g}} | {{v:p2.s2.801x41/cs2_max|%.10g}} | {{v:p2.s2.801x41/omc_50d|%.6e}} | {{v:p2.s2.801x41/n_ghost}}/{{v:p2.s2.801x41/n_grad}}/{{v:p2.s2.801x41/n_super}} |
| 8001×121 | {{v:p2.s2.8001x121/GS_min|%.10g}} | {{v:p2.s2.8001x121/FS_min|%.10g}} | {{v:p2.s2.8001x121/cs2_min|%.10g}} | {{v:p2.s2.8001x121/cs2_max|%.10g}} | {{v:p2.s2.8001x121/omc_50d|%.6e}} | {{v:p2.s2.8001x121/n_ghost}}/{{v:p2.s2.8001x121/n_grad}}/{{v:p2.s2.8001x121/n_super}} |
| 16001×241 | {{v:p2.s2.16001x241/GS_min|%.10g}} | {{v:p2.s2.16001x241/FS_min|%.10g}} | {{v:p2.s2.16001x241/cs2_min|%.10g}} | {{v:p2.s2.16001x241/cs2_max|%.10g}} | {{v:p2.s2.16001x241/omc_50d|%.6e}} | {{v:p2.s2.16001x241/n_ghost}}/{{v:p2.s2.16001x241/n_grad}}/{{v:p2.s2.16001x241/n_super}} |

FP-1 ถูกคำนวณซ้ำเพื่อ calibrate กับ M12 บนกริด 8001×121:

| | min G_S | min F_S | max c_s² |
|---|---|---|---|
| M13 | {{v:p2.fp1.s2.8001x121/GS_min|%.10g}} | {{v:p2.fp1.s2.8001x121/FS_min|%.10g}} | {{v:p2.fp1.s2.8001x121/cs2_max|%.10g}} |
| M12 (registry) | {{v:reg.m12.GS|%.10g}} | {{v:reg.m12.FS|%.10g}} | {{v:reg.m12.cs2max|%.10g}} |

### Basin
{{t:basin}}

### กล่อง 5D (±25%)
{{t:box}}

### ขอบ 1D / fold / cusp
{{t:edges}}

**ขอบที่แบ่งละเอียด (fine-tuning):** {{x:edges_fine_note}}

{{t:edges_fine}}

### FP-2b
- ค้นหาแล้ว {{v:p2.fp2b.n_scanned}} จุด, ผ่านเกณฑ์ (margin ≥ 0.01) {{v:p2.fp2b.n_healthy}} จุด.
- objective คือ Λ3(1e15)/M_H,min: fiducial = {{v:p2.fp2b.fiducial/ratio|%.4f}}, ดีที่สุด = {{v:p2.fp2b.best/ratio|%.4f}}.
- ค่าคงที่ของจุดที่ดีที่สุด: c2 = {{v:p2.fp2b.best_pv/c2|%.6g}}, κ̂ = {{v:p2.fp2b.best_pv/kap|%.6g}}, λ = {{v:p2.fp2b.best_pv/lam|%.6g}}, h0 = {{v:p2.fp2b.best_pv/h0|%.6g}}, V0 = {{v:p2.fp2b.best_pv/V0|%.6g}}.
- FP-2b บนกริด 8001×121: min G_S = {{v:p5.fp2b.s2.8001x121/GS_min|%.6g}}, min F_S = {{v:p5.fp2b.s2.8001x121/FS_min|%.6g}}, c_s² ∈ [{{v:p5.fp2b.s2.8001x121/cs2_min|%.6g}}, {{v:p5.fp2b.s2.8001x121/cs2_max|%.8g}}], 50-digit min(1 − c_s²) = {{v:p5.fp2b.s2.8001x121/omc_50d|%.4e}}.
- n = 5 ด้วยค่าคงที่ชุดเดิม: {{v:p2.fp2_n5/reason}}.

---

## 5. Part 3 — ความปกติ (regularity), Ward identity, Λ_sc, E_B,max, heavy mediator, Hessian และ one loop

### 5.1 ความปกติ 50 หลักบน contour 96 จุด
ศูนย์กลางของ contour คือ t_B และทั้งสองจุดที่ Ḣ = 0. ตรวจ 32 ส่วนประกอบ ได้แก่ constraint vectors, W3 (equilateral) และ W4 (Q1).

{{t:regularity}}

### 5.2 Λ_sc^(3,4) และ E_B,max
นิยามของ M13:
- $R_3=|\sum_bW_{3,b}(-i\omega)^{n_b}|/(a^3(2G)^{3/2}\omega)$ ตัดที่ $R_3=\mu$;
- $R_4=|\mathcal A_4(Q_1)|/(a^3(2G)^2)$ ตัดที่ $R_4=\mu^2$;
- E_B,max เป็นค่าที่ทำให้ $\min_{|t|\le2}\Lambda\ge10H_B$.

{{t:lambda_sc}}

### 5.3 ลำดับสเกล H_B < M_H ≤ Λ_sc และ heavy mediator
{{t:scales}}

{{t:closing}}

{{t:R42}}

### 5.4 Screened Hessian, Ward identity และ one loop
$m_{\rm eff}^2=-P_{\Phi\Phi}+P_{\phi\Phi}^2/(3\mu'H+P_{\phi\phi})$. calibration กับ FP-1: M13 = {{v:p3.hess.fp1.meff2_tB|%.8g}} เทียบ M12 = {{v:reg.m12.meff2|%.8g}}.

{{t:hessian}}

---

## 6. Part 4 — matter, in-in f_NL, transfer, tensor และ plug-in

### 6.1 Minimal matter และ transfer
{{t:matter}}

### 6.2 In-in f_NL (iε)
สูตรที่ใช้:
- $B=2\,{\rm Im}\big[\prod u^*(t_e)\big(\int e^{-\epsilon\Phi(t)}W_3(u)\,dt+W_B(t_e)\big)\big]$;
- $W_B$ คือ boundary term ของ M-trick, $B=-a^3e^{3\zeta}M(t+\pi)$;
- $\Phi(t)=\sum_i\int_t^{t_{\rm ref}}\omega_i\,dt'$; เริ่ม integrate ลึกในขอบฟ้าเสียง ($\epsilon\Phi(t_i)\ge40$);
- $f_{NL}=\tfrac56B/\sum P_iP_j$; extrapolate ε → 0 แบบ Richardson.

{{t:fnl}}

### 6.3 Tensor
{{t:tensor}}

### 6.4 20-cycle coupled plug-in
- cycle 1 เข้ามาด้วย δΦ ที่ใหญ่ที่สุดใน stress set.
- cycle ถัดไปรับ δΦ ขาออก × exp(−ΔN_cyc), โดย ΔN_cyc = {{v:p4.plugin.fp2.dN_cyc_registry|%.4f}} มาจาก registry M12.

{{t:plugin}}

{{t:stress}}

---

## 7. Part 5 — Head-to-head, Grand Scorecard 2026 และ convergence

### 7.1 Head-to-head
{{t:h2h}}

### 7.2 Grand Scorecard 2026 (FP-2 fiducial; |z| ≤ 2 PASS, 2 < |z| ≤ 5 TENSION, |z| > 5 FALSIFIED)
{{t:score}}

### 7.3 ตารางการลู่เข้า (convergence)
{{t:conv}}

---

## 8. ข้อจำกัดและงานเปิด
- **ไม่ได้ทำในรอบนี้ (ตามขอบเขต):** OH-6 (3D lattice) และ OH-8 (3+1D BKL).
- **f_NL:** {{x:fnl_limit}} (รายละเอียดในหัวข้อ 2 ข้อ 4).
- **นิยาม Λ_sc:** ใช้ normalisation ของ M13 กับทุกโมเดลเพื่อให้เทียบกันได้ตรง ๆ. ค่าในสเกลของ M12 เป็นค่าโอนด้วยอัตราส่วนบน FP-1.
- **โมดูล n_s, α_s, f_NL^local และการฝังตัวแบบวัฏจักร:** โอนจาก M12 (CONDITIONAL).
{{x:limits_extra}}

## 9. การรันซ้ำ
```
cd 12_phase4b_fp2_audit
python3 M13_fp2_full_nonlinear_audit.py --parts 1,2,3,4,5   # หรือรันทีละ part; แต่ละ part เขียน results/partials/part_<n>.json
python3 M13_report_tables.py                                  # -> results/M13_tables.md และ REPORT_M13_FP2_FULL_AUDIT.md
```
