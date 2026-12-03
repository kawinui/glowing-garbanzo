# REPORT M13 — Phase 4B · Mission 8: Full Nonlinear Audit ของ Heavy-Mediator FP-2

> ไฟล์นี้สร้างอัตโนมัติด้วย `M13_report_tables.py` จาก `results/M13_results.json`: ทุกตัวเลขในรายงานมาจากไฟล์ JSON นี้ ไม่มีตัวเลขที่พิมพ์ด้วยมือ
> โค้ดหลักคือ `M13_fp2_full_nonlinear_audit.py` (Parts 1–5), ตารางทั้งหมดอยู่ที่ `results/M13_tables.md` และ log อยู่ที่ `results/M13_log.txt`

---

## 0. คำตัดสิน (Executive Verdict) — รายงานจุด FP-2 fiducial ก่อน (Zero Sycophancy)

**คำตัดสิน:** **FP-2 FULL NONLINEAR VERIFIED**

**เงื่อนไขที่คำตัดสินพึ่งพา:** 

- heavy-mediator completion required (eps_X = 8.69 >= 1: no DBI-like/X-expansion reading)
- cold bounce + delayed reheating (T_b/Lambda_min(1e15) = 65.4)
- the E_B-window comparison with FP-1 depends on the window: x1.245 with the M12 window (min over |t| <= 2) but x0.2244 with a t_B-only criterion (Lambda3(t_B) ratio 0.4111)
- outer cyclic embedding, n_s module, GW/N_eff amplitudes transferred from the M12 registry
- Regime B (dN_cyc > 0) of the outer cyclic embedding is required: 2 inherited Regime A (dN = 0) rows are FALSIFIED (model-independent, identical for FP-1)
- f_NL^equil engines disagree on FP-1 (M13 i-epsilon 3.19 vs M12 -1.467); the Planck verdict does not depend on it (|z| = 0.504, 0.621, 0.522 for FP-2 M13, FP-1 M13, FP-1 M12)
- FP-2 is more fine-tuned than FP-1 along 1D directions: mu0 0.124, h0 0.169 (FP-1 thinnest: V0 0.312); relative pass-window widths

| คำถามชี้ขาด | คำตอบ (ตัวเลขจาก JSON) |
|---|---|
| (1) FP-2 ไม่มีขั้วที่ S3/S4 (contour 96 จุด) และผ่าน 50-digit covariant FD, minimal matter, Planck f_NL^equil และ 20-cycle plug-in หรือไม่? | S3/S4/constraint บน contour 96 จุด: principal part ≤ 3.9e-60 (ไม่มีขั้ว); 50-digit covariant FD: S2/S3/S4 rel ≤ 1.1e-16 (ผ่าน); minimal matter: ปกติ (REGULAR); Planck f_NL^equil: z = 0.504 (ผ่าน); 20-cycle plug-in: 20/20 cycles, 7/7 stress (ผ่าน) |
| (2) c2 ≈ 16.1 กับ c_Φ²(t_B) = 0.04439 บี้ Λ_sc^(3,4) จนหน้าต่าง E_B แคบกว่า FP-1 หรือไม่? | **หน้าต่าง E_B ไม่แคบกว่า FP-1 ภายใต้นิยามของ M12 แต่ Λ_sc ที่ t_B ถูกกดลงจริง** — ภายใต้นิยาม M13 เดียวกัน E_B,max(FP-2) / E_B,max(FP-1) = 1.2454; Λ3_min(1e15)/H_B = 13.24 (FP-2) เทียบ 11.9 (FP-1). ภายใต้นิยามของ M12 (min บน \|t\| ≤ 2) ค่า c2 ที่ใหญ่และ c_Φ²(t_B) = 0.04439 ไม่ได้ทำให้หน้าต่าง E_B แคบลง. **แต่ที่ t_B เอง c2 กดค่า cutoff ลงจริง:** Λ3(t_B)/H_B ของ FP-2/FP-1 = 0.4111. ถ้าใช้เกณฑ์เฉพาะที่ t_B (Λ(t_B) ≥ 10H_B) จะได้ E_B,max = 6.6036e+15 (FP-2) เทียบ 2.9432e+16 GeV (FP-1), อัตราส่วน 0.2244. ค่าที่จำกัดหน้าต่างจริงคือขอบ \|t\| = 2 ซึ่ง FP-2 สูงกว่า |
| (2b) เทอมที่ทิ้ง −(∂J̃)²/(2M_H⁴) เล็กหรือไม่? | เทอมที่ทิ้ง −(∂J̃)²/(2M_H⁴) เทียบกับเทอมที่เก็บ J̃²/2: R_4/2 (sup) = 6.928e-02, pointwise = 1.467e-01 → เล็ก (ผ่าน) |
| (3) มีจุด FP-2b ที่ชนะ FP-1 หรือไม่? | FP-2b (c2 = 11.22, κ̂ = 4.511, λ = 0.7268, h0 = 0.325, V0 = 0.1892): E_B,max = 1.9822e+15 GeV (FP-1 1.4165e+15, FP-2 1.7642e+15), Λ_min/M_H(1e15) = 6.607 (FP-1 0.842, FP-2 4.340) — **ชนะ FP-1** และชนะ FP-2 fiducial |

| เกณฑ์ (FP-2 fiducial) | ผล |
|---|---|
| zero_reconstruction | PASS |
| ghost_gradient_subluminal_50digit | PASS |
| no_constraint_pole | PASS |
| no_clock_fold | PASS |
| no_cusp | PASS |
| no_tachyon_at_bounce | PASS |
| S3_S4_regular_96 | PASS |
| covariant_FD_50digit | PASS |
| Ward | PASS |
| EB_window_1e15 | PASS |
| EB_window_not_narrower_than_FP1 | PASS |
| scale_ordering_1e15 | PASS |
| heavy_mediator_R42 | PASS |
| heavy_mediator_MHeff2 | PASS |
| heavy_mediator_X3_radiative | PASS |
| heavy_mediator_chiH | PASS |
| UV_luminal_ghost_free | PASS |
| technically_natural | PASS |
| matter_regular | PASS |
| fNL_planck | PASS |
| plugin_20_cycles | PASS |
| basin | PASS |
| **รวม** | 22/22 |
| **คำตัดสิน** | **FP-2 FULL NONLINEAR VERIFIED** |

### กับดักทั้ง 5 ข้อ

| กับดัก | ผลตรวจ |
|---|---|
| (ก) Λ_sc ยุบ | Λ_sc ไม่ยุบจนเสียหน้าต่าง: E_B,max = 1.7642e+15 (นิยาม M13), 6.6036e+15 (เกณฑ์ t_B), 7.5361e+15 GeV (สเกล M12) — ทุกค่า ≥ 1e15; แต่ถูกกดที่ t_B: E_B,max(FP-2)/E_B,max(FP-1) = 1.2454 (นิยาม M12, \|t\| ≤ 2) แต่ = 0.2244 ถ้าใช้เกณฑ์เฉพาะที่ t_B; Λ3(t_B) ของ FP-2/FP-1 = 0.4111 |
| (ข) R_{4/2} และเทอม X³ ที่ทิ้ง | เทอมที่ทิ้ง −(∂J̃)²/(2M_H⁴) เทียบกับเทอมที่เก็บ J̃²/2: R_4/2 (sup) = 6.928e-02, pointwise = 1.467e-01 → เล็ก (ผ่าน). เทอม X³: ใน heavy-mediator completion J̃ เป็นเชิงเส้นใน X จึง**ไม่มี X³ ที่ tree level**; ค่าที่เกิดจาก loop ประมาณ c3X³/(c2X²) ~ (one loop) × ε_X = 1.11e-09 (เล็ก). แต่ ε_X = 2c2\|X\| สูงสุด = 8.69 (**≥ 1: FP-2 ไม่ใช่ EFT ที่ X เล็ก** — ถ้า UV เป็นแบบ DBI ที่มี c3 = 2c2² ที่ tree level เทอม X³ จะใหญ่กว่า X² ถึง ε_X เท่า; ความถูกต้องของ FP-2 จึงขึ้นกับ heavy-mediator completion โดยเฉพาะ → CONDITIONAL) |
| (ค) M_H,eff² > 0 และ χ_H | M_H,eff² = M_H² − κ̂ sech⁸φ_c ≥ 0 กำหนดขอบล่าง M_H ≥ M_H,min = 3.0512 H_B (ที่ขอบล่างนี้ min M_H,eff² = 1.8e-15 คือ 0 โดยนิยาม); ที่ขอบบน M_H = Λ_sc,min(1e15) = 13.24 H_B ได้ min M_H,eff² = 166.1 > 0. max χ_H = J̃/M_H = 5.907e-02 M_Pl ที่ M_H,min (ผ่าน) |
| (ง) fold / cusp | fiducial: min φ̇_c = 0.07568, min D̂ = 0.7827 (ไม่มี fold/cusp); ขอบ 1D: fold 35 ครั้ง, cusp 0 ครั้ง (เป็นขอบของบริเวณที่ใช้ได้ ไม่ใช่จุด fiducial); ช่วงแคบที่สุดหลังแบ่งละเอียด: FP-1 V0: ช่วงผ่านกว้าง 31.2% ของค่า fiducial, FP-2 h0: ช่วงผ่านกว้าง 16.9% ของค่า fiducial, FP-2 mu0: ช่วงผ่านกว้าง 12.4% ของค่า fiducial |
| (จ) c_π = ∞ และ superluminality ใน UV เหนือ M_H | c_π = ∞ เป็นสมบัติของ cuscuton (0 DOF, ไม่มีโหมดแพร่) — ไม่ใช่สัญญาณ; เหนือ M_H: K_UV = 1 − 2√(2c2)J̃ = −2P_X มีค่าต่ำสุด 1.03616 (identity 7.1e-15), c_UV² = 1 ตรง ๆ → ไม่มี superluminality/ghost ใน UV |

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
| 1.5 | 0.3184913418441052 | 0.22264431744924584 | 5 | 16.10116356503025 | 9.31002391091917 | 0.8381022894074874 | +1 | 4 |

**ภาพ heavy mediator:** เขียนได้ว่า $P=-X/2+\tilde J^2/2$ โดย $\tilde J=\sqrt{2c_2}\,X+s_g\sqrt{\hat\kappa}\,U$ ซึ่งได้ที่ tree level จาก
$\mathcal L_{UV}=-X/2-\tfrac12(\partial\chi)^2-\tfrac12M_H^2\chi^2+M_H\chi\tilde J$ บนกิ่ง $\chi=\tilde J/M_H$.
เทอมแรกที่ถูกทิ้งคือ $-(\partial\tilde J)^2/(2M_H^4)$ และวัดขนาดด้วย $R_{4/2}=\dot{\tilde J}^2/(M_H^2\tilde J^2)$.

**หน่วย:** $t_B=1$ และ $M_{\rm Pl}=1$; $\mu=M_{\rm Pl}/H_B=(\sqrt3/2)(M_{\rm Pl}/E_B)^2$ และ $T_b=(30/(\pi^2g_*))^{1/4}E_B$.

---

## 2. ความโปร่งใส (ต้องอ่านก่อนตีความตัวเลข)

1. **ไม่มีโค้ด M8–M12 ใน repository นี้:** repository มีเพียงโฟลเดอร์ `12_phase4b_fp2_audit/`. M13 จึงเขียนใหม่ทั้งหมดแบบ self-contained. ค่าอ้างอิงของ M11/M12 สกัดจาก `11_working_paper_v2/v2_master_metrics.json` ที่อยู่ในไฟล์แนบ `WORKING_PAPER_V2_ALL_FILES.md` แบบอัตโนมัติ (ไม่พิมพ์ด้วยมือ) แล้วเก็บไว้ที่ `inputs/v2_master_metrics.json` (อ่านอย่างเดียว). M13 ไม่ได้ import ฟังก์ชันใดของ M8–M12 จึงไม่มี reconstruction ให้เรียกใช้.
2. **Zero-Reconstruction Source Audit:** รอบ Part 1 (revision ก่อนหน้า) รายงาน VIOLATION เพราะชื่อของฟังก์ชัน audit เองมีคำว่า "reconstruct" อยู่ (part1_zero_reconstruction_audit). ไม่ได้มีการเรียก reconstruction จริง. ได้เปลี่ยนชื่อเป็น `part1_static_source_audit` แล้ว audit ซ้ำบน source สุดท้ายใน Part 5: CLEAN (57344 AST nodes, forbidden hits 0, import M8–M12 0). บรรทัด VIOLATION เดิมยังเก็บไว้ใน log และ JSON (`p1.zero_reconstruction`) ไม่ได้ลบทิ้ง
3. **นิยาม Λ_sc ของ M13 ต่างจาก M12 ด้วยตัวคูณคงที่:** บน FP-1: M12/M13 = 4.4378 สำหรับ E_B,max^(3) และ 2.3004 สำหรับ ^(4); Λ_min(1e15): 2.1061 (cubic), 1.6083 (quartic). ตรวจความสอดคล้องของ cubic: (Λ3-ratio)² = 4.4355 ≈ E3-ratio = 4.4378 (Λ/H_B ∝ E_B^(−1/2)); quartic ไม่ได้สเกลแบบนี้พอดีในนิยามของ M12 จึงโอนผ่าน E4-ratio โดยตรง. ทุกการเปรียบเทียบ FP-1 กับ FP-2 ใช้นิยาม M13 เดียวกัน; ค่าในสเกล M12 = ค่า M13 × อัตราส่วนนี้: FP-2 E_B,max ≈ 7.5361e+15 GeV, FP-2b ≈ 8.4562e+15 GeV
4. **f_NL:** ใช้ iε ที่ระบุชัดเจน (damping exp(−εΦ), เริ่มลึกใต้ขอบฟ้าเสียง, Richardson ε → 0) แทน tanh switch-on ของ prototype. สวิตช์แบบเดิมไม่ลู่เข้าเมื่อเปลี่ยน t_i: FP-1 κ = 1, t_e = 20 ได้ f_NL(t_i = −20, −100, −400) = [2207, -3.204e+05, -1.871e+07]. ผล engine M13 บน FP-1 (κ = 0.003, t_e → ∞, ε → 0) = 3.1901 เทียบ M12 = -1.4667: **ไม่ตรงกัน** (ไม่มีโค้ด M12 ให้ไล่หาสาเหตุ; ที่เป็นไปได้คือสถานะเริ่มต้น/การ regularize หรือ convention เครื่องหมายของ ζ). ค่า z เทียบ Planck: FP-2 (M13) 0.504, FP-1 (M13) 0.621, FP-1 (M12) 0.522 → คำตัดสินด้าน Planck ไม่ขึ้นกับว่า engine ใดถูก (|z| ≤ 2 ทั้งหมด). ที่ κ = 1 (k ~ k_B) โหมดไม่แข็งตัวหลัง bounce: FP-2: P(t_e = 10) = 0.0922 → P(t_e = 160) = 0.0055, f_NL = -56.96 → -3119; FP-1: P(t_e = 10) = 0.0168 → P(t_e = 160) = 0.00819, f_NL = -186.4 → -5458 — สเปกตรัมลดลงตาม t_e จึงทำให้ f_NL = (5/6)B/ΣPP โตตาม t_e ทั้งสองโมเดล (ไม่ใช่ observable ที่อนุรักษ์); การเทียบกับ Planck จึงใช้ κ = 0.003 (สเกล CMB) เท่านั้น.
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

| identity / cross-check | result |
|---|---|
| SymPy: L0 = d/dt[a^3(M0 - 2H)] (M-trick) | ใช่ |
| SymPy: tadpole alpha -> C2, pi -> phidot C1 | ใช่ / ใช่ |
| SymPy: no pi-dot^2 in L2 (0-DOF clock); K22 = 0 | ใช่ / ใช่ |
| SymPy: det K(H = 0) | 2*M1**2*a**5*k2**2*(p01 - 2*p02) |
| SymPy: no bare 1/mu^2 in G_S | ใช่ |
| Faà di Bruno identities: number / all residuals exactly 0 | 15 / ใช่ |
| Taylor-mode jets vs SymPy series (35 digits) | 5.72e-36 |
| (G_S, F_S) closed form vs engine (30 digits, 12 points) | 1.01e-39 |
| covariant <-> ADM pointwise identity (40 digits, 4 points) | 3.10e-52 |
| minisuperspace Euler-Lagrange (40 digits, 52 checks) | 3.25e-45 |
| static zero-reconstruction audit (final source) | CLEAN |

**50-digit covariant FD:** test family $P=-X/2+c_2X^2+gXU+dX^2\mathrm{sech}^2\phi+V$ มีเทอม $P_{\phi X}$ ครบทุกชนิดที่ FP-2 มี. ใช้ Richardson (h, h/2) ที่ 192 และ 384 GL nodes บนกล่อง periodic 9×9.

| order | GL nodes | covariant FD (Richardson h, h/2) | vertex engine (SymPy -> ADM) | rel. err (single h) | rel. err (Richardson) | \|Im\| engine |
|---|---|---|---|---|---|---|
| S1 | 192 | 1.278776731177026 | 1.278776731177026 | 6.79e-17 | 3.39e-18 | 0.0e+00 |
| S2 | 192 | -1.305694731842586 | -1.305694731842586 | 1.58e-16 | 5.53e-23 | 0.0e+00 |
| S3 | 192 | -2.6174556537922 | -2.617455653792201 | 4.52e-11 | 9.00e-17 | 5.2e-63 |
| S4 | 192 | -3.641311543834985 | -3.641311543834986 | 7.70e-11 | 1.08e-16 | 1.7e-62 |
| S1 | 384 | 1.278776731177026 | 1.278776731177026 | 6.79e-17 | 3.39e-18 | 0.0e+00 |
| S2 | 384 | -1.305694731842586 | -1.305694731842586 | 1.58e-16 | 5.53e-23 | 0.0e+00 |
| S3 | 384 | -2.6174556537922 | -2.617455653792201 | 4.52e-11 | 9.00e-17 | 1.3e-63 |
| S4 | 384 | -3.641311543834985 | -3.641311543834986 | 7.70e-11 | 1.08e-16 | 2.0e-63 |

---

## 4. Part 2 — FP-2 fiducial, กริด, basin, กล่อง 5D, ขอบ และ FP-2b

**FP-2 fiducial (forward integration เท่านั้น):**
- φ_B = 0.126160; Ḣ = 0 ที่ t − t_B = [-1.1075, 1.5572].
- min φ̇_c = 7.5684e-02; min D̂ = 0.7827; min D_c (ตลอดการ integrate) = 7.727e-07.
- DOP853 กับ Radau ต่างกัน max|ΔH| = 5.4e-09.
- Euler–Lagrange 40 หลัก (52 จุด): 3.3e-45.
- c_Φ²(t_B) = 0.04439; X(t_B) = -0.2690; M_H,min = 3.0512 H_B.

**S2 บนกริด specification:**

| กริด | min G_S | min F_S | c_s² min | c_s² max | 50-digit min(1 − c_s²) | ghost/gradient/superluminal |
|---|---|---|---|---|---|---|
| 801×41 | 2.191548848 | 0.1177186486 | 0.04619009412 | 0.9798842515 | 2.011572e-02 | 0/0/0 |
| 8001×121 | 2.191532881 | 0.1177186486 | 0.04611945014 | 0.9798842516 | 2.011572e-02 | 0/0/0 |
| 16001×241 | 2.191532881 | 0.1177186486 | 0.04611945014 | 0.9798842876 | 2.011572e-02 | 0/0/0 |

FP-1 ถูกคำนวณซ้ำเพื่อ calibrate กับ M12 บนกริด 8001×121:

| | min G_S | min F_S | max c_s² |
|---|---|---|---|
| M13 | 3.15490949 | 3.151633416 | 0.9996128395 |
| M12 (registry) | 3.154909504 | 3.15163343 | 0.9996128395 |

### Basin
| basin (phi_c,i in [-22,-18], dPhi in [-0.25,0.25], Omega_r, Omega_sigma in [0,0.3]) | pass / 60 (FP-2b: / 20) |
|---|---|
| 801x41 | 60 |
| 8001x121 | 60 |
| 16001x241 | 60 |
| all grids + 50 digits | 60 |
| FP-2b: first Halton points, 801x41 | 20 |
| range min phidot_c over basin | 0.07568 |
| range min Dhat over basin | 0.7827 |

### กล่อง 5D (±25%)
| 5D box (h0, V0, c2, kap, lam) x {0.75, 1, 1.25}, 801x41: class | count |
|---|---|
| fold (D_c -> 0) | 93 |
| pass | 57 |
| ghost/gradient+negative cs2+superluminal | 41 |
| ghost/gradient+negative cs2 | 39 |
| superluminal | 12 |
| integration exception: f(a) and f(b) must have different signs | 1 |
| **pass / total** | 57/243 |

### ขอบ 1D / fold / cusp
| parameter (1D sweep) | pass | pass range | failure classes |
|---|---|---|---|
| V0 | 7/15 | [0.1016, 0.2605] | pass: 7; fold (D_c -> 0): 6; superluminal: 2 |
| c | 7/13 | [4.667, 7.167] | pass: 7; fold (D_c -> 0): 4; superluminal: 2 |
| c2 | 8/15 | [7.346, 22.04] | pass: 8; fold (D_c -> 0): 5; superluminal: 2 |
| h0 | 1/15 | [0.3185, 0.3185] | fold (D_c -> 0): 7; ghost/gradient+negative cs2+superluminal: 5; ghost/gradient+negative cs2: 2; pass: 1 |
| kap | 8/15 | [6.802, 20.41] | pass: 8; fold (D_c -> 0): 4; superluminal: 3 |
| lam | 5/15 | [0.4474, 0.8381] | fold (D_c -> 0): 6; pass: 5; superluminal: 3; no real X (speed limit): 1 |
| mu0 | 1/13 | [1.542, 1.542] | ghost/gradient+negative cs2: 7; fold (D_c -> 0): 3; no real X (speed limit): 2; pass: 1 |
| clock stops | folds 35, cusps 0 |  | fold = D_c -> 0 event; cusp = Num -> 0 event |

**ขอบที่แบ่งละเอียด (fine-tuning):** พารามิเตอร์ที่การกวาดหยาบผ่านเพียงจุดเดียว (FP-2: n_pass ≤ 1 ใน Part 2; FP-1: n_pass ≤ 1 ใน registry ของ M12) ถูกกวาดซ้ำด้วย engine ของ M13 แล้วแบ่งช่วงละเอียด 3 รอบ (รอบละ 6 จุด, 801×41). ผล: FP-1 V0: ช่วงผ่านกว้าง 31.2% ของค่า fiducial; FP-2 h0: ช่วงผ่านกว้าง 16.9% ของค่า fiducial; FP-2 mu0: ช่วงผ่านกว้าง 12.4% ของค่า fiducial. นี่คือการวัด fine-tuning ของแต่ละโมเดล ไม่ใช่เกณฑ์ผ่าน/ไม่ผ่าน

| model | parameter | fiducial | pass window (refined) | window / fiducial | relative width | bracket resolution | coarse re-sweep pass (geomspace 1/3..3) | failure below \| above |
|---|---|---|---|---|---|---|---|---|
| FP-1 | V0 | 1 | [0.842445, 1.15408] | [0.8424, 1.1541] | 0.3116 | 5.0e-04 | 2/15 (M12: 1/15) | superluminal \| window \|t - t_B\| <= 20 not reached |
| FP-2 | h0 | 0.318491 | [0.299205, 0.352889] | [0.9394, 1.1080] | 0.1686 | 5.0e-04 | 1/15 | ghost/gradient+negative cs2 \| fold (D_c -> 0) |
| FP-2 | mu0 | 1.5 | [1.37233, 1.55796] | [0.9149, 1.0386] | 0.1238 | 5.0e-04 | 1/15 | fold (D_c -> 0) \| ghost/gradient+negative cs2 |

### FP-2b
- ค้นหาแล้ว 108 จุด, ผ่านเกณฑ์ (margin ≥ 0.01) 27 จุด.
- objective คือ Λ3(1e15)/M_H,min: fiducial = 4.4807, ดีที่สุด = 6.7676.
- ค่าคงที่ของจุดที่ดีที่สุด: c2 = 11.2188, κ̂ = 4.51111, λ = 0.726802, h0 = 0.324991, V0 = 0.189156.
- FP-2b บนกริด 8001×121: min G_S = 2.07106, min F_S = 0.0553947, c_s² ∈ [0.0234327, 0.96724387], 50-digit min(1 − c_s²) = 3.2756e-02.
- n = 5 ด้วยค่าคงที่ชุดเดิม: ghost/gradient+negative cs2+superluminal.

---

## 5. Part 3 — ความปกติ (regularity), Ward identity, Λ_sc, E_B,max, heavy mediator, Hessian และ one loop

### 5.1 ความปกติ 50 หลักบน contour 96 จุด
ศูนย์กลางของ contour คือ t_B และทั้งสองจุดที่ Ḣ = 0. ตรวจ 32 ส่วนประกอบ ได้แก่ constraint vectors, W3 (equilateral) และ W4 (Q1).

| centre | components | principal part (96 nodes) | (48 nodes) | series truncation | t_c - t_B | contour radius |
|---|---|---|---|---|---|---|
| fp1 Hdot=0 #1 | 32 | 3.08e-46 | 1.27e-21 | 8.5e-40 | -0.3187 | 0.1 |
| fp1 Hdot=0 #2 | 32 | 3.48e-47 | 6.40e-22 | 5.0e-39 | 0.3641 | 0.1 |
| fp1 t_B | 32 | 4.53e-46 | 3.98e-21 | 2.4e-31 | 0.0000 | 0.1 |
| fp2 Hdot=0 #1 | 32 | 1.42e-60 | 2.66e-33 | 4.4e-46 | -1.1075 | 0.1 |
| fp2 Hdot=0 #2 | 32 | 1.92e-60 | 6.45e-57 | 0 | 1.5572 | 0.1 |
| fp2 t_B | 32 | 3.89e-60 | 1.09e-47 | 1.8e-60 | 0.0000 | 0.1 |

### 5.2 Λ_sc^(3,4) และ E_B,max
นิยามของ M13:
- $R_3=|\sum_bW_{3,b}(-i\omega)^{n_b}|/(a^3(2G)^{3/2}\omega)$ ตัดที่ $R_3=\mu$;
- $R_4=|\mathcal A_4(Q_1)|/(a^3(2G)^2)$ ตัดที่ $R_4=\mu^2$;
- E_B,max เป็นค่าที่ทำให้ $\min_{|t|\le2}\Lambda\ge10H_B$.

| model (grid t x k x q) | E_B,max^(3) [GeV] | E_B,max^(4) [GeV] | Lambda3_min/H_B (1e15) | Lambda4_min/H_B (1e15) | Lambda3(t_B)/H_B (1e15) | E_B,max^(3) far | UV slope R3 / R4, IR slope R3 |
|---|---|---|---|---|---|---|---|
| FP-1 (1x [81, 71, 29]) | 1.4165e+15 | 2.7271e+15 | 11.9 | 17.76 | 68.55 | 2.774e+17 | 4.000 / 8.000 / -1.000 |
| FP-1 (2x [161, 141, 57]) | 1.4165e+15 | 2.7274e+15 | 11.9 | 17.76 | 68.55 | 2.779e+17 | 4.000 / 8.000 / -1.000 |
| FP-2 (1x [81, 71, 29]) | 1.7642e+15 | 3.2760e+15 | 13.24 | 19.61 | 28.18 | 2.271e+17 | 4.000 / 8.000 / -1.001 |
| FP-2 (2x [161, 141, 57]) | 1.7637e+15 | 3.2749e+15 | 13.24 | 19.61 | 28.18 | 2.271e+17 | 4.000 / 8.000 / -1.001 |
| FP-2b (1x [81, 71, 29]) | 1.9822e+15 | 3.6760e+15 | 14.03 | 20.94 | 29.56 | 2.227e+17 | 4.000 / 8.000 / -1.001 |
| FP-1 (M12 registry, M12 definition) | 6.2863e+15 | 6.2735e+15 | 25.07 | 28.56 |  |  |  |
| FP-2 transferred to the M12 normalisation | 7.5361e+15 |  |  |  |  |  |  |
| FP-2b transferred to the M12 normalisation | 8.4562e+15 |  |  |  |  |  |  |

### 5.3 ลำดับสเกล H_B < M_H ≤ Λ_sc และ heavy mediator
| model | E_B [GeV] | M_H,min/H_B | Lambda_sc,min/H_B | H_B < M_H <= Lambda_sc | T_b/Lambda_min | one-loop max |
|---|---|---|---|---|---|---|
| FP-1 | 1e+11 | 14.1415 | 1191 | yes | 7.27e+03 | 4.83e-20 |
| FP-1 | 1e+13 | 14.1415 | 119.1 | yes | 727 | 4.83e-16 |
| FP-1 | 1e+14 | 14.1415 | 37.66 | yes | 230 | 4.83e-14 |
| FP-1 | 1e+15 | 14.1415 | 11.9 | **no** | 72.8 | 6.80e-12 |
| FP-1 | 1e+16 | 14.1415 | 3.745 | **no** | 23.1 | 6.73e-09 |
| FP-2 | 1e+11 | 3.0512 | 1319 | yes | 6.57e+03 | 1.26e-18 |
| FP-2 | 1e+13 | 3.0512 | 131.9 | yes | 657 | 1.26e-14 |
| FP-2 | 1e+14 | 3.0512 | 41.73 | yes | 208 | 1.26e-12 |
| FP-2 | 1e+15 | 3.0512 | 13.24 | yes | 65.4 | 1.28e-10 |
| FP-2 | 1e+16 | 3.0512 | 4.322 | yes | 20 | 1.45e-08 |
| FP-2b | 1e+11 | 2.1239 | 1399 | yes | 6.19e+03 | 1.03e-18 |
| FP-2b | 1e+13 | 2.1239 | 139.9 | yes | 619 | 1.03e-14 |
| FP-2b | 1e+14 | 2.1239 | 44.25 | yes | 196 | 1.03e-12 |
| FP-2b | 1e+15 | 2.1239 | 14.03 | yes | 61.7 | 1.05e-10 |
| FP-2b | 1e+16 | 2.1239 | 4.56 | yes | 19 | 1.19e-08 |

| model | M_H,min (global) | M_H (at t_B) | E_B: ordering closes | E_B: 3x hierarchy | E_B,max | Lambda_min/M_H (1e15) |
|---|---|---|---|---|---|---|
| FP-1 | 14.1415 | 14.0026 | 7.0889e+14 | 7.8823e+13 | 1.4165e+15 | 0.8418 |
| FP-2 | 3.0512 | 2.9559 | 2.1354e+16 | 2.1103e+15 | 1.7642e+15 | 4.3403 |
| FP-2b | 2.1239 | 2.0738 | 5.4837e+16 | 4.9753e+15 | 1.9822e+15 | 6.6073 |
| FP-1 (M12 registry) | 14.0026 |  | 3.0998e+15 | 3.5621e+14 | 6.2735e+15 |  |

| model | mass scale | M [H_B] | R_4/2 sup | R_4/2 pointwise | \|J~dd\|/(M^2 J~) | max chi_H | min M_H,eff^2 |
|---|---|---|---|---|---|---|---|
| FP-1 | Lambda_sc,min(1e+13) | 119.1 | 2.340e-03 | 1.580e+01 | 9.419e-02 | 8.780e-04 | 1.399e+04 |
| FP-1 | Lambda_sc,min(1e+14) | 37.66 | 2.341e-02 | 1.580e+02 | 9.420e-01 | 2.777e-03 | 1219 |
| FP-1 | Lambda_sc,min(1e+15) | 11.9 | 2.343e-01 | 1.581e+03 | 9.430e+00 | 8.785e-03 | -58.26 |
| FP-1 | Lambda_sc,min(1e+16) | 3.745 | 2.367e+00 | 1.598e+04 | 9.528e+01 | 2.793e-02 | -186 |
| FP-1 | M_H,min | 14.14 | 1.660e-01 | 1.121e+03 | 6.683e+00 | 7.396e-03 | 0 |
| FP-1 | eps_X = 2 c2 \|X\| (max) |  | n/a |  |  | J~ zero crossings: 1 |  |
| FP-2 | Lambda_sc,min(1e+13) | 131.9 | 3.707e-05 | 7.850e-05 | 1.348e-04 | 1.366e-03 | 1.739e+04 |
| FP-2 | Lambda_sc,min(1e+14) | 41.73 | 3.704e-04 | 7.845e-04 | 1.347e-03 | 4.319e-03 | 1732 |
| FP-2 | Lambda_sc,min(1e+15) | 13.24 | 3.678e-03 | 7.790e-03 | 1.337e-02 | 1.361e-02 | 166.1 |
| FP-2 | Lambda_sc,min(1e+16) | 4.322 | 3.453e-02 | 7.314e-02 | 1.256e-01 | 4.171e-02 | 9.369 |
| FP-2 | M_H,min | 3.051 | 6.928e-02 | 1.467e-01 | 2.519e-01 | 5.907e-02 | 1.776e-15 |
| FP-2 | eps_X = 2 c2 \|X\| (max) |  | 8.69 |  |  | J~ zero crossings: 0 |  |
| FP-2b | Lambda_sc,min(1e+13) | 139.9 | 2.386e-05 | 4.786e-05 | 9.587e-05 | 1.647e-03 | 1.956e+04 |
| FP-2b | Lambda_sc,min(1e+14) | 44.25 | 2.385e-04 | 4.783e-04 | 9.582e-04 | 5.206e-03 | 1953 |
| FP-2b | Lambda_sc,min(1e+15) | 14.03 | 2.370e-03 | 4.754e-03 | 9.524e-03 | 1.641e-02 | 192.4 |
| FP-2b | Lambda_sc,min(1e+16) | 4.56 | 2.245e-02 | 4.503e-02 | 9.020e-02 | 5.051e-02 | 16.28 |
| FP-2b | M_H,min | 2.124 | 1.035e-01 | 2.076e-01 | 4.158e-01 | 1.084e-01 | 8.882e-16 |
| FP-2b | eps_X = 2 c2 \|X\| (max) |  | 5.53 |  |  | J~ zero crossings: 0 |  |
| FP-2 | UV: K_UV = 1 - 2 sqrt(2c2) J~ = -2 P_X |  | min 1.03616 | t_B 1.60990 | identity 7.1e-15 | c_UV^2 = 1 |  |
| FP-2b | UV: K_UV = 1 - 2 sqrt(2c2) J~ = -2 P_X |  | min 1.02519 | t_B 1.73910 | identity 4.0e-15 | c_UV^2 = 1 |  |

### 5.4 Screened Hessian, Ward identity และ one loop
$m_{\rm eff}^2=-P_{\Phi\Phi}+P_{\phi\Phi}^2/(3\mu'H+P_{\phi\phi})$. calibration กับ FP-1: M13 = 30.560326 เทียบ M12 = 30.560075.

| model | bare V_PhiPhi(t_B) | screened m_eff^2(t_B) | m_eff^2 > 0 on t - t_B in | min \|C_phi\| | Ward | one loop at 1e15 GeV |
|---|---|---|---|---|---|---|
| FP-1 | -172.1267 | 30.5603 | [-0.224, 0.316] | 2.990e-05 | 1.87e-13 | dDBI 4.8e-12; dKeff 6.8e-12; dV 4.3e-13; grav 3.4e-14 |
| FP-2 | -9.2688 | 0.3333 | [-1.614, 0.402] | 1.461e-01 | 5.88e-15 | dKeff 1.2e-10; dPphiX 1.3e-10; dV 5.3e-13; dc2 1.2e-10; grav 4.2e-14 |
| FP-2b | -4.7512 | 1.0221 | [-0.555, 0.566] | 3.567e-04 | n/a | dKeff 1.0e-10; dPphiX 9.4e-11; dV 5.9e-13; dc2 1.0e-10; grav 4.7e-14 |

---

## 6. Part 4 — matter, in-in f_NL, transfer, tensor และ plug-in

### 6.1 Minimal matter และ transfer
| model | max \|local order\| at t_B, Hdot = 0 | max \|Phi_B + Psi_B\| (zeta_i = 1) [min, max over runs] |
|---|---|---|
| FP-2 | 1.78e-04 | k=0.01: [71.47, 71.47]; k=1: [6.851, 6.851] |
| FP-1 | 1.36e-03 | k=0.01: [141.8, 141.8]; k=1: [6.335, 6.335] |
| FP-1 (M12 registry) | 3.36e-05 | k=1 max 6.335 |
| FP-2 transfer \|T_zeta - 1\| | slope 1.9885 | k^2 coefficient 1814 |
| FP-1 transfer \|T_zeta - 1\| | slope 1.9865 | k^2 coefficient 2173 |

### 6.2 In-in f_NL (iε)
สูตรที่ใช้:
- $B=2\,{\rm Im}\big[\prod u^*(t_e)\big(\int e^{-\epsilon\Phi(t)}W_3(u)\,dt+W_B(t_e)\big)\big]$;
- $W_B$ คือ boundary term ของ M-trick, $B=-a^3e^{3\zeta}M(t+\pi)$;
- $\Phi(t)=\sum_i\int_t^{t_{\rm ref}}\omega_i\,dt'$; เริ่ม integrate ลึกในขอบฟ้าเสียง ($\epsilon\Phi(t_i)\ge40$);
- $f_{NL}=\tfrac56B/\sum P_iP_j$; extrapolate ε → 0 แบบ Richardson.

| model | shape | kappa | t_start | f_NL(t_e=20) | f_NL(t_e=160) | t_e -> inf (eps=0.1) | eps = 0.2/0.1/0.05 at t_e=20 | eps -> 0 (t_e=20) | eps -> 0, t_e -> inf | boundary share |
|---|---|---|---|---|---|---|---|---|---|---|
| FP-1 | equil | 1 | -217.6 | -467.53 | -5458.1 | -6120.3 | [-477.82, -467.53, -463.18] | -458.83 | -6131.2 | 2.52e-09 |
| FP-1 | equil | 0.003 | -1.185e+05 | 20.664 | 11.688 | 10.144 | [31.634, 20.664, 15.1] | 9.5359 | 3.1901 | 7.89e-08 |
| FP-2 | equil | 1 | -259.8 | -171.36 | -3118.8 | -3490.3 | [-171.33, -171.36, -171.71] | -172.05 | -3491.2 | 1.01e-03 |
| FP-2 | squeezed | 1 | -396.7 | 6.4836 | -50.007 | -50.943 |  | n/a | n/a | 9.16e-03 |
| FP-2 | folded | 1 | -400.7 | -9.9816 | -34.611 | 28.335 |  | n/a | n/a | 1.93e-03 |
| FP-2 | equil | 0.003 | -1.415e+05 | 8.3575 | 1.1579 | -0.047964 | [16.07, 8.3575, 5.0966] | 1.8357 | -2.2996 | 2.28e-03 |
| FP-2 | squeezed | 0.003 | -2.164e+05 | 13.606 | 8.6905 | 7.8713 |  | n/a | n/a | 2.63e-03 |
| FP-2 | folded | 0.003 | -2.191e+05 | 7.8221 | 3.2103 | 2.4409 |  | n/a | n/a | 4.01e-03 |
| FP-2b | equil | 1 | -261.7 | -161.03 | -2830.4 | -3133.7 |  | n/a | n/a | 3.44e-04 |
| FP-2b | equil | 0.003 | -1.424e+05 | 7.8317 | 1.0611 | -0.073864 |  | n/a | n/a | 1.29e-03 |
| FP-1 (M12 registry) | equil | 0.003 |  |  |  | -1.4667 |  |  |  |  |

### 6.3 Tensor
| model | I3 (60 k) | I3 (120 k) | k_peak | max \|\|alpha\|^2 - \|beta\|^2 - 1\| |
|---|---|---|---|---|
| FP-1 | 0.287301 | 0.287302 | 2.662 | 2.9e-08 |
| FP-2 | 0.00888172 | 0.00888177 | 0.7414 | 9.6e-09 |
| FP-2b | 0.00759771 | 0.00759589 | 0.6481 | 9.5e-09 |
| FP-1 (M12 registry) |  | 0.287279 |  |  |

### 6.4 20-cycle coupled plug-in
- cycle 1 เข้ามาด้วย δΦ ที่ใหญ่ที่สุดใน stress set.
- cycle ถัดไปรับ δΦ ขาออก × exp(−ΔN_cyc), โดย ΔN_cyc = 63.1785 มาจาก registry M12.

| model | cycles | stress tests | max Friedmann residual | phi_c' range | cycle spread Delta ln a | max exit dPhi | 2x2-Newton vs clock \|dH\| | free Radau C2 drift |
|---|---|---|---|---|---|---|---|---|
| FP-2 | 20/20 | 7/7 | 1.20e-14 | [0.0757, 0.5763] | 6.5e-07 | 4.567e-07 | 9.6e-10 | 3.9e-11 |
| FP-1 | 20/20 | 7/7 | 8.92e-14 | [0.0458, 2.5293] | 5.2e-07 | 3.350e-07 | 1.8e-08 | 2.2e-11 |
| FP-1 (M12 registry) | 20/20 | 7/7 | 1.46e-15 |  |  |  |  |  |

| model | Omega_r | Omega_sigma | dPhi | outcome | Friedmann | min phi_c' | min Dhat |
|---|---|---|---|---|---|---|---|
| FP-2 | 0.3 | 0 | 0 | bounce | 7.6e-15 | 0.0757 | 0.7827 |
| FP-2 | 0 | 0.3 | 0 | bounce | 9.7e-15 | 0.0757 | 0.7827 |
| FP-2 | 0.3 | 0.3 | 0 | bounce | 8.1e-15 | 0.0757 | 0.7827 |
| FP-2 | 0.15 | 0.15 | 0.1 | bounce | 9.7e-15 | 0.0757 | 0.7827 |
| FP-2 | 0.3 | 0.1 | -0.1 | bounce | 8.5e-15 | 0.0757 | 0.7827 |
| FP-2 | 0.1 | 0.3 | 0.2 | bounce | 8.2e-15 | 0.0757 | 0.7827 |
| FP-2 | 0.2 | 0.2 | -0.2 | bounce | 1.2e-14 | 0.0757 | 0.7827 |
| FP-1 | 0.3 | 0 | 0 | bounce | 7.5e-14 | 0.0458 | 7.3580 |
| FP-1 | 0 | 0.3 | 0 | bounce | 8.4e-14 | 0.0458 | 7.3580 |
| FP-1 | 0.3 | 0.3 | 0 | bounce | 8.8e-14 | 0.0458 | 7.3580 |
| FP-1 | 0.15 | 0.15 | 0.1 | bounce | 7.7e-14 | 0.0458 | 7.3580 |
| FP-1 | 0.3 | 0.1 | -0.1 | bounce | 8.4e-14 | 0.0458 | 7.3580 |
| FP-1 | 0.1 | 0.3 | 0.2 | bounce | 8.5e-14 | 0.0458 | 7.3580 |
| FP-1 | 0.2 | 0.2 | -0.2 | bounce | 8.9e-14 | 0.0458 | 7.3580 |

---

## 7. Part 5 — Head-to-head, Grand Scorecard 2026 และ convergence

### 7.1 Head-to-head
| item | B1+K (M11) | FP-1 (M12 registry) | FP-1 (M13 recomputed) | FP-2 (fiducial) | FP-2b | note |
|---|---|---|---|---|---|---|
| action | reconstructed: V_ek(Phi), mu2(phi_c), V_c(phi_c), Phibar(phi_c) from a chosen a(t) + profiles c_Phi^2(t), Kap(t) | closed form: mu0 sech^4, DBI(L4), -3mu0h0/5 sech^5 - V0 sech(c Phi) - kap/2 sech^6 (Phi - lam phi_c)^2 | same | P = -X/2 + c2 X^2 + sg sqrt(2 c2 kap) X U + (kap/2) U^2 + (3/5) mu0 h0 sech^5 + V0 sech(c Phi) = -X/2 + J~^2/2 + ..., U = sech^4 (Phi - lam phi_c) | FP-2 form, constants of Part 2 search | registry text for FP-2: "closed form: heavy-mediator image -X/2 + c2 X^2 + sg sqrt(2 c2 kap) X U - kap U^2/2" (potential terms listed as -V) |
| constant parameters | 4 profile constants + 4 reconstructed functions | 7 (mu0, h0, V0, c, L4, kap, lam) + E_B | same | 8 (mu0, h0, V0, c, c2, kap, lam, sg) + E_B | same 8 (c2 = 11.22, kap = 4.511, lam = 0.7268, h0 = 0.325, V0 = 0.1892) |  |
| zero-reconstruction | NO (inverse problem) | YES (forward ODE from ekpyrotic initial data) | YES (M13 audit CLEAN) | YES (M13 audit CLEAN) | YES |  |
| min G_S (8001x121) | 2.689 | 3.155 | 3.155 | 2.192 | 2.071 |  |
| min F_S (8001x121) | 0.6794 | 3.152 | 3.152 | 0.1177 | 0.05539 |  |
| c_s^2 range (8001x121) | [0.09706, 0.9999] | [n/a, 0.9996] | [0.2183, 0.99961284] | [0.04612, 0.97988425] | [0.02343, 0.96724387] |  |
| min 1 - c_s^2 (50 digits; FP-1 M13 column: double precision on 8001x121) | n/a | 0.0003872 | 0.0003872 | 0.02012 | 0.03276 | M12 value parsed from the registry row text |
| min phi_c' (clock), whole forward run (M12 definition) | n/a | 8.588e-09 | 8.588e-09 | 1.641e-08 | 1.675e-08 | attained at the initial point of the forward run |
| min phi_c' (clock), \|t - t_B\| <= 20 | n/a | n/a | 0.04584 | 0.07568 | 0.07445 |  |
| c_Phi^2(t_B) | n/a | n/a | n/a | 0.04439 | 0.07291 |  |
| screened m_eff^2(t_B) (bare V_PhiPhi) | n/a | 30.56 | 30.56 (-172.1) | 0.3333 (-9.269) | 1.022 (-4.751) |  |
| thinnest 1D pass window (refined; relative width of the parameter) | n/a | V0 1/15 coarse | V0: 0.3116 | mu0: 0.1238 | n/a | fine-tuning measure, not a pass/fail criterion |
| basin (pass / tried) | n/a | pass (M12) | n/a | 60/60 | 20/20 |  |
| E_B,max (M13 definition) [GeV] | n/a | n/a | 1.417e+15 | 1.764e+15 | 1.982e+15 |  |
| E_B,max (M12 normalisation) [GeV] | 1.238e+16 | 6.273e+15 | 6.273e+15 | 7.536e+15 | 8.456e+15 | M13 values x (M12/M13 on FP-1) |
| Lambda_min/H_B at 1e15 (cubic, quartic; M13 def.) | n/a | 25.07, 28.56 | 11.9, 17.76 | 13.24, 19.61 | 14.03, 20.94 | M12 column in the M12 definition |
| M_H,min/H_B | n/a | 14 | 14.14 | 3.051 | 2.124 |  |
| E_B where H_B < M_H <= Lambda_sc closes [GeV] (M13 def.) | n/a | 3.1e+15 | 7.089e+14 | 2.135e+16 | 5.484e+16 | M12 column in the M12 definition |
| Lambda_min/M_H,min at 1e15 | n/a | 1.791 | 0.8418 | 4.34 | 6.607 |  |
| R_4/2 sup (heavy mediator) | n/a | n/a | 0.166 | 0.06928 | 0.1035 |  |
| one-loop max at 1e15 | n/a | 1.32e-11 | 6.804e-12 | 1.278e-10 | 1.047e-10 |  |
| f_NL^equil (kappa = 0.003, t_e -> inf) | -1.975 | -1.467 | 3.19 | -2.3 | -0.07386 | M11/M12 engines vs M13 i-epsilon engine |
| tensor I3 | n/a | 0.2873 | 0.2873 | 0.008882 | 0.007596 |  |
| plug-in cycles / stress | n/a | 20/7 | 20/7 | 20/7 | n/a |  |
| M12 / M13 scorecard | 40/52 PASS | 62/69 PASS | n/a | 66/73 PASS | n/a |  |

### 7.2 Grand Scorecard 2026 (FP-2 fiducial; |z| ≤ 2 PASS, 2 < |z| ≤ 5 TENSION, |z| > 5 FALSIFIED)
| category | quantity | FP-2 prediction | observation / criterion | z | status | FP-1 (M12) | source | note |
|---|---|---|---|---|---|---|---|---|
| theory | ghost-free: min G_S (8001x121, \|t\| <= 20, k/k_B in [1e-4, 1e2]) | 2.19153 | > 0 |  | PASS | 3.155 (PASS) | M13 |  |
| theory | gradient-stable: min F_S (8001x121) | 0.117719 | > 0 |  | PASS | 3.152 (PASS) | M13 |  |
| theory | max c_s^2 (8001x121; 50-digit min 1 - c_s^2 = 2.0116e-02) | 0.979884 | < 1 (subluminal) |  | PASS | 0.9996 (PASS) | M13 |  |
| theory | min c_s^2 (8001x121) | 0.0461195 | > 0 |  | PASS |  | M13 |  |
| theory | ghost-free: min G_S (16001x241, \|t\| <= 20, k/k_B in [1e-4, 1e2]) | 2.19153 | > 0 |  | PASS | 3.155 (PASS) | M13 |  |
| theory | gradient-stable: min F_S (16001x241) | 0.117719 | > 0 |  | PASS | 3.152 (PASS) | M13 |  |
| theory | max c_s^2 (16001x241; 50-digit min 1 - c_s^2 = 2.0116e-02) | 0.979884 | < 1 (subluminal) |  | PASS | 0.9996 (PASS) | M13 |  |
| theory | min c_s^2 (16001x241) | 0.0461195 | > 0 |  | PASS |  | M13 |  |
| theory | constraint determinant min Dhat (\|t\| <= 20) | 0.782676 | > 0 (no pole of the constraint) |  | PASS | 9.137e-08 (PASS) | M13 |  |
| theory | clock: min phi_c' over the whole forward run (cusp test; M12 definition) | 1.64116e-08 | > 0 |  | PASS | 8.588e-09 (PASS) | M13 | minimum at the initial point t - t_B = -6.093e+07; FP-1 recomputed by M13: 8.588047e-09; \|t - t_B\| <= 20: FP-2 0.07568 |
| theory | clock fold: min D_c over the whole forward run | 7.72697e-07 | > 0 |  | PASS | 0 (PASS) | M13 |  |
| theory | screened Hessian m_eff^2 at t_B (bare V_PhiPhi = -9.269) | 0.333316 | > 0 |  | PASS | 30.56 (PASS) | M13 |  |
| theory | S3/S4/constraint principal parts at t_B and both Hdot = 0 (50 digits, 96-node contour) | 3.88548e-60 | 0 (no pole) |  | PASS | 9.368e-53 (PASS) | M13 |  |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S2 (192 GL nodes) | 5.53475e-23 | < 1e-12 |  | PASS | 1.695e-20 (PASS) | M13 |  |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S3 (192 GL nodes) | 9.00139e-17 | < 1e-12 |  | PASS | 1.024e-16 (PASS) | M13 |  |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S4 (192 GL nodes) | 1.07501e-16 | < 1e-12 |  | PASS | 4.119e-16 (PASS) | M13 |  |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S2 (384 GL nodes) | 5.53475e-23 | < 1e-12 |  | PASS | 1.695e-20 (PASS) | M13 |  |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S3 (384 GL nodes) | 9.00139e-17 | < 1e-12 |  | PASS | 1.024e-16 (PASS) | M13 |  |
| theory | covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S4 (384 GL nodes) | 1.07501e-16 | < 1e-12 |  | PASS | 4.119e-16 (PASS) | M13 |  |
| theory | Ward identity W3_000(k -> 0) = 27 L0 | 5.88007e-15 | < 1e-10 |  | PASS |  | M13 |  |
| strong coupling | E_B,max^(3) (min_{\|t\|<=2} Lambda^(3) >= 10 H_B), M13 definition | 1.76418e+15 | >= 1e15 GeV |  | PASS | 1.4165e+15 (M13 def.) | M13 |  |
| strong coupling | E_B,max^(3), transferred to the M12 normalisation (x FP-1 ratio) | 7.82913e+15 | >= 1e15 GeV |  | PASS | 6.286e+15 (PASS) | M13 x ratio |  |
| strong coupling | E_B,max^(4) (min_{\|t\|<=2} Lambda^(4) >= 10 H_B), M13 definition | 3.276e+15 | >= 1e15 GeV |  | PASS | 2.7271e+15 (M13 def.) | M13 |  |
| strong coupling | E_B,max^(4), transferred to the M12 normalisation (x FP-1 ratio) | 7.53611e+15 | >= 1e15 GeV |  | PASS | 6.273e+15 (PASS) | M13 x ratio |  |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV (M13 definition) | 207.607 | <= 1 (hot bounce) |  | **CONDITIONAL** | 109.3 (CONDITIONAL) | M13 | cold bounce + delayed reheating T_rh <= Lambda_min |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV (M13 definition) | 65.4195 | <= 1 (hot bounce) |  | **CONDITIONAL** | 34.56 (CONDITIONAL) | M13 | cold bounce + delayed reheating T_rh <= Lambda_min |
| 1-loop | max(dc2/c2, dP_phiX, dV/V, dK/K) at E_B = 1e+11 (power counting) | 1.25852e-18 | << 1 |  | PASS | 1.186e-19 (PASS) | M13 |  |
| 1-loop | max(dc2/c2, dP_phiX, dV/V, dK/K) at E_B = 1e+12 (power counting) | 1.25854e-16 | << 1 |  | PASS | 1.186e-17 (PASS) | M13 |  |
| 1-loop | max(dc2/c2, dP_phiX, dV/V, dK/K) at E_B = 1e+13 (power counting) | 1.25872e-14 | << 1 |  | PASS | 1.186e-15 (PASS) | M13 |  |
| 1-loop | max(dc2/c2, dP_phiX, dV/V, dK/K) at E_B = 1e+14 (power counting) | 1.26052e-12 | << 1 |  | PASS | 1.186e-13 (PASS) | M13 |  |
| 1-loop | max(dc2/c2, dP_phiX, dV/V, dK/K) at E_B = 1e+15 (power counting) | 1.27846e-10 | << 1 |  | PASS | 1.32e-11 (PASS) | M13 |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+11 (heavy-mediator UV completion) | 1 < 3.05 <= 1.32e+03 | ordered |  | PASS | 1 < 14.0 <= 2.51e+03 (PASS) | M13 |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+12 (heavy-mediator UV completion) | 1 < 3.05 <= 417 | ordered |  | PASS | 1 < 14.0 <= 793 (PASS) | M13 |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+13 (heavy-mediator UV completion) | 1 < 3.05 <= 132 | ordered |  | PASS | 1 < 14.0 <= 251 (PASS) | M13 |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+14 (heavy-mediator UV completion) | 1 < 3.05 <= 41.7 | ordered |  | PASS | 1 < 14.0 <= 79.3 (PASS) | M13 |  |
| scales | H_B < M_H <= Lambda_sc at E_B = 1e+15 (heavy-mediator UV completion) | 1 < 3.05 <= 13.2 | ordered |  | PASS | 1 < 14.0 <= 25.1 (PASS) | M13 |  |
| scales | E_B where H_B < M_H <= Lambda_sc closes (M13 definition) | 2.13541e+16 | vs E_B,max = 1.7642e+15 (M13) |  | PASS | 7.0889e+14 (M13 def.) | M13 |  |
| heavy mediator | R_4/2 = sup J~dot^2/(M_H^2 J~^2) (dropped -(dJ~)^2/(2 M_H^4) vs kept J~^2/2) | 0.0692845 | << 1 |  | PASS |  | M13 |  |
| heavy mediator | R_4/2 pointwise max where \|J~\| > 1% max | 0.14674 | < 1 |  | PASS |  | M13 |  |
| heavy mediator | max chi_H = \|J~\|/M_H (M_Pl = 1) | 0.059074 | << 1 |  | PASS |  | M13 |  |
| heavy mediator | min M_H,eff^2 = M_H^2 - kap sech^8 phi_c at M_H = M_H,min (lower edge of the allowed M_H window) | 1.77636e-15 | >= 0 |  | PASS |  | M13 | zero by construction: M_H,min = sqrt(kap max sech^8) |
| heavy mediator | min M_H,eff^2 at M_H = Lambda_sc,min(1e15) (upper edge of the window) | 166.073 | > 0 |  | PASS |  | M13 |  |
| heavy mediator | tree-level X^3: absent in the heavy-mediator completion (J~ linear in X); radiative c3 X^3/(c2 X^2) ~ loop x eps_X at 1e15 | 1.11093e-09 | << 1 |  | PASS |  | M13 |  |
| heavy mediator | eps_X = 2 c2 \|X\| max (= X^3/X^2 ratio of a DBI-like completion with c3 = 2 c2^2) | 8.68959 | < 1 (only if not heavy-mediator) |  | **CONDITIONAL** |  | M13 | FP-2 is not a small-X EFT: it is valid only in the heavy-mediator completion, not as a truncated DBI/X-expansion |
| heavy mediator | UV (E > M_H): Phi kinetic coefficient -2 P_X = 1 - 2 sqrt(2 c2) J~ (min) ; c_UV^2 = 1 exactly | 1.03616 | > 0 (ghost-free, luminal) |  | PASS |  | M13 |  |
| matter coupling | minimal test fluids (w = 1/3, 1/15; k = 1, 0.01): local order at t_B and Hdot = 0 | 0.000178449 | finite (order 0) |  | PASS | 0.00136 (M13 recomputed) | M13 |  |
| cycles | plug-in Friedmann constraint (constraint-exact, 20 cycles + 7 stress tests) | 1.20221e-14 | < 1e-11 |  | PASS | 1.46e-15 (PASS) | M13 |  |
| cycles | plug-in phi_c' > 0, no fold (20 cycles + 7 stress) | 0.0756781 | > 0 |  | PASS | 0.02848 (PASS) | M13 | cycles 20/20, stress 7/7 |
| theory | basin: 60 Halton initial data on 3 grids + 50 digits | 60 | 60/60 |  | PASS |  | M13 |  |
| CMB | n_s (entropic module tuned to 0.9743) vs P-ACT-LB | 0.974295 | 0.9743+-0.0034 | -0.001 | PASS | 0.974294 (PASS) | transfer through the forward FP-2 bounce (k^2 coefficient ratio x M12 shift) | kind: fit |
| CMB | n_s (entropic module tuned to 0.9649) vs Planck 2018 | 0.964895 | 0.9649+-0.0042 | -0.001 | PASS | 0.964894 (PASS) | transfer through the forward FP-2 bounce (k^2 coefficient ratio x M12 shift) | kind: fit |
| CMB | alpha_s vs P-ACT-LB | 0 | 0.0062+-0.0052 | -1.192 | PASS | 0 (PASS) | inherited (exact power law of the entropic module) |  |
| CMB | alpha_s vs Planck 2018 | 0 | -0.0045+-0.0067 | 0.672 | PASS | 0 (PASS) | inherited (exact power law of the entropic module) |  |
| CMB | f_NL^local (entropic conversion, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.069 | PASS | -1.25 (PASS) | inherited (bounce-independent conversion) |  |
| CMB | f_NL^equil (bounce, kappa = 0.003, t_e -> inf, eps -> 0; M13 i-epsilon in-in) | -2.29956 | -26+-47 | 0.504 | PASS | -1.467 (PASS) | M13 | FP-1 with the same M13 engine: 3.19 (z = 0.621) |
| theory | perturbativity max \|f_NL\| Delta_zeta at E_B,max (kappa = 0.003) | 7.20399e-09 | << 1 |  | PASS | 0.0008923 (PASS) | M13 |  |
| GW170817 | c_T^2 - 1 | 0 | (-3e-15, +7e-16) on c_T - 1 | 0.000 | PASS | 0 (PASS) | exact: no tensor operator in the FP-2 action |  |
| Cassini/LLR/MICROSCOPE | PPN gamma - 1 today (GR value; slowest non-GR operator sech^4 phi_c as in FP-1) | 0 | 2.1e-05+-2.3e-05 | -0.913 | PASS | 0 (PASS) | inherited late-time bound (M12 10^(-103.7)) |  |
| Cassini/LLR/MICROSCOPE | PPN beta - 1 today (GR value; slowest non-GR operator sech^4 phi_c as in FP-1) | 0 | -4.1e-05+-7.8e-05 | 0.526 | PASS | 0 (PASS) | inherited late-time bound (M12 10^(-103.7)) |  |
| Cassini/LLR/MICROSCOPE | WEP eta today (GR value; slowest non-GR operator sech^4 phi_c as in FP-1) | 0 | -1.5e-15+-2.7e-15 | 0.546 | PASS | 0 (PASS) | inherited late-time bound (M12 10^(-103.7)) |  |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+14), I3-ratio transfer | 4.58976e-23 | <= 1.232e-06 |  | PASS | 1.485e-21 (PASS) | M13 I3 ratio x M12 | f_peak = 8.09e+06 Hz |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> inf |  | **FALSIFIED** | 7 (FALSIFIED) | inherited (cyclic embedding, model-independent) |  |
| BGV | lambda_past (E_B = 1e+14) | 1.85144e+48 | finite => past-incomplete |  | **CONDITIONAL** | 1.851e+48 (CONDITIONAL) | inherited |  |
| cycles | T_rh/Lambda_min (E_B = 1e+14), Lambda-ratio transfer | 0.358686 | <= 1 |  | PASS | 0.399 (PASS) | M12 x Lambda_FP1/Lambda_FP2 (M13) |  |
| cycles | dN_cyc (E_B = 1e+14) | 61.6457 | > 0 (Regime B) |  | PASS | 61.65 (PASS) | inherited |  |
| BBN/N_eff | Omega_GW h^2 one bounce (E_B = 1e+15), I3-ratio transfer | 2.09747e-18 | <= 1.232e-06 |  | PASS | 6.785e-17 (PASS) | M13 I3 ratio x M12 | f_peak = 1.18e+08 Hz |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 28 | bounce must survive m -> inf |  | **FALSIFIED** | 28 (FALSIFIED) | inherited (cyclic embedding, model-independent) |  |
| BGV | lambda_past (E_B = 1e+15) | 1.23942e+49 | finite => past-incomplete |  | **CONDITIONAL** | 1.239e+49 (CONDITIONAL) | inherited |  |
| cycles | T_rh/Lambda_min (E_B = 1e+15), Lambda-ratio transfer | 0.377156 | <= 1 |  | PASS | 0.4196 (PASS) | M12 x Lambda_FP1/Lambda_FP2 (M13) |  |
| cycles | dN_cyc (E_B = 1e+15) | 63.1785 | > 0 (Regime B) |  | PASS | 63.18 (PASS) | inherited |  |
| N_eff | N_eff vs Planck 2018 (Regime B, E_B = 1e15, one bounce) | 3.044 | 2.99+-0.17 | 0.318 | PASS | 3.044 (PASS) | M13 I3 ratio x M12 dN_eff |  |
| N_eff | N_eff vs P-ACT-LB 2025 (Regime B, E_B = 1e15, one bounce) | 3.044 | 2.86+-0.13 | 1.415 | PASS | 3.044 (PASS) | M13 I3 ratio x M12 dN_eff |  |
| CMB | r_0.05 (relic tensors) | 5.6222e-73 | < 0.036 (BK18) |  | PASS | 1.819e-71 (PASS) | M13 I3 ratio x M12 |  |
| **รวม** | CONDITIONAL 5, FALSIFIED 2, PASS 66 |  |  | max \|z\| 1.415 |  | M12 FP-1: PASS 62 / 69 |  |  |

### 7.3 ตารางการลู่เข้า (convergence)
| quantity | value a | value b | rel. difference (or residual / error drop) | note |
|---|---|---|---|---|
| 50-digit covariant FD rel. error S2: 192 vs 384 GL nodes | 5.53474735e-23 | 5.53474735e-23 | 0.00e+00 | Richardson (h, h/2); both << 1e-12 |
| S2: single h vs Richardson (384 nodes) | 1.576866219e-16 | 5.53474735e-23 | b/a = 3.5e-07 |  |
| 50-digit covariant FD rel. error S3: 192 vs 384 GL nodes | 9.001389187e-17 | 9.001389187e-17 | 0.00e+00 | Richardson (h, h/2); both << 1e-12 |
| S3: single h vs Richardson (384 nodes) | 4.515082266e-11 | 9.001389187e-17 | b/a = 2.0e-06 |  |
| 50-digit covariant FD rel. error S4: 192 vs 384 GL nodes | 1.075012491e-16 | 1.075012491e-16 | 0.00e+00 | Richardson (h, h/2); both << 1e-12 |
| S4: single h vs Richardson (384 nodes) | 7.69611539e-11 | 1.075012491e-16 | b/a = 1.4e-06 |  |
| covariant <-> ADM pointwise identity (40 digits) | 3.104553519e-52 | 0 | residual (exact value 0): 3.10e-52 |  |
| jets vs SymPy series (35 digits) | 5.724883308e-36 | 0 | residual (exact value 0): 5.72e-36 |  |
| background DOP853 vs Radau: max \|dH\| | 5.425596361e-09 | 0 | residual (exact value 0): 5.43e-09 |  |
| minisuperspace EL residual (40 digits, 52 checks) | 3.25133563e-45 | 0 | residual (exact value 0): 3.25e-45 |  |
| min G_S: 8001x121 vs 16001x241 | 2.191532881 | 2.191532881 | 0.00e+00 |  |
| min F_S: 8001x121 vs 16001x241 | 0.1177186486 | 0.1177186486 | 0.00e+00 |  |
| max c_s^2: 8001x121 vs 16001x241 | 0.9798842516 | 0.9798842876 | 3.67e-08 |  |
| 50-digit min 1 - c_s^2: top-20 vs top-400 | 0.02011571851 | 0.02011571851 | 0.00e+00 |  |
| basin pass: 801x41 vs 16001x241 | 60 | 60 | 0.00e+00 |  |
| fp2 principal parts: 96 vs 48 nodes (absolute) | 3.885484739e-60 | 2.66083482e-33 | b/a = 6.8e+26 |  |
| fp2 E_B,max^(3): 1x vs 2x strong-coupling grid | 1.764179817e+15 | 1.763687666e+15 | 2.79e-04 |  |
| fp2 E_B,max^(4): 1x vs 2x strong-coupling grid | 3.276004374e+15 | 3.274890617e+15 | 3.40e-04 |  |
| fp2 tensor I3: 60 vs 120 k | 0.008881724425 | 0.008881774421 | 5.63e-06 |  |
| fp2 plug-in: clock vs 2x2-Newton integrator, max \|dH\| | 9.61332014e-10 | 0 | residual (exact value 0): 9.61e-10 |  |
| fp1 principal parts: 96 vs 48 nodes (absolute) | 4.53104445e-46 | 3.982594661e-21 | b/a = 8.8e+24 |  |
| fp1 E_B,max^(3): 1x vs 2x strong-coupling grid | 1.416527296e+15 | 1.416545752e+15 | 1.30e-05 |  |
| fp1 E_B,max^(4): 1x vs 2x strong-coupling grid | 2.727119455e+15 | 2.727438086e+15 | 1.17e-04 |  |
| fp1 tensor I3: 60 vs 120 k | 0.2873014096 | 0.2873021354 | 2.53e-06 |  |
| fp1 plug-in: clock vs 2x2-Newton integrator, max \|dH\| | 1.789472263e-08 | 0 | residual (exact value 0): 1.79e-08 |  |
| f_NL^equil FP-2 kappa = 1, t_e = 20: DOP853 vs Radau | -171.3644223 | -171.3644209 | 8.29e-09 |  |
| f_NL^equil FP-2 kappa = 1, t_e = 20: 1x vs 2x source grid | -171.3644223 | -171.3644175 | 2.81e-08 |  |
| f_NL^equil FP-2 kappa = 1, t_e = 20: 40 vs 60 damping e-folds | -171.3644223 | -171.3644813 | 3.44e-07 |  |
| f_NL^equil FP-2 kappa = 0.003, t_e = 20: 40 vs 60 damping e-folds | 8.357500309 | 8.357561822 | 7.36e-06 |  |
| fp2.equil.k1, t_e = 20: eps = 0.1 vs eps -> 0 | -171.3644223 | -172.0465616 | 3.96e-03 | eps-extrapolation uncertainty 2.1e-01 |
| fp2.equil.k0.003, t_e = 20: eps = 0.1 vs eps -> 0 | 8.357500309 | 1.835694957 | 7.80e-01 | eps-extrapolation uncertainty 4.0e-01 |
| fp1.equil.k1, t_e = 20: eps = 0.1 vs eps -> 0 | -467.5329247 | -458.8309353 | 1.86e-02 | eps-extrapolation uncertainty 5.3e-01 |
| fp1.equil.k0.003, t_e = 20: eps = 0.1 vs eps -> 0 | 20.66383689 | 9.535904141 | 5.39e-01 | eps-extrapolation uncertainty 5.3e-02 |

---

## 8. ข้อจำกัดและงานเปิด
- **ไม่ได้ทำในรอบนี้ (ตามขอบเขต):** OH-6 (3D lattice) และ OH-8 (3+1D BKL).
- **f_NL:** engine ของ M13 กับค่าใน registry ของ M12 ไม่ตรงกันสำหรับ FP-1 (M13 3.19, M12 -1.467) ดังนั้น f_NL^equil ที่ใช้ในคำตัดสินด้าน Planck มาจาก M13 (รายละเอียดในหัวข้อ 2 ข้อ 4).
- **นิยาม Λ_sc:** ใช้ normalisation ของ M13 กับทุกโมเดลเพื่อให้เทียบกันได้ตรง ๆ. ค่าในสเกลของ M12 เป็นค่าโอนด้วยอัตราส่วนบน FP-1.
- **โมดูล n_s, α_s, f_NL^local และการฝังตัวแบบวัฏจักร:** โอนจาก M12 (CONDITIONAL).
- **f_NL ที่ κ = 0.003 ยังลดลงตาม t_e:** ε → 0 ที่ t_e = 10…160 ได้ [3.52, 1.84, 0.55, -0.633, -1.71]; ค่า t_e → ∞ = -2.3 มาจากการ extrapolate (ความไม่แน่นอน ~ 1.1 จากผลต่างสองจุดสุดท้าย) — |z| เทียบ Planck ยังเล็กกว่า 2 มาก
- **f_NL ที่ κ = 1:** ไม่ลู่เข้าตาม t_e (โหมดไม่แข็งตัวหลัง bounce) ทั้ง FP-1 และ FP-2 จึงไม่ใช้เป็น observable
- **fine-tuning:** FP-1 V0: ช่วงผ่าน [0.84244, 1.1541] (กว้าง 31.2% ของค่า fiducial); FP-2 h0: ช่วงผ่าน [0.2992, 0.35289] (กว้าง 16.9% ของค่า fiducial); FP-2 mu0: ช่วงผ่าน [1.3723, 1.558] (กว้าง 12.4% ของค่า fiducial) — ตรวจเฉพาะทิศทาง 1D; กล่อง 5D ±25% ผ่าน 57/243
- **นาฬิกา (clock):** min φ̇_c ของ registry M12 (8.5880e-09) เป็นค่าต่ำสุดตลอดการ integrate ซึ่งเกิดที่จุดเริ่มต้นในอดีตไกล; M13 คำนวณซ้ำได้ 8.5880e-09 (FP-1) และ 1.6412e-08 (FP-2). ค่าบนช่วง |t − t_B| ≤ 20 คือ 0.04584 (FP-1) และ 0.07568 (FP-2)

## 9. การรันซ้ำ
```
cd 12_phase4b_fp2_audit
python3 M13_fp2_full_nonlinear_audit.py --parts 1,2,3,4,5   # หรือรันทีละ part; แต่ละ part เขียน results/partials/part_<n>.json
python3 M13_report_tables.py                                  # -> results/M13_tables.md และ REPORT_M13_FP2_FULL_AUDIT.md
```
