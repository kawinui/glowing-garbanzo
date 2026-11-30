# เอกสารปิดขั้นที่ 4 และบันทึกข้อจำกัด / รายการ ON HOLD ขั้นที่ 5A
**โครงการวิจัย:** Observable-First / Relational / Non-identical Cyclic Cosmology  
**สถานะ:** ปิดขั้นที่ 4 (4A–4C) เรียบร้อยแล้ว; ผ่านการพิสูจน์และคำนวณพลวัตข้ามวัฏจักรในขั้นที่ 5A (`step5A_formal_cyclic_cosmology_dynamics.ipynb`) พร้อมระบุอุปสรรคทางคณิตศาสตร์ใหม่อย่างตรงไปตรงมา

---

## ส่วนที่ 1: สรุปปิดขั้นที่ 4 (Checkpoint 4 Closure)
ขั้นที่ 4 ผ่านเกณฑ์การพิสูจน์เชิงสัญลักษณ์และ PDE เต็มรูปแบบครบทั้ง 3 ภาค:
- **4A (`step4A_formal_soil_root_trunk_branch.ipynb`):** พิสูจน์ GNS Inequivalence ($N\to\infty$), Goldstone's Theorem, Field-Redefinition Invariance ($\mathcal{M}_{\mathrm{Cart}}\equiv\mathcal{M}_{\mathrm{Polar}}$, Adler Zero), GMOR (แยก Law/State/Condition), และข้อจำกัดมิติ Coleman / Mermin–Wagner ($d\ge 3$ ที่ $T>0$)
- **4B (`step4B_formal_gauge_and_thermal_branching.ipynb`):** พิสูจน์ Local Gauge Branching ($U(1)_{\mathrm{local}}$ และ $SU(2)_L\times U(1)_Y\to U(1)_{\mathrm{EM}}$), Elitzur/FMS gauge-invariant observables, $R_\xi$ Ward $\xi$-cancellation, และ 1-loop Thermal $V_{\mathrm{eff}}(\phi, T)$ (2nd-order vs. 1st-order + Daisy resummation)
- **4C (`step4C_formal_kibble_zurek_branch_selection.ipynb`):** พิสูจน์ Kibble–Zurek scaling, ผลเฉลยแม่นตรง TDGL ($\mathrm{erfc}$) และ Klein–Gordon (Airy), $S^1$ winding $P(|W|=1)=\frac{1}{4}$, เกณฑ์ Seed-vs-Noise $h_* \sim \sqrt{D}\tau_Q^{-(d+2)/8}$, และยืนยันบน Nonlinear 1+1D Stochastic TDGL PDE

---

## ส่วนที่ 2: ข้อจำกัดและรายการ `ON HOLD` ใหม่ที่ตรวจพบในขั้นที่ 5A (`OH-7` ถึง `OH-9`)

| รหัส | คอขวดที่ติด ON HOLD ในขั้นที่ 5A | ทฤษฎีบทอุปสรรค (Obstruction / No-Go) ที่พิสูจน์แล้ว | ผลกระทบต่อสมมติฐานตั้งต้น / แนวทางอ้อม |
| :--- | :--- | :--- | :--- |
| **OH-7** | **The Tolman–BGV Past-Incompleteness Dilemma** | (1) **Tolman (1931) + Geometric Sum:** หาก $S_{n+1} = r S_n$ ($r>1$) ในจักรวาลปิด เวลารวมย้อนอดีตมีค่าจำกัด $\sum_{m=0}^\infty T_0 r^{-2m/3} = \frac{T_0(1+\delta)}{\delta} < \infty$ และ $M_r$ ตกต่ำกว่าเกณฑ์ $\frac{243}{4\kappa_G^2\rho_c}$ ในจำนวนรอบจำกัด; (2) **BGV Theorem (2003):** หากขยายสุทธิข้ามรอบ ($\langle H \rangle = N_{\mathrm{cyc}}/T_{\mathrm{cyc}} > 0$) เพื่อเจือจางเอนโทรปี กาลอวกาศจะ past geodesically incomplete | **ท้าทายแนวคิด "ไม่มีจุดเริ่มต้นสัมบูรณ์ในอดีต" โดยตรง** — ทางอ้อมที่ต้องตรวจใน 5B คือ (ก) การรีเซ็ตเอนโทรปีหยาบผ่านขอบฟ้า/ภาคส่วนซ่อนเร้นในปริภูมิฮิลเบิร์ตอนันต์ (V3b) หรือ (ข) วัฏจักรที่ $\langle H \rangle = 0$ เชิงสถิติโดยไม่เพิ่มเอนโทรปีสุทธิแบบเรขาคณิต |
| **OH-8** | **BKL Shear Anisotropy Instability ระหว่างการหดตัว** | **Belinsky–Khalatnikov–Lifshitz (1970):** อัตราส่วน $\rho_{\mathrm{shear}}/\rho_w \propto a^{3(w-1)} \to +\infty$ เมื่อ $a\to 0$ สำหรับสสารปกติทุกชนิด $w < 1$ (ฝุ่น $w=0$, รังสี $w=1/3$) ทำให้การหดตัวแตกระเบิดเป็นความโกลาหล | ทางอ้อมเชิงพลวัตที่พิสูจน์เงื่อนไขแล้วใน V2c คือต้องมีเฟสหดตัวแบบ **ultra-stiff / ekpyrotic ($w > 1$)** ก่อนถึงจุด bounce |
| **OH-9** | **ต้นกำเนิดเชิงจุลภาคของพจน์ Effective Bounce $(1 - \rho/\rho_c)$** | ใน GR คลาสสิก การเกิด bounce สำหรับ $k\le 0$ บังคับละเมิด NEC ($\rho+p<0$) ส่วนสมการ $H^2 = \frac{\kappa_G}{3}\rho(1-\rho/\rho_c) - k/a^2$ ใน 5A ยังเป็น **effective ansatz** ที่ยังไม่ได้อนุมานจากทฤษฎีแรงโน้มถ่วงควอนตัมที่เชื่อมกับขั้นที่ 3 (`OH-4`, `OH-5`) | ระบุสถานะชัดเจนว่าเป็น effective cosmological dynamics ยังไม่ใช่การพิสูจน์ Quantum Gravity |

---

## ส่วนที่ 3: ทะเบียน `ON HOLD` รวมทั้งหมดหลังจบขั้นที่ 5A (9 ข้อ)
- **ขั้นที่ 3:** `OH-1` (Sharp Lorentz cone / Identity Thm), `OH-2` ($L_1\not\hookrightarrow L_2$ / Schoenberg), `OH-3` (Weak-coupling 2-sector Lorentz / Bloch), `OH-4` (WEP self-energy & 3+1D UV renormalization), `OH-5` (Spin-2 $\gamma=1$ & 2PN / Nordström No-Go)
- **ขั้นที่ 4:** `OH-6` (Linde's IR Non-Perturbative Problem at $O(g^6 T^4)$)
- **ขั้นที่ 5A:** `OH-7` (Tolman–BGV Past-Incompleteness Dilemma), `OH-8` (BKL Shear Instability for $w<1$), `OH-9` (Microscopic origin of effective bounce correction $\rho/\rho_c$)
