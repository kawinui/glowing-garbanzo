# บันทึกข้อจำกัดและขอบเขตการพิสูจน์ขั้นที่ 4 (Step 4A, 4B & 4C Complete Limitations Ledger)
**โครงการวิจัย:** Observable-First / Relational / Non-identical Cyclic Cosmology  
**วัตถุประสงค์:** บันทึกข้อจำกัด เงื่อนไขโดเมน และรายการ `ON HOLD` ตลอดขั้นที่ 4 (4A–4C) ต่อเนื่องจาก `OH-1`–`OH-5` ของขั้นที่ 3 อย่างโปร่งใส

---

## ส่วนที่ 1: ข้อจำกัดจากขั้นที่ 4A (`step4A_formal_soil_root_trunk_branch.ipynb`)

| รหัส | ข้อจำกัดของขั้นที่ 4A | ทฤษฎีบท / เหตุผลทางคณิตศาสตร์ที่พิสูจน์แล้ว | สถานะ |
| :--- | :--- | :--- | :--- |
| **L4A-1** | **เงื่อนไขมิติพื้นที่ขั้นต่ำ ($d \ge 3$ ที่ $T>0$)** | **Coleman's Theorem** ($T=0, d=1$) และ **Mermin–Wagner–Hohenberg** ($T>0, d\le 2$): กิ่ง SSB ต่อเนื่องพังทลายจากความผันผวน IR | Permanent Domain Bound |
| **L4A-2** | **ต้องใช้ขีดจำกัดปริมาตรอนันต์ ($N, V \to \infty$)** | **Haag Inequivalence** vs. **Perron–Frobenius** ในปริมาตรจำกัด (LMG tunneling gap $\Delta E > 0$ เสมอ; ยืนยันด้วย `mpmath` 50 หลักที่ $N=80$ ได้ $+4.55054\times 10^{-15} > 0$ พ้นขีดจำกัด float64) | Domain Condition |
| **L4A-3** | **สมมาตรโกลบอล $U(1)/O(N)$ เท่านั้น** | ยังไม่มีแรงพิสัยสั้น–พิสัยไกลจากสมมาตรเกจท้องถิ่น | **ปลดล็อกแล้วใน 4B** |
| **L4A-4** | **Tree-level บนกาลอวกาศราบ Minkowski** | ยังไม่รวม loop corrections และความโค้งกาลอวกาศ | ขอบเขตชัดเจน |

---

## ส่วนที่ 2: ข้อจำกัดจากขั้นที่ 4B (`step4B_formal_gauge_and_thermal_branching.ipynb`)

| รหัส | ข้อจำกัดของขั้นที่ 4B | ทฤษฎีบท / เหตุผลทางคณิตศาสตร์ที่พิสูจน์แล้ว | สถานะ |
| :--- | :--- | :--- | :--- |
| **L4B-1** | **ห้ามตีความว่า Local Gauge Symmetry "แตก" ด้วย $\langle\Phi\rangle\ne 0$ แบบไร้การตรึงเกจ** | **Elitzur's Theorem (1975):** ต้องใช้ตัวดำเนินการประกอบ FMS ($O_H, O_V^\mu$) ที่ invariant ต่อเกจ | **แก้กรอบตีความแล้วใน 4B** |
| **L4B-2** | **Linde's Infrared Problem (Non-Abelian ที่ $T>0$)** | **Linde (1980):** โหมดแม่เหล็กตามขวาง $m_{\mathrm{mag}} \sim g^2 T$ ทำให้ perturbation theory พังที่ 4-loop ($O(g^6 T^4)$) | **พักไว้ (ON HOLD — `OH-6`)** |
| **L4B-3** | **การพังของ High-$T$ Cubic Truncation ($y=m/T \gtrsim 0.5$)** | อินทิเกรตแม่นตรง $\Delta J_B(y^2)$ ชี้ว่าคลาดเคลื่อน $36.16\%$ ที่ $y=1$ และพลิกเครื่องหมายที่ $y=2$ ($179.45\%$); และต้องคุม $\frac{9E^2}{4\lambda D} < 1$ | Domain Bound |
| **L4B-4** | **Nielsen Identity และสมดุลความร้อนบนกาลอวกาศราบ** | $V_{\mathrm{eff}}(\phi, T)$ นอกจุดนิ่งขึ้นกับ $\xi$; ขั้น 4B ยังใช้สมดุลความร้อนคงที่ | **ปลดล็อกพลวัตไม่สมดุลแล้วใน 4C** (ยังเหลือการขยายตัวจักรวาล $H(t)$ ในขั้น 5) |

---

| **L4B-5** | **ข้อตกลง Metric Signature `(+,-,-,-)` และเงื่อนไข $\lambda \ll e^2$ ใน Daisy Resummation** | สมุดคำนวณขั้น 4A–4B ใช้ลายเซ็น QFT `(+,-,-,-)` (ต่างจาก `(-,+,+,+)` ในขั้น 3 และ 5); และสูตร $E_{\mathrm{daisy}}=\frac{e^3}{6\pi}$ ละเลยพจน์กำลังสามสเกลาร์ $\sim(3\lambda)^{3/2}/(12\pi)$ ซึ่งใช้ได้เฉพาะในย่านเกจครอง $\lambda \ll e^2$ | **ระบุเงื่อนไขโดเมนชัดเจนแล้ว (v2)** |

## ส่วนที่ 3: ข้อจำกัดที่ตรวจพบใหม่ในขั้นที่ 4C (`step4C_formal_kibble_zurek_branch_selection.ipynb`)

| รหัส | ข้อจำกัดของขั้นที่ 4C | ทฤษฎีบท / เหตุผลทางคณิตศาสตร์ที่พิสูจน์แล้ว | สถานะ |
| :--- | :--- | :--- | :--- |
| **L4C-1** | **Ginzburg Criterion ($d < d_u = 4$): การพังของ Mean-Field KZM** | ใน 3 มิติ อัตราส่วนความผันผวน $R_G = \frac{\lambda T_c}{m_0\sqrt{\varepsilon}} \ge 1$ เมื่อ $|\varepsilon| \le \varepsilon_G = \frac{\lambda^2 T_c^2}{m_0^2}$ — หาก quench ช้าจน $\hat{\varepsilon} < \varepsilon_G$ เลขชี้กำลัง mean-field ($\nu=1/2$) ใช้ไม่ได้ ต้องเปลี่ยนเป็น Wilson–Fisher ($\nu\approx 0.6717$) | **ข้อจำกัดเชิงโดเมน (Critical Regime Bound)** |
| **L4C-2** | **Fast-Quench Saturation ($\tau_Q \lesssim \tau_0$) และ Logarithmic Noise Correction** | ภายใต้ ramp ที่มีขอบเขต $r(t)=\mathrm{clip}(t/\tau_Q,-1,+1)$ เมื่อ $\tau_Q \le 0.20$ ความหนาแน่นข้อบกพร่องอิ่มตัวคงที่ ($n_{\mathrm{kink}}=0.05612$, กฎกำลัง KZM พัง) และในช่วง KZM การอิ่มตัวไม่เชิงเส้นสร้างพจน์ลอการิทึมที่เอียงเลขชี้กำลังจาก $-0.2500$ เป็น $-0.2339$ | **ข้อจำกัดเชิงโดเมน (ยืนยันด้วย PDE เต็มรูปแบบ)** |
| **L4C-3** | **การลู่ออก UV ของความผันผวนรวมใน $d \ge 2$ และ Post-Quench Coarsening** | $\int d^d k\,S(k,0) \sim \int k^{d-3}\,dk$ ลู่ออก UV เมื่อ $d \ge 2$ จึงต้องใช้ UV cutoff $\Lambda$ (จึงแยกเกณฑ์ $h_*$ จากโหมด IR เท่านั้น); และที่เวลายาวหลัง quench ข้อบกพร่องจะรวมตัวทำลายกัน (Allen–Cahn $L(t)\propto t^{1/2}$) และใน 1D ($T>0$) ความร้อนจะสร้างคู่ kink–antikink ใหม่ตลอดเวลา | **ข้อจำกัดเชิงพลวัต** |
| **L4C-4** | **แหล่งกำเนิดของ $h_{\mathrm{seed}}$ และอัตราเย็นตัว $\tau_Q$ ในระดับจักรวาลวิทยา** | ขั้น 4C พิสูจน์เกณฑ์คัดแยกระหว่าง Noise-Dominated ($h_{\mathrm{seed}} \ll h_*$) กับ Seed-Dominated ($h_{\mathrm{seed}} \gg h_*$) บนเวลาภายนอกคงที่ แต่**ยังไม่ระบุ**กลไกจักรวาลวิทยาว่า $h_{\mathrm{seed}}$ สืบทอดข้าม bounce/crossover มาอย่างไร และ $\tau_Q$ กำหนดโดย $H(t)$ อย่างไร | **ส่งต่อเป็นโจทย์หลักของขั้นที่ 5** (พลวัตข้ามวัฏจักร) |

---

## ส่วนที่ 4: สรุปรายการ `ON HOLD` รวมทั้งหมดหลังจบขั้นที่ 4 (6 ข้อ)
1. **OH-1 (3.5C):** Sharp Lorentz Light Cone ในมิติจำกัด (*Identity Theorem*)
2. **OH-2 (3.6A):** การฝังเมตริกกราฟ $L_1$ ลงในพื้นที่ยูคลิด $L_2$ (*Schoenberg's Theorem*)
3. **OH-3 (3.6B):** Local Lorentz Universality ของ 2 ภาคส่วนในย่านเชื่อมอ่อน (*Bloch's Theorem*)
4. **OH-4 (3.7B–3.8):** การกำเนิด WEP และ 3+1D UV Renormalization ของตัวกลางควอนตัม (*Lang–Firsov / $\Lambda_{\mathrm{UV}}^2$*)
5. **OH-5 (3.9):** การอนุมาน Spin-2 ($\gamma=1$ และ 2PN $=\frac{15\pi}{4}$) โดยไม่สมมติ GR (*Nordström Spin-0 No-Go*)
6. **OH-6 (4B):** Linde's Infrared Non-Perturbative Problem ในทฤษฎีเกจ Non-Abelian ที่ $T>0$ (4-loop $O(g^6 T^4)$)
