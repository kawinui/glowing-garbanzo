# รายงานการตรวจสอบเชิงลึกและคัดค้าน (Adversarial Peer-Review Audit Report)
## โครงการวิจัย: Observable-First / Relational / Non-identical Cyclic Cosmology (ขั้นที่ 1–6)

**ผู้ตรวจประเมิน:** Adversarial Theoretical Physics, Mathematical Physics & Scientific Computing Auditor  
**สภาพแวดล้อมที่รันตรวจจริง:** Python `3.11.2`, NumPy `2.1.3`, SciPy `1.15.2`, SymPy `1.13.3`, mpmath `1.3.0`  
**ขอบเขตเอกสารที่ตรวจ:** ไฟล์รวม `observable_first_complete_package.md` (8,190 บรรทัด; รวมเอกสารต้นฉบับ 35 ไฟล์: สมุดคำนวณ `.ipynb` 20 ฉบับ, รายงาน `.md` 7 ฉบับ, สคริปต์ `.py` 1 ฉบับ, และเอกสาร `.pdf` 7 ฉบับ)

---

## 1. Executive Verdict & Pass/Fail Matrix (ครบทุกขั้น 3.3–6)

### คำตัดสินรวม (Executive Verdict): **PASS WITH REVISIONS (ไม่มี `CRITICAL` Physics/Math Bug — พบ 3 Library Regressions, 6 `MAJOR` Defects, 6 `MINOR` Defects)**

จากการดึงโค้ด Python ทุกเซลล์จากทั้ง **20 สมุดคำนวณ** มารันซ้ำใน namespace แยกอิสระ, เขียน **Independent Verification Scripts จากศูนย์** ด้วย SymPy / 40–50 digit `mpmath` / `DOP853` / Monte Carlo เพื่อพิสูจน์ซ้ำทั้ง 9 จุดเสี่ยงสูงสุดโดยไม่เชื่อ `assert` เดิม, ทดสอบการลู่เข้าเชิงตัวเลขที่ความละเอียด $2\times$, และเทียบข้อมูลสังเกตการณ์จริงจากงานตีพิมพ์:

1. **ความแข็งแกร่งทางคณิตศาสตร์และฟิสิกส์หลัก:** **ไม่พบข้อผิดพลาดระดับ `CRITICAL`** ที่ทำให้ข้อสรุปหลักทางฟิสิกส์หรือบทพิสูจน์เชิงสัญลักษณ์พังทลาย บทพิสูจน์หลักทุกขั้นตั้งแต่ Bel decomposition $6+8+6=20$, ปัจจัย RNC $1/4$, Pauli BCH, Schoenberg $-4,-8$, 2PN deflection ($4\pi\epsilon^2$ vs $\frac{15\pi}{4}\epsilon^2$), Borchers/Adler Zero, $R_\xi$ Ward $\xi$-cancellation, KZM/TDGL `erfc`/Airy, GR NEC/SEC, ดิสคริมิแนนต์จักรวาลปิด $243/4$, First Integral Bianchi I $I(x,y)=(x-c/\sqrt{6})/y$, Bogoliubov $1+2|\beta_k|^2$, ไปจนถึง BPS string tension $\mu_{\mathrm{BPS}}=\pi v^2$ **ผ่านการพิสูจน์อิสระทุกข้อ**
2. **ความโปร่งใสทางญาณวิทยา (Epistemic Discipline):** โครงการนี้รักษาวินัย Observable-First และไม่เปลี่ยนแกนตั้งต้นได้ดีมาก มีการแยกแนวคิดปรัชญา / Toy Model / บทพิสูจน์สัญลักษณ์ / รายการ `ON HOLD` (`OH-1`–`OH-11`) ชัดเจน และรายงานความล้มเหลวตามจริง (เช่น `3.6A` M4, `3.6B` S3, `3.7B` D5, `3.8` E1, `5B` Single-field Blue Tilt, `6` W4 low-$\ell$ และ GUT strings)
3. **ข้อบกพร่องจริงที่ตรวจพบและต้องแก้ไข:**
   - **บั๊กด้านเวอร์ชันไลบรารี (แยกจากบั๊กฟิสิกส์):** **2/20 สมุดคำนวณ (`step5B`, `step6`) รันไม่ผ่านบน SymPy 1.13.3** (เกิด `AssertionError` จากรูปการพิมพ์คีย์ dict ใน `step5B` และ `RecursionError` ใน `sp.simplify(sp.integrate(...))` ของ `step6`) และ `np.trapz` ติด `DeprecationWarning` บน NumPy 2.1.3 ใน `3-7A` และ `step6` (เมื่อใส่ shim เล็กน้อย ผลลัพธ์ตรงกับค่าที่บันทึกไว้ครบทุกหลัก)
   - **ข้อบกพร่องระดับ `MAJOR` (6 ข้อ):** ความคลาดเคลื่อนเชิงตัวเลข **8.51%** จากการอ่านค่าบนกริด ODE แทนการใช้ event root-finder ใน `step5A` V4b; ความคลาดเคลื่อนตัดหางอินทิกรัล Sachs–Wolfe **-5.98%** ที่ $\ell=30$ ใน `step6` Q3; การละเลยแฟกเตอร์ลดทอน $g_*$ ($\approx 0.386$) ในขอบเขต BBN $\Omega_{\mathrm{GW}} h^2$ และนิยาม $H_B$ ที่สูงกว่า $H_{\max}$ ของ bounce อยู่ $2\times$ ใน `step6` Q2; การใช้ศัพท์ "wave impedance" คลาดเคลื่อนจาก "spatial stiffness gradient" ใน `3.9`; การสลับ metric signature `(-,+,+,+)` $\leftrightarrow$ `(+,-,-,-)` โดยไม่ประกาศชัดเจนใน `4B`, สมมติฐานแฝง $\lambda \ll e^2$ ใน Daisy resummation, และค่า gap ติดลบหลอก (`-2.84e-14`) จาก float64 floor ใน `4A` LMG; รวมถึงการปนเลขชี้กำลังวิกฤต $z=1$ (`tau_Q**(-1/3)`) บน ODE ที่มีแรงเสียดทานความร้อนใน `5A` V4b
   - **ข้อบกพร่องระดับ `MINOR` (6 ข้อ):** `run_all_notebooks_audit.py` ตกหล่น 2 ไฟล์ (`3-4`, `3-4B`); จำนวนสมุดคำนวณในรายงานสรุปขัดกัน (`19` vs `20` และ `12` vs `14`); อ้างขอบเขต BK18 ต่างกัน (`0.036` vs `0.035`) ข้ามเอกสารโดยไม่ระบุชุดข้อมูล; ขาดเงื่อนไขกราฟเชื่อมโยงในสูตรเกจ $2^{N-1}$

### ตาราง Pass/Fail Matrix ครบทุกขั้น (20 สมุดคำนวณ)

| ขั้น / ไฟล์ (`.ipynb`) | Reproducibility (Live vs `.md`) | บทพิสูจน์สัญลักษณ์ / ฟิสิกส์อิสระ | การลู่เข้า $2\times$ (Layer 4) | สถานะรวม | หมายเหตุสำคัญ |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **3.4** `light-triangles-3-4` | PASS (0 diff) | VERIFIED | N/A (55-dps exact) | **PASS** | ตกหล่นจาก `run_all_notebooks_audit.py` (`MIN-1`) |
| **3.4B** `light-triangles-3-4B` | PASS (ver diff only) | VERIFIED (ODE $1/4$) | VERIFIED | **PASS** | ตกหล่นจาก `run_all_notebooks_audit.py` (`MIN-1`) |
| **3.5A** `quantum-commutators-3-5A` | PASS ($<10^{-15}$) | VERIFIED | N/A (exact diag) | **PASS** | เงื่อนไข $2^{N-c}$ สำหรับกราฟไม่เชื่อมโยง (`MIN-4`) |
| **3.5B** `quantum-commutators-3-5B` | PASS ($<10^{-16}$) | VERIFIED | N/A (exact diag) | **PASS** | ผลนำร่อง 5 ค่าและ counterexamples ถูกต้อง |
| **3.5B-ext** `3-5B-noise-tradeoff` | PASS ($<10^{-15}$) | VERIFIED (VIF exact) | N/A | **PASS** | พจน์เอียง $2J_x(h_1+h_2)\sin 2\theta$ ถูกต้อง |
| **3.5C** `quantum-commutators-3-5C` | PASS ($<10^{-14}$) | VERIFIED | N/A | **PASS** | ขอบเขต $|\chi|\le C$ และ $O(t^{2d-1})$ ถูกต้อง |
| **3.6A** `quantum-commutators-3-6A` | PASS ($<10^{-14}$) | VERIFIED (Schoenberg) | N/A | **PASS** | M4 FAIL ถูกอธิบายด้วย $L_1$ อย่างแม่นยำ |
| **3.6B** `quantum-commutators-3-6B` | PASS ($<10^{-13}$) | VERIFIED (Bloch) | N/A | **PASS** | S3 FAIL รายงานตามจริง |
| **3.6AB** `3-6AB-deep-audit` | PASS ($<10^{-15}$) | VERIFIED | VERIFIED ($L=60$) | **PASS** | ยืนยันความเสถียรข้ามขนาดระบบ |
| **3.7A** `quantum-commutators-3-7A` | PASS (`trapz` warn) | VERIFIED | N/A | **PASS (LIB)** | `np.trapz` deprecated บน NumPy 2.1 (`LIB-3`) |
| **3.7B** `quantum-commutators-3-7B` | PASS (0 diff) | VERIFIED | N/A | **PASS** | WEP necessity และ D5 FAIL ถูกต้อง |
| **3.8** `quantum-commutators-3-8` | PASS ($<10^{-14}$) | VERIFIED | VERIFIED ($N_{\mathrm{Fock}}$) | **PASS** | 3D $O(k^4)$ $3\times$, Lang–Firsov, Glauber ถูกต้อง |
| **3.9** `quantum-commutators-3-9` | PASS ($10^{-11}$) | VERIFIED (2PN exact) | PASS ($2\times$ dt/seg) | **PASS (MAJ)** | ศัพท์ impedance vs stiffness (`MAJ-4`) |
| **3.3–3.9** `formal-rigorous-audit` | PASS (SymPy print) | VERIFIED | N/A (symbolic) | **PASS (MAJ)** | ศัพท์ impedance (`MAJ-4`), เกจ $2^{N-c}$ (`MIN-4`) |
| **4A** `step4A_formal_soil_root...` | PASS (ver diff only) | VERIFIED (50-dps LMG) | N/A | **PASS (MAJ)** | LMG $N=80$ ติดลบจาก float64 (`MAJ-5c`) |
| **4B** `step4B_formal_gauge_and...` | PASS (dict order) | VERIFIED (`mpmath` $J_B$) | N/A | **PASS (MAJ)** | สลับ signature `(+,-,-,-)` & $\lambda\ll e^2$ (`MAJ-5a,b`) |
| **4C** `step4C_formal_kibble_zurek` | PASS (ver diff only) | VERIFIED (1M MC $S^1$) | PASS ($N_x=1024$) | **PASS** | FFT Parseval และ KZM PDE ลู่เข้า $<0.6\sigma$ |
| **5A** `step5A_formal_cyclic_cosmo` | PASS (0.5% `idx_c`) | VERIFIED (4D Riemann) | **WARN (8.5% grid)** | **PASS (MAJ)** | `idx_c` คลาดเคลื่อน 8.51% (`MAJ-1`), $z=1$ (`MAJ-6`) |
| **5B** `step5B_formal_ekpyrotic...` | **FAIL (SymPy 1.13)** | VERIFIED (w/ shim) | PASS (0.66% IR) | **REVISE** | SymPy dict-key bug (`LIB-1`), IR `t_span` (`MAJ-6b`) |
| **6** `step6_formal_predictions...` | **FAIL (SymPy 1.13)** | VERIFIED (w/ shim) | **WARN (-6% SW)** | **REVISE** | `RecursionError` (`LIB-2`), SW tail (`MAJ-2`), BBN $g_*$ (`MAJ-3`) |

---

## 2. Defect / Issue Log (แยกตามระดับความรุนแรงและแยกบั๊กไลบรารี)

### 2.1 ระดับ `CRITICAL` (ผิดหลักฟิสิกส์/คณิตศาสตร์ที่เปลี่ยนข้อสรุป)
- **ไม่พบ (`0` รายการ):** ไม่มีสมการหลัก, เครื่องหมาย, หรือบทพิสูจน์ใดที่ผิดจนกลับข้อสรุปหลักของโครงการ

### 2.2 หมวด `LIBRARY / VERSION REGRESSIONS` (บั๊กด้านเวอร์ชัน SymPy 1.13.3 / NumPy 2.1.3 — ไม่ใช่บั๊กฟิสิกส์)

| รหัส | ไฟล์และตำแหน่ง (`.md` line / เซลล์) | รายละเอียดข้อผิดพลาด | หลักฐานพิสูจน์อิสระ | วิธีแก้ที่เสนอ |
| :--- | :--- | :--- | :--- | :--- |
| **LIB-1** | `step5B_formal_ekpyrotic_and_perturbations.ipynb` Cell 2 (`md` บรรทัด 6911, code บรรทัด 30) | `assert eigs_ek == {3 - c**2 / 2: 2}` เกิด `AssertionError` บน SymPy 1.13.3 | `J_ek.eigenvals()` คืน `{-(c**2 - 6)/2: 2}` ซึ่ง `sp.simplify(key - (3 - c**2/2)) == 0` (เท่ากันทางพีชคณิตแต่ต่างกันเชิงโครงสร้างคีย์ dict) | เปลี่ยนเป็นตรวจ `len(eigs_ek)==1`, multiplicity `== 2`, และ `sp.simplify(k - (3 - c**2/2)) == 0` |
| **LIB-2** | `step6_formal_predictions_and_data_audit.ipynb` Cell 2 (`md` บรรทัด 7213, code บรรทัด 37) | `sp.simplify(sp.integrate(...))` เกิด `RecursionError` หลังรัน 67.89s บน SymPy 1.13.3 | SymPy 1.13.3 แตกอินทิกรัล `(k_v/k_B)**nT_s/k_v` เป็น `Piecewise` ที่มี `meijerg` แล้ววนซ้ำไม่สิ้นสุดใน `piecewise_simplify`; เมื่อใส่ `conds='none'` ผ่านใน 0.2s และให้ผลตรงต้นฉบับทุกหลัก | เขียนอินทิกรัลเป็น `sp.integrate((Om_r0_h2/24)*PT_B*k_v**(nT_s-1)/k_B**nT_s, (k_v, k_eq, k_B), conds='none')` |
| **LIB-3** | `quantum-commutators-3-7A.ipynb` Cell 3 (`md` บรรทัด 4166) และ `step6` Cell 3 (`md` บรรทัด 7324) | ใช้ `np.trapz(...)` ซึ่งติด `DeprecationWarning` บน NumPy 2.1.3 และจะพังบน NumPy รุ่นถัดไป | รันจับ warning ยืนยัน 1 warning ใน `3-7A` และ 18 warnings ใน `step6` | เปลี่ยน `np.trapz` เป็น `np.trapezoid` (หรือ `scipy.integrate.trapezoid`) |

### 2.3 ระดับ `MAJOR` (ช่องโหว่โดเมน, ความคลาดเคลื่อนเชิงตัวเลขมีนัยสำคัญ, หรือการใช้ศัพท์/สมมติฐานแฝง)

| รหัส | ไฟล์และตำแหน่ง (`.md` line / เซลล์) | รายละเอียดข้อบกพร่อง | หลักฐานพิสูจน์อิสระ | วิธีแก้ที่เสนอ |
| :--- | :--- | :--- | :--- | :--- |
| **MAJ-1** | `step5A_formal_cyclic_cosmology_dynamics.ipynb` Cell 4 (`md` บรรทัด 6805–6809) | อ่านค่า `phi_rem = abs(phi_s[idx_c])` จากจุดกริดเวลาแบบไม่ต่อเนื่องของ `DOP853` (`max_step=0.2`) โดยไม่ใช้ `events` root-finder หาจุดตัด $T(t)=T_c$ จริง ทำให้ค่าขึ้นกับเวอร์ชัน SciPy และคลาดเคลื่อนสูงเมื่อ $\phi(t)$ สั่นเร็ว | ใน `layer4_convergence_stress_test.py` เทียบกับ exact event root-finder: ที่ $T_b/T_c=1.6$ ค่าบนกริด `9.952e-2` (saved `1.000e-1`) ต่างจากค่าแม่นตรง `9.172e-2` ถึง **8.51%**; ที่ $T_b/T_c=4.0$ ต่าง **2.84%** (`1.424e-3` vs `1.384e-3`) | ใส่ `events` callback `T_loc(a) - T_c = 0` (`direction=-1`) ใน `solve_ivp` เพื่ออ่าน `phi`, `H`, และ `t` ณ จุดตัด $T_c$ อย่างแม่นตรง |
| **MAJ-2** | `step6_formal_predictions_and_data_audit.ipynb` Cell 3 (`md` บรรทัด 7321–7325) | อินทิกรัล Sachs–Wolfe ตัดขอบบนที่ $x_{\max} = \ell + 60$ ซึ่งสั้นเกินไปสำหรับ $\ell \gtrsim 10$ ทำให้ค่าสัมบูรณ์ $D_\ell$ ต่ำกว่าจริงอย่างมีนัยสำคัญ (แม้จะหักล้างกันในอัตราส่วน $D_\ell/D_\ell^{\Lambda\mathrm{CDM}}$) | ทดสอบกับสูตรแม่นตรงสำหรับสเปกตรัม scale-invariant ($D_\ell^{\mathrm{SI}} \equiv A_s/25 = 8.400\times 10^{-11}$): ที่ $\ell=2$ คลาดเคลื่อน `-0.078%`, ที่ $\ell=10$ คลาดเคลื่อน **`-1.126%`**, และที่ $\ell=30$ คลาดเคลื่อน **`-5.983%`** (`7.897e-11` vs `8.400e-11`) | ขยายขอบบนเป็น $x_{\max} \ge 10\ell + 200$ (หรือใช้อินทิกรัลแบบแปรผัน `quad` / หาง asymptotic) และเพิ่ม unit test ตรวจกับ $A_s/25$ |
| **MAJ-3** | `step6_formal_predictions_and_data_audit.ipynb` Cell 2 (`md` บรรทัด 7248–7268) | (ก) สูตร BBN $\Omega_{\mathrm{GW}}(k)h^2 = \frac{\Omega_{r,0}h^2}{24}\mathcal{P}_T(k)$ ละเลยแฟกเตอร์ลดทอนเอนโทรปี $g_*$ ของ Standard Model; (ข) นิยาม `H_B = E_B**2/(sqrt(3)*Mpl_red)` เป็น Hubble คลาสสิก ไม่ใช่ $H_{\max}$ ของสมการ bounce ขั้น 5A | (ก) แฟกเตอร์มาตรฐาน $\frac{g_*(T_k)}{g_{*,0}}\left(\frac{g_{*s,0}}{g_{*s}(T_k)}\right)^{4/3} = \frac{106.75}{3.363}\left(\frac{3.909}{106.75}\right)^{4/3} = 0.3860$ ทำให้ค่า $\Omega_{\mathrm{GW}}h^2$ สูงเกินจริง $2.57\times$ (เพดานจริง $H_B/M_{\mathrm{Pl}} \le 4.56$ ไม่ใช่ $2.835$); (ข) ใน $H^2=\frac{\rho}{3M_{\mathrm{Pl}}^2}(1-\rho/\rho_c)$ ค่าสูงสุดอยู่ที่ $\rho=\rho_c/2$ ให้ $H_{\max} = \frac{1}{2}H_B$ | เพิ่มแฟกเตอร์ $g_*$ ลงในสูตร BBN (หรือระบุชัดเจนว่าเป็น upper bound เชิงอนุรักษ์) และแยกสัญลักษณ์ $H_{\mathrm{cl}} = \sqrt{\rho_c/(3M_{\mathrm{Pl}}^2)}$ ออกจาก $H_{\max} = H_{\mathrm{cl}}/2$ |
| **MAJ-4** | `formal-rigorous-audit-3-3-to-3-9.ipynb` Cell 7 (`md` บรรทัด 5698, 5707) และ `checkpoint_step3_closure_th.md` | เรียกสัมประสิทธิ์ $\gamma(d-2)-1$ ว่า "covariant scalar wave **impedance** coeff" ซึ่งไม่ตรงนิยามฟิสิกส์คลื่น | จาก $\mathcal{L} = \frac{1}{2}M(\partial_t\phi)^2 - \frac{1}{2}K(\nabla\phi)^2$ โดย $M = \psi^d/\alpha, K = \alpha\psi^{d-2}$: ค่า $\gamma(d-2)-1 = d\ln K/d\Phi$ คือ **spatial stiffness gradient** ส่วน **wave impedance แท้** คือ $Z = \sqrt{MK} = \psi^{d-1} = e^{\gamma(d-1)\Phi}$ ซึ่งใน $3+1$D ที่ $\gamma=1$ ให้ $Z = e^{2\Phi} \ne \text{const}$ | แก้คำอธิบายเป็น "spatial-stiffness gradient coefficient $d\ln K/d\Phi$" (ควบคุมพจน์ $\nabla K \cdot \nabla\phi$ ในสมการคลื่น) และแยกจาก wave impedance $Z = \psi^{d-1}$ |
| **MAJ-5** | `step4A` Cell 2 (`md` 5796), `step4B` Cell 3–4 (`md` 6131, 6208) | (ก) `step4B` สลับมาใช้ metric signature `(+,-,-,-)` โดยไม่ประกาศเตือน (ขณะขั้น 3 และ 5 ใช้ `(-,+,+,+)`); (ข) Daisy resummation `E_daisy = e^3/(6*pi)` ละเลยพจน์กำลังสามของสเกลาร์ $\sim(3\lambda)^{3/2}/(12\pi)$ โดยไม่ระบุเงื่อนไขโดเมน $\lambda \ll e^2$; (ค) `step4A` พิมพ์ LMG gap ที่ $N=80$ เป็นค่าติดลบ `-2.8422e-14` | (ก)–(ข) พิสูจน์อิสระใน `verify_layer2_3_step4.py` ยืนยันพีชคณิต $R_\xi$ ถูกใน `(+,-,-,-)` และ Daisy ถูกเมื่อ $\lambda\ll e^2$; (ค) คำนวณ LMG ด้วย `mpmath` 50 หลักได้ค่าแม่นตรงที่ $N=80$ เท่ากับ **`+4.55054e-15 > 0`** (ค่าลบ `-2.84e-14` เป็นเพียง float64 roundoff บน $E_0\approx -80$) | ประกาศ metric signature ที่หัวไฟล์ 4A/4B; ระบุเงื่อนไข $\lambda \ll e^2$ ใน 4B B4; และหมายเหตุใน 4A Cell 2 ว่าค่าที่ $N=80$ ชนเพดานความแม่นยำ float64 |
| **MAJ-6** | `step5A` Cell 4 (`md` บรรทัด 6809) และ `step5B` Cell 4 (`md` บรรทัด 7134) | (ก) `step5A` V4b ใช้สูตร relativistic undamped $z=1$ (`tau_Q**(-1/3)`) คำนวณ `dphi_IR` ทั้งที่ ODE มีแรงเสียดทานความร้อน $\Gamma_{\mathrm{th}} = 0.4$ (ซึ่งในย่าน overdamped Model A $z=2$ ควรเป็น $\tau_Q^{-1/4}$); (ข) `step5B` W4 ใช้ `t_span=12.0` ซึ่งสั้นเกินกว่าจะถึงย่าน asymptotic สำหรับโหมดลึก IR $k=0.05$ | (ก) ตรวจสูตร `dphi_IR` ใน `5A` เทียบ `4C`: ต่างกันในเลขชี้กำลัง $\tau_Q^{-1/3}$ vs $\tau_Q^{-1/4}$; (ข) เมื่อขยาย `t_span` $2\times$ (`12 -> 24`) ใน Layer 4 ค่า $1+2|\beta_k|^2$ ที่ $k=0.05$ เลื่อน `+0.66%` (`451.89 -> 454.86`) ขณะที่ $k=0.80, 6.00$ ลู่เข้า `<0.03%` | ระบุช่วง regime (underdamped vs overdamped) ของ $\Gamma_{\mathrm{th}}$ ใน `5A` V4b และตั้ง `t_span` แบบแปรตาม $1/k$ (เช่น $t_{\mathrm{span}} \ge \max(12, 2/k)$) ใน `5B` W4 |

### 2.4 ระดับ `MINOR` (ความไม่สอดคล้องข้ามเอกสาร, ขอบเขตปลีกย่อย, สคริปต์รัน)

| รหัส | ไฟล์และตำแหน่ง | รายละเอียดข้อบกพร่อง | วิธีแก้ที่เสนอ |
| :--- | :--- | :--- | :--- |
| **MIN-1** | `run_all_notebooks_audit.py` (`md` บรรทัด 177–202) | สคริปต์ตรวจอัตโนมัติรันเพียง 18/20 ไฟล์ ตกหล่น `light-triangles-3-4.ipynb` และ `light-triangles-3-4B.ipynb` | เพิ่มทั้ง 2 ไฟล์เข้าใน `FAST_NOTEBOOKS` |
| **MIN-2** | `final_project_master_report_th.md` (`md` บรรทัด 707) และ `checkpoint_step3_closure_th.md` (`md` บรรทัด 495) | ตัวเลขจำนวนสมุดคำนวณขัดกัน: รายงานปิดโครงการระบุ "**19 ฉบับ**" แต่ในแพ็กเกจมี **20 `.ipynb`**; และ `checkpoint_step3` หัวข้อระบุ "**(12 สมุดคำนวณ)**" แต่รายการด้านล่างมี **14 ข้อ** (รวม 13 `.ipynb` + 1 `.pdf` ที่พ่วงในข้อ 1) | ปรับตัวเลขให้ตรงกันทั้งชุด (20 `.ipynb` รวมทั้งหมด; 14 `.ipynb` ในขั้น 3) |
| **MIN-3** | `checkpoint_step5_closure_th.md` (`md` บรรทัด 658) vs `step6` & `final_project_master_report_th.md` | อ้างขอบเขต BICEP/Keck BK18 ไม่เหมือนกัน: `r_{0.05} < 0.036` (BK18 เดี่ยว) ใน Checkpoint 5 เทียบกับ `r_{0.05} < 0.035` (BK18+Planck+BAO) ใน Step 6 และ Master Report | ระบุชื่อชุดข้อมูลคู่กับตัวเลขให้ตรงกันทุกไฟล์ (`< 0.036` BK18 alone; `< 0.035` BK18+Planck+BAO) |
| **MIN-4** | `formal-rigorous-audit-3-3-to-3-9.ipynb` Cell 4 (`md` บรรทัด 5525) | ระบุความกำกวมเกจ $2^{N-1}$ ใน $C_{ij}(t)$ โดยไม่ระบุเงื่อนไขว่ากราฟต้องเชื่อมโยง (connected) — หากมี $c$ องค์ประกอบเชื่อมโยง ความกำกวมคือ $2^{N-c}$ | เพิ่มเงื่อนไข "(for connected graphs; $2^{N-c}$ for $c$ components)" |
| **MIN-5** | `step6` Cell 2 (`md` บรรทัด 7254–7258) | ใช้ค่าคงที่ปัดเศษ `Om_r0_h2_val = 4.15e-5` (ค่าแม่นตรงที่ $N_{\mathrm{eff}}=3.044$ คือ $4.181\times 10^{-5}$, ต่าง 0.7%) และ `T0_GeV = 2.349e-13` (แม่นตรง $2.34865\times 10^{-13}$, ต่าง 0.015%) | ไม่มีผลต่อข้อสรุป; ปรับเป็น CODATA 2018/2022 แม่นตรงเพื่อความเรียบร้อย |
| **MIN-6** | `formal-rigorous-audit`, `step4B`, `step5A` | ลำดับการพิมพ์พจน์/คีย์ dict ของ SymPy 1.13.3 ต่างจาก SymPy 1.6 (เช่น `-(c**2-6)/2`, ลำดับคีย์ใน `eigs_ew`) | เปรียบเทียบเชิงสัญลักษณ์ด้วย `sp.simplify(a - b) == 0` แทนการเทียบโครงสร้างสตริง/dict |

---

## 3. ผลการรัน Verification Scripts อิสระ, Convergence Stress Tests, และการตรวจสอบข้อมูลจริง (ชั้นที่ 1–6)

สคริปต์พิสูจน์อิสระทั้งหมดถูกสร้างและรันจริงในโฟลเดอร์ `audit_tmp/` (ประกอบด้วย `layer1_extract_and_run.py`, `verify_layer2_3_step3.py`, `verify_3_9_2pn.py`, `verify_layer2_3_step4.py`, `verify_layer2_3_step5_6.py`, และ `layer4_convergence_stress_test.py`)

### 3.1 สรุปผลพิสูจน์อิสระ 9 จุดเสี่ยงสูงสุด (ชั้นที่ 2–3)

| หัวข้อ | ผลพิสูจน์อิสระจากศูนย์ | สถานะ |
| :--- | :--- | :---: |
| **1. ขั้น 3.3–3.4B** | พิสูจน์ Bel $21-1=20$ ($6+8+6$) และใช้เมทริกซ์ Lorentz boost เต็มรูปแบบกับ triad ที่ถูก boost จริง $e'_i = \Lambda e_i$ ยืนยัน $E, D$ หักล้างแม่นตรงและได้ rank `[5, 8, 8]`; แก้ **geodesic ODE จริง** บน $du^2+(1+u^2/b^2)dv^2$ ได้ $(K(+L)-K(-L))/(2L) / (K_x/4) = 0.999953$ ที่ $L=0.1$ และ mirror error ลดลง $4\times$ เมื่อลด $L$ ครึ่งหนึ่ง | **VERIFIED** |
| **2. ขั้น 3.5A–3.5C** | ยืนยันเครื่องหมาย BCH $[Z_1(t),Z_2] = -4it J_x Y_1 Y_2 + O(t^2)$, $\chi = +4t J_x\langle Y_1 Y_2\rangle$, พจน์เอียง $2J_x(h_1+h_2)\sin(2\theta)$, VIF รูปปิด, $|\chi|\le C$, Identity Theorem No-Go, และพบเงื่อนไขกราฟเชื่อมโยง $2^{N-c}$ (`MIN-4`) | **VERIFIED** |
| **3. ขั้น 3.6A–3.6B** | ยืนยันค่าลักษณะเฉพาะลบของ $B_{L_1}$ ($-4, -8$), อัตราส่วน MDS รูปปิด $\sqrt{(16+4\sqrt{22})/(7+\sqrt{97})} = 1.436366$, และแถบ Bloch $E_\pm(k)$ + $\sin^2\theta_k \to 1/2$ | **VERIFIED** |
| **4. ขั้น 3.7A–3.9** | อินทิเกรต null-geodesic แม่นตรง **40 หลัก (`mpmath`)** ที่ $\epsilon=10^{-4}$ ได้ Schwarzschild $c_2 = 11.78524$ (เทียบ $\frac{15\pi}{4} = 11.78097$) และ Exponential ($\gamma=1$) $c_2 = 12.57117$ (เทียบ $4\pi = 12.56637$) ยืนยันความต่าง $+\frac{\pi}{4}\epsilon^2$ แม่นตรง; จับข้อผิดพลาดการใช้ศัพท์ impedance vs stiffness (`MAJ-4`) | **VERIFIED (`MAJ-4`)** |
| **5. ขั้น 4A** | ยืนยัน $\mathcal{M}_{\mathrm{Cart}}-\mathcal{M}_{\mathrm{Polar}}\equiv 0$, Adler Zero ที่ $O(p^0), O(p^2)$, GMOR $m_\pi^2=\epsilon/v$, Coleman/Mermin–Wagner; และพิสูจน์ด้วย `mpmath` 50 หลักว่า LMG parity gap ที่ $N=80$ คือ $+4.55054\times 10^{-15} > 0$ (`MAJ-5c`) | **VERIFIED (`MAJ-5c`)** |
| **6. ขั้น 4B** | พิสูจน์ $R_\xi$ propagator inversion และ Ward $\xi$-cancellation ในทั้งสอง signature `(+,-,-,-)` และ `(-,+,+,+)` ยืนยันความถูกต้องใน `(+,-,-,-)`; ตรวจ $\Delta J_B(y^2)$ ด้วย `mpmath` ตรงทุกตำแหน่ง (`1.48%`, `36.16%`, `179.45%`); บันทึกเงื่อนไขแฝง $\lambda \ll e^2$ (`MAJ-5b`) | **VERIFIED (`MAJ-5a,b`)** |
| **7. ขั้น 4C** | ยืนยัน `erfc` Lyapunov ODE, Airy ODE, Ginzburg $R_G$; สุ่ม Monte Carlo $1{,}000{,}000$ สามเหลี่ยมบน $S^1$ ได้ $P(|W|=1) = 0.25014$ (แม่นตรง $1/4$); ตรวจ Parseval normalization ของ FFT noise ใน PDE ได้ $\langle\phi^2\rangle_{\mathrm{sim}} = 9.017\times 10^{-6}$ เทียบ exact discrete $8.995\times 10^{-6}$ | **VERIFIED** |
| **8. ขั้น 5A–5B** | คำนวณ **4D Christoffel & Riemann Tensor โดยตรง** ที่ $t=0$ ยืนยัน $R(0)=3\kappa\rho_c(1+w)$ และ $K_{\mathrm{Kret}}(0)=3\kappa^2\rho_c^2(1+w)^2$; พิสูจน์ Bogoliubov identity $k|v|^2+|v'|^2/k = |\alpha|^2+|\beta|^2 = 1+2|\beta|^2$ และ Wronskian $W=i(|\alpha|^2-|\beta|^2)=i$; ยืนยัน First Integral Bianchi I และพบ `LIB-1`, `MAJ-1`, `MAJ-6` | **VERIFIED (`LIB-1`, `MAJ-1,6`)** |
| **9. ขั้น 6** | ตรวจหน่วย CODATA 2018/2022: $\mathrm{GeV}\to\mathrm{Mpc}^{-1} = 1.563738\times 10^{38}$ (ต่าง $2.45\times 10^{-5}$), $M_{\mathrm{Pl,full}}=1.22089\times 10^{19}$, $M_{\mathrm{Pl,red}}=2.43532\times 10^{18}$; พิสูจน์สัญลักษณ์ Bogomol'nyi ครบทุกพจน์ยืนยัน $\mu_{\mathrm{BPS}} = \pi v^2$ ภายใต้ $|\Phi|=v/\sqrt{2}$; พบ `LIB-2`, `MAJ-2`, `MAJ-3` | **VERIFIED (`LIB-2`, `MAJ-2,3`)** |

### 3.2 ผลทดสอบการลู่เข้าเชิงตัวเลขที่ความละเอียด $2\times$ (ชั้นที่ 4)

| ระบบที่ทดสอบ | ค่าตั้งต้น ($1\times$) | ความละเอียด $2\times$ | ส่วนต่าง / ความเสถียร |
| :--- | :--- | :--- | :--- |
| **3.9 Wavepacket** (`dt=0.20` vs `0.10`) | `th_ratio = 2.00209`, `dE/E = 3.73e-5` | `th_ratio = 2.00206`, `dE/E = 1.10e-5` | เสถียรสูงมาก (`diff = 3e-5`, พลังงานดีขึ้น $3.4\times$) |
| **3.9 Geodesic Flamm** (`n_steps=200,n_seg=40` vs `400,80`) | `sym-avg K = -4.90154e-5` | `sym-avg K = -4.90279e-5` | `rel_diff = 2.55e-4` (เสถียร) |
| **4C 1+1D TDGL PDE** (`Nx=512,dx=1` vs `1024,0.5`, 30 runs) | `n_kink(64) = 0.02786±0.00107`, slope `-0.2500` | `n_kink(64) = 0.02773±0.00094`, slope `-0.2621` | ทุก $\tau_Q$ ต่างกันเพียง `0.09–0.59σ` (เสถียร) |
| **5A V4b Coupled Bounce** (`max_step=0.2` vs `0.1` vs Event) | `T_b/T_c=1.6`: `9.952e-2` (grid `idx_c`) | `9.914e-2` (grid) vs **`9.172e-2` (EXACT event)** | **พบอคติกริด 8.51%** (`MAJ-1`) — ต้องใช้ `events` |
| **5B W3b Mukhanov–Sasaki** (`s_init=40/k` vs `80/k`) | `n_s-1 = -0.03492`, `n_T = +2.26950` | `n_s-1 = -0.03492`, `n_T = +2.26950` | คงที่ถึงทศนิยมตำแหน่งที่ 5 (เสถียรสมบูรณ์) |
| **5B W4 Bounce Transfer** (`t_span=12` vs `24`) | `k=(0.05,0.80,6.00)`: `(451.89, 1.5006, 1.0000)` | `(454.86, 1.5003, 1.0000)` | UV/mid เสถียร `<0.03%`; IR `k=0.05` เลื่อน `+0.66%` (`MAJ-6b`) |
| **6 Sachs–Wolfe** (`200+1200, l+60` vs `400+2400, l+120`) | $\ell=2$: `enh=5.5947`, `sup=0.3655` | $\ell=2$: `enh=5.5924`, `sup=0.3658` | อัตราส่วนเสถียร `<0.1%`, แต่ค่าสัมบูรณ์ $D_{30}$ ขาด `-5.98%` (`MAJ-2`) |

### 3.3 การตรวจสอบข้อมูลสังเกตการณ์จริงในขั้นที่ 6 (Real-Data Verification)

- **Planck 2018 VI:** $n_s = 0.9649 \pm 0.0042$, $dn_s/d\ln k = -0.0045 \pm 0.0067$ — **ตรงตามต้นฉบับ** ([Planck 2018 VI](https://orca.cardiff.ac.uk/id/eprint/131263/1/aa33910-18%20%281%29.pdf)).
- **ACT DR6 + Planck + DESI (P-ACT-LB 2025):** $n_s = 0.9743 \pm 0.0034$ — **ตรงตามต้นฉบับ** ([ACT DR6 LCDM Parameters 2025](https://act.princeton.edu/sites/g/files/toruqf1171/files/documents/act_dr6_lcdm.pdf)).
- **BICEP/Keck BK18:** $r_{0.05} < 0.036$ (95% CL, BK18 baseline, [arXiv:2203.16556](https://arxiv.org/abs/2203.16556)) และ $r_{0.05} < 0.035$ (95% CL, BK18+Planck+BAO, [MNRAS 515](https://academic.oup.com/mnras/article/515/1/229/6618566)) — **ตัวเลขจริงทั้งคู่ แต่ควรระบุชุดข้อมูลให้สอดคล้องกันข้ามเอกสาร** (`MIN-3`).
- **Planck 2018 IX:** $f_{\mathrm{NL}}^{\mathrm{local}} = -0.9 \pm 5.1$ — **ตรงตามต้นฉบับ** ([arXiv:1905.05697](https://arxiv.org/abs/1905.05697)).
- **NANOGrav 15-Year PTA (Stable Cosmic Strings):** $\log_{10}(G\mu) < -9.67$ ถึง $-10.10$ ($G\mu \lesssim 10^{-10}$, [arXiv:2306.17718](https://arxiv.org/html/2306.17718v2), [arXiv:2306.16219](https://arxiv.org/html/2306.16219v1)) — **ตรงตามต้นฉบับ**.

### 3.4 การตรวจสอบความแน่นหนาของรายการ `ON HOLD` ทั้ง 11 ข้อ (ชั้นที่ 6)

| รหัส | ความแน่นหนาของบทพิสูจน์อุปสรรค | ช่องโหว่ (Loophole) / ข้อสมมติแฝง | ความเป็นไปได้ในการหาทางอ้อมในอนาคต |
| :--- | :--- | :--- | :--- |
| **OH-1** (3.5C) | **แน่นหนา** บน $\dim\mathcal{H}<\infty$ และเวลาต่อเนื่อง $t\in\mathbb{R}$ | สมมติเวลาต่อเนื่องและมิติจำกัดพร้อมกัน | **สูง:** ใช้ Quantum Cellular Automata (เวลาไม่ต่อเนื่อง) หรือ AQFT local net |
| **OH-2** (3.6A) | **แน่นหนา** บนแลตทิซลูกบาศก์ 4 เพื่อนบ้าน ($L_1$) | ยึดติดกับโครงสร้างแลตทิซแบบมีทิศทางหลัก | **สูง:** ใช้ Poisson random graph / causal set sprinkling (3.6AB A3 ลด `neg_rat` แล้ว $3\times$) |
| **OH-3** (3.6B) | **แน่นหนา** สำหรับการเชื่อมโดยตรงระหว่าง 2 ภาคส่วนบนโซ่ | สมมติว่า universality ต้องมาจาก direct hopping ข้ามภาคส่วน | **ปานกลาง:** เชื่อมทั้งสองภาคส่วนผ่านเมตริก/เฟรมพื้นหลังร่วมแทน direct mixing |
| **OH-4** (3.7B–3.8) | **แน่นหนา** สำหรับตัวกลางสเกลาร์ที่เชื่อมตรงกับ $H_{\mathrm{loc}}$ | ละเลยสมมาตร diffeomorphism และ spin-2 tensor coupling | **ปานกลาง:** ใน EFT ของ massless spin-2 ทฤษฎีบท Weinberg Soft Graviton บังคับ WEP |
| **OH-5** (3.9) | **แน่นหนามาก** (Nordström No-Go + 2PN $\frac{\pi}{4}\epsilon^2$) | ไม่มีช่องโหว่ในกรอบสเกลาร์ล้วน | **ต่ำในกรอบสเกลาร์:** ต้องยกระดับตัวกลางเป็นเทนเซอร์ spin-2 และสมการสุญญากาศ $R_{\mu\nu}=0$ |
| **OH-6** (4B) | **แน่นหนา** ใน perturbation theory 4D ที่ $T>0$ (Linde 1980) | จำกัดเฉพาะวิธีเชิงอนุกรมรบกวน | **สูง (เชิงคำนวณ):** ใช้ 3D effective theory + lattice Monte Carlo |
| **OH-7** (5A) | **แน่นหนา** ภายใต้เงื่อนไข $r>1$ เรขาคณิต หรือ $\langle H\rangle > 0$ | BGV สมมติกาลอวกาศคลาสสิกต่อเนื่องและ $\langle H\rangle > 0$ ตลอดเส้นจีโอเดสิก | **ปานกลาง:** สำรวจเฟส pre-geometric ที่ไร้เส้นจีโอเดสิกคลาสสิก, การกลับลูกศรเวลาแบบ Aguirre–Gratton, หรือการถ่ายเอนโทรปีในปริภูมิฮิลเบิร์ตอนันต์ |
| **OH-8** (5A→5B) | **แก้ได้แบบมีเงื่อนไขเฉพาะใน Bianchi I** (ในกรวยเส้นสัมผัส) | **ข้อสมมติแฝงสำคัญ:** Bianchi I ไร้ความโค้งพื้นที่ (Bianchi IX) และไร้ความไม่สม่ำเสมอเชิงพื้นที่ (inhomogeneous BKL) | **ต้องต่อยอด:** จำลอง 3+1D inhomogeneous numerical relativity เพื่อปิด `OH-8` อย่างสมบูรณ์ |
| **OH-9** (5A) | **ชัดเจน** (effective ansatz ยังไม่มีฐานจุลภาค) | ยังไม่เชื่อมกับขั้น 3 | **ระยะยาว:** เชื่อม LQC polymer / emergent gravity เข้ากับพีชคณิตขั้น 3 |
| **OH-10** (5B) | **แน่นหนา** (Kobayashi Horndeski No-Go + UV instability) | จำกัดเฉพาะทฤษฎี Horndeski เดี่ยว | **ปานกลาง:** ใช้ Beyond-Horndeski / DHOST หรือ cuscuton + สร้างศักย์แปลง $\delta s \to \zeta$ ที่ไร้ ghost |
| **OH-11** (5B) | **แน่นหนา** สำหรับ canonical single-field $V=-V_0 e^{-c\chi}$ | สมมติ $c_s = 1$ คงที่ | **ปานกลาง:** ทดสอบ non-canonical $c_s(\tau)$ แปรผัน (ต้องระวัง strong coupling) หรือคงกรอบ 2 สนามไว้ |

---

## 4. คำแนะนำลำดับความสำคัญสูงสุด (Prioritized Remediation Roadmap)

1. **ลำดับที่ 1 — ซ่อมความเข้ากันได้บน SymPy 1.13+ และ NumPy 2.x (`LIB-1`, `LIB-2`, `LIB-3`, `MIN-1`):** แก้ 3 บรรทัดใน `step5B` Cell 2, `step6` Cell 2, และเปลี่ยน `np.trapz` $\to$ `np.trapezoid` ใน `3-7A` กับ `step6` พร้อมเพิ่ม `light-triangles-3-4` และ `3-4B` เข้าใน `run_all_notebooks_audit.py` เพื่อให้ทั้ง **20/20 สมุดคำนวณ** รันผ่าน `100%` แบบไร้ warning บนสภาพแวดล้อมสมัยใหม่
2. **ลำดับที่ 2 — แก้ความแม่นยำเชิงตัวเลขใน `step5A` V4b และ `step6` Q3 (`MAJ-1`, `MAJ-2`, `MAJ-6b`):**
   - ใช้ `events` root-finder ใน `step5A` Cell 4 เพื่อกำจัดอคติกริด **8.51%**
   - ขยายขอบบนอินทิกรัล Sachs–Wolfe ใน `step6` Cell 3 เป็น $x_{\max} \ge 10\ell+200$ เพื่อกำจัดอคติ **-5.98%** ที่ $\ell=30$ และเพิ่มการตรวจเทียบ $D_\ell^{\mathrm{SI}} = A_s/25$
   - ปรับ `t_span` ใน `step5B` W4 ให้ขยายตาม $1/k$ สำหรับโหมด IR ลึก
3. **ลำดับที่ 3 — ปรับความแม่นยำทางฟิสิกส์และคำศัพท์ใน `step6` Q2, `3.9`, `4A–4B`, และ `5A` (`MAJ-3`, `MAJ-4`, `MAJ-5`, `MAJ-6a`):**
   - ใส่แฟกเตอร์ $g_*$ ($\approx 0.386$) ลงใน BBN $\Omega_{\mathrm{GW}}h^2$ ของ `step6` และแยก $H_{\mathrm{cl}}$ ออกจาก $H_{\max} = H_{\mathrm{cl}}/2$
   - แก้คำว่า "impedance coeff" เป็น "spatial-stiffness gradient coeff" ใน `3.9` และ `checkpoint_step3`
   - ประกาศ metric signature `(+,-,-,-)` และเงื่อนไข $\lambda \ll e^2$ ใน `step4B` พร้อมหมายเหตุ float64 precision floor ของ LMG $N=80$ ใน `step4A`
4. **ลำดับที่ 4 — ปรับความสอดคล้องของเอกสารรายงานสรุป (`MIN-2`, `MIN-3`, `MIN-4`):** แก้ตัวเลขจำนวนสมุดคำนวณ (`19` $\to$ `20`, `12` $\to$ `14`), แยกคำอธิบายขอบเขต BK18 (`0.036` vs `0.035`), และระบุเงื่อนไขกราฟเชื่อมโยงในความกำกวมเกจ $2^{N-c}$
5. **ลำดับที่ 5 — โจทย์วิจัยถัดไปหลังปิด Audit:** ขยายการพิสูจน์ `OH-8` จาก Bianchi I สู่ 3+1D inhomogeneous contraction และสร้างกลไกแปลง $\delta s \to \zeta$ ที่ไร้ ghost ในกรอบ Beyond-Horndeski/DHOST (`OH-10`)
