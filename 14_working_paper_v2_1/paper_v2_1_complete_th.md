# จักรวาลวิทยาแบบวัฏจักรที่ยึดค่าสังเกตเป็นหลัก: จากรากฐานควอนตัมสู่การเด้งกลับที่ช้ากว่าแสงจากหลักการพื้นฐานแบบคู่แฝด, BKL spike แบบ unpolarized และการเผชิญหน้ากับค่าสังเกต

**ฉบับภาษาไทยสมบูรณ์ (Working Paper v2.1, Complete Unified Edition)** ครอบคลุม Steps 1–6, Phase 2, Phase 3, Phase 3B (M6–M11), Phase 4 (M12) และ Phase 4B (M13, M14) ฉบับนี้แทนที่ v2.0

> ตัวเลขทุกตัวในเอกสารนี้สร้างอัตโนมัติจาก `v2_1_master_metrics.json` (ค่าในทะเบียน 4337 ค่า, การตรวจความสอดคล้องข้ามเฟส 206 รายการ และ provenance gate 32 ด่าน) ไม่มีตัวเลขที่พิมพ์ด้วยมือ ฉบับภาษาอังกฤษฉบับเต็มคือ `paper_v2_1_en.pdf` เลขรูปในวงเล็บหมายถึงรูปในฉบับภาษาอังกฤษ

## สิ่งที่เพิ่มใน v2.1

- **M13 (Phase 4B):** การตรวจแบบไม่เชิงเส้นเต็มรูปของ FP-2 (ตัวกลางหนัก) และจุด FP-2b ทำให้คู่ FP-1/FP-2 ของ M12 กลายเป็น **คำตอบจากหลักการพื้นฐานแบบคู่แฝด** (หัวข้อ 8)
- **การกระทบยอด M12 กับ M13:** ค่าพื้นหลังตรงกัน 11/11 รายการ เหลือรอยต่อสามจุดที่รายงานตรง ๆ (หัวข้อ 9)
- **M14 (Phase 4B, OH-8):** ปัญหา BKL แบบ unpolarized ใน 1+1D ที่มีสนาม ekpyrotic ส่งผลย้อนกลับ และความอยู่รอดของสภาพเข้าสู่การเด้งของทั้ง FP-1 และ FP-2 (หัวข้อ 10)
- ตารางเปรียบเทียบ **6 ทาง** แทน 5 ทาง (หัวข้อ 12) และการแก้ข้อบกพร่องการนำเสนอ 5 ข้อของ v2.0 (ภาคผนวก B)

## สารบัญเชิงโครงสร้าง: ต้นไม้ของโครงการ

โครงการนี้จัดเป็นต้นไม้ห้าชั้น

| ชั้น | ขั้นตอน | คำถามหลัก |
|---|---|---|
| **ดิน** | Steps 1–2 | ออนโทโลยี (ค่าสังเกตเชิงสัมพันธ์ ไม่มีนาฬิกาภายนอก วัฏจักรไม่ซ้ำเดิม) และตารางเกณฑ์อ้างอิง |
| **ราก** | Step 3, OH-1 ถึง OH-5 | กรวยแสงจาก commutator, ระยะทางและความโค้งเกิดขึ้นเอง, redshift และการเลี้ยวเบนแสงจากนาฬิกาควอนตัม |
| **ลำต้น** | Steps 4–5, OH-6, OH-8, OH-9, OH-11 | การแตกสมมาตร (Kibble–Zurek), พื้นหลังแบบวัฏจักรและการรบกวน |
| **กิ่ง** | Step 6, Phase 2–3 (OH-1 ถึง OH-11) | คอขวดเปิด 11 ข้อ และการโจมตีแต่ละข้อ |
| **ผล** | Phase 3B (M6–M11), Phase 4 (M12), Phase 4B (M13, M14) | แบบจำลองการเด้งกลับ คู่แฝด FP-1/FP-2, BKL แบบ unpolarized และการเผชิญหน้ากับข้อมูลปี 2026 |

**เกณฑ์ตัดสิน:** $z=(\text{ค่าทำนาย}-\text{ค่าสังเกต})/\sigma$ โดย $|z|\le2$ = PASS, $2<|z|\le5$ = TENSION, $|z|>5$ = FALSIFIED แถวที่ค่าทำนายถูก fit จากข้อมูลเดียวกันจะระบุว่าเป็น fit ไม่นับเป็นการทำนาย ความแอนไอโซโทรปีที่เข้าสู่การเด้งถูกจำกัดด้วยเงื่อนไข CMB $|\beta|<4.49\times10^{-9}$ ที่ใช้ตั้งแต่ M6

**ป้ายระดับหลักฐาน 5 ระดับ:** **[PROVEN THEOREM]** ทฤษฎีบทพิสูจน์แล้ว (SymPy residual เป็นศูนย์), **[VERIFIED CONSTRUCTION]** การสร้างที่ตรวจสอบแล้ว (50 หลัก, สองอินทิเกรเตอร์, กริดสองเท่าหรือสี่ความละเอียด), **[EXACT-JET NUMERICAL EVIDENCE]** หลักฐานเชิงตัวเลขแบบ exact jet (ช่วงสแกนจำกัด ไม่ใช่บทพิสูจน์), **[CONDITIONAL ASSUMPTION]** สมมติฐานเงื่อนไข, **[OPEN LIMIT]** ขีดจำกัดที่ยังเปิดอยู่

## 1. ดิน: ออนโทโลยีและเกณฑ์อ้างอิง (Steps 1–2)

**[CONDITIONAL ASSUMPTION]** กรอบความคิดคือจักรวาลที่ไม่มีเหตุแรกและไม่มีผู้สังเกตภายนอก วัฏจักรแต่ละรอบไม่ใช่สำเนาของรอบก่อน และทุกข้อความต้องตรวจได้ด้วยค่าสังเกต ตารางเกณฑ์อ้างอิงปี 2026 ประกอบด้วย Planck 2018, ACT DR6 (P-ACT-LB), BICEP/Keck BK18, MICROSCOPE, Cassini, GW170817, BBN และ pulsar timing รวมถึงความไวที่คาดของ Simons Observatory, LiteBIRD และ SPHEREx หน่วยที่ใช้: ลายเซ็นเมตริก (-,+,+,+), $t_B=1$, $M_{\rm Pl,red}=1$ โดย $M_{\rm Pl,red}=2.4353\times10^{18}$ GeV เหมือนกันทุก mission

## 2. ราก: จากควอนตัมสู่เรขาคณิต (Step 3, OH-1, OH-2, OH-3, OH-4/5)

notebook ของ Steps 3–6 และ Phase 2 ถูกรันซ้ำ: ผ่าน 16 จาก 16 ล้มเหลว 0

- **[PROVEN THEOREM]** **พีชคณิตความโค้ง (Step 3.3):** มิติของปริภูมิเทนเซอร์ความโค้งใน 4 มิติคือ 20 และ Bianchi identity ทั้ง 256 องค์ประกอบเป็นศูนย์แบบเอกลักษณ์
- **[PROVEN THEOREM]** **Steps 3.5A/B:** กรวยแสงเชิงปฏิบัติการจาก commutator บนกราฟ 6 คิวบิต และการกู้คืนค่าคัปปลิงจาก response ได้ถึงความกำกวมแบบเกจ $2^{N-c}$
- **[PROVEN THEOREM]** **OH-1 (กรวยแสงที่คมชัด):** ในปริภูมิ Hilbert มิติจำกัดที่เวลาต่อเนื่อง commutator เป็นฟังก์ชันวิเคราะห์ทั้งระนาบ จึงหายไปนอกกรวยบนช่วงเวลาไม่ได้ **[VERIFIED CONSTRUCTION]** การแก้ใน Phase 2: quantum cellular automaton แบบ brick-wall ที่เวลาไม่ต่อเนื่องมีกรวยแสงแม่นตรง ($j\le2n-1$) ครบทั้ง 4 ขั้น ส่วนโซ่ Heisenberg เวลาต่อเนื่องมีหาง $1.33\times10^{-6}$ ตามที่ทฤษฎีบททำนาย ความสัมพันธ์การกระจาย $\omega^2=k^2+m^2-a^2k^2m^2/3$ เป็น Lorentz covariant ถึงอันดับ $O(a^2)$ **OH-1 ปิดแล้วใน 1+1 มิติ**
- **[PROVEN THEOREM]** **OH-2 (เมตริกจากกราฟ):** เมตริก $L_1$ ฝังแบบ isometric ในปริภูมิ Euclid ไม่ได้ ($\lambda_{\min}=-4$) **[VERIFIED CONSTRUCTION]** การแก้: random geometric graph แบบถ่วงน้ำหนัก $N=600$ อธิบายความแปรปรวนใน 2 มิติได้ 97.00% และกู้อัตราส่วน 2.0076 ของโดเมน $1{:}2$; causal set ให้มิติ Myrheim–Meyer 1.9862, 3.0125, 4.0274
- **[VERIFIED CONSTRUCTION]** **Steps 3.7–3.9:** gap ของ LMG ที่ $N=80$ คือ $4.551\times10^{-15}>0$ และการเลี้ยวเบนแสงกำหนด $\gamma=1$ ได้หนึ่งเดียว สัมประสิทธิ์ 2PN ของ Schwarzschild คือ $15\pi/4$ ต่างจากเมตริกแบบ exponential ($4\pi$)
- **[VERIFIED CONSTRUCTION]** **OH-3 (ความเป็นสากลของ Lorentz):** การไหลของ renormalization group คงค่าเบี่ยงเบนระดับพลังค์ไว้ 76% (อิเล็กตรอน–โฟตอน) และ 21% (ควาร์ก) จึงต้องการ $|\Delta c(M_{\rm Pl})|\le1.3\times10^{-20}$ **[OPEN LIMIT]** ความไม่แปรเปลี่ยนแบบ Lorentz จึงเป็นข้อสมมติขาเข้า ไม่ได้เกิดเองจากการไหล
- **[PROVEN THEOREM]** **OH-4/5 (WEP และ $\gamma=1$):** เมื่อมีสปิน-2 ไร้มวลคัปปลิงแบบสากลกับ Lorentz invariance (Weinberg–Witten, Deser) ทฤษฎีคือ GR ที่พลังงานต่ำ **[VERIFIED CONSTRUCTION]** graviton มีมวลแบบ Fierz–Pauli ให้ $z=-21740$ และ Nordström ให้ $z=-87000$ (FALSIFIED) ส่วน GR ให้ $z=-0.91$ และ $0.53$ ความต่าง 2PN ระหว่างสปิน-2 กับเมตริก exponential คือ 0.7 μas ที่ขอบดวงอาทิตย์ **[OPEN LIMIT]** การเกิดขึ้นของ graviton เองจากระดับควอนตัมยังเปิด

## 3. ลำต้น: การแตกสมมาตรและพื้นหลังวัฏจักร (Steps 4–6, OH-6, OH-8, OH-9, OH-11)

- **[VERIFIED CONSTRUCTION]** **Step 4 (Kibble–Zurek):** เลขชี้กำลังความหนาแน่นของ defect $-0.2339$ เทียบกับทฤษฎี $-0.25$
- **[VERIFIED CONSTRUCTION]** **OH-6 (lattice SU(2)-Higgs 3 มิติ):** ที่ $x=0.30$ ($m_H=125$ GeV) $\chi_{\max}$ อิ่มตัว (176, 165, 163; เลขชี้กำลัง finite-size $-0.16$ เทียบกับ 3 ของ first-order) จึงเป็น **crossover** สอดคล้อง Kajantie et al. และ D'Onofrio–Rummukainen **[OPEN LIMIT]** ยังไม่ได้ทำ continuum limit และ $T_c$
- **[VERIFIED CONSTRUCTION]** **Step 5:** วัฏจักรไม่เอกฐาน 5 รอบ (residual Friedmann สูงสุด $2.13\times10^{-13}$) เอนโทรปีแบบ Tolman $T_5/T_1=1.626$ (ทฤษฎี $1.6261$); ใน ekpyrotic basin shear ถูกบดเหลือ $\Omega_\sigma=9.65\times10^{-34}$, $n_s-1=-0.03492$, $n_T=2.2695$
- **[VERIFIED CONSTRUCTION]** **Step 6:** $\delta_b=0.01536\pm0.00184$ (Planck), $r(0.05)=8.58\times10^{-59}$ ที่ $E_B=10^{15}$ GeV; ตัดทิ้งสามทางเลือก: การยืด $k_B$ ถึงสเกล CMB ($D_2$ เป็น 5.59 เท่า), non-Gaussianity จากศักย์ ($f_{\rm NL}=-24$), และ cosmic string ระดับ GUT ($G\mu=2.11\times10^{-6}$)
- **[VERIFIED CONSTRUCTION]** **OH-8 และการแก้ P2-D1:** กำแพงศักย์ Bianchi IX ที่ถูกต้องคือ $V_M(\beta/\sqrt6)$ หลังแก้ ekpyrotic $c=4$ ให้ความชัน $-1.7486$ และ $-1.2491$ ตรงกับค่า attractor $-1.75$ และ $-1.25$; เกณฑ์ที่ลงทะเบียนล่วงหน้า 2 ข้อล้มเหลวและรายงานตรง ๆ PDE Gowdy แบบ polarized ใน 1+1 มิติของ Phase 3: shear เริ่มต้น $\le0.263$ ถูกกด, $\ge0.96$ ติดกับดัก Kasner กรณี unpolarized ใน 1+1D ตรวจใน M14 (หัวข้อ 10) **[OPEN LIMIT]** BKL แบบ unpolarized 3+1 มิติยังเปิด
- **[PROVEN THEOREM]** **OH-11:** สนามเดี่ยว $P(X)$ ให้สเปกตรัมไม่แปรตามสเกลที่เข้ากับ CMB ไม่ได้ (ต้องการ $c_s\le2.3\times10^{-5}$ แต่ Planck บังคับ $c_s\ge0.052$) ต้องใช้สนามที่สองแบบ entropic
- **[VERIFIED CONSTRUCTION]** **OH-9:** การเด้งแบบ polymer มี $\rho_c=0.4094\,\rho_{\rm Pl}$ คือเหตุการณ์ระดับพลังค์

## 4. กิ่ง: ตารางคอขวดเปิด OH-1 ถึง OH-11

**[VERIFIED CONSTRUCTION]** สถานะของคอขวดทั้งหมด (10 แถว โดยรวม OH-4 กับ OH-5) โดย OH-8 ปรับตามผลของ M14:

| OH | Bottleneck | Phase | Status | Evidence | Key numbers |
|---|---|---|---|---|---|
| OH-1 | Lorentz-invariant causal cone from a QCA | Phase 2 | CLOSED (1+1D) | PT, VC | $\omega^2=k^2+m^2-a^2k^2m^2/3$; commutators 0 ($<10^{-15}$) outside j <= 2n-1 (4 steps); Heisenberg tail 1.33e-06 |
| OH-2 | metric from relations (RGG, causal set) | Phase 2 | CLOSED (weighted RGG, MM dimension) | VC | N=600 weighted 2D variance 97.00%; aspect 2.0076 (true 2); D_est 1.9862/3.0125/4.0274 |
| OH-3 | Lorentz universality via RG | Phase 3 | FALSIFIED as a mechanism (open limit) | VC, OL | RG keeps 76% (e-gamma) / 21% (quark); needs $\lvert\Delta c(M_{\rm Pl})\rvert$ <= 1.3e-20; QCA $\Delta c$ >= 3.9e-04 |
| OH-4/5 | WEP, spin-2, gamma = 1, 2PN | Phase 3 | CLOSED given spin-2 + LI; emergent graviton open | PT, CA, OL | massive FP z = -21740; Cassini z = -0.91; 2PN 15 pi/4 vs 4 pi (0.7 uas) |
| OH-6 | Linde barrier / EW transition | Phase 3 | CROSSOVER at m_H = 125 GeV; continuum and T_c open | VC, OL | x=0.30 chi_max 176, 165, 163 (FSS -0.16); x=0.0675 FS 6053 |
| OH-7 | Tolman / BGV in cycles | Phase 3, M6, M9-M13 | Regime A FALSIFIED; Regime B BGV-incomplete | VC, CA | Regime A fails at m = 7/28; dN_min = 0.391; lambda_past = 1.24e+49 s; FP-2 (M13): identical Regime A rows (m = 7/28) |
| OH-8 | BKL / anisotropy (Bianchi IX, 1+1D Gowdy) | Phase 2 (P2-D1), Phase 3, M14 | 1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL (SP obstruction above Omega_sigma ~ 0.961; 3+1D unpolarized open) | VC, EJ, CA, OL | GS threshold shift -0.0116 to -0.0199; SP apices 19/19 ultralocal; Omega_crit,bounce 0.9611 (U1) / 0.9788 (U2) / 0.9813 (pol.); entry bound Omega_sigma < 3.33e-05 (FP-1) / 1.84e-05 (FP-2); BIX 200/200 smoothed |
| OH-9 | microscopic origin of the LQC bounce | Phase 3, M6, M7 | EFT-level; Planck bounce FALSIFIED by N_eff | PT, VC | rho_c = 0.4094 rho_Pl; curvature radius 0.156 l_Pl; Delta N_eff = 12.2 |
| OH-10 | stable bounce and perturbations | Phase 2-4 (M8-M13) | FP-1 VERIFIED (first principles); FP-2/FP-2b VERIFIED (heavy-mediator completion, conditional) | PT, VC, EJ, CA | FP-1 c_s^2 in [0.2183, 0.9996], 19/19; FP-2 c_s^2 in [0.0461, 0.9799], 22/22, 66/73; E_B,max 6.273e+15 / 7.536e+15 GeV |
| OH-11 | single-field P(X) scale invariance | Phase 3 | FALSIFIED / NO-GO (entropic field needed) | PT | c_s(l=2) <= 2.3e-05 << 0.052; matter bounce z = -3064 |

## 5. ผล (I): การเด้งกลับแบบ Planck และ DHOST (M6–M9)

- **[VERIFIED CONSTRUCTION]** **M6 (polymer Bianchi IX):** shear โตต่อวัฏจักร ($\Delta\ln R=1.96$) และพลาดเกณฑ์ $|\beta|<4.5\times10^{-9}$ ด้วยค่ามัธยฐาน 0.207
- **[VERIFIED CONSTRUCTION]** **M7 (คลื่นความโน้มถ่วงแบบเด้งเรียบ):** ที่สเกล LQC $\Delta N_{\rm eff}=12.2$ คือ 55.4 เท่าของเพดาน BBN ($z=72.1$ และ $95.2$: **FALSIFIED**) back-reaction ลู่ออกสำหรับ $\epsilon\ge2$ ขณะที่ LQC อยู่ที่ $\epsilon=86.2$ ข้อสรุป: การเด้งระดับพลังค์ถูกตัดทิ้ง ต้องเป็นการเด้งต่ำกว่าพลังค์
- **[PROVEN THEOREM]** **M8 (DHOST Ia):** $c_T^2=1$ เสมอ แต่ **γ-crossing หลีกไม่ได้**: เพราะ $\tilde\Theta=H(1+2f_1)-q_1\to H$ และ $H$ เปลี่ยนเครื่องหมาย จึงมีเวลา $t_\gamma$ ที่ $\tilde\Theta(t_\gamma)=0$ และ $F_S$ จะปกติได้ก็ต่อเมื่อ $\mathcal N(t_\gamma)=0$ พร้อมกัน ($t_\gamma=-0.5742$) **[VERIFIED CONSTRUCTION]** vertex อันดับสามแก้ได้ด้วยการปรับ $P_{XXX}$ (residual $1.81\times10^{-49}$)
- **[VERIFIED CONSTRUCTION]** **M9:** vertex อันดับสี่มี residual ไม่ต่ำกว่า $1.77\times10^{-7}$ ในทุกฐานและทุกรูปทรง จึงไม่มีหน้าต่าง EFT ที่สอดคล้องที่ $t_\gamma$; สสารแบบ minimal มีขั้วที่ $t_\gamma$

## 6. ผล (II): Cuscuton 0-DOF, B1+K และ erratum ของ M11 (M10–M11)

- **[PROVEN THEOREM]** **M10:** cuscuton แบบ canonical เร็วกว่าแสงโดยทฤษฎีบท ($c_s^2(\infty)-1=4\dot H/(\mu^2-2\dot H)>0$ ที่ $H=0$; $\max c_s^2=3.103$)
- **[PROVEN THEOREM]** **ทฤษฎีบททั่วไป:** $c_s^2(k\to\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$ ดังนั้นต้องมี $P_{XX}>0$ (เครื่องหมาย Adams) จึงช้ากว่าแสงได้; เส้นทาง B1 เคร่งครัดมีขอบล่าง $1+2\sqrt2/3=1.9428$
- **[EXACT-JET NUMERICAL EVIDENCE]** B2 ที่ $f_X\ne0$: สแกน 2568 จุดที่ 120 หลัก ไม่พบจุดที่ทั้งเสถียรและช้ากว่าแสง
- **[VERIFIED CONSTRUCTION]** **B1+K:** ไร้ ghost, เสถียร, $c_s^2<1$ ทุกจุด, vertex วิเคราะห์ได้, หน้าต่าง $E_{B,\max}^{(3)}=1.24\times10^{16}$ GeV **[CONDITIONAL ASSUMPTION]** แต่ฟังก์ชันถูก reconstruct จากพื้นหลังที่ต้องการ
- **[VERIFIED CONSTRUCTION]** **Erratum ของ M11:** สูตร $F_S$ ขาดพจน์ $H\,\mathrm{d}\mathcal K/\mathrm{d}t$ หลังแก้ หน้าต่างพารามิเตอร์ผ่าน 36/108 (ตีพิมพ์เดิม 34/108) **คำตัดสินของจุด fiducial ไม่เปลี่ยน** ($\max c_s^2=0.99991$)

## 7. ผล (III): FP-1 จากหลักการพื้นฐาน (M12, DBI-EFT)

**[VERIFIED CONSTRUCTION]** **FP-1** คือ action รูปปิดที่มีค่าคงที่ 7 ตัว (นาฬิกา cuscuton, สนาม ekpyrotic แบบ DBI, portal แบบการแลกเปลี่ยนสเกลาร์หนัก) และอินทิเกรตไปข้างหน้าเท่านั้น ไม่มีการ reconstruct (ตรวจซอร์สแล้วพบการใช้ฟังก์ชันต้องห้าม 0 ครั้ง)

- ผ่านเกณฑ์ข้อกำหนด 19/19; $c_s^2\in[0.2183,0.99961]$ บน $16001\times241$ จุด; $\min G_S=3.1549$, $\min F_S=3.1516$ (รูป 4a)
- vertex อันดับ 3 และ 4 วิเคราะห์ได้ (principal part $\le9.4\times10^{-53}$ บน contour 96 โหนด; ค่า $3.0\times10^{-38}$ ของ 48 โหนดคือ aliasing ไม่ใช่ขั้ว)
- basin 60/60; กล่อง ±25% ผ่าน 105/243
- **strong coupling:** $E_{B,\max}^{(3)}=6.286\times10^{15}$ GeV และ $E_{B,\max}^{(4)}=6.273\times10^{15}$ GeV ซึ่ง **ต่ำกว่าค่าของ M11 เป็นตัวประกอบ 1.973 (0.507 ของค่า M11)**
- **หน้าต่างสองแบบ:** strong coupling $E_{B,\max}=6.273\times10^{15}$ GeV และลำดับสเกลของตัวกลางหนัก ($M_H\ge14.0H_B$) ปิดที่ $E_B=3.100\times10^{15}$ GeV (ลำดับชั้น 3 เท่าถึง $3.562\times10^{14}$ GeV; รูป 5b)
- one-loop $\le1.3\times10^{-11}$ ที่ $10^{15}$ GeV (เป็นธรรมชาติเชิงเทคนิค)
- plug-in ไปข้างหน้า 20 วัฏจักร Friedmann constraint $\le1.5\times10^{-15}$
- Hessian เปล่า $V_{\Phi\Phi}(t_B)=-172.1$ แต่ Hessian ที่ถูก screen บนผิว constraint คือ $30.56>0$ (รูป 8a)

**[CONDITIONAL ASSUMPTION]** **ราคาที่ต้องจ่าย:** การเด้งเย็น ($T_b/\Lambda_{\min}=34.6>1$) ต้อง reheating ภายหลัง; Regime A ถูกทำลายหลัง 28 วัฏจักร (FALSIFIED); Regime B ต้องขยายสุทธิ $\Delta N\ge0.391$ จึงไม่สมบูรณ์ในอดีตตาม BGV ($\lambda_{\rm past}=1.24\times10^{49}$ s) นี่คือภาวะกลืนไม่เข้าคายไม่ออกของ OH-7 ในรูปสุดท้าย

## 8. ผล (IV): FP-2/FP-2b และการตรวจแบบไม่เชิงเส้นเต็มรูป (M13, การเติมเต็มด้วยตัวกลางหนัก)

**[VERIFIED CONSTRUCTION]** **FP-2** ได้จากการ integrate-out สเกลาร์หนักที่คัปปลิงกับ $X$ และกับ portal: $P=-X/2+c_2X^2+s_g\sqrt{2c_2\hat\kappa}\,XU$ ใน M12 ตรวจเพียงอันดับกำลังสอง (basin 56/60 บนกริดเดียว) M13 ขยาย engine ของ vertex ให้รองรับ $P(\phi_c,\Phi,X_\Phi)$ ทั่วไปใน gauge แบบ $\Phi$-comoving และเขียนในรูปตัวกลางหนัก
$$P=-\frac X2+\frac12\tilde J^2,\qquad\tilde J=\sqrt{2c_2}\,X+s_g\sqrt{\hat\kappa}\,U$$
ซึ่งเป็นภาพระดับ tree ของการแลกเปลี่ยนสเกลาร์หนักมวล $M_H$ **[PROVEN THEOREM]** เอกลักษณ์ Faa di Bruno 15 รายการของ jet engine และโครงสร้าง 0-DOF ของ kernel มี residual เป็นศูนย์ใน SymPy

- **[VERIFIED CONSTRUCTION]** **เสถียรภาพ:** บน $16001\times241$ จุด $\min G_S=2.1915$, $\min F_S=0.1177$ และ $0.0461\le c_s^2\le0.9799$ ไม่มีจุด ghost, จุดไม่เสถียร หรือจุดเร็วกว่าแสง ค่าต่ำสุดของ $1-c_s^2$ ที่ 50 หลักคือ 0.0201
- **[VERIFIED CONSTRUCTION]** **basin:** ผ่าน 60/60 บนทั้งสามกริด (แทนค่า 56/60 ของ M12); กล่อง ±25% ห้ามิติผ่าน 57/243
- **[CONDITIONAL ASSUMPTION]** **การปรับละเอียด:** หน้าต่างผ่านหนึ่งมิติกว้างเพียง 12.4% สำหรับ $\mu_0$ และ 16.9% สำหรับ $h_0$ เทียบกับ 31.2% ของ $V_0$ ซึ่งเป็นทิศที่แคบที่สุดของ FP-1 (รูป 6d)
- **[VERIFIED CONSTRUCTION]** **vertex และความวิเคราะห์ได้:** finite difference แบบ covariant 50 หลักของ $S^{(2)}$, $S^{(3)}$, $S^{(4)}$ ตรงกับ engine ถึง $\le1.1\times10^{-16}$; principal part บน contour 96 โหนดที่ $t_B$ และที่ $\dot H=0$ ทั้งสองจุด $\le3.9\times10^{-60}$ (ไม่มีขั้ว); Ward identity ถึง $5.9\times10^{-15}$; สสารแบบ minimal ปกติ
- **[VERIFIED CONSTRUCTION]** **strong coupling (นิยามเดียวกันของ M13):** $E_{B,\max}=1.417\times10^{15}$ GeV สำหรับ FP-1 และ $1.764\times10^{15}$ GeV สำหรับ FP-2 (อัตราส่วน 1.2454) **[CONDITIONAL ASSUMPTION]** แต่ที่จุดเด้งเอง cut-off ถูกกด: $\Lambda^{(3)}(t_B)$ ของ FP-2 เป็น 0.411 ของ FP-1 และถ้าตั้งเกณฑ์ที่ $t_B$ อย่างเดียว อัตราส่วนหน้าต่างจะเป็น 0.224
- **[CONDITIONAL ASSUMPTION]** **ตัวกลางหนัก:** $R_{4/2}$ สูงสุด 0.0693; ต้องมี $M_H\ge M_{H,\min}=3.0512\,H_B$; ลำดับ $H_B<M_H\le\Lambda_{\rm sc}$ ใช้ได้ถึง $E_B=2.135\times10^{16}$ GeV (FP-1: $7.089\times10^{14}$ GeV) แต่ $\epsilon_X=2c_2|X|$ สูงถึง **8.69** FP-2 จึง **ไม่ใช่** ทฤษฎียังผลที่ $X$ เล็ก และใช้ได้เฉพาะในรูปการเติมเต็มด้วยตัวกลางหนัก **[VERIFIED CONSTRUCTION]** เหนือ $M_H$ ฟังก์ชันจลน์ $K_{\rm UV}=-2P_X\ge1.0362$ และ $c_{\rm UV}^2=1$: ไม่มี ghost และไม่เร็วกว่าแสง (รูป 6a–c)
- **[VERIFIED CONSTRUCTION]** **Hessian, one-loop, ค่าสังเกต และ plug-in:** Hessian ที่ถูก screen $m_{\rm eff}^2=0.3333>0$; one-loop $\le1.3\times10^{-10}$ ที่ $10^{15}$ GeV; $r=5.6\times10^{-73}$; $f_{\rm NL}^{\rm equil}=-2.30$ ($z=0.50$); plug-in ผ่าน 20 วัฏจักรติดกันและ stress test 7/7

**[VERIFIED CONSTRUCTION]** **คำตัดสิน:** **FP-2 FULL NONLINEAR VERIFIED** ผ่านเกณฑ์ข้อกำหนด 22/22 และ scorecard 66/73 (CONDITIONAL 5, TENSION 0; แถว FALSIFIED 2 แถวคือ Regime A ที่สืบทอดมาเหมือน FP-1) **[CONDITIONAL ASSUMPTION]** คำตัดสินมีเงื่อนไข: การเติมเต็มด้วยตัวกลางหนัก, การเด้งเย็น (reheating ภายหลัง), วัฏจักรชั้นนอกที่โอนมาจาก M12 และ Regime B

**[VERIFIED CONSTRUCTION]** **FP-2b:** จุดที่ได้จากการค้นหาในตระกูล FP-2 ($c_2=11.219$, $\hat\kappa=4.511$) ไร้ ghost และช้ากว่าแสง basin 20/20, $E_{B,\max}=1.982\times10^{15}$ GeV และลำดับสเกลใช้ได้ถึง $5.484\times10^{16}$ GeV ดีกว่าทั้ง FP-1 และ FP-2 ในเกณฑ์เหล่านี้ แต่ $\epsilon_X=5.53$ ยังเกินหนึ่ง **[CONDITIONAL ASSUMPTION]** FP-2 ยังเป็นจุด fiducial ที่รายงานในทุกตาราง

**ตารางเปรียบเทียบคู่แฝด FP-1 กับ FP-2:**

| Quantity | FP-1 (M12) | FP-1 (M13) | FP-2 (M13) | FP-2b (M13) | Note |
|---|---|---|---|---|---|
| min G_S (8001x121) | 3.155 | 3.155 | 2.192 | 2.071 |  |
| min F_S (8001x121) | 3.152 | 3.152 | 0.1177 | 0.05539 |  |
| c_s^2 range (8001x121) | [n/a, 0.9996] | [0.2183, 0.99961284] | [0.04612, 0.97988425] | [0.02343, 0.96724387] |  |
| c_Phi^2(t_B) | n/a | n/a | 0.04439 | 0.07291 |  |
| screened m_eff^2(t_B) (bare V_PhiPhi) | 30.56 | 30.56 (-172.1) | 0.3333 (-9.269) | 1.022 (-4.751) |  |
| thinnest 1D pass window (refined; relative width of the parameter) | V0 1/15 coarse | V0: 0.3116 | mu0: 0.1238 | n/a | fine-tuning measure, not a pass/fail criterion |
| basin (pass / tried) | pass (M12) | n/a | 60/60 | 20/20 |  |
| E_B,max (M13 definition) [GeV] | n/a | 1.417e+15 | 1.764e+15 | 1.982e+15 |  |
| E_B,max (M12 normalisation) [GeV] | 6.273e+15 | 6.273e+15 | 7.536e+15 | 8.456e+15 | M13 values $\times$ (M12/M13 on FP-1) |
| Lambda_min/H_B at 1e15 (cubic, quartic; M13 def.) | 25.07, 28.56 | 11.9, 17.76 | 13.24, 19.61 | 14.03, 20.94 | M12 column in the M12 definition |
| $M_{H,\min}$/H_B | 14 | 14.14 | 3.051 | 2.124 |  |
| E_B where H_B < M_H <= Lambda_sc closes [GeV] (M13 def.) | 3.1e+15 | 7.089e+14 | 2.135e+16 | 5.484e+16 | M12 column in the M12 definition |
| $R_{4/2}$ sup (heavy mediator) | n/a | 0.166 | 0.06928 | 0.1035 |  |
| one-loop max at 1e15 | 1.32e-11 | 6.804e-12 | 1.278e-10 | 1.047e-10 |  |
| f_NL^equil (kappa = 0.003, t_e -> infinity) | -1.467 | 3.19 | -2.3 | -0.07386 | M11/M12 engines vs M13 i-epsilon engine |
| tensor I3 | 0.2873 | 0.2873 | 0.008882 | 0.007596 |  |
| plug-in cycles / stress | 20/7 | 20/7 | 20/7 | n/a |  |
| M12 / M13 scorecard | 62/69 PASS | n/a | 66/73 PASS | n/a |  |

## 9. การกระทบยอด M12 กับ M13

**[VERIFIED CONSTRUCTION]** M13 คำนวณ FP-1 ใหม่ด้วย engine อิสระ (เพราะโค้ดของ M12 ไม่อยู่ใน workspace) ปริมาณพื้นหลังและ action อันดับสองทั้ง 11 รายการที่เปรียบเทียบ **ตรงกัน 11/11** ภายใน tolerance ความต่างใด ๆ จึงอยู่ใน engine in-in อันดับสาม ไม่ได้อยู่ที่พื้นหลัง เหลือรอยต่อสามจุด

1. **[VERIFIED CONSTRUCTION]** **การ normalise $\Lambda_{\rm sc}$:** นิยาม cut-off ของ M13 ต่างจาก M12 เป็นตัวประกอบคงที่ บน FP-1 อัตราส่วนค่า M12 ต่อ M13 คือ 4.4378 สำหรับ $E_{B,\max}^{(3)}$ และ 2.3004 สำหรับ $E_{B,\max}^{(4)}$ และตัวประกอบอันดับสามเท่ากับกำลังสองของอัตราส่วน cut-off (4.4355) ถึง $5.2\times10^{-4}$ การเปรียบเทียบ FP-1 กับ FP-2 ในเอกสารนี้ใช้นิยามเดียว
2. **[OPEN LIMIT]** **$f_{\rm NL}^{\rm equil}$ ของ FP-1:** M12 รายงาน $-1.4667$ ส่วน engine $i\epsilon$ ของ M13 ให้ $+3.1901$ ต่างกัน 4.657 หรือ **0.099σ** ของ Planck สาเหตุติดตามไม่ได้เพราะไม่มี engine ของ M12 จากสมมติฐาน 4 ข้อ สมมติฐานหลักคือ **H4 (การ regularise สถานะเริ่มต้น)**: การเปิดสวิตช์แบบ tanh ไม่ลู่เข้าเมื่อเลื่อนเวลาเริ่มต้น ขณะที่ $i\epsilon$ แบบชัดแจ้งลู่เข้า **[VERIFIED CONSTRUCTION]** คำตัดสินเชิงค่าสังเกตไม่ขึ้นกับรอยต่อนี้: เทียบกับ Planck $f_{\rm NL}^{\rm equil}=-26\pm47$ ค่า FP-1 ทั้งสองให้ $|z|=0.522$ (M12) และ 0.621 (M13) และ FP-2 ให้ 0.504 **ทั้งหมด PASS** การแยกค่า FP-1 ทั้งสองที่ $2\sigma$ ต้องการ $\sigma\le2.33$
3. **[CONDITIONAL ASSUMPTION]** **วัฏจักรชั้นนอก:** ปริมาณ 21 รายการของการฝังในวัฏจักร ($\Delta N_{\rm cyc}$, $T_{\rm rh}$, $\lambda_{\rm past}$, Regime A/B, $n_s$, แอมพลิจูดคลื่นความโน้มถ่วงและ $N_{\rm eff}$ ของ FP-2) โอนมาจาก M12 ไม่ได้คำนวณใหม่

| Seam | M12 | M13 | Status |
|---|---|---|---|
| FP-1 background and quadratic action | 11 quantities | independent recomputation | AGREE: 11/11 within tolerance |
| Lambda_sc normalisation, cubic (E3) | E_B,max^(3) of FP-1 = 6.2735e+15 GeV | factor 4.4378; squared Lambda^(3) ratio 4.4355 (rel. 5.2e-04) | one definition used in every comparison |
| Lambda_sc normalisation, quartic (E4) |  | factor 2.3004 | transfers to the M12 scale use E3, E4 |
| E_B,max of FP-2 on the M12 scale |  | 7.5361e+15 GeV (FP-2b 8.4562e+15) | window not narrower than FP-1 |
| f_NL^equil of FP-1 (kappa = 0.003) | -1.4667 (z = 0.522, PASS) | +3.1901 (z = 0.621, PASS) | [OPEN LIMIT] engine difference 4.657 = 0.099 sigma; leading hypothesis H4 (initial-state regularisation) |
| f_NL^equil of FP-2 |  | -2.2996 (z = 0.504, PASS) | Planck verdict PASS |
| Outer cyclic embedding of FP-2 | 21 transferred quantities | direct bounce segment: 20 cycles, 7 stress tests | [CONDITIONAL ASSUMPTION] |
| M14 port of FP-1 and FP-2 |  | x_B of FP-1 to 6.9e-17; c_Phi^2(t_B) of FP-2 to 9.2e-10 | passed |

## 10. ผล (V): BKL spike แบบ unpolarized ใน 1+1D และความอยู่รอดของสภาพเข้าสู่การเด้ง (OH-8, M14)

**[PROVEN THEOREM]** เมตริกสมมาตร $T^2$ แบบ unpolarized ($Q\ne0$) กับสเกลาร์ ekpyrotic $V=-V_0e^{-c\Phi}$ ที่ส่งผลย้อนกลับ (จลน์แบบ canonical หรือแบบ DBI ของ FP-1) ใน slicing ที่ความโค้งเฉลี่ยคงที่ เอกลักษณ์เชิงสัญลักษณ์ทั้ง 22 รายการมี residual เป็นศูนย์ใน SymPy **[VERIFIED CONSTRUCTION]** อินทิเกรตด้วย finite difference อันดับสี่, Kreiss–Oliger และ RK4 บนหน้าต่างการหดตัว $\Delta\tau=20$ ข้อมูลเริ่มต้นทุกชุดแก้ constraint ทั้งสอง การจัดชั้น: GS (เรียบ: $\max\Omega_\sigma<10^{-4}$ ตอนเข้าสู่การเด้ง), SP (มี spike ทะลุ), KT (ติดกับดัก Kasner) และ PARTIAL

- **[VERIFIED CONSTRUCTION]** **Benchmark 1A** (ขีดจำกัดเอกพันธ์) ตรงกับ ODE ถึง $1.43\times10^{-13}$ **1C** (spike สุญญากาศแบบ unpolarized) เกิดและคงอยู่: ที่ $N=2048$ จุด spike มี $v(\theta^*)=1.4914>1$ (รูป 7a) **[CONDITIONAL ASSUMPTION]** **1B ไม่สร้างขอบ polarized ของ Phase 3 ซ้ำได้** (ขอบขึ้นกับหน้าต่างเวลา) และรายงานว่าล้มเหลว
- **[VERIFIED CONSTRUCTION]** **แผนภาพเฟส:** ขอบ GS ที่ $c=4$ คือ 0.9418 (polarized) เทียบกับ 0.9219 และ 0.9282 (U1) และ 0.9373 (U2); ที่ $c=5$ ขอบ polarized อยู่เหนือช่วงที่สแกน ($\ge0.98$) เทียบกับ 0.9612 สำหรับ U1 **basin แบบ unpolarized จึงเล็กลง** ขอบ GS เลื่อน $-0.0116$ ถึง $-0.0199$ ใน $\Omega_{\sigma,0}$ (รูป 7b)
- **[VERIFIED CONSTRUCTION]** **การรัน SP:** 24 การรันมี apex ที่ยังเป็นแบบ Kasner (19 แบบ unpolarized) apex เหล่านี้คือ pixel นอก basin ของ attractor เอกพันธ์ ไม่ได้ถูกสร้างโดย spike; การจัดชั้นแบบ ultralocal ตรงกับ PDE 212/218 การรัน
- **[VERIFIED CONSTRUCTION]** **DBI:** อัตราส่วน shear สูงสุดต่อการรันแบบ canonical อยู่ใน $[1.0000,1.0721]$: **NO SIGNIFICANT DIFFERENCE**
- **[CONDITIONAL ASSUMPTION]** **การลู่เข้า:** กรณี A (เรียบ) ลู่เข้าที่อันดับ 3.96 ส่วนกรณี B (มี spike ทะลุ) ไม่ลู่เข้า (อันดับ $-0.58$ ถึง 0.37) การลู่เข้าอันดับสี่จึงแสดงได้เฉพาะในระบอบเรียบ
- **[VERIFIED CONSTRUCTION]** **การข้ามการเด้งแบบ separate universe:** ทุก pixel ของโปรไฟล์ GS, โปรไฟล์ใกล้วิกฤต (มีและไม่มี DBI) และ U2 ข้ามการเด้งของทั้ง FP-1 และ FP-2 ได้ **[CONDITIONAL ASSUMPTION]** **เงื่อนไข CMB:** ด้วย proxy $\beta:=\Sigma(t_B+20)$ ต้องมี $\Omega_{\sigma,\rm entry}<3.33\times10^{-5}$ (FP-1) และ $1.84\times10^{-5}$ (FP-2) โปรไฟล์ใกล้วิกฤตแม้จะ “เรียบ” ตามเกณฑ์ $10^{-4}$ กลับมี $\beta=9.92\times10^{-9}$ เกินขอบเขต: **การเข้าสู่การเด้งแบบเรียบไม่เท่ากับปลอดภัยต่อ CMB** (รูป 7c)
- **[VERIFIED CONSTRUCTION]** **แอมพลิจูดวิกฤต:** $\Omega_\sigma^{\rm crit,bounce}=0.9813$ (polarized, $c=5$), 0.9611 (U1) และ 0.9788 (U2) เท่ากันสำหรับ FP-1 และ FP-2; การตรวจไขว้แบบ 3+1D ด้วย Bianchi IX แบบ ultralocal ที่ $c=5$ ทำให้เรียบ 200/200

| Family | Amplitude | $\Omega_\sigma^{\rm crit,bounce}$ (FP-1 = FP-2) | Bisection bracket | Status | Onset of local bounce failure |
|---|---|---|---|---|---|
| polarized ($c=5$) | $\Omega_{\sigma,0}$ | 0.9813 | [0.9808, 0.9817] | bisected | none up to 0.98 (lower bound) |
| U1 ($c=5$, $f_Q=1$) | $\Omega_{\sigma,0}$ | 0.9611 | [0.9606, 0.9615] | bisected | 0.9632 (bracket [0.96310, 0.96325]) |
| U2 ($c=5$, $v=1.5$) | $\Omega_\sigma(\theta^*)$ | 0.9788 | [0.9785, 0.9791] | bisected | none up to 0.95 (lower bound) |
| U2 ($c=5$, $v=1.5$, DBI) | $\Omega_\sigma(\theta^*)$ | 0.9788 | [0.9785, 0.9791] | bisected | not scanned |

**[VERIFIED CONSTRUCTION]** **คำตัดสินของ M14:** **UNPOLARIZED SPIKE OBSTRUCTION / REDUCED BASIN** ผ่านเกณฑ์ scorecard 10/19 ทุกเกณฑ์ที่ล้มเหลวรายงานไว้ สถานะ OH-8 เปลี่ยนจาก “1+1D polarized closed” (v2.0) เป็น **1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL** (SP obstruction above $\Omega_\sigma\simeq0.961$; 3+1D unpolarized open) **[OPEN LIMIT]** ผลนี้เป็นผลใน 1+1D แบบสมมาตร $T^2$ ไม่ใช่บทพิสูจน์ของ BKL ใน 3+1D: twist สามมิติและ spike ที่ชนกันยังไม่ครอบคลุม และการส่งผ่านความแอนไอโซโทรปีไปถึง last scattering ยังไม่ได้คำนวณ

## 11. วัฏจักร, plug-in, การ screen ของ Hessian และราคาของ BGV (OH-7; M9–M12)

**[VERIFIED CONSTRUCTION]** ระบบไม่เชิงเส้นเต็มรูป $(a,\Phi,\phi_c)$ ของ FP-1 ถูกอินทิเกรตผ่าน 20 วัฏจักรติดกันที่ $E_B=10^{15}$ GeV พร้อม stress test 7 กรณี ทุกวัฏจักรเด้ง นาฬิกาไม่หยุดและไม่พับ แต่ละวัฏจักรมี $\Delta N_{\rm cyc}=63.18$ e-fold และคาบ 208.3 Gyr **[CONDITIONAL ASSUMPTION]** **การเด้งเย็นที่มี reheating ภายหลัง** ($T_{\rm rh}/\Lambda_{\min}=0.420$) ส่วนการเบี่ยงเบนจาก GR ปัจจุบันถูกจำกัดที่ $10^{-103.7}$ ค่า PPN และ WEP จึงทำนาย $0$ (ค่า GR) **[VERIFIED CONSTRUCTION]** Regime A ($\Delta N_{\rm cyc}=0$) ถูกทำลายหลัง $m=28$ วัฏจักร (FALSIFIED); Regime B มีสเปกตรัมคงตัว $\Omega_{\rm GW}^\infty h^2=6.78\times10^{-17}$ เมื่อ $\Delta N_{\rm cyc}\ge0.391$ **[CONDITIONAL ASSUMPTION]** แต่ไม่สมบูรณ์ในอดีตตาม BGV ($\lambda_{\rm past}=1.24\times10^{49}$ s)

## 12. การเผชิญหน้ากับข้อมูลปี 2026: ตารางเปรียบเทียบ 6 ทาง

| Item | LQC (M6/M7) | DHOST Ia (M8/M9) | Cuscuton (M10) | B1+K (M11) | FP-1 (M12) | FP-2 (M13) |
|---|---|---|---|---|---|---|
| bounce mechanism | polymer (holonomy) Friedmann | DHOST Ia braiding (gamma-crossing) | zero-DOF cuscuton | cuscuton + non-canonical Phi + coupling | cuscuton + DBI Phi + portal (closed form) | cuscuton + heavy-mediator Phi + portal (closed form) |
| action | effective minisuperspace | reconstructed functions | reconstructed background | reconstructed: V_ek(Phi), mu2(phi_c), V_c(phi_c), Phibar(phi_c) from a chosen a(t) + profiles c_Phi^2(t), Kap(t) | closed form: mu0 sech^4, DBI(L4), -3mu0h0/5 sech^5 - V0 sech(c Phi) - kap/2 sech^6 (Phi - lam phi_c)^2 | closed form: heavy-mediator image of FP-1 (P_phiX cross term, 8 constants) |
| zero-reconstruction | n/a | NO | NO | NO (inverse problem) | YES (forward ODE from ekpyrotic initial data) | YES (M13 audit CLEAN) |
| c_s^2 range | n/a (tensor audit) | 1 (c_s = c_T = 1) | [0.200, 3.103] superluminal | [0.0971, 1 - 2.60e-44] | [0.2183, 0.999613] | [0.0461, 0.979884] (FP-2b [0.0234, 0.9672]) |
| E_B,max [GeV] | <= 1.09e+18 (P_T <= 1e-2) | 1.44e+15 | 9.90e+15 | 1.238e+16 | 6.273e+15 | 7.536e+15 (FP-2b 8.456e+15) |
| S3/S4 at the bounce | n/a | quartic pole (floor 1.8e-07) | analytic | analytic (4.5e-46) | analytic (9.4e-53, 96 nodes) | analytic (3.9e-60, 96 nodes) |
| UV status | polymer quantisation | no completion specified | no completion specified | P_XX >= 0 (no completion specified) | DBI (c_Phi <= 1) | heavy mediator required (eps_X = 8.69 >= 1) |
| minimal matter | n/a | simple pole at t_gamma | regular | REGULAR | REGULAR | REGULAR |
| f_NL^equil (t_e -> infinity) | n/a | 29.918 | -2.189 | -1.9755 | -1.4667 | -2.2996 (FP-2b -0.0739) |
| basin / robustness | n/a | n/a | n/a | 36/108 (corrected; published 34) | basin 60/60; robustness 105/243 | basin 60/60 (FP-2b 20/20); 5D box 57/243 |
| OH-8 (1+1D unpolarized spikes) | not mapped | not mapped | not mapped | not mapped | every GS pixel bounces; entry Omega_sigma < 3.33e-05 | every GS pixel bounces; entry Omega_sigma < 1.84e-05 |
| N_eff z (Planck) | +72.1 FALSIFIED | +0.32 | +0.32 | +0.32 | +0.32 | +0.32 |
| verdict | FALSIFIED (BBN, back-reaction) | FALSIFIED (quartic pole) | FALSIFIED (superluminal) | escape (reconstructed) | VERIFIED (first principles) | VERIFIED (heavy-mediator completion; 22/22, conditional) |

**[VERIFIED CONSTRUCTION]** รวม 60 แถว ($z$ ของ v2.0 48 แถว, FP-2 11 แถว และ $f_{\rm NL}^{\rm equil}$ ของ FP-1 จาก M13): PASS 56, TENSION 1, FALSIFIED 3 (รูป 9a) แถว PPN/WEP ของทุกแบบจำลองต่ำกว่าพลังค์ทำนาย $0$ (ค่า GR) ได้ $z=-0.91$, $0.53$, $0.55$; LQC $N_{\rm eff}$ ($z=72$/$95$) คือ FALSIFIED; FP-1 มี $\max|z|=1.42$ และ FP-2 มี $\max|z|=1.42$ scorecard ของ FP-1: PASS 62, CONDITIONAL 5, FALSIFIED 2 (Regime A) จาก 69; scorecard ของ FP-2: PASS 66, CONDITIONAL 5, FALSIFIED 2 จาก 73

**การทดสอบชี้ขาดในอนาคต:** $r$ ที่เหลือของ FP-1 คือ $1.8\times10^{-71}$ และของ FP-2 เล็กกว่านั้นอีก ($5.6\times10^{-73}$) การตรวจพบ $B$-mode ที่ $r\gtrsim10^{-3}$ จะล้มทั้งตระกูลวัฏจักร; $f_{\rm NL}^{\rm local}=-1.25$ คือ $-2.5$ เท่าของ σ ของ SPHEREx (โมดูล entropic ใช้ร่วมกันใน FP-1 และ FP-2); ความต่าง 2PN 0.7 μas; และความแอนไอโซโทรปีตอนเข้าสู่การเด้ง: การหดตัวแบบ unpolarized ที่เข้าสู่การเด้งด้วย $\Omega_{\sigma,\rm entry}\gtrsim1.8\times10^{-5}$ ละเมิดขอบเขต CMB สำหรับ FP-2

## 13. ขอบเขตข้อกล่าวอ้างและข้อจำกัด

- **[PROVEN THEOREM]** ทฤษฎีบท: QCA และทฤษฎีบทเอกลักษณ์ (OH-1), $L_1$ ฝังไม่ได้ (OH-2), no-go ของ $P(X)$ (OH-11), γ-crossing ของ DHOST, superluminality ของ cuscuton และทฤษฎีบททั่วไป, $c_T=1$, เอกลักษณ์ Faa di Bruno และ kernel 0-DOF ของ M13, เอกลักษณ์ 22 รายการของระบบ $T^2$ ใน M14
- **[VERIFIED CONSTRUCTION]** การสร้างที่ตรวจแล้ว: QCA, RGG, OH-3, lattice OH-6, Bianchi IX/Gowdy, LQC, DHOST อันดับสี่, B1+K, FP-1, FP-2 (การตรวจไม่เชิงเส้นเต็มรูปของ M13) และ FP-2b, benchmark 1A/1C, ขอบ GS แบบ unpolarized และแผนที่การเข้าสู่การเด้งของ M14
- **[EXACT-JET NUMERICAL EVIDENCE]** หลักฐาน exact jet: B2 ที่ $f_X\ne0$
- **[CONDITIONAL ASSUMPTION]** สมมติฐานเงื่อนไข: ฟังก์ชันที่ reconstruct ของ B1+K, โปรไฟล์ sech ที่เลือกด้วยมือ, การตีความ portal แบบตัวกลางหนักและการเติมเต็มด้วยตัวกลางหนักของ FP-2 ($\epsilon_X\ge1$), การเด้งเย็น, Regime B, วัฏจักรชั้นนอกที่โอนมา, proxy $\beta$ และการข้ามแบบ separate universe ของ M14
- **[OPEN LIMIT]** ขีดจำกัดเปิด: OH-3, OH-4/5, OH-6 และ OH-8 ใน 3+1D; รอยต่อ $f_{\rm NL}^{\rm equil}$ ของ FP-1 ระหว่าง M12 กับ M13; ที่มา UV ของ portal และโปรไฟล์; สถานะของ $c_\pi=\infty$

**ข้อจำกัด 7 ข้อของ FP-1:**

1. **[CONDITIONAL ASSUMPTION]** ทิศทางพารามิเตอร์แคบ: $V_0$ 1/15, $\lambda$ 3/15, $L_4$ 3/15
2. **[VERIFIED CONSTRUCTION]** นาฬิกาหยุดนอกหน้าต่างเป็น fold ทั้งหมด (86/86)
3. **[CONDITIONAL ASSUMPTION]** ลำดับสเกล $M_H$ ปิดที่ $E_B=3.100\times10^{15}$ GeV
4. **[CONDITIONAL ASSUMPTION]** โหมด constraint มี $c_\pi=\infty$ (สมมติว่าไม่ส่งข้อมูล)
5. **[VERIFIED CONSTRUCTION]** Hessian เปล่าเป็น tachyonic มีเพียงแบบ screen ที่เป็นบวกในช่วงจำกัด
6. **[VERIFIED CONSTRUCTION]** การอินทิเกรตอิสระสี่สมการ drift ถึง $6.8\times10^{-8}$ (ผลหลักใช้รูป constraint-exact)
7. **[CONDITIONAL ASSUMPTION]** Regime B ไม่สมบูรณ์ในอดีตตาม BGV

**ข้อจำกัด 6 ข้อของ FP-2 (M13):**

1. **[CONDITIONAL ASSUMPTION]** **ต้องใช้การเติมเต็มด้วยตัวกลางหนัก:** $\epsilon_X=8.69$ (FP-2b: 5.53) ไม่มีการอ่านแบบ $X$ เล็กหรือแบบ DBI ต้องมี $M_H\ge3.05\,H_B$
2. **[CONDITIONAL ASSUMPTION]** **cut-off ที่จุดเด้ง:** $\Lambda^{(3)}(t_B)$ ถูกกดเหลือ 0.411 ของ FP-1
3. **[CONDITIONAL ASSUMPTION]** **การปรับละเอียด:** หน้าต่าง $\mu_0$ 12.4% และ $h_0$ 16.9% แคบกว่า $V_0$ ของ FP-1 (31.2%)
4. **[OPEN LIMIT]** **รอยต่อ $f_{\rm NL}$:** $-1.47$ (M12) เทียบกับ $3.19$ (M13) สาเหตุยังไม่ทราบ คำตัดสิน Planck ไม่เปลี่ยน ($|z|\le0.621$)
5. **[CONDITIONAL ASSUMPTION]** **รอยต่อการ normalise $\Lambda_{\rm sc}$:** ตัวประกอบ 4.438 และ 2.300 บน FP-1
6. **[CONDITIONAL ASSUMPTION]** **วัฏจักรชั้นนอกที่โอนมา:** 21 ปริมาณนำมาจาก M12

**[OPEN LIMIT]** เพิ่มเติม: โปรไฟล์ sech ของ FP-1 และ FP-2 ไม่ได้มาจากทฤษฎี UV; OH-3 (Lorentz เป็นข้อสมมติ), OH-4/5 (กำเนิด graviton), OH-6 (continuum และ $T_c$), OH-8 (BKL 3+1 มิติ) ยังเปิด

## 14. แผนงานหลัง Phase 4B

Phase 4B ทำข้อ (3) ของแผนงาน v2.0 (FP-2 เกินอันดับกำลังสอง, M13) และส่วน 1+1D แบบ unpolarized ของข้อ (5) (OH-8, M14) แล้ว งานที่เหลือ:

1. วิวัฒนาการ 3+1D แบบ unpolarized ที่มี twist สามมิติและ spike ที่ชนกัน และการส่งผ่านความแอนไอโซโทรปีจากการเด้งถึง last scattering แทน proxy $\beta$
2. UV completion ของ portal ที่ $M_H\gg\sqrt{\hat\kappa}H_B$ โดยไม่ต้องปรับละเอียดสำหรับ FP-1 และที่มาของตัวกลางหนักของ FP-2
3. อนุพันธ์ของโปรไฟล์ sech จากโครงสร้างลึกกว่า (เช่น brane หรือ modulus)
4. รอยต่อ $f_{\rm NL}^{\rm equil}$ ของ FP-1: สร้างการคำนวณ in-in ของ M12 ใหม่อย่างอิสระ หรือทดสอบการ regularise สถานะเริ่มต้น (H4)
5. สถานะของ $c_\pi=\infty$ เหนือ EFT
6. continuum limit และ $T_c$ ของ OH-6
7. เผชิญข้อมูล Simons Observatory, LiteBIRD และ SPHEREx เมื่อเผยแพร่

## 15. บทสรุป

รากควอนตัมยืนได้ในจุดที่ทดสอบได้ (กรวยแสงแม่นตรงของ QCA, เมตริกจากกราฟ, สปิน-2 กำหนด $\gamma=1$) แต่ความเป็นสากลของ Lorentz ยังเป็นข้อสมมติ และการเปลี่ยนเฟส electroweak เป็น crossover การเด้งระดับพลังค์ถูกตัดทิ้งด้วย BBN และ back-reaction, DHOST ล้มที่อันดับสี่, cuscuton 0-DOF เร็วกว่าแสงโดยทฤษฎีบทที่บอกวิธีแก้ ($P_{XX}>0$) action จากหลักการพื้นฐานสองตัวทำให้วิธีแก้นั้นเป็นจริง: FP-1 (สนาม ekpyrotic แบบ DBI) ผ่าน 19/19 เกณฑ์และ $\max|z|=1.42$ ส่วน FP-2 (การเติมเต็มด้วยตัวกลางหนัก) ผ่านการตรวจไม่เชิงเส้นเต็มรูป (22/22) ด้วยหน้าต่างที่ไม่แคบลงภายใต้นิยามเดียวกัน แต่เฉพาะในรูปตัวกลางหนัก ($\epsilon_X=8.69$) โดยมี cut-off ที่จุดเด้งถูกกดและหน้าต่างพารามิเตอร์แคบกว่า ใน 1+1D spike แบบ unpolarized ทำให้ basin ที่เรียบของการหดตัวแบบ ekpyrotic เล็กลงสูงสุด 0.020 ในเศษส่วน shear เริ่มต้น และการเข้าสู่การเด้งแบบเรียบไม่ได้ปลอดภัยต่อ CMB โดยอัตโนมัติ: shear ตอนเข้าสู่การเด้งต้องต่ำกว่า $1.84\times10^{-5}$ สำหรับ FP-2 จักรวาลที่เหลือรอดคือวัฏจักร Regime B ต่ำกว่าพลังค์ เด้งเย็น reheating ภายหลัง และไม่สมบูรณ์ในอดีตตาม BGV ใช้ได้ที่ $E_B\lesssim3.10\times10^{15}$ GeV ในการตีความแบบตัวกลางหนักของ FP-1 และถึง $2.14\times10^{16}$ GeV สำหรับ FP-2 ภายใต้นิยามของ M13

## ภาคผนวก A (Appendix A): สัญกรณ์และเอกลักษณ์เชิงสัญลักษณ์

ลายเซ็น (-,+,+,+); $X<0$ สำหรับเกรเดียนต์แบบเวลา; $\rho+p=2XP_X$ และ $c_\Phi^2=P_X/(P_X+2XP_{XX})$ (SymPy) การตรวจ covariant-to-ADM ที่ 40 หลัก: FP-1 $1.4\times10^{-40}$, action ทั่วไป $P(\phi_c,\Phi,X_\Phi)$ ของ M13 $3.1\times10^{-52}$

## ภาคผนวก B (Appendix B): บัญชีการแก้ไขและการกระทบยอด

ทุกการแก้ไขหลังการเผยแพร่ครั้งแรกอยู่ในตารางนี้ v2.1 ใช้ค่าที่แก้แล้วทั้งหมด ไม่มีการแก้ไขใดเปลี่ยนคำตัดสิน ยกเว้นเกณฑ์ BKL สองข้อของ P2-D1 ที่ลงทะเบียนล่วงหน้าซึ่งตอนนี้ล้มเหลวและรายงานไว้

| Item | Before | After (used in v2.1) | Effect | Origin |
|---|---|---|---|---|
| P2-D1 (Phase 2 OH-8 notebook) | W_curv = 3 k0 e^(-2 alpha) V_M(beta): walls sqrt6 too steep; flips 4; Om_curv 7.47e-10 | V_M(beta/sqrt6) (G_00 of the metric, residual 0); flips 2; slopes -1.7486/-1.2491 | 2 pre-registered BKL-2 criteria fail and are reported; Phase 3 values 2.27e-07/4.98e-10 not reproducible, superseded | v2.0 |
| M11 F_S formula (missing H dK/dt term) | window 34/108 | window 36/108 (corrected F_S, M12 Part 0) | M11 fiducial verdict unchanged (extrema sit where H dK/dt = 0) | v2.0 |
| v1.0.1 typesetting/status/citation gates | raw ASCII tokens in LaTeX tables; truncated cells; v1 status words | v2 table typesetter + lint gates | no change of any number | v2.0 |
| M12 regularity contour | 48 nodes: 3.0e-38 (unchanged at 70 digits: aliasing) | 96 nodes: 9.4e-53 | 96-node value is the reported principal-part bound | v2.0 |
| M12 plug-in drift (free vs constraint-exact) | free form: Friedmann 6.8e-08 (rel. to bounce energy 1.6e-11) | constraint-exact form: 1.5e-15 | reported number is the constraint-exact one; the free-form drift is round-off amplified by the stiff portal | v2.0 |
| f_NL^equil of FP-1: M12 vs M13 in-in engines | M12: -1.4667 (z = 0.522) | M13 recomputation: +3.1901 (z = 0.621); difference 4.657 = 0.099 sigma; M12 engine not in the workspace: [OPEN LIMIT] | Planck verdict unchanged (both PASS); both values reported with the band [-1.467, 3.190]; leading hypothesis: initial-state regularisation | v2.1 (M13, Module 0) |
| Lambda_sc normalisation (M13 vs M12 definitions) | M13 definition: E_B,max^(3) / E_B,max^(4) of FP-1 = 1.4165e+15 / 2.7271e+15 GeV | transfer factors E3 = 4.4378, E4 = 2.3004 reproduce the M12 FP-1 value 6.2735e+15 GeV exactly; FP-2 7.5361e+15 GeV (M12 normalisation) | window comparisons quoted in one normalisation; FP-2/FP-1 = $\times$1.245 (∣t∣ <= 2 window) but $\times$0.224 (t_B-only criterion) | v2.1 (M13) |
| v2.0 head-to-head table: M11 verdict cell | truncated at 120 characters (unbalanced parenthesis) | full M11 headline restored from the registry key `m11.headline` | text only; no number changes | v2.1 (typesetting) |
| v2.0 typesetting defects (5) | “a factor 1.973 of the M11 value”; Figs. 4-7 printed after the References; raw `*italics*`; tolerances printed with 1 significant figure; raw identifiers, empty dicts and tuples in table cells | “a factor 1.973 below the M11 value (0.507 of M11)”; `[htbp]` floats with `\FloatBarrier`; `\textit`; tolerances with 2 significant figures; code spans and formatted details | no change of any number | v2.1 (typesetting) |
| OH-8 ledger status | 1+1D polarized CLOSED; 3+1D unpolarized open | 1+1D UNPOLARIZED: REDUCED BASIN / CONDITIONAL (SP obstruction above Omega_sigma ~ 0.961; 3+1D unpolarized open) | OH-8 is not closed: unpolarized GS basin shifts by -0.0116 to -0.0199; spike-punctured obstruction above Omega_sigma ~ 0.961 | v2.1 (M14) |
| Phase 3 polarized Gowdy boundaries (M14 benchmark 1B) | suppressed <= 0.263, trapped >= 0.96 (Phase 3) | not reproduced: the suppression boundary is window-dependent ($\Delta\tau$ = 4–20 gives 0.372–0.943); no Kasner-trapped run on the grid (worst-pixel definition 0.9488) | Phase 3 OH-8 numbers kept as quoted values only; the M14 thresholds define the 1+1D phase diagram | v2.1 (M14) |
| M13 Part-1 zero-reconstruction flag | Part 1 audit reported clean = false (4 hits) | all hits are the audit function's own name; final Part-5 audit CLEAN (0 hits, 0 bad imports) | none (false positive of the self-audit) | v2.1 (M13) |

**ข้อบกพร่องการนำเสนอ 5 ข้อของ v2.0 ที่แก้ใน v2.1:**

1. หัวข้อ 6.3 ของฉบับภาษาอังกฤษเขียนว่า “a factor 1.973 of the M11 value” ที่ถูกต้องคือ **ต่ำกว่าค่าของ M11 เป็นตัวประกอบ 1.973 (0.507 ของ M11)**
2. รูปกว้างเคยลอยไปอยู่หลังบรรณานุกรม ตอนนี้ทุกรูปเป็น float ธรรมดาที่จำกัดความสูง และมี float barrier ก่อนภาคผนวกและก่อนบรรณานุกรม ทั้ง 9 รูปอยู่ก่อนหน้า References
3. ตัวเอียงที่เขียนด้วยเครื่องหมายดอกจันเคยพิมพ์ออกมาตรง ๆ ตอนนี้เรียงเป็นตัวเอียง
4. tolerance ในตารางความสอดคล้องเคยพิมพ์ด้วยเลขนัยสำคัญตัวเดียว ตอนนี้พิมพ์สองตัวและตรวจทุกแถวว่าค่าต่างสูงสุดไม่เกิน tolerance จากข้อความในตาราง
5. ลบ artefact ของตาราง: คำตัดสินที่ถูกตัดที่ 120 ตัวอักษร, ชื่อตัวแปรที่ถูกเรียงเป็นตัวห้อย, วงเล็บปีกกาว่างและ tuple ของ Python, key ดิบของเกณฑ์, ช่องว่างก่อนการอ้างอิง และตัวคั่นคณิตศาสตร์ซ้ำในบทคัดย่อ

**M12 กับ M13:** ตารางการกระทบยอดอยู่ในหัวข้อ 9 รอยต่อสามจุด (การ normalise $\Lambda_{\rm sc}$, engine ของ $f_{\rm NL}^{\rm equil}$ และวัฏจักรชั้นนอกที่โอนมา) ถูกนับเป็นข้อจำกัดของ FP-2 ในหัวข้อ 13

## ภาคผนวก C (Appendix C): ความสอดคล้อง การลู่เข้า และการทำซ้ำ

ปริมาณที่ใช้ร่วมกันระหว่างเฟส 206 รายการตรวจโดย `verify_v2_1_provenance.py` ค่าต่างสัมพัทธ์สูงสุดของทุกแถวอยู่ภายใน tolerance (ตารางเต็มอยู่ใน Appendix C ของฉบับภาษาอังกฤษ) provenance gate ผ่าน 32/32 ตารางการลู่เข้าของ M12 มี 54 แถว และของ M13 มี 33 แถว เอกสารทั้งชุดสร้างใหม่ได้ด้วย `python reproduce_v2_1.py --from-cache` จากผลที่เก็บไว้: checksum, การตรวจ provenance, การกระทบยอด M12/M13, รูปทั้ง 9, การทดสอบ regression ของ engine เทียบกับ v2.0 และการ build เอกสารพร้อม lint gate และ pdflatex สองรอบ ตามด้วยการตรวจ provenance รอบที่สองเพื่อบันทึก checksum ของไฟล์ที่สร้างใหม่ ไฟล์ทุกไฟล์ที่สร้างใหม่ รวมทั้ง PDF ถูกเทียบแบบ byte ต่อ byte กับไฟล์ที่ commit ไว้ (PDF ใช้วันที่สร้างแบบคงที่) สคริปต์ของ M13 และ M14 ใน `12_phase4b_fp2_audit/` และ `13_phase4b_oh8_unpolarized_bkl/` สร้างไฟล์ผลลัพธ์ใหม่ได้ (ใช้เวลาคำนวณหลายชั่วโมง) แต่ไม่ถูกรันซ้ำในสายการทำซ้ำ

| Case | Constraint norm | $N=256$; 512; 1024; 2048 | Order | Floor | Converges |
|---|---|---|---|---|---|
| A | $\max_t\lVert\mathcal H\rVert_2$ | 3.61e-08; 2.35e-09; 1.93e-10; 1.82e-10 | +3.94 | 3.4e-10 (reached) | yes |
| A | $\max_t\lVert\mathcal M\rVert_2$ | 1.66e-05; 1.38e-06; 9.57e-08; 6.15e-09 | +3.96 | 1.0e-10 | yes |
| A | $\max_t\lVert\mathcal H\rVert_\infty$ | 3.00e-07; 2.27e-08; 1.29e-09; 2.54e-10 | +4.13 | 3.4e-10 (reached) | yes |
| A | $\max_t\lVert\mathcal M\rVert_\infty$ | 1.41e-04; 1.30e-05; 1.04e-06; 6.85e-08 | +3.92 | 1.0e-10 | yes |
| B | $\max_t\lVert\mathcal H\rVert_2$ | 1.27e-04; 9.48e-05; 8.53e-05; 6.60e-05 | +0.37 | 1.0e-10 | no |
| B | $\max_t\lVert\mathcal M\rVert_2$ | 7.28e-03; 6.13e-03; 4.14e-03; 3.28e-03 | +0.34 | 6.0e-10 | no |
| B | $\max_t\lVert\mathcal H\rVert_\infty$ | 1.96e-03; 2.14e-03; 2.69e-03; 2.99e-03 | -0.15 | 7.9e-10 | no |
| B | $\max_t\lVert\mathcal M\rVert_\infty$ | 9.40e-02; 1.38e-01; 9.90e-02; 1.48e-01 | -0.58 | 2.7e-08 | no |
