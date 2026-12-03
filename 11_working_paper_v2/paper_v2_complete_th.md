# จักรวาลวิทยาแบบวัฏจักรที่ยึดค่าสังเกตเป็นหลัก: จากรากฐานควอนตัมสู่การเด้งกลับแบบ Cuscuton 0-DOF ที่ช้ากว่าแสงจากหลักการพื้นฐาน

**ฉบับภาษาไทยสมบูรณ์ (Working Paper v2.0, Complete Unified Edition)** ครอบคลุม Steps 1–6, Phase 2, Phase 3, Phase 3B (M6–M11) และ Phase 4 (M12)

> ตัวเลขทุกตัวในเอกสารนี้สร้างอัตโนมัติจาก `v2_master_metrics.json` (ผ่านการตรวจความสอดคล้องข้ามเฟส 67 รายการ และ provenance gate 20 ด่าน) ไม่มีตัวเลขที่พิมพ์ด้วยมือ ฉบับภาษาอังกฤษฉบับเต็มคือ `paper_v2_en.pdf`

## สารบัญเชิงโครงสร้าง: ต้นไม้ของโครงการ

โครงการนี้จัดเป็นต้นไม้ห้าชั้น

| ชั้น | ขั้นตอน | คำถามหลัก |
|---|---|---|
| **ดิน** | Steps 1–2 | ออนโทโลยี (ค่าสังเกตเชิงสัมพันธ์ ไม่มีนาฬิกาภายนอก วัฏจักรไม่ซ้ำเดิม) และตารางเกณฑ์อ้างอิง |
| **ราก** | Step 3, OH-1 ถึง OH-5 | กรวยแสงจาก commutator, ระยะทางและความโค้งเกิดขึ้นเอง, redshift และการเลี้ยวเบนแสงจากนาฬิกาควอนตัม |
| **ลำต้น** | Steps 4–5, OH-6, OH-8, OH-9, OH-11 | การแตกสมมาตร (Kibble–Zurek), พื้นหลังแบบวัฏจักรและการรบกวน |
| **กิ่ง** | Step 6, Phase 2–3 (OH-1 ถึง OH-11) | คอขวดเปิด 11 ข้อ และการโจมตีแต่ละข้อ |
| **ผล** | Phase 3B (M6–M11), Phase 4 (M12: FP-1, FP-2) | แบบจำลองการเด้งกลับ และการเผชิญหน้ากับข้อมูลปี 2026 |

**เกณฑ์ตัดสิน:** $z=(\text{ค่าทำนาย}-\text{ค่าสังเกต})/\sigma$ โดย $|z|\le2$ = PASS, $2<|z|\le5$ = TENSION, $|z|>5$ = FALSIFIED แถวที่ค่าทำนายถูก fit จากข้อมูลเดียวกันจะระบุว่าเป็น fit ไม่นับเป็นการทำนาย

**ป้ายระดับหลักฐาน 5 ระดับ:** **[PROVEN THEOREM]** ทฤษฎีบทพิสูจน์แล้ว (SymPy residual เป็นศูนย์), **[VERIFIED CONSTRUCTION]** การสร้างที่ตรวจสอบแล้ว (50 หลัก, สองอินทิเกรเตอร์, กริดสองเท่า), **[EXACT-JET NUMERICAL EVIDENCE]** หลักฐานเชิงตัวเลขแบบ exact jet (ช่วงสแกนจำกัด ไม่ใช่บทพิสูจน์), **[CONDITIONAL ASSUMPTION]** สมมติฐานเงื่อนไข, **[OPEN LIMIT]** ขีดจำกัดที่ยังเปิดอยู่

## 1. ดิน: ออนโทโลยีและเกณฑ์อ้างอิง (Steps 1–2)

**[CONDITIONAL ASSUMPTION]** กรอบความคิดคือจักรวาลที่ไม่มีเหตุแรกและไม่มีผู้สังเกตภายนอก วัฏจักรแต่ละรอบไม่ใช่สำเนาของรอบก่อน และทุกข้อความต้องตรวจได้ด้วยค่าสังเกต ตารางเกณฑ์อ้างอิงปี 2026 ประกอบด้วย Planck 2018, ACT DR6 (P-ACT-LB), BICEP/Keck BK18, MICROSCOPE, Cassini, GW170817, BBN และ pulsar timing รวมถึงความไวที่คาดของ Simons Observatory, LiteBIRD และ SPHEREx หน่วยที่ใช้: ลายเซ็นเมตริก (-,+,+,+), $t_B=1$, $M_{\rm Pl,red}=1$ โดย $M_{\rm Pl,red}=2.4353\times10^{18}$ GeV

## 2. ราก: จากควอนตัมสู่เรขาคณิต (Step 3, OH-1, OH-2, OH-3, OH-4/5)

notebook ของ Steps 3–6 และ Phase 2 ถูกรันซ้ำสำหรับฉบับนี้: ผ่าน 16 จาก 16 ล้มเหลว 0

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
- **[VERIFIED CONSTRUCTION]** **OH-8 และการแก้ P2-D1:** กำแพงศักย์ Bianchi IX ที่ถูกต้องคือ $V_M(\beta/\sqrt6)$ หลังแก้ ekpyrotic $c=4$ ให้ความชัน $-1.7486$ และ $-1.2491$ ตรงกับค่า attractor $-1.75$ และ $-1.25$; เกณฑ์ที่ลงทะเบียนล่วงหน้า 2 ข้อล้มเหลวและรายงานตรง ๆ PDE Gowdy 1+1 มิติ: shear เริ่มต้น $\le0.263$ ถูกกด, $\ge0.96$ ติดกับดัก Kasner **[OPEN LIMIT]** BKL แบบ unpolarized 3+1 มิติยังเปิด
- **[PROVEN THEOREM]** **OH-11:** สนามเดี่ยว $P(X)$ ให้สเปกตรัมไม่แปรตามสเกลที่เข้ากับ CMB ไม่ได้ (ต้องการ $c_s\le2.3\times10^{-5}$ แต่ Planck บังคับ $c_s\ge0.052$) ต้องใช้สนามที่สองแบบ entropic
- **[VERIFIED CONSTRUCTION]** **OH-9:** การเด้งแบบ polymer มี $\rho_c=0.4094\,\rho_{\rm Pl}$ คือเหตุการณ์ระดับพลังค์

## 4. กิ่ง: ตารางคอขวดเปิด OH-1 ถึง OH-11

| OH | Bottleneck | Phase | Status | Evidence | Key numbers |
|---|---|---|---|---|---|
| OH-1 | Lorentz-invariant causal cone from a QCA | Phase 2 | CLOSED (1+1D) | PT, VC | omega^2 = k^2 + m^2 - a^2 k^2 m^2/3; commutators 0 (<1e-15) outside j <= 2n-1 (4 steps); Heisenberg tail 1.33e-06 |
| OH-2 | metric from relations (RGG, causal set) | Phase 2 | CLOSED (weighted RGG, MM dimension) | VC | N=600 weighted 2D variance 97.00%; aspect 2.0076 (true 2); D_est 1.9862/3.0125/4.0274 |
| OH-3 | Lorentz universality via RG | Phase 3 | FALSIFIED as a mechanism (open limit) | VC, OL | RG keeps 76% (e-gamma) / 21% (quark); needs ∣dc(M_Pl)∣ <= 1.3e-20; QCA dc >= 3.9e-04 |
| OH-4/5 | WEP, spin-2, gamma = 1, 2PN | Phase 3 | CLOSED given spin-2 + LI; emergent graviton open | PT, CA, OL | massive FP z = -21740; Cassini z = -0.91; 2PN 15 pi/4 vs 4 pi (0.7 uas) |
| OH-6 | Linde barrier / EW transition | Phase 3 | CROSSOVER at m_H = 125 GeV; continuum and T_c open | VC, OL | x=0.30 chi_max 176, 165, 163 (FSS -0.16); x=0.0675 FS 6053 |
| OH-7 | Tolman / BGV in cycles | Phase 3, M6, M9-M12 | Regime A FALSIFIED; Regime B BGV-incomplete | VC, CA | Regime A fails at m = 7/28; dN_min = 0.391; lambda_past = 1.24e+49 s |
| OH-8 | BKL / anisotropy (Bianchi IX, 1+1D Gowdy) | Phase 2 (P2-D1), Phase 3 | 1+1D polarized CLOSED; 3+1D unpolarized open | VC, OL | slopes -1.7486/-1.2491; Gowdy suppressed <= 0.263, trapped >= 0.96 |
| OH-9 | microscopic origin of the LQC bounce | Phase 3, M6, M7 | EFT-level; Planck bounce FALSIFIED by N_eff | PT, VC | rho_c = 0.4094 rho_Pl; curvature radius 0.156 l_Pl; Delta N_eff = 12.2 |
| OH-10 | stable bounce and perturbations | Phase 2-4 (M8-M12) | FP-1 VERIFIED (first principles) | PT, VC, CA | FP-1 c_s^2 in [0.2183, 0.9996]; 19/19 criteria; E_B,max 6.273e+15 GeV |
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

## 7. ผล (III): FP-1 และ FP-2 จากหลักการพื้นฐาน (M12)

**[VERIFIED CONSTRUCTION]** **FP-1** คือ action รูปปิดที่มีค่าคงที่ 7 ตัว (นาฬิกา cuscuton, สนาม ekpyrotic แบบ DBI, portal แบบการแลกเปลี่ยนสเกลาร์หนัก) และอินทิเกรตไปข้างหน้าเท่านั้น ไม่มีการ reconstruct (ตรวจซอร์สแล้วพบการใช้ฟังก์ชันต้องห้าม 0 ครั้ง)

- ผ่านเกณฑ์ข้อกำหนด 19/19; $c_s^2\in[0.2183,0.99961]$ บน $16001\times241$ จุด; $\min G_S=3.1549$, $\min F_S=3.1516$
- vertex อันดับ 3 และ 4 วิเคราะห์ได้ (principal part $\le9.4\times10^{-53}$ บน contour 96 โหนด; ค่า $3.0\times10^{-38}$ ของ 48 โหนดคือ aliasing ไม่ใช่ขั้ว)
- basin 60/60; กล่อง ±25% ผ่าน 105/243
- **หน้าต่างสองแบบ:** strong coupling $E_{B,\max}=6.273\times10^{15}$ GeV และลำดับสเกลของตัวกลางหนัก ($M_H\ge14.0H_B$) ปิดที่ $E_B=3.100\times10^{15}$ GeV (ลำดับชั้น 3 เท่าถึง $3.562\times10^{14}$ GeV)
- one-loop $\le1.3\times10^{-11}$ ที่ $10^{15}$ GeV (เป็นธรรมชาติเชิงเทคนิค)
- plug-in ไปข้างหน้า 20 วัฏจักร Friedmann constraint $\le1.5\times10^{-15}$
- Hessian เปล่า $V_{\Phi\Phi}(t_B)=-172.1$ แต่ Hessian ที่ถูก screen บนผิว constraint คือ $30.56>0$

**[VERIFIED CONSTRUCTION]** **FP-2** (ภาพของการ integrate-out ตัวกลางหนัก): $P=-X/2+c_2X^2+s_g\sqrt{2c_2\hat\kappa}XU$ ไร้ ghost และ $c_s^2\in[0.0461,0.9799]$ basin 56/60 **[OPEN LIMIT]** ตรวจเฉพาะ **อันดับกำลังสอง** เท่านั้น

**[CONDITIONAL ASSUMPTION]** **ราคาที่ต้องจ่าย:** การเด้งเย็น ($T_b/\Lambda_{\min}=34.6>1$) ต้อง reheating ภายหลัง; Regime A ถูกทำลายหลัง 28 วัฏจักร (FALSIFIED); Regime B ต้องขยายสุทธิ $\Delta N\ge0.391$ จึงไม่สมบูรณ์ในอดีตตาม BGV ($\lambda_{\rm past}=1.24\times10^{49}$ s)

## 8. การเผชิญหน้ากับข้อมูลปี 2026: ตารางเปรียบเทียบ 5 ทาง

| Item | LQC (M6/M7) | DHOST Ia (M8/M9) | Cuscuton (M10) | B1+K (M11) | FP-1 (M12) |
|---|---|---|---|---|---|
| bounce mechanism | polymer (holonomy) Friedmann | DHOST Ia braiding (gamma-crossing) | zero-DOF cuscuton | cuscuton + non-canonical Phi + coupling | cuscuton + DBI Phi + portal (closed form) |
| action | effective minisuperspace | reconstructed functions | reconstructed background | reconstructed: V_ek(Phi), mu2(phi_c), V_c(phi_c), Phibar(phi_c) from a chosen a(t) + profiles c_Phi^2(t), Kap(t) | closed form: mu0 sech^4, DBI(L4), -3mu0h0/5 sech^5 - V0 sech(c Phi) - kap/2 sech^6 (Phi - lam phi_c)^2 |
| zero-reconstruction | n/a | NO | NO | NO (inverse problem) | YES (forward ODE from ekpyrotic initial data) |
| c_s^2 range | n/a (tensor audit) | 1 (c_s = c_T = 1) | [0.200, 3.103] superluminal | [0.0971, 1 - 2.60e-44] | [0.2183, 0.999613] |
| E_B,max [GeV] | <= 1.09e+18 (P_T <= 1e-2) | 1.44e+15 | 9.90e+15 | 1.238e+16 | 6.273e+15 |
| S3/S4 at the bounce | n/a | quartic pole (floor 1.8e-07) | analytic | analytic (4.5e-46) | analytic (9.4e-53, 96 nodes) |
| minimal matter | n/a | simple pole at t_gamma | regular | REGULAR | REGULAR |
| f_NL^equil (t_e -> infinity) | n/a | 29.918 | -2.189 | -1.9755 | -1.4667 |
| basin / robustness | n/a | n/a | n/a | 36/108 (corrected; published 34) | basin 60/60; robustness 105/243 |
| N_eff z (Planck) | +72.1 FALSIFIED | +0.32 | +0.32 | +0.32 | +0.32 |
| verdict | FALSIFIED (BBN, back-reaction) | FALSIFIED (quartic pole) | FALSIFIED (superluminal) | escape (reconstructed) | VERIFIED (first principles) |

**[VERIFIED CONSTRUCTION]** รวม 48 แถว: PASS 44, TENSION 1, FALSIFIED 3 แถว PPN/WEP ของทุกแบบจำลองต่ำกว่าพลังค์ทำนาย $0$ (ค่า GR) ได้ $z=-0.91$, $0.53$, $0.55$; LQC $N_{\rm eff}$ ($z=72$/$95$) คือ FALSIFIED; FP-1 มี $\max|z|=1.42$ scorecard ของ FP-1: PASS 62, CONDITIONAL 5, FALSIFIED 2 (Regime A) จาก 69

**การทดสอบชี้ขาดในอนาคต:** $r$ ที่เหลือของ FP-1 คือ $1.8\times10^{-71}$ (การตรวจพบ $B$-mode ที่ $r\gtrsim10^{-3}$ จะล้มทั้งตระกูลวัฏจักร); $f_{\rm NL}^{\rm local}=-1.25$ คือ $-2.5$ เท่าของ σ ของ SPHEREx; ความต่าง 2PN 0.7 μas

## 9. บัญชีการแก้ไข (Revision ledger)

| Item | Before | After (used in v2.0) | Effect |
|---|---|---|---|
| P2-D1 (Phase 2 OH-8 notebook) | W_curv = 3 k0 e^(-2 alpha) V_M(beta): walls sqrt6 too steep; flips 4; Om_curv 7.47e-10 | V_M(beta/sqrt6) (G_00 of the metric, residual 0); flips 2; slopes -1.7486/-1.2491 | 2 pre-registered BKL-2 criteria fail and are reported; Phase 3 values 2.27e-07/4.98e-10 not reproducible, superseded |
| M11 F_S formula (missing H dK/dt term) | window 34/108 | window 36/108 (corrected F_S, M12 Part 0) | M11 fiducial verdict unchanged (extrema sit where H dK/dt = 0) |
| v1.0.1 typesetting/status/citation gates | raw ASCII tokens in LaTeX tables; truncated cells; v1 status words | v2 table typesetter + lint gates | no change of any number |
| M12 regularity contour | 48 nodes: 3.0e-38 (unchanged at 70 digits: aliasing) | 96 nodes: 9.4e-53 | 96-node value is the reported principal-part bound |
| M12 plug-in drift (free vs constraint-exact) | free form: Friedmann 6.8e-08 (rel. to bounce energy 1.6e-11) | constraint-exact form: 1.5e-15 | reported number is the constraint-exact one; the free-form drift is round-off amplified by the stiff portal |

## 10. ขอบเขตข้อกล่าวอ้างและข้อจำกัด

- **[PROVEN THEOREM]** ทฤษฎีบท: QCA และทฤษฎีบทเอกลักษณ์ (OH-1), $L_1$ ฝังไม่ได้ (OH-2), no-go ของ $P(X)$ (OH-11), γ-crossing ของ DHOST, superluminality ของ cuscuton และทฤษฎีบททั่วไป, $c_T=1$
- **[VERIFIED CONSTRUCTION]** การสร้างที่ตรวจแล้ว: QCA, RGG, OH-3, lattice OH-6, Bianchi IX/Gowdy, LQC, DHOST อันดับสี่, B1+K, FP-1
- **[EXACT-JET NUMERICAL EVIDENCE]** หลักฐาน exact jet: B2 ที่ $f_X\ne0$

**ข้อจำกัด 7 ข้อของ FP-1:**

1. **[CONDITIONAL ASSUMPTION]** ทิศทางพารามิเตอร์แคบ: $V_0$ 1/15, $\lambda$ 3/15, $L_4$ 3/15
2. **[VERIFIED CONSTRUCTION]** นาฬิกาหยุดนอกหน้าต่างเป็น fold ทั้งหมด (86/86)
3. **[CONDITIONAL ASSUMPTION]** ลำดับสเกล $M_H$ ปิดที่ $E_B=3.100\times10^{15}$ GeV
4. **[CONDITIONAL ASSUMPTION]** โหมด constraint มี $c_\pi=\infty$ (สมมติว่าไม่ส่งข้อมูล)
5. **[VERIFIED CONSTRUCTION]** Hessian เปล่าเป็น tachyonic มีเพียงแบบ screen ที่เป็นบวกในช่วงจำกัด
6. **[VERIFIED CONSTRUCTION]** การอินทิเกรตอิสระสี่สมการ drift ถึง $6.8\times10^{-8}$ (ผลหลักใช้รูป constraint-exact)
7. **[CONDITIONAL ASSUMPTION]** Regime B ไม่สมบูรณ์ในอดีตตาม BGV

**[OPEN LIMIT]** เพิ่มเติม: FP-2 ตรวจเฉพาะอันดับกำลังสอง; โปรไฟล์ sech ไม่ได้มาจากทฤษฎี UV; OH-3 (Lorentz เป็นข้อสมมติ), OH-4/5 (กำเนิด graviton), OH-6 (continuum และ $T_c$), OH-8 (BKL 3+1 มิติ) ยังเปิด

## 11. แผนงาน Phase 4B

1. UV completion ของ portal ที่ $M_H\gg\sqrt{\hat\kappa}H_B$ โดยไม่ต้องปรับละเอียด เพื่อยกหน้าต่างตัวกลางหนักขึ้นสู่ $E_{B,\max}$
2. อนุพันธ์ของโปรไฟล์ sech จากโครงสร้างลึกกว่า (เช่น brane หรือ modulus)
3. vertex อันดับ 3–4, strong coupling และค่าสังเกตของ FP-2 (ขยาย engine ให้รองรับ $P_{\phi X}$)
4. สถานะของ $c_\pi=\infty$ เหนือ EFT
5. continuum limit และ $T_c$ ของ OH-6 และ BKL 3+1 มิติแบบ unpolarized (OH-8)
6. เผชิญข้อมูล Simons Observatory, LiteBIRD และ SPHEREx เมื่อเผยแพร่

## 12. บทสรุป

รากควอนตัมยืนได้ในจุดที่ทดสอบได้ (กรวยแสงแม่นตรงของ QCA, เมตริกจากกราฟ, สปิน-2 กำหนด $\gamma=1$) แต่ความเป็นสากลของ Lorentz ยังเป็นข้อสมมติ และการเปลี่ยนเฟส electroweak เป็น crossover การเด้งระดับพลังค์ถูกตัดทิ้งด้วย BBN และ back-reaction, DHOST ล้มที่อันดับสี่, cuscuton 0-DOF เร็วกว่าแสงโดยทฤษฎีบทที่บอกวิธีแก้ ($P_{XX}>0$) FP-1 ทำให้วิธีแก้นั้นเป็นจริงจากหลักการพื้นฐาน ผ่าน 19/19 เกณฑ์และ $\max|z|=1.42$ จักรวาลที่เหลือรอดคือวัฏจักร Regime B ต่ำกว่าพลังค์ เด้งเย็น reheating ภายหลัง และไม่สมบูรณ์ในอดีตตาม BGV ใช้ได้ที่ $E_B\lesssim3.10\times10^{15}$ GeV ในการตีความแบบตัวกลางหนัก
