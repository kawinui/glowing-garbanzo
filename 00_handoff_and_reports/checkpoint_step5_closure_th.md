# เอกสารสรุปปิดขั้นที่ 5 (Checkpoint 5 Closure & ON-HOLD Master Ledger)
**โครงการวิจัย:** Observable-First / Relational / Non-identical Cyclic Cosmology  
**ขอบเขตเอกสาร:** สรุปผลการพิสูจน์และคำนวณพลวัตข้ามวัฏจักรในขั้นที่ 5A (`step5A_formal_cyclic_cosmology_dynamics.ipynb`) และขั้นที่ 5B (`step5B_formal_ekpyrotic_and_perturbations.ipynb`) พร้อมเตรียมปริมาณสังเกตได้สำหรับ **ขั้นที่ 6 (คำทำนายเทียบข้อมูลจริง CMB / LSS)**

---

## 1. สิ่งที่พิสูจน์และตรวจสอบแล้วในขั้นที่ 5 (5A + 5B)
1. **พลวัตข้ามวัฏจักรไร้เอกฐาน (5A — V1, V4, V5):**
   - พิสูจน์ใน GR คลาสสิกว่า bounce สำหรับ $k \le 0$ บังคับละเมิด NEC ($\rho+p<0$) และสำหรับ $k=+1$ บังคับละเมิด SEC ($\rho+3p<0$)
   - พิสูจน์คำตอบวิเคราะห์รูปปิดของ effective flat bounce ($H^2 = \frac{\kappa_G}{3}\rho(1-\rho/\rho_c)$) ที่มี $R(0), K_{\mathrm{Kret}}(0) < \infty$ และเงื่อนไขวัฏจักรปิด ($k=+1, w=1/3$): $\kappa_G^2 M_r \rho_c > \frac{243}{4}$
   - อินทิเกรต 5 วัฏจักรเต็มด้วย `DOP853` (residual $= 2.11\times 10^{-13}$) และใช้ `events` root-finder แม่นตรงเชื่อมกับขั้น 4C ทั้งในย่าน $z=1$ (underdamped) และ $z=2$ (overdamped) แสดงเกณฑ์ **ความทรงจำ vs. ความไม่ซ้ำเดิม**: เมื่อ $T_b/T_c \ge 4.0$ ร่องรอยกิ่งเดิมถูกลบลงต่ำกว่า $\delta\phi_{\mathrm{IR}}$ เกิน $100\times$ ทำให้รอบใหม่ก่อรูปกิ่งไม่ซ้ำเดิมได้ภายใต้รากกฎเดิม
2. **พีชคณิตข้อมูลและเอนโทรปี $\mathcal{C} = \mathcal{R}\circ\mathcal{P}\circ\mathcal{U}$ (5A — V3):**
   - พิสูจน์ $\Phi_V(O_1 O_2) - \Phi_V(O_1)\Phi_V(O_2) = V^\dagger O_1(I-P_V)O_2 V$ (เป็น $^*$-homomorphism บน core algebra ก็ต่อเมื่อ $[Q, P_V]=0$)
   - พิสูจน์การรีเซ็ต coarse-grained entropy $S(\rho_{\mathrm{act}})\to 0$ ภายใต้ยูนิตารี SWAP ขณะคง $S(\rho_{\mathrm{tot}})$ และหักล้าง false no-go เรื่อง CPTP Jacobian ($dx'/dx = (1-\gamma)^{-1} > 1$)
3. **การแก้ `OH-8` เชิงพลวัตใน Bianchi I ด้วย Ekpyrotic Contraction (5B — W1):**
   - พิสูจน์คำตอบสเกลลิงแม่นตรงของ $V(\chi) = -V_0 e^{-c\chi}$ ($p = 2/c^2, w_{\mathrm{ek}} = c^2/3 - 1$)
   - ค้นพบและพิสูจน์ **Exact First Integral** $I(x,y) = (x - c/\sqrt{6})/y$ ของระบบ Bianchi I ($dI/dN_{\mathrm{con}} \equiv 0$) และ **อาณาเขตการดึงดูดรูปกรวยเส้นสัมผัส (Tangent-Cone Basin)** ที่จุดสัมผัส $(\frac{\sqrt{6}}{c}, \pm\sqrt{1-\frac{6}{c^2}})$: ภายในกรวย แม้เริ่มด้วย shear สูงถึง $\Omega_\sigma = 0.81$ ก็ถูกกดเหลือ $\sim 10^{-34}$ ใน 10 e-folds แต่หากอยู่นอกกรวยจะถูกดึงเข้ากับดัก Kasner
4. **สเปกตรัมความผันผวนเริ่มต้นสำหรับขั้นที่ 6 (5B — W2, W3, W4):**
   - พิสูจน์ **Single-Field Ekpyrotic Blue Tilt No-Go:** $n_s = 3 + \frac{2p}{1-p} > 3$ (ขัดกับ Planck CMB)
   - พิสูจน์ **Two-Field Entropic Ekpyrotic Mechanism** ($L_s = \frac{1}{2}e^{-b\chi}(\partial s)^2, b=c(1+\delta_b)$): ให้ดัชนีสเปกตรัมแม่นตรง $n_s - 1 = -\frac{2\delta_b}{1-p}$ (ตรงกับ Planck $n_s = 0.9649$ เมื่อ $\delta_b \approx 0.01536$ ที่ $c=4$) ขณะที่โหมดเทนเซอร์ยังคง **เอียงน้ำเงินจัด** $n_T = \frac{2}{1-p} > 2$ และถูกกดให้ $r \ll 10^{-10}$ บนสเกล CMB (คำทำนายเฉพาะที่หักล้างได้ในขั้นที่ 6!)
   - พิสูจน์การส่งผ่านข้าม bounce: กรณี $c_s^2=1$ คง Wronskian ($<10^{-10}$) และสร้างรอยประทับสเกล bounce $k \sim k_B = \sqrt{2\kappa_G\rho_c/3}$ ขณะที่กรณี deformed-algebra ($\Omega = 1-2\rho/\rho_c$) เกิดความไม่เสถียร UV ระเบิดเกิน $10^6$

---

## 2. ทะเบียน `ON HOLD` รวมทั้งหมดหลังจบขั้นที่ 5 (อัปเดตสถานะครบ 11 ข้อ)

| รหัส | ขั้น | คอขวด / ทฤษฎีบทอุปสรรค | สถานะล่าสุด |
| :--- | :---: | :--- | :--- |
| **OH-1** | 3.5C | Sharp Lorentz Light Cone ในมิติจำกัด (*Identity Theorem*) | `ON HOLD` |
| **OH-2** | 3.6A | การฝังเมตริกกราฟ $L_1$ ลงในพื้นที่ยูคลิด $L_2$ (*Schoenberg's Theorem*) | `ON HOLD` |
| **OH-3** | 3.6B | Local Lorentz Universality 2 ภาคส่วนย่านเชื่อมอ่อน (*Bloch's Theorem*) | `ON HOLD` |
| **OH-4** | 3.7B–3.8 | การกำเนิด WEP & 3+1D UV Renormalization ของตัวกลางควอนตัม | `ON HOLD` |
| **OH-5** | 3.9 | การอนุมาน Spin-2 ($\gamma=1$, 2PN $=\frac{15\pi}{4}$) โดยไม่สมมติ GR | `ON HOLD` |
| **OH-6** | 4B | Linde's IR Non-Perturbative Problem (Non-Abelian $T>0$ ที่ 4-loop) | `ON HOLD` |
| **OH-7** | 5A | **Tolman–BGV Past-Incompleteness Dilemma** (เวลาย้อนอดีตจำกัด / BGV $\langle H\rangle>0$) | `ON HOLD` |
| **OH-8** | 5A→5B | **BKL Shear Anisotropy Instability** ($w<1$) | **Conditionally Resolved** (แก้ได้ในกรวยเส้นสัมผัสเมื่อมีเฟส Ekpyrotic $c>\sqrt{6}$) |
| **OH-9** | 5A | ต้นกำเนิดเชิงจุลภาคของพจน์ Effective Bounce $(1-\rho/\rho_c)$ | `ON HOLD` |
| **OH-10** | 5B | **Bounce Gradient Instability & Kobayashi No-Go / Conversion:** กรณี Deformed-Algebra ระเบิดในย่าน UV ($\Omega<0$); ใน Horndeski เดี่ยวติด *Kobayashi No-Go Theorem* (ต้องใช้ Beyond-Horndeski/DHOST หรือ non-GR UV completion) และยังต้องระบุกลไกแปลง entropic $\delta s \to \zeta$ ที่ไร้ ghost ข้าม bounce | `ON HOLD` |
| **OH-11** | 5B | **Single-Field Ekpyrotic Blue Tilt No-Go ($n_s > 3$):** บังคับให้แบบจำลองต้องมีอย่างน้อย 2 สนาม (entropic spectator sector) และปรับ $\delta_b \sim 10^{-2}$ เพื่อตรงกับข้อมูล $n_s$ | `ON HOLD` (Structural Requirement) |

---

## 3. สะพานสู่ขั้นที่ 6 (คำทำนายเชิงปริมาณที่หักล้างได้เทียบข้อมูลจริง)
จากผลพิสูจน์ในขั้น 4C, 5A และ 5B เราได้ **ชุดคำทำนายเฉพาะที่แตกต่างจาก $\Lambda$CDM + Single-Field Slow-Roll Inflation มาตรฐาน** และสามารถทดสอบหักล้างได้จริงในขั้นที่ 6:
1. **Primordial Tensor Sector ($r$ และ $n_T$):** ทำนาย $r \approx 0$ (ต่ำกว่าเกณฑ์ตรวจจับของ BICEP/Keck, Simons Observatory, LiteBIRD) และ $n_T = \frac{2}{1-p} > +2$ (ตรงข้ามกับ Inflation ที่ทำนาย $n_T = -r/8 < 0$) — หากพบ primordial B-modes $r \gtrsim 10^{-3}$ แนวทาง Ekpyrotic bounce นี้จะ **ถูกหักล้างทันที**
2. **Bounce-Scale IR/Low-$\ell$ Feature ($k \sim k_B$):** การส่งผ่านข้าม bounce ในกรณี $c_s^2=1$ สร้างการปรับเปลี่ยนแอมพลิจูดที่สเกล $k \lesssim k_B$ ซึ่งอาจปรากฏเป็นความผิดปกติที่ multipole ต่ำ ($\ell \lesssim 30$) ของ CMB
3. **Non-Gaussianity ($f_{\mathrm{NL}}^{\mathrm{local}}$) & Running ($\alpha_s = dn_s/d\ln k$):** กลไก entropic ekpyrotic สองสนามให้คำทำนายจำเพาะสำหรับ $f_{\mathrm{NL}}^{\mathrm{local}}$ (จากการแปลง $\delta s \to \zeta$) และ running ของ $n_s$ ซึ่งเทียบตรงกับขอบเขตของ **Planck 2018** ($n_s = 0.9649 \pm 0.0042$, $\alpha_s = -0.0045 \pm 0.0067$, $r_{0.05} < 0.036$ (BK18 เดี่ยว) / $< 0.035$ (BK18+Planck+BAO), $f_{\mathrm{NL}}^{\mathrm{local}} = -0.9 \pm 5.1$)
4. **Kibble–Zurek Topological Defect Bound ($G\mu$):** จากขั้น 4B–4C หากเกิดการแตกสมมาตรเกจ $U(1)$ ระหว่างการเย็นตัวหลัง bounce ความหนาแน่นสายคอสมิก (cosmic strings) ถูกควบคุมโดยอัตราเย็นตัว $\tau_Q(T_c) = [2H(T_c)]^{-1}$ และต้องไม่เกินขอบเขตจาก CMB/PTA ($G\mu \lesssim 10^{-7}$–$10^{-10}$)
