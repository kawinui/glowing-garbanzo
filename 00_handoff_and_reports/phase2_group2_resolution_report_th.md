# รายงานการปลดล็อกคอขวดกลุ่มที่ 2 (Phase 2 Group-2 Resolution Report: `OH-1`, `OH-2`, `OH-8`, `OH-10`)
**โครงการวิจัย:** Observable-First / Relational / Non-identical Cyclic Cosmology  
**เวอร์ชันแพ็กเกจ:** `v3 Group-2 Release` (รวมสมุดคำนวณรันซ้ำได้ทั้งหมด **24 `.ipynb`**)

---

## 1. สรุปสถานะการอัปเดตรายการ `ON HOLD` หลังจบกลุ่มที่ 2

| รหัส | หัวข้อเดิม | แนวทางอ้อม/โครงสร้างใหม่ที่พิสูจน์ใน Phase 2 | สถานะใหม่ | ข้อจำกัดที่ยังคงเหลือตามจริง |
| :--- | :--- | :--- | :--- | :--- |
| **OH-1** | Sharp Lorentz Light Cone ในมิติจำกัด (ติด Identity Theorem) | `phase2_OH1_formal_dirac_and_brickwall_qca.ipynb`: เปลี่ยนเป็น **Discrete-Time QCA** (1+1D Dirac QCA + 4-qubit symbolic proof + 10-qubit many-body brick-wall QCA) ได้ $[Z_0(n), Z_j] \equiv 0$ นอกกรวย $j \ge 2n$ แม่นตรง และ $\omega^2 = k^2 + m^2 - \frac{1}{3}a^2 k^2 m^2 + O(a^4)$ | **Workaround Proven (Discrete Time)** | ขั้นเวลา $a$ ถูกกำหนดล่วงหน้า, UV Lorentz breaking ($k\sim\pi/a$), และ Fermion doubling ที่ $ka=\pi$ |
| **OH-2** | การฝังเมตริก $L_1$ ลงยูคลิด $L_2$ (ติด Schoenberg's Theorem) | `phase2_OH2_formal_poisson_rgg_and_causal_set.ipynb`: ใช้ **2D Poisson RGG** (Weighted RGG $N=600$: `2D_var=97.00%`, `neg_rat=0.0299` ลดลง $10\times$ จาก $L_1$, Rect(1:2) `aspect=2.0076`) + **Myrheim–Meyer Causal Set** กู้มิติ $D=2,3,4$ (`1.986, 3.013, 4.027`) จากลำดับเหตุผลล้วน ๆ | **Workaround Proven (Random / Causal Set)** | Unweighted hop RGG ยังติด `neg_rat ~ 0.45` จากการปัดขั้นจำนวนเต็ม; ต้องการความหนาแน่นเหนือเกณฑ์ percolation; การ sprinkling ยังอาศัยพื้นที่พื้นหลัง |
| **OH-8** | BKL Shear Instability (เดิมแก้เฉพาะ Bianchi I) | `phase2_OH8_formal_bianchiIX_and_inhom_ekpyrotic.ipynb`: พิสูจน์ **Bianchi IX (Mixmaster)** แม่นตรงด้วย SymPy + `DOP853` (Ekpyrotic $c=4$ กด $\Omega_{\mathrm{shear}}\to 7.48\times 10^{-6}$ และ $\Omega_{\mathrm{curv}}: 0.748 \to 7.47\times 10^{-10}$ เทียบ Mixmaster 4 flips) + **1+1D Inhomogeneous PDE** กด $E_{\mathrm{grad}}/E_{\mathrm{kin}}$ ลง $>12\times$ ที่ `amp <= 0.01` | **Extended Resolution (Bianchi I + IX + 1+1D Test-Field)** | 1+1D PDE ยังเป็น fixed-background test-field (ยังไม่รวม 3+1D full GR metric back-reaction) และเมื่อ `amp >= 0.15` เกิด nonlinear time-shift spike |
| **OH-10** | Kobayashi Horndeski No-Go & Entropic Conversion | `phase2_OH10_formal_beyond_horndeski_and_conversion.ipynb`: พิสูจน์ Kobayashi No-Go + คำตอบวิเคราะห์ **Beyond-Horndeski (GLPV)** ด้วย $\alpha_H(t) = -\frac{w_b^2}{t^2+w_b^2}$ ให้ $F_S(t) = \frac{2t^2+1}{t^2+1} \ge 1$ ทุก $t\in\mathbb{R}$ (คืนค่า GR เมื่อ $|t|\to\infty$) + **Symplectic 2-Field Conversion** (`c_s^2=1`, zero ghost) เปลี่ยน adiabatic $n_1-1$ จาก $+2.275 \to -0.037$ (ตรง Planck) | **Workaround Proven (GLPV + Symplectic Turn)** | จุด $1+\alpha_H(0)=0$ ที่ $t=0$ เป็น strong-coupling/de-mixing point เมื่อ $\Theta=H$ (แก้ได้ต้องเพิ่ม braiding $\alpha_B\ne 0$ ใน full DHOST); การเลี้ยวต้องเกิดหลังโหมด CMB ออกจากขอบฟ้า และยังไม่รวม $f_{\mathrm{NL}}$ ระหว่างเลี้ยว |

---

## 2. รายการ `ON HOLD` ระดับลึกที่ยังคงสถานะเดิม (กลุ่มที่ 3 — 7 รายการ)
รายการต่อไปนี้ยังไม่ได้รับการปลดล็อกและคงสถานะ `ON HOLD` ไว้อย่างตรงไปตรงมา:
- **`OH-3` (3.6B):** Local Lorentz Universality 2 ภาคส่วนในย่านเชื่อมอ่อน (*Bloch's Theorem*)
- **`OH-4` (3.7B–3.8):** การกำเนิด WEP & 3+1D UV Renormalization ของตัวกลางควอนตัม (*Lang–Firsov / $\Lambda_{\mathrm{UV}}^2$*)
- **`OH-5` (3.9):** การอนุมาน Spin-2 ($\gamma=1$, 2PN $=\frac{15\pi}{4}$) โดยไม่สมมติ GR (*Nordström Spin-0 No-Go*)
- **`OH-6` (4B):** Linde's IR Non-Perturbative Problem ในทฤษฎีเกจ Non-Abelian ที่ $T>0$ (4-loop)
- **`OH-7` (5A):** **Tolman–BGV Past-Incompleteness Dilemma**
- **`OH-9` (5A):** ต้นกำเนิดเชิงจุลภาคของพจน์ Effective Bounce $(1-\rho/\rho_c)$
- **`OH-11` (5B):** Single-Field Ekpyrotic Blue Tilt No-Go ($n_s > 3$)
