# OH-10 Deep Dive Mission 6 (M11): การตรวจสอบทางหนี subluminal ขั้นสุดท้ายของ cuscuton bounce
### Non-canonical ekpyrotic $P_\Phi(\Phi,X_\Phi)$ (B1) เทียบกับ extended cuscuton $G_4=f(\phi_c,X_c)$ (B2) — OH-10 + OH-7

> รายงานนี้สร้างโดย `M11_report_tables.py` จาก `results/M11_results.json` ตัวเลขทุกตัวในเนื้อความและตารางถูกเติมผ่าน placeholder ไม่มีตัวเลขที่พิมพ์ด้วยมือ
> โค้ดหลักคือ `M11_OH10_subluminal_cuscuton_escape_audit.py` และโมดูลช่วย `M11_b2_gf_reductions.py` (การลดรูป B2/GF แบบ exact)
> ตารางทั้งหมดอยู่ใน `results/M11_tables.md` และ log อยู่ใน `results/M11_log.txt` (มีเวลาของแต่ละขั้น เช่น $\Lambda_{\rm sc}$ กริด 2× ใช้ 3889 s และ plug-in ใช้ 638 / 655 s ต่อค่า $E_B$) รันบน 4 cores และบางส่วนรันขนานกันแล้วรวมผล (ดูบรรทัด `--- merged` ใน log)

---

## 0. คำตัดสินผู้บริหาร (Executive verdict)

**SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling kappa(phi_c)(Phi - Phibar(phi_c))^2) passes every criterion; strict B1 and B2[f(phi_c)] are NO-GO theorems**

| เกณฑ์ตัดสินของ spec | ผล |
|:---|:---|
| $0<c_s^2(t,k)\le1$ ทุก $(t,k)$ | กริด 8001×121 และ 16001×241: $\min c_s^2$ = 0.09706 / 0.09706; $\min(1-c_s^2)$ จาก closed form ที่ไม่มี cancellation = **2.604e-44 / 2.604e-44 > 0 ทุกจุด**; สัดส่วน $c_s^2\ge1$ = **0.0% / 0.0%** |
| $G_S>0$, $F_S>0$ | $\min G_S$ = 2.689488 (2.689480), $\min F_S$ = 0.679433 (0.679433) |
| 0 extra scalar DOF | ใช่: $\phi_c$ เป็น cuscuton (ไม่มี $\dot\pi^2$), เทอมใหม่ไม่มีอนุพันธ์ของ $\phi_c$; constraint $(\alpha,\psi,\pi)$ เป็น algebraic ทุกอันดับ |
| ไม่มี γ-crossing ($\hat\Delta>0$) | $\min\hat\Delta/\mu^2$ = 0.6332 > 0 |
| $c_T^2\equiv1$, $\alpha_H+2\beta_1\equiv0$ | เทอมใหม่เป็นฟังก์ชันของ $(\Phi,X_\Phi,\phi_c)$ เท่านั้น ทำให้ tensor action = Einstein–Hilbert ทุกอันดับ |
| S3/S4 regular (ไม่จูน) | principal part สัมพัทธ์สูงสุด S3: 9.6e-47, S4: 4.5e-46 ที่ $t=0$ และ $\dot H=0$ ทั้งสองจุด |
| minimal matter regular | REGULAR |
| $E_B$ window | $E_{B,\max}^{(3)}$ = 1.2378e+16 GeV, $E_{B,\max}^{(4)}$ = 1.3172e+16 GeV (M10: 9.9012e+15 / 1.1350e+16 GeV; อัตราส่วน 1.250 / 1.161) |
| $f_{\rm NL}^{\rm equil}$ เทียบ Planck $-26\pm47$ | $f_\infty$ = -1.9755 ($z$ = +0.51) |
| plug-in 20 วัฏจักร + stress 0.3 | constraint สูงสุด DOP853 3.4e-12 / Radau 6.8e-14 ($E_B=10^{15}$); $\dot\phi_c\in[0.958872,1.023679]$; ตัวส่วนนาฬิกาเปลี่ยนเครื่องหมาย: ไม่มี |

เกณฑ์ที่ผ่าน: 12/12 (subluminal = PASS, ghost_free = PASS, gradient_stable = PASS, positive_cs2 = PASS, no_gamma_crossing = PASS, zero_extra_dof = PASS, cT_one = PASS, S3_S4_regular = PASS, matter_regular = PASS, fNL_planck = PASS, plugin = PASS, EB_window = PASS)
Scorecard 2026: PASS 40/52, FALSIFIED 4, PATHOLOGY 0, TENSION 0, CONDITIONAL 5, INFO 3
รายการที่ไม่ใช่ PASS: Regime A (dN = 0) (E_B = 1e+14) (FALSIFIED); Regime A (dN = 0) (E_B = 1e+15) (FALSIFIED); strict B1 (P_Phi(Phi, X_Phi) + standard cuscuton) (FALSIFIED); B2 with G4 = f(phi_c) (FALSIFIED)

**ข้อสรุปที่ต้องอ่านคู่กัน (zero sycophancy):**
1. **B1 ตามนิยามของ spec** (ekpyrotic $P_\Phi(\Phi,X_\Phi)$ บวก cuscuton มาตรฐาน) เป็น **NO-GO แบบทฤษฎีบท** ที่ $H=0$ เพราะ $c_s^2(\infty)\ge 1+2\sqrt2/3$ = 1.942809 ทุกครั้งที่ $c_s^2(0)\ge0$ สำหรับทุก $c_\Phi^2$ (หัวข้อ 2.2)
2. **B2 กับ $G_4=f(\phi_c)$** เป็น **NO-GO แบบทฤษฎีบท** ภาพใน Einstein frame อยู่ในตระกูล GF[B1] ที่มี $\tilde c_\Phi=1$ จึงได้ $c_s^2(\infty)=1+4\dot{\tilde H}/\tilde w>1$ ที่ $\tilde H=0$ ซึ่ง bounce ทุกตัวต้องผ่าน (หัวข้อ 2.3)
3. **B2 กับ $f_X\neq0$**: ภาพใน Einstein frame มี cross coupling $C_{110}\,y_c\,\delta X_\Phi$ พร้อมตัวชดเชย 0-DOF แบบ exact ผล: **TRADE-OFF BLOCKED**: สแกน 2568 จุด (background, $C_{110}$) ด้วย jets ตรรกยะแบบ exact ที่ 120 หลัก พบจุดที่ healthy ($G_S,F_S>0$ ที่ $q=10^{-12},1,10^{10}$) 368 จุด แต่ healthy และ subluminal พร้อมกัน **0** จุด; ค่าต่ำสุดของ $c_s^2(\infty,H\to0)$ ในจุด healthy = 2.015 (subluminal ได้ก็ต่อเมื่อมี ghost หรือ gradient instability) (§2.3)
4. **ทางหนีที่พบคือ B1+K** ($P_\Phi$ มี $c_\Phi^2<1$ ที่ bounce บวก coupling ศักย์ $-\tfrac{\kappa(\phi_c)}{2}(\Phi-\bar\Phi(\phi_c))^2$) ทางนี้**อยู่นอก B1 ตามตัวอักษร** เพราะ $P$ ขึ้นกับ $\phi_c$ ด้วย แต่ยังอยู่ในตระกูล 0-DOF เดียวกัน และทฤษฎีบททั่วไป (หัวข้อ 2.4) แสดงว่า coupling ไม่เปลี่ยน $c_s^2(\infty)$ แต่จำเป็นต่อ IR ($F_S(k\to0)>0$)
5. **$c_\pi=\infty$ ยังคงอยู่** cuscuton เป็นโหมด elliptic (instantaneous constraint) ไม่มี $\pi$ ที่แพร่กระจาย ทุก pathway รวมทั้ง B1+K ไม่เปลี่ยนข้อนี้ (หัวข้อ 2.5)

---

## 1. นิยามและอนุสัญญา

Signature $(-,+,+,+)$, $X\equiv g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi<0$ (timelike), $t_B=1$, $M_{\rm Pl,red}=1$, $\mu=M/H_B=(\sqrt3/2)(M/E_B)^2$
ใช้ gauge Φ-comoving ($\delta\Phi=0$, $\phi_c=t+\pi$) สำหรับ B1/B1+K และ $\phi_c$-unitary ($\phi_c=t$, $X_c=-1/N^2$, $\delta\Phi=\chi$) สำหรับ B2/GF

**B1+K action (covariant):**
$$S=\int d^4x\sqrt{-g}\Big[\tfrac{R}{2}-\mu^2(\phi_c)\sqrt{-X_c}-V_c(\phi_c)-\tfrac{X_\Phi}{2}-V_{\rm ek}(\Phi)+\tfrac{\beta(\Phi)}{2}\big(X_\Phi+\Psi(\Phi)\big)^2-\tfrac{\kappa(\phi_c)}{2}\big(\Phi-\bar\Phi(\phi_c)\big)^2\Big]$$
โดย $\Psi=\dot{\bar\Phi}^2$ ตาม background, $\beta=(1/c_\Phi^2-1)/(4\dot{\bar\Phi}^2)\ge0$, $\kappa=-\mathcal K/\dot{\bar\Phi}^2$ และ $\mathcal K\equiv P_{\phi\phi}$
เทอมใหม่ทั้งสองเป็นกำลังสองของปริมาณที่เป็นศูนย์บน background จึงทำให้ background = M10 ทุกประการ (first variations ทั้งหมดเป็นศูนย์ ดูตาราง PROF)
Profile ที่ใช้: $c_\Phi^2(t)=1-(1-c_{\min})e^{-(t/\tau_c)^2}$, $\mathcal K(t)=K_0e^{-(t/\tau_k)^2}$ บริเวณ CMB และ $t_0$ จึงเป็น canonical ekpyrosis / GR
**เครื่องหมายของ $\kappa$:** การหนีใน IR ต้องใช้ $\mathcal K>0$ ซึ่งหมายถึง $\kappa<0$ ศักย์ $V_{\rm int}=\tfrac{\kappa}{2}(\Phi-\bar\Phi(\phi_c))^2$ จึงเป็นลบในทิศ $\Phi-\bar\Phi(\phi_c)$ แต่ทิศนี้**ไม่ใช่ DOF ที่มีพลวัต** เพราะ $\phi_c$ เป็น cuscuton ($\phi_c$ ถูกกำหนดโดย constraint ทันที) จึงไม่มี tachyon ส่วนโหมดพลวัตเดียวมี $G_S,F_S>0$ ทุก $(t,k)$ (Part 2) ใน plug-in branch ทางกายภาพของนาฬิกามี $\partial C/\partial\phi_c<0$ ตลอด (ไม่มี fold, §5.4)
เทอมศักย์ไม่ส่งผลต่อ forward amplitude ระดับ $s^2$ เงื่อนไข positivity จึงถูกกำหนดโดย $P_{XX}=\beta\ge0$ เท่านั้น

---

## 2. Part 1 — การคัดกรองเชิงสัญลักษณ์ (exact, SymPy residual = 0)

### 2.1 เครื่องหมาย k-essence และ positivity ของ Adams et al.
| ปริมาณ (SymPy, $(-,+,+,+)$, $X<0$) | ผล | หมายเหตุ |
|:---|:---|:---|
| $\rho$, $p$ (minisuperspace $L=Na^3P(-\dot\Phi^2/N^2)$) | $2\,X\,P_X - P$, $P$ | |
| $\rho+p$ | $2XP_X$ | spec เขียน $-2XP_X$: **เครื่องหมายผิด** ใน signature นี้ |
| สัมประสิทธิ์จลน์ / gradient ของ $\delta\Phi$ | $A$ = $-P_X + 2\,P_{XX}\,\dot\Phi^2$, $B$ = $-P_X$ | ghost-free $\Leftrightarrow A>0$ |
| $c_\Phi^2$ | $P_X/(P_X - 2\,P_{XX}\,\dot\Phi^2)$ | $c_\Phi^2-1$ = $2\,P_{XX}\,\dot\Phi^2/(P_X - 2\,P_{XX}\,\dot\Phi^2)$ |
| forward amplitude ของ $c_2X^2$ | $4\,c_2\,s^2$ | positivity (Adams et al. 2006) $\Leftrightarrow c_2=P_{XX}(0)/2>0$ |
| สรุป | P_XX > 0 <=> c_Phi^2 < 1 (given P_X < 0, X < 0) | เครื่องหมายเดียวกับ subluminality |

ภายใต้ $P_X<0$ และ $X<0$ จะได้ $c_\Phi^2\le1\Leftrightarrow P_{XX}\ge0$ และ positivity ของ forward amplitude ก็ต้องการ $P_{XX}(0)>0$ เช่นกัน **subluminality และ positivity จึงชี้ทิศเดียวกัน** ดังนั้น B1+K ($\beta=P_{XX}\ge0$) สอดคล้องกับเงื่อนไข UV-completion แบบ Adams

### 2.2 ทฤษฎีบท B1 และหน้าต่างของ B1+K (ที่ $H=0$)
| ปริมาณที่ $H=0$ | B1 (P_Φ(Φ,X_Φ) + cuscuton มาตรฐาน) | B1+K (+ $\mathcal K=P_{\phi\phi}$, $P_{\phi X}=0$) |
|:---|:---|:---|
| $c_s^2(k\to\infty)$ | $c_\Phi^2\,(4\,\dot H + w)/w$ | $c_\Phi^2\,(4\,\dot H + w)/w$ (ไม่ขึ้นกับ coupling) |
| $c_s^2(k\to0)$ | $-(-6\,\dot H\,c_\Phi^2 + 2\,\dot H + w)/(3\,w)$ | ขึ้นกับ $\mathcal K$ |
| $F_S(k\to0)>0$ | — | $\mathcal K>$ $w\,(2\,\dot H + w)\,(-6\,\dot H\,c_\Phi^2 + 2\,\dot H + w)/(4\,\dot H\,c_\Phi^2)$ |
| $G_S(k\to0)>0$ | — | $\mathcal K>$ $-3\,w\,(2\,\dot H + w)/2$ |
| $c_s^2(\infty)\le1$ | เป็นไปไม่ได้เมื่อ $c_s^2(0)\ge0$ | $c_\Phi^2\le$ $w/(4\,\dot H + w)$ |
| ในตัวแปร $(\mu^2,\dot H)$ ($w=\mu^2-2\dot H$) | $c_s^2(\infty)$ = $-c_\Phi^2\,(2\,\dot H + \mu^2)/(2\,\dot H - \mu^2)$, $c_s^2(0)$ = $-(6\,\dot H\,c_\Phi^2 - \mu^2)/(3\,(2\,\dot H - \mu^2))$; ขอบล่างที่ $\mu^2/\dot H=2+2\sqrt2$ | $c_\Phi^2\le$ $-(2\,\dot H - \mu^2)/(2\,\dot H + \mu^2)$; $\mathcal K>$ $\mu^2\,(2\,\dot H - \mu^2)\,(6\,\dot H\,c_\Phi^2 - \mu^2)/(4\,\dot H\,c_\Phi^2)$ |
| identity (SymPy, residual 0) | $c_{UV} = 1 + (w^2 + 8 \dot H^2)/(6 \dot H w) + c_{IR} (w + 4 \dot H)/(2 \dot H)$ | — |
| ขอบล่าง (AM–GM, `sp.minimum`) | $c_s^2(\infty)\ge1+2\sqrt2/3$ = **1.942809** ที่ $w=2.828427\dot H$ | หนีได้ |

**ทฤษฎีบท (B1 no-go):** ที่ $H=0$ ได้ $c_s^2(\infty)=c_\Phi^2(w+4\dot H)/w$ และ $c_s^2(0)=(6c_\Phi^2\dot H-\mu^2)/(3w)$ เมื่อกำจัด $c_\Phi^2$ ออกจะได้ identity
$$c_s^2(\infty)=1+\frac{w^2+8\dot H^2}{6\dot Hw}+c_s^2(0)\frac{w+4\dot H}{2\dot H}$$
ดังนั้น $c_s^2(0)\ge0\Rightarrow c_s^2(\infty)\ge 1+2\sqrt2/3$ (= 1.942809) สำหรับทุก $c_\Phi^2$ และทุก $w=\rho+p>0$ ผลคือ B1 ตามนิยามแก้ superluminality ไม่ได้ ทำได้แค่ย้ายปัญหาไป IR

**ทางหนี (B1+K):** coupling ไม่เปลี่ยน $c_s^2(\infty)$ = $c_\Phi^2\,(4\,\dot H + w)/w$ แต่ทำให้ $F_S(k\to0)>0$ ได้ เมื่อ $\mathcal K>$ $w\,(2\,\dot H + w)\,(-6\,\dot H\,c_\Phi^2 + 2\,\dot H + w)/(4\,\dot H\,c_\Phi^2)$ หน้าต่างคือ $c_\Phi^2\le$ $w/(4\,\dot H + w)$ ร่วมกับ $\mathcal K$ ตามเงื่อนไขข้างต้น ($G_S(0)>0$ ต้องการ $\mathcal K>$ $-3\,w\,(2\,\dot H + w)/2$ ซึ่งผ่านอัตโนมัติเมื่อ $\mathcal K\ge0$)

### 2.3 B2 และตระกูลทั่วไป GF
| ปริมาณ | ผลที่แน่นอน (SymPy) | หมายเหตุ |
|:---|:---|:---|
| DHOST degeneracy ของ $(\dot\alpha,\dot\zeta)$ | $K_{\alpha\alpha}K_{\zeta\zeta}-K_{\alpha\zeta}^2=0$, $\beta$ = $-f_1/f_0$ | $\zeta=\tilde\zeta+\beta\alpha$ |
| det kernel $(\alpha,\psi)$ (unitary gauge) | $-k^4\Theta^2/f_0^2$ (residual 0: True) | $\Theta=a[2f_0(f_0+f_1)H+(f_0-2f_1)\dot f_0-f_0q_1]$ |
| $\Theta$ เมื่อ $f_1=q_1=0$ | $2af_0^2\tilde H$, $\tilde H\sqrt{2f_0}=H+\dot f_0/(2f_0)$ | Hubble ใน Einstein frame (residual 0) |
| เงื่อนไข 0-DOF ($\det K=0\;\forall k$), กรณี G4phi | $P_{yy}=p_2^*$ (ยาว 350 อักขระ; ดู JSON) | rank-1 ของ $(\dot{\tilde\zeta},\dot\chi)$ ยืนยันแล้ว |
| เงื่อนไข 0-DOF ($\det K=0\;\forall k$), กรณี fX_noQ | $P_{yy}=p_2^*$ (ยาว 926 อักขระ; ดู JSON) | rank-1 ของ $(\dot{\tilde\zeta},\dot\chi)$ ยืนยันแล้ว |
| เงื่อนไข 0-DOF ($\det K=0\;\forall k$), กรณี full | $P_{yy}=p_2^*$ (ยาว 1312 อักขระ; ดู JSON) | rank-1 ของ $(\dot{\tilde\zeta},\dot\chi)$ ยืนยันแล้ว |
| GF[B1canon]: $c_s^2(k\to\infty, H\to0)$ | $(4\,\dot H + \dot\Phi^2)/\dot\Phi^2$ | standard cuscuton + canonical Phi (M10 C1 check) |
| GF[B1]: $c_s^2(k\to\infty, H\to0)$ | $(2\,\dot H - \dot\Phi^2\,P_X)/(\dot\Phi^2\,(2\,\dot\Phi^2\,P_{XX} - P_X))$ | P_c(phi_c, X_c) + P_Phi(phi_c, Phi, X_Phi): no X_c-Phi cross couplings, no braiding (contains B1, B1+K and the Einstein frame of B2 with f = f(phi_c)) |
| GF[crosslite] | not run (exceeds the session budget; see report) | |
| B2 ($f_X\neq0$): Einstein-frame image, cross coupling $C_{110}y_c\delta X_\Phi$ + compensator | $\det K=0$, $\lambda$ = $4\,C110\,\dot a/((4\,C110 + 1)\,a)$; healthy 368/2568, healthy+subluminal **0**, $\min c_s^2(\infty)$ (healthy) = 2.015 | **TRADE-OFF BLOCKED** (exact jets, 120 หลัก) |
| &nbsp;&nbsp;background 1: $\dot\Phi$ = 4/7, $\dot H$ = 1/16 | healthy 31/642, $\min c_s^2(\infty)$ = 2.0151, healthy+subluminal 0 | |
| &nbsp;&nbsp;background 2: $\dot\Phi$ = 2/3, $\dot H$ = 9/10 | healthy 154/642, $\min c_s^2(\infty)$ = 3.0317, healthy+subluminal 0 | |
| &nbsp;&nbsp;background 3: $\dot\Phi$ = 5/7, $\dot H$ = 1/4 | healthy 87/642, $\min c_s^2(\infty)$ = 2.0879, healthy+subluminal 0 | |
| &nbsp;&nbsp;background 4: $\dot\Phi$ = 1, $\dot H$ = 9/14 | healthy 96/642, $\min c_s^2(\infty)$ = 2.1647, healthy+subluminal 0 | |
| ทฤษฎีบททั่วไป GF[B1] | c_s^2(UV, H -> 0) = c_Phi^2 (1 + 4 Hdot/w), w = rho + p of Phi = -2 PH^2 P_X, c_Phi^2 = P_X/(P_X + 2X P_XX) | ยืนยัน: True |
| B2 กับ $f=f(\phi_c)$ | conformal image (g~ = 2 f g): c_Phi~ = 1 (P~ linear in X~_Phi) => c_s^2(UV, H~ = 0) = 1 + 4 Hdot~/w~ > 1 | **FALSIFIED** |

$\Theta$ = $a[2f_0(f_0+f_1)H+(f_0-2f_1)\dot f_0-f_0q_1]$ คือ "γ-crossing" ของ unitary gauge (det ของ $(\alpha,\psi)$ เป็น $-k^4\Theta^2/f_0^2$) และเท่ากับ $2af_0^2\tilde H$ ไกลจาก bounce จะได้ $f_0\to1/2$ และ $\Theta\propto H$ ดังนั้น **ทุก bounce ต้องผ่าน $\Theta=0$** (คือ Einstein-frame bounce) ซึ่งเป็นจุดที่ทฤษฎีบท UV ใช้บังคับ
กรณี $f=f(\phi_c)$ การแปลง conformal $\tilde g=2fg$ ส่ง B2 ไปเป็น GF[B1] ที่มี $\tilde P$ เป็นเชิงเส้นใน $\tilde X_\Phi$ ($\tilde c_\Phi=1$) และ $c_s^2$ ไม่แปรผันภายใต้การแปลงนี้ (light cone เดิม)
กรณี $f_X\neq0$ ปัจจัย conformal ขึ้นกับ $X_c$ ภาพใน Einstein frame จึงมี cross coupling $\tilde P\supset C_{110}\,y_c\,\delta X_\Phi$ ($y_c=1+X_c$) และเงื่อนไข 0-DOF แบบ exact (GF[crosslite]: $\Delta c_{200}=4C_{110}^2\dot\Phi^2$) เมื่อตรวจใน gauge Φ-comoving ได้ $\det K=0$ ตรงๆ (0-DOF ยืนยัน) แต่การกำจัด $\pi$ แบบสัญลักษณ์เต็มรูปใช้หน่วยความจำ/เวลาเกินงบ จึงประเมิน $G_S,F_S$ แบบ exact บน background jets ตรรกยะที่ 120 หลัก (ตรวจความถูกต้อง: $C_{110}=0$ ให้ $1+4\dot H/\dot\Phi^2$ ตรงทุกหลัก) ผล: **TRADE-OFF BLOCKED**: สแกน 2568 จุด (background, $C_{110}$) ด้วย jets ตรรกยะแบบ exact ที่ 120 หลัก พบจุดที่ healthy ($G_S,F_S>0$ ที่ $q=10^{-12},1,10^{10}$) 368 จุด แต่ healthy และ subluminal พร้อมกัน **0** จุด; ค่าต่ำสุดของ $c_s^2(\infty,H\to0)$ ในจุด healthy = 2.015 (subluminal ได้ก็ต่อเมื่อมี ghost หรือ gradient instability) ซึ่งเป็น trade-off แบบเดียวกับทฤษฎีบท B1 คือเมื่อ IR เสถียร UV จะ $\gtrsim2$

### 2.4 ทฤษฎีบททั่วไป (Generalized Subluminal Cuscuton Theorem)
สำหรับทุกทฤษฎีในตระกูล GF[B1] คือ GR + $\phi_c$ แบบ 0-DOF ที่มี $P_c(\phi_c,X_c)$ บวก $P_\Phi(\phi_c,\Phi,X_\Phi)$ ไม่มี cross coupling $X_cX_\Phi$, $X_c\Phi$ และไม่มี braiding จะได้ (exact leading terms ของ $H\to0$) $c_s^2(k\to\infty,H\to0)$ = $(2\,\dot H - \dot\Phi^2\,P_X)/(\dot\Phi^2\,(2\,\dot\Phi^2\,P_{XX} - P_X))$ ซึ่งเท่ากับ
$$c_s^2(k\to\infty,H\to0)=c_\Phi^2\Big(1+\frac{4\dot H}{w}\Big),\qquad w=\rho_\Phi+p_\Phi=2X_\Phi P_X$$
(กรณีตรวจ M10 C1 คือ GF[B1canon] = $(4\,\dot H + \dot\Phi^2)/\dot\Phi^2$)
ผลที่ตามมาคือ subluminality ที่ bounce เกิดได้ **ก็ต่อเมื่อ** $c_\Phi^2\le w/(w+4\dot H)<1$ ซึ่งหมายถึงต้องมี $P_{XX}>0$ (เครื่องหมาย Adams) และ coupling ใดๆ กับ $\phi_c$ ไม่ช่วยใน UV ทฤษฎีบทนี้รวม B1 (no-go เพราะ IR) และ B2[$f(\phi_c)$] (no-go เพราะ $\tilde c_\Phi=1$) ไว้ด้วยกัน และชี้ว่าทางรอดเดียวในตระกูลนี้คือ $c_\Phi^2<1$ ร่วมกับ IR-coupling ซึ่งก็คือ B1+K

### 2.5 $c_\pi=\infty$ (ตรงไปตรงมา)
cuscuton ไม่มีพจน์ $\dot\pi^2$ สมการของ $\pi$ จึงเป็น constraint แบบ elliptic ที่ตอบสนองทันที ไม่ได้ "แพร่" ด้วยความเร็วจำกัด สิ่งที่วัดได้คือ $c_s^2$ ของโหมดพลวัตเดียว ($\zeta$ หรือ $Z$) ซึ่งในงานนี้คุมให้ $\le1$ แล้ว แต่ instantaneous constraint ยังคงอยู่ในทุก pathway การตีความเชิง causality (เช่น Afshordi et al.: ไม่มีการส่งข้อมูลเพราะไม่มีโหมดอิสระ) เป็นข้อสมมติทางกายภาพ ไม่ได้มาจากการคำนวณ

### 2.6 covariant → ADM (40 หลัก)
| $t$ | C1 part: $\lvert\sqrt{-g}L_{\rm cov}-L_{\rm ADM}-\partial_\mu J^\mu\rvert$ | new terms: $\lvert\sqrt{-g}L_{\rm new}-L^{\rm ADM}_{\rm new}\rvert$ | $\sqrt{-g}L_{\rm new}$ |
|:---:|:---:|:---:|:---:|
| +0.370 | 4.6e-41 | **0.0e+00** | +0.03375987 |
| -1.200 | 1.4e-40 | **1.8e-43** | +0.00210464 |
| +0.050 | 2.3e-41 | **0.0e+00** | +0.02130094 |
| -0.574 | 6.9e-41 | **7.2e-43** | +0.01235752 |

residual ของ C1 = 1.4e-40 และของเทอมใหม่ = 7.2e-43

---

## 3. Part 2 — background และ (t, k) scan

| $t/t_B$ | Friedmann | Raychaudhuri | cuscuton constraint | Φ-EOM | $\dot H$ | $\dot\Phi^2$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| -15.000000 | 0.0e+00 | 1.0e-41 | 0.0e+00 | 0.0e+00 | -0.00056 | 0.00111 |
| -3.000000 | 4.7e-42 | 0.0e+00 | 0.0e+00 | 0.0e+00 | -0.03780 | 0.07561 |
| -0.996945 | 4.5e-42 | 9.0e-42 | 0.0e+00 | 9.9e-42 | +0.00000 | 0.31765 |
| -0.300000 | 1.1e-42 | 4.4e-42 | 0.0e+00 | 3.5e-41 | +0.25514 | 0.79321 |
| +0.000000 | 0.0e+00 | 3.8e-42 | 0.0e+00 | 0.0e+00 | +0.33326 | 0.83347 |
| +0.300000 | 1.7e-42 | 4.4e-42 | 0.0e+00 | 1.2e-41 | +0.25530 | 0.79235 |
| +1.000057 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 9.9e-42 | +0.00000 | 0.31415 |
| +3.000000 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 5.2e-42 | -0.02667 | 0.05333 |
| +15.000000 | 0.0e+00 | 7.6e-42 | 0.0e+00 | 1.8e-41 | -0.00148 | 0.00296 |

background residual สูงสุดคือ 3.5e-41 (รวม $t=0$ และ $\dot H=0$ ที่ $t$ = -0.996944881, 1.0000567447)

| ปริมาณ | ค่า | หมายเหตุ |
|:---|:---:|:---|
| $c_\Phi^2(t)$ | 1 - (1 - c_min) exp(-(t/tau_c)^2) | $c_{\min}$ = 0.3, $\tau_c$ = 2 |
| $\mathcal K(t)=P_{\phi\phi}$ | K0 exp(-(t/tau_k)^2) | $K_0$ = 6, $\tau_k$ = 1.5 |
| $\beta=P_{XX}$ บน $[-40,40]$ | [0.0e+00, 1.3455] | $\ge0$: เครื่องหมาย Adams |
| $\min c_\Phi^2$ | 0.3000 | ที่ $t=0$ |
| $\mathcal K$ min / max | 8.8e-309 / 6.000 | $\ge 0$ |
| first variations ของเทอมใหม่บน background | N: 0, a: 0, Phi: 0, Phidot: 0, phic: 0, phicdot: 0 | background = M10 ทุกประการ |

| grid ($t\times k$) | $\min G_S$ | $\min F_S$ | $\min c_s^2$ ($t$, $k$) | $\max c_s^2$ ($t$, $k$) | $\max_{\lvert t\rvert\le6}c_s^2$ | สัดส่วน $c_s^2>1$ | $\min\hat\Delta/\mu^2$ | จุด GR-tail ($\lvert c_s^2-1\rvert<10^{-15}$) | $\min(1-c_s^2)$ ที่ 50 หลัก |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 8001×121 | 2.689488 | 0.679433 | 0.09706 (+0.00, 1.0e-04) | **1.000000000000000** (-19.58, 1.0e-04) | 0.999914 | **9.1%** | 0.6332 | 402204 | 2.60405309 (400 จุด) |
| 16001×241 | 2.689480 | 0.679433 | 0.09706 (+0.00, 1.0e-04) | **1.000000000000000** (-19.98, 1.0e-04) | 0.999914 | **8.8%** | 0.6332 | 1601686 | 2.60405309 (400 จุด) |

| grid | $\min(1-c_s^2)$ (closed form, ทุกจุด) | ที่ $(t,k)$ | จำนวนจุดที่ $c_s^2\ge1$ | long double เทียบ 50 หลัก (max rel) | $\max(1-c_s^2)$ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 8001×121 | **2.6041e-44** | (-20.00, 1.0e-04) | **0** | 6.1e-15 (225 จุด) | 0.90294 |
| 16001×241 | **2.6041e-44** | (-20.00, 1.0e-04) | **0** | 1.5e-14 (225 จุด) | 0.90294 |

**ความแม่นยำในช่วง GR tail (ตรงไปตรงมา):** ถ้าคำนวณ $F_S/G_S$ ตรงๆ ด้วย long double จะได้ $c_s^2-1\le$ 2.2e-19 (≈ 2 ulp) ที่ 9.1% ของจุด ทั้งหมดอยู่ใน GR tail ($\lvert t\rvert\gtrsim8$) ซึ่งแยก $c_s^2$ จาก 1 ไม่ได้ จึงเป็น round-off ไม่ใช่ฟิสิกส์
เพื่อตัดสินอย่างเคร่งครัด จึงหาค่า $1-c_s^2=(G_S-F_S)/G_S$ เป็น closed form เดียว (SymPy) แทน $c_\Phi^2=1-x$ ด้วย $x=(1-c_{\min})e^{-(t/\tau_c)^2}$ ที่คำนวณตรง ทำให้ทุกพจน์มีปัจจัยเล็ก ($x$, $\mathcal K$, $\mu^2$) ของตัวเอง ผลบนทุกจุดของทั้งสองกริดคือ $\min(1-c_s^2)$ = 2.604e-44 / 2.604e-44 > 0 และจำนวนจุดที่ $c_s^2\ge1$ = 0
ค่า long double เทียบกับ 50 หลักต่างกัน ≤ 6.1e-15
การตรวจแยกที่ 50 หลักบนจุดที่ยังแยกไม่ได้ (402204 จุด, สุ่ม 400) ให้ $\min(1-c_s^2)$ = 2.60405309 และ $(1-c_s^2)/(1-c_\Phi^2)\in$ [0.99999995, 1.00000005] ความเบี่ยงจาก 1 จึงมาจาก $c_\Phi^2<1$ ทั้งหมด
**ความทนทานของหน้าต่าง:** 34/108 configurations ของ $(c_{\min},\tau_c,K_0,\tau_k)$ ผ่านทุกเกณฑ์ (ตาราง WIN ใน `results/M11_tables.md`) จึงไม่ใช่การจูนจุดเดียว

---

## 4. Part 3 — S3/S4, FD แบบ covariant 50 หลัก, regularity, Ward, $\Lambda_{\rm sc}$

| อันดับ | configuration | time nodes × spatial | $h$ | FD covariant ($h$) | FD ($h/2$) | Richardson | สูตร SymPy | rel. ($h$) | rel. (Richardson) |
|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $S^{(2)}$ | หนึ่งโหมด $k=1$ | 192 × 3² | 1e-06 | 35.063982196218419 | 35.063982192811126 | 35.063982191675362 | 35.063982191675362 | 1.3e-10 | **1.5e-20** |
| $S^{(3)}$ | สามเหลี่ยม (1,0,0),(0,1,0),(−1,−1,0) | 192 × 5² | 1e-06 | -362.9099240990534 | -362.9099257415683 | -362.9099262890733 | -362.9099262890733 | 6.0e-09 | **5.5e-17** |
| $S^{(4)}$ | quadrilateral Q1 + ฟิลด์ constraint ชั้นสอง | 192 × 5² | 1e-06 | 92468.725659518063 | 92468.724300509375 | 92468.723847506479 | 92468.723847506507 | 2.0e-08 | **3.0e-16** |
| $S^{(4)}$ | Q1, time nodes ×2 | 384 × 5² | 1e-06 | 92468.725659518063 | 92468.724300509375 | 92468.723847506479 | 92468.723847506507 | 2.0e-08 | **3.0e-16** |

| จุด | vertex | $\lvert V\rvert$ scale | principal part สูงสุด (ลำดับ 1..6) | สัมพัทธ์ | local slope ต่ำสุด (1 = analytic) |
|:---|:---:|:---:|:---:|:---:|:---:|
| t=0 ($t$ = 0.0) | S3 | 1.02e+01 | 1.9e-51 | 1.8e-52 | +1.000 |
| Hdot=0 (-) ($t$ = -0.996944881) | S3 | 1.34e+03 | 1.3e-43 | 9.6e-47 | +1.000 |
| Hdot=0 (+) ($t$ = 1.0000567447) | S3 | 1.30e+03 | 1.1e-43 | 8.7e-47 | +1.000 |
| t=0 ($t$ = 0.0) | S4 (Q1) | 1.50e+04 | 2.1e-48 | 1.4e-52 | +0.999 |
| Hdot=0 (-) ($t$ = -0.996944881) | S4 (Q1) | 1.04e+05 | 4.6e-41 | 4.5e-46 | +1.000 |
| Hdot=0 (+) ($t$ = 1.0000567447) | S4 (Q1) | 1.02e+05 | 3.6e-41 | 3.5e-46 | +1.000 |
| t=0 | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 4.3e-24 | — |
| Hdot=0 (-) | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 1.3e-48 | — |
| Hdot=0 (+) | $\alpha,\psi,\pi$ coefficients, GM, OM ($k=1$) | — | — | 1.1e-48 | — |

| $t$ | $3c_0$ | $\dot c_1$ | $\ddot c_2$ | $\lvert3c_0-\dot c_1+\ddot c_2\rvert/\max$ |
|:---:|:---:|:---:|:---:|:---:|
| -5.00 | 7.9631e+00 | 7.9631e+00 | -4.2221e-24 | 2.2e-11 |
| -1.00 | -1.8910e+01 | -3.1081e+02 | -2.9190e+02 | 4.0e-10 |
| -0.30 | -4.7420e+01 | 2.1416e+01 | 6.8836e+01 | 3.3e-10 |
| +0.00 | -5.3989e+01 | -4.7530e+01 | 6.4582e+00 | 2.2e-10 |
| +0.40 | -4.3221e+01 | 8.9474e+01 | 1.3270e+02 | 1.5e-10 |
| +1.00 | -1.9093e+01 | -3.1159e+02 | -2.9250e+02 | 4.0e-10 |
| +3.00 | -1.7076e+00 | -1.7076e+00 | -7.4911e-07 | 1.7e-11 |

| $E_B$ [GeV] | $\mu=M/H_B$ | $H_B$ [GeV] | $\min_{\lvert t\rvert\le2}\Lambda^{(3)}/H_B$ (t) | $\min\Lambda^{(4)}/H_B$ (t) | $\Lambda^{(3)}(0)/H_B$ | $\Lambda_{\min}$ [GeV] | $T_b/\Lambda_{\min}$ | $\ge10H_B$ | นอก bounce $\Lambda\ge10\lvert H\rvert$ | $E_{\rm IR}/H_B$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+11 | 5.14e+14 | 4.74e+03 | 3518.542 (+2.00) | 5736.624 (+0.00) | 10873.95 | 1.67e+07 | 2.46e+03 | PASS | PASS | 1.1e-16 |
| 1e+12 | 5.14e+12 | 4.74e+05 | 1112.661 (+2.00) | 1814.080 (+0.00) | 3438.65 | 5.28e+08 | 779 | PASS | PASS | 1.1e-14 |
| 1e+13 | 5.14e+10 | 4.74e+07 | 351.854 (+2.00) | 573.663 (+0.00) | 1087.40 | 1.67e+10 | 246 | PASS | PASS | 1.1e-12 |
| 1e+14 | 5.14e+08 | 4.74e+09 | 111.266 (+2.00) | 162.608 (+2.00) | 343.86 | 5.28e+11 | 77.9 | PASS | PASS | 1.1e-10 |
| 1e+15 | 5.14e+06 | 4.74e+11 | 35.185 (+2.00) | 43.623 (+2.00) | 108.74 | 1.67e+13 | 24.6 | PASS | PASS | 1.1e-08 |
| 1e+16 | 5.14e+04 | 4.74e+13 | 11.126 (+2.00) | 11.704 (+2.00) | 34.39 | 5.28e+14 | 7.79 | PASS | PASS | 1.1e-06 |
| 1e+17 | 5.14e+02 | 4.74e+15 | 3.516 (+2.00) | 3.146 (+2.00) | 10.87 | 1.49e+16 | 2.75 | **FAIL** | PASS | 1.1e-04 |

| ปริมาณ | grid 1× | grid 2× |
|:---|:---:|:---:|
| grid ($t\times E$) | 801×221 | 1601×441 |
| $E_{B,\max}^{(3)}$ [GeV] ($\min_{\lvert t\rvert\le2}\Lambda^{(3)}\ge10H_B$) | **1.2378e+16** | 1.2378e+16 |
| $E_{B,\max}^{(4)}$ [GeV] | **1.3172e+16** | 1.3172e+16 |
| นอก bounce ($\Lambda\ge10\lvert H(t)\rvert$): $E_{B,\max}^{(3)}$, $E_{B,\max}^{(4)}$ | 7.12e+17, 4.71e+17 | 7.02e+17, 4.66e+17 |
| ตามตัวอักษร $\min_{t\in[-20,20]}\Lambda\ge10H_B$: (3), (4) | 2.53e+14, 4.58e+14 | 2.53e+14, 4.58e+14 |
| slope IR / UV ของ $g_3(E)$ | -1.000 / +4.000 | -1.000 / +4.000 |
| slope IR / UV ของ $g_4(E)$ | +0.000 / +8.000 | +0.000 / +8.000 |
| $C_3^{\rm IR}$ ($g_3\to C_3/E$), $C_4^{\rm IR}$ ($g_4\to C_4$) | 5.7255e-02, 1.1476e-02 | 5.7255e-02, 1.1476e-02 |
| $C_3^{\rm UV}$ ($g_3\to C E^{4}$), $C_4^{\rm UV}$ ($g_4\to CE^8$) | 3.3511e+00, 2.2492e-01 | 3.3511e+00, 2.2492e-01 |

| $t/t_B$ | -20 | -10 | -5 | -2 | -1 | -0.5 | 0 | 0.5 | 1 | 2 | 5 | 10 | 20 |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\Lambda^{(3)}/H_B$ | 1.59 | 2.65 | 6.58 | 11.4 | 22.2 | 33.8 | 34.4 | 33.8 | 22.1 | 11.1 | 6.22 | 3.82 | 2.3 |
| $\Lambda^{(4)}/H_B$ | 1.72 | 2.79 | 6.3 | 11.9 | 20.4 | 27.2 | 18.2 | 27.2 | 20.4 | 11.7 | 6.77 | 4.25 | 2.62 |
| $10\lvert H\rvert/H_B$ | 0.0625 | 0.124 | 0.288 | 1.32 | 1.66 | 1.33 | 0 | 1.33 | 1.67 | 1.33 | 0.641 | 0.33 | 0.167 |

$E_{B,\max}$: B1+K ได้ 1.2378e+16 (cubic) / 1.3172e+16 (quartic) GeV บนกริด 1× และ 1.2378e+16 / 1.3172e+16 บนกริด 2× เทียบกับ M10 canonical cuscuton 9.9012e+15 / 1.1350e+16 GeV
นอก bounce ($\Lambda\ge10\lvert H\rvert$) ได้ 7.115e+17 / 4.710e+17 GeV และตามเงื่อนไขตามตัวอักษร $\min_{t\in[-20,20]}\Lambda\ge10H_B$ ได้ 2.534e+14 / 4.584e+14 GeV
$T_b/\Lambda_{\min}$ ที่ $E_B=10^{15}$ = 24.6

---

## 5. Part 4 — matter, $f_{\rm NL}$, transfers, plug-in

### 5.1 minimal matter ($C=1$; $w=1/3,\,1/15$; $k=1,\,0.01$)
| ของไหลทดสอบ | $k$ | จุด | $\Delta$ (DOP853) | $\Delta$ (Radau) | local order | $\lvert\Delta(t_*+10^{-6})-\Delta(t_*-10^{-6})\rvert$ | $\max_t\lvert\Delta\rvert$ | สถานะ |
|:---|:---:|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | t=0 | -1.16179314e+02 | -1.16179314e+02 | -2.9e-07 | 1.7e-05 | 2.03e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | Hdot=0 (-) | -8.58338006e+01 | -8.58338006e+01 | +3.8e-06 | 1.7e-04 | 2.03e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 1 | Hdot=0 (+) | -1.52613092e+02 | -1.52613092e+02 | +1.6e-06 | 1.3e-04 | 2.03e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | t=0 | +3.51304496e+01 | +3.51304496e+01 | +7.7e-07 | 1.4e-05 | 3.54e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | Hdot=0 (-) | -2.16210985e+01 | -2.16210985e+01 | -1.9e-05 | 2.1e-04 | 3.54e+02 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 1 | Hdot=0 (+) | +8.99069005e+01 | +8.99069005e+01 | +4.2e-06 | 1.9e-04 | 3.54e+02 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | t=0 | -1.33450043e-01 | -1.33450043e-01 | -2.6e-07 | 1.8e-08 | 2.71e-01 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | Hdot=0 (-) | -1.47427586e-01 | -1.47427586e-01 | +2.1e-08 | 1.6e-09 | 2.71e-01 | REGULAR |
| $P=Y^{2}$ ($w$ = 0.3333) | 0.01 | Hdot=0 (+) | -1.67113245e-01 | -1.67113245e-01 | +1.2e-06 | 1.1e-07 | 2.71e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | t=0 | -1.07030986e-01 | -1.07030986e-01 | -9.7e-06 | 5.3e-07 | 2.36e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | Hdot=0 (-) | -2.35563929e-01 | -2.35563929e-01 | +2.1e-07 | 2.5e-08 | 2.36e-01 | REGULAR |
| $P=Y^{8}$ ($w$ = 0.0667) | 0.01 | Hdot=0 (+) | +1.47809014e-02 | +1.47809014e-02 | -5.1e-06 | 3.9e-08 | 2.36e-01 | REGULAR |

| $k$ | $\max\lvert\Phi\rvert$ | $\max\lvert\Psi\rvert$ | $\max\lvert\Phi+\Psi\rvert$ (Weyl) | $\max\lvert\delta N\rvert$ | $\max\lvert\zeta\rvert$ | $\Phi,\Psi$ ที่ $t=0$ | $\Phi,\Psi$ ที่ $\dot H=0$ (+) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1 | 1.708e+00 | 1.708e+00 | 3.416e+00 | 7.303e+01 | 2.249e+00 | +8.2151e-01, +8.2151e-01 | +1.6605e+00, +1.6605e+00 |
| 0.01 | 4.256e+01 | 4.256e+01 | 8.512e+01 | 3.940e-02 | 1.000e+00 | -9.8667e-01, -9.8667e-01 | -4.2060e+01, -4.2060e+01 |

สถานะรวม: **REGULAR**; $\max\lvert\Phi+\Psi\rvert$ (Weyl) = 8.512e+01; source grid 2× เปลี่ยนค่า $\Delta(t=0)$ เพียง 2.3e-12; constraint coefficients ไม่มี pole (principal part สัมพัทธ์สูงสุด 4.3e-24 ซึ่งเกิดที่ $t=0$ จากการหารด้วย floor $10^{-30}$ ของสัมประสิทธิ์ที่เป็นศูนย์พอดีที่ $t=0$ คือ AL1, PS0, PI0; ค่าสัมบูรณ์ ~$10^{-54}$ เหมือน M10 ที่ได้ $2\times10^{-24}$)

### 5.2 absolute in-in $f_{\rm NL}$ (รวม boundary terms)
| รูปทรง | $\kappa=k/k_B$ | $t_e$=10 | $t_e$=20 | $t_e$=40 | boundary term (max) | rel. spread | $\hat P_\zeta(t_e=20)$ | $\max\lvert f\rvert\sqrt{A_s}$ |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| equilateral | 1 | +7.71609 | -357.755 | -850.156 | 5.3e-117 | 1.0e+00 | 2.951e-03 | 3.9e-02 |
| squeezed | 1 | -7.57949 | +35.8613 | +85.1059 | 5.3e-117 | 1.1e+00 | 2.951e-03 | 3.9e-03 |
| folded | 1 | -7.78929 | -78.1071 | -154.073 | 5.3e-117 | 9.5e-01 | 2.951e-03 | 7.1e-03 |
| equilateral | 0.003 | -1.32497 | -1.46074 | -1.57694 | 5.3e-117 | 1.6e-01 | 5.701e-09 | 7.2e-05 |
| squeezed | 0.003 | -1.55231 | -1.68956 | -1.80783 | 5.3e-117 | 1.4e-01 | 5.701e-09 | 8.3e-05 |
| folded | 0.003 | -2.69437 | -2.79021 | -2.86718 | 5.3e-117 | 6.0e-02 | 5.701e-09 | 1.3e-04 |

| $t_e$ | 10 | 20 | 40 | 80 | 160 | fit $f_\infty$ | Richardson (คู่สุดท้าย) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $f_{\rm NL}^{\rm equil}(\kappa=0.003)$ | -1.32497 | -1.46074 | -1.57694 | -1.67722 | -1.76232 | **-1.97549** | -1.96778 |

$f^{\rm equil}_\infty$ = -1.9755 อยู่ในกรอบ Planck $-26\pm47$ ($z$ = +0.51); $\max\lvert f_{\rm NL}\rvert\sqrt{A_s}$ = 3.9e-02; perturbativity ที่ $E_{B,\max}$ = 3.8e-03 ≪ 1
DOP853 vs Radau ต่างกัน 6.4e-12 และ quadrature 2× ต่างกัน 2.4e-07
ค่าที่ $\kappa=1$ (โหมดที่สเกล bounce ซึ่งกลับเข้า horizon หลัง bounce) ยังแกว่งหรือโตตาม $t_e$ จึงไม่ใช่ observable (M10 ก็เป็นเช่นเดียวกัน) ค่าที่เทียบกับ Planck คือโหมด super-horizon $\kappa=0.003$ (บนสเกล CMB $\kappa\sim10^{-50}$ ส่วนที่มาจาก bounce ยิ่งถูกกดลงอีก)

### 5.3 transfers
| ปริมาณ | ค่า | Radau | หมายเหตุ |
|:---|:---:|:---:|:---|
| $T_\zeta-1$ ($k$ = 0.001, $t$: −20 → +20) | -4.36e-04 | -4.36e-04 | $(T_\zeta-1)/k^2$ = -436.2; Wronskian 8.9e-16 |
| $T_\zeta-1$ ($k$ = 0.01, $t$: −20 → +20) | -4.35e-02 | -4.35e-02 | $(T_\zeta-1)/k^2$ = -434.6; Wronskian 1.1e-15 |
| $T_\zeta-1$ ($k$ = 0.1, $t$: −20 → +20) | -3.00e+00 | -3.00e+00 | $(T_\zeta-1)/k^2$ = -299.7; Wronskian 3.3e-14 |
| χ: $n_s$ ก่อน / หลัง bounce (เป้า 0.9743, κ = 1.654641) | 0.97430 / **0.97430** | 0.97430 | Wronskian 3.2e-04; $\nu^2$ = $64\,\kappa/49 + 25/196$ |
| χ: $n_s$ ก่อน / หลัง bounce (เป้า 0.9649, κ = 1.665546) | 0.96490 / **0.96490** | 0.96490 | Wronskian 8.3e-04; $\nu^2$ = $64\,\kappa/49 + 25/196$ |
| $f_{\rm NL}^{\rm local}$ (conversion C2, $r\to1$) | -1.2500 | — | $-5\,r/6 - 5/3 + 5/(4\,r)$ |
| $I_3=\int k^3n_k\,dk$ (60 / 120 จุด) | 3.00603491e-02 | — | 120 จุด: 3.00585779e-02 |
| $n_k$ ($k$ = 0.01) | 3.12845e+00 | 3.12845e+00 | rel 4.4e-10 |
| $n_k$ ($k$ = 0.3) | 6.12918e-01 | 6.12918e-01 | rel 8.0e-12 |
| $n_k$ ($k$ = 1) | 1.46606e-02 | 1.46606e-02 | rel 2.8e-11 |
| $n_k$ ($k$ = 3) | 1.21688e-06 | 1.21688e-06 | rel 7.3e-09 |

$T_\zeta-1$ = -4.362e-04, -4.346e-02, -2.997e+00 ที่ $k=10^{-3},10^{-2},10^{-1}$ ได้ slope $d\ln\lvert T-1\rvert/d\ln k$ = 1.9984 ระหว่าง $10^{-3}$ กับ $10^{-2}$ จึงเป็น $\propto k^2$ (ถ้าคิดถึง $10^{-1}$ จะได้ 1.9185 เพราะ $k=0.1$ เริ่มออกจาก regime $k^2$ แล้ว)
$n_s$ หลัง bounce = 0.97430 / 0.96490 (คงเดิม); $f_{\rm NL}^{\rm local}$ (C2) = -1.2500
tensors: $c_T=1$ และ $a(t)$ เหมือน M10 ทุกประการ จึงได้ spectrum เดียวกัน ($I_3$ = 3.006035e-02; $n_k$ ที่คำนวณใหม่ต่างจาก M10 ≤ 0.0e+00)

### 5.4 plug-in เข้าจักรวาลวงจร (OH-7)
| $E_B$ [GeV] | $T_{\rm rh}$ [GeV] | $\Lambda_{\min}$ [GeV] | วัฏจักร | $\Delta N_{\rm cyc}$ | spread | Radau rel | rtol 1e-13 rel | constraint max | ln(aH) โต | ln shear | คาบ [Gyr] | $T_{\rm rh}/T_c^{\rm EW}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 1.500e+11 | 5.28e+11 | 20 | 56.59198727 | 8.0e-13 | 1.8e-11 | 1.6e-11 | 6.7e-12 | 96.51 | -138.1 | 207.6 | 9.40e+08 |
| 1e+15 | 4.992e+12 | 1.67e+13 | 20 | 57.91760488 | 1.4e-12 | 3.6e-11 | 3.3e-11 | 7.5e-12 | 100.54 | -143.8 | 207.6 | 3.13e+10 |

| $E_B$ | วัฏจักร | $\max\Omega_{\rm fluids}$ ที่ทางเข้า | $\max\Omega_\sigma$ | constraint max DOP853 (rtol 1e-14) / Radau (rtol 5e-14; cycles 1, 10, 20 + stress) | $\dot\phi_c$ min / max | $\max\lvert\Delta\ln a/\Delta\ln a_{\rm module}-1\rvert$ | bounce ทุกวัฏจักร |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 20 | 2.3e-95 | 1.1e-60 | 2.8e-12 / 6.8e-14 | 0.9588721848 / 1.0236789267 | 8.3e-13 | ใช่ |
| 1e+15 | 20 | 1.2e-98 | 3.4e-63 | 3.4e-12 / 6.8e-14 | 0.9588721848 / 1.0236789267 | 9.6e-13 | ใช่ |

| $\Omega_r$ ที่ทางเข้า | $\Omega_\sigma$ ที่ทางเข้า | bounce | $\dot\phi_c$ min / max | constraint max DOP853 / Radau | $\Delta\ln a$ (DOP853 / Radau) | $\Omega_\sigma$ ที่ทางออก | $\dot\Phi_{\rm exit}/\dot\Phi_{\rm bg}-1$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0 | 0 | ใช่ | 1.000000 / 1.000000 | 1.2e-13 / 6.8e-14 | 0.4188094717 / 0.4188094717 | 0.000e+00 | 2.953e-14 |
| 0 | 1e-06 | ใช่ | 1.000000 / 1.000000 | 6.0e-13 / 5.7e-15 | 0.4188093504 / 0.4188093504 | 1.140e-08 | -1.175e-07 |
| 0 | 0.01 | ใช่ | 0.998740 / 1.000822 | 1.4e-12 / 1.5e-14 | 0.4175982412 / 0.4175982412 | 1.150e-04 | -1.178e-03 |
| 0 | 0.3 | ใช่ | 0.958872 / 1.023679 | 1.7e-13 / 1.2e-14 | 0.3838453999 / 0.3838453999 | 4.542e-03 | -3.867e-02 |
| 0.01 | 0 | ใช่ | 0.999194 / 1.000743 | 2.4e-13 / 2.0e-15 | 0.4178561219 / 0.4178561219 | 0.000e+00 | -8.064e-04 |
| 0.3 | 0 | ใช่ | 0.975284 / 1.021209 | 1.8e-13 / 3.3e-14 | 0.3919219506 / 0.3919219506 | 0.000e+00 | -2.472e-02 |
| 0.1 | 0.1 | ใช่ | 0.978719 / 1.015179 | 1.7e-12 / 3.0e-15 | 0.3978616726 / 0.3978616726 | 1.341e-03 | -2.059e-02 |

| $E_B$ | $\min\dot\Phi^2$ | $\min$ สัมประสิทธิ์จลน์ของ Φ ($1-2\beta\delta+4\beta\dot\Phi^2$) | $\max\lvert\Phi-\bar\Phi(\phi_c)\rvert$ | ตัวส่วนนาฬิกา $C_\phi$ เปลี่ยนเครื่องหมาย | Radau cross-check (วัฏจักร) | DOP853 vs Radau ($\Delta\ln a$) |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 2.7778e-04 | 1.000000 | 4.75e-03 | ไม่ | 1, 10, 20 + stress 7 | 3.5e-13 |
| 1e+15 | 2.7778e-04 | 1.000000 | 4.75e-03 | ไม่ | 1, 10, 20 + stress 7 | 3.5e-13 |

**นาฬิกา H-clock ที่มี coupling:** constraint $3H\mu^2=V_c'+\partial_{\phi}V_{\rm int}$ ถูกแก้แบบ algebraic ด้วย Newton ทุกครั้งที่ประเมินค่า (เหมือน M10 ที่ใช้ $H=H_b(\phi_c)$ แบบ exact) การอินทิเกรต $\dot C=0$ แทนทำให้ round-off ใน $C$ ขยายเป็น $\delta\phi_c\sim\delta C/\kappa\propto e^{(t/1.5)^2}$ หลัง bounce จนระเบิด ซึ่งเป็นปัญหาเชิงตัวเลข ไม่ใช่ฟิสิกส์
นอก tracking ในระบอบที่ $\kappa$ ครอบงำ constraint มีสอง root คือ $\Delta_0\approx0$ และ $\Delta_1=2\kappa\bar\Phi'/\kappa'$ branch ทางกายภาพ (ต่อเนื่องจากทางเข้าและมี $\partial C/\partial\phi_c<0$) ถูกบังคับและตรวจทุกขั้น ผลคือไม่มี fold และตัวส่วนนาฬิกาไม่เปลี่ยนเครื่องหมาย (ไม่มี)
$H$ และ $\dot\Phi$ ถูกอินทิเกรตเป็นค่าเบี่ยงจาก background ตามนาฬิกา Φ ทำให้ round-off อยู่ราว $10^{-16}$
$E_B=10^{15}$: $\min\dot\Phi^2$ = 2.778e-04, สัมประสิทธิ์จลน์ของ Φ ต่ำสุด = 1.000000, $\max\lvert\Phi-\bar\Phi(\phi_c)\rvert$ = 4.75e-03; stress tests: $\dot\phi_c\in[0.9589,1.0237]$; bounce ทุกกรณี: ใช่
$\Delta N_{\rm cyc}$ = 56.591987 ($E_B=10^{14}$), 57.917605 ($10^{15}$); $T_{\rm rh}$ = 4.992e+12 ≤ $\Lambda_{\min}$ = 1.67e+13 GeV

| $E_B$ | $\Omega_{\rm GW}h^2$ (1 bounce) | $f_{\rm peak}$ [Hz] | Regime A: bounce พังที่ m | Regime B: $\Omega^\infty/\Omega_1$ | Regime B $\Omega^\infty h^2$ | $\Delta N_{\min}$ (GW / Tolman) | $\lambda_{\rm past}$ [s] | $r_{\rm relic}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 2.76e-23 | 4.92e+06 | 7 | 1.000000000000 | 2.76e-23 | 0.755 (0.181 / 0.755) | 1.92e+48 | 9.1e-65 |
| 1e+15 | 1.26e-18 | 7.19e+07 | 25 | 1.000000000000 | 1.26e-18 | 0.416 (0.220 / 0.416) | 1.29e+49 | 5.1e-62 |

$\Omega_{\rm GW}h^2$ (1 bounce, $E_B=10^{15}$) = 1.26e-18; Regime B $\Omega^\infty h^2$ = 1.26e-18; $\Delta N_{\min}$ = 0.416; $\lambda_{\rm past}$ = 1.29e+49 s (past-incomplete, BGV); $r_{\rm relic}$ = 5.1e-62

| $E_B$ [GeV] | $H_B$ [GeV] | $t_0/t_B$ | $\log_{10}\mu^2(t_0)$ | ขอบเขต $\lvert G_{\rm eff}/G_N-1\rvert,\lvert\gamma-1\rvert,\lvert\beta-1\rvert$ | $\eta_{\rm WEP}$ |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 1e+14 | 4.74e+09 | 3.14e+51 | -6.6783e+102 | $<10^{-6.678e+102}$ | 0 (minimal) |
| 1e+15 | 4.74e+11 | 3.14e+53 | -6.6783e+106 | $<10^{-6.678e+106}$ | 0 (minimal) |
| 1e+16 | 4.74e+13 | 3.14e+55 | -6.6783e+110 | $<10^{-6.678e+110}$ | 0 (minimal) |

| $t/t_B$ | 10 | 20 | 24 | 30 |
|:---:|:---:|:---:|:---:|:---:|
| $\log_{10}(\mu^2/H^2)$ | -64.7 | -267.7 | -387.0 | -606.7 |
| $V_c/3H^2$ (quadrature 40 หลัก) | 3.1e-41 | 1.2e-40 | 1.7e-40 | 2.7e-40 |

GR ที่ $t_0$: $\log_{10}\mu^2(t_0)$ = -6.678e+106, $\log_{10}(1-c_\Phi^2)$ = -1.069e+106, $\log_{10}\mathcal K$ = -1.900e+106 ($E_B=10^{15}$) เทอมใหม่ทั้งหมดดับไปแบบ super-exponential และ matter coupling เป็น minimal ($\eta_{\rm WEP}=0$)

---

## 6. Part 5 — Scorecard 2026, 4-way head-to-head, convergence

| หมวด | ปริมาณ | ทำนาย | ข้อมูล / เกณฑ์ | z | สถานะ | หมายเหตุ |
|:---|:---|:---:|:---:|:---:|:---:|:---|
| theory | ghost-free: min G_S over t in [-20,20], k/k_B in [1e-4,1e2] | 2.689 | > 0 | — | PASS |  |
| theory | gradient-stable: min F_S | 0.6794 | > 0 | — | PASS |  |
| theory | max c_s^2 (scalar sound speed squared) | 1 - 2.604e-44 | <= 1 (causal/positivity, UV completion) | — | PASS | B1+K: cancellation-free 1 - c_s^2 > 0 at every point of the 8001x121 and 16001x241 grids (min 2.604e-44, GR tail; long double vs 50 digits: 1.5e-14) |
| theory | constraint determinant Dhat (gamma-crossing analogue) | 0.6332 | > 0 for all t, k | — | PASS | no pole of delta N, psi, pi anywhere |
| theory | S3 principal parts at t = 0 and Hdot = 0 | 9.608e-47 | 0 (no pole) | — | PASS |  |
| theory | S4 principal parts at t = 0 and Hdot = 0 | 4.451e-46 | 0 (no pole) | — | PASS |  |
| strong coupling | E_B,max^(3) (min_{|t|<=2} Lambda^(3) >= 10 H_B) | 1.238e+16 | E_B window | — | INFO |  |
| strong coupling | E_B,max^(4) | 1.317e+16 | E_B window | — | INFO |  |
| strong coupling | T_b/Lambda_min at E_B = 1e+14 GeV (hot bounce allowed iff <= 1) | 77.86 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| strong coupling | T_b/Lambda_min at E_B = 1e+15 GeV (hot bounce allowed iff <= 1) | 24.62 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| strong coupling | T_b/Lambda_min at E_B = 1e+16 GeV (hot bounce allowed iff <= 1) | 7.787 | <= 1 for a hot bounce | — | CONDITIONAL | cold bounce + delayed reheating T_rh <= Lambda_min required |
| matter coupling | minimal test fluid m=2,k=1: Delta at t = 0, Hdot = 0 | 3.81e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=1: Delta at t = 0, Hdot = 0 | 1.876e-05 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=2,k=0.01: Delta at t = 0, Hdot = 0 | 1.237e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | minimal test fluid m=8,k=0.01: Delta at t = 0, Hdot = 0 | 9.75e-06 | finite (order 0) | — | PASS | REGULAR |
| matter coupling | Weyl ~ Phi + Psi (k=1), max over t | 3.416 | finite | — | PASS |  |
| matter coupling | Weyl ~ Phi + Psi (k=0.01), max over t | 85.12 | finite | — | PASS |  |
| CMB | n_s (entropic chi, kappa for 0.9743) vs P-ACT-LB | 0.9743 | 0.9743+-0.0034 | -0.00 | PASS | transfer through the cuscuton bounce |
| CMB | n_s (entropic chi, kappa for 0.9649) vs Planck 2018 | 0.9649 | 0.9649+-0.0042 | -0.00 | PASS | transfer through the cuscuton bounce |
| CMB | f_NL^local (entropic conversion C2, r_dec -> 1) | -1.25 | -0.9+-5.1 | -0.07 | PASS |  |
| CMB | f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> inf) | -1.975 | -26+-47 | +0.51 | PASS | on CMB scales (kappa ~ 1e-50) the bounce contribution is further suppressed |
| theory | perturbativity max |f_NL| sqrt(P_zeta) (E_B,max) | 0.003825 | << 1 | — | PASS |  |
| GW170817 | c_T - 1 | 0 | (-3e-15, +7e-16) | — | PASS | tensor action = Einstein-Hilbert to all orders (derived) |
| Cassini/LLR/MICROSCOPE | log10 bound on G_eff/G_N - 1, gamma-1, beta-1 today | -6.678e+106 | gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15 | — | PASS | all cuscuton terms ~ mu2(t0); matter minimally coupled (eta = 0) |
| cycles | dN_cyc (E_B = 1e+14) | 56.59 | > 0 (Regime B) | — | PASS | period 207.6 Gyr |
| cycles | ln(aH) growth per contraction (E_B = 1e+14) | 96.51 | >= 60 | — | PASS |  |
| cycles | T_rh / Lambda_min (E_B = 1e+14) | 0.2843 | <= 1 | — | PASS |  |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+14) | 9.404e+08 | >> 4 | — | PASS |  |
| cycles | dN_cyc (E_B = 1e+15) | 57.92 | > 0 (Regime B) | — | PASS | period 207.6 Gyr |
| cycles | ln(aH) growth per contraction (E_B = 1e+15) | 100.5 | >= 60 | — | PASS |  |
| cycles | T_rh / Lambda_min (E_B = 1e+15) | 0.2992 | <= 1 | — | PASS |  |
| KZ/EW | T_rh/T_c(EW) (E_B = 1e+15) | 3.13e+10 | >> 4 | — | PASS |  |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+14, 20 cycles + stress) | 2.789e-12 | < 1e-11 | — | PASS |  |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+14) | 6.769e-14 | < 1e-11 | — | PASS | independent implicit integration; trajectory agrees with DOP853 to 3.5e-13 |
| cycles | phi_c' range through every bounce (E_B = 1e+14) | 0.9589 | > 0 (no cusp) | — | PASS | max 1.0237; shear/radiation stress up to 0.3: bounce = True |
| cycles | plug-in constraint max, DOP853 rtol 1e-14 (E_B = 1e+15, 20 cycles + stress) | 3.377e-12 | < 1e-11 | — | PASS |  |
| cycles | plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = 1e+15) | 6.769e-14 | < 1e-11 | — | PASS | independent implicit integration; trajectory agrees with DOP853 to 3.5e-13 |
| cycles | phi_c' range through every bounce (E_B = 1e+15) | 0.9589 | > 0 (no cusp) | — | PASS | max 1.0237; shear/radiation stress up to 0.3: bounce = True |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 | — | PASS | f_peak = 4.92e+06 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B = 1e+14) | 2.761e-23 | <= 1.232e-6 | — | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+14) | 7 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce |
| BGV | lambda_past (E_B = 1e+14) | 1.923e+48 | finite => past-incomplete | — | CONDITIONAL | Regime B dilution forces H_avg > 0 |
| BBN/N_eff | Omega_GW h^2 one cycle (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 | — | PASS | f_peak = 7.19e+07 Hz |
| BBN/N_eff | Regime B Omega_GW h^2 after m = inf (E_B = 1e+15) | 1.257e-18 | <= 1.232e-6 | — | PASS |  |
| BBN/N_eff | Regime A (dN = 0) (E_B = 1e+15) | 25 | bounce must survive m -> inf | — | **FALSIFIED** | Tolman radiation + stimulated GW destroy the bounce |
| BGV | lambda_past (E_B = 1e+15) | 1.288e+49 | finite => past-incomplete | — | CONDITIONAL | Regime B dilution forces H_avg > 0 |
| CMB | r_0.05 (current + relic tensors) | 5.141e-62 | < 0.036 (BK18) | — | PASS |  |
| theory | fraction of (t, k) with c_s^2 >= 1 (resolved closed form) | 0 | 0 | — | PASS | raw long-double F_S/G_S - 1 <= 2.2e-19 (2 ulp) in the GR tail is round-off |
| theory | Adams et al. positivity sign: P_XX(Phi) = beta >= 0 on the bounce | 0 | >= 0 | — | PASS | forward amplitude 4 c2 s^2 (SymPy): positivity <=> subluminal |
| theory | cuscuton constraint mode speed c_pi | infinite | (no propagating pi) | — | INFO | instantaneous elliptic mode; unchanged by B1, B1+K, B2 |
| theory | strict B1 (P_Phi(Phi, X_Phi) + standard cuscuton) | 2*sqrt(2)/3 + 1 | c_s^2(UV, H=0) >= this | — | **FALSIFIED** | exact theorem |
| theory | B2 with G4 = f(phi_c) | 1 + 4 Hdot~/w~ | > 1 at H~ = 0 | — | **FALSIFIED** | conformal image in GF[B1] (exact UV formula) |

| ประเด็น | LQC (M6/M7) | DHOST Ia + γ-crossing (M8/M9) | Cuscuton C1/C2 (M10) | **Subluminal B1+K (M11)** |
|:---|:---|:---|:---|:---|
| bounce mechanism | quantum geometry (holonomy), rho <= rho_c | DHOST Ia, NEC violation via P(X), gamma-crossing (Theta~ = 0) | cuscuton (0 DOF, s_c = -1) + ekpyrotic Phi, no gamma-crossing | cuscuton (0 DOF) + ekpyrotic Phi with c_Phi^2 = 0.3 at the bounce + kappa(phi_c)(Phi - Phibar(phi_c))^2 |
| bounce scale E_B | 9.766e+18 GeV (gamma = 0.2375), 8.773e+18 (0.274) | free (EFT) | free (EFT) | free (EFT) |
| constraint pole (gamma-crossing) | n/a | YES (simple pole of delta N at t_gamma) | NO (min Dhat = 1.465e-07 > 0) | NO (min Dhat/mu2 = 6.332e-01 > 0) |
| c_s^2 range | 1 (tensor test fields) | 1 (M2a/M9 module, by construction) | [0.1998, 3.1029] (superluminal; > 1 unavoidable at H = 0) | [0.0971, 1 - 2.60e-44] (subluminal at every grid point) |
| S3 at the bounce | n/a | poles at t_gamma, removable by P_XXX tuning (M8) | analytic (no tuning) | analytic (principal part <= 9.6e-47, no tuning) |
| S4 at the bounce | n/a | poles NOT removable (residual 1.8e-7): QUARTIC NO-GO | analytic (no tuning) | analytic (principal part <= 4.5e-46, no tuning) |
| E_B,max (Lambda >= 10 H_B, bounce region) | n/a (Planck-scale; EFT invalid: rho_GW^ren ~ rho_c) | 1.436e+15 GeV (cubic, M8); 0 with quartic pole (M9) | 9.901e+15 (cubic), 1.135e+16 GeV (quartic) | 1.238e+16 (cubic), 1.317e+16 GeV (quartic) |
| minimal matter coupling (w = 1/3, 1/15) | regular (GR-like matter) | DIVERGENT (simple pole) (Delta simple pole at t_gamma) | REGULAR | REGULAR |
| f_NL^equil (super-horizon kappa = 0.003, t_e -> inf) | n/a | +29.918 | -2.1892 | -1.9755 |
| Omega_GW h^2 (one bounce) | 6.829e-05 (FALSIFIED, BBN x55) | 1.257e-18 (E_B = 1e15) | 1.257e-18 (E_B = 1e15, same a(t)) | 1.257e-18 (E_B = 1e15, same a(t)) |
| cyclic dN_cyc (E_B = 1e15) | Janus/shear runaway (M6) | 57.917605 | 57.917605 | 57.917605 |
| BGV | past-complete only on shear-runaway wing | past-incomplete (Regime B) | past-incomplete (Regime B) | past-incomplete (Regime B) |
| verdict | FALSIFIED (Omega_GW, N_eff) + NO-GO (back-reaction) | QUARTIC STRONG-COUPLING NO-GO | CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes | SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling kappa(phi_c)(Phi - Phibar(phi_c))^2) passes every criterion; strict B1 and B2[f(phi_c)] are NO-GO theorems |

| รายการ | ค่า a | ค่า b | rel. | หมายเหตุ |
|:---|:---:|:---:|:---:|:---|
| covariant -> ADM full Lagrangian (40 digits, 4 points) | 1.377532442e-40 | — | 1.4e-40 |  |
| background residuals (40 digits, incl. Hdot = 0 roots) | 3.513662006e-41 | — | 3.5e-41 | < 1e-38 required |
| S2: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 35.06398219 | 35.06398219 | 1.5e-20 | h = 1e-06, 192 nodes; single h: 1.3e-10 |
| S3: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | -362.9099263 | -362.9099263 | 5.5e-17 | h = 1e-06, 192 nodes; single h: 6.0e-09 |
| S4: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula | 92468.72385 | 92468.72385 | 3.0e-16 | h = 1e-06, 192 nodes; single h: 2.0e-08 |
| S4 FD with 2x time nodes | 92468.72385 | 92468.72385 | 3.0e-16 | 384 nodes |
| Ward identity (zeta = const) | 3.998195636e-10 | — | 4.0e-10 | FD in t (h = 1e-5) |
| S2 scan: max c_s^2, 1x vs 2x grid | 1 | 1 | 0.0e+00 |  |
| S2 scan: min G_S, 1x vs 2x grid | 2.689488275 | 2.689479763 | 3.2e-06 |  |
| E_B,max^(3): 1x vs 2x (t, E) grid | 1.237832759e+16 | 1.237832759e+16 | 0.0e+00 |  |
| E_B,max^(4): 1x vs 2x (t, E) grid | 1.3171982e+16 | 1.3171982e+16 | 0.0e+00 |  |
| f_NL (equil, kappa = 1, t_e = 20): DOP853 vs Radau | -357.755058 | -357.755058 | 6.4e-12 |  |
| f_NL (kappa = 1): 1x vs 2x quadrature | -357.755058 | -357.7549705 | 2.4e-07 |  |
| f_NL (kappa = 1): mode rtol 1e-12 vs 1e-13 | -357.755058 | -357.755058 | 6.6e-13 |  |
| f_NL (equil, kappa = 0.003, t_e = 20): DOP853 vs Radau | -1.460744871 | -1.460744871 | 5.7e-12 |  |
| f_NL (kappa = 0.003): 1x vs 2x quadrature | -1.460744871 | -1.460744871 | 9.5e-11 |  |
| f_NL (kappa = 0.003): mode rtol 1e-12 vs 1e-13 | -1.460744871 | -1.460744871 | 5.6e-12 |  |
| matter Delta (m=2,k=1) DOP853 vs Radau | — | — | 1.0e-11 |  |
| matter Delta (m=8,k=1) DOP853 vs Radau | — | — | 7.9e-11 |  |
| matter Delta (m=2,k=0.01) DOP853 vs Radau | — | — | 1.9e-12 |  |
| matter Delta (m=8,k=0.01) DOP853 vs Radau | — | — | 1.5e-10 |  |
| matter Delta (m=2, k=1): source grid 40001 vs 80001 | -116.1793144 | -116.1793144 | 2.3e-12 |  |
| chi n_s (target 0.9743): DOP853 vs Radau | 0.9742970736 | 0.9742970737 | 9.0e-11 |  |
| chi n_s (target 0.9649): DOP853 vs Radau | 0.9648970685 | 0.9648970777 | 9.2e-09 |  |
| zeta transfer T (k = 0.001): DOP853 vs Radau | 0.9995638162 | 0.9995638162 | 1.2e-13 | Wronskian 8.9e-16 |
| zeta transfer T (k = 0.01): DOP853 vs Radau | 0.9565379438 | 0.9565379438 | 1.6e-13 | Wronskian 1.1e-15 |
| zeta transfer T (k = 0.1): DOP853 vs Radau | -1.997161476 | -1.997161476 | 1.3e-13 | Wronskian 3.3e-14 |
| I3 = int k^3 n dk: 60 vs 120 k-points | 0.03006034914 | 0.03005857788 | 5.9e-05 |  |
| tensor n_k (k = 0.01): DOP853 vs Radau | 3.128445427 | 3.128445426 | 4.4e-10 |  |
| tensor n_k (k = 0.3): DOP853 vs Radau | 0.6129176964 | 0.6129176964 | 8.0e-12 |  |
| tensor n_k (k = 1): DOP853 vs Radau | 0.01466062668 | 0.01466062668 | 2.8e-11 |  |
| tensor n_k (k = 3): DOP853 vs Radau | 1.216878185e-06 | 1.216878194e-06 | 7.3e-09 |  |
| cycles E_B=1e+14: dN_cyc DOP853 vs Radau | 56.59198727 | 56.59198726 | 1.8e-11 |  |
| cycles E_B=1e+14: dN_cyc rtol 1e-12 vs 1e-13 | 56.59198727 | 56.59198726 | 1.6e-11 |  |
| cycles E_B=1e+14: Hamiltonian constraint max (outer) | 6.714406808e-12 | — | 6.7e-12 | < 1e-11 required |
| cycles E_B=1e+15: dN_cyc DOP853 vs Radau | 57.91760488 | 57.91760488 | 3.6e-11 |  |
| cycles E_B=1e+15: dN_cyc rtol 1e-12 vs 1e-13 | 57.91760488 | 57.91760488 | 3.3e-11 |  |
| cycles E_B=1e+15: Hamiltonian constraint max (outer) | 7.539080471e-12 | — | 7.5e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Delta ln a DOP853 vs Radau (20 cycles) | — | — | 8.7e-14 |  |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 2.789321508e-12 | — | 2.8e-12 | < 1e-11 required |
| plug-in E_B=1e+14: Hamiltonian constraint max (module, Radau rtol 5e-14) | 6.768797921e-14 | — | 6.8e-14 | < 1e-11 required |
| plug-in E_B=1e+15: Delta ln a DOP853 vs Radau (20 cycles) | — | — | 3.4e-13 |  |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, DOP853 rtol 1e-14) | 3.377278925e-12 | — | 3.4e-12 | < 1e-11 required |
| plug-in E_B=1e+15: Hamiltonian constraint max (module, Radau rtol 5e-14) | 6.768797921e-14 | — | 6.8e-14 | < 1e-11 required |
| s2: GR-tail 1 - c_s^2 at 50 digits (400 unresolved grid points) | 2.604053097e-44 | — | — | (1 - c_s^2)/(1 - c_Phi^2) in [0.9999999538066766, 1.0000000513184966] |
| s2_2x: GR-tail 1 - c_s^2 at 50 digits (400 unresolved grid points) | 2.604053097e-44 | — | — | (1 - c_s^2)/(1 - c_Phi^2) in [0.9999999624529632, 1.0000000513184966] |
| S2 scan: max c_s^2 over |t| <= 6, 1x vs 2x | 0.9999136131 | 0.9999136131 | 0.0e+00 |  |

---

## 7. คำตัดสินสุดท้าย: ความพร้อมสำหรับ Technical Working Paper และขอบเขตของ claim

**สิ่งที่ claim ได้ (มีหลักฐานเชิงตัวเลข/สัญลักษณ์ครบ):**
- ภายในตระกูล 0-DOF GR + cuscuton + ekpyrotic scalar มี **ทางหนี subluminal ที่ไม่ต้องจูน** คือ B1+K ซึ่งผ่านเกณฑ์ของ spec ทุกข้อในตาราง §0 รวม S3/S4 ที่ analytic, matter regular, $f_{\rm NL}$ สอดคล้อง Planck, plug-in 20 วัฏจักร + stress 0.3 และ GR ที่ $t_0$ โดย $E_B$ window = 1.238e+16 GeV
- ทฤษฎีบท no-go แบบ exact สองข้อ (B1 ตามนิยาม และ B2[$f(\phi_c)$]) และทฤษฎีบททั่วไป $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$ ที่บอกว่าเงื่อนไขจำเป็นของการหนีคือ $P_{XX}>0$ (เครื่องหมาย Adams)

**สิ่งที่ claim ไม่ได้ / ต้องระบุเป็นข้อจำกัด:**
- B1+K **ไม่ใช่ B1 ตามตัวอักษรของ spec** เพราะต้องมี coupling $\kappa(\phi_c)(\Phi-\bar\Phi(\phi_c))^2$ ที่ใช้ $\bar\Phi$ ของ background ในการสร้าง (ตาม reconstruction approach เดียวกับ M8–M10) ทั้ง $\Psi(\Phi)$ และ $\bar\Phi(\phi_c)$ ถูกกำหนดจาก background ที่ต้องการ ไม่ได้มาจากหลักการ
- B2 กรณี $f_X\neq0$ ปิดด้วย**หลักฐานเชิงตัวเลขแบบ exact-jet** (4 backgrounds × 642 ค่า $C_{110}$) ไม่ใช่ทฤษฎีบทเชิงสัญลักษณ์ และยังไม่ได้สแกน $C_{110}(t)$ ที่ขึ้นกับเวลา, coupling $X_c\Phi$ ($C_{101}$) และ braiding $Q\Box\phi$
- รายการใน scorecard ที่ไม่ใช่ PASS (Regime A (dN = 0) (E_B = 1e+14) (FALSIFIED); Regime A (dN = 0) (E_B = 1e+15) (FALSIFIED); strict B1 (P_Phi(Phi, X_Phi) + standard cuscuton) (FALSIFIED); B2 with G4 = f(phi_c) (FALSIFIED)) แบ่งได้สองกลุ่ม
  - FALSIFIED ของ strict B1 และ B2[$f(\phi_c)$] คือผลของการคัดกรองเอง (ทฤษฎีบท no-go) ไม่ได้กระทบ B1+K
  - Regime A (FALSIFIED) และรายการ CONDITIONAL (BGV past-incomplete, hot bounce) เป็นข้อจำกัดระดับ framework ของจักรวาลวงจรที่มีอยู่แล้วใน M9/M10 Regime A ล้มเพราะ Tolman radiation จึงต้องใช้ Regime B ซึ่งเป็น past-incomplete ตาม BGV ส่วน hot bounce ต้องใช้ delayed reheating $T_{\rm rh}\le\Lambda_{\min}$ B1+K ไม่ได้ทำให้ข้อจำกัดเหล่านี้แย่ลง เพราะ background และ $a(t)$ เหมือน M10 ทุกประการ
- $c_\pi=\infty$ (instantaneous elliptic mode) ยังอยู่ทุก pathway การยอมรับ cuscuton ในฐานะ EFT ที่สมบูรณ์จึงเป็นข้อสมมติ
- ไม่ได้ทำ 3D lattice (OH-6) และ 3+1D BKL ตาม scope ของ spec

**คำแนะนำ:** ผลชุดนี้ **พร้อมสำหรับ Technical Working Paper** ในรูป "subluminal, ghost-free, 0-DOF cuscuton bounce with a non-canonical ekpyrotic sector: no-go theorems and an explicit escape" ภายใต้ขอบเขต claim ข้างต้น และโครงการควรไปต่อในทิศ B1+K โดยงานถัดไปที่สำคัญที่สุดคือหาที่มาของ $\kappa$-coupling และ $\Psi(\Phi)$ ในเชิงหลักการ (เช่นจาก UV completion ที่เคารพ positivity) และทำ OH-6 / BKL
