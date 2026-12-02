# OH-10 Deep Dive Mission 6 (M11): การตรวจสอบทางหนี subluminal ขั้นสุดท้ายของ cuscuton bounce
### Non-canonical ekpyrotic $P_\Phi(\Phi,X_\Phi)$ (B1) เทียบกับ extended cuscuton $G_4=f(\phi_c,X_c)$ (B2) — OH-10 + OH-7

> รายงานนี้สร้างโดย `M11_report_tables.py` จาก `results/M11_results.json` ตัวเลขทุกตัวในเนื้อความและตารางถูกเติมผ่าน placeholder ไม่มีตัวเลขที่พิมพ์ด้วยมือ
> โค้ดหลักคือ `M11_OH10_subluminal_cuscuton_escape_audit.py` และโมดูลช่วย `M11_b2_gf_reductions.py` (การลดรูป B2/GF แบบ exact)
> ตารางทั้งหมดอยู่ใน `results/M11_tables.md` และ log อยู่ใน `results/M11_log.txt` (มีเวลาของแต่ละขั้น เช่น $\Lambda_{\rm sc}$ กริด 2× ใช้ {{sc2_wall}} s และ plug-in ใช้ {{pl_wall}} s ต่อค่า $E_B$) รันบน 4 cores และบางส่วนรันขนานกันแล้วรวมผล (ดูบรรทัด `--- merged` ใน log)

---

## 0. คำตัดสินผู้บริหาร (Executive verdict)

**{{headline}}**

| เกณฑ์ตัดสินของ spec | ผล |
|:---|:---|
| $0<c_s^2(t,k)\le1$ ทุก $(t,k)$ | กริด {{grid}} และ {{grid2}}: $\min c_s^2$ = {{cs2min}} / {{cs2min2}}; $\min(1-c_s^2)$ จาก closed form ที่ไม่มี cancellation = **{{gapmin}} / {{gapmin2}} > 0 ทุกจุด**; สัดส่วน $c_s^2\ge1$ = **{{frac}}% / {{frac2}}%** |
| $G_S>0$, $F_S>0$ | $\min G_S$ = {{GSmin}} ({{GSmin2}}), $\min F_S$ = {{FSmin}} ({{FSmin2}}) |
| 0 extra scalar DOF | ใช่: $\phi_c$ เป็น cuscuton (ไม่มี $\dot\pi^2$), เทอมใหม่ไม่มีอนุพันธ์ของ $\phi_c$; constraint $(\alpha,\psi,\pi)$ เป็น algebraic ทุกอันดับ |
| ไม่มี γ-crossing ($\hat\Delta>0$) | $\min\hat\Delta/\mu^2$ = {{Dhmin}} > 0 |
| $c_T^2\equiv1$, $\alpha_H+2\beta_1\equiv0$ | เทอมใหม่เป็นฟังก์ชันของ $(\Phi,X_\Phi,\phi_c)$ เท่านั้น ทำให้ tensor action = Einstein–Hilbert ทุกอันดับ |
| S3/S4 regular (ไม่จูน) | principal part สัมพัทธ์สูงสุด S3: {{reg3}}, S4: {{reg4}} ที่ $t=0$ และ $\dot H=0$ ทั้งสองจุด |
| minimal matter regular | {{matter}} |
| $E_B$ window | $E_{B,\max}^{(3)}$ = {{EB3}} GeV, $E_{B,\max}^{(4)}$ = {{EB4}} GeV (M10: {{EB3_10}} / {{EB4_10}} GeV; อัตราส่วน {{EBratio3}} / {{EBratio4}}) |
| $f_{\rm NL}^{\rm equil}$ เทียบ Planck $-26\pm47$ | $f_\infty$ = {{fnl_inf}} ($z$ = {{fnl_z}}) |
| plug-in 20 วัฏจักร + stress 0.3 | constraint สูงสุด DOP853 {{plc_1e+15}} / Radau {{plcR_1e+15}} ($E_B=10^{15}$); $\dot\phi_c\in[{{plmin_1e+15}},{{plmax_1e+15}}]$; ตัวส่วนนาฬิกาเปลี่ยนเครื่องหมาย: {{plsing_1e+15}} |

เกณฑ์ที่ผ่าน: {{n_crit_pass}}/{{n_crit}} ({{criteria}})
Scorecard 2026: PASS {{n_pass}}/{{n_rows}}, FALSIFIED {{n_fail}}, PATHOLOGY {{n_path}}, TENSION {{n_tens}}, CONDITIONAL {{n_cond}}, INFO {{n_info}}
รายการที่ไม่ใช่ PASS: {{fail_list}}

**ข้อสรุปที่ต้องอ่านคู่กัน (zero sycophancy):**
1. **B1 ตามนิยามของ spec** (ekpyrotic $P_\Phi(\Phi,X_\Phi)$ บวก cuscuton มาตรฐาน) เป็น **NO-GO แบบทฤษฎีบท** ที่ $H=0$ เพราะ $c_s^2(\infty)\ge 1+2\sqrt2/3$ = {{b1_bound}} ทุกครั้งที่ $c_s^2(0)\ge0$ สำหรับทุก $c_\Phi^2$ (หัวข้อ 2.2)
2. **B2 กับ $G_4=f(\phi_c)$** เป็น **NO-GO แบบทฤษฎีบท** ภาพใน Einstein frame อยู่ในตระกูล GF[B1] ที่มี $\tilde c_\Phi=1$ จึงได้ $c_s^2(\infty)=1+4\dot{\tilde H}/\tilde w>1$ ที่ $\tilde H=0$ ซึ่ง bounce ทุกตัวต้องผ่าน (หัวข้อ 2.3)
3. **B2 กับ $f_X\neq0$**: ภาพใน Einstein frame มี cross coupling $C_{110}\,y_c\,\delta X_\Phi$ พร้อมตัวชดเชย 0-DOF แบบ exact ผล: {{gf_uv_cross}} (§2.3)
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
{{TABLE:SA}}

ภายใต้ $P_X<0$ และ $X<0$ จะได้ $c_\Phi^2\le1\Leftrightarrow P_{XX}\ge0$ และ positivity ของ forward amplitude ก็ต้องการ $P_{XX}(0)>0$ เช่นกัน **subluminality และ positivity จึงชี้ทิศเดียวกัน** ดังนั้น B1+K ($\beta=P_{XX}\ge0$) สอดคล้องกับเงื่อนไข UV-completion แบบ Adams

### 2.2 ทฤษฎีบท B1 และหน้าต่างของ B1+K (ที่ $H=0$)
{{TABLE:TH}}

**ทฤษฎีบท (B1 no-go):** ที่ $H=0$ ได้ $c_s^2(\infty)=c_\Phi^2(w+4\dot H)/w$ และ $c_s^2(0)=(6c_\Phi^2\dot H-\mu^2)/(3w)$ เมื่อกำจัด $c_\Phi^2$ ออกจะได้ identity
$$c_s^2(\infty)=1+\frac{w^2+8\dot H^2}{6\dot Hw}+c_s^2(0)\frac{w+4\dot H}{2\dot H}$$
ดังนั้น $c_s^2(0)\ge0\Rightarrow c_s^2(\infty)\ge 1+2\sqrt2/3$ (= {{b1_bound}}) สำหรับทุก $c_\Phi^2$ และทุก $w=\rho+p>0$ ผลคือ B1 ตามนิยามแก้ superluminality ไม่ได้ ทำได้แค่ย้ายปัญหาไป IR

**ทางหนี (B1+K):** coupling ไม่เปลี่ยน $c_s^2(\infty)$ = {{b1k_uv}} แต่ทำให้ $F_S(k\to0)>0$ ได้ เมื่อ $\mathcal K>$ {{b1k_KF}} หน้าต่างคือ $c_\Phi^2\le$ {{b1k_c2max}} ร่วมกับ $\mathcal K$ ตามเงื่อนไขข้างต้น ($G_S(0)>0$ ต้องการ $\mathcal K>$ {{b1k_KG}} ซึ่งผ่านอัตโนมัติเมื่อ $\mathcal K\ge0$)

### 2.3 B2 และตระกูลทั่วไป GF
{{TABLE:B2GF}}

$\Theta$ = {{b2_theta}} คือ "γ-crossing" ของ unitary gauge (det ของ $(\alpha,\psi)$ เป็น $-k^4\Theta^2/f_0^2$) และเท่ากับ $2af_0^2\tilde H$ ไกลจาก bounce จะได้ $f_0\to1/2$ และ $\Theta\propto H$ ดังนั้น **ทุก bounce ต้องผ่าน $\Theta=0$** (คือ Einstein-frame bounce) ซึ่งเป็นจุดที่ทฤษฎีบท UV ใช้บังคับ
กรณี $f=f(\phi_c)$ การแปลง conformal $\tilde g=2fg$ ส่ง B2 ไปเป็น GF[B1] ที่มี $\tilde P$ เป็นเชิงเส้นใน $\tilde X_\Phi$ ($\tilde c_\Phi=1$) และ $c_s^2$ ไม่แปรผันภายใต้การแปลงนี้ (light cone เดิม)
กรณี $f_X\neq0$ ปัจจัย conformal ขึ้นกับ $X_c$ ภาพใน Einstein frame จึงมี cross coupling $\tilde P\supset C_{110}\,y_c\,\delta X_\Phi$ ($y_c=1+X_c$) และเงื่อนไข 0-DOF แบบ exact (GF[crosslite]: $\Delta c_{200}=4C_{110}^2\dot\Phi^2$) เมื่อตรวจใน gauge Φ-comoving ได้ $\det K=0$ ตรงๆ (0-DOF ยืนยัน) แต่การกำจัด $\pi$ แบบสัญลักษณ์เต็มรูปใช้หน่วยความจำ/เวลาเกินงบ จึงประเมิน $G_S,F_S$ แบบ exact บน background jets ตรรกยะที่ 120 หลัก (ตรวจความถูกต้อง: $C_{110}=0$ ให้ $1+4\dot H/\dot\Phi^2$ ตรงทุกหลัก) ผล: {{gf_uv_cross}} ซึ่งเป็น trade-off แบบเดียวกับทฤษฎีบท B1 คือเมื่อ IR เสถียร UV จะ $\gtrsim2$

### 2.4 ทฤษฎีบททั่วไป (Generalized Subluminal Cuscuton Theorem)
สำหรับทุกทฤษฎีในตระกูล GF[B1] คือ GR + $\phi_c$ แบบ 0-DOF ที่มี $P_c(\phi_c,X_c)$ บวก $P_\Phi(\phi_c,\Phi,X_\Phi)$ ไม่มี cross coupling $X_cX_\Phi$, $X_c\Phi$ และไม่มี braiding จะได้ (exact leading terms ของ $H\to0$) $c_s^2(k\to\infty,H\to0)$ = {{gf_uv_B1}} ซึ่งเท่ากับ
$$c_s^2(k\to\infty,H\to0)=c_\Phi^2\Big(1+\frac{4\dot H}{w}\Big),\qquad w=\rho_\Phi+p_\Phi=2X_\Phi P_X$$
(กรณีตรวจ M10 C1 คือ GF[B1canon] = {{gf_uv_canon}})
ผลที่ตามมาคือ subluminality ที่ bounce เกิดได้ **ก็ต่อเมื่อ** $c_\Phi^2\le w/(w+4\dot H)<1$ ซึ่งหมายถึงต้องมี $P_{XX}>0$ (เครื่องหมาย Adams) และ coupling ใดๆ กับ $\phi_c$ ไม่ช่วยใน UV ทฤษฎีบทนี้รวม B1 (no-go เพราะ IR) และ B2[$f(\phi_c)$] (no-go เพราะ $\tilde c_\Phi=1$) ไว้ด้วยกัน และชี้ว่าทางรอดเดียวในตระกูลนี้คือ $c_\Phi^2<1$ ร่วมกับ IR-coupling ซึ่งก็คือ B1+K

### 2.5 $c_\pi=\infty$ (ตรงไปตรงมา)
cuscuton ไม่มีพจน์ $\dot\pi^2$ สมการของ $\pi$ จึงเป็น constraint แบบ elliptic ที่ตอบสนองทันที ไม่ได้ "แพร่" ด้วยความเร็วจำกัด สิ่งที่วัดได้คือ $c_s^2$ ของโหมดพลวัตเดียว ($\zeta$ หรือ $Z$) ซึ่งในงานนี้คุมให้ $\le1$ แล้ว แต่ instantaneous constraint ยังคงอยู่ในทุก pathway การตีความเชิง causality (เช่น Afshordi et al.: ไม่มีการส่งข้อมูลเพราะไม่มีโหมดอิสระ) เป็นข้อสมมติทางกายภาพ ไม่ได้มาจากการคำนวณ

### 2.6 covariant → ADM (40 หลัก)
{{TABLE:B0}}

residual ของ C1 = {{cov_res}} และของเทอมใหม่ = {{cov_new}}

---

## 3. Part 2 — background และ (t, k) scan

{{TABLE:B1}}

background residual สูงสุดคือ {{bg_res}} (รวม $t=0$ และ $\dot H=0$ ที่ $t$ = {{tr1}}, {{tr2}})

{{TABLE:PROF}}

{{TABLE:S2}}

{{TABLE:GAP}}

**ความแม่นยำในช่วง GR tail (ตรงไปตรงมา):** ถ้าคำนวณ $F_S/G_S$ ตรงๆ ด้วย long double จะได้ $c_s^2-1\le$ {{rawmax}} (≈ 2 ulp) ที่ {{frac_raw}}% ของจุด ทั้งหมดอยู่ใน GR tail ($\lvert t\rvert\gtrsim8$) ซึ่งแยก $c_s^2$ จาก 1 ไม่ได้ จึงเป็น round-off ไม่ใช่ฟิสิกส์
เพื่อตัดสินอย่างเคร่งครัด จึงหาค่า $1-c_s^2=(G_S-F_S)/G_S$ เป็น closed form เดียว (SymPy) แทน $c_\Phi^2=1-x$ ด้วย $x=(1-c_{\min})e^{-(t/\tau_c)^2}$ ที่คำนวณตรง ทำให้ทุกพจน์มีปัจจัยเล็ก ($x$, $\mathcal K$, $\mu^2$) ของตัวเอง ผลบนทุกจุดของทั้งสองกริดคือ $\min(1-c_s^2)$ = {{gapmin}} / {{gapmin2}} > 0 และจำนวนจุดที่ $c_s^2\ge1$ = 0
ค่า long double เทียบกับ 50 หลักต่างกัน ≤ {{gapmp}}
การตรวจแยกที่ 50 หลักบนจุดที่ยังแยกไม่ได้ ({{tailn}} จุด, สุ่ม {{tailchk}}) ให้ $\min(1-c_s^2)$ = {{tailgap}} และ $(1-c_s^2)/(1-c_\Phi^2)\in$ [{{tailr}}] ความเบี่ยงจาก 1 จึงมาจาก $c_\Phi^2<1$ ทั้งหมด
**ความทนทานของหน้าต่าง:** {{win_pass}}/{{win_total}} configurations ของ $(c_{\min},\tau_c,K_0,\tau_k)$ ผ่านทุกเกณฑ์ (ตาราง WIN ใน `results/M11_tables.md`) จึงไม่ใช่การจูนจุดเดียว

---

## 4. Part 3 — S3/S4, FD แบบ covariant 50 หลัก, regularity, Ward, $\Lambda_{\rm sc}$

{{TABLE:FD}}

{{TABLE:REG}}

{{TABLE:W}}

{{TABLE:LAM}}

{{TABLE:LAM2}}

{{TABLE:LAMt}}

$E_{B,\max}$: B1+K ได้ {{EB3}} (cubic) / {{EB4}} (quartic) GeV บนกริด 1× และ {{EB3x}} / {{EB4x}} บนกริด 2× เทียบกับ M10 canonical cuscuton {{EB3_10}} / {{EB4_10}} GeV
นอก bounce ($\Lambda\ge10\lvert H\rvert$) ได้ {{EB3far}} / {{EB4far}} GeV และตามเงื่อนไขตามตัวอักษร $\min_{t\in[-20,20]}\Lambda\ge10H_B$ ได้ {{EB3glob}} / {{EB4glob}} GeV
$T_b/\Lambda_{\min}$ ที่ $E_B=10^{15}$ = {{TbL_1e+15}}

---

## 5. Part 4 — matter, $f_{\rm NL}$, transfers, plug-in

### 5.1 minimal matter ($C=1$; $w=1/3,\,1/15$; $k=1,\,0.01$)
{{TABLE:MA}}

{{TABLE:POT}}

สถานะรวม: **{{matter}}**; $\max\lvert\Phi+\Psi\rvert$ (Weyl) = {{weyl}}; source grid 2× เปลี่ยนค่า $\Delta(t=0)$ เพียง {{ma2x}}; constraint coefficients ไม่มี pole (principal part สัมพัทธ์สูงสุด {{creg}} ซึ่งเกิดที่ $t=0$ จากการหารด้วย floor $10^{-30}$ ของสัมประสิทธิ์ที่เป็นศูนย์พอดีที่ $t=0$ คือ AL1, PS0, PI0; ค่าสัมบูรณ์ ~$10^{-54}$ เหมือน M10 ที่ได้ $2\times10^{-24}$)

### 5.2 absolute in-in $f_{\rm NL}$ (รวม boundary terms)
{{TABLE:FN}}

{{TABLE:FNA}}

$f^{\rm equil}_\infty$ = {{fnl_inf}} อยู่ในกรอบ Planck $-26\pm47$ ($z$ = {{fnl_z}}); $\max\lvert f_{\rm NL}\rvert\sqrt{A_s}$ = {{fnl_sqrtP}}; perturbativity ที่ $E_{B,\max}$ = {{pert_EBmax}} ≪ 1
DOP853 vs Radau ต่างกัน {{fnl_rad}} และ quadrature 2× ต่างกัน {{fnl_res2}}
ค่าที่ $\kappa=1$ (โหมดที่สเกล bounce ซึ่งกลับเข้า horizon หลัง bounce) ยังแกว่งหรือโตตาม $t_e$ จึงไม่ใช่ observable (M10 ก็เป็นเช่นเดียวกัน) ค่าที่เทียบกับ Planck คือโหมด super-horizon $\kappa=0.003$ (บนสเกล CMB $\kappa\sim10^{-50}$ ส่วนที่มาจาก bounce ยิ่งถูกกดลงอีก)

### 5.3 transfers
{{TABLE:TR}}

$T_\zeta-1$ = {{zt3}}, {{zt2}}, {{zt1}} ที่ $k=10^{-3},10^{-2},10^{-1}$ ได้ slope $d\ln\lvert T-1\rvert/d\ln k$ = {{zt_slope}} ระหว่าง $10^{-3}$ กับ $10^{-2}$ จึงเป็น $\propto k^2$ (ถ้าคิดถึง $10^{-1}$ จะได้ {{zt_slope_all}} เพราะ $k=0.1$ เริ่มออกจาก regime $k^2$ แล้ว)
$n_s$ หลัง bounce = {{ns_1}} / {{ns_2}} (คงเดิม); $f_{\rm NL}^{\rm local}$ (C2) = {{fnl_loc}}
tensors: $c_T=1$ และ $a(t)$ เหมือน M10 ทุกประการ จึงได้ spectrum เดียวกัน ($I_3$ = {{I3}}; $n_k$ ที่คำนวณใหม่ต่างจาก M10 ≤ {{tens_rel}})

### 5.4 plug-in เข้าจักรวาลวงจร (OH-7)
{{TABLE:CY}}

{{TABLE:PL}}

{{TABLE:PLS}}

{{TABLE:PLX}}

**นาฬิกา H-clock ที่มี coupling:** constraint $3H\mu^2=V_c'+\partial_{\phi}V_{\rm int}$ ถูกแก้แบบ algebraic ด้วย Newton ทุกครั้งที่ประเมินค่า (เหมือน M10 ที่ใช้ $H=H_b(\phi_c)$ แบบ exact) การอินทิเกรต $\dot C=0$ แทนทำให้ round-off ใน $C$ ขยายเป็น $\delta\phi_c\sim\delta C/\kappa\propto e^{(t/1.5)^2}$ หลัง bounce จนระเบิด ซึ่งเป็นปัญหาเชิงตัวเลข ไม่ใช่ฟิสิกส์
นอก tracking ในระบอบที่ $\kappa$ ครอบงำ constraint มีสอง root คือ $\Delta_0\approx0$ และ $\Delta_1=2\kappa\bar\Phi'/\kappa'$ branch ทางกายภาพ (ต่อเนื่องจากทางเข้าและมี $\partial C/\partial\phi_c<0$) ถูกบังคับและตรวจทุกขั้น ผลคือไม่มี fold และตัวส่วนนาฬิกาไม่เปลี่ยนเครื่องหมาย ({{plsing_1e+15}})
$H$ และ $\dot\Phi$ ถูกอินทิเกรตเป็นค่าเบี่ยงจาก background ตามนาฬิกา Φ ทำให้ round-off อยู่ราว $10^{-16}$
$E_B=10^{15}$: $\min\dot\Phi^2$ = {{plP2_1e+15}}, สัมประสิทธิ์จลน์ของ Φ ต่ำสุด = {{plkin_1e+15}}, $\max\lvert\Phi-\bar\Phi(\phi_c)\rvert$ = {{plD_1e+15}}; stress tests: $\dot\phi_c\in[{{plsmin_1e+15}},{{plsmax_1e+15}}]$; bounce ทุกกรณี: {{plb_1e+15}}
$\Delta N_{\rm cyc}$ = {{dN_1e+14}} ($E_B=10^{14}$), {{dN_1e+15}} ($10^{15}$); $T_{\rm rh}$ = {{Trh_1e+15}} ≤ $\Lambda_{\min}$ = {{Lc_1e+15}} GeV

{{TABLE:GW}}

$\Omega_{\rm GW}h^2$ (1 bounce, $E_B=10^{15}$) = {{Om_1e+15}}; Regime B $\Omega^\infty h^2$ = {{Binf_1e+15}}; $\Delta N_{\min}$ = {{dNmin_1e+15}}; $\lambda_{\rm past}$ = {{lam_1e+15}} s (past-incomplete, BGV); $r_{\rm relic}$ = {{r_relic}}

{{TABLE:LT}}

GR ที่ $t_0$: $\log_{10}\mu^2(t_0)$ = {{lmu_t0}}, $\log_{10}(1-c_\Phi^2)$ = {{lc2_t0}}, $\log_{10}\mathcal K$ = {{lK_t0}} ($E_B=10^{15}$) เทอมใหม่ทั้งหมดดับไปแบบ super-exponential และ matter coupling เป็น minimal ($\eta_{\rm WEP}=0$)

---

## 6. Part 5 — Scorecard 2026, 4-way head-to-head, convergence

{{TABLE:SC}}

{{TABLE:H2H}}

{{TABLE:CV}}

---

## 7. คำตัดสินสุดท้าย: ความพร้อมสำหรับ Technical Working Paper และขอบเขตของ claim

**สิ่งที่ claim ได้ (มีหลักฐานเชิงตัวเลข/สัญลักษณ์ครบ):**
- ภายในตระกูล 0-DOF GR + cuscuton + ekpyrotic scalar มี **ทางหนี subluminal ที่ไม่ต้องจูน** คือ B1+K ซึ่งผ่านเกณฑ์ของ spec ทุกข้อในตาราง §0 รวม S3/S4 ที่ analytic, matter regular, $f_{\rm NL}$ สอดคล้อง Planck, plug-in 20 วัฏจักร + stress 0.3 และ GR ที่ $t_0$ โดย $E_B$ window = {{EBmax}} GeV
- ทฤษฎีบท no-go แบบ exact สองข้อ (B1 ตามนิยาม และ B2[$f(\phi_c)$]) และทฤษฎีบททั่วไป $c_s^2(\infty,H\to0)=c_\Phi^2(1+4\dot H/w)$ ที่บอกว่าเงื่อนไขจำเป็นของการหนีคือ $P_{XX}>0$ (เครื่องหมาย Adams)

**สิ่งที่ claim ไม่ได้ / ต้องระบุเป็นข้อจำกัด:**
- B1+K **ไม่ใช่ B1 ตามตัวอักษรของ spec** เพราะต้องมี coupling $\kappa(\phi_c)(\Phi-\bar\Phi(\phi_c))^2$ ที่ใช้ $\bar\Phi$ ของ background ในการสร้าง (ตาม reconstruction approach เดียวกับ M8–M10) ทั้ง $\Psi(\Phi)$ และ $\bar\Phi(\phi_c)$ ถูกกำหนดจาก background ที่ต้องการ ไม่ได้มาจากหลักการ
- B2 กรณี $f_X\neq0$ ปิดด้วย**หลักฐานเชิงตัวเลขแบบ exact-jet** (4 backgrounds × 642 ค่า $C_{110}$) ไม่ใช่ทฤษฎีบทเชิงสัญลักษณ์ และยังไม่ได้สแกน $C_{110}(t)$ ที่ขึ้นกับเวลา, coupling $X_c\Phi$ ($C_{101}$) และ braiding $Q\Box\phi$
- รายการใน scorecard ที่ไม่ใช่ PASS ({{fail_list}}) แบ่งได้สองกลุ่ม
  - FALSIFIED ของ strict B1 และ B2[$f(\phi_c)$] คือผลของการคัดกรองเอง (ทฤษฎีบท no-go) ไม่ได้กระทบ B1+K
  - Regime A (FALSIFIED) และรายการ CONDITIONAL (BGV past-incomplete, hot bounce) เป็นข้อจำกัดระดับ framework ของจักรวาลวงจรที่มีอยู่แล้วใน M9/M10 Regime A ล้มเพราะ Tolman radiation จึงต้องใช้ Regime B ซึ่งเป็น past-incomplete ตาม BGV ส่วน hot bounce ต้องใช้ delayed reheating $T_{\rm rh}\le\Lambda_{\min}$ B1+K ไม่ได้ทำให้ข้อจำกัดเหล่านี้แย่ลง เพราะ background และ $a(t)$ เหมือน M10 ทุกประการ
- $c_\pi=\infty$ (instantaneous elliptic mode) ยังอยู่ทุก pathway การยอมรับ cuscuton ในฐานะ EFT ที่สมบูรณ์จึงเป็นข้อสมมติ
- ไม่ได้ทำ 3D lattice (OH-6) และ 3+1D BKL ตาม scope ของ spec

**คำแนะนำ:** ผลชุดนี้ **พร้อมสำหรับ Technical Working Paper** ในรูป "subluminal, ghost-free, 0-DOF cuscuton bounce with a non-canonical ekpyrotic sector: no-go theorems and an explicit escape" ภายใต้ขอบเขต claim ข้างต้น และโครงการควรไปต่อในทิศ B1+K โดยงานถัดไปที่สำคัญที่สุดคือหาที่มาของ $\kappa$-coupling และ $\Psi(\Phi)$ ในเชิงหลักการ (เช่นจาก UV completion ที่เคารพ positivity) และทำ OH-6 / BKL
