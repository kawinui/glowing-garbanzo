# Phase 4 Mission 7 (M12): ยกระดับ B1+K จาก "reconstruction" สู่ First-Principles Forward Lagrangian
### Cuscuton bounce แบบ 0-DOF ที่ตั้งจาก covariant action แบบ closed form ที่มีค่าคงที่ไม่กี่ตัว แล้วอินทิเกรตไปข้างหน้าจากเฟส ekpyrotic เท่านั้น

> ไฟล์นี้สร้างจาก `M12_report_template.md` ด้วย `M12_report_tables.py` และอ่านค่าจาก `results/M12_results.json` ตัวเลขทุกตัวในเนื้อความและในตารางมาจาก placeholder ไม่มีตัวเลขที่พิมพ์เอง
> โค้ดหลักอยู่ที่ `M12_first_principles_B1K.py` ตารางทั้งหมดอยู่ใน `results/M12_tables.md` และ log อยู่ใน `results/M12_log.txt`
> บางส่วนรันขนานกันเป็นไฟล์ย่อย (`--out`) แล้วรวมเข้า `M12_results.json` ใน Part 5 โดยไม่แก้ตัวเลข (ดู `meta.merged_from`)

---

## 0. คำตัดสินผู้บริหาร (Executive verdict)

**{{headline}}**

**FP-2:** {{fp2_status}}

{{TABLE:CRIT}}

เกณฑ์ที่ผ่าน: {{n_crit_pass}}/{{n_crit}} (ไม่ผ่าน: {{failed}})
Grand Scorecard 2026: PASS {{n_PASS}}/{{n_rows}}, TENSION {{n_TENSION}}, FALSIFIED {{n_FALSIFIED}}, PATHOLOGY {{n_PATHOLOGY}}, CONDITIONAL {{n_CONDITIONAL}}, INFO {{n_INFO}}
รายการที่ไม่ใช่ PASS: {{fail_list}}

**ตัวเลขหลัก (FP-1, ค่าคงที่ 7 ตัว + สเกล $E_B$):**
- ไม่มีผีและไม่มี gradient instability: $\min G_S$ = {{GS1}} / {{GS2}}, $\min F_S$ = {{FS1}} / {{FS2}} บนกริด 8001×121 / 16001×241 ($|t-t_B|\le20$, $k/k_B\in[10^{-4},10^2]$)
- subluminal ทุกจุด: $c_s^2\in[{{cs2min1}},\,{{cs2max1}}]$, จุดที่ $c_s^2\ge1$ มี {{nsup1}} / {{nsup2}} จุด, และ $\min(1-c_s^2)$ ที่ 50 หลักแบบไม่มี cancellation = {{gap1}} / {{gap2}}
- $E_{B,\max}^{(3)}$ = {{EB3}} GeV, $E_{B,\max}^{(4)}$ = {{EB4}} GeV (กริด 2×: {{EB3_2x}} / {{EB4_2x}}) เทียบกับ M11 ที่ {{EB3_11}} / {{EB4_11}} GeV ได้อัตราส่วน {{EBratio}}
- S3/S4 ไม่มีขั้ว: principal part สัมพัทธ์สูงสุด {{reg}} ({{reg_dps}}) ที่ $t_B$ และที่ $\dot H=0$ ทั้งสองจุด โดยไม่ต้องจูน (ที่ 50 หรือ 70 หลักกับ contour 48 จุดได้ {{reg50}} ซึ่งเป็นพื้นจาก aliasing §5.2)
- basin ของ initial data: bounce เรียบ {{basin_smooth}} และผ่านทุกเกณฑ์บนกริดของ spec {{basin_pass}} ({{basin_pass_pct}}%) ส่วน robustness ของพารามิเตอร์ได้ {{robust}} ({{robust_pct}}%)
- $f_{\rm NL}^{\rm equil}$ (super-horizon, $t_e\to\infty$) = {{fnl_inf}} ($z$ = {{fnl_z}} เทียบ Planck $-26\pm47$); M11 ได้ {{fnl11}}
- plug-in 20 วัฏจักร + stress 0.3: Friedmann (constraint-exact) {{plc_1e+15}} (Radau {{plcR_1e+15}}) ที่ $E_B=10^{15}$, $\min\dot\phi_c$ = {{plmin_1e+15}}, fold: {{plfold_1e+15}}

**ข้อจำกัดที่ต้องอ่านคู่กัน (zero sycophancy):**
1. "First principles" ในงานนี้หมายถึง **ไม่มี reconstruction**: action เป็น closed form และ background ได้จากการอินทิเกรต ODE ไปข้างหน้าเท่านั้น (ตรวจ source แล้ว ดูตาราง ZR) แต่ profile แบบ sech ของ FP-1 **เลือกด้วยมือ** มันไม่ได้มาจากทฤษฎี UV ที่ derive ได้ ส่วน DBI และเครื่องหมายของ portal มีที่มาจากโครงสร้าง UV (brane, heavy exchange) แต่ FP-1 ยังไม่ใช่ UV completion
2. **Portal ใหญ่ ($\hat\kappa=200$)**: ถ้าตีความเป็นการแลก heavy scalar ที่ mixing $\epsilon\le1$ จะได้ $M_H\ge\sqrt{\hat\kappa s_B}\,H_B$ = {{MH}} $H_B$ ลำดับสเกล $H_B\ll M_H\le\Lambda_{\rm sc}$ จึง**แคบลงเมื่อ $E_B$ สูงขึ้น** (ตาราง SCALES): ที่ $E_B=10^{15}$ GeV หน้าต่างกว้างเพียง $\Lambda_{\rm sc,min}/M_{H,\min}$ = {{ord15}} เท่า และปิดที่ $E_B\approx$ {{EB_order}} GeV ก่อนถึง $E_{B,\max}$ ส่วน hierarchy 3 เท่าอยู่ได้ถึง $E_B\approx$ {{EB_h3}} GeV ส่วน FP-2 ที่จุดดีที่สุดใช้ portal เล็กกว่ามาก ($\hat\kappa$ = {{fp2_kap}} ทำให้ $M_H\ge$ {{fp2_MH}} $H_B$) แต่ผลนี้ตรวจแล้วเฉพาะระดับ quadratic
3. **Cuscuton ยังมี $c_\pi=\infty$** (โหมด constraint แบบ elliptic) และเหนือ $M_H$ ทฤษฎี UV ที่ luminal จะคืน superluminality ของ M11 กลับมาสำหรับ $k\gg M_H$ (ข้อโต้แย้งเชิงโครงสร้าง ยังไม่ใช่ทฤษฎีบท SymPy, §3 แถว heavy mediator)
4. bare Hessian ของศักย์มีทิศ tachyonic ($V_{\Phi\Phi}$ = {{vpp}} ที่ $t_B$) แต่ $\phi_c$ เป็น constraint field ค่า Hessian บน constraint surface จึงเป็น $m_{\rm eff}^2$ = {{meff}} > 0 ที่ $t_B$ และบวกตลอดช่วง $t-t_B\in${{meff_win}} นอกช่วงนี้ (ทั้งก่อนและหลัง bounce) $\Phi$ ออกจากก้นของ well ($|c\Phi|\gtrsim1$ ซึ่ง $V_{\rm ek}''<0$) และ $m_{\rm eff}^2<0$ ในระดับไม่เกิน {{meff_ratio_max}} เท่าของความโค้งของ scaling attractor (§5.6)
5. การอินทิเกรตแบบ free (สมการครบ 4 ตัว โดยมอนิเตอร์ Friedmann) มี drift สัมบูรณ์คงที่ระดับ {{plfree_1e+15}} (หน่วยของพลังงานที่ bounce, $E_B=10^{15}$ GeV) หลัง bounce ซึ่ง portal ทำให้ stiff ค่านี้กลายเป็นค่าสัมพัทธ์ $O(1)$ เมื่อ $3H^2$ ลดลงหลายอันดับใน kination ผลทาง background ทั้งหมดในรายงานจึงใช้รูปแบบ constraint-exact และเก็บรูปแบบ free ไว้เป็น cross-check (§6.6)
6. **หน้าต่างพารามิเตอร์ไม่กว้างทุกทิศ**: กล่อง ±25% (5 มิติ) ผ่าน {{robust}} ({{robust_pct}}%) และ sweep 1 มิติชี้ว่าทิศที่แคบที่สุดคือ {{edge_narrow3}} (§4.5) FP-1 จึงเป็นจุดทำงานที่ต้องเลือกค่าคงที่ ไม่ใช่ผลแบบ generic ในทุกทิศของพารามิเตอร์ นอกหน้าต่างจะล้มด้วย clock fold ($D_c\to0$), superluminality หรือ DBI ชน speed limit (§4.5) ส่วน basin ของ initial data กว้าง ({{basin_pass}})
7. {{falsified_note}}

---

## 1. นิยาม อนุสัญญา และ action

Signature $(-,+,+,+)$, $X\equiv g^{\mu\nu}\partial_\mu\Phi\partial_\nu\Phi<0$, $\rho+p=2XP_X$ (spec เขียน $-2XP_X$ ซึ่ง**เครื่องหมายผิด**ใน signature นี้ ตรวจด้วย SymPy แล้ว §2.1), $c_\Phi^2=P_X/(P_X+2XP_{XX})$, และเงื่อนไข Adams $P_{XX}>0\Leftrightarrow c_\Phi^2<1$
หน่วย: $M_{\rm Pl,red}=1$ และเวลามีหน่วย $1/H_B$ ภายใต้นิยาม $E_B^4=\tfrac34M^2H_B^2$ (ใช้เหมือน M8–M11) ดังนั้น $\mu=M/H_B$

**FP-1 (closed form, ค่าคงที่ 7 ตัว):**
$$S=\int d^4x\sqrt{-g}\Big[\tfrac R2-\mu_0\,{\rm sech}^4\phi_c\,\sqrt{-X_c}-L_4\big(\sqrt{1+X/L_4}-1\big)+\tfrac35\mu_0h_0\,{\rm sech}^5\phi_c+V_0\,{\rm sech}(c\Phi)+\tfrac{\hat\kappa}2\,{\rm sech}^6\phi_c\,(\Phi-\lambda\phi_c)^2\Big]$$
ประกอบด้วย cuscuton clock ($H_b=h_0\tanh\phi_c\,{\rm sech}\,\phi_c$ ไกลจาก bounce), ekpyrotic well ที่ชันและมีทางออก ($c=5$), DBI สำหรับ $\Phi$ ($c_\Phi\le1$ โดยโครงสร้าง) และ portal ที่มีเครื่องหมายแบบการแลก heavy scalar ระดับ tree ทุกเทอมของ cuscuton และ portal หายไปแบบ exponential เมื่อ $|\phi_c|\to\infty$ จึงกลับไปเป็น $V_{\rm ek}$ + GR
**FP-2 (heavy-mediator image):** $P=-X/2+c_2X^2+{\rm sg}\sqrt{2c_2\hat\kappa}\,XU$, $V\supset-\tfrac{\hat\kappa}2U^2$, $U={\rm sech}^n\phi_c(\Phi-\lambda\phi_c)$ โดยใช้ $n=4$ (ค่าคงที่ 8 ตัว; $n=3$ ซึ่งเป็น profile เดียวกับ portal ของ FP-1 ไม่มี GR limit, §4.6) cross term $XU$ **บังคับต้องมี**เมื่อ integrate out $\chi_H$ (§3)

Background คำนวณไปข้างหน้าเท่านั้น โดยใช้ $\phi_c$ เป็น clock ($\dot\phi_c>0$), ได้ $H$ จาก cuscuton constraint แบบ exact, $\dot\phi_c$ จากอนุพันธ์ของ constraint, $\ddot\Phi$ จากสมการของ $\Phi$, และเริ่มบน attractor เชิงวิเคราะห์ของโมเดลเองที่ $\phi_c=-20$ ($H<0$, $|\phi_c|\gg\sigma$) **ไม่มี** $a(t)$, $\bar\Phi(\phi_c)$, $\Psi(\Phi)$ หรือ $H(t)$ ใดถูกป้อนเข้าไป
{{TABLE:ZR}}

---

## 2. Part 0 — Audit สูตร generic ของ M11 (erratum)

{{TABLE:A0}}

สูตร $F_S$ แบบ generic ที่ M11 ใช้สแกนตกเทอมที่เป็นเชิงเส้นใน $\dot{\mathcal K}$ เพราะแทน $\mathcal K$ เป็นค่าคงที่**หลัง**การหาอนุพันธ์ ทำให้ค่าต่างกันได้ถึง {{m11_dev}}% แต่คำตัดสินของ fiducial M11 ไม่เปลี่ยน เพราะค่าสุดขั้วอยู่ที่ $H\dot{\mathcal K}=0$ ส่วนหน้าต่าง robustness เปลี่ยนเป็น {{m11_window}} สูตรที่แก้แล้วถูกใช้ทุกที่ใน M12 และตรวจกับการ derive แบบ function-form แบบ exact แล้ว

---

## 3. Part 1 — Anatomy เชิงสัญลักษณ์แบบ exact (SymPy residual 0)

{{TABLE:S1}}

**สรุปทฤษฎีบท ($H=0$):**
- $c_s^2(\infty)=c_\Phi^2(1+4\dot H/w)$ ไม่ขึ้นกับ $\mathcal K$ หรือ $P_{\phi X}$ ดังนั้น subluminality ใน UV ต้องการ $c_\Phi^2\le w/(w+4\dot H)$ **ที่ bounce** ซึ่ง FP-1 ทำได้ด้วย DBI ใกล้ speed limit
- IR ($F_S(k\to0)>0$) ต้องการ $\mathcal K$ เกินค่า threshold จึงบังคับให้ $V_{\phi_c\Phi}\dot\Phi>\mu^2(w^2+8\dot H^2)/(4\dot H)\ge\sqrt2\mu^2w$ (เครื่องหมายบวก)
- Clock: $D_c=3\mu^2w/(2\dot\phi_c)+\mathcal K/\dot\phi_c^2>0$ เมื่อ $\mathcal K\ge0$ ไม่มี fold แบบไดนามิก และที่ threshold จะได้ $C_\phi>0\Leftrightarrow w>2\dot H$ (เข้ากันได้กับ IR stability)
- Heavy mediator: integrate out $\chi_H$ แล้วได้ $P_{XX}=g_X^2/(M^2\Lambda^2)>0$ อัตโนมัติ, $V_{\rm ind}=-g_V^2U^2/(2M^2)$ ให้เครื่องหมาย $V_{\phi\Phi}>0$ ที่ต้องการ (เมื่อ $\lambda>0$) แต่ต้องแลกกับ $V_{\Phi\Phi}<0$ (§5.6) และ cross term $\sqrt{2c_2\hat\kappa}XU$ ต้องมีเสมอ

---

## 4. Part 2 — โมเดล forward, การอินทิเกรต, basin, robustness

### 4.1 Fiducial forward run
{{TABLE:FID}}

### 4.2 Profiles ผ่าน bounce
{{TABLE:PROF}}

### 4.3 Scan $(t,k)$ บนกริดของ spec + ตรวจ 50 หลัก
{{TABLE:SCAN}}

### 4.4 Basin ของ initial data
{{TABLE:BASIN}}

เพราะ cuscuton เป็น 0-DOF ที่ clock $\phi_{c,i}$ ค่า $(\Phi_i,\dot\Phi_i)$ จึงสัมพันธ์กันผ่าน Friedmann ที่ $H_i=H_b(\phi_{c,i},\Phi_i)$ ดังนั้นการเลื่อน $\Phi_i$ ออกจาก attractor และการใส่ของไหล ($\Omega_r,\Omega_\sigma\le0.3$) ก็คือการสแกน $\dot\Phi_i$ ที่อนุญาต ของไหลถูกเจือจางมากโดย ekpyrosis ก่อนถึง bounce (ตาราง BASIN) จึงใช้ quadratic action แบบ $\Phi$ + cuscuton ได้ที่ bounce

### 4.5 Robustness ของพารามิเตอร์
กล่อง ±25% (5 มิติ, 243 จุด) รอบ fiducial:
{{TABLE:ROBUST}}

รูปแบบของความล้มเหลว:
- {{rob_superlum}} configuration เป็น **superluminal** ({{rob_sup_counts}}) ส่วนใหญ่เมื่อ $V_0$ เล็กลงหรือ $L_4$ ใหญ่ขึ้น ใน sweep 1 มิติสองทิศนี้ทำให้ $\Phi$ relativistic น้อยลง ($\gamma_{\max}$ ของจุด superluminal = {{edge_sup_gamma_VL}} เทียบกับ {{edge_gamma_fid}} ที่ fiducial) คือ $c_\Phi^2=1/\gamma^2$ เข้าใกล้ 1 ซึ่งสอดคล้องกับเงื่อนไข UV ที่ bounce $c_\Phi^2\le w/(w+4\dot H)$ (§3) ส่วนในทิศ $\hat\kappa,\lambda,c,\mu_0$ superluminality เกิดโดย $\gamma$ ไม่ลดลง ($\gamma_{\max}\in${{edge_sup_gamma_other}}) จึงไม่ได้มาจาก $c_\Phi^2\to1$ อย่างเดียว (ตำแหน่ง $(t,k)$ ของค่าสูงสุดไม่ได้บันทึกใน map นี้)
- {{rob_stop}} configuration ไปชน **clock fold หลัง bounce** ที่ $\phi_c\in$ {{rob_stop_range}} ($t-t_B\in${{stop_rob_t}}; หลัง bounce {{stop_rob_after}}) ทั้งหมดอยู่ที่ $V_0$ = {{rob_stop_V0}} (well ลึกขึ้น): $D_c\to0$ ทำให้ $|\dot\phi_c|\to\infty$ แล้วเปลี่ยนเครื่องหมาย คือ constraint surface ของ cuscuton พับและนาฬิกาต้องเดินถอยหลัง ไม่ใช่ cusp ($\dot\phi_c\to0$) ตามที่ label ของ event เดิมเขียนไว้ (ตาราง STOPS)
- {{rob_noscan}} configuration bounce แล้วแต่ไปไม่ถึงหน้าต่าง $|t-t_B|\le20$ ก่อน $\phi_c=8$
- ค่าที่ไม่มี configuration ใดผ่านเลย: {{rob_dead}}


Sweep 1 มิติ (ตัวอื่นคงที่ที่ fiducial) เพื่อหาขอบของหน้าต่าง:
{{TABLE:EDGES}}

เรียงจากหน้าต่างแคบไปกว้าง (สัดส่วนจุดที่ผ่าน): {{edge_narrow}}

วิธีการ: {{edge_npts}} จุดรันขนาน {{edge_workers}} process แต่ละจุดใช้ DOP853 (rtol $10^{-11}$ เหมือน robustness map) ภายในงบเวลา {{edge_budget}} วินาที ถ้าเกินงบจะรันใหม่ด้วย Radau (rtol $10^{-10}$) ภายในงบเท่ากัน
(เวลามัธยฐานต่อจุด {{edge_median}} วินาที; ใช้ Radau {{edge_radau}} จุด) {{edge_unclass_sentence}}
รอบแรกแบบ serial ซึ่งไม่มีงบเวลาค้างอยู่ที่ {{edge_fp_at}} นาน {{edge_fp_h}} ชั่วโมงจึงถูกหยุด แถวที่คำนวณเสร็จแล้วถูกดึงออกจากหน่วยความจำของ process ก่อนหยุด (`results/M12_edges_firstpass_partial.json`)
และให้ผลตัดสินตรงกับรอบใหม่ {{edge_fp}} จุด ($|\Delta\,{\rm margin}_3|\le${{edge_fp_dm}})

**การจำแนกการหยุดของนาฬิกา (fold หรือ cusp):** event ของ forward run คือการเปลี่ยนเครื่องหมายของ $\dot\phi_c$ ซึ่งเกิดได้ทั้งผ่านศูนย์ (cusp) และผ่าน pole (fold) จึงนำการหยุดทั้ง {{stop_n}} กรณีจาก robustness map และ edge sweeps มารันซ้ำ แล้วไล่เข้าหาจุดหยุดบนคำตอบ ($10^{-2}\to10^{-6}$ ก่อนจุดหยุด): $|D_c|$ ลดลงอย่างน้อย {{stop_Dc}} เท่า และ $|\dot\phi_c|$ เพิ่มขึ้นอย่างน้อย {{stop_pd}} เท่า ทุกกรณี จึงเป็น **fold {{stop_fold}} กรณี, cusp {{stop_cusp}} กรณี** และรูปแบบ constraint-exact จากข้อมูลเริ่มต้นเดียวกันให้ pole ของ $\dot\phi_c$ ที่ $\phi_c$ เดียวกัน {{stop_conf}} กรณี (max $|\Delta\phi_c|$ = {{stop_dphi}}) ส่วน fiducial, basin ทั้งหมด และ plug-in ไม่มี fold ($\min D_c>0$, $C_\phi$ ไม่เปลี่ยนเครื่องหมาย)
{{TABLE:STOPS}}

### 4.6 FP-2 (heavy-mediator image)
การ integrate out $\chi_H$ ทำให้ได้ cross term $\sqrt{2c_2\hat\kappa}\,XU$ ซึ่ง**ตัดทิ้งไม่ได้** และมันเพิ่ม $P_{\phi_c}\propto X\,\partial_{\phi_c}U$ เข้าไปใน cuscuton constraint $3\mu^2H=(V-P)_{\phi_c}$
เมื่อ $U\propto{\rm sech}^n\phi_c$ และ $\mu^2\propto{\rm sech}^4\phi_c$ ส่วนแบ่งของ cross term ใน $H$ จะโตตาม $X\,{\rm sech}^{n-4}\phi_c$
- กรณี $n=3$ (profile เดียวกับ portal ของ FP-1 คือ $\hat\kappa U^2\propto{\rm sech}^6$): ส่วนแบ่งนี้โตเป็น $\cosh\phi_c$ จึง**ไม่มี GR limit** และ Friedmann ไม่มีรากเลยบน attractor (ตรวจด้วยการสแกนหาการเปลี่ยนเครื่องหมาย ไม่ใช่แค่ bracket ที่ปลาย)
- กรณี $n\ge4$: ใช้ได้ งานนี้ใช้ $n=4$ (เป็นค่าที่ลดลงช้าที่สุดที่ยังใช้ได้) สำหรับการค้นหาแบบ global
{{TABLE:FP2PROF}}

การค้นหาแบบ differential evolution บน $(h_0,V_0,c_2,\hat\kappa,\lambda)$ แยกเครื่องหมาย $g_Xg_V$ (กริด bounce-dense 401×21):
{{TABLE:FP2}}

จุดที่ดีที่สุดถูกตรวจซ้ำด้วยขั้นตอนเดียวกับ FP-1 (forward run จาก $\phi_c=-20$, Radau, EL 40 หลัก และกริดของ spec ที่ 50 หลัก) ยกเว้นการเทียบกับรูปแบบ constraint-exact ซึ่งใช้ไม่ได้กับ FP-2 เพราะ cross term ทำให้ $H$ จาก cuscuton constraint ขึ้นกับ $\dot\Phi$:
{{TABLE:FP2V}}

เงื่อนไขของ FP-2: {{fp2_conditions}}

---

## 5. Part 3 — S2/S3/S4 แบบ covariant 50 หลัก, ขั้ว, $\Lambda_{\rm sc}$, ลำดับสเกล, 1-loop

### 5.1 FD แบบ covariant 50 หลัก (Richardson $h,\,h/2$ และ 2× time nodes)
Test background แบบ closed form ของโครงสร้าง FP ($a=(1+t^2)^{1/4}$, $\dot\Phi^2=1-e^{-t^2}/2$, DBI $L=2$, $\mathcal K=3e^{-((t-1/5)/1.1)^2}$, $\tilde\mu^2=w+2\dot H$) ทำให้ทุกฟังก์ชันใน ADM Lagrangian ($w,c_\Phi^2,\mathcal K,P_{XXX}\dot\Phi^6,P_{XXXX}\dot\Phi^8,V_3,V_4,\tilde\mu^2$) มี profile ที่ไม่ใช่ค่าคงที่
{{TABLE:FD}}

### 5.2 ขั้วที่ $t_B$ และ $\dot H=0$ ทั้งสอง (Taylor jets ของ forward ODE)
Background ที่จุดซับซ้อน $t_*+Re^{i\theta}$ ได้จาก jet อันดับสูงของ ODE เดียวกันที่ 50+ หลัก ผ่าน state บน constraint surface จึงเป็นคำตอบ exact ในบริเวณนั้นของโมเดลเดียวกัน (ค่า truncation วัดจริง ไม่ได้สมมติ):
{{TABLE:CENTRES}}

**50 หลัก, contour 48 จุด (ตั้งค่าเดียวกับ M10/M11):**
{{TABLE:REG}}

**70 หลัก, contour 48 จุด:** ได้พื้นของ principal part เท่าเดิมทุกหลัก ({{reg70}} เทียบกับ {{reg50}}) แสดงว่าพื้นนี้**ไม่ได้มาจาก working precision**
{{TABLE:REGHP}}

**50 หลัก, contour 96 จุด:** quadrature แบบ trapezoid บนวงกลมรัศมี $R$ ที่มี $N_P$ จุดจะ alias สัมประสิทธิ์ Taylor $c_{N_P-q}R^{N_P}$ เข้าไปในค่า "principal part" อันดับ $q$ เมื่อ vertex มี complex singularity ใกล้แกนจริง (รัศมีลู่เข้าของ background ที่วัดจาก jet คือ {{rho_rng}} และตัวส่วนของ vertex อาจใกล้กว่านั้น) พื้นที่ $N_P=48$ จึงเป็น aliasing ไม่ใช่ขั้ว การเพิ่มเป็น $N_P=96$ ทำให้พื้นลดเป็น {{reg96}} ซึ่งขั้วจริงจะไม่ลดตามแบบนี้
{{TABLE:REG96}}

### 5.3 Ward identity ($\zeta$ = const)
{{TABLE:WARD}}

### 5.4 Strong coupling และหน้าต่าง $E_B$
{{TABLE:SC}}

{{TABLE:SCEB}}

ค่าต่ำสุดของ $\Lambda$ ใน bounce region อยู่ที่**ขอบ** $t-t_B$ = {{tmin15}} (ขาเข้าแบบ ekpyrotic) ไม่ได้อยู่ที่ $t_B$ โดย $\Lambda^{(3)}(t_B)$ = {{L0_15}} $H_B$ ที่ $E_B=10^{15}$ GeV
ที่ $E_B=10^{15}$ GeV ได้ $T_b/\Lambda_{\min}$ = {{Tb15}} (M11: {{Tb15_11}}) จึงต้องเป็น cold bounce ตามด้วย delayed reheating $T_{\rm rh}\le\Lambda_{\min}$ = {{Lmin15}} GeV

### 5.5 ลำดับสเกล
{{TABLE:SCALES}}

### 5.6 Tachyon / vacuum audit (ข้อ ค)
{{TABLE:TACH}}

นอกช่วงรอบ $t_B$ ค่า $m_{\rm eff}^2<0$ เกิดเมื่อ $\Phi$ ออกจากก้นของ well เกินจุดเปลี่ยนเว้า ($|c\Phi|\gtrsim1$; ก้น well ของ $-V_0{\rm sech}(c\Phi)$ เว้าขึ้นเฉพาะ $|c\Phi|<{\rm arcsech}(1/\sqrt2)$ และบน tail จะได้ $V''\simeq c^2V<0$) ซึ่งเป็นทิศ time-shift ของ scaling attractor (อัตราส่วนต่อความโค้งของ attractor ไม่เกิน {{meff_ratio_max}} ในตาราง) ไม่ใช่ทิศใหม่ของสุญญากาศ: โหมดสเกลาร์ทางฟิสิกส์มีตัวเดียวคือ $\zeta$ ซึ่ง $G_S,F_S>0$ และ $c_s^2>0$ ทุกจุดของกริด (§4.3) และ $\zeta$ = const เป็นคำตอบ (Ward identity §5.3) ส่วนเครื่องหมาย $V_{\phi\Phi}>0$ ถูกบังคับโดยทฤษฎีบท IR (§3) และ $\hat\kappa>0$ คือเครื่องหมายของการแลก heavy scalar ระดับ tree

### 5.7 1-loop radiative stability (power counting)
{{TABLE:LOOP}}

---

## 6. Part 4 — Matter, $f_{\rm NL}$, transfers, plug-in, GR ปัจจุบัน

### 6.1 Minimal matter ($C=1$, $w=1/3$, $1/15$; $k=1$, $0.01$)
{{TABLE:MATTER}}

### 6.2 $f_{\rm NL}$ แบบ in-in สัมบูรณ์
{{TABLE:FNL}}

### 6.3 Transfers
{{TABLE:TR}}

### 6.4 Bounce module จาก forward solution
{{TABLE:MOD}}

### 6.5 20 วัฏจักร (bounded cyclic ekpyrotic, cliff $c=5$ เท่ากับ well ของ FP-1)
{{TABLE:CYC}}

### 6.6 Forward plug-in (สถานะ entry จริงของทุกวัฏจักร + stress)
{{TABLE:PLUG}}

### 6.7 GW / Regime A–B / BGV
{{TABLE:GW}}

### 6.8 GR/PPN/WEP ณ $t_0$
{{TABLE:LATE}}

---

## 7. Part 5 — Head-to-head, Grand Scorecard 2026, convergence

### 7.1 M11 vs FP-1 vs FP-2
{{TABLE:H2H}}

### 7.2 Grand Scorecard 2026 (stat ⊕ syst; $|z|\le2$ PASS, $2<|z|\le5$ TENSION, $|z|>5$ FALSIFIED)
{{TABLE:SCORE}}

### 7.3 Convergence
{{TABLE:CONV}}

---

## 8. Checklist zero sycophancy (ก)–(จ)

| ข้อ | การตรวจ | ผล |
|:---|:---|:---|
| (ก) clock fold $\partial C/\partial\phi_c=0$ | การเปลี่ยนเครื่องหมายของ $C_\phi$ และ $\min D_c$ ทั้ง run, ทุกวัฏจักร และ stress; นอกหน้าต่างพารามิเตอร์ fold คือรูปแบบความล้มเหลวหลัก ({{stop_fold}} กรณี ยืนยันด้วยรูปแบบ constraint-exact) | ตาราง FID, PLUG, STOPS |
| (ข) cusp $\dot\phi_c=0$ | $\min\dot\phi_c$ ทั้ง run, basin และ plug-in; การหยุดทุกกรณีนอกหน้าต่างเป็น fold ไม่ใช่ cusp ({{stop_cusp}} cusp) | ตาราง FID, BASIN, PLUG, STOPS |
| (ค) tachyon / vacuum ($\kappa<0$, เครื่องหมาย $V_{\phi\Phi}$, $\chi_H$) | screened Hessian, เครื่องหมายจากทฤษฎีบท IR, ทิศ $U$ ใน UV | §5.6, §3 |
| (ง) superluminality | $1-c_s^2$ แบบไม่มี cancellation ที่ 50 หลักบน 8001×121 และ 16001×241 | ตาราง SCAN |
| (จ) 1-loop | power counting ที่ $\Lambda_{\rm sc,min}$ | ตาราง LOOP |

---

## 9. ข้อแนะนำ

{{recommendation}}

---

## 10. Reproducibility
```
python3 M12_first_principles_B1K.py --parts 0,1,2          # Part 0-2 (results/M12_results.json)
python3 M12_first_principles_B1K.py --parts 3 --workers 3  # Part 3
python3 M12_first_principles_B1K.py --parts 4              # Part 4
python3 M12_first_principles_B1K.py --parts 5              # merge + verdict + scorecard + head-to-head + convergence
python3 M12_report_tables.py                               # results/M12_tables.md + รายงานนี้
```
การรันจริงแบ่งเป็นหลาย process (`--only ... --out M12_results_pXX.json`) แล้วรวมใน Part 5 โดยไม่แก้ตัวเลข: {{merged_list}}
