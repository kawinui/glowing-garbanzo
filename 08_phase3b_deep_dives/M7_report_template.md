# รายงาน Phase 3B — Deep Dive Mission 2: Non-Linear Gravitational Waves, Semiclassical Back-Reaction & Multi-Cycle GW Accumulation ที่สเกล Bounce (`OH-9` / BBN / P-ACT-LB $N_{\rm eff}$, เชื่อม `OH-7`)

**โครงการ:** Observable-First / Relational / Non-identical Cyclic Cosmology
**โฟลเดอร์ผลงาน:** `08_phase3b_deep_dives/` — `M7_OH9_nonlinear_gw_bounce_backreaction.py` (ทุกการคำนวณ), `results/M7_results.json` + `results/M7_log.txt`, `M7_report_tables.py` (สร้างทุกตารางใน `results/M7_tables.md` **และทุกตัวเลขในเนื้อความของรายงานนี้** จาก JSON ผ่าน `M7_report_template.md` — ไม่มีผลลัพธ์ที่พิมพ์ด้วยมือ)
**ขอบเขต:** ไม่ทำ DHOST cubic action และไม่ทำ 3D lattice ในรอบนี้ (ตามคำสั่ง)

**คำถามชี้ขาด:** ข้อห้ามจาก Mission 1 ($P_T(k_B)>1$, $\Delta N_{\rm eff}\approx0.26$ ต่อ bounce ที่ γ = 0.2375 ⇒ P-ACT-LB z = +3.43, $n_{\max}=0$–1 รอบ) เป็น **ข้อห้ามจริงของ bounce ระดับพลังค์** หรือเป็น **artefact ของสูตร sharp-cutoff เชิงเส้น**?

> หลักที่ใช้: ทุกข้อความ `VERIFIED` ถูกบังคับด้วย `assert` (SymPy residual = 0 หรือเกณฑ์ตัวเลขที่ระบุ); สมการ mode, counterterm adiabatic อันดับ 0/2/4, สมการ back-reaction และ scaling ของปฏิสัมพันธ์อนุมานด้วย SymPy; DOP853 `rtol=1e-12`, `atol=1e-13` ตรวจซ้ำด้วย Radau และด้วยตัวแก้สมการในเวลาคอนฟอร์มัลที่เขียนแยก; z-score ทุกตัวเทียบ `OBSERVATIONAL_BENCHMARKS_2026.md` (stat ⊕ syst); เมื่อเกณฑ์ไม่ผ่านรายงานว่าไม่ผ่าน

---

## 0. คำตัดสิน (Executive Verdict)

**คำตอบ: ไม่ใช่ artefact — ข้อห้ามเป็นของจริงและรุนแรงกว่าที่ Mission 1 ประเมินไว้มาก.** สเปกตรัม Bogoliubov แม่นตรงบน bounce ที่เรียบ ให้ $\Omega_{\rm GW}$ **มากกว่า** สูตร sharp-cutoff ×{{ratio1}} (LQC รังสี), ×{{ratio2}} (LQC stiff), ×{{ratio3}} (ekpyrotic → รังสี). สาเหตุ: (1) สเปกตรัมที่มี $n_k=O(1)$ ทอดยาวเลยจุดตัด $k_c=a_bH_{\max}=k_B/2$ ของสูตร sharp-cutoff ไปถึง $x\sim$ 1–3 (ยอด $x^4n_k$ ที่ $x$ = {{xpeak1}}) — ส่วน $x>1/2$ ให้ {{I3_above_cut_pct}} % ของพลังงานทั้งหมด (BG-1) ก่อนจะถูกตัดแบบ exponential ด้วยหาง Stokes; (2) แอมพลิจูด IR แม่นตรง $\lvert\beta_k\rvert^2\to D^2(k_B/k)^2$ ($D^2$ = {{D2}}, closed form) ใหญ่กว่าที่ sharp-cutoff สมมติ ({{IRsharp}}) ×{{IR_ratio}}. ยิ่งไปกว่านั้น ที่ระดับ LQC การคำนวณทั้งหมด **หลุดจากโดเมนที่ทฤษฎีใช้ได้**: $H_{\rm cl}/M$ = {{Hcl_g1}}, $\max P_T$ = {{PT_g1}}, พลังงาน GW หลัง bounce = {{OmB_g1}} เท่าของรังสี และ $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = {{rho_g1_mid}} ($\mu_R=k_B$; ช่วง {{rho_g1_lo}} … {{rho_g1_hi}} ตาม ambiguity ของ counterterm $R^2$) ซึ่งโตต่อถึง {{rhoGWmax_g1}} $\rho_c$ ที่ $t$ = {{t_rhoGWmax_g1}} $t_B$ ⇒ $(\rho_{\rm rad}+\rho_{\rm GW})/\rho_c$ สูงสุด = {{Rtotmax_g1}} > 1 **ขัดกับขอบเขตความหนาแน่นของ LQC เอง** (คำตอบแบบ test-field ไม่สอดคล้องในตัว)

{{TABLE:V}}
| คำถาม | คำตอบ | หลักฐาน |
|:---|:---|:---|
| sharp-cutoff ประเมินต่ำหรือสูงเกิน? | **ต่ำเกิน** ×{{ratio1}} / ×{{ratio2}} / ×{{ratio3}} (BG-1/2/3) — การทำให้ bounce เรียบ **ไม่** ช่วย | ตาราง S, N |
| **LQC γ = 0.2375** | **FALSIFIED** (free-streaming): $\Omega_{\rm GW}h^2$ = {{Om_g1}} (BBN ×{{BBNx_g1}}), $\Delta N_{\rm eff}$ = {{dN_g1}}, z(Planck) = {{zP_g1}}, z(P-ACT-LB) = {{zA_g1}} **และ NO-GO เชิงทฤษฎี** (semiclassical/เชิงเส้นใช้ไม่ได้: $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = {{rho_g1_mid}}, $h_{\rm rms}$ = {{hrms_g1}}) | ตาราง V, O, R, L |
| **LQC γ = 0.274** | **FALSIFIED** เช่นกัน: $\Omega_{\rm GW}h^2$ = {{Om_g2}} (BBN ×{{BBNx_g2}}), $\Delta N_{\rm eff}$ = {{dN_g2}}, z(P-ACT-LB) = {{zA_g2}}; $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = {{rho_g2_mid}} | ตาราง V, O |
| ทางหนีเดียวที่เหลือของ LQC | **CONDITIONAL (คำนวณไม่ได้ใน EFT):** ถ้ากราวิตอน thermalise กับพลาสมา SM ที่ bounce จะได้เพดาน $\Delta N_{\rm eff}^{\rm eq}$ = {{dNeq}} (z P-ACT = {{zAeq}}, ผ่าน) — แต่ต้องการการกระเจิงที่ $T_b$ = {{Tb_g1}} $M$ (trans-Planckian) และจำนวนปฏิสัมพันธ์ระหว่าง bounce อยู่ในช่วง {{Nint_lo_g1}} … {{Nint_hi_g1}} (ขึ้นกับ $c_\sigma$ ที่ไม่รู้) | ตาราง T |
| Back-reaction self-consistent | ลู่เข้า (Picard < 1e-8) จนถึง ε = {{br_eps_conv}} ($E_B$ = {{br_EB_conv}} GeV) โดยการเลื่อนของ $r_{\rm GW}(0)$ เพียง {{br01_shift}} % ที่ ε = 0.1 ({{br05_shift}} % ที่ ε = 0.5); ไม่ลู่เข้าใน 30 รอบที่ ε = {{br_eps_nc}}; **runaway (ไม่มี bounce)** ที่ ε ≥ {{br_eps_div}} ($E_B$ ≥ {{br_EB_div}} GeV) — LQC อยู่ที่ ε = {{eps_g2}}–{{eps_g1}} ⇒ **NO-GO** | ตาราง B |
| **$E_{B,\max}$ (bounce เดียว)** | {{EBm1a}} / {{EBm1b}} / {{EBm1c}} GeV สำหรับ $x_{\rm IR}$ = 1e-4 / 1e-2 / 1 (ข้อจำกัดรวม BBN + P-ACT 2σ + $\max P_T<10^{-2}$) | ตาราง M |
| **$E_{B,\max}$ (10 วัฏจักร)** | {{EBm10a}} / {{EBm10b}} / {{EBm10c}} GeV สำหรับ $x_{\rm IR}=k_{\rm IR}/k_B$ = 1e-4 / 1e-2 / 1 | ตาราง M |
| **$E_{B,\max}$ (10³ วัฏจักร)** | {{EBm1e3a}} / {{EBm1e3b}} / {{EBm1e3c}} GeV (identical decohered cycles; ต่ำกว่าสเกลฟิสิกส์ใด ๆ ⇒ **NO-GO สำหรับวัฏจักรซ้ำจำนวนมากที่ไม่มีการเจือจาง GW**) | ตาราง M, M2 |
| คำแนะนำ Mission 3 | **(ก) Sub-Planckian covariant DHOST Ia + cubic action (`OH-10`)** — เหตุผลในส่วน 9 | ส่วน 9 |

**สถานะใหม่:** `OH-9` (GW ที่สเกล bounce) → **CLOSED-NEGATIVE สำหรับ bounce ระดับ LQC** (ทั้งสอง γ, ทั้งสามพื้นหลังสสาร) และ **OPEN-CONSTRAINED** สำหรับ bounce ที่ $E_B\lesssim$ {{EBpert1}} GeV (ต้องเป็นกลไกที่ปรับ $E_B$ ได้ เช่น DHOST); `OH-7` (Janus มหภาค) → ข้อจำกัด GW ที่ Mission 1 ระบุว่า "ผูกมัดที่สุด" **ยืนยันและเข้มขึ้น**: ไม่มีรอบใดผ่านแม้รอบเดียวที่ระดับ LQC

---

## 1. Setup, หน่วย และข้อสังเกตเรื่อง normalisation

- หน่วยเชิงตัวเลข $H_{\rm cl}=1$, $a_b=1$, $k_B=a_bH_{\rm cl}$ (ตาม Mission 1); สมการ mode ของ bounce แบนเป็น **scale-free** ⇒ $\lvert\beta_k\rvert^2$ เป็นฟังก์ชันของ $x=k/k_B$ ตามรูปทรงของพื้นหลังเท่านั้น; $E_B$ เข้ามาทาง $\epsilon=H_{\rm cl}^2/M^2=(E_B/M)^4/3$ เท่านั้น (ไม่มี back-reaction) — LQC: γ = 0.2375 ⇒ ε = {{eps_g1}} ($E_B$ = {{EB_g1}} GeV), γ = 0.274 ⇒ ε = {{eps_g2}} ($E_B$ = {{EB_g2}} GeV) ⇒ **ε > 1 หมายถึง $H_{\rm cl}>M$: bounce ของ LQC อยู่เหนือสเกลพลังค์แบบลดรูปเอง**
- $\mu=Ma h/\sqrt2$ ต่อ polarisation ($e\cdot e=2$) ⇒ $\mu''+(k^2-a''/a)\mu=0$ (SymPy, residual 0); $P_T=(4k^3/\pi^2M^2a^2)\lvert\mu\rvert^2$ ให้ de Sitter $2H^2/\pi^2M^2$ (มาตรฐาน, $r=16\epsilon_H$) — **ข้อสังเกต:** สัมประสิทธิ์ 2 ในโจทย์ให้ $H^2/\pi^2M^2$ (ต่ำไป 2 เท่า) จึงใช้ 4
- $\Omega_{\rm GW}(k)$ ต่อ $\ln k$ = $\epsilon x^4 n_k/3\pi^2$ = $P_T^{\rm prim}/24$ โดย $P_T^{\rm prim}=(8\epsilon/\pi^2)x^4n_k$ (ตรวจกับ Isaacson $(M^2/4)\langle\dot h^2\rangle$ แล้ว); วันนี้ $\Omega h^2=\Omega_{r0}h^2\,g_{\rm dil}\,\Omega_{\rm GW,b}$ ด้วยค่าคงที่เดียวกับ M6
- พื้นหลัง: **BG-1** LQC รังสี $a=(1+4t^2)^{1/4}$; **BG-2** LQC stiff $a=(1+9t^2)^{1/6}$; **BG-3** ekpyrosis $c=4$ ($w=13/3$) → รังสี ผ่าน $w(t)$ แบบ tanh ความกว้าง $t_w$ (แก้เชิงตัวเลข: ภาค bounce อินทิเกรต $(\ln a,H,\ln r)$ อิสระ ภาคไกลบังคับ constraint $H=\pm\sqrt{R(1-R)}$ ตรง ๆ — ดูส่วน 8); **BG-4** DHOST Ia $a=(1+t^2/t_B^2)^{1/4}$ ซึ่ง SymPy แสดงว่า **เท่ากับ BG-1 ทุกประการ** สำหรับ tensor modes ($c_T=1$, $\alpha_M=0$) เมื่อ $t_B=1/2H_{\rm cl}$ — จึงแก้ BG-4 ด้วย **ตัวแก้เวลาคอนฟอร์มัลแยกต่างหาก** เป็นการตรวจไขว้อิสระ และใช้ BG-4 สำหรับสแกน $E_B$ (DHOST ปรับ $E_B$ ได้ ต่างจาก LQC)
- Bogoliubov: เริ่มที่ WKB อันดับ 4 ($W=k-V/2k+(V''-V^2)/8k^3$) เมื่อ $\lvert V\rvert/k^2,\ \lvert V''-V^2\rvert/8k^4,\ \lvert V'\rvert/2k^3\le\eta=10^{-6}$ ทั้งสองฝั่ง แล้ว project $\beta=i(\mu f'-\mu'f)$

## 2. ส่วนที่ 1 — สเปกตรัม Bogoliubov แม่นตรงบน bounce ที่เรียบ

**ผลหลัก:**
1. **Stokes (UV):** SymPy หา singularity ซับซ้อนของ $a(t)$ ที่ $t_s=i/\sqrt C$ ⇒ $\kappa_{\rm stokes}=4\,{\rm Im}(\tau_s)k_B$ แบบ closed form: BG-1 $4\sqrt\pi\,\Gamma(3/4)/\Gamma(1/4)$ = {{k1ex}}, BG-2 $2\sqrt\pi\,\Gamma(5/6)/\Gamma(1/3)$ = {{k2ex}}; ค่าที่ fit จากหาง UV เชิงตัวเลข {{k1}} และ {{k2}} (ต่าง {{k1dev}} % และ {{k2dev}} %, assert < 2 %) — BG-3 ไม่มี closed form: κ = {{k3}} ($t_w$=0.25) และ **ขึ้นกับความเรียบของการเปลี่ยน $w$**: {{k3tw01}} ($t_w$=0.1), {{k3tw1}} ($t_w$=1) ⇒ ยิ่งเปลี่ยนเร็ว หาง UV ยิ่งยาว
2. **IR แม่นตรง:** จาก zero modes $\mu_1=a$, $\mu_2=a\int d\tau/a^2$ (SymPy: transfer matrix det = 1) ⇒ $\lvert\beta_k\rvert^2\to D^2/x^2$, $D=\int_0^\infty dt/a^3=\sqrt\pi\,\Gamma(1/4)/4\Gamma(3/4)$ ⇒ $D^2$ = {{D2}}; ตัวเลขตรงกับ closed form ถึง {{D2dev}} (จำกัดโดย η ของการ match WKB)
3. **Exact vs sharp:** $\Omega^{\rm exact}/\Omega^{\rm sharp}$ = {{ratio1}} (BG-1), {{ratio2}} (BG-2), {{ratio3}} (BG-3); ยอด $x^4n_k$ อยู่ที่ $x$ = {{xpeak1}} (BG-1) — **เลย** จุดตัด $k_c=k_B/2$ ของสูตร sharp ({{I3_above_cut_pct}} % ของ $I_3$ อยู่ที่ $x>1/2$); $\max_kP_T^{\rm prim}$ ที่ γ = 0.2375 = {{PTmax1}} / {{PTmax2}} / {{PTmax3}} > 1 ทุกพื้นหลัง ⇒ **ข้อสรุปของ Mission 1 ว่า $P_T>1$ ไม่ใช่ artefact**

{{TABLE:S}}
{{TABLE:N}}
{{TABLE:K}}

## 3. ส่วนที่ 2 — Adiabatic regularisation อันดับ 4 และ back-reaction

**วิธี:** SymPy อนุมาน WKB อันดับ 4 จาก recursion แม่นตรง แล้วได้ counterterm ($\mathcal H=a'/a$, $'=d/d\tau$)
$E_\rho=k+\dfrac{\mathcal H^2}{2k}+\dfrac{3\mathcal H^4-2\mathcal H\mathcal H''+\mathcal H'^2}{8k^3}$, $E_p=\dfrac k3+\dfrac{\mathcal H^2-2\mathcal H'}{6k}+\dfrac{3\mathcal H^4-12\mathcal H^2\mathcal H'-2\mathcal H\mathcal H''+\mathcal H'^2+2\mathcal H'''}{24k^3}$;
ตรวจแล้ว: (i) รังสีแม่นตรง, (ii) Bunch–Davies ใน de Sitter เหลือ $O(k^{-5})$, (iii) **แต่ละอันดับอนุรักษ์แยกกัน** $E_n'=\mathcal H(E_n-3E^p_n)$ (residual 0). $\tilde\rho=\frac{1}{2\pi^2a^4}\big[\int_0^{k_{\max}}k^2(I_\rho-E_0-E_2)dk-e_4\ln(k_{\max}/\mu_R)+{\rm tail}\big]$ คือ ลบ $E_4=e_4/k^3$ เฉพาะ $k>\mu_R$ (พจน์ log-IR นี้คือ **ambiguity ของ counterterm แบบ $R^2$**: $d\tilde\rho/d\ln\mu_R=e_4/2\pi^2$ = {{muRcoef}} ที่ bounce ของ BG-1)

**ผล:**
- $\tilde\rho_{\rm ren}(0)$ = {{rho0BG1}} $H_{\rm cl}^4$ (BG-1, $\mu_R=k_B$) ⇒ ที่ LQC $\rho^{\rm ren}_{\rm GW}(0)/\rho_c$ = {{rho_g1_mid}} (γ = 0.2375) / {{rho_g2_mid}} (γ = 0.274); BG-2 {{rho0_2}}, BG-3 {{rho0_3}} — **ความกำกวมของ $\mu_R$ มีขนาด O(1)** ที่ LQC ⇒ แม้แต่เครื่องหมายของพลังงาน GW ที่ bounce ก็ไม่ถูกกำหนดโดยทฤษฎี semiclassical
- พลังงาน GW เป็นลบชั่วคราว **ก่อน** bounce แล้วโตเป็นอนุภาคหลัง bounce: $a^4\tilde\rho$ ที่ 10 $t_B$ = {{late1}} เทียบกับค่าอนุภาค $I_3/\pi^2$ = {{I3pi1}} (ส่วนต่างคือพจน์ vacuum-polarisation/interference ที่ยังสลายตาม $\mathcal H$)
- เกณฑ์ $\lvert\rho_{\rm GW}/\rho_c\rvert(0)<10^{-2}$: $E_B$ < {{EBbr1}} GeV ($\mu_R=k_B$) หรือ < {{EBbrw1}} GeV (แย่สุดใน $\mu_R\in[0.1,10]k_B$) สำหรับ BG-1
- **Back-reaction (Picard):** พื้นหลัง LQC $H^2=R(1-R)$, $R=r_{\rm rad}+r_{\rm GW}$ กับ $r_{\rm GW}=\epsilon\tilde\rho_{\rm ren}/3$; พบว่า (ก) ถ้าใส่พจน์ local อันดับ 4 จากพื้นหลังปัจจุบัน การวนซ้ำจะเสียอนุพันธ์ทุกรอบ ($\ddot H$, $\dddot H$) จึงลู่ออก ⇒ ใช้ **reduction of order** (Parker–Simon: พจน์ $e_4$ จากพื้นหลังอันดับศูนย์ ซึ่งสอดคล้องถึง $O(\epsilon^2)$); (ข) พจน์ $-2\mathcal H'/6k$ ใน $E_p$ ป้อน $\dot H$ กลับทันทีด้วย gain ∝ $\epsilon k_{\max}^2$ — นี่คือ **runaway ที่ความถี่พลังค์ของ semiclassical gravity** ⇒ ฉายผลลัพธ์ลงบนคำตอบที่เรียบด้วย low-pass σ = $t_B/10$; ผลไม่กรอง: {{br_unf}}
- ผล: ลู่เข้าถึง ε = {{br_eps_conv}}; ที่ ε = 0.1 $r_{\rm GW}(0)$: {{br01_first}} (อันดับหนึ่ง หลังกรอง) → {{br01_final}} (self-consistent, เลื่อน {{br01_shift}} %; ที่ ε = 0.5 เลื่อน {{br05_shift}} % ⇒ การเลื่อน ∝ ε ตามที่คาดสำหรับ back-reaction อันดับสอง); ε = {{br_eps_nc}}: ไม่ลู่เข้าใน 30 รอบ (ขอบของโดเมน perturbative); **runaway ($r_{\rm GW}(0)\to\ge1$, bounce หายไป) ที่ ε ≥ {{br_eps_div}}** ⇒ ที่ LQC ไม่มีคำตอบ self-consistent แบบ perturbative

{{TABLE:R}}
{{TABLE:R2}}
{{TABLE:B}}

## 4. ส่วนที่ 3 — ความไม่เชิงเส้นและเพดาน thermalisation

- **SymPy (interaction scaling):** สำหรับคลื่นระนาบ collinear บน FLRW: polarisation เดียว ⇒ สมการ Euler–Lagrange ของ $\sqrt{-g}R$ **เป็นเชิงเส้นแม่นตรง**; สอง polarisation ($\det\gamma=1$) ⇒ **vertex อันดับสามหายไปแม่นตรง** ปฏิสัมพันธ์แรกเป็นอันดับสี่ — สำหรับคลื่นที่ไม่ collinear GR มี vertex $M^2h(\partial h)^2$ ⇒ ใช้ $\epsilon_{\rm nl}=h_{\rm rms}=\sqrt{P_T}$ (ประมาณแบบระมัดระวัง)
- ที่ LQC γ = 0.2375: $\epsilon_{\rm nl}$ ≫ 1, $h_{\rm rms}$ = {{hrms_g1}}, พลังงาน GW หลัง bounce = {{OmB_g1}} × รังสี ⇒ **ทฤษฎีเชิงเส้น (และการนับ Bogoliubov) หมดความหมาย**; $E_{B,\max}^{\rm pert}$ ($\max P_T<10^{-2}$) = {{EBpert1}} (BG-1), {{EBpert2}} (BG-2), {{EBpert3}} (BG-3) GeV
- **Thermalisation:** $T_b$ = {{Tb_g1}} $M$ (γ = 0.2375) / {{Tb_g2}} $M$ (γ = 0.274) — **trans-Planckian** ($s\sim T_b^2>M^2$) ⇒ หน้าตัด EFT $\sigma\sim c_\sigma s/M^4$ ใช้ไม่ได้; ช่วง $c_\sigma\in[1/64\pi,1]$ ให้จำนวนปฏิสัมพันธ์ระหว่าง bounce {{Nint_lo_g1}} … {{Nint_hi_g1}} ⇒ **ตัดสินไม่ได้** ว่ากราวิตอน thermalise หรือ free-stream. ถ้า thermalise: เพดาน $\Delta N^{\rm eq}_{\rm eff}=\frac87(\frac{11}{4})^{4/3}(\frac{g_{*s0}}{g_*})^{4/3}$ = {{dNeq}} ⇒ z(Planck) = {{zPeq}}, z(P-ACT) = {{zAeq}} (**ผ่าน**). หมายเหตุ: สูตรตามตัวอักษรในโจทย์ (ไม่มี $(11/4)^{4/3}$) ให้ {{dNeq_lit}} ซึ่งผิดเพราะลืมการให้ความร้อน $e^\pm$ แก่โฟตอน

{{TABLE:L}}
{{TABLE:T}}

## 5. ส่วนที่ 4 — การสะสมหลายวัฏจักร

- **SymPy:** (i) recursion decohered $n_{m+1}=(1+2\lvert\beta\rvert^2)n_m+\lvert\beta\rvert^2$ ⇔ $n_m=\frac12[(1+2\lvert\beta\rvert^2)^m-1]$; (ii) ค่าเฉลี่ยเฟสสุ่มของ composition แบบ coherent ให้ recursion เดียวกันแม่นตรง; (iii) วัฏจักร periodic เหมือนกันทุกประการ: $T^m=U_{m-1}(x)T-U_{m-2}(x)\mathbb 1$ ⇒ $\lvert\beta_m\rvert^2=\lvert\beta\rvert^2U_{m-1}(x)^2$, $x={\rm Re}(\alpha e^{-i\theta})$ (Chebyshev)
- **การโตแบบ stimulated ครอบงำโดย IR:** $n_k\propto x^{-2}$ ⇒ $\int x^3n_m\,dx\propto k_{\rm IR}^{4-2m}$ สำหรับ m ≥ 3 ⇒ $E_{B,\max}(m)$ ยุบแบบ exponential ตาม m: 10 วัฏจักร {{EBm10a}} / {{EBm10b}} / {{EBm10c}} GeV, 10³ วัฏจักร {{EBm1e3a}} / {{EBm1e3b}} / {{EBm1e3c}} GeV, 10⁶ วัฏจักร {{EBm1e6a}} / {{EBm1e6b}} / {{EBm1e6c}} GeV ($x_{\rm IR}$ = 1e-4 / 1e-2 / 1)
- **Coherent (Floquet):** ที่ $x$ ≈ {{coh_x}}: สัดส่วน band = {{coh_band}}, อัตราโตต่อรอบ decohered {{coh_dec}} vs coherent สูงสุด {{coh_max}} (เฉลี่ยเฟส {{coh_avg}}) ⇒ ความ coherent **ทำให้แย่ลง** ไม่ใช่ดีขึ้น
- $n_{\max}$ (เกณฑ์ BBN อย่างเดียว; ค่าในวงเล็บเรียงตาม $x_{\rm IR}$ = 1e-4 / 1e-2 / 1): $E_B$ = 1e16 GeV → ({{nmax16}}); 1e17 GeV → ({{nmax17}}); 1e18 GeV → ({{nmax18}}) — ถ้ารวมเกณฑ์ perturbative ด้วย ให้ดูตาราง M
- **เอนโทรปี squeezing ต่อ bounce:** $(\Delta S/S)_{\rm GW}$ = {{dS1}} (BG-1), {{dS2}} (BG-2), {{dS3}} (BG-3) ที่ γ = 0.2375 (sharp-cutoff ให้ {{dSsharp}}) — **O(1) ต่อ bounce ที่ LQC**: GW squeezing เพียงอย่างเดียวผลิตเอนโทรปีในระดับเดียวกับที่ Mission 1 ประเมินว่าต้องใช้ปิดปีกอดีต Tolman (≳ 1.6 ต่อ bounce) — แต่ในระบบที่ไม่เชิงเส้นและ semiclassical ใช้ไม่ได้ (ส่วน 3–4) จึงเป็นข้อบ่งชี้ ไม่ใช่ผลที่เชื่อถือได้

{{TABLE:M}}
{{TABLE:M2}}
{{TABLE:M3}}
{{TABLE:M4}}

## 6. ส่วนที่ 5 — เทียบค่าสังเกตการณ์จริง

- **LQC (ทั้งสอง γ, ทั้งสามพื้นหลัง): FALSIFIED** ที่ BBN, Planck $N_{\rm eff}$ และ P-ACT-LB (free-streaming) — ตาราง O; ทางรอดทางเดียวคือ thermalised ceiling ที่เป็น CONDITIONAL
- **DHOST Ia (BG-4) ที่ $E_B$ = 1e15–1e18 GeV: PASS** ทุกเกณฑ์ GW: $\Omega_{\rm GW}h^2$ = {{OmD15}} … {{OmD18}}, $\max P_T$ = {{PTD15}} … {{PTD18}}; z(P-ACT) = {{zAD18}} มาจาก $N_{\rm eff}^{\rm SM}$ = 3.044 เทียบ 2.86 ± 0.13 เอง (ความตึงของ SM ไม่ใช่ของแบบจำลอง)
- $r_{0.05}$: สเปกตรัม IR $\propto k^2$ ทำให้ $r$ เล็กจนไม่มีความหมายทุกกรณี (PASS, ไม่ชี้ขาด)
- **ความถี่:** $f_{\rm peak}$ = {{fD15}} … {{fD18}} Hz สำหรับ $E_B$ = 1e15 … 1e18 GeV (แถบ MHz–GHz/HFGW) ⇒ LISA/ET/LVK เห็นเฉพาะหาง IR $\Omega\propto f^2$ ที่ต่ำกว่าความไวหลายสิบอันดับ — **ไม่มีลายเซ็นที่ตรวจได้ในอนาคตอันใกล้** (ตาราง D)

{{TABLE:O}}
{{TABLE:D}}
{{TABLE:E}}

## 7. Convergence & Cross-check

- Radau (Jacobian วิเคราะห์) vs DOP853 ที่ $k/k_B$ = 0.05, 1, 5 ทั้งสามพื้นหลัง: ต่างไม่เกิน {{radau_max}}
- ตัวแก้เวลาคอนฟอร์มัล (BG-4) vs เวลาคอสมิก (BG-1): ต่าง ≤ {{conf_max}} ที่ $x\le10$
- $N_k$ 120 → 240: $\Delta I_3/I_3$ ≤ {{Nk_I3}}, $\Delta\tilde\rho(0)/\tilde\rho(0)$ = {{Nk_rho}} (BG-1); $k_{\max}$ 30 → 40: $\Delta\tilde\rho(0)$ = {{km_rho1}} (BG-1), {{km_rho3}} (BG-3, adiabatic series ลู่เข้าช้าเพราะ $t_w$ เล็ก); rtol 1e-12 → 1e-11: $\Delta I_3$ ≤ {{rtol_I3}}; η 1e-6 → 1e-7: $\Delta I_3$ ≤ {{eta_I3}}
- **Wronskian:** $\lvert W-i\rvert/(1+2n)$ ≤ {{W_rel}} ทุก mode ทุกพื้นหลัง; เกณฑ์ **สัมบูรณ์** $\lvert W-i\rvert<10^{-10}$ ผ่าน {{W_abs_ok}} — mode IR ที่ $n\sim10^4$–$10^8$ มี floor ของ double precision $\sim10^{-16}\times2n$ จาก cancellation ใน ${\rm Im}(h\dot h^*)$ ⇒ **เกณฑ์สัมบูรณ์ไม่ผ่านสำหรับ mode เหล่านี้ (รายงานตามจริง)** ในขณะที่ความแม่นยำสัมพัทธ์ของ $n_k$ ยืนยันด้วย Radau และ closed form IR

{{TABLE:X}}

## 8. ข้อบกพร่อง/ข้อจำกัดที่พบระหว่างทาง (ซื่อตรง)

1. **เกณฑ์ Wronskian สัมบูรณ์ < 1e-10 ไม่ผ่านใน mode IR** (เหตุผลเชิง double precision ข้างต้น) — ใช้เกณฑ์สัมพัทธ์แทนและรายงานทั้งสองค่า
2. **Back-reaction ไม่ใช่ "Picard ล้วน":** ต้องใช้ reduction of order สำหรับพจน์ $e_4$ และ low-pass σ = $t_B/10$ จึงจะลู่เข้า; ถ้าไม่กรอง ε = 0.5 ลู่ออก (ตาราง B) — การกรองเป็นการเลือกคำตอบ perturbative (เรียบ) ไม่ใช่ผลของทฤษฎีเต็ม; constraint residual ของพื้นหลังที่ back-react แล้ว (ตาราง B) วัดความไม่สอดคล้องอันดับ $O(\epsilon^2)$ จาก reduction of order
3. **BG-3:** การแก้แบบ $(\ln a,H,\ln r)$ อิสระทั้งเส้นล้มเหลว — $\delta=H^2-R(1-R)$ เป็น first integral แม่นตรง ทำให้ round-off ~1e-14 ทำตัวเป็นค่าคงที่จักรวาลและแช่แข็ง $H$ ที่ $t\gtrsim10^7$ ⇒ แก้โดยบังคับ constraint ในภาคไกล; κ และ $\tilde\rho$ ของ BG-3 ขึ้นกับ $t_w$ (ตาราง K, N) และ adiabatic series ลู่เข้าช้า (UV tail ใหญ่กว่า BG-1)
4. **BG-2 normalisation:** ถือว่า stiff fluid reheat เป็นรังสีทันทีที่ bounce (กรณีดีที่สุด); ถ้าเฟส stiff ยาว $\Omega_{\rm GW}$ โตขึ้น $\propto(a_{\rm rh}/a_b)^2$
5. **IR cutoff ของหลายวัฏจักร:** ผลขึ้นกับ $k_{\rm IR}$ อย่างรุนแรง (ฟิสิกส์: mode ที่ใหญ่กว่า horizon ตลอดวัฏจักรไม่ใช่ "อนุภาค"); รายงานสามค่าแทนการเลือกค่าเดียว; สมมติวัฏจักรเหมือนกัน (comoving $k_B$ เท่าเดิม) และไม่มีการเจือจางจากการผลิตเอนโทรปี
6. **Thermalisation:** ใช้ EFT cross-section นอกโดเมน ($T_b>M$) ⇒ ตาราง T เป็นเพียง order-of-magnitude band
7. **ความไวของเครื่องวัด** (LISA/ET/LVK/HFGW) ไม่อยู่ใน `OBSERVATIONAL_BENCHMARKS_2026.md` ⇒ ใช้ค่าอ้างอิงภายนอกที่ระบุแหล่งในตาราง D (INPUT)

## 9. คำแนะนำชี้ขาดสำหรับ Mission 3

**เลือก (ก) Sub-Planckian covariant DHOST Ia + cubic action (`OH-10`)** ด้วยเหตุผลเชิงตัวเลขจากรอบนี้:
1. bounce ระดับ LQC ถูกตัดทิ้งโดยอิสระจากเนื้อสสาร (BG-1/2/3) และจากรายละเอียดของ cutoff — ทางเดียวที่เหลือคือ bounce ที่ $E_B\lesssim$ {{EBpert1}} GeV (perturbative, $\max P_T<10^{-2}$) ซึ่งต้องการกลไกที่ **ปรับ $E_B$ ได้อย่างอิสระจาก $\rho_c$** — LQC ทำไม่ได้ (ε ถูกตรึงด้วย γ) แต่ DHOST Ia ทำได้ และ BG-4 แสดงว่า tensor sector ของ DHOST Ia ($c_T=1$) **ผ่านทุกเกณฑ์ GW** ที่ $E_B$ = 1e15–1e18 GeV
2. ภายใน $E_B\lesssim10^{18}$ GeV สิ่งที่ยังไม่ได้ทดสอบคือ scalar sector/cubic interactions ($f_{\rm NL}$, ghost/gradient stability, strong coupling ของ DHOST ที่ bounce) — ซึ่งคือ `OH-10` พอดี
3. **(ข) Bounded Cyclic Ekpyrotic ภายใน $E_{B,\max}$ ไม่แนะนำเป็นลำดับแรก:** $E_{B,\max}$ ยุบแบบ exponential ตามจำนวนวัฏจักร (10³ วัฏจักร ⇒ {{EBm1e3a}} … {{EBm1e3c}} GeV) เพราะ stimulated amplification ของ mode IR — วัฏจักรจำนวนมากจะรอดได้ก็ต่อเมื่อมีการเจือจาง GW ต่อรอบ ≳ $\ln(1+2\lvert\beta_{\rm IR}\rvert^2)$ (เช่น entropy production หรือ thermalisation) ซึ่งเป็นกลไกเพิ่มที่ยังไม่มี — ควรกลับมาทำ (ข) หลังจาก (ก) กำหนด $E_B$ และกลไก bounce ได้แล้ว และต้องรวมการเจือจางต่อรอบเข้าไปตั้งแต่ต้น
