# 量子潮水理论 3.0 主代码库

> 对应 vault 笔记：`量子潮水理论/3.0/00_对齐页_新会话先读.md`（入口）+ `量子潮水理论行动指南 v10`（资产盘点 + 传播主线）+ `v15`（缺口清单 · 理论推进）。预印本 1.0–1.40 在 vault `量子潮水理论/3.0/预印本1.x/`。

## 目标

量子潮水理论 3.0 的主代码库——从一条公设（无外部观察者 $D_{ij}=D_{ji}^*$）出发，验证多类成果（立项时的三类 → 已扩展到六类）：
1. **OQG 创立**：离散→连续彻底解决（一元论翻转），真空 Einstein 方程 $G_{\mu\nu}=0$ 严格导出（8 步骤 + 定理 A–E）；
2. **质量谱**：轻子 207/3477（统一质量算符 $M=e^{\lambda_{mod}N+\beta U+\gamma S}$，谱命中 0.3–0.4% 为数值事实，正推候选档——「无自由参数」已降级，见「三代谱」批次）+ 夸克族维度（颜色循环结构、上型不对称）；
3. **尺度读出与宇宙学结构**：层级问题 $10^{122}$ 解决、中微子 40.7 meV（seesaw 推导）、面积律暗能量（$c=\sqrt{2/3}$ 系数对照）。
4. **超导范式反转 + 物质侧墙**：超导 Tc 的关联刚度（$J_s=g\mu/16\pi$、$T_{BKT}=\mu/32$、$n\propto\mu^2$ 接口坐实）+ 物质 = 缺陷 = 拓扑、长程⟂弯曲两层破法（最终墙 = 断裂→掺杂跨维度映射）。
5. **超导独有对称性 + 排斥几何来源**：涌现 Kramers $T^2=-1$ → DIII 类配对（谷三重态 d 矢量，标准 spinless 到不了）+ 排斥 = 离心/角动量（几何来源，非库仑）+ 对偶推 BKT（消对数，MC 验普适跳变）。
6. **离散→连续 收口（2026-10-03）**：七步标准结果拼装（P4 度量不需紧D / P3 差分方程→解析→切空间 / P1 态→character→点 / 全局相容 Hopf S² / 共形→黎曼伸缩子=$2-\delta_N$ / 为什么3+1D / 乘积vs纤维丛）→ 三合一（光滑=质量=黎曼=$2-\delta_N$）+ 物理空间三维推导（1+2=3）。成文见 vault [[离散→连续的完整论证：从自反性D到3+1D黎曼流形（成文）]] + 收口 [[离散→连续收口（完整版：七步链+识别严格化+定位澄清）]]。7 脚本：`exp_connes_no_compact` / `exp_chebyshev_p3` / `exp_chebyshev_smooth` / `exp_p1_global` / `exp_conformal_riemann` / `exp_why_3p1d` / `exp_product_vs_bundle`。

## 三元组与公理

$$
\mathfrak{G} = (R, E, \rho)
$$

| 层 | 对象 | 数学身份 | 物理身份 |
| --- | --- | --- | --- |
| 本体 | $R$ | 超有限 II₁ 因子 | 连续本体（万物一体） |
| 观察 | $E:R\to D$ | 条件期望（保迹投影） | 观察者切割 |
| 态 | $\rho$ | 尺度不变正规态 | 无偏好观察者态 |

- **公理 1**：$R$ 超有限 II₁，忠实正规迹 $\tau$，无最小投影。
- **公理 2**：$E$ 保迹条件期望，$E^2=E$，$\tau\circ E=\tau$，像有限维。
- **公理 3**：$\rho=C/\lambda$ 在截断区间 $[\lambda_{\min},\lambda_c]$ 上（尺度不变 + 归一化）。
- **公理 4**：$\rho\in R$，$E$ 由 $\rho$ 生成（模流不变条件期望）。

## 验证纪律

- **能数值的数值验证**（numpy/scipy 有限维近似、离散化）。
- **冯·诺依曼机器限制的符号验证**（sympy：无限维、无界算符、连续谱、函数方程、上确界）。

> 「冯·诺依曼机器限制」= 有限状态数字计算机无法精确表示无限维 / 无界算符 / 连续谱 / 实数精确值。这类对象只能用符号演算验证其**结构性质**（如 $[X,P]=i\hbar$ 在无界情形、模流生成元、Connes 距离上确界），不能用浮点数值「算」出精确结果。

## 脚本 ↔ 路线图对应

| 脚本 | 路线图步骤 / 定理 | 验证内容 | 类型 |
| --- | --- | --- | --- |
| `exp_step1_ontology_R.py` | 步骤 1 确立本体 | 超有限 II₁：无限维/连续迹/无最小投影 | 数值+符号 |
| `exp_step2_observation_E.py` | 步骤 2 确立观察 | 条件期望 $E^2=E$、保迹、$E(1)=1$ | 数值+符号 |
| `exp_step3_state_rho.py` | 步骤 3 确立态 | $\rho(c\lambda)=c^{-1}\rho(\lambda)$ 唯一解 + 截断归一化 | 数值+符号 |
| `exp_step4_point.py` | 步骤 4 内生点 | 点 = 态 $\omega_\lambda$（衔接定理） | 数值+符号 |
| `exp_step5_metric.py` | 步骤 5 内生度规 | Connes 距离 = $\lvert\log\lambda_1-\log\lambda_2\rvert$ | 数值+符号 |
| `exp_connes_no_compact.py` | P4 路径 A（紧 D 降级） | Connes 距离不需要紧 D：$[D,f]=-i f'$、$\|[D,f]\|=\|f'\|_\infty$ 有界（ℝ 上 $D=-i\,d/dx$ 不紧仍给 $|x-y|$）；紧 D 是重建定理要求、非度量障碍 | 符号+数值 |
| `exp_chebyshev_p3.py` | P3 路径（Chebyshev 二阶 ODE→切空间） | Chebyshev 零点满足离散二阶 ODE $\Delta^2\lambda=-4\sin^2(\pi/(2(N+1)))\lambda$（精确，1e-15）；**二阶结构 = 尺度破缺 = 质量**（$4\sin^2=2-\delta_N$）；谱收敛正向 + Runge 最优 | 符号+数值 |
| `exp_chebyshev_smooth.py` | P3 路径第 2 步（差分方程正则性→解析→切空间） | 离散谐振子 $\lambda_{k+2}-\delta_N\lambda_{k+1}+\lambda_k=0$（精确，1e-15）；特征方程根 $e^{\pm ih}$；通解 $2\cos(hk)$ 解析；cos 整函数；切空间 $d\lambda/d\theta=-2\sin\theta$——「差分方程解⟹解析」绕开 Weierstrass | 符号+数值 |
| `exp_p1_global.py` | P1 点内生 + 全局相容 | ω_λ 限制到 MASA = character（乘性，Gelfand）；SU(2)/U(1)=S²（Hopf，误差 1.55e-15）；径向×S²×时间=球坐标 4D（维度 1+2+1）——离散→连续 = 标准结果拼装 | 符号+数值 |
| `exp_conformal_riemann.py` | 阶段 4 共形→黎曼 | 共形=尺度不变（ρ(cλ)=ρ(λ)/c，Connes 距离平移不变）；黎曼=尺度破缺（2−δ_N>0 最小刻度）；N→∞ 时 2−δ_N∝1/N²→0（共形极限）；三合一：光滑/质量/黎曼 都是 2−δ_N 的投影 | 符号+数值 |
| `exp_why_3p1d.py` | 为什么是 3+1D（成分论证） | 径向 1D（观察者态 1 标量）+ S² 2D（断裂 SU(2)/U(1)，su(2) 3 生成元商 u(1) 余维 2）+ 时间 1D（模流 σ_tσ_s=σ_{t+s}）= 3+1D；三参数独立无 twist → 乘积——物理空间三维推导 | 符号+数值 |
| `exp_product_vs_bundle.py` | 乘积 vs 纤维丛（严格化） | 物理空间 ℝ⁺×S² 是乘积（trivial 丛），因 ℝ⁺ 可缩（可缩基上的丛平凡）；twist（Hopf）在内部空间 SU(2)≅S³→S²——严格化「内部三维≠物理空间三维」 | 符号+数值 |
| `exp_step6_time.py` | 步骤 6 内生时间 | 模流 $\sigma_t$ = 自同构 + 生成元 | 数值+符号 |
| `exp_step7_curvature.py` | 步骤 7 内生曲率 | Chebyshev 截断 $\delta_N=2\cos\frac{\pi}{N+1}$ | 数值+符号 |
| `exp_step8_bending.py` | 步骤 8 内生弯曲 | 缺陷 $\phi$ ⟹ $R=-\nabla^2\phi$（Connes 距离变分） | 符号+数值 |
| `exp_theorem_A.py` | 定理 A 收敛 | $\rho=C/\lambda$ ⟹ 度规平直；$\lambda_c\to\infty$ 无缺陷极限 | 数值 |
| `exp_theorem_B.py` | 定理 B 弯曲 | 缺陷 ⟹ $R=-\nabla^2\phi+O(\epsilon^2)$ | 符号+数值 |
| `exp_theorem_C.py` | 定理 C 自指 | 模流自同构 + $E$ 保模流 + $\rho$ 不动点 | 符号 |
| `exp_theorem_D.py` | 定理 D 量子化 | $\delta_N$ + 共形 anomaly $\beta_N\sim-1/N$ | 数值+符号 |
| `exp_theorem_E.py` | 定理 E 引力 | $a_2=\frac16\int R$（Chamseddine–Connes 确认） | 数值 |
| `exp_scale_readout.py` | 远景线 2 尺度读出 | G/g 匹配 + 尺度不变⟹标定（结构性）+ f 矩比值依赖 f | 符号 |
| `exp_sublattice_valley_duality.py` | 远景线 8 断裂=手征 | 子格↔谷傅里叶对偶 FΓF†=P_(π,π)（层次 B 唯一性收口） | 数值+符号 |
| `exp_analogue_gravity.py` | 远景线 1 类比引力 | BEC 声学度规曲率 R=-2c''/c ↔ 框架角亏 δ 结构同构 + 映射字典 | 符号 |
| `exp_analogue_gravity_horizon.py` | 远景线 1 类比引力第二步 | 声学视界 ω→0 ↔ 观察者态尺度不变，可测签名（密度关联 1/r 幂律） | 符号 |
| `exp_analogue_gravity_sim.py` | 远景线 1 类比引力第三步 | 数值模拟：无质量模→长程 vs 有质量模→指数（比值差 342 倍，判别坐实） | 数值 |
| `exp_generation_3_probe.py` | 远景线 4 代探索层 | 遍历非 Z₂ 的 3 结构（su(3) 表示/对称性/谱），未找到第二个独立 3（负结果） | 数值+符号 |
| `exp_S3_generation.py` | 远景线 4 代（直觉） | 颜色三和代三是同一个 S₃ 的两个面：代=S₃ 共轭类（阶 1,2,3） | 符号 |
| `exp_S3_generation_construction.py` | 远景线 4 代第1步 | 3 个类和张成 3 维中心（秩3），自然作用上秩2（排除1⊕2），阶1,2,3落到 D_F | 数值 |
| `exp_S3_CKM.py` | 远景线 4 代第2步 | 类代数+特征标+CKM混合层级（θ13最小∝1/阶差），S₃给离散约束不给连续参数 | 数值+符号 |
| `exp_S3_CKM2.py` | 远景线 4 代下一步1 | S₃ 2维标准表示=实正交(D₃)：前两代CP守恒，CP破缺来自阶3（复相位ω） | 数值 |
| `exp_generation_mass_hierarchy.py` | 远景线 4 代的质量层级 | S₃ 标准表示特征值：转置 ±1（实，号差面）、3-循环 e^{±i2π/3}（复，旋转面）；「(2π-1) 的 1」（步长）是循环论证，号差/旋转→质量因子是候选 | 符号 |
| `exp_f_observer.py` | 远景线 2 尺度读出（直觉翻转） | f=E 的谱形式（=ρ截断版），矩比值由观察者参数(λ_min,λ_c)唯一确定→f内生 | 符号 |
| `exp_lambda_min.py` | 远景线 2 λ_min（一元论） | λ_min、λ_c 是「尺度不变破缺」的两面（红外/紫外），由量子化δ_N唯一确定 | 符号 |
| `exp_selfref_two_Z2.py` | 含源 EH 分类（一元论） | 自反性 D=D* 恰好给两个 Z₂（复共轭K + 断裂sign(D)），绕开分类定理 | 数值 |
| `exp_N_lambdac.py` | 远景线 2 尺度读出最后一步 | N↔λ_c 是观察者有限性的两面（离散/连续），G/g²依赖N（结构统一非纯数） | 符号 |
| `exp_mass_frequency.py` | 远景线 5 质量谱 | 质量=频率比（操作定义↔模流），纯指数/幂律都对不上 206.77/3477 | 数值 |
| `exp_mass_spectrum.py` | 远景线 5 质量谱 | 指数来自观察者截断 λ_c（不是 S₃ 阶），纯指数差 12 倍需非线性修正 | 数值 |
| `exp_signature_rotation.py` | 远景线 5 质量谱（号差vs旋转） | 转置=号差(±i)/3-循环=旋转(2π)，λ·e^{λ/λ_c} 解释 16.8，λ_c≈5.37 | 数值 |
| `exp_lambda_c_exponentiation.py` | 远景线 5 质量谱（λ_c 指数化） | λ_c=模流频率最大特征值=log(N²/(π²ln(2N²/π²)))，反解 N≈128.7 | 数值 |
| `exp_three_Z2_fano.py` | 远景线 5 质量谱（三个Z₂） | 三个 Z₂→Fano 平面→7→2⁷=128，PSL(2,7) 阶 168，2⁷ 与 N≈128.7 差 0.5% | 数值 |
| `exp_mass_final.py` | 远景线 5 质量谱（最后一步） | N=2⁷→λ_c→m_μ/m_e→m_τ/m_μ→m_τ/m_e 全链条无自由参数，误差 ~1%（m_τ/m_e 0.15%） | 数值 |
| `exp_third_Z2_independence.py` | 远景线 5 质量谱（第三个Z₂） | λ↔1/λ 是 Z₂，作用对象（尺度）≠Γ（空间）/K（复结构），概念独立 | 符号 |
| `exp_third_Z2_strict.py` | 远景线 5 质量谱（严格独立性） | λ↔1/λ 改变谱、{1,Γ,K,ΓK} 保持谱 ⟹ 严格独立，三个 Z₂ 非两个+组合 | 数值 |
| `exp_mass_form.py` | 远景线 5 质量谱（公式形式） | e^{λ_c} 的指数来自模流 σ_t=ρ^{it}=e^{it log ρ}（框架唯一指数来源），质量=e^{频率} 精确推导仍卡 | 符号 |
| `exp_mass_tunneling.py` | 远景线 5 质量谱（隧穿） | 观察者截断=势垒、质量=穿透概率幅，观察者态 ρ 指数截断=隧穿概率幅 | 符号 |
| `exp_mass_D2_tunneling.py` | 远景线 5 质量谱（D² 平方） | Δλ=λ_c² 的平方来自 D² 谱，WKB 开方 √(λ²)=λ，但 S=λ_c²/2 需「薄势垒」 | 符号 |
| `exp_mass_discrete_jump.py` | 远景线 5 质量谱（离散跳跃） | 观察=一次区分→离散谱步长1→隧穿跳跃宽度=常数→薄势垒→S=λ_c→质量=e^{λ_c} | 符号 |
| `exp_mass_step_one.py` | 远景线 5 质量谱（步长=1） | 步长=1 来自「无绝对尺度」（自然单位）=一次区分=一个比特，与尺度读出同根两面 | 符号 |
| `exp_mass_prediction.py` | 远景线 5 质量谱（真预言） | 族无关代际比=e^{λ_c} 被夸克证伪（族未引入），中微子=207 是真预言（未定） | 数值 |
| `exp_quark_family_probe.py` | 远景线 5 族维度（探测） | m_t/m_c=3·m_b/m_s（「3」=颜色循环周期），反解 N，S₃ 结构对照 | 数值 |
| `exp_quark_family_structure.py` | 远景线 5 族维度（结构） | 颜色3=2⊕1、3-循环=颜色循环、上下型=ω/ω²、标度敏感性 | 符号 |
| `exp_quark_family_hypercharge.py` | 远景线 5 族维度（超荷） | 3-循环=Cartan 120°旋转、混合超荷 2:1、混合弱同位旋、「3」=颜色循环周期 | 符号 |
| `exp_fano_gut.py` | 远景线 5 族维度（Fano） | Fano 7 点/7 线、S₃ 轨道=3+3+1、GL(3,2)=PSL(2,7) 阶 168、3-循环=颜色线循环 | 符号 |
| `exp_s_identification.py` | 远景线 5 族维度（s 识别） | 3Y 奇偶=手征（s=e^{3πi·Y}=-Γ）、s=超荷 vs s=尺度对偶 张力、超荷↔手征↔颜色3 三角 | 符号 |
| `exp_hypercharge_chirality_color.py` | 远景线 5 族维度（三角） | 3Y 奇偶=手征=颜色3=2⊕1 分解、上型/下型=3Y±3方向 | 符号 |
| `exp_chirality_origin.py` | 远景线 5 族维度（手征卡点） | 手征Γ=二分、断裂→SU(2)、手征性卡点定位 | 符号 |
| `exp_arrow_direction.py` | 远景线 5 族维度（箭头） | 有向=反对称 J（±i）=手征、反对易带方向、T_x T_y vs Γ | 符号 |
| `exp_arrow_direction_2.py` | 远景线 5 族维度（箭头续） | P_L σ_i P_L、σ_y 保持手征、σ_x σ_z 翻转手征 | 符号 |
| `exp_arrow_direction_3.py` | 远景线 5 族维度（箭头续二） | σ_y 对易 J（保持手征）、σ_x σ_z 反对易 J、手征性=箭头发出端 | 符号 |
| `exp_signature_to_gamma5.py` | 远景线 5 族维度（号差→手征） | γ⁰=τ_z（号差）、γ⁵=τ_x（手征）、Kramers 自旋保持手征、接口解决 | 符号 |
| `exp_anticommutation_kramers.py` | 远景线 5 族维度（反对易=Kramers） | 反对易=Kramers=手征=±i、有向箭头=Kramers 时间反演、完整手征性链条 | 符号 |
| `exp_complete_su2.py` | 远景线 5 族维度（完整SU(2)） | 反对易×Kramers→完整SU(2)（σ_z=-iT_xT_y、σ_y=-iT、σ_x=iT·T_xT_y）、SU(2)李代数、链条闭合 | 符号 |
| `exp_chirality_selectivity.py` | 远景线 5 手征规范（深挖） | P_R σ P_R ≠ 0，坐实「只作用左手」是过度声称（右手也作用） | 符号 |
| `exp_chiral_gauge.py` | 远景线 5 手征规范（深挖） | 时间反演 T（T²=-1）vs 电荷共轭 J（J²=1）两个反演的区分 | 符号 |
| `exp_T_J.py` | 远景线 5 手征规范（深挖） | T=iσ_y 实、σ_y 虚，电荷共轭保持 T 翻转 σ_y | 符号 |
| `exp_pi_flux_chiral.py` | 远景线 5 手征规范（深挖） | 反对易方向 σ_z 翻转手征=有向，宇称矛盾是假的 | 符号 |
| `exp_chiral_projection.py` | 远景线 5 手征规范（深挖） | 手征投影 P_L 给弱同位旋只作用左手（I₃=+1/2） | 符号 |
| `exp_observation_chirality.py` | 远景线 5 手征规范（完整推导） | 手征投影=有向 J 谱投影 P_L=(1-iJ)/2 + 手征规范完整链条闭合 | 符号 |
| `exp_three_precision.py` | 远景线 5 上型不对称（路径C） | 「3」不精确 2.85~3.03，但「8=2³ vs 8/3」更精确 0.84%/0.22% | 数值 |
| `exp_s_on_color.py` | 远景线 5 上型不对称（耦合） | s 的作用=超荷符号对合 diag(+1,+1,-1)，本征值分正超荷 2 维/负超荷 1 维 | 符号 |
| `exp_singlet_projection.py` | 远景线 5 上型不对称（机制） | 颜色单态投影给「上型×3 vs 下型×1」= 三重态迹3÷单态迹1=颜色数3 | 符号 |
| `exp_hypercharge_s_direction.py` | 远景线 5 上型不对称（最后一步） | 3Y=±3+1，超荷符号=有向±i 决定 s 作用方向 | 符号 |
| `exp_scale_inversion_singlet.py` | 远景线 5 上型不对称（闭环） | 尺度反演=反向区分=颜色单态投影（秩-1）+ 质量谱机制链完整闭环 | 符号 |
| `exp_gap2_higgs.py` | 缺口 2 上型不对称（第二十三刀，希格斯 H vs H̃） | 超荷守恒反推 3Y(H)=+3、3Y(H̃)=-3 + 希格斯-费米子超荷反号 + 「除以3」读费米子一致/读希格斯反号 → 精确定位费米子侧 | 符号 |
| `exp_gap2_yinyang.py` | 缺口 2 上型不对称（第二十四刀，负阴抱阳） | 有向 J 谱投影 P_+/P_- 完备性 P_++P_-=I₂ + 正交 P_+P_-=0 + 「朝向→三重态/单态」识别 | 符号 |
| `exp_gap2_trace.py` | 缺口 2 上型不对称（第二十五刀，卡点定位） | S₃ 迹=不动点数 {3,1,0} + 「3」三来源厘清 + 建议4「上型=单位元」与 §1.3 不一致 | 符号 |
| `exp_gap2_orientation.py` | 缺口 2 上型不对称（第二十五刀，补 §22.4） | 区分↔I₃迹3、等同↔P_singlet迹1 显式算子对应（正/反赋值是约定） | 符号 |
| `exp_transpose_reflection.py` | 远景线 5 上型不对称（结构预言：转置不投影） | 转置（反射，迹1）不投影 vs 3-循环（旋转，迹0）投影——「29.2 无干净候选」是结构预测（非失败） | 符号 |
| `exp_first_second_generation.py` | 远景线 5 质量谱（缺口 3：29.2） | 探索 29.17 候选结构，诚实标注「干净候选 vs 凑数字」（红线：不拟合） | 数值 |
| `exp_crosscheck.py` | 远景线 5 质量谱（交叉核对） | 验证预印本 1.15/1.16 关键公式：3-循环/转置特征值、迹=固定点、三重态3/单态1/投影1/3、手征投影幂等 | 符号 |
| `exp_verify_prediction.py` | 远景线 5 质量谱（结论边界验证） | 验证新结论边界（防「只作用左手」式过度声称）：手征「投影 vs 右手=0」、上型「第二→第三=3 是否普适」 | 符号 |
| `exp_f_moments_corrected.py` | 远景线 2 尺度读出（矩修正对照） | 对照标准谱作用量矩（e^{-u} 给 f₀=f₂=f₄=1），坐实宇宙学常数系数=∫f·u du | 符号 |
| `exp_cosmological_prediction.py` | 远景线 2 宇宙学预言 | ρ_Λ=(λ_c-λ_min)Λ⁴ 结构 + 无量纲组合 ρ_Λ G² | 符号+数值 |
| `exp_gauge_coupling_rederive.py` | 远景线 2 规范耦合（第一刀，已作废） | 硬截断谱作用量重推 F² 项（第一刀 g²∝λ_min，漏谱流后作废） | 符号 |
| `exp_gauge_coupling_spectral_flow.py` | 远景线 2 规范耦合（完整推导） | 含谱流的 F²=0（体项+边界 δ 精确抵消），规范场走内涨落 | 符号 |
| `exp_beta_from_f.py` | 远景线 2 宇宙学预言（β 放弃） | β（跑动 G）从 f 推的两个候选机制（符号硬冲突，放弃） | 符号 |
| `exp_cosmological_hierarchy.py` | 远景线 2 层级问题 | Λ 能标选择，Λ=M_P/S^{1/4} 给正确层级（全息暗能量） | 数值 |
| `exp_holographic_from_framework.py` | 远景线 2 层级（N~S^{1/4}） | 理由 B（S~N⁴ 一维→四维）框架推论 + m=M_P/N 假设 | 符号 |
| `exp_rho_spectral_flow.py` | 远景线 2 谱流检查 | ρ_Λ（a₀ 阶）无谱流修正（f₀ 是积分矩、无边界项） | 符号 |
| `exp_two_N_relation.py` | 远景线 2 两个 N 各自作用 | Λ_eff=M_P/N_ext、m=πM_P/(N_ext·N_int)，解决层级张力 | 符号+数值 |
| `exp_seesaw_2800.py` | 远景线 2 seesaw | M_R=M_P/N_int²、m_ν=v²N_int²/M_P=81 meV，2800→1.6 倍 | 数值 |
| `exp_one_gives_two.py` | 远景线 2 1生2 | N_int 幂次=区分次数，M_R∝m²（平方=两次区分=ΔL=2） | 符号 |
| `exp_w_z.py` | 远景线 2 宇宙学预言 w(z) | c=√(2/3)（逼出 HDE 参数）+ w(z) phantom 演化 | 符号+数值 |
| `exp_gap1_seesaw.py` | 缺口 1 seesaw（1/2 bug） | type-I seesaw 精确公式 m_ν=Y_ν²v²/(2M_R)，1/2 是代码 bug | 符号 |
| `exp_gap1_Ynu_derive.py` | 缺口 1 Y_ν 推导（中间版本） | Y_ν 框架约定推导（历史） | 符号 |
| `exp_gap1_Ynu_path3.py` | 缺口 1 Y_ν=1（路径3） | Y_ν=1 精确（框架约定，非标定非√2非1.1），m_ν=40.7 meV | 符号 |
| `exp_gap5_wz.py` | 缺口 5 w(z)（v1，历史） | w(z) 第一版 | 符号+数值 |
| `exp_gap5_wz_v2.py` | 缺口 5 w(z)（v2，历史） | w(z) 第二版 | 符号+数值 |
| `exp_gap5_wz_v3.py` | 缺口 5 w(z)（v3，双重负结果） | w=-1（与 ΛCDM 重合无判别力）+ 尺度不变破缺不可救（λ_c=2 内部常数） | 符号+数值 |
| `exp_gap6_pi_factor.py` | 缺口 6 π 因子（v1，历史） | π 因子第一版 | 符号 |
| `exp_gap6_pi_v2.py` | 缺口 6 π 因子（v2） | π = 面积单位 4π 约定（S_obs=S_BH/π），c=√(2/3) 是框架自然结果 | 符号 |
| `exp_gap7_two_N.py` | 缺口 7 两个 N 精确关系 | 干净关系 m/ρ_Λ^{1/4}=2.64/N_int（N_ext 消掉）+ 「反推差 10³」根源=混淆质量标度/中微子 → N_ext/N_int 直接等式不存在（N_ext 是标定输入） | 符号+数值 |
| `exp_bridgeC_Gz.py` | 桥 C（G(z) 跑动）重新检查 | 净 β=α/f₂₀−2γ=−1.315（符号反转，右旋钮 Λ_eff 主导）+ 量级差 62 倍 + Λ 双重角色（引力 G 的 Λ vs 宇宙学常数 ρ_Λ 的 Λ） | 符号+数值 |
| `exp_bridgeC_Lambda_dual.py` | 桥 C（Λ 双重角色） | 候选出路「λ_c vs λ_min」不成立（G 和 ρ_Λ 都含 λ_c、λ_min、Λ）+ 精确形式：能标 Λ 谱作用量统一 vs 层级问题演化 + 真正出路需 Λ_G≠Λ_ρ（新结构） | 符号 |
| `exp_superconducting_tc_endogenous.py` | 超导（范式反转：相互作用=关联）| T_BKT=μ/32 只依赖相位刚度 J_s∝μ（几何），不依赖 V_eff（物质）+ 相位刚度 J_s 和自旋刚度 ρ_s 是同一「缺陷 Goldstone 模刚度」| 符号 |
| `exp_superconducting_tc_mu_lambdac.py` | 超导（μ↔λ_c 候选）| 掺杂 μ↔观察者截断 λ_c 的一元论对应，候选 A（μ=Λ/λ_c）最自然 → Tc=Λ/(32λ_c) | 符号 |
| `exp_superconducting_tc_room_temp.py` | 超导（室温无上限）| Tc=Λ/(32λ_c) 单调无上界，室温 300K 对应 Λ≈1.65 eV（铜氧化物能带宽度量级），是材料工程目标非理论禁止 | 符号+数值 |
| `exp_superconducting_tc_derivation_symbolic.py` | 超导（J_s 推导符号验证）| 代数链 J_s=ħ²n/(4m*)=g·μ/(16π)、T_BKT=g·μ/32 恒等 + 候选 A/B/C + μ² 坑（μ=Λ/λ_c vs Λ/√λ_c）| 符号 |
| `exp_superconducting_tc_stiffness_numeric.py` | 超导（J_s 数值验证）| 正常态 Drude weight 定义：抛物线校准 ρ_s=n/4m（误差 9.7e-5）+ Dirac ρ_s=N_D·g·μ/(16π) 线性 + 载流子密度 n∝μ²（抓出手推的 1/k、paramagnetic×2 因子错）| 数值 |
| `exp_superconducting_dos_spectral_dim.py` | 超导（态密度从谱维数导出）| 谱维数 d_s=2（热核 ∝1/t，斜率 −1.018）→ 态密度 ν(E)∝E → n(μ)∝μ² 三者闭环（框架内推导 n∝μ²，非手数态）| 数值 |
| `exp_superconducting_s2_dirac_dos.py` | 超导（「秤」=S² Dirac）| 内部 SU(2)→S² 的 Dirac 谱 ±(k+1)、简并 2(k+1)，态密度 ν₂(E)∝E（a=4.95）→ n∝μ²（p=1.973）。纠正「缺态密度」：ν 就是 S² Dirac | 数值 |
| `exp_superconducting_doping_finiteness.py` | 超导（掺杂挂哪个「有限性」量）| 框架 λ_min=π²/N²、λ_c=2；f₀=λ_c−λ_min、f₂=ln(λ_c/λ_min) 是「谱量」（→∞）非「有限性」（→0）；1/λ_c 才是有限性；量子化 N∝λ_min^{-1/2} 是 N↔λ_min 非 n↔λ_c | 符号+数值 |
| `exp_superconducting_doping_lambda_mod.py` | 超导（N↔λ_c 两面 = N↔λ_mod）| λ_mod=log(N²/(π²ln(2N²/π²)))≈5.32，e^{λ_mod}=204.75≈207=m_μ/m_e；λ_mod≠λ_c=2（差 2.66×）——「观察者有限性」连续面是 λ_mod 非 λ_c=2 | 数值 |
| `exp_superconducting_four_faces.py` | 超导（四个面是否一个东西的投影）| λ_min、λ_mod 随 N 变（是 N 的投影），λ_c=2 不随 N 变（独立常数=经典极限）——「观察者有限性」= N（量子化）+ λ_c=2（经典极限）两独立部分 | 数值 |
| `exp_superconducting_dome.py` | 超导（穹顶/固定 Tc 矛盾）| 「掺杂=λ_c/λ_min」=3320 大数（非填充比例 0~1）；N=128 框架固定常数（无「N 随掺杂变」机制）；「掺杂=观察者有限性」且 λ_c=2 固定 → Tc 固定（无穹顶），对不上铜氧化物穹顶 35K→133K→降 | 数值 |
| `exp_topological_charge_discrete.py` | 引力侧（拓扑荷 = 离散整数 = 数）| 绕数 f=e^{ink} → n∈ℤ 离散；Hopf 荷复合律 H(g∘f)=(deg g)²H(f) 离散乘法；「粒子数=拓扑荷（离散）」框架内成立（Hopf 荷=谱流，Exp6a）——用户「物质=拓扑缺陷→数」前半坐实 | 数值 |
| `exp_modular_flow_metric.py` | 引力侧（自指不动点第②问：模流→度规）| 模流（尺度不变 φ=-log r）→ 共形平坦 R=0（∇²(-log r)=0 数值 1.5e-4）；「模流→度规」给平（退回 e=δ）不给弯曲——确认「长程 ⟂ 弯曲」墙（长程=平，弯曲=短程），第②问不破墙 | 数值 |
| `exp_vortex_long_range.py` | 引力侧（拓扑涡旋的长程性）| 2D 涡旋相互作用 V(r)=ln r（对数长程，非 1/r）；涡旋是标量（绕数∈ℤ）、度规是张量（g_μν）——「标量涡旋 → 张量度规」是「长程 ⟂ 弯曲」墙的真正形状 | 数值 |
| `exp_lambda_c_curvature.py` | 引力侧（λ_c 位置依赖→曲率）| 位置依赖 λ_c（高斯鼓包）→ 短程弯曲（R≠0 峰值 0.541，远处衰减 1.5%）=「弯曲（短程）」半（缺陷=角亏，Q1 已解），不破「长程 ⟂ 弯曲」 | 数值 |
| `exp_power_law_curvature.py` | 引力侧（幂律梯度→长程标量弯曲）| 尺度协变 Ω=r^α → R=-(d-1)(d-2)α(α+2)r^{-2α-2}（幂律长程，符号+数值 p≈3.96）；纠正「长程=平」只对尺度不变成立，尺度协变给长程标量弯曲（spin-0，Weyl C=0）。⚠️ 2026-09-30 纠错：|∇φ|² 项系数原写 (d-2)、正确是 (d-2)/2（Wald 附录 D 共形变换公式），前置系数由 -2(d-1)(d-2)α(α+1) 修正为 -(d-1)(d-2)α(α+2)，幂次 r^{-2α-2} 不变 | 符号+数值 |
| `exp_scalar_vs_tensor.py` | 引力侧（标量 vs 张量）| 共形 g=Ω²η → Weyl=0（标量=温度）；各向异性 g=diag(-Ω²,1,1,1) → Weyl≠0（张量=风向）。「标量→张量」=引入方向（vielbein e_μ^a 的 a 指标，从内部 S²/Hopf 来）| 符号 |
| `exp_q_position_dependent.py` | 引力侧（张量层照抄标量层破法）| 各向异性 g=diag(-1,1,1,a(x)) 位置依赖 → Weyl≠0（张量弯曲）；方法论：标量 Ω(r)∝r^α→R≠0、张量 q(r)→Weyl≠0，同一个「常数→位置依赖幂律」| 符号+数值 |
| `exp_qdeform_position_weyl.py` | 引力侧（q 位置依赖→Weyl≠0，坐实）| 框架真实 q 变形度规 G_ab(q)=tr_q(X_aX_b)（各向异性 G_zz≠G_xx + 扭转 G_xy）做成 q(r) 位置依赖 → 各向异性/扭转位置依赖 → 非共形平坦 → Weyl≠0（张量）。破「长程 ⟂ 弯曲」自旋 2 层（概念上）| 符号+数值 |
| `exp_weyl_long_range.py` | 引力侧（Weyl 长程性坐实）| 1-G_zz/G_xx ∝ k^{-p}，p=1.93≈2（幂律，= 量子维度 [2]_q=2cos(π/(k+2)) 的 O(1/k²) 修正）；k(r)∝r^β → Weyl ∝ r^{-βp-2}（幂律长程）——「长程+张量」共存，自旋 2 层真破（不只概念，长程性坐实）| 数值 |
| `exp_topological_charge_density.py` | 引力侧（拓扑荷密度钥匙合法）| 拓扑荷（绕数）离散 ∈ℤ、拓扑荷密度（绕数/面积）连续（实数）——「物质=拓扑荷密度」合法（物质密度需连续）；但「k(r)=拓扑荷密度」仍是物质源问题（观察者内生物质，猜测非推导）| 数值 |
| `exp_three_bridges.py` | 引力侧（三座桥 = 标量线 + 张量线）| 桥三 ν₂→n（标量，n∝μ² 已通）、桥一 ν₂→k（标量，照抄桥三，缺「敏感度」权重）、桥二 ν₂→T_μν（张量，不能照抄——「权重=E」只给 T_00 标量，需「标量→张量」= q 位置依赖→Weyl）| 数值 |
| `exp_attention_unified.py` | 引力侧（注意力统一 w(E)=ρ）| ρ=C/λ（权重）、模流（log ρ 生成）、E 的秩（D 维数）三者由 ρ（迹 τ）统一 = 同一观察者的三面；「敏感度」权重 w(E)=ρ（不是新对象）；但 ρ=无偏好，掺杂=偏离无偏好（有偏好）| 符号 |
| `exp_fracture_strength.py` | 引力侧（路二：无偏好→断裂 = 结构选择门）| 均匀 D（无偏好）Tr(D⁴)=640、π-flux D（断裂）Tr(D⁴)=256（全局最优）——「无偏好→断裂」= 结构选择门（自发对称性破缺，框架已有）；断裂强度=π-flux 偏差（标量）；剩「断裂强度→物质密度」标量映射（物质=缺陷最后一环）| 数值 |
| `exp_fracture_to_matter.py` | 引力侧（断裂→物质 = 三步）| 断裂（π-flux）→结构（Dirac 点，固定）、掺杂（μ）→密度（n∝μ²，可变）——「断裂强度→物质密度」非直接映射，剩「断裂→掺杂」（π-flux→μ，μ 是输入）| 数值 |
| `exp_coarse_grain_fracture.py` | 引力侧（二元断裂→连续掺杂的粗粒化）| 局域二元 π-flux → 粗粒化 → 连续密度（0~1，标准统计力学）；但「连续密度=μ」+「局域断裂来源（涨落）」两步没推 | 数值 |
| `exp_final_wall.py` | 引力侧（最终墙：断裂 vs 掺杂是不同维度）| 断裂密度（无量纲，结构 0~1）vs 掺杂 μ（能量量纲，填充）——「断裂→掺杂」是「结构→填充」跨维度映射，需「涨落→断裂→粗粒化→μ」动力学（真边界，非新数学）| 数值 |
| `verify_hellmann_feynman.py` | 几何→物质桥（第 1 步：键序 = δE/δD）| Hellmann–Feynman：$K_{ij}=\delta E/\delta D_{ij}=\rho_{ij}$（密度矩阵元），数值有限差分误差 3.9e-7 | 数值 |
| `verify_bond_order.py` | 几何→物质桥（键序 rank-2）| 密度矩阵 $\rho_{ij}=\langle c_i^\dagger c_j\rangle$ 是 rank-2（对角=占据、非对角=相干），「标量→张量」假墙澄清 | 数值 |
| `derive_bond_Tmunu.py` | 几何→物质桥（第 2 步：键序→T_μν）| $T_{00}=-t\sum\rho_{ij}$（对角）、$T_{0i}=-it\sum(\rho-\rho^\dagger)$（非对角相位=电流 0.1488）| 数值 |
| `derive_Tmunu_noether.py` | 几何→物质桥（T_μν 严格推导）| Dirac 作用量 + Noether → $T^{\mu\nu}=i\bar\psi\gamma^\mu\partial^\nu\psi$ → 非相对论极限 → 键序公式；守恒 $\partial_\mu T^{\mu\nu}=0$（两项抵消）| 符号 |
| `derive_coarsegrain.py` | 几何→物质桥（第 3 步：粗粒化）| 窗口平均 + 拓扑标度律（芯<<σ<<间距）+ 拓扑荷守恒（绕数 8→8）| 数值 |
| `close_einstein.py` | 几何→物质桥（第 6 步：标量 Einstein）| 角亏 δ=4πGm → $R=2\delta=8\pi G T_{00}$（m=0.5/1/2 闭合）| 数值 |
| `close_tensor_einstein.py` | 几何→物质桥（第 6 步：张量 Einstein）| $G_{\mu\nu}=8\pi G T_{\mu\nu}$ 三分量（能量→牛顿势、动量→引力磁、应力→引力电）| 数值 |
| `derive_nonlinear_einstein.py` | 几何→物质桥（非线性 EH + 反向映射）| FRW 完整 $G_{\mu\nu}$ 给 Friedmann 方程 $3(\dot a/a)^2=8\pi G\rho$（非线性）；弯曲时空 Dirac $(i\gamma^\mu\nabla_\mu-m)\psi=0$（反向映射）| 符号 |
| `derive_Tij.py` | 几何→物质桥（T_ij 应力）| 应力=动量流 $T_{ij}=\frac1N\sum_k(\partial\varepsilon_k/\partial k_i)k_j n_k$，$T_{xx}=T_{yy}=0.8095$（压力）| 数值 |
| `verify_su2_k.py` | 几何→物质桥（自旋联络：量子化绕开分离）| Chebyshev 截断 $\delta=2\cos(\pi/(N+1))\Rightarrow\Delta_N=0$ → SU(2)_k（level k=N-1）独立于 U(1) 磁通，分离墙量子层消解 | 符号 |
| `verify_weyl_Tmunu.py` | 几何→物质桥（Weyl ≠ T_μν）| FRW 共形平坦 Weyl=0 但 $T_{\mu\nu}\neq0$（$C_{0101}=C_{1212}=C_{2323}=C_{0123}=0$）——几何≠物质 | 符号 |
| `verify_quantum_metric.py` | 陈数-涡旋对应（量子度规 ∫g）| QWZ 模型 ∫g 随 m 平滑（0.240→0.097），C 是 0/1 阶跃——∫g 模型依赖，不 ∝C 不 ∝C² | 数值 |
| `verify_chern_tc.py` | 陈数-涡旋对应（陈数 vs 载流子密度）| p+ip 模型：C 是拓扑阶跃、n 是光滑费米海——两者独立，f(C)∝C² 不从体来 | 数值 |
| `verify_large_C_fixed.py` | 陈数-涡旋对应（大陈数 ∫g 标度）| 手征 p+ip 缠绕 N（m=-1 修复陈数 bug）：∫g/C≈0.113 常数 → ∫g ∝ C（线性），不是 C² | 数值 |
| `verify_kramers_robust.py` | 内禀 Kramers（对 T 破缺鲁棒）| π-flux T'²=−1 对通用 T 破缺（t₂）破简并（[1,1,...]）——「鲁棒」是特定反对易类，非通用磁杂质 | 数值 |
| `exp_kramers_pairing_class.py` | 涌现 Kramers → DIII 类（第1步）| 实空间 J 与键配对的对易判据（混合，非局域 J 的教训）| 数值 |
| `exp_kramers_pairing_4x4.py` | 涌现 Kramers → DIII 类 | 4×4（子格×谷）配对分类，DIII vs D 分岔（符号坐实）| 符号 |
| `exp_kramers_commute_check.py` | 涌现 Kramers → DIII 类 | J 与 s/p 配对的对易（实空间，混合）| 数值 |
| `exp_kramers_bdg_survival.py` | 涌现 Kramers → DIII 类 | T' 存活判据（实空间，全偶重数）| 数值 |
| `exp_kramers_majorana_count.py` | 涌现 Kramers → DIII 类 | 涡旋芯 Majorana 计数（谷内 vs 谷间）| 数值 |
| `exp_kramers_momentum_class.py` | 涌现 Kramers → DIII 类 | 动量空间判据（干净，钉死 s→DIII / p→D）| 数值 |
| `exp_diii_full_gap_scan.py` | 涌现 Kramers → DIII 类 | 完全 gap 扫描（Bogoliubov-Fermi 表面 cos²kx+cos²ky=0.4）| 数值 |
| `exp_diii_full_gap_construct.py` | 涌现 Kramers → DIII 类 | 完全 gap 构造（谷三重态 d 矢量）| 数值 |
| `exp_diii_valley_triplet.py` | 涌现 Kramers → DIII 类 | 谷三重态 τ_x/τ_z（{τ,J}=0，谷 SU(2)）| 符号 |
| `exp_valley_triplet_construct.py` | 涌现 Kramers → DIII 类 | 谷三重态精确构造（非局域）| 数值 |
| `exp_diii_valley_triplet_pairing.py` | 涌现 Kramers → DIII 类 | 谷三重态配对 | 数值 |
| `exp_diii_dvector_final.py` | 涌现 Kramers → DIII 类 | Δ=σ_y⊗(d·τ) 费米统计 + T' 存活（符号坐实，3He-B 对应）| 符号 |
| `exp_diii_dvector_gap.py` | 涌现 Kramers → DIII 类 | τ 反对易 P，T' 存活 rel=0.000（实空间坐实）| 数值 |
| `exp_diii_dvector_momentum.py` | 涌现 Kramers → DIII 类 | 动量奇 d(k) 在 Γ 点 d(0)=0，Bogoliubov-Fermi 表面拓扑必然 | 数值 |
| `exp_doping_DD_selfadjoint.py` | μ 墙破解（D-D 自反）| 掺杂 = D 与 D' 自反耦合 + 谱不对称 → 费米能级差 → 粒子转移（连续掺杂）| 数值 |
| `exp_doping_interface.py` | μ 墙破解（接口）| μ_eff=ΔEF → T_BKT=μ_eff/32 欠掺升 → min(T_BKT,T_mf) 出穹顶 | 数值 |
| `exp_doping_calibration.py` | μ 墙破解（量级标定）| 杂质浓度→转移量→μ_eff→T_BKT 量级 | 数值 |
| `exp_doping_calibration_exact.py` | μ 墙破解（精确标定）| 固定粒子数 μ(p)，对接真实铜氧化物卡强关联 | 数值 |
| `exp_entanglement_mu.py` | μ 墙（纠缠谱）| 纠缠谱找 μ（十八轮判负之一）| 数值 |
| `exp_entanglement_mu_scan.py` | μ 墙（纠缠谱扫描）| 纠缠谱 μ 扫描 | 数值 |
| `exp_strong_correlation.py` | 强关联重整化 | 缺陷→曲率 / 自指→自能 / 关联群三路判负，收敛付费桥 2 | 数值 |
| `exp_doping_self_energy.py` | 强关联（思路一）| D-D 自反→自能 Σ=t_p²G₂（一体杂交自能，负结果）| 数值 |
| `exp_bridge_fee.py` | 强关联（过桥费）| 局域化动能 2t（后被「泡利禁止」修正）| 数值 |
| `exp_pairing_locality.py` | 强关联（配对局域性）| 同格点配对=0（泡利），配对只在最近邻（r=1 A-B）| 数值 |
| `exp_vortex_repulsion.py` | 排斥几何来源 | 同号拓扑荷排斥（费米子 π 磁通 Z₂ 无同号，负结果）| 数值 |
| `exp_centrifugal_repulsion.py` | 排斥几何来源 | 离心排斥=角动量动能（束缚态按角动量分层，排斥 1.07）| 数值 |
| `exp_phase_stiffness_vs_vortex.py` | 排斥几何来源（判据）| 涡旋能量=πJ_s ln(L/a)（系数 3.17≈π），排斥=相位刚度两面 | 数值 |
| `exp_bkt_duality_verify.py` | 对偶推 BKT | BKT 普适跳变 J_s(T_c)/T_c=2/π=0.6366（MC 螺旋模量）| 数值 |

## 质量谱审计 + N=128 有向区分推导链（2026-10-01，22 脚本）

> 这一轮是质量谱数值层的独立审计：发现「无自由参数推出 207」不成立（三个选择点：λ_min 选 π²、步长 c=1、N=2⁷=128 事后对齐 + 群论计数错误）。八条负路径重推 N 全撞「7=2³−1 是 3 个 qubit 状态数，不是 7 个 qubit」；但「有向区分」公设的连续面（有向→cos θ）破局，给出 N=128 的候选推导链。见 vault 笔记 [[N=128的来源：从有向区分到Chebyshev（候选推导链）]] + [[质量谱审计收口总结（三层状态+四个选择点+四条路）]]。

### 审计四路（N=128 事后对齐坐实）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_mass_route3.py` | 路 3：7→2⁷ 换其他组合量 | 只有 2⁷ 命中 207（≈反解值 128.7），事后对齐指纹 |
| `exp_mass_route4.py` | 路 4：群论计数 | Z₂³ 只有 3 自由度，7=2³−1 是状态数，正确计数 8 或 7 不给 207 |
| `exp_mass_route5_scan.py` | 第 6 步：全组合扫描 | N∈{3,7,8,14,21,49,128,168,5040}×λ_min，唯一命中 207 是 N=128+π² |
| `exp_three_Z2_uniqueness.py` | 三个 Z₂ 唯一性（缺口10） | 观察者侧 s 唯一 = Aut(ℝ⁺) 连续对合自同构（群论定理） |

### 八条负路径（重推 N，不看 207）

| 脚本 | 路径 | 结论 |
| --- | --- | --- |
| `exp_neutrino_N.py` | 中微子观测反解 N | N≈142（差 19%，同量级不命中） |
| `exp_neutrino_tension.py` | 中微子张力 | 40.7 < 50.1 meV（Δm²₃₁ 下限，差 23%） |
| `exp_neutrino_tension_v2.py` | 中微子张力 v2 | Δm²₂₁ 隐藏张力 12.6 倍（代际比 207 内在矛盾，中微子=207 从真预言降级为候选+数据张力） |
| `exp_N_relative_version.py` | D-D 自反找 N | N 是结构侧，不在填充层 |
| `exp_fermi_surface_N.py` | 费米面面积 | 2D 费米面上限 4π²≈39.5 < 128 |
| `exp_spiral_area.py` | 螺旋面积 | O(1)，不给 128 幂次 |
| `exp_spiral_curvature_dof.py` | 螺旋曲率自由度导数 | 一次/二次式，不给 128 |
| `exp_doubling_steps.py` | 自指加倍 | 「7 个加倍」=「7 个自由度」同一错误 |
| `exp_selfref_recursion.py` | 自指递归/高阶自同构 | 平方递归 N→N² 给无限维，指数递归给 168 非 128 |
| `exp_power_set_128.py` | 幂集 128 | 假出口（幂集=独立 qubit=自由度） |
| `exp_power_set_constraint.py` | 幂集约束 | 7 元素不独立，合法子集 26 非 128 |

### 有向区分推导链（N=128 候选来源，正结果）

| 脚本 | 段 | 内容 |
| --- | --- | --- |
| `exp_directed_distinction.py` | 段 1-5 | 3Z₂→7灯→128模式→布尔傅里叶→有向桥 |
| `exp_real_part.py` | 段 3-4 | 有向=反厄米（±i）、取实部=自反性（对称/反对称分解） |
| `exp_half_circle.py` | 段 5-9 | cos 偶函数→半圆、Chebyshev、+1 尺度破缺 |
| `exp_fill_gaps.py` | 段 6-7 | 布尔傅里叶、无偏好→角度均匀（补齐跳步） |
| `exp_fix_modular.py` | 纠错 | 纠正「θ=log λ」误用模流（模流=时间维度，非角度），角度均匀=旋转对称 |
| `exp_circle_half_contradiction.py` | 缺口 A | 圆 vs 半圆参数化 bug（圆→65 值，半圆→128 值） |
| `exp_radix_choice.py` | 缺口 B | 数值序 vs 角度序（进制/排序） |
| `exp_close_gaps_AB.py` | 缺口 A+B 闭合 | 区分=二分递归（编号 n 单调对应角度 θ），半圆上做 |

## 29.2 结构路线探底（2026-10-02，5 脚本）

> 缺口 3「第一→第二代 29.2」：先推结构、后看数（不反推），四个候选全排除。见 vault [[族维度：轻子λ_c机制推广到夸克（第一刀：颜色三=代三S₃两面）]] 第二十六刀（26.1–26.9）。

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_gap3_29p2.py` | 数据边界：29.2 = (m_c/m_u)/(m_s/m_d) 相对误差 ~20%，27(3³)/32(2⁵) 都在 1σ 内 | 蒙特卡洛 + 一阶传播 + 不对称敏感性三重交叉 |
| `exp_gap3_signature_rotation.py` | 号差面严格性 P1–P6：转置=反射（det=−1，平方=+I）、号差 J²=−I（±i）、「转置=号差」是松散类比（非同构） | 符号 |
| `exp_gap3_transpose_factor.py` | 先推结构：转置对称化 P_sym=(I+(12))/2 迹2、反对称化 P_anti=(I−(12))/2 迹1、3-循环完全对称化迹1 → 自然因子 {3/1,3/2,2/1} 不给 29.2 | 符号 |
| `exp_gap3_power_source.py` | 幂次来源=「区分=二分」递归→2 的幂（N=128=2⁷）；3 的幂需三分递归（框架没有）→ 27=3³ 排除；三个转置生成 S₃（不独立）、转置类大小 3（状态数） | 符号 |
| `exp_gap3_s3_binary.py` | 5 混三分对象：S₃ 非平凡元素 5 = 3 转置（阶2）+ 2 个 3-循环（阶3），二分选择只作用阶2 → 32=2⁵ 排除；Z₂³ 非平凡元素 7 全阶2（对照无矛盾） | 符号 |

**四个候选全排除**：27=3³（无三分递归）/ 32=2⁵（5 混三分对象）/ 转置投影维数比（给 {3/1,3/2,2/1}）/ 缺陷能级=3 代（框架谱无 3 重，复用 `exp_generation_3_probe`）。**∴ 29.2 结构路线（表示论/二分递归/缺陷谱）原则上给不出**，需动力学机制（Yukawa 跑动/RG，v12 附录六路线之争）。**29.2 = 已探明的开放，记录位置，主线转 CKM/PMNS。**

## 质量谱动力学探底（2026-10-03，13 脚本）

> 从「29.2 具体数字」偏回「质量谱动力学」纲领，撞出几乎闭环的链。见 vault [[质量谱：时间+观察者截断+号差旋转（精确化）]] §十三 + [[四费米子相互作用：δD玻色场积掉与关联刚度软模（质量谱动力学探底）]] + [[付费桥2精确化：π磁通SU(2)是动量空间的（不可约分解）]]。

### 完整推导链 + 公式（质量谱动力学的核心）

> 一句话：**质量层级（指数）来自「穿过有限性」（隧穿），指数里的 n = 量子化整数（= 代阶 = 绕数 = 链接数 = 阶）**。全程程序核实（sympy 群论 + 独立推导 + Jones 精确计算）。

**推导链（每环程序核实）**：

$$\underbrace{\text{公设「观察 = 一次有向区分」}}_{\text{区分 = 二分}} \xrightarrow{J^2=-I} \underbrace{\text{2 值（±i）}}_{\text{有限}} \xrightarrow{\text{2 值同构}} \underbrace{\text{泡利 }\{0,1\} + \text{截断 }[\lambda_{\min},\lambda_c]}_{\text{有限性两面}} \xrightarrow{\text{指数截断}} \underbrace{\rho=\tfrac1\lambda e^{-\lambda/\lambda_c}}_{\text{隧穿}} \xrightarrow{\lambda_{\text{mod}}=\log\frac{C}{\lambda_{\min}}} \underbrace{m_n=e^{\lambda_{\text{mod}}n}}_{\text{质量指数}} \xrightarrow{n=\text{阶}} \underbrace{n=1,2,3}_{\text{量子化整数}}$$

**关键公式**：

| 环节 | 公式 | 脚本 |
| --- | --- | --- |
| 公设 | 观察 = 一次有向区分，$J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$，$J^2=-I$ | `exp_mass_once_axiom` |
| 二分→有限 | $J^2=-I \Rightarrow$ 本征值 $\pm i$（2 值）$\Rightarrow$ 有限（2 是有限整数） | 同上 |
| 2 值同构 | 区分 ±i ↔ 泡利 {0,1} ↔ 截断 {λ_min,λ_c}（同一个「一个 bit」的三个实现） | `exp_mass_once_axiom2` |
| 隧穿（观察者态） | $\rho=C/\lambda$，$C=1/\ln(\lambda_c/\lambda_{\min})$，指数截断 = 隧穿概率幅 | `exp_mass_principle_once` |
| λ_mod（模流频率） | $\lambda_{\text{mod}}=\log\frac{C}{\lambda_{\min}}=\log\frac1{\lambda_{\min}}-\log\ln\frac{\lambda_c}{\lambda_{\min}}$（IR 主导 7.41，UV 次领头 2.09，N=128 时 λ_mod=5.32） | `exp_mass_lambda_mod_structure` |
| 质量指数 | $m_n=e^{\lambda_{\text{mod}}n}$ | `exp_mass_winding_generation` |
| 代阶 | 两个 Z₂ → S₃ → 共轭类阶 {1,2,3} | `exp_mass_winding_verify` / `exp_mass_link_order` |
| 链接数=阶（经典极限） | 环数（cycle 数）= n − 阶 + 1（阶1→环3、阶2→环2、阶3→环1） | `exp_mass_jones_order` |
| 链接数=阶（量子精确） | Kauffman 括号最低 d 次幂 = n − 阶（阶1→d²、阶2→d¹、阶3→d⁰） | `exp_mass_jones_order_quantum` |

**程序核实状态**：凡「数学结构 / 结构来源 / 群论对应 / Jones 精确 / 2 值同构」全部 sympy/numpy 坐实；只剩 2 个本体论/类比（隧穿=有限性、2值为何是占据/尺度）如实标注「本质无法程序化」。

**⚠️ 未精确接回**：质量指数 $m_n=e^{\lambda_{\text{mod}}n}$ 的形式有了、n=阶坐实了，但 $e^{\lambda·n}$ 到 207/3477 的具体数值仍是候选（之前审计「无自由参数不成立」——三个选择点 λ_min/步长/N=128 未独立逼出，见 [[质量谱审计收口总结（三层状态+四个选择点+四条路）]]）。

### 29.2 探底（5 脚本）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_gap3_generation_mapping.py` | 2−δ_N/λ_mod 代分量比能否先验给 29.2：2−δ_N 是 O(1/N²) 精细小量、候选「代→N」映射跨代比全远小于 577/19.8、反解命中 N_down≈16 是事后合理化 | 数值 |
| `exp_gap3_color_triadic.py` | 颜色三分→三分递归：3-循环=两转置乘积、阶3≠分支数3（「两个不同的3」）、dim(3⊗3⊗3)=27 是维数非递归 | 符号 |
| `exp_gap3_vacuum_propagator.py` | 背景传播子 G₀ 对角=0（真空不空只在非对角）；π-flux 4 零模（2 Dirac 点×2）=掺杂自由度（断裂→掺杂结构侧） | 数值 |
| `exp_gap3_vacuum_correlation.py` | 真空关联 G₀ 随距离衰减：异子格 ~1/r^1.6 幂律长程 | 数值 |
| `exp_gap3_density_correlation.py` | 密度-密度关联 χ=-|G₀|²~1/r^3.2（排斥，泡利反关联，Wick 定理） | 数值 |

### 攻付费桥2（4 脚本）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_bridge2_local_U.py` | 缺陷局域 SU(2) 重叠→局部U：δF 精确局域 2 矩阵元（δ函数式）、两缺陷精确不相交、翻转 edge 破坏 J_p²=−I | 数值 |
| `exp_route_A_scale.py` | 路A 真空长程关联给质量层级：幂律（相互作用）≠指数（质量层级），标度正交 | 数值+符号 |
| `exp_route_B_valley.py` | 路B 两个谷作局域双通道：零模 PR≈64-80、主导动量在 Dirac 点（动量空间非局域） | 数值 |
| `exp_route_C_sw.py` | 路C 两 D 耦合+SW：给非局域 superexchange（J=4t²/Δ），不给局域 U | 解析 |

### 质量谱动力学地基 + 绕数=代（4 脚本）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_mass_tunneling_from_interaction.py` | WKB 隧穿 λ=0（问错对象：隧穿穿的是「公设的有限性」，不是 WKB 势垒） | 数值（负） |
| `exp_mass_principle_once.py` | 公设「一次」=有限性→泡利（n∈{0,1}）+截断（λ∈[λ_min,λ_c]），三者都是二分/有限 | 符号 |
| `exp_mass_lambda_mod_structure.py` | λ_mod 独立推导：log(C/λ_min)=log(1/λ_min)−log(ln(λ_c/λ_min))，IR 主导+UV 次领头 | 符号+数值 |
| `exp_mass_winding_generation.py` | 绕数=代=量子化整数（S¹ 绕数 0,1,1 ≠ 阶 1,2,3，绕数是拓扑荷=量子化整数），闭环 | 符号 |

### 绕数=代=链接数=阶 程序核实（4 脚本）

> 把「绕数=代」从「身份识别」补到「程序核实」——群论 + Jones 精确计算。见 vault [[质量谱：时间+观察者截断+号差旋转（精确化）]] §十三。

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_mass_winding_verify.py` | 绕数=代结构来源：两个 Z₂（转置，阶2）生成 S₃（6 元素）、S₃ 共轭类阶 {1,2,3} | 符号（群论） |
| `exp_mass_link_order.py` | 链接数=阶：共轭类代表元的阶 {1,2,3}（不是类大小 {1,3,2}） | 符号（群论） |
| `exp_mass_jones_order.py` | 链接数=阶 经典极限：环数（cycle 数）= n − 阶 + 1（阶1→环3、阶2→环2、阶3→环1） | 符号（Permutation） |
| `exp_mass_jones_order_quantum.py` | Jones 量子值最低 d 次幂 = n − 阶（阶1→d²、阶2→d¹、阶3→d⁰），Kauffman 括号 d 次幂按阶分层 | 符号 |

### 公设→有限→泡利+截断 程序核实（2 脚本）

> 把「公设→有限性」从「诠释桥」坐实为「数学」——见 vault [[质量谱：时间+观察者截断+号差旋转（精确化）]] §十三。

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_mass_once_axiom.py` | 公设→有限：区分=二分（J²=−I→±i→2值→有限）是数学，不是诠释桥 | 符号 |
| `exp_mass_once_axiom2.py` | 有限→泡利+截断：2 值同构（区分 ±i、泡利 {0,1}、截断 {λ_min,λ_c} 是同一个「一个 bit」的三个实现） | 符号 |

## 缺口 8 八刀 + 缺口 11 1生2（2026-10-02，2 脚本）

> 缺口 8（电弱标度 $v\sim M_P/N_{\text{int}}^8$ 的「8」）查证 = 巧合；缺口 11（Y_ν 动力学 / 1生2）形式化精确化。

### 缺口 8 八刀查证（`exp_gap8_badao.py`）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_gap8_badao.py` | 「8」是事后对齐：$\log_{128}(M_P/v)=7.92$ 非精确 8，k=8 给 169 GeV vs 246 GeV（差 1.45 倍），「8」只是 7/9 间最近整数；三候选全排除（$2^3$ 群阶≠指数、Chebyshev N=8 是 N 值≠指数、$2\times4$ 无机制） | 数值+符号 |

**结论**：$v\sim M_P/N_{\text{int}}^8$ 的「8」= 巧合（事后对齐），非结构来源。「群阶 8 ≠ 指数 8」是对象错误（AGENTS 三问①）。$v$ 绝对标度属「标定输入」档。推荐优先级变 **11 > 10 > 12**（8 关闭）。

### 缺口 11 1生2 形式化（`exp_gap11_Ynu_dynamics.py`）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_gap11_Ynu_dynamics.py` | 精确分界：【严格】$m=\Lambda_{\text{eff}}\lambda_{\min}^{1/2}$（能隙）+ seesaw 平方 $m_D^2/M_R$（矩阵对角化）；【候选】「区分次数=$Z_2$个数 $k$→$\lambda_{\min}^{k/2}$」是相对化模式假设，非公理推导 | 符号 |

**结论**：「1生2」从「有理由的猜测」精确化为「候选链」，核心一步（区分次数→λ_min 幂次）是【未证实/待推导】档，非【否证】。与缺口 15 的 N=128 推导链是同一「候选链」模式。见 vault [[尺度读出与宇宙学预言：f 来源完整推导]] §9.8。

## 超导 Tc 线 + 色禁闭线（2026-10-02，27 脚本）

> 从「2.5 分数维」三锚点挖穿出发，推到超导 Tc 统一公式 + 色禁闭四层。见 vault [[2.5分数维线索收口：三锚点挖穿与对标失败]] + [[超导Tc的温度来源：KMS条件与模流频率（从N=128到112K）]] + [[声子=缺陷网络的集体模：BCS的ω_D与普适Tc公式的缺口]] + [[D谱编码电子不编码原子核：超导与核质量的本体论边界]] + [[色禁闭=无外部观察者的推论：框架的独特角度]]。

### 超导 Tc 线（15 脚本，`exp_sctc_*`）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_sctc_lambda_mod.py` | λ_mod 修正：Tc=Λ/64 偏大 3.3 倍 → λ_mod=5.32 偏 1.2 倍（模流频率替代 λ_c=2） | 数值 |
| `exp_sctc_lambda_mod2.py` | λ_mod 修正的脚本修正（f-string 转义 bug） | 数值 |
| `exp_sctc_lambda_sensitivity.py` | λ_mod 对 N 的敏感性：e^λ_mod=207 只在 N=128 撞，N 微调破坏 | 数值 |
| `exp_sctc_lambda_mod_exact.py` | λ_mod = log ρ 谱最大特征值，精确等式（差=0），log log 修正 = 归一化常数 C | 数值 |
| `exp_sctc_kms_temp.py` | KMS 条件：温度 T=Λ/λ_mod（模流频率 = 逆温度×能量），Tc=T/32=112K | 数值 |
| `exp_sctc_N_knob.py` | N 是温度旋钮：Tc(N) 单调降，室温 300K 对应 N≈17 | 数值 |
| `exp_sctc_phonon.py` | 声子 ω_D = J_s·λ_mod = Λ/16π = 381K，对标德拜温度 | 数值 |
| `exp_sctc_lambda_bcs.py` | λ_BCS = 2/π（BKT 跳变常数），Tc_BCS = 1.13·ω_D·e^{-π/2} = 89K | 数值 |
| `exp_sctc_2overpi.py` | 2/π 结构来源 = 涡旋能量 πJ_s ln ↔ 涡旋熵 2 ln 对偶平衡，2/π = 维度/π | 数值 |
| `exp_sctc_unified_fit.py` | 统一公式 T_c≈54Λ(eV)K 对标：铜氧化物偏 0.81~0.97，Nb 失效 | 数值 |
| `exp_sctc_lambda_dual.py` | 三问①：质量(指数 e^λ_mod) vs 温度(倒数 1/λ_mod) 是观察者截断的两个反相关投影 | 数值 |
| `exp_sctc_tunneling_thermal.py` | 三问①到底：指数 vs 倒数 = 隧穿(量子)↔热激活(统计)对偶，同源(观察者势垒 λ_mod) | 数值 |
| `exp_sctc_hydride_fit.py` | 补 M 输入：氢化物 Tc 对标，λ≈0.47(中等耦合)非 2/π(强耦合)，两条室温路 | 数值 |
| `exp_sctc_webfit.py` | 对标实测：强耦合铜氧化物偏 1.02~1.22 / 中等耦合氢化物偏 0.94~0.99 / 1层铜氧化物+弱耦合失效 | 数值 |
| `exp_sctc_order_parameter.py` | 序参量对偶 → λ_BCS=2/π 结构同源（幅度=BCS/相位=BKT，对偶平衡 2/π=维度/π） | 数值 |

### 色禁闭线（7 脚本，`exp_confinement_*`）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_confinement_su3k.py` | SU(3)_k 量子维度 [3]_q = 3-4sin²(π/(k+3))，k=2 给 φ（黄金比） | 数值 |
| `exp_confinement_mp_ratio.py` | 核质量比 m_p/m_e 两候选：N²/π²=1660（差10%）/ 6π⁵=1836（差0.001%） | 数值 |
| `exp_confinement_lambda_qcd.py` | Λ_QCD = 尺度破缺×电弱标度 = 148 MeV（反解凑），卡色的 β 函数 | 数值 |
| `exp_confinement_seesaw.py` | Λ_QCD 的 seesaw 式幂次 8 候选（Λ_eff×λ_mod=110 / (m_e·m_μ·v)^(1/3)=237 等），全反解凑没命中 200 MeV | 数值 |
| `exp_confinement_singlet.py` | 结构禁闭走通：3⊗3⊗3 = 10⊕8⊕8⊕1（色单态 = 重子 = 三夸克），群论 | 数值 |
| `exp_confinement_flip.py` | 翻转：Λ_QCD 绝对数值 → 结构因子（Λ_QCD/m_e=391 等），结构因子没找到干净组合 | 数值 |
| `exp_confinement_goldstone.py` | GMOR 锚点：手征破缺→Goldstone 介子 m_π²=(m_u+m_d)⟨ψψ⟩/f_π²=12922→m_π=114 MeV，绝对卡手征凝聚 | 数值 |

**色禁闭线补充（2026-10-05，Λ_QCD 相对标定判负，1 脚本）**：

> 承接色禁闭线「Λ_QCD 绝对能标卡 β 函数」，补「相对标定」角度：框架「无绝对尺度」只能给比例不能给绝对值，问 λ_min=π²/N² 的幂次/指数/对数能不能给 M_P/Λ_QCD≈10¹⁹。**三个候选全「反解命中」但参数无来源**：幂次 α≈6.14（α=6=|S₃| 差 2.9 倍，且「先数后结构」盯数 +「阶 6 vs 幂次 6」对象不同）、指数 c≈0.027（无来源）、对数 β≈−0.53（反解凑）。**结论**：Λ_QCD 绝对能标（卡 β 函数）+ 相对比例（卡 λ_min 幂次无来源）**两层都判负**——Λ_QCD 是「需 β 函数 + μ 来源」两个未解决结构问题，λ_min 幂次不是捷径。见 vault [[色禁闭=无外部观察者的推论：框架的独特角度]] §④。

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_lambda_min_qcd_ratio.py` | λ_min 幂次/指数/对数给 M_P/Λ_QCD 比例：α≈6.14（α=6 差 2.9 倍）、c≈0.027、β≈−0.53，全无结构来源（盯数） | 数值 |

### 2.5 分数维（5 脚本，`exp_2p5_*`，负结果）

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_2p5_theorem4.py` | 定理 4 E∝N^{2.5} 是平均场近似，精确 N^{1+1/d} ln N（斜率 1.75→1.5） | 数值 |
| `exp_2p5_ds25.py` | 分数谱维数 d_s → 态密度 ν∝E^{d_s-1} → n∝μ^{d_s}（d_s=2.5 链条） | 数值 |
| `exp_2p5_dispersion.py` | 色散关系纠错：抛物线 ν∝E^{d/2-1} vs Dirac ν∝E^{d-1}（Tc 标度差一个维度） | 数值 |
| `exp_2p5_layered_ds.py` | 层状格点谱维数 d_s 在 2~3 可调（L=4 给 2.55） | 数值 |
| `exp_2p5_layered_ds2.py` | 层状格点谱维数（正确 t 范围重跑） | 数值 |

### π 磁通配对（13 脚本，`exp_pi_flux_*` + `exp_bdg_*`，接口非独有，2026-09-24 迁移）

> 从 `pi_flux_pairing/` 迁移（2026-10-02）。推「π 磁通 → 配对对称性」，结论「**接口非独有**」（超导是标准凝聚态，非独有预言）。见 vault [[π磁通配对推导：谷奇配对与手征p+ip拓扑超导（接口非独有）]] + 预印本 1.17。

| 脚本 | 内容 | 验证 |
| --- | --- | --- |
| `exp_pi_flux_dirac.py` | π 磁通 Bloch 哈密顿量 Dirac 谱 + 手征 Γ + 涌现时间反演 | 符号 |
| `exp_bdg_pairing_parity.py` | BdG + 粒子-空穴对称 ⟹ 配对宇称约束 + 子格间 iσ_y | 符号 |
| `exp_pi_flux_lattice.py` | 全格点 π 磁通 D：Dirac 零模 + T²=−1 | 数值 |
| `exp_pi_flux_dos.py` | π 磁通 DOS ∝ \|E\| + 掺杂 N(μ)∝\|μ\| | 数值 |
| `exp_pi_flux_tc.py` | 掺杂 Dirac 的 Tc：BCS 型 + 量子临界阈值 V_c | 数值 |
| `exp_pi_flux_vhs.py` | van Hove 奇点：DOS 对数发散 + Tc 增强 | 数值 |
| `exp_pi_flux_chern.py` | 手征 p+ip 的 Chern 数 C=1 | 数值 |
| `exp_pi_flux_majorana.py` | 手征 p+ip 涡旋芯 Majorana 零模 | 数值 |
| `exp_pi_flux_bkt.py` | 超流刚度 J_s + BKT 温度 | 数值 |
| `exp_pi_flux_tc_3d.py` | 三维 BCS Tc（V_eff 是自由参数） | 数值 |
| `exp_pi_flux_spontaneous.py` | 自发 vs 手放 π 磁通：完全磁通平带是小图（N≤16）伪影 | 数值 |
| `exp_pi_flux_temperature.py` | 温度能否区分自发 vs 手放：ΔF/N→0 消失 | 数值 |
| `exp_pi_flux_chern_boundary.py` | 拓扑荷（陈数）能否救：体陈数对 holonomy 不敏感 | 数值 |

**结论（接口非独有，勿回潮）**：超导线推到底 = 标准凝聚态复述（配对对称性=费米统计、拓扑=Read-Green/Sato、Tc 推不出，V_eff 是接入）。根因：理论推「几何+联络+对称」，推不出「物质相互作用」。

## 运行

```powershell
py -m experiments.exp_step1_ontology_R
```

每个脚本跑完写 `experiments/<name>_last_run.json`（数值快照）。

## 完整脚本清单（分组摘要，非穷举；experiments/ 现有 ~812 个实验脚本，总数以文末「状态」节为准，各批次见对应章节）

> 本清单按批次分组摘要；每批次完整脚本列表见上方各章节「脚本清单」表。12-12 收口批（20 脚本）见「桥 C 收口 + 因果偏序组装 + 付费桥 2 最终 + 具身智能」节。

- **基础（13）**：步骤 1–8（`exp_step1_ontology_R` ~ `exp_step8_bending`）+ 定理 A–E（`exp_theorem_A` ~ `exp_theorem_E`）。
- **严格证明（7）**：`exp_step3_state_rho_rigorous`、`exp_step4_point_rigorous`、`exp_step5_metric_rigorous`、`exp_theorem_A_rigorous`、`exp_theorem_C_rigorous`、`exp_theorem_D_rigorous`、`exp_reference_citations`。
- **定理 B 非线性（3）**：`exp_theorem_B_nonlinear`（Liouville）、`exp_theorem_B_general`（一般 Ricci）、`exp_residual1_anisotropic`（3D 球对称）。
- **变分→EH（2）**：`exp_eh_palatini`（Palatini 恒等式）、`exp_eh_chain`（整合 + 8πG）。
- **物质源 T_μν（4）**：`exp_matter_Tmunu_gauge`（规范场无迹）、`exp_matter_Tmunu_full`（完整整合）、`exp_matter_spectral_action`（完整 Dirac 骨架）、`exp_matter_fermion`（费米子动能）。
- **远景四线（10）**：见上方「脚本 ↔ 路线图对应」表（`exp_scale_readout`、`exp_sublattice_valley_duality`、`exp_analogue_gravity` ×3、`exp_generation_3_probe`、`exp_S3_generation` ×4）。
- **族维度（13）**：`exp_quark_family_probe`、`exp_quark_family_structure`、`exp_quark_family_hypercharge`、`exp_fano_gut`、`exp_s_identification`、`exp_hypercharge_chirality_color`、`exp_chirality_origin`、`exp_arrow_direction` ×3、`exp_signature_to_gamma5`、`exp_anticommutation_kramers`、`exp_complete_su2`（见上方表）。
- **手征规范深挖（6）**：`exp_chirality_selectivity`、`exp_chiral_gauge`、`exp_T_J`、`exp_pi_flux_chiral`、`exp_chiral_projection`、`exp_observation_chirality`（见上方表）。
- **上型不对称（9）**：`exp_three_precision`、`exp_s_on_color`、`exp_singlet_projection`、`exp_hypercharge_s_direction`、`exp_scale_inversion_singlet`、`exp_gap2_higgs`、`exp_gap2_yinyang`、`exp_gap2_trace`、`exp_gap2_orientation`（见上方表）。
- **f 来源 → 宇宙预言（12）**：`exp_f_moments_corrected`（矩修正）、`exp_cosmological_prediction`（ρ_Λ 结构）、`exp_gauge_coupling_rederive`（第一刀，作废）、`exp_gauge_coupling_spectral_flow`（F²=0）、`exp_beta_from_f`（β 放弃）、`exp_cosmological_hierarchy`（层级）、`exp_holographic_from_framework`（N~S^{1/4}）、`exp_rho_spectral_flow`（无谱流）、`exp_two_N_relation`（两个 N）、`exp_seesaw_2800`（seesaw）、`exp_one_gives_two`（1生2）、`exp_w_z`（w(z)）（见上方表）。
- **缺口系列（18）**：`exp_gap1_seesaw` + `exp_gap1_Ynu_derive` + `exp_gap1_Ynu_path3`（缺口 1 seesaw，Y_ν=1）、`exp_gap5_wz` ×3（缺口 5 w(z) 双重负结果）、`exp_gap6_pi_factor` + `exp_gap6_pi_v2`（缺口 6 π 因子面积单位约定）、`exp_gap7_two_N`（缺口 7 两个 N 精确关系）、`exp_gap8_badao`（缺口 8 八刀查证=巧合）、`exp_gap11_Ynu_dynamics`（缺口 11 1生2 形式化精确化）、`exp_gap15_observer_independence`（缺口 15 HS 正交 7 vs 独立本征值 3）、`exp_gap15_result_space`（缺口 15 结果空间 2³）、`exp_gap15_observer_state`（缺口 15 行为空间 2⁷，对易≠可分离）、`exp_gap15_bisection`（缺口 15 区分=二分=谱分解）、`exp_gap15_lambda_min`（缺口 15 λ_min=尺度破缺 vs 边缘间隔）、`exp_gap15_step_c1`（缺口 15 步长 c=1 = 区分二分 ±1 的单位，非无绝对尺度循环）、`exp_gap15_unified_convention`（缺口 15 三个选择点合并成一个小约定：一次区分=独立操作，同时给 N=128/c=1/λ_min）、`exp_gap11_N128_convention`（缺口 11 与 N=128 共享「区分可分离」小约定、但「区分→幂次」规律不同：2^k vs λ_min^{k/2}）、`exp_gap11_distinction_discretization`（缺口 11 区分=离散化三步链条：区分=离散化→尺度破缺→质量，②定义+③④⑤严格）（见上方表）。
- **质量谱缺口 3 + 边界验证（4）**：`exp_transpose_reflection`（结构预言：转置不投影）、`exp_first_second_generation`（缺口 3 29.2 探索）、`exp_crosscheck`（预印本 1.15/1.16 交叉核对）、`exp_verify_prediction`（结论边界验证，防过度声称）（见上方表）。
- **桥 C（2）**：`exp_bridgeC_Gz`（G(z) 跑动重新检查：符号反转但量级差 62 倍 + Λ 双重角色）、`exp_bridgeC_Lambda_dual`（Λ 双重角色：λ_c vs λ_min 出路不成立，真正出路需 Λ_G≠Λ_ρ 新结构）（见上方表）。
- **超导（11，范式反转：相互作用=关联）**：`exp_superconducting_tc_endogenous`（T_BKT=μ/32 只依赖相位刚度，不依赖 V_eff + 两个刚度统一）、`exp_superconducting_tc_mu_lambdac`（掺杂 μ↔观察者截断 λ_c 候选）、`exp_superconducting_tc_room_temp`（室温无上限，Λ≈1.65eV 材料工程目标）、`exp_superconducting_tc_derivation_symbolic`（J_s 推导符号验证 + μ² 坑）、`exp_superconducting_tc_stiffness_numeric`（J_s 数值验证 + 载流子密度，抓出因子错）、`exp_superconducting_dos_spectral_dim`（态密度从谱维数导出：d_s=2→ν(E)∝E→n∝μ²）、`exp_superconducting_s2_dirac_dos`（「秤」=S² Dirac）、`exp_superconducting_doping_finiteness`（掺杂挂哪个「有限性」量）、`exp_superconducting_doping_lambda_mod`（N↔λ_c 两面 = N↔λ_mod）、`exp_superconducting_four_faces`（四个面验证）、`exp_superconducting_dome`（穹顶/固定 Tc 矛盾）（见上方表）。
- **物质侧墙（16，物质=缺陷=拓扑 → 断裂→掺杂）**：`exp_topological_charge_discrete`（拓扑荷离散=数）、`exp_topological_charge_density`（拓扑荷密度连续）、`exp_modular_flow_metric`（模流→平）、`exp_vortex_long_range`（涡旋 ln r 长程）、`exp_lambda_c_curvature`（λ_c 鼓包→短程弯曲）、`exp_power_law_curvature`（尺度协变→长程标量弯曲）、`exp_scalar_vs_tensor`（标量 vs 张量）、`exp_q_position_dependent`（张量层照抄标量层）、`exp_qdeform_position_weyl`（q 位置依赖→Weyl≠0）、`exp_weyl_long_range`（Weyl 长程性 p≈2）、`exp_three_bridges`（三座桥 ν₂ 源）、`exp_attention_unified`（注意力统一 w(E)=ρ）、`exp_fracture_strength`（断裂强度 Tr(D⁴) 640→256）、`exp_fracture_to_matter`（断裂→物质三步）、`exp_coarse_grain_fracture`（二元→连续粗粒化）、`exp_final_wall`（最终墙：断裂 vs 掺杂跨维度）（见上方表）。
- **几何→物质桥（15，键序→T_μν→Einstein→曲率，六步闭环）**：`verify_hellmann_feynman`（键序=δE/δD，Hellmann-Feynman）、`verify_bond_order`（键序 rank-2，「标量→张量」假墙）、`derive_bond_Tmunu`（键序→T_μν）、`derive_Tmunu_noether`（T_μν Noether 严格推导 + 守恒律）、`derive_coarsegrain`（粗粒化 + 拓扑标度律 + 拓扑守恒）、`close_einstein`（标量 Einstein）、`close_tensor_einstein`（张量 Einstein 三分量）、`derive_nonlinear_einstein`（非线性 EH/Friedmann + 反向映射）、`derive_Tij`（T_ij 应力=动量流）、`verify_su2_k`（SU(2)_k Chebyshev 截断，量子化绕开分离墙）、`verify_weyl_Tmunu`（Weyl≠T_μν，几何≠物质）、`verify_quantum_metric`（量子度规 ∫g）、`verify_chern_tc`（陈数 vs 载流子密度）、`verify_large_C_fixed`（大陈数 ∫g∝C 线性）、`verify_kramers_robust`（Kramers 鲁棒是特定反对易类）（见上方表）。
- **尺度读出中间（4）**：`exp_f_observer`（f=E 谱形式）、`exp_lambda_min`（λ_min/λ_c 两面）、`exp_selfref_two_Z2`（含源 EH 分类）、`exp_N_lambdac`（N↔λ_c 两面）（见上方表）。
- **质量谱中间（14）**：`exp_mass_frequency`、`exp_mass_spectrum`、`exp_signature_rotation`、`exp_lambda_c_exponentiation`、`exp_three_Z2_fano`、`exp_mass_final`、`exp_third_Z2_independence`、`exp_third_Z2_strict`、`exp_mass_form`、`exp_mass_tunneling`、`exp_mass_D2_tunneling`、`exp_mass_discrete_jump`、`exp_mass_step_one`、`exp_mass_prediction`（见上方表）。
- **超导线 DIII 类（14，涌现 Kramers → DIII 类配对）**：`exp_kramers_pairing_class`、`exp_kramers_pairing_4x4`、`exp_kramers_commute_check`、`exp_kramers_bdg_survival`、`exp_kramers_majorana_count`、`exp_kramers_momentum_class`、`exp_diii_full_gap_scan`、`exp_diii_full_gap_construct`、`exp_diii_valley_triplet`、`exp_valley_triplet_construct`、`exp_diii_valley_triplet_pairing`、`exp_diii_dvector_final`、`exp_diii_dvector_gap`、`exp_diii_dvector_momentum`（见上方表）。
- **μ 墙破解（6，D-D 自反掺杂）**：`exp_doping_DD_selfadjoint`、`exp_doping_interface`、`exp_doping_calibration`、`exp_doping_calibration_exact`、`exp_entanglement_mu`、`exp_entanglement_mu_scan`（见上方表）。
- **强关联 + 排斥几何来源 + 对偶推 BKT（8）**：`exp_strong_correlation`、`exp_doping_self_energy`、`exp_bridge_fee`、`exp_pairing_locality`、`exp_vortex_repulsion`、`exp_centrifugal_repulsion`、`exp_phase_stiffness_vs_vortex`、`exp_bkt_duality_verify`（见上方表）。

## 编码（公开安全）

- **源码 `.py`**：无 BOM 的 UTF-8（Python 3 默认），中文注释/数学符号正常。
- **输出 `.json`**：UTF-8 + `ensure_ascii=False`（中文/数学符号可读，公开后 GitHub/编辑器正常显示）。
- **控制台输出**：`_common.report` 用 `ensure_ascii=True`（纯 ASCII `\uXXXX` 转义），避免 Windows GBK 控制台乱码。
- 早期 3 个脚本（`exp_step1/2/3`）绕过 `_common`，已统一为「控制台 ASCII + 文件 UTF-8」。

## 状态

- [x] 步骤 1–8 全部代码验证（数值 + 符号）
- [x] 定理 A–E 全部代码验证
- [x] 严格证明补全（rigorous 脚本：符号验证 + 引用标准定理，共 7 个）
- [x] 汇总更新 vault 路线图笔记
- [x] **远景线 2 尺度读出完整收口（2026-09-27）**：矩对应修正（宇宙学常数 = ∫f·u du）+ 规范场 F²=0（走内涨落）+ β 放弃 + ρ_Λ 结构预言 + 层级问题（两个 N + seesaw + 1生2）→ **中微子质量 40.7 meV（seesaw 1/2 bug 修正，$Y_\nu=1$）** + **面积律暗能量（$c=\sqrt{2/3}$，π 因子=面积单位约定）**。缺口 1/5/6 已推完（seesaw bug / w(z) 双重负结果 / c 精确值）。见 vault 笔记 [[尺度读出与宇宙学预言：f 来源完整推导]] §七~§九。
- [x] **缺口 2「上型不对称除以 3」收窄到命名约定（2026-09-27）**：五角度全试（含希格斯 H vs H̃，`exp_gap2_higgs`）定位到费米子侧；「负阴抱阳」直觉（`exp_gap2_yinyang`）坐实上型/下型=同一有向 J 两谱投影；补 §22.4 显式形式（`exp_gap2_orientation`）：区分↔I₃迹3、等同↔P_singlet迹1，正/反赋值是约定（同「左手=+i」）。见 vault 笔记 [[族维度：轻子λ_c机制推广到夸克（第一刀：颜色三=代三S₃两面）]] 第二十三~二十五刀。
- [x] **超导范式反转 + 物质侧墙（2026-09-29）**：超导接口坐实（$J_s/T_{BKT}/n$ 三步验证，抓出 3 处手推因子错）；「掺杂=观察者有限性」给固定 Tc（卡点，留活口）。物质侧墙推到底（物质=缺陷=拓扑、长程⟂弯曲两层破法、三座桥、注意力统一），最终墙 = 断裂（二元）→掺杂（连续）跨维度映射（开放，需新动力学）。见 vault 预印本 1.17 / 1.18。
- [x] **几何→物质桥完整闭环（2026-09-30）**：键序 $K_{ij}=\delta E/\delta D_{ij}=\rho_{ij}$（Hellmann-Feynman）→ 完整 $T_{\mu\nu}$（Noether 推导 + 守恒律）→ 粗粒化 → 角亏（几何）→ Einstein（标量 + 张量，六步闭环）。关键澄清：「标量→张量」是假墙（键序 rank-2 直接完整）、Weyl≠T_μν（几何≠物质）、桥=键序不是 Weyl、f(C)∝C² 假假设、自旋联络分离墙量子层消解（SU(2)_k）。见 vault 笔记 [[几何→物质桥完整推导：键序→T_μν→Einstein→曲率（六步闭环+程序验证）]]。
- [x] **纠错：共形曲率公式系数（2026-09-30）**：`exp_power_law_curvature.py` 的共形标量曲率公式 $R=-2(d-1)e^{-2\phi}[\nabla^2\phi+(d-2)|\nabla\phi|^2]$ 第二项 $|\nabla\phi|^2$ 系数错（多 2 倍），正确为 $(d-2)/2$（Wald 附录 D 标准共形变换公式）。独立 sympy 验证（直接算度规 $g=r^{2a}\delta$ 的 Ricci 标量，d=3）：真实值 $-2a(a+2)$ 与正确公式 $-(d-1)(d-2)a(a+2)$ 一致，与旧公式 $-2(d-1)(d-2)a(a+1)$ 不符。已同步修正预印本 1.18 §2.2/§9.4 + 本 README + 脚本。**定性结论（长程幂律 $r^{-2\alpha-2}$）不变，只前置系数错**。教训：符号验证只保证「笔记与代码自洽」，不保证「公式本身对」——必须独立从度规算 Ricci 标量这类「独立验证」才能抓出 self-consistent but wrong。
- [x] **质量谱审计 + N=128 有向区分推导链（2026-10-01）**：审计坐实「无自由参数推出 207」不成立（三个选择点 + N=2⁷ 群论计数错误）；八条负路径重推 N 全撞「7 是 3 个 qubit 状态数」；「有向区分」公设的连续面破局，给出 N=128 候选推导链（10 段全程序验证，无新公设）。见 vault [[N=128的来源：从有向区分到Chebyshev（候选推导链）]] + [[质量谱审计收口总结（三层状态+四个选择点+四条路）]]。诚实定位：候选推导链（每步数学验证），非严格证明。
- [x] **29.2 结构路线探底（2026-10-02）**：缺口 3「第一→第二代 29.2」先推结构后看数，四个候选全符号排除（27=3³ 无三分递归 / 32=2⁵ 混三分对象 / 转置投影维数比 {3/1,3/2,2/1} / 缺陷能级=3 代谱无 3 重）。29.2 结构路线原则上给不出，需动力学机制（Yukawa 跑动/RG），主线转 CKM/PMNS。5 脚本：`exp_gap3_29p2` / `exp_gap3_signature_rotation` / `exp_gap3_transpose_factor` / `exp_gap3_power_source` / `exp_gap3_s3_binary`（+ 复用 `exp_generation_3_probe`）。见 vault [[族维度：轻子λ_c机制推广到夸克（第一刀：颜色三=代三S₃两面）]] 第二十六刀。
- [x] **缺口 8 八刀查证 + 缺口 11 1生2 形式化（2026-10-02）**：缺口 8「$v\sim M_P/N_{\text{int}}^8$ 的 8」查证 = 巧合（事后对齐，$\log_{128}=7.92$ 非 8，三候选全排除，「群阶 8≠指数 8」对象错误）；缺口 11「1生2」从「有理由的猜测」精确化为「候选链」（【严格】能隙+seesaw 平方；【候选】区分次数→λ_min 幂次，非公理推导）。2 脚本：`exp_gap8_badao` / `exp_gap11_Ynu_dynamics`。
- [x] **超导 Tc 线 + 色禁闭线（2026-10-02）**：从「2.5 分数维」三锚点挖穿出发，推到超导 Tc 统一公式 + 色禁闭四层。**① 超导 Tc**：λ_mod 修正（Tc=Λ/64 偏大 3.3 倍 → λ_mod=5.32 偏 1.2 倍）+ KMS 条件严格化（温度 T=Λ/λ_mod，λ_mod=log ρ 谱最大特征值精确、差=0）+ 声子 ω_D=Λ/16π=381K + 用户洞察「对偶 1 分为 2」（区分可分离 = N=128 小约定 → 独立声子）→ **λ_BCS=2/π**（BKT 跳变常数 = BCS 耦合常数，结构来源 = 涡旋能量 πJ_s ln ↔ 涡旋熵 2 ln 对偶平衡，2/π = 维度/π）。统一公式 $T_c\approx54\,\Lambda(\text{eV})$ K，对标铜氧化物（强耦合 2-3 层）偏 0.81~0.97 倍，弱耦合（Nb，λ≠2/π）失效 60 倍。**② 色禁闭**：无外部观察者 → 无孤立夸克（物理直觉第一性）+ SU(3)_k 量子维度 $[3]_q=3-4\sin^2\frac{\pi}{k+3}$（k=2 给 φ）+ D-D 自反给有量纲（Λ_QCD = 闭合↔开放谱差）。**卡点**：Λ_QCD 绝对能标 = 色的 β 函数（跑动耦合 → 低能发散），框架 β 函数只做过引力 G 没做过色荷 g_color。见 vault [[超导Tc的温度来源：KMS条件与模流频率（从N=128到112K）]] + [[声子=缺陷网络的集体模：BCS的ω_D与普适Tc公式的缺口]] + [[D谱编码电子不编码原子核：超导与核质量的本体论边界]] + [[色禁闭=无外部观察者的推论：框架的独特角度]]。脚本 27 个在 `experiments/`（`exp_sctc_*` 15 个 + `exp_confinement_*` 7 个 + `exp_2p5_*` 5 个），见下方「超导 Tc 线 + 色禁闭线（27 脚本）」清单。
- [x] **π 磁通配对迁移（2026-10-02）**：原 `pi_flux_pairing/` 目录的 13 个脚本（`exp_pi_flux_*` 12 个 + `exp_bdg_pairing_parity` 1 个）迁入本库 `experiments/`，原目录删除。推「π 磁通 → 配对对称性」，结论「**接口非独有**」（超导是标准凝聚态，非独有预言，见 [[π磁通配对推导：谷奇配对与手征p+ip拓扑超导（接口非独有）]] + 预印本 1.17）。超导线的所有脚本（π 磁通配对 + 超导 Tc + 色禁闭 + 2.5 分数维 = 40 个）从此统一在一个库。
- [x] **质量谱动力学探底 + 口径方案 B + λ_min 收回 + 预印本 1.3 勘误（2026-10-03）**：探「质量谱缺的动力学」能否内生，完整推导见 vault [[四费米子相互作用：δD玻色场积掉与关联刚度软模（质量谱动力学探底）]]。净产出五条：① 口径定方案 B（模流 vs 有向区分 = 时间两个面：模流给时间维度、有向区分给号差方向，已改对齐页 #186 + 阴阳图景注记 + 本 README）；② λ_min 选择点①收回（`exp_lambda_min_precision.py`：λ_min=π²/N² 是 2−δ_N 领头阶，2−δ_N=2−2cos(π/(N+1))≈π²/(N+1)² 差 O(1/N³)，结构来源=三合一「质量=尺度破缺=2−δ_N」）；③ Yukawa 耦合内生（$S_F=\langle\psi|D|\psi\rangle\to S_{\text{int}}=\sum\delta D\,\psi^\dagger\psi$，=键序 Hellmann-Feynman）；④ 四费米子=积掉 δD（$S_{\text{eff}}=\rho K^{-1}\rho$，软模相位型=关联刚度=排斥吸引对偶统一，接超导 Tc 线；`exp_interaction_vertex.py` + `exp_interaction_vertex_true_min.py`）；⑤ 预印本 1.3 勘误（「度规有质量 ≈2e-2」撤回——D* 是鞍点 8 负本征值，+2e-2 是最低正本征值非度规质量；核心「短程接触引力」不受影响）。**诚实边界**：四费米子（费米子-费米子）≠ Yukawa（费米子-希格斯），没触及质量谱缺的 29.2（Yukawa 随代跑动，补十已判结构路线给不出）。3 脚本均自包含（内联原 gauge_emergence 的 `toroidal_D`/`basis_matrices`/`simple_hessian`）。
- [x] **质量谱动力学纲领闭环（2026-10-03 续）**：从「29.2 具体数字」偏回「质量谱动力学」纲领，撞出几乎闭环的链。① 29.2 四条结构/动力学路线全判死（`exp_gap3_generation_mapping` 2−δ_N 代分量 / `exp_gap3_color_triadic` 颜色三分 / `exp_gap3_vacuum_propagator` 背景传播子 G₀ 对角=0 + π-flux 零模=掺杂结构侧 / `exp_gap3_vacuum_correlation` + `exp_gap3_density_correlation` 真空关联 G₀~1/r^1.6、χ=-|G₀|²~1/r^3.2 排斥）；② 攻付费桥2 三路判负（`exp_bridge2_local_U` 缺陷局域 SU(2) δ函数式不重叠 / `exp_route_A_scale` / `exp_route_B_valley` / `exp_route_C_sw`）——「框架给非局域，给不了局域 U」= 付费桥2；③ 质量谱动力学地基（`exp_mass_principle_once`）：公设「一次」=有限性→泡利+截断；④ λ_mod 独立推导（`exp_mass_lambda_mod_structure`）：IR 主导（7.41）+UV 次领头（2.09）→λ_mod=5.32；⑤ 绕数=代=量子化整数（`exp_mass_winding_generation`）闭环：公设「一次」→泡利+截断→隧穿→λ_mod→质量指数 e^{λ·n}（n=绕数=代阶）。**✅ 最后一环「两个 Z₂ 链接数 = S₃ 阶 1,2,3」已坐实**（群论两个 Z₂→S₃→阶1,2,3 + 经典极限环数=n−阶+1 + Jones 量子最低 d 次幂=n−阶，`exp_mass_winding_verify` / `exp_mass_link_order` / `exp_mass_jones_order` / `exp_mass_jones_order_quantum`）。**✅ 公设→有限→泡利+截断 也坐实**（区分=二分 J²=−I→±i→2值→有限是数学，`exp_mass_once_axiom`；有限→泡利+截断是 2 值同构，`exp_mass_once_axiom2`）。**仍标本体论/类比**（本质无法程序化）：隧穿=有限性、2值为何是占据/尺度、排斥吸引对偶。见 vault [[质量谱：时间+观察者截断+号差旋转（精确化）]] §十三。

## 路1 本征值流 + 路2 本征态解耦（2026-10-04，3 脚本）

### 背景

质量指数 $m_n = e^{\lambda_{\text{mod}} n}$ 到轻子质量比 207/3477 的具体数值，此前审计判「三个选择点（λ_min、步长 c、N=128）无一从公设独立逼出」。路1 逐一精确化，结论修正为「**两个数学严格 + 一个本体论识别**」。

### 三个选择点的精确分级

| 选择点 | 精确状态 | 依据 |
| --- | --- | --- |
| λ_min = π²/N² | ✅ 严格 | = 尺度破缺 2−δ_N 的领头阶（2−δ_N = 2−2cos(π/(N+1)) ≈ π²/(N+1)²） |
| 步长 c = 1 | ✅ 条件严格 | 步长 = 阶差 = 1（S₃ 阶 {1,2,3} 连续整数，严格）；但「n = 阶」是识别（非严格） |
| N = 128 | ✅ 组合计数严格 + ⚠️ 识别 | 幂集 2⁷ = 128（7 个独立操作的组合计数，严格）；但「N = 组合数 128 而非基本数 7」是识别 |

### 关键发现 1：「可分离 = 无偏好」的桥不存在（但 N=128 不需要它）

N=128 = 2⁷ 曾被解读为「7 个独立区分」的结果，需「可分离性」（观察者可自由选择做哪些区分）。「可分离 = 无偏好」的桥 = 「无偏好的群在子集空间（幂集）上传递」。

程序坐实（`exp_route1_gl32_orbits.py`）：

- GL(3,2) ≅ PSL(2,7)（Fano 平面自同构群，阶 168）在 7 个元素上**传递**（1 个轨道）；
- 但在幂集（128 个子集）上**不传递**（**10 个轨道**：|S|=3 有 2 轨道「共线 vs 非共线」、|S|=4 有 2 轨道「含线 vs 不含线」）。

∴ 桥不存在——「无偏好（对称）」只保证**同结构**子集等价，不跨结构等价。

**但 N=128 不需要这座桥**：幂集 2⁷ = 128 是「7 个独立操作的做/不做组合数」（组合计数，严格），不依赖「无偏好等价」。7 个对合的独立性坐实（信息论）：「做 ΓK」给 1 bit（是否同号），「做 Γ 再做 K」给 2 bit（Γ 值 + K 值）——信息量不同，是不同操作；7 个对合两两不同 = 7 个独立测量操作。

### 关键发现 2：统一识别（公式取结构量）

剩余的两个识别共享一个模式：

- 「n = 阶」：质量指数的指数 n 取 S₃ 阶 {1,2,3}（结构量），而非元素数（基本量）；
- 「N = 组合数」：D 的维度 N 取幂集 2⁷=128（结构量），而非基本区分数 7（基本量）。

即「**公式里的整数取结构量（阶、组合数），而非基本量（元素数、基本区分数）**」。这是**本体论识别**（把物理量识别为结构量），非数学推导，攻不下（与「2 值为何是占据/尺度」同类本体论选择）。

### 路2 本征态解耦

三代质量矩阵 $M = \mathrm{diag}(e^{\lambda}, e^{2\lambda}, e^{3\lambda})$，对角 = 标量指数 $e^{\lambda n}$ 的**严格**推论（标量 → diag → 对角 → 解耦）。

解耦的物理机制 = **代守恒**：代 = S₃ 共轭类（阶 1,2,3），共轭类在群作用下不变（$g C g^{-1} = C$）⟹ 代是守恒量 ⟹ 代间无跃迁 ⟹ 解耦。但「代 = 共轭类」是识别（= 路1 统一识别），所以「代守恒」是**条件严格**。

耦合（非对角）= 味结构（CKM/PMNS 混合角）= **路3 缺口**——框架的代守恒天然给解耦，要混合角需**打破代守恒**。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_route1_gl32_orbits.py` | GL(3,2) 轨道（7 元素 1 轨道、幂集 10 轨道）+ 7 对合两两不同 + 做 ΓK≠做 Γ 再做 K | 符号+数值 |
| `exp_route1_c1_step.py` | c=1 步长 = 阶差 = 1（S₃ 阶 {1,2,3} 连续）+ 三问检验 | 符号（群论） |
| `exp_route2_decoupling.py` | M=diag、解耦 = 标量指数、代守恒机制 | 符号 |

### 状态

- [x] **路1 本征值流收口**：λ_min/c=1 严格（或条件严格），N=128 幂集严格 + 识别；桥不存在但不需要；最终 = 两个数学严格 + 一个本体论识别（公式取结构量）。审计「三个选择点无一独立逼出」部分修正（核心质疑 N=128 事后对齐仍成立）。
- [x] **路2 本征态解耦**：M=diag（对角 = 标量指数），代守恒机制（条件严格）；耦合 = 味结构 = 路3 缺口。

## 路3 味结构（2026-10-04，7 脚本）

### 背景

路2 埋的伏笔 =「代守恒禁止跃迁、味混合需要跃迁」。路3 探索味混合（CKM/PMNS 混合角）的框架来源，四方向收敛。

### 五方向收敛

| 方向 | 结果 |
| --- | --- |
| A（打破代守恒） | ❌ 伪对立（守恒 vs 打破是旧范式） |
| B（换基） | ✅ 方向对，卡「味基」的 3 维对象（手征 Γ 2 维 ≠ 味 3 维） |
| D1（3-循环基↔转置基） | ❌ 给傅里叶变换（固定矩阵，非 CKM 的自由参数） |
| 阶差指数 | ✅ **定性命中**（层级 + 号差≫旋转），❌ 定量盯数（λ_mix 无来源） |
| 对偶（λ_mod×λ_mix=8） | ❌ 巧合（偏离 0.2%，双重候选，无对偶数学） |

### 关键结论

1. **代守恒 = S₃ 共轭类守恒**：共轭作用 g p g⁻¹ 保持循环类型（0 次改变），且 Aut(S₃)=Inn(S₃)（无非平凡外自同构）——代守恒在 S₃ 内严格。
2. **「混合角 = 阶差的指数」定性对**：$\theta_{ij} \sim e^{-\lambda_{\text{mix}}\cdot|\Delta n|}$，层级 θ₁₂>θ₂₃>θ₁₃ 自然出来（θ₁₃ 阶差 2 最小），且转置（号差）≫ 3-循环（旋转），接框架已有结构（号差 vs 旋转）。
3. **定量卡**：λ_mix ≈ 1.5 无干净框架来源（θ₁₂=e^{-1.5}≈0.22 是「先有 0.22 反推 1.5」的盯数，非框架算出）——与审计「动力学机制缺口」（缺口 3 29.2、缺口 14 PMNS）一致。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_route3_generation_conservation.py` | 代守恒 = S₃ 共轭类守恒（Aut(S₃)=Inn(S₃)，S₃ 内严格） | 符号（群论） |
| `exp_route3_basis_change.py` | 代基 3 维 vs 手征 Γ 2 维（维度检查）+ 置换表示 χ_perm=χ₁+χ_V | 符号 |
| `exp_route3_D1.py` | V = 3-循环基↔转置基 = 傅里叶变换（高度对称，非 CKM） | 数值 |
| `exp_route3_exponential.py` | 阶差指数基础版本 θ=e^{-λ\|Δn\|}：层级命中 + θ₁₂ 命中（含 λ 取值对比） | 数值 |
| `exp_route3_mix_lambda.py` | λ_mix=1.5 的框架来源检查（盯数，无干净来源） | 数值 |
| `exp_route3_duality.py` | λ_mod×λ_mix=8 对偶检查（λ_mod 精确值 + 对偶判据） | 数值 |
| `exp_route3_duality_v2.py` | λ_mod 校正（π²/N² vs 2−δ_N）+ 对偶「乘积=8」偏离 + Poisson 检查 | 数值 |

### 状态

- [x] **路3 味结构探索（2026-10-04）**：五方向收敛到「混合角 = 阶差的指数」**定性命中**（层级 + 号差≫旋转）、**定量卡**（λ_mix 无来源，对偶「乘积=8」是巧合）。与审计动力学缺口一致（29.2/强关联/色禁闭同根子）。见 vault [[路3：味结构（代守恒vs味混合，A一轮侦察）]]。

## 攻动力学缺口：动量空间→实空间（2026-10-04，5 脚本）

### 背景

框架的动力学缺口（圈图/β函数）收敛到一个总根子：**动量空间 → 实空间局域**（付费桥2 的 Wannier 局域化），同时卡着 29.2、强关联、色禁闭、混合角定量、局部 U。

### 方式1（傅里叶变换，翻转：动量↔实空间是视角）

算 π 磁通 SU(2) 生成元 $J_i(k)$ 的傅里叶变换 $J_i(x) = \sum_k e^{ikx} J_i(k)$，看实空间局域性。

**结果**：磁平移 $T_x T_y = -T_y T_x$（反对易），$J_z(k) = -e^{i(k_x+k_y)}\sigma_y$（符号验证），傅里叶变换 $J_z(x) = -\sigma_y \delta_{x,-(1,1)}$——**δ 函数（局域在次近邻），site 对角 $J_z(0)=0$（link 算子）**。

**精确化**：付费桥2 的障碍不是「$J_i$ 离域」，是「$J_i$ 是次近邻 link（site 对角 = 0）」——「局域性」在 link 层存在，「site 局域」不存在。

### 方式1.5（模流翻转：link→site = 时间演化）

模流 $\sigma_t(J) = \rho^{it}J\rho^{-it}$ 是**退相干型演化**（对角元不变、非对角元振荡平均掉）。但「退相干」只保留已有对角元、不产生新对角元，而 link 的对角元 = 0——所以模流把 link 变成 **0**，不是 site。

### 方向3（link 语言重写 site-U）

纯态因子化 $\rho_{ij}\rho_{jk} = n_j \rho_{ik}$——**site 密度 $n_j$ 从 link-link 乘积涌现**（「关系先于实体」的代数落地）。但 link-link 给「$n_j \rho_{ik}$」（site×link），不是「$n_j^2$」（site-U）——**对角元不能从非对角 link 构造**。

### 三方向收敛

框架给「link / 动量空间 / 非对角」，不给「site / 实空间 / 对角」，而「对角」是 site-U / 圈图 / Yukawa 的必备结构。**动力学缺口 = 「对角（site）不能从非对角（link）构造」**。

### 后续推进（2026-10-04）

- **无绝对尺度 ⟹ 无跑动**（`exp_bridge2_no_running.py`）：$\rho = C/\lambda$ 尺度不变 ⟹ 无绝对尺度 ⟹ 无跑动（G 常数 = 结构预言，与 LLR 一致）。但只对「引力 G」（谱系数类）成立，不对「色荷」（规范场内涨落类）成立。
- **纠正 F²=0 误解**（`exp_bridge2_gauge_dynamics.py`）：规范场 F² 项走「内涨落 $D\to D+A$」路（B2 已验证 $a_4\supset-(1/24\pi^2)\int\mathrm{tr}(F^2)$），不是 0。F²=0 是「谱系数 $f_4$ 路」（硬截断）的结论，是「谱作用量统一一切」窄声称的失败。
- **推进方向**：规范场跑动（渐近自由）= 内涨落圈图 = 规范场 β 函数，可算（格点一圈 β）。

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_bridge2_fourier.py` | π 磁通磁平移反对易 + $J_z(k)$ 符号验证 + 傅里叶变换 δ 函数（次近邻）+ site 对角 = 0 | 数值+符号 |
| `exp_bridge2_modular_flow.py` | 模流退相干型演化 + 长时间平均 → 0（link 对角 = 0） | 数值 |
| `exp_bridge2_link_site.py` | 纯态因子化 ρ_ij ρ_jk = n_j ρ_ik（site 从 link 涌现）+ link-link ≠ site-U | 数值 |
| `exp_bridge2_no_running.py` | 尺度不变 ⟹ 无绝对尺度 ⟹ 无跑动（G 常数结构预言） | 符号 |
| `exp_bridge2_gauge_dynamics.py` | 规范场走内涨落（F² 项 B2 已有）+ 推进方向（内涨落圈图 = 渐近自由） | 分析 |

### 状态

- [x] **攻动力学缺口三方向 + 后续推进（2026-10-04）**：方式1（傅里叶）精确化「link vs site」、方式1.5（模流）退相干到 0、方向3（link 语言）site 从 link 涌现但 ≠ site-U。**后续推进**：无绝对尺度 ⟹ 无跑动（G 常数，只对引力 G 成立）+ 纠正 F²=0 误解（规范场走内涨落，F² 项 B2 已有）。**推进方向 = 规范场跑动（渐近自由）= 内涨落圈图**，可算格点一圈 β。见 vault [[攻动力学缺口：动量空间→实空间（方式1傅里叶变换）]]。

## D-D 自反：多体入口（2026-10-04，8 脚本）

### 背景

D-D 自反 = 多体入口。单体（D 自指）→ 多体（自指网络），总观察者态 $\rho_{\text{total}} = \rho_1 \otimes \rho_2 \cdot e^{-t_p V}$，相互作用 = 耦合算子 $V$ 的时间演化 $e^{-it t_p V}(\cdot)e^{it t_p V}$。

### 任务1（反着想）：V 唯一（粒子转移一阶）

- 初始（`exp_bridge2_V_form.py`）：三个 V 候选（粒子转移/密度-密度/自旋-自旋）都厄米，自反性不能唯一推出 V。
- 反着想（`exp_bridge2_V2_expansion.py`）：三个候选是「一阶 + 二阶」——$V = c_1^\dagger c_2 + h.c.$（一阶粒子转移），$V^2 = n_1+n_2-2n_1n_2$（含密度-密度）+ 带自旋超交换 $S_1\cdot S_2$（$J=4t^2/U$，二阶导出）。**V 唯一（粒子转移），密度/自旋是二阶导出**。

### 任务2：耦合频率 $t_p$ 涌现

$V$ 本征值 $\{0,0,\pm1\}$，$e^{-t_p V}$ 本征值 $e^{\mp t_p}$，**耦合频率 $\omega_{\text{coupling}} = t_p$**——多体结构打开（两体新频率，对比单体只有 $\lambda_{\text{mod}}$）。

### 后续收敛（U 来源 → 走 B → 跑动）

- **U 来源**（`exp_bridge2_U_source.py`）：$V^2$ 的 $n_1n_2$ 是「相邻格点」密度（extended V），不是「同格点 Hubbard U」（自旋 ↑↓）——自旋-自旋依赖额外 U。
- **U = V(d→0) 翻转**（`exp_bridge2_U_limit.py`）：带自旋时 $V(0)^2$ 含双占据 $2n_{i\uparrow}n_{i\downarrow}$（Hubbard U 形式），部分成立，但需「自旋对角」+「d→0 连续化」。
- **自指基**（`exp_bridge2_selfref_basis.py`）：link 乘积 $S$ 在自指基（能带基）下是 $\sigma_y$（自旋非对角），site 对角 = 0 不随换基变——site 自旋仍不存在。
- **走 B**（`exp_bridge2_link_B.py`）：link 是「相位型」（超导），site 是「幅度型」（Mott）——各自的自然语言（不是「谁给不出谁」）。
- **振动谱 vs 跑动**（`exp_bridge2_spectrum_run.py`）：振动谱（能带）= 单粒子，跑动（β函数）= 多体，「振动谱 = 跑动」不直接成立。

**最终收敛**：框架自然语言是「link/相位/关系」，相互作用形式（相位型）有了，但「跑动」（β函数/圈图）是**结构边界**（框架推「几何+联络+对称+相互作用形式」，推不出「圈图」= 离散→连续 + 对角从非对角两个边界在动力学的投影）。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_bridge2_V_form.py` | 三个 V 候选都厄米（自反性不唯一推出 V） | 数值 |
| `exp_bridge2_V2_expansion.py` | $V^2 = n_1+n_2-2n_1n_2$（含密度-密度）+ 超交换（V 唯一） | 数值+符号 |
| `exp_bridge2_task2_spectrum.py` | V 本征值 + $e^{-t_p V}$ 本征值 + 耦合频率 $t_p$ | 数值 |
| `exp_bridge2_U_source.py` | $V^2$ 的 $n_1n_2$（相邻）≠ Hubbard U（同格点） | 数值 |
| `exp_bridge2_U_limit.py` | U = V(d→0) 翻转（带自旋部分成立） | 数值 |
| `exp_bridge2_selfref_basis.py` | S 在自指基下 = σ_y（非对角），site 对角 = 0 不随换基变 | 数值 |
| `exp_bridge2_link_B.py` | link 相位型 vs site 幅度型（真定位） | 数值 |
| `exp_bridge2_spectrum_run.py` | 振动谱（能带）vs 跑动（β函数） | 数值 |

### 状态

- [x] **D-D 自反多体入口 + 后续收敛（2026-10-04）**：V 唯一（粒子转移）+ 耦合频率 $t_p$ 涌现 + U 来源（相邻 vs 同格点）+ 自指基（site 对角=0 不随换基）+ 走 B（link 相位型）+ 振动谱 vs 跑动。**最终收敛：框架自然语言是 link/相位/关系，相互作用形式（相位型）有了，但「跑动」（β函数/圈图）是结构边界**。见 vault [[D-D自反：多体入口（V唯一+耦合频率）]]。

## 跑动与尺度读出收口（2026-10-04，16 脚本）

> 承接攻动力学缺口 + D-D 自反的「跑动 = 动力学缺口」问题，正面调查「框架『无绝对尺度』如何重现实验跑动（α、α_s、sin²θ_W）」，十几轮纠错后收口。完整推导见 vault [[跑动与尺度读出：β函数、μ的来源与无绝对尺度（完整推导）]]。核心结论：①「无绝对尺度 ⟹ 无跑动」是错的（只禁止绝对跑动 g(μ)、允许相对跑动 g(N)）；② 耦合有定义（内涨落路 a₄ ⊃ −(1/24π²)∫tr(F²) ⟹ 裸 g²=6π²）；③ 单粒子 D 无跑动（自由理论不动点 v_F→2、局域通量响应 N⁰）；④ 跑动 = 标准 QED β 函数 β(e)=e³/(12π²)ΣQ_f²=2e³/(3π²)（ΣQ_f²=8，3 代）；⑤ 框架不给 β 修正（4D，Chern-Simons 是 2+1D 拓扑项）；⑥ μ 是比值 ln(μ/μ₀)，N↔μ 映射是【开放问题】。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_scale_running.py` | 内生尺度谱 λ_min/λ_c/λ_mod 的 N 导数 + 对数斜率 + 映射耦合（第一轮，结论过快） | 符号+数值 |
| `exp_scale_running_ratio.py` | 纠正「无绝对尺度 ⟹ 无跑动」（绝对 vs 比值，量子化打破尺度不变） | 符号+数值 |
| `exp_coupling_N_dependence.py` | 三个耦合定义盘点（⚠️ 用错谱系数路，被后续纠正） | 符号 |
| `exp_coupling_inner_fluctuation.py` | 纠正：内涨落路裸耦合 g²=6π²（匹配 1/(4g²)=1/(24π²)） | 符号 |
| `exp_coupling_scale_identity.py` | 检查 g²=6π² 是哪个标度（无标度纯数，不含 Λ） | 符号 |
| `exp_discrete_inner_fluctuation.py` | 离散内涨落有干净定义（有限矩阵 A=规范场=link 相位） | 数值 |
| `exp_spectral_sum_N.py` | 谱和 S(N)=Tr e^{-D²/Λ²} 的 N 依赖（S∝L² 广延） | 数值 |
| `exp_local_flux_response.py` | 局域通量响应 ∂²S/∂(δφ)²=−0.2652（N⁰ 裸耦合，无 log N） | 数值 |
| `exp_discrete_loop.py` | 硬截断谱投影（噪声，本征值跨过尖峰——技术问题） | 数值 |
| `exp_DD_selfref_second_order.py` | D-D 自反 t_p² 项 = 固定密度-密度耦合 (t_p²/2)(n₁+n₂−2n₁n₂) | 符号+数值 |
| `exp_wilson_coarsegrain.py` | Wilson 粗粒化：v_F=E_min·L/(2π)→2（尺度不变不动点） | 数值 |
| `exp_wilson_decimation.py` | decimation 失败（Dee=0 奇异——自由理论信号） | 数值 |
| `exp_DD_running.py` | 二带 H=[[D,t_p I],[t_p I,D]]，t_p 恒定无跑动（动量无关耦合） | 数值 |
| `exp_U1_beta.py` | 一圈 QED β 函数 β(e)=2e³/(3π²)，非零 ⟹ 跑动（微扰论，不用全空间对角化） | 符号+数值 |
| `exp_beta_correction_mu.py` | 问题①（无 β 修正）+ 问题②（μ 是比值 ln(μ/μ₀)） | 符号+数值 |
| `exp_mu_structure_equation.py` | 四条路径 μ 映射（μ~λ_mod/1/λ_min/N/T），无一条推导 ⟹ 开放问题 | 数值 |

### 状态

- [x] **跑动与尺度读出收口（2026-10-04）**：十几轮纠错后收口——「无绝对尺度」不禁止跑动（只禁止绝对跑动 g(μ)）；单粒子 D 是自由理论不动点（无跑动）；跑动 = 标准 QED β 函数 β(e)=e³/(12π²)ΣQ_f²（框架贡献 ΣQ_f²=8）；μ 是比值，N↔μ 映射是【未解决的结构问题（开放问题）】。见 vault [[跑动与尺度读出：β函数、μ的来源与无绝对尺度（完整推导）]]。

## 质量谱收口：三个严格 + 两个边界（2026-10-04，7 脚本）

> 承接质量谱「三个选择点」审计（补七/补二十），经一轮「一元论翻转」（从观测质量比反解 N）收口为「三个严格 + 两个边界」。完整推导见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]]。

### 结论

**三个严格（程序坐实）**：λ_min=2−δ_N（尺度破缺）、步长 c=1=阶差（S₃ 阶 {1,2,3} 连续）、2π factor=绕数×2π（3-循环=旋转一圈）。

**两个边界（程序坐实是「结构映射缺失」）**：识别①「零点数=幂集」（Chebyshev 多项式阶 vs 幂集子集数，两个不同对象撞 128）；识别②「(2π−1)」（绕数拓扑量 vs 阶差群阶差，跨界相减 + 先数后结构）。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_monism_flip.py` | 一元论翻转：近似 λ_min=π²/N² 反解 N=128.72 | 数值 |
| `exp_monism_flip_exact.py` | 精确 λ_min=2−δ_N 反解 N=127.72 | 数值 |
| `exp_N_continuous_discrete.py` | N 本质是离散（整数：Chebyshev 零点数 / 幂集） | 符号+数值 |
| `exp_verify_group_claims.py` | S₃ 阶 {1,2,3}、两个 Z₂→S₃、7=2³−1、幂集 2^7 | sympy 群论 |
| `exp_verify_derivation.py` | 二分=二阶、截断 Δ_N=0、绕数=1、2π=绕数×2π、零点数≠幂集 | sympy+算术 |
| `exp_final_identification2.py` | (2π−1) 是盯数（AGENTS 三问①③不过） | 分析 |
| `exp_attack_two_identifications.py` | 两个识别的初步定位（0.22% 来源、7 vs 128） | 符号+数值 |

### 状态

- [x] **质量谱收口（2026-10-04）**：三个严格（λ_min、c=1、2π factor）+ 两个边界（识别① 零点数=幂集 撞数、识别② (2π−1) 盯数）。见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]]。

## 混合角方向探底（2026-10-04，11 脚本）

> 承接质量谱收口之后，探「混合角（层 3）连续参数来源」，多轮收敛到「来源/层级结构清楚、数值依赖 L↔N 映射 = 主墙」。完整推导见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §八。

### 结论

**结构清楚**：① 混合角来源 = 代间耦合 V（δM = t_p ≠ 0，非循环）；② 混合角层级 θ ~ t_p/Δm ~ e^{−λ}（质量层级倒数，差 38 倍，不依赖标定）。

**数值未解决**：③ 混合角数值依赖「L ↔ N 映射」（空间涌现 L² vs 量子化 N=128）= 主墙投影；**两套 N = 数学 2cos 巧合（1D 链谱 = Chebyshev 零点，1e-15）+ 物理 L≠N 未定义（L 空间尺寸 vs N 观察者层级）**。

**撤回三个方向判定**：「两套 N 独立」（判据不足）/「统一在 D」（形式一致≠物理统一）/「层次不对称」（λ_c 循环）。两次纠错教训：过度否证（用循环 λ_c 判独立）+ 过度肯定（2cos 巧合当统一）。

### 关键公式推导（数学实质）

1. **混合角层级 = e^{−λ}**（一级微扰）：$\theta_{ij} = t_p/(m_i-m_j)$，$m_n=e^{\lambda n}$ ⟹ $\theta_{23}/\theta_{12} = (m_2-m_1)/(m_3-m_2) = (e^{\lambda}-1)/(e^{2\lambda}-e^{\lambda}) = e^{-\lambda} = 0.0049$（观测 0.185，差 38 倍，不依赖标定）。
2. **π 磁通谱 + Emax=2√2**：$E(k) = \pm 2\sqrt{\cos^2 k_x+\cos^2 k_y}$，$E_{\max}=2\sqrt2$（≠ Chebyshev 上界 δ_N→2）。
3. **1D 链谱 = Chebyshev 零点**：$H=-t\sum(c_i^\dagger c_{i+1}+h.c.)$ 开边界 ⟹ $E_n=-2t\cos\frac{n\pi}{L+1}$（= 2cos 巧合的数学基础，1e-15）。
4. **二维 Dirac 重叠**：$\psi_m(k)=\frac1{\sqrt{2E(E+m)}}\binom{k_-}{E+m}$，$\langle\psi_{m_1}|\psi_{m_2}\rangle\xrightarrow[k\to\infty]{}\frac12,\ \xrightarrow[k\to0]{}1$，$t_p=\int_0^\Lambda 2\pi k\,dk\langle\psi_{m_1}|\psi_{m_2}\rangle\sim\pi\Lambda^2$（UV 发散）。
5. **t_p ~ √N_grid**：$t_p/\sqrt{N_{\text{grid}}}\approx1.0\text{–}1.25$（线性尺寸标度，非体积 L²、非 N=128）。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_mixing_continuous_source.py` | 连续本体方向 θ=f(λ_mod,Δn) 无干净命中（θ_12=λ_min^{1/5} 盯数） | 数值 |
| `exp_generation_coupling.py` | 代间耦合 δM=t_p≠0 + θ~e^{−λ}（层级差 38 倍） | 数值 |
| `exp_tp_source.py` | t_p 连续动量空间重叠 = Λ² UV 发散（非 λ_min^α） | 数值 |
| `exp_generation_D.py` | 代=D + 离散谱重叠 t_p~L=√N_grid（线性尺寸标度） | 数值 |
| `exp_lambda_min_bound.py` | λ_min ≠ 格点谱下界（格点无隙=0 vs λ_min 非零） | 数值 |
| `exp_conformal_bridge.py` | 无共形桥（E_min=0 反例；e1=4√λ_min 循环+渐近） | 数值 |
| `exp_same_R_projections.py` | Emax=2√2 ≠ 量子维度 δ_N（带宽 vs trace 对象跨界） | 数值 |
| `exp_yinyang_unity.py` | 阴阳三检查（对立✅统一🟡弱互根✅） | 数值 |
| `exp_spectrum_rho_vs_D.py` | Chebyshev 上界=λ_c=2（ρ）≠ Emax=2√2（D） | 数值 |
| `exp_chebyshev_1D_projection.py` | 1D 链谱 = Chebyshev 零点（1e-15 精确） | 数值 |
| `exp_L_vs_N.py` | L（空间尺寸）≠ N（观察者层级）——2cos 巧合非物理统一 | 数值 |

### 状态

- [x] **混合角方向探底（2026-10-04）**：来源/层级结构清楚，数值依赖 L↔N 映射 = 主墙投影。两套 N = 数学 2cos 巧合 + 物理 L≠N 未定义。撤回三个方向判定。见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §八。

## 付费桥 2 探索（2026-10-04，6 脚本 + 1 概念分析）

> 承接混合角方向，探「付费桥 2 = 动量 SU(2) → 实空间 S² 场」的精确形态。完整推导见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §九。

### 结论

**关键纠正**：「π 磁通缺 Pauli」是**数错**——π 磁通带完整 SU(2)（T_x=σ_x, T_y=σ_z, σ_y=iT_xT_y，3 个 Pauli）。

**排除五条假路**：弦网凝聚（体=拓扑序、缺陷=任意子≠Hopfion，根子=闭弦 vs 开弦，概念分析无脚本）/ 6-vertex 箭头（2D z-x 平面缺 y）/ 缠绕针（J_i^z=±i 是 Z_2）/ 空间+时间（J=iσ_y 同一对象）/ 同时对角化（反对易，任意 U 都不行）。

**最终定位**：付费桥 2 = 「link → site 反对易保持」= ω_μ 分离 = **分离不可分（六节）**，唯一出路 = 七节量子化绕开（SU(2)_k 独立于磁通），「弦↔格点对应」（八节层 3）悬而未决。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_6vertex_S2.py` | 6-vertex 6 配置 → 4 方向（z-x 平面，缺 y 轴）——2D 箭头 ≠ 3D S² | 数值 |
| `exp_needle_S2.py` | 缠绕针 J_i^z = i·D·D·D = ±i（Z_2，缺 y）——Z_2 针 ≠ S² | 数值 |
| `exp_spacetime_SU2.py` | 空间+时间：J = i·σ_y（同一对象）——不给新 Pauli | 数值 |
| `exp_pi_flux_SU2.py` | 大胆纠正：T_x=σ_x, T_y=σ_z, σ_y=iT_xT_y——π 磁通带完整 SU(2)（3 Pauli） | 数值 |
| `exp_link_site_spin.py` | T_y=σ_z 对角、T_x=σ_x 非对角——site 自旋缺对角的 σ_x,σ_y，需 ω_μ | 数值 |
| `exp_position_spin_diagonalize.py` | 同时对角化不可能（反对易，任意 U 都不行）——但这是「错误的问题」 | 数值 |

### 状态

- [x] **付费桥 2 探索（2026-10-04）**：排除五条假路（弦网凝聚/6-vertex/缠绕针/空间+时间/同时对角化），把付费桥 2 精确回「分离不可分（六节）→ 量子化绕开（七节）」。见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §九。

## 付费桥 2 后续：屏蔽 / β 修正 / link 语言 S²（2026-10-04，6 脚本）

> 承接付费桥 2 探索，探「屏蔽」「β 修正」「link 语言的 S² 场」。完整推导见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §十。

### 结论

- **屏蔽**：截断≠屏蔽，屏蔽=质量，框架无独有屏蔽机制（屏蔽=跑动=动力学缺口，费米子圈同根）。
- **β 修正**：DIII 类不改变 β 系数，有限 N 给 O(λ_min)=O(6×10⁻⁴) 次领头阶，λ_min=跑动种子（框架独有）。
- **link 语言 S²**：判据修正 site→link 对（点不存在），但 link 方向=S¹（1 维）非 S²（2 维）——统一根子=「S¹→S² 升维」。
- **正结果→降级**：三条 link 相位 → S² 表面正结果，但用「连续 θ」=人为构造，π 磁通 D 相位是 Z_2，自然给「8 顶点」（离散 Z_2³），可能=S²_q（未验证）。

**下一步**：验证「8 顶点 = S²_q 的离散形式」。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_screening.py` | 截断≠屏蔽，屏蔽=质量（m=1 时 G/G0=1.44e-4），框架无独有屏蔽机制 | 数值 |
| `exp_beta_correction.py` | DIII 类不改变 β，有限 N 给 O(λ_min) 次领头阶，λ_min=跑动种子 | 数值 |
| `exp_DD_bidirectional.py` | 双向 V（厄米 V_ij=V_ji）给双向 link（link 层），非 site 局域 | 数值 |
| `exp_link_localization.py` | 判据修正 site→link 对，但 link 方向=U(1)=S¹ 非 S² | 数值 |
| `exp_link_S2.py` | 三条 link 相位 → S² 方向（正结果，后被降级） | 数值 |
| `exp_D_natural_S2.py` | π 磁通 D 相位=Z_2，自然给「8 顶点」（离散），非连续 S²（降级） | 数值 |

### 状态

- [x] **付费桥 2 后续（2026-10-04）**：屏蔽=动力学缺口，β 修正=O(λ_min) 次领头阶，link 语言 S² 降级为「8 顶点」（离散 Z_2³，可能=S²_q）。见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §十。

## 付费桥 2 后续探索（§十·八~§十·二十三，2026-10-04，16 脚本）

> 承接 §十·七「8 顶点可能=S²_q」，一路探到「内部 Hopf 白送 + E×SU2 拼装 + 唯一性核查 + 机制回顾」，付费桥 2 线完整收口。完整推导见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §十·八~§十·二十三。**核心结论链**：① 8 顶点 ≠ S²_q（对象错误：交换 vs 非交换）；② 外向 V 是自由输入（格点离散）/ 原则 V=0 / R 只约束自变量；③ Green 函数给「平滑」（长程 d^{-0.46}）但方向 Z₂→S¹→S²（动量空间）；④ 动量/实空间 Hopfion 不等价（能量耦合不同）；⑤ **内部 Hopf 白送**（断裂→二元→SU(2)≅S³→S²，Q=1，公设推论）；⑥ E×SU2=S² 场（位置从 E 绕过实空间局域墙）；⑦ 唯一性核查不成立（位置依赖需自旋联络=规范自由度）+ 机制回顾（S²=关系涌现，空间是涌现非前提）。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_8vertex_S2q.py` | §十·八 8 顶点=Z_2³ 轨道=立方体顶点；C(Z_2³)≅ℂ⁸ 交换 vs S²_q 非交换（q≠1 时 [A,B]=(q²−1)BA≠0）→ 8 顶点 ≠ S²_q；模糊球面维数 (2j+1)²≠8 | 符号+数值 |
| `exp_outward_locality.py` | §十·九 ⚠️ 外向交互转移核 K=U_AU_B†（谱基交错矩阵，结论已作废：K 酉≠非局域，换基表象非物理耦合） | 数值 |
| `exp_V_position_basis.py` | §十·十 位置基 V_ij 四种候选分类（δ/最近邻/平滑/均匀）：V_ij 位置依赖是自由输入，自然选择给格点离散 | 数值 |
| `exp_V_from_principle.py` | §十·十一 ⚠️ 原则 A（Tr(D_comb⁴) 最小→V=0）在 D 层面，层面混淆已纠正（V 是 ρ 层面对象） | 数值 |
| `exp_V_rho_level.py` | §十·十二 ρ 层面原则：相对熵最小 S(ρ_comb‖ρ_A⊗ρ_B)→t_p=0；模流自洽→t_p=0；观察切割 E 未建立 | 数值 |
| `exp_V_nonminimal.py` | §十·十三 非最小原则六候选（对称性/拓扑/守恒律/缺陷/固定范数/非平衡）无一迫使 V≠0 | 数值 |
| `exp_V_from_R.py` | §十·十四 R 结构只约束自变量 d_C（Connes=图距离）不约束函数 f；一元论唯一约束=site 身份（on-site 自然非强制） | 符号+数值 |
| `exp_defect_correlation.py` | §十·十五 缺陷-缺陷相互作用：Green 函数长程（无隙）vs 短程（有隙）+ V_eff≈cos(πd)d^{-0.46}（Friedel 振荡） | 数值 |
| `exp_spinor_green.py` | §十·十六 旋量 Green 2D：D(k)=2cos kx σ_x+2cos ky σ_z（2 Pauli）→ G 的 g_y=0（符号精确）→ 方向 S¹ 非 S²（第三 Pauli σ_y 不在 D 里） | 符号 |
| `exp_spinor_green_3d.py` | §十·十七 3D 旋量 Green：D(k)=2cos kx σ_x+2cos ky σ_y+2cos kz σ_z（3 Pauli）→ S² 方向，但 k 依赖=动量空间 | 符号+数值 |
| `exp_momentum_real_equivalence.py` | §十·十八 动量/实空间 Hopfion 不等价：能量 E_x=∫\|∂_x n\|²=0.886 ≠ E_k=∫\|∂_k n\|²=5.16；耦合局域 vs 非局域卷积 | 数值 |
| `exp_hopf_wave_rotation.py` | §十·十九 ⚠️ 视野+回旋：D 相位 Z₂、3D Hopf 荷 0——数学对象选错（用 2 能带 Berry 联络=Chern），已由 exp_hopf_nail 纠正 | 数值 |
| `exp_hopf_check.py` | §十·十九 核查：N×N 环面是 2D（T²→Chern π₂ 非 Hopf π₃）；归一化 1/8π² 非 1/16π²；复相位=Hofstadter→陈能带 | 数值 |
| `exp_hopf_nail.py` | §十·二十 Hopf 荷用 Hopf 纤维化联络 α=(1/2)(dφ1−cosψ dφ2)→Q=−0.5≠0（非平凡，解析+数值双坐实） | 符号+数值 |
| `exp_hopf_from_D.py` | §十·二十一 内部 Hopf 白送：SU(2)≅S³（det=\|z1\|²+\|z2\|²=1）+ Hopf 映射 SU(2)→S²（Q=1），断裂→二元→SU(2) 的公设推论 | 符号 |
| `exp_E_times_SU2.py` | §十·二十二 E×SU2=S² 场：位置=E 离散单元（非预设实空间），n(i)∈S²（\|n\|=1）位置依赖，绕过 Wannier 局域化墙 | 数值 |

### 状态

- [x] **付费桥 2 后续探索（§十·八~§十·二十三，2026-10-04）**：付费桥 2 线完整收口。**核心机制结论**（剥数学外壳）：S² 方向（Hopf 荷）是「观察 = 有向区分」的**直接涌现**（断裂→二元→SU(2)≅S³→S²，Hopf 白送，Q=1），不依赖任何特定空间（动量/实空间都是后续涌现，不是前提）。两个工具遮蔽：「分离不可分」把涌现机制框成墙（其实「相位→方向」涌现就是 Hopf 纤维化）；「实空间局域」假定预先存在的空间（其实「点不存在」「位置来自观察」）。**唯一性核查**：从 D 结构「唯一」推出 n(i) 不成立（位置依赖需自旋联络=规范自由度）。见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §十·八~§十·二十三 + [[00_对齐页_新会话先读]] 补三十一~四十六。

## 路径 3：模流结构性旋转方向（2026-10-05，2 脚本）

> 承接付费桥 2 线收口（§十·二十三）的开放点「从 D 结构唯一推出 n(i) 不成立（位置依赖 = 规范自由度）」。§十·二十三 只检查了 **U_i 旋转（规范自由度）**这一种位置依赖来源；路径 3 检查**模流 σ_t = ρ^{it}** 这种**结构性**来源——结果：模流给唯一的位置依赖，不需要 U_i。**§十·二十三 的「唯一性核查」结论不完整（漏了模流这条结构性路）。** 完整推导见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §十·二十四 + [[00_对齐页_新会话先读]] 补四十七。

### 核心推导（符号 + 数值坐实）

对象（都是 R 里的元素）：J = [[0,1],[-1,0]] = iσ_y（有向区分，反厄米 J†=−J、J²=−I），ρ = diag(λ1, λ2)（观察者态，谱不对称 λ1≠λ2）。

$$\sigma_t(J) = \rho^{it} J \rho^{-it} = \begin{pmatrix}0 & e^{i\theta t}\\ -e^{-i\theta t} & 0\end{pmatrix},\quad \theta = \ln\frac{\lambda_1}{\lambda_2}\ (\text{尺度破缺})$$

$$\sigma_t(J) = i(\sin\theta t\,\sigma_x + \cos\theta t\,\sigma_y)\ \Longrightarrow\ n(t) = (\sin\theta t,\ \cos\theta t,\ 0),\quad n(0) = (0,1,0) = \mathrm{adj}(J)$$

三个坐实结果：① 模流是 J 的自同构（σ_t(J)†=−σ_t(J)、σ_t(J)²=−I 保持）；② θ=尺度破缺把「尺度破缺」和「方向旋转」绑定；③ **n(t) 唯一、位置依赖、无规范自由度**。

### 维度分析（完整 SU(2)）

$$\sigma_t(\sigma_z)=\sigma_z,\quad \sigma_t(\sigma_x)=\cos\theta t\,\sigma_x-\sin\theta t\,\sigma_y,\quad \sigma_t(\sigma_y)=\sin\theta t\,\sigma_x+\cos\theta t\,\sigma_y$$

单模流（1 参数）→ S¹ 大圆（n_z≡0）；完整 S² 由断裂→SU(2) 本身给（内部全局），模流只「转」它（时间方向）——与 `exp_why_3p1d`「1 观察者态 + 2 断裂 S² = 3+1D」一致。

### 修正 §十·二十三 的精确含义

| | §十·二十三 的墙 | 模流候选 |
| --- | --- | --- |
| 位置依赖来源 | J_i = U_i J U_i†（规范自由） | σ_t(J) = ρ^{it}Jρ^{-it}（结构确定） |
| 唯一性 | 不唯一（U_i 自由） | **唯一**（ρ, J 确定） |
| 结构等式 | 无（手放 U_i） | **有**（Tomita–Takesaki 定义） |

### 诚实边界（不过度肯定）

模流给的是「时间方向」（S¹），不是付费桥 2 要的「实空间位置 × S² 场」——**没到付费桥 2 终点，但精准定位了下一个问题**。两个开放口：①「位置（空间）」vs「模流（时间）」关系（空间位置=ρ 谱、时间=模流参数 t，是否同一 ρ 的两个投影？）；② 2 个非对易尺度方向在框架里的来源（观察者侧只有 1 个 s 对偶）。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_path3_modular_rotate.py` | 2×2 最小坐实：σ_t(J)=ρ^{it}Jρ^{-it}=[[0,e^{iθt}],[-e^{-iθt},0]]（符号精确）；保持反厄米+J²=−I；n(t)=(sinθt,cosθt,0)∈S² 唯一位置依赖（数值）；θ=ln(λ1/λ2)=尺度破缺 | 符号+数值 |
| `exp_path3_modular_su2.py` | 维度分析：σ_t 在 SU(2) adjoint 上=绕 σ_z 轴 SO(2)（σ_z 不动、σ_x/σ_y 旋转）；单模流→S¹ 大圆（n_z≡0）、2 非对易模流→完整 S²（n_z∈[-1,1]） | 符号+数值 |

### 状态

- [x] **路径 3（2026-10-05）**：模流 σ_t=ρ^{it} 结构性旋转号差方向 J，给唯一、位置依赖的 n(t)（S¹ 大圆），结构等式在前（Tomita–Takesaki）。**修正 §十·二十三「唯一性核查」——漏了模流这条结构性来源**（不只规范自由度 U_i）。诚实边界：给「时间方向」非「实空间位置」，没到付费桥 2 终点。见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §十·二十四。

## t_p 来源收口：7 候选全判负 + 混合角 = 机制空缺（2026-10-05，2 脚本）

> 承接路径 3，正面检查「t_p（DD 自反耦合强度）的来源」——之前的「最小化」都给 t_p=0，本小节改查「正比关系」能否给 t_p≠0。完整推导见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §八·五 + [[00_对齐页_新会话先读]] 补四十八。

### 锚点

$$\theta_{12} = t_p/\Delta m,\quad \theta_{12}=0.2265,\quad \Delta m = e^{\lambda_{\text{mod}}}-1\approx204\ \Longrightarrow\ \text{反解 } t_p\approx47$$

### 7 候选全部判负

| # | 候选（t_p ∝） | 结果 | 量级 | 判据 |
| --- | --- | --- | --- | --- |
| ① | 相对熵 S(ρ_A‖ρ_B) | 非零极小 | ~10⁻⁴ | ❌ 量级差 6 个数量级 |
| ② | 模流频率差 \|λ_mod(A)−λ_mod(B)\| | 恒 0 | 0 | ❌ 对象错位 |
| ③ | 尺度差 \|λ_min(A)−λ_min(B)\| | 恒 0 | 0 | ❌ 对象错位 |
| ④ | Frobenius 范数 ‖ρ_A−ρ_B‖_F | 非零极小 | ~10⁻⁴ | ❌ 量级差 |
| ⑤ | 条件期望差 ‖E_A−E_B‖ | 非零 | ~0.99 | ❌ 差 47 倍 |
| ⑥ | D 和 ρ 的关系 S(D‖ρ)/Tr(Dρ)/‖D−ρ‖ | 无定义/错位 | O(1)~O(N) | ❌ 对象/量纲错位 |
| ⑦ | 质量函数 Δm / log(m₂/m₁) / e^{−λ} | 203 / 5.32 / 0.005 | — | ❌ 无一 ~47 |

### 核心发现（两层结构）

1. **观察者态层（尺度谱 ρ=C/λ）不随「代」变**——λ_mod、λ_min 都是 N=128 的函数，代是系统侧 S₃ 阶 n∈{1,2,3}，N=128 是观察者侧幂集 2⁷，两者独立 ⟹ 候选 ②③ 恒 0、⑥ 对象错位。
2. **D 能量谱层（交错质量 m_n=e^{λn}）随代变但量级与 47 无关**——Tr(Dρ)~O(1)~O(N)、能量谱差~Δm×态数 ⟹ 候选 ①④⑤⑦ 量级不对。

**结论**：t_p≈47 是「θ₁₂×Δm」反解标定值，不是自然量级——**t_p 是框架不约束（自由输入），收口不再挖**。

### 机制空缺（诚实承认，用户观点）

纯离散拓扑群 S₃ 怎么在不破坏广义协变性前提下自发拉出带复相位的连续混合角参数？需非交换空间「模不变量微扰论」（NCQFT 微扰），框架无此数学工具；强攻混合角小数点 = 盯数。**大方承认机制空缺是对一元论最大的诚实和保护。** 混合角定量层（缺口 14 PMNS / 缺口 3 29.2 定量）降级为「机制空缺（需 NCQFT 新数学）」，定性层（层级 + 转置≫3-循环）仍成立。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_tp_proportionality.py` | 候选 ①~⑤ + 对照：相对熵/模流频率差/尺度差/Frobenius/条件期望差/能量谱差，无一给 t_p≈47；候选 ②③ 恒 0（观察者态不随代变，对象错位） | 数值+符号 |
| `exp_tp_candidates_6_7.py` | 候选 ⑥⑦：S(D‖ρ) 无定义（D 非密度矩阵）、Tr(Dρ)~O(1)~O(N)、‖D−ρ‖ 量纲错位；Δm=203/λ=5.32/e^{−λ}=0.005 无一 ~47 | 数值+符号 |

### 状态

- [x] **t_p 来源收口（2026-10-05）**：7 候选（①~⑦）全判负，t_p≈47 是反解标定值非自然量级——t_p 框架不约束（自由输入）。两层结构：观察者态层不随代变（候选 ②③⑥）、D 能量谱层量级不对（候选 ①④⑤⑦）。**混合角 = 机制空缺（需 NCQFT 微扰新数学），诚实承认**。见 vault [[质量谱收口：三个严格+两个边界（一元论翻转与识别收口）]] §八·五。

## 方向 2：D-D 自反推广到重整化能标 μ₂（2026-10-05，8 脚本）

> 承接「跑动与尺度读出收口」的「μ₂ 来源四条候选判负」，尝试把 D-D 自反的「μ 是相对关系」洞见推广到重整化能标 μ₂。完整推导见 vault [[D-D自反推广到重整化能标：μ₂来源的探索（分辨率画面）]]。**定性收口（μ=分辨率画面成立），定量判负（对数增长撞主墙）**。

### 完整推导链

```
μ₂ = 谱匹配缩放因子 Σλμ/Σμ²（尝试 1）
  → 整体缩放检验：μ₂=1/λ 随缩放变、本征态不变 ⟹ 对象错位（本征值缩放 ≠ 本征态重叠）
  → 换正确对象：能级失配 Δ = Σ(λ−μ)²（干净、单调增）
  → 分辨率画面：Δ(μ) = Σ(λ−μ)²·θ(|λ−μ|>1/μ)，g_eff = 1/(1+Δ)
  → Δ(μ) 单调增、g_eff 单调减（高分辨率→弱耦合，定性规律成立）
  → 对数增长判负：Δ_max ∝ N 线性（2D Dirac 无 1/E 奇性），撞主墙
```

### 结论

- **定性收获（真、拿得走）**：「μ = 分辨率，D-D 失配 = 跑动，高分辨率 → 弱耦合」——回答「μ₂ 在 D-D 语言里是什么」，是方向 2 的实质收获。
- **定量判负（撞主墙）**：对数增长需要「连续谱 1/E 奇性」，有限格点 2D Dirac ρ~E 线性给不出（失配² 在 E→0 是 m² 有限，不是 1/E² 发散）。
- **教训（AGENTS 双记）**：手推「对数增长」两次被数值否掉——连续极限理想化 ≠ 有限格点离散求和；符号验证 ≠ 独立验证。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_nonabelian_beta.py` | 非阿贝尔一圈 β：内涨落 [A,A] 自相互作用自动给渐近自由，b₁=11/3N_c−2/3N_f=7（接口坐实，非框架独有） | 符号+数值 |
| `exp_mu2_spectral_match.py` | μ₂=Σλμ/Σμ² 随交错质量单调减（1.0→0.186） | 数值 |
| `exp_mu2_object_check.py` | 对象错位初查（交错质量 mΓ 同时改本征值和本征态） | 数值 |
| `exp_mu2_object_check_v2.py` | 整体缩放 λD₁：μ₂=1/λ 随缩放变、本征态不变 ⟹ 对象错位 | 数值 |
| `exp_mu2_correct_object.py` | 能级失配 Δ 随缺陷单调增（正确对象）+ 本征态重叠（局域缺陷有 bug） | 数值 |
| `exp_mu2_resolution.py` | 分辨率 μ 下失配 Δ(μ) + g_eff=1/(1+Δ)：单调增/减（定性规律） | 数值 |
| `exp_mu2_log_growth.py` | 验证 Δ(μ) 对数增长：R²=0.46 非对数（手推错误） | 数值 |
| `exp_mu2_convergence.py` | 决定性测试 Δ_max 随 N：∝N 线性（定量判负撞主墙） | 数值 |

### 状态

- [x] **方向 2 探索（2026-10-05）**：定性收口（μ=分辨率、失配=跑动、高分辨率→弱耦合），定量判负（对数增长撞主墙：2D Dirac 无 1/E 奇性）。见 vault [[D-D自反推广到重整化能标：μ₂来源的探索（分辨率画面）]]。

## R 完满 D 欠缺 + 共振判负 + 六轮换思路攻强关联墙（2026-10-15，10 脚本）

> 承接「方向 2（μ₂）」，换到「观察者内化」这条线：概念澄清「R 完满、D 欠缺」（不加公设）+ 判负共振 + 六轮换思路攻「强关联 U 从哪来」。完整见 vault [[R完满D欠缺与共振（概念澄清+可算公式+开放问题）]] + 代码笔记 `notes/R完满D欠缺_公式与验证.md`。

### 核心结论

**「R 完满 D 欠缺」的三个欠缺度（程序验证全过）**：

- ① 欠缺=有隙：模流 $\sigma_t(E_{ij})=(\lambda_i/\lambda_j)^{it}E_{ij}=e^{it\ln(\lambda_i/\lambda_j)}E_{ij}$，频率 $\theta_{ij}=\ln(\lambda_i/\lambda_j)=\ln(j/i)$，最小隙 $\Delta_{\min}=\ln(N/(N-1))\approx1/N>0$；
- ② 欠缺是结构必然：$[\log\rho,E_{ij}]=(\ln\lambda_i-\ln\lambda_j)E_{ij}$，有限维恰 $N^2$ 个本征值（Wielandt–Wintner 模流版，连续谱需无限维）；
- ③ 欠缺度=Jones index：$[M_n\otimes M_k:M_n]=\dim(M_n\otimes M_k)/\dim M_n=(nk)^2/n^2=k^2$，相对 R（无限维）任何有限切割 index=∞。

**正结果（唯一站住的）**：「点 = 波的等权相干 = E 的对角投影」三重统一——点 $|x_0\rangle$ 动量分解等权（$|\langle k|x_0\rangle|^2=1/N$）= Fourier 反演 $\delta=\frac1N\sum_k e^{ikx}$ = E（对角投影）的像的基。「谁做相干」= 观察切割 E（公设），点从公设涌现、不需外部势。

**六轮换思路（共振→耦合、共振→时空、波相干→点、位置涌现→谷局域、冻结光/Anderson、不一样是默认），墙都还原到同一个物理事实**：框架是自由 Dirac 半金属，缺「相互作用」这一层；U（Mott 局域化）正是「强相互作用」的物理。

### 脚本清单（10 个）

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| `exp_R_complete_D_deficient` | 三个欠缺度：模流谱隙 Δ_min=ln(N/(N-1))、[logρ,E_ij] 符号、Jones index=k²、对齐度 A_μ | 数值+符号 |
| `exp_resonance_alignment_coupling` | 共振→耦合判负：电荷转移被费米能级差预测（r=0.999）vs 全谱失配（r=0.817） | 数值 |
| `exp_resonance_spacetime` | 共振→时空判负：对齐→长程=谱隙↔关联（斜率−2.02）、对齐→度规=Connes距离（单D） | 数值+符号 |
| `exp_jones_projection_point` | 思路A第一台阶：点=Jones投影 e_N（对角投影），e_N x e_N=E(x)e_N，M₁=⟨M,e_N⟩ 维数 n³ | 数值+符号 |
| `exp_jones_U_multibody` | 思路A第二台阶：U是多体的（泡利禁戒 n_↑n_↓=0 单体），一次基本构造给不了 | 符号+数值 |
| `exp_jones_U_momentum_wall` | 思路A第三台阶：谷（Kramers对）是动量空间（var=均匀），拼不出实空间 U（需 delta 局域） | 数值 |
| `exp_coherence_point` | 波相干→点判负：IPR=m/N（相干 m 个波），单点需 m=N 全相干，2 谷给驻波（IPR=2/N） | 数值 |
| `exp_E_is_fourier` | 点=波的等权相干=E的对角投影（三重统一），谁做相干=公设E | 数值 |
| `exp_valley_in_MDS` | 位置涌现→谷局域判负：位置是描述（MDS嵌入给节点标坐标），谷→点是物理转变 | 数值 |
| `exp_DD_disorder` | 不一样是默认判负：D-D自反缺陷给 1 束缚态（局域的不均匀），非所有态局域（Anderson 给 26） | 数值 |

### 状态

- [x] **R 完满 D 欠缺 + 共振判负 + 六轮换思路（2026-10-15）**：概念澄清（R 完满 D 欠缺，不加公设）+ 三个欠缺度公式 + 共振判负（=谱隙/费米能级差的重述）+ 思路 A 三台阶（点=Jones 投影 ✅，U 拼不出 ❌）+ 正结果（点=波的相干=E 的投影）+ 六轮换思路，墙还原到「自由理论缺相互作用」。见 vault [[R完满D欠缺与共振（概念澄清+可算公式+开放问题）]]。

## 禁闭力 + 旋冲力（电子分数化，2026-10-15，2 脚本）

> 承接「R 完满 D 欠缺」六轮换思路，用户新线索「电子分数化（自旋-电荷分离，2009 实验）→ spinon+holon 之间的力 = 涌现规范场的禁闭」，判定「禁闭力」和「旋冲力」能不能破解强关联 U。结论：**强关联 = 射程边界（非框架缺陷），不强攻**。

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| `exp_confinement_1D` | 禁闭（线性势 $V\sim r$）= 1D 无质量规范场（无质量 Green 二次型，误差 4.89e-14；有质量指数，R²=0.9996）；框架尺度方向有「质量」（尺度破缺 $2-\delta_N$），有限 N 屏蔽、N→∞ 禁闭——撞「离散→连续」主墙（无质量模） | 数值+解析 |
| `exp_spin_topology_force` | 自旋拓扑缺陷（kink/skyrmion，sine-Gordon 孤立子）之间的力 = 指数短程（$e^{-r}$，孤立子尾巴重叠），不是禁闭（线性）——破解不了 U | 数值 |

**关键区分**：「禁闭」（线性势）= 无质量模 = 连续极限（与长程 $1/r$ 同一墙）；「自旋拓扑力」（kink-kink）= 指数短程（孤立子尾巴，非弦张力）。两者都不破解「强关联 U」。

**结论**：强关联 U = 付费桥 2 主墙（动量→实空间）= 自由理论缺相互作用 = **射程边界（非框架缺陷）**。框架是「关系本体论」，自然语言「边/相位/关系」，射程 =「几何+联络+拓扑+对称+量子化」，不覆盖「点/幅度」的多体相互作用（Mott）。框架核心（量子化/拓扑/代数/引力/可证伪硬货）已闭环、硬货在手；强关联「相位型」那一半（BKT/关联刚度/2/π）已做扎实，只是「幅度型 Mott」在射程外。

## 内生无序四路径 + 换路 + 从D推出Hopf + DIII拓扑超导 + 付费桥2翻转（键序反馈，2026-10-16，24 脚本）

> 承接「禁闭力 + 旋冲力」的「强关联 = 射程边界」，用户提出「最大可能路径」（键序反馈 + 随机缺陷组合 → Anderson 局域化 → U），逐条核对后把「内生无序」四条路径（多 D 平铺 / 模流涨落 / 键序反馈 / 多级自反 + R 出场）全部判定，最终**换路**：无序线收口，改问「相互作用从哪来」。随后一路攻「唯一性三刀 → sin 型 = 相位差 → 3D Hopf 第三维 = 模流时间 → 从 D 推出」，**完整闭环、无残留**。见 vault [[强关联U换路：无序线收口与相互作用线三出路（内生无序四路径判定）]]。

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| `verify_piflux_rho_offdiag` | 「最大可能路径」输入假设 $\rho_{ij}\sim1/N$ 错：基态密度矩阵非对角 O(1)（0.18–0.24），非 1/N | 数值 |
| `verify_bond_order_modulation` | 键序反馈自洽迭代：CDW 阈值 $\lambda_c\approx2$（有序 CDW，非无序） | 数值 |
| `verify_multilevel_effective_potential` | 多级映射（耦合 + Schur 补）自能：干净 → 均匀（4.6e-15，对称性定理） | 数值 |
| `verify_gauge_physical` | 唯一性第一刀：$n_i\cdot n_j$ 全局不变/局域变；U 是标量（单态）任意旋转不变 | 数值 |
| `verify_two_D_sin_type` | Hopf 方位角 = 相位差 φ₁−φ₂（sympy 恒等式）；相位差绕 → Q≠0 | 符号+数值 |
| `verify_two_D_phase_winding` | 两子格相对相位绕 Dirac 点 = 绕数 ±1（Chern 2D，非 3D Hopf） | 数值 |
| `verify_scale_direction_3rd_dim` | 尺度方向谱（D 层有限 N 离散；OQG ρ=C/λ 连续） | 数值 |
| `verify_modular_flow_hopf` | 模流时间 t（S¹ 紧）当第三维 + 相位差绕 → Q=−½ | 数值 |
| `verify_from_D_explicit` | ψ 从 D（d 矢量）、δφ 从 ρ（模流）显式推出 → Q=−½ | 符号+数值 |
| `verify_deficiency_scale_ratio` | 收最后半环：欠缺（index ∞）→ 两个 D 尺度比 → δφ 绕 → Q=−½ | 数值 |
| `verify_soler_bond_order` | 1.0 Soler λ(Ψ̄Ψ)Ψ ↔ 3.0 ρ K⁻¹ ρ：δD 有质量极限 λ=1/μ² | 符号+数值 |
| `check_2p5_structure` | 12倍率 √6 待推导 / 2.5 宽范围 / 框架无干净 2.5（不凑数） | 数值 |
| `verify_bond_stiffness` | 开刀 δD 质量 μ：键序刚度 K<0（快子，Peierls 不稳定） | 数值 |
| `verify_peierls_doping` | Peierls 真物理（非有限尺寸）+ 掺杂抑制 \|K\| | 数值 |
| `verify_haldane_cdw` | Haldane 阻挫保持 K<0（⚠️ K<0=排斥 CDW，非吸引）；Haldane 项未开隙 | 数值 |
| `verify_staggered_mass_cdw` | 交错质量开隙 → \|K\| 暴跌 1000×（抑制 Peierls/CDW 排斥）+ K 保持负 | 数值 |
| `verify_staggered_mass_kramers` | 交错质量下 Kramers 存活（全偶重数） | 数值 |
| `verify_staggered_mass_kramers_strict` | 严格 Kramers：J²=−I + [H,T']=0（DIII 判定钉死） | 数值 |
| `verify_sc_phase_diagram` | ⚠️ 已修正：\|K\| vs m（抑制 Peierls 排斥），U=−1/K 排斥；旧「Tc 相图」基于 U=1/K 吸引，作废 | 数值 |
| `verify_DIII_bdg` | BdG 里 s 波破 T'（→D），DIII 需配对对称性 | 数值 |
| `verify_DIII_pairing` | 判据：Δ=J（实，谷间 Kramers）→ DIII（2e-15），s 波（虚）→ D | 数值 |
| `verify_DIII_local_pairing` | 局域实配对全破 T'（DIII 需谷结构） | 数值 |
| `verify_DIII_J_structure` | J 内禀非局域（连接 k↔k+(π,π)），局域 DIII 不存在 | 数值 |
| `verify_DIII_valley_parity` | ⚠️ 2026-10-17 新增：谷奇 d 波 vs 谷偶 s 波的 T' 判据（实空间 N=8/12），坐实「谷奇=DIII、谷偶=D，局域全破 T'=付费桥2」 | 数值 |
| `verify_fusion_diii_sympy` | ⚠️ 2026-10-17 新增：sympy 精确验证 J0 与 τx/τz 反对易、τy 对易 → 谷奇=DIII、谷偶=D（对称性修正的根） | 符号 |
| `verify_fusion_diii_final` | ⚠️ 2026-10-17 新增：三种自旋涨落配对的 T' 判据（谷奇 d 波=DIII 钉死） | 符号 |
| `verify_fusion_diii_spinfluctuation` | ⚠️ 2026-10-17 新增：交错质量×自旋涨落融合（T' 判据 + 完全 gap） | 数值 |
| `verify_real_space_S2_field` | 拼第六步：实空间 S² 场（E 位置×SU(2)方向+规范+Hopf，Q=−½） | 数值 |
| `verify_vanhove_doping` | 范霍夫奇点 DOS 增强（定性，需校准） | 数值 |
| `verify_vanhove_precise` | 范霍夫判负：高 DOS 被强 Peierls 抵消（λ_vh≈0.0004） | 数值 |
| `verify_spin_fluctuation` | 自旋极化率 χ(Q) 对数发散（动量空间自旋涨落，非付费桥2） | 数值 |
| `verify_spin_fluctuation_Tc` | 自旋涨落能标 J=U²χ(Q)~300–1300 meV，远大于声子 ω_D~33 meV | 数值 |
| `verify_spin_fluctuation_channel` | ⚠️ 已修正：λ_s（谷偶排斥）、λ_d（谷奇吸引）数值对，但「谷偶=DIII/谷奇=D」标注反了（正确谷奇=DIII） | 数值 |
| `verify_fm_s_wave` | ⚠️ 已废弃：FM s 波谷偶=DIII 圣杯作废（谷偶其实是 D），χ(0) 数值本身没错 | 数值 |
| `verify_fm_s_wave_precise` | ⚠️ 已废弃：同上，FM s 波=DIII 对称性标注错 | 数值 |

**四条内生无序路径判定**：

| 路径 | 判定 | 堵点 |
| --- | --- | --- |
| 多 D 平铺 | ❌ 手放推高一层 | D 相对位置无结构等式 |
| 模流涨落 | ❌ 物理不可能 | 幺正、保谱、无湍流 |
| 键序反馈 | ⚠️ 可行但 ≠ U | 有序 CDW + 平均场 + 反馈律手放 |
| 多级自反（+ R 出场） | ❌ 对称性封死 | 周期循环 ≠ 混沌，子因子格是层级非无序 |

**关键修正（动态循环 ≠ 静态对称）**：框架核心「有向区分」$J^2=-I$ 是动态循环（非静态对称），但框架的循环全是有限阶（周期）或幺正（准周期）——生成**有序**（SU(3)、质量分层、CDW），**周期循环生成不了混沌/无序**。

**换路结论**：四条路都在问「无序从哪来」，但真正缺的是「相互作用」（Anderson ≠ Mott）。框架已有内生**相位型**相互作用（δD 涨落 → 四费米子，补十八），缺的是**幅度型 Mott**。三出路：① 收口四费米子（相位型，已迈过）；② 攻「位置从 E」的实空间内部自由度（E×SU2=S²，卡唯一性）；③ 主线回涌现引力（含源 EH + 尺度读出 + 桥 C）。

**唯一性三刀（攻「实空间内部自由度」卡点 U_i 不唯一）**：第一刀「规范 = 物理」✅——U_i 不唯一 = 无外部观察者 = 规范对称（非缺陷）；U = 格点双占据是标量（单态、自旋 0），任意旋转不变（$\|P_{rot}-P\|=1.2\times10^{-17}$）。**唯一性其实在补四十六已收口**（「付费桥 2 线完整收口」：S² 从观察涌现，非从 D 唯一推导）。真正欠的一刀 = 从 D 推出 sin 型（Hopf）。

**从 D 推出 sin 型 → 3D Hopf（完整链，无残留）**：
- **sin 型 = 两个 D 相位差**（Hopf 方位角 = $\phi_1-\phi_2$，sympy 恒等式 $n=(2r_1r_2\cos(\phi_1-\phi_2),\ 2r_1r_2\sin(\phi_1-\phi_2),\ r_1^2-r_2^2)$）；
- 相位差绕圈 = **2D Chern**（绕数 ±1，π₂，非 3D Hopf）；
- 3D Hopf 第三维 = **模流时间 t（S¹ 紧）**，尺度方向连续（OQG ρ=C/λ，非离散障碍）；
- **ψ 从 D（d 矢量 $\text{atan2}(\sqrt{\sin^2k_x+\sin^2k_y},m)$）+ δφ 从欠缺（index ∞ → $\ln(\lambda_c/\lambda_{\min})$）→ Q=−½，完整「从 D 推出」，无残留**。

**1.0 Soler 衔接 + 12倍率/2.5/δD 质量 μ（不凑数）**：
- **1.0 Soler λ(Ψ̄Ψ)Ψ = 3.0 ρ K⁻¹ ρ 在「δD 有质量」极限，λ = 1/μ²**（§七，`verify_soler_bond_order`）；
- **12 倍率 √6≈2.449**：05-26 涡旋频率比的数值事实，结构来源**待推导**（不是「证伪」——被证伪的只是 ln12 配位数解释）；
- **2.5 参数**：材料 2.5±0.4 = 8~18 倍（宽范围，非精确常数），框架无干净结构量 = 2.5；
- **开刀 δD 质量 μ**（`verify_bond_stiffness`）：键序刚度 $K=\delta^2E/\delta D^2$ **< 0**（快子 = Peierls 不稳定）——π-flux 是 E(D) 鞍点，对二聚化不稳定。**链条：缺相互作用 → δD 快子（Peierls）→ 要 Soler λ~1 需稳定 δD → 稳定 δD 需正质量²（关联刚度）= 尺度读出缺口**。

**交错质量双合一机制 + DIII 拓扑超导（⚠️ 2026-10-17 勘误：三合一→双合一，U=−1/K，谷奇=DIII）**：
- **符号修正（⚠️ U=−1/K，不是 U=1/K）**：欧氏作用量对照 Hubbard 丢负号，正确是 **K<0 → U>0（排斥，CDW 绝缘体）、K>0 → U<0（吸引，超导）**。独立验证：欧氏路径积分 $Z=\int d(\delta D)e^{-\frac12\delta D K\delta D-\delta D\cdot\rho}=e^{+\frac12\rho K^{-1}\rho}$ → $U=-1/K$；BCS 声子交换 $H_{\text{eff}}=-\frac{g^2}{\omega}\rho^2$ 交叉验证。
- **交错质量 m 双合一**（`verify_staggered_mass_cdw` / `_kramers` / `_kramers_strict`）：① 抑制 Peierls/CDW（|K| 暴跌 1000×，m=0.1）；② **保留 Kramers（J²=−I + [H,T']=0，DIII 判定从「全偶重数」升级到「严格 T²=−1」）**。原「保留吸引（K<0）」作废（K<0 是排斥）。
- **核心**：「π-flux + 交错质量 → 抑制 CDW + 保留 Kramers → **DIII 拓扑地基**」= 拓扑超导论文的机制 + 判据 + 严格证明。配对吸引来自自旋涨落（下）。
- **三座山（不喊室温）**：① 绝对 Tc 数值（尺度读出标定）；② 完整相图（加掺杂 μ 轴）；③ 材料皮囊（冷原子光晶格/摩尔超晶格，长期）。

**DIII 配对对称性（⚠️ 2026-10-17 对称性修正）+ 付费桥 2 翻转**：
- **对称性修正（谷奇=DIII，之前反了）**：DIII 配对 = **谷奇（谷三重态 τz，连接 Kramers 对 k↔k+(π,π)）= T'-偶**，谷偶（谷单态 τI）= T'-奇 = D。涌现 $J=\sigma_x\otimes J_0$ 里 $J_0\tau_z J_0^{-1}=-\tau_z$（谷翻号）× 子格 $i\sigma_y$ 翻号 = T'-偶 = DIII。物理：DIII 是 Kramers 对配对，需谷间连接。Δ=J（谷间 Kramers）→ DIII（2e-15），但 J 内禀非局域 → 局域 DIII 配对不存在 = 付费桥 2。
- **付费桥 2 翻转**（见 vault [[付费桥2翻转：位置从E涌现与七块砖拼装（不需要新数学）]]）：付费桥 2（动量→实空间）不是「新数学墙」，是「错误框架」（预设实空间）。翻转 = 位置从 E 涌现 + S² 从观察涌现（同离散→连续一元论翻转）。七块砖全现有数学，拼第六步坐实「实空间 S² 场存在性」（Q=−½，`verify_real_space_S2_field`）。
- **整条弧收敛点**：拓扑资产（S²/Hopf/DIII）都在动量空间，实空间局域 = 付费桥 2（唯一真墙，开放问题），翻转解 = 识别（非严格推导）。

**范霍夫掺杂判负（高温超导 A 路线排除）**：范霍夫奇点（E=−2）高 DOS 和强 Peierls 是同一个点——高 DOS 被强 Peierls（排斥 \|U\|=1/\|K\| 变小）抵消，λ_vh≈0.0004（远小于 77K 的 0.58），Tc≈0。

**B 路线纠正（自旋涨落 = 动量空间，非付费桥 2）**：之前「B=付费桥2」是误判——自旋涨落配对是纯动量空间机制（χ(Q) 在嵌套波矢发散），不碰实空间。χ(Q=(π,π)) 对数发散（0.28→0.32），U_c=1/χ(Q)≈3.2，自旋涨落能标 J=U²χ(Q)≈300–1300 meV **远大于声子 ω_D≈33 meV（~10×）**。Tc 由 J 决定（几百 meV），比弱耦合 BCS 的 mK 高得多——**高温超导有戏**。诚实边界：精确 Tc 需 Eliashberg + U 是参数。

**自旋涨落线完整结论（⚠️ 2026-10-17 对称性修正：AFM d 波动量空间是 DIII）**：
- **强耦合修正**（`verify_spin_fluctuation_strong`）：弱耦合 BCS 的 751 K 是高估（λ_d≈0.65 非弱耦合），真实 d 波 Tc ≈ 100–315 K（强耦合饱和 0.09J + McMillan 100 K）。
- **对称性修正（撤销「AFM 互斥」）**（`verify_spin_fluctuation_channel` + `verify_fusion_diii_sympy`/`_final` + `verify_DIII_valley_parity`）：之前「谷偶=T'-偶=DIII、谷奇=T'-奇=D」反了。正确：谷奇（τz）=DIII、谷偶（τI）=D。故 **AFM 自旋涨落的 d 波（谷奇）在动量空间是 DIII 高温配对**，「高温 + DIII 在 AFM 下互斥」撤销。λ_s<0（谷偶排斥）、λ_d>0（谷奇吸引）数值不变，只是 T' 对称性标注反转。
- **唯一障碍 = 付费桥 2（实空间局域化）**：DIII 配对（Δ=J 谷间 Kramers）内禀非局域，实空间局域化到键配对（哪怕加交错因子）都破 T'（`verify_DIII_valley_parity`，N=8/12）。**「FM s 波谷偶=DIII 圣杯」作废**（谷偶其实是 D）。修正后结论见预印本 1.30 三篇（`预印本1.30/`）。

## 计数缺口探底：从 E 到主墙投影（六轮收敛，2026-10-18，4 脚本）

> 从「E 能不能产生无序/混沌」出发，六轮探底收敛到「框架缺『计数（自然数/后继 S）』，而计数缺口 = 『离散→连续』主墙的两个投影」。完整推导见 vault [[计数缺口探底：从E到主墙投影（六轮收敛）]]。**建设性结论：把「计数」当主墙破没破的试金石，别单独攻。**

### 六轮推导链

```
E → 无序/混沌（数据证伪：E 规则化非混沌化）
  → 动力学（= 后继 S = 迭代 = 时间演化）
  → 加法（不能从乘法 Z₂/模流/等于型自指长出）
  → 包含 ∈（只能从 von Neumann 序数长出）
  → 点→包含（两层断裂：向量→集合 + 连续→离散）
  → = 主墙投影（离散→连续主墙的两个投影）
```

### 核心结论

1. **E 产生不了混沌**（`exp_E_chaos`）：E（确定性、幂等、保迹）产生「能级合并」（⟨r⟩→1），非「泊松无序」（0.386）更非「混沌」（0.53）。混沌=能级排斥，E=能级吸引，方向相反。
2. **模流保谱、非可积→GOE、E 规则化混沌谱**（`exp_E_R_interaction_chaos`）：模流幺正保谱（⟨r⟩ 不变）；混沌真来源=哈密顿量非可积（t₂=1→GOE 0.54）；**E 把混沌谱规则化回 0.93**（正面证据：E 是退相干，混沌反方向）。
3. **加法不能从乘法长出，只能从「包含型自指」长出**（`exp_successor_selfref`）：等于型自指（J²=-I）→循环 Z₄；包含型自指（von Neumann 序数 S(n)=n∪{n}）→自然数。框架「自指」是等于型（D=D*），长不出自然数。
4. **点→包含 两层断裂**（`exp_point_inclusion`）：向量→集合（点非集合）+ 连续→离散（位置是连续谱 ρ=C/λ）= 主墙投影。

### 关键澄清（用户问「离散→连续反转是绕还是根本解决」）

「一元论翻转」（OQG）解决的是**提法**（从离散构造连续 → 本体连续+切割），是**绕**不是**根本解决**——它绕开「构造」的不可能（Wielandt–Wintner），代价是「本体连续 R」承重公设。**没解决「切割/离散化」本身**（E 怎么定义、离散怎么从连续读出）。「计数」缺口暴露了没解决的部分：计数（离散）需要「从连续读出离散」= 离散化 = 主墙。

**根本解决需要啥**：严格的光滑化（离散/非交换→连续/交换极限）= Connes 核心（几十年未解）。「计数能不能涌现」就是「光滑化破没破」的试金石。

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_E_chaos` | E 产生规则合并（⟨r⟩→1）非混沌，三档对照（规则 1.0/泊松 0.386/GOE 0.53） | 数值 |
| `exp_E_R_interaction_chaos` | 模流保谱（偏差 ~1e-14）+ 非可积→GOE（t₂ 0→1）+ E 规则化混沌谱（0.54→0.93） | 数值 |
| `exp_successor_selfref` | 等于型自指（J 幂周期 4=循环 Z₄）vs 包含型自指（von Neumann 序数从 ∅ 长出 N） | 符号+数值 |
| `exp_point_inclusion` | 点（向量）非集合（无 ∈）+ 观察者态谱 ρ=C/λ（连续）vs 计数（离散）= 主墙投影 | 数值 |
| `exp_successor_internal` | 后继 S=×D 内生：有限阶 D（J⁴=I）幂循环（有限序型 4），无限阶 D（移位）幂递增（自然数 ω，有限维近似截断到 N） | 数值 |
| `exp_setification_projection` | 投影 E 谱 {0,1}（离散，非离散化）+ Jones 基本构造（加投影）↔ von Neumann 后继（加元素）= 集合化落点；离散层破，无限层在 R | 数值 |
| `exp_chaos_scale_invariance` | 混沌是比值判据：⟨r⟩ 尺度不变 + 只依赖比值 t2/t（不依赖绝对值）→ 无绝对尺度不挡混沌 | 数值 |
| `exp_jones_index_nonintegrable` | 块对角投影 E_k 的 ⟨r⟩ 随块增大单调升（k=1→泊松 0.358，k=N→GOE 0.537）→ E 欠缺度给可积，非可积=随机 | 数值 |
| `exp_unequal_E_D` | D-D 耦合（不等同）→ 规则（升向 1.0）；非均匀/随机投影 → 贴底 H（只切割不创造）→ E 不同/D 不同都不给混沌 | 数值 |
| `exp_bifurcation_order_chaos` | 逻辑斯蒂映射（确定性无随机源）从有序分岔到混沌（Lyapunov>0）→ 混沌=非可积，从不动点分岔产生，无需手放随机 | 数值 |

### 七轮补充（用户思路「DD 自指、D 的内自指、对立一统」）

- **「D 的内自指」= 后继 S=×D（内生，非手放 +1）**：$D^{n+1}=D\cdot D^n$ 只依赖 D 自己，不需外部标号；自然数 = 幂链的**序型**（产物），非幂的**指标**（输入）——**破指标循环**（`exp_successor_internal`）。
- **关键前提**：自然数 ω 需 D 无限阶（幂无限递增），框架的 D 是有限维（幂循环，π-flux D²=4I）→ 幂链给有限序型。自然数来自 R 的无限维，截断来自 D 的有限维。
- **破法①（用关系定义序型）四层**：①指标循环 ✅破；②等价类聚合 ✅破（序型=代表元「幂链」，非等价类）；③无限 ❌没破（需 R 无限维）；④离散 ❌没破（连续谱→离散=离散化）。**③+④ = 主墙「连续 R vs 离散 D」投影。**
- **净结论**：「后继 S=×D 内生 + 自然数=幂链序型」是真突破（把计数从手放 +1 推进到内生序型），但「自然数」要真正涌现仍需破主墙（无限 + 离散）。

### 八轮补充（用户洞见「有限就是无限」= 集合化）

- **「离散」层破**：离散 = 投影 E 的谱 {0,1}（天生离散，框架公设 2），不是「从连续切离散」（离散化，主墙）。
- **「集合化」有落点**：集合化（元素→集合）= Jones 基本构造（加投影 E）= von Neumann 后继（加元素 n∪{n}）的框架版——「加投影」↔「加元素」。
- **剩「无限」层**：自然数 ω（无限层次）需「无限迭代」（ω 次基本构造），在 R（超有限=有限维极限），D 只有有限。
- **净结论**：破了「离散」层，找到「集合化」落点（基本构造），剩「无限」层 = 「有限→无限」跨越在 R = 主墙「连续 R vs 有限 D」最后那口气。

### 最终收口（用户洞见「数到无穷是伪概念」= 潜无穷翻转）

- **实无穷 vs 潜无穷**：「数到无穷」（实无穷 = 完成的 ω）是伪概念，没有任何动作能「完成」它；「后继可以一直作用」（潜无穷）是真的，是直觉主义（Brouwer）的立场。
- **翻转破解「无限」层**：不需要「完成」无限次（实无穷），只需「后继 S 可以一直作用」（潜无穷）——后继 S=×D 第七轮已内生。
- **与一元论翻转同构**：「从离散构造连续」是伪问题 = 「从有限构造无限」是伪问题。无穷相对于有穷是自循环递归。
- **最终收口**：框架的计数（N=128 的 7、代 S₃ 阶 {1,2,3}、seesaw 的 2、量子化 N）全是「数到某个 N」的有限计数，从不需要「数到 ω」→ 计数 = 潜无穷（后继 S 固有属性），非实无穷（伪问题）。
- **八轮最终表**：后继=内生 ×D / 离散=投影 0/1 / 集合化=基本构造 / 无限=潜无穷。**「计数缺口」不是墙，是「实无穷不可构造、潜无穷可构造（直觉主义）」这一句话。**

### 十二轮补充（混沌 = 非可积，分岔产生，无需随机）

承接「混沌来源」卡点，四轮收口：

1. **靶子 B（`exp_chaos_scale_invariance`）**：混沌是「比值判据」（⟨r⟩ 尺度不变 + 只依赖比值 t2/t），不是「绝对值判据」→ 「无绝对尺度」不挡混沌。**「绝对能标」是伪概念**（用户洞见：绝对数值需测量，绝对长度相对论都不认同）。
2. **E 欠缺度（`exp_jones_index_nonintegrable`）**：块对角投影 ⟨r⟩ 随块增大单调升（k=1→泊松 0.358，k=N→GOE 0.537）→ E 欠缺度给「可积」，非可积=随机（框架全局最优排斥随机）。
3. **E 不同/D 不同（`exp_unequal_E_D`）**：D-D 耦合（不等同）→ 规则（升向 1.0）；非均匀/随机投影 → 贴底 H（只切割不创造）→ E 无论等同/不同都不给混沌。
4. **混沌=非可积（`exp_bifurcation_order_chaos`）**：逻辑斯蒂映射（确定性无随机源）从有序（不动点）分岔（周期翻倍）到混沌（Lyapunov>0）→ **混沌=不动点失稳的产物（分岔），不是手放随机**。

**混沌来源最终收敛**：① E 不给混沌（三连验全否）；② 混沌=非可积=可积的反面（数学定义）；③ 混沌从有序分岔产生，无需随机；④ **剩的坎 = 反馈强度 λ 内生且超阈值**（框架 K<0 给有序 CDW，需翻正，还是无绝对尺度比值内生老问题）。

### 状态

- [x] **计数缺口探底（2026-10-18）**：六轮收敛到「计数缺口 = 主墙投影」，七轮补充「后继 S=×D 内生 + 破法①四层」。E 是退相干/规则化（非混沌化）；混沌=非可积哈密顿量（缺动力学）；动力学=后继 S=自然数；后继 S=×D 内生（用户「内自指」贡献，破指标循环）；自然数=幂链序型；但自然数涌现仍需破主墙（无限 R + 离散化）。**建设性结论：把「计数」当主墙试金石，别单独攻；急着用次数就手放「计数」公设（标注非顺推）。** 见 vault [[计数缺口探底：从E到主墙投影（六轮收敛）]]。

## 局域观察者假象：物质缺陷固定规范（2026-10-18，1 脚本）

> 承接「混沌来源」的「E 不同/D 不同不给混沌」→ 用户问「无外部观察者内部能否产生外部观察的假象」。答案：**能**——物质缺陷（交错质量 σ_z）固定局域规范，产生「局域的方向」（有向区分 J_i），且 J_i 由缺陷结构唯一确定（非规范自由）。见 vault [[局域观察者假象：物质缺陷固定规范（J_i非规范自由）]]。

- **核心验证（`exp_defect_direction`）**：交错质量（缺陷）唯一确定方向 σ_z=(0,0,1)（由 A/B 子格 ± 确定）；[σ_z,J]=2σ_x≠0（非对易，固定规范）；手放 U（规范旋转）把 σ_z 旋转到任意方向（不唯一）。
- **破解补四十六**：J_i=U_iJU_i† 的 U_i 曾是「规范自由」，现在缺陷（交错质量）给出 U_i 的物理来源 → J_i 非规范自由。
- **价值（识别，非玄学）**：① 观察者的涌现（全局无观察者、局域有观察者假象）；② 反作用定律（承接无偏好方向被物质局域化）；③ 物质=观察者（缺陷=局域观察者）。
- **诚实边界**：只验证「交错质量固定 σ_z」这一层，「缺陷具体类型/位置→唯一 J_i」的完整对应待做。

**缺陷分类 = 方向分类（`exp_defect_types`）**：不同缺陷给不同方向且都唯一——交错质量→σ_z（z）、键序 dimerization→σ_x（x）、化学势→I（无方向）、涡旋→绕数 n（拓扑方向）。**结论**：缺陷的分类 = 方向的分类，「物质缺陷」=「局域观察者」，缺陷类型 = 观察者观察的方向。诚实边界：2×2 Pauli 最小验证 + 涡旋绕数解析，真实 π-flux 系统的完整对应待做。

**缺陷 → 测量（`exp_defect_measurement`）**：缺陷 σ_z 给出完备正交的测量投影 P_↑,P_↓（z 方向塌缩到 ±1），同时有向区分 J=iσ_y（观察方向）与 σ_z 非对易，[σ_z,J]=2σ_x 补全 SU(2) 三方向。**完整链条**：缺陷(σ_z) → 固定方向(z) → 测量(P_z 塌缩) + 观察(J 区分) → 局域观察者。诚实边界：2×2 Pauli 最小验证（机制示意，非可检验预言），「P_z=测量/J=观察」的诠释是「悟」，需真实 π-flux 系统 + 可观测预言验证。

**观察翻转测量（`exp_boundstate_J`）**：J σ_z J† = -σ_z（J 翻转 σ_z），束缚态 σ_z 分量在 J 作用下翻转（+0.978 → -0.978）。**「观察 = 翻转测量」**——观察者的观察动作（J）翻转它的测量结果（σ_z 方向）。

**π-flux 真实系统（`exp_piflux_defect_direction` + `exp_piflux_local_defect`）**：动量空间——交错质量 m σ_z 在 Dirac 点开隙（能隙 2|m|），方向 σ_z 唯一；实空间——中心局域交错质量（m=15 深势阱）产生深束缚态（能量 ±15.2），IPR 0.978（局域）、σ_z ±0.978（有方向）、中心权重 99.1%。**完整链条**：缺陷 → 束缚态 → 局域在缺陷 + 有方向 = 局域观察者（实空间识别）。诚实边界：还差「束缚态 σ_z ↔ J_i」精确对应 + 可观测预言。

**可观测预言（`exp_defect_kramers` + `exp_observer_count`）**：① 缺陷束缚态 = Kramers 对（{J,σ_z}=0 → T'²=-1，二重简并）；② 观察者数量 = 缺陷数 × 2（1 缺陷→2 对、2 缺陷→4 对）。**新预言**：「观察者」=「缺陷」=「Kramers 对」=「拓扑荷」，可数可测——「有多少观察者」从哲学变物理。**关键收敛**：观察 J = 时间反演 T'（门 2 内禀 Kramers），观察者 = Kramers 对。诚实边界：坐实「质量缺陷→束缚态 Kramers 对」，还差「拓扑缺陷（涡旋）→绕数→观察者」。

**拓扑缺陷（`exp_vortex_observer`）**：涡旋绕数 n → n 个 Kramers 对（n=1→±0.057 共 1 对、n=2→±0.103/±0.181 共 2 对；低能态数 2n）——数量关系坐实（观察者数 = 拓扑荷）；但低能态弥散（IPR 小），不严格局域（Dirac 半金属涡旋束缚态的已知物理）。**完整结论**：质量缺陷→指数局域观察者、拓扑缺陷→弥散低能态（Kramers 对数 = 绕数），「观察者=缺陷=Kramers对=拓扑荷」的数量关系坐实，局域性开隙缺陷严格、拓扑缺陷弥散。

## 三合一结构推导：光滑/质量/黎曼从尺度破缺长出（2026-10-18，2 脚本）

> 漏洞①（三合一是「识别」非「推导」）的破解。见 vault [[三合一结构推导：光滑质量黎曼从尺度破缺长出]]。

- **`exp_trinity_structure`**：sympy 坐实① 尺度破缺精确形式 $2-\delta_N=4\sin^2\frac{\pi}{2(N+1)}$（三角恒等式）；② 光滑二阶结构 $\Delta^2\lambda=-(2-\delta_N)\lambda$（Chebyshev 二阶 ODE，独立重推）。诚实边界：「质量=$2-\delta_N$」「伸缩子=$2-\delta_N$」是【识别】（命名），程序坐实不了「结构上长出」。
- **`exp_trinity_riemann`**：从 $g=e^{2\phi}\delta$ 独立算 Christoffel→Ricci，标量曲率 $R=-e^{-2\phi}[2(d-1)\nabla^2\phi+(d-1)(d-2)|\nabla\phi|^2]$，对照 Wald 附录 D **系数无错**（AGENTS「共形曲率系数错 2 倍」教训后的独立验证）。坐实「黎曼=伸缩子」的**结构等式**（$R=f[\phi]$），从「识别」升级成「结构等式」。
- **`exp_trinity_defect_angle`**：圆锥除顶点外 R=0（独立算）；**角亏强度 2(1−α)（几何角缺失）≠ 尺度破缺 2−δ_N（量子化最小刻度）**——两个不同东西，相等是【识别】。**结论：角亏论证堵不上「伸缩子=2−δ_N」——这是「排雷」（排除「用 Regge 角亏取代量子化截断」的错误分支），非「塌房」。
- **`exp_trinity_mass`**：走谱理论路——1D 离散 Dirac 算子 D（反对称差分）的最小|本征值|（能隙）² = $4\sin^2(\pi/(2(N+1)))$ = $2-\delta_N$（三角恒等式，sympy + 数值 N=16/64/128 全 true）。**坐实「能隙² = 尺度破缺 2−δ_N」（结构）**；「质量 = 能隙²」是【识别】（命名，⚠️ 约定问题：Dirac 物理质量 m=能隙/2，框架质量=能隙²）。
- **`exp_trinity_mass2`**：往前推一步——Dirac 质量 m = 能隙/2 = $\sin(\pi/(2(N+1)))$（数值），$m^2=(2-\delta_N)/4$（三角恒等式，sympy）。把「质量=能隙²」（命名，模糊）精确成「m²=尺度破缺/4」（三角恒等式，结构）。诚实边界：m²=(2−δ_N)/4 是代数恒等式（非物理推导），m=能隙/2 仍是 Dirac 约定的命名。
- **三合一状态**：光滑✅严格、黎曼=伸缩子✅结构等式、质量=尺度破缺✅结构（m²=(2−δ_N)/4）+识别（m=能隙/2）、伸缩子=$2-\delta_N$🔴识别（角亏≠尺度破缺）。**最终：三环结构 + 一环识别。**

## 严格证明分层（2026-09-25 修正）

- **数值验证**（numpy）：坐实，非证明；
- **符号验证**（sympy 恒等式/级数/极限/积分/函数方程解）：对可符号化的数学**就是严格证明**；
- **不可符号化**（算子范数、谱测度、泛函分析 sup）：**引用标准定理**（文献已有）或证明助手。

rigorous 脚本：`exp_step3_state_rho_rigorous`、`exp_step4_point_rigorous`、
`exp_step5_metric_rigorous`、`exp_theorem_A_rigorous`、`exp_theorem_C_rigorous`、
`exp_theorem_D_rigorous`、`exp_reference_citations`。

**唯一真开放问题 = 定理 B 非线性精确版**（弱场→全阶），其余全部严格闭合。

## 质量与 Tc 的最终收敛 + U=-1/K 元分析（2026-10-19，7 脚本）

> 从「推 Tc」一路推到「有量纲质量做不出」，收敛到「付费桥 2 = 从谱作用量分出径向（尺度）/角向（角度）」，再挖「破 V=0」和「挤出定量」都是负结果，最后做 U=-1/K 元分析（排除性验证 + 不新增预言）。完整见 vault [[质量与Tc的最终收敛：空间缩放缺失=付费桥2（含时间先后）]] + [[U=-1overK筛选判据的元分析（排除性验证+诚实边界）]] + [[00_对齐页_新会话先读]] 补五十八。

### 完整收敛链

```
推 Tc（多少 K）→ 尺度读出（无绝对尺度 ⟹ Λ 自由 ⟹ 有量纲出不来）
  → 单位是约定（BCS 有原子核质量 M、框架质量=频率比无量纲）
  → 质量=背景割裂能（2.0 Derrick 标度，有极小值）
  → 3.0 谱作用量单调（谱缩放均匀，无 Derrick 平衡）
  → 非均匀缩放（尺度×角度）给 Derrick 平衡 → 质量重新长出
  → 分出径向/角向 = 观察者-系统耦合 t_p（自由输入 + V=0 解耦）
  → 破 V=0 = 局域耦合内生（联合束缚态，但 t_p 无量纲）
  → 挤出定量 = 负（代进不了 E_rad/E_ang）
  → U=-1/K 元分析 = 排除性判据（不新增预言）
```

### 脚本清单

| 脚本 | 验证内容 | 类型 |
| --- | --- | --- |
| `exp_derrick_vs_spectral.py` | 2.0 Derrick 标度有平衡（d²E/dL²>0）vs 3.0 谱作用量单调（dS/dc<0）——谱缩放均匀无 Derrick 平衡 | 符号 |
| `exp_anisotropic_derrick.py` | 非均匀缩放（缩放径向 λ→Lλ 不缩放角向 θ）：径向梯度项 ~L⁻¹ + 角向梯度项 ~L¹ → Derrick 平衡 E_*=2√(E_rad E_ang) 非零 | 符号+数值 |
| `exp_radial_angular_split.py` | 观察者态模流频率 λ_mod 对数缩放（单调）vs 径向梯度 ∂_λ n 幂次缩放（L⁻¹，有平衡）；卡点 = 径向梯度需观察者-系统耦合 | 符号 |
| `exp_local_observer_coupling.py` | 破 V=0 第二步：两缺陷产生联合束缚态（E=0.3679）= 局域观察者之间 D 内生的耦合 t_p≠0 | 数值 |
| `exp_local_coupling_scan.py` | 联合束缚态能量随间距指数衰减 ξ·m≈11.76（依赖缺陷强度 V，数值巧合非结构） | 数值 |
| `exp_derrick_quantitative.py` | Derrick 平衡挤不出代际比：E_rad（λ_mod 只依赖 N）、E_ang（Casimir 固定）都不随「代」（S₃ 阶）变 → 质量起源 vs 质量分层是两机制 | 符号+数值 |
| `exp_U_minus_1overK_meta.py` | U=-1/K 元分析：① U=-1/K 符号推导（sympy）；② K<0（Peierls）；③ 费米面嵌套 ⟹ K 发散；④ 交错质量开隙 ⟹ \|K\| 暴跌 | 符号+数值 |

### 状态

- [x] **质量与 Tc 最终收敛 + U=-1/K 元分析（2026-10-19）**：**完整收敛**——有量纲 Tc/质量推不出 = 「无绝对尺度 ⟹ 有量纲是约定」（正确边界，不是缺陷）；付费桥 2 精确到「破 V=0 = 观察者-系统耦合 t_p 内生」；破 V=0 挖到底给「局域耦合内生（澄清）不是定量」；挤出定量负（质量起源 vs 分层两机制）；U=-1/K 元分析 = 排除性判据（复述已知 Peierls，不新增预言）。**产出 = 澄清 + 定位 + 候选机制 + 正结果，无新预言**。诚实边界：这一长串的价值是「把墙精确到底 + 澄清边界」，要新预言得回「无量纲比值」领地（207/seesaw/层级问题/暗能量/Uemura/λ_BCS=2π/U=-1/K）或攻桥 C（宇宙学）。


## 桥 C 探索：事件视界口径 + DESI 对照 + 时间/红移方向（2026-12-10/11，12 脚本）

### 背景与推导链

桥 C 探索的最终一批 + 用户「观察者 = 时间源头」方向的扩展。两条线：

**线 1：桥 C 口径清理（R = 事件视界钉死 + DESI 对照）**
1. 面积律暗能量 ρ_Λ = 2M_P²/R² 的 R 口径：哈勃半径 vs 事件视界；
2. R = 哈勃半径 ⟹ ρ_Λ = 2M_P²H² ⟹ Friedmann 给 H²(1−16π/3) = ... < 0 矛盾（16π 系数，ρ_Λ 系数太大无解）⟹ 哈勃口径被排除；
3. 层级问题的全息熵 N_ext = S^{1/4} 与 HDE（Li 2004）的「未来事件视界」熵 ⟹ R = 事件视界 R_h；
4. 事件视界的 w 演化（HDE 标准）：w = −1/3 − 2√Ω_Λ/(3c)，c = √(2/3)；
5. 与 DESI DR1（arXiv:2404.03002）对照：DESI 偏好 w₀>−1、w_a<0（偏离 ΛCDM 2.5-3.9σ），框架候选给 w₀<−1、w_a>0 方向 ⟹ **w 演化候选被 DESI 方向排斥**（被排斥的是「w 演化」候选，不是面积律暗能量本身）。

**线 2：时间 = 自指循环 + 红移候选（用户「观察者 = 时间源头」方向）**
1. 时间 = J 的自指循环（J²=−I ⟹ J⁴=I ⟹ e^{2πJ}=I，2π 周期，无需外部时间）；
2. D 的反自伴部分 Im(D) = −i·d_y·J（J = D 的反对称/虚部单位）⟹ i·Im(D) = d_y·J 是厄米 ⟹ 循环周期 = 2π/d_y = 2π/(r·sinθ)（关系强度 = r·sinθ）；
3. 时间膨胀 = 关系强度比（周期近/周期远）；
4. 红移候选：z = ω(近)/ω(远) − 1 = r(近)/r(远) − 1 ⟹ 框架候选 d = 1/r = 1+z（与宇宙学光度距离 d_L(z) 的线性差异）；
5. 同源/不同源判别：若红移与时间膨胀同源（频率比 = r 比）⟹ 与宇宙学 1+z 重合（无判别力）；若不同源（相位累积 e^z 或 sinθ 效应）⟹ 与 1+z 有可测差异（桥 C 判别结构候选）。

**线 3：观察者携带绝对尺度（用户直觉）**
- 观察者 = 质量 M ⟹ 史瓦西半径 Rs = 2GM/c²（观察者携带长度标度）；
- 关键结构（桥 C 笔记「实体化」）：Rs·λ_c = 4π l_p²（符号验证：Rs·λ_c 与 l_p 同量纲、与观察者质量无关）⟹ 观察者的「对偶基础点」= 普朗克长度——任何质量观察者的对偶基础点都是 l_p（观察者携带的绝对标尺 = 普朗克长度，是观察者自身的结构非外部参照系）。

### 脚本清单（12 个）

| 脚本 | 验证内容 | 层 |
| --- | --- | --- |
| exp_time_cycle.py | 时间 = 自指循环（J 的 2π 周期 vs D 反自伴部分 Im(D)=−i·d_y·J；循环周期 = 2π/关系强度） | 符号+数值 |
| exp_time_dilation.py | 时间膨胀 = 关系强度比（i·Im(D)=d_y·J 厄米 ⟹ e^{t·d_y·J} 周期 2π/d_y） | 符号+数值 |
| exp_redshift.py | 框架红移候选 d=1+z（频率 = 循环频率 = r·sinθ/2π ⟹ z = r 比 −1）vs 宇宙学 d_L(z) | 数值 |
| exp_dilation_redshift_source.py | 红移 vs 时间膨胀：同源 ⟹ 与 1+z 重合（无判别力）；不同源（相位累积 e^z / sinθ 效应）⟹ 有差异（桥 C 判别结构） | 数值 |
| exp_bridgeC_w_area_law.py | 桥 C 候选：面积律暗能量 w 精确值 + G 与 ρ_Λ 不同源的可证伪形式（w = −1/3 − 2√Ω_Λ/(3c)，对比 DESI w₀ 与 ΛCDM w=−1） | 数值 |
| exp_observer_shrink.py | 观察者收缩：N 随 a 演化（N∝a / N∝a² / λ_min∝a^{−k}）⟹ w(a) 偏离 ΛCDM 的大小 | 数值 |
| exp_bridgeC_horizon.py | 视界半径 R 定义：哈勃半径 ⟹ H²(1−16π/3)<0 矛盾；事件视界 ⟹ w = −1/3 − 2√Ω_Λ/(3c) 演化 | 数值 |
| exp_observer_planet.py | 观察者 = 质量：Rs·λ_c = 4π l_p² 符号验证（对偶基础点 = 普朗克长度，与质量无关的绝对标尺） | 符号 |
| exp_bridgeC_event_horizon.py | R = 未来事件视界口径清理（16π 矛盾排除哈勃 + HDE 全息熵 + w 演化 + 事件视界 vs 哈勃半径大小） | 数值 |
| exp_bridgeC_final_check.py | 口径 grep 清理 + DESI DR1 数据对照（w₀−w_a 方向被排斥 ⟹ 桥 C 判别力缺口回到原位：特征尺度 H₀ 内生未解决） | 查证 |
| exp_bridgeC_selfreference_formalization.py | 自指形式化（黑方体/大圆、KMS = 温度统一、c 的定义候选） | 数值 |
| exp_bridgeC_crossproduct_translation.py | 交叉积翻译（CLPW 与框架对照：E 条件期望、C 迹一致性、B 直积形式）v2 | 符号+数值 |

### 状态

- [x] **桥 C 探索 + 时间/红移方向（2026-12-10/11）**：**净结论**——R 口径钉死 = 事件视界（16π 矛盾排除哈勃）；w 演化候选被 DESI DR1 方向排斥（w_a 差 3.8σ）；桥 C 判别力缺口回到原位（特征尺度 H₀ 从观察者有限性内生，未解决）；时间 = 自指循环 + 时间膨胀 = 关系强度比（符号坐实）；红移候选 d=1+z 的同源/不同源判别 = 桥 C 判别结构候选；观察者 = 质量 ⟹ Rs·λ_c = 4π l_p²（对偶基础点 = 普朗克长度，绝对标尺候选）。**诚实定位**：时间/红移线是「候选 + 判别结构」，非硬货；Rs·λ_c = 4π l_p² 是符号验证的量纲结构（绝对标尺候选，非预言）。

## 双D自反尺度钥匙验证：c*≈34.31 精确化 + 绝对尺度墙收口 + 3Y 推导链（2026-12-11，20 脚本）

### 背景

对「双 D-D 自反尺度钥匙」推导记录（t_p·(N+1)² = 3π²√(5/7) ≈ 25.02）做完整程序验证，随后推进三条线（最小标定定理 / N 角色判决 / 比值审计）、绝对尺度墙本质拆解、结构约束比值预言化、以及「3Y 奇偶=手征」从识别到五环推导链的推进。完整推导与结论见 vault 笔记 [[双D自反尺度钥匙：谱匹配条件的程序验证（c≈34.31精确化）]] §一~§二十一。

### 推导链与关键结论

**A. 文档公式验证（符号全绿）**
- S₁ = 1/(4sin3α·sinα)、S₂ = −1/(4sin3α·sinα)+1/(4sin5α·sinα)（α=π/(2(N+1))）——从定义独立推导 + 数值采样；
- 小 α 展开：S₁→(N+1)²/(3π²)、S₂→−2(N+1)²/(15π²)、S₁−S₂→7(N+1)²/(15π²)、λ₁−λ₂→3π²/(N+1)²（limit 提取 −2 阶系数）；
- 谱匹配解 t_p²=45π⁴/(7(N+1)⁴) ⟹ t_p·(N+1)² = 3π²√(5/7) = 25.024。文档公式无错。

**B. 精确对角化修正：c* ≈ 34.3139 ≠ 25.02**
- H = diag(λ)+t_p·V 精确对角化，谱匹配条件两个精确化口径（差加倍 A / 比值偏离加倍 C）收敛到同一 c_∞ = 34.313944/34.31419（差 0.0007%，Richardson 外推）；
- 27% 差的原因：谱匹配自选 t_p 使微扰参数 p=c²/(9π⁴)≈1.34 = O(1)（边缘态共振区），二阶微扰不渐近精确，误差是普适 N 无关因子；
- c* 不是干净数（7π²/2 差 0.67%、11π 差 0.71%），是谱匹配条件的特有常数。

**C. 普适结构：t_p·N^γ = α·F(γ)**
- 纯幂律谱族 λ(s)=2−αs^γ：同形状族内 α 线性精确、N 无关精确（γ=1.5 四位小数不变）；
- F(γ) 依赖谱全局形状（Chebyshev F=3.477 vs 纯幂律 γ=2 F=0.980）——「绝对关系」常数是观察者谱形状的指纹。

**D. 负结果三连**
- 「λ̃₂/λ̃₁ 不依赖 N」字面条件在 t_p>0 无解（修正与偏离同向）；
- 8π 巧合精确层断开（34.31 vs 8π 差 36%）；
- c* 依赖 V 自由输入（最近邻 34.3 / 次近邻 237.7 / 指数衰减 38.4、19.6）。

**E. 三条推进线 + N_tp 独立验证**
- 线 1 最小标定定理：Q=Λ^k·f_Q(U)（Λ 唯一有量纲自由参数），量纲闭包 + 9 比值预言 vs 6 绝对数清单——判别力全在比值侧；
- 线 2 N 角色判决：N_tp 是第三角色（seesaw 交叉检验：m_ν=v²N_int²/2M_P=40.6 meV ✓，误用 N_tp 爆炸 53 量级），N_tp=√c*·S^{1/4} 定义候选；
- 线 3 比值审计：2 硬货 + 5 结构约束 + 4 候选 + 3 纯理论常数；
- N_tp 独立验证：Friedmann 交叉反推 x=6.48 vs 定义式 √c*=5.86（差 10.7% 在 S 的 π 约定内）⟹ 【弱支持】。

**F. 绝对尺度墙本质拆解**
- QCD 基准：维度嬗变也只内生比值（Λ_QCD/M_Z = e^{−2π/(b0α)}），绝对数靠实验锚定 ⟹ 「只能给比值」是所有理论共同结构；
- 墙不可翻（ρ=C/λ 公设下结构不可能），「解决」的正确形式 = 最小标定定理收口（1 个实验标定 + 内生比值 = 全部物理）。

**G. 结构约束比值预言化**
- 「3Y 奇偶=手征」：全 SM 45 费米子普查坐实；独有性坐实（反例 X_L(Y=±1/3) 保持 ΣY/ΣY³ ⟹ 非反常消除推论，是逐粒子约束）；可证伪判据：新费米子 3Y 奇偶≠手征 ⟹ 框架死，Y=0 费米子必须右手；
- 「S·ρ_Λ/M_P⁴=2」未升级：观测侧 2.716 差 36%，卡 S 约定（缺口 6）。

**H. 用户直觉验证：κ=8/3 生死判（盯数检查的完整案例）**
- 三次区分/断裂 S² 基本区域直觉：系数候选表 {2: 14.2%, 3: 5.1%, 8/3: 0.91%, e: 0.05%}——8/3 最优但后见；态密度 ∝ λ² 结构环节 4/5 前见（含 S² 壳层计数简并 2k 在 1.9-1 的独立使用）；
- f₂ 交叉检验判负：λ² 权重只在「λ=欧氏半径」球坐标成立，框架三处独立资产（1.25 步 7 乘积平凡丛、Connes 距离 |Δλ|、4D 载体热核 t^{-1/2}）一致支持乘积 ℝ⁺×S²（壳层态数 = 常数）⟹ **8/3 降级为拟合档，κ=2（λ_c）幸存**；
- 用户直觉净价值：识别「3 维空间几何」判别点 + 乘积几何获第三个证据 + 态密度 3 维化保留为开放问题。

**I. 反常消除结构链（关键补漏）**
- 四条反常消除条件 + 3Y 奇偶=手征 ⟹ **Y 值唯一确定到「上下互换」**（A=−3B、C=−6B 唯一，{D,E}={4B,−2B} 两解，解 2 = SM）；
- 两条交叉验证：上下互换剩余对称 ↔ 1.16「上下不对称需 GUT 层」（独立路径同一边界）；ν_R 三路互证（反常消除 + 3Y 偶⟹右手 + KO 维数 6）；
- 若框架推出 3Y 奇偶=手征 ⟹ SM 反常消除被框架结构编码（SM 给不出）。

**J. 3Y 推导链：从识别到五环（四环坐实）**
- 用户直觉（桥从颜色 3-循环长出）三理由全坐实：s 在 3-循环基下 diag(+1,−1,−1)、[s,P]=0（3=2⊕1 非 3 独立方向）；s^{1/3} 谱 {1, ζ₆, ζ₆}（s 的 180°÷3 色 = 每色 60° 步长）；步数 3Y × 步长 ζ₆ = e^{iπY} SM 全表 + Z₆³→Z₂；
- 模流态作用 ρ^{it}：t=1 给 s^{1/3}、t=3 给 s——(ρ^i)³=s 精确闭环（「模流走 3 步 = 尺度反演」，3=颜色数）；态作用（3 维）vs 共轭作用（9 维）诚实区分；
- 剩最后一环：ρ 颜色谱 {1, e^{π/3}, e^{π/3}} 是假设非推导（循环论证风险诚实标注）；60°=180°/3 vs 120°/2 同值机制未判。

### 脚本清单（20 个）

| 脚本 | 验证内容 | 层 |
| --- | --- | --- |
| exp_dd_scale_key_symbolic.py | 文档公式符号验证（Chebyshev 谱、S₁/S₂ 精确公式、小 α 展开、t_p 解） | 符号 |
| exp_dd_scale_key_nonperturbative.py | 精确对角化（口径 A/C 解 t_p，c(N) 收敛） | 数值 |
| exp_dd_scale_key_precision.py | 高精度外推 c_∞≈34.3139 + 常数识别 + 微扰参数 p≈1.34 | 数值 |
| exp_dd_scale_key_universality.py | 谱边缘普适性（t_p·N^γ=α·F(γ)）+ V 敏感性 + 光速锚定复核 | 数值 |
| exp_dd_scale_key_clarification.py | 比值 N 无关字面条件无解 + 两候选 t_p 矛盾 + F(γ) 表 | 数值 |
| exp_dd_scale_key_bridgeC.py | H∝1/R 三环合成链条（t_p=c*/N² × N=S^{1/4} × S=R²M_P² ⟹ ω=c*/R）+ 归一化敏感性 + √c* 反推 | 符号+数值 |
| exp_dd_scale_key_wall.py | QCD 维度嬗变基准 + 最小标定盘点 + 链条 N 混同裂缝检查 | 数值 |
| exp_dd_scale_key_mincal.py | 线 1 最小标定定理（量纲闭包 + 物理量清单 + 9 比值 vs 6 绝对数） | 符号+数值 |
| exp_dd_scale_key_Nbridge.py | 线 2 N 角色判决（三路 ω 对照 + seesaw 交叉检验 + λ_mod 交叉） | 数值 |
| exp_dd_scale_key_Ntpverify.py | N_tp 独立验证（Friedmann 交叉 x=6.48 vs √c*=5.86 + π 因子敏感性） | 数值 |
| exp_dd_scale_key_ratioaudit.py | 线 3 比值预言判别力审计（13 条三条件评分） | 整理 |
| exp_dd_scale_key_ratio_predictions.py | 3Y 奇偶=手征 普查 + 独有性反例 + S·ρ_Λ/M_P⁴=2 观测侧 | 数值+符号 |
| exp_dd_scale_key_threefold.py | 三次区分/断裂 S² 直觉验证（κ 候选表 + 基本区域 + ρ=C/λ 归一化） | 数值 |
| exp_dd_scale_key_density_states.py | 态密度 ∝ λ² 结构四环节（维数 2/λ_c³/∫dΩ=1/两个 2 区分） | 符号+数值 |
| exp_dd_scale_key_scrutiny.py | 8/3 严格审查（AGENTS 三问 + 多候选 p 值 + S² 壳层前见使用 + f₂ 交叉） | 数值 |
| exp_dd_scale_key_f2_crosscheck.py | f₂ 交叉检验判决（乘积 ℝ⁺×S² vs 球坐标：三处框架资产一致） | 符号+数值 |
| exp_dd_scale_key_anomaly_structure.py | 反常消除 + 3Y 奇偶=手征 ⟹ Y 唯一到上下互换 + ν_R 三路互证 | 符号 |
| exp_dd_scale_key_derivation_gap.py | 3Y 推导缺口测绘（组件 A-E 复核 + F/G/H 缺口形式化） | 符号+数值 |
| exp_dd_scale_key_3cycle_bridge.py | 用户直觉验证：s 在 3-循环基 diag(+1,−1,−1)、s^{1/3}={1,ζ₆,ζ₆}、步数表 | 数值 |
| exp_dd_scale_key_branch_argument.py | 分支选择本体论证（模流连续路径唯一化 ζ₆）+ 五环链状态 | 符号+数值 |
| exp_dd_scale_key_bridge_weld.py | 缺口一验证：模流态作用 ρ^{it}（t=3 给 s）闭环 + 态/共轭区分 + ρ 谱假设地位 | 数值 |

### 状态

- [x] **双D自反尺度钥匙验证（2026-12-11，20 脚本）**：**净结论**——① 文档公式全对（符号验证）；② 精确层修正 c*≈34.3139（≠ 二阶 25.02，27% 是普适 N 无关因子）；③ 普适结构 t_p·N^γ=α·F(γ) 坐实；④ 绝对尺度墙收口 = 最小标定定理（不可翻，与 QCD 同构的理论通例）；⑤ N 第三角色 N_tp 坐实（弱支持）；⑥ 8/3 盯数候选被 f₂ 交叉检验判负（κ=2 幸存）；⑦ 3Y 奇偶=手征 从识别推进到五环推导链（四环坐实：反常消除唯一性到上下互换 + ν_R 三路互证 + Z₆ 步长机制 + 模流态作用 t=3 给 s；一环假设：ρ 颜色谱）。**诚实定位**：c*/F(γ)/√c* 属纯理论常数档；3Y 奇偶=手征 是「SM 没有的排他约束」（真预言、可证伪、检验窗口远=等新费米子）；8/3 是「盯数候选被交叉检验判负」的标准案例（数死了、机制命题保留、框架几何获新证据）。

## 桥 C 收口 + 因果偏序组装 + 付费桥 2 最终 + 具身智能（2026-12-12，20 脚本）

### 背景与推导链

2026-12-11 深夜跨到 12-12 的四条线：桥 C 的最后卡点（π 消除 + 36% 张力归属）、因果偏序的最后组装（偏序公理 + 光锥 + Malament 对接）、付费桥 2 的最后一步（观察者选截面机制）、具身智能泛化判据的实证检验。

**线 1：π 消除 + 桥 C 严格交叉验证（`exp_bridgeC_pi_elimination` / `exp_bridgeC_rigorous_check` / `exp_continuous_observation` / `exp_bridgeC_sealing`）**
1. π 的进出图景：π 在「时间」（J 的 2π 循环 → 1 维量子化的 Chebyshev 单位圆），不在「空间」——无偏好（公设面②）⟹ 定理 1（模长相等）⟹ 角向步长 = 径向步长 ⟹ 方格计数 S=(R/L_P)² 无 π；圆计数 2π(R/L_P)² 预设圆心 = 偏好点。缺口 6 的「无 π」拿到第一性；
2. 用户常识质疑「观察是连续的，不是离散的 2」→ λ_c 含义澄清（`exp_continuous_observation`）；
3. 桥 C 封口盘点（`exp_bridgeC_sealing`）。

**线 2：因果偏序的最后组装（`exp_causal_order` / `exp_causal_order_crosscheck` / `exp_causal_order_commutativity_v2` / `exp_malament_reconstruction` / `exp_bridge2_coinmorphism`）**
1. Connes 距离的度量性 ⟹ 因果关系 (t₁,x₁) ≤ (t₂,x₂) ⟺ Δt ≥ d(x₁,x₂) 是偏序（自反/传递/反对称全成立，非手放）；
2. 光锥 r=t 从「1.3 观察者态路径的中间环节」升级为「因果偏序的边界定义」（Δt = d 的类光边界）；
3. 号差 −+++ 与偏序对应：类时（可比）⟺ 时间方向（负号）、类空（不可比）⟺ 空间方向（正号）；
4. Malament 重建（1+1 维）：光锥方向 ±(1,1) ⟹ g = g₀₀·diag(1,−1) 到共形因子（sympy 符号坐实）；框架对接：体积元 dλ·dΩ 固定共形因子 = 1，伸缩子 2−δ_N 补共形因子（三合一）⟹ 完整度规三环节全有框架对象；
5. 「类空 ⟺ 对易」框架版：link 算子对易 ⟺ 无公共端点（数值枚举 + 付费桥 2 精确指向）。

**线 3：付费桥 2 最后一步（`exp_bridge2_final` / `exp_bridge2_unity`）**
1. 三段式答案：① 理论推「截面族」（规范轨道 = 所有可能的 n(x)）；② 观察选「一个截面」= 无偏好 ⟹ 均匀采样（Haar 测度 = SO(3) 不变唯一）；③ 物理预言 = 「不变量」（Hopf 荷 Q 截面无关，|Q|=1/2）；
2. Born 弱命题 p=f(m̂·n̂) 与「观察选截面 = 均匀采样」是同一无偏好面② 的两个推论；
3. 用户直觉「外部与无外部的对立统一」形式化（`exp_bridge2_unity`）。

**线 4：桥 C 36% 张力归属 + λ_c 推导（`exp_bridgeC_attribution` / `exp_bridgeC_final_derivation` / `exp_lambda_c_derivation`）**
1. R 口径独立钉死 = 事件视界（16π 矛盾不依赖观测 2.716）；S 约定钉死（系数 1、无 4π/2π）为公设推论；κ 的 36% 差 = λ_c 的 N 依赖；
2. λ_c = (1+1/N)^N 统一两个观测：质量谱（一次区分 N=1）λ_c=2 ✓；宇宙学（连续观察 N=N_ext）λ_c=e ✓——「两个 λ_c」不是矛盾，是 N 依赖；
3. κ 预言 = e − λ_min = 2.7177 vs 观测 2.7156（差 0.077% ≪ 2% 观测误差）——36% 张力被「λ_c 是观察分辨率的函数」解决；
4. λ_c=2 的严格推导尝试：值数 2 是数学，「截断值 = 值数×单位模」是识别（AGENTS 三问① 对象同一性未严格化）——λ_c=2 精确是识别档，λ_c=(1+1/N)^N 是候选链。

**线 5：具身智能泛化判据 + 可学习性聚类（`exp_embodied_slope_test` / `exp_embodied_validation` / `exp_learnability_clustering` / `exp_event_subalgebra` / `exp_event_subalgebra_gaps`）**
1. 框架判据「泛化边界 R = N² × λ_min」（N = 有效区分多样性，非参数量非演示数；λ_min = 最小分辨单元）vs 实证数据（arXiv 2410.18647 等）：定性全部一致（幂律 ✓、多样性关键 ✓、N≠参数量 ✓、N≠演示数 ✓ 数据坐实）、定量未检验（斜率 2 需专门实验）；
2. 可学习性聚类 → N 的方法学原型（合成数据）：表面 4 域 → 3 个可区分维度类——「可学习性聚类定义 N」流程可行；
3. 事件 = 边子代数的三个剩余缺口（传递闭包 = 链乘积自动成立；光锥不等式大尺度违反 = 因果视界候选；边事件时间/空间映射）。

### 脚本清单（20 个）

| 脚本 | 验证内容 | 层 |
| --- | --- | --- |
| exp_bridgeC_pi_elimination.py | π 消除：π 在时间（J 的 2π 循环）vs 空间无偏好方格（无 π）——缺口 6 的 S 约定第一性 | 符号+数值 |
| exp_bridgeC_rigorous_check.py | 桥 C 预言候选的严格交叉验证（R 口径/S 约定/κ 三级钉死） | 数值 |
| exp_continuous_observation.py | 用户质疑「观察是连续的」→ λ_c 含义澄清（离散 2 = 区分，连续 = 极限） | 数值 |
| exp_bridgeC_sealing.py | 桥 C 封口尝试 + 最终盘点 | 整理 |
| exp_causal_order.py | 因果偏序最后组装：Connes 距离度量性 ⟹ 偏序公理全成立；光锥 r=t = 偏序边界；号差对应 | 符号 |
| exp_causal_order_crosscheck.py | 因果偏序组装的严格交叉验证 | 符号+数值 |
| exp_causal_order_commutativity_v2.py | 「类空 ⟺ 对易」方向 1 修正验证（无公共端点） | 数值 |
| exp_malament_reconstruction.py | Malament 重建：光锥 → 度规到共形因子（1+1 维符号坐实）+ 框架三环节对接 | 符号 |
| exp_bridge2_coinmorphism.py | 付费桥 2 卡点白话化 + 「位置与方向共涌现」候选验证 | 符号+数值 |
| exp_embodied_slope_test.py | 具身智能泛化判据的公开数据检验（arXiv 2410.18647） | 数值 |
| exp_event_subalgebra.py | 「事件 = 子代数」候选构造（用户批评：因果偏序缺「事件」定义） | 符号 |
| exp_bridgeC_attribution.py | 36% 差的归属钉死（R 口径 → S 约定 → κ 的 λ_c N 依赖三级） | 符号+数值 |
| exp_event_subalgebra_gaps.py | 事件 = 边子代数的三个剩余缺口（传递闭包/光锥不等式/时间空间映射） | 符号+数值 |
| exp_embodied_validation.py | 框架判据 R = N²×λ_min vs 具身智能实证（定性全一致、定量待验） | 数值 |
| exp_lambda_c_derivation.py | λ_c=2 严格推导尝试（值数 2 数学 vs 截断值 2 识别）+ λ_c 用法牵动表 | 符号+数值 |
| exp_bridgeC_final_derivation.py | λ_c=(1+1/N)^N 统一两个观测 + κ 预言 = e−λ_min（0.077% 命中） | 数值 |
| exp_causal_order_commutativity.py | 「类空 ⟺ 对易」方向 1 验证 + 付费桥 2 精确指向 | 数值 |
| exp_learnability_clustering.py | 可学习性聚类 → N 的方法学原型（合成数据，4 域 → 3 类） | 数值 |
| exp_bridge2_unity.py | 付费桥 2 三个方向验证 + 「外部与无外部的对立统一」形式化 | 符号+数值 |
| exp_bridge2_final.py | 付费桥 2 最后一步：三段式答案（截面族/均匀采样/不变量）+ Q 符号统一标注 | 符号+数值 |

### 状态

- [x] **桥 C 收口 + 因果偏序组装 + 付费桥 2 最终 + 具身智能（2026-12-12，20 脚本）**：**净结论**——① π 消除：π 在时间不在空间（无偏好 ⟹ 角向=径向 ⟹ 方格无 π），缺口 6 的 S 约定拿到第一性；② 因果偏序：公理全从 Connes 距离度量性推出、光锥 r=t 升级为偏序边界定义、Malament 重建到共形因子（伸缩子 2−δ_N 补最后一环）——因果结构三环节（号差/模流/Connes 距离）全有框架对象；③ 付费桥 2 完整答案 = 三段式（理论推截面族 / 观察选截面 = Haar 均匀采样 / 物理 = 不变量 Q），Born 弱命题与均匀采样同源；④ 桥 C 36% 张力被 λ_c=(1+1/N)^N 的 N 依赖解决（κ 预言 0.077% 命中）；⑤ 具身智能判据定性全一致、定量待验（斜率 2 需专门实验）。**诚实定位**：κ 预言 0.077% 命中是「候选链 + 两个极限命中」，非独立推导（λ_c=(1+1/N)^N 的来源是识别）；具身智能判据是「定性一致 + 两个可检验定量预言」，非坐实；事件 = 边子代数仍有三个缺口（候选构造）。

## 2026-12-12 审计：30+ 处读法/数值/渲染硬伤修复

### 背景

对 12-10~12-12 三天的全部笔记与程序做硬伤审计（数学错误、笔记与代码矛盾、伪造数值、渲染损坏）。发现 30+ 处，全部修复。

### 修复清单（按严重程度）

**① 16π 矛盾的 G 约定错误（结论被架空级，传播到 4 处）**
- 旧推导「R=哈勃 ⟹ H²(1−16π/3)<0 矛盾」用了 G=1/M_P²（与框架 8πG=1/M_P² 差 8π 倍）；正确约定下 R=哈勃自洽无矛盾 ⟹ 「哈勃被排除 ⟹ R=事件视界钉死」的结论撤回；
- 连带：36% 差的归属从「全归 κ」降级为「主要归 κ（R 口径仍有选择自由度）」；R=事件视界的依据改为「HDE 全息熵对齐」（对齐选择，非排除）；
- 修复：`exp_bridgeC_attribution.py`、桥 C 笔记 §五·五、v15、对齐页补⑳。

**② Q 符号矛盾（3 处）**：α=½(dφ₁−cosψ dφ₂) 楔积直接积分 = +½，exp_hopf_nail 的 ε 缩并约定 = −½——统一标注「±½ 是取向约定，|Q|=1/2 才是框架结论」。修复：`exp_bridge2_final.py` 文件头 + 注释。

**③ 旧错误值残留（4+1 处）**：R=N²×λ_min 旧公式（`exp_embodied_validation.py`、`exp_bridge2_directionB.py`，已删改）；光锥旧解集 [0.43, 2.31]（`exp_event_subalgebra_gaps.py` 判决串，已改 [1,∞)）。

**④ 读法与数值矛盾（10+ 处）**：

| 文件 | 错误 | 已修 |
| --- | --- | --- |
| exp_bridgeC_horizon | H₀ 系数 1/√3 → √(2/3)；w 演化 −0.78 → −0.37 | ✓ |
| exp_lambda_c_derivation | λ_mod「+2.4%」→ −0.7%；质量谱「207→232」→ 207.6→200.0 | ✓ |
| exp_bridgeC_final_derivation / directionB | (1+1/N_ext)^{N_ext} 冒充 e（float64 实为 1.0） | ✓ |
| exp_observer_planet | docstring 4πl_p²（实为 2l_p²）、「=l_p」（实为 √2 l_p） | ✓ |
| exp_time_cycle | docstring 与结论互斥（周期 2π 固定 vs 2π/强度） | ✓ |
| exp_causal_order_commutativity | 硬编码「零反例」（实有 120 对共享头/尾端点也对易） | ✓ |
| 跨积翻译笔记 | Λ=6→12（实为 6→60）、「S=4ln N_ext」（应为 ln S=） | ✓ |
| exp_bridgeC_v15_probe | 读法 1.1·N_ext vs 代码 5.4（G 约定） | ✓ |

**⑤ 渲染损坏（5 处）**：桥 C 笔记 2 处（16π 公式开头 $H 丢失、λ_c 公式裸 LaTeX）、因果偏序 3 处（A_ij 裸 LaTeX、文件名残留 \、σ_t 公式）。

### 教训（写入 AGENTS.md 同款纪律）

根源是**落盘时手写数值/区间/结论，没有从程序输出直接复制**。修正后的纪律：**笔记里的数值必须来自程序的 `_last_run.json` 输出，不手写**。「符号验证 = 笔记 ↔ 代码自洽」抓不出这类错，必须逐条对照 `_last_run.json` 与笔记文本（本次审计方法）。

### 状态

- [x] **2026-12-12 审计修复**：30+ 处硬伤全部修复（1 处结论级撤回：16π 矛盾 → R 口径依据改为 HDE 对齐；1 处符号统一：Q=±½；3 处旧值残留；10+ 处读法/数值矛盾；5 处渲染）。净效果：桥 C 的「R=事件视界」结论强度降级（从「被排除的钉死」到「HDE 对齐的选择」），其余结论（κ 预言 0.077%、因果偏序组装、付费桥 2 三段式、具身智能定性一致）不受影响。

## 具身智能可学习性判据实验：Algorithm 1 真实数据验证 + R vs N 初检（2026-12-13，5 脚本）

### 背景

预印本 1.32-6《具身智能泛化的可学习性判据：方法学数据验证与检验路径》的检验路径第 3 步（图像数据原型）。「可学习性聚类定义 N」（Algorithm 1：两两域判别 acc ≤ τ 建边 + 连通分量）+「R 测量协议」（成功率 ≥ s* 的组合计数）。全程 CPU（预训练 ResNet18 冻结特征 + 逻辑回归）。

### 结果（五脚本）

**exp_pacs_prototype**：PACS（4 域 × 7 类，9991 图，HF `flwrlabs/pacs` 镜像）。两两判别 acc = 0.985/0.966/1.000/0.999/0.987/1.000（5 次划分均值）⟹ N=4（τ ∈ [0.60, 0.85] 全稳定）——与直觉一致（流程验证）；压缩不发生（域差异太大）。

**exp_pacs_sanity**：① 同分布两半判别 acc=0.486±0.027 ≈ 随机 ⟹ 算法不会乱拆；② photo vs art 每类单独判别 0.93–0.99 ⟹ 域判别学的是域风格不是类泄漏。

**exp_pacs_RvsN**：4 折固定评测空间（7 类）。R(0.6)=2.92/3.25/3.75（k=1/2/3），R(2)/R(1)@0.7=1.23（框架候选 4）——但评测空间 7 类太小，R 在 k=2 饱和，幂律区不可观察（「图像侧评测空间太小」的证据，非对框架候选的判决）。

**exp_cifar_domains**：CIFAR-10 × 8 变换域（原图 + 亮度/对比度/色相/轻噪/重噪/模糊/旋转）。① 压缩演示成功：τ=0.70 时 8→5（D0–D3 颜色簇合并）——「表面 8 域、可区分维度 5」首次数据演示；② R vs N（30 组合评测空间，无饱和）：簇数档位斜率 0.26（受簇数高估 N 伪影影响）。

**exp_cifar_effN**：三个检查。① 编码器全程固定（类比错位排除）；② 有效维度重排后斜率 ≈0 + **簇内冗余测试：颜色 1/2/3 档 cnt 全 = 20/30——「档位 ≠ 维度」（跨簇维度才有边际价值，簇内档位没有），可学习性聚类的簇结构被 R 测量独立印证**；③ cnt/cov/logit 斜率一致 ≈0（不是 R 定义问题）。

### 判决与脚本清单

**判决**：R ∝ N² 的图像侧检验**不可行**——PACS 撞评测空间饱和、CIFAR 撞多样性饱和（变换域多样性边际价值≈0，1 档颜色学到的低层不变性覆盖所有变换），与机器人操纵的物理交互多样性结构不同。幂律保持开放，检验场锁定机器人基准（正交物理交互多样性 + 大组合空间，如 2410.18647 的 dataset_idx 旋钮 + 真实机器人评估）。

**三个新发现（详见预印本 1.32-6 §六·七）**：① **「档位 ≠ 维度」**——簇内冗余测试：颜色 1/2/3 档 cnt 全 = 20/30，同维度多档零边际贡献、跨簇维度才有（可学习性聚类的簇结构被 R 测量独立印证）；② **两向饱和机制**——PACS 评测空间饱和 + CIFAR 多样性饱和，解释了「为什么图像侧测不了 R–N 幂律」；③ **档位冗余假说**（待验证）——2410.18647 的 gap∝X⁻⁰·⁶⁴ 持续下降可能混入档位冗余贡献；验证计划：公开数据集 `Fanqi-Lin/Processed-Task-Dataset` + Algorithm 1（32 对聚类，CPU 约 3–8 小时）——见 v15 第二层 I 项。

| 脚本 | 内容 | 层 |
| --- | --- | --- |
| exp_pacs_prototype.py | PACS Algorithm 1 验证（两两判别 + τ 聚类 → N=4） | 数值 |
| exp_pacs_sanity.py | 同分布不拆 + 类条件判别（排除类泄漏） | 数值 |
| exp_pacs_RvsN.py | 4 折固定评测空间 R vs N（7 类饱和证据） | 数值 |
| exp_cifar_domains.py | CIFAR 8 变换域：压缩演示 8→5 + R vs N（三样 R） | 数值 |
| exp_cifar_effN.py | 有效维度重排 + 簇内冗余测试（档位≠维度）+ logit 校验 | 数值 |

依赖：datasets / torchvision / scikit-learn（CPU）。数据源：HF `flwrlabs/pacs`、`uoft-cs/cifar10`（自动缓存）；特征缓存路径用环境变量 `HF_CACHE` / `FEAT_CACHE` 覆盖。

## C-1 系列：五环审计 + 内容唯一性 + 三代推导（2026-12-18，8 脚本）

> 承接「从 R 推出 D」五环闭合的九步严格化，执行 C-1 循环风险排查（N=96 降级、N=128 三锚）+ 味因子 8 续攻（一代内容枚举唯一性 + ρ 颜色谱最小绕数）+ 为什么三代 = S₃ 共轭类 + 体积元系数精确化。完整推导见 vault [[从R推出D：五环闭合（完整推导+程序坐实+缺口与开放线）]] §12.5–12.7。

### 关键结论

- **N=128 三锚**：框架链（3Z₂→7→2⁷）+ 质量双链反解（μ/e→128、τ/e→127）+ κ 弱一致；**N=96 降级为假设**（锚集合空，唯一数值支撑 2.76% 已作废）；
- **一代内容唯一**（`exp_C1_flavor_anomaly_enumeration`）：基本表示 6 型 × 多重数≤2 × 奇偶约束 × 五条反常方程 × 区分完备性 × 最小维度 ⟹ min dim=15 恰 2 解（SM 一代 + 电荷共轭）——无奇偶约束时是 2 维连续族，离散性完全来自框架约束；
- **为什么三代 = S₃ 共轭类**（`exp_C1_generation_S3_derivation`）：S₃ 类数=3、中心维数=3、基无关区分 ⟹ 区分单元=共轭类 ⟹ 三代——从候选结构推进为结构推论；
- **体积元系数**（`exp_C1_volume_element_coefficient`）：c_∞=1/π 精确、拼装恒等式 (1/2π)·2π²/(2π)³=1/(8π²)——框架圈图 = 标准 RG 系数，「差 15 倍」是未收敛伪差。

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_C1_N_anchors.py | N=128 三锚坐实 + N=96 零锚降级 | 数值+符号 |
| exp_C1_N96_structure.py | 96=3×2×2×8 四因子结构分解 + 96↔128 无结构桥（有理 Jones index 谱 {1,2,3} 不选 N） | 符号 |
| exp_C1_jones_tower_no_selection.py | Jones 塔闭合不选 N + 恒等式 4−δ_N²=λ_min(2+δ_N) | 符号 |
| exp_C1_flavor_anomaly_enumeration.py | 五条反常方程枚举：min dim=15 恰 2 解（SM + 共轭） | 符号 |
| exp_C1_rho_color_minimal_winding.py | e^{3ih}=s 的 9 分支最小绕数唯一解 h=diag(0,π/3,π/3) | 符号 |
| exp_C1_winding_axiom_translation.py | 「最小绕数」归位为公设「一次=不绕圈」词义 | 符号 |
| exp_C1_anomaly_index_parallel.py | 反常消除 ⟸ 无外部观察者（相位冗余/规范代数/Dirac 指数=0） | 符号+数值 |
| exp_C1_generation_S3_derivation.py | 为什么三代 = S₃ 共轭类（基无关区分） | 符号 |
| exp_C1_volume_element_coefficient.py | c_∞=1/π + 拼装恒等式 1/(8π²) | 符号+数值 |

## 翻转线：缺陷局域观察者（2026-12-19 凌晨，21 脚本）

> 第四次翻转「外部观察者 = 无外部里的局域缺陷结构」的落地执行——象数理三层（象=缺陷局域 Kramers 对、数=独立二分单位、理=二分递归）全链收口。完整推导见 vault [[翻转线：缺陷局域观察者（象数理三层·执行记录）]] + [[接口地图：核心公理层·局域观察者涌现层·EFT层（翻转版）]]。

### 关键结论

- **象**：缺陷绑出局域 Kramers 对，对上 J=±σ_y 精确（|⟨a|J|b⟩|=1.0）——「观察=一次有向区分」首次有局域载体（缺陷 qubit）；
- **数**：qubit 间重叠=0 精确、1 缺陷→2 qubit（独立二分单位）；
- **理**：后继 = 二分递归（k 独立副本→2^k），不是空间平移；
- **N=128 焊接**：缺陷 qubit 实测 Z₂ 单元 ×3 = 「7 二分→2⁷」的局域实物版；
- **U=0 精确**：键通道给局域 U=0（零模与海无谱重叠）+ U = μ_obs·Σ|ψ↑|²|ψ↓|²，干净对 O=0（手征子格分离=自由费米子的来源）；
- **Fock 载体**：真无的分裂 {|0⟩,|↑⟩,|↓⟩,|↑↓⟩} = Λ(ℂ²)，{J,Γ} = 局域 Fock 代数（CAR 0 误差）；
- **反常消除升级**：唯一反常自由手征方向 = 超荷（枚举背书）。

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_C1_diagonal_from_defect.py | 靶子 1：对角从缺陷局域化涌现（四判据，第一刀负结果） | 数值 |
| exp_C1_kramers_pair_site.py | 刀 2：质量翻转缺陷破 T′（对象修正教训） | 数值 |
| exp_C1_kramers_pair_site_v3.py | 刀 3：对称化缺陷（保 T′）+ 近零模同能量成对 | 数值 |
| exp_C1_kramers_pair_site_v4.py | 活口 ④：J 在对上 = ±σ_y 精确（观察者 qubit 存在） | 数值 |
| exp_C1_defect_count_number.py | 靶子 2：k 缺陷→2k qubit、重叠=0（可计数可分离） | 数值 |
| exp_C1_qubit_successor.py | 靶子 3：后继的空间实现（T_x^d，后判假目标） | 数值 |
| exp_C1_qubit_successor_v2.py | 靶子 3 运行 3：Wannier 局域基下 S 强非对角（正信号但身份未定） | 数值 |
| exp_C1_qubit_distinction_unit.py | 靶子 4：局域公设副本 {J=σ_y,Γ=σ_z,{J,Γ}=0} + 二分递归 2^k | 数值+符号 |
| exp_C1_weld_N128.py | 收口刀：7 二分算术焊接 N=128 组合核心 | 符号 |
| exp_C1_observer_ratios.py | 结构旋转 35.26°（四面体角）+ 29/128 候选（盯数记录不解读） | 数值+符号 |
| exp_C1_fock_from_split.py | Fock 代数：真无的分裂 + CAR/Γ=2n↑−1（0 误差） | 符号 |
| exp_C1_local_U_from_qubit.py | U 第一跑：Lindhard 通道局域 U=0（谱正交必然） | 数值 |
| exp_C1_rho_weighted_U.py | U 第二跑：ρ 光滑占据仍 U=0（结构性） | 数值 |
| exp_C1_U_scale_candidate.py | U 第三跑：尺度候选 μ_obs=Λ·λ_min^{1/2} | 数值 |
| exp_C1_U_overlap_precise.py | U 精确刀：O=Σ\|ψ↑\|²\|ψ↓\|²，干净对 O=0（手征子格分离） | 数值 |
| exp_C1_global_U1_enumeration.py | 反常消除升级：唯一反常自由手征方向=超荷（B−L 矢量） | 符号 |
| exp_C1_yukawa_hierarchy_candidates.py | 29.2 框架表达式候选（对数结构） | 符号 |
| exp_C1_yukawa_structure_derivation.py | 29.2 结构推导（三代模式候选） | 符号 |
| exp_C1_fano_orientation.py | 7=3+3+1 S₃ 轨道分解（fano 朝向） | 符号 |
| exp_C1_splitting_chain_closed.py | 29.2 七环链闭合（含用户裁决识别） | 符号 |

## 三代谱：Fock 质量算符 + 三大缺口 + 非巧合性收口（2026-12-19，32 脚本）

> 本批次 = 12-19 全天的三代谱主线：29.2 公式修正 → 识别压缩/消解 → 夸克谱组装 → Fock 质量算符（统一算符）→ 三大缺口（独立核算/U 幂次/统一算符）→ 非巧合性互补守恒律收口。完整分层（A/B/C/D/E 五档）见 vault [[翻转线：缺陷局域观察者（象数理三层·执行记录）]] §九分层总表。

### 核心结果（分层）

**A 档【坐实】**：Fock 代数（Λ(ℂ²)、N=diag(0,1,1,2)、U=diag(0,0,0,1)、S=diag(0,1,−1,0)）；S₃ 标准表示（D₃）；Λ²=符号表示（双占据的费米统计「−」= S₃ 符号表示，⟨χ,χ⟩=6 ⟹ 1/√6 = L² 归一化振幅）；互补投影 + 黄金比方程（2−φ=φ^{−2} ⟹ 质量²∝φ^{−2}、E=φ 互为负幂）；δ₄ 双重来源（S₃ 最大阶 3 ⟹ SU(2)_3 分母 5 = 4D 刀数分母 5）；(123)=(12)(23) ⟹ 代=(n−1) 次二分；29.2 链修正版 ln R(n)=ln R1+θ(n−2)(λ_mod−ln7)+θ(n−2)ln3；ε 总量链 ε₂/ε₁≈e^{λ_mod}。

**B 档【正推候选，全链坐实 + 谱命中为数值事实】**：**统一质量算符** M = e^{λ_mod·N+βU+γS}（β=−φ−½ln6 双占据代价、γ=0 轻子/γ_n=½ln R_n 夸克）——轻子谱 {1, 207.57, 3487.80} vs 观测 {1, 206.77, 3477.23}（0.39%/0.30%）；夸克谱 = ε±d（总量×劈裂），劈裂 e^{2γ}=R_n（R2=13.72、R3=41.15，0.58%）。U 幂次开关 = 投影指数展开恒等式（e^{βU}=(e^β)^U）。**非巧合性收口**：互补守恒律 4m²+E=2 + 黄金比实现 φ^{−2}+φ=2（两恒等式坐实），三个参数各落框架结构。

**C 档【反推候选，独立核算通过】**：链互锁 λ_mod=φ+½ln(1/λ_min)（0.04%）、截断闭合 λ_min^{1/2}·ln(λ_c/λ_min)·e^φ=1（0.23%，解 N=127.6）、层级 2⁷−φ/4（0.005%）——换路径重算 + PDG 精确值 + N 敏感度：数没错、命中稳健、非巧合性仍缺恒等式。

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_C1_29p2_recheck.py | 29.2 公式独立重算 + (n−1)Δ 笔误修正为 θ(n−2) | 数值 |
| exp_C1_orientation_total.py | 识别①压缩：Im(D)=−i·d_y·J、谱 ε±\|d\|、旋转不变、整体缩放 | 符号 |
| exp_C1_direction_purity.py | 方向纯净性：{Γ,J}=0 ⟹ 上下劈裂只来自 d_y（代数） | 符号 |
| exp_C1_anomaly_theta.py | 识别② θ 线手征路：指数=0 + arg det M=0 | 符号+数值 |
| exp_C1_theta_topology.py | θ 线拓扑路：Tr(D⁴) 钉 Φ=π ⟹ θ 无自由度 | 符号+数值 |
| exp_C1_U_mass_scaling.py | O(m) 扫描：非单调共振 ⟹ U≠0 ⟺ 缺陷杂交 | 数值 |
| exp_C1_spectrum_assembly.py | ε 链 + 夸克四质量组装（{m₀,R1} 两输入定四质量） | 数值 |
| exp_C1_lepton_step3.py | 16.8 正推扫描（全排除）+ R3 双候选（3R2 vs (N+1)/π） | 数值 |
| exp_C1_R3_dual_B.py | B 正推：R1=7/(3e^{δ₄}) 候选（0.03%） | 数值 |
| exp_C1_N4_spacetime.py | N=4=时空维读法（3D↔Hopf index 2 对齐） | 数值 |
| exp_C1_dimension_level.py | N=d 切刀读法（区分=二分=切刀 ⟹ 分母=d+1） | 数值 |
| exp_C1_nonperturbative_Ueff.py | 非微扰第一实例：U_eff(d) 2k_F 振荡+长程尾巴（负结果） | 数值 |
| exp_C1_16p8_candidates.py | 16.8 新候选 e^{λ_mod−φ}/√6（0.08%）+ ε₃=R3·π | 数值 |
| exp_C1_R1_formalization.py | R1 链 5 步拆解（缺口钉死在双对数等式） | 数值 |
| exp_C1_truncation_root.py | 截断归一化统一画面（第三代=λ_min^{−1/2}×群论因子） | 数值 |
| exp_C1_truncation_N_scan.py | 截断闭合条件 N 扫描（解 N=127.6） | 数值 |
| exp_C1_flux_generation.py | 三代通量模型（0/π/2π/3 通量能隙，判负） | 数值 |
| exp_C1_flux_diagnostic.py | 通量能隙尺寸诊断（有限尺寸伪影确认） | 数值 |
| exp_C1_sqrt6_origin.py | √6 来源判定：√\|S₃\|（e/π 族排除） | 数值 |
| exp_C1_generation_bisection.py | (123)=(12)(23) ⟹ 代=(n−1) 次二分 | 符号 |
| exp_C1_boundary_cost.py | δ₄ 双重来源 + SU(2)_3 量子维度 {1,φ,φ} | 符号+数值 |
| exp_C1_final_step.py | 扣 φ = 截断闭合条件（两链互锁） | 数值 |
| exp_C1_no_preference_normalization.py | 乘积=1 ⟸ 绕数定义 + 最小绕数原则 | 数值 |
| exp_C1_gap_fix.py | 层级 N = 2⁷−φ/4（0.005% 与解差） | 数值 |
| exp_C1_fock_mass_operator.py | Fock 质量算符 M=e^{λ_mod·N}(e^{−φ}/√6)^U（谱自动给三代） | 符号 |
| exp_C1_boltzmann_structure.py | Boltzmann 读法检验（配分函数 Z=√6 被否，L² 归一化坐实） | 数值 |
| exp_C1_sqrt6_connection.py | 互补投影坐实 + √6=等权叠加振幅接法 | 符号+数值 |
| exp_C1_double_occupation_S3.py | 双占据=Λ²(标准表示)=符号表示（五步显式） | 符号 |
| exp_C1_independent_audit.py | C 档独立核算（换路径+PDG+敏感度，数没错） | 数值 |
| exp_C1_U_power_form.py | U 幂次坐实（投影指数展开 + 指数族 + 加性） | 符号 |
| exp_C1_unified_mass_operator.py | 统一算符 M=e^{λ_mod·N+βU+γS}（轻子 γ=0/夸克 γ_n） | 符号+数值 |
| exp_C1_noncoincidence_closure.py | 非巧合性收口：互补守恒律 4m²+E=2 + φ^{−2}+φ=2 | 符号 |

### 状态

- [x] **三代谱主线（2026-12-19）**：29.2 公式笔误修正（(n−1)Δ→θ(n−2)）；识别①完全消解（{Γ,J}=0 代数）、识别②双路坐实（θ 线）；夸克谱组装（ε+R 链）；**统一质量算符 M=e^{λ_mod·N+βU+γS} 立住**（三生成元、β 显式、γ_n 由 29.2 链、谱命中 0.30/0.39/0.58%）；U 幂次形式坐实（投影展开）；非巧合性收口（互补守恒律 + 黄金比实现两恒等式）。三大缺口（独立核算/U 幂次/统一算符）全部完成，剩余 = 「E=[2]_q 为什么是能量」读法档 + γ_n 的「为什么」（=29.2 链同一问题）。见 vault [[翻转线：缺陷局域观察者（象数理三层·执行记录）]] §九。

## 破 T′ 扇区 + U 公式第一性修正（2026-12-19 终，8 脚本）

> 用户两次直觉驱动的动力学墙翻转：「无存在之无偏好」（公设不预设 T′，保 T′ 与破 T′ 两扇区对立统一）+「U 公式本身可能不对，不是继续数值扫描」。结果：动力学墙从「T′ 对称性排除（死路）」→「半个扇区测绘 + 破 T′ 扇区活入口 + U 第一性量级 0.29W（Mott 同量级）」。见 vault [[翻转线：缺陷局域观察者（象数理三层·执行记录）]] + [[预印本1.34/非微扰计算框架]] §五。

### 关键结论链

1. **破 T′ 扇区稳定内生局域双占据**（`exp_C1_breakT_sector_v2`）：两束缚态间同点双占据重叠 O_ab=Σ|ψ_a|²|ψ_b|²——保 T′ 只在 m≈1 共振非零（0.023），**破 T′ 全 m 范围稳定非零（0.018–0.022）**，束缚态手征持续混合（|⟨Γ⟩|≈0.1–0.4）。v1 教训：单态手征分量分解 O=0 平凡（Γ 分量分居两子格）。
2. **非单调双机制**（`exp_C1_breakT_scan`）：t 扫描 V(t)=V+t·JVJᵀ——O 两端大中间小：t=0 单态手征混合（0.019）、t=0.25–0.75 干净化谷（对称化杀混合）、t=1 成键/反键共振杂化（0.023）。
3. **旧公式量级边界**（`exp_C1_breakT_calibration`/`exp_C1_breakT_density`）：U=μ_obs·O 给 U/W~5×10⁻⁴（O(m) 非单调 m=2 最优 0.120）；多缺陷不放大（k=8 时 2×10⁻⁶，束缚态成带 ⟹ 稀释）。
4. **U 公式第一性修正**（`exp_C1_U_first_principles`）：旧公式拿错能量标度（μ_obs=能隙~1/N 非相互作用能）⟹ **U = E = φ（模式容量）**——互补守恒律 4m²+E=2 的容量半边 + 黄金比方程 N=4 + SU(2)_3 量子维度——**U/W = φ/(4√2) = 0.286，比旧 4×10⁻⁴ 大 664 倍，Mott 判据同量级**。三处自洽：三代谱 β=−φ、互补守恒律（质量小⟺相互作用大）、U>0 排斥符号。
5. **中微子 40.7 口径**（`exp_C1_neutrino_status`）：m_ν=40–50 meV（N 选择带 128/127.6/142），代际比 207 标候选+张力 12.6 倍。

### 脚本清单（8 个）

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_C1_breakT_sector.py | v1：单态手征分量 O=0 平凡（对象教训） | 数值 |
| exp_C1_breakT_sector_v2.py | 破 T′ 扇区 O 稳定非零（0.018–0.022）vs 保 T′ 共振 | 数值 |
| exp_C1_breakT_scan.py | t 扫描非单调双机制 + 干净化谷 | 数值 |
| exp_C1_breakT_calibration.py | O 标定：U=μ_obs·O 的 U/W~5e-4（旧公式） | 数值 |
| exp_C1_breakT_density.py | 多缺陷扫描：不放大（k=8 时 2e-6） | 数值 |
| exp_C1_U_first_principles.py | U 公式第一性修正：U=φ、U/W=0.286（664 倍升） | 符号+数值 |
| exp_C1_breakT_crosscheck.py | 本条线全部关键数值交叉验证（15/15 通过） | 数值 |
| exp_C1_neutrino_status.py | 中微子 40.7 现状核算（40–50 meV 带） | 数值 |

### 状态

- [x] **破 T′ 扇区 + U 第一性修正（2026-12-19 终）**：动力学墙完整地图 = 保 T′ 排除（T′ 非局域）+ 破 T′ 开放（局域双占据稳定）+ U=φ（0.29W，Mott 同量级）+ O(1) 系数待钉（φ/φ/2/2φ）。交叉验证 15/15。D 篇预印本（非微扰计算框架）已同步（摘要/§二/§四/§五/§六）。收口：此线不再硬推，剩余方向明确列作后续（O(1) 系数第一性钉死 / Λ 标定后的实验对照）。

## 具身智能三判据方向验证 + 1.35 脚本入库（2026-12-20，8 迁移 + 3 路径修正）

### 背景

2026-12-20 轮次：预印本 1.35 三篇成文 + 具身智能三篇判据笔记（N 精确化 / 完整类空 / 因果方向检测）。核查发现 8 个 validate 脚本与 Tübingen/CIFAR 数据此前留在 `Temp\opencode`，已全部迁移入库并回归验证（全部 PASS，笔记数值逐项复现）。

### 脚本清单（12-20 轮，已全部回归验证）

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_embodied_N_precision.py | N 精确化：区分=二分=切刀、N 刀 N+1 段、层级≠状态数、唯一性（数学推导） | 符号 |
| exp_embodied_N_precision_real.py | CIFAR 8 变换域真实数据：两两判别 + 聚类（τ=0.7 时 N=5 << 2⁸=256，连续段全 True） | 数值 |
| exp_embodied_complete_spacelike.py | 完整类空：最小类空 900/900 零反例 + 光锥判据 + 因果剪枝 | 符号 |
| validate_complete_spacelike.py | 真实数据：负熵差异区分因果 vs 独立 76.85%，负熵差异 vs MI ρ=−0.431 | 数值 |
| exp_causal_direction_detection.py | 因果方向 = 尺度递减（\|log x\|≤\|x−1\| ⟺ x≥1，Jacobian 1/λ） | 符号 |
| validate_causal_direction.py | 初版：σ 59.18%（58/98） | 数值 |
| validate_causal_direction2.py | 多操作化：Gini 66.33%、IQR 64.29%、组合1 63.27% | 数值 |
| validate_causal_direction3.py | 组合判据：多判据投票 56.12%（不过天花板） | 数值 |
| validate_causal_direction4.py | 负熵 bin 扫描：bin=30 69.39%、bin=100 70.41% | 数值 |
| validate_causal_direction5.py | k-NN 负熵：k=12 64.29%；kNN+直方图组合 58.16% | 数值 |
| validate_causal_direction6.py | Hyvärinen 54.08%、偏度² 46.94%、峰度² 60.20% | 数值 |
| validate_causal_direction_timeseries.py | 时序子集：自相关时间 τ 66.67%（8/12） | 数值 |
| exp_introspection_trace_unique 等 | 1.35「从 D 到 R」全链脚本（迹态唯一/模流/基变换/总质量/史瓦西/R² 修正） | 符号 |
| exp_C1_flavor_anomaly_enumeration 等 | 1.35「内容唯一性」全链脚本（五方程枚举 min dim=15 恰 2 解） | 符号 |

### 数据并库

- `experiments/tuebingen_pairs/`：Tübingen CEPs 108 对（README + pair 文件），脚本默认读同目录，环境变量 `TUEBINGEN_PAIRS_DIR` 可覆盖；
- `experiments/cifar_domains/`：CIFAR 8 变换域 ResNet18 特征缓存（F_*.npy）+ HF 数据集缓存，环境变量 `FEAT_CACHE` 可覆盖（`exp_cifar_domains` / `exp_cifar_effN` / `exp_embodied_N_precision_real` 共用）；
- `experiments/pacs_feat/` + `experiments/pacs_hf/`：PACS 4 域特征缓存 + HF 数据集缓存（预印本 1.32-6 §六·六），环境变量 `FEAT_CACHE` / `HF_CACHE` 可覆盖（`exp_pacs_prototype` / `exp_pacs_sanity` / `exp_pacs_RvsN` 共用，2026-12-20 从 Temp 迁入并修掉硬编码路径）；
- `verify_135.py` / `verify_135b.py` / `verify_schwarzschild.py` / `verify_J.py`：1.35 预印本独立交叉验证脚本（J=iσ_y=−T_xT_y、模流对易子、迹态唯一零空间、反常方程、R² 1/24、史瓦西、Kerr |J|rms=√(3N/4)≈6.9），从 Temp 迁入（verify_135 修复 `sp.Eq(0,0)→True` 的 sympy 求值 bug，加 `evaluate=False`）。

### 状态

- [x] **2026-12-20 脚本迁移 + 回归**：8 个 validate 脚本 + 4 个 verify 脚本从 Temp 迁入并修掉硬编码路径（改为脚本同目录解析 + 环境变量覆盖）；PACS/CIFAR/Tübingen 数据并库；三篇笔记数值全部复现（因果方向 Gini 66.33%/负熵 69.39%、时序 66.67%；完整类空 76.85%/ρ=−0.431；N 精确化 CIFAR N=5）；1.32-6 PACS 原型复现（6 域对 acc 全对、N=4、sanity 0.486±0.027 与 0.93–0.994），并修正预印本两处记录（最低对 0.970→0.966、类条件判别 0.93–0.99→0.93–0.994）；1.35 三篇预印本公式手算 + 交叉验证脚本 + 17 脚本全绿；因果方向笔记补记「组合判据」负结果（56.12%/58.16%，不过 IGCI 下限）。

## 具身智能四判据线的对照实验（2026-12-20 续，4 个新脚本）

### 背景

承接「待优化清单」五步：① common-cause/噪声中介对照、② 同数据 IGCI/ANM 基线 + ensemble、③ 时序 hold-out、④ 近域压缩演示、⑤ 笔记统计规范。四个实验全部执行，含多个诚实负结果。

### 新脚本清单

| 脚本 | 内容 | 关键结果 |
| --- | --- | --- |
| validate_spacelike_controls.py | 完整类空对照：common-cause 对 + 噪声中介机制 + AUC/CV | common-cause 对 48.5% 被划「因果」（判据分不开共同原因）；噪声中介被否（扫 σ ρ≈0）；f 形状变异跨对 ρ=−0.678 复现；AUC 0.759、5 折 CV 75.5%±2.5% |
| validate_causal_baselines.py | 同 98 对基线：斜率 IGCI + RF-ANM + 三方法 ensemble | 框架 69.39% > ANM-近似 62.24% > IGCI 55.21%；ensemble 66.33% < 单方法（互补未获支持） |
| validate_causal_timeseries_holdout.py | 时序 hold-out（CauseMe 下线降级为合成 bivariate AR） | A 类（慢因快果）100%、B 类（快因慢果）0%——τ 判据只测时间尺度差 |
| exp_officehome_nearpair.py | Office-Home Art vs Clipart 近域压缩演示（VLCS 无可用镜像） | 0.936±0.007 仍高度可分——真实近域压缩未演示（诚实负结果） |

### 数据并库（本轮新增）

- `experiments/officehome_hf/`（1.1 GB）+ `experiments/officehome_feat/`：Office-Home（flwrlabs/office-home）HF 缓存 + Art/Clipart 两域特征（Product/Real World 未提取）。

### 状态

- [x] **2026-12-20 对照实验五步**：四个实验全部执行并落盘；笔记同步——完整类空（新增 §五·五 对照实验，撤销「噪声强度中介」解读、补 common-cause 边界与 AUC/CV）；因果方向（同数据基线表 + 95% CI + 「接近 IGCI」说法修正为「简化基线之上」+ 互补性暂未获支持 + CauseMe 下线记录）；N 精确化/具身泛化判据（等价类链式语义精确化：连通分量 = 传递闭包、类内链式不可分非两两不可分）；1.32-6 预印本（新增 §六·八 近域压缩诚实负结果 + 复现材料补 exp_officehome_nearpair）。

## 主线 3：机器人档位冗余验证与三层冗余梯度（2026-12-20 续，5 脚本 + 双任务 zarr 数据）

### 背景

2410.18647 Pour Water 32 环境-对象对（UMI zarr：单 zarr 根 + episode_ends 边界 + 每帧一个 JPEG-XL chunk，3648 演示 / 1,109,412 帧）。相机帧层两两判别 496/496 全 ≈1.000——**背景/域指纹主导，帧级不适用**（按计划三结局标准判，不是「假说被排除」）；换运动学层后假说获**最强形式支持**。

### 脚本清单（5 个）

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_robotN_run.py | 下载（29.3 GB，Range 断点续传）/ 单 zarr 根探测（episode_ends 边界映射 32 对）/ 逐帧 JPEG-XL 解码 + ResNet18 特征 / 相机判别（判决逻辑已按计划修正） | 数值 |
| exp_robotN_motion.py | 动作层运动学判别：A 全运动 22 维 / B 纯速度+开合 4 维 / C 速度+旋转+开合 7 维 | 数值 |
| exp_robotN_robustness.py | 做实：3 采样 seed + τ 平台 + 演示级聚合 | 数值 |
| exp_robotN_multitask.py | fold_towel（8.55 GB 下载）多任务：任务内 N + 跨任务 acc 对照 | 数值 |
| exp_robotN_response.py | 响应层：盲中心裁剪 + 帧差运动描述子（13 维，外观无关） | 数值 |
| exp_robotN_tasks4.py | 四任务验证：arrange_mouse + unplug_charger 下载 / 任务内 N + 跨任务 6 对判别 | 数值 |

### 关键结果（三层冗余梯度）

| 层 | acc median | N | 读法 |
| --- | --- | --- | --- |
| 动作（速度+开合） | 0.530 | **1** | 全冗余：32 对 = 同一「倒水」动作 |
| 响应（运动描述子） | 0.851 | 主簇 29-30 + {23,24} 离群 | 半冗余：连续响应谱 |
| 外观（CNN） | 1.000 | 32 | 全可分：背景+对象指纹 |

- 做实：3 seed 全 median 0.530 / max ~0.70；τ 平台 N=1 恒于 [0.55, 0.85]；演示级聚合（120 点/对）仍 N=1（3 seed 中 2 个）；
- **四任务验证（收口动作 1）**：任务内 median 全部 ~随机水平、N(τ=0.7) 全 = 1（pour 0.530 / fold 0.563 / arrange 0.558 / unplug 0.571）；跨任务两两判别（4 任务 6 对，10×10 子集）median 0.579–0.716 全部高于任务内 0.53–0.57——「N 数的是可区分交互类型」方向坐实、幅度弱（瞬时运动学重叠）；弱版本（跨任务 > 任务内）坐实、强版本（跨任务高分可分）未坐实；
- **判决：档位冗余假说获支持（最强形式）**——「档位 ≠ 维度」从图像侧（CIFAR 8→5）推广到机器人侧（**32→1**）；2410.18647 的 X 数的是档位数、真实交互维度（动作层）=1。

### 数据

- `D:\OQG_data\robotN_work\`：pour_water 27.3 GiB + fold_towel 7.96 GiB + arrange_mouse 20.4 GiB + unplug_charger 8.75 GiB（四任务共 ~64.4 GiB）+ `SUMMARY.md`（判决摘要，三层结果全表）。

### 状态

- [x] **主线 3 执行 + 做实 + 三层收口 + 四任务验证（2026-12-20 终）**：假说获支持（四任务任务内全 N=1 + 跨任务 6 对弱版本坐实）；响应层主簇+{23,24} 离群如实记录；**收口动作 1 完成，实验侧无剩余缺口**。行业短文已并入预印本 1.35-4 §五（不单独发布）。全部落盘：[[具身智能收口总账（资产·判据·行业落地·终版）]] + [[具身智能判据四件套：从可学习性聚类到档位冗余的三层梯度（推导+数据全记录）]]。

## 桥 C 观察者层级重构三刀（2026-12-20，3 脚本）

### 背景

宇宙学卡点（H₀ 循环、κ 两个 N 桥）的根 = 观察者层级指派在视界层（空层级）——重构到局部引力层（地球/太阳/黑洞，DD 自反不适用、是不对称源耦合）。三刀探明（完整记录见 vault [[桥C观察者层级重构：局部引力层锚定（π32对偶）]]）：

### 脚本清单（3 个）

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_bridgeC_observer_levels.py | 第一刀黑洞层：λ_min·r_s = π^{3/2} = 5.56832800 精确对偶（4 质量档）+ 口径敏感性标度律 (ℓ_P/r_s)^{4p} | 数值 |
| exp_bridgeC_earth_anchor.py | 第二刀：地球锚 Λ=√(6π)M_P（平凡重述）+ Bekenstein 层级 + κ 层级链不承担桥（λ_c 在 N≲10³ 饱和 e）+ 观测 κ 反解 N≈60 | 数值 |
| exp_bridgeC_bound_levels.py | 第三刀：球形熵界口径 N=S_bound^{1/4} + 五系统统一对偶 π^{3/2} + 计数约定敏感性 | 数值 |

### 关键结果

- **全家族统一对偶**：观察者截断 × 系统特征尺度 = π^{3/2}ℓ_P² 对束缚系统/黑洞/视界三家族成立、质量无关——与框架已有对偶 √(R_s·λ_C)=√2·ℓ_P（康普顿家族）并列；
- **封口常数**：交叉质量 M\* = π^{3/4}/2 ≈ 1.18 M_P（ε=r_s 相交）；交比 ε/λ_C = π^{3/2}/2 ≈ 2.784；
- **κ 反解**：观测 κ=2.7156 在官方公式 κ=e−λ_min(N) 下反解 N≈59.7（候选 2.7177 对应 N≈129.2）；2026-2028 的 0.1% 精度给 δN≈±31——可 ~1σ 区分 N≈60 与 N→∞、排除不了 N≈128；
- **判决**：宏观黑洞熵/QNM 的 O(1) 修正判死（ε~ℓ_P²/r_s 幂次压制）；产出 = 一个结构不变量 + 锚问题完整地图（无新判别力，κ 反解是唯一可收紧的观测点）。

### 状态

- [x] **桥 C 观察者层级重构三刀收口（2026-12-20）**：三条子路线（黑洞修正/锚/层级链）全部判明，线不再投入推导（再推 = 盯数）；剩余唯一动作 = 等 2026-2028 κ 观测。已落盘预印本 1.35-5。

## 补充脚本与结果（对照实验五步的后续，2026-12-20）

| 脚本 | 内容 | 关键结果 |
| --- | --- | --- |
| validate_spacelike_2d_gating.py | 二维判据（负熵差异, MI）+ 置信度门控 | 因果 vs 共同原因二分类 **81.11%**（单维 48.5%）；三分类 81.33%；门控 **79.66%**（59/98 出票，弃权 40% 换 10 点） |
| exp_N_stability.py | N 精确化收尾：τ 平台 + 判别器容量稳定性 | τ∈[0.65,0.80] 恒 N=5；线性 LR/64-MLP/256-MLP 全部 N=5 同聚类结构（「N 是数据内禀性质」弱证） |

## N 演化方程推导尝试 + 量纲锚三层 no-go（2026-12-20，3 脚本）

### 背景

从「无之无绝对尺度在观察下分裂成有/无两支」出发，尝试逼出「观察者层级 N 的演化方程」（量纲锚缺口的动态版）。完整记录见 vault [[N的演化方程推导尝试（守恒与规范自由度）]]。

### 脚本清单（3 个）

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_N_dynamics.py | 模流保谱（N 守恒）+ 切割唯一 + κ 层级链轨迹 + 三个区分速率 ansätze | 数值 |
| exp_selfref_cut_fixedpoint.py | 自指切割不动点三条件：对偶自洽窗 / 康普顿不动点 / 同质性 no-go | 数值 |
| exp_threeD_selfref_scale.py | 三 D 自反三读法：双层级直耦（α 扫）/ 三观察者链 / 三家族对偶——修复 N 混同桥的救援尝试 | 数值 |

### 关键结果

- **严格**：单观察者内 N 守恒（模流保谱 1e-15 + 切割唯一 ⟹ N 无自身动力学）；锚 = 模流时间原点 = 规范自由度；
- **自指切割不动点判到底：产比值、不产锚**——对偶自洽窗 N\*≈3.81（新绝对无量纲数）、康普顿不动点 M\*/M_P=1/√2、同质性 no-go（不动点方程尺度协变 ⟹ 解集是射线）；三个自然速率 ansätze 全不给 N≈60 吸引子；
- **量纲锚三层 no-go 闭环**（静态最小标定 / 动态 N 守恒 / 不动点产比值）⟹ 锚不可内生、相对测量是唯一出口；**N 混同桥判负**（三角色分离 seesaw 交叉验证 + t_p=c\*/N² 单 N 形式 + 无积累机制；三D自反三读法全判负后坐实）；锚的最终形态 = 最小标定定理 + 四条外部接口（G_N→Λ / ℓ_P 身份 / 双观察者相对测量 / κ 反解 N≈60）。

### 状态

- [x] **量纲锚问题彻底闭环（2026-12-20）**：三层 no-go + 相对测量坐实 + N 混同判负；H∝1/R 链条降级为纯代数巧合记录（标度同形保留）；桥 C 宇宙学侧回到 κ 反解 N≈60 为唯一观测点。

## A 唯一性推导尝试：公设 → Connes 公理 → 分类定理（2026-12-20，4 脚本）

### 背景

把公设翻译成 Connes 谱三元组公理（实在性 + 一阶条件 + KO 维数 6），引用分类定理 ⟹ A=ℂ⊕ℍ⊕M₃ 从公设推出、不再靠枚举约束。完整记录见 vault [[A唯一性推导尝试：公设到Connes公理到分类定理]]。

### 脚本清单（4 个）

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_algebraA_connes.py | 一阶条件 ⟹ Yukawa 三色平权（M_u·(I₂⊗m)=m·M_u 推导链 + 数值坐实 0 vs 9.41 违规） | 数值 |
| exp_algebraA_KO.py | KO 维数符号表：Kramers T′ 给 KO 2（J²=−1）、SM 需 KO 6（J²=+1）⟹ T′≠J | 符号 |
| exp_algebraA_charge_conjugation.py | **断裂 ⟹ 电荷共轭 C 推导**：加倍空间交换-共轭，C²=+1/[C,D]=0/Cγ=−γC 三项全自动（=KO6 符号，数值 True/True/True） | 数值+符号 |
| exp_algebraA_distinction_completeness.py | 区分完备性 → A=ℂ⊕ℍ⊕M₃ 五环迁移：二分→ℍ 块 / 两 Z₂→S₃→su(3) / 完备性逐环 + 缺块违规三例 | 数值+符号 |

### 关键结果

- **翻译表六成分五闭合**：自反性⟹D 厄米（直译）、**断裂⟹电荷共轭 C（推导，非手放）**、Kramers⟹T′（KO2 坐实，T′≠C）、一阶条件⟹三色平权（数值坐实）、KO6⟹ν_R；
- **唯一真缺口 = A 本身（ℂ⊕ℍ⊕M₃）的公设来源**——实在性 [a,JbJ⁻¹]=0 的 A 侧面（无外部观察者 ⟹ 左右独立）未推；下一步唯一一刀：实在性 ⟸ 无外部观察者 → 引用 Connes 分类定理（Connes 2006 / CCM 2007）→ A 唯一性闭环；
- 与框架自推导对照：1.9 已给 su(3)=S₃、1.3 已给一阶条件负结果——分类定理路线补的是「ℍ 因子 + 组合唯一性」。

### 状态

- [ ] **剩唯一一刀（2026-12-20）**：实在性 ⟸ 无外部观察者（A 侧面）推导；闭环后检查反常消除（墙 2）是否自动跟随。五面墙里唯一「已推到只剩最后一刀」的。

## 新预印本（2026-12-20，vault `量子潮水理论/3.0/预印本1.35/`）

- **1.35-4 具身智能判据四件套：从可学习性聚类到档位冗余的三层梯度（推导+数据全记录）**——四个判据完整推导（光锥证明、Jacobian 四步、迹态唯一两情形、最小类空四情形）+ 全部实验数据（28 脚本；§五已吸收「行业短文」全部内容：问题叙事/gap 幂律/三层特征公式/弱强版本判据/工程含义 3 条，行业短文不单独发布）；
- **1.35-5 桥C观察者层级重构：观察者截断与视界的对偶（三刀全记录）**——π^{3/2} 对偶全推导 + κ 反解 + 封口常数（3 脚本）。
- 1.35 批次至此 5 篇（迹态唯一性 / 付费桥2破解 / 内容唯一性 / 具身智能四件套 / 桥C三刀）。

## 2026-12-22 动力学缺口整轮：U 涌现链闭合（9 脚本，预印本 1.36）

**结论**：付费桥 2 破解复查（site 对角判定未翻、V=0 解耦反转）→ Fierz 揭示 U 不缺（键序四费米子精确含 dimer 双占据，与 Hubbard U 矩阵逐元相等）→ d→0 由低能投影（=断裂=手征）+ 观察者粗粒化（「看得粗才能广」）→ K 强度性内生 U_QQ≈2 → 精确 β(dimer)=0 单圈 → Stoner 失稳（近临界）→ 51.3 两锚结构。

**脚本**：`exp_bridge2_dynamics_recheck`（第一环：R(θ) site 对角全 0、‖J_global+iT_xT_y‖=8√2、磁 Bloch 基块对角、模流耦合对角 0）/ `exp_bridge2_siteU_fierz`（第二环：泡利 n²=n、Fierz 恒等式、Hubbard 逐元相等、[logρ,n] 对角 0）/ `exp_bridge2_d0_candidates`（第三环：零模 4 个 + P_A+P_B=I + trΓ=0、静态极化 Π(q)∝q）/ `exp_bridge2_coarse_broad`（观察者对应：范围=(N−1)×分辨率、λ=Λ/|ε|、16 胞 A/B 权重相等、ln207=λ_mod）/ `exp_bridge2_U_running_v2`（χ(Q)∝N、K 强度性）/ `exp_bridge2_dynamics_status`（U_QQ 完整通道、Π(Q,ω) 结构）/ `exp_bridge2_beta_exact`（P_A P_B 恒等式、无对数验证、U_c(MF) vs U_QQ）/ `exp_bridge2_mu_directions`（能隙方程 m(U)、QCD/QED 匹配标度）/ `exp_bridge2_final_checks`（热力学趋势 L=8/12/16、失稳图案 k=(0,π) 列状）。

成文：预印本 1.36（vault `量子潮水理论/3.0/预印本1.36/`）+ 工作笔记 [[付费桥2破解后动力学缺口复查：site对角判定未翻，V=0解耦已反转]]。

## 2026-12-22/24 高温超导材料对接：U 判据机与 λ=2/π（25 刀，预印本 1.37）

**结论**：U 判据机（U_QQ 从键序刚度内生 + U_c 从自由能推导，四级梯度 0.37/0.49/0.87/>1，10 实验锚点 + AV₃Sb₅ 双峰结构级命中）+ 排斥-吸引同源三层闭合（气泡层 Π_pair=χ_percell/2 恒等 + 耦合层 U_QQ≡Hubbard U（Fierz 推论）+ 吸引 J=U_QQ²χ≈500 meV 交换符号）+ 破简并定量 μ_c≈0.29t（η→0 外推）+ 判据机两扩展（多轨道 Dalal、χ(Q) 通道）+ CDW SoD 态定性复现（第 7 簇轨道隔离 60-270 meV）+ λ=2/π 证否记录。

**脚本（20）**：
- 判据机七类格点：`exp_material_graphene` / `exp_material_variants` / `exp_material_kagome` / `exp_material_silicene` / `exp_material_lieb` / `exp_material_square` / `exp_material_ordering`（四级梯度 + 锚点 + 数值级对照）；
- 数据库：`exp_supercon_stats`（分族画像 26,879 条）/ `exp_kagome_family`（kagome 扩充 20 条）/ `exp_av3sb5_family`（AV₃Sb₅ 双峰 78 条）——数据在 `data/supercon/`；
- 两通道 + 审计：`exp_two_channel_criterion`（十三刀两通道）/ `exp_pairing_U_endogenous`（⚠️ 十五刀原构造已作废）/ `exp_audit_pairing_fierz`（L=2）+ `exp_audit_pairing_fierz_L4`（显式 Fock 空间 Fierz 顶点：正定无吸引）；
- 破简并：`exp_doping_channel_winner`（十四刀原版）+ `exp_doping_channel_winner_L`（大 L 定量，L=8~32，η 正则化）+ `exp_doping_crossover`（交叉点 η→0 外推 μ_c≈0.29t）；
- 三角 CDW 族 + 扩展：`exp_material_triangular_cd`（t′ 扫描 + 数值级两边界）/ `exp_material_multiorbital_tas2`（Dalal 三轨道+SOC）/ `exp_material_chi_Q`（χ(Q) 通道，3×3 嵌套）/ `exp_material_sod_cdw`（CDW SoD 簇，定性复现）；
- 吸引侧 U 内生：`exp_attraction_endogenous`（J=U_QQ²χ≈500 meV、λ_d=5.04）+ `exp_attraction_formal`（严格版检验，对象澄清）；
- 墙 5a + 工具化：`exp_cdw_phase_exact`（精确对角化 + 交错场磁化率）+ `exp_material_library`（TB 参数库 ↔ 判据机自动对接）。

**数据包**：`data/tb_params/`（TB 参数文献包：CSV 机器表 + JSON 建议标度 + 13 PDF，5 族材料 + DOI——石墨烯/MgB₂/1T-TaS₂/1T-TiSe₂/2H-NbSe₂/2H-TaS₂/磷烯/魔角石墨烯/Bi₂Se₃/Bi₂Te₃）；`data/supercon/`（SuperCon MDR 26,879 条 + SuperCon2 40,324 条 + 分族 CSV）。

成文：预印本 1.37（vault `量子潮水理论/3.0/预印本1.37/`）+ 工作笔记 [[高温超导材料对接：U判据机器与λ=2π统计（三刀推导全记录）]]。

**依赖注**：本线数据脚本需 `pandas`（SuperCon CSV）+ `pymupdf`（TB 参数 PDF 提取）——已补进 requirements.txt。

## 状态（2026-12-24）

- 实验脚本总数 729 个（各批次脚本清单见对应章节；最新两批 = 12-22 动力学整轮 + 12-22/24 超导判据机线，见上）。
- 12-23/24 超导线全部收口（25 刀），预印本 1.37 v1.3 完整版待发布。

## 状态（2026-12-26）

- 实验脚本累计 ~750 个。
- **12-25 新增**：强作用力四件（exp_strong_beta_unique / exp_strong_coupling_adjudication / exp_strong_confinement / exp_strong_hadron_structure）+ 超导矿脉 A–K（exp_veinA~exp_veinK 系列）+ 判据机 P0–P4（exp_sc25_stoner_gap / exp_sc25_prior_prediction / exp_sc25_L_scans / exp_sc25_borrow_window / exp_sc25_U_phi_pin / exp_sc25_nodal_diii_vortex 等）。
- **12-26 新增（本轮会话）**：
  - **墙 5 工具（双圈/β 对接）**：exp_two_loop_setting_sun（双圈试探，错版留教训）/ exp_loop_caliber_pin（口径钉死四件：传播子/维度/角向/截断）/ exp_two_loop_correct（两圈落日图 = Λ² = N⁴，三步解析+数值）
  - **墙 5a/5b**：exp_overgap_3D（3D 出口方向，χ 正则化 4800 倍）/ exp_kagome_overgap_selfconsistent（完整 kagome 自洽间隙，3D 只降 12%）/ exp_mott_direction（E/m=2φ² + Mott 方向本质）
  - **墙 1/2（A 唯一性）**：exp_algebraA_reality（实在性概念论证+数值坐实）/ exp_algebraA_reality_formal（Tomita–Takesaki 形式推演五环）/ exp_anomaly_cancellation（反常消除 6 恒等式=0，sympy 精确）
  - **主线 3**：exp_cost_equals_capacity（代价=容量融合规则 d(1/2)²−d(0)=φ²−1=φ）
  - **焊接**：exp_weld_exchange_superflow（超流=交换对称态相位流动，破坏对称 J_s 变负失稳）
  - **Tc 换算（强耦合卡点破）**：exp_tc_frequency_skeleton（Tc=频率骨架）/ exp_tc_gap_discrete（Δ(λ_d) 线性）/ exp_tc_L_scan（L=8/12/16 稳定）/ exp_tc_lambda_caliber（Λ=m²J 候选）/ exp_tc_material_check（材料对照排序）/ exp_tc_dwave_gap（s/d 波对照）/ exp_tc_dwave_doped（路 A：掺杂费米面 d 波 + 双能标）/ exp_tc_analytic_gap（Δ 解析形式 cλ/2−1/(2cλ)，sympy 精确）

对应 vault 笔记：[[墙5收口：动力学多体侧（2026-12-26）]] / [[A唯一性推导尝试：公设到Connes公理到分类定理]] §八 / [[超导推进（2026-12-25）：路线修正与当日执行记录]] §四 4.6 / [[框架版λ_d到Tc换算（2026-12-26）：强耦合卡点破]] / [[理论整体评估与推进计划（2026-12）]]。

---

# 补录：历史未登记脚本（2026-12-29 批量补录，265 个）

> 以下各批次是历次会话生成、但此前未进 README 的脚本。按时间/主题分组，每脚本一行简注（docstring 提炼）。**注**：`exp_av3sb5_family` / `exp_kagome_family` / `exp_lambda_mining_fill` / `verify_DIII_valley_parity` / `verify_fusion_diii_*` 5 个文件无独立 docstring（数据/复用脚本），见各批注。

## 补录 A：味结构·模流相位一试 + 翻转轮（2026-12-28/29，29 脚本，预印本 1.39-1/2）

对应 vault [[味结构·模流相位一试：t_p复相位=S₃回路相位的投影（2026-12-28）]]。主结论：相位侧 G1 从墙变候选-推导链——δ_CKM=4γ₃=2ln(m_t/m_b) mod 2π=66.62° 前向靶；PMNS δ=3λ_mod=197.1°；8 条定理级结构命题。

- 12-28 二十轮（结构命题 + 数值候选 + 收口复核）：`exp_flavor_modular_phase`（主脚本：树无相位/回路有相位、S₃ Cayley 图回路不变量 3λ_mod=197.1°、两侧分配）/ `exp_flavor_ckm_relative_loop`（第二轮：先验候选族 A–H 全表，E=λ_mod mod 2π/3=65.7° 三版本命中，相对回路判负）/ `exp_flavor_amplitude_root`（第三轮：王超五洞见验算，模流复时间实部相位+虚部幅度）/ `exp_flavor_amplitude_bridge`（第四轮：虚部幅度→|t_p| 桥，微扰核=模流虚部权重 Jacobian 恒等）/ `exp_flavor_flood_gap`（泄洪因子×谱形状因子恒等式）/ `exp_flavor_lambdamix`（第六轮：λ_mix=3/2 正反合）/ `exp_flavor_winding_time`（第七轮：λ_mix=圈数=有向循环时间）/ `exp_flavor_experiment_test`（第八轮：预言 vs 实验 + 两 t_p 身份）/ `exp_flavor_theta23_dilution`（第九轮：θ₂₃=e^{−3/2}/λ_mod 命中 0.0002σ）/ `exp_flavor_theta13_square`（第十轮：θ₁₃=e^{−9/4}/λ_mod²）/ `exp_flavor_pmns_test`（第十一轮：PMNS 侧 2/4 通，轻子无色结构不同）/ `exp_flavor_phi_family`（第十二轮：PMNS φ 家族扫描，基线不对称卡点）/ `exp_flavor_reverse_winding`（λ_mod=3/2+π+ln2 绕数分解 + 稀释由代 3 触发）/ `exp_flavor_pmns_prior`（第十三轮：PMNS 先验检验三角度全失效，规则钉死夸克侧）/ `exp_flavor_jarlskog`（第十五轮：Jarlskog 组合约束 0.71σ 弱命中）/ `exp_flavor_tp_bridge`（谱基↔代基 t_p 块投影桥判负，真桥=隧穿层投影）/ `exp_flavor_wuzhiwu_E`（第十六轮：无之无 E 切割=Jones 投影）/ `exp_flavor_spectral_tower_basis`（第十七轮：隧穿层=ρ^n 谱层，定义级恒等）/ `exp_flavor_layer_matrix`（第十八轮：ρ^n 层间矩阵元 σ_t^{(n)}=(λ_i/λ_j)^{nz} + 47 循环性不可判定）/ `exp_flavor_fusion_tower`（第十九轮：S₃ 融合双重修正，DD 侧归位）/ `exp_flavor_final_review`（第二十轮：总收口复核，自由度记账 4−4=0）；
- 12-29 翻转轮（燃料 1-9）：`exp_flavor_ckm_updown`（燃料 1：CKM 上下相对判负，J=0 到 1e-22）/ `exp_flavor_caliber2`（燃料 2：2 倍口径代数核对，谱匹配=Stoner 家族）/ `exp_flavor_F_fingerprint`（燃料 5：F=3.477 PSLQ 无整数关系，封存）/ `exp_flavor_continuous_phase`（燃料 6：翻转，连续侧周期候选 2π/λ_mod=67.47°）/ `exp_flavor_flip_openings`（燃料 7：三口子——Connes 余圈 2(γ₃−γ₂)=63.78° + 唯一性链条）/ `exp_flavor_cycle_phase`（燃料 8：4γ₃=2ln(m_t/m_b) mod 2π=66.62° 前向靶，三版全 1σ）/ `exp_flavor_close_identifications`（燃料 8 路 A：识别步 ① 时间↔角度、③ 转置 s²=e 和乐闭合）/ `exp_flavor_opposition_unity`（燃料 9：识别步 ② 观察者层=3=对立统一闭合）。

## 补录 B：阶段一收尾 + 强作用力线（2026-12-25/26/28，5 脚本，预印本 1.38-1 / 1.39-3）

- `exp_16x_log_audit`（阶段一第 1 件：16× 对数逐行审计，四行算术复现 + 2⁴ 三线索裁决 + 消解 ⟹ 890 GeV）；
- 强作用力线 A–D：`exp_strong_confinement`（A：禁闭从论证升推导，外流单态唯一性=群论一步）/ `exp_strong_coupling_adjudication`（B：g² 两条口径裁决，参数 3→1）/ `exp_strong_beta_unique`（C：框架独有 β 修正三层定位——N 流 β_N=−2 精确幂律 + 有限 N 修正 c→1.51）/ `exp_strong_hadron_structure`（D：GMOR 结构比例 + GMO 表示论 + 红线清单）。

## 补录 C：框架版 λ_d→Tc（2026-12-26，8 脚本，预印本 1.38-4）

Tc 数值层从四条判负到框架版换算链（Tc/Δ_max=0.238 vs 0.29，差 17%）：`exp_tc_frequency_skeleton`（Tc=频率=Λ/λ_pair，KMS）/ `exp_tc_gap_discrete`（Δ(λ_d) 离散谱自洽，强耦合线性不饱和）/ `exp_tc_L_scan`（L=8/12/16 热力学稳定）/ `exp_tc_lambda_caliber`（Λ=m²J 候选，Λ/t=0.12）/ `exp_tc_material_check`（材料对照排序：铜氧化物 ✓/AV₃Sb₅ ✓/氢化物 N/A）/ `exp_tc_dwave_gap`（s/d 波口径）/ `exp_tc_dwave_doped`（路 A：掺杂费米面 d 波 + 双能标发现）/ `exp_tc_analytic_gap`（Δ=cλ/2−1/(2cλ) Dirac 态密度 BCS 解析解，sympy）。

## 补录 D：超导矿脉线（2026-12-25/26，22 脚本）

对应 [[超导矿脉推进（2026-12-25晚）]] + [[超导矿脉K推进（2026-12-26）]]。矿脉 K 关键点：过度间隙化根子在理想 van Hove 模型本身（M 型图案），不在掺杂。

- 判据机 P0–P4：`exp_sc25_stoner_gap`（P0：U_c(MF) 符号方向钉死，Fierz 顶点+间隙方程）/ `exp_sc25_prior_prediction`（P2：先验预言协议落地）/ `exp_sc25_L_scans`（P3：单 L 峰值排查 + U_QQ 热力学趋势）/ `exp_sc25_borrow_window`（P4：借力窗口定量）/ `exp_sc25_tc_table`（McMillan 10 锚点 Tc 量级 + kagome λ_d 符号翻转）/ `exp_sc25_cuprate_doping`（P0 选题 1：铜氧化物最优掺杂交叉点检验，负结果入账）/ `exp_sc25_U_phi_pin`（主线 A：钉 U=φ O(1) 系数，精确计数+交叉检验）/ `exp_sc25_nodal_diii_vortex`（主线 B：节点 DIII 下涡旋芯 Majorana 计数仍成立）/ `exp_sc25_kagome_reconstructed`（矿脉 A：kagome 重构态 λ_d）；
- 矿脉 B–K2：`exp_veinB_mott_Uphi`（U=φ → Mott 相图/Yukawa 跑动）/ `exp_veinC_breakT_phase`（破 T' 扇区 U_eff 相图扫描）/ `exp_veinD_bkt_Tc`（BKT 刚度路试推 Tc，AV₃Sb₅ 重构态）/ `exp_veinD2_bdg_stiffness`（BdG 配对态超流刚度）/ `exp_veinE_cdw_phase_stiffness`（CDW 相位刚度=超流刚度）/ `exp_veinF_two_temperatures`（T_SC=T_CDW²/T_MF 两温度推导）/ `exp_veinG_square_mechanism`（正确序参量重写 GL，平方机制）/ `exp_veinG2_band_decomposition`（按能带分解刚度：平带包袱 vs 分散带）/ `exp_veinH_cdw_MF_temperature`（键通道 CDW 的 T_MF，涨落修正第一步）/ `exp_veinI_TMF_vs_U`（过临界耦合有限 T_MF，第 2 步）/ `exp_veinJ_mu_scan`（部分隙化 μ 扫描，双 L 核查）/ `exp_veinK_Mpattern_partial_gap`（M 型图案部分隙化：根子在理想 van Hove 模型）/ `exp_veinK2_pocket_characterization`（残留口袋态 + 3-Q 图案重跑）。

## 补录 E：超导判据机材料对接补录（2026-12-22/24 续，~25 脚本，预印本 1.37）

- 材料七刀 + 扩展：`exp_material_graphene`（石墨烯蜂窝格点）/ `exp_material_variants`（MgB₂ 代理 + 应变石墨烯）/ `exp_material_kagome`（kagome 天然平带）/ `exp_material_silicene`（硅烯/锗烯 SOC 交错质量 + 硼烯）/ `exp_material_lieb`（Lieb 平带在 E=0）/ `exp_material_square`（平直方格 vs π 磁通比值）/ `exp_material_ordering`（序变温度量级 vs T_CDW/T_N）/ `exp_material_triangular_cd`（三角 CDW 族 + 次近邻 + 磷烯 + Bi₂Se₃）/ `exp_material_multiorbital_tas2`（1T-TaS₂ 三轨道 Dalal 2025）/ `exp_material_chi_Q`（2H-NbSe₂ 3×3 嵌套 χ(Q) 通道）/ `exp_material_sod_cdw`（SoD 畸变模型：畸变⟹平带下半段）/ `exp_material_library`（TB 参数库↔判据机自动对接工具化）；
- 数据库：`exp_supercon_stats`（SuperCon 分族 Tc 画像）/ `exp_av3sb5_family`（AV₃Sb₅ 双峰，无 docstring 数据脚本）/ `exp_kagome_family`（kagome 扩充，无 docstring 数据脚本）；
- 两通道/吸引侧/破简并：`exp_two_channel_criterion`（排斥-吸引同源：同一 D 两通道）/ `exp_attraction_endogenous`（吸引侧 U 内生，1.30 手放 U 用 U_QQ 替代）/ `exp_attraction_formal`（三条恒等显式验证，严格化）/ `exp_audit_pairing_fierz` + `exp_audit_pairing_fierz_L4`（配对通道 U 审计：Fierz 顶点正定无吸引，十五刀构造作废）/ `exp_pairing_U_endogenous`（配对 U 独立内生可选任务）/ `exp_doping_channel_winner` + `exp_doping_channel_winner_L`（十四刀破简并判据，CDW vs 配对通道）/ `exp_doping_crossover`（破简并交叉点 η→0 外推 μ_c≈0.29t）/ `exp_cdw_phase_exact`（墙 5a CDW 相图精确对角化 vs MF）/ `exp_mott_direction`（卡点 2：Mott 方向天然成立吗）/ `exp_weld_exchange_superflow`（焊接：交换不动点↔参照系等效=超流）。

## 补录 F：墙 5 双圈 + 墙 1/2 A 唯一性（2026-12-26，9 脚本，预印本 1.38-2/3/5）

- `exp_two_loop_setting_sun`（双圈落日图第一步：双圈/β 对接）/ `exp_loop_caliber_pin`（口径钉死四件：传播子/维度/角向/截断）/ `exp_two_loop_correct`（两圈落日图正确计算=Λ²=N⁴，三步解析）/ `exp_overgap_3D`（墙 5a 留口：过度间隙化 3D 出口）/ `exp_kagome_overgap_selfconsistent`（kagome 完整自洽 CDW 间隙 v2）/ `exp_algebraA_reality`（墙 1：实在性⟸无外部观察者）/ `exp_algebraA_reality_formal`（墙 1 形式推演五环：Tomita-Takesaki）/ `exp_anomaly_cancellation`（墙 2：反常消除 6 恒等式=0 显式坐实）/ `exp_cost_equals_capacity`（主线 3：代价=容量融合规则 d(1/2)²−d(0)=φ²−1=φ 代数推导）。

## 补录 G：五环（2026-12-18/19，6 脚本）

- `exp_fiverings_ring2_takesaki`（环二：E 由 ρ 生成，Takesaki 条件）/ `exp_fiverings_gap1_quantization_uniqueness`（缺口一严格化：切割唯一性=量子化定理 Chebyshev 零点，严格引理）/ `exp_fiverings_gap2_spectral_sum_identity`（第 2 步：Σ1/λ_k²=(N/2)(N/2+1) 严格证明 + 奇偶依赖）/ `exp_fiverings_gap3_beta_correction`（第 3 步：框架独有 β 修正=离散谱和 vs arcsine 连续积分）/ `exp_fiverings_gap4_construction`（缺口四：谱→P_k→E_ij→D=M_N 显式构造）/ `exp_fiverings_ring5_distinction`（环五：单块 vs 直和，先坐实第一稿的洞再验修正）。

## 补录 H：内省方案 + 付费桥 2 基变换（2026-12-19/20，~22 脚本）

- 内省十四脚本：`exp_introspection_trace_unique`（迹态唯一性验证：无之无偏好不是给族、是唯一确定塔）/ `exp_introspection_schwarzschild`（球对称真空 ⟹ 史瓦西，解→方程 gap 缩小到 M 标定）/ `exp_introspection_total_mass`（总质量=缺陷总拓扑荷自洽方程）/ `exp_introspection_mass_dimensionless`（单一质量无量纲值自洽方程）/ `exp_introspection_angular_coupling`（无之无偏好⟹总角动量=0）/ `exp_introspection_kerr_angular`（Kerr：总角动量=缺陷数×单一自旋）/ `exp_introspection_kerr_discrimination`（Kerr 判别力：两可观测量命中 π/5）/ `exp_introspection_cutoff_unique`（截断函数 f 唯一性⟹硬截断）/ `exp_introspection_modular_coupling`（无之无偏好→观察者-系统耦合内生，模流验证）/ `exp_introspection_modular_radial`（模流=径向耦合识别验证）/ `exp_introspection_n_radial_gradient`（∂_λ n=(1/λ)[log ρ,n] 最后一环）/ `exp_introspection_bridge2_full`（付费桥 2 最后一刀：径向×角向=完整 S² 场）/ `exp_introspection_bridge2_same_SU2`（断裂 SU(2)=动量 SU(2) 剩余卡点）/ `exp_introspection_R2_correction` + `exp_introspection_R2_observability`（桥 C 引力侧 R² 项 1/24 强度与可观测性）；
- 基变换/点：`exp_bridge2_basis_transform`（动量→实空间基变换显式形式）/ `exp_bridge2_total_mass_equation`（总质量自洽方程，识别升推导）/ `exp_spectral_to_metric`（谱距离→3 维度规组装）/ `exp_R_spectrum_to_point`（R 谱→点第一步最小形式化）/ `exp_jones_projection_point`（思路 A 第一台阶：Jones 投影=点，从 E 涌现）/ `exp_jones_U_multibody`（第二台阶：Hubbard U 从哪来）/ `exp_jones_U_momentum_wall`（第三台阶：U 能否从涌现谷拼出）/ `exp_jones_index_nonintegrable`（E 的欠缺度能否是非可积比值）。

## 补录 I：动力学缺口 U 涌现链（2026-12-22，10 脚本，预印本 1.36 补录）

- `exp_bridge2_dynamics_recheck`（付费桥 2 破解×动力学缺口复查）/ `exp_bridge2_siteU_fierz`（site-U Fierz 结构：Hubbard U 已在 dimer 基）/ `exp_bridge2_d0_candidates`（d→0 两候选：低能投影/经典极限）/ `exp_bridge2_coarse_broad`（看得粗才能广数学判定）/ `exp_bridge2_beta_exact`（dimer 单圈顶点修正精确 β 系数）/ `exp_bridge2_U_running` + `exp_bridge2_U_running_v2`（键序通道 U 跑动：壳求和 b(Λ)+有限 N 标度 K(N)）/ `exp_bridge2_dynamics_status`（动力学收口三件套：U_QQ 完整通道）/ `exp_bridge2_mu_directions`（μ 来源三方向收口）/ `exp_bridge2_final_checks`（收尾：热力学趋势 L=8/12/16 + 失稳图案）。

## 补录 J：缺口 11/15/3（2026-10-02，11 脚本）

- 缺口 11：`exp_gap11_distinction_discretization`（区分=离散化三步链条）/ `exp_gap11_N128_convention`（共享小约定、不共享模式的精确对比）；
- 缺口 15（N=128 形式化 8 段）：`exp_gap15_bisection`（区分=二分谱分解）/ `exp_gap15_observer_independence`（观察层独立=DD 自反信息层）/ `exp_gap15_observer_state`（观察者状态空间 2⁷：行为 vs 结果分界）/ `exp_gap15_result_space`（7 个可观察量结果空间维数=信息独立）/ `exp_gap15_step_c1`（步长 c=1：无绝对尺度→一次区分=一个独立操作）/ `exp_gap15_unified_convention`（三选择点合并成一个约定）/ `exp_gap15_lambda_min`（λ_min 选择点：尺度破缺 vs 边缘间隔）；
- 缺口 3：`exp_gap3_N_dim_HF`（N=观察者参数=dim H_F=96，结构分解+群论纠错）/ `exp_gap3_defect_interaction`（缺陷-缺陷相互作用 ρG₀ρ）。

## 补录 K：尺度锚 + 桥 C + 绝对锚（2026-12-11/20/21，~19 脚本）

- 尺度锚内生线：`exp_scale_anchor_discrete_pp`（第一步：离散谱真空极化+跑动在 N 上）/ `exp_scale_anchor_inner_fluctuation`（B-1：完整内涨落圈图旋量迹+离散 F² 系数）/ `exp_scale_anchor_soft_cutoff`（B-2：f(0) 软截断方案+规范耦合装配比对）/ `exp_scale_anchor_N_mu_dictionary`（B-3：N↔μ 字典结构等式，先结构后数值）/ `exp_scale_anchor_B3_scaling_laws`（μ_obs 结构等式+框架尺度标度律）/ `exp_beta_4_origin`（β_N=4 的「4」：1 维核幂次 vs 4 维体积元）/ `exp_framework_beta_correction`（正面进攻：精确算跑动在 N 的 β_N vs 标准 β_μ）/ `exp_boundary_adjudication`（同一 F² 矩三种 f 选择统一+内容因子+数值裁决）；
- 绝对锚收尾：`exp_close_absolute_anchor`（绝对锚+2.76% 重判收口）/ `exp_close_three_groups`（三群 β 系数+2.76% 旧判据作废）/ `exp_gauge_coupling_4D_loop`（4 维圈图重算规范耦合）/ `exp_gauge_coupling_three_groups`（判 2.76% 真预言还是巧合）/ `exp_solve_4D_loop`（绝对锚最后解决：4 维体积元→对数跑动→Λ 涌现）/ `exp_gravity_G_anchor`（引力 G 锚：N=96 推进到哪还差什么）/ `exp_solar_system_anchor`（太阳系作量纲锚的因果结构检查）/ `exp_binding_bondorder`（键序规模与束缚条件 u=M/M_P）/ `exp_spectral_match_binding`（谱匹配⟹束缚）/ `exp_bridgeC_v15_probe`（桥 C 推进：三条 H₀ 路线合流+标度链精确化）。

## 补录 L：翻转线（缺陷局域观察者，2026-12-19，~29 脚本，预印本 1.34-5）

- 缺陷方向：`exp_defect_direction`（物质缺陷唯一确定局域有向区分方向）/ `exp_defect_types`（不同缺陷类型给不同方向且唯一）/ `exp_defect_kramers`（缺陷束缚态是 Kramers 对 T²=−1，可观测预言）/ `exp_defect_measurement`（缺陷方向能否变测量投影/塌缩）/ `exp_piflux_defect_direction`（π-flux 缺陷在 Dirac 点给唯一方向）/ `exp_piflux_local_defect`（实空间局域缺陷束缚态=局域观察者）/ `exp_observer_count`（观察者数量=缺陷数量=拓扑荷可数）/ `exp_vortex_observer`（涡旋绕数 n→观察者数量=n）/ `exp_observer_field` + `exp_observer_field_loop`（观察者态空间标量场+相互作用+物理签名）；
- 集合化/混沌/后继：`exp_point_inclusion`（点与包含之间隔了什么：两层断裂精确坐实）/ `exp_setification_projection`（投影 E 离散性+Jones 基本构造=自然数层次）/ `exp_E_is_fourier`（观察切割 E=Fourier 反演）/ `exp_E_chaos`（E 产生混沌还是规则合并）/ `exp_E_R_interaction_chaos`（E 与 R/D 动力学互动能否产生混沌）/ `exp_unequal_E_D`（E 不同/D 不同能否产生非可积）/ `exp_chaos_scale_invariance`（混沌能级排斥是比值判据非绝对值判据）/ `exp_bifurcation_order_chaos`（混沌从有序分岔产生，逻辑斯蒂映射坐实）/ `exp_successor_internal`（后继 S=×D 内自指）/ `exp_successor_selfref`（加法/自然数能否从乘法 Z₂ 长出）/ `exp_selfref_fusion_category_S3`（DD 自反 fusion category=Rep(S₃)，N 角色=3 代）/ `exp_selfref_loop_jones_index`（观察自指=Jones 塔，比值=Jones index）；
- 用户思路判生死：`exp_DD_disorder`（D 视角局域，无序是框架内在）/ `exp_spin_topology_force`（自旋拓扑缺陷旋冲力）/ `exp_confinement_1D`（涌现规范场能否给禁闭力 V~r）/ `exp_coherence_point`（波的相干→点能否破动量→实空间墙）/ `exp_valley_in_MDS`（位置是涌现的 MDS）/ `exp_resonance_alignment_coupling` + `exp_resonance_spacetime`（共振对齐/失配能否预测耦合与度规）/ `exp_negative_energy`（公设是否禁止负能量密度）/ `exp_boundstate_J`（束缚态 σ_z↔有向区分 J 精确对应）。

## 补录 M：超导验证线（2026-10，~40 脚本，verify_*）

对应预印本 1.30 四篇 + 相关。**已废弃/已修正标注**：`verify_fm_s_wave` / `verify_fm_s_wave_precise`（废弃，2026-10-17 对称性修正）；`verify_sc_phase_diagram` / `verify_spin_fluctuation_channel`（已修正 U=−1/K）。

- DIII 拓扑超导：`verify_DIII_bdg`（完整 BdG：π-flux+交错质量+配对）/ `verify_DIII_pairing`（测候选配对谁满足 [T',H_BdG]=0）/ `verify_DIII_J_structure`（从 J 结构挖局域谷奇 DIII）/ `verify_DIII_local_pairing`（构造局域实反对称 DIII 配对）/ `verify_DIII_valley_parity`（无 docstring）/ `verify_fusion_diii_final` / `verify_fusion_diii_spinfluctuation` / `verify_fusion_diii_sympy`（DIII 融合系列，无独立 docstring）；
- 自旋涨落高温（AFM d 波 100–315K）：`verify_spin_fluctuation`（π-flux 自旋极化率 Lindhard 在 Q=(π,π) 发散）/ `verify_spin_fluctuation_gap`（RPA 配对核+d 波 Tc）/ `verify_spin_fluctuation_full_gap`（带间 Lindhard+完整 gap 方程）/ `verify_spin_fluctuation_strong`（强耦合修正+频率依赖，751K→真实 Tc）/ `verify_spin_fluctuation_Tc`（自旋涨落能标 J 与 Tc 估算）/ `verify_staggered_mass_cdw`（交错质量开隙→抑制 Peierls）/ `verify_staggered_mass_kramers`（交错质量下 Kramers T²=−1 存活：全偶重数）/ `verify_staggered_mass_kramers_strict`（显式构造 Kramers 算符 J，严格 T²=−1 + [H,T']=0）；
- 其他：`verify_haldane_cdw`（Haldane 阻挫能否抑 CDW 保吸引）/ `verify_peierls_doping`（δD 快子真物理+掺杂怎么变）/ `verify_piflux_rho_offdiag`（半填充 π 磁通基态密度矩阵非对角元 ~1/N）/ `verify_bond_stiffness`（δD 质量 μ=键序刚度 K=δ²E/δD² 谱）/ `verify_bond_order_modulation`（内生无序路径三：确定性键序反馈）/ `verify_deficiency_scale_ratio`（欠缺→两个 D 尺度比 ln(λ_c/λ_min) 落到 DD 自反）/ `verify_from_D_explicit`（ψ、δφ 从 D 显式推出，标准结果≠框架结论）/ `verify_gauge_physical`（规范自由度=物理自由度？）/ `verify_modular_flow_hopf`（尺度方向当第三维：模流紧化+相位差绕→非平凡 Hopf）/ `verify_multilevel_effective_potential`（多级 D-D 自反嵌套映射）/ `verify_real_space_S2_field`（实空间 S² 场完整构造：E 位置×SU(2) 方向+Hopf 荷）/ `verify_scale_direction_3rd_dim`（尺度方向能否当 Hopf 第三维）/ `verify_soler_bond_order`（1.0 NLDE Soler 模型↔3.0 键序四费米子）/ `verify_two_D_phase_winding`（两个连续 U(1) 相位是否绕圈）/ `verify_two_D_sin_type`（从 D 推出 sin 型：两个 D 的相位差精确命中）/ `verify_vanhove_doping` + `verify_vanhove_precise`（范霍夫奇点掺杂能否把 λ 抬到 0.58，钉死三 caveat）。

## 补录 N：三合一 + 定理严格化（2026-10-18，12 脚本）

- 三合一（光滑=质量=黎曼=2−δ_N）：`exp_trinity_structure`（精确数学 sympy 程序验证）/ `exp_trinity_defect_angle`（伸缩子=尺度破缺：角亏 δ 函数强度 vs 2−δ_N）/ `exp_trinity_mass`（质量=尺度破缺谱理论路：质量=Dirac 能隙）/ `exp_trinity_mass2`（质量=能隙² 识别往前推到 m²=(2−δ_N)/4 结构）/ `exp_trinity_riemann`（黎曼=伸缩子：共形度规独立算 Christoffel→Ricci）；
- 定理严格化（真·证明）：`exp_step3_state_rho_rigorous`（ρ(cλ)=c⁻¹ρ(λ) 唯一解 ρ=C/λ 真证明）/ `exp_step4_point_rigorous`（点=态 ω_λ 衔接定理真证明）/ `exp_step5_metric_rigorous`（Connes 距离=|s₁−s₂| 真证明）/ `exp_theorem_A_rigorous`（ρ=C/λ⟹度规平直真证明）/ `exp_theorem_B_general`（一般 2D 度规弱场标量曲率，统一 Q1 与 Liouville）/ `exp_theorem_B_nonlinear`（2D 共形度规 g=e^{2φ}δ 精确标量曲率完整符号推导）/ `exp_theorem_C_rigorous`（自指⟺模流自同构真证明）/ `exp_theorem_D_rigorous`（δ_N=2cos(π/(N+1)) + 尺度破缺=π²/(N+1)² 真证明）。

## 补录 O：其他零散（~15 脚本）

- `exp_matter_spectral_action` + `exp_matter_fermion`（完整物质场谱作用量两步：完整 Dirac 算子结构 + 费米子动能导出）/ `exp_matter_Tmunu_gauge` + `exp_matter_Tmunu_full`（物质源 T_μν 完整接入两步：规范场变分导出+Noether + 希格斯费米子完整整合）/ `exp_eh_chain` + `exp_eh_palatini`（变分→EH 完整链整合+8πG 匹配 / Palatini 恒等式符号验证）/ `exp_R_complete_D_deficient`（R 完满 D 欠缺公式化+程序验证）/ `exp_C1_crosscheck_preprints`（C-1 五篇预印本交叉验证）/ `exp_crosscheck_derivations`（独立重算关键公式）/ `exp_crosscheck_embodied_math`（具身智能三篇文档交叉验证）/ `exp_reference_citations`（严格证明补全：引用标准定理清单）/ `exp_lambda_mining_fill`（无 docstring，数据填充脚本）/ `check_2p5_structure`（框架里有没有 ≈2.5 的结构量诚实核查）/ `exp_residual1_anisotropic`（缺陷诱导共形 vs 各向异性度规标量曲率）/ `exp_mass_jones_quantum`（质量谱动力学最后一步：Jones 完全量子值↔阶）/ `exp_route_Bp_winding_generation`（拓扑绕数=代 S₃ 阶，观察者视角点/云两面）。

## 读谱损失线：切丢的关系 = 物质（2026-12-30/31，10 脚本，预印本 1.40-4）

> 承接交换化/物质侧墙的上半场（静力学）。从「点是什么」「观察者切谱丢掉什么」出发，把「切丢的关系 = 物质」从哲学直觉推成可算命题。**核心结论：读谱损失 $L=S(\rho_{diag})-S(\rho)$（对角化熵增 = 退相干丢掉的信息 = 相对熵相干性度量，非负，标准对象）的全展开是「对数函数的分差商塔」——每阶环图系数 = (1/n)×(有向项数：方向 × 起点)×ln 的分差商，$c_2=1$、$c_n=2$（n≥3），符号证明闭合（拼接 + 欧拉齐次定理 sympy 符号验证）。权重 = 模流频率 × 谱匹配核（框架已有两对象的乘积）。损失最小化 ⟹ Φ=π（π 磁通），与 Tr(D⁴) 的 π 磁通自发选择双重锁定（两个独立变分原则、同型非同源、都选 π）。**完整推导见 vault [[读谱损失与物质：切丢的关系=键序的模流加权展开（工作笔记）]] + 成文版 [[读谱损失与物质：切丢的关系=键序的模流加权展开（v1存档版）]]（预印本 1.40-4，候选命题档；v2 = letter 版随时可成文）。Lean 侧：该定理 = 路线图 M21（分差商塔：代数部分已符号闭合，实分析严格化 2–4 周）。

### 七步坐实链

1. **P1 领头阶**（`exp_reading_loss_matter`）：$\rho=\mathrm{diag}(p)+\varepsilon\delta$（δ 非对角 = 键序）时 $L_2=\varepsilon^2\sum_{ij}|\rho_{ij}|^2\times$(模流频率 × 谱匹配核)，ε→0 收敛 0.999——**读谱损失 = 模流加权的键序平方**（「观察丢掉的」=「相互作用的模流加权」，模流频率因子来自「读谱是含时间的观察」）；
2. **P2 高阶**（`exp_reading_loss_higher`）：c₂/c₄/c₆ 拟合，高阶为正；
3. **c 精确值**（`exp_reading_loss_c2_richardson`）：ε³ 的 c₃/f 随 ε→0 单调收敛 + Richardson 外推 1.999927；
4. **P3 环图 + 回路相位**（`exp_reading_loss_loop`）：链/环分离 + 回路相位扫描 + cosΦ 拟合；
5. **Φ=π 口径**（`exp_reading_loss_cosB`）：B vs 环图迹；Φ=π ↔ φ=π/4 口径对照；
6. **分差商结构**（`exp_reading_loss_dd2` / `exp_reading_loss_dd3`）：ε³ 环图 = ln 二阶分差商（c=1.986）、ε⁴ 环图 = ln 三阶分差商（c=2.07）；
7. **c=2 符号证明闭合**（`exp_reading_loss_c2_symbolic` 手推积分起步 → `exp_reading_loss_c2_rigorous` 四步：积分公式 + 欧拉定理 + ln 系数 + 方向计数 → `exp_reading_loss_c2_splice` 最终闭合：拼接解析写出 + sympy 符号验证欧拉定理与拼接恒等）。

| 脚本 | 内容 | 类型 |
| --- | --- | --- |
| exp_reading_loss_matter.py | P1：真微扰 ε 扫描 + L₂/L 收敛（领头阶 = 模流加权的键序平方） | 数值 |
| exp_reading_loss_higher.py | P2：c₂/c₄/c₆ 拟合，高阶为正 | 数值 |
| exp_reading_loss_loop.py | P3：链/环分离 + 回路相位扫描 + cosΦ 拟合 | 数值 |
| exp_reading_loss_cosB.py | B vs 环图迹；Φ=π ↔ φ=π/4 口径 | 数值 |
| exp_reading_loss_dd2.py | ε³ 环图 = ln 二阶分差商，c=1.986 | 数值 |
| exp_reading_loss_dd3.py | ε⁴ 环图 = ln 三阶分差商，c=2.07 | 数值 |
| exp_reading_loss_c2_symbolic.py | c=2 符号证明尝试：手推积分 + sympy | 符号 |
| exp_reading_loss_c2_richardson.py | c 精确值：ε→0 收敛 + Richardson 外推 1.999927 | 数值 |
| exp_reading_loss_c2_rigorous.py | c=2 四步：积分公式 + 欧拉定理 + ln 系数 + 方向计数 | 符号 |
| exp_reading_loss_c2_splice.py | c=2 最终闭合：拼接解析写出 + sympy 符号验证欧拉定理与拼接恒等 | 符号 |

### 状态

- [x] **读谱损失线（2026-12-30/31）**：七步全坐实 + c=2 符号证明闭合。「切丢的关系 = 物质」从直觉变可算命题；环图项 cosΦ、Φ=π 极小与 Tr(D⁴) 的 π 磁通选择**双重锁定**（π 磁通涌现的稳健性新证据）。成文 = 预印本 1.40-4 v1 存档版（候选命题档，上传 Zenodo 打时间戳作优先权锚点）；v2 letter 版（分差商塔定理 + c=2 证明 + π 双锁定）随时成文；交换化/物质侧墙的上半场（静力学）啃完，下半场（键序动力学/鞍点唯一性）冻结。诚实定位：候选命题档——七步数值坐实 + 代数部分（拼接 + 欧拉定理）符号闭合；实分析部分（无穷积分 + 部分分式严格化）= Lean M21 的难点。

## 状态（2026-12-31）

- 实验脚本总数：**~812 个**（experiments/ 全部 .py 减 __init__/_common；2026-12-29 补录 265 个历史未登记脚本 + 2026-12-30/31 读谱损失线 10 个，覆盖 2026-10-02 ~ 2026-12-31 全部批次）。
- 最新批次（12-30/31）= 读谱损失线 10 脚本（见上「读谱损失线」节）——成文预印本 1.40-4（v1 存档版，待上传 Zenodo 打时间戳；v2 = letter 版随时成文）。
- 全部批次（1.0–1.40）脚本登记齐备：README「脚本 ↔ 路线图对应」表 + 各批次章节 + 补录 A–O + 读谱损失线 覆盖全部 812 个。
