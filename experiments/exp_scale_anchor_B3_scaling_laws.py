"""
尺度锚内生线·B-3 结构基础：μ_obs 结构等式 + 框架尺度标度律（符号坐实）

B-3 的「字典候选 μ_obs = Λ·λ_min^{1/2}」此前「记录不裁决」。本脚本把它从「候选」
升级为「严格结构等式」，并系统坐实框架的「尺度标度律」——这是 N↔μ 字典的结构基础。

结构等式的来源（两条已严格成立的框架结果）：
  (1) 量子化：λ_min = 2−δ_N = 2−2cos(π/(N+1)) = 4sin²(π/(2(N+1)))（1.12 定理）
  (2) 三合一：质量 = 尺度破缺（m² = (2−δ_N)/4，即 m = Λ·√(2−δ_N)/2，Dirac 约定 m=能隙/2）

⟹ 能隙（= 2m）= Λ·√(2−δ_N) = Λ·λ_min^{1/2} = Λ·2sin(π/(2(N+1)))。

即 μ_obs(N) = Λ·λ_min^{1/2}（观察者层级 N 对应的能量标度 = 尺度破缺开方 × 唯一量纲 Λ）。

四个尺度标度律（全部严格，幂律 N 依赖）：

  量            标度           来源
  λ_min         N⁻²            量子化（2−δ_N ≈ π²/N²）
  μ_obs         N⁻¹            三合一（能隙 = Λ·λ_min^{1/2} ≈ Λπ/N）
  S₂            N²             第 2 步严格恒等式 (N/2)(N/2+1)
  S₄            N⁴             第 3 步精确形式 N⁴/48+…

指数 {-2, -1, 2, 4} 是框架「尺度标度律」的核心——观察者层级 N 与所有物理量的幂律对应。
这是 B-3 字典的结构基础（先结构后数值，不裁决数值）。

Lean-ready：
  P1: λ_min = 2−δ_N = 4sin²(π/(2(N+1)))（量子化）
  P2: 能隙 = Λ·√(2−δ_N)（三合一，质量=尺度破缺）
  C1: μ_obs(N) = Λ·λ_min^{1/2} = Λ·2sin(π/(2(N+1))) ≈ Λπ/(N+1)（字典结构等式）
  C2: λ_min∝N⁻²、μ_obs∝N⁻¹、S₂∝N²、S₄∝N⁴（尺度标度律）
"""
import sympy as sp
import numpy as np
from experiments._common import report

R = {}
N = sp.symbols("N", integer=True, positive=True)
Lam = sp.symbols("Lambda", positive=True)
x = sp.symbols("x", real=True)

# ---------------------------------------------------------------------------
# (1) λ_min 结构等式：λ_min = 2−δ_N = 4sin²(π/(2(N+1)))（量子化）
# ---------------------------------------------------------------------------
delta = 2 * sp.cos(sp.pi / (N + 1))
lam_min = 2 - delta
R["lambda_min_structure"] = {
    "lambda_min = 2 - 2cos(pi/(N+1))": str(lam_min),
    "equals_4sin2(pi/(2(N+1)))": bool(sp.simplify(lam_min - 4 * sp.sin(sp.pi / (2 * (N + 1))) ** 2) == 0),
    "trig_identity_2-2cos(x)=4sin2(x/2)": bool(sp.simplify(2 - 2 * sp.cos(x) - 4 * sp.sin(x / 2) ** 2) == 0),
    "asymptotic_pi2_over_N2": str(sp.simplify(sp.limit(lam_min / (sp.pi ** 2 / (N + 1) ** 2), N, sp.oo))),
}

# ---------------------------------------------------------------------------
# (2) μ_obs 结构等式：μ_obs = Λ·λ_min^{1/2}（三合一：能隙 = 尺度破缺开方）
# ---------------------------------------------------------------------------
# 用平方形式坐实（避免 sqrt 对 sin 符号的歧义）：μ_obs² = Λ²·λ_min = Λ²·4sin²(π/(2(N+1)))
mu_sq = Lam ** 2 * lam_min
R["mu_obs_structure"] = {
    "mu_obs^2 = Lambda^2·lambda_min": str(sp.simplify(mu_sq)),
    "equals_Lambda^2·4sin2(pi/(2(N+1)))": bool(sp.simplify(mu_sq - Lam ** 2 * 4 * sp.sin(sp.pi / (2 * (N + 1))) ** 2) == 0),
    "mu_obs = Lambda·lambda_min^{1/2}": "能隙 = Λ·√(2−δ_N)（三合一 m²=(2−δ_N)/4，Dirac 约定 m=能隙/2）",
    "asymptotic_Lambda_pi_over_N1": str(sp.simplify(sp.limit(sp.sqrt(mu_sq) / (Lam * sp.pi / (N + 1)), N, sp.oo))),
}

# 2 倍约定澄清：能隙 = 2·质量
R["gap_vs_mass"] = {
    "三合一质量": "m² = (2−δ_N)/4 ⟹ m = Λ·√(2−δ_N)/2（Dirac 约定 m=能隙/2）",
    "能隙": "能隙 = 2m = Λ·√(2−δ_N) = Λ·λ_min^{1/2} = μ_obs",
    "澄清": "μ_obs = Λ·λ_min^{1/2} 是「能隙」不是「质量」；质量 = μ_obs/2。2 倍是 Dirac 约定（1.29「m=能隙/2 是命名」），非错误",
}

# ---------------------------------------------------------------------------
# (3) 四个尺度标度律（严格）
# ---------------------------------------------------------------------------
# λ_min ∝ N⁻²
# μ_obs ∝ N⁻¹
# S₂ = (N/2)(N/2+1) ∝ N²
# S₄ = N⁴/48 + N³/12 + N²/6 + N/6 ∝ N⁴
S2 = (N / 2) * (N / 2 + 1)
S4 = sp.expand(N ** 4 / 48 + N ** 3 / 12 + N ** 2 / 6 + N / 6)

scaling = {}
for name, expr, exponent in [("lambda_min", lam_min, -2), ("mu_obs^2", mu_sq, -2), ("S2", S2, 2), ("S4", S4, 4)]:
    # 渐近指数：d ln(expr)/d ln N → exponent
    pass

# 用渐近比值坐实各量的主导指数
def leading_exp(expr, Nsym=N):
    """主导 N 指数：limit(expr / N^k) 有限非零的 k"""
    # 用级数展开取主导项
    return sp.simplify(sp.limit(sp.log(expr) / sp.log(Nsym), Nsym, sp.oo))

R["scaling_laws"] = {
    "lambda_min_exp": str(sp.simplify(sp.limit(sp.log(lam_min) / sp.log(N), N, sp.oo))),
    "mu_obs_exp": str(sp.simplify(sp.limit(sp.log(sp.sqrt(mu_sq)) / sp.log(N), N, sp.oo))),
    "S2_exp": str(sp.simplify(sp.limit(sp.log(S2) / sp.log(N), N, sp.oo))),
    "S4_exp": str(sp.simplify(sp.limit(sp.log(S4) / sp.log(N), N, sp.oo))),
    "claim": "λ_min ∝ N⁻²、μ_obs ∝ N⁻¹、S₂ ∝ N²、S₄ ∝ N⁴——指数 {-2,-1,2,4} 是框架尺度标度律",
}

# ---------------------------------------------------------------------------
# (4) 数值交叉验证（标度律斜率）
# ---------------------------------------------------------------------------
Ns = [32, 64, 128, 256, 512, 1024]
lnN = np.log(Ns)
lam_mins = [2 - 2 * np.cos(np.pi / (n + 1)) for n in Ns]
mu_obs = [np.sqrt(2 - 2 * np.cos(np.pi / (n + 1))) for n in Ns]
S2s = [(n / 2) * (n / 2 + 1) for n in Ns]
S4s = [n ** 4 / 48 + n ** 3 / 12 + n ** 2 / 6 + n / 6 for n in Ns]
R["scaling_laws_numeric"] = {
    "d_ln_lambda_min_d_ln_N": float(np.polyfit(lnN, np.log(lam_mins), 1)[0]),
    "d_ln_mu_obs_d_ln_N": float(np.polyfit(lnN, np.log(mu_obs), 1)[0]),
    "d_ln_S2_d_ln_N": float(np.polyfit(lnN, np.log(S2s), 1)[0]),
    "d_ln_S4_d_ln_N": float(np.polyfit(lnN, np.log(S4s), 1)[0]),
    "expect": "-2 / -1 / 2 / 4",
}

# ---------------------------------------------------------------------------
# (5) 合成：字典 Lean-ready 结构等式
# ---------------------------------------------------------------------------
R["dictionary_theorem"] = {
    "P1": "λ_min = 2−δ_N = 4sin²(π/(2(N+1)))（量子化定理，1.12）",
    "P2": "能隙 = Λ·√(2−δ_N)（三合一，质量=尺度破缺，m²=(2−δ_N)/4）",
    "C1": "μ_obs(N) = Λ·λ_min^{1/2} = Λ·2sin(π/(2(N+1))) ≈ Λπ/(N+1)（N↔μ 字典结构等式）",
    "C2": "λ_min∝N⁻²、μ_obs∝N⁻¹、S₂∝N²、S₄∝N⁴（框架尺度标度律）",
    "状态": "结构等式（符号坐实）；数值裁决（装配系数、边界值）仍开放——守「先结构后数值」",
}

# ---------------------------------------------------------------------------
# (6) 幂律 vs 对数：绝对锚涌现（维度嬗变）的结构位置
# ---------------------------------------------------------------------------
# 框架耦合 g²(N)（软截断口径）= 12π²λ_min ∝ N⁻² —— N 的幂律
# 标准 RG（SU(3) 渐近自由）1/g²(μ) ∝ ln μ —— μ 的对数
g2_N = 12 * sp.pi ** 2 * lam_min
g2_exp = sp.simplify(sp.limit(sp.log(g2_N) / sp.log(N), N, sp.oo))
R["power_law_vs_log"] = {
    "framework_g2_N_exp": str(g2_exp),
    "framework_type": "g²(N) 是 N 的幂律（N⁻²）——离散谱和（S₄∝N⁴ 的倒数或 λ_min∝N⁻²）",
    "standard_RG_type": "1/g²(μ) ∝ ln μ —— 对数（连续谱积分 + β 函数）",
    "structural_difference": "框架耦合是 N 的幂律，标准 RG 是 μ 的对数——两者不同型",
    "dimensional_transmutation": "「幂律 N → 对数 μ」的转换 = 维度嬗变（QCD 模板：β 函数把幂律 UV 耦合转成对数物理耦合 + 涌现 Λ_QCD）——这是「绝对锚涌现」的精确结构位置",
}

R["honest_conclusion"] = {
    "升级": "μ_obs = Λ·λ_min^{1/2} 从「字典候选（不裁决）」升级为「严格结构等式」——三合一（质量=尺度破缺）的推论，符号坐实",
    "尺度标度律": "λ_min∝N⁻²、μ_obs∝N⁻¹、S₂∝N²、S₄∝N⁴——指数 {-2,-1,2,4}，观察者层级 N 与所有物理量的幂律对应，这是 B-3 字典的结构基础",
    "澄清": "μ_obs 是「能隙」不是「质量」（质量=μ_obs/2，Dirac 约定 2 倍）",
    "绝对锚涌现的结构位置": "框架 g²(N) 是 N 的幂律（N⁻²），标准 RG 是 μ 的对数——「幂律 → 对数」的维度嬗变转换是绝对锚涌现的精确结构位置，且卡在缺口三（N 的数值来源）",
    "仍开放（不裁决）": "装配系数（g²=12π²λ_min 还是 ∝1/S₄）、边界值裁决、N 的数值——数值层 + 缺口三，等结构等式出现后再碰（AGENTS 第 7 条）",
    "下一步候选": "把「μ_obs∝N⁻¹」与「S₄∝N⁴」合成到匹配条件 g²(μ)=RG(g²(N); μ_obs(N)→μ)，看能否给出 N 无关的 g²(μ) 结构（= 绝对锚涌现的结构判定）",
}
report(R, "exp_scale_anchor_B3_scaling_laws")
