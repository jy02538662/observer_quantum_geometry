"""
框架独有 β 修正·正面进攻：精确算「跑动在 N」的 β_N，vs 标准「跑动在 μ」的 β_μ

维度嬗变（绝对锚）的唯一活路 = 框架独有 β 修正（N 依赖跑动，§六③ 未算）。
本脚本精确算框架 β_N（用离散谱和 S₄ 的精确形式），与标准 β_μ（对数斜率）对比，
坐实「框架 β 是幂律、标准 β 是对数」——这是框架独有 β 修正的精确数学实质。

框架 F² 系数 = 离散谱和 S₄(N)（第 3 步精确）：S₄ = N⁴/48 + N³/12 + N²/6 + N/6
框架 1/g²(N) ∝ S₄(N)（F² 系数 ∝ 耦合倒数）⟹ 框架 β_N = d ln S₄ / d ln N
标准 1/g²(μ) ∝ ln μ（对数）⟹ 标准 β_μ = b₁/(8π²) = 常数

本脚本：
  (1) β_N = d ln S₄/d ln N 的精确符号表达式 + 渐近；
  (2) β_N vs β_μ（幂律 → 4 vs 对数常数 b₁/8π²）；
  (3) 维度嬗变：幂律跑动给不出 QCD 式 Λ 涌现（诚实）。
"""
import sympy as sp
import numpy as np
from experiments._common import report

R = {}
N = sp.symbols("N", real=True, positive=True)

# ---------------------------------------------------------------------------
# (1) β_N = d ln S₄ / d ln N 的精确符号表达式
# ---------------------------------------------------------------------------
S4 = N ** 4 / 48 + N ** 3 / 12 + N ** 2 / 6 + N / 6
dS4 = sp.diff(S4, N)
beta_N = sp.simplify(N * dS4 / S4)          # = d ln S₄/d ln N
R["beta_N_exact"] = {
    "S4": str(S4),
    "dS4_dN": str(sp.expand(dS4)),
    "beta_N = N·dS4/dN / S4": str(sp.simplify(beta_N)),
    "beta_N_simplified": str(sp.cancel(beta_N)),
}

# 渐近 β_N → 4（N 大）
beta_N_asymp = sp.simplify(sp.limit(beta_N, N, sp.oo))
R["beta_N_asymptotic"] = {
    "limit_N_to_inf": str(beta_N_asymp),
    "claim": "β_N → 4（幂律 N⁴ 的斜率）——框架「跑动在 N」是幂律，不是对数",
}

# ---------------------------------------------------------------------------
# (2) β_N vs β_μ（幂律 vs 对数）
# ---------------------------------------------------------------------------
# 标准 β_μ = b₁/(8π²)，SU(3) b₁=7、U(1)超荷 b'=123/50
b3 = 7
beta_mu_SU3 = b3 / (8 * sp.pi ** 2)
b_prime = sp.Rational(123, 50)
beta_mu_U1 = b_prime / (8 * sp.pi ** 2)
R["beta_N_vs_beta_mu"] = {
    "beta_N_slope": "→ 4（幂律，N 上，d ln S₄/d ln N）",
    "beta_mu_SU3": float(beta_mu_SU3),
    "beta_mu_U1_hypercharge": float(beta_mu_U1),
    "type_difference": "β_N 是「幂律的斜率」（4，无量纲指数）；β_μ 是「对数的斜率」（b₁/8π²≈0.089，常数）——两者不同型（幂律 vs 对数），差 ~45 倍",
}

# 数值验证 β_N
Ns = np.array([16, 32, 64, 128, 256, 512, 1024])
S4s = Ns ** 4 / 48 + Ns ** 3 / 12 + Ns ** 2 / 6 + Ns / 6
beta_N_num = np.gradient(np.log(S4s), np.log(Ns))
R["beta_N_numeric"] = {
    "N_list": Ns.tolist(),
    "beta_N": beta_N_num.tolist(),
    "converging_to_4": bool(abs(beta_N_num[-1] - 4) < 0.01),
}

# ---------------------------------------------------------------------------
# (3) 维度嬗变：幂律跑动给不出 QCD 式 Λ 涌现（诚实）
# ---------------------------------------------------------------------------
R["dimensional_transmutation_honest"] = {
    "QCD_template": "Λ_QCD = μ₀ e^{-8π²/(b₁g²(μ₀))} —— 来自「对数跑动」1/g² ∝ ln μ 的解",
    "framework_power_law": "框架 1/g²(N) ∝ S₄(N) ~ N⁴（幂律），不是对数 ⟹ 给不出 QCD 式的 e^{-...} 结构",
    "conclusion": "框架的维度嬗变机制 ≠ 标准 QCD（幂律 vs 对数）——「幂律 N → 量纲 Λ」的转换机制还没推出来，这是框架独有 β 修正的真卡点",
}

R["honest_conclusion"] = {
    "坐实（精确）": "β_N = d ln S₄/d ln N = N·(N³/12+N²/4+N/3+1/6)/(N⁴/48+N³/12+N²/6+N/6)，渐近 → 4（幂律）；β_μ = b₁/(8π²)≈0.089（对数常数）——两者不同型",
    "框架独有 β 修正的本质": "框架 β 是「幂律」（斜率 4，换观察者 N 流），标准 β 是「对数」（常数 b₁/8π²，换能量 μ 流）——不是「标准 β + 小修正」，是「幂律 vs 对数」的本质差异",
    "维度嬗变卡点": "QCD 的 Λ 涌现靠「对数跑动」的 e^{-8π²/(b₁g²)}；框架的「幂律跑动」给不出这个结构——框架的维度嬗变机制（幂律 → 量纲）未推，这是绝对锚（引力 G 量纲 Λ）的真卡点",
    "不设限的边界": "框架独有 β 修正已「精确定位」（幂律 β_N=4 vs 对数 β_μ=b₁/8π²），但「幂律 → 对数/量纲」的转换（维度嬗变机制）是新的开放，不是现有 β 函数的变体",
}
report(R, "exp_framework_beta_correction")
