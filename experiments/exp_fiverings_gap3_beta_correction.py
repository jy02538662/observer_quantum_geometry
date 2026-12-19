"""
五环·第 3 步：框架独有 β 修正 = 离散谱和 vs arcsine 连续积分的本质差异

把「框架独有 β 修正」从「未算」推到「严格定位」：标准 β 函数的 F² 系数来自
连续谱积分（arcsine 密度），框架的来自离散谱和（Chebyshev 零点）。两者对奇异核
x^{-4} 的 N 标度根本不同——这是「框架独有 β 修正」的精确数学实质。

三个严格命题：

  命题 1（S_4 精确渐近）：S_4 = Σ_{k=1}^{N} 1/λ_k⁴ = (N+1)⁴/48 · (1+O(1/N))，N 偶。
      证明：S_4 = (1/16)Σ sec⁴(kπ/(N+1))，成对对称 ⟹ (1/8)Σ_{k=1}^{m} sec⁴；
      sec⁴=(1+tan²)²；Σtan²=m(2m+1)（第 2 步）；Σtan⁴=(Σtan²)²−2·C(2m+1,4)（Vieta 根平方和）；
      展开取 N=2m 的首项 = (N+1)⁴/48。

  命题 2（c_cont 精确渐近）：c_cont = ∫_{λ_min}^{2} ρ(x)x^{-4}dx = 1/(6πλ_min³)·(1+o(1))，
      ρ=1/(π√(4−x²))。x→0 奇异主项：ρ(x→0)≈1/(2π)，∫x^{-4}dx=−1/(3x³) ⟹ 1/(6πλ_min³)。

  命题 3（比值 → 0）：λ_min≈π²/(N+1)² ⟹ S_4 ~ (N+1)⁴、c_cont ~ (N+1)⁶，
      S_4/c_cont ~ π⁷/(8(N+1)²) → 0。

结论：框架 F² 系数（离散谱和 S_4 ~ N⁴）与 arcsine 连续积分（c_cont ~ N⁶）**不同阶**——
标准 β（连续谱）不是框架 β（离散谱）的 N→∞ 极限，而是另一个对象。框架独有 β 修正是
「离散采样 vs 连续密度」的本质差异，不是「标准 β + 小修正」。
"""
import sympy as sp
import numpy as np
from experiments._common import report

R = {}
m = sp.symbols("m", integer=True, positive=True)
N = sp.symbols("N", integer=True, positive=True)


# ---------------------------------------------------------------------------
# 命题 1：S_4 精确 Vieta 形式 + 渐近 (N+1)⁴/48
# ---------------------------------------------------------------------------
# Σ tan² = m(2m+1)（第 2 步 exp_fiverings_gap2 已证）
sum_tan2 = m * (2 * m + 1)
# Σ tan⁴ = (Σtan²)² − 2·Σ_{i<j} tan²_i tan²_j = (Σtan²)² − 2·C(2m+1,4)（Vieta 根平方和）
sum_tan4 = sp.expand(sum_tan2 ** 2 - 2 * sp.expand_func(sp.binomial(2 * m + 1, 4)))
# Σ_{k=1}^{m} sec⁴ = Σ(1+2tan²+tan⁴)
sum_sec4_k1tom = sp.expand(m + 2 * sum_tan2 + sum_tan4)
# S_4 = (1/16)Σ_{k=1}^{2m} sec⁴ = (1/16)·2·Σ_{k=1}^{m} sec⁴ = (1/8)Σ sec⁴
S4_exact = sp.expand(sum_sec4_k1tom / 8)

R["P1_S4_exact_vieta"] = {
    "claim": "S_4 = (1/8)Σ_{k=1}^{m} sec⁴(kπ/(2m+1)) = (1/8)[m + 2·m(2m+1) + (m²(2m+1)² − 2C(2m+1,4))]",
    "S4_exact_poly_in_m": str(S4_exact),
}

# 渐近：S_4(N=2m) 的首项 = (N+1)⁴/48
# 用 N 变量重写：m = N/2，S_4 展开，首项系数
S4_N = sp.expand(S4_exact.subs(m, N / 2))
leading = sp.expand((N + 1) ** 4 / 48)
R["P1_S4_asymptotic"] = {
    "S4_poly_in_N": str(S4_N),
    "leading_(N+1)^4/48": str(sp.expand(leading)),
    "S4_minus_leading_degree": sp.degree(S4_N - sp.expand(leading), N) if S4_N != sp.expand(leading) else -1,
    "claim": "S_4 = (N+1)⁴/48 · (1 + O(1/N))——首项 (N+1)⁴/48 由 Vieta 精确形式读出",
}

# 数值交叉验证（S_4 渐近）
def path(N):
    T = np.zeros((N, N))
    for i in range(N - 1):
        T[i, i + 1] = T[i + 1, i] = 1.0
    return np.linalg.eigvalsh(T)

num_s4 = {}
for Nv in [16, 32, 64, 128, 256]:
    lam = np.abs(path(Nv))
    s4 = np.sum(1.0 / lam ** 4)
    asym = (Nv + 1) ** 4 / 48.0
    num_s4[f"N={Nv}"] = {"S4": float(s4), "(N+1)^4/48": float(asym), "ratio": float(s4 / asym)}
R["P1_S4_numeric"] = num_s4

# ---------------------------------------------------------------------------
# 命题 2：c_cont 渐近 1/(6πλ_min³)
# ---------------------------------------------------------------------------
lam_min, lam = sp.symbols("lambda_min lambda", positive=True)
# ∫ x^{-4} dx = −1/(3x³)，主项（x→0 奇异）
# ρ(x→0) = 1/(π·√4) = 1/(2π)
integral_leading = sp.integrate(sp.Rational(1, 2) / sp.pi * lam ** (-4), lam)  # 主项被积 ≈ x^{-4}/(2π)
# 从 λ_min 积到 ∞（主项由下界 λ_min 主导）⟹ 1/(2π)·(1/(3λ_min³)) = 1/(6πλ_min³)
R["P2_ccont_leading"] = {
    "indefinite_integral_x^-4": str(integral_leading),
    "evaluated_at_lambda_min": str(sp.simplify(sp.Rational(1, 2) / sp.pi * (lam_min ** (-3) / 3))),
    "claim": "c_cont = ∫_{λ_min}^{2} ρx^{-4}dx 的 x→0 奇异主项 = 1/(6πλ_min³)（ρ(x→0)=1/(2π)）",
}

# λ_min ≈ π²/(N+1)² ⟹ c_cont ~ (N+1)⁶/(6π⁷)
ccont_leading = sp.simplify(sp.Rational(1, 6) / sp.pi / (sp.pi ** 2 / (N + 1) ** 2) ** 3)
R["P2_ccont_N_scaling"] = {
    "lambda_min_approx": "π²/(N+1)²",
    "ccont_leading_in_N": str(sp.expand(ccont_leading)),
    "claim": "c_cont ~ (N+1)⁶/(6π⁷)——N⁶ 阶（x^{-4} 奇异核在 λ_min 截断处发散更快）",
}

# 数值交叉验证
num_ccont = {}
for Nv in [16, 32, 64, 128, 256]:
    d = 2 * np.cos(np.pi / (Nv + 1)); lm = 2 - d
    x = np.linspace(lm, 2 - 1e-15, 400000)
    rho = 1.0 / (np.pi * np.sqrt(4 - x ** 2))
    ccont = np.trapezoid(rho * x ** (-4), x)
    lead = 1.0 / (6 * np.pi * lm ** 3)
    num_ccont[f"N={Nv}"] = {"ccont": float(ccont), "1/(6πλ_min³)": float(lead), "ratio": float(ccont / lead)}
R["P2_ccont_numeric"] = num_ccont

# ---------------------------------------------------------------------------
# 命题 3：比值 S_4/c_cont → 0（不同阶）
# ---------------------------------------------------------------------------
ratio_N = sp.simplify(sp.expand((N + 1) ** 4 / 48) / sp.expand(ccont_leading))
R["P3_ratio_tends_to_0"] = {
    "S4_over_ccont_leading": str(sp.simplify(ratio_N)),
    "claim": "S_4 ~ N⁴、c_cont ~ N⁶ ⟹ S_4/c_cont ~ π⁷/(8(N+1)²) → 0——离散谱和与 arcsine 积分不同阶",
    "N_scaling": "S4 ∝ N⁴ vs c_cont ∝ N⁶，差 N²",
}

# 数值
num_ratio = {}
for Nv in [16, 32, 64, 128, 256]:
    lam = np.abs(path(Nv)); s4 = np.sum(1.0 / lam ** 4)
    d = 2 * np.cos(np.pi / (Nv + 1)); lm = 2 - d
    x = np.linspace(lm, 2 - 1e-15, 400000); rho = 1.0 / (np.pi * np.sqrt(4 - x ** 2))
    ccont = np.trapezoid(rho * x ** (-4), x)
    num_ratio[f"N={Nv}"] = {"S4_over_ccont": float(s4 / ccont)}
R["P3_ratio_numeric"] = num_ratio

# ---------------------------------------------------------------------------
# 结论：框架独有 β 修正的定位
# ---------------------------------------------------------------------------
R["framework_beta_correction"] = {
    "定位": "标准 β 函数的 F² 系数 = arcsine 连续积分 c_cont ~ N⁶；框架 = 离散谱和 S_4 ~ N⁴。两者不同阶（差 N²），比值 → 0。",
    "含义": "标准 β（连续谱）不是框架 β（离散谱）的 N→∞ 极限——它们是两个不同的对象。框架独有 β 修正 = 「离散采样 vs 连续密度」的本质差异，不是「标准 β + 小修正」。",
    "对 9.9 的解释": "三个 f 选择无一匹配，根源之一 = 用 arcsine 密度积分（c_cont ~ N⁶）当框架 F² 系数，而框架的正确系数是离散谱和 S_4 ~ N⁴。两者差 N² 阶，无法用「装配系数」补平。",
    "诚实边界": "本脚本只定位「差异的本质」（不同阶），不声称「框架 β 修正给匹配 SM 的耦合」——S_4 ~ N⁴ 仍是一个 N 依赖量，绝对锚的涌现（维度嬗变）仍需 N↔μ 字典（B-3），不在本脚本内。",
}

R["honest_conclusion"] = {
    "严格（符号坐实）": "P1（S_4 Vieta 精确形式 + 渐近 (N+1)⁴/48）、P2（c_cont 主项 1/(6πλ_min³) = (N+1)⁶/(6π⁷)）、P3（比值 π⁷/(8(N+1)²)→0）——全符号",
    "独立验证发现": "S_4 ~ N⁴ vs c_cont ~ N⁶ 不同阶——「arcsine 密度对奇异核失效」从「常数因子 π³/2（x^{-2}）」升级为「不同阶（x^{-4}）」，框架 F² 系数必须用离散谱和，不能用密度积分",
    "β 修正状态": "从「未算」升级为「精确定位」：框架独有 β 修正 = 离散谱和 vs 连续积分的本质差异（不同阶），不是小修正",
    "仍未解决": "绝对锚的涌现（维度嬗变）——S_4 是 N 依赖量，N↔μ 字典（B-3）缺；本脚本不声称数值匹配 SM（守 AGENTS 第 7 条，先结构等式后数值）",
}
report(R, "exp_fiverings_gap3_beta_correction")
