"""
边界值裁决（B 线卡点）：同一 F² 矩在三种 f 选择下的统一 + 内容因子 + 数值裁决

关键结构发现（统一两条口径）：F² 项系数 ∝ ∫₀^∞ u·f″(u) du（f = 截断函数，
分部积分 = f(0) − f(∞) + 边界项）。三个 f 选择：
  f_hard(u) = (1/u)χ_{[λ_min,λ_c]}：∫u f″du = 0（体项+边界 δ 精确抵消，谱流脚本已证）
  f_soft(u) = 1/(u+λ_min)：∫u f″du = f(0) − f(∞) = 1/λ_min（软截断）
  f_smooth（CC 光滑）：∫u f″du = O(1)（≈1 量级，标准 CC 取法）
⟹ 两条「耦合口径」其实是同一条路：
  g² = 6π²/∫u f″du = { 0（硬）/ 6π²λ_min（软 f_A）/ 6π²（光滑，CC） }（1/4 约定）

本脚本：
  (1) 符号验证 ∫u f″du 在三个 f 下的值（分部积分，sympy）
  (2) 数值：软截断 g²=6π²λ_min=0.035（1/4 约定）vs SM g₁²/g₂²/g₃²——残差如实报告
  (3) 内容因子测试：SM 费米子含量 tr_{H_F}(生成元²)（含 ν_R，一代→三代），
      g_i² = 6π²λ_min/C_i 两种装配（1/4 与 1/2 约定）——残差如实报告
  (4) N≈96≈dim H_F 候选观察（记录，不解读）
  (5) 裁决结论：机制统一（f 选择决定 F² 矩），数值仍不匹配——开放点精确化为
      「框架 f=E 内生 ⟹ F²=0；需要 f 矩 O(1) 的新结构」
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ------------------------------------------------------------------
# (1) 符号验证：∫₀^∞ u·f″(u) du 在三个 f 下的值
# ------------------------------------------------------------------
u, lam_min = sp.symbols("u lambda_min", positive=True)

# f_soft = 1/(u+λ_min)：∫u f''du = [u f' − f]₀^∞ = f(0) − f(∞) = 1/λ_min
f_soft = 1 / (u + lam_min)
fpp = sp.diff(f_soft, u, 2)
boundary = sp.limit(u * sp.diff(f_soft, u) - f_soft, u, sp.oo) - sp.limit(u * sp.diff(f_soft, u) - f_soft, u, 0)
R["F2_moment_soft"] = {
    "∫u f''du = [u f' − f]_0^∞": sp.srepr(sp.simplify(boundary)),
    "equals_1_over_lambda_min": sp.simplify(boundary - 1 / lam_min) == 0,
}

# f_hard = (1/u)χ：谱流已证 ∫u f''du = 0（体项+边界 δ 抵消）——引用
R["F2_moment_hard"] = {"value": 0.0, "source": "exp_gauge_coupling_spectral_flow（体项+边界 δ 精确抵消，已符号验证）"}

# f_smooth（CC）：O(1)
R["F2_moment_smooth"] = {"value": "O(1)", "source": "CC 光滑截断（标准取法，∫u f''du ≈ 1 量级）——框架无此 f"}

# ------------------------------------------------------------------
# (2) 数值：软截断 g² 与残差
# ------------------------------------------------------------------
def lam_min_of(N):
    return 2 - 2 * np.cos(np.pi / (N + 1))

N = 128
lm = lam_min_of(N)
g2_soft_14 = 6 * np.pi ** 2 * lm          # 1/4 约定
g2_soft_12 = 12 * np.pi ** 2 * lm         # 1/2 约定
alpha, sw2, alphas = 1 / 127.955, 0.23122, 0.1179
g1sq = 4 * np.pi * alpha / (1 - sw2)
g2sq = 4 * np.pi * alpha / sw2
g3sq = 4 * np.pi * alphas
R["soft_cutoff_values"] = {
    "g2_soft_N128_convention_1over4": float(g2_soft_14),
    "g2_soft_N128_convention_1over2": float(g2_soft_12),
    "SM": {"g1sq": float(g1sq), "g2sq": float(g2sq), "g3sq": float(g3sq)},
    "residuals_1over2": {"g1": float(g1sq / g2_soft_12), "g2": float(g2sq / g2_soft_12), "g3": float(g3sq / g2_soft_12)},
}

# ------------------------------------------------------------------
# (3) 内容因子：tr_{H_F}(生成元²)（SM 含量，含 ν_R，每代 ×3）
# ------------------------------------------------------------------
# 每代（Weyl 态计数）：q_L(3色×2弱)、u_R(3)、d_R(3)、ℓ_L(2弱)、e_R(1)、ν_R(1)
# C₃ = Σ 色三重态 × T(3)=1/2：每代三重态数 = 2(弱二重态内)+1+1 = 4 ⟹ C₃/gen = 4·(1/2)=2
# C₂ = Σ 弱二重态 × T(2)=1/2：每代二重态数 = q_L(3色)+ℓ_L(1) = 4 ⟹ C₂/gen = 4·(1/2)=2
# C₁ = Σ (Y/2)²：每代 = 6·(1/6)²+3·(2/3)²+3·(1/3)²+2·(1/2)²+1·1² = 1/6+4/3+1/3+1/2+1 = 10/3
C = {"C3_per_gen": 2.0, "C2_per_gen": 2.0, "C1_per_gen": 10 / 3.0, "generations": 3}
C3, C2, C1 = 6.0, 6.0, 10.0 / 1.0
R["content_factors"] = {
    "per_generation": C,
    "with_3_generations": {"C3": C3, "C2": C2, "C1": C1},
    "note": "C₁=3×(10/3)=10（= Σ(Y/2)² 三代）；C₃=C₂=6",
}

# 装配测试：g_i² = 12π²λ_min/C_i（1/2 约定 + 内容因子）与 12π²λ_min（无内容因子）
g2_nocontent = g2_soft_12
tests = {
    "no_content_factor": {g: float(g1sq if g == 'g1' else g2sq if g == 'g2' else g3sq) / g2_nocontent for g in ['g1', 'g2', 'g3']},
    "with_content_factor": {
        "g1": float(g1sq / (g2_soft_12 / C1)), "g2": float(g2sq / (g2_soft_12 / C2)), "g3": float(g3sq / (g2_soft_12 / C3)),
    },
}
R["content_factor_test"] = tests

# ------------------------------------------------------------------
# (4) N≈96≈dim H_F 候选观察（记录，不解读）
# ------------------------------------------------------------------
N96 = 96
g2_N96 = 12 * np.pi ** 2 * lam_min_of(N96)
R["candidate_observation_N96"] = {
    "dim_H_F_with_nuR": 96,
    "g2_1over2_convention_at_N96": float(g2_N96),
    "g1sq_SM": float(g1sq),
    "ratio": float(g1sq / g2_N96),
    "status": "g₁² ≈ 12π²λ_min(N=96) 差 ~2.7%——但 g₂、g₃ 不匹配（3.4×/11.9×）；且加内容因子后该巧合消失。记录为候选观察，不解读（可能是巧合或 N 选择另有结构）",
}

# ------------------------------------------------------------------
# (5) 裁决结论
# ------------------------------------------------------------------
R["honest_verdict"] = {
    "统一（坐实）": "两条「耦合口径」= 同一 F² 矩 ∫u f″du 在 f_hard/f_soft/f_smooth 下的三个值（0 / 1/λ_min / O(1)）——机制统一，非两条独立路",
    "数值裁决（诚实）": "软截断 g²(1/2 约定)=0.070 或 (1/4)=0.035 均比 SM 小 3~40 倍；内容因子不救（反而更远，除了无内容因子的 N=96 巧合）；6π² 光滑限比 SM 大 40~460 倍——三个 f 选择无一匹配",
    "开放点精确化": "框架的 f=E（内生，硬）⟹ F²=0（谱流）；要规范动力学需要「f 矩 O(1) 的新结构」——即 f 不能是框架现在这个 E，或者 F² 项另有来源（内涨落圈图全版含更多热核系数？）",
    "候选记录": "N≈96≈dim H_F 与 g₁² 的 2.7% 巧合（仅 U(1)、仅无内容因子装配）——留档，不做解读（AGENTS 第 7 条）",
    "裁决结果": "边界值问题没解决，但问题被精确化：不是「哪条口径对」，是「框架的 f 选择给不出 O(1) 的 F² 矩」——下一步需要新结构（f 的框架内生修改，或 F² 的别样来源）",
}
report(R, "exp_boundary_adjudication")
