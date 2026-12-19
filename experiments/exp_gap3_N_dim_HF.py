"""
缺口三·实打实验算：N = 观察者参数 = dim H_F = 96（结构分解 + 群论纠错 + 数值检验）

用户纠正（2026-12-16）：不是「无大无小」，是「无最大无最小」——观察者范围内的大小
是有的，绝对值由观察者决定。⟹ N 是观察者参数（呼应 λ_c 正名：观察者参数不是定律推导），
N = 观察者观察的对象维数 = 标准模型费米子维数 dim H_F。

本脚本三件实打实的验算（不是聊天）：
  (1) dim H_F 的结构分解（表示论精确算，非拟合）：
      一代含 ν_R = 16 Weyl = 2(左右) × 8(味: 3色×2味 + 2轻子)
      含反粒子 = 32；三代 = 96
      完整因子分解：96 = 3(代) × 2(粒子/反粒子) × 2(左/右) × 8(味)
      三个因子 = 框架的三个 Z₂/S₃ 结构（代=S₃、共轭=K、手征=Γ）
  (2) 128 = 2⁷ 的群论纠错：
      Z₂³ 的自由度数 = 3（Γ,K,s 三个生成元）；非平凡状态数 = 2³−1 = 7
      「7 个自由度 → 2⁷」把「状态数 7」误当「自由度数 7」——群论计数错误（审计已判）
      正确：3 个自由度 → 2³ = 8 状态
  (3) 数值检验：N=96 的 g₁² vs SM 观测（N=128 对照）
"""
import sympy as sp
import numpy as np
from experiments._common import report

R = {}

# ---------------------------------------------------------------------------
# (1) dim H_F 的结构分解（表示论精确算）
# ---------------------------------------------------------------------------
# 一代（含 ν_R）Weyl 费米子：
#   左：u_L(3色) + d_L(3色) + e_L + ν_L = 8
#   右：u_R(3色) + d_R(3色) + e_R + ν_R = 8
n_left = 3 + 3 + 1 + 1      # 8
n_right = 3 + 3 + 1 + 1     # 8
one_gen_weyl = n_left + n_right     # 16
one_gen_antiparticle = one_gen_weyl * 2   # 32（含反粒子）
dim_HF = one_gen_antiparticle * 3          # 96（三代）

# 因子分解：96 = 3(代) × 2(粒子/反粒子) × 2(左/右) × 8(味结构)
factor_gen = 3            # 代 = S₃ 共轭类 = Rep(S₃) 简单对象数
factor_particle = 2       # 粒子/反粒子 = 复共轭 K（Z₂）
factor_chiral = 2         # 左/右 = 手征 Γ（Z₂）
factor_flavor = 8         # 味结构 = 3色×2味 + 2轻子 = 3+3+1+1

decomp = factor_gen * factor_particle * factor_chiral * factor_flavor
R["dim_HF_decomposition"] = {
    "one_gen_weyl": one_gen_weyl,
    "one_gen_antiparticle": one_gen_antiparticle,
    "dim_HF_three_gen": dim_HF,
    "factor_decomposition": f"{factor_gen} × {factor_particle} × {factor_chiral} × {factor_flavor}",
    "decomp_equals_96": bool(decomp == dim_HF == 96),
    "factor_meaning": "3=代(S₃) / 2=粒子反粒子(K) / 2=左右(Γ) / 8=味(3色×2味+2轻子)",
}

# 独立验证（交叉验证）：用 SU(3)×SU(2) 表示维数独立算（不套 8+8，直接用表示）
# Q_L=(3,2): 3×2=6；u_R=(3,1): 3；d_R=(3,1): 3；L_L=(1,2): 2；e_R=(1,1): 1；ν_R=(1,1): 1
ql = 3 * 2   # 6
ur = 3 * 1   # 3
dr = 3 * 1   # 3
ll = 1 * 2   # 2
er = 1 * 1   # 1
nr = 1 * 1   # 1
one_gen_indep = ql + ur + dr + ll + er + nr   # 16
dim_HF_indep = one_gen_indep * 2 * 3          # ×反粒子 ×三代 = 96
R["dim_HF_independent_representation_check"] = {
    "SU3xSU2_representation_dims": f"Q_L(3×2=6)+u_R(3)+d_R(3)+L_L(1×2=2)+e_R(1)+ν_R(1) = {one_gen_indep}",
    "one_gen_indep": one_gen_indep,
    "dim_HF_indep": dim_HF_indep,
    "matches_96": bool(dim_HF_indep == 96 and one_gen_indep == 16),
}

# ---------------------------------------------------------------------------
# (2) 128 = 2⁷ 的群论纠错
# ---------------------------------------------------------------------------
# Z₂³ 的自由度 = 3 个独立生成元（Γ, K, s）
n_free = 3
# 非平凡状态数 = 2³ − 1 = 7
n_nontrivial_states = 2 ** n_free - 1
# 正确状态数 = 2³ = 8
n_all_states = 2 ** n_free
R["group_theory_correction"] = {
    "Z2^3_free_parameters": n_free,
    "nontrivial_states = 2^3-1": n_nontrivial_states,
    "all_states = 2^3": n_all_states,
    "error_128_2^7": "「7 个自由度 → 2⁷=128」把「非平凡状态数 7」误当「自由度数 7」——群论计数错误",
    "correct": "3 个自由度 → 2³ = 8 个状态（不是 2⁷）",
    "7_is_state_count_not_degree": bool(n_nontrivial_states == 7 and n_free == 3),
}

# ---------------------------------------------------------------------------
# (3) 数值检验：N=96 vs N=128 的 g₁²，对比 SM 观测
# ---------------------------------------------------------------------------
def lambda_min(N):
    return 2 - 2 * np.cos(np.pi / (N + 1))

def g1_sq(N):
    return 12 * np.pi ** 2 * lambda_min(N)

# ⚠️ 归一化澄清（2026-12-16 交叉验证）：框架 g²=12π²λ_min 对应 SM 的「超荷耦合平方 g'²」
# = 4πα/cos²θ_W（未 GUT 归一化），不是 g₁²(GUT) = (5/3)g'²。
# g'²(M_Z) = 4π·(1/127.955)/(1−0.23122) = 0.12775；g₁²(GUT) = (5/3)·0.12775 = 0.21291。
gprime_sq = 4 * np.pi * (1 / 127.955) / (1 - 0.23122)      # 超荷 g'²（未 GUT 归一）
g1_GUT = (5 / 3) * gprime_sq                               # g₁²(GUT 归一)
R["numerical_check"] = {
    "g2_N96": float(g1_sq(96)),
    "g2_N128": float(g1_sq(128)),
    "SM_gprime_sq_hypercharge": float(gprime_sq),
    "SM_g1_sq_GUT_normalized": float(g1_GUT),
    "N96_vs_gprime_diff": f"{abs(g1_sq(96) - gprime_sq) / gprime_sq * 100:.2f}%",
    "N96_vs_g1_GUT_diff": f"{abs(g1_sq(96) - g1_GUT) / g1_GUT * 100:.2f}%",
    "N128_vs_gprime_diff": f"{abs(g1_sq(128) - gprime_sq) / gprime_sq * 100:.2f}%",
    "normalization_clarification": "框架 g² 对应「超荷 g'²」（差 2.76%），不是「GUT g₁²」（差 41.66%）——5/3 是 SU(5) 归一化，框架 U(1) 是超荷（呼应「3Y 奇偶=手征」的双倍超荷约定），之前「GUT 归一」注释是错的",
    "conclusion": "N=96 差 ~2.76%（超荷 g'²），N=128 差 ~45%——96 是观察者参数（dim H_F），128 是错误计数",
}

# ---------------------------------------------------------------------------
# (4) 结论
# ---------------------------------------------------------------------------
R["honest_conclusion"] = {
    "结构分解（坐实）": "dim H_F = 96 = 3(代)×2(反粒子)×2(左右)×8(味)——三个因子对应框架的三个 Z₂/S₃（代=S₃、共轭=K、手征=Γ），是表示论精确算，非拟合",
    "群论纠错（坐实）": "128=2⁷ 的「7」是 Z₂³ 的非平凡状态数（2³−1=7），不是自由度数（3）——「7 自由度→2⁷」是群论计数错误",
    "数值检验（坐实）": "N=96 的 g₁²=12π²λ_min(96) 差 SM 观测 ~2.7%；N=128 差更多",
    "缺口三最终答案": "N = 观察者参数 = dim H_F = 96（结构分解，非拟合）；128 是群论错误计数，不是另一个 N",
}
report(R, "exp_gap3_N_dim_HF")
