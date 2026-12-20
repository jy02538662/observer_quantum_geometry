"""
无之无偏好 → 观察者-系统耦合内生？· 模流验证（2026-12-19）

问题（对话「从 D 到 R」）：真墙是「观察者-系统耦合」（径向梯度 ∂_λ n，序参量 n 依赖尺度 λ）。
之前框架判「耦合 V=0 解耦」用的是「最小原则」（Tr(D_comb⁴) 最小 ⟹ V=0；相对熵最小 ⟹ t_p=0）。

用户洞见：「无之无偏好」是「唯一性」（迹态唯一），不是「最小原则」——可能反转 V=0。

本脚本验证一个关键机制：模流（Tomita-Takesaki）。

链条：
  迹态唯一（无之无偏好）⟹ 观察者态 ρ 唯一（ρ=C/λ 尺度不变）
    ⟹ 模流 σ_t = ρ^{it} 唯一（Tomita-Takesaki：迹态唯一 ⟹ 模流唯一）
    ⟹ 模流作用在系统 D 上：σ_t(E_ij) = e^{it·ln(λ_i/λ_j)} E_ij（相位 = 尺度比，非零）
    ⟹ 「径向依赖」（n 依赖尺度 λ）= 模流的相位演化，非零、唯一

对比：
  「最小原则」（变分）⟹ V=0（解耦）—— 变分给「零」
  「迹态唯一」（代数）⟹ 模流（非零相位）—— 迹态给「唯一非零」

结论：若坐实，则「观察者-系统耦合」不是「自由输入 V_ij」，不是「最小原则 V=0」，
而是「模流」（迹态唯一的推论）——「无之无偏好」让耦合内生为唯一解。

诚实边界：模流 = 径向耦合（∂_λ n）是「识别」非「推导」；但「迹态唯一 ⟹ 模流唯一」
是「推导」（Tomita-Takesaki，标准定理）。
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}


# ============================================================
# (1) 迹态唯一 ⟹ 观察者态 ρ 唯一（引用 exp_introspection_trace_unique）
# ============================================================
R["(1)_trace_unique_rho_unique"] = {
    "trace_unique": "exp_introspection_trace_unique 已坐实：M_N 迹态空间 1 维 ⟹ 迹态唯一",
    "rho_scale_invariant": "无绝对尺度（无偏好）⟹ ρ=C/λ（函数方程唯一解）",
    "rho_unique": "ρ 由「尺度不变 + 归一化」唯一确定（C 归一化 ⟹ 唯一）",
}


# ============================================================
# (2) ρ 唯一 ⟹ 模流 σ_t = ρ^{it} 唯一（Tomita-Takesaki）
# ============================================================
N = 4
lam = [1.0, 2.0, 4.0, 8.0]  # 观察者态谱（尺度，等比 = 对数均匀，无偏好）
rho = np.diag(lam)

R["(2)_modular_flow_unique"] = {
    "modular_flow": "σ_t(x) = ρ^{it} x ρ^{−it}（Tomita-Takesaki 模流）",
    "uniqueness": "模流由迹态唯一确定（Takesaki 定理：II₁ 因子迹态唯一 ⟹ 模流唯一）",
    "rho_spectrum": "ρ = diag(λ) = diag(1,2,4,8)（等比 = 对数均匀 = 无偏好）",
    "ref": "Takesaki, Tomita-Takesaki theory (1970)",
}


# ============================================================
# (3) 模流作用在系统 D 上：σ_t(E_ij) = e^{it·ln(λ_i/λ_j)} E_ij（非零相位）
# ============================================================
t = sp.symbols("t", real=True)

# 模流在边 E_ij 上：ρ^{it} E_ij ρ^{-it} = (λ_i/λ_j)^{it} E_ij = e^{it·ln(λ_i/λ_j)} E_ij
# 验证：相位 θ_ij = ln(λ_i/λ_j)，非零（λ_i ≠ λ_j）
phases = {}
nonzero_count = 0
for i in range(N):
    for j in range(N):
        if i != j:
            theta = float(np.log(lam[i] / lam[j]))
            phases[f"θ_{i}{j} = ln(λ_{i}/λ_{j})"] = theta
            if abs(theta) > 1e-12:
                nonzero_count += 1

# 符号验证：ρ^{it} E_ij = λ_i^{it} E_ij，E_ij ρ^{-it} = λ_j^{-it} E_ij ⟹ 乘积 = (λ_i/λ_j)^{it} E_ij
lam_i, lam_j = sp.symbols("lambda_i lambda_j", positive=True)
phase_sym = sp.exp(sp.I * t * sp.log(lam_i / lam_j))
R["(3)_modular_flow_nonzero_phase"] = {
    "modular_flow_on_edge": "σ_t(E_ij) = ρ^{it} E_ij ρ^{−it} = (λ_i/λ_j)^{it} E_ij = e^{it·ln(λ_i/λ_j)} E_ij",
    "phase_formula": str(phase_sym),
    "nonzero_phases": phases,
    "count_nonzero": nonzero_count,
    "assert_nonzero_coupling": nonzero_count == N * (N - 1),
    "meaning": "模流在「不同尺度的边」上给「非零相位」——这是「径向依赖」（耦合），不是 V=0（解耦）",
}


# ============================================================
# (4) 对比：最小原则 V=0 vs 迹态唯一模流（非零）
# ============================================================
R["(4)_contrast"] = {
    "minimal_principle": {
        "机制": "变分原理（Tr(D_comb⁴) 最小、相对熵最小）",
        "结果": "V=0（解耦）——变分给「零」",
        "出处": "exp_V_from_principle / exp_V_rho_level（补三十四/三十五）",
    },
    "trace_unique_modular_flow": {
        "机制": "迹态唯一（Takesaki）⟹ 模流 σ_t=ρ^{it}",
        "结果": "非零相位 e^{it·ln(λ_i/λ_j)}（耦合）——迹态给「唯一非零」",
        "出处": "本脚本 + exp_introspection_trace_unique",
    },
    "key_distinction": "「最小」给「零」（解耦）；「唯一」给「唯一非零」（耦合）——"
                      "「无之无偏好」是「唯一性」不是「最小原则」，所以它可能给出「非零耦合」而非「V=0」",
}


# ============================================================
# (5) 结论
# ============================================================
R["(5)_conclusion"] = {
    "chain": "迹态唯一 ⟹ ρ 唯一 ⟹ 模流唯一（Takesaki）⟹ 模流在系统上给非零相位（径向耦合）",
    "verdict": "「观察者-系统耦合」的候选机制 = 模流（迹态唯一的推论），非零、唯一——"
               "「无之无偏好」让耦合内生，而非「最小原则」的 V=0 解耦",
    "reversal": "之前判 V=0 用的是「最小原则」（变分），但「无之无偏好 = 迹态唯一」是「代数结构」（非变分），"
                "它给「模流」（非零耦合），可能反转 V=0 结论",
    "honest_boundary": "「模流 = 径向耦合（∂_λ n）」是「识别」非「推导」（模流给相位演化，"
                       "是否 = 序参量 n 的径向梯度需进一步坐实）；但「迹态唯一 ⟹ 模流唯一」是「推导」（Takesaki 标准定理）。"
                       "且模流是「时间/尺度方向」（log λ），要落到「空间径向」（λ）还需「光锥 r=t」那一步",
}

report(R, "exp_introspection_modular_coupling")
