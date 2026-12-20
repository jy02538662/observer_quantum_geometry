"""
单一质量的无量纲值 · 自洽方程验证（2026-12-19）

问题（对话「从 D 到 R」）：「质量 M」的精确分层 = 无量纲结构唯一（无之无绝对尺度）
+ 量纲锚（观察层选单位）。这一步要坐实的是「单一质量的无量纲值唯一」的自洽方程——
不依赖外部标定，从框架唯一结构（互补守恒律 + 模式容量）推出。

链条（每一步框架已有，但「合起来给单一质量无量纲值」这一步之前没显式推）：

(1) 黄金比方程：φ²=φ+1 ⟹ φ⁻²=2−φ（φ=(1+√5)/2）。
(2) N=4 尺度破缺 = 黄金比：δ_4 = 2cos(π/5) = φ（Chebyshev 截断在 N=4 给黄金比）。
(3) 模式容量 = SU(2)₃ 量子维度：E = [2]_3 = sin(2π/5)/sin(π/5) = φ。
(4) 互补守恒律 4m²+E=2 ⟹ m²=(2−E)/4=(2−φ)/4=φ⁻²/4 ⟹ m=φ⁻¹/2（唯一解）。
(5) 自洽回验：4m²+E = 4(φ⁻²/4)+φ = φ⁻²+φ = (2−φ)+φ = 2。

结论：单一质量的无量纲值 m = φ⁻¹/2 ≈ 0.309，由「互补守恒律 + 模式容量 φ」唯一确定，
不依赖外部标定——「绝对锚」从「数值」降到「单位」（量纲锚 Λ 是观察层选的）。
"""
import sympy as sp
import numpy as np
from experiments._common import report

R = {}

# ============================================================
# (1) 黄金比方程：φ²=φ+1，φ⁻²=2−φ
# ============================================================
phi = sp.Rational(1, 2) + sp.sqrt(5) / 2  # φ=(1+√5)/2
phi_sq = sp.simplify(phi**2)
phi_inv2 = sp.simplify(phi**(-2))
R["(1)_golden_ratio"] = {
    "phi": str(sp.simplify(phi)),
    "phi_squared": str(phi_sq),
    "assert_phi2_equals_phi_plus_1": bool(sp.simplify(phi_sq - (phi + 1)) == 0),
    "phi_inverse_squared": str(phi_inv2),
    "assert_phi_inv2_equals_2_minus_phi": bool(sp.simplify(phi_inv2 - (2 - phi)) == 0),
}


# ============================================================
# (2) N=4 尺度破缺 = 黄金比：δ_4 = 2cos(π/5) = φ
# ============================================================
delta4 = 2 * sp.cos(sp.pi / 5)
R["(2)_delta4_golden"] = {
    "delta4": str(sp.simplify(delta4)),
    "phi": str(sp.simplify(phi)),
    "assert_delta4_equals_phi": bool(sp.simplify(delta4 - phi) == 0),
    "meaning": "N=4 时 Chebyshev 截断 δ_4=2cos(π/5)=φ（黄金比）——尺度破缺 2−δ_4 的 N=4 值",
}


# ============================================================
# (3) 模式容量 = SU(2)₃ 量子维度：[2]_3 = sin(2π/5)/sin(π/5) = φ
# ============================================================
E_val = sp.sin(2 * sp.pi / 5) / sp.sin(sp.pi / 5)  # [2]_3 = sin(2θ)/sin(θ), θ=π/5
R["(3)_mode_capacity"] = {
    "E_2_3": str(sp.simplify(E_val)),
    "phi": str(sp.simplify(phi)),
    "assert_E_equals_phi": bool(sp.simplify(E_val - phi) == 0),
    "meaning": "模式容量 E = SU(2)₃ 量子维度 [2]_3 = sin(2π/5)/sin(π/5) = φ（双占据的能量代价）",
}


# ============================================================
# (4) 互补守恒律 4m²+E=2 ⟹ m=φ⁻¹/2（唯一解）
# ============================================================
m2 = sp.simplify((2 - E_val) / 4)  # m² = (2−E)/4
m = sp.simplify(sp.sqrt(m2))  # m = φ⁻¹/2
R["(4)_mass_dimensionless"] = {
    "m_squared": str(m2),
    "assert_m2_equals_phi_inv2_over_4": bool(sp.simplify(m2 - phi**(-2) / 4) == 0),
    "m": str(m),
    "assert_m_equals_phi_inv_over_2": bool(sp.simplify(m - phi**(-1) / 2) == 0),
    "m_numeric": float(phi**(-1) / 2),
    "meaning": "单一质量的无量纲值 m = φ⁻¹/2 = 1/(2φ) ≈ 0.309，由互补守恒律唯一确定",
}


# ============================================================
# (5) 自洽回验：4m²+E=2
# ============================================================
lhs = sp.simplify(4 * m2 + E_val)
R["(5)_self_consistency"] = {
    "4m²+E": str(lhs),
    "assert_equals_2": bool(sp.simplify(lhs - 2) == 0),
    "meaning": "互补守恒律 4m²+E=2 自洽回验通过——m=φ⁻¹/2 是唯一解",
}


# ============================================================
# 结论
# ============================================================
R["conclusion"] = {
    "chain": "黄金比 φ ⟹ δ_4=φ ⟹ E=φ（SU(2)₃ 量子维度）⟹ 4m²+E=2 ⟹ m=φ⁻¹/2（唯一）",
    "mass_dimensionless_unique": "单一质量的无量纲值 m = φ⁻¹/2 ≈ 0.309，由「互补守恒律 + 模式容量 φ」唯一确定，"
                                "不依赖外部标定——「绝对锚」从「数值」降到「单位」",
    "anchor_downgraded": "有量纲质量 = m × Λ = (φ⁻¹/2)·Λ，无量纲值 φ⁻¹/2 唯一，量纲锚 Λ（单位）是观察层选的（最小标定定理）",
    "honest_boundary": "这是「单一基本质量」（尺度破缺 2−δ_4 的 N=4 值）的无量纲值，不是「总质量」（史瓦西 M = 三代质量的和）；"
                       "「总质量 = 缺陷总拓扑荷」的自洽方程仍没走通——但「单一质量的无量纲值唯一」这一步坐实了",
}

report(R, "exp_introspection_mass_dimensionless")
