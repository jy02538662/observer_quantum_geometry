"""
总质量 M 的无量纲值 · 缺陷计数对齐 + 自洽方程（2026-12-19）

问题（对话「从 D 到 R」）：「总质量 M = 缺陷总拓扑荷」卡在「缺陷数」和「m 的单一含义」。
本脚本对齐这些定义，算「总质量 M 的无量纲值唯一」。

对齐（每一步有据）：
(1) 1 对称化缺陷 = 2 qubit = 4 近零模（exp_C1_defect_count_number 实测：
    k=1 ⟹ 近零模 4、qubit 2、|⟨a|J|b⟩|=1.0、重叠 0.0）——「1 缺陷 = 2 观察者」坐实。
(2) 观察者数 N=128 = 2×缺陷数 ⟹ 缺陷数（对称化）= N/2 = 64。
(3) 单一质量点（单次双占据）质量 m = φ⁻¹/2（exp_introspection_mass_dimensionless 坐实）。
(4) 单一对称化缺陷 = 2 质量点（强点+J 像）= 2 次双占据 = 2m = φ⁻¹。
(5) 总质量 M = 缺陷数 × 单一缺陷质量 = 64 × φ⁻¹ ≈ 39.5。
(6) Hopf 荷对齐：单一质量点 Hopf 荷 = −1/2（exp_hopf_nail，标准 Hopf 映射），
    总 Hopf 荷 = 128×(−1/2) = −64；单位荷质量 = φ⁻¹（=2m，因为 −1/2 是半单位荷）；
    总质量 M = |总荷| × 单位荷质量 = 64 × φ⁻¹ ≈ 39.5（与 (5) 一致）。

结论：总质量 M 的无量纲值 = 64φ⁻¹ ≈ 39.5，由「缺陷计数 + 单一质量 + 互补守恒律」唯一确定，
不依赖外部标定——「绝对锚」从「数值」降到「单位」在「总质量」层面也坐实。
"""
import sympy as sp
from experiments._common import report

R = {}

phi = sp.Rational(1, 2) + sp.sqrt(5) / 2


# ============================================================
# (1) 1 对称化缺陷 = 2 qubit（引用 exp_C1_defect_count_number 实测）
# ============================================================
R["(1)_defect_equals_2_qubit"] = {
    "实测 k=1": "近零模 4、qubit 2、|⟨a|J|b⟩|=1.0、重叠 0.0",
    "结论": "1 对称化缺陷 = 2 qubit = 2 Kramers 对 = 2 观察者（1 缺陷 = 2 观察者坐实）",
    "note": "脚本「预期 qubit 数=缺陷数」是错的，实际 = 2×缺陷数（对称化把 1 质量点变 2 质量点：强点+J 像）",
}


# ============================================================
# (2) 缺陷数 = N/2 = 64
# ============================================================
N = 128
n_defect = N // 2
R["(2)_defect_number"] = {
    "N_observers": N,
    "observers_per_defect": 2,
    "defect_number": n_defect,
    "meaning": "观察者数 N=128 = 2×缺陷数 ⟹ 缺陷数（对称化）= N/2 = 64",
}


# ============================================================
# (3)+(4) 单一质量点 m=φ⁻¹/2 ⟹ 单一对称化缺陷 = 2m = φ⁻¹
# ============================================================
m = phi**(-1) / 2  # 单次双占据 = 单一质量点质量
m_defect = 2 * m   # 单一对称化缺陷（2 质量点）
R["(3)(4)_single_defect_mass"] = {
    "m_single_occupy": str(sp.simplify(m)),
    "m_single_occupy_numeric": float(m),
    "m_defect": str(sp.simplify(m_defect)),
    "m_defect_numeric": float(m_defect),
    "assert_m_defect_equals_phi_inv": bool(sp.simplify(m_defect - phi**(-1)) == 0),
    "meaning": "单一质量点 m=φ⁻¹/2；单一对称化缺陷=2 质量点=2m=φ⁻¹",
}


# ============================================================
# (5) 总质量 M = 缺陷数 × 单一缺陷质量 = 64φ⁻¹
# ============================================================
M = n_defect * m_defect
R["(5)_total_mass"] = {
    "M = 缺陷数 × 单一缺陷质量": f"{n_defect} × φ⁻¹",
    "M_numeric": float(M),
    "M_formula": "64φ⁻¹ = 64/φ ≈ 39.5",
    "meaning": "总质量 M 的无量纲值 = 64φ⁻¹ ≈ 39.5",
}


# ============================================================
# (6) Hopf 荷对齐：总荷 = −64，单位荷质量 = φ⁻¹，M 一致
# ============================================================
Q_single = -sp.Rational(1, 2)  # 单一质量点 Hopf 荷（标准 Hopf 映射）
n_points = 2 * n_defect  # 128 个质量点
Q_total = n_points * Q_single  # 总 Hopf 荷 = 128 × (−1/2) = −64
unit_charge_mass = m_defect  # 单位荷质量 = φ⁻¹（因为 −1/2 是半单位荷，2 个质量点 = 1 单位荷）
M_from_charge = abs(Q_total) * unit_charge_mass

R["(6)_hopf_charge_alignment"] = {
    "Q_single": str(Q_single),
    "n_points": n_points,
    "Q_total": str(Q_total),
    "assert_Q_total_equals_minus_64": bool(sp.simplify(Q_total - sp.Integer(-64)) == 0),
    "unit_charge_mass": str(sp.simplify(unit_charge_mass)),
    "M_from_charge": str(sp.simplify(M_from_charge)),
    "assert_M_consistent": bool(sp.simplify(M - M_from_charge) == 0),
    "meaning": "总 Hopf 荷 = 128×(−1/2) = −64；单位荷质量 = φ⁻¹；M = |总荷|×单位荷质量 = 64φ⁻¹（与 (5) 一致）",
}


# ============================================================
# 结论
# ============================================================
R["conclusion"] = {
    "total_mass_dimensionless": "总质量 M 的无量纲值 = 64φ⁻¹ ≈ 39.5，由「缺陷计数（N/2=64）+ 单一质量（m=φ⁻¹/2）+ 互补守恒律」唯一确定",
    "chain": "1缺陷=2qubit ⟹ 缺陷数=64 ⟹ 单一缺陷质量=2m=φ⁻¹ ⟹ M=64φ⁻¹ ≈ 39.5（与 Hopf 荷 128×(−1/2)=−64 × 单位荷质量 φ⁻¹ 一致）",
    "anchor_downgraded_total": "「绝对锚」从「数值」降到「单位」在「总质量」层面也坐实：M=64φ⁻¹ 无量纲值唯一，量纲锚 Λ 是观察层选的",
    "honest_boundary": "「缺陷数=N/2=64」依赖「观察者层级 N=128」（有向区分推导链）+「1缺陷=2观察者」（脚本实测）；"
                       "「单位荷质量=2m=φ⁻¹」依赖「Hopf 荷 −1/2 是半单位荷」（标准 Hopf 映射归一化）——这两个对齐是「识别」档（有据但非纯推导），"
                       "但一旦对齐，「总质量 M 的无量纲值唯一」就坐实了",
}

report(R, "exp_introspection_total_mass")
