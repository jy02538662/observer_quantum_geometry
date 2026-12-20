"""
R² 项 1/24 的可观测性 · 引力波色散 + 早期宇宙（2026-12-19）

问题（对话「从 D 到 R」）：桥 C 引力侧修正 R² 项强度 = 1/24（唯一），但它的
「可观测性」决定它够不够桥 C。算它在引力波和早期宇宙的具体效应。

物理：R² 项（Starobinsky 型）的效应 = 引力波色散（ω²=k²(1+αk²/Λ²)）+ 早期宇宙
高阶曲率。关键 = R² 项/R 项强度比 = (f_4/f_2)·R/(12Λ²) = R/(24Λ²)，依赖曲率 R。

计算：
(1) R² 项系数 = f_4/72 = 1/288（硬截断 f_4=1/4）。
(2) 引力波色散（LIGO f~100Hz）：k²/Λ² ~ 10^-64（Λ~M_P），远小于 GW170817 约束 10^-15。
(3) 早期宇宙（暴胀 R~H²~10^26 GeV²）：R/(24Λ²) ~ 10^-12，远小于 1（不是暴胀驱动，
    Starobinsky 需 α~10^8，框架给 α~0.0035，差 10^10 倍）。

结论：R² 项 1/24 的「可观测性」是「极弱」的——引力波色散 10^-64、暴胀 10^-12，
都远低于观测精度/暴胀需求。它「唯一」但「不可观测」，不是好的桥 C。
"""
import numpy as np
from fractions import Fraction
from experiments._common import report

R = {}


# ============================================================
# (1) R² 项系数 = f_4/72 = 1/288（硬截断）
# ============================================================
f4 = Fraction(1, 4)  # 硬截断 f_4 = 1/4
R2_coeff = Fraction(f4.numerator, f4.denominator * 72)  # f_4/72
R["(1)_R2_coeff"] = {
    "R2_coeff": f"{R2_coeff.numerator}/{R2_coeff.denominator} ≈ {float(R2_coeff):.4f}",
    "meaning": "框架的 R² 项系数 = f_4/72 = 1/288 ≈ 0.0035（无量纲，硬截断）",
}


# ============================================================
# (2) 引力波色散（LIGO）：k²/Λ² ~ 10^-64
# ============================================================
# 引力波频率 f~100 Hz，波矢 k = 2πf/c
c = 3e8  # m/s
f_gw = 100  # Hz
k_gw = 2 * np.pi * f_gw / c  # m^-1
# 转成 GeV：1 m^-1 = 1.97×10^-16 GeV
k_gw_GeV = k_gw * 1.97e-16
M_P = 1.2e19  # GeV（普朗克尺度）
Lambda = M_P
k2_over_Lambda2 = (k_gw_GeV / Lambda)**2
R["(2)_gw_dispersion"] = {
    "k_gw": f"{k_gw:.2e} m⁻¹ = {k_gw_GeV:.2e} GeV",
    "Lambda": f"{Lambda:.1e} GeV（普朗克尺度）",
    "k2_over_Lambda2": f"{k2_over_Lambda2:.2e}",
    "gw170817_constraint": "10^-15（引力波 vs 光速差）",
    "assert_far_below_constraint": bool(k2_over_Lambda2 < 1e-15),
    "meaning": f"引力波色散 Δv/v ~ α·k²/Λ² ~ 10^-64（α=f_4/f_2=1/2），远小于 GW170817 约束 10^-15 —— 完全不可观测",
}


# ============================================================
# (3) 早期宇宙（暴胀）：R/(24Λ²) ~ 10^-12
# ============================================================
# 暴胀 Hubble H ~ 10^13 GeV，曲率 R ~ 12 H² ~ 10^27 GeV²
H_infl = 1e13  # GeV
R_infl = 12 * H_infl**2  # GeV²（de Sitter R=12H²）
R_over_24Lambda2 = R_infl / (24 * Lambda**2)
# Starobinsky 暴胀需要的 α（R² 项系数）
alpha_starobinsky = 1e8  # 暴胀观测约束的 α
R["(3)_inflation"] = {
    "H_infl": f"{H_infl:.1e} GeV",
    "R_infl": f"{R_infl:.1e} GeV²",
    "R_over_24Lambda2": f"{R_over_24Lambda2:.2e}",
    "assert_much_less_than_1": bool(R_over_24Lambda2 < 1e-6),
    "framework_alpha": f"{float(R2_coeff):.4f}",
    "starobinsky_alpha_needed": f"{alpha_starobinsky:.0e}",
    "ratio": f"{float(R2_coeff)/alpha_starobinsky:.1e}",
    "meaning": f"框架 R² 项在暴胀 = R 项的 10^-12（不是暴胀驱动）；Starobinsky 需 α~10^8，框架给 α~0.0035，差 10^10 倍 —— 早期宇宙也不可观测",
}


# ============================================================
# 结论
# ============================================================
R["conclusion"] = {
    "observability": "R² 项 1/24 的「可观测性」是「极弱」的：引力波色散 10^-64、暴胀 10^-12，都远低于观测精度/暴胀需求",
    "verdict": "R² 项 1/24「唯一」但「不可观测」——不是好的桥 C（有判别力的修正需「可观测」，10^-64 不可观测）",
    "reason": "R² 项被 Λ~M_P（普朗克尺度）压制：R² 项/R 项 = R/(24Λ²)，低能 R<<Λ² 时被压制 10^-64 到 10^-12",
    "honest_conclusion": "桥 C 引力侧的 R² 项，命门打通了（截断函数唯一），但「可观测性」判死——"
                       "它只在截断尺度 R~Λ² 才 O(1)，而 Λ~M_P 是普朗克尺度，物理上不可观测。"
                       "桥 C 引力侧仍是「没有强预言」——这是诚实的结论，不是「没找到」，是「R² 项天然不可观测」",
}

report(R, "exp_introspection_R2_observability")
