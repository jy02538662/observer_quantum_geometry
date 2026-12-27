"""
Tc 的框架版骨架（2026-12-26）：Tc = 频率 = Λ/λ_pair，配对 = 打开能隙 → 模流频率缩短

框架底层：
  温度 = 频率（KMS：T = Λ/λ_mod，1.24 坐实）
  λ_mod = ln(λ_c/λ_min) = 观察者态谱的对数总频率（时间循环 2π 的离散化 + 等分角的总和）
  配对 = 交换对称态（A/B 平权，焊接坐实）凝聚 = 打开能隙 Δ_gap
  能隙桥：λ = Λ/|ε|（粗=低能）⟹ 零模 ε=0 住 λ→∞；打开能隙 ⟹ λ_max = Λ/Δ_gap

骨架：λ_pair = λ_mod − ln Δ_gap，Tc = Λ/λ_pair

本脚本算：扫 Δ_gap，看 Tc 的结构 vs 标准 BCS Tc = ω·e^{−1/λ} 的失效区（强耦合）。
"""
import numpy as np
from experiments._common import report

R = {}

# 框架参数（沿用坐实的口径）
Lambda = 1.0          # 能标（归一化）
lam_c = 207.0         # λ_c/λ_min = 207（μ/e 质量比，付费桥 2 复查 §4.3d）
lam_min = 1.0
lam_mod = np.log(lam_c / lam_min)   # 模流频率（λ_c/λ_min=207 ⟹ ln=5.3327）

R["0_framework"] = {
    "λ_mod = ln(λ_c/λ_min)": round(lam_mod, 4),
    "KMS 温度 T = Λ/λ_mod（自由态）": round(Lambda / lam_mod, 4),
    "读法": "λ_mod = 5.33 = 质量谱的模流频率（1.28 链）——温度 = 频率坐实",
}

# ============================================================
# 框架版 Tc(Δ_gap)：λ_pair = λ_mod − ln Δ_gap，Tc = Λ/λ_pair
# ============================================================
# 扫 Δ_gap（能隙，Λ 单位）
gap_ratios = [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005]
rows = []
for g in gap_ratios:
    lam_pair = lam_mod - np.log(g)   # ln Δ_gap 用 g=Δ_gap/Λ
    Tc = Lambda / lam_pair
    rows.append({"Δ_gap/Λ": g, "λ_pair": round(lam_pair, 3), "Tc=Λ/λ_pair": round(Tc, 4)})
R["1_framework_Tc"] = rows

# ============================================================
# 对照：标准 BCS Tc = ω e^{−1/λ}（λ 是配对耦合），强耦合失效
# ============================================================
omega = 0.5   # 德拜频率（手放，BCS 的输入）
lambdas_bcs = [0.3, 0.5, 1.0, 2.0, 5.0]
bcs_rows = []
for lb in lambdas_bcs:
    Tc_bcs = omega * np.exp(-1.0 / lb)
    bcs_rows.append({"λ": lb, "Tc_BCS=ωe^{−1/λ}": round(Tc_bcs, 4)})
R["2_bcs_contrast"] = {
    "BCS Tc（ω=0.5 手放）": bcs_rows,
    "强耦合失效": "λ=5 时 e^{−1/5}=0.82 几乎不衰减，Tc≈ω——BCS 的指数衰减在强耦合区失效（三条换算路线判负的根）",
}

R["verdict"] = {
    "骨架": "Tc = Λ/(λ_mod − ln Δ_gap)——配对打开能隙 Δ_gap，谱上端 λ_max=Λ/Δ_gap，模流频率从 λ_mod 缩到 λ_mod−lnΔ_gap，Tc 由剩下的频率定",
    "与 BCS 的区别": "BCS 的 λ→Tc 是「指数衰减 e^{−1/λ}（手放 ω）」，框架版是「对数修改 λ_mod−lnΔ_gap（现成频率）」——对数形式在「强耦合」（Δ_gap 大）不失效，只要求 Δ_gap<Λ",
    "剩余卡点（白话）": "Δ_gap 和 λ_d 的关系——BCS 用 Δ_gap=ω·e^{−1/λ}（指数，失效），框架版 Δ_gap 应该从「尺度破缺 2−δ_N」（质量=尺度破缺，三合一）出，而不是指数。这是下一步要钉的：Δ_gap(λ_d) 的框架版",
}
report(R, "exp_tc_frequency_skeleton")
