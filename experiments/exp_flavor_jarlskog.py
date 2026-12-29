# -*- coding: utf-8 -*-
"""
Jarlskog 不变量联合检验（第十五轮，外部意见④：无参数组合量第二预言检验）

四个公式（后验组合）的联合不变量 J 对照实验——不新增自由度：
  s₁₂=e^{−3/2}、s₂₃=e^{−3/2}/λ_mod、s₁₃=e^{−9/4}/λ_mod²、δ=λ_mod mod 2π/3
  J = c₁₂c₂₃²c₁₃ s₁₂s₂₃s₁₃ sinδ（标准参数化精确公式）
实验 J_CKM = (3.00±0.09)×10⁻⁵（PDG）
"""
import numpy as np
from experiments._common import report

R = {}

lam_mod = 5.335471
lambda_mix = 1.5

# ================= 四公式预言 =================
s12 = np.exp(-lambda_mix)
s23 = np.exp(-lambda_mix) / lam_mod
s13 = np.exp(-lambda_mix**2) / lam_mod**2
delta = lam_mod % (2 * np.pi / 3)

c12 = np.sqrt(1 - s12**2)
c23 = np.sqrt(1 - s23**2)
c13 = np.sqrt(1 - s13**2)

J_pred = c12 * c23**2 * c13 * s12 * s23 * s13 * np.sin(delta)
J_exp, J_sig = 3.00e-5, 0.09e-5

R["four_predictions"] = {
    "s₁₂": round(float(s12), 4), "s₂₃": round(float(s23), 5),
    "s₁₃": round(float(s13), 6), "δ(rad)": round(float(delta), 4),
}
R["jarlskog"] = {
    "预言 J = c₁₂c₂₃²c₁₃ s₁₂s₂₃s₁₃ sinδ": float(J_pred),
    "实验 J_CKM（PDG）": f"{J_exp:.2e} ± {J_sig:.2e}",
    "差（σ）": round(float(abs(J_pred - J_exp) / J_sig), 2),
    "差（%）": round(float(abs(J_pred - J_exp) / J_exp * 100), 2),
    "读法": "四公式的组合量（无新增自由度）命中 ~0.7σ 级——若四个公式都是独立巧合，其乘积恰好对的概率更低；"
           "这是『组合约束』不是『单点命中』，但仍不闭合（四个公式本身后验）。",
}

# ================= 灵敏度：J 对各公式误差的响应 =================
R["sensitivity"] = {
    "J ∝ s₁₂·s₂₃·s₁₃·sinδ": "s₂₃ 差 0.8%（λ_mod 稀释的 5.38 vs 5.335）⟹ J 移 ~0.8%；δ 差 0.06σ ⟹ sinδ 移 ~0.1%——"
        "J 对四个公式的误差响应约 1% 级，当前 2.1% 差在公式族自身误差带内边缘",
}

report(R, "exp_flavor_jarlskog")
