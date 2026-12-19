"""
C-1 R1 = 7/(3e^{δ₄}) 的形式化拆解（2026-12-19）

把 R1 候选链拆成 5 步，逐步标注「坐实/候选/缺结构等式」，钉死形式化缺口。
链：A=B 恒等式 ⟹ R1 = 7/(3e^{λ_mod}λ_min^{1/2}) ⟹ [e^{λ_mod}λ_min^{1/2} = e^{δ₄}] ⟹ R1 = 7/(3e^{δ₄})
关键中间等式：λ_mod = δ₄ + ½ln(1/λ_min)（差 0.13%）
  vs λ_mod 精确定义 ln(1/λ_min) − ln(ln(λ_c/λ_min))
  ⟺ 双对数项 ln(ln(λ_c/λ_min)) = ½ln(1/λ_min) − δ₄（差 0.11%）——形式化缺口的精确位置
"""
import numpy as np
from experiments._common import report

R = {}

N = 128
lam_min = 2 - 2 * np.cos(np.pi / (N + 1))
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(2.0 / lam_min))
eL = float(np.exp(lam_mod))
d4 = 2 * np.cos(np.pi / 5)

R["chain"] = {
    "步1 A=B（3R2 = 1/λ_min^{1/2}）": {"差%": round((3 * 0.4625 * eL / 7 - 1 / np.sqrt(lam_min)) / (1 / np.sqrt(lam_min)) * 100, 3), "档": "候选观察"},
    "步2 e^{λ_mod}λ_min^{1/2} = e^{δ₄}": {"差%": round((eL * np.sqrt(lam_min) - np.exp(d4)) / np.exp(d4) * 100, 3), "档": "候选"},
    "步3 等价式 λ_mod = δ₄ + ½ln(1/λ_min)": {"差%": round((d4 + 0.5 * np.log(1 / lam_min) - lam_mod) / lam_mod * 100, 3), "档": "候选"},
    "步4 δ₄ = 2cos(π/5)，切刀读法 N=d=4": {"档": "候选读法（今天形式化）"},
    "步5 R1 = 7/(3e^{δ₄}) vs 观测": {"差%": round((7 / (3 * np.exp(d4)) - 0.4625) / 0.4625 * 100, 3), "档": "候选（0.03%）"},
}

# 形式化缺口的精确位置：双对数项 vs 半对数项−δ₄
doub = np.log(np.log(2.0 / lam_min))
half_minus_d4 = 0.5 * np.log(1.0 / lam_min) - d4
R["gap"] = {
    "λ_mod 精确定义的双对数项 ln(ln(λ_c/λ_min))": doub,
    "步3 要求的 ½ln(1/λ_min) − δ₄": half_minus_d4,
    "差%": (half_minus_d4 - doub) / doub * 100,
    "缺口钉死": "ln(ln(λ_c/λ_min)) = ½ln(1/λ_min) − δ₄ 无结构来源——λ_c=2（二分）、δ₄（4D 层级）、"
              "双对数（观察者截断）三者的关系是 R1 候选链里唯一没有推导的一环",
}

R["honest_conclusion"] = {
    "形式化现状": "5 步链里步 4（切刀读法）今天已形式化到『区分=二分=切刀 ⟹ N=d ⟹ δ₄』（缺零点分母=段数的最后一步）；"
              "步 3 的『双对数 = 半对数 − δ₄』是纯数值候选，无结构等式——R1 形式化卡在这一步",
    "两条可能的路": "① 从 λ_mod 精确定义证 ln(ln(λ_c/λ_min)) = ½ln(1/λ_min) − δ₄（需要 δ₄ 进入双对数的机制）；"
              "② 绕开 A=B：直接正推 R1 = 7/(3e^{δ₄}) 的『7 方向/3 色』组合（与 R 链 7 稀释方向相反，需解释）",
    "三档": "步1-3【候选观察/候选，0.11-0.2%】；步4【候选读法】；步5【候选 0.03%】——整链未形式化，缺口 = 步3 的双对数等式",
}
report(R, "exp_C1_R1_formalization")
