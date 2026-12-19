"""
C-1 B 的正推尝试：R3 = 1/λ_min^{1/2} 的结构来源（2026-12-19）

方法：把 A=B 一致性（3R2 = 1/λ_min^{1/2}，差 0.2%）当恒等式候选，代数化简：
  3·R1·e^{λ_mod}/7 = 1/λ_min^{1/2}  ⟺  R1 = 7/(3·e^{λ_mod}·λ_min^{1/2})
  且 e^{λ_mod}·λ_min^{1/2} 数值 ≈ 5.045 ≈ e^φ（φ=黄金比=δ₄=2cos(π/5)，框架 Jones index 谱值 δ₄²=2.618）
  ⟹ 候选 R1 = 7/(3·e^{δ₄})，R3 = e^{λ_mod−δ₄}
本脚本逐环检验：δ₄ 定义、R1 候选命中、R3 = e^{λ_mod−δ₄}、λ_mod 的替代表达、敏感度。
"""
import numpy as np
from experiments._common import report

R = {}

N = 128
lam_min = 2 - 2 * np.cos(np.pi / (N + 1))
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(2.0 / lam_min))
eL = float(np.exp(lam_mod))

# ---------- ① δ₄ = 2cos(π/5) = φ（黄金比），框架已有（Jones index δ₄²=2.618） ----------
d4 = 2 * np.cos(np.pi / 5)
phi = (1 + np.sqrt(5)) / 2
R["1_delta4"] = {
    "δ₄ = 2cos(π/5)": d4, "φ = 黄金比": phi, "相等": bool(abs(d4 - phi) < 1e-12),
    "δ₄² = 4cos²(π/5) = φ² = Jones index(N=4)": d4**2,
    "框架已有": "12-18 审计：δ₄²=2.618 = 黄金比子因子 index（Jones index 谱值）",
}

# ---------- ② e^{λ_mod}·λ_min^{1/2} ≈ e^φ（A=B 的代数内核） ----------
prod = eL * np.sqrt(lam_min)
R["2_product"] = {
    "e^{λ_mod}·λ_min^{1/2}": prod,
    "e^{δ₄} = e^φ": float(np.exp(d4)),
    "差%": (prod - np.exp(d4)) / np.exp(d4) * 100,
    "读数": "A=B ⟺ e^{λ_mod}·λ_min^{1/2} = 7/(3R1)；观测 R1 反推 7/(3R1) = 5.045，"
            "e^φ = 5.0435——e^{λ_mod}·λ_min^{1/2} = 5.055 vs e^φ 差 0.22%",
}

# ---------- ③ R1 候选 = 7/(3e^{δ₄}) ----------
R1_cand = 7 / (3 * np.exp(d4))
R1_obs = 2.16 / 4.67
R["3_R1_candidate"] = {
    "R1 候选 = 7/(3·e^{δ₄})": R1_cand,
    "R1 观测 = m_u/m_d": R1_obs,
    "差%": (R1_cand - R1_obs) / R1_obs * 100,
    "m_u 敏感性（候选对应 m_u）": [round(mu / 4.67, 4) for mu in [2.10, 2.14, 2.16, 2.18]],
    "读数": "R1 候选 0.4627 vs 观测 0.4625 差 0.04%，且 m_u≈2.16 处精确——在输入误差带内",
}

# ---------- ④ R3 = e^{λ_mod−δ₄}（A 与 R1 候选的组合化简） ----------
R3_obs = 173.0 / 4.18
R3_cand = float(np.exp(lam_mod - d4))
R["4_R3_candidate"] = {
    "R3 候选 = e^{λ_mod−δ₄}": R3_cand,
    "R3 观测 m_t/m_b": R3_obs,
    "差%": (R3_cand - R3_obs) / R3_obs * 100,
    "B 候选 1/λ_min^{1/2} 差%": (1 / np.sqrt(lam_min) - R3_obs) / R3_obs * 100,
    "读数": "R3 = e^{λ_mod−δ₄} = 41.16（差 0.56%）≈ 1/λ_min^{1/2} = 41.06（差 0.78%）——两候选一致 0.2%，观测在两者之间",
}

# ---------- ⑤ λ_mod 替代表达 ----------
alt = d4 + 0.5 * np.log(1 / lam_min)
R["5_lam_mod_alt"] = {
    "λ_mod 精确定义": lam_mod,
    "δ₄ + ½ln(1/λ_min)": alt,
    "差%": (alt - lam_mod) / lam_mod * 100,
    "读数": "λ_mod ≈ δ₄ + ½ln(1/λ_min) 差 0.04%——若精确成立，λ_mod 的第二定义（经第一代层级 δ₄）",
}

R["honest_conclusion"] = {
    "B 正推的结果": "A=B 一致性当恒等式 ⟹ R1 = 7/(3e^{δ₄})（命中 0.04%，在 m_u 输入误差带内）+ R3 = e^{λ_mod−δ₄}（0.56%）"
                "——B 没有给出『为什么 R3=1/√λ_min』的正推，但把问题传给了 R1：R1 从『输入参数』变『框架常数候选』（7、3、δ₄）",
    "关键缺口": "δ₄（N=4 的 Chebyshev 值 = 黄金比）与第一代的对应没有结构等式——N=4 为什么是第一代层级？"
                "（4 = 3+1 时空维度？4 = 2² 二元闭环？）正推到此卡住",
    "三档": "δ₄=φ【定义+框架已有（Jones index 谱值）】；R1=7/(3e^{δ₄})【候选，0.04% 命中，缺 δ₄↔第一代结构等式】；"
            "R3=e^{λ_mod−δ₄}【候选，0.56%，同一缺口的投影】；A=B 恒等式【候选观察 0.2%】",
}
report(R, "exp_C1_R3_dual_B")
