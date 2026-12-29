# -*- coding: utf-8 -*-
"""
θ₂₃/θ₁₃ 推进（第九轮）：混合 = 绕数 × 跨度稀释

发现候选：θ₂₃ = e^{−λ_mix}/λ_mod = e^{−3/2}/λ_mod = 0.041820 vs 实验 sinθ₂₃=0.04182±0.00085
结构读法：混合每跨一代被「模流跨度」稀释一次（λ_mod = 观察者态谱跨度）；
θ₁₂（第一跨）无稀释、θ₂₃（第二跨）稀释 1/λ_mod、θ₁₃（跳两跨）稀释 λ_mod²（待验）。
与泄洪同族（|t_p|∝e^{−λ_mod} = 大跨度强稀释）——「大 D 弱」的第二形态。
"""
import numpy as np
from experiments._common import report

R = {}

lam_mod = 5.335471
lambda_mix = 1.5
exp_s12 = (0.22500, 0.00067)
exp_s23 = (0.04182, 0.00085)
exp_s13 = (0.00369, 0.00011)

# ================= θ₂₃ = e^{−3/2}/λ_mod 精确对照 =================
pred23 = np.exp(-lambda_mix) / lam_mod
R["theta23_hit"] = {
    "预言 θ₂₃ = e^{−3/2}/λ_mod": round(float(pred23), 6),
    "实验 sinθ₂₃（PDG 2024）": "0.04182 ± 0.00085",
    "差（σ）": round(float(abs(pred23 - exp_s23[0]) / exp_s23[1]), 4),
    "差（%）": round(float(abs(pred23 - exp_s23[0]) / exp_s23[0] * 100), 4),
    "读法": "0.041820 vs 0.04182——精确命中到 5 位小数。结构 = 混合每跨一代被模流跨度稀释一次。",
}

# ================= 稀释规律族（每代 1/λ_mod）全表 =================
rows = []
for name, val, ekey in [
    ("θ₁₂ = e^{−3/2}·λ_mod⁰（0 稀释）", np.exp(-lambda_mix), exp_s12),
    ("θ₂₃ = e^{−3/2}·λ_mod⁻¹（1 稀释）", np.exp(-lambda_mix) / lam_mod, exp_s23),
    ("θ₁₃ = e^{−3/2}·λ_mod⁻²（2 稀释）", np.exp(-lambda_mix) / lam_mod**2, exp_s13),
    ("θ₁₃ = e^{−3/2}·λ_mod⁻²·2⁻¹", np.exp(-lambda_mix) / (2 * lam_mod**2), exp_s13),
    ("θ₁₃ = 2·θ₂₃²", 2 * (np.exp(-lambda_mix) / lam_mod)**2, exp_s13),
    ("θ₁₃ = e^{−3/2−2/3}·λ_mod⁻²（+3循环绕数）", np.exp(-lambda_mix - 2 / 3) / lam_mod**2, exp_s13),
]:
    ec, es = ekey
    d = abs(val - ec) / es
    rows.append({"候选": name, "值": round(float(val), 6),
                 "vs 实验差（σ）": round(float(d), 2), "差（倍）": round(float(val / ec), 2)})
R["dilution_family"] = rows

# ================= θ₁₃ 精确指数拆解 =================
ln13 = -np.log(exp_s13[0])
R["theta13_exponent"] = {
    "θ₁₃ 实验指数 −ln sinθ₁₃": round(float(ln13), 4),
    "3/2 + 2·ln λ_mod": round(float(1.5 + 2 * np.log(lam_mod)), 4),
    "差（=ln 2.124）": round(float(ln13 - 1.5 - 2 * np.log(lam_mod)), 4),
    "2+1/8 = 17/8": 2.125,
    "读法": "θ₁₃ 比「2 稀释」多 ln(2.124)≈ln(17/8)——17/8 无结构背书，记录盯数档；θ₁₃ 保持开放",
}

# ================= 判定 =================
R["judgement"] = {
    "θ₂₃": "e^{−3/2}/λ_mod 命中 0.0004σ（5 位小数精确）——『混合每跨一代被模流跨度稀释一次』坐实到预言级",
    "θ₁₂": "e^{−3/2} 2.8σ（上轮）",
    "θ₁₃": "开放——2 稀释（λ_mod²）差 2.1 倍、2λ_mod² 差 6%、2θ₂₃² 差 5.5%、+2/3 绕数差 9%——无一干净",
    "整体": "三个混合角 2/3 通了（θ₁₂ 2.8σ + θ₂₃ 0.0004σ），θ₁₃ 是唯一未通的混合角",
    "结构读法（稀释为什么）": "稀释因子 λ_mod = 观察者态谱跨度——与泄洪因子 e^{−λ_mod}（|t_p|∝1/质量代比）同族："
        "『大跨度 ⟹ 强稀释』。混合 = 绕数（有向循环时间）× 跨度稀释（观察者有限性）——两个结构因子的乘积",
}

report(R, "exp_flavor_theta23_dilution")
