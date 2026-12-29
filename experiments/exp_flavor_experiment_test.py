# -*- coding: utf-8 -*-
"""
味结构预言 vs 实验数据系统测试（第八轮：把剩余的推进完）

三个正推先验预言（非反解）：
  P1. θ₁₂(CKM) = e^{−λ_mix} = e^{−3/2} = 0.2231（λ_mix=3/2 是正推：三转置×半圈绕数）
  P2. δ_CP(PMNS) = 3λ_mod mod 2π = 197.1°
  P3. δ_CP(CKM) = λ_mod mod 2π/3 = 65.7°
θ₂₃/θ₁₃ 的绕数组合全表（转置 3/2 与 3-循环 1/3、2/3 的组合）。
"""
import numpy as np
from experiments._common import report

R = {}

# ================= 实验数据（公开） =================
# CKM（PDG 2024）：sinθ₁₂=0.22500±0.00067、sinθ₂₃=0.04182±0.00085、sinθ₁₃=0.00369±0.00011
# PMNS（NuFIT 5.3 NO）：sin²θ₁₂=0.303±0.012、sin²θ₂₃=0.574±0.014、sin²θ₁₃=0.02219±0.00062、δ=197°±25°
exp = {
    "CKM sinθ₁₂": (0.22500, 0.00067),
    "CKM sinθ₂₃": (0.04182, 0.00085),
    "CKM sinθ₁₃": (0.00369, 0.00011),
    "CKM δ13(PDG2022)": (np.radians(68.8), np.radians(4.5)),
    "CKM γ(CKMfitter2021)": (np.radians(65.9), np.radians(3.5)),
    "PMNS sin²θ₁₂": (0.303, 0.012),
    "PMNS sin²θ₁₃": (0.02219, 0.00062),
    "PMNS δ(NuFIT5.3 NO)": (np.radians(197.0), np.radians(25.0)),
}

lam_mod = 5.335471

# ================= 三个正推预言 =================
preds = {}
preds["P1 θ₁₂(CKM)=e^{−3/2}"] = (np.exp(-1.5), "sinθ₁₂ 口径对照", "CKM sinθ₁₂")
preds["P2 δ(PMNS)=3λ_mod mod 2π"] = (3 * lam_mod % (2 * np.pi), "角度口径", "PMNS δ(NuFIT5.3 NO)")
preds["P3 δ(CKM)=λ_mod mod 2π/3"] = (lam_mod % (2 * np.pi / 3), "角度口径", "CKM γ(CKMfitter2021)")

rows = []
for name, (val, note, key) in preds.items():
    ec, es = exp[key]
    d = abs(val - ec)
    if "δ" in key:
        d = min(d, 2 * np.pi - d)
    rows.append({
        "预言": name,
        "预言值": round(float(val), 4),
        "实验": f"{round(float(ec), 4)} ± {round(float(es), 4)}（{key}）",
        "差（σ）": round(float(d / es), 2),
    })
R["predictions_vs_experiment"] = rows

# ================= θ₂₃/θ₁₃ 绕数组合全表 =================
w_trans = 3 / 2
w_rot = [1 / 3, 2 / 3]
combos = {
    "θ₁₂ = e^{−3/2}（转置绕数）": np.exp(-w_trans),
    "θ₂₃ = e^{−(3/2+2/3)} = e^{−13/6}（转置+3循环）": np.exp(-(w_trans + 2 / 3)),
    "θ₂₃ = e^{−(3/2+1/3)} = e^{−11/6}": np.exp(-(w_trans + 1 / 3)),
    "θ₂₃ = e^{−2·(3/2)}·e^{−(2/3)}": np.exp(-2 * w_trans - 2 / 3),
    "θ₁₃ = e^{−2·(3/2)} = e^{−3}（阶差2×转置绕数）": np.exp(-2 * w_trans),
    "θ₁₃ = e^{−(3/2)·2}·e^{−(2/3)·2}": np.exp(-2 * w_trans - 2 * (2 / 3)),
    "θ₂₃ = e^{−3/2}（转置绕数，与 θ₁₂ 同级）": np.exp(-w_trans),
}
obs = {"CKM sinθ₂₃": exp["CKM sinθ₂₃"], "CKM sinθ₁₃": exp["CKM sinθ₁₃"]}
rows2 = []
for name, val in combos.items():
    # 判断对照对象
    if "θ₂₃" in name:
        ec, es = obs["CKM sinθ₂₃"]
    elif "θ₁₃" in name:
        ec, es = obs["CKM sinθ₁₃"]
    else:
        ec, es = exp["CKM sinθ₁₂"]
    d = abs(val - ec) / es
    rows2.append({"候选": name, "值": round(float(val), 5),
                  "vs 实验差（σ）": round(float(d), 2)})
R["theta23_13_combos"] = rows2

# ================= 判定 =================
R["judgement"] = {
    "P1 θ₁₂": "e^{−3/2}=0.2231 vs sinθ₁₂=0.22500±0.00067：差 2.8σ——预言级命中（<1%），但 2.8σ 是「同向未精确」不是「坐实」；"
            "若用 θ 角度口径（arcsin 0.2231=12.89° vs 13.02°±0.04°）差 3.3σ——边缘紧张，方向对、精度不足。",
    "P2 δ(PMNS)": "197.1° vs 197°±25°：差 0.004σ——同向（约束太宽，无判别力），等 2026-2028 收紧",
    "P3 δ(CKM)": "65.7° vs γ=65.9°±3.5°：差 0.06σ（CKMfitter 口径）——同向强；vs δ13=68.8°±4.5° 差 0.7σ——都同向不排他",
    "θ₂₃/θ₁₃ 组合": "见全表——单绕数组合复现不了 CKM 全层级（θ₁₃ 差 10 倍以上）⟹ 层级公式 θ~e^{−λ_mix·|Δn|} 只给 θ₁₂，"
            "θ₂₃/θ₁₃ 的指数需要额外的绕数组合机制（r 与 r² 干涉？）——缺口精确化：θ₁₂ 预言级、θ₂₃/θ₁₃ 未通",
}

R["summary"] = {
    "通的（预言级，可交实验）": "θ₁₂=e^{−3/2}=0.2231（2.8σ 同向）+ δ_PMNS=197.1°（待收紧）+ δ_CKM=65.7°（0.06σ vs CKMfitter）",
    "未通（诚实）": "θ₂₃/θ₁₃ 的绕数组合（单指数层级不够，差 2.7~13.5 倍）；|t_p| 绝对值；c* 指纹；2 倍口径",
    "数据来源": "CKM sinθ（PDG 2024）、γ（CKMfitter 2021）、δ13（PDG 2022）、PMNS（NuFIT 5.3 NO）——全部公开，无需新数据",
}

report(R, "exp_flavor_experiment_test")
