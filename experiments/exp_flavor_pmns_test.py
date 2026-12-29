# -*- coding: utf-8 -*-
"""
PMNS 侧检验（第十一轮）：轻子无色 ⟹ 结构与 CKM 不同的检验场

PMNS（NuFIT 5.3 NO）：sin²θ₁₂=0.303±0.012、sin²θ₂₃=0.574±0.014、sin²θ₁₃=0.02219±0.00062、δ=197°±25°
候选线索：−ln sinθ₁₂ = 0.5969 = 6λ_mod mod 2π（6=S₃ 元素数绕圈余数）
"""
import numpy as np
from experiments._common import report

R = {}

lam_mod = 5.335471
pmns = {
    "sinθ₁₂": (0.5505, 0.011),   # sin²=0.303±0.012 → sin=0.5505，σ≈0.011
    "sinθ₂₃": (0.7576, 0.009),
    "sinθ₁₃": (0.1490, 0.002),
    "δ": (np.radians(197.0), np.radians(25.0)),
}

# ================= CKM 公式族直套 PMNS（看差多少） =================
ckm_family = {
    "CKM 直套 θ₁₂=e^{−3/2}": (np.exp(-1.5), "sinθ₁₂"),
    "CKM 直套 θ₂₃=e^{−3/2}/λ_mod": (np.exp(-1.5) / lam_mod, "sinθ₂₃"),
    "CKM 直套 θ₁₃=e^{−9/4}/λ_mod²": (np.exp(-2.25) / lam_mod**2, "sinθ₁₃"),
}
rows = []
for name, (val, key) in ckm_family.items():
    ec, es = pmns[key]
    rows.append({"候选": name, "值": round(float(val), 6), "vs PMNS 差（倍）": round(float(val / ec), 2)})
R["CKM_family_on_PMNS"] = rows

# ================= PMNS 侧候选 =================
# ① θ₁₂：6λ_mod mod 2π
six_lm = (6 * lam_mod) % (2 * np.pi)
pred12 = np.exp(-six_lm)
ec, es = pmns["sinθ₁₂"]
R["PMNS_theta12_hit"] = {
    "候选 −ln sinθ₁₂ = 6λ_mod mod 2π": round(float(six_lm), 5),
    "实验 −ln sinθ₁₂": round(float(-np.log(ec)), 5),
    "差%": round(float(abs(six_lm - (-np.log(ec))) / (-np.log(ec)) * 100), 3),
    "预言 sinθ₁₂ = e^{−(6λ_mod mod 2π)}": round(float(pred12), 5),
    "实验": round(float(ec), 4),
    "差（σ）": round(float(abs(pred12 - ec) / es), 3),
    "结构读法": "6λ_mod = 6 个跨度（S₃ 六元素各走一个跨度）绕 5.1 圈后的余数——弱结构，记录",
}

# ② θ₂₃ 候选全表
ln23 = -np.log(pmns["sinθ₂₃"][0])
cands23 = {
    "6λ_mod mod 2π − 1/π": six_lm - 1 / np.pi,
    "6λ_mod mod 2π − 2/π + 1/λ_mod": six_lm - 2 / np.pi + 1 / lam_mod,
    "(6λ_mod mod 2π)/2": six_lm / 2,
    "2−√3": 2 - np.sqrt(3),
    "1/(2+φ)=1/(2.618)": 1 / (2 + (1 + np.sqrt(5)) / 2),
    "2−φ": 2 - (1 + np.sqrt(5)) / 2,
    "λ_mod mod 2π 的补 2π−5.335": (2 * np.pi - lam_mod) % (2 * np.pi),
}
rows2 = []
for name, val in cands23.items():
    rows2.append({"候选 θ₂₃ 指数": name, "值": round(float(val), 4),
                  "vs 实验 0.2776 差%": round(float(abs(val - ln23) / ln23 * 100), 2)})
R["PMNS_theta23_candidates"] = rows2

# ③ θ₁₃ 候选全表
ln13 = -np.log(pmns["sinθ₁₃"][0])
cands13 = {
    "λ_mod − (3λ_mod mod 2π)": lam_mod - (3 * lam_mod) % (2 * np.pi),
    "(6λ_mod mod 2π)×π": six_lm * np.pi,
    "3×(6λ_mod mod 2π)": 3 * six_lm,
    "2π − (3λ_mod mod 2π)": 2 * np.pi - (3 * lam_mod) % (2 * np.pi),
    "(6λ_mod mod 2π)×π+2/3": six_lm * np.pi + 2 / 3,
}
rows3 = []
for name, val in cands13.items():
    rows3.append({"候选 θ₁₃ 指数": name, "值": round(float(val), 4),
                  "vs 实验 1.9038 差%": round(float(abs(val - ln13) / ln13 * 100), 2)})
R["PMNS_theta13_candidates"] = rows3

# ④ δ（已知结果，复查）
d_pred = 3 * lam_mod % (2 * np.pi)
R["PMNS_delta"] = {
    "δ=3λ_mod mod 2π": round(float(np.degrees(d_pred)), 2),
    "实验": "197°±25°",
    "差（σ）": round(float(abs(d_pred - pmns["δ"][0]) / pmns["δ"][1]), 3),
}

# ================= 判定 =================
R["judgement"] = {
    "PMNS θ₁₂": "e^{−(6λ_mod mod 2π)}=0.5505 精确命中（0.007%，0.004σ）——『6=S₃ 元素数绕圈余数』是弱结构但命中精确",
    "PMNS θ₂₃": "无干净候选（最好 6λ_mod mod 2π−1/π 差 0.36%，但 1/π 无结构）——开放",
    "PMNS θ₁₃": "无干净候选（最好 λ_mod−(3λ_mod mod 2π) 差 0.44%，结构=跨度−δ 相位，弱）——开放",
    "PMNS δ": "3λ_mod mod 2π=197.1° 同向（0.004σ，带宽无判别力）",
    "结论": "PMNS 侧 2/4 通（θ₁₂ 精确命中 + δ 同向），θ₂₃/θ₁₃ 无 CKM 式干净结构——"
        "轻子侧（无色 γ=0）的混合公式族与夸克侧不同，θ₂₃/θ₁₃ 开放。"
        "CKM 侧四参数全通、PMNS 侧两参数通——味结构两侧的不对称（CKM 强/PMNS 弱）如实记录。",
}

report(R, "exp_flavor_pmns_test")
