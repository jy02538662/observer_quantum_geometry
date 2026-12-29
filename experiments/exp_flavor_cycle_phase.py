# -*- coding: utf-8 -*-
"""
燃料 7（王超两直觉）：对立统一循环往复 × 观察者层级（2026-12-29）

结构故事（算前写死）：
  ① 对立统一：up/down ±γ 劈裂（两连续态 ρ_u/ρ_d = e^{2γ} 的比值 ⟹ 一次交换相位 2γ）；
  ② 循环往复：转置 s = up↔down 交换，s²=e（转置阶 2）⟹ 两次交换闭环 = 完整一圈 ⟹ ×2；
  ③ 观察者层级角度：相位在观察者所在层取 = 第三代（ρ³ 最深自反层；
     「CP 只在三代」框架结构约束钉死 n=3）。
  ⟹ 候选 P：δ_CKM = 4γ₃ mod 2π = 2ln(m_t/m_b) mod 2π

判据（算前定死）：P 落三版 CKM 数据全 1σ ⟹ 新候选记录（优于两个旧候选的各 2/3）；
诚实记账：族先验 + 索引故事强度 + Jarlskog 对照 + PMNS 对照。
"""
import numpy as np
from experiments._common import report

R = {}

N = 128
lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
lam_c = 2.0
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(lam_c / lam_min))

m_u, m_c, m_t = 2.16, 1270.0, 173000.0
m_d, m_s, m_b = 4.67, 93.4, 4180.0
gamma = np.array([0.5 * np.log(m_u / m_d), 0.5 * np.log(m_c / m_s), 0.5 * np.log(m_t / m_b)])
g1, g2, g3 = gamma

exps = {
    "δ13 PDG2022": (np.radians(68.8), np.radians(4.5)),
    "γ CKMfitter2021": (np.radians(65.9), np.radians(3.5)),
    "γ LHCb2023": (np.radians(63.8), np.radians(3.4)),
    "δ_CP PMNS NuFIT": (np.radians(197.0), np.radians(25.0)),
}

def adist(v, c):
    d = abs(v - c) % (2 * np.pi)
    return min(d, 2 * np.pi - d)

# ---------- 候选族（4γ 循环族 + 对照旧候选） ----------
fam = {
    "P 4γ₃（观察者层，对立统一循环）": 4 * g3,
    "4γ₁": 4 * g1,
    "4γ₂": 4 * g2,
    "4Σγ": 4 * gamma.sum(),
    "4(γ₃−γ₂)": 4 * (g3 - g2),
    "4(γ₂−γ₁)": 4 * (g2 - g1),
    "4(γ₃−γ₁)": 4 * (g3 - g1),
    "对照 2(γ₃−γ₂)（口子1）": 2 * (g3 - g2),
    "对照 2π/λ_mod（口子2）": 2 * np.pi / lam_mod,
    "对照 λ_mod mod 2π/3（旧E）": lam_mod % (2 * np.pi / 3),
    "对照 3λ_mod mod 2π（PMNS跨度）": (3 * lam_mod) % (2 * np.pi),
}
rows = []
for name, v in fam.items():
    v = v % (2 * np.pi)
    row = {"候选": name, "值(deg)": round(float(np.degrees(v)), 2)}
    for ename, (ec, es) in exps.items():
        d = adist(v, ec)
        row[f"vs {ename} 差/σ"] = round(float(d / es), 2)
        row[f"{ename} 1σ内"] = bool(d < es)
    rows.append(row)
R["family_table"] = {"数据": {k: f"{np.degrees(v[0]):.1f}°±{np.degrees(v[1]):.1f}°" for k, v in exps.items()},
                   "对照": rows}

# ---------- P 的详细对照 ----------
P = (4 * g3) % (2 * np.pi)
hits = {k: (round(float(np.degrees(adist(P, ec))), 2), round(float(adist(P, ec) / es), 2),
             bool(adist(P, ec) < es)) for k, (ec, es) in exps.items() if "PMNS" not in k}
R["P_detail"] = {
    "δ = 4γ₃ mod 2π（deg）": round(float(np.degrees(P)), 3),
    "= 2ln(m_t/m_b) mod 2π": f"m_t/m_b = {m_t/m_b:.2f}，2ln = {2*np.log(m_t/m_b):.4f} rad",
    "vs 三版 CKM（差°, 差/σ, 1σ内）": hits,
    "结构因子表": {"2（两态比值 ρ_u/ρ_d=e^{2γ}）": "翻转（连续侧相对模流）",
                 "2（转置 s²=e 闭环，循环往复）": "S₃ 生成关系（味结构 §四）",
                 "3（观察者层 ρ³，CP 只在三代）": "隧穿层 §二十五/二十六 + 结构约束（1.32-5 线3）",
                 "mod 2π（相位是角度）": "约定"},
    "输入洁净度": "只用 m_t/m_b 一个比值（测得最好的夸克质量比），不依赖 m_u/m_d",
}

# ---------- 第二预言：Jarlskog（四公式换 δ=4γ₃） ----------
lambda_mix = 1.5
s12 = np.exp(-lambda_mix)
s23 = np.exp(-lambda_mix) / lam_mod
s13 = np.exp(-lambda_mix**2) / lam_mod**2
c12 = np.sqrt(1 - s12**2); c23 = np.sqrt(1 - s23**2); c13 = np.sqrt(1 - s13**2)
J_base = c12 * c23**2 * c13 * s12 * s23 * s13
J_exp, J_sig = 3.00e-5, 0.09e-5
J_P = J_base * np.sin(P)
J_E = J_base * np.sin(lam_mod % (2 * np.pi / 3))
R["jarlskog_second"] = {
    "J（δ=4γ₃）": float(J_P), "J（旧E δ）": float(J_E), "实验": "3.00e-05 ± 0.09e-05",
    "δ=4γ₃ 差/σ": round(float(abs(J_P - J_exp) / J_sig), 2),
    "旧E 差/σ": round(float(abs(J_E - J_exp) / J_sig), 2),
    "读法": "J 检验混有角度公式（B 层）的不确定性，单换 δ 只动 sinδ——如实对照",
}

# ---------- 诚实记账 ----------
R["honest"] = {
    "族先验": "4γ 循环族 7 成员 × CKM 三版并集带 ~9° ⟹ 族内 ≥1 命中先验 ~17%（弱）；"
            "但 P 是三版全命中（1σ 内）且全因子有结构名——比两个旧候选（各 2/3）强",
    "前向判别": "三个连续侧候选 {2(γ₃−γ₂)=63.78°, 4γ₃=66.64°, 2π/λ_mod=67.47°} "
              "恰好跨在实验分歧区间（γ_LHCb 63.8° ↔ δ13_PDG 68.8°）上——"
              "δ_CP 精度收紧（JUNO/Hyper-K ~5° 级）将开始判别三者",
    "仍开放": "① mod 2π 是约定；② 「观察者层=3」用的是 CP 只在三代的结构约束（资产）"
            "非本轮新推导；③ Jarlskog 组合约束未改善（三候选都在 ~1σ 级）",
    "不升级理由": "单点后验对照 + 族先验 ~17% + 无独立第二预言改善——按纪律：候选档，不坐实",
}

report(R, "exp_flavor_cycle_phase")
