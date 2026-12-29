# -*- coding: utf-8 -*-
"""
CKM 相对回路相位（味结构线第二轮，收手轮）

入口（总纲遗留第 2 条）：CKM δ 的上下型相对回路相位——标准 CKM 结构 = 两个质量矩阵
（上型 M_u、下型 M_d）的相对相位；框架里上下型 = 有向 ±γ 劈裂的两个扇区。

收手标准（王超 2026-12-28 定死，算前写入，算后不许改）：
  1. 窄带先验命中 = 候选落在实验 1σ 带内，且表达式是算数前由框架结构写下的
     （无后见组合自由度）；
  2. 宽频带 / 后见修正 / 需要调参 = 停，放种子篮等新洞见；
  3. 走完就收：本线交付 = 树/回路两命题 + 两侧图景 + 相对回路完整账，不管结果。

数据版本（敏感度诚实处理，三版本全列）：
  δ13 (PDG 2022 平均，Wikipedia 引用): 68.8° ± 4.5°
  γ (CKMfitter 2021 全拟合): 65.9° ± 3.5°   （γ 与 δ13 数值接近但非同量，仅敏感性检查）
  γ (LHCb 2023 组合): 63.8° ± 3.4°
"""
import numpy as np
from experiments._common import report

R = {}

# ---------- 复算框架常数 ----------
N = 128
lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
lam_c = 2.0
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(lam_c / lam_min))

# ---------- 实验数据（三版本） ----------
exps = {
    "δ13 PDG2022": (np.radians(68.8), np.radians(4.5)),
    "γ CKMfitter2021": (np.radians(65.9), np.radians(3.5)),
    "γ LHCb2023": (np.radians(63.8), np.radians(3.4)),
}

# ---------- 夸克质量（MSbar 2GeV，PDG） ----------
m_u, m_c, m_t = 2.16, 1270.0, 173000.0
m_d, m_s, m_b = 4.67, 93.4, 4180.0
R1 = m_u / m_d
R2 = m_c / m_s
R3 = m_t / m_b
gamma = [0.5 * np.log(m_u / m_d), 0.5 * np.log(m_c / m_s), 0.5 * np.log(m_t / m_b)]
# γ_n = ½ln R_n

# ---------- 先验候选族（算前写死，不许后加） ----------
cands = {}

# A. 跨度侧相对回路：上型回路 − 下型回路 = 3λ_mod − 3λ_mod = 0
cands["A 跨度侧相对回路（上-下 3λ_mod 差）"] = (0.0, "上下型共享同一观察者层级 λ_mod，相对回路相位恒 0")

# B. 内容侧相对回路：u_R 与 d_R 的 3Y 步数相位相同（3Y=+4 与 −2 都 ≡ 240° mod 360°）
cands["B 内容侧相对相位（3Y 步数差 ×60°）"] = (0.0, "u_R(3Y=+4→240°) 与 d_R(3Y=−2→240°) 同相位，相对恒 0")

# C. det 相位差：arg(det(M_u M_d†)) = 2Σγ mod 2π
cands["C det 相位差 2Σγ mod 2π"] = ((2.0 * sum(gamma)) % (2 * np.pi),
                               "arg det 差 = 2(γ₁+γ₂+γ₃) mod 2π")

# D. 代间劈裂相位差：γ₂−γ₁、γ₃−γ₂
cands["D1 代间劈裂差 γ₂−γ₁"] = ((gamma[1] - gamma[0]) % (2 * np.pi), "")
cands["D2 代间劈裂差 γ₃−γ₂"] = ((gamma[2] - gamma[1]) % (2 * np.pi), "")

# E. 内容侧单侧（上轮候选）：λ_mod mod 2π/3（模流跨度投影到颜色 3-循环步长）
cands["E 内容侧 λ_mod mod 2π/3"] = (lam_mod % (2 * np.pi / 3),
                                "颜色 3-循环步长 2π/3 的模流投影；上轮候选，本轮做数据稳健性复查")

# F. 四面体二面角（几何对象，弱先验）：arccos(1/3)
cands["F 四面体二面角 arccos(1/3)"] = (np.arccos(1.0 / 3.0),
                                   "四面体几何族（35.26° 已坐实为观察者比值骨架 1.34-5）；弱先验")

# G. 29.2 链（对照，预期不命中）：λ_mod − ln7
cands["G 29.2 链 λ_mod − ln7"] = ((lam_mod - np.log(7.0)) % (2 * np.pi), "")

# H. 后见项（算前标记：后见档，不进先验族）：Σγ − π/2
cands["H 后见档 Σγ − π/2（不算先验）"] = ((sum(gamma) - np.pi / 2) % (2 * np.pi),
                                     "⚠️ 算完才知道的组合，按收手标准：即使命中也只是后见巧合，不升级")

# ---------- 全表对照（三版本） ----------
rows = []
for name, (val, note) in cands.items():
    row = {
        "候选": name,
        "值(deg)": round(float(np.degrees(val)), 2),
    }
    for ename, (ec, es) in exps.items():
        d = abs(val - ec)
        d = min(d, 2 * np.pi - d)  # 角度环面距离
        row[f"vs {ename} 差(deg)"] = round(float(np.degrees(d)), 2)
        row[f"{ename} 1σ内"] = bool(d < es)
    row["结构说明"] = note
    rows.append(row)
R["candidate_table"] = {
    "收手标准（算前定死）": "窄带先验命中才继续；宽频带/后见/调参 = 停；走完就收",
    "数据三版本": {k: f"{np.degrees(v[0]):.1f}°±{np.degrees(v[1]):.1f}°" for k, v in exps.items()},
    "对照表": rows,
}

# ---------- 收手裁决（按定死的标准执行） ----------
def in_band(v, ec, es):
    d = abs(v - ec)
    d = min(d, 2 * np.pi - d)
    return d < es

verdict = {}
for name, (val, note) in cands.items():
    hits = [k for k, (ec, es) in exps.items() if in_band(val, ec, es)]
    if name.startswith("H"):
        verdict[name] = "后见档：不升级（收手标准 2）"
    elif hits == []:
        verdict[name] = "不命中（判负）"
    elif len(hits) == 3:
        verdict[name] = "三版本全命中（窄带先验命中 ✓）"
    else:
        verdict[name] = f"只命中 {hits}（版本敏感，弱，不升级）"
R["verdict"] = verdict

R["final"] = {
    "相对回路账（本轮对象）": "A、B 预言 0°（跨度侧/内容侧相对相位恒 0）——与实验 δ≈65° 矛盾，"
                       "『CKM δ = 上下型相对回路相位』的简单版本判负；C/D 也不命中。"
                       "即：上下型相对回路路径走到底 = 判负。",
    "幸存候选": "E（λ_mod mod 2π/3 = 65.7°）三版本全在 1σ 带内（vs 68.8 差 3.1°/0.7σ、"
              "vs 65.9 差 0.2°/0.06σ、vs 63.8 差 1.9°/0.6σ）——数据稳健。"
              "但它是『内容侧单侧』候选，不是相对回路；上轮已有，本轮只是复查稳健性。",
    "收手裁决": "按收手标准：相对回路路径判负 ⟹ 停。CKM δ 保持在种子篮（E 候选 + 两侧图景），"
              "等新洞见（E 的严格推导形式 = λ_mod mod 2π/3 的『mod 2π/3』结构等式，或第二预言）。",
    "本线完整交付": "① 树无相位/回路有相位（可判定命题）② 无之均匀边相位 + 回路相位=绕数×λ_mod "
              "③ 两侧图景（PMNS δ=跨度侧 3λ_mod=197.1° 差 0.06°；CKM δ=内容侧 65.7° 三版本稳健）"
              "④ CKM 相对回路账走完判负。数值层候选档，不升级。",
}

report(R, "exp_flavor_ckm_relative_loop")
