# -*- coding: utf-8 -*-
"""
燃料 6（王超翻转直觉）：连续侧相位候选（2026-12-29）

王超洞见：「本体是连续的无之无，离散是缺陷的识别，不是连续本体的实相」——
味结构墙「纯离散 S₃ 拉不出连续复相位」的翻转版：相位的主人 = 连续模流 σ_t
（Takesaki，参数 t 连续），S₃/ρ^n = 缺陷识别 = 投影选点，不是相位发生器。

翻转的结构推论（算前写死，对照实验前先定候选）：
  P1 模流周期 = 2π/λ_mod（连续流闭包点 t*：t*·λ_mod = 2π，唯一、连续侧、
     不在整数绕数族 {n·λ_mod mod 2π} 内）——CKM δ 候选；
  P2 对照旧族（离散侧）：λ_mod mod 2π/3（E）、3λ_mod mod 2π（跨度回路）、
     λ_mod mod 2π（链边）、k·λ_mod mod 2π（k=1..11）；
  P3 PMNS 翻转对应：3×(2π/λ_mod) mod 2π（三代×周期）、k·(2π/λ_mod) mod 2π。

判据（算前定死）：P1 落 CKM 任一版本 1σ 且结构独特（非整数绕数族）⟹ 新候选记录
（仍单点后验，不坐实）；PMNS 带 25° 无判别力，不作第二预言；自由度诚实记账。
"""
import numpy as np
from experiments._common import report

R = {}

N = 128
lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
lam_c = 2.0
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(lam_c / lam_min))

exps = {
    "δ13 PDG2022": (np.radians(68.8), np.radians(4.5)),
    "γ CKMfitter2021": (np.radians(65.9), np.radians(3.5)),
    "γ LHCb2023": (np.radians(63.8), np.radians(3.4)),
    "δ_CP PMNS NuFIT": (np.radians(197.0), np.radians(25.0)),
}

def adist(v, c):
    d = abs(v - c) % (2 * np.pi)
    return min(d, 2 * np.pi - d)

# ---------- P1 模流周期（连续侧闭包点） ----------
t_star = 2 * np.pi / lam_mod
R["P1_period"] = {
    "t* = 2π/λ_mod（rad）": round(float(t_star), 6),
    "t*（deg）": round(float(np.degrees(t_star)), 3),
    "结构理由（算前）": "t* 是模流 σ_t 在代空间作用的周期（t*·λ_mod = 2π 一圈）——"
                    "连续流的唯一闭包点；不在整数绕数族 {n·λ_mod mod 2π} 内（n=2π/λ_mod²=0.2207 非整数）。"
                    "框架读法：δ = 模流走一整圈的角度 = 「时间=自指循环」（J 的 2π 周期）在模流上的对应。",
    "与离散族关系": "n·λ_mod mod 2π 族（n 整数）给 305.7/251.4/197.1/142.8/…——t* 是该族的『对偶点』"
                    "（λ_mod × (2π/λ_mod) = 2π），离散族给不出",
}

# ---------- P2/P3 候选对照表 ----------
cands = {
    "P1 模流周期 2π/λ_mod": t_star,
    "P2a E 候选 λ_mod mod 2π/3（内容侧离散）": lam_mod % (2 * np.pi / 3),
    "P2b 跨度回路 3λ_mod mod 2π": (3 * lam_mod) % (2 * np.pi),
    "P2c 链边 λ_mod mod 2π": lam_mod % (2 * np.pi),
    "P3 三代×周期 3·(2π/λ_mod) mod 2π": (3 * t_star) % (2 * np.pi),
}
rows = []
for name, v in cands.items():
    row = {"候选": name, "值(deg)": round(float(np.degrees(v)), 2)}
    for ename, (ec, es) in exps.items():
        d = adist(v, ec)
        row[f"vs {ename} 差(deg)"] = round(float(np.degrees(d)), 2)
        row[f"vs {ename} 差/σ"] = round(float(d / es), 2)
        row[f"{ename} 1σ内"] = bool(d < es)
    rows.append(row)
R["candidate_table"] = {
    "数据": {k: f"{np.degrees(v[0]):.1f}°±{np.degrees(v[1]):.1f}°" for k, v in exps.items()},
    "对照": rows,
}

# ---------- 诚实记账 ----------
R["honest_accounting"] = {
    "后验性": "候选由翻转结构先推出（周期=闭包点），但『是否命中』的对照是后验单点——诚实标注",
    "自由度": "连续圆 [0,2π) 有无穷多点，但 t* 是唯一闭包点（结构独特点），不是任意点；"
           "仍缺第二预言（PMNS 带 25° 无判别力；Jarlskog 未重算）",
    "与旧 E 候选关系": "P1（2π/λ_mod）vs E（λ_mod mod 2π/3）：P1 对 δ13 更近（1.3° vs 3.1°）、"
                     "E 对 γ 更近（0.2° vs 1.6°）——两候选竞争，都单点后验，不裁决",
    "翻转的方法论意义（主产出）": "G1 的形状变了：不再是『从离散 S₃ 推离散规则』，"
                       "而是『连续模流承载相位，缺陷识别（ρ^n/Jones 投影）投影选点』——"
                       "墙从离散组合学搬到连续模流投影，这是 D→R 翻转在味结构的同款应用",
}

report(R, "exp_flavor_continuous_phase")
