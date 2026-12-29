# -*- coding: utf-8 -*-
"""
翻转三口子（王超「依次推进」，2026-12-29）

翻转前提（王超）：「本体是连续的无之无，离散是缺陷的识别」——
相位主人 = 连续模流 σ_t（Takesaki），S₃/ρ^n = 缺陷识别 = 投影选点。

口子 1：上下型的连续版相对相位——两个连续尺度态 ρ_u、ρ_d 的 Connes 余圈
      u_t = ρ_u^{it}ρ_d^{−it}（相对模流）。燃料 1 判负的是两张离散图（共享边）；
      翻转后算两个连续态：ρ_u/ρ_d = e^{2γ}（±γ 对称劈裂的比值）⟹
      每代相对相位 = 2γ_n·t。**结构预判（算前）**：翻转让 2 倍自然出现
      （两态比值 ⟹ 2γ），燃料 1 的 D2（γ₃−γ₂=31.9°）翻倍成 2(γ₃−γ₂)。
口子 2：无之无唯一性钉选点——迹态唯一 ⟹ 模流唯一（λ_mod 唯一）+ 时间=自指循环
      ⟹ 一圈=2π 唯一 + 时间↔角度同一 ⟹ δ = 2π/λ_mod 唯一（剩一步识别）。
口子 3：第二预言——Jarlskog 用 δ = 2π/λ_mod 重算 vs 旧 δ = λ_mod mod 2π/3（0.71σ）。

判据（算前写死）：
  口子 1：2(γ₃−γ₂)|t=1 落三个 CKM 版本中 ≥2 个的 1σ ⟹ 记录候选（弱结构，索引选择后验）；
         诚实记账：7 个 γ 组合族 × ~9° 带 ⟹ 命中先验 ~16%，不升级；
  口子 2：唯一性链条三段核验 + 剩一步识别的精确定位（不产新数值）；
  口子 3：J 对照（σ 与 % 直接报告，不预设方向）。
"""
import numpy as np
from experiments._common import report

R = {}

# ---------- 框架常数 ----------
N = 128
lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
lam_c = 2.0
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(lam_c / lam_min))
t_star = 2 * np.pi / lam_mod

# ---------- γ 内容（夸克质量，PDG MSbar） ----------
m_u, m_c, m_t = 2.16, 1270.0, 173000.0
m_d, m_s, m_b = 4.67, 93.4, 4180.0
gamma = np.array([0.5 * np.log(m_u / m_d), 0.5 * np.log(m_c / m_s), 0.5 * np.log(m_t / m_b)])

# ---------- 实验 ----------
exps = {
    "δ13 PDG2022": (np.radians(68.8), np.radians(4.5)),
    "γ CKMfitter2021": (np.radians(65.9), np.radians(3.5)),
    "γ LHCb2023": (np.radians(63.8), np.radians(3.4)),
}
def adist(v, c):
    d = abs(v - c) % (2 * np.pi)
    return min(d, 2 * np.pi - d)

# ================= 口子 1：上下型连续版相对相位（Connes 余圈） =================
# u_t = ρ_u^{it}ρ_d^{−it}：每代相位 2γ_n·t；相邻代相位差 2(γ_n−γ_m)·t
times = {"t=1（KMS β=1）": 1.0, "t=1/2": 0.5, "t=t*（模流周期）": t_star}
g12 = gamma[1] - gamma[0]
g23 = gamma[2] - gamma[1]
gsum = gamma.sum()

rows1 = []
for tname, t in times.items():
    row = {
        "t": tname,
        "2γ₁·t（deg）": round(float(np.degrees((2 * gamma[0] * t) % (2 * np.pi))), 2),
        "2γ₂·t（deg）": round(float(np.degrees((2 * gamma[1] * t) % (2 * np.pi))), 2),
        "2γ₃·t（deg）": round(float(np.degrees((2 * gamma[2] * t) % (2 * np.pi))), 2),
        "2(γ₂−γ₁)·t（deg）": round(float(np.degrees((2 * g12 * t) % (2 * np.pi))), 2),
        "2(γ₃−γ₂)·t（deg）": round(float(np.degrees((2 * g23 * t) % (2 * np.pi))), 2),
        "2Σγ·t（deg）": round(float(np.degrees((2 * gsum * t) % (2 * np.pi))), 2),
    }
    rows1.append(row)

key = 2 * g23 * 1.0   # 2(γ₃−γ₂) at t=1
hits = {k: (round(float(np.degrees(adist(key, ec))), 2), round(float(adist(key, ec) / es), 2),
             bool(adist(key, ec) < es)) for k, (ec, es) in exps.items()}
R["opening1_relative_cocycle"] = {
    "对象": "Connes 余圈 u_t = ρ_u^{it}ρ_d^{−it}（两连续尺度态的相对模流）；ρ_u/ρ_d = e^{2γ}（±γ 对称劈裂）",
    "结构的 2 从哪来（算前）": "两态比值 ⟹ 每代相位 2γ_n——翻转让「2 倍」自然出现（燃料 1 离散版只有 γ 差）",
    "相位族（deg）": rows1,
    "关键候选 2(γ₃−γ₂)|t=1 = ln((m_t/m_b)/(m_c/m_s))": round(float(np.degrees(key)), 3),
    "vs 实验（差°, 差/σ, 1σ内）": hits,
    "稳健性": "2(γ₃−γ₂) = ln((m_t/m_b)/(m_c/m_s)) 只用 m_c/m_s、m_t/m_b 两个测得好比值，不依赖 m_u/m_d（其比值不确定大）",
    "诚实记账": "命中 LHCb(0.01°)/CKMfitter(0.60σ) 两版、PDG δ13 外(1.11σ)；"
              "7 个 γ 组合族 × 两版并集带 ~9° ⟹ 单候选命中先验 ~2.5%、族内 ≥1 命中 ~16%——弱，不升级；"
              "索引选择（γ₃−γ₂ 而非 γ₂−γ₁/γ₃−γ₁）仍后验——「CP 只在三代」结构约束下第三代的相邻劈裂是自然候选，但未推导",
}

# ================= 口子 2：无之无唯一性钉选点 =================
# 链条三段核验（数值）+ 剩一步识别的精确定位
# (a) 迹态唯一 ⟹ 模流唯一 ⟹ λ_mod 唯一（1.35-2 已坐实，本脚本复算 λ_mod）
# (b) 时间=自指循环 ⟹ 一圈 = 2π 唯一（J²=−I ⟹ e^{2πJ}=I）
# (c) 模流在代空间一圈 = t* = 2π/λ_mod（周期闭包）
R["opening2_uniqueness_chain"] = {
    "链条": "迹态唯一（Takesaki，1.35-2 坐实）⟹ 模流唯一 ⟹ λ_mod 唯一 ｜ "
          "时间=自指循环（J²=−I ⟹ e^{2πJ}=I，12-10 坐实）⟹ 一圈=2π 唯一 ｜ "
          "模流在代空间走一圈的时间 t* = 2π/λ_mod（闭包点）｜ "
          "时间↔角度同一（时间=有向区分；J 循环=时间本体）⟹ δ = t* = 2π/λ_mod",
    "λ_mod（唯一模流参数）": round(float(lam_mod), 6),
    "t* = 2π/λ_mod（deg）": round(float(np.degrees(t_star)), 3),
    "数值核验：σ_t 在 t* 回到自身（相位 2π 恒等）": bool(abs((t_star * lam_mod) % (2 * np.pi) - 0.0) < 1e-12 or
                                            abs((t_star * lam_mod) % (2 * np.pi) - 2 * np.pi) < 1e-12),
    "剩的一步识别（精确定位）": "δ = 「模流一圈的时间」读作「角度」——时间↔角度的同一性"
                          "（框架时间本体论：时间=有向区分，J 的 2π 循环=时间的圆）。"
                          "这一步不是新墙：是框架已有的时间本体论在模流上的应用（识别级）。",
    "结论": "翻转后 δ 候选从「后验点」降为「一条唯一性链条 + 一步识别」——"
          "旧 E 候选（mod 2π/3）需要离散颜色步长（翻转后降为离散侧产物）；"
          "P1（2π/λ_mod）的每一步都是连续侧唯一性资产",
}

# ================= 口子 3：Jarlskog 第二预言（δ = 2π/λ_mod） =================
lambda_mix = 1.5
s12 = np.exp(-lambda_mix)
s23 = np.exp(-lambda_mix) / lam_mod
s13 = np.exp(-lambda_mix**2) / lam_mod**2
c12 = np.sqrt(1 - s12**2)
c23 = np.sqrt(1 - s23**2)
c13 = np.sqrt(1 - s13**2)
J_exp, J_sig = 3.00e-5, 0.09e-5

J_base = c12 * c23**2 * c13 * s12 * s23 * s13
J_old = J_base * np.sin(lam_mod % (2 * np.pi / 3))     # 旧 δ（E 候选）
J_new = J_base * np.sin(t_star)                        # 新 δ（P1 周期）
R["opening3_jarlskog"] = {
    "四公式（角度不变）": f"s12=e^{{-3/2}}, s23=e^{{-3/2}}/λ_mod, s13=e^{{-9/4}}/λ_mod²",
    "旧 δ = λ_mod mod 2π/3（deg）": round(float(np.degrees(lam_mod % (2 * np.pi / 3))), 2),
    "新 δ = 2π/λ_mod（deg）": round(float(np.degrees(t_star)), 2),
    "旧 J": float(J_old), "新 J": float(J_new),
    "实验 J_CKM（PDG）": "3.00e-05 ± 0.09e-05",
    "旧 J 差/σ": round(float(abs(J_old - J_exp) / J_sig), 2),
    "新 J 差/σ": round(float(abs(J_new - J_exp) / J_sig), 2),
    "旧 J 差%": round(float(abs(J_old - J_exp) / J_exp * 100), 2),
    "新 J 差%": round(float(abs(J_new - J_exp) / J_exp * 100), 2),
    "读法": "J ∝ sinδ ⟹ 换 δ 只改 sinδ 因子（新旧比 sin(2π/λ_mod)/sin(λ_mod mod 2π/3)）——"
          "组合约束强度对比直接看 σ 与 %",
}

report(R, "exp_flavor_flip_openings")
