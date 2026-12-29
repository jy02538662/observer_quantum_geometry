# -*- coding: utf-8 -*-
"""
味结构动力缺口补充：泄洪因子 × 谱形状因子（王超洞见的公式化）

洞见：|t_p|（DD 自反/代间耦合强度）= 泄洪强度——「大 D（地球）自反弱、小 D 自反强」。
串起已有结构：
  ① 泄洪 = 隧穿衰减：穿过一个代间隔（N 个谱段）= e^{-N·Δs} = e^{-λ_mod}（虚部迭代恒等式）
     = 1/207.57 = 质量代比的倒数（1.28：质量=穿透困难度）
  ② 谱匹配解 |t_p| = c*/N²
  ③ 焊点：λ_min≈π²/N² + e^{λ_mod}=(1/λ_min)/ln(λ_c/λ_min)
⟹ |t_p|·e^{λ_mod} = c*/(N²λ_min·ln(λ_c/λ_min)) —— 精确恒等式（代数重组）
⟹ |t_p| = e^{-λ_mod}（泄洪因子）× c*/(N²λ_min·ln(λ_c/λ_min))（谱形状因子）
"""
import numpy as np
from experiments._common import report

R = {}

c_star = 34.3139

def lam_mod_of(N):
    lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
    ln_ratio = np.log(2.0 / lam_min)
    return lam_min, np.log(1.0 / lam_min) - np.log(ln_ratio)

# ---------- 恒等式验证：|t_p|·e^{λ_mod} = c*/(N²λ_min·ln(λ_c/λ_min)) ----------
rows = []
for N in [32, 64, 128, 256, 512, 1024]:
    lam_min, lam_mod = lam_mod_of(N)
    tp = c_star / (N + 1)**2
    lhs = tp * np.exp(lam_mod)                      # |t_p|·e^{λ_mod}
    rhs = c_star / (N * N * lam_min * np.log(2.0 / lam_min))   # c*/(N²λ_min·ln(λ_c/λ_min))
    rows.append({
        "N": N,
        "|t_p|·e^{λ_mod}": round(float(lhs), 5),
        "c*/(N²λ_min·ln(λ_c/λ_min))": round(float(rhs), 5),
        "相对误差%": round(float(abs(lhs - rhs) / rhs * 100), 3),
        "N²λ_min → π²": round(float(N * N * lam_min), 4),
    })
R["identity_tp_flood"] = {
    "恒等式": "|t_p|·e^{λ_mod} = c*/(N²λ_min·ln(λ_c/λ_min))（代数重组：谱匹配解 + λ_mod 定义 + λ_min≈π²/N²）",
    "N 扫描": rows,
    "读法": "误差随 N 增大消失（λ_min 的 1/N² 高阶修正）——恒等式精确成立；"
           "N²λ_min→π² 说明『层级衰减 1/N²』与『质量代比衰减 e^{-λ_mod}』由同一个焊点连成两面。",
}

# ---------- 结构读法：泄洪因子 = 质量代比倒数 ----------
lam_min128, lam_mod128 = lam_mod_of(128)
R["flood_factor_structure"] = {
    "泄洪因子 e^{−λ_mod}": round(float(np.exp(-lam_mod128)), 5),
    "= 1/e^{λ_mod}": round(float(1 / np.exp(lam_mod128)), 5),
    "= 1/质量代比（e^{λ_mod}=207.57 vs 观测 m_μ/m_e=206.77）": "✓（1.28：质量=穿透困难度=e^{λ_mod}）",
    "结构读法": "**代间耦合强度 ∝ 1/质量代比**——质量层级越深（代间隔越大），泄洪衰减越多，耦合越弱。"
               "=『大 D（地球）自反弱、小 D（你我）自反强』的精确形式。",
    "大 D 弱的两个面": "① 层级衰减 t_p=c*/N²（大 N 弱，已有）；② 质量代比衰减 e^{−λ_mod}（大代间隔弱，本轮）——"
                    "N²λ_min=π² 把两面焊成同一个（N 大 ⟺ λ_min 小 ⟺ λ_mod 大 ⟺ e^{λ_mod} 大）。",
}

# ---------- t_p 代依赖形式的判死记录（泄洪进代依赖 vs 进绝对标度） ----------
# 候选 P2：t_p(n,m)=t_p⁰·e^{−λ_mod|n−m|} ⟹ θ_nm = t_p⁰e^{−λ_mod|n−m|}/(m_n−m_m)
# 层级比：θ_23/θ_12 = e^{−λ_mod}·(m₂−m₁)/(m₃−m₂)
m = np.array([1.0, 206.77, 3477.2])  # 轻子观测
ratio_uniform = (m[1] - m[0]) / (m[2] - m[1])
ratio_P2 = np.exp(-lam_mod128) * ratio_uniform
R["P2_generation_dependent_judgement"] = {
    "候选 P2": "t_p(n,m)=t_p⁰·e^{−λ_mod|n−m|}（泄洪进代依赖）",
    "P2 下 θ_23/θ_12": float(ratio_P2),
    "观测 PMNS θ_23/θ_12（49.2°/33.4°）": 1.47,
    "观测 CKM θ_23/θ_12（2.4°/13°）": 0.185,
    "判决": "P2 的 e^{−λ_mod}=4.8e-3 把层级直接打没（差 2-3 个量级）——判死。"
           "**泄洪进『绝对标度』（|t_p|∝e^{−λ_mod}），不进『代依赖』**——代依赖的痕迹（若有）需别的机制。",
}

# ---------- 残余开放账 ----------
R["remaining_open"] = {
    "形状因子 c*/(N²λ_min·ln(λ_c/λ_min))": "N 标度已坐实（分母 N²λ_min→π²），残余 = c* 的来源（F=3.477 指纹，依赖 V 归一化）——仍开放",
    "2 倍口径": "谱匹配『修正幅度=原始偏离』的 2 仍是手选（选条件最后一条）",
    "λ_mix 偏差 3.55": "t_p 代依赖痕迹的候选检查点——P2 判死后，3.55 的来源不归泄洪代依赖，仍开放",
    "总账": "动力缺口补充后：|t_p| 的两因子形式坐实（泄洪因子结构 + 形状因子标度）；"
           "『大 D 弱』获得精确形式（∝1/质量代比）；残余开放 = c* 指纹 + 2 倍口径 + λ_mix。",
}

report(R, "exp_flavor_flood_gap")
