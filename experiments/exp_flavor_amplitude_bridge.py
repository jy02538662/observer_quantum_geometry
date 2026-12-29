# -*- coding: utf-8 -*-
"""
幅度根第四轮：虚部幅度 -> |t_p| 的桥（从微扰笔记 1.32-5 找灵感）

王超提示：两个问题（0.959->c* 的桥、c* 的来源）可能是同一个问题；变换
（幂/对数/N 次迭代）开放；从微扰笔记找灵感。

本脚本验四件事：
  ① 定义级恒等式：0.9592^N = e^{-N·Δs} = e^{-λ_mod}（等宽切割 Δs=λ_mod/N）
  ② 机制候选：微扰核 S_i = Σ|V_ij|²/(λ_i-λ_j)（线性谱差）与模流虚部权重
     (λ_i/λ_j)^τ（对数比）通过 Jacobian 1/λ 连接——「微扰分母 = 虚部权重的线性化」
  ③ |t_p|·e^{λ_mod} ≈ 3/7 的 N 标度检查（预判：N 标度死刑）
  ④ F(2)=3.477 vs 2√3（记录，盯数档）
"""
import numpy as np
from experiments._common import report

R = {}

def lam_mod_of(N):
    lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
    ln_ratio = np.log(2.0 / lam_min)
    return np.log(1.0 / lam_min) - np.log(ln_ratio)

c_star = 34.3139
N = 128
lam_mod = lam_mod_of(N)
Ds = lam_mod / N  # 等宽对数切割步长
seg_ratio = np.exp(-Ds)  # 相邻谱段比 = 虚部幅度相邻段权重（τ=1）

# ---------- ① 定义级恒等式 ----------
R["I_seg_ratio_power_N"] = {
    "相邻段比 0.9592 = e^{-Δs}": round(float(seg_ratio), 6),
    "0.9592^N": round(float(seg_ratio ** N), 6),
    "e^{-λ_mod}": round(float(np.exp(-lam_mod)), 6),
    "恒等式（定义级）": "seg^N = e^{-NΔs} = e^{-λ_mod} = 1/207.57 = m_e/m_mu——虚部幅度沿 N 段迭代 = 一个完整模流跨度 = 质量代比的倒数",
}

# ---------- ② 机制候选：微扰核 = 虚部权重的线性化 ----------
# S_i = Σ_j |V_ij|²/(λ_i-λ_j)；虚部权重 (λ_i/λ_j)^τ；
# 候选恒等式：1/(λ_i-λ_j) ≈ (1/λ_j)·1/((λ_i/λ_j)^τ - 1)·τ（小差展开）
N2 = 64
lam = np.sort(2 * np.cos(np.pi * np.arange(1, N2 + 1) / (N2 + 1)))[::-1]  # 降序
tau = 1.0
max_err_abs = 0.0
max_err_rel = 0.0
example = None
for i in [0, 1, 2, 5, 10]:
    for j in range(N2):
        if j == i:
            continue
        lhs = 1.0 / (lam[i] - lam[j])
        # 用对称化形式：1/(λ_i-λ_j) 的「线性化权重」版本
        w = (lam[i] / lam[j]) ** tau
        rhs_denom = (w - 1.0) / tau  # ≈ ln(λ_i/λ_j) ≈ (λ_i-λ_j)/λ_j
        if abs(rhs_denom) < 1e-14:
            continue
        rhs = (1.0 / lam[j]) / rhs_denom
        err = abs(lhs - rhs)
        rel = err / abs(lhs)
        if rel > max_err_rel:
            max_err_rel = rel
            max_err_abs = err
            example = {"i": i, "j": j, "λ_i": round(float(lam[i]), 6), "λ_j": round(float(lam[j]), 6),
                       "lhs": float(lhs), "rhs": float(rhs), "相对误差": float(rel)}
R["II_perturbation_denominator_linearization"] = {
    "候选恒等式": "1/(λ_i−λ_j) ≈ (1/λ_j)·τ/((λ_i/λ_j)^τ−1)（τ=1；小差展开：分母≈(λ_i−λ_j)/λ_j）",
    "读法": "微扰核的分母（线性谱差）≈ 模流虚部权重（对数比）的差分的线性化 × Jacobian 1/λ（=尺度不变，五·八坐实对象）",
    "最大相对误差（扫 i∈{0,1,2,5,10}×全 j）": round(float(max_err_rel), 6),
    "最大误差示例": example,
    "判定": "结构等式级（若误差随 |i−j| 减小而消失则坐实「对数→线性」桥；大 |i−j| 时非小差，误差变大是预期）",
}

# ---------- ③ |t_p|·e^{λ_mod} ≈ 3/7 的 N 标度检查 ----------
rows3 = []
for NN in [32, 64, 128, 256, 512, 1024]:
    lm = lam_mod_of(NN)
    tp = c_star / (NN + 1) ** 2
    prod = tp * np.exp(lm)
    rows3.append({"N": NN, "λ_mod": round(float(lm), 4),
                  "|t_p|·e^{λ_mod}": round(float(prod), 5),
                  "vs 3/7=0.42857 差%": round(float(abs(prod - 3.0 / 7.0) / (3.0 / 7.0) * 100), 2)})
R["III_tp_exp_lam_N_scan"] = {
    "候选": "|t_p|·e^{λ_mod} ≈ 3/7（N=128 差 0.13%，3/7 = 谱匹配二阶解分子3/分母7）",
    "N 扫描": rows3,
    "预判坐实": "e^{λ_mod}∝N²/ln N²、t_p∝1/N² ⟹ 乘积→0（N→∞）；N=64 即差 20%——N 标度死刑，N=128 的 3/7 是巧合",
}

# ---------- ④ F(2)=3.477 vs 2√3（记录） ----------
F_cheb = c_star / np.pi**2
R["IV_F_vs_2sqrt3"] = {
    "F_Chebyshev = c*/π²": round(float(F_cheb), 4),
    "2√3": round(float(2 * np.sqrt(3)), 4),
    "差%": round(float(abs(F_cheb - 2 * np.sqrt(3)) / (2 * np.sqrt(3)) * 100), 3),
    "结构背书": "2√3 无独立结构背书（√3 在谱外阈值 t_c≈√3π²/N² 出现但同处一链，非独立）；"
               "按 AGENTS 三问③ 只记录不解读，盯数档",
}

# ---------- 汇总 ----------
R["summary"] = {
    "两个问题合成一个（王超）": "✓ 对——『虚部幅度→|t_p|』与『c* 来源』是同一个未知数 c 的两面（|t_p|=c/N²）",
    "① N 次迭代恒等式": "坐实（定义级）：0.9592^N = e^{−λ_mod} = 1/207.57——虚部幅度沿 N 段迭代 = 完整模流跨度 = 质量代比的倒数。"
                    "这把『虚部幅度』与『质量指数链 e^{λ_mod}』直接连上（都是模流的同一跨度）。",
    "② 机制候选（微扰核=虚部权重线性化）": "结构等式级候选：1/(λ_i−λ_j) ≈ (1/λ_j)·τ/((λ_i/λ_j)^τ−1)——"
                    "微扰分母（线性谱差）是模流虚部权重（对数比）的线性化，桥 = Jacobian 1/λ = 尺度不变（五·八坐实对象）。"
                    "若误差只在大 |i−j|（非小差区）出现则坐实。这是『幅度根』的第一个结构级线索（非数值巧合）。",
    "③ |t_p|·e^{λ_mod}≈3/7": "判死（N 标度：乘积→0，N=64 差 20%，N=128 的 0.13% 是巧合）",
    "④ F≈2√3": "记录（差 0.37%，无独立结构背书，盯数档）",
    "净结论": "『虚部幅度 → |t_p|』的桥的机制方向 = 微扰核的线性化（②），不是数值变换（③判死）。"
            "c* 的数值来源仍未闭合（F=3.477 的全局形状指纹无结构），但『微扰分母=模流虚部权重的线性化』若坐实，"
            "则谱匹配条件的核有模流结构来源——『条件为什么是选的』缩水到只剩『修正幅度=原始偏离（2 倍口径）』这一条。"
            "幅度根按收手纪律回种子篮。",
}

report(R, "exp_flavor_amplitude_bridge")
