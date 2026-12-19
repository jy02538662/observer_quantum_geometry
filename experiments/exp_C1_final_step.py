"""
C-1 最后半步：扣 φ 的显式形式 = 截断闭合条件（2026-12-19 终）

两条等价链：
  链 1（量子维度）：m_τ/m_μ = e^{λ_mod−φ}/√6（0.08%）——2 次二分扣量子维度 φ 扣群归一化
  链 2（截断边缘）：m_τ/m_μ = λ_min^{−1/2}/√6（0.32%）——一次区分尺度倒数 × 群归一化
  等价条件：e^{λ_mod−φ} = λ_min^{−1/2} ⟺ λ_mod = φ + ½ln(1/λ_min)（步 3，0.04%）
  显式形式：λ_min^{1/2}·ln(λ_c/λ_min)·e^{φ} = 1（截断闭合条件，0.24%，解 N=127.6）
本脚本：验证链 1/链 2/等价条件/闭合条件的数值 + 机制读法。
"""
import numpy as np
from scipy.optimize import brentq
from experiments._common import report

R = {}

N = 128
lam_min = 2 - 2 * np.cos(np.pi / (N + 1))
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(2.0 / lam_min))
eL = float(np.exp(lam_mod))
phi = 2 * np.cos(np.pi / 5)
obs_tau_mu = 1776.86 / 105.66

chain1 = np.exp(lam_mod - phi) / np.sqrt(6)          # 链 1
chain2 = 1 / np.sqrt(lam_min) / np.sqrt(6)           # 链 2
R["1_two_chains"] = {
    "链1 e^{λ_mod−φ}/√6": chain1, "差%": (chain1 - obs_tau_mu) / obs_tau_mu * 100,
    "链2 λ_min^{−1/2}/√6": chain2, "差%": (chain2 - obs_tau_mu) / obs_tau_mu * 100,
    "两链互相差%": (chain1 - chain2) / chain2 * 100,
}

R["2_equivalence"] = {
    "等价条件 λ_mod = φ + ½ln(1/λ_min)": phi + 0.5 * np.log(1 / lam_min),
    "λ_mod 精确": lam_mod,
    "差%": (phi + 0.5 * np.log(1 / lam_min) - lam_mod) / lam_mod * 100,
}

# 闭合条件的显式形式 + 解
f128 = np.sqrt(lam_min) * np.log(2 / lam_min) * np.exp(phi)
def g(Nv):
    lm = 2 - 2 * np.cos(np.pi / (Nv + 1))
    return np.sqrt(lm) * np.log(2 / lm) * np.exp(phi) - 1.0
N_root = brentq(g, 100, 200)
R["3_closure"] = {
    "闭合条件 λ_min^{1/2}·ln(2/λ_min)·e^φ（N=128）": f128,
    "与 1 差%": (f128 - 1) / 1 * 100,
    "闭合条件 = 1 的解 N": round(N_root, 3),
    "离 128": round(N_root - 128, 3),
}

R["4_mechanism"] = {
    "扣 φ 的显式形式": "「扣 φ」⟺（经步 3）「除 λ_min^{1/2}」⟺ 截断闭合条件 λ_min^{1/2}·ln(λ_c/λ_min)·e^φ = 1——"
              "扣的 φ 与 λ_min 通过『截断宽度 × 一次区分 × 量子维度 = 1』互相锁定",
    "机制候选": "无外部观察者 ⟹ 截断结构自洽闭合（乘积归一化 = 1）⟹ N 被钉死（解 127.6 ≈ 128 = 2⁷）——"
              "『扣 φ 的形式』=『截断自洽条件的解』，产物 = N=128 的第五条独立路径",
    "读法": "第三代质量 = 截断边缘的量：m_τ/m_μ = (截断宽度 × 量子维度/群归一化 的函数) = λ_min^{−1/2}/√6——"
          "第三代 = 观察者截断的『最后一个区分』，其质量由截断闭合条件唯一决定",
}

R["honest_conclusion"] = {
    "最后半步的状态": "「扣 φ」的显式形式 = 截断闭合条件（λ_min^{1/2}·ln(λ_c/λ_min)·e^φ = 1，0.24%，解 N=127.6）——"
              "链 1（量子维度 φ）与链 2（边缘 λ_min^{−1/2}）通过步 3 精确互锁，φ 不是『额外扣的』而是截断闭合条件的一部分",
    "机制（候选，非坐实）": "『为什么乘积 = 1』= 无外部观察者 ⟹ 截断结构自洽——这一步是最后半步里的最后一层，"
              "读法是自洽归一化，显式公设推导（为什么自洽 ⟹ 乘积 = 1）未坐实",
    "含源 EH 环①的最终状态": "三代轻子谱 m_τ/m_μ = λ_min^{−1/2}/√6（0.32%）/e^{λ_mod−φ}/√6（0.08%）——"
              "所有常数有来源（λ_min/λ_mod/φ/√6），扣的形式 = 截断闭合条件，解 N=127.6 与框架链 2⁷ 差 0.3%——"
              "环①闭合到最后半步『截断自洽 ⟹ 乘积 = 1』的公设推导",
    "三档": "链1/链2/等价条件/闭合条件【数值坐实 0.04-0.32%】；自洽⟹乘积=1【机制候选，公设推导未坐实】",
}
report(R, "exp_C1_final_step")
