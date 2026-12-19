"""
C-1 用非微扰框架攻三代：通量模型检验（2026-12-19）

读法候选：「代 = S₃ 共轭类」⟹ 恒等 = 0 通量、转置 = π 通量、3-循环 = 2π/3 通量。
用非微扰框架（格点对角化）算三个通量模型的谱隙（交错质量 m 开隙），看三代质量标度是否在格点层有差异。
理论预期：{D,Γ}=0（二部图）⟹ 谱 ±E 对称 ⟹ 能隙 = 2m 与通量无关——若坐实，「代 ≠ 通量」判负，
  代的不同不在格点通量层（在代数 A 结构层）。
"""
import numpy as np
from experiments._common import report

R = {}

L = 6
n = L * L
def idx(x, y):
    return (x % L) * L + (y % L)

def flux_D(phase):   # phase = 面通量相位（0, π, 2π/3）
    w = np.exp(1j * phase)
    D = np.zeros((n, n), dtype=complex)
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            D[i, idx(x + 1, y)] = 1.0; D[idx(x + 1, y), i] = 1.0
            D[i, idx(x, y + 1)] = w ** x; D[idx(x, y + 1), i] = w ** (-x)
    return D

G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])

rows = {}
for name, phase in [("0 通量（恒等）", 0.0), ("π 通量（转置）", np.pi), ("2π/3 通量（3-循环）", 2 * np.pi / 3)]:
    D = flux_D(phase)
    # 厄米性检查
    herm = float(np.max(np.abs(D - D.conj().T)))
    # {D, Γ} 反对易检查
    antic = float(np.max(np.abs(D @ G + G @ D)))
    # 交错质量开隙
    m_val = 0.5
    ev = np.linalg.eigvalsh((D + m_val * G + (D + m_val * G).conj().T) / 2).real
    gap = float(min(abs(ev)))
    rows[name] = {"厄米误差": herm, "{D,Γ} 误差": antic, "能隙 Δ(m=0.5)": round(gap, 6), "预期 2m=1.0": 1.0}

R["scan"] = rows

R["honest_conclusion"] = {
    "预期": "{D,Γ}=0 对所有通量成立（二部图）⟹ 能隙 = 2m 与通量无关 ⟹ 「代 = 通量」读法判负",
    "判读": "若三个能隙全 = 2m=1.0 ⟹ 代的不同不在格点通量层，而在代数 A 结构层（内容/耦合）——"
            "非微扰格点算不到「为什么 16.8」，16.8 的闭合需要表示论推导（√6 的来源）",
    "非微扰框架的适用边界": "格点对角化能算谱/标度律（如 U_eff(d) 的 2k_F 振荡），不能生成代数结构等式（√6、双对数）——"
            "后者是公设→表示论的推导活，不是数值活",
}
report(R, "exp_C1_flux_generation")
