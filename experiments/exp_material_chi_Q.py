"""
判据机扩展 2（第十八刀）：χ(Q) 特定通道——2H-NbSe₂ 3×3 CDW 嵌套

单带代理（十六刀）判 2H-NbSe₂「比值 0.21 很稳」vs 实验 Tc 7.2K + CDW 共存——边界 2。
根因：χ_percell 是总态密度型判据，捕捉不到「特定 Q 的费米面嵌套」。
本刀算 χ(Q) 的 Q 分辨版本：χ(Q) = 2Σ_{α occ, β unocc} |⟨α|ρ(Q)|β⟩|²/(ε_β−ε_α)，
ρ(Q) = diag(e^{i2π(q₁i+q₂j)})——找嵌套增强的波矢，对照 3×3 CDW 波矢 Q=(1/3,1/3)。

模型（Colli SI，arXiv:1711.09269 图 S1a：三角格 1NN/2NN/3NN）：
t₁=5.6 meV（1NN）、t₂=11.9 meV（2NN，√3a）、t₃=2.5 meV（3NN，2a）、μ=−9.4 meV。
2NN 方向：(1,1),(2,−1),(−1,2)；3NN 方向：(2,0),(0,2),(2,−2)。
"""
import numpy as np
from experiments._common import report

R = {}


def tri_D_3nn(L, t1=1.0, t2=0.0, t3=0.0):
    N = L * L
    D = np.zeros((N, N))

    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                q = idx(i + di, j + dj); D[p, q] += t1; D[q, p] += t1
            for (di, dj) in [(1, 1), (2, -1), (-1, 2)]:
                q = idx(i + di, j + dj); D[p, q] += t2; D[q, p] += t2
            for (di, dj) in [(2, 0), (0, 2), (2, -2)]:
                q = idx(i + di, j + dj); D[p, q] += t3; D[q, p] += t3
    return D


def chi_Q(D, L, q1, q2, mu=0.0):
    ev, U = np.linalg.eigh(D)
    occ = ev < mu - 1e-9
    unocc = ev > mu + 1e-9
    # ⟨α|ρ(Q)|β⟩ = Σ_j e^{iQ·r_j} U*_{jα} U_{jβ}（每行 j 乘 ph_j）
    ph = np.zeros(L * L, complex)
    for j in range(L):
        for i in range(L):
            ph[(j % L) * L + (i % L)] = np.exp(2j * np.pi * (q1 * i + q2 * j))
    M = (U.conj().T * ph[None, :]) @ U   # M[α,β] = Σ_j ph_j U*_{jα} U_{jβ}
    M = M[np.ix_(occ, unocc)]
    den = (ev[occ][:, None] - ev[unocc][None, :])
    return 2.0 * np.sum(np.abs(M) ** 2 / den)


L = 9
# Colli 参数（meV 单位，整体标度无关，取 t1=1 单位：t2/t1=2.125、t3/t1=0.446、μ/t1=−1.68）
D = tri_D_3nn(L, t1=1.0, t2=2.125, t3=0.446)

# χ(Q) 扫描：9×9 网格（含 3×3 波矢 (1/3,1/3)）
grid = np.array([[q1, q2] for q1 in np.arange(9) / 9 for q2 in np.arange(9) / 9])
vals = np.array([chi_Q(D, L, q1, q2, mu=0.0) for q1, q2 in grid])
# 静态 Lindhard χ(Q)<0 是标准约定；嵌套强度 = |χ(Q)|（排除 Q=0 恒等 0 点）
nz = [k for k in range(len(grid)) if not (grid[k][0] == 0 and grid[k][1] == 0)]
order = sorted(nz, key=lambda k: vals[k])   # 从最负（|χ| 最大）排序
top3 = [(round(float(grid[k][0]), 3), round(float(grid[k][1]), 3), round(float(vals[k]), 2)) for k in order[:3]]
chi_3x3 = chi_Q(D, L, 1 / 3, 1 / 3, mu=0.0)
rank_3x3 = sum(1 for k in nz if vals[k] <= chi_3x3)   # 比它更负（更强）的通道数

R["1_chi_Q_scan_half_filling"] = {
    "L": L,
    "|χ| 最强 3 个波矢 (q1,q2,χ)": top3,
    "χ(1/3,1/3)（3×3 CDW）": round(float(chi_3x3), 2),
    "3×3 在非零 Q 通道中的排名（1=最强）": rank_3x3,
    "非零 Q 通道总数": len(nz),
}

# 化学势 μ=−9.4 meV（Colli 拟合值，t1 单位 −1.68）——费米面位置对嵌套的影响
vals_mu = np.array([chi_Q(D, L, q1, q2, mu=-1.68) for q1, q2 in grid])
order_mu = sorted(nz, key=lambda k: vals_mu[k])
top3_mu = [(round(float(grid[k][0]), 3), round(float(grid[k][1]), 3), round(float(vals_mu[k]), 2)) for k in order_mu[:3]]
chi_3x3_mu = chi_Q(D, L, 1 / 3, 1 / 3, mu=-1.68)
rank_3x3_mu = sum(1 for k in nz if vals_mu[k] <= chi_3x3_mu)
R["2_chi_Q_mu_Colli"] = {
    "μ=−1.68 t₁（Colli 化学势）": {
        "|χ| 最强 3 个波矢": top3_mu,
        "χ(1/3,1/3)（3×3 CDW）": round(float(chi_3x3_mu), 2),
        "3×3 在非零 Q 通道中的排名": rank_3x3_mu,
    }
}

R["verdict"] = {
    "χ(Q) 特定通道（2H-NbSe₂）": "若 χ(1/3,1/3) 位于分布高端（百分位高、或 χmax 就在 3×3 波矢附近）⟹ 特定 Q 嵌套判据捕捉到 3×3 CDW 通道；否则需更大 L 或 FS 细节",
    "对照": "实验 2H-NbSe₂：3×3 CDW（Tc_CDW≈33K）+ SC（Tc≈7.2K）共存——特定 Q 嵌套是判据机的必要扩展",
}
report(R, "exp_material_chi_Q")
