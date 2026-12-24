"""
② 键序通道 U 的跑动：壳求和极化系数 b(Λ) + Stoner 标度 μ 候选

新入口（预印本 1.36 的下游）：U 的形状已定（dimer 双占据、键序通道、K<0 携带）。
现在算 U 的跑动：
1. 壳求和系数 b(Λ) = Σ_{α occ, β unocc, sep ∈ [Λ, Λ·e^δ]} |⟨α|Γ|β⟩|²/sep（每对数壳）
   —— 这是 β 函数系数：β(U) = b(Λ)·U²（RPA 梯形：U_eff = U₀/(1−U₀χ(>Λ))，
   dU/dlnΛ = U²·dχ/dlnΛ = U²·b(Λ)）。
   b(Λ) ≈ 常数 ⟹ 对数流（marginal）；b(Λ) ∝ Λ^p ⟹ 幂律流。
2. 强耦合标度：χ(>Λ*) = 1（U₀=t=1 单位）⟹ Stoner 标度 μ 候选。

交错质量 m 作 IR 正规子（框架自己的正规子，1.30 用过 m=0.1）。
N=8、N=12 π 磁通（N=12 交叉验证尺寸依赖）。
"""
import numpy as np
from experiments._common import report

R = {}


def torus_D(L, m=0.0):
    N = L * L
    D = np.zeros((N, N))
    def idx(x, y):
        return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
            D[i, i] = m * (1.0 if (x + y) % 2 == 0 else -1.0)   # 交错质量 m·Γ
    return D


def susceptibility_profile(L, m):
    D = torus_D(L, m)
    N = L * L
    ev, U = np.linalg.eigh(D)
    GAM = np.diag([1.0 if ((i // L) + (i % L)) % 2 == 0 else -1.0 for i in range(N)])
    occ = ev < 0
    unocc = ~occ
    pairs = []
    for a in np.where(occ)[0]:
        for b in np.where(unocc)[0]:
            sep = ev[b] - ev[a]
            mel = U[:, a] @ (GAM @ U[:, b])
            pairs.append((sep, abs(mel) ** 2))
    pairs.sort(key=lambda t: t[0])
    seps = np.array([p[0] for p in pairs])
    w = np.array([p[1] for p in pairs])
    # 对数壳：bin 边界几何序列
    bins = np.geomspace(seps[0] * 1.01, seps[-1] * 0.99, 41)
    bvals = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        mask = (seps >= lo) & (seps < hi)
        bvals.append(np.sum(w[mask] / seps[mask]))
    # 累积 χ(>Λ)（从大到小）
    cum = []
    for i in range(len(bins) - 1, -1, -1):
        mask = seps >= bins[i]
        cum.append(np.sum(w[mask] / seps[mask]))
    cum = np.array(cum[::-1])
    return bins, np.array(bvals), cum


for (L, m) in [(8, 0.05), (8, 0.2), (12, 0.05)]:
    bins, bvals, cum = susceptibility_profile(L, m)
    # 中间段平稳性（避开两端 bin 效应）
    mid = bvals[4:-4]
    R[f"b_L{L}_m{m}"] = {
        "b(Λ) 中间段 mean": round(float(np.mean(mid)), 4),
        "b(Λ) 变异系数（≈0 则对数流）": round(float(np.std(mid) / np.mean(mid)), 4),
        "b(Λ) 首/中/尾（对数壳）": [round(float(bvals[2]), 4), round(float(bvals[len(bvals)//2]), 4), round(float(bvals[-3]), 4)],
        "χ(>Λ) 最大值（Λ→最小壳）": round(float(cum[0]), 4),
        "χ(>Λ) 在 Λ≈2 处": round(float(cum[np.argmin(np.abs(bins - 2.0))]), 4),
    }
    # Stoner 标度：χ(>Λ*) = 1
    crossing = None
    for i in range(len(cum)):
        if cum[i] >= 1.0:
            crossing = float(bins[i])
            break
    R[f"b_L{L}_m{m}"]["χ(>Λ) 跨 1 的 Λ*（μ 候选，单位 t）"] = crossing

R["interpretation"] = {
    "marginal 判据": "b(Λ) 每对数壳≈常数 ⟹ β(U)=b·U² 对数流（marginal）；若 b(Λ)∝Λ 则为幂律（relevant）。",
    "μ 候选": "Λ* = Stoner 标度（χ(>Λ*)=1，U₀=t 单位）= 键序通道 U 跑强（CDW 失稳）的标度——这是 μ 来源的新候选（框架内生，从 D 的谱直接算）。",
}
report(R, "exp_bridge2_U_running")
