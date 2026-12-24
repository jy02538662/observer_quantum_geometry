"""
第十四刀（大 L 定量版 v2）：破简并判据——掺杂 μ 下 CDW 通道 vs 配对通道

v1 的教训：S_pair = Σ 1/(2|ε−μ|) 在有限格点下有奇点伪影——某能级恰好
贴近 μ 时 1/(2|ε−μ|) 爆炸（L=12 μ=1.0 处 2e15）。物理上该奇点不存在：
连续极限里 ∫dξ N(ξ)/(2ξ) 在 ξ→0 有限（N(ξ)→态密度）。
本版正则化：η = 平均能级间距 δ̄/2，S_pair = Σ_{|ε−μ|<Λ} 1/(2√((ε−μ)²+η²))。
S_CDW 无奇点（严格 ε<−|μ|），不正则化。

物理（T=0 锐截断，零模排除）：
- CDW 通道（Q 嵌套粒子-空穴对）：S_CDW(μ) = Σ_{ε<−|μ|} 1/(2|ε|)
  μ=0 全谱（对数发散型）；μ≠0 浅层发散对掉出 ⟹ 单调衰减
- 配对通道（谷间 Cooper 壳）：S_pair(μ) = Σ_{|ε−μ|<Λ} 1/(2√((ε−μ)²+η²))
  BCS log，任何 μ 都存在
- 判据：S_pair/S_CDW 随 μ 上升 ⟹ 掺杂破简并、配对赢
"""
import numpy as np
from experiments._common import report

R = {}


def torus_D(L):
    N = L * L
    D = np.zeros((N, N))

    def idx(x, y): return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
    return D


Lam = 0.5  # 费米面壳宽
Ls = (8, 12, 16, 20, 24, 32)
mus = np.round(np.arange(0.0, 1.51, 0.05), 2)
curves = {}

for L in Ls:
    ev = np.linalg.eigvalsh(torus_D(L))
    ev = ev[np.abs(ev) > 1e-9]          # 零模排除
    ev = np.sort(ev)
    # 平均能级间距（谱宽 / 能级数）→ 正则化 η
    nlev = len(ev)
    dbar = (ev[-1] - ev[0]) / nlev
    eta = dbar / 2.0
    S_CDW, S_pair = [], []
    for mu in mus:
        deep = ev[ev < -abs(mu)]
        sc = np.sum(1.0 / (2.0 * np.abs(deep))) if len(deep) else 0.0
        shell = ev[np.abs(ev - mu) < Lam]
        sp = np.sum(1.0 / (2.0 * np.sqrt((shell - mu) ** 2 + eta ** 2))) if len(shell) else 0.0
        S_CDW.append(sc)
        S_pair.append(sp)
    S_CDW = np.array(S_CDW)
    S_pair = np.array(S_pair)
    ratio = np.divide(S_pair, S_CDW, out=np.full_like(S_pair, np.nan), where=S_CDW != 0)
    curves[L] = (mus, S_CDW, S_pair, ratio, eta)
    R[f"L{L}"] = {
        "η（平均能级间距/2）": round(float(eta), 5),
        "S_CDW(μ=0/0.5/1.0/1.5)": [round(float(s), 3) for s in [S_CDW[0], S_CDW[10], S_CDW[20], S_CDW[30]]],
        "S_pair(μ=0/0.5/1.0/1.5)": [round(float(s), 3) for s in [S_pair[0], S_pair[10], S_pair[20], S_pair[30]]],
        "比值(μ=0/0.5/1.0/1.5)": [round(float(r), 3) if np.isfinite(r) else None for r in [ratio[0], ratio[10], ratio[20], ratio[30]]],
    }

# 趋势检验：每个 L 用最后 10 个点（μ=1.05~1.5）的平均 vs 前段（μ=0.05~0.5）的平均
trend = {}
for L in Ls:
    _, _, _, ratio, _ = curves[L]
    lo = np.nanmean([r for r in ratio[1:11] if np.isfinite(r)])
    hi = np.nanmean([r for r in ratio[21:] if np.isfinite(r)])
    trend[L] = {"均值(μ≤0.5)": round(float(lo), 3), "均值(μ≥1.05)": round(float(hi), 3),
                "高/低": round(float(hi / lo), 2) if lo > 0 else None}

R["2_trend"] = trend
R["verdict"] = {
    "破简并判据（大 L 定量版 v2）": "正则化（η=能级间距/2）后看：S_CDW 随 μ 单调衰减（嵌套对掉出）、S_pair 壳持续——若各 L「高/低」比值稳定 >1，则掺杂破简并、配对赢是定量趋势",
    "诚实边界": "单带 π 磁通 + T=0 锐截断；Λ=0.5 壳宽手选；η 正则化=有限格点能级离散的物理替换（连续极限 N(ξ)→态密度，奇点不存在）",
}
report(R, "exp_doping_channel_winner_L")
