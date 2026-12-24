"""
超导线缺口补全（一）：破简并交叉点的 η→0 外推

二十二刀（L=32）显示交叉点 μ_c 随 L/η 游走不单调收敛。本脚本做定量外推：
细 μ 网格（0.01）+ L=12~40，精确插值交叉点 μ_c(η)，然后 η→0 外推
（η = 平均能级间距/2 ∝ 1/L²）——若外推有干净极限，则「掺杂破简并、配对赢」
的交叉点有定量值；若发散/无极限，诚实记录「交叉点无干净热力学值（η 定义依赖）」。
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


Lam = 0.5
mus = np.arange(0.0, 1.501, 0.01)
Ls = (12, 16, 20, 24, 28, 32, 36, 40)
crossover = {}

for L in Ls:
    ev = np.linalg.eigvalsh(torus_D(L))
    ev = ev[np.abs(ev) > 1e-9]
    ev = np.sort(ev)
    nlev = len(ev)
    dbar = (ev[-1] - ev[0]) / nlev
    eta = dbar / 2.0
    ratio = []
    for mu in mus:
        deep = ev[ev < -abs(mu)]
        sc = np.sum(1.0 / (2.0 * np.abs(deep))) if len(deep) else 0.0
        shell = ev[np.abs(ev - mu) < Lam]
        sp = np.sum(1.0 / (2.0 * np.sqrt((shell - mu) ** 2 + eta ** 2))) if len(shell) else 0.0
        ratio.append(sp / sc if sc > 0 else 0.0)
    ratio = np.array(ratio)
    # 交叉点：ratio 过 1 的位置（线性插值）
    mu_c = None
    for i in range(len(ratio) - 1):
        if (ratio[i] - 1.0) * (ratio[i + 1] - 1.0) < 0:
            mu_c = mus[i] + (1.0 - ratio[i]) * (mus[i + 1] - mus[i]) / (ratio[i + 1] - ratio[i])
            break
    crossover[L] = (eta, mu_c)
    R[f"L{L}"] = {"η": round(float(eta), 5), "交叉点 μ_c": round(float(mu_c), 4) if mu_c else None}

# η→0 外推（线性拟合 μ_c vs η）
pts = [(eta, mu_c) for L, (eta, mu_c) in crossover.items() if mu_c is not None]
if len(pts) >= 3:
    etas = np.array([p[0] for p in pts])
    mcs = np.array([p[1] for p in pts])
    fit = np.polyfit(etas, mcs, 1)
    mu_c_0 = fit[1]   # 截距 = η→0 极限
    R["2_extrapolation"] = {
        "拟合 μ_c(η) = a·η + b": [round(float(fit[0]), 4), round(float(fit[1]), 4)],
        "μ_c(η→0) 外推值": round(float(mu_c_0), 4),
        "外推可信度": "看 η 依赖是否弱（斜率小）+ 数据点是否贴直线",
    }

R["verdict"] = {
    "破简并交叉点 η→0 外推": "若 μ_c(η→0) 有干净极限（μ~0.3-0.7t）⟹ 交叉点定量值拿到；若 η 依赖强/非线性 ⟹ 交叉点无干净热力学值，结论保持「交叉存在 + 量级」",
    "诚实边界": "Λ=0.5 壳宽手选（交叉点依赖 Λ）；η 正则化是有限格点替换（连续极限 N(ξ)→态密度）；单带 π 磁通",
}
report(R, "exp_doping_crossover")
