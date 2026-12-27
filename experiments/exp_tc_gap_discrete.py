"""
框架版 Δ_gap(λ_d)：离散观察者态谱的自洽能隙方程（2026-12-26）

BCS 的 Δ = ω·e^{−1/λ} 是「连续谱积分」的解（指数衰减，强耦合失效）。
框架的谱是「离散的」（Chebyshev 零点 / 有限格点能级）⟹ 自洽方程的和是有限的，
解 Δ(λ_d) 可能不是指数——这是「强耦合 λ→Tc 换算」卡点的框架版出路。

自洽方程（BCS 型，离散）：1 = λ_d · (1/N) Σ_k 1/√(ε_k² + Δ²)
  其中 ε_k = π 磁通能级（L=8，64 个），λ_d = 配对道特征值（RPA d 波道的强度）。
扫 λ_d，数值解 Δ(λ_d)，看形式（指数 vs 幂律），再代入 Tc = Λ/(λ_mod − ln Δ)。
"""
import numpy as np
from scipy.optimize import brentq
from experiments._common import report

R = {}


def piflux_energies(L):
    """π 磁通能级 ε = ±2√(cos²kx+cos²ky)（L×L torus，磁 BZ）。"""
    ks = np.linspace(0, np.pi, 2 * L, endpoint=False)
    ens = []
    for kx in ks:
        for ky in ks:
            e = 2.0 * np.sqrt(np.cos(kx) ** 2 + np.cos(ky) ** 2)
            ens.append(e)
    return np.array(sorted(ens))

L = 8
ens = piflux_energies(L)
N = len(ens)

def gap_equation(lam_d, Delta):
    """1 − λ_d·(1/N)Σ 1/√(ε²+Δ²) = 0"""
    return 1.0 - lam_d * np.mean(1.0 / np.sqrt(ens**2 + Delta**2))

def solve_gap(lam_d):
    """解 Δ(λ_d)。gap_equation(Δ) 随 Δ 增到 1；gap_equation(0+)<0 ⟹ 有解。"""
    if gap_equation(lam_d, 1e-12) >= 0:
        return 0.0   # λ_d 太小（1−λ_d·Σ≥0），无配对解
    return brentq(lambda D: gap_equation(lam_d, D), 1e-12, 10.0)

lambdas_d = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0]
gaps = [solve_gap(ld) for ld in lambdas_d]

R["1_gap_vs_lambdad"] = {
    "λ_d 扫描": lambdas_d,
    "Δ(λ_d)（离散谱自洽解，L=8）": [round(g, 4) for g in gaps],
}

# 对照 BCS 指数形式：Δ_BCS = ω·e^{−1/λ}（ω=1 归一）
R["2_contrast_BCS"] = {
    "BCS 指数 Δ=ω·e^{−1/λ}（λ=2→0.607、λ=5→0.819）": "指数在强耦合几乎不衰减（饱和）",
    "框架离散谱（看上面 Δ(λ_d) 是否饱和 vs 继续升）": "若 Δ 随 λ_d 继续升（非饱和），离散谱给非指数解——强耦合不失效",
}

# 代入 Tc = Λ/(λ_mod − ln Δ)（Λ=1，λ_mod=5.3327）
lam_mod = np.log(207.0)
Tc_rows = []
for ld, g in zip(lambdas_d, gaps):
    if g > 0 and g < 1:
        Tc = 1.0 / (lam_mod - np.log(g))
        Tc_rows.append({"λ_d": ld, "Δ": round(g, 3), "Tc=Λ/(λ_mod−lnΔ)": round(Tc, 4)})
R["3_Tc_chain"] = {
    "框架版 Tc(λ_d) 链": Tc_rows,
    "读法": "Tc 随 λ_d 的变化——若 Tc(λ_d) 单调升且不饱和，框架版换算在强耦合区有效",
}

R["verdict"] = {
    "做了": "离散观察者态谱（π 磁通 L=8）的自洽能隙方程，解 Δ(λ_d)，再代入 Tc=Λ/(λ_mod−lnΔ)",
    "判定": "① Δ(λ_d) 非指数（强耦合不饱和）⟹ 框架版换算打通 λ_d→Tc 强耦合区；② Δ(λ_d) 指数饱和 ⟹ 离散谱也救不了，需另想",
}
report(R, "exp_tc_gap_discrete")
