"""
路 A v2：掺杂费米面的 d 波自洽（2026-12-26）

v1 卡点：π 磁通半填充 = Dirac 点（无费米线），d 波 cos(2φ) 不定义。
v2：加掺杂 μ（费米能级偏离 Dirac 点）⟹ 费米线出现 ⟹ d 波自洽有定义。
μ 用铜氧化物最优掺杂的框架映射 μ≈1.7t（§8.1：p=0.15 对应 μ≈1.71t）。

d 波自洽（费米面壳层）：1 = λ_d·Σ_{|ε−μ|<Λ_sh} cos²(2φ)/√((ε−μ)²+Δ²cos²(2φ))·(1/N)
对照：Δ_d_max 是否落到实验 40meV（=0.1t），Tc/Δ_d_max 是否对上 0.29。
"""
import numpy as np
from scipy.optimize import brentq
from experiments._common import report

R = {}


def piflux_energies_and_phi(L):
    ks = np.linspace(0, np.pi, 2 * L, endpoint=False)
    ens, phis = [], []
    for kx in ks:
        for ky in ks:
            e = 2.0 * np.sqrt(np.cos(kx) ** 2 + np.cos(ky) ** 2)
            phi = np.arctan2(ky - np.pi / 2, kx - np.pi / 2)
            ens.append(e)
            phis.append(phi)
    return np.array(ens), np.array(phis)


L = 12
ens, phis = piflux_energies_and_phi(L)
N = len(ens)

def solve_gap_dwave(lam_d, mu, shell=0.5):
    """d 波自洽（费米面壳层 |ε−μ|<shell）。"""
    mask = np.abs(ens - mu) < shell
    if np.sum(mask) == 0:
        return 0.0
    e_shell = ens[mask] - mu
    p_shell = phis[mask]
    def f(D):
        gk = D * np.cos(2 * p_shell)
        return 1.0 - lam_d * np.mean(np.cos(2 * p_shell) * gk / np.sqrt(e_shell**2 + gk**2))
    # d 波：f(0+)≈1>0、f(∞)→1−λ_d·⟨|cos2φ|⟩<0（λ_d>1.57 时）——零点在正方向
    if f(10.0) >= 0:
        return 0.0   # λ_d 太小，f 不降过 0，无解
    return brentq(f, 1e-12, 10.0)

# 扫 μ（掺杂），看 d 波 Δ_max 的出现和值
mus = [0.3, 0.7, 1.0, 1.5, 1.7]
rows = []
for mu in mus:
    Dd = solve_gap_dwave(5.04, mu)
    rows.append({"μ/t": mu, "Δ_d_max（t）": round(Dd, 4)})
R["1_dwave_vs_mu"] = rows

# 若 μ=1.7 有解：对照物理值
Dd_17 = solve_gap_dwave(5.04, 1.7)
if Dd_17 > 0:
    Lambda = 0.0955 * 500.0   # meV
    t = 400.0                 # meV
    lam_mod = np.log(207.0)
    Tc = Lambda / (lam_mod - np.log(Dd_17))
    R["2_physical_check"] = {
        "μ=1.7t 的 Δ_d_max": round(Dd_17, 4),
        "Δ_物理 = Δ_d·Λ": f"{Dd_17 * Lambda:.0f} meV（实验 Δ_max 40meV）",
        "Tc = Λ/(λ_mod−lnΔ_d)": f"{Tc:.1f} meV = {Tc*11.6:.0f} K（实验 90–135K）",
        "Tc/Δ_d_max": round(Tc / (Dd_17 * Lambda) * 1.0, 3),
    }
R["3_experiment"] = {
    "实验（铜氧化物，d 波）": "Δ_max≈40meV、Tc≈135K、Tc/Δ_max≈0.29",
    "铁基（Graser 2009）": "s± 波与 d_{x²-y²} 波近简并（多费米面片近嵌套）——铁基不是干净 d 波，是 s±/d 竞争",
}
report(R, "exp_tc_dwave_doped")
