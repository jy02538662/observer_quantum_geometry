"""
路 A：d 波口径的自洽能隙（2026-12-26）

卡点：框架 s 波自洽解 Δ̂=4.49t（UV 量级），Δ_物理=215meV vs 实验 d 波 Δ_max=40meV（差 5 倍）。
路 A = 把自洽方程换成 d 波各向异性 Δ(k)=Δ_max·cos(2φ)，看 Δ_max 是否落到实验 40meV、
Tc/Δ_max 是否对上实验 0.29。

d 波自洽方程：1 = λ_d·(1/N)Σ_k cos²(2φ_k)/√(ε_k² + Δ_max²·cos²(2φ_k))
  ε_k = π 磁通能级，φ_k = k 空间方位角。
对照：s 波解 vs d 波解的 Δ、Tc/Δ 比值。
"""
import numpy as np
from scipy.optimize import brentq
from experiments._common import report

R = {}


def piflux_energies_and_phi(L):
    """π 磁通能级 ε=2√(cos²kx+cos²ky) + 方位角 φ=arctan(ky/kx)。"""
    ks = np.linspace(0, np.pi, 2 * L, endpoint=False)
    ens, phis = [], []
    for kx in ks:
        for ky in ks:
            e = 2.0 * np.sqrt(np.cos(kx) ** 2 + np.cos(ky) ** 2)
            # 方位角：以 Dirac 点 (π/2,π/2) 为中心
            phi = np.arctan2(ky - np.pi / 2, kx - np.pi / 2)
            ens.append(e)
            phis.append(phi)
    return np.array(ens), np.array(phis)


L = 8
ens, phis = piflux_energies_and_phi(L)
N = len(ens)

def solve_gap(lam_d, wave="s"):
    if wave == "s":
        f = lambda D: 1.0 - lam_d * np.mean(1.0 / np.sqrt(ens**2 + D**2))
    else:  # d 波：Δ(k)=Δ_max·cos(2φ)
        def f(D):
            gap_k = D * np.cos(2 * phis)
            return 1.0 - lam_d * np.mean(np.cos(2 * phis) * gap_k / np.sqrt(ens**2 + gap_k**2))
    if f(1e-12) >= 0:
        return 0.0
    return brentq(f, 1e-12, 10.0)

ld = 5.04
Ds = solve_gap(ld, "s")
Dd = solve_gap(ld, "d")

lam_mod = np.log(207.0)
def Tc_of(D):
    return 1.0 / (lam_mod - np.log(D))

R["1_gaps"] = {
    "s 波自洽解 Δ_s（t 单位）": round(Ds, 4),
    "d 波自洽解 Δ_d_max（t 单位）": round(Dd, 4),
    "比值 Δ_d/Δ_s": round(Dd / Ds, 4),
}

R["2_Tc_ratio"] = {
    "Tc/Δ（s 波）": round(Tc_of(Ds) / Ds, 4),
    "Tc/Δ_max（d 波）": round(Tc_of(Dd) / Dd, 4),
    "实验对照（铜氧化物 Tc/Δ_max）": "≈0.29（Tc=135K, Δ_max≈40meV）",
}

# 物理值对照：Δ_物理 = Δ̂·Λ，Λ=m²J=48meV，t=400meV
Lambda = 0.0955 * 500.0   # meV（m²J）
t = 400.0                 # meV（铜氧化物）
R["3_physical"] = {
    "Λ=m²J": f"{Lambda:.0f} meV",
    "s 波 Δ_物理 = Δ_s·Λ": f"{Ds * Lambda:.0f} meV（vs 实验 Δ_max 40meV）",
    "d 波 Δ_物理 = Δ_d·Λ": f"{Dd * Lambda:.0f} meV（vs 实验 Δ_max 40meV）",
    "t 口径 Δ_s·t": f"{Ds * t:.0f} meV（UV 量级，s 波解的口径问题）",
}

report(R, "exp_tc_dwave_gap")
