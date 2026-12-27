"""
L 扫描：框架版 Δ(λ_d) 线性的热力学稳定性（2026-12-26）

exp_tc_gap_discrete 用 L=8 得 Δ=1.125λ_d−1.141（线性）。本脚本扫 L=8/12/16，
看线性斜率和截距是否 L 稳定（不漂）——若稳定，框架版换算的热力学成立。

自洽方程：1 = λ_d·(1/N)Σ 1/√(ε_k²+Δ²)，ε_k = π 磁通能级。
"""
import numpy as np
from scipy.optimize import brentq
from experiments._common import report

R = {}


def piflux_energies(L):
    ks = np.linspace(0, np.pi, 2 * L, endpoint=False)
    ens = []
    for kx in ks:
        for ky in ks:
            ens.append(2.0 * np.sqrt(np.cos(kx) ** 2 + np.cos(ky) ** 2))
    return np.array(ens)


def solve_gap(ld, ens):
    N = len(ens)
    def f(D):
        return 1.0 - ld * np.mean(1.0 / np.sqrt(ens**2 + D**2))
    if f(1e-12) >= 0:
        return 0.0
    return brentq(f, 1e-12, 10.0)


lds = [2.0, 3.0, 5.0, 8.0]
rows = []
for L in (8, 12, 16):
    ens = piflux_energies(L)
    gaps = [solve_gap(ld, ens) for ld in lds]
    # 线性拟合 Δ = a·λ_d + b
    a, b = np.polyfit(lds, gaps, 1)
    rows.append({"L": L, "Δ(λ_d=2,3,5,8)": [round(g, 3) for g in gaps],
                 "斜率 a": round(a, 4), "截距 b": round(b, 4)})
R["1_L_scan"] = rows

# 判断：斜率/截距随 L 是否稳定
R["2_stability"] = {
    "读法": "若斜率 a 和截距 b 在 L=8/12/16 收敛（不单调漂移），Δ(λ_d) 线性是热力学的（不是有限尺寸伪影）",
}

# Tc 链（λ_mod 固定 5.33）
lam_mod = np.log(207.0)
Tc_rows = []
for L in (12, 16):
    ens = piflux_energies(L)
    row = {}
    for ld in (3.0, 5.0):
        g = solve_gap(ld, ens)
        row[f"λ_d={ld}"] = {"Δ": round(g, 3), "Tc=Λ/(λ_mod−lnΔ)": round(1.0/(lam_mod - np.log(g)), 4)}
    Tc_rows.append({"L": L, **row})
R["3_Tc_L"] = Tc_rows

report(R, "exp_tc_L_scan")
