"""
墙 5a 完整推进 v2：kagome + 层间 + 自洽 CDW 间隙（修正归一化，2026-12-26）

v1 的 bug：χ 归一化 ÷ngrid³（3D），但 2D kagome 每原胞应 ÷(ngrid² × nkz)。
本版修正：χ_percell = Σ 1/√(ε²+m²) / (ngrid² · nkz)，自洽解 m。

关键：2D van Hove 鞍点 χ(0) 发散 ⟹ U_c=2/χ→0 ⟹ 过度间隙化；加 t_z 正则化 χ ⟹
U_c 上升 ⟹ 间隙比下降。直接算 m/t 随 t_z。
"""
import numpy as np
from experiments._common import report

R = {}

def kagome_bands(kx, ky, t=1.0):
    k1 = kx; k2 = 0.5*kx + np.sqrt(3)/2*ky; k3 = -0.5*kx + np.sqrt(3)/2*ky
    f = np.cos(k1) + np.cos(k2) + np.cos(k3)
    return np.array([-2.0*t, t*(-1+np.sqrt(3+2*f)), t*(-1-np.sqrt(3+2*f))])

def chi_percell(tz, m, ngrid=60, nkz=30, t=1.0):
    """χ_percell = Σ_occ 1/√(ε²+m²) / (ngrid²·nkz)，含层间 t_z。"""
    kx = np.linspace(-np.pi, np.pi, ngrid)
    ky = np.linspace(-np.pi, np.pi, ngrid)
    kz = np.linspace(-np.pi, np.pi, nkz)
    total = 0.0
    for xi in kx:
        for yi in ky:
            bands = kagome_bands(xi, yi, t)
            for e in bands:
                for zi in kz:
                    eps = e + 2 * tz * np.cos(zi)
                    if eps < 0:
                        total += 1.0 / np.sqrt(eps**2 + m**2)
    return total / (ngrid**2 * nkz)

def solve_gap(tz, U, ngrid=60, nkz=30):
    """自洽 m = (U/2)·χ(m)。返回 m（间隙，t 单位）。"""
    V = U / 2.0
    chi0 = chi_percell(tz, 0.0, ngrid, nkz)
    Uc = 2.0 / chi0
    if U <= Uc:
        return 0.0
    # 自洽迭代 m_{n+1} = V·χ(m_n)，从 m0 = √(U-Uc) 起步
    m = np.sqrt(U - Uc)
    for _ in range(30):
        m_new = V * chi_percell(tz, m, ngrid, nkz)
        if abs(m_new - m) < 1e-4:
            m = m_new
            break
        m = 0.5 * (m + m_new)  # 阻尼
    return m

U = 3.03
tzes = [0.0, 0.05, 0.1, 0.2, 0.4]
ngrid = 40; nkz = 20
mvals = []
for tz in tzes:
    m = solve_gap(tz, U, ngrid, nkz)
    mvals.append(m)
R["gap_ratio_vs_tz"] = {
    "t_z（t 单位）": tzes,
    "m/t（自洽间隙，U=3.03）": [round(m, 4) for m in mvals],
    "U_c(t_z) 对照": [round(2.0/chi_percell(tz, 0.0, ngrid, nkz), 4) for tz in tzes],
}
R["verdict"] = {
    "框架单带 2D（t_z=0）m/t": round(mvals[0], 4),
    "t_z=0.1（AV₃Sb₅ 真实）m/t": round(mvals[2], 4),
    "实验 0.047": 0.047,
    "读法": "m/t 是否随 t_z 从大值（2D 过度间隙化）降到接近 0.047",
}
report(R, "exp_kagome_overgap_selfconsistent")
