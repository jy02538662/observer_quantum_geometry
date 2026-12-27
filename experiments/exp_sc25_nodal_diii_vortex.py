"""
超导推进 主线B（2026-12-25）：涡旋芯 Majorana 计数在「节点 DIII」下是否仍成立

问题（六条线 P0 线 2 的开放项）：Read-Green/Sato 的 |C| 个 Majorana 零模计数是
【完全 gap 手征超导】的严格定理；框架的无磁场 DIII 配对（Δ=J，谷 Kramers）是
【节点】的（卡 Bogoliubov-Fermi 表面，1.30 之一/之三）——计数能否直接套用，需单独核查。

本脚本三组对照（同一 L、同一交错质量 m）：
  A. 无涡旋参照：DIII 节点配对的体 min-gap（应 ≈0，节点坐实）；
  B. 控制组：完全 gap 的手征 p+ip（D 类）+ 涡旋 → 孤立近零模（计数定理适用）；
  C. 主线：节点 DIII（Δ=J·涡旋相位）+ 涡旋 → 近零模是否孤立存活（受保护）
     vs 并入节点连续谱（计数不适用）。
诊断量：最低 |E|、次低 |E| 间隔、最低模局域化（IPR）。
"""
import sys
from pathlib import Path

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}


def pi_flux(L):
    N = L * L
    H = np.zeros((N, N))

    def idx(x, y):
        return (x % L) * L + (y % L)

    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            j = idx(x + 1, y); H[i, j] -= 1.0; H[j, i] -= 1.0
            j = idx(x, y + 1); ph = (-1.0) ** x; H[i, j] -= ph; H[j, i] -= ph
    return H


def staggered(L):
    N = L * L
    return np.diag([(-1.0) ** (x + y) for x in range(L) for y in range(L)])


def find_J(H, tol=1e-8):
    ev, evec = np.linalg.eigh(H)
    N = len(ev)
    J = np.zeros((N, N))
    i = 0
    while i < N:
        j = i
        while j < N and abs(ev[j] - ev[i]) < tol:
            j += 1
        m = j - i
        if m % 2 != 0:
            return None
        sub = evec[:, i:j]
        for k in range(0, m, 2):
            J += np.outer(sub[:, k + 1], sub[:, k]) - np.outer(sub[:, k], sub[:, k + 1])
        i = j
    return J


def p_ip_pairing(L, D0):
    N = L * L
    P = np.zeros((N, N), dtype=complex)

    def idx(x, y):
        return (x % L) * L + (y % L)

    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            j = idx(x + 1, y); P[i, j] += D0 / 2.0; P[j, i] -= D0 / 2.0
            j = idx(x, y + 1); P[i, j] += 1j * D0 / 2.0; P[j, i] -= 1j * D0 / 2.0
    return P


def vortex_phase(L):
    N = L * L
    cx, cy = (L - 1) / 2.0, (L - 1) / 2.0
    th = np.zeros(N)
    for x in range(L):
        for y in range(L):
            i = (x % L) * L + (y % L)
            dx, dy = x - cx, y - cy
            if dx * dx + dy * dy < 1e-12:
                th[i] = 0.0
            else:
                th[i] = np.arctan2(dy, dx)
    return th


def bdg_lowest(H, Delta):
    N = H.shape[0]
    Z = np.zeros((N, N), dtype=complex)
    Hb = np.block([[H, Delta], [Delta.conj().T, -H]]).astype(complex)
    ev, evv = np.linalg.eigh(Hb)
    order = np.argsort(np.abs(ev))
    lowest = [abs(ev[order[k]]) for k in range(6)]
    psi0 = evv[:, order[0]]
    dens = np.abs(psi0[:N]) ** 2 + np.abs(psi0[N:]) ** 2
    ipr = float(np.sum(dens ** 2))
    return ev, lowest, ipr


for L in (20, 24):
    H = pi_flux(L) + 0.5 * staggered(L)
    J = find_J(H)
    th = vortex_phase(L)
    phase_mat = np.exp(1j * (th[:, None] + th[None, :]) / 2.0)
    # A. 无涡旋（节点参照，Δ₀ 扫描：Δ₀≤m 应 gap、Δ₀>m 应出节点）
    for D0 in (0.5, 1.0):
        Delta_nodal0 = D0 * J.astype(complex)
        evA, lowA, _ = bdg_lowest(H, Delta_nodal0)
        R[f"L{L}_A_Delta{D0}"] = {"A 无涡旋 Δ=J 体 min-gap": round(float(np.min(np.abs(evA))), 5),
                                  "解析预期": f"√(m²+Δ₀²)={np.sqrt(0.25 + D0 * D0):.4f}（Δ₀>m 时节点区应显著小于此值）"}
    # B. 控制：完全 gap p+ip + 涡旋
    Pip = p_ip_pairing(L, 0.5)
    Delta_pip_v = Pip * phase_mat
    evB, lowB, iprB = bdg_lowest(H, Delta_pip_v)
    # C. 主线：DIII Δ=J + 涡旋（Δ₀ 扫描：gap 区 0.5 / 节点区 1.0）
    for D0 in (0.5, 1.0):
        Delta_J_v = D0 * J.astype(complex) * phase_mat
        evC, lowC, iprC = bdg_lowest(H, Delta_J_v)
        R[f"L{L}_C_Delta{D0}"] = {
            "C Δ=J+涡旋 最低6|E|": [round(e, 5) for e in lowC],
            "C 最低模 IPR": round(iprC, 5),
        }
    R[f"L{L}"] = {
        "B 完全gap p+ip+涡旋 最低6|E|": [round(e, 5) for e in lowB],
        "B 最低模 IPR": round(iprB, 5),
    }

R["verdict"] = {
    "判定标准": "计数定理适用 ⟺ 涡旋芯存在【孤立、局域、受保护的近零模】（在体隙内孤立 + IPR O(1)）；节点超导下体隙=0，若最低模并入节点连续谱（无孤立间隔、能量不随 L 下压），则 |C| 计数定理不直接适用",
    "预期": "B 组（完全 gap）应给出孤立近零模（定理适用）；C 组（节点）若最低 |E| 不孤立/不局域 ⟹ 计数不能直接套——判生死预言需改写（完全 gap 构造或节点结构信号），见落盘",
}
report(R, "exp_sc25_nodal_diii_vortex")
