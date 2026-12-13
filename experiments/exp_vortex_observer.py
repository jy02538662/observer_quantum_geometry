"""
验证最后一半：拓扑缺陷（涡旋）的绕数 n → 观察者（低能束缚态）数量 = n。

预言：观察者数量 = 拓扑荷 = 绕数 n。涡旋（绕数 n）在 π-flux（Dirac 半金属）芯产生 n 个低能束缚态。

构造：π-flux 跳跃加涡旋相位（绕涡旋芯一圈相位变化 2πn）。

判据：涡旋芯的低能束缚态（|E| 接近 0 + IPR 大）数量 = 绕数 n。

Code: `py -m experiments.exp_vortex_observer`
"""
import numpy as np
from experiments._common import report

R = {}

def pi_flux_vortex(L, n):
    """π-flux 环面 + 中心绕数 n 的涡旋（跳跃加涡旋相位）。"""
    N = L * L
    H = np.zeros((N, N), dtype=complex)
    def idx(x, y): return (x % L) * L + (y % L)
    cx, cy = L // 2 - 0.5, L // 2 - 0.5   # 涡旋芯（中心）
    def phi(x, y):
        return np.arctan2(y - cy, x - cx)
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            # x 方向跳跃
            j = idx(x + 1, y)
            H[i, j] -= 1.0 * np.exp(1j * n * (phi(x + 1, y) - phi(x, y)))
            H[j, i] -= 1.0 * np.exp(-1j * n * (phi(x + 1, y) - phi(x, y)))
            # y 方向跳跃（π 磁通 + 涡旋相位）
            j = idx(x, y + 1)
            ph = (-1.0) ** x
            H[i, j] -= ph * np.exp(1j * n * (phi(x, y + 1) - phi(x, y)))
            H[j, i] -= ph * np.exp(-1j * n * (phi(x, y + 1) - phi(x, y)))
    return H

def ipr(psi):
    p = np.abs(psi) ** 2
    return float(np.sum(p ** 2) / np.sum(p) ** 2)

L = 12

R["1_vortex_bound_states"] = {}
for n in [1, 2]:
    H = pi_flux_vortex(L, n)
    ev = np.linalg.eigvalsh(H)
    # 低能态（接近零能）
    low = [e for e in ev if abs(e) < 0.5]
    R["1_vortex_bound_states"][f"绕数 n={n}"] = {
        "低能态数（|E|<0.5）": len(low),
        "低能态能量": [round(e, 3) for e in sorted(low)],
    }

# 数局域低能态（IPR 大的低能态 = 涡旋芯束缚态）
def count_localized_low_energy(L, n):
    H = pi_flux_vortex(L, n)
    ev, U = np.linalg.eigh(H)
    localized = 0
    for k in range(U.shape[1]):
        if abs(ev[k]) < 0.8 and ipr(U[:, k]) > 0.1:
            localized += 1
    return localized

R["2_localized_observer"] = {}
for n in [1, 2]:
    R["2_localized_observer"][f"绕数 n={n} 的局域低能束缚态（观察者）"] = count_localized_low_energy(L, n)

R["verdict"] = {
    "预言": "观察者数量 = 拓扑荷 = 绕数 n（涡旋芯的局域低能束缚态数量 = 绕数 n）",
    "结果": {f"n={n}": count_localized_low_energy(L, n) for n in [1, 2]},
    "判读": "若局域束缚态数量 = 绕数 n，则「观察者=拓扑荷」预言成立",
    "诚实边界": "这是 L=12 的数值验证，「涡旋芯束缚态数量=绕数」的精确对应（含 Majorana/Kramers 对）还需进一步坐实",
}
report(R, "exp_vortex_observer")
