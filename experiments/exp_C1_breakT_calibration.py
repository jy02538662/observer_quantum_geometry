"""
C-1 破 T′ 扇区 O 标定：U = μ_obs·O vs Mott 判据 U/W（2026-12-19 终）

判断「入口」离 Mott 相变多远：U = μ_obs·O（12-18 候选公式），Mott 判据 U ~ W（带宽）。
扫深缺陷（m=1..8），看 O(m)、IPR(m)、U/W(m)。
π 磁通带宽 W = 2·Emax = 4√2 ≈ 5.66（t=1）。
"""
import numpy as np
from experiments._common import report

R = {}

L = 8
n = L * L
def idx(x, y):
    return (x % L) * L + (y % L)

D = np.zeros((n, n))
for x in range(L):
    for y in range(L):
        i = idx(x, y)
        D[i, idx(x + 1, y)] = 1.0; D[idx(x + 1, y), i] = 1.0
        D[i, idx(x, y + 1)] = (-1.0) ** x; D[idx(x, y + 1), i] = (-1.0) ** x
G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])
x0, y0 = L // 2, L // 2
P = np.zeros((n, n)); P[idx(x0, y0), idx(x0, y0)] = 1.0
V = G @ P

lam_min = 2 - 2 * np.cos(np.pi / 129)
mu_obs = np.sqrt(lam_min)      # μ_obs = λ_min^{1/2}（Λ=1）
W = 4 * np.sqrt(2)             # 带宽 4√2

def wdef(Vd, k):
    return sum(Vd[idx(x, y), k] ** 2 for x in range(L) for y in range(L)
               if max(abs(x - x0), abs(y - y0)) <= 1)

rows = []
for m_val in [1.0, 2.0, 4.0, 8.0]:
    Hd = D + m_val * V
    evd, Vd = np.linalg.eigh(Hd)
    # 束缚态：深缺陷 ⟹ 大 |E| 隙内态；找缺陷权重最大的两个态
    allk = sorted(range(n), key=lambda k: -wdef(Vd, k))
    a, b = allk[0], allk[1]
    pa, pb = Vd[:, a], Vd[:, b]
    O = float(np.sum((np.abs(pa)**2) * (np.abs(pb)**2)))
    ipr_avg = (float(np.sum(np.abs(pa)**4)) + float(np.sum(np.abs(pb)**4))) / 2
    chi_avg = (abs(float(pa.conj() @ G @ pa)) + abs(float(pb.conj() @ G @ pb))) / 2
    U_val = mu_obs * O
    rows.append({"m": m_val, "束缚态能量": [round(float(evd[a]), 2), round(float(evd[b]), 2)],
                 "O": round(O, 5), "IPR 均值": round(ipr_avg, 4), "|⟨Γ⟩| 均值": round(chi_avg, 3),
                 "U = μ_obs·O": round(U_val, 6), "U/W": round(U_val / W, 6)})

R["scan"] = rows
R["constants"] = {"μ_obs = λ_min^{1/2}": round(mu_obs, 5), "W = 4√2": round(W, 3), "Mott 判据 U/W ~ 1": 1.0}
R["honest_conclusion"] = {
    "判定": "若 U/W 随 m 增大接近 1 ⟹ 深缺陷给 Mott 量级——入口是真的；"
            "若 U/W ≪ 1 ⟹ 单缺陷的局域双占据是『机制存在但量级小』，Mott 需要别的放大（多缺陷浓度/缺陷杂交成带）",
}
report(R, "exp_C1_breakT_calibration")
