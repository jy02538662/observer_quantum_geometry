"""
C-1 破 T′ 扇区决定性扫描：多缺陷浓度 → U/W 放大？（2026-12-19 收口）

性价比平衡点：单缺陷 U/W~5e-4。判据 = 多缺陷（束缚态成带）能否放大 U_eff/W 接近 1。
扫 k = 1,2,4,8 个破 T′ 缺陷（L=12，均匀放置），算近零模束缚态数目 + 最大双占据重叠 + U_eff/W。
若 U_eff/W 随 k 放大 ⟹ 入口真（Mott 可期）；若饱和 ≪1 ⟹ 机制真、量级死，此线收口。
"""
import numpy as np
from experiments._common import report

R = {}

L = 12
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

lam_min = 2 - 2 * np.cos(np.pi / 129)
mu_obs = np.sqrt(lam_min)
W = 4 * np.sqrt(2)

# k 个缺陷均匀放置（间距尽量大）
def place(k):
    pts = []
    step = L // int(np.sqrt(k) + 1)
    for i in range(int(np.sqrt(k) + 1)):
        for j in range(int(np.sqrt(k) + 1)):
            if len(pts) >= k: break
            pts.append(((i + 1) * step, (j + 1) * step))
        if len(pts) >= k: break
    return pts[:k]

rows = []
for k in [1, 2, 4, 8]:
    V = np.zeros((n, n))
    for (x, y) in place(k):
        P = np.zeros((n, n)); P[idx(x, y), idx(x, y)] = 1.0
        V += G @ P
    Hd = D + 1.0 * V
    evd, Vd = np.linalg.eigh(Hd)
    near = [k2 for k2 in range(n) if abs(evd[k2]) < 0.5]
    O_max = 0.0
    for i in range(len(near)):
        for j in range(i + 1, len(near)):
            o = float(np.sum((np.abs(Vd[:, near[i]])**2) * (np.abs(Vd[:, near[j]])**2)))
            O_max = max(O_max, o)
    rows.append({"缺陷数 k": k, "近零模数": len(near), "O_max": round(O_max, 5),
                 "U_eff/W = μ_obs·O_max/W": round(mu_obs * O_max / W, 6)})

R["scan"] = rows
R["honest_conclusion"] = {
    "判据": "U_eff/W 随 k 放大（哪怕到 0.1 量级）⟹ 多缺陷放大机制存在，Mott 方向有戏；"
            "饱和在 1e-3 量级 ⟹ 单缺陷机制真但量级死，此线收口（Mott 需要 U 公式修正或新结构）",
    "收口口径": "无论结果，此线到此为性价比平衡点——扫完给 D 篇的最终定位",
}
report(R, "exp_C1_breakT_density")
