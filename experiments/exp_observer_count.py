"""
新预言：「观察者数量 = 缺陷数量 = 拓扑荷」——观察者（缺陷束缚态的 Kramers 对）是可数的。

核心：这条线把「观察者」从哲学概念变成可数的物理量——观察者 = 缺陷 = Kramers 对。
预言：放 N 个缺陷（局域交错质量），产生 2N 个 Kramers 对（每个缺陷给 ±E 一对，每对二重简并）。

验证：放 1 个 vs 2 个缺陷，数深束缚态的 Kramers 对数量，看是否 = 缺陷数 × 2。

框架独有性：标准理论里「观察者」不是可数的物理量；框架里「观察者=缺陷=Kramers对」可数。

Code: `py -m experiments.exp_observer_count`
"""
import numpy as np
from experiments._common import report
from collections import Counter

R = {}

def pi_flux(L):
    H = np.zeros((L * L, L * L))
    def idx(x, y): return (x % L) * L + (y % L)
    for x in range(L):
        for y in range(L):
            i = idx(x, y); j = idx(x + 1, y)
            H[i, j] -= 1.0; H[j, i] -= 1.0
            j = idx(x, y + 1)
            ph = (-1.0) ** x
            H[i, j] -= ph; H[j, i] -= ph
    return H

L = 12
D = pi_flux(L)
N = L * L
def idx(x, y): return (x % L) * L + (y % L)

def add_defect(M, cx, cy, m=15.0):
    """在 (cx,cy) 为中心的 2×2 格点加局域交错质量。"""
    for x in [cx - 1, cx]:
        for y in [cy - 1, cy]:
            i = idx(x, y)
            M[i, i] = m * ((-1) ** (x + y))

def count_kramers_pairs(M):
    H = D + M
    ev = np.linalg.eigvalsh(H)
    deep = sorted([e for e in ev if abs(e) > 4.0], key=lambda e: -abs(e))
    deg = Counter(round(e, 2) for e in deep)
    # Kramers 对数量 = 深束缚态能级数（每个能级二重简并 = 一个 Kramers 对）
    return len(deg), {k: v for k, v in deg.items()}

# 1 个缺陷
M1 = np.zeros((N, N))
add_defect(M1, L // 2, L // 2)
n_pairs_1, deg_1 = count_kramers_pairs(M1)

# 2 个缺陷（分开）
M2 = np.zeros((N, N))
add_defect(M2, L // 2 - 3, L // 2 - 3)
add_defect(M2, L // 2 + 3, L // 2 + 3)
n_pairs_2, deg_2 = count_kramers_pairs(M2)

R["1_observer_count"] = {
    "1 个缺陷 → Kramers 对数量": n_pairs_1,
    "2 个缺陷 → Kramers 对数量": n_pairs_2,
    "预言（观察者数 = 缺陷数 × 2）": f"1 缺陷→2 对、2 缺陷→4 对，实测 {n_pairs_1} 对 / {n_pairs_2} 对",
    "1 个缺陷的能级简并": deg_1,
    "2 个缺陷的能级简并": deg_2,
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "新预言": "「观察者数量 = 缺陷数量 = 拓扑荷」——观察者（Kramers 对）是可数、可测的物理量",
    "验证结果": f"1 缺陷→{n_pairs_1} 对、2 缺陷→{n_pairs_2} 对（预言 2 对 / 4 对）",
    "框架独有性": "标准理论里「观察者」不是可数的物理量；框架里「观察者=缺陷=Kramers对=拓扑荷」可数可测——「有多少观察者」从哲学变物理",
    "可证伪性": "若「Kramers 对数量」≠「缺陷数量 × 2」则否证；若缺陷的拓扑荷（绕数）≠ Kramers 对数量也否证",
    "诚实边界": "这是 L=12 的数值坐实（交错质量缺陷 → 束缚态 Kramers 对），但「缺陷=观察者」的完整对应（含涡旋→绕数=拓扑荷的对应）还需进一步坐实",
}
report(R, "exp_observer_count")
