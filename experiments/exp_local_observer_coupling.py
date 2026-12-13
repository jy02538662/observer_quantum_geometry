"""
破 V=0 路径的第二步判定：缺陷产生的局域观察者（Kramers 对）之间，有没有非零耦合 t_p。

背景：
  补五十五坐实了「缺陷 → 局域观察者假象」：缺陷 → 方向(σ_z) → 测量(P_z) → 观察(J=T')
  → Kramers 对（观察者数量 = 缺陷数×2 = 拓扑荷）。
  本脚本验证第二步「局域观察者 → 局域耦合 t_p」：两个缺陷产生的局域态（Kramers 对）
  之间的跃迁矩阵元（= 耦合）是否非零。

关键区分：
  「全局的 V」（两个 D 的耦合 D_comb = [[D_A,V],[V†,D_B]]）→ 原则 A 给 V=0（解耦，补三十四~三十六）
  「局域的 t_p」（同一个 D 里两个缺陷产生的局域态之间的矩阵元）→ 本脚本查它是否非零
  两者不矛盾：全局解耦（V=0）+ 局域耦合（同一 D 内局域态的矩阵元非零）可以同时成立。

Code: `py -m experiments.exp_local_observer_coupling`
"""
import numpy as np
from experiments._common import report

R = {}


def pi_flux_D(L, m=0.0):
    """2D π 磁通 torus（L×L）+ 交错质量 m（开隙）。"""
    N = L * L
    D = np.zeros((N, N))
    for i in range(L):
        for j in range(L):
            idx = i * L + j
            D[idx, i * L + ((j + 1) % L)] = 1.0            # 水平
            D[idx, ((i + 1) % L) * L + j] = (-1.0) ** j    # 垂直（π 磁通）
    D = (D + D.T) / 2
    if m != 0:
        staggered = np.array([(-1.0) ** (i // L + i % L) for i in range(N)])
        D = D + m * np.diag(staggered)
    return D


def add_defect(D, L, pos, strength):
    """在位置 pos=(i,j) 加一个局域势缺陷。"""
    N = L * L
    idx = pos[0] * L + pos[1]
    Dd = D.copy()
    Dd[idx, idx] += strength
    return Dd


# ---------------------------------------------------------------------------
# 1. 两个对称缺陷：束缚态杂化（耦合非零 ⟹ 简并束缚态劈裂成对称+反对称）
# ---------------------------------------------------------------------------
L = 8
m = 0.5   # 交错质量开隙，让缺陷能在能隙里产生束缚态
D0 = pi_flux_D(L, m)
N = L * L

def locality_at(psi, pos, L):
    idx = pos[0] * L + pos[1]
    return np.abs(psi[idx]) ** 2

# 两个对称缺陷（同强度、对称位置），束缚态（无耦合时简并）在耦合下劈裂
pos1 = (1, 3)
pos2 = (6, 3)
D2 = add_defect(D0, L, pos1, 5.0)
D2 = add_defect(D2, L, pos2, 5.0)

ev, evec = np.linalg.eigh(D2)

# 能隙内的束缚态（|E| < m）
gap_states = [k for k in range(N) if abs(ev[k]) < m]

loc1 = np.array([locality_at(evec[:, k], pos1, L) for k in range(N)])
loc2 = np.array([locality_at(evec[:, k], pos2, L) for k in range(N)])

# 缺陷束缚态 = 能隙内 + 局域在缺陷位置附近（pos1 或 pos2 的局域度 > 阈值）
bound_states = [k for k in gap_states if (loc1[k] + loc2[k]) > 0.05]

R["1_defect_bound_states"] = {
    "交错质量 m（开隙）": m,
    "缺陷强度": 5.0,
    "能隙内态数（|E|<m）": len(gap_states),
    "缺陷束缚态数（局域在 pos1+pos2）": len(bound_states),
    "束缚态能量": [f"{ev[k]:.4f}" for k in bound_states],
    "判读": "两个对称缺陷的束缚态（无耦合时简并）在耦合下杂化——看有没有劈裂成 2 个态",
}

# ---------------------------------------------------------------------------
# 2. 两个束缚态之间的耦合（杂化劈裂 = 2 × 耦合矩阵元）
# ---------------------------------------------------------------------------
if len(bound_states) >= 2:
    # 两个杂化束缚态（对称 + 反对称组合），劈裂 = 2×耦合
    E_sym = ev[bound_states[0]]
    E_anti = ev[bound_states[1]]
    splitting = abs(E_sym - E_anti)
    coupling = splitting / 2.0

    R["2_local_coupling"] = {
        "束缚态1 能量（对称）": f"{E_sym:.4f}",
        "束缚态2 能量（反对称）": f"{E_anti:.4f}",
        "杂化劈裂 ΔE = 2×耦合": f"{splitting:.6f}",
        "耦合矩阵元 t_p = ΔE/2": f"{coupling:.6f}",
        "局域观察者之间有非零耦合": bool(coupling > 1e-6),
        "判读": "两个缺陷的简并束缚态在耦合下劈裂成对称+反对称，劈裂 = 2×耦合。耦合是「D 内生的」（同一 D 的矩阵元），不是手放的 V",
    }
elif len(bound_states) == 1:
    R["2_local_coupling"] = {
        "结果": "只有 1 个束缚态（可能两个缺陷的束缚态强耦合合并，或缺陷强度不对称）",
        "耦合": "强耦合（合并）也是「耦合非零」的一种表现，但需确认不是单个缺陷的束缚态",
    }
else:
    R["2_local_coupling"] = {"结果": "没找到束缚态"}

# ---------------------------------------------------------------------------
# 3. 扫描缺陷间距：耦合随距离衰减吗（看是不是「局域」耦合）
# ---------------------------------------------------------------------------
distances = []
couplings = []
for d in range(1, 5):
    pos_a = (1, 3)
    pos_b = (1 + d, 3) if (1 + d < L) else (1, 3 + d)
    Dd = add_defect(D0, L, pos_a, 5.0)
    Dd = add_defect(Dd, L, pos_b, 5.0)
    evd, evec_d = np.linalg.eigh(Dd)
    ga = [k for k in range(N) if abs(evd[k]) < m]
    loca = np.array([locality_at(evec_d[:, k], pos_a, L) for k in range(N)])
    locb = np.array([locality_at(evec_d[:, k], pos_b, L) for k in range(N)])
    sb = [k for k in ga if (loca[k] + locb[k]) > 0.05]
    if len(sb) >= 2:
        spl = abs(evd[sb[0]] - evd[sb[1]])
        couplings.append(spl / 2.0)
        distances.append(d)

R["3_coupling_vs_distance"] = {
    "缺陷间距": distances,
    "耦合矩阵元 t_p": [f"{c:.6f}" for c in couplings],
    "耦合随距离衰减（局域耦合）": bool(len(couplings) > 1 and couplings[-1] < couplings[0]),
    "判读": "若耦合随间距衰减，说明是「局域耦合」（不是全局长程），印证「局域观察者假象 → 局域耦合」",
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "破 V=0 第二步判定": "缺陷产生的局域观察者（束缚态）之间，耦合矩阵元是否非零",
    "关键区分": "全局 V（两个 D 的耦合，原则 A 给 V=0 解耦）vs 局域 t_p（同一 D 内两个缺陷束缚态之间的矩阵元，本脚本查它）",
    "若耦合非零": "「局域观察者假象 → 局域耦合 t_p≠0」坐实，破 V=0 在局域层面成立（不碰全局 V=0），路径通",
    "若耦合为零": "局域观察者之间无耦合，破 V=0 路径断在第二步，需另找「观察→耦合」机制",
}
report(R, "exp_local_observer_coupling")
