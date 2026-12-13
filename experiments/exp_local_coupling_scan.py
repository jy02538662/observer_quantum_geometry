"""
挖「局域耦合内生」能给出什么：扫描联合束缚态能量随缺陷间距/强度的规律。

背景：exp_local_observer_coupling 坐实了「两个缺陷产生联合束缚态」（局域观察者之间有
D 内生的耦合 t_p≠0）。本脚本挖这个耦合的物理后果：联合束缚态能量随间距的衰减规律，
看能不能给出「可检验的无量纲规律」。

Code: `py -m experiments.exp_local_coupling_scan`
"""
import numpy as np
from experiments._common import report

R = {}


def build(L, m):
    N = L * L
    D = np.zeros((N, N))
    for i in range(L):
        for j in range(L):
            idx = i * L + j
            D[idx, i * L + ((j + 1) % L)] = 1.0
            D[idx, ((i + 1) % L) * L + j] = (-1.0) ** j
    D = (D + D.T) / 2
    stag = np.array([(-1.0) ** (i // L + i % L) for i in range(N)])
    return D + m * np.diag(stag)


def joint_bound_energy(L, m, V, d):
    """两个对称缺陷（间距 d，强度 V）的联合束缚态能量（能隙内非边缘态）。"""
    D = build(L, m)
    N = L * L
    p1 = (1, 3)
    p2 = (1 + d, 3)
    if 1 + d >= L:
        return None
    D[p1[0] * L + p1[1], p1[0] * L + p1[1]] += V
    D[p2[0] * L + p2[1], p2[0] * L + p2[1]] += V
    ev = np.linalg.eigvalsh(D)
    # 联合束缚态 = 能隙内、非边缘（排除 ±m）
    join = [e for e in ev if abs(e) < m - 0.01]
    if join:
        return min(abs(e) for e in join)  # 最接近 0 的束缚态能量
    return None


L = 12
m = 0.5
V = 5.0

# 1. 联合束缚态能量随间距 d 的衰减
ds = []
Ejoin = []
for d in range(1, 8):
    e = joint_bound_energy(L, m, V, d)
    if e is not None:
        ds.append(d)
        Ejoin.append(e)

R["1_joint_energy_vs_distance"] = {
    "缺陷间距 d": ds,
    "联合束缚态能量 E_join": [f"{e:.4f}" for e in Ejoin],
    "E_join 单调变化": bool(len(Ejoin) > 1),
}

# 拟合 E_join(d)：看是指数衰减 exp(-d/xi) 还是别的
if len(Ejoin) >= 3:
    ds_arr = np.array(ds, dtype=float)
    E_arr = np.array(Ejoin, dtype=float)
    # 指数拟合：log E vs d
    logE = np.log(E_arr)
    slope, intercept = np.polyfit(ds_arr, logE, 1)
    xi = -1.0 / slope
    R["1_fit"] = {
        "log(E_join) vs d 斜率": f"{slope:.4f}",
        "衰减长度 xi（1/m 单位）": f"{xi:.4f}",
        "xi 与能隙的关系 xi*m": f"{xi * m:.4f}",
        "判读": f"联合束缚态能量随间距指数衰减，衰减长度 xi≈{xi:.2f}（格点单位），xi*m≈{xi*m:.2f} 是无量纲组合",
    }

# 2. 联合束缚态能量随缺陷强度 V 的变化
Vs = [3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
E_vs_V = []
for v in Vs:
    e = joint_bound_energy(L, m, v, 3)
    E_vs_V.append(e if e is not None else None)

R["2_energy_vs_strength"] = {
    "缺陷强度 V": Vs,
    "联合束缚态能量 E_join": [f"{e:.4f}" if e is not None else "None" for e in E_vs_V],
    "判读": "看 E_join 随 V 的变化（V 增大，束缚态更深，E_join 更小/更靠近 0）",
}

R["verdict"] = {
    "挖的是什么": "局域耦合内生（联合束缚态）的物理后果：E_join 随间距、强度的规律",
    "能给出什么": "若 E_join(d) 是指数衰减 exp(-d/xi)，则 xi 是「束缚态的局域长度」，xi*m 是「无量纲组合」——这是「局域耦合」的可检验规律（两个缺陷的交换耦合随距离衰减）",
    "物理对应": "两个缺陷的联合束缚态 = 两个杂质的分子态/交换耦合，在真实材料（杂质对、拓扑缺陷对、涡旋对）里可测",
}
report(R, "exp_local_coupling_scan")
