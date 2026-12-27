"""
矿脉 I（2026-12-25 深夜）：偏离理想点——过临界耦合的有限 T_MF（墙 5a 涨落修正第 2 步）

矿脉 H 结论：键通道在理想 van Hove 点是 T=0 量子临界（2U_QQ·χ_vQ(0)=1 恒等式，
U_QQ=−1/λ_Q=2.4884 是「临界耦合」）。真实 AV3Sb5 的 CDW 在 94K——有限温度失稳，
要求耦合过临界。1.37 的内生 kagome U_QQ=3.03（键序刚度强度性内生口径）> 2.4884
（过临界 22%）——这正是「偏离理想点」的最直接实现。

本矿脉：
  ① χ_vQ(T) 曲线（复用矿脉 H 的口径），对 U 扫描解失稳判据 2U·χ_vQ(T_MF)=1，
     得到 T_MF(U)——量子临界点附近的温度相图；
  ② 量子临界标度：T_MF ∝ (U−U_c)^α，α 从数据读出（不预设）；
  ③ 换算：U=3.03 的 T_MF(t单位) × t_phys × 11604.5，t_phys 四口径（能隙标度 21meV、
     带宽标度 0.25/0.3/0.4 eV），f = T_CDW/T_MF 候选区间；
  ④ 与实验 94K 对照：哪个 t 口径让 f 落在「正常 2D 涨落压制」范围。
"""
import numpy as np
from experiments._common import report

R = {}


def kagome_D(L, t=1.0):
    N = 3 * L * L
    D = np.zeros((N, N))
    def A(i, j): return (j % L) * L + (i % L)
    def B(i, j): return L * L + (j % L) * L + (i % L)
    def C(i, j): return 2 * L * L + (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            for (p, q) in [(A(i, j), B(i, j)), (A(i, j), C(i, j)), (B(i, j), C(i, j))]:
                D[p, q] = t; D[q, p] = t
            for (p, q) in [(A(i, j), B(i - 1, j)), (A(i, j), C(i, j - 1)), (B(i, j), C(i + 1, j - 1))]:
                D[p, q] = t; D[q, p] = t
    return D


def kagome_bonds(L):
    def A(i, j): return (j % L) * L + (i % L)
    def B(i, j): return L * L + (j % L) * L + (i % L)
    def C(i, j): return 2 * L * L + (j % L) * L + (i % L)
    out = []
    for j in range(L):
        for i in range(L):
            out += [(A(i, j), B(i, j), 0), (A(i, j), C(i, j), 1), (B(i, j), C(i, j), 2),
                    (A(i, j), B(i - 1, j), 3), (A(i, j), C(i, j - 1), 4), (B(i, j), C(i + 1, j - 1), 5)]
    return out


def vQ_of_L(L):
    D = kagome_D(L)
    bonds = kagome_bonds(L)
    ev, U = np.linalg.eigh(D)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    nb = len(bonds)
    pairs = [(a, b) for a in np.where(occ)[0] for b in np.where(unocc)[0]]
    M = np.zeros((nb, len(pairs)))
    for bi, (i_, j_, bt) in enumerate(bonds):
        for pi, (a, b) in enumerate(pairs):
            M[bi, pi] = U[i_, a] * U[j_, b] + U[j_, a] * U[i_, b]
    den = np.array([ev[a] - ev[b] for a, b in pairs])
    K = 2.0 * (M @ (M.T / den[:, None]))
    w, V = np.linalg.eigh(K)
    vq = V[:, 0]
    for t in range(6):
        mask = np.array([bt == t for (_, _, bt) in bonds], dtype=bool)
        vq[mask] -= np.sum(vq[mask]) / np.sum(mask)
    vq /= np.linalg.norm(vq)
    return vq, -1.0 / w[0]


L = 8
D = kagome_D(L)
bonds = kagome_bonds(L)
ev, U0 = np.linalg.eigh(D)
vq, Uc = vQ_of_L(L)
occ = np.where(ev < -1e-9)[0]
unocc = np.where(ev > 1e-9)[0]

Mt = np.zeros((len(occ), len(unocc)))
for oi, a in enumerate(occ):
    for ui, b in enumerate(unocc):
        s = 0.0
        for bi, (i_, j_, bt) in enumerate(bonds):
            s += vq[bi] * (U0[i_, a] * U0[j_, b] + U0[j_, a] * U0[i_, b])
        Mt[oi, ui] = s
ea = ev[occ][:, None]
eb = ev[unocc][None, :]
de = eb - ea


def chi_vq(T):
    fa = 1.0 / (np.exp(np.clip(ea / max(T, 1e-12), -60, 60)) + 1.0)
    fb = 1.0 / (np.exp(np.clip(eb / max(T, 1e-12), -60, 60)) + 1.0)
    return np.sum(Mt ** 2 * (fa - fb) / de)


chi0 = np.sum(Mt ** 2 / de)
R["0_baseline"] = {
    "临界耦合 U_c = −1/λ_Q": round(Uc, 4),
    "χ_vQ(0)": round(chi0, 5),
    "1.37 内生 kagome U_QQ": 3.03,
    "过临界量 (U−U_c)/U_c": round((3.03 - Uc) / Uc, 3),
}

# 精细 T 网格（对数），反插 T_MF(U)
Ts = np.geomspace(0.004, 3.0, 200)
chis = np.array([chi_vq(T) for T in Ts])


def T_MF_of(U):
    target = 1.0 / (2.0 * U)
    if target >= chis.max():
        return 0.0            # 欠临界：无有限温失稳
    i = np.searchsorted(-chis, -target)   # chis 降序
    i = min(max(i, 1), len(Ts) - 1)
    return float(np.interp(target, [chis[i], chis[i - 1]], [Ts[i], Ts[i - 1]]))


Us = [2.4884, 2.6, 2.8, 3.03, 3.3, 3.6, 4.0]
rows = {}
for U in Us:
    rows[f"U={U}"] = round(T_MF_of(U), 4)
R["1_TMF_U"] = rows

# 量子临界标度：T_MF ∝ (U−U_c)^α（U_c 固定 = 2.4884，不拟合）
Us_crit = np.array([u for u in Us if u > Uc + 1e-6])
TMF_crit = np.array([T_MF_of(u) for u in Us_crit])
x = np.log(Us_crit - Uc)
y = np.log(np.maximum(TMF_crit, 1e-12))
alpha = float(np.polyfit(x, y, 1)[0])
R["2_qcp_scaling"] = {
    "(U−U_c) 区间": f"{Us_crit[0]-Uc:.3f} ~ {Us_crit[-1]-Uc:.3f}",
    "T_MF ∝ (U−U_c)^α，拟合 α": round(alpha, 3),
    "读法": "α≈1 = 平均场线性；α>1 = van Hove 对数增强；数据点少，只记趋势不坐实",
}

# 换算：U=3.03 的 T_MF(K) 与 f=T_CDW/T_MF，四口径 t
T_CDW = 94.0
t_to_K = 11604.5
TMF_303 = T_MF_of(3.03)
conv = {}
for name, t_phys in [("能隙标度 t=21meV", 0.0209), ("带宽标度 t=0.25eV", 0.25),
                     ("带宽标度 t=0.3eV", 0.3), ("库内口径 t=0.4eV", 0.4)]:
    TMF_K = TMF_303 * t_phys * t_to_K
    conv[name] = {
        "T_MF(K)": round(TMF_K, 0),
        "f = 94K/T_MF": round(T_CDW / TMF_K, 3),
        "1/f（涨落压制倍数）": round(TMF_K / T_CDW, 1),
    }
R["3_U303_conversion"] = {
    "T_MF(U=3.03)（t 单位）": round(TMF_303, 4),
    "四口径换算": conv,
    "读法": "f 的真实值悬在 t 标度上（矿脉 H 的结论不变）：能隙标度给 f≈0.5（正常 2D），带宽/库内标度给 f≈1/20-1/40（异常大）。t 的口径必须先定（能隙 vs 带宽两标度在理想模型下矛盾 14-19 倍 = 理想 van Hove 过度间隙化）",
}

R["verdict"] = {
    "矿脉 I 状态": "过临界耦合（U=3.03>U_c=2.4884）给出有限 T_MF——「偏离理想点 → 温度生出来」的第一步坐实；但 f 的数值仍悬在 t 标度上（能隙 vs 带宽矛盾未解）",
    "判定标准": "T_MF(U) 单调升、T_MF(U_c)=0、α 从数据读（不预设）；f 若在四口径下都落 0.4-0.6 = 正常 2D 涨落压制（结论稳）；若依赖口径 = t 标度是下一刀",
}
report(R, "exp_veinI_TMF_vs_U")
