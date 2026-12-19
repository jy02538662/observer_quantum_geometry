"""
C-1 用户直觉检验 v2：破 T′ 扇区的局域 U（2026-12-19 终）

v1 教训：单态手征分量分解的 O=0 是平凡的（Γ 本征分量分居两子格，支集不相交）。
v2 正确对象：两个束缚态之间的同点双占据重叠 O_ab = Σ_i |ψ_a(i)|²|ψ_b(i)|²
（Hubbard U 的物理 = 同一格点两个费米子，= 两个态的密度重叠，不是单态手征分量）。
检验：保 T′ vs 破 T′ 缺陷扇区的 ① 束缚态局域性（IPR/缺陷权重）② 两态同点重叠（最大对）。
若破 T′ 扇区给局域束缚态 + 非零双占据重叠 ⟹ 局域 U 在破 T′ 扇区内生。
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
ev0, V0 = np.linalg.eigh(D)
J = np.zeros((n, n))
used = set()
for a in range(n):
    if a in used: continue
    for b in range(a + 1, n):
        if b in used: continue
        if abs(ev0[a] - ev0[b]) < 1e-8:
            J += np.outer(V0[:, a], V0[:, b]) - np.outer(V0[:, b], V0[:, a])
            used.update({a, b}); break

x0, y0 = L // 2, L // 2
P = np.zeros((n, n)); P[idx(x0, y0), idx(x0, y0)] = 1.0

def wdef(Vd, k):
    return sum(Vd[idx(x, y), k] ** 2 for x in range(L) for y in range(L)
               if max(abs(x - x0), abs(y - y0)) <= 1)

def analyze(Hd, label):
    evd, Vd = np.linalg.eigh(Hd)
    near = sorted([k for k in range(n) if abs(evd[k]) < 0.3], key=lambda k: -wdef(Vd, k))
    row = {"标签": label, "近零模数": len(near)}
    if len(near) < 2:
        return row
    # 最局域的两个态
    a, b = near[0], near[1]
    pa, pb = Vd[:, a], Vd[:, b]
    O_ab = float(np.sum((np.abs(pa)**2) * (np.abs(pb)**2)))      # 双占据重叠
    # 所有近零模对的最大重叠
    O_max = 0.0
    for i in range(len(near)):
        for j in range(i + 1, len(near)):
            o = float(np.sum((np.abs(Vd[:, near[i]])**2) * (np.abs(Vd[:, near[j]])**2)))
            O_max = max(O_max, o)
    row.update({
        "最局域态 IPR": [round(float(np.sum(np.abs(pa)**4)), 4), round(float(np.sum(np.abs(pb)**4)), 4)],
        "缺陷权重": [round(wdef(Vd, a), 3), round(wdef(Vd, b), 3)],
        "两态同点重叠 O_ab": round(O_ab, 5),
        "近零模对最大重叠 O_max": round(O_max, 5),
        "最局域态手征纯度 |⟨Γ⟩|": [round(abs(float(pa.conj() @ G @ pa)), 3), round(abs(float(pb.conj() @ G @ pb)), 3)],
    })
    return row

rows = []
Vsym = G @ P + J @ (G @ P) @ J.T
for m_val in [0.5, 1.0, 2.0]:
    rows.append(analyze(D + m_val * Vsym, f"保 T′（对称化）m={m_val}"))
for m_val in [0.5, 1.0, 2.0]:
    rows.append(analyze(D + m_val * (G @ P), f"破 T′（不对称化）m={m_val}"))

R["scan"] = rows
R["honest_conclusion"] = {
    "判定": "对比两扇区的『最局域态 IPR + 缺陷权重 + 两态同点重叠』："
            "若破 T′ 扇区给更局域（IPR 大）+ 非零双占据重叠 ⟹ 局域 U 在破 T′ 扇区内生——"
            "用户的『无存在之无偏好（两扇区对立统一）』读法坐实，D 篇负结果需修正",
    "若两扇区同点重叠都≈0": "双占据重叠被手征子格分离（比 T′ 更硬的约束）排除——D 篇保持，"
            "但论证从『T′ 排除』降级为『手征子格分离排除』",
}
report(R, "exp_C1_breakT_sector_v2")
