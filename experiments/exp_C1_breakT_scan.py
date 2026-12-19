"""
C-1 破 T′ 扇区深挖：有偏好↔无偏好连续过渡 + 手征混合↔O 定量关系（2026-12-19 终）

方向：V(t) = V + t·JVJᵀ（V=ΓP 局域质量缺陷）——t=0 纯破 T′（有偏好）、t=1 对称化（保 T′/无偏好）。
扫描 t ∈ [0,1]：看局域双占据重叠 O_ab 与手征纯度 |⟨Γ⟩| 的连续演化。
物理预期：t 小（破 T′）⟹ 手征混合强 ⟹ O 大；t→1（保 T′）⟹ 干净 Kramers 对 ⟹ O→0。
检验「O ∝ 手征混合度」的定量关系 + 过渡是否有拐点（对立统一的临界 t）。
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
V = G @ P
JVJ = J @ V @ J.T

def wdef(Vd, k):
    return sum(Vd[idx(x, y), k] ** 2 for x in range(L) for y in range(L)
               if max(abs(x - x0), abs(y - y0)) <= 1)

rows = []
for t in [0.0, 0.25, 0.5, 0.75, 1.0]:
    Hd = D + 1.0 * (V + t * JVJ)
    evd, Vd = np.linalg.eigh(Hd)
    near = sorted([k for k in range(n) if abs(evd[k]) < 0.3], key=lambda k: -wdef(Vd, k))
    if len(near) < 2:
        rows.append({"t": t, "近零模": len(near)})
        continue
    a, b = near[0], near[1]
    pa, pb = Vd[:, a], Vd[:, b]
    O_ab = float(np.sum((np.abs(pa)**2) * (np.abs(pb)**2)))
    chi_avg = (abs(float(pa.conj() @ G @ pa)) + abs(float(pb.conj() @ G @ pb))) / 2
    ipr_avg = (float(np.sum(np.abs(pa)**4)) + float(np.sum(np.abs(pb)**4))) / 2
    # 破 T′ 程度 = ‖H_d·J − J·H_d‖（T′ 保持度的度量）
    Tp_break = float(np.linalg.norm(Hd @ J - J @ Hd))
    rows.append({"t": t, "破T′度 ‖[H,J]‖": round(Tp_break, 4), "手征纯度均值 |⟨Γ⟩|": round(chi_avg, 4),
                 "双占据重叠 O_ab": round(O_ab, 5), "IPR 均值": round(ipr_avg, 4)})

R["scan"] = rows
R["honest_conclusion"] = {
    "待判": "O_ab 是否随 t 单调（有偏好→无偏好连续过渡）；手征纯度是否与 O 反相关（O ∝ 混合度）；"
            "过渡是否有拐点（对立统一的两扇区在 t≈? 分界）",
    "若 O 单调降 + 混合度单调升": "『破 T′ ⟹ 手征混合 ⟹ 局域双占据』的定量链条坐实——"
              "局域 U 是『有偏好面』的连续参数（对称化程度）的函数，不是二值开关",
}
report(R, "exp_C1_breakT_scan")
