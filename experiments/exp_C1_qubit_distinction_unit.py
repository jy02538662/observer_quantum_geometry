"""
C-1 翻转线 · 可算靶子 4（象数理·理，修正版）：qubit = 公设的局域副本 + 二分递归（2026-12-18）

用户关键思路（已采纳）：局域性来自「观察动作本身的偏好」（E 的切割、J 的方向），
不是空间预先给的；后继 = 区分本身的递归（二分递归），不是空间平移 T_x^d。
本刀查：每个缺陷 qubit 是否 = 公设「观察=一次有向区分」的局域副本：
  有向 = J（对上的 σ_y，v4 已坐实）；
  区分 = 缺陷方向 Γ（交错质量符号在对上的限制，补五十五「缺陷→方向 σ_z」应落在对上）；
  局域代数：J²=−I、Γ²=I、{J,Γ}=0（有向与区分互补）；
  递归：k 个独立副本 → 2^k 结果空间（= 缺口 15 行为空间的局域版；后继 = 二分递归非空间平移）。
"""
import numpy as np
from experiments._common import report

R = {}
L = 8
n = L * L

def idx(x, y):
    return (x % L) * L + (y % L)

def pi_flux_D():
    off = np.zeros((n, n))
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            jx = idx(x + 1, y)
            jy = idx(x, y + 1)
            off[i, jx] = 1.0
            off[jx, i] = 1.0
            off[i, jy] = (-1.0) ** x
            off[jy, i] = (-1.0) ** x
    return off

D = pi_flux_D()
G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])

ev, V = np.linalg.eigh(D)
J = np.zeros((n, n))
used = set()
for a in range(n):
    if a in used:
        continue
    for b in range(a + 1, n):
        if b in used:
            continue
        if abs(ev[a] - ev[b]) < 1e-8:
            J += np.outer(V[:, a], V[:, b]) - np.outer(V[:, b], V[:, a])
            used.update({a, b})
            break

def site_proj(i):
    p = np.zeros((n, n))
    p[i, i] = 1.0
    return p

def symm(Vm):
    return Vm + J @ Vm @ J.T

m = 0.5
x0, y0 = L // 2, L // 2

def get_qubits(defect_xs):
    sites = [idx(x, y0) for x in defect_xs]
    Vd = symm(sum((G @ site_proj(s) for s in sites), np.zeros((n, n))))
    Hd = D + m * Vd
    evd, Vdmat = np.linalg.eigh(Hd)
    near = [kk for kk in range(n) if abs(evd[kk]) < 0.12]
    pairs = []
    usedk = set()
    for a in near:
        if a in usedk:
            continue
        for b in near:
            if b <= a or b in usedk:
                continue
            if abs(evd[a] - evd[b]) < 1e-8:
                pairs.append((a, b))
                usedk.update({a, b})
                break
    return pairs, Vdmat

# ============================================================
# 判据 1：单 qubit 的局域公设副本（有向 J + 区分 Γ）
# ============================================================
pairs1, Vm1 = get_qubits([x0])
c1 = []
for (a, b) in pairs1:
    psiA, psiB = Vm1[:, a], Vm1[:, b]
    Jp = np.array([[psiA @ J @ psiA, psiA @ J @ psiB],
                   [psiB @ J @ psiA, psiB @ J @ psiB]])
    Gp = np.array([[psiA @ G @ psiA, psiA @ G @ psiB],
                   [psiB @ G @ psiA, psiB @ G @ psiB]])
    # 代数检查在【未归一化】矩阵上（v4 已坐实 raw Jp = ±σ_y ⟹ Jp²=−I、Γp²=I）
    c1.append({
        "J_pair（有向，未归一化）": [[round(float(Jp[0, 0]), 3), round(float(Jp[0, 1]), 3)],
                                   [round(float(Jp[1, 0]), 3), round(float(Jp[1, 1]), 3)]],
        "Γ_pair（区分，未归一化）": [[round(float(Gp[0, 0]), 3), round(float(Gp[0, 1]), 3)],
                                   [round(float(Gp[1, 0]), 3), round(float(Gp[1, 1]), 3)]],
        "J² = −I（未归一化）": round(float(np.linalg.norm(Jp @ Jp + np.eye(2))), 6),
        "Γ² = I（未归一化）": round(float(np.linalg.norm(Gp @ Gp - np.eye(2))), 6),
        "{J,Γ} = 0（有向与区分互补）": round(float(np.linalg.norm(Jp @ Gp + Gp @ Jp)), 6),
    })
R["local_axiom_copy"] = {
    "方法": "缺陷 qubit 对上查 J（有向）与 Γ（区分，交错质量方向）的局域代数",
    "结果": c1,
    "读法": "J=±σ_y + Γ=±σ_z + {J,Γ}=0 ⟹ 每个 qubit = 「有向+区分」的局域副本（公设落地）；"
            "Γ 若与 J 对易 ⟹ 缺陷方向不是区分算子（补五十五链在对上不成立）",
}

# ============================================================
# 判据 2：k 个独立副本 → 2^k 结果空间（二分递归）
# ============================================================
rec = {}
for k, xs in [(1, [x0]), (2, [x0, (x0 + 2) % L])]:
    pairs, Vm = get_qubits(xs)
    # 取每个 qubit 的两态
    states = []
    for (a, b) in pairs:
        states.append(Vm[:, a])
        states.append(Vm[:, b])
    dim = len(states)
    # 结果空间 = 各 qubit 二分结果的乘积：2^k（k = qubit 数 = len(pairs)）
    nq = len(pairs)
    # 独立性：states 两两正交
    O = np.array([[abs(s1 @ s2) for s2 in states] for s1 in states])
    off = float(np.max(np.abs(O - np.eye(dim))))
    rec[f"k={k}（qubit 数 {nq}）"] = {
        "结果空间维数（= 2×qubit 数）": dim,
        "预期 2^k": 2 ** nq,
        "独立副本两两正交（max 非对角）": off,
        "递归检查": "2^(k+1) = 2 × 2^k（每加一个 qubit 结果空间翻倍 = 二分递归）" if nq == k else "qubit 数≠缺陷数（杂交，见计数靶子）",
    }
R["bisection_recursion"] = {
    "方法": "k 个缺陷 qubit 的结果空间 = 各 qubit 二分结果的乘积；查独立性 + 2^k 结构",
    "结果": rec,
    "读法": "每 qubit = 一次二分；k 个独立副本 → 2^k 结果空间 = 缺口 15 行为空间的局域版——"
            "后继 = 二分递归（区分本身的重复），不需要空间平移 T_x^d",
}

R["honest_conclusion"] = {
    "象": "已坐实（v4：J=σ_y）",
    "数": "已坐实（计数靶子：独立二分单位，重叠=0）",
    "理（本刀）": "① qubit 上的 {J,Γ} 局域代数 = 公设副本？② k 副本 → 2^k = 二分递归？",
    "若双正": "象数理三层全部闭合（缺陷扇区版）：象=对、数=二分、理=递归——公设「观察=一次有向区分」"
              "在缺陷 qubit 上完整落地；后继 = 区分递归（非空间），与缺口 15 链对接；"
              "第三靶子的「理卡点」解除（拿错了生成元，正解 = 递归非平移）",
    "若 Γ 与 J 对易": "缺陷方向不是区分算子——「缺陷→方向」链在对上不落，需重读补五十五的「方向」含义",
}
report(R, "exp_C1_qubit_distinction_unit")
