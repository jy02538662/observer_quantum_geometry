"""
C-1 翻转线 · 可算靶子 3 v2（象数理·理）：局域基上的后继 T_x^d（2026-12-18）

v1 教训：两缺陷的模杂化成成键/反键组合（T_x^d 的本征态），标签全归一个缺陷。
修正：先把近零子空间【局域化】（Wannier 化：在子空间内对角化位置算符 X），
再在局域基上查后继 S = T_x^d 的形态——后继应把局域 qubit j 送到 qubit j+1（循环平移）。

设置：L=16，k=3 个对称化质量缺陷，间距 d=4（x=8,12,0）；有限环面 ⟹ 后继必循环
（与框架计数缺口一致：有限 → 循环、无限 R → ω）。
"""
import numpy as np
from experiments._common import report

R = {}
L = 16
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

m = 1.0
x0, y0 = L // 2, L // 2
d, k = 5, 2
defect_xs = [(x0 + j * d) % L for j in range(k)]
defects_sites = [idx(x, y0) for x in defect_xs]
Vd = symm(sum((G @ site_proj(s) for s in defects_sites), np.zeros((n, n))))
Hd = D + m * Vd
evd, Vdmat = np.linalg.eigh(Hd)
near = [kk for kk in range(n) if abs(evd[kk]) < 0.3]
W = Vdmat[:, near]                      # 近零子空间（列正交）

# 局域化（Wannier 化）：子空间内对角化位置 X
Xop = np.diag(np.array([i // L for i in range(n)], dtype=float))
Xsub = W.T @ Xop @ W
xvals, U = np.linalg.eigh(Xsub)
Wloc = W @ U                            # 局域基（按位置 X 排列）

# 局域基上的后继 S = T_x^d
Tx = np.zeros((n, n))
for x in range(L):
    for y in range(L):
        i = idx(x, y)
        Tx[idx(x + 1, y), i] = 1.0
S = np.linalg.matrix_power(Tx, d)
C = Wloc.T @ S @ Wloc

R["successor_localized"] = {
    "设置": f"L=16，k={k} 缺陷，x={defect_xs}，间距 d={d}；近零子空间 Wannier 局域化后查 S=T_x^d",
    "近零模数": len(near),
    "局域基的位置期望 ⟨X⟩": [round(float(v), 2) for v in xvals],
    "局域基上的 S 矩阵（循环平移 ⟹ 后继）": [[round(float(C[i, j]), 3) for j in range(len(near))]
                                             for i in range(len(near))],
    "读法": "S 在局域基上 = 置换矩阵（每行一个 1）⟹ T_x^d 把 qubit j 送到 qubit j+1 = 循环后继；"
            "对角大 ⟹ S 仍在 qubit 内作用（后继未涌现）",
}

R["honest_conclusion"] = {
    "象/数": "已坐实",
    "理（本靶子）": "局域基上 S=T_x^d 是否 = 循环平移（后继）——数值如实记录",
    "若 = 循环平移": "后继 = 空间平移在 qubit 集合上的作用 ⟹ 计数链生成元有了（有限环面 = 循环计数，"
                      "接计数缺口/潜无穷线的 R⟹ω 半边）⟹ 象数理三层闭合（缺陷扇区版）",
    "若对角为主": "空间算符连局域 qubit 之间也不作用 ⟹ 「理」在缺陷扇区判负，翻转线收口 = 象数两层",
}
report(R, "exp_C1_qubit_successor_v2")
