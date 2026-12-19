"""
C-1 翻转线 · 可算靶子 3（象数理·理）：后继 = 空间算符在 qubit 之间（2026-12-18）

上轮账：象（局域对）✓、数（独立二分单位）✓；理 = 缺的连接。
v3 负结果 = 磁平移不作用【单个 qubit 内部】（自旋是内部自由度，空间算符本来就不该作用它）。
本靶子查【qubit 之间】：后继 S=×D 的候选实现 = 空间平移 T_x^d（d=缺陷间距）把
qubit j 送到 qubit j+1——计数链的生成元应是「qubit 之间的连接」，不是「qubit 之内的作用」。

判据：
  (a) 连接矩阵 C_{αβ}=⟨ψ_α|T_x^d|ψ_β⟩ 在【不同缺陷的 qubit 之间】非零（后继连接存在）；
  (b) C 在【同一缺陷的 qubit 之内】≈0（内部无空间作用，与 v3 负结果自洽）；
  (c) C 有后继结构：每个 qubit 恰连到下一个（|C|=1 的置换形态）⟹ 计数链生成元。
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

m = 0.5
x0, y0 = L // 2, L // 2
d = 6                      # 缺陷间距（L=16 环面：距离 6 干净分离，杂交 ~e^{-md}≈0.05）
k = 2                      # 两个缺陷

defects_sites = [idx(x0 + j * d, y0) for j in range(k)]
Vd = symm(sum((G @ site_proj(s) for s in defects_sites), np.zeros((n, n))))
Hd = D + m * Vd
evd, Vdmat = np.linalg.eigh(Hd)
near = [kk for kk in range(n) if abs(evd[kk]) < 0.12]

# 每个近零态归属到最近的缺陷（按缺陷区权重）
def w_region(kk, center):
    w = 0.0
    for x in range(L):
        for y in range(L):
            if max(abs(x - (center // L)), abs(y - (center % L))) <= 1:
                w += abs(Vdmat[idx(x, y), kk]) ** 2
    return w

labels = []
for kk in near:
    ws = [w_region(kk, s) for s in defects_sites]
    labels.append(int(np.argmax(ws)))
labels = np.array(labels)

# 连接矩阵：S = T_x^d（d 步平移）
Tx = np.zeros((n, n))
for x in range(L):
    for y in range(L):
        i = idx(x, y)
        Tx[idx(x + 1, y), i] = 1.0
S = np.linalg.matrix_power(Tx, d)

C = np.array([[Vdmat[:, a] @ S @ Vdmat[:, b] for b in near] for a in near])

# 按归属分块呈现
order = np.argsort(labels)
labels_sorted = labels[order]
C_sorted = C[np.ix_(order, order)]
blocks = {}
for lab in sorted(set(labels.tolist())):
    sel = labels_sorted == lab
    for lab2 in sorted(set(labels.tolist())):
        sel2 = labels_sorted == lab2
        sub = C_sorted[np.ix_(sel, sel2)]
        blocks[f"缺陷{lab}→缺陷{lab2}"] = [[round(float(sub[i, j]), 3) for j in range(sub.shape[1])]
                                          for i in range(sub.shape[0])]

R["successor_connection"] = {
    "设置": f"k={k} 个缺陷，间距 d={d}，对称化质量缺陷；S = T_x^d（后继候选）",
    "近零模数": len(near),
    "各态缺陷归属": labels.tolist(),
    "连接矩阵分块（⟨ψ_α|S|ψ_β⟩）": blocks,
    "读法": "【缺陷 j→缺陷 j+1】块非零 ⟹ 空间算符在 qubit【之间】有连接（后继存在）；"
            "【缺陷 j→缺陷 j】对角块≈0 ⟹ qubit 内部无空间作用（与 v3 自洽）；"
            "跨缺陷块 = 置换形态 ⟹ 后继结构成立",
}

R["honest_conclusion"] = {
    "象/数": "已坐实（v4 + 数靶子）",
    "理（本靶子）": "qubit 之间的空间连接 = 后继候选；数值如实记录",
    "若成立": "后继 = T_x^d 在 qubit 集合上 ⟹ 计数链生成元有了 ⟹ 接计数缺口/潜无穷线"
              "（有限环面 ⟹ 循环计数；把 qubit 集合的序型接到 R 的 ω 序型）",
    "若不成": "qubit 之间也无空间连接 ⟹ 「理」在缺陷扇区判负，翻转线最终收口 = 象数两层成立、理待它径",
}
report(R, "exp_C1_qubit_successor")
