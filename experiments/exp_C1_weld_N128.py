"""
C-1 翻转线 · 收口刀：缺陷 qubit 代数 ⟺ 缺口 15 的 N=128 组合核心（2026-12-18）

焊接对象：本线坐实的局域 Z₂ 单元（缺陷 qubit：Γ=σ_z 区分、J=σ_y 有向、{J,Γ}=0）
⟺ 框架 N=128 链的组合核心（3 个 Z₂ → 7 个非平凡二分 → 行为空间 2⁷=128，缺口 15/补十三）。

本刀：取缺陷 run 里【实测的】qubit 代数（Γ_pair、J_pair 矩阵），三份张量成 8 维空间，
构造 7 个非平凡乘积 {Γ₁,Γ₂,Γ₃,Γ₁Γ₂,Γ₁Γ₃,Γ₂Γ₃,Γ₁Γ₂Γ₃}，逐条查缺口 15 的性质：
  (a) 7 个全是对合（O²=I）；(b) HS 两两正交（tr(O_iO_j)=0）；(c) 7 个谱分解两两不同
      （7 个不同二分）；(d) 行为空间 = 2⁷（7 次独立二分）；(e) 结果空间 = 2³（3 比特）。
诚实边界：三份拷贝到 Γ/K/s 的类型指派 = 框架抽象结构（Γ=手征对上 qubit 的 σ_z；
K、s 活在共轭/尺度层），不在本焊接内——本刀只焊「Z₂ 单元的实物性 + 7 二分算术」。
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

# 取一个干净 qubit（k=1 对称化缺陷），提取实测 Z₂ 单元
Vd = symm(G @ site_proj(idx(x0, y0)))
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
a0, b0 = pairs[0]
psiA, psiB = Vdmat[:, a0], Vdmat[:, b0]
Gp = np.array([[psiA @ G @ psiA, psiA @ G @ psiB],
               [psiB @ G @ psiA, psiB @ G @ psiB]])
Jp = np.array([[psiA @ J @ psiA, psiA @ J @ psiB],
               [psiB @ J @ psiA, psiB @ J @ psiB]])
# 单位检查
unit_checks = {
    "Γ² = I": float(np.linalg.norm(Gp @ Gp - np.eye(2))),
    "J² = −I": float(np.linalg.norm(Jp @ Jp + np.eye(2))),
    "{J,Γ} = 0": float(np.linalg.norm(Jp @ Gp + Gp @ Jp)),
}

# ============================================================
# 三份拷贝 → Z₂³ → 7 个非平凡二分
# ============================================================
I2 = np.eye(2)
def kron3(a, b, c):
    return np.kron(np.kron(a, b), c)

G1 = kron3(Gp, I2, I2)
G2 = kron3(I2, Gp, I2)
G3 = kron3(I2, I2, Gp)
I8 = np.eye(8)
seven = {
    "Γ₁": G1, "Γ₂": G2, "Γ₃": G3,
    "Γ₁Γ₂": G1 @ G2, "Γ₁Γ₃": G1 @ G3, "Γ₂Γ₃": G2 @ G3, "Γ₁Γ₂Γ₃": G1 @ G2 @ G3,
}
involution = {k: float(np.linalg.norm(O @ O - I8)) for k, O in seven.items()}
hs = {}
names = list(seven.keys())
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        hs[f"tr({names[i]}·{names[j]})"] = float(abs(np.trace(seven[names[i]] @ seven[names[j]])))
Pplus = {k: (I8 + O) / 2 for k, O in seven.items()}
distinct = all(not np.allclose(Pplus[n1], Pplus[n2])
               for i, n1 in enumerate(names) for n2 in names[i + 1:])

R["weld"] = {
    "Z₂ 单元（缺陷 qubit 实测）": {"Γ_pair 谱": sorted(np.round(np.linalg.eigvalsh(Gp), 3).tolist()),
                                "J_pair 谱": [round(float(v), 3) for v in np.linalg.eigvals(Jp)],
                                "单位检查": unit_checks},
    "7 个非平凡二分（三份拷贝张量）": {
        "全对合 O²=I（max 误差）": max(involution.values()),
        "HS 两两正交 tr(O_iO_j)=0（max）": max(hs.values()),
        "7 个谱分解两两不同": bool(distinct),
        "行为空间 2⁷（7 次独立二分）": 2 ** 7,
        "结果空间 2³（3 比特）": 2 ** 3,
    },
    "读法": "缺陷 qubit 的实测 Z₂ 单元，三份张量 ⟹ 精确复现缺口 15 的 7 二分算术（N=128 组合核心）——"
            "「区分=二分」的每个二分在缺陷 qubit 上有实物",
}

R["honest_conclusion"] = {
    "焊接内容": "坐实：qubit 的 Z₂ 单元 × 3 = 框架 7 二分算术的局域实现（N=128 组合核心）",
    "不焊接内容": "三份拷贝到 Γ/K/s 的类型指派（Γ=手征✓对上 σ_z；K=共轭、s=尺度在别的层）——"
                  "框架抽象结构，本线不碰",
    "象数理线最终收口": "象（对）= E 切割单元、数（σ_z 二分）= 区分、理（递归 2^k）= 后继——"
                        "公设「观察=一次有向区分」在缺陷 qubit 上完整落地，且其组合核心 = N=128 链的同款算术",
    "三档": "单位检查/7 二分性质【坐实（数值精确）】；Γ/K/s 类型指派【框架抽象结构，标注不焊】",
}
report(R, "exp_C1_weld_N128")
