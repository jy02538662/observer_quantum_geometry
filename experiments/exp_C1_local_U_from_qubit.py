"""
C-1 翻转线 · U 靶子：缺陷 qubit 上的局域相互作用 U = −ρ↑·K⁻¹·ρ↓（2026-12-18）

框架机制（1.30/补五十二）：积掉键序涨落 δD ⟹ 四费米子 S_eff = −½ρ·K⁻¹·ρ
（ρ = 键序 = 密度矩阵，K = 键序刚度 = δ²E/δD²）；自由 π 磁通下 K<0（Peierls）⟹ U>0 排斥。
本刀：把这个机制限制到【缺陷 qubit 扇区】——两个对态 ψ↑,ψ↓ 的局域相互作用：
  U = S_eff(ρ↑+ρ↓) − S_eff(ρ↑) − S_eff(ρ↓) = −ρ↑·K⁻¹·ρ↓
K = 粒子-空穴泡（Lindhard，H_def 的谱）：
  K_{(ij)(kl)} = Σ_{a<0<b} 2·u_a(i)u_b(j)u_a(k)u_b(l)/(E_a−E_b)
目标：qubit 上的 U 是否良定？符号（吸引/排斥）？量级？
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

ev0, V0 = np.linalg.eigh(D)
J = np.zeros((n, n))
used = set()
for a in range(n):
    if a in used:
        continue
    for b in range(a + 1, n):
        if b in used:
            continue
        if abs(ev0[a] - ev0[b]) < 1e-8:
            J += np.outer(V0[:, a], V0[:, b]) - np.outer(V0[:, b], V0[:, a])
            used.update({a, b})
            break

def site_proj(i):
    p = np.zeros((n, n))
    p[i, i] = 1.0
    return p

x0, y0 = L // 2, L // 2
m = 0.5
Vd = G @ site_proj(idx(x0, y0)) + J @ (G @ site_proj(idx(x0, y0))) @ J.T
Hd = D + m * Vd
evd, Vdmat = np.linalg.eigh(Hd)

# 缺陷 qubit 对（近零同能量对）
near = [k for k in range(n) if abs(evd[k]) < 0.1]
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
psi_up, psi_dn = Vdmat[:, a0], Vdmat[:, b0]

# 键序（密度矩阵）向量化：ρ_ij = ψ_i ψ_j
rho_up = np.outer(psi_up, psi_up).reshape(-1)
rho_dn = np.outer(psi_dn, psi_dn).reshape(-1)

# 粒子-空穴泡 K（H_def 谱；occ = E<0，unocc = E≥0）
occ = [k for k in range(n) if evd[k] < -1e-8]
unocc = [k for k in range(n) if evd[k] >= -1e-8]
cols = []
w = []
for a in occ:
    for b in unocc:
        va = Vdmat[:, a]
        vb = Vdmat[:, b]
        cols.append(np.outer(va, vb).reshape(-1))
        w.append(2.0 / (evd[a] - evd[b]))
Umat = np.array(cols).T          # n² × (n_occ·n_unocc)
w = np.array(w)

# K 用算子形式（不材料化 4096² 稠密矩阵）
import scipy.sparse.linalg as spla

def matvec(v):
    return Umat @ (w * (Umat.T @ v))

Kop = spla.LinearOperator((n * n, n * n), matvec=matvec, rmatvec=matvec)

# 解 K x = ρ↓（迭代最小二乘）
x, *_ = spla.lsmr(Kop, rho_dn, atol=1e-12, btol=1e-12, maxiter=5000)
U_loc = -float(rho_up @ x)

# K 的极值本征值：ARPACK 不收敛（K 有大量近简并本征值）——改用 Rayleigh 商估计（沿 ρ 方向）
rayleigh_dn = float(rho_dn @ matvec(rho_dn) / (rho_dn @ rho_dn))
rayleigh_up = float(rho_up @ matvec(rho_up) / (rho_up @ rho_up))

R["setup"] = {
    "L": L, "n": n, "缺陷": "对称化交错质量（x0,y0）",
    "qubit 对能量": [float(evd[a0]), float(evd[b0])],
    "occ/unocc 数": [len(occ), len(unocc)],
    "K 维数": f"{n*n}×{n*n}",
}
R["K_structure"] = {
    "K 沿 ρ↑ 方向的 Rayleigh 商（自由 π 磁通类比：K<0 = Peierls 不稳定）": rayleigh_up,
    "K 沿 ρ↓ 方向的 Rayleigh 商": rayleigh_dn,
    "读法": "K<0 ⟹ 快子（键序涨落不稳定）⟹ 框架口径 U = −1/K > 0 = 排斥；Rayleigh 商是方向性估计（ARPACK 全谱不收敛，K 近简并严重）",
}
R["local_U"] = {
    "U = −ρ↑·K⁻¹·ρ↓（qubit 局域相互作用）": U_loc,
    "符号": "排斥（U>0）" if U_loc > 0 else "吸引（U<0）",
    "对照框架口径": "自由 π 磁通 K<0 ⟹ U>0 排斥（1.30 符号修正 U=−1/K）——本刀 qubit 扇区的符号是否同向",
}
R["honest_conclusion"] = {
    "坐实": "K 泡 + 局域 U = −ρ↑·K⁻¹·ρ↓ 完整算出（缺陷 qubit 扇区的四费米子相互作用）；符号/量级如实记录",
    "意义": "若 U 良定且符号与框架口径一致（排斥）⟹ 「点上的 Fock 代数（U=n↑n↓）→ 局域相互作用数值」这最后一步走通——"
            "动力学缺口的最后一块（U 从 D 长出）在缺陷 qubit 上有第一组数值；"
            "若 U≈0/不定 ⟹ 局域 Fock 载体有了但相互作用仍需别的机制（如实记录）",
    "三档": "K/U 计算【数值坐实】；符号与量级的物理解读【候选，对照 1.30 口径】",
}
report(R, "exp_C1_local_U_from_qubit")
