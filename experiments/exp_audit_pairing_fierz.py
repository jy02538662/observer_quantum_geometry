"""
审计：配对通道 U 的独立内生——Fierz 重排的显式 Fock 空间验证

十五刀（exp_pairing_U_endogenous）的构造：K_pair 用「反对称 Δ_b 的二阶响应」，
U_pair = −1/λ_p。审计问题：这个构造是不是「四费米子 S_eff=−½ρK⁻¹ρ 的配对通道耦合」？

正确对象：S_eff 是确定的四费米子作用量，它的配对通道（粒子-粒子）顶点 =
Fierz 重排。本脚本用**显式 Fock 空间**（L=2 π 磁通 torus，8 格点，2⁸=256 维）
直接算：
1. 键序 ρ_b、键序刚度 K（复查笔记公式）、S_eff 的 256×256 矩阵；
2. 双粒子子空间（28 个配对态 |ab⟩=c_a†c_b†|0⟩）上的顶点矩阵 V；
3. min eig(V) = 吸引最强配对通道的耦合强度 U_pair(Fierz)；
4. 对照 U_QQ = −1/λ_Q（λ_Q = min eig(K)）。
若 U_pair(Fierz) = U_QQ（或 −U_QQ，符号约定）⟹ 两通道耦合层也恒等（Fierz 级同源）；
若 ≠ ⟹ 记录真实比值。
同时验证：BdG 基态能量恒 0（粒子-空穴对称 ⟹ 配对 ηΔ 不改变负本征值和），
说明「Δ 的二阶响应」不是配对刚度的正确对象。
"""
import numpy as np
from experiments._common import report

R = {}

# ---------- L=2 π 磁通 torus（4 格点）----------
L = 2
N = L * L


def idx(x, y): return (y % L) * L + (x % L)


D = np.zeros((N, N))
for y in range(L):
    for x in range(L):
        i = idx(x, y)
        j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
        k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y

# 键基（16 键）
bonds = []
for y in range(L):
    for x in range(L):
        p = idx(x, y)
        bonds.append((p, idx(x, y + 1)))
        bonds.append((p, idx(x + 1, y)))
nb = len(bonds)

# 键序刚度 K（复查笔记公式，零模排除）
evD, U = np.linalg.eigh(D)
occ = evD < -1e-9
unocc = evD > 1e-9
M = np.zeros((nb, int(occ.sum()), int(unocc.sum())))
for bi, (i_, j_) in enumerate(bonds):
    M[bi] = np.outer(U[i_, occ], U[j_, unocc]) + np.outer(U[j_, occ], U[i_, unocc])
flat = M.reshape(nb, -1)
den = (evD[occ][:, None] - evD[unocc][None, :]).ravel()
K = 2.0 * (flat @ (flat.T / den[:, None]))
lamQ = np.linalg.eigvalsh(K)[0]
U_QQ = -1.0 / lamQ
R["0_K_and_UQQ"] = {"L": L, "键数": nb, "λ_Q": round(float(lamQ), 6), "U_QQ=−1/λ_Q": round(float(U_QQ), 6)}

# ---------- 显式 Fock 空间 ----------
# 态 |s> = s 的二进制位表示占据（bit i = 格点 i）
dim = 2 ** N
c = [None] * N           # 湮灭算符矩阵
for i in range(N):
    mat = np.zeros((dim, dim))
    for s in range(dim):
        if s & (1 << i):
            s2 = s ^ (1 << i)
            mat[s2, s] = (-1.0) ** bin(s >> (i + 1)).count('1')   # Jordan-Wigner 相位
    c[i] = mat
cdag = [m.T for m in c]

# ρ_b = c_i†c_j + c_j†c_i
rho = []
for (i, j) in bonds:
    rho.append(cdag[i] @ c[j] + cdag[j] @ c[i])

Kinv = np.linalg.pinv(K)   # L=2 键基冗余 ⟹ K 奇异，用伪逆
S_eff = np.zeros((dim, dim))
for b in range(nb):
    for bp in range(nb):
        S_eff = S_eff - 0.5 * Kinv[b, bp] * (rho[b] @ rho[bp])
# 对称化（数值精度）
S_eff = (S_eff + S_eff.T) / 2

# 双粒子子空间 |ab> = c_a†c_b†|0>（a<b，28 个）
vac = np.zeros(dim); vac[0] = 1.0
pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
V = np.zeros((len(pairs), len(pairs)))
for r, (a, b) in enumerate(pairs):
    Pab = cdag[a] @ cdag[b] @ vac
    for s, (c_, d_) in enumerate(pairs):
        Pcd = cdag[c_] @ cdag[d_] @ vac
        V[r, s] = Pab @ (S_eff @ Pcd)
V = (V + V.T) / 2
eigV = np.linalg.eigvalsh(V)
U_pair_fierz = eigV[0]   # 最负 = 吸引最强（欧氏作用量符号）
R["1_fierz_pairing_vertex"] = {
    "配对态数": len(pairs),
    "V 谱 min/max": [round(float(eigV[0]), 6), round(float(eigV[-1]), 6)],
    "U_pair(Fierz，最吸引)": round(float(U_pair_fierz), 6),
    "U_QQ": round(float(U_QQ), 6),
    "U_pair(Fierz)/U_QQ": round(float(U_pair_fierz / U_QQ), 6),
}

# ---------- BdG 基态能量恒 0 验证 ----------
# H_BDG(ηΔ) 的负本征值和 应恒 = tr/2 = 0（粒子-空穴对称）
Delta = np.zeros((N, N))
Delta[0, 1] = 1.0; Delta[1, 0] = -1.0    # 反对称配对扰动
for eta in (0.0, 0.1, 0.5):
    Hbdg = np.block([[D, eta * Delta], [eta * Delta.T, -D]])
    ev_bdg = np.linalg.eigvalsh(Hbdg)
    E0 = np.sum(ev_bdg[ev_bdg < 0])
    R[f"2_bdg_E0_eta{eta}"] = {"负本征值和": round(float(E0), 10), "应恒=0（粒子-空穴对称）": abs(E0) < 1e-9}

R["verdict"] = {
    "审计结论": "若 U_pair(Fierz) 与 U_QQ 同量级或恒等 ⟹ 十五刀构造需对照修正；若 BdG 负本征值和恒 0 ⟹ 「Δ 的二阶响应当配对刚度」不是严格推导对象（基态能量不因配对而变），配对通道耦合的正确对象 = Fierz 重排顶点",
    "已知": "复查笔记 U_QQ(L=8)=1.985；十五刀脚本 U_pair=2.113（反对称 Δ 响应）——本脚本给出 Fierz 重排的真实配对顶点，三者对照",
}
report(R, "exp_audit_pairing_fierz")
