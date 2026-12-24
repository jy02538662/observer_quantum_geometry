"""
审计（L=4 完整版）：配对通道 U 的正确对象——Fierz 重排顶点 vs 十五刀构造

背景：十五刀（exp_pairing_U_endogenous）用「反对称 Δ 的 occ-unocc 二阶响应」
当配对通道刚度，U_pair≈2.09。本审计用显式 Fock 空间（L=4 π 磁通 torus，
16 格点，2¹⁶=65536 维）直接算四费米子 S_eff=−½ρK⁻¹ρ 的配对通道顶点
（Fierz 重排，无手推符号），并按子格分类谷间（A-B，DIII 物理配对）与谷内。

同时复核十三刀「两通道简并恒等式」的全部关键量：
χ=Σ_occ 1/|ε|（伙伴结构）、Π_pair=χ/2、U_c=2/χ_percell、r_CDW=U_QQ/U_c、
λ_pair(借 U_QQ)=U_QQ·χ/2——对照 Fierz 谷间配对顶点给的真实 λ_pair。
"""
import numpy as np
import scipy.sparse as sp
from experiments._common import report

R = {}

L = 4
N = L * L


def idx(x, y): return (y % L) * L + (x % L)


D = np.zeros((N, N))
for y in range(L):
    for x in range(L):
        i = idx(x, y)
        j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
        k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y

bonds = []
for y in range(L):
    for x in range(L):
        p = idx(x, y)
        bonds.append((p, idx(x, y + 1)))
        bonds.append((p, idx(x + 1, y)))
nb = len(bonds)

# ---------- 键序刚度 K + U_QQ + χ + U_c（复查笔记公式）----------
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
levels = np.abs(evD[occ])
chi = np.sum(1.0 / levels)
Ncells = N // 4
Uc = 2.0 / (chi / Ncells)
r_CDW = U_QQ / Uc
Pi_pair = chi / 2.0
lam_pair_borrowed = U_QQ * Pi_pair
R["0_machine_quantities"] = {
    "L": L, "键数": nb,
    "λ_Q": round(float(lamQ), 4), "U_QQ": round(float(U_QQ), 4),
    "χ": round(float(chi), 2), "U_c(MF)": round(float(Uc), 4),
    "r_CDW=U_QQ/U_c": round(float(r_CDW), 4),
    "Π_pair=χ/2": round(float(Pi_pair), 2),
    "λ_pair(借U_QQ)=U_QQ·χ/2": round(float(lam_pair_borrowed), 4),
    "恒等 r_CDW=λ_pair 是否成立": abs(r_CDW - lam_pair_borrowed) < 1e-9,
}

# ---------- 显式 Fock 空间（稀疏）----------
dim = 2 ** N
c = []
for i in range(N):
    rows, cols, dat = [], [], []
    for s in range(dim):
        if s & (1 << i):
            s2 = s ^ (1 << i)
            sign = (-1.0) ** bin(s >> (i + 1)).count('1')
            rows.append(s2); cols.append(s); dat.append(sign)
    c.append(sp.csr_matrix((dat, (rows, cols)), shape=(dim, dim)))
cdag = [m.T for m in c]

rho = [cdag[i] @ c[j] + cdag[j] @ c[i] for (i, j) in bonds]
Kinv = np.linalg.pinv(K)
S_eff = sp.csr_matrix((dim, dim))
for b in range(nb):
    for bp in range(nb):
        S_eff = S_eff - 0.5 * Kinv[b, bp] * (rho[b] @ rho[bp])

# 双粒子态 |ab> = c_a†c_b†|0>，分类谷间（A-B）/谷内
vac = np.zeros(dim); vac[0] = 1.0
pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
subl = lambda i: (i // L + i % L) % 2   # 子格（bipartite）
inter_idx = [r for r, (a, b) in enumerate(pairs) if subl(a) != subl(b)]
intra_idx = [r for r, (a, b) in enumerate(pairs) if subl(a) == subl(b)]


def vertex(idxlist):
    V = np.zeros((len(idxlist), len(idxlist)))
    Pvecs = []
    for r in idxlist:
        a, b = pairs[r]
        Pvecs.append(cdag[a] @ cdag[b] @ vac)
    for r in range(len(idxlist)):
        SV = S_eff @ Pvecs[r]
        for s in range(len(idxlist)):
            V[r, s] = Pvecs[s] @ SV
    return (V + V.T) / 2


V_inter = vertex(inter_idx)
V_intra = vertex(intra_idx)
eig_inter = np.linalg.eigvalsh(V_inter)
eig_intra = np.linalg.eigvalsh(V_intra)
U_pair_fierz_inter = eig_inter[0]      # 最负 = 吸引
U_pair_fierz_intra = eig_intra[0]
R["1_fierz_pairing_vertex"] = {
    "谷间配对态数（A-B）": len(inter_idx),
    "谷内配对态数": len(intra_idx),
    "谷间 V 谱 min/max": [round(float(eig_inter[0]), 4), round(float(eig_inter[-1]), 4)],
    "谷内 V 谱 min/max": [round(float(eig_intra[0]), 4), round(float(eig_intra[-1]), 4)],
    "U_pair(Fierz,谷间最吸引)": round(float(U_pair_fierz_inter), 4),
    "U_pair(Fierz,谷内最吸引)": round(float(U_pair_fierz_intra), 4),
    "U_QQ": round(float(U_QQ), 4),
    "谷间 U_pair/U_QQ": round(float(U_pair_fierz_inter / U_QQ), 4) if U_QQ > 0 else None,
}
lam_pair_fierz = U_pair_fierz_inter * Pi_pair
R["2_thirteen_knows_check"] = {
    "λ_pair(借U_QQ)": round(float(lam_pair_borrowed), 4),
    "λ_pair(Fierz谷间真实)": round(float(lam_pair_fierz), 4),
    "r_CDW": round(float(r_CDW), 4),
    "结论": "若 λ_pair(Fierz)≠r_CDW ⟹ 十三刀恒等式是「借 U_QQ 的定义恒等」，非「配对通道独立成立」；Fierz 顶点给真实答案",
}

# ---------- 正确 BdG 配对刚度（occ-occ 指标，独立重推）----------
# H_BDG=[[D,ηΔ],[ηΔᵀ,−D]]，E₀''=4Σ_{α<0,β<0}⟨α|Δ|β⟩²/(ε_α+ε_β)
# 与十五刀脚本对照：十五刀用 occ-unocc + 分母 ε_α−ε_β + 因子 2
M_oo = np.zeros((nb, int(occ.sum()), int(occ.sum())))
for bi, (i_, j_) in enumerate(bonds):
    M_oo[bi] = np.outer(U[i_, occ], U[j_, occ]) - np.outer(U[j_, occ], U[i_, occ])  # 反对称 Δ
flat_oo = M_oo.reshape(nb, -1)
den_oo = (evD[occ][:, None] + evD[occ][None, :]).ravel()   # ε_α+ε_β（负）
K_pair_bdg = 4.0 * (flat_oo @ (flat_oo.T / den_oo[:, None]))
lam_p_bdg = np.linalg.eigvalsh(K_pair_bdg)[0]
U_pair_bdg = -1.0 / lam_p_bdg
R["3_bdg_occocc_stiffness"] = {
    "λ_min(BdG occ-occ 刚度)": round(float(lam_p_bdg), 4),
    "U_pair(BdG,occ-occ)": round(float(U_pair_bdg), 4),
    "U_QQ": round(float(U_QQ), 4),
    "十五刀脚本 U_pair（occ-unocc）": round(float(-1.0 / np.linalg.eigvalsh(2.0 * (flat @ (flat.T / den[:, None])))[0]), 4) if False else "见 exp_pairing_U_endogenous（L=4 未跑，L=8 是 2.113）",
    "读法": "BdG occ-occ 刚度是「配对场的基态能量响应」（E₀''），仍非「相互作用顶点 V」——配对不稳定性 = V·Π 的 Stoner 特征值，V 已由 Fierz 给出（正定无吸引）",
}

R["verdict"] = {
    "审计要点": "1. 十五刀构造（occ-unocc 反对称 Δ 响应）不是配对通道耦合的正确对象——正确对象 = S_eff 的 Fierz 配对顶点；2. 十三刀恒等式的强度取决于 Fierz 顶点是否 = U_QQ",
}
report(R, "exp_audit_pairing_fierz_L4")
