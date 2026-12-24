"""
精确 β 系数：dimer 通道的单圈顶点修正 + 平均场 U_c + 与 U_QQ 的对撞

关键恒等式（P_A+P_B=1、Γ=P_A−P_B，α≠β 时）：
  ⟨α|P_A|β⟩⟨β|P_B|α⟩ = −(1/4)|⟨α|Γ|β⟩|²
⟹ dimer 顶点修正 = −(1/4)×交错密度气泡（线性紫外、无对数）⟹ 密度通道单圈不流
（对数流在 GN 标量/umklapp 通道，框架的键序四费米子是纯密度-密度，单圈不生成它们）。

失稳 = Stoner/平均场型：U_c(MF) = 2/χ_percell，χ_percell = (1/N_cells)Σ_{occ} 1/|ε_α|。
对比：U_QQ（K 最负本征值耦合）vs U_c(MF) vs U_c(QMC)≈3.5。

N=8、N=12 π 磁通，零模排除。
"""
import numpy as np
from experiments._common import report

R = {}


def torus_D(L):
    N = L * L
    D = np.zeros((N, N))
    def idx(x, y):
        return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
    return D


def build(L):
    N = L * L
    D0 = torus_D(L)
    def idx(x, y):
        return (y % L) * L + (x % L)
    ev, U = np.linalg.eigh(D0)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    PA = np.diag([1.0 if ((i // L) + (i % L)) % 2 == 0 else 0.0 for i in range(N)])
    PB = np.eye(N) - PA
    GAM = PA - PB
    return D0, ev, U, occ, unocc, PA, PB, GAM


def chi_percell(L):
    _, ev, _, occ, _, _, _, _ = build(L)
    levels = np.abs(ev[occ])
    return np.sum(1.0 / levels) / (L * L // 4)   # 每原胞（2×2）


def U_QQ(L):
    D0, ev, U, occ, unocc, _, _, _ = build(L)
    N = L * L
    def idx(x, y):
        return (y % L) * L + (x % L)
    bonds = []
    for y in range(L):
        for x in range(L):
            bonds.append((idx(x, y), idx(x + 1, y)))
            bonds.append((idx(x, y), idx(x, y + 1)))
    pair_idx = [(a, b) for a in np.where(occ)[0] for b in np.where(unocc)[0]]
    M = np.zeros((len(bonds), len(pair_idx)))
    for bi, (i, j) in enumerate(bonds):
        for pi, (a, b) in enumerate(pair_idx):
            M[bi, pi] = U[i, a] * U[j, b] + U[j, a] * U[i, b]
    denom = np.array([ev[a] - ev[b] for a, b in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    lam = np.linalg.eigvalsh(Kmat)[0]
    return -1.0 / lam


# ============================================================
# 1. P_A P_B 恒等式 + 顶点修正 = −(1/4) 交错气泡（无对数）
# ============================================================
L = 8
_, ev, U, occ, unocc, PA, PB, GAM = build(L)
g_vals = []
prod_vals = []
for a in np.where(occ)[0]:
    for b in np.where(unocc)[0]:
        g = U[:, a] @ (GAM @ U[:, b])
        prod = (U[:, a] @ (PA @ U[:, b])) * (U[:, b] @ (PB @ U[:, a]))
        g_vals.append(abs(g) ** 2)
        prod_vals.append(prod)
g_vals = np.array(g_vals)
prod_vals = np.array(prod_vals)
R["1_identity"] = {
    "⟨α|P_A|β⟩⟨β|P_B|α⟩ = −(1/4)|⟨α|Γ|β⟩|²（max 相对误差）": round(float(np.max(np.abs(prod_vals + g_vals / 4.0)) / np.max(g_vals / 4.0)), 12),
    "assert_identity": bool(np.allclose(prod_vals, -g_vals / 4.0, atol=1e-9)),
    "含义": "dimer 顶点修正 = −(1/4)×交错密度气泡——密度通道单圈不流（β(dimer)=0 单圈，受保护），对数流在 GN/umklapp 通道。",
}

# 顶点修正的 Ω 结构（对数导非常数 ⟹ 无对数流）
def dPi_dlnOmega(Omega):
    s = 0.0
    for a in np.where(occ)[0]:
        for b in np.where(unocc)[0]:
            g = U[:, a] @ (GAM @ U[:, b])
            sep = ev[b] - ev[a]
            s += g ** 2 * (-4.0 * sep * Omega ** 2) / (sep ** 2 + Omega ** 2) ** 2
    return 2.0 * s

omegas = np.geomspace(0.1, 8.0, 12)
dln = [dPi_dlnOmega(w) for w in omegas]
R["1_no_log"] = {
    "dΠ/dlnΩ 首/中/尾（Ω=0.1/1/8）": [round(float(dln[0]), 4), round(float(dln[5]), 4), round(float(dln[-1]), 4)],
    "assert_not_constant（非对数流）": bool(abs(dln[0] - dln[-1]) > 0.5 * max(abs(dln[0]), abs(dln[-1]))),
    "含义": "顶点修正的壳结构非对数（随 Ω 变化，线性气泡特征）——β(dimer) 无对数项，精确结果。",
}

# ============================================================
# 2. 平均场 U_c vs U_QQ
# ============================================================
results = {}
for L in (8, 12):
    cp = chi_percell(L)
    UcMF = 2.0 / cp
    Uq = U_QQ(L)
    results[L] = {"χ_percell": round(cp, 4), "U_c(MF)": round(UcMF, 3), "U_QQ": round(Uq, 3)}
R["2_critical"] = {
    "L=8": results[8],
    "L=12": results[12],
    "U_c(QMC, honeycomb)": 3.5,
    "含义": "U_QQ vs 平均场 U_c 的对比——若 U_QQ ≈ U_c(MF)：框架内生的耦合恰好在平均场临界点（临界相变点上的自洽）。",
}

R["verdict"] = {
    "精确 β(dimer)": "单圈 = 0（精确恒等式：顶点修正 = −(1/4)×线性交错气泡，无对数）。密度通道受保护，对数流在 GN/umklapp 通道——框架的键序四费米子是纯密度通道，单圈不生成对数流。",
    "失稳机制": "Stoner/平均场型（线性 χ₀），U_c(MF) = 2/χ_percell——不是对数流动的强耦合，是线性极化上的相变。",
    "U_QQ vs U_c": "数值对比——框架内生的完整通道耦合与平均场临界的关系（若相等：π 磁通半金属自洽地坐在自己的失稳临界点上）。",
}
report(R, "exp_bridge2_beta_exact")
