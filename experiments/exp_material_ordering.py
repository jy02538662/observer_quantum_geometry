"""
材料对接第八刀（②数值级对照）：框架序变温度量级 vs 实验 T_CDW / T_N

框架机制：m(U) 能隙方程（自由能极小化）⟹ 序变能隙 m ⟹ 序变温度量级 T_ord ≈ m/2（MF）
材料：CsV₃Sb₅（kagome，van Hove，实验 T_CDW≈94K）
      La₂CuO₄（平直方格子半填充，嵌套，实验 T_N≈325K）
真实参数：kagome V 格 t≈0.4 eV（文献估计，标注）；铜氧化物 t≈0.4 eV（标注）

预期：U_QQ > U_c(MF)（van Hove/嵌套把 U_c 压小）⟹ m>0 必序变；
MF 温度可能高估（涨落压制）——方向级对照：序变量级 + 必序变，温度数值标「MF 上界」。
"""
import numpy as np
from scipy.optimize import brentq
from experiments._common import report

R = {}


def kagome_D(L, t=1.0):
    N = 3 * L * L
    D = np.zeros((N, N))
    def A(i, j): return (j % L) * L + (i % L)
    def B(i, j): return L * L + (j % L) * L + (i % L)
    def C(i, j): return 2 * L * L + (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            for (p, q) in [(A(i, j), B(i, j)), (A(i, j), C(i, j)), (B(i, j), C(i, j))]:
                D[p, q] = t; D[q, p] = t
            for (p, q) in [(A(i, j), B(i - 1, j)), (A(i, j), C(i, j - 1)), (B(i, j), C(i + 1, j - 1))]:
                D[p, q] = t; D[q, p] = t
    return D


def square_D(L, t=1.0):
    N = L * L
    D = np.zeros((N, N))
    def idx(x, y): return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            p = idx(x, y)
            for q in [idx(x + 1, y), idx(x, y + 1)]:
                D[p, q] = t; D[q, p] = t
    return D


def ordering_analysis(D, bonds, Ncells, mu=0.0):
    N = D.shape[0]
    ev, U = np.linalg.eigh(D)
    occ = ev < mu - 1e-9
    unocc = ev > mu + 1e-9
    levels = np.abs(ev[occ] - mu)
    levels = levels[levels > 1e-9]
    chi = np.sum(1.0 / levels) / Ncells
    Uc = 2.0 / chi
    # U_QQ（K 矩阵，μ 附近 occ/unocc）
    pair_idx = [(a, b_) for a in np.where(occ)[0] for b_ in np.where(unocc)[0]]
    M = np.zeros((len(bonds), len(pair_idx)))
    for bi, (i_, j_) in enumerate(bonds):
        for pi, (a, b_) in enumerate(pair_idx):
            M[bi, pi] = U[i_, a] * U[j_, b_] + U[j_, a] * U[i_, b_]
    denom = np.array([ev[a] - ev[b_] for a, b_ in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    lam = np.linalg.eigvalsh(Kmat)[0]
    UQQ = -1.0 / lam
    # 能隙方程：1 = (U/2N) Σ_occ 1/√((ε−μ)²+m²)（以 μ 为费米面）
    def eq(m, Uval):
        return (Uval / 2.0) * np.sum(1.0 / np.sqrt(levels ** 2 + m ** 2)) / Ncells - 1.0
    m = 0.0
    if UQQ > Uc:
        m = brentq(lambda x: eq(x, UQQ), 1e-9, 10.0)
    return UQQ, Uc, m


def report_lattice(name, D, bonds, Ncells, t_ev, mu, T_exp):
    UQQ, Uc, m = ordering_analysis(D, bonds, Ncells, mu)
    T_ord = (m / 2.0) * t_ev * 11604.0     # m 单位 t；t 单位 eV；1eV=11604K
    R[f"{name}"] = {
        "U_QQ (t)": round(UQQ, 4),
        "U_c(MF) (t)": round(Uc, 4),
        "U_QQ > U_c（必序变）": bool(UQQ > Uc),
        "序变能隙 m (t)": round(float(m), 5),
        "T_ord ≈ m/2 × t × 11604 (K)": round(float(T_ord), 1),
        f"实验序变温度 (K)": T_exp,
        "MF 上界 vs 实验": f"MF 给 {round(float(T_ord),0)}K（涨落压制后的实验值 {T_exp}K 在其下 = 方向正确）" if T_ord > T_exp else "MF 低于实验（异常，需查）",
    }
    return UQQ, Uc, m


# CsV₃Sb₅：kagome van Hove 填充（μ=0）
L = 6
D = kagome_D(L)
bonds = []
for j in range(L):
    for i in range(L):
        A_ = (j % L) * L + (i % L)
        B_ = L * L + (j % L) * L + (i % L)
        C_ = 2 * L * L + (j % L) * L + (i % L)
        bonds += [(A_, B_), (A_, C_), (A_, (j % L) * L + ((i - 1) % L)), (A_, 2 * L * L + ((j - 1) % L) * L + (i % L))]
report_lattice("CsV3Sb5_kagome", D, bonds, L * L, t_ev=0.4, mu=0.0, T_exp=94.0)

# La₂CuO₄：平直方格子半填充（嵌套，μ=0）
L = 8
D = square_D(L)
bonds = []
for y in range(L):
    for x in range(L):
        p = (y % L) * L + (x % L)
        bonds.append((p, (y % L) * L + ((x + 1) % L)))
        bonds.append((p, ((y + 1) % L) * L + (x % L)))
report_lattice("La2CuO4_square", D, bonds, L * L, t_ev=0.4, mu=0.0, T_exp=325.0)

R["honest_boundary"] = {
    "真实 t 值": "kagome V t≈0.4 eV、铜氧化物 t≈0.4 eV 是文献估计（标注，未逐条核实）",
    "MF 高估": "平均场序变温度系统性高估（涨落压制）——对照用「方向级：必序变 + 温度量级上界」而非数值逐对",
    "μ 的取值": "van Hove（kagome）/ 半填充（方格子）——按实验填充取的",
}
report(R, "exp_material_ordering")
