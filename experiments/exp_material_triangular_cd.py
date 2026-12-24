"""
材料对接第十五刀续（2026-12-23）：三角格 CDW 族 + 次近邻扫描 + 磷烯各向异性 + Bi₂Se₃ SOC 代理

TB 参数文献包已落盘（data/tb_params/，5 族 + DOI + PDF）。本脚本把判据机接到文献参数上：

1. 三角格 + 次近邻 t′ 扫描——纯三角格比值 0.37 是 t′=0 的格点几何值；
   真实三角 CDW 材料次近邻都大（2H-TaS₂ t₁/|t₂|=0.16 ⟹ t′/t=6.25、
   2H-NbSe₂ t₂/t₁=2.125、1T-TaS₂ Smith t₂/t₀=3.54）——看 t′ 怎么动比值；
2. 数值级：文献参数直接代入（1T-TaS₂、2H-NbSe₂）；
3. 磷烯：各向异性方格（t_y/t_x ∈ 1~3.004，Rudenko |t₂/t₁|=3.004）；
4. Bi₂Se₃ SOC 代理：蜂窝交错质量 m/t=0.28（M=0.28 eV，A/a≈1 eV）。
"""
import numpy as np
from experiments._common import report

R = {}


def UQQ_and_Uc(D, bonds, Ncells):
    N = D.shape[0]
    ev, U = np.linalg.eigh(D)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    levels = np.abs(ev[occ])
    chi = np.sum(1.0 / levels) / Ncells
    Uc = 2.0 / chi
    pair_idx = [(a, b_) for a in np.where(occ)[0] for b_ in np.where(unocc)[0]]
    M = np.zeros((len(bonds), len(pair_idx)))
    for bi, (i_, j_) in enumerate(bonds):
        for pi, (a, b_) in enumerate(pair_idx):
            M[bi, pi] = U[i_, a] * U[j_, b_] + U[j_, a] * U[i_, b_]
    denom = np.array([ev[a] - ev[b_] for a, b_ in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    lam = np.linalg.eigvalsh(Kmat)[0]
    return -1.0 / lam, Uc


def triangular_D(L, t=1.0, tp=0.0):
    N = L * L
    D = np.zeros((N, N))

    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                q = idx(i + di, j + dj)
                D[p, q] += t; D[q, p] += t
            for (di, dj) in [(1, 1), (2, -1), (-1, 2)]:
                q = idx(i + di, j + dj)
                D[p, q] += tp; D[q, p] += tp
    return D


def tri_bonds(L, include_tp=True):
    bs = []
    for j in range(L):
        for i in range(L):
            p = (j % L) * L + (i % L)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                bs.append((p, ((j + dj) % L) * L + ((i + di) % L)))
            if include_tp:
                for (di, dj) in [(1, 1), (2, -1), (-1, 2)]:
                    bs.append((p, ((j + dj) % L) * L + ((i + di) % L)))
    return bs


def honeycomb_D(L, t=1.0, m=0.0):
    N = 2 * L * L
    D = np.zeros((N, N))

    def A_idx(i, j): return (j % L) * L + (i % L)
    def B_idx(i, j): return L * L + (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            a = A_idx(i, j); b = B_idx(i, j)
            D[a, a] = m; D[b, b] = -m
            D[b, a] = t; D[a, b] = t
            D[b, A_idx(i + 1, j)] = t; D[A_idx(i + 1, j), b] = t
            D[b, A_idx(i, j + 1)] = t; D[A_idx(i, j + 1), b] = t
    return D


def honey_bonds(L):
    bs = []
    for j in range(L):
        for i in range(L):
            b = L * L + (j % L) * L + (i % L)
            bs.append((b, (j % L) * L + (i % L)))
            bs.append((b, (j % L) * L + ((i + 1) % L)))
            bs.append((b, ((j + 1) % L) * L + (i % L)))
    return bs


# ============================================================
# 1. 三角格 + 次近邻 t′ 扫描（覆盖文献比值）
# ============================================================
L = 9
tp_scan = {}
for ratio in (0.0, 0.16, 0.45, 1.0, 2.125, 3.54, 6.25):
    D = triangular_D(L, t=1.0, tp=ratio)
    Uq, Uc = UQQ_and_Uc(D, tri_bonds(L, include_tp=(ratio > 0)), L * L)
    tp_scan[f"t′/t={ratio}"] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值": round(Uq / Uc, 4)}
R["1_triangular_tp_scan"] = tp_scan
R["1_verdict"] = {
    "纯三角格 t′=0": "比值 0.37——格点几何值（硼烯代理）",
    "文献比值覆盖": "2H-TaS₂（t′/t=6.25，FLEX t₁/t₂=0.16）、2H-NbSe₂（t′/t=2.125）、1T-TaS₂ Smith（t′/t=3.54）——真实三角 CDW 材料次近邻都大，纯三角格 0.37 不是它们的正确代理",
}

# ============================================================
# 2. 数值级：文献参数直接代入
# ============================================================
# 1T-TaS₂ Smith（pre-CDW）：t₀=−0.1046、t₂=−0.3701 ⟹ |t₂|/|t₀|=3.54
D = triangular_D(L, t=0.1046, tp=0.3701)
Uq, Uc = UQQ_and_Uc(D, tri_bonds(L), L * L)
R["2_1T_TaS2_Smith"] = {"U_QQ(eV)": round(Uq, 3), "U_c(MF)(eV)": round(Uc, 3), "比值": round(Uq / Uc, 4),
                        "实验": "CDW ~550K（commensurate）——单带代理 vs 三轨道/平带机制的边界检验"}

# 2H-NbSe₂ Colli（单带 3NN）：t₁=5.6、t₂=11.9 meV（t₃ 忽略，3NN）
D = triangular_D(L, t=0.0056, tp=0.0119)
Uq, Uc = UQQ_and_Uc(D, tri_bonds(L), L * L)
R["2_2H_NbSe2_Colli"] = {"U_QQ(eV)": round(Uq, 4), "U_c(MF)(eV)": round(Uc, 4), "比值": round(Uq / Uc, 4),
                        "实验": "Tc≈7.2K + CDW 共存"}

# ============================================================
# 3. 磷烯：各向异性方格（t_y/t_x 扫描）
# ============================================================
def aniso_square_D(L, tx=1.0, ty=1.0):
    N = L * L
    D = np.zeros((N, N))

    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            q = idx(i + 1, j); D[p, q] = tx; D[q, p] = tx
            r = idx(i, j + 1); D[p, r] = ty; D[r, p] = ty
    return D


def aniso_bonds(L):
    bs = []
    for j in range(L):
        for i in range(L):
            p = (j % L) * L + (i % L)
            bs.append((p, (j % L) * L + ((i + 1) % L)))
            bs.append((p, ((j + 1) % L) * L + (i % L)))
    return bs


Lp = 12
aniso_scan = {}
for r in (1.0, 2.0, 3.0, 3.004):
    D = aniso_square_D(Lp, tx=1.0, ty=r)
    Uq, Uc = UQQ_and_Uc(D, aniso_bonds(Lp), Lp * Lp)
    aniso_scan[f"t_y/t_x={r}"] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值": round(Uq / Uc, 4)}
R["3_phosphorene_aniso"] = aniso_scan
R["3_verdict"] = {
    "磷烯 |t₂/t₁|=3.004": "各向异性方格的比值 vs 各向同性方格——各向异性对分档的影响（磷烯无 CDW/超导，实验同向待看）",
}

# ============================================================
# 4. Bi₂Se₃ SOC 代理：蜂窝 m/t=0.28
# ============================================================
Lh = 12
D = honeycomb_D(Lh, t=1.0, m=0.28)
Uq, Uc = UQQ_and_Uc(D, honey_bonds(Lh), Lh * Lh)
R["4_Bi2Se3_SOC_proxy"] = {"m/t=0.28 比值": round(Uq / Uc, 4),
                           "对比": "第五刀 m/t=0.1 比值 0.445、m/t=0 比值 0.49——强 SOC 代理点",
                           "实验": "Bi₂Se₃ 拓扑绝缘体、无 CDW（SOC 带隙 ⟹ 更稳，与硅烯锗烯同向）"}

report(R, "exp_material_triangular_cd")
