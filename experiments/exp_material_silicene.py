"""
材料对接第五刀：硅烯/锗烯（带隙蜂窝，SOC 交错质量）+ 硼烯（三角格完整判据）

硅烯/锗烯 = 屈曲蜂窝 ⟹ SOC 开 Dirac 能隙（交错质量 m）：
- 硅烯 m ≈ 1.5 meV（t≈1.6 eV ⟹ m/t ≈ 0.001）
- 锗烯 m ≈ 24 meV（t≈1.3 eV ⟹ m/t ≈ 0.018）
框架判据：m 扫描 → 比值 vs 能隙——预期：能隙打开 ⟹ χ 降 ⟹ U_c 升 ⟹ 比值降（更稳定）。
物理预言：SOC 带隙蜂窝材料比值略低于石墨烯 0.49（更稳的半金属/带隙态）。

硼烯 = 三角格（部分结构有各向异性）——跑完整判据（U_QQ、U_c、比值）。
"""
import numpy as np
from experiments._common import report

R = {}


def honeycomb_D(L, t=1.0, m=0.0):
    N = 2 * L * L
    D = np.zeros((N, N))
    def A_idx(i, j): return (j % L) * L + (i % L)
    def B_idx(i, j): return L * L + (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            a = A_idx(i, j); b = B_idx(i, j)
            D[a, a] = m; D[b, b] = -m          # 交错质量（SOC 带隙）
            D[b, a] = t; D[a, b] = t
            D[b, A_idx(i + 1, j)] = t; D[A_idx(i + 1, j), b] = t
            D[b, A_idx(i, j + 1)] = t; D[A_idx(i, j + 1), b] = t
    return D


def triangular_D(L, t=1.0):
    N = L * L
    D = np.zeros((N, N))
    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                q = idx(i + di, j + dj)
                D[p, q] = t; D[q, p] = t
    return D


def UQQ_and_Uc(D, nbonds, bonds, Ncells):
    N = D.shape[0]
    ev, U = np.linalg.eigh(D)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    levels = np.abs(ev[occ])
    chi = np.sum(1.0 / levels) / Ncells
    Uc = 2.0 / chi
    pair_idx = [(a, b_) for a in np.where(occ)[0] for b_ in np.where(unocc)[0]]
    M = np.zeros((nbonds, len(pair_idx)))
    for bi, (i_, j_) in enumerate(bonds):
        for pi, (a, b_) in enumerate(pair_idx):
            M[bi, pi] = U[i_, a] * U[j_, b_] + U[j_, a] * U[i_, b_]
    denom = np.array([ev[a] - ev[b_] for a, b_ in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    lam = np.linalg.eigvalsh(Kmat)[0]
    return -1.0 / lam, Uc


# ============================================================
# 1. 硅烯/锗烯：交错质量扫描
# ============================================================
L = 9
m_scan = {}
for m in (0.0, 0.001, 0.005, 0.018, 0.05, 0.1):
    D = honeycomb_D(L, t=1.0, m=m)
    # 键列表（3L² 最近邻）
    bonds = []
    for j in range(L):
        for i in range(L):
            b = L * L + (j % L) * L + (i % L)
            bonds.append((b, (j % L) * L + (i % L)))
            bonds.append((b, (j % L) * L + ((i + 1) % L)))
            bonds.append((b, ((j + 1) % L) * L + (i % L)))
    Uq, Uc = UQQ_and_Uc(D, len(bonds), bonds, L * L)
    m_scan[f"m/t={m}"] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值": round(Uq / Uc, 4)}

R["1_silicene_mass_scan"] = m_scan
R["1_silicene_verdict"] = {
    "硅烯 m/t≈0.001、锗烯 m/t≈0.018": "比值 ≈ 石墨烯 0.49（能隙太小，比值几乎不动）",
    "预期与结果": "能隙打开 ⟹ χ 降 ⟹ U_c 升 ⟹ 比值降（更稳定）——看 m 扫描是否单调",
    "物理预言": "SOC 带隙蜂窝材料（硅烯/锗烯）比值 ≈ 0.49 或略低——稳定半金属/小带隙态，不做 CDW/超导——与实验（硅烯无 CDW）同向",
}

# ============================================================
# 2. 硼烯（三角格）完整判据
# ============================================================
for Lb in (6, 9):
    D = triangular_D(Lb)
    N = Lb * Lb
    bonds = []
    for j in range(Lb):
        for i in range(Lb):
            p = (j % Lb) * Lb + (i % Lb)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                q = ((j + dj) % Lb) * Lb + ((i + di) % Lb)
                bonds.append((p, q))
    Uq, Uc = UQQ_and_Uc(D, len(bonds), bonds, Lb * Lb)
    R[f"2_borophene_L{Lb}"] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值": round(Uq / Uc, 4)}
R["2_borophene_verdict"] = {
    "三角格（硼烯代理）": "无平带、有 van Hove——比值预期介于蜂窝 0.49 与 π 磁通 0.87 之间或附近",
    "含义": "第三类格点（三角）的比值定位——补全三级分选的格点类覆盖",
}

R["summary"] = {
    "第五刀": "① 硅烯/锗烯（交错质量扫描）：SOC 带隙对比值的影响；② 硼烯（三角格）：第三类格点的比值定位",
    "下一步预期": "第六刀 = 魔角/Lieb 平带对照；第七刀 = 实验分档系统验证（需要更多真实数据，慢速）",
}
report(R, "exp_material_silicene")
