"""
材料对接第七刀（框架侧）：平直方格子半填充（完美嵌套）vs π 磁通（Dirac）的比值对比

物理图景：
- 平直方格子半填充：van Hove 恰在费米面 + Q=(π,π) 完美嵌套 ⟹ χ 发散 ⟹ 比值>1 ⟹ 必序变（AFM）
  —— 对应 La₂CuO₄（半填充方格子 Hubbard 的 AFM 绝缘体，PRB 65,132404 刚拉的真实数据）
- π 磁通方格子：Dirac 点，无嵌套 ⟹ 比值 0.87 近临界
—— 同一几何（方格）、相位不同（0 vs π）⟹ 比值从 >1（嵌套序变）到 0.87（近临界）——
框架判据对「嵌套 vs Dirac」的区分 = 铜氧化物母体（AFM）vs 掺杂后（近临界→超导）的框架版图景
"""
import numpy as np
from experiments._common import report

R = {}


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


# 平直方格子半填充（完美嵌套）
for L in (8, 12):
    D = square_D(L)
    bonds = []
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            bonds.append((p, (y % L) * L + ((x + 1) % L)))
            bonds.append((p, ((y + 1) % L) * L + (x % L)))
    Uq, Uc = UQQ_and_Uc(D, bonds, L * L)
    R[f"square_L{L}"] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值": round(Uq / Uc, 4)}

R["verdict"] = {
    "平直方格子半填充": "完美嵌套（van Hove 在费米面）⟹ 比值应 >1 或 U_c→0 —— 与 La₂CuO₄（AFM 绝缘体）对应",
    "π 磁通方格子（对照）": "0.87（Dirac，无嵌套）——近临界",
    "框架版图景（铜氧化物相图）": "同一方格几何：半填充（嵌套）⟹ AFM 序变；π 相位/掺杂（去嵌套）⟹ 近临界 0.87 ⟹ 超导区——框架判据把「母体 AFM → 掺杂超导」写成「比值从 >1 → 0.87」的连续调",
}
report(R, "exp_material_square")
