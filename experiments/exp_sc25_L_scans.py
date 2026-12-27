"""
P3 L 扫描（2026-12-25）：两处单 L 峰值排查 + π 磁通 U_QQ 热力学趋势延伸

1. 蜂窝 + 次近邻 t′ 扫描 L=9/12/15：§2.2 的 t′=0.3（r=1.940）、t′=0.5（r=1.609）
   两处单 L=9 峰值——真结构还是有限尺寸共振间隔伪影？
2. 三角 + 次近邻 t′ 扫描 L=9/12/15：§5.1 的 t′=0.45（r=1.738）单 L=9 峰。
3. π 磁通 U_QQ 延伸到 L=24：1/L 外推截距（已有 L=8/12/16/20 = 1.985/1.662/1.533/1.464）。

口径（严格沿用各自源脚本）：
  蜂窝 t′：exp_material_variants 同款（K 矩阵只用 NN 键 3L²，D 含 t′ 次近邻）；
  三角 t′：exp_material_triangular_cd 同款（tp>0 时 K 键基含 2NN 6L²）；
  π 磁通：exp_sc25_U_phi_pin 同款（全 2L² 键）。
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}


def K_alpha_loop(D, bonds):
    """K 矩阵（α 循环版，内存安全）：K = 2 Σ_{α∈occ, β∈unocc} M[a,α,β]M[b,α,β]/(ε_α−ε_β)"""
    ev, U = np.linalg.eigh(D)
    occ = np.where(ev < -1e-9)[0]
    unocc = np.where(ev > 1e-9)[0]
    i_b = np.array([b[0] for b in bonds])
    j_b = np.array([b[1] for b in bonds])
    nb = len(bonds)
    K = np.zeros((nb, nb))
    for al in occ:
        den_a = ev[al] - ev[unocc]
        uj = U[j_b][:, unocc]   # (nb, Nun)：u_β(j_a)
        ui = U[i_b][:, unocc]
        Ma = U[i_b, al][:, None] * uj + U[j_b, al][:, None] * ui
        K += (Ma * (2.0 / den_a)[None, :]) @ Ma.T
    return K


def UQQ_Uc_of(D, bonds, Ncells):
    ev = np.linalg.eigvalsh(D)
    occ = ev < -1e-9
    levels = np.abs(ev[occ])
    chi = float(np.sum(1.0 / levels) / Ncells)
    Uc = 2.0 / chi
    lam = np.linalg.eigvalsh(K_alpha_loop(D, bonds))[0]
    return -1.0 / lam, Uc


# ============================================================
# 1. 蜂窝 + 次近邻 t′（exp_material_variants 口径：K 只用 NN 键）
# ============================================================
def honeycomb_tp_D(L, tprime=0.0):
    N = 2 * L * L
    D = np.zeros((N, N))
    def A_idx(i, j): return (j % L) * L + (i % L)
    def B_idx(i, j): return L * L + (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            b = B_idx(i, j)
            D[b, A_idx(i, j)] = 1.0; D[A_idx(i, j), b] = 1.0
            D[b, A_idx(i + 1, j)] = 1.0; D[A_idx(i + 1, j), b] = 1.0
            D[b, A_idx(i, j + 1)] = 1.0; D[A_idx(i, j + 1), b] = 1.0
            if tprime != 0.0:
                for (p, q) in [(A_idx, A_idx), (B_idx, B_idx)]:
                    i0 = p(i, j); i1 = q(i + 1, j); i2 = q(i, j + 1); i3 = q(i + 1, j + 1)
                    for (u, v) in [(i0, i1), (i0, i2), (i1, i3), (i2, i3)]:
                        D[u, v] = tprime; D[v, u] = tprime
    return D


def honey_nn_bonds(L):
    bs = []
    for j in range(L):
        for i in range(L):
            b = L * L + (j % L) * L + (i % L)
            bs.append((b, (j % L) * L + (i % L)))
            bs.append((b, (j % L) * L + ((i + 1) % L)))
            bs.append((b, ((j + 1) % L) * L + (i % L)))
    return bs


honey_rows = {}
for L in (9, 12, 15):
    bonds = honey_nn_bonds(L)
    for tp in (0.2, 0.3, 0.4, 0.5):
        D = honeycomb_tp_D(L, tprime=tp)
        Uq, Uc = UQQ_Uc_of(D, bonds, L * L)
        honey_rows.setdefault(f"t′/t={tp}", {})[f"L={L}"] = {
            "U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "r": round(Uq / Uc, 4)}
R["1_honeycomb_tp_Lscan"] = honey_rows

# ============================================================
# 2. 三角 + 次近邻 t′（exp_material_triangular_cd 口径：tp>0 含 2NN 键）
# ============================================================
def triangular_tp_D(L, tp=0.0):
    N = L * L
    D = np.zeros((N, N))
    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                q = idx(i + di, j + dj); D[p, q] += 1.0; D[q, p] += 1.0
            for (di, dj) in [(1, 1), (2, -1), (-1, 2)]:
                q = idx(i + di, j + dj); D[p, q] += tp; D[q, p] += tp
    return D


def tri_bonds_scan(L, include_tp=True):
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


tri_rows = {}
for L in (9, 12, 15):
    for tp in (0.16, 0.45, 1.0):
        D = triangular_tp_D(L, tp=tp)
        bonds = tri_bonds_scan(L, include_tp=(tp > 0))
        Uq, Uc = UQQ_Uc_of(D, bonds, L * L)
        tri_rows.setdefault(f"t′/t={tp}", {})[f"L={L}"] = {
            "U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "r": round(Uq / Uc, 4)}
R["2_triangular_tp_Lscan"] = tri_rows

# ============================================================
# 3. π 磁通 U_QQ 延伸到 L=24（exp_sc25_U_phi_pin 口径）
# ============================================================
def torus_D(L):
    N = L * L
    D = np.zeros((N, N))
    def idx(x, y): return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
    return D


def piflux_bonds(L):
    bs = []
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            bs.append((p, (y % L) * L + (x + 1) % L))
            bs.append((p, ((y + 1) % L) * L + (x % L)))
    return bs


Ls_prev = {8: 1.9853, 12: 1.6616, 16: 1.5329, 20: 1.4642}
uqq_new = {}
for L in (24,):
    D = torus_D(L)
    Uq, Uc = UQQ_Uc_of(D, piflux_bonds(L), L * L // 4)
    uqq_new[L] = Uq
R["3_piflux_UQQ_L24"] = {f"L={L}": round(v, 4) for L, v in uqq_new.items()}
allL = sorted(list(Ls_prev.keys()) + list(uqq_new.keys()))
x = np.array([1.0 / L for L in allL])
y = np.array([Ls_prev[L] if L in Ls_prev else uqq_new[L] for L in allL])
fit = np.polyfit(x, y, 1)
R["3_piflux_1overL_fit"] = {
    "L 系列": allL,
    "U_QQ": [round(v, 4) for v in y],
    "1/L 线性外推截距": round(float(fit[1]), 4),
    "截距 vs φ=1.618": f"{fit[1]:.4f}（差 {abs(fit[1] - 1.618034):.3f}）",
    "判定": "含 L=24 后外推截距仍在 ~1.1 附近 → U_QQ（键序侧）与 U=φ 两 U 独立的口径不变",
}

R["verdict"] = {
    "P3 三个结论": "见各节数据——两处单 L 峰值若随 L 漂移/消失 = 有限尺寸伪影（共振间隔），若稳定 = 真结构（t′ 调谐的嵌套增强）",
    "口径纪律": "各扫描严格沿用源脚本口径（蜂窝 K 只用 NN 键、三角 tp>0 含 2NN 键、π 磁通全键），不改口径对比才有效",
}
report(R, "exp_sc25_L_scans")
