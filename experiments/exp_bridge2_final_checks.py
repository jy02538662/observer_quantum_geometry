"""
收尾两件便宜事：
① U_QQ vs U_c(MF) 的热力学趋势（L=8/12/16）——3% 巧合是巧合还是结构；
② K 最负本征矢的图案识别（动量内容 + h/v 内容）——上轮开放旗。

N=8/12/16 π 磁通，零模排除。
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


def UQQ_and_Uc(L):
    N = L * L
    D0 = torus_D(L)
    def idx(x, y):
        return (y % L) * L + (x % L)
    ev, U = np.linalg.eigh(D0)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    levels = np.abs(ev[occ])
    chi = np.sum(1.0 / levels) / (L * L // 4)
    Uc = 2.0 / chi
    # K 全矩阵
    bonds = []
    for y in range(L):
        for x in range(L):
            bonds.append((idx(x, y), idx(x + 1, y), 'h', x, y))
            bonds.append((idx(x, y), idx(x, y + 1), 'v', x, y))
    pair_idx = [(a, b) for a in np.where(occ)[0] for b in np.where(unocc)[0]]
    M = np.zeros((len(bonds), len(pair_idx)))
    for bi, (i, j, tp, x, y) in enumerate(bonds):
        for pi, (a, b) in enumerate(pair_idx):
            M[bi, pi] = U[i, a] * U[j, b] + U[j, a] * U[i, b]
    denom = np.array([ev[a] - ev[b] for a, b in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    w, V = np.linalg.eigh(Kmat)
    lam = w[0]
    v_Q = V[:, 0]
    return -1.0 / lam, Uc, bonds, v_Q, w


results = {}
vQ_L8 = None
bonds_L8 = None
for L in (8, 12, 16):
    Uq, Uc, bonds, vQ, w = UQQ_and_Uc(L)
    results[L] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值 U_QQ/U_c": round(Uq / Uc, 4)}
    if L == 8:
        vQ_L8 = vQ
        bonds_L8 = bonds

R["1_thermo"] = results
R["1_verdict"] = {
    "判断": "比值随 L 的走势：→1 = 临界点上的自洽（结构）；→0 或偏离 = 巧合（有限尺寸伪影）。L=16 是热力学方向的第三点。",
}

# ============================================================
# ② K 最负本征矢的图案识别
# ============================================================
# 动量内容：v_Q 与 e^{ik·x} 图案的傅里叶重叠
overlaps = {}
for (kx, ky) in [(0, 0), (np.pi, 0), (0, np.pi), (np.pi, np.pi), (np.pi / 2, np.pi / 2), (np.pi, np.pi / 2)]:
    phases = np.array([np.exp(1j * (kx * x + ky * y)) for (_, _, tp, x, y) in bonds_L8])
    ov = abs(np.dot(vQ_L8, phases)) / np.linalg.norm(vQ_L8) / np.sqrt(len(bonds_L8))
    overlaps[f"k=({kx:.2f},{ky:.2f})"] = round(float(ov), 4)

# h/v 内容
h_mask = np.array([tp == 'h' for (_, _, tp, x, y) in bonds_L8])
v_mask = ~h_mask
h_content = np.sum(vQ_L8[h_mask] ** 2) / np.sum(vQ_L8 ** 2)
v_content = np.sum(vQ_L8[v_mask] ** 2) / np.sum(vQ_L8 ** 2)

R["2_pattern"] = {
    "动量重叠（归一化，1=完全匹配）": overlaps,
    "h/v 内容（h 占比）": round(float(h_content), 4),
    "判定": "最不稳通道的动量 + 方向结构——Peierls 通道的真实形状。",
}

R["final"] = {
    "① 3% 巧合的方向": "见比值随 L 走势",
    "② 图案": "见动量重叠",
}
report(R, "exp_bridge2_final_checks")
