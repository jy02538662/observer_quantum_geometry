"""
矿脉 K（2026-12-26）：M 型图案（2×2 tri-hexagonal）部分隙化——过度间隙化的根子在图案不在掺杂

背景（矿脉 J 判负）：
  m(μ) 降不动（μ=0.4 只降 24%，间隙/带宽比 0.22 vs 实验 0.047 差 4.7 倍）——
  「过度间隙化」的根子不在掺杂，在图案（K 类全隙化 vs 实验 M 型 2×2 部分隙化）。
本矿脉的正事：
  ① 从 K 矩阵的 M 点动量块提取 M 型键图案 v_Q^M（不玩具化：图案从 K 出，复用矿脉 A B4 的 Kq 分块）；
  ② 对照 K 型图案（K 最负本征矢）与 M 型图案（M 动量块最负本征矢）的隙化结构：
     H(Δ)=D+Δ·T_v，扫 Δ 看 van Hove 鞍点态的谱隙 + 残余无隙态（口袋）——K 型全隙化 vs M 型部分隙化？
  ③ 自洽间隙（键通道，δt≥-t 物理约束截断 Peierls 无界跑）+ 间隙/带宽比对照 0.047；
  ④ 键通道 T_MF（Stoner 判据 2U_QQ·χ_vQ(T)=1，M 型图案的矩阵元，对照 K 型 T=0 恒等式）。

口径登记（先于计算，不改）：
  L=6 主跑 + L=8 双 L 核查；t=1（t 标度后文用实验能隙反钉）；
  M 点 = {(3,0),(0,3),(3,3)}（L=6 网格 q=2πm/L，m=3 ⟹ q=π ⟹ M 点，三 M 由 C3 简并）；
  K 型 v_Q = K 全矩阵最负本征矢（矿脉 A 口径）；M 型 v_Q^M = Kq(M 点) 最负本征矢重建实空间；
  谱隙 = H(Δ) 在 van Hove 填充（occ=ε<-1e-9, unocc=ε>1e-9）下 unocc.min - occ.max；
  残余口袋 = |ε|<1e-6 的态数（鞍点/平带是否被隙开）。

预判死路（AGENTS 第 9 条第 4 款）：
  - M 型 κ(M)=-0.2819 vs K 型 κ(K)=-0.3205（弱 12%）——M 型在二次层本就弱，
    用 U_QQ(K 型值) 时 M 型 T=0 未必临界（2U_QQ·χ_M(0)=2U_QQ·(−λ_M/2)≈0.88<1），
    先如实算，看 M 型是否在 T=0 也序不动（这本身是重要信息：M 型靠四阶项选，不靠二次项）；
  - 若 M 型对鞍点态留口袋（残余无隙态）⟹ 部分隙化坐实，间隙/带宽比有望压向 0.047；
  - 若 M 型在纯近邻 TB 里仍全隙化 ⟹ 过度间隙化的根子还要往模型外找（多轨道/次近邻），提前说。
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


def kagome_bonds(L):
    def A(i, j): return (j % L) * L + (i % L)
    def B(i, j): return L * L + (j % L) * L + (i % L)
    def C(i, j): return 2 * L * L + (j % L) * L + (i % L)
    out = []
    for j in range(L):
        for i in range(L):
            out += [(A(i, j), B(i, j), 0, i, j), (A(i, j), C(i, j), 1, i, j), (B(i, j), C(i, j), 2, i, j),
                    (A(i, j), B(i - 1, j), 3, i, j), (A(i, j), C(i, j - 1), 4, i, j), (B(i, j), C(i + 1, j - 1), 5, i, j)]
    return out


def Kmat_and_eig(D, bonds, occ, unocc):
    nb = len(bonds)
    ev, U = np.linalg.eigh(D)
    pairs = [(a, b) for a in np.where(occ)[0] for b in np.where(unocc)[0]]
    M = np.zeros((nb, len(pairs)))
    for bi, (i_, j_, *_rest) in enumerate(bonds):
        for pi, (a, b) in enumerate(pairs):
            M[bi, pi] = U[i_, a] * U[j_, b] + U[j_, a] * U[i_, b]
    den = np.array([ev[a] - ev[b] for a, b in pairs])
    Kmat = 2.0 * (M @ (M.T / den[:, None]))
    return Kmat, ev, U


def q0_project(v, bonds):
    vp = v.copy()
    for t in range(6):
        mask = np.array([bt == t for (_, _, bt, _, _) in bonds], dtype=bool)
        vp[mask] -= np.sum(vp[mask]) / np.sum(mask)
    n = np.linalg.norm(vp)
    return vp / n if n > 1e-12 else vp


def Mtype_pattern(Kmat, bonds, L, q):
    """q=(m,n) 动量网格指标；返回实空间 M 型图案 v_Q^M + 该块最负本征值 kappa(q)。"""
    qx, qy = 2.0 * np.pi * q[0] / L, 2.0 * np.pi * q[1] / L
    nb = len(bonds)
    Bq = np.zeros((nb, 6), dtype=complex)
    for bi, (i_, j_, bt, cx, cy) in enumerate(bonds):
        Bq[bi, bt] = np.exp(1j * (qx * cx + qy * cy))
    Bq /= np.sqrt(L * L)
    Kq = Bq.conj().T @ Kmat @ Bq
    w, V = np.linalg.eigh(Kq)
    amp = V[:, 0]                      # 6 分量键型振幅（最负）
    vM = np.real(Bq @ amp)             # q=M 时 Bq 为实，图案为实
    vM = q0_project(vM, bonds)         # 去 q=0 trivial 分量 + 归一
    return vM, w[0]


def T_of_v(v, bonds, N):
    T = np.zeros((N, N))
    for bi, (i_, j_, *_rest) in enumerate(bonds):
        T[i_, j_] += v[bi]
        T[j_, i_] += v[bi]
    return T


def gap_structure(D, Tv, delta):
    ev = np.linalg.eigvalsh(D + delta * Tv)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    if occ.any() and unocc.any():
        gap = float(ev[unocc].min() - ev[occ].max())
    else:
        gap = None
    n_zero = int(np.sum(np.abs(ev) < 1e-6))
    return gap, n_zero, ev


def run_L(L, UQQ_fixed):
    D = kagome_D(L)
    bonds = kagome_bonds(L)
    N = D.shape[0]
    Ncells = L * L
    ev0 = np.linalg.eigvalsh(D)
    occ0 = ev0 < -1e-9
    unocc0 = ev0 > 1e-9

    Kmat, ev, U = Kmat_and_eig(D, bonds, occ0, unocc0)
    w_all = np.linalg.eigvalsh(Kmat)
    lam_K = w_all[0]
    # K 型图案（全矩阵最负本征矢，矿脉 A 口径）
    _, V_all = np.linalg.eigh(Kmat)
    vK = q0_project(V_all[:, 0], bonds)
    UQQ_K = -1.0 / lam_K

    out = {
        "L": L,
        "lambda_K": round(float(lam_K), 6),
        "U_QQ(K型)": round(float(UQQ_K), 4),
        "kappa(M) 三 M 点": {},
    }
    # 三 M 点动量块
    Ms = [(L // 2, 0), (0, L // 2), (L // 2, L // 2)]
    vMs = {}
    kappas = {}
    for q in Ms:
        vM, kap = Mtype_pattern(Kmat, bonds, L, q)
        vMs[q] = vM
        kappas[q] = float(kap)
        out["kappa(M) 三 M 点"][str(q)] = round(float(kap), 6)

    # 选 M1=(L//2,0) 作主 M 型图案（三 M 由 C3 简并，取一个）
    vM = vMs[Ms[0]]

    # 隙化结构扫描
    deltas = [0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5]
    gapsK, gapsM, pocketsK, pocketsM = [], [], [], []
    for d in deltas:
        gk, pk, _ = gap_structure(D, T_of_v(vK, bonds, N), d)
        gm, pm, _ = gap_structure(D, T_of_v(vM, bonds, N), d)
        gapsK.append(gk); pocketsK.append(pk)
        gapsM.append(gm); pocketsM.append(pm)
    out["隙化结构"] = {
        "Δ 扫描": deltas,
        "K 型谱隙(Δ)": [None if g is None else round(g, 4) for g in gapsK],
        "K 型残余口袋态数": pocketsK,
        "M 型谱隙(Δ)": [None if g is None else round(g, 4) for g in gapsM],
        "M 型残余口袋态数": pocketsM,
        "读法": "K 型全隙化(口袋=0 且谱隙>0) vs M 型部分隙化(口袋>0 或谱隙更小)是过度间隙化的图案根源",
    }

    # 自洽间隙（键通道，δt≥-t 约束）：F(Δ)=Σ_occ ε − Δ²/(2U_QQ)，扫到 δt≥-t 边界
    # 键调制幅度上界 = 最小 t（δt≥−t ⟹ Δ·v_M ≤ t ⟹ Δ_max = t / max|v_M|）
    vmax = np.max(np.abs(vM))
    delta_max = 1.0 / vmax if vmax > 0 else 8.0
    dgrid = np.linspace(0.0, delta_max, 200)
    def F_of(d, v):
        evd = np.linalg.eigvalsh(D + d * T_of_v(v, bonds, N))
        return float(np.sum(evd[evd < -1e-9])) - d * d / (2.0 * UQQ_K)
    FvK = np.array([F_of(d, vK) for d in dgrid])
    FvM = np.array([F_of(d, vM) for d in dgrid])
    iK = int(np.argmin(FvK)); iM = int(np.argmin(FvM))
    out["自洽间隙"] = {
        "δt≥-t 约束 Δ_max(=t/max|v|)": round(float(delta_max), 3),
        "K 型 Δ*（F 极小）": round(float(dgrid[iK]), 3),
        "M 型 Δ*（F 极小）": round(float(dgrid[iM]), 3),
        "K 型 F(Δ*)": round(float(FvK[iK]), 4),
        "M 型 F(Δ*)": round(float(FvM[iM]), 4),
        "K 型谱隙@Δ*": round(float(gapsK[np.argmin(np.abs(np.array(deltas)-dgrid[iK]))]), 4) if iK < len(deltas) else None,
        "M 型谱隙@Δ*": round(float(gapsM[np.argmin(np.abs(np.array(deltas)-dgrid[iM]))]), 4) if iM < len(deltas) else None,
    }

    # 键通道 T_MF（M 型 vs K 型）：Stoner 2U_QQ·χ_v(T)=1
    def chi_vq_T(v, T):
        oi = np.where(occ0)[0]; ui = np.where(unocc0)[0]
        Mt = np.zeros((len(oi), len(ui)))
        for p, a in enumerate(oi):
            for q_, b in enumerate(ui):
                s = 0.0
                for bi, (i_, j_, *_rest) in enumerate(bonds):
                    s += v[bi] * (U[i_, a] * U[j_, b] + U[j_, a] * U[i_, b])
                Mt[p, q_] = s
        ea = ev0[oi][:, None]; eb = ev0[ui][None, :]
        de = eb - ea
        fa = 1.0 / (np.exp(np.clip(ea / max(T, 1e-12), -60, 60)) + 1.0)
        fb = 1.0 / (np.exp(np.clip(eb / max(T, 1e-12), -60, 60)) + 1.0)
        return float(np.sum(Mt ** 2 * (fa - fb) / de))

    tm_out = {}
    for name, v in [("K型", vK), ("M型", vM)]:
        chi0 = chi_vq_T(v, 1e-9)
        crit = 2.0 * UQQ_K * chi0
        TMF = 0.0
        if crit > 1.0:
            Ts = np.geomspace(0.004, 3.0, 120)
            chis = np.array([chi_vq_T(v, T) for T in Ts])
            target = 1.0 / (2.0 * UQQ_K)
            i = np.searchsorted(-chis, -target)
            i = min(max(i, 1), len(Ts) - 1)
            TMF = float(np.interp(target, [chis[i], chis[i - 1]], [Ts[i], Ts[i - 1]]))
        tm_out[name] = {
            "2U_QQ·χ_vQ(0)（=1 为 T=0 临界）": round(crit, 4),
            "T_MF（t 单位，>0 才有有限温失稳）": round(TMF, 4),
        }
    out["键通道 T_MF"] = {
        **tm_out,
        "读法": "K 型 2U·χ(0)=1 精确(T=0 临界恒等式)；M 型 κ 弱 12% ⟹ 2U·χ_M(0)≈0.88<1 ⟹ M 型在 U_QQ(K型值) 下 T=0 也序不动——M 型靠四阶(Landau)项选，不靠二次项",
    }
    return out


for L in (6, 8):
    R[f"L={L}"] = run_L(L, None)

R["ref"] = {
    "实验标度": "m≈35meV（70meV=2Δ）、T_CDW=94K、间隙/带宽比≈0.047",
    "预判": "M 型部分隙化 ⟹ 间隙/带宽比压向 0.047；若 M 型仍全隙化 ⟹ 根子要往多轨道/次近邻找",
}
R["verdict"] = {
    "矿脉 K 状态": "M 型图案（M 动量块最负本征矢）的隙化结构 vs K 型——检验「部分隙化」假说 + 自洽间隙 + 键通道 T_MF",
    "判定标准": "① M 型对鞍点态留口袋（残余无隙态）⟹ 部分隙化坐实；② 间隙/带宽比是否压向 0.047；③ M 型 T=0 是否序不动（2U·χ<1）",
}
report(R, "exp_veinK_Mpattern_partial_gap")
