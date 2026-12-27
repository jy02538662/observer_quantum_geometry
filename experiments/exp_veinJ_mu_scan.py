"""
矿脉 J v2（2026-12-25 深夜）：部分隙化——μ 偏离扫描，双 L 核查（补矿脉 I 的 L 依赖欠账）

背景：矿脉 I 的「过临界 22% ⟹ T_MF=0.385t」是 L=8 单点结论；U_c=−1/λ_Q 随 L 变
（L=6: 3.12、L=8: 2.4884），U_QQ=3.03 在 L=6 口径下欠临界（T_MF=0）。本矿脉双 L 齐跑：
  ① site 通道间隙方程 1=(U_QQ/2)·χ_site(m,μ)（条件 U>U_c 才有解——v1 判定方向写反已修）；
  ② 键通道 T_MF(μ)：2U_QQ·χ_vQ(T,μ)=1（反插逻辑修正，照矿脉 I）；
  ③ 对照实验标度：m~35meV、T_CDW=94K、间隙/带宽比 0.047。
预判（第 9 条第 4 款）：m 降 12 倍需 μ~0.3-0.5t，届时 T_MF 先塌——预判半负。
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
            out += [(A(i, j), B(i, j), 0), (A(i, j), C(i, j), 1), (B(i, j), C(i, j), 2),
                    (A(i, j), B(i - 1, j), 3), (A(i, j), C(i, j - 1), 4), (B(i, j), C(i + 1, j - 1), 5)]
    return out


U_QQ = 3.03   # 1.37 内生 kagome U_QQ 口径（固定）

for L in (6, 8):
    D = kagome_D(L)
    bonds = kagome_bonds(L)
    ev, U0 = np.linalg.eigh(D)
    Ncells = L * L
    # v_Q 图案（μ=0 口径 RPA 失稳图案，μ 扫描时固定）
    occ0 = ev < -1e-9
    unocc0 = ev > 1e-9
    pairs0 = [(a, b) for a in np.where(occ0)[0] for b in np.where(unocc0)[0]]
    M = np.zeros((len(bonds), len(pairs0)))
    for bi, (i_, j_, bt) in enumerate(bonds):
        for pi, (a, b) in enumerate(pairs0):
            M[bi, pi] = U0[i_, a] * U0[j_, b] + U0[j_, a] * U0[i_, b]
    den = np.array([ev[a] - ev[b] for a, b in pairs0])
    K = 2.0 * (M @ (M.T / den[:, None]))
    w, V = np.linalg.eigh(K)
    vq = V[:, 0]
    for t in range(6):
        mask = np.array([bt == t for (_, _, bt) in bonds], dtype=bool)
        vq[mask] -= np.sum(vq[mask]) / np.sum(mask)
    vq /= np.linalg.norm(vq)
    Uc_L = -1.0 / w[0]

    rows = {}
    for mu in (0.0, 0.05, 0.1, 0.2, 0.3, 0.4):
        # site 通道间隙方程（矿脉 A 口径）：1 = (U/2)χ(m)，U>U_c 才有解
        lev0 = np.abs(ev[occ0] - mu)
        def chi_site(m):
            return float(np.sum(1.0 / np.sqrt(lev0 ** 2 + m ** 2)) / Ncells)
        m_sol = None
        if 0.5 * U_QQ * chi_site(1e-9) > 1.0:
            m_sol = float(brentq(lambda m: 1.0 - 0.5 * U_QQ * chi_site(m), 1e-9, 10.0))
        # 键通道 T_MF（μ 口径）
        occ = ev - mu < -1e-9
        unocc = ev - mu > 1e-9
        oi = np.where(occ)[0]
        ui = np.where(unocc)[0]
        Mt = np.zeros((len(oi), len(ui)))
        for p, a in enumerate(oi):
            for q_, b in enumerate(ui):
                s = 0.0
                for bi, (i_, j_, bt) in enumerate(bonds):
                    s += vq[bi] * (U0[i_, a] * U0[j_, b] + U0[j_, a] * U0[i_, b])
                Mt[p, q_] = s
        ea = ev[oi][:, None] - mu
        eb = ev[ui][None, :] - mu
        de = eb - ea
        def chi_vq(T):
            fa = 1.0 / (np.exp(np.clip(ea / max(T, 1e-12), -60, 60)) + 1.0)
            fb = 1.0 / (np.exp(np.clip(eb / max(T, 1e-12), -60, 60)) + 1.0)
            return float(np.sum(Mt ** 2 * (fa - fb) / de))
        chi0 = chi_vq(1e-9)
        T_MF = 0.0
        if 2.0 * U_QQ * chi0 > 1.0:
            Ts = np.geomspace(0.004, 3.0, 120)
            chis = np.array([chi_vq(T) for T in Ts])
            target = 1.0 / (2.0 * U_QQ)
            i = np.searchsorted(-chis, -target)
            i = min(max(i, 1), len(Ts) - 1)
            T_MF = float(np.interp(target, [chis[i], chis[i - 1]], [Ts[i], Ts[i - 1]]))
        rows[f"mu={mu}"] = {
            "m_site(μ)（t）": round(m_sol, 4) if m_sol is not None else "无解（欠临界，序变死）",
            "T_MF(μ)（t）": round(T_MF, 4),
            "2U·χ_vQ(0,μ)": round(2 * U_QQ * chi0, 3),
        }
    R[f"L={L}"] = {
        "U_c=−1/λ_Q": round(Uc_L, 3),
        "U_QQ vs U_c": f"过临界 {(U_QQ-Uc_L)/Uc_L*100:+.1f}%",
        "行": rows,
    }

R["ref"] = {
    "实验标度": "m≈35meV（70meV=2Δ）、T_CDW=94K、间隙/带宽比≈0.047",
    "预判（第 9 条第 4 款）": "m 降 12 倍需 μ~0.3-0.5t；届时 T_MF 先塌——预判半负",
    "读法": "双 L 对照：若 T_MF(μ=0) 与 m(μ) 的 L 依赖强 = 矿脉 I 的『过临界长出』是有限尺寸单点；若 m(μ) 在 T_MF 存活区间内降不到 0.14t = 过度间隙化根子不在掺杂",
}
R["verdict"] = {
    "矿脉 J v2 状态": "双 L μ 扫描：m(μ) 与 T_MF(μ) 的 L 依赖 + 竞争关系——补矿脉 I 的 L 欠账 + 检验预判",
    "判定标准": "① T_MF 对 L 敏感 = 矿脉 I 结论降级为有限尺寸值；② m(μ) 降不到实验标度或 T_MF 先塌 = 预判命中（防伪），下一刀换 M 型图案/多轨道",
}
report(R, "exp_veinJ_mu_scan")
