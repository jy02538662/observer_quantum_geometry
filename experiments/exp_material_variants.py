"""
材料对接第二推导：MgB₂ 硼层代理 + 应变石墨烯 + 平带趋势（纯计算，零联网）

1. MgB₂ 硼层代理：蜂窝 t=2 eV（σ 带带宽 ~6-7 eV 的单带代理）
2. 应变石墨烯：各向异性蜂窝 t₁=t₂=1、t₃=s（扫描 s=0.6~1.4）⟹ 比值 vs 应变
   ——框架「可调性判据」的材料版：应变怎么动 U 判据
3. 平带趋势：次近邻跳跃 t'（扫描 0~0.5t）⟹ 比值 vs t'
   ——平带 ⟹ 态密度发散 ⟹ χ 发散 ⟹ U_c(MF) 降 ⟹ 比值升（预期）
   ——解释 MA-TBG（平带，λ>1 远超临界）的框架侧方向
"""
import numpy as np
from experiments._common import report

R = {}


def honeycomb_D(L, t=1.0, t3=None, tprime=0.0):
    """蜂窝 D：t1=t2=t（A(i,j)—B(i,j)、A(i+1,j)—B(i,j)）、t3（A(i,j+1)—B(i,j)）、
    tprime = 次近邻（同子格，最近同子格距离 √3）"""
    N = 2 * L * L
    D = np.zeros((N, N))
    def A_idx(i, j):
        return (j % L) * L + (i % L)
    def B_idx(i, j):
        return L * L + (j % L) * L + (i % L)
    t3v = t if t3 is None else t3
    for j in range(L):
        for i in range(L):
            b = B_idx(i, j)
            D[b, A_idx(i, j)] = t; D[A_idx(i, j), b] = t
            D[b, A_idx(i + 1, j)] = t; D[A_idx(i + 1, j), b] = t
            D[b, A_idx(i, j + 1)] = t3v; D[A_idx(i, j + 1), b] = t3v
            if tprime != 0.0:
                # 次近邻：A(i,j)—A(i+1,j)、A(i,j)—A(i,j+1)、A(i+1,j)—A(i,j+1)（三角格）
                # 及 B 同构
                for (p, q) in [(A_idx, A_idx), (B_idx, B_idx)]:
                    i0 = p(i, j); i1 = q(i + 1, j); i2 = q(i, j + 1); i3 = q(i + 1, j + 1)
                    D[i0, i1] = tprime; D[i1, i0] = tprime
                    D[i0, i2] = tprime; D[i2, i0] = tprime
                    D[i1, i3] = tprime; D[i3, i1] = tprime
                    D[i2, i3] = tprime; D[i3, i2] = tprime
    return D


def UQQ_Uc(D, L):
    N = 2 * L * L
    ev, U = np.linalg.eigh(D)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    levels = np.abs(ev[occ])
    chi = np.sum(1.0 / levels) / (L * L)
    Uc = 2.0 / chi
    # 只算最近邻键通道（3L² 键，与判据定义一致）
    bonds = []
    for j in range(L):
        for i in range(L):
            b = L * L + (j % L) * L + (i % L)
            bonds.append((b, (j % L) * L + (i % L)))
            bonds.append((b, (j % L) * L + ((i + 1) % L)))
            bonds.append((b, ((j + 1) % L) * L + (i % L)))
    pair_idx = [(a, bb) for a in np.where(occ)[0] for bb in np.where(unocc)[0]]
    M = np.zeros((len(bonds), len(pair_idx)))
    for bi, (i_, j_) in enumerate(bonds):
        for pi, (a, b_) in enumerate(pair_idx):
            M[bi, pi] = U[i_, a] * U[j_, b_] + U[j_, a] * U[i_, b_]
    denom = np.array([ev[a] - ev[b_] for a, b_ in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    lam = np.linalg.eigvalsh(Kmat)[0]
    return -1.0 / lam, Uc


# ============================================================
# 1. MgB₂ 硼层代理（t=2 eV）
# ============================================================
for L in (9, 12):
    D = honeycomb_D(L, t=1.0)
    Uq, Uc = UQQ_Uc(D, L)
    R[f"1_MgB2_proxy_L{L}"] = {"U_QQ (t)": round(Uq, 4), "U_c(MF) (t)": round(Uc, 4), "比值": round(Uq / Uc, 4)}
R["1_MgB2_physical"] = {
    "MgB₂ σ 带 t ≈ 2 eV 代理": "U_QQ 和 U_c 乘 2 即 eV 数",
    "含义": "硼层代理的框架预言——与石墨烯同族（蜂窝），比值应接近 0.49（蜂窝普适）",
}

# ============================================================
# 2. 应变石墨烯（各向异性 t₃ 扫描）
# ============================================================
L = 9
strain = {}
for s in (0.6, 0.8, 1.0, 1.2, 1.4):
    D = honeycomb_D(L, t=1.0, t3=s)
    Uq, Uc = UQQ_Uc(D, L)
    strain[f"t₃/t={s}"] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值": round(Uq / Uc, 4)}
R["2_strain"] = strain
R["2_verdict"] = {
    "含义": "应变（t₃/t 变）怎么动 U 判据——框架「可调性判据」的材料版：比值/能隙随应变的变化方向 = 材料工程的判据输入。",
}

# ============================================================
# 3. 平带趋势（次近邻 t' 扫描）
# ============================================================
flatband = {}
for tp in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
    D = honeycomb_D(L, t=1.0, tprime=tp)
    Uq, Uc = UQQ_Uc(D, L)
    flatband[f"t'/t={tp}"] = {"U_QQ": round(Uq, 4), "U_c(MF)": round(Uc, 4), "比值": round(Uq / Uc, 4)}
R["3_flatband"] = flatband
R["3_verdict"] = {
    "预期": "平带（t' 增大 ⟹ 能带变平/态密度涨）⟹ χ_percell 升 ⟹ U_c(MF) 降 ⟹ 比值升——解释 MA-TBG（平带 λ>1 远超临界）的框架侧方向",
}

R["summary"] = {
    "三件事": "① MgB₂ 硼层代理（t=2 eV 蜂窝）；② 应变扫描（可调性判据方向）；③ 平带趋势（MA-TBG 反例的框架侧解释方向）",
    "全部零联网": True,
}
report(R, "exp_material_variants")
