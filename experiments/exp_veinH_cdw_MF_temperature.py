"""
矿脉 H（2026-12-25 晚）：键通道 CDW 的 MF 温度 T_MF——墙 5a 涨落修正第一步

背景（矿脉 F 口径审计，B）：
  矿脉 F 的 T_MF = m_site/2 * t * 11604.5（m_site=1.678t 是 site 通道自洽间隙、t=0.4 eV 是
  铜氧化物的 t）——三连乘拼接。交叉检验（Nakayama 2021 PRB 104, L161112）：CsV3Sb5 的
  M 点鞍点带 CDW 能隙 max≈70 meV。若 t=0.4 eV，m_site 对应能隙 2*1.678*0.4=1.34 eV =
  实验的 19 倍——「t=0.4 eV」与 CDW 能隙标度冲突一个量级。
本矿脉的正事：
  ① 键通道（v_Q 图案）的有限温度 MF 相变温度 T_MF(t 单位)：Stoner 判据 1 = U_QQ*χ_vQ(T)，
     χ_vQ(T) = Σ_ab |M~_ab|^2 (f_a-f_b)/(ε_a-ε_b)（有限温 Lindhard，键空间 v_Q 投影）；
  ② 对照 site 通道口径 T_MF^site = m_site/1.76（BCS 严格）与 m_site/2（1.37 口径）；
  ③ 用实验 T_CDW=94K 反解物理 t：T_MF(t单位)*t*11604.5 = 94K/f  ⟹  t 的范围；
  ④ 给出「真实涨落压制 f」的候选区间（不再假设 1/41.4）。
"""
import numpy as np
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


def vQ_of_L(L):
    D = kagome_D(L)
    bonds = kagome_bonds(L)
    ev, U = np.linalg.eigh(D)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    nb = len(bonds)
    pairs = [(a, b) for a in np.where(occ)[0] for b in np.where(unocc)[0]]
    M = np.zeros((nb, len(pairs)))
    for bi, (i_, j_, bt) in enumerate(bonds):
        for pi, (a, b) in enumerate(pairs):
            M[bi, pi] = U[i_, a] * U[j_, b] + U[j_, a] * U[i_, b]
    den = np.array([ev[a] - ev[b] for a, b in pairs])
    K = 2.0 * (M @ (M.T / den[:, None]))
    w, V = np.linalg.eigh(K)
    vq = V[:, 0]
    for t in range(6):
        mask = np.array([bt == t for (_, _, bt) in bonds], dtype=bool)
        vq[mask] -= np.sum(vq[mask]) / np.sum(mask)
    vq /= np.linalg.norm(vq)
    return vq, -1.0 / w[0]


L = 8
D = kagome_D(L)
bonds = kagome_bonds(L)
ev, U = np.linalg.eigh(D)
vq, UQQ = vQ_of_L(L)
nb = len(bonds)

# M~_p = Σ_bi v_Q(bi)(U[i,a]U[j,b]+U[j,a]U[i,b])，p ∈ occ-unocc pairs（矿脉 A 的 K 口径）
occ_idx = np.where(ev < -1e-9)[0]
unocc_idx = np.where(ev > 1e-9)[0]
Mtilde = np.zeros((len(occ_idx), len(unocc_idx)))
for oi, a in enumerate(occ_idx):
    for ui, b in enumerate(unocc_idx):
        s = 0.0
        for bi, (i_, j_, bt) in enumerate(bonds):
            s += vq[bi] * (U[i_, a] * U[j_, b] + U[j_, a] * U[i_, b])
        Mtilde[oi, ui] = s
ea = ev[occ_idx][:, None]
eb = ev[unocc_idx][None, :]
de_pos = eb - ea                       # ε_b − ε_a > 0（occ→unocc 激发能）

def chi_vq(T):
    fa = 1.0 / (np.exp(np.clip(ea / max(T, 1e-12), -60, 60)) + 1.0)
    fb = 1.0 / (np.exp(np.clip(eb / max(T, 1e-12), -60, 60)) + 1.0)
    return np.sum(Mtilde ** 2 * (fa - fb) / de_pos)

# T=0 恒等式核对：χ_vQ(0) = Σ M~²/|Δε| 应精确 = 1/(2U_QQ)（因 U_QQ=−1/λ_Q 且 λ_Q=−2ΣM~²/|Δε|）
chi0 = np.sum(Mtilde ** 2 / de_pos)
R["0_identity"] = {
    "χ_vQ(T→0)": round(chi0, 6),
    "1/(2U_QQ)": round(0.5 / UQQ, 6),
    "恒等式核对（应精确相等）": round(chi0 - 0.5 / UQQ, 10),
    "读法": "χ_vQ(0)=1/(2U_QQ) 是 U_QQ=−1/λ_Q 口径的恒等式 ⟹ 2U_QQ·χ_vQ(0)=1 精确 ⟹ 键通道在理想 van Hove 点 T=0 恰好临界（MF 失稳只发生在 T=0⁺）",
}

# T 扫描（t 单位），Stoner 判据 2*U_QQ*χ(T)=1
Ts = np.geomspace(0.004, 3.0, 60)
chis = np.array([chi_vq(T) for T in Ts])
R["1_chi_T"] = {
    "U_QQ（键通道）": round(UQQ, 4),
    "χ_vQ(T) 扫描范围": f"{chis.min():.5f} ~ {chis.max():.5f}（T 从 3.0t 到 0.004t）",
    "χ_vQ(T=0.004t，最冷端）": round(float(chis[0]), 5),
    "2U_QQ·χ_vQ(最冷端)（应=1）": round(2 * UQQ * float(chis[0]), 5),
    "2U_QQ·χ_vQ(T=3t，最热端）": round(2 * UQQ * float(chis[-1]), 5),
    "χ(T) 单调性（T 增 ⟹ χ 降）": "是" if np.all(np.diff(chis) < 0) else "否（需查）",
}
# T_MF：2U_QQ·χ(T)=1。T=0 时 =1 精确（恒等式），T>0 时 <1（χ 单调降）⟹ T_MF=0⁺（解析结论，数值只验证单调性）
T_MF = 0.0

# site 通道对照
m_site = 1.678
R["2_TMF"] = {
    "键通道 T_MF（t 单位，Stoner 判据 2U_QQ·χ=1）": "0⁺（T=0 临界恒等式；T>0 时 2U_QQ·χ<1，χ 单调降——无有限温 MF 失稳）",
    "对照 site 通道 m_site/1.76（BCS 严格）": round(m_site / 1.76, 4),
    "对照 site 通道 m_site/2（1.37 口径）": round(m_site / 2.0, 4),
    "读法": "键通道 CDW 在理想 van Hove 点是 T=0 量子临界：MF 图像里没有 3894K 那种有限温度。矿脉 F 的 T_MF=3894K 是 site 通道量冒充键通道。有限 T_MF 只出现在偏离理想点（U_QQ 超临界/掺杂/能带变形）",
}

# 用实验 T_CDW=94K 反解物理 t（site 通道口径照旧，键通道 T_MF=0⁺ 无有限温失稳）
T_CDW = 94.0
t_to_K = 11604.5
R["3_t_inversion"] = {
    "键通道 T_MF": "0⁺（T=0 临界，无有限 MF 温度）——f=T_CDW/T_MF 对键通道无定义",
    "site 通道 m_site/1.76（BCS 严格）对应 T_MF(K，t=0.4eV)": round(m_site / 1.76 * 0.4 * t_to_K, 0),
    "site 通道 m_site/2（1.37 口径）对应 T_MF(K，t=0.4eV)": round(m_site / 2.0 * 0.4 * t_to_K, 0),
    "若 T_CDW=94K = site 通道 T_MF（f=1）⟹ t_phys(eV)": round(T_CDW / (m_site / 1.76 * t_to_K), 4),
    "实验能隙标度（70meV=2m_site*t ⟹ t≈21meV）下 site T_MF(K)": round(m_site / 1.76 * 0.0209 * t_to_K, 0),
    "该口径下 f = T_CDW/T_MF": round(T_CDW / (m_site / 1.76 * 0.0209 * t_to_K), 3),
}
# B 审计核心：m_site 能隙 vs 实验 CDW 能隙（Nakayama 2021 PRB 104, L161112）
R["3_gap_crosscheck"] = {
    "框架 m_site 对应能隙 2*m_site*t（t=0.4eV，meV）": round(2 * m_site * 0.4 * 1000, 0),
    "实验 CDW 能隙（M 鞍点带 max，meV）": 70,
    "比值（框架 t=0.4eV / 实验）": round(2 * m_site * 0.4 * 1000 / 70.0, 1),
    "用实验能隙反钉 t（meV）": round(70.0 / (2 * m_site), 1),
    "该 t 对应的带宽 6t（meV）": round(6 * 70.0 / (2 * m_site), 0),
    "读法": "t=0.4eV 给能隙 1.34eV=实验 19 倍；实验能隙反钉 t≈21meV 给带宽 125meV（太小）⟹ 两者矛盾 ⟹ 框架无量纲间隙 m_site=1.678t 本身比实验标度大 ~14-19 倍（理想 van Hove 模型过度间隙化）",
}

R["verdict"] = {
    "矿脉 H 状态": "键通道 MF 失稳判据 2U_QQ·χ_vQ(T)=1：T=0 时 =1 精确（恒等式）⟹ 键通道在理想 van Hove 点是 T=0 临界，MF 相变温度=0⁺，不存在 3894K 那种有限 MF 温度——矿脉 F 的 T_MF=3894K 是 site 通道量冒充键通道。有限 T_MF 只出现在偏离理想点（U_QQ 超临界）的物理",
    "判定标准": "χ_vQ(0)=1/(2U_QQ) 恒等式核对（0_identity）应精确到 1e-9；2U_QQ·χ_vQ(T) 若对任意 T>0 都 <1 且随 T 单调降 ⟹ T_MF=0⁺ 坐实",
}
report(R, "exp_veinH_cdw_MF_temperature")
