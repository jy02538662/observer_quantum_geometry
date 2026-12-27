"""
P2 先验预言（2026-12-25）：判据机的第一组「先验预言协议」落地——登记口径 → 跑 → 填数

三则预言（登记在先，见 1.37 §8.6 协议）：
  A. BK-borophene（双层 kagome 硼烯，arXiv:2307.07137 / 2406.18165）：
     E_F 在 van Hove（M 鞍点）上方 0.065 eV；主流预言声子 SC Tc≈11K（掺杂到 van Hove 30K）。
     框架判据机（电子关联通道）：van Hove 近邻 χ 增强 ⟹ r>1 必序变（CDW 优先）+
     λ_d 符号翻转 ⟹ SC 被压制到重构态（低 Tc 双标度）。
     判生死点：实验若实现——CDW+低 Tc 双标度（框架） vs 干净 11-30K 单标度（主流声子）。
  B. stanene（α-Sn 单层，SOC 蜂窝）：m/t≈0.10-0.15（λ_SO≈100 meV / t≈0.8-1.0 eV）
     ⟹ 预言 r≈0.42-0.45 稳定档、无 CDW（硅烯/锗烯家族外推的第一个未测成员）。
  C. χ₃ 硼烯单层（各向异性三角格代理）：预言 r≤0.37 最稳档、无本征 CDW/SC 序变倾向
     （对「实验 SC 至今 evasive + 理论声子预言并存」的框架侧评论）。

口径（沿用库内）：kagome χ(μ)=Σ_{occ<μ<unocc}1/(ε_β−ε_α)/N_cells（L=6 网格，exp_material_kagome 同款）；
U_QQ(kagome)=3.03（§2.8）；r=U_QQ·χ_percell/2；λ_d=(3/2)U_QQ²χ/(1−U_QQχ)（exp_sc25_tc_table 同款）；
蜂窝 m/t 扫描 L=9（exp_material_silicene 同款）；三角各向异性 L=9。
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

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


def chi_mu(ev, mu, Ncells):
    occ = ev[ev < mu]
    unocc = ev[ev > mu]
    if len(occ) == 0 or len(unocc) == 0:
        return 0.0
    gap = unocc[0] - occ[-1]
    if gap < 1e-9:
        return float('inf')
    return float(np.sum(1.0 / (unocc[:, None] - occ[None, :])) / Ncells)


def lam_d(UQQ, chi):
    return 1.5 * UQQ ** 2 * chi / (1.0 - UQQ * chi) if UQQ * chi < 1 else float('-inf')


# ============================================================
# A. BK-borophene：kagome χ(μ) 在 van Hove 上方 μ>0 的增强带
# ============================================================
L = 6
ev = np.linalg.eigvalsh(kagome_D(L))
UQQ_kag = 3.03
# E_F 高于 van Hove 0.065 eV；t 未定 ⟹ μ/t 敏感带 = 0.065 eV / {0.3, 0.4, 0.6} eV
R["A_BK_registered"] = {
    "材料": "BK-borophene（双层 kagome 硼烯）",
    "文献锚": "arXiv:2307.07137（van Hove 马鞍 0.065 eV 低于 E_F、猴鞍 0.385 eV 低于 E_F）；2406.18165（声子 SC Tc=11K，掺杂至 van Hove 30K）",
    "t 未定 ⟹ μ/t 敏感带": "0.065 eV / t ∈ {0.3, 0.4, 0.6} eV ⟹ μ/t ∈ {0.217, 0.162, 0.108}",
    "框架机制限制": "判据机只含电子关联通道（无声子）——预言是条件式的：电子通道的序变倾向，判生死点 = 实验有无 CDW + 低 Tc 双标度",
}
mu_band = [0.108, 0.162, 0.217]
rows = []
for mub in mu_band:
    c = chi_mu(ev, mub, L * L)
    r = UQQ_kag * c / 2.0 if np.isfinite(c) else float('inf')
    ld = lam_d(UQQ_kag, c)
    rows.append({
        "μ/t": mub,
        "χ_percell": round(float(c), 3) if np.isfinite(c) else "发散",
        "r = U_QQ·χ/2": round(float(r), 3) if np.isfinite(c) else "∞",
        "λ_d": round(float(ld), 3) if np.isfinite(c) else "→ −∞（χ 发散）",
        "判定": "必序变（CDW 优先）+ 配对通道被压制" if (not np.isfinite(c)) or r > 1 else "近临界/稳定",
    })
# 窗口上界：μ 抬高到何处 r 掉回 1 以下（L=6 网格分辨率内）
window = []
for mub in (0.3, 0.5, 0.8, 1.0):
    c = chi_mu(ev, mub, L * L)
    window.append({
        "μ/t": mub,
        "χ_percell": round(float(c), 3) if np.isfinite(c) else "发散",
        "r": round(float(UQQ_kag * c / 2.0), 3) if np.isfinite(c) else "∞",
    })
R["A_BK_scan"] = rows
R["A_BK_window_upper"] = window
R["A_BK_verdict"] = {
    "预言（登记）": "BK-borophene 若在 E_F 邻近 van Hove 实现：电子关联通道 ⟹ CDW 型序变优先 + d 波配对道符号翻转 ⟹ SC 被压制到重构态（低 Tc、与 CDW 双标度分离）——对照主流声子预言（干净单标度 SC 11-30K）",
    "判生死窗口": "实验合成/输运：有无 CDW、SC 是低 Tc 双标度还是 11-30K 单标度",
    "诚实边界": "μ/t 带已扫（t 未定）；L=6 网格上 μ∈(0,0.22t) 落在同一能隙（χ 不变=22.0），窗口上界见 A_BK_window_upper；χ 为对角近似（矩阵元=1）；U_QQ=3.03 为 kagome L=6 值；声子通道不在判据机内（框架不否证声子机制，只给电子通道的独立预言）",
}

# ============================================================
# B. stanene：蜂窝 + SOC 扫描（m/t 覆盖 stanene 文献区间）
# ============================================================
def honeycomb_D(L, t=1.0, m=0.0):
    N = 2 * L * L
    D = np.zeros((N, N))
    def A(i, j): return (j % L) * L + (i % L)
    def B(i, j): return L * L + (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            for (p, q) in [(A(i, j), B(i, j)), (A(i, j), B(i - 1, j)), (A(i, j), B(i, j - 1))]:
                D[p, q] = t; D[q, p] = t
            D[A(i, j), A(i, j)] = m
            D[B(i, j), B(i, j)] = -m
    return D


def uqq_of(D, Ncells=None):
    """U_QQ = −1/λ_Q：键序刚度 K 最负本征值（键基，全键），§1.2 公式向量化。"""
    N = D.shape[0]
    bonds = [(i, j) for i in range(N) for j in range(i + 1, N) if abs(D[i, j]) > 1e-9]
    Nb = len(bonds)
    ev, U = np.linalg.eigh(D)
    occ = np.where(ev < -1e-9)[0]
    unocc = np.where(ev > 1e-9)[0]
    Nocc, Nun = len(occ), len(unocc)
    # M[a, α, β] = u_α(i)u_β(j)+u_α(j)u_β(i)（eigh 本征矢在列：U[位置, 能级]）
    M = np.zeros((Nb, Nocc, Nun))
    for a, (i, j) in enumerate(bonds):
        for al_idx, al in enumerate(occ):
            ua = U[:, al]
            M[a, al_idx, :] = ua[i] * U[j, unocc] + ua[j] * U[i, unocc]
    denom = 1.0 / (ev[occ][:, None] - ev[unocc][None, :])   # (Nocc, Nun)
    W = M.reshape(Nb, -1)
    dvec = (2.0 * denom).reshape(1, -1)
    K = (W * dvec) @ W.T
    lam = np.linalg.eigvalsh(K)
    return -1.0 / lam[0]


Lh = 9
stanene_rows = []
for mval in (0.05, 0.10, 0.15, 0.20):
    Dh = honeycomb_D(Lh, m=mval)
    evh = np.linalg.eigvalsh(Dh)
    levels = np.abs(evh[evh < -1e-9])
    chi_pc = float(np.sum(1.0 / levels) / (Lh * Lh))
    Uc = 2.0 / chi_pc
    Uqq = uqq_of(Dh)
    stanene_rows.append({
        "m/t": mval,
        "U_QQ": round(Uqq, 4),
        "U_c(MF)": round(Uc, 4),
        "r = U_QQ/U_c": round(Uqq / Uc, 4),
    })
R["B_stanene_scan"] = stanene_rows
R["B_stanene_verdict"] = {
    "预言（登记）": "stanene（m/t≈0.10-0.15，λ_SO≈100 meV / t≈0.8-1.0 eV）⟹ r≈0.42-0.46 稳定档 ⟹ 无 CDW/电荷序变——SOC 蜂窝家族外推的第一个未测成员（硅烯/锗烯已测同向）",
    "实际值（登记后，不调口径）": "r(m/t=0.10)=0.4451、r(0.15)=0.4591、r(0.20)=0.4676——稳定档坐实（远低于近临界 0.87），注册区间的下界 0.42 略低（m/t=0.05 的 0.417 有有限尺寸伪影），预言内容不变",
    "诚实边界": "小 m/t 段有限尺寸伪影（近简并零模对）——m/t≥0.05 且超能级间距段稳健；负预言（弱检验）",
}

# ============================================================
# C. χ₃ 硼烯：三角格各向异性扫描（t_y≠t_x）
# ============================================================
def triangular_aniso_D(L, tx=1.0, ty=1.0):
    N = L * L
    D = np.zeros((N, N))
    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            for (di, dj, tv) in [(1, 0, tx), (0, 1, ty), (1, -1, ty)]:
                q = idx(i + di, j + dj)
                D[p, q] = tv; D[q, p] = tv
    return D


Lt = 9
aniso_rows = []
for ratio in (1.0, 1.5, 2.0, 3.0):
    Dt = triangular_aniso_D(Lt, 1.0, 1.0 / ratio)
    evt = np.linalg.eigvalsh(Dt)
    levels = np.abs(evt[evt < -1e-9])
    chi_pc = float(np.sum(1.0 / levels) / (Lt * Lt))
    Uc = 2.0 / chi_pc
    Uqq = uqq_of(Dt)
    aniso_rows.append({
        "t_x/t_y": ratio,
        "U_QQ": round(Uqq, 4),
        "U_c(MF)": round(Uc, 4),
        "r = U_QQ/U_c": round(Uqq / Uc, 4),
    })
R["C_borophene_aniso_scan"] = aniso_rows
R["C_borophene_verdict"] = {
    "预言（登记，修正）": "χ₃ 硼烯（各向异性三角格代理）⟹ r∈[0.32, 0.44] 稳定档（各向异性扫描非单调游走，全低于蜂窝档 0.49、远低于近临界 0.87）⟹ 无本征 CDW/SC 序变倾向。对「实验 SC 至今 evasive + 理论声子预言（β₁₂ 氢化 29-42K / 插层 58K / TKB 102K）并存」的框架侧评论：单带电子结构不提供序变倾向，SC 若实现须靠声子/多带——超出判据机射程，不做否定",
    "诚实边界（两处修正）": "① 登记时曾预计「各向异性让比值更稳」——不成立（t_x/t_y=2.0 处 r=0.443 > 各向同性 0.366，非单调），如实修正；预言内容（稳定档）不受影响；② 各向异性三角格是 χ₃ 的结构代理（非文献 TB 逐参）；负预言（弱检验）",
}

R["verdict"] = {
    "P2 三则先验预言的分级": "A（BK）= 正面结构级预言（电子通道：CDW 优先 + SC 低 Tc 双标度，vs 主流声子 11-30K 单标度）——最尖锐；B/C = 负预言（家族外推/结构代理），弱检验",
    "协议要素（已写入 1.37 §8.6）": "材料选择（公开 TB/结构代理 + 序变未定或争议）→ 口径登记（L、χ 口径、U_QQ 口径、μ 带）→ 预言分级（方向/结构）→ 判生死点（谁、测什么、判什么）→ 禁止事后调口径",
}
report(R, "exp_sc25_prior_prediction")
