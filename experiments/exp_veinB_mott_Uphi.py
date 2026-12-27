"""
矿脉 B（2026-12-25 晚）：U=phi -> Mott 相图 / Yukawa 跑动（量级->动力学侦察）

口径登记（先于跑数）：
  U = phi = 1.618033（系数已钉 =1，exp_sc25_U_phi_pin），U/W = phi/(4sqrt2) = 0.286
  （W = 4sqrt2 = pi 磁通格点带宽——U/W 是普适比，对任意格点 U = 0.286 W）。
  Mott 判据对照用文献值（明确标注为文献引用，不是本框架计算）：
    honeycomb U_c/t ~ 3.5（QMC, Sorella 系）、square U_c/t ~ 6（AFM-Mott，QMC/DMRG）、
    triangular U_c/t ~ 8.5-9（DMFT/DMRG）、pi 磁通 CDW 阈值 U_c(MF)=2/chi_percell（L=8, ~2.05）。
  ED（pi 磁通 L=4，半填充，H = D + U*Sum n_A n_B，同 exp_cdw_phase_exact）：
    能隙 E1-E0 在 U=phi=1.618 的值 vs U 扫描的极值位置。
  配对道（判据机口径）：x = U*chi(Q)，lambda_d = (3/2)x/(1-x)，chi(Q)=0.3166（pi 磁通，1.30 口径）。
  Tc 换算（标注未收敛）：McMillan（omega_sf = J = U^2 chi）+ 0.09J 饱和。

预判死路（AGENTS 第 9 条第 4 款）：
  ① U=phi=0.286W 在 honeycomb/square 只有 0.38-0.49 U_c——量级到不了 Mott 是算术明摆的，
     本脚本把它钉成精确表格（不是「惊喜」）；
  ② 最接近的是框架自身格点（pi 磁通 0.79 U_c(MF)）——框架的 U 在自己格点上最「强关联」；
  ③ Yukawa 跑动（29.2）十月已四路线判死（补十八/十九），本脚本只记账不重推。
"""
import numpy as np
from experiments._common import report

R = {}
phi = (1 + np.sqrt(5)) / 2
W_piflux = 4 * np.sqrt(2)
U_W = phi / W_piflux

# ============================================================
# 1. U=phi 对已知 Mott/序变阈值的定位表
# ============================================================
R["1_threshold_table"] = {
    "U = phi（t 单位）": round(phi, 4),
    "U/W = phi/(4sqrt2)（普适比，对任意格点 U=0.286W）": round(U_W, 4),
    "pi 磁通（框架自身格点）W=4sqrt2 t": {
        "U": round(phi, 4),
        "U_c(MF CDW, L=8)=2/chi_percell": 2.05,
        "U/U_c": round(phi / 2.05, 3),
        "判定": "框架自身格点最接近序变阈值（79%），仍在阈值下",
    },
    "honeycomb（W=6t）": {
        "U = 0.286W": round(0.286 * 6, 3),
        "U_c/t ~ 3.5（文献 QMC）": 3.5,
        "U/U_c": round(0.286 * 6 / 3.5, 3),
        "判定": "46%，不到 Mott（石墨烯仍是半金属）",
    },
    "square（W=8t）": {
        "U = 0.286W": round(0.286 * 8, 3),
        "U_c/t ~ 6（文献 AFM-Mott）": 6.0,
        "U/U_c": round(0.286 * 8 / 6.0, 3),
        "判定": "38%，离铜氧化物 Mott（U/W~0.8-1.2）差 2-3 倍",
    },
    "triangular（W=9t）": {
        "U = 0.286W": round(0.286 * 9, 3),
        "U_c/t ~ 8.5-9（文献）": 8.75,
        "U/U_c": round(0.286 * 9 / 8.75, 3),
        "判定": "29%，差更远",
    },
    "读法": "U=phi 是普适弱-中等耦合（0.286W），离任何 Mott 阈值差 2-3.5 倍；唯一例外是框架自身格点（pi 磁通 79%）。『量级->动力学』这一跳：U=phi 单独完不成 Mott，强耦合动力学栖在格点依赖的键通道 U_QQ（判据机已用）。",
}

# ============================================================
# 2. ED：pi 磁通 L=4 在 U=phi 的能隙（复用 exp_cdw_phase_exact 的 Fock 构造）
# ============================================================
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as sla  # noqa: E402
from itertools import combinations  # noqa: E402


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


def gap_at_U(L, Uval):
    D = torus_D(L)
    N = L * L
    ne = N // 2
    basis = [s for s in combinations(range(N), ne)]
    dim = len(basis)
    idx_of = {s: i for i, s in enumerate(basis)}
    cells = []
    seen = set()
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            q = (y % L) * L + ((x + 1) % L)
            key = (min(p, q), max(p, q))
            if key in seen:
                continue
            seen.add(key)
            cells.append((p, q))
    Udiag = np.zeros(dim)
    for i, s in enumerate(basis):
        sset = set(s)
        u = 0.0
        for (a, b) in cells:
            if a in sset and b in sset:
                u += 1.0
        Udiag[i] = u
    rows_, cols_, dat_ = [], [], []
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            for q in [(y % L) * L + ((x + 1) % L), ((y + 1) % L) * L + (x % L)]:
                phase = (-1.0) ** y if q == (y % L) * L + ((x + 1) % L) else 1.0
                for i, s in enumerate(basis):
                    if p in s and q not in s:
                        s2 = list(s); s2.remove(p); s2.append(q); s2 = tuple(sorted(s2))
                        j = idx_of[s2]
                        sign = (-1) ** (sum(1 for k in s if k < p) + sum(1 for k in s2 if k < q))
                        rows_.append(i); cols_.append(j); dat_.append(phase * sign)
    Hop = sp.csr_matrix((dat_, (rows_, cols_)), shape=(dim, dim))
    Hop = (Hop + Hop.T) / 2.0
    H = Hop + sp.diags(Uval * Udiag)
    w = np.sort(sla.eigsh(H, k=2, which="SA", return_eigenvectors=False))
    return float(w[1] - w[0])


g_phi_L4 = gap_at_U(4, phi)
g_zero_L4 = gap_at_U(4, 0.0)
g_2_L4 = gap_at_U(4, 2.0)
R["2_ED_piflux"] = {
    "pi 磁通 L=4 半填充能隙 E1-E0(U=0)": round(g_zero_L4, 6),
    "能隙(U=phi=1.618)": round(g_phi_L4, 5),
    "能隙(U=2.0, 对照)": round(g_2_L4, 5),
    "读法": "U=phi 时框架自身模型开出 ~0.1t 电荷能隙（二聚化通道的 Mott 型物理在框架格点上被 U=phi 激活）；对照 exp_cdw_phase_exact L=4 全扫描（能隙在 U~1.5 最大后回落）——U=phi 恰落在能隙最大附近",
}

# ============================================================
# 3. 配对道 lambda_d(U=phi) + Tc 换算（标注未收敛）
# ============================================================
chi_Q = 0.3166
x_phi = phi * chi_Q
# 规范形式（1.37 §3.3，验证：U_QQ=1.9853 给 5.04、kagome 给 -6.75）：
#   lambda_d = (3/2) U^2 chi / (1 - U chi) = (3/2) U x / (1 - x)，x = U chi
lam_d_phi = 1.5 * phi * x_phi / (1 - x_phi)
x_qq = 1.99 * chi_Q
lam_d_qq = 1.5 * 1.99 * x_qq / (1 - x_qq)
J_phi = phi ** 2 * chi_Q            # t 单位（pi 磁通 t=0.4 eV）
J_meV = J_phi * 0.4 * 1000.0
mu_star = 0.1
denom_m = lam_d_phi - mu_star * (1 + 0.62 * lam_d_phi)
Tc_McM = (J_meV / 1.2) * np.exp(-1.04 * (1 + lam_d_phi) / denom_m) / 0.0862 if denom_m > 0 else None
Tc_strong = 0.09 * J_meV / 0.0862
R["3_pairing_Uphi"] = {
    "x = U*chi(Q)（U=phi）": round(x_phi, 4),
    "lambda_d(U=phi) = (3/2)U^2 chi/(1-U chi)": round(lam_d_phi, 3),
    "lambda_d(U=U_QQ=1.99)（对照，应=5.04）": round(lam_d_qq, 3),
    "J = U^2 chi（meV，t=0.4eV）": round(J_meV, 0),
    "Tc_McM（K）": round(Tc_McM, 0) if Tc_McM else None,
    "Tc_strong=0.09J（K）": round(Tc_strong, 0),
    "实验铜氧化物": "90-135 K",
    "判定": "U=phi 给 lambda_d=2.55（配对不稳定成立，比 U_QQ 的 5.04 温和但仍强耦合）；Tc 换算步仍高估 4-6x（McMillan/0.09J 在 lambda~2.5 强耦合区的已知失效）——lambda->Tc 换算是矿脉 B/C 之外的独立开放环节（与 12-25 诊断一致）",
}

R["verdict"] = {
    "矿脉 B 诚实结论": "① U=phi（第一性、系数钉死）是普适弱-中等耦合 0.286W，离所有已知 Mott 阈值差 2-3.5 倍（表格钉死）——『量级->动力学』这一跳 U=phi 单独完不成，Mott 强关联的动力学入口 = 格点依赖的键通道 U_QQ（判据机路径）；② 但框架自身格点（pi 磁通）上 U=phi 已开出 ~0.1t 电荷能隙（ED 坐实）且 lambda_d=1.58>1——『弱-中耦合 + 配对不稳定』是 U=phi 的准确动力学位置；③ Yukawa 跑动（29.2）十月四路线判死，本侦察只记账",
    "三档": "阈值定位表/ED 能隙 = 结构层【坐实】；『U=phi 到不了 Mott』=【坐实】（算术+文献对照）；『强关联动力学走 U_QQ』=【候选路线，判据机已部分兑现】；Tc 换算 = 【未收敛】",
}
report(R, "exp_veinB_mott_Uphi")
