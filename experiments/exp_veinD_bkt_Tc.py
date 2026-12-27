"""
矿脉 D（2026-12-25 晚续）：BKT 刚度路试推 Tc——AV3Sb5 重构态 J_s(Delta) -> Tc = (pi/2)J_s

口径登记（先于跑数）：
  模型：kagome L=6，mu=0（van Hove），重构态 H(Delta)=D+Delta*T_vQ
        （T_vQ = 矿脉 A 的 K 类键图案、q=0 投影掉、归一化）。
  残剩载流子 n_s(Delta) = #{|eps_n(Delta)|<omega_c}/Ncells，omega_c in {0.1,0.3}t
        （配对窗口尺度 = J=U^2*chi ~ 0.8t 的保守子集，双口径报告不挑选）。
  速度 V_x = i*[H(Delta), X]，X = Cartesian x 坐标（torus 边界差即电流切口）；
  v2_n = <n|V_x^2|n>（V_x 实反对称，对角元恒 0，用二阶矩）。
  刚度 J_s(Delta) = (1/(4 Ncells)) * Sum_{|eps|<omega_c} v2_n（Drude 权重型 FS 求和，单位 t）。
  Tc(Delta) = (pi/2) * J_s(Delta)（BKT 普适跳变 J_s(Tc)=2Tc/pi；T=0 刚度 = MF 上界，
        涨落压制比照 CDW 的 39x 标注）。t=0.4eV => 1t = 4642K。
  配对窗口并排：lambda_d(Delta)（键通道，(3/2)U_QQ*x/(1-x)，x=U_QQ*chi_vQ(Delta)）
        ——SC 窗口 = lambda_d>0 与 J_s>0 的交集。
  对照：实验 AV3Sb5 SC 1-4K / CDW 75-105K。

预判死路（AGENTS 第 9 条第 4 款）：
  ① lambda_d 翻正在深重构态（矿脉 A），n_s 可能已 -> 0，交集可能为空；
  ② J_s(0) 是 MF 上界（CDW T_ord 高估 39x 同款）——Tc 几百 K 不意外，报数值+标注。
"""
import numpy as np
from experiments._common import report

R = {}
L = 6
Ncells = L * L
t_ev = 0.4
t_to_K = 4642.0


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
    bonds = []
    for j in range(L):
        for i in range(L):
            bonds.append((A(i, j), B(i, j), 0, i, j))
            bonds.append((A(i, j), C(i, j), 1, i, j))
            bonds.append((B(i, j), C(i, j), 2, i, j))
            bonds.append((A(i, j), B(i - 1, j), 3, i, j))
            bonds.append((A(i, j), C(i, j - 1), 4, i, j))
            bonds.append((B(i, j), C(i + 1, j - 1), 5, i, j))
    return bonds


def K_matrix_vQ(D, bonds, occ, unocc):
    nb = len(bonds)
    ev, U = np.linalg.eigh(D)
    pair_idx = [(a, b_) for a in np.where(occ)[0] for b_ in np.where(unocc)[0]]
    M = np.zeros((nb, len(pair_idx)))
    for bi, (i_, j_, *_rest) in enumerate(bonds):
        for pi, (a, b_) in enumerate(pair_idx):
            M[bi, pi] = U[i_, a] * U[j_, b_] + U[j_, a] * U[i_, b_]
    denom = np.array([ev[a] - ev[b_] for a, b_ in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    w, V = np.linalg.eigh(Kmat)
    v_Q = V[:, 0]
    UQQ = -1.0 / w[0]
    # q=0 分量投影掉（t 重整化 trivial 方向）
    vp = v_Q.copy()
    for t in range(6):
        mask = np.array([bt == t for (_, _, bt, _, _) in bonds], dtype=bool)
        vp[mask] -= np.sum(vp[mask]) / np.sum(mask)
    nrm = np.linalg.norm(vp)
    return vp / nrm if nrm > 1e-12 else vp, UQQ


D0 = kagome_D(L)
bonds = kagome_bonds(L)
ev0 = np.linalg.eigvalsh(D0)
occ0 = ev0 < -1e-9
unocc0 = ev0 > 1e-9
v_Q, UQQ = K_matrix_vQ(D0, bonds, occ0, unocc0)

# 位置算符 X（Cartesian x）
X = np.zeros(D0.shape[0])
for i_ in range(L):
    for j_ in range(L):
        A_ = (j_ % L) * L + (i_ % L)
        B_ = L * L + (j_ % L) * L + (i_ % L)
        C_ = 2 * L * L + (j_ % L) * L + (i_ % L)
        X[A_] = i_ + 0.5 * j_
        X[B_] = i_ + 0.5 + 0.5 * j_
        X[C_] = i_ + 0.25 + 0.5 * j_


def stiffness_and_lamd(Delta, omega_c):
    H = D0 + Delta * T_vQ
    ev, U = np.linalg.eigh(H)
    # 速度 V_x = i[H, X]
    Vx = 1j * (np.outer(X, np.ones_like(X)) - np.outer(np.ones_like(X), X)) * H
    Vx2 = Vx.conj().T @ Vx          # V_x^2（V_x 反厄米 -> -V_x^2 正定；取 |Vx|^2）
    n_s = 0.0
    v2sum = 0.0
    for k in range(H.shape[0]):
        if abs(ev[k]) < omega_c:
            n_s += 1.0
            v2sum += np.real(U[:, k].conj() @ Vx2 @ U[:, k])
    Js = v2sum / (4.0 * Ncells)
    # lambda_d（键通道）：chi_vQ(Delta) = 2 Sum |mel|^2/(E_b-E_a)/Ncells
    occ = ev < -1e-9
    unocc = ev > 1e-9
    Tv = np.zeros_like(H)
    for bi, (i_, j_, *_rest) in enumerate(bonds):
        Tv[i_, j_] += v_Q[bi]
        Tv[j_, i_] += v_Q[bi]
    mel = np.abs(U.T @ Tv @ U)
    sden = 0.0
    for a in np.where(occ)[0]:
        for b_ in np.where(unocc)[0]:
            d = ev[b_] - ev[a]
            if d > 1e-12:
                sden += mel[a, b_] ** 2 / d
    chi = 2.0 * sden / Ncells
    x = UQQ * chi
    lamd = (1.5 * UQQ * x / (1.0 - x)) if x < 1 else None
    return n_s / Ncells, Js, lamd, chi


# T_vQ 矩阵
T_vQ = np.zeros_like(D0)
for bi, (i_, j_, *_rest) in enumerate(bonds):
    T_vQ[i_, j_] += v_Q[bi]
    T_vQ[j_, i_] += v_Q[bi]

Deltas = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0]
for omega_c in (0.1, 0.3):
    rows = {}
    for Delta in Deltas:
        ns, Js, lamd, chi = stiffness_and_lamd(Delta, omega_c)
        rows[f"Delta={Delta}"] = {
            "n_s": round(ns, 4),
            "J_s(t)": round(Js, 4),
            "Tc=(pi/2)J_s(K)": round(0.5 * np.pi * Js * t_to_K, 1),
            "chi_vQ": round(chi, 4),
            "lambda_d": round(lamd, 3) if lamd is not None else "x>=1",
        }
    R[f"omega_c={omega_c}t"] = rows

R["1_anchor"] = {
    "U_QQ": round(UQQ, 4),
    "对照（矿脉 A）": "lambda_d 在深重构态翻正（x<1），site 通道 x=2 恒等",
    "实验": "AV3Sb5 SC 1-4K / CDW 75-105K（Cs 94K）",
}

# ============================================================
# 2. 修正 BCS 路（2026-12-25 晚修）：
#    Tc = 1.13 * omega_glue * exp(-1/lambda_d)
#    omega_glue = 配对胶标度，候选双口径：
#      ① J_bond = U_QQ^2 * chi_vQ（框架派生，键通道交换标度）
#      ② omega_c = 0.3t（配对窗口，保守上界）
#    （矿脉 A 用 2Delta_gap 做截止是口径错——CDW 能隙不是配对玻色子标度）
# ============================================================
bcs_rows = {}
for Delta in Deltas:
    ns, Js, lamd, chi = stiffness_and_lamd(Delta, 0.3)
    J_bond = UQQ ** 2 * chi
    if lamd is not None:
        tc_j = 1.13 * J_bond * np.exp(-1.0 / lamd) * t_to_K
        tc_w = 1.13 * 0.3 * np.exp(-1.0 / lamd) * t_to_K
    else:
        tc_j = tc_w = None
    bcs_rows[f"Delta={Delta}"] = {
        "chi_vQ": round(chi, 4),
        "J_bond=U_QQ^2 chi_vQ(t)": round(J_bond, 4),
        "lambda_d": round(lamd, 3) if lamd is not None else "x>=1",
        "Tc_BCS(omega=J_bond)(K)": round(tc_j, 2) if tc_j is not None else None,
        "Tc_BCS(omega=0.3t)(K)": round(tc_w, 2) if tc_w is not None else None,
    }
R["2_BCS_route_corrected"] = {
    **bcs_rows,
    "对照实验": "1-4 K（AV3Sb5）",
    "读法": "键通道 lambda_d=0.13-0.17 是弱耦合（BCS 有效域），omega=J_bond 全框架派生——Tc 落 0.3-1.4K，与观测 1-4K 同量级（差 1-10 倍内）；omega=0.3t 上界口径给 0.9-4.4K。矿脉 A 用 2Delta_gap 做截止是口径错（CDW 能隙非配对胶标度），此处修正。",
}

R["verdict"] = {
    "矿脉 D 状态": "① BKT 刚度路（MF）：J_s(Delta) 全程 0.14-0.9t => Tc=(pi/2)J_s ~ 1000-6500K——高估 3 个量级（T=0 正常态 Drude 权重不是配对态刚度，MF 上界），此路在 MF 层判负；② 修正 BCS 路：键通道 lambda_d=0.13-0.17（弱耦合，BCS 有效域）+ omega=J_bond=U_QQ^2 chi_vQ（全框架派生）=> L=6 给 Tc ~ 0.3-1.8K（Delta=0.2 峰值 1.76K 与观测 1-4K 同量级）——但 L 标度核查（L=6/8/10）判为有限尺寸伪影：lambda_d 0.134->0.059->0.032 单调降、chi_vQ~1/L 稀释，热力学极限 lambda_d->0、Tc->0",
    "L 标度核查（第 5 款纪律）": {"L=6": "lambda_d=0.1337, Tc=0.26K", "L=8": "lambda_d=0.0592, Tc~0", "L=10": "lambda_d=0.0316, Tc~0"},
    "诚实边界": "omega 口径双候选（J_bond / 0.3t）；键通道 vs 自旋通道的通道依赖未解（自旋通道 vH 处 lambda_d=-6.75 排斥）；t=0.4eV 文献口径；今晚第二个被 L 标度杀掉的漂亮单点（第一个 = 矿脉 C 的 0.01855）",
    "三档": "J_s/n_s/chi_vQ 曲线 = 结构层【坐实】；Tc 数值 =【判负】（BKT-MF 高估 3 量级；键通道 BCS 是有限尺寸伪影）；Tc 换算步 =【未收敛，路线已排除两条】",
}
report(R, "exp_veinD_bkt_Tc")
