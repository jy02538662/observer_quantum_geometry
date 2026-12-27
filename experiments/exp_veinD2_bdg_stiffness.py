"""
矿脉 D-2（2026-12-25 晚续）：BdG 配对态超流刚度（Tc 最后一条路）

口径登记（先于跑数）：
  重构带 H0 = D + 0.2*T_vQ（kagome L=6，van Hove mu=0，CDW 图案 = 矿脉 A 的 K 类 q=0 投影键图案）。
  配对：spinless p+ip（键方向相位），Delta_hat = Delta_pair * Sum_bonds e^{i theta_ij}(|i><j|-|j><i|)。
  BdG（Nambu 2N x 2N）：H_BdG = [[H0, Delta_hat],[Delta_hat^dag, -H0]]（H0 实对称、mu=0）。
  超流刚度（SWZ 口径，T=0 paramagnetic 被能隙杀掉）：
    rho_s(0) = (1/(4 Ncells)) * [ -<K_x> - Pi_para ]
    K_x = (1/2) Sum_bonds (X_i-X_j)^2 * (H0)_ij (|i><j|+|j><i|)（x 动能二阶矩 = diamagnetic 权重），
    BdG 版 K^B = [[K_x,0],[0,-K_x]]（洞扇区负曲率）；
    J_x = i*[H0, X]，BdG 版 J^B = [[J_x,0],[0,-J_x]]；
    Pi_para = 2 Sum_{E_n<0<E_m} |<n|J^B|m>|^2/(E_m-E_n)。
  对照：正常态 Drude 权重 D(0) = (1/4N_c)[ -<K_x>_normal - Pi_normal ]（无配对）。
  T_MF = 1.13 * J_bond * exp(-1/lambda_d)，J_bond=U_QQ^2 chi_vQ、lambda_d=键通道（矿脉 D，L=6）。
  T_BKT：rho_s(T) = rho_s(0)*(Delta(T)/Delta(0))*tanh(Delta(T)/2T)（标准 2D BCS 温度依赖），
         Delta(T)/Delta(0) ~ tanh(1.74*sqrt(T_MF/T-1))（BCS 插值），解 rho_s(T_BKT) = 2 T_BKT/pi。
  对照：实验 AV3Sb5 SC 1-4K。

预判死路（AGENTS 第 9 条第 4 款）：
  ① 刚度不是瓶颈（van Hove 载流子多，rho_s(0) ~ 数百 K 量级），瓶颈在胶 lambda_d（矿脉 D 已证
     L 标度 -> 0）——本脚本预期 T_BKT ~ T_MF ~ 0.3-1.8K@L=6，继承 lambda_d 的 L 伪影；
  ② 若 rho_s(0) 反而小（配对被鞍点平带吃掉），则瓶颈在刚度——两种情况都如实报。
"""
import numpy as np
from experiments._common import report

R = {}
L = 6
Ncells = L * L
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
    out = []
    for j in range(L):
        for i in range(L):
            out += [(A(i, j), B(i, j), 0), (A(i, j), C(i, j), 1), (B(i, j), C(i, j), 2),
                    (A(i, j), B(i - 1, j), 3), (A(i, j), C(i, j - 1), 4), (B(i, j), C(i + 1, j - 1), 5)]
    return out


def site_pos(L):
    X = np.zeros(3 * L * L); Y = np.zeros(3 * L * L)
    for i_ in range(L):
        for j_ in range(L):
            A_ = (j_ % L) * L + (i_ % L)
            B_ = L * L + (j_ % L) * L + (i_ % L)
            C_ = 2 * L * L + (j_ % L) * L + (i_ % L)
            X[A_] = i_ + 0.5 * j_; Y[A_] = j_ * np.sqrt(3) / 2
            X[B_] = i_ + 0.5 + 0.5 * j_; Y[B_] = j_ * np.sqrt(3) / 2
            X[C_] = i_ + 0.25 + 0.5 * j_; Y[C_] = j_ * np.sqrt(3) / 2 + np.sqrt(3) / 4
    return X, Y


D0 = kagome_D(L)
bonds = kagome_bonds(L)
X, Y = site_pos(L)
N = D0.shape[0]

# 矿脉 D 的 v_Q（q=0 投影键图案）
ev0 = np.linalg.eigvalsh(D0)
occ0 = ev0 < -1e-9
unocc0 = ev0 > 1e-9
nb = len(bonds)
Ue = np.linalg.eigh(D0)[1]
pairs = [(a, b) for a in np.where(occ0)[0] for b in np.where(unocc0)[0]]
M = np.zeros((nb, len(pairs)))
for bi, (i_, j_, bt) in enumerate(bonds):
    for pi, (a, b) in enumerate(pairs):
        M[bi, pi] = Ue[i_, a] * Ue[j_, b] + Ue[j_, a] * Ue[i_, b]
den = np.array([ev0[a] - ev0[b] for a, b in pairs])
K = 2.0 * (M @ (M.T / den[:, None]))
w, V = np.linalg.eigh(K)
v_Q = V[:, 0]
UQQ = -1.0 / w[0]
for t in range(6):
    mask = np.array([bt == t for (_, _, bt) in bonds], dtype=bool)
    v_Q[mask] -= np.sum(v_Q[mask]) / np.sum(mask)
v_Q /= np.linalg.norm(v_Q)
T_vQ = np.zeros_like(D0)
for bi, (i_, j_, bt) in enumerate(bonds):
    T_vQ[i_, j_] += v_Q[bi]
    T_vQ[j_, i_] += v_Q[bi]

Delta_CDW = 0.2
H0 = D0 + Delta_CDW * T_vQ

# 键型几何位移（Cartesian，避免 torus 边界键的原始坐标跳变）
BOND_DISP = {0: (0.5, 0.0), 1: (0.25, np.sqrt(3) / 4), 2: (-0.25, np.sqrt(3) / 4),
             3: (-0.5, 0.0), 4: (-0.25, -np.sqrt(3) / 4), 5: (0.25, -np.sqrt(3) / 4)}


def stiffness_bdg(Delta_pair):
    # p+ip 配对矩阵（键型方向相位，反对称）
    Del = np.zeros((N, N), dtype=complex)
    for (i_, j_, bt) in bonds:
        dx, dy = BOND_DISP[bt]
        theta = np.arctan2(dy, dx)
        Del[i_, j_] += Delta_pair * np.exp(1j * theta)
        Del[j_, i_] -= Delta_pair * np.exp(1j * theta)
    Hbdg = np.block([[H0, Del], [Del.conj().T, -H0]])
    En, Un = np.linalg.eigh(Hbdg)
    # K_x（x 动能二阶矩，用键型位移）
    Kx = np.zeros((N, N))
    for (i_, j_, bt) in bonds:
        dx2 = BOND_DISP[bt][0] ** 2
        Kx[i_, j_] += 0.5 * dx2 * H0[i_, j_]
        Kx[j_, i_] += 0.5 * dx2 * H0[j_, i_]
    KxB = np.block([[Kx, np.zeros((N, N))], [np.zeros((N, N)), -Kx]])
    # J_x = i[H0, X]（torus 电流：跨边界键的大跳变即扭曲相位，标准做法）
    Jx = 1j * (np.outer(X, np.ones(N)) - np.outer(np.ones(N), X)) * H0
    JxB = np.block([[Jx, np.zeros((N, N))], [np.zeros((N, N)), -Jx]])
    occb = En < -1e-9
    unoccb = En > 1e-9
    kavg = 0.0
    for k in np.where(occb)[0]:
        kavg += np.real(Un[:, k].conj() @ KxB @ Un[:, k])
    pi_para = 0.0
    for k in np.where(occb)[0]:
        for m_ in np.where(unoccb)[0]:
            dE = En[m_] - En[k]
            if dE > 1e-12:
                pi_para += 2.0 * np.abs(Un[:, k].conj() @ JxB @ Un[:, m_]) ** 2 / dE
    rho_s = (-kavg - pi_para) / (4.0 * Ncells)
    return rho_s, En


rho_pairs = {}
for dp in (0.0, 0.02, 0.05, 0.1):
    rho_s, En = stiffness_bdg(dp)
    rho_pairs[f"Delta_pair={dp}t"] = {
        "rho_s(0)(t)": round(float(rho_s), 5),
        "rho_s(0)(K)": round(float(rho_s) * t_to_K, 1),
    }
    if dp > 0:
        # 谱隙检查：最小 |E|（配对能隙应 ~ Delta_pair）
        mingap = np.min(np.abs(En))
        rho_pairs[f"Delta_pair={dp}t"]["min|E|"] = round(float(mingap), 5)

# 正常态 Drude 权重对照（Delta_pair=0 即正常态 rho_s）
rho_normal = rho_pairs["Delta_pair=0.0t"]["rho_s(0)(t)"]

# T_MF 与 T_BKT（L=6 键通道口径）
chi_vQ = 0.0114          # Delta_CDW=0.2 处（矿脉 D L=6）
lam_d = 0.172
J_bond = UQQ ** 2 * chi_vQ
T_MF = 1.13 * J_bond * np.exp(-1.0 / lam_d) * t_to_K
rho0 = float(rho_pairs["Delta_pair=0.05t"]["rho_s(0)(t)"])


def rho_s_T(T_K):
    T = T_K / t_to_K
    TMF = T_MF / t_to_K
    if T >= TMF:
        return 0.0
    dT = np.tanh(1.74 * np.sqrt(TMF / T - 1.0))
    return rho0 * dT * np.tanh(dT * (TMF / T) * 0.5)


# 解 rho_s(T_BKT) = 2 T_BKT / pi
T_BKT = None
if T_MF > 0:
    lo, hi = 0.0, T_MF
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if rho_s_T(mid) * t_to_K > 2.0 * mid / np.pi:
            lo = mid
        else:
            hi = mid
    T_BKT = 0.5 * (lo + hi)

R["1_bdg_stiffness"] = {
    **rho_pairs,
    "正常态 Drude 权重 rho_normal(t)": round(float(rho_normal), 5),
    "对照 矿脉 D 的 J_s（未减 paramagnetic，高估源）": "0.88t 量级",
    "读法": "rho_s(0) 与正常态 Drude 同量级（配对只是把 paramagnetic 项杀掉）；若 rho_s(0) ~ 0.1t 量级 => 刚度 ~ 数百 K，不是 1-4K 的瓶颈",
}
R["2_Tc"] = {
    "T_MF = 1.13 J_bond e^(-1/lambda_d)（K）": round(T_MF, 2),
    "rho_s(0)（t，Delta_pair=0.05）": round(rho0, 5),
    "T_BKT（K，rho_s(T)=2T/pi 数值解）": round(T_BKT, 2) if T_BKT is not None else None,
    "实验": "1-4 K",
    "读法": "T_BKT 与 T_MF 差多少 = 刚度涨落压制有多强；若 T_BKT ~ T_MF => 刚度不是瓶颈、胶才是",
}
R["verdict"] = {
    "矿脉 D-2 状态": "BdG 配对态超流刚度已算（p+ip，重构带 H0）——rho_s(0) 与 T_BKT 数在手；核心问题：瓶颈在胶（lambda_d，L 标度 -> 0）还是刚度（rho_s 小）——看数字说话",
    "诚实边界": "p+ip 是配对对称性的一个候选（未论证唯一）；L=6；Delta(T) 用 BCS 插值；mu=0 固定",
}
report(R, "exp_veinD2_bdg_stiffness")
