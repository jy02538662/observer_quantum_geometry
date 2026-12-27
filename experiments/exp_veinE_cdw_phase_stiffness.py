"""
矿脉 E（2026-12-25 晚终）：CDW 相位刚度 = 超流刚度（用户「参照系等效静止」路线）

用户洞见：细看自由流动 = 整体固定队形（参照系等效）——滑动 CDW 就是超流。
  序参量不拆成「CDW vs 配对」两个竞争序，是同一个序的一个相位：
  队形振幅 |Delta| + 相位 phi(x)，滑动 = phi 梯度 = 电流。
计算：超流刚度 = CDW 序参量相位扭转的刚度（无需另加配对序）：
  H(theta) = D + Delta_CDW * Sum_b v_Q(b) * cos(theta * cx_b) * (|i><j| + |j><i|)
  E(theta) = Sum_{eps<mu} eps(theta)
  J_s = (2/Ncells) * (E(0) - E(theta)) / theta^2   （theta 小，有限差分）
  T_BKT = (pi/2) * J_s
口径：
  键图案 v_Q = 矿脉 A 的 K 类 q=0 投影图案；cx_b = 键中心 Cartesian x；
  theta = 沿 x 的相位梯度（全 torus 总扭转 theta*L）；
  Delta_CDW 扫描 = 部分重构 -> 全重构（J_s 应随全隙化 -> 0：完全填满带相位扭转可吸收 = 钉扎）；
  三 L 齐跑（L=6/8/10），直接查有限尺寸伪影（今晚两个伪影的教训）。
预判死路（AGENTS 第 9 条第 4 款）：
  ① K 型图案 + 理想 van Hove 全重构 = 全隙化 => J_s -> 0（钉扎），超流只在部分重构区间；
  ② 部分重构区间若 J_s 随 L 稀释 => 又是伪影；
  ③ 若 J_s 存活且给 T_BKT ~ 1-4K => 用户路线坐实。
"""
import numpy as np
from experiments._common import report

R = {}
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
    X = np.zeros(3 * L * L)
    for i_ in range(L):
        for j_ in range(L):
            A_ = (j_ % L) * L + (i_ % L)
            B_ = L * L + (j_ % L) * L + (i_ % L)
            C_ = 2 * L * L + (j_ % L) * L + (i_ % L)
            X[A_] = i_ + 0.5 * j_
            X[B_] = i_ + 0.5 + 0.5 * j_
            X[C_] = i_ + 0.25 + 0.5 * j_
    return X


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


def energy_twist(L, vq, Delta, theta):
    D = kagome_D(L)
    bonds = kagome_bonds(L)
    X = site_pos(L)
    N = D.shape[0]
    H = D.copy()
    for bi, (i_, j_, bt) in enumerate(bonds):
        cx = 0.5 * (X[i_] + X[j_])
        wgt = vq[bi] * np.cos(theta * cx)
        H[i_, j_] += Delta * wgt
        H[j_, i_] += Delta * wgt
    ev = np.linalg.eigvalsh(H)
    return np.sum(ev[ev < -1e-9])


def Js_twist(L, vq, Delta, theta=0.05):
    E0 = energy_twist(L, vq, Delta, 0.0)
    Et = energy_twist(L, vq, Delta, theta)
    # ⚠️ 2026-12-25 晚符号修正：E(theta)=E0+(1/2)J_s theta^2 => J_s = 2(Et-E0)/theta^2
    #（初版 E0-Et 写反，把正刚度读成负——θ 扫描 E 极小在 θ=0 坐实正曲率）
    return 2.0 * (Et - E0) / (theta ** 2) / (L * L)


for L in (6, 8, 10):
    vq, UQQ = vQ_of_L(L)
    rows = {}
    for Delta in (0.05, 0.1, 0.2, 0.4, 0.8):
        Js = Js_twist(L, vq, Delta)
        rows[f"Delta={Delta}"] = {
            "J_s(t)": round(Js, 5),
            "T_BKT=(pi/2)J_s(K)": round(0.5 * np.pi * Js * t_to_K, 1),
        }
    R[f"L={L}"] = rows

R["anchor"] = {
    "读法": "J_s 随 Delta_CDW 的曲线：部分重构（Delta 小）有刚度、全重构（Delta 大）钉扎归零；T_BKT 峰值在部分重构区——峰值位置与数值即用户路线的判定",
    "对照": "实验 AV3Sb5 SC 1-4K / CDW 94K",
    "theta 口径": "theta=0.05 沿 x 扭转（总扭转 theta*L 跨 torus），有限差分二阶导",
}
R["verdict"] = {
    "矿脉 E 状态": "CDW 相位刚度 = 超流刚度（滑动 CDW = 超流，一个序一个相位）——J_s(Delta) 三 L 齐跑",
    "判定标准": "① J_s 峰值随 L 存活（不稀释）=> 用户路线坐实，T_BKT 峰值 vs 1-4K 对照；② J_s 随 L 稀释 => 有限尺寸伪影（今晚第三个）",
}
report(R, "exp_veinE_cdw_phase_stiffness")
