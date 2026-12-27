"""
矿脉 G-2（2026-12-25 晚）：按能带分解刚度——平带包袱 vs 分散带平方律

矿脉 G 发现：J_s = 0.49Δ + 0.29Δ^2（线性 + 平方），且 P0 随 L 变号（v_Q 符号规范依赖）。
本脚本的假说（先于跑数）：
  kagome μ=0 口径把平带（-2t，全填 64 态）算进刚度。平带对 Δ 的响应是一阶（∝Δ）
  且随 L 稀释（∝1/L）——是模型口径的包袱，不是 AV3Sb5 物理（真材料平带在 E_F 上方
  ~1eV，未填充）。分散带（van Hove 鞍点）的响应应为 Δ^2*log(W/Δ)（GL 平方律 + 对数）。
  => 正确序参量 = 分散带的诱导键密度；把平带投影掉后应恢复 J_s^disp ∝ Δ^2*log。

数值核查项：
  ① 结构恒等式 θ→0 收敛（Richardson：θ=0.05/0.025/0.0125，偏差应 4 倍收缩）；
  ② 能带分解（Δ=0 平带子空间投影，规范不变）：J_s = J_s^flat + J_s^disp 逐点核对；
  ③ J_s^disp 的 Δ^2*log 拟合、J_s^flat 的 ∝Δ 与 ∝1/L 稀释核查；
  ④ 小 Δ 扫描（0.001–0.02）+ N_occ(Δ) 记录（μ=0 切口的鞍点敏感度）；
  ⑤ L 标度（L=6/8/10）：J_s^flat ∝ 1/L？J_s^disp 存活？
"""
import numpy as np
from experiments._common import report

R = {}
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
    return 2.0 * (Et - E0) / (theta ** 2) / (L * L)


def band_resolved(L, vq, Delta):
    """返回 (J_s^flat, J_s^disp, Tb_flat_proj P^flat, P^disp, N_occ, w_flat_sum)。"""
    D = kagome_D(L)
    bonds = kagome_bonds(L)
    X = site_pos(L)
    N = D.shape[0]
    # Δ=0 谱 + 平带子空间（-2t 简并 L² 态）
    ev0, U0 = np.linalg.eigh(D)
    flat_mask = np.abs(ev0 - (-2.0)) < 1e-6
    P_flat = U0[:, flat_mask]
    # H(Δ)
    H = D.copy()
    for bi, (i_, j_, bt) in enumerate(bonds):
        H[i_, j_] += Delta * vq[bi]
        H[j_, i_] += Delta * vq[bi]
    ev, U = np.linalg.eigh(H)
    occ = ev < -1e-9
    wf = np.sum((U.T @ P_flat) ** 2, axis=1)   # 每个 Δ>0 本征态的平带权重
    cx2 = np.array([(0.5 * (X[i_] + X[j_])) ** 2 for (i_, j_, _) in bonds])
    Pf, Pd = 0.0, 0.0
    for bi, (i_, j_, bt) in enumerate(bonds):
        uv = U[i_, occ] * U[j_, occ]           # Σ_occ 每键双线性
        Tb_f = 2.0 * np.sum(wf[occ] * uv)
        Tb_d = 2.0 * np.sum((1.0 - wf[occ]) * uv)
        Pf += vq[bi] * cx2[bi] * Tb_f
        Pd += vq[bi] * cx2[bi] * Tb_d
    Nc = L * L
    return (-Delta * Pf / Nc, -Delta * Pd / Nc, int(np.sum(occ)), float(np.sum(wf[occ])))


# ============================================================
# 1. 结构恒等式 θ→0 收敛（Richardson，L=8）
# ============================================================
L8 = 8
vq8, _ = vQ_of_L(8)
rows_rich = {}
for Delta in (0.05, 0.2):
    Js_list, dev_list = [], []
    for theta in (0.05, 0.025, 0.0125):
        Js_fd = Js_twist(8, vq8, Delta, theta)
        _, _, Nocc, _ = band_resolved(8, vq8, Delta)
        # 结构恒等式值（θ 无关）
        D = kagome_D(8)
        bonds = kagome_bonds(8)
        X = site_pos(8)
        H = D.copy()
        for bi, (i_, j_, bt) in enumerate(bonds):
            H[i_, j_] += Delta * vq8[bi]
            H[j_, i_] += Delta * vq8[bi]
        ev, U = np.linalg.eigh(H)
        occ = ev < -1e-9
        cx2 = np.array([(0.5 * (X[i_] + X[j_])) ** 2 for (i_, j_, _) in bonds])
        P = sum(vq8[bi] * cx2[bi] * 2.0 * np.sum(U[i_, occ] * U[j_, occ]) for bi, (i_, j_, bt) in enumerate(bonds))
        Js_id = -Delta * P / 64.0
        Js_list.append(Js_fd)
        dev_list.append(100.0 * (Js_fd - Js_id) / Js_id)
    rows_rich[f"Delta={Delta}"] = {
        "J_s(θ=0.05/0.025/0.0125)": [round(float(x), 6) for x in Js_list],
        "θ^4 偏差%（应为 4 倍收缩）": [round(float(x), 2) for x in dev_list],
    }
R["1_richardson"] = rows_rich

# ============================================================
# 2. 能带分解（L=8 主扫描）：J_s^flat vs J_s^disp
# ============================================================
Deltas = [0.02, 0.05, 0.1, 0.2, 0.4]
rows_band = {}
for Delta in Deltas:
    Jf, Jd, Nocc, wsum = band_resolved(8, vq8, Delta)
    Js_fd = Js_twist(8, vq8, Delta)
    rows_band[f"Delta={Delta}"] = {
        "J_s^flat": round(Jf, 6),
        "J_s^disp": round(Jd, 6),
        "J_s^flat+J_s^disp": round(Jf + Jd, 6),
        "J_s 有限差分": round(Js_fd, 6),
        "分解核对偏差(%)": round(100.0 * (Jf + Jd - Js_fd) / Js_fd, 2),
        "N_occ": Nocc,
        "Σ_occ w_flat（应≈64）": round(wsum, 2),
    }
R["2_band_decomp_L8"] = rows_band

# J_s^disp 的 Δ^2*log 拟合
Dr = np.array(Deltas)
Jd = np.array([rows_band[f"Delta={d}"]["J_s^disp"] for d in Deltas])
Jf = np.array([rows_band[f"Delta={d}"]["J_s^flat"] for d in Deltas])
W = 6.0
# J^disp = a * Delta^2 * log(b/Delta)：拟合 a（log b 吸收进两参数线性拟合）
A = np.column_stack([Dr ** 2, Dr ** 2 * np.log(1.0 / Dr)])
c_disp, *_ = np.linalg.lstsq(A, Jd, rcond=None)
pred_disp = c_disp[0] * Dr ** 2 + c_disp[1] * Dr ** 2 * np.log(1.0 / Dr)
# J^flat = a*Delta + b*Delta^2
A2 = np.column_stack([Dr, Dr ** 2])
c_flat, *_ = np.linalg.lstsq(A2, Jf, rcond=None)
pred_flat = c_flat[0] * Dr + c_flat[1] * Dr ** 2
R["2_fits"] = {
    "J_s^disp 拟合（aΔ²+bΔ²log(1/Δ)）": f"a={c_disp[0]:.4f}, b={c_disp[1]:.4f}",
    "J_s^disp 残差(相对)": [round(float(r), 3) for r in (pred_disp - Jd) / np.maximum(Jd, 1e-30)],
    "J_s^flat 拟合（aΔ+bΔ²）": f"a={c_flat[0]:.4f}, b={c_flat[1]:.4f}",
    "J_s^flat 残差(相对)": [round(float(r), 3) for r in (pred_flat - Jf) / np.maximum(Jf, 1e-30)],
    "读法": "若 J_s^disp 的 b 项显著且残差小 = 分散带 Δ²log（GL 平方律 + van Hove 对数）恢复；J_s^flat 线性 = 平带一阶响应",
}

# ============================================================
# 3. 小 Δ 扫描（0.001–0.02）+ N_occ 记录（L=8）
# ============================================================
small = [0.001, 0.002, 0.005, 0.01, 0.02]
rows_small = {}
for Delta in small:
    Jf, Jd, Nocc, wsum = band_resolved(8, vq8, Delta)
    rows_small[f"Delta={Delta}"] = {
        "J_s^flat": round(Jf, 6),
        "J_s^disp": round(Jd, 6),
        "J_s^disp/Delta^2": round(Jd / Delta ** 2, 3),
        "J_s^flat/Delta": round(Jf / Delta, 3),
        "N_occ": Nocc,
    }
R["3_small_Delta"] = rows_small

# ============================================================
# 4. L 标度：J_s^flat ∝ 1/L？J_s^disp 存活？
# ============================================================
L_rows = {}
for L in (6, 8, 10):
    vq, _ = vQ_of_L(L)
    out = {}
    for Delta in (0.05, 0.2):
        Jf, Jd, Nocc, wsum = band_resolved(L, vq, Delta)
        out[f"Delta={Delta}"] = {
            "J_s^flat": round(Jf, 5),
            "J_s^disp": round(Jd, 5),
            "L*J_s^flat（∝1/L 核查）": round(L * Jf, 5),
        }
    L_rows[f"L={L}"] = out
R["4_L_scaling"] = L_rows

R["verdict"] = {
    "矿脉 G-2 状态": "① 恒等式 θ 收敛见 1；② 能带分解见 2（J_s^flat+J_s^disp=J_s 核对）；③ Δ²log 拟合见 2_fits；④ 小 Δ 与 N_occ 见 3；⑤ L 标度见 4",
    "判定标准": "J_s^disp 若 ∝Δ²log（残差<10%）且 L 存活 = 平带是模型包袱、正确序参量是分散带诱导密度、GL 平方律恢复；J_s^flat 若 ∝Δ 且 ∝1/L = 有限尺寸伪影 + 平带口径包袱双确认",
}
report(R, "exp_veinG2_band_decomposition")
