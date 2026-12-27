"""
矿脉 K2（2026-12-26）：残留口袋态表征 + 3-Q tri-hexagonal 图案重跑

背景（矿脉 K 第一跑）：
  M 型（单 M=(pi,0) 条纹）CDW 在 van Hove 鞍点留 1 个无隙口袋态（K 型全隙化）。
  命门：这个口袋是受保护的 Dirac 点（物理半金属）还是有限尺寸伪影？
  且单 M 条纹不是物理的 tri-hexagonal（3-Q，三 M 点叠加）——本脚本补 3-Q 重跑。
正事：
  ① 口袋态精确能量（是否 |ε|<1e-10 机器零 = 保护点）+ 折叠动量（2×2 超胞平移 T2x/T2y 本征值）；
  ② 3-Q tri-hexagonal 图案 = v_M1 ± v_M2 ± v_M3 的相位组合，检查哪个给「tri-hexagonal 实空间图案」+ 隙化结构；
  ③ 对照单 M 条纹的隙化（是否单 M 条纹的「1 口袋」是条纹口径伪影，3-Q 才给真图案）。

口径：
  L=6 主跑 + L=8 核查；M 点动量块最负本征矢 v_M1/v_M2/v_M3（矿脉 K 口径）；
  折叠动量：M 型 CDW 周期 2×2，T2x/T2y = 平移 (2,0)/(0,2) 与 H(Δ) 对易，口袋态在其上的本征值
  = e^{i 2k}，k ∈ {0, pi/2}×{0, pi/2}（2×2 折叠 BZ 的 4 个动量）；
  Dirac 点判定：kagome Dirac 在 K=(4pi/3,0)，折叠后 2k_K = 8pi/3 = 2pi/3 (mod 2pi) ——
  若口袋态 2k=±2pi/3（非 0 非 pi）则它不栖在 2×2 折叠 BZ 的高对称点，是「受保护的无隙点」特征。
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
    return 2.0 * (M @ (M.T / den[:, None])), ev, U


def q0_project(v, bonds):
    vp = v.copy()
    for t in range(6):
        mask = np.array([bt == t for (_, _, bt, _, _) in bonds], dtype=bool)
        vp[mask] -= np.sum(vp[mask]) / np.sum(mask)
    n = np.linalg.norm(vp)
    return vp / n if n > 1e-12 else vp


def Mtype_pattern(Kmat, bonds, L, q):
    qx, qy = 2.0 * np.pi * q[0] / L, 2.0 * np.pi * q[1] / L
    nb = len(bonds)
    Bq = np.zeros((nb, 6), dtype=complex)
    for bi, (i_, j_, bt, cx, cy) in enumerate(bonds):
        Bq[bi, bt] = np.exp(1j * (qx * cx + qy * cy))
    Bq /= np.sqrt(L * L)
    Kq = Bq.conj().T @ Kmat @ Bq
    w, V = np.linalg.eigh(Kq)
    amp = V[:, 0]
    vM = np.real(Bq @ amp)
    return q0_project(vM, bonds)


def T_of_v(v, bonds, N):
    T = np.zeros((N, N))
    for bi, (i_, j_, *_rest) in enumerate(bonds):
        T[i_, j_] += v[bi]
        T[j_, i_] += v[bi]
    return T


def translation_operator(L, shift):
    """平移 (shift_x, shift_y) 的置换矩阵（子格不变）。"""
    N = 3 * L * L
    def sub(s, i, j): return s * L * L + (j % L) * L + (i % L)
    P = np.zeros((N, N))
    for j in range(L):
        for i in range(L):
            for s in range(3):
                P[sub(s, (i + shift[0]) % L, (j + shift[1]) % L), sub(s, i, j)] = 1.0
    return P


def pocket_info(D, bonds, v, L, delta):
    N = D.shape[0]
    T = T_of_v(v, bonds, N)
    H = D + delta * T
    ev, U = np.linalg.eigh(H)
    idx = np.where(np.abs(ev) < 1e-6)[0]
    T2x = translation_operator(L, (2, 0))
    T2y = translation_operator(L, (0, 2))
    # 检查 T2x/T2y 与 H 对易（2×2 周期）
    comm_x = np.max(np.abs(T2x @ H - H @ T2x))
    comm_y = np.max(np.abs(T2y @ H - H @ T2y))
    pockets = []
    for i in idx:
        psi = U[:, i]
        # 口袋态在折叠平移下的本征值：<psi|T|psi>（若 |值|≈1 则是 T 的本征态）
        ov_x = float(psi @ (T2x @ psi))
        ov_y = float(psi @ (T2y @ psi))
        ang_x = np.angle(ov_x) if abs(ov_x) > 0.9 else None
        ang_y = np.angle(ov_y) if abs(ov_y) > 0.9 else None
        pockets.append({
            "精确能量": float(ev[i]),
            "|<ψ|T2x|ψ>|": round(abs(ov_x), 4),
            "2k_x = arg<T2x> (rad)": round(ang_x, 4) if ang_x is not None else None,
            "|<ψ|T2y|ψ>|": round(abs(ov_y), 4),
            "2k_y = arg<T2y> (rad)": round(ang_y, 4) if ang_y is not None else None,
        })
    return {
        "Δ": delta,
        "口袋态数(|ε|<1e-6)": len(idx),
        "T2x 与 H 对易误差": f"{comm_x:.2e}",
        "T2y 与 H 对易误差": f"{comm_y:.2e}",
        "口袋态": pockets,
    }


def gap_count(D, bonds, v, L, delta):
    N = D.shape[0]
    ev = np.linalg.eigvalsh(D + delta * T_of_v(v, bonds, N))
    return int(np.sum(np.abs(ev) < 1e-6))


for L in (6, 8):
    D = kagome_D(L)
    bonds = kagome_bonds(L)
    N = D.shape[0]
    ev0 = np.linalg.eigvalsh(D)
    occ0 = ev0 < -1e-9
    unocc0 = ev0 > 1e-9
    Kmat, ev, U = Kmat_and_eig(D, bonds, occ0, unocc0)

    Ms = [(L // 2, 0), (0, L // 2), (L // 2, L // 2)]
    vMs = [Mtype_pattern(Kmat, bonds, L, q) for q in Ms]
    vM1 = vMs[0]  # 单 M 条纹

    # 3-Q 组合（对称 + 与相位组合）
    combos = {}
    combos["单M1 条纹"] = vM1
    combos["3-Q(+++)"] = q0_project(vMs[0] + vMs[1] + vMs[2], bonds)
    combos["3-Q(+-+)"] = q0_project(vMs[0] - vMs[1] + vMs[2], bonds)
    combos["3-Q(++-)"] = q0_project(vMs[0] + vMs[1] - vMs[2], bonds)

    out = {}
    # 口袋态表征（单 M 条纹，Δ=0.5, 1.0）
    out["单M条纹口袋表征"] = [pocket_info(D, bonds, vM1, L, d) for d in (0.5, 1.0)]
    # 3-Q 隙化（口袋数）
    gapmap = {}
    for name, v in combos.items():
        gapmap[name] = [gap_count(D, bonds, v, L, d) for d in (0.05, 0.2, 0.8, 1.5)]
    out["3Q_隙化(口袋数 vs Δ)"] = {
        "Δ": [0.05, 0.2, 0.8, 1.5],
        **gapmap,
        "读法": "3-Q 组合若口袋=0 ⟹ tri-hexagonal 全隙化(单 M 条纹的 1 口袋是条纹口径伪影)；若仍有口袋 ⟹ 真部分隙化",
    }
    R[f"L={L}"] = out

R["ref"] = {
    "Dirac 判定": "kagome Dirac 在 K 点；2×2 折叠后若口袋 2k=±2pi/3（非 0 非 pi）则不在高对称点，是保护无隙特征；若 2k=0 或 pi 且能量非精确 0 ⟹ 更可能是边界/有限尺寸伪影",
}
R["verdict"] = {
    "矿脉 K2 状态": "口袋态精确能量 + 折叠动量（判 Dirac vs 伪影）+ 3-Q tri-hexagonal 图案隙化（判单 M 条纹是否口径伪影）",
    "判定标准": "① 口袋能量精确 0 + 2k 非高对称 ⟹ 保护 Dirac；② 3-Q 口袋=0 ⟹ tri-hexagonal 全隙化，单 M 条纹的 1 口袋是条纹伪影",
}
report(R, "exp_veinK2_pocket_characterization")
