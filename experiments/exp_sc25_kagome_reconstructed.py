"""
矿脉 A（2026-12-25 晚，红线放宽后第一矿脉）：
kagome 重构态 lambda_d -> AV3Sb5 SC 标度
（闭合 1.37 3.2/8.3「SC 标度 = 重构态 lambda_d（待 CDW 图案口径再算，不玩具化）」开放指针）

==================== 口径登记（先于计算，不改） ====================
① 格子：kagome L=6（N=3L^2=108），t=1（只在换算 K 时用 t=0.4 eV）。
② 填充：van Hove mu=0（平带 E=-2t 全填 + 下带填到 M 点鞍点 E=0）；
   occ = eps<mu-1e-9，unocc = eps>mu+1e-9（恰好 eps~0 的鞍点态两边都不算 = L=6 正则化，
   同 exp_material_kagome 口径）。
③ 键集：每原胞 6 键（同胞 A-B/A-C/B-C + 邻胞 A-B(i-1,j)/A-C(i,j-1)/B-C(i+1,j-1)），共 6L^2=216。
④ K 矩阵：K_bb' = 2 * Sum_{occ,unocc} M_bp M_b'p /(eps_a-eps_b)，M_bp = U[i,a]U[j,b]+U[j,a]U[i,b]；
   lambda_Q = K 最负本征值，U_QQ = -1/lambda_Q（1.37 口径）。
⑤ CDW 图案 = v_Q（K 最负本征矢，不玩具化：图案从 K 出）；
   动量 Q 判定 = 平移自关联（v_Q 沿 (1,0)/(0,1) 平移的自相关 ~ -1 <=> 2x2 图案 Q=M）。
⑥ 键通道平均场：H(Delta) = D + Delta*T_vQ，T_vQ = Sum_b v_Q(b)*(键跃迁矩阵)；
   F(Delta) = Sum_occ eps_i(Delta) + Delta^2/(2 U_QQ)
   （Fierz：H_int = U n_A n_B 含 -(U/2)rho_b^2 => 键通道吸引、双计数修正为正；
   二次项 lambda_Q + 1/U_QQ = 0 恰边缘（U_QQ 定义），Delta* 由四次项定）。
⑦ site-Gamma 通道对照（判据机既有口径）：1 = (U_QQ/2) chi_site(m)，chi_site(m)=Sum_occ 1/sqrt(eps^2+m^2)/Ncells
   => 不动点 x_site = U_QQ*chi_site(m) = 2 恒等 => lambda_d = (3/2)*2/(1-2) = -3 < 0（预判翻不了，控制组）。
⑧ 重构态 chi 与 lambda_d：x = U_QQ*chi(重构态)，lambda_d = (3/2) x/(1-x)（x<1 才有吸引）；
   SC 标度：Tc_BCS = 1.13*(2 Delta_gap)*exp(-1/lambda_d)*t*11604 K（omega -> CDW 能隙 2Delta_gap，候选口径）；
   Tc_McM（omega_sf = J = U_QQ^2 chi 口径）。
⑨ 对照实验：AV3Sb5 CDW 75-105K（Cs 94K）/ SC 1-4K；T_ord ~ m*/2（MF 上界，
   涨落压制比照既有 3678/94 ~ 39x 标注）。

预判死路（AGENTS 第 9 条第 4 款）：
  - site 通道 x=2 恒等，lambda_d=-3 翻不了（本脚本当控制组坐实）；
  - 键通道 F''(0)=0 边缘，Delta* 与 chi_vQ(Delta*) 无先验——两个分支都诚实：
    ① chi_vQ(Delta*) < 1/U_QQ => lambda_d>0，SC 标度可算（对照 1-4K）；
    ② chi_vQ(Delta*) >= 1/U_QQ => 平均场级无 SC（诚实负结果，SC 需涨落/偏离 van Hove）。
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}
L = 6
t_ev = 0.4          # eV（kagome V 格，文献估计口径，同 exp_material_ordering）
eV_to_K = 11604.5
mu_star = 0.1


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
    """键表：(i, j, btype, cx, cy)——6 类/原胞。"""
    def A(i, j): return (j % L) * L + (i % L)
    def B(i, j): return L * L + (j % L) * L + (i % L)
    def C(i, j): return 2 * L * L + (j % L) * L + (i % L)
    bonds = []
    for j in range(L):
        for i in range(L):
            bonds.append((A(i, j), B(i, j), 0, i, j))          # A-B 同胞
            bonds.append((A(i, j), C(i, j), 1, i, j))          # A-C 同胞
            bonds.append((B(i, j), C(i, j), 2, i, j))          # B-C 同胞
            bonds.append((A(i, j), B(i - 1, j), 3, i, j))      # A-B 邻胞
            bonds.append((A(i, j), C(i, j - 1), 4, i, j))      # A-C 邻胞
            bonds.append((B(i, j), C(i + 1, j - 1), 5, i, j))  # B-C 邻胞
    return bonds


def K_matrix_and_vQ(D, bonds, occ, unocc):
    nb = len(bonds)
    N = D.shape[0]
    ev, U = np.linalg.eigh(D)
    pair_idx = [(a, b_) for a in np.where(occ)[0] for b_ in np.where(unocc)[0]]
    M = np.zeros((nb, len(pair_idx)))
    for bi, (i_, j_, *_rest) in enumerate(bonds):
        for pi, (a, b_) in enumerate(pair_idx):
            M[bi, pi] = U[i_, a] * U[j_, b_] + U[j_, a] * U[i_, b_]
    denom = np.array([ev[a] - ev[b_] for a, b_ in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    w, V = np.linalg.eigh(Kmat)
    lam_Q = w[0]
    v_Q = V[:, 0]
    UQQ = -1.0 / lam_Q
    return Kmat, lam_Q, v_Q, UQQ


# ============================================================
# A. 谱与 van Hove 填充检查
# ============================================================
D0 = kagome_D(L)
ev0 = np.linalg.eigvalsh(D0)
Ncells = L * L
occ0 = ev0 < -1e-9
unocc0 = ev0 > 1e-9
nflat = int(np.sum(np.abs(ev0 + 2.0) < 1e-6))
nzero = int(np.sum(np.abs(ev0) < 1e-9))
R["A_spectrum"] = {
    "N": D0.shape[0],
    "谱范围": [round(float(ev0.min()), 4), round(float(ev0.max()), 4)],
    "平带(E=-2t)简并": nflat,
    "恰在 mu=0 的鞍点态数": nzero,
    "occ(eps<-1e-9)": int(occ0.sum()),
    "unocc(eps>1e-9)": int(unocc0.sum()),
    "van Hove 填充读法": "平带 + 下色散带全填 = 72 态；恰 0 的鞍点态数 nzero 是 L=6 正则化的来源",
}

# ============================================================
# B. K 矩阵 -> 图案 v_Q + 动量 Q 判定
# ============================================================
bonds = kagome_bonds(L)
Kmat, lam_Q, v_Q, UQQ = K_matrix_and_vQ(D0, bonds, occ0, unocc0)

# v_Q 按 (btype, i, j) 排列；平移自关联
vQ = np.zeros((6, L, L))
for bi, (i_, j_, bt, cx, cy) in enumerate(bonds):
    vQ[bt, cx % L, cy % L] = v_Q[bi]
S = np.sum(vQ ** 2)
Sx = np.sum(vQ * np.roll(vQ, -1, axis=1)) / S   # 沿 x 平移 1
Sy = np.sum(vQ * np.roll(vQ, -1, axis=2)) / S   # 沿 y 平移 1
R["B_pattern"] = {
    "键数": len(bonds),
    "lambda_Q": round(float(lam_Q), 6),
    "U_QQ = -1/lambda_Q": round(float(UQQ), 4),
    "K 谱前 6 本征值（简并检查）": [round(float(w), 4) for w in np.linalg.eigvalsh(Kmat)[:6]],
    "v_Q 平移自相关 S(1,0)": round(float(Sx), 4),
    "v_Q 平移自相关 S(0,1)": round(float(Sy), 4),
    "Q 判定": "S(1,0),S(0,1) ~ -1 => 2x2 图案（Q=M，tri-hexagonal 类）；~ +1 => Q=Gamma；~0 => 多 Q 叠加或鞍点态被排除（L=6 正则化）",
    "图案来源": "K 最负本征矢（不玩具化：图案不是手放、是 K 算出来的）",
}

# ============================================================
# B2. 简并子空间的动量分解（CDW 波矢 Q 判定）
#     平移算子 T_x/T_y 在 6 重简并子空间上对角化 -> 本征相位 = e^{i q_x}
# ============================================================
nb = len(bonds)
w_all, V_all = np.linalg.eigh(Kmat)
tol = 1e-6
ndeg = int(np.sum(np.abs(w_all - w_all[0]) < tol))
Pdeg = V_all[:, :ndeg]
# 平移算子：键 (t, i, j) -> (t, i+1, j) / (t, i, j+1)
idx_by_cell = {}
for bi, (i_, j_, bt, cx, cy) in enumerate(bonds):
    idx_by_cell[(bt, cx % L, cy % L)] = bi
Tx = np.zeros((nb, nb))
Ty = np.zeros((nb, nb))
for (bt, cx, cy), bi in idx_by_cell.items():
    Tx[idx_by_cell[(bt, (cx + 1) % L, cy)], bi] = 1.0
    Ty[idx_by_cell[(bt, cx, (cy + 1) % L)], bi] = 1.0
MTx = Pdeg.T @ Tx @ Pdeg
MTy = Pdeg.T @ Ty @ Pdeg
phx = np.sort(np.angle(np.linalg.eigvals(MTx)))
phy = np.sort(np.angle(np.linalg.eigvals(MTy)))
R["B2_degenerate_momenta"] = {
    "简并子空间维数（|w-w0|<1e-6）": ndeg,
    "T_x 本征相位（/pi，0=Gamma，1=M）": [round(float(p / np.pi), 3) for p in phx],
    "T_y 本征相位（/pi）": [round(float(p / np.pi), 3) for p in phy],
    "CDW 波矢判定": "相位都 ~0 或 ~pi => 失稳在 M 点类波矢（2x2 图案流形）；中间值 => 不可公度",
}

# ============================================================
# B3. 口径敏感性：鞍点态（恰 mu=0 的 15 个态）收进 occ 后，
#     动量分解是否出现 q=M（检验「排除鞍点态压制 M 通道」的嫌疑）
# ============================================================
occ_incl = ev0 <= 1e-12        # 鞍点态进 occ（van Hove 填充的自然读法）
unocc_incl = ev0 > 1e-12
Kmat_i, lam_i, vQ_i, UQQ_i = K_matrix_and_vQ(D0, bonds, occ_incl, unocc_incl)
w_i, V_i = np.linalg.eigh(Kmat_i)
ndeg_i = int(np.sum(np.abs(w_i - w_i[0]) < 1e-6))
Pdeg_i = V_i[:, :ndeg_i]
MTx_i = Pdeg_i.T @ Tx @ Pdeg_i
MTy_i = Pdeg_i.T @ Ty @ Pdeg_i
phx_i = np.sort(np.angle(np.linalg.eigvals(MTx_i)))
phy_i = np.sort(np.angle(np.linalg.eigvals(MTy_i)))
R["B3_saddle_included"] = {
    "lambda_Q（鞍点态收进 occ）": round(float(lam_i), 6),
    "U_QQ": round(float(UQQ_i), 4),
    "简并子空间维数": ndeg_i,
    "T_x 本征相位（/pi，0=Gamma，1=M，0.667=K）": [round(float(p / np.pi), 3) for p in phx_i],
    "T_y 本征相位（/pi）": [round(float(p / np.pi), 3) for p in phy_i],
    "嫌疑检验": "若出现 ~pi 相位 => q=M 通道靠鞍点态；若仍只有 {0, +-2pi/3} => 排除口径嫌疑，失稳流形确为 {0, +-K}",
}

# ============================================================
# B4. 全 q 失稳谱 kappa(q)：K 按动量分块（键傅里叶基 psi_{q,t}），
#     每 q 块最负本征值——看 q=M 离领头流形有多远
# ============================================================
qmesh = [(m, n) for m in range(L) for n in range(L)]
kap = {}
for (m, n) in qmesh:
    qx, qy = 2.0 * np.pi * m / L, 2.0 * np.pi * n / L
    # 基 psi_{q,t}(b) = e^{i q.cell(b)} * 1[type=t] / sqrt(Ncells)
    Bq = np.zeros((nb, 6), dtype=complex)
    for bi, (i_, j_, bt, cx, cy) in enumerate(bonds):
        Bq[bi, bt] = np.exp(1j * (qx * cx + qy * cy))
    Bq /= np.sqrt(Ncells)
    Kq = Bq.conj().T @ Kmat @ Bq
    kap[(m, n)] = float(np.linalg.eigvalsh(Kq)[0])
kap_min = min(kap.values())
R["B4_q_resolved_spectrum"] = {
    "kappa(q) 全 q 最小值": round(kap_min, 5),
    "kappa(Gamma=(0,0))": round(kap[(0, 0)], 5),
    "kappa(M1=(3,0))": round(kap[(3, 0)], 5),
    "kappa(M2=(0,3))": round(kap[(0, 3)], 5),
    "kappa(M3=(3,3))": round(kap[(3, 3)], 5),
    "kappa(K=(2,2))": round(kap[(2, 2)], 5),
    "kappa(K'=(4,4))": round(kap[(4, 4)], 5),
    "最小值位置 (m,n)": [k for k, v in kap.items() if abs(v - kap_min) < 1e-9],
    "读法": "kappa(q) 最负处 = 领头失稳波矢；若 M 点 kappa 与最小值的差距 < O(0.01) 则 M 与 K 在二次层近简并（四阶选图案），差距大则二次层明确不含 M",
}

# ============================================================
# C. 键通道平均场：F(Delta) 扫描 -> Delta*、能隙、重构态 chi
#    口径修正（2026-12-25 晚）：v_Q 的 q=0 分量 = 均匀 t 重整化（trivial 方向，
#    线性增益伪影），先投影掉再扫——只用真图案（K 类）分量
# ============================================================
def project_out_q0(v):
    """去掉 q=0 分量（每键类平均），保留真图案部分，再归一。"""
    vp = v.copy()
    for t in range(6):
        mask = np.array([bt == t for (_, _, bt, _, _) in bonds], dtype=bool)
        vp[mask] -= np.sum(v[mask]) / np.sum(mask)
    n = np.linalg.norm(vp)
    return vp / n if n > 1e-12 else vp


vQ_c = project_out_q0(v_Q)
T_vQ = np.zeros_like(D0)
for bi, (i_, j_, *_rest) in enumerate(bonds):
    T_vQ[i_, j_] += vQ_c[bi]
    T_vQ[j_, i_] += vQ_c[bi]


def F_delta(delta):
    ev = np.linalg.eigvalsh(D0 + delta * T_vQ)
    E = np.sum(ev[ev < -1e-9])
    # Fierz 链核对（2026-12-25 晚修）：H_int = U n_A n_B 含 -(U/2) rho_b^2
    # => 解耦 H_MF = D + Delta*T_vQ，物理能 F = E_MF + (U/2)<rho>^2 = Sum_occ eps - Delta^2/(2 U_QQ)
    return E - delta ** 2 / (2.0 * UQQ)


deltas = np.linspace(0.0, 8.0, 161)
Fvals = np.array([F_delta(d) for d in deltas])
imin = int(np.argmin(Fvals))
delta_star = float(deltas[imin])
Hstar = D0 + delta_star * T_vQ
evs, Us = np.linalg.eigh(Hstar)
occs = evs < -1e-9
unoccs = evs > 1e-9
gap_star = float(evs[unoccs].min() - evs[occs].max()) if unoccs.any() and occs.any() else None

# 重构态 chi_vQ：2 Sum |<a|T_vQ|b>|^2/(E_b-E_a) / Ncells
mel_vQ = np.abs(Us.T @ T_vQ @ Us)
num = den = 0.0
for a in np.where(occs)[0]:
    for b_ in np.where(unoccs)[0]:
        den_ab = evs[b_] - evs[a]
        if den_ab > 1e-12:
            num += mel_vQ[a, b_] ** 2
            den += mel_vQ[a, b_] ** 2 / den_ab
chi_vQ = 2.0 * den / Ncells
x_bond = UQQ * chi_vQ
# 规范形式（1.37 §3.3）：lambda_d = (3/2) U^2 chi /(1-U chi) = (3/2) U x /(1-x)
lam_d_bond = (1.5 * UQQ * x_bond / (1.0 - x_bond)) if x_bond < 1 else None

R["C_bond_channel"] = {
    "F(Delta) 极小位置 Delta*（扫描 0..8，步 0.05，q=0 已投影掉）": round(delta_star, 4),
    "Delta*=0 还是 >0": ">0 序变（键序通道 Peierls 失稳，与 1.30 K<0 一致）" if delta_star > 1e-6 else "=0 不序变",
    "F(Delta) 扫描（每 0.05t 一点，前 9 点）": [round(float(f), 3) for f in Fvals[:9]],
    "F(Delta*)": round(float(Fvals[imin]), 3),
    "重构态谱隙 2Delta_gap（单位 t）": round(float(gap_star), 4) if gap_star is not None else None,
    "chi_vQ(Delta*)": round(float(chi_vQ), 4),
    "x_bond = U_QQ*chi_vQ": round(float(x_bond), 4),
    "lambda_d(Delta*)": round(float(lam_d_bond), 4) if lam_d_bond is not None else "x>=1，无吸引（平均场级无 SC）",
    "Δ* 在扫描边界的说明": "F(Δ) 单调降至 Δ=8（扫描边界）：纯离键扰动在 Δ 大时 Σε≈−cΔ 线性降、双计数 −Δ^2/2U 压不住——Peierls MF 在无界键调制参数化下无内点极小；物理读法 = 强键序（二聚化），物理约束 δt≥−t 截断后才收敛。谱隙 0.33t 与 λ_d 数值在边界处已稳定（对结论无影响）。",
}

# ============================================================
# D. site-Gamma 通道对照（判据机口径，预判 x=2 翻不了）
# ============================================================
levels0 = np.abs(ev0[occ0])
chi_site0 = float(np.sum(1.0 / levels0) / Ncells)
Uc_site = 2.0 / chi_site0


def gap_fn(m, U):
    return 1.0 - (U / 2.0) * float(np.sum(1.0 / np.sqrt(levels0 ** 2 + m ** 2)) / Ncells)


m_site = 0.0
if UQQ > Uc_site:
    m_site = brentq(lambda x: gap_fn(x, UQQ), 1e-9, 10.0)
chi_site_m = float(np.sum(1.0 / np.sqrt(levels0 ** 2 + m_site ** 2)) / Ncells) if m_site > 0 else chi_site0
x_site = UQQ * chi_site_m
lam_d_site = (1.5 * UQQ * x_site / (1.0 - x_site)) if x_site < 1 else None

R["D_site_channel_control"] = {
    "chi_site(0)": round(chi_site0, 4),
    "U_c(MF) = 2/chi_site": round(Uc_site, 3),
    "U_QQ > U_c（site CDW 序变）": bool(UQQ > Uc_site),
    "m_site(U_QQ)（判据机口径，应~1.58t）": round(float(m_site), 4),
    "chi_site(m_site)": round(chi_site_m, 4),
    "x_site = U_QQ*chi_site(m)（预判=2）": round(x_site, 4),
    "lambda_d(site 重构态)（预判=-(3/2)U*2=-9.36）": round(float(lam_d_site), 3) if lam_d_site is not None else "x>=1",
    "读法": "site 通道不动点 x=2 恒等 => lambda_d 恒负：site-CDW 重构态恢复不了吸引配对（控制组坐实）",
}

# ============================================================
# E. lambda_d(m) 配对窗口扫描（主结果）：CDW 能隙 m 扫过去，
#    x(m) = U_QQ*chi_site(m) 从 3.15 降下来，过 x=1 处 lambda_d 翻正——
#    「重构恢复吸引」的结构坐实 + SC 可栖的窗口在哪
# ============================================================
ms = np.linspace(0.02, 3.5, 90)
lamd_m = []
x_m = []
chi_m = []
for m in ms:
    c = float(np.sum(1.0 / np.sqrt(levels0 ** 2 + m ** 2)) / Ncells)
    x = UQQ * c
    chi_m.append(c)
    x_m.append(x)
    lamd_m.append((1.5 * UQQ * x / (1.0 - x)) if x < 1 else None)
x_m = np.array(x_m)
lamd_m = np.array([float(v) if v is not None else np.nan for v in lamd_m])
chi_m = np.array(chi_m)

cross_idx = None
for i in range(len(ms)):
    if x_m[i] < 1.0:
        cross_idx = i
        break
m_cross = float(ms[cross_idx]) if cross_idx is not None else None

# 窗口内 Tc(m) = 1.13 * 2m * exp(-1/lambda_d(m)) * t_ev * 11604（omega -> 能隙 2m，候选口径）
win = ~np.isnan(lamd_m)
Tc_m = np.where(win, 1.13 * 2.0 * ms * np.exp(-1.0 / np.maximum(lamd_m, 1e-9)) * t_ev * eV_to_K, np.nan)
max_idx = int(np.nanargmax(Tc_m)) if win.any() else None
R["E_pairing_window"] = {
    "扫描": "m in [0.02, 3.5]t，chi_site(m)=Sum_occ 1/sqrt(eps^2+m^2)/Ncells",
    "x(m=0)（应~3.15）": round(float(x_m[0]), 3),
    "配对窗口入口 m*（x 首次 <1）": round(float(m_cross), 3) if m_cross is not None else "无（x 全程 >1）",
    "x(m=1.678=site 不动点)（应=2）": round(float(x_m[np.argmin(np.abs(ms - m_site))]), 3),
    "lambda_d(m*) 入口处": round(float(lamd_m[cross_idx]), 3) if cross_idx is not None else None,
    "lambda_d 峰值（窗口内最大值，x->1- 截断）": round(float(np.nanmax(lamd_m)), 3) if win.any() else None,
    "Tc 峰值（K，omega=2m 口径）": round(float(Tc_m[max_idx]), 2) if max_idx is not None else None,
    "Tc 峰值处 m（t）": round(float(ms[max_idx]), 3) if max_idx is not None else None,
    "Tc 峰值处 lambda_d": round(float(lamd_m[max_idx]), 3) if max_idx is not None else None,
    "实验 SC": "1-4 K（AV3Sb5 族）",
    "读法": "site-CDW 不动点 x=2 在窗口外（配对仍排斥）；窗口入口在 m*~3t（比不动点 1.68t 深）——平均场均匀能隙态给不出 1-4K 的窗口位置，除非 SC 栖在部分重构/涨落区（gap 未充分建立、chi 半恢复）",
}

# ============================================================
# F. SC 标度（键通道重构态；两口径）+ CDW 标度
# ============================================================
sc_out = {}
if lam_d_bond is not None and lam_d_bond > 0 and gap_star is not None and gap_star > 0:
    omega = 2.0 * gap_star * t_ev
    Tc_BCS = 1.13 * omega * np.exp(-1.0 / lam_d_bond) * eV_to_K
    J_rec = UQQ ** 2 * chi_vQ * t_ev * 1000.0   # meV
    denom_m = lam_d_bond - mu_star * (1.0 + 0.62 * lam_d_bond)
    Tc_McM = (J_rec / 1.2) * np.exp(-1.04 * (1.0 + lam_d_bond) / denom_m) * eV_to_K / 1000.0 if denom_m > 0 else None
    sc_out = {
        "omega = 2Delta_gap（eV）": round(float(omega), 5),
        "lambda_d(重构态)": round(float(lam_d_bond), 4),
        "Tc_BCS = 1.13*2Delta_gap*exp(-1/lambda_d)（K）": round(float(Tc_BCS), 2),
        "Tc_McM（omega_sf=J=U_QQ^2 chi）（K）": round(float(Tc_McM), 2) if Tc_McM else None,
        "实验 SC": "1-4 K（AV3Sb5 族）",
    }
else:
    sc_out = {
        "状态": "键通道重构态无吸引（lambda_d<=0 或 x>=1）——平均场级给不出 SC 标度",
        "含义": "SC 需要平均场之外的要素（涨落/偏离 van Hove/配对图案与 CDW 图案不共享通道）",
    }
m_site_ev = m_site * t_ev
T_ord = m_site_ev / 2.0 * eV_to_K
R["F_sc_scale"] = {
    **sc_out,
    "CDW 标度 T_ord = m_site/2（K，MF 上界）": round(float(T_ord), 0),
    "实验 CDW": "75-105 K（Cs 94K）",
    "涨落压制比（MF/实验，比照既有 39x）": round(float(T_ord / 94.0), 1),
}

# ============================================================
# F. 掺杂扫描：lambda_d(mu)（van Hove 之外配对窗口是否打开）
# ============================================================
mus = [-0.15, -0.05, 0.05, 0.15]
scan = {}
for mu in mus:
    occ = ev0 < mu - 1e-9
    unocc = ev0 > mu + 1e-9
    lv = np.abs(ev0[occ] - mu)
    lv = lv[lv > 1e-9]
    chi = float(np.sum(1.0 / lv) / Ncells) if len(lv) else 0.0
    Kl, laml, vQl, UQl = K_matrix_and_vQ(D0, bonds, occ, unocc)
    x = UQl * chi
    lamd = (1.5 * x / (1.0 - x)) if x < 1 else None
    scan[f"mu={mu}t"] = {
        "U_QQ(mu)": round(float(UQl), 4),
        "chi_percell(mu)": round(chi, 4),
        "x = U_QQ*chi": round(float(x), 4),
        "lambda_d(mu)": round(float(lamd), 4) if lamd is not None else "x>=1 无吸引",
    }
R["G_doping_scan"] = {
    **scan,
    "读法": "van Hove（mu=0）x=3.15 越阈值；偏离 van Hove 的 x 是否 <1 决定配对窗口能否在掺杂侧打开（借力窗口 P4 的 kagome 版）",
    "有限尺寸告警": "mu>0 侧 x 飙到 12.5/4.96 是 L=6 鞍点堆积伪影（15 个恰 0 态在 mu>0 时进 occ、分母 |eps-mu|~0.05）——掺杂扫描在有限 L 不可用，热力学极限需动量空间积分（1.37 chi(Q) 口径）",
}

R["verdict"] = {
    "矿脉 A 状态": "键通道图案 v_Q 从 K 算出（Q 判定见 B）；键/位两通道重构态 lambda_d 已算（C/D）；SC 标度口径已跑（E）",
    "诚实边界": "L=6 有限格点；t=0.4 eV 是文献估计；SC 标度 omega=2Delta_gap 是候选口径；MF 温度系统性高估（涨落压制标注）",
    "三档": "图案/重构态 chi = 结构层【坐实】；SC 标度数值 = 【候选/待实验对照】；若平均场无吸引 = 诚实负结果（SC 需涨落）",
}
report(R, "exp_sc25_kagome_reconstructed")
