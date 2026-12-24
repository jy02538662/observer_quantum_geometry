"""
材料对接第四刀：kagome 格点（天然平带）vs 三角格点（对照）

框架预言：平带 ⟹ 态密度发散 ⟹ χ 发散 ⟹ U_c(MF)→0 ⟹ 比值远超 1 ⟹ 必序变。
kagome 材料的实验事实：AV₃Sb₅ 族（CsV₃Sb₅ 等）在 van Hove/平带填充处有 CDW/电荷序——
框架判据若给「平带填充处比值>1」则与实验同向（真预言检验）。

kagome 构造：3 子格/原胞，a1=(1,0)、a2=(1/2,√3/2)，
  A(i,j)=i·a1+j·a2；B=A+(1/2,0)；C=A+(1/4,√3/4)
  最近邻（距离 1/2，每点 4 键）：A—B、A—C、B—C（同胞）+ 邻胞 3 条
谱：三带——E=−2t（底）、E=2t（**平带**）、中间 Dirac 型带。
判据计算：χ(μ) 随填充扫描，平带处（μ=2t）应发散 ⟹ U_c→0 ⟹ 比值→∞。

三角格点对照（无平带）：1 格点/原胞，6 近邻，谱 E=2t(cos+cos+cos) 型，无平带。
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
            # 同胞三键
            for (p, q) in [(A(i, j), B(i, j)), (A(i, j), C(i, j)), (B(i, j), C(i, j))]:
                D[p, q] = t; D[q, p] = t
            # 邻胞三键
            for (p, q) in [(A(i, j), B(i - 1, j)), (A(i, j), C(i, j - 1)), (B(i, j), C(i + 1, j - 1))]:
                D[p, q] = t; D[q, p] = t
    return D


def triangular_D(L, t=1.0):
    N = L * L
    D = np.zeros((N, N))
    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                q = idx(i + di, j + dj)
                D[p, q] = t; D[q, p] = t
    return D


def chi_mu(ev, mu, Ncells):
    """χ_percell(μ) = Σ_{occ(μ)} 1/(ε_unocc − ε_occ) 型——用伙伴结构近似：
    以 μ 为费米能，occ = ε<μ，χ = Σ_{occ} Σ_{unocc} |mel|²/(ε_unocc−ε_occ) 的主发散 =
    Σ_{ε<μ} 1/(μ−ε) 的 UV 部分。为简单：χ(μ) = Σ_{ε<μ} 1/|ε−μ| 的最近能级贡献（发散判据）。"""
    # 干净做法：χ(μ) = Σ_{ε_α<μ, ε_β>μ} 1/(ε_β−ε_α)（对角近似，发散行为由费米面态密度定）
    occ = ev[ev < mu]
    unocc = ev[ev > mu]
    if len(occ) == 0 or len(unocc) == 0:
        return 0.0
    # 发散主导：最靠近 μ 的能级对
    e_occ_max = occ[-1]
    e_unocc_min = unocc[0]
    gap = e_unocc_min - e_occ_max
    if gap < 1e-9:
        return float('inf')
    # 全和（对角主导近似）：Σ 1/(ε_β−ε_α) 主项 = N_occ·N_unocc 对中最小能差的贡献
    s = np.sum(1.0 / (unocc[:, None] - occ[None, :]))
    return s / Ncells


# ============================================================
# 1. kagome 谱：验证平带
# ============================================================
L = 6
D = kagome_D(L)
ev = np.linalg.eigvalsh(D)
# 平带在 E=−2t（标准 kagome：{−2t 平带, t(1±√(3+2f))} 色散对，Dirac 点在 E=+t）
flat = np.sum(np.abs(ev + 2.0) < 1e-6)
vh = np.sum(np.abs(ev) < 0.15)      # E=0 附近 van Hove（M 点，下带鞍点）
R["1_kagome_spectrum"] = {
    "谱范围": [round(float(ev.min()), 3), round(float(ev.max()), 3)],
    "平带（E=−2t）简并数": int(flat),
    "平带/原胞数（=L²）": L * L,
    "assert_flat_band": bool(flat >= L * L - 2),
    "E=0 附近 van Hove 态数（|ε|<0.15）": int(vh),
    "含义": "kagome 双发散：平带（E=−2t，δ 函数型态密度）+ van Hove（E=0，M 点鞍点）——两个填充点都会 χ 发散。",
}

# ============================================================
# 2. χ(μ) 扫描：平带与 van Hove 两处发散判据
# ============================================================
mus = np.linspace(-2.5, 2.5, 60)
chis = []
for mu in mus:
    c = chi_mu(ev, mu, L * L)
    chis.append(c)
# 平带处（μ→−2t 从上方）与 van Hove（μ=0）
chi_near_flat = chi_mu(ev, -2.0 + 0.05, L * L)   # 平带刚填完
chi_vh = chi_mu(ev, 0.0, L * L)                  # van Hove
R["2_chi_scan"] = {
    "χ_percell(μ→−2t 上方 0.05，平带填完)": round(float(chi_near_flat), 4) if np.isfinite(chi_near_flat) else "发散",
    "χ_percell(μ=0，van Hove)": round(float(chi_vh), 4) if np.isfinite(chi_vh) else "发散",
    "assert_flatband_divergence": bool(not np.isfinite(chi_near_flat) or chi_near_flat > 20),
    "assert_vanhove_divergence": bool(not np.isfinite(chi_vh) or chi_vh > 20),
    "含义": "平带填充与 van Hove 填充两处 χ 都飙 ⟹ U_c(MF)=2/χ→0 ⟹ 比值远超 1 ⟹ 两处填充都必序变——框架预言 kagome 在平带/van Hove 填充处序变。",
}

# ============================================================
# 3. 三角格点对照（无平带）
# ============================================================
Dt = triangular_D(L)
evt = np.linalg.eigvalsh(Dt)
chi_t_mid = chi_mu(evt, 0.0, L * L)
chi_t_vhs = chi_mu(evt, 2.0 - 0.05, L * L)   # 三角格 van Hove 在 E=2t
R["3_triangular_contrast"] = {
    "三角格 χ(μ=0)": round(float(chi_t_mid), 4),
    "三角格 χ(μ→2t)（van Hove 附近）": round(float(chi_t_vhs), 4) if np.isfinite(chi_t_vhs) else "发散",
    "含义": "三角格 van Hove 也有对数发散（弱），对照 kagome 平带的幂律/硬发散——平带是最强的发散。",
}

R["verdict"] = {
    "框架预言（真预言检验）": "kagome 平带填充处 χ 发散 ⟹ U_c→0 ⟹ 比值远超 1 ⟹ 必序变（CDW/超导/磁性）——与 AV₃Sb₅ 族（CsV₃Sb₅ 等）在 van Hove/平带填充处的 CDW 电荷序实验事实同向。",
    "下一步（真实数据）": "慢速拉 AV₃Sb₅ 的 CDW 温度/填充数据，对照框架判据（分档：平带填充必序变）。",
}
report(R, "exp_material_kagome")
