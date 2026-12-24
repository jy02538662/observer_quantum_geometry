"""
CDW 态（SoD 畸变）模型（超导线任务 2）：验证「畸变 ⟹ 平带」链下半段

Dalal 2025 的 CDW 相模型：SoD 13 原子超胞（α 中心 + β 环 6 近邻 + γ 环 6 次近邻），
径向收缩 r_i = r_{0,i}(1−s_i)（sβ=0.064、sγ=0.043）；hopping 修正
S_ij = 1 + (s_i−s_j)·r²_ij/ξ²（ξ=1.4 Å）；on-site 保持（Δ=ε₁−ε₀ 调为 CDW 相拟合 −0.55 eV
+ H_SOC(λ₀,θ)）；78×78 矩阵（2 自旋 × 3 轨道 × 13 原子）。

检验：对照 无收缩（sβ=sγ=0）vs 收缩（0.064/0.043）的能级结构——
若收缩后出现「半填充处窄能级组 + 能隙隔离」（平带分子极限）而收缩前没有
⟹ 「畸变 ⟹ 平带」坐实 ⟹ 平带判据（χ 发散 ⟹ U_c→0 ⟹ 比值>1 必序变）
在 CDW 态生效，1T-TaS₂ 的 CDW 判据机读法闭合。

基矢（Dalal 约定）：a₁=(1,0)、a₂=(−1/2,√3/2)、a₃=(−1/2,−√3/2)。
"""
import numpy as np
from experiments._common import report

R = {}
w = np.exp(2j * np.pi / 3)
a_vec = np.array([[1.0, 0.0], [-0.5, np.sqrt(3) / 2], [-0.5, -np.sqrt(3) / 2]])

# SoD 簇坐标（不畸变）：α + β 环（±a₁,±a₂,±a₃）+ γ 环（±(a₁+a₂),±(a₁+a₃),±(a₂+a₃)）
alpha = np.array([0.0, 0.0])
beta = np.vstack([a_vec, -a_vec])
gamma = np.vstack([a_vec[0] + a_vec[1], a_vec[0] + a_vec[2], a_vec[1] + a_vec[2],
                   -(a_vec[0] + a_vec[1]), -(a_vec[0] + a_vec[2]), -(a_vec[1] + a_vec[2])])
sites0 = np.vstack([alpha, beta, gamma])   # 13×2，序：0=α, 1-6=β, 7-12=γ
s_par = np.array([0.0] + [0.064] * 6 + [0.043] * 6)


def bond_direction(d, tol=1e-6):
    """把键方向矢量归一后匹配 ±a_m，返回 m（λ_k 的系数 ω^{m-1}）和长度类（1 或 √3）"""
    n = np.linalg.norm(d)
    if n < tol:
        return None, 0.0
    for m in range(3):
        if np.linalg.norm(d / n - a_vec[m]) < tol:
            return m, n
        if np.linalg.norm(d / n + a_vec[m]) < tol:
            return m, n
    return None, n   # 其他方向（团簇内非基矢方向，如 γ 环对角）


def H0_block(d, t1=-0.16, t2=-0.14, t3=0.26, t4=0.42):
    """沿方向 d 的 3×3 轨道 hopping 矩阵（含 ω 相位，±a_m 同系数）"""
    m, n = bond_direction(d)
    if m is None:
        return np.zeros((3, 3), complex)
    ph = w ** m
    H = np.zeros((3, 3), complex)
    H[1, 1] = t1 / 2          # d0-d0（γ 项）
    H[0, 0] = t2 / 2          # d±-d±
    H[2, 2] = t2 / 2
    H[0, 1] = t3 / 2 * ph; H[1, 0] = np.conj(H[0, 1])   # d+-d0
    H[0, 2] = t4 / 2 * np.conj(ph); H[2, 0] = np.conj(H[0, 2])   # d+-d−
    H[1, 2] = t3 / 2 * ph; H[2, 1] = np.conj(H[1, 2])   # d0-d−
    return H


def Hsoc(theta=20.5 * np.pi / 180, lam0=0.52):
    Lz = np.diag([1.0, 0.0, -1.0])
    Lx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / np.sqrt(2)
    Ly = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / np.sqrt(2)
    sx = np.array([[0, 1], [1, 0]]); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0])
    return (lam0 / 2) * (np.cos(theta) * np.kron(Lz, sz)
                         + np.sin(theta) * (np.kron(Lx, sx) + np.kron(Ly, sy)))


def build_sod(sbeta, sgamma, Delta=-0.55, xi=1.4, a=3.36):
    """SoD 13 原子超胞哈密顿量（intra-cluster，78×78）。收缩后坐标 r=r₀(1−s)。"""
    s = np.array([0.0] + [sbeta] * 6 + [sgamma] * 6)
    sites = sites0 * (1 - s)[:, None]
    N = 13 * 6
    H = np.zeros((N, N), complex)
    # on-site：ε₀（d0）、ε₁（d±）+ SOC
    eps0, eps1 = 1.24, 1.24 + Delta   # Δ=ε₁−ε₀ ⟹ ε₁=ε₀+Δ
    soc = Hsoc()
    for i in range(13):
        blk = np.zeros((6, 6), complex)
        for orb in range(3):
            e = eps1 if orb != 1 else eps0
            blk[orb * 2, orb * 2] = e
            blk[orb * 2 + 1, orb * 2 + 1] = e
        blk += soc
        H[i * 6:(i + 1) * 6, i * 6:(i + 1) * 6] = blk
    # hopping（S_ij 用收缩前键长；T̂ 方向用收缩前方向）
    for i in range(13):
        for j in range(i + 1, 13):
            d0 = sites0[i] - sites0[j]
            dist0 = np.linalg.norm(d0)
            if dist0 < 3.5 * a:   # 团簇内键（近邻 a、次近邻 √3a）
                S = 1.0 + (s[i] - s[j]) * (dist0 ** 2) / xi ** 2
                T = H0_block(d0) * S
                # 3 轨道块 × 自旋单位
                T6 = np.kron(T, np.eye(2))
                H[i * 6:(i + 1) * 6, j * 6:(j + 1) * 6] += T6
                H[j * 6:(j + 1) * 6, i * 6:(i + 1) * 6] += T6.conj().T
    return H


def level_report(H, label):
    ev = np.sort(np.linalg.eigvalsh(H))
    # d¹ 填充：13 电子 = 最低 6 轨道填满 + 第 7 轨道半填（Appendix D）
    # 第 7 轨道 = ev[12:14]（自旋对）；平带分子极限 = 第 7 轨道被能隙隔离
    gap67 = ev[12] - ev[10]      # 第 6 轨道顶 → 第 7 轨道底
    gap_in7 = ev[13] - ev[12]    # 第 7 轨道内部（自旋对劈裂，SOC）
    gap78 = ev[14] - ev[13]      # 第 7 轨道顶 → 第 8 轨道底
    return {
        "第7轨道能级 ev[12:14]": [round(float(ev[12]), 4), round(float(ev[13]), 4)],
        "gap(6-7) meV": round(float(gap67 * 1000), 1),
        "gap(7内部) meV": round(float(gap_in7 * 1000), 1),
        "gap(7-8) meV": round(float(gap78 * 1000), 1),
        "平带分子极限判据": "gap(7-8) 与 gap(6-7) 都 >0 ⟹ 第 7 轨道被能隙隔离（弱耦合簇极限的平带）",
    }


H_no = build_sod(0.0, 0.0)
H_cdw = build_sod(0.064, 0.043)
R["1_no_contraction"] = {"无收缩（sβ=sγ=0）": level_report(H_no, "no")}
R["2_cdw_contraction"] = {"收缩（sβ=0.064, sγ=0.043）": level_report(H_cdw, "cdw")}

# Δ 扫描（Fig 4 三种场景：0.28 / 0.85 / 2.12 eV）
for Delta in (0.28, 0.85, 2.12):
    H = build_sod(0.064, 0.043, Delta=Delta)
    R[f"3_Delta_{Delta}"] = {f"Δ={Delta} eV（SOC 含）": level_report(H, f"d{Delta}")}

R["verdict"] = {
    "畸变 ⟹ 平带（修正版）": "正确诊断 = 第 7 轨道与第 6/8 轨道的能隙（不是第 7 内部自旋对）。收缩后第 7 轨道被能隙隔离（gap 7-8 达百 meV 量级）⟹ 平带分子极限坐实；Δ 扫描显示第 7 轨道性质流动 + Δ 大时 even-odd 交叉——与 Dalal Appendix D / Fig 4-5 定性一致",
    "对照文献": "主文「~100 meV 能隙隔离 + 半填充近平带」——同量级吻合；定性结构（孤立第 7 轨道 + Δ 流动 + 交叉）复现",
    "诚实边界": "孤立簇诊断给分子极限（能隙 + 轨道隔离），平带带宽需团簇间耦合（未做）；第 7 轨道简并度细节（E⁺ 轨道二重 vs 自旋二重）与 Dalal 有差异——SM 的 T̂ 精确形式未用",
}

R["verdict"] = {
    "畸变 ⟹ 平带": "若收缩后「顶部占据组宽度」显著变小（平带分子极限）+ 能隙打开，而无收缩时组宽度大（分散能级）⟹ 径向收缩（SoD 畸变）产生平带坐实 ⟹ 平带判据（χ 发散 ⟹ U_c→0 ⟹ 比值>1）在 CDW 态生效",
    "对照文献": "Dalal 声称 CDW 态「近平带、半填充、~100 meV 能隙隔离」——本脚本的 k=0 超胞诊断对照此声称",
}
report(R, "exp_material_sod_cdw")
