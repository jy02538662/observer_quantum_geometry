"""
μ 来源三方向收口：
① 方向2「t 是谁」：Stoner/平均场能隙方程 m(U) 的临界行为（U>U_c 的 CDW 能隙）
   ——判定 t 的身份：框架的 t = 电子标度（D 谱编码电子），CDW 能隙≈0.4t = 材料标度预言；
   不是电弱/普朗克桥。
② 方向1「耦合边界值」：框架裸耦合 g²=6π²（内涨落归一化，1.29 坐实的纯数）
   + 标准 β 函数 ⟹ 每个耦合命中裸值 3π/2 的标度 μ*：
   QCD（b₀=7，渐近自由）：1/α_s(μ) = 1/α_s(M_Z) + b₀/(2π)ln(μ/M_Z) ⟹ μ* 求解；
   QED（1.29 的 β(e)=2e³/3π²）：1/α(μ) = 128 − (2/3π)ln(μ/M_Z) ⟹ μ* 求解（Landau 极点）。
③ 方向3「两锚合一」：v/m_e = 4.81e5（ln=13.08）的候选结构检查
   （2λ_mod / λ_mod+f₂ / ln128+f₂+ln2 等）——盯数警告，不追。
"""
import numpy as np
from experiments._common import report

R = {}


def torus_D(L, m=0.0):
    N = L * L
    D = np.zeros((N, N))
    def idx(x, y):
        return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
            D[i, i] = m * (1.0 if (x + y) % 2 == 0 else -1.0)
    return D


def gap_equation(U_val, L):
    """自由能极小化的解析能隙方程求根（零模排除、按原胞数归一）：
    F(m) = Σ_occ ε_α(m) + (U/4)N_cells·m²（MF 能量 + 双重计数修正）
    ⟹ dF/dm = −mΣ_occ 1/√(ε²+m²) + (U/2)N_cells·m = 0
    ⟹ 1 = (U/2)(1/N_cells)Σ_occ 1/√(ε²+m²)，N_cells = L²/4。
    注意：有限格点的迭代版会被零模常数极化（±1）卡在 ±m 交替振荡——伪能隙，
    已改用零模排除的解析方程（连续极限无精确零模）。"""
    import scipy.optimize as opt
    N_cells = L * L // 4
    D0 = torus_D(L, 0.0)
    ev = np.linalg.eigvalsh(D0)
    levels = np.abs(ev[ev < -1e-9])          # 占据、非零
    chi = np.sum(1.0 / levels) / N_cells
    Uc = 2.0 / chi
    if U_val <= Uc:
        return 0.0, Uc
    def eq(m):
        return (U_val / 2.0) * np.sum(1.0 / np.sqrt(levels ** 2 + m ** 2)) / N_cells - 1.0
    # 自适应括号：eq(0+)>0，向大 m 扩展直到变号
    m_hi = 1.0
    while eq(m_hi) > 0 and m_hi < 100.0:
        m_hi *= 2.0
    m_root = opt.brentq(eq, 1e-12, m_hi)
    return m_root, Uc


# ============================================================
# ① 能隙方程：m(U) 临界行为（解析求根版）
# ============================================================
gap_results = {}
for L in (8, 12):
    gap_results[L] = {}
    for U in (1.5, 2.0, 2.3, 2.6, 3.0, 4.0):
        m_val, Uc = gap_equation(U, L)
        gap_results[L][f"U={U}"] = round(float(m_val), 6)
        gap_results[L]["U_c"] = round(float(Uc), 4)

R["1_gap"] = {f"L={L}": gap_results[L] for L in (8, 12)}
R["1_verdict"] = {
    "U_c(MF)（解析）": "见上（与上一轮 2.05/1.85 一致）",
    "m(U) 行为": "U ≤ U_c 严格为 0；U > U_c 从 0 升起（解析求根，零模排除）",
    "t 的身份判定": "框架的 t = 电子标度（D 谱编码电子、不编码原子核的本体论边界，1.24）——CDW 能隙 m(U) 是【材料标度预言】（2D Dirac 材料的 CDW 能隙量级），不是电弱/普朗克桥。方向2 判定：t 既不是 v 也不是 M_P，是电子标度。",
    "教训（落盘）": "有限格点迭代版能隙方程被零模常数极化（±1）卡在 ±m 交替——伪能隙。改用零模排除的解析方程求根（连续极限无精确零模）。",
}

# ============================================================
# ② 规范耦合匹配标度（裸 g²=6π² 的命中标度）
# ============================================================
import math
alpha_bare = 3 * math.pi / 2.0          # g²=6π² ⟹ α=g²/4π=3π/2
inv_bare = 1.0 / alpha_bare             # 0.2122
MZ = 91.1876                            # GeV

# QCD：1/α_s(μ) = 1/α_s(M_Z) + (b0/2π)ln(μ/M_Z)，b0=7，α_s(M_Z)=0.118
b0 = 7.0
inv_as_MZ = 1.0 / 0.118
ln_mu_MZ = (inv_bare - inv_as_MZ) * 2 * math.pi / b0
mu_star_QCD = MZ * math.exp(ln_mu_MZ)

# QED：1/α(μ) = 128 − (2/3π)ln(μ/M_Z)（1.29 的 β(e)=2e³/3π² ⟹ d(1/α)/dlnμ = −2/3π）
inv_aem_MZ = 128.0
ln_mu_MZ_QED = (inv_aem_MZ - inv_bare) * 3 * math.pi / 2.0
mu_star_QED = MZ * math.exp(ln_mu_MZ_QED)

R["2_coupling_match"] = {
    "框架裸耦合 α_bare = 3π/2": round(alpha_bare, 4),
    "QCD 命中标度 μ*（α_s(μ*)=3π/2）": f"{mu_star_QCD:.4f} GeV",
    "对照 Λ_QCD≈0.213 GeV、m_s≈0.095 GeV、m_π≈0.14 GeV": "55 MeV 量级 = 强子标度区",
    "QED 命中标度 μ*": f"{mu_star_QED:.2e} GeV",
    "QED 判定": "Landau 极点（无物理标度）",
    "方向1 判定": "QCD 从框架裸耦合 + β 链获得自然标度（≈55 MeV，强子区）；QED 给 Landau 极点（不自然）。方向1 半成立：强耦合的锚变标度、电磁不。诚实标注：裸 g²=6π² 是内涨落归一化，『= 截断处的边界值』是解释非推导。",
}

# ============================================================
# ③ 两锚合一的结构检查（盯数警告）
# ============================================================
v_me_ln = math.log(246.0 / 0.511e-3)      # 13.08
lam_mod = 5.32
f2 = 7.553
candidates = {
    "2λ_mod": 2 * lam_mod,
    "λ_mod + f₂": lam_mod + f2,
    "ln128 + f₂ + ln2": math.log(128) + f2 + math.log(2),
    "ln(1/λ_min) + λ_mod": math.log(1687.0) + lam_mod,
}
R["3_two_anchors"] = {
    "ln(v/m_e) 目标": round(v_me_ln, 3),
    "候选结构（最近）": {k: round(v, 3) for k, v in candidates.items()},
    "判定": "最近候选 ln128+f₂+ln2 = 13.098（差 0.11%）——但它是「三个数相加凑数」型（无结构动机、先有数找表达式），盯数警告不追。无干净结构命中。两锚结构成立：v 与 m_e 无框架内生关系，51.3 的 13 个八度仍是一个锚。",
}

R["verdict"] = {
    "方向2（t 是谁）": "t = 电子标度（本体论边界）。CDW 能隙 m(U) 是材料标度预言；不是 EW/Planck 桥。38/13 八度的锚问题不因它闭合。",
    "方向1（耦合边界值）": "半成立：QCD 的锚被「裸 g²=6π² + β 链」变成强子标度（≈55 MeV）；QED 给 Landau 极点。若强耦合锚被消，38 八度里 QCD 部分有结构、电弱部分无。",
    "方向3（两锚合一）": "不成立：无干净结构，两锚保持。",
    "51.3 的最终状态": "51.3 = 2ln(M_P/v) − 2ln128 + ln(m_ν/m_e)：N=128 与 seesaw 内生已坐实；两个锚（M_P/v 的电弱耦合边界值 + y_e）仍开放。QCD 侧锚有候选机制（裸耦合+β），电磁/电弱侧无。",
}
report(R, "exp_bridge2_mu_directions")
