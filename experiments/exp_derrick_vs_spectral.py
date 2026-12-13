"""
「质量 = 变分极小值」在 2.0 与 3.0 的对比：Derrick 标度（有平衡）vs 谱作用量（单调）。

核心问题：2.0 的「质量 = 背景割裂能 E_min」能不能在 3.0 的「谱作用量 S=Tr f(D²/Λ²)」上
重新长出「变分极小值」？

验证：
  1. Derrick 标度（2.0 空间缩放 x→Lx）：E(L) = aL·E₂ + bL⁻¹·E₄ 有极小值（平衡）
  2. 谱作用量（3.0 谱缩放 D→cD）：S(c) = f₀a₀Λ⁴c⁻⁴ + f₂a₂Λ²c⁻² + f₄a₄ 单调递减（无平衡）
  3. 质量 = 能隙（π 磁通 D 加交错质量 m 开隙，数值）

关键区别：2.0 的「空间缩放」非均匀（梯度项 ~L 膨胀、Skyrme 项 ~L⁻¹ 收缩，有竞争）；
3.0 的「谱缩放 D→cD」均匀（所有热核项 ~c⁻ᵏ 单调递减，无竞争）。「无绝对尺度」= D→cD
自由 = 谱缩放 = 无 Derrick 平衡 = 无变分极小值质量。

Code: `py -m experiments.exp_derrick_vs_spectral`
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ---------------------------------------------------------------------------
# 1. Derrick 标度（2.0）：空间缩放 x→Lx，E(L) = aL·E₂ + bL⁻¹·E₄ 有极小值
# ---------------------------------------------------------------------------
L, a, b, E2, E4 = sp.symbols('L a b E2 E4', positive=True)

# 能量泛函在缩放下的形式（梯度项 ~L 膨胀，Skyrme 项 ~L⁻¹ 收缩）
E_L = a * L * E2 + b * L**(-1) * E4

dE_dL = sp.diff(E_L, L)
L_star = sp.solve(sp.Eq(dE_dL, 0), L)[0]          # 平衡点
d2E_dL2 = sp.diff(E_L, L, 2)                       # 二阶导判极小值

# 在平衡点的二阶导（代入 L_star）
d2E_at_star = sp.simplify(d2E_dL2.subs(L, L_star))

R["1_derrick_2p0"] = {
    "能量泛函 E(L)": str(E_L),
    "dE/dL = 0 的解 L_*": str(L_star),
    "L_* = √(bE₄/(aE₂))": str(sp.simplify(L_star - sp.sqrt(b * E4 / (a * E2))) == 0),
    "d²E/dL² | L_*（应 >0，极小值）": str(d2E_at_star),
    "有极小值（Derrick 平衡）": bool(sp.simplify(d2E_at_star) > 0),
    "判读": "2.0 的空间缩放 x→Lx 给「L」（膨胀）和「L⁻¹」（收缩）两个竞争项 → 有 Derrick 平衡 → 质量=E_min 非零",
}

# ---------------------------------------------------------------------------
# 2. 谱作用量（3.0）：谱缩放 D→cD，S(c) 单调递减
# ---------------------------------------------------------------------------
c, f0, f2, f4, a0, a2, a4, Lam = sp.symbols('c f0 f2 f4 a0 a2 a4 Lambda', positive=True)

# 谱作用量热核展开，D→cD（等价于 Λ→Λ/c）
S_c = f0 * a0 * Lam**4 * c**(-4) + f2 * a2 * Lam**2 * c**(-2) + f4 * a4

dS_dc = sp.diff(S_c, c)
dS_dc_simplified = sp.simplify(dS_dc)

R["2_spectral_3p0"] = {
    "谱作用量 S(c)": str(S_c),
    "dS/dc": str(dS_dc_simplified),
    "dS/dc 每项符号": "全负（-4f₀a₀Λ⁴c⁻⁵、-2f₂a₂Λ²c⁻³）",
    "单调递减（无平衡）": bool(sp.simplify(dS_dc) < 0),
    "判读": "3.0 的谱缩放 D→cD 是「整体缩放」，所有热核项都 ~c⁻ᵏ 单调递减 → 无 Derrick 平衡 → 无变分极小值质量",
}

# 数值印证：画 S(c) 和 E(L) 的对比（单调 vs 有极小值）
cs = np.linspace(0.5, 5.0, 200)
Ls = np.linspace(0.5, 5.0, 200)
# S(c) = c^-4 + c^-2 + 1（取 f0 a0 Λ^4 = f2 a2 Λ^2 = f4 a4 = 1）
S_vals = cs**(-4) + cs**(-2) + 1
# E(L) = L + L^-1（取 aE2 = bE4 = 1）
E_vals = Ls + Ls**(-1)

S_min_idx = int(np.argmin(S_vals))    # S 的最小值在 c 最大处（单调）
E_min_idx = int(np.argmin(E_vals))    # E 的最小值在 L≈1 处（平衡）

R["3_numeric_contrast"] = {
    "S(c) 最小值在 c =": f"{cs[S_min_idx]:.2f}（右端点 = 单调递减，无极小）",
    "E(L) 最小值在 L =": f"{Ls[E_min_idx]:.2f}（≈1 = Derrick 平衡点）",
    "对比": "S(c) 单调递减（最小在右端点）、E(L) 有极小值（在 L≈1）——3.0 谱缩放无平衡，2.0 空间缩放有平衡",
}

# ---------------------------------------------------------------------------
# 4. 质量 = 能隙（π 磁通 D 加交错质量 m 开隙，数值）
# ---------------------------------------------------------------------------
def pi_flux_D(L):
    """2D π 磁通 torus（L×L），实对称，π 磁通相位。"""
    N = L * L
    D = np.zeros((N, N))
    for i in range(L):
        for j in range(L):
            idx = i * L + j
            # 水平跃迁（相位 1）
            D[idx, i * L + ((j + 1) % L)] = 1.0
            # 垂直跃迁（相位 (-1)^j = π 磁通）
            D[idx, ((i + 1) % L) * L + j] = (-1.0) ** j
    D = (D + D.T) / 2   # 对称化
    return D

def gap_with_mass(D, m):
    """加交错质量 m·(-1)^(i+j) 后的能隙（最小 |本征值|）。"""
    N = D.shape[0]
    L = int(np.sqrt(N))
    staggered = np.array([(-1.0) ** (i // L + i % L) for i in range(N)])
    H = D + m * np.diag(staggered)
    ev = np.linalg.eigvalsh(H)
    return float(min(abs(ev)))

D = pi_flux_D(8)   # 8×8 torus，N=64
gap_0 = gap_with_mass(D, 0.0)
gap_01 = gap_with_mass(D, 0.1)
gap_05 = gap_with_mass(D, 0.5)

R["4_mass_gap_piflux"] = {
    "能隙（m=0，π 磁通无交错质量）": f"{gap_0:.6e}（≈0 = Dirac 点无质量）",
    "能隙（m=0.1）": f"{gap_01:.6f}",
    "能隙（m=0.5）": f"{gap_05:.6f}",
    "能隙 ≈ m（交错质量 = 质量）": bool(abs(gap_01 - 0.1) < 0.02 and abs(gap_05 - 0.5) < 0.02),
    "判读": "质量 = 交错质量 m 开的能隙；m 是「手放」的（破手征的参数），能隙² = 2−δ_N 是「无量纲」的",
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "核心区别": {
        "2.0 空间缩放 x→Lx": "非均匀（梯度项 ~L、Skyrme 项 ~L⁻¹）→ 有 Derrick 平衡 → 质量=E_min 非零",
        "3.0 谱缩放 D→cD": "均匀（所有热核项 ~c⁻ᵏ）→ 单调递减 → 无平衡 → 无变分极小值质量",
    },
    "无绝对尺度的作用": "无绝对尺度 = D→cD 自由 = 谱缩放 = 无 Derrick 平衡 = 变分极小值质量做不出",
    "质量 = 能隙 的现状": "能隙 = 交错质量 m（手放）+ 能隙² = 2−δ_N（无量纲结构）——「质量=变分极小值」在 3.0 里退回成「质量=能隙（手放 m，无量纲）」",
    "诚实结论": "2.0 的「质量=背景割裂能（变分极小值）」在 3.0 谱作用量上【做不出 Derrick 平衡】——因为 3.0 的缩放是「谱缩放」（均匀），不是「空间缩放」（非均匀）。质量在 3.0 里只能是「能隙 = 手放 m × 无量纲 2−δ_N」，有量纲仍需 Λ（手放）",
}
report(R, "exp_derrick_vs_spectral")
