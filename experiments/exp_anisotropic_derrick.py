"""
「尺度（径向）× 角度（角向 S²）」的非均匀缩放 → Derrick 平衡（质量 = 变分极小值）。

核心问题：把「尺度」（径向，模流 log ρ）和「角度」（角向，断裂 S²）当成两个不同量纲，
做「非均匀缩放」（缩放径向 λ→Lλ，不缩放角向 θ），能不能给出 Derrick 平衡（能量有极小值）？

关键洞察（用户）：
  框架的「空间」= 径向（尺度 λ，1 维）× 角向（S²，2 维），两者量纲不同。
  「均匀缩放」D→cD 是「谱缩放」（径向、角向一起缩放）→ 单调，无平衡（已坐实）。
  「非均匀缩放」λ→Lλ 只缩放径向 → 径向梯度项收缩、角向梯度项膨胀 → 竞争 → Derrick 平衡。

推导：
  能量 E = (a/2)∫|∂_λ n|² + (b/2)∫|∂_θ n|²（径向梯度 + 角向梯度）
  非均匀缩放 λ→Lλ：
    径向梯度项：∂_λ n → (1/L)∂_λ n，dλ → L dλ  ⟹  ~L⁻¹（收缩）
    角向梯度项：∂_θ n 不变，dλ → L dλ         ⟹  ~L¹（膨胀）
  ⟹ E(L) = L⁻¹ E_rad + L¹ E_ang（有竞争）
  ⟹ dE/dL = 0 给 L_* = √(E_rad/E_ang)，E_* = 2√(E_rad E_ang)（非零极小值 = 质量）

Code: `py -m experiments.exp_anisotropic_derrick`
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ---------------------------------------------------------------------------
# 1. 非均匀缩放（λ→Lλ，θ 不缩放）的缩放幂次（sympy 符号验证）
# ---------------------------------------------------------------------------
L = sp.symbols('L', positive=True)

# 径向梯度项：|∂_λ n|²，λ→Lλ ⟹ ∂_λ→(1/L)∂_λ，dλ→L dλ
radial_scaling = sp.simplify((1 / L)**2 * L)      # (1/L)² · L = L⁻¹
# 角向梯度项：|∂_θ n|²，θ 不缩放 ⟹ ∂_θ 不变，dλ→L dλ
angular_scaling = sp.simplify(1 * L)              # 1 · L = L¹

R["1_scaling_powers"] = {
    "径向梯度项（λ→Lλ）缩放幂次": f"L^{sp.simplify(sp.log(radial_scaling, L))}（收缩）",
    "角向梯度项（θ 不缩放）缩放幂次": f"L^{sp.simplify(sp.log(angular_scaling, L))}（膨胀）",
    "径向 ~ L⁻¹": bool(sp.simplify(radial_scaling - L**(-1)) == 0),
    "角向 ~ L¹": bool(sp.simplify(angular_scaling - L) == 0),
    "判读": "非均匀缩放（缩放径向不缩放角向）给「径向收缩 L⁻¹ + 角向膨胀 L¹」——有竞争（正负幂次）",
}

# ---------------------------------------------------------------------------
# 2. Derrick 平衡（E(L) = L⁻¹ E_rad + L¹ E_ang 有极小值，sympy）
# ---------------------------------------------------------------------------
E_rad, E_ang = sp.symbols('E_rad E_ang', positive=True)

E_L = L**(-1) * E_rad + L * E_ang          # 径向收缩 + 角向膨胀
dE_dL = sp.diff(E_L, L)
L_star = sp.solve(sp.Eq(dE_dL, 0), L)[0]   # 平衡点
d2E_dL2 = sp.diff(E_L, L, 2)
d2E_at_star = sp.simplify(d2E_dL2.subs(L, L_star))
E_star = sp.simplify(E_L.subs(L, L_star))

R["2_derrick_balance"] = {
    "能量 E(L)": str(E_L),
    "dE/dL = 0 的解 L_*": str(L_star),
    "L_* = √(E_rad/E_ang)": bool(sp.simplify(L_star - sp.sqrt(E_rad / E_ang)) == 0),
    "d²E/dL² | L_*（应 >0，极小值）": str(d2E_at_star),
    "有极小值（Derrick 平衡）": bool(sp.simplify(d2E_at_star) > 0),
    "极小值 E_* = 2√(E_rad E_ang)": str(E_star),
    "质量 = E_min 非零": bool(sp.simplify(E_star - 2 * sp.sqrt(E_rad * E_ang)) == 0),
}

# ---------------------------------------------------------------------------
# 3. 数值对比：均匀缩放（单调）vs 非均匀缩放（有极小值）
# ---------------------------------------------------------------------------
Ls = np.linspace(0.3, 5.0, 300)
# 均匀缩放（谱缩放 D→cD）：S(c) = c⁻⁴ + c⁻² + 1（单调递减，参考 exp_derrick_vs_spectral）
S_vals = Ls**(-4) + Ls**(-2) + 1
# 非均匀缩放：E(L) = L⁻¹ + L¹（取 E_rad = E_ang = 1）
E_vals = Ls**(-1) + Ls**(1)

S_min_idx = int(np.argmin(S_vals))
E_min_idx = int(np.argmin(E_vals))

R["3_numeric_contrast"] = {
    "均匀缩放 S(c) 最小值在 c =": f"{Ls[S_min_idx]:.2f}（右端点 = 单调，无平衡）",
    "非均匀缩放 E(L) 最小值在 L =": f"{Ls[E_min_idx]:.2f}（≈1 = Derrick 平衡点）",
    "对比": "均匀缩放（谱缩放）单调无平衡；非均匀缩放（尺度缩放、角度不缩放）有极小值——这正是「质量=变分极小值」能长出来的关键",
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "核心结论": {
        "均匀缩放 D→cD": "谱缩放（径向、角向一起缩放）→ 单调递减 → 无 Derrick 平衡 → 无质量",
        "非均匀缩放 λ→Lλ": "只缩放径向（尺度），不缩放角向（S²）→ 径向梯度项 L⁻¹ + 角向梯度项 L¹ → 竞争 → Derrick 平衡 → 质量 = E_min = 2√(E_rad E_ang) 非零",
    },
    "物理图景": "质量 = 「尺度方向（径向梯度，想收缩）」与「角度方向（角向梯度，想膨胀）」的平衡——尺度想高分辨率（收缩），角度想多方向（膨胀），平衡点就是质量",
    "根源": "「尺度」（模流 log ρ）和「角度」（断裂 S²）量纲不同 ⟹ 非均匀缩放 ⟹ 竞争 ⟹ Derrick 平衡。框架之前把两者混成「谱」⟹ 均匀缩放 ⟹ 无平衡",
    "对「质量=变分极小值」的意义": "把「尺度」和「角度」区分开（不混成谱），「质量=变分极小值」（Derrick 平衡）就能在 3.0 里重新长出——这正是「空间生成 = 付费桥 2」的具体机制",
    "诚实边界": "这是「量纲分析 + Derrick 标度」的推导（sympy 坐实），但「径向=尺度、角向=S² 的具体能量泛函形式」是「类比 2.0」的，不是从 D 严格推出的。真正要做的是从谱作用量 S=Tr f(D²/Λ²) 里，把「径向梯度项」和「角向梯度项」分出来",
}
report(R, "exp_anisotropic_derrick")
