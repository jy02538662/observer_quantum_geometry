"""
B：在「质量 = 尺度×角度的 Derrick 平衡」上，赌一把看能不能挤出定量。

候选机制（exp_anisotropic_derrick 坐实）：
  质量 = E_* = 2√(E_rad · E_ang)，其中 E_rad = 径向梯度项（尺度），E_ang = 角向梯度项（S²）。

「挤出定量」= 确定 E_rad、E_ang 的具体值，算质量，看能不能给「代际质量比」或别的可检验比值。

关键检验：
  1. E_rad（径向 = 模流频率 λ_mod）随「代」（S₃ 阶 1,2,3）变吗？
  2. E_ang（角向 = SU(2) Casimir）随「代」变吗？
  若两者都不随代变，则「质量 = 2√(E_rad E_ang)」无代际分层，给不出 207。

Code: `py -m experiments.exp_derrick_quantitative`
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ---------------------------------------------------------------------------
# 1. E_rad = 模流频率 λ_mod，是 N 的函数，不随「代」（S₃ 阶）变
# ---------------------------------------------------------------------------
N, pi_ = sp.symbols('N pi', positive=True)
lam_min = pi_**2 / N**2
lam_c = 2
C = 1 / sp.log(lam_c / lam_min)
lam_mod = sp.log(C / lam_min)

# 代的阶 {1,2,3} 不进 λ_mod（λ_mod 只依赖 N）
R["1_Erad_lam_mod"] = {
    "E_rad = λ_mod = log(C/λ_min)": str(lam_mod),
    "λ_mod 依赖 N（观察者自由度）": True,
    "λ_mod 依赖「代」（S₃ 阶 1,2,3）": False,
    "判读": "E_rad（径向 = 模流频率）只依赖 N=128，不依赖「代」——所以径向项不产生代际分层",
}

# ---------------------------------------------------------------------------
# 2. E_ang = SU(2) Casimir = j(j+1)，j=1/2（断裂→二元→SU(2) 基本），不随代变
# ---------------------------------------------------------------------------
# 断裂 → 二元 → SU(2)，基本表示自旋 j=1/2，Casimir = j(j+1) = 3/4
j = sp.Rational(1, 2)
casimir = j * (j + 1)

R["2_Eang_casimir"] = {
    "E_ang = SU(2) Casimir = j(j+1)": str(casimir),
    "j = 1/2（断裂→二元→SU(2) 基本，固定）": True,
    "Casimir 依赖「代」": False,
    "判读": "E_ang（角向 = SU(2) Casimir）固定为 3/4（自旋 1/2），不依赖「代」——「代」是 S₃ 阶，不是 SU(2) 自旋",
}

# ---------------------------------------------------------------------------
# 3. 质量 = 2√(E_rad · E_ang)，代际比 = 1（无分层）
# ---------------------------------------------------------------------------
N_val = 128
lam_min_val = np.pi**2 / N_val**2
lam_mod_val = np.log(1 / (lam_min_val * np.log(2 / lam_min_val)))
E_rad_val = lam_mod_val
E_ang_val = 0.75   # j(j+1) = 3/4

mass = 2 * np.sqrt(E_rad_val * E_ang_val)

R["3_mass_ratio"] = {
    "E_rad = λ_mod(N=128)": f"{E_rad_val:.4f}",
    "E_ang = Casimir(j=1/2)": f"{E_ang_val:.4f}",
    "质量 = 2√(E_rad·E_ang)": f"{mass:.4f}",
    "代际质量比": "1（E_rad、E_ang 都不随代变，无分层）",
    "能挤出 207 吗": "否——207 来自「模流频率的指数 e^{λ_mod}」（1.14 质量谱），不是「Derrick 平衡的几何平均 2√(E_rad E_ang)」",
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "赌的结果": "「质量 = 尺度×角度的 Derrick 平衡」挤不出代际质量比——因为 E_rad（模流频率）和 E_ang（SU(2) Casimir）都不随「代」（S₃ 阶）变",
    "根子": "「代」是 S₃ 共轭类（阶 1,2,3），既不是「观察者自由度 N」（决定 E_rad），也不是「SU(2) 自旋 j」（决定 E_ang）——所以「代际分层」进不了 E_rad 或 E_ang",
    "两种机制的区分": "207（质量谱）= 模流频率的指数 e^{λ_mod}（1.14）；Derrick 平衡 = 几何平均 2√(E_rad E_ang)（本会话）。两者是不同机制，Derrick 平衡给不出 207",
    "诚实结论": "「质量 = 尺度×角度的 Derrick 平衡」是一个「质量起源的新机制」（非均匀缩放给变分极小值），但它「挤不出可检验的定量」——要定量需 E_rad、E_ang 的具体值（卡破 V=0），且「代际分层」根本进不了这两个量",
}
report(R, "exp_derrick_quantitative")
