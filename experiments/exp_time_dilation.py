"""时间膨胀 = 关系强度比：i·Im(D) 反厄米化给出循环生成元（3 步验证）

承接 exp_time_cycle 的已验证结论：
1. 时间 = J 的自指循环（周期 2π，无预设时间）
2. D 的有向部分 Im(D) = -i·d_y·J，强度 = r·sinθ

本轮突破：Im(D) 是厄米（双曲），但 i·Im(D) = d_y·J 是反厄米（循环）！
所以「关系的时间演化」生成元是 i·Im(D) = d_y·J，周期 = 2π/d_y = 2π/(r·sinθ)。

推导链：
3. i·Im(D) = d_y·J（反厄米化，符号验证）
4. e^{t·d_y·J} 的周期 = 2π/d_y（数值验证）
5. 时间膨胀比 = d_y(近)/d_y(远) = r(近)/r(远)（数值验证，关系远 → 周期长 → 时间慢）
"""
import numpy as np
import sympy as sp
from scipy.linalg import expm
from experiments._common import report

results = {}

# === 第 3 步：i·Im(D) = d_y·J（反厄米化，符号验证） ===
d0, dx, dy, dz = sp.symbols('d0 dx dy dz', real=True)
J = sp.Matrix([[0, 1], [-1, 0]])
D = sp.Matrix([[d0 + dz, dx - sp.I * dy], [dx + sp.I * dy, d0 - dz]])
D_star = sp.Matrix([[d0 + dz, dx + sp.I * dy], [dx - sp.I * dy, d0 - dz]])
ImD = (D - D_star) / 2  # Im(D) = -i·d_y·J
antihermitian = sp.I * ImD  # i·Im(D) = 反厄米化
expected = dy * J  # i·Im(D) = i·(-i·d_y·J) = d_y·J
results['step3_i_ImD_equals_dy_J'] = bool(sp.simplify(antihermitian - expected) == sp.zeros(2, 2))

# 验证 i·Im(D) 反厄米：(i·Im(D))^† = -(i·Im(D))
results['step3_i_ImD_antihermitian'] = bool(
    sp.simplify(antihermitian.H + antihermitian) == sp.zeros(2, 2))

# === 第 4 步：e^{t·d_y·J} 的周期 = 2π/d_y（数值验证） ===
# e^{t·d_y·J} = cos(t·d_y)·I + sin(t·d_y)·J
# 回到 I：t·d_y = 2πk ⟹ 最小正周期 T = 2π/|d_y|
J0 = np.array([[0.0, 1.0], [-1.0, 0.0]])
max_err_4 = 0.0
period_data = {}
for r, theta in [(1.0, np.pi / 2), (0.5, np.pi / 2), (2.0, np.pi / 2), (1.0, np.pi / 6)]:
    dy_val = r * np.sin(theta)
    T = 2 * np.pi / abs(dy_val)
    expT = expm(T * dy_val * J0)  # e^{T·d_y·J}
    err = np.linalg.norm(expT - np.eye(2))
    max_err_4 = max(max_err_4, float(err))
    period_data[f'r={r}, theta={theta:.4f}'] = float(T)
results['step4_period_2pi_over_dy_max_err'] = float(max_err_4)
results['step4_period_data'] = period_data

# 中间点验证：t = π/d_y 时 e^{t·d_y·J} = -I（半圈）
dy_val = 1.0
T_half = np.pi / dy_val
expT_half = expm(T_half * dy_val * J0)
results['step4_half_period_minus_I_err'] = float(np.linalg.norm(expT_half + np.eye(2)))

# === 第 5 步：时间膨胀比 = d_y(近)/d_y(远)（数值验证） ===
# 两个关系：近处 r1、远处 r2（r2 < r1），同相位 θ
# 周期比 T2/T1 = (2π/r2)/(2π/r1) = r1/r2
# 远处周期更长 = 循环更慢 = 时间膨胀
r1, r2 = 1.0, 0.5  # 近处 r1=1，远处 r2=0.5
theta = np.pi / 2
T1 = 2 * np.pi / (r1 * np.sin(theta))
T2 = 2 * np.pi / (r2 * np.sin(theta))
ratio = T2 / T1  # 时间膨胀比（远处/近处的周期比）
results['step5_dilation_ratio_equals_r1_over_r2'] = float(ratio)
results['step5_expected'] = float(r1 / r2)
results['step5_dilation_data'] = {
    '近处周期 T1': float(T1),
    '远处周期 T2': float(T2),
    '膨胀比 T2/T1': float(ratio),
    '= r1/r2': float(r1 / r2),
}

# 物理结论
results['conclusion'] = {
    '已验证': 'i·Im(D) = d_y·J（反厄米循环生成元）；周期 = 2π/(r·sinθ)；膨胀比 = r(近)/r(远)',
    '框架预言（候选）': '时间膨胀 = 关系强度比 r(近)/r(远)——关系远（r 小）→ 周期长 → 时间慢，无预设时间',
    '对照宇宙学': '宇宙学时间膨胀 = 1+z；框架 = r(近)/r(远)。两者是否重合取决于 r(z) 的形式（r 是红移的什么函数）——这一步待推',
}

report(results, "exp_time_dilation")
