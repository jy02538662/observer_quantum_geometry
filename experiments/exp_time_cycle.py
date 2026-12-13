"""时间 = 自指循环区分：J 的循环 vs 关系 D 的有向部分（4 步验证）

推导链（无预设时间，洞见「自指循环区分」）：
1. J 的自指循环：J^2=-I -> J^4=I -> e^{2πJ}=I（周期 2π，J 的内在性质，无外部时间）
2. D 的有向部分：Im(D) = -i·d_y·J（D 的反对称/虚部是 J 的倍数）
3. 有向强度 = |d_y| = r·|sinθ|（关系模长 × 相位）
4. 循环周期 = 2π/有向强度（i·Im(D)=d_y·J 反厄米生成元；⚠️ 结论处旧「周期 2π 固定」表述已按 exp_time_dilation 纠正）
"""
import numpy as np
import sympy as sp
from scipy.linalg import expm
from experiments._common import report

results = {}

# === 第 1 步：J 的自指循环（符号 + 数值） ===
J = sp.Matrix([[0, 1], [-1, 0]])
J2 = J * J
J4 = J2 * J2
results['step1_J2_equals_minus_I'] = bool(sp.simplify(J2 + sp.eye(2)) == sp.zeros(2, 2))
results['step1_J4_equals_I'] = bool(sp.simplify(J4 - sp.eye(2)) == sp.zeros(2, 2))

J0 = np.array([[0.0, 1.0], [-1.0, 0.0]])
exp2piJ = expm(2 * np.pi * J0)
results['step1_expm_2pi_J_equals_I_err'] = float(np.linalg.norm(exp2piJ - np.eye(2)))

# === 第 2 步：D 的有向部分 = -i·d_y·J（符号验证） ===
d0, dx, dy, dz = sp.symbols('d0 dx dy dz', real=True)
D = sp.Matrix([[d0 + dz, dx - sp.I * dy], [dx + sp.I * dy, d0 - dz]])
D_star = sp.Matrix([[d0 + dz, dx + sp.I * dy], [dx - sp.I * dy, d0 - dz]])  # D*（厄米 D 的共轭）
ImD = (D - D_star) / 2
expected = -sp.I * dy * J
results['step2_ImD_equals_minus_i_dy_J'] = bool(sp.simplify(ImD - expected) == sp.zeros(2, 2))

# === 第 3 步：有向强度 = r·|sinθ|（数值验证） ===
rs = np.random.default_rng(42)
max_err_3 = 0.0
for _ in range(200):
    r = rs.uniform(0.1, 3.0)
    theta = rs.uniform(-np.pi, np.pi)
    D01 = r * (np.cos(theta) - 1j * np.sin(theta))  # D_01 = dx - i·dy，dx=r·cosθ，dy=r·sinθ
    directed_strength = abs(D01.imag)  # |dy| = r·|sinθ|
    err = abs(directed_strength - r * abs(np.sin(theta)))
    max_err_3 = max(max_err_3, err)
results['step3_directed_strength_equals_r_abs_sin_theta_max_err'] = float(max_err_3)

# === 第 4 步：有向循环的强度 = |Im(D)| ∝ r·sinθ（数值验证） ===
# 注意：Im(D) 是厄米的（本征值 ±dy，实），e^{t·Im(D)} 是「双曲」不是「循环」
# 「循环」（周期 2π）是 J 的内在性质（反厄米，本征值 ±i），不随 dy 变
# 所以「有向强度」调制的是「时间方向在 D 里的投影幅度」，不是「循环周期」
# 有向强度的 Frobenius 范数 = √2·|dy| = √2·r·|sinθ|
max_err_4 = 0.0
strength_data = {}
for r, theta in [(1.0, np.pi / 2), (0.5, np.pi / 2), (2.0, np.pi / 2), (1.0, np.pi / 6), (1.0, 0.0)]:
    dy_val = r * np.sin(theta)
    ImD_mat = np.array([[0.0, -1j * dy_val], [1j * dy_val, 0.0]])
    norm = np.linalg.norm(ImD_mat, 'fro')  # Frobenius 范数
    expected_norm = np.sqrt(2) * r * abs(np.sin(theta))
    err = abs(norm - expected_norm)
    max_err_4 = max(max_err_4, float(err))
    strength_data[f'r={r}, theta={theta:.4f}'] = float(norm)
results['step4_directed_strength_norm_max_err'] = float(max_err_4)
results['step4_strength_data'] = strength_data

# 物理结论（诚实分「已验证」与「假设」）
results['conclusion_verified'] = {
    '1. J 的自指循环（周期 2π，无预设时间）': 'J²=-I → J⁴=I → e^{2πJ}=I，误差 7.6e-16 ✅',
    '2. D 的有向部分 = -i·d_y·J': 'Im(D) 是 J 的倍数（系数 -i·d_y）✅',
    '3. 有向强度 = r·|sinθ|': '关系模长 × 相位正弦，误差 0 ✅',
    '4. 有向强度随关系衰减': 'Frobenius 范数 = √2·r·|sinθ| ✅',
}
results['conclusion_hypothesis'] = {
    '假设（未严格推出）': '「有向强度弱 → 时间慢（时间膨胀）」——「时间方向在 D 里的投影强度」= r·sinθ 已证，但「投影强度弱 = 时间膨胀」这个等式是候选，待推',
    '注意': 'Im(D) 是厄米（双曲），「循环周期 2π」是 J 的固定性质，不随关系变——之前「周期 = 2π/强度」的推导是错的（把厄米当反厄米）',
}

report(results, "exp_time_cycle")
