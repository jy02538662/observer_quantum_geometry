"""红移 vs 时间膨胀：同源给重合、不同源给差异（桥 C 的判别结构）

承接 exp_time_dilation 的已证结论：时间膨胀 = r(近)/r(远)（关系强度比）。

本轮：光的频率的框架模型给「红移」的候选形式，判「红移 vs 时间膨胀」的关系：
- 同源（红移 = 频率比 = r 比）：时间膨胀 = 红移 + 1（和宇宙学 1+z 重合，无差异）
- 不同源（相位对数累积）：时间膨胀 = e^z（和宇宙学 1+z 不同，有差异）
- 不同源（sinθ 效应）：时间膨胀 = (z+1)·sinθ(远)/sinθ(近)（多 sinθ 因子）

结论：框架的简单「光模型」（频率 = 循环频率 ∝ r）给「同源 → 重合」；
要给出桥 C 差异，需要「红移和时间膨胀不同源」——相位对数累积或 sinθ 效应，这两个的框架依据待撞。
"""
import numpy as np
from experiments._common import report

results = {}

# 已证：时间膨胀 = r(近)/r(远)
r_near, r_far = 1.0, 0.5
dilation = r_near / r_far  # 2.0（远处周期是近处 2 倍 = 时间慢）

# === 候选 1：同源（红移 = 频率比 = r 比） ===
# 光的频率 ν ∝ r（= 循环频率 d_y/(2π) = r·sinθ/(2π)）
# 红移 z = ν(近)/ν(远) - 1 = r(近)/r(远) - 1
z_same = r_near / r_far - 1.0  # 1.0
# 关系：时间膨胀 = z + 1 = r(近)/r(远) ✓ 和宇宙学「时间膨胀 = 1+z」重合
results['candidate1_same_source'] = {
    '红移 z = r(近)/r(远) - 1': float(z_same),
    '时间膨胀 = r(近)/r(远)': float(dilation),
    '时间膨胀 - 红移': float(dilation - z_same),
    '结论': '时间膨胀 = 红移 + 1，和宇宙学「时间膨胀 = 1+z」重合，无差异',
}

# === 候选 2：相位对数累积（红移 = ln(r 比)） ===
# 若光传播中频率随距离衰减（ν ∝ 1/d），相位累积 φ = ∫νdt ∝ ln(d) = ln(1/r)
# 红移 z = φ(远) - φ(近) = ln(r(近)/r(远))（相位差）
z_log = np.log(r_near / r_far)  # ln(2) ≈ 0.693
# 时间膨胀 = r(近)/r(远) = e^z
dilation_from_log = np.exp(z_log)  # 2.0
results['candidate2_log_accumulation'] = {
    '红移 z = ln(r(近)/r(远))': float(z_log),
    '时间膨胀 = r(近)/r(远) = e^z': float(dilation_from_log),
    '宇宙学时间膨胀 = 1+z': float(1 + z_log),
    '结论': '框架时间膨胀 = e^z，宇宙学 = 1+z，z=1 时：e≈2.718 vs 2.0，有可证伪差异',
}

# === 候选 3：sinθ 效应（红移 ∝ r·sinθ，时间膨胀 ∝ r） ===
# 红移 z = (r·sinθ)(近)/(r·sinθ)(远) - 1
# 时间膨胀 = r(近)/r(远)
# 关系：时间膨胀 = (z+1)·sinθ(远)/sinθ(近)
for theta_far_ratio in [1.0, 0.5]:  # sinθ(远)/sinθ(近)：1=同相位，0.5=远处相位弱
    sin_far, sin_near = theta_far_ratio, 1.0
    z_sin = (r_near * sin_near) / (r_far * sin_far) - 1.0
    dilation_sin = r_near / r_far
    check = (z_sin + 1.0) * sin_far / sin_near  # 应该 = dilation_sin
    results[f'candidate3_sintheta_ratio_{theta_far_ratio}'] = {
        '红移 z': float(z_sin),
        '时间膨胀': float(dilation_sin),
        '(z+1)·sinθ(远)/sinθ(近)': float(check),
        '宇宙学 1+z': float(1 + z_sin),
        '结论': 'sinθ(远)≠sinθ(近) 时，时间膨胀 ≠ 红移+1，有差异；同相位时重合',
    }

# 总账
results['summary'] = {
    '同源（红移 = r 比）': '时间膨胀 = 红移+1，重合宇宙学，无桥 C',
    '不同源（对数累积）': '时间膨胀 = e^z ≠ 1+z，有桥 C 差异，但「频率随距离 1/d 衰减」的框架依据待撞',
    '不同源（sinθ 效应）': '时间膨胀 = (z+1)·sinθ(远)/sinθ(近)，有差异，但「远处 sinθ ≠ 近处」的框架依据待撞',
    '诚实结论': '框架简单光模型（频率=循环频率∝r）给「同源→重合」；要桥 C 差异，需红移和时间膨胀不同源，两个候选（对数累积/sinθ）的框架依据都要撞',
}

report(results, "exp_dilation_redshift_source")
