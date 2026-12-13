"""框架红移的候选预言：d = 1+z 线性 vs 宇宙学 d_L(z) 非线性（对照超新星哈勃图）

承接 exp_time_dilation 的已证结论：时间膨胀 = r(近)/r(远)，周期 = 2π/(r·sinθ)。

本轮：框架红移的候选定义——光的频率 ν = 循环频率 = r·sinθ/(2π)，
红移 z = ν(近)/ν(远) - 1 = r(近)/r(远) - 1（频率传播不变，候选 A），
关系距离 d = 1/r = 1+z（线性）。

对照宇宙学的光度距离 d_L(z)（ΛCDM 数值积分，非线性的），
看框架的「线性 d=1+z」和宇宙学的「非线性 d_L(z)」是否有可测差异，
以及这个差异和超新星哈勃图（观测）的关系。
"""
import numpy as np
from scipy.integrate import quad
from experiments._common import report

results = {}

# === 框架的候选预言：d = 1+z（线性） ===
z_grid = [0.2, 0.5, 1.0, 1.5, 2.0]
d_frame = {str(z): 1.0 + z for z in z_grid}

# === 宇宙学的光度距离（平坦 ΛCDM，Ω_m=0.3，Ω_Λ=0.7） ===
# d_L(z) = (1+z) * (c/H0) * ∫_0^z dz'/E(z')，E(z) = sqrt(Ω_m(1+z)^3 + Ω_Λ)
OMEGA_M, OMEGA_L = 0.3, 0.7

def E(z):
    return np.sqrt(OMEGA_M * (1 + z) ** 3 + OMEGA_L)

def dL_lcdm(z):
    integral, _ = quad(lambda zp: 1.0 / E(zp), 0, z)
    return (1 + z) * integral  # 单位 c/H0

d_lcdm = {str(z): dL_lcdm(z) for z in z_grid}

# 归一化对比：z=0.5 处对齐，看 d(1)/d(0.5)、d(2)/d(0.5) 两个比
def ratio_at(z1, z0):
    return dL_lcdm(z1) / dL_lcdm(z0)

results['d_frame_vs_lcdm'] = {
    'z': z_grid,
    '框架 d=1+z': d_frame,
    '宇宙学 d_L(z) [c/H0]': d_lcdm,
}

# 关键对比：d(1)/d(0.5) 和 d(2)/d(0.5)
results['ratio_d1_over_d05'] = {
    '框架 2/1.5': float(2.0 / 1.5),
    '宇宙学 dL(1)/dL(0.5)': float(ratio_at(1.0, 0.5)),
}
results['ratio_d2_over_d05'] = {
    '框架 3/1.5': float(3.0 / 1.5),
    '宇宙学 dL(2)/dL(0.5)': float(ratio_at(2.0, 0.5)),
}

# 差异是否随 z 变（函数形式不同：线性 vs 非线性）
results['form_mismatch'] = {
    '框架 d(z) 形式': '1+z（线性）',
    '宇宙学 d_L(z) 形式': '(1+z)·∫dz/E(z)（非线性，加速膨胀）',
    '结论': '两者函数形式不同——框架线性被超新星哈勃图（支持非线性加速膨胀）排除',
}

# 深层矛盾：框架的尺度不变 vs 宇宙膨胀
results['deep_tension'] = {
    '框架': '尺度不变（无特征尺度）→ 光锥 r=t → d=1+z 线性',
    '宇宙学': '膨胀（特征尺度 H0）→ d_L(z) 非线性（加速膨胀）',
    '矛盾': '框架的尺度不变给不出宇宙膨胀（H0 无来源）——这是框架的一个真缺口',
    '候选桥 C 方向': '若框架能给出 H0 的来源（特征尺度从观察者有限性内生），则 d(z) 的形式可能修正，和 ΛCDM 的差异就是可证伪预言',
}

report(results, "exp_redshift")
