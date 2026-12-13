"""推干净：R = 未来事件视界（不是手放，是自洽性要求 + HDE 全息）

问题：框架面积律 ρ_Λ = 2M_P²/R² 的 R 是哈勃半径还是事件视界？

链条：
1. R = 哈勃半径 H⁻¹：ρ_Λ = 2M_P²H²，弗里德曼 H²(1-16π/3) = (8π/3M_P²)ρ_m ⟹ H²<0 矛盾
   ⟹ R ≠ 哈勃半径（自洽性排除）
2. 框架层级问题的全息因子 N_ext = S^{1/4}，S = 视界的熵。
   HDE（Li 2004）的全息用的是「未来事件视界」的熵。
   ⟹ S 是事件视界的熵 ⟹ R = 事件视界 R_h
3. 事件视界给 w 演化（HDE 标准）：w = -1/3 - 2√Ω_Λ/(3c)，c = √(2/3)
4. 验证：事件视界在现在 ≈ 哈勃半径（暗能量主导），在过去 > 哈勃半径（物质主导）
   ——所以现在的 S~10^122 对（层级问题），过去的 w 演化（桥 C 判别力）
"""
import numpy as np
from scipy.integrate import quad
from experiments._common import report

results = {}

# === 第 1 步：哈勃半径的 16π 矛盾（自洽性排除） ===
coeff = 1.0 - 16*np.pi/3.0
results['step1_hubble_excluded'] = {
    '弗里德曼系数 1-16π/3': float(coeff),
    '判定': '系数 < 0 ⟹ H² < 0 矛盾 ⟹ R ≠ 哈勃半径（自洽性排除）',
}

# === 第 2 步：全息因子 S 是事件视界的熵（HDE 全息） ===
# 框架：N_ext = S^{1/4}，S = 视界面积/普朗克面积
# HDE（Li 2004）：ρ_Λ = 3c²M_P²/R_h²，R_h = 未来事件视界，S_E = R_h²M_P²（事件视界熵）
# 框架对照 HDE：3c² = 2 ⟹ c = √(2/3)
c = np.sqrt(2.0/3.0)
results['step2_holographic'] = {
    '框架 N_ext = S^{1/4}': 'S 是视界的熵（层级问题的全息因子）',
    'HDE 的 S': 'S_E = R_h²M_P²（未来事件视界的熵，Li 2004）',
    '对照': '3c²=2 ⟹ c=√(2/3)',
    '判定': 'S 是事件视界的熵 ⟹ R = 事件视界 R_h（HDE 全息）',
}

# === 第 3 步：w 演化（事件视界） ===
def w(Omega_Lambda):
    return -1.0/3.0 - 2.0*np.sqrt(Omega_Lambda)/(3.0*c)

# Ω_Λ(a) 演化
Omega_L0, Omega_m0 = 0.7, 0.3
def Omega_Lambda_at(a):
    return Omega_L0 / (Omega_L0 + Omega_m0 * a**(-3))

w_vs_a = {}
for a in [0.1, 0.3, 0.5, 0.7, 1.0]:
    om = Omega_Lambda_at(a)
    w_vs_a[f'a={a} (z={1/a-1:.1f})'] = {
        'Omega_Lambda': float(om),
        'w': float(w(om)),
        '与ΛCDM(-1)差异': float(w(om) + 1.0),
    }
results['step3_w_evolution'] = w_vs_a

# === 第 4 步：事件视界 vs 哈勃半径的现在/过去差异 ===
# 现在（暗能量主导）：R_h ≈ H⁻¹（事件视界趋于哈勃半径）
# 过去（物质主导）：R_h = 2H⁻¹（平坦物质主导宇宙，事件视界 = 2×哈勃半径）
results['step4_horizon_difference'] = {
    '现在（暗能量主导）': 'R_h ≈ H⁻¹（事件视界 ≈ 哈勃半径）——S~10^122 层级问题对',
    '过去（物质主导）': 'R_h ≈ 2H⁻¹（事件视界 > 哈勃半径 2 倍）——w 演化（桥 C 判别力）',
    '判定': '事件视界在现在≈哈勃（层级问题自洽），在过去>哈勃（w 演化）——两者不矛盾',
}

# === 总账 ===
results['conclusion'] = {
    '推干净的结果': 'R = 事件视界不是手放假设，是两步推论：① R=哈勃半径给 16π 矛盾（自洽性排除）；② 框架层级问题的全息因子 N_ext=S^{1/4} 的 S 是事件视界的熵（HDE 全息，Li 2004）',
    '桥 C 候选预言': 'w = -1/3 - 2√Ω_Λ/(3c)，c=√(2/3)，高红移差异 0.47-0.63（DESI/Euclid 可测）',
    '待钉（诚实）': '① 尺度读出笔记里 S~10^122 的「视界」是否明确是事件视界（需回笔记确认）；② DESI w_a 的测量精度（0.47-0.63 差异可测吗）',
}

report(results, "exp_bridgeC_event_horizon")
