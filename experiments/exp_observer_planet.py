"""用户直觉「观察者 = 有引力的星球」：对偶不动点 = 普朗克长度（质量无关的绝对尺子）

承接桥 C 探索：无量纲的观察者（N=128/λ_c=2）给不出有量纲的 H₀（撞无绝对尺度）。
用户直觉：观察者 = 星球（质量 M，史瓦西半径 Rs = 2GM/c²），观察者自身携带长度尺度。

关键结构（衔接弦论笔记 §三·五）：Rs·λC = 2l_p²（约化康普顿波长约定；标准康普顿波长约定给 4πl_p²，差 2π 倍——两种约定别混）。
本脚本验证：√(Rs·λC) = 常数 × l_p（质量无关）——观察者的「对偶不动点」= √2·l_p（⚠️ 修正：不是 l_p），
任何质量的观察者，对偶不动点都是 l_p（普适的绝对尺子，且是观察者自身的结构非外部参考系）。
"""
import numpy as np
from experiments._common import report

results = {}

# 物理常数（自然单位 c = hbar = 1）
c = 1.0
hbar = 1.0

# 候选观察者：不同质量（电子、质子、人、太阳、银河）
observers = {
    '电子 (9.1e-31 kg)': 9.1e-31,
    '质子 (1.7e-27 kg)': 1.7e-27,
    '人 (70 kg)': 70.0,
    '太阳 (2e30 kg)': 2e30,
    '银河 (1e42 kg)': 1e42,
}

# 用自然单位：G = 1/M_P²，M_P = 普朗克质量。设 M_P = 1（自然单位），则 l_p = 1/M_P = 1
M_P = 1.0
G = 1.0 / M_P**2

def Rs(M):
    return 2 * G * M / c**2  # 史瓦西半径（自然单位）

def lambdaC(M):
    return hbar / (M * c)  # 康普顿波长（自然单位）

# 验证 1：Rs·λC = 4π l_p²（质量消掉）
# Rs·λC = (2GM/c²)·(hbar/Mc) = 2G·hbar/c³ = 2·(1/M_P²)·1/1³ = 2/M_P² = 2 l_p²
# 而 4π l_p²？——注意：Rs = 2GM/c² 的 2 是「几何因子」，λC = hbar/(Mc) 无 π。
# 精确：Rs·λC = 2GM/c² · hbar/(Mc) = 2G·hbar/c³ = 2 l_p²（l_p² = G·hbar/c³）
# 之前笔记写 4π l_p² 用的是 λC = h/(2πMc) = hbar/Mc？或 Rs = 2GM/c² 和 λC = 2π hbar/(Mc)？
# 标准定义：l_p = sqrt(G hbar / c³)。Rs = 2GM/c²，λC = 2π hbar/(Mc)（约化康普顿波长是 hbar/Mc）。
# Rs·(hbar/Mc) = 2GM/c²·hbar/(Mc) = 2 l_p²
results['dual_product'] = {}
for name, M in observers.items():
    prod = Rs(M) * lambdaC(M)
    results['dual_product'][name] = float(prod)
results['dual_product_theory'] = 'Rs·λC = 2 l_p²（质量消掉，质量无关）'

# 验证 2：对偶不动点 = sqrt(Rs·λC) = sqrt(2)·l_p（质量无关）
results['dual_fixed_point'] = {}
for name, M in observers.items():
    fp = np.sqrt(Rs(M) * lambdaC(M))
    results['dual_fixed_point'][name] = float(fp)
results['dual_fixed_point_theory'] = 'sqrt(Rs·λC) = sqrt(2)·l_p（任何质量都是它，质量无关）'

# 验证 3：不动点处的质量（Rs = λC 的质量）
# Rs = λC ⟹ 2GM/c² = hbar/(Mc) ⟹ M² = hbar·c/(2G) = M_P²/2 ⟹ M = M_P/sqrt(2)
M_fixed = M_P / np.sqrt(2)
results['fixed_point_mass'] = {
    'M_fixed = M_P/sqrt(2)': float(M_fixed),
    'Rs = λC 在该质量': float(Rs(M_fixed)),
    '= sqrt(2)·l_p': float(np.sqrt(2) * 1.0 / M_P),
}

# 结论：观察者自身携带的绝对尺子 = 普朗克长度 l_p（质量无关）
# 注意：√(Rs·λC) 用的是「约化康普顿波长」λC=hbar/(Mc)，给 √2·l_p；
# 用「标准康普顿波长」λC=h/(Mc)=2π·hbar/(Mc) 则给 2√π·l_p（差 √(2π) 约定，不影响质量无关结论）
# H₀ 公式（系数修正）：ρ_Λ = 2M_P⁴/N_ext⁴（面积律有系数 2），H² = ρ_Λ/(3M_P²)
# ⟹ H₀ = √(2/3)·M_P/N_ext² = √(2/3)·c/(l_p·N_ext²)
results['conclusion'] = {
    '对偶不动点': '√(Rs·λC) = √2·l_p（约化康普顿波长约定），质量无关——任何观察者（电子到银河）都是它',
    '为什么绕开无绝对尺度': 'l_p 是「观察者自身的对偶不动点」（Rs 引力面 × λC 量子面的对偶），不是「外部参考系」——观察者自身的属性不违反无绝对尺度',
    'H₀ 长出的候选（系数修正）': 'H₀ = √(2/3)·c/(l_p·N_ext²)，N_ext = S^{1/4}——「绝对标度」由 l_p 提供（观察者自身），「无量纲因子」由 N_ext² 提供（层级问题）；数量级：0.8165×1.9e43/1e61 ≈ 1.55e-18 s⁻¹，观测 2.3e-18 s⁻¹，差 1.5 倍 O(1)',
    '待撞': 'N_ext 的演化形式（S 随宇宙演化）→ H₀ 的演化 → w 的演化——这一步要撞',
}

report(results, "exp_observer_planet")
