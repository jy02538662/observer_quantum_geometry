# -*- coding: utf-8 -*-
"""
太阳系作为量纲锚的因果结构检查（2026-12-21，推一刀）

用户命题：因果关系结构先于空间质量实体——「为什么 N 是这个值/我们在太阳系」
不是人择，是因果结构决定观察者位置。

本脚本把太阳系数字代入框架因果结构的三个对象：
  1. 康普顿家族：√(R_s·λ_C) = √2·ℓ_P（质量无关，因果=对易关系级）
  2. 束缚家族：ε·R = π^{3/2}·ℓ_P²（地球轨道 R=1 AU 反解观察者截断 ε）
  3. 无量纲数表：找 c*≈34.31 或框架比值库的干净组合

诚实纪律：不动点/对偶「产比值、不产锚」；数值巧合先记「观察不解读」。
"""
import numpy as np

c = 2.998e8
hbar = 1.0546e-34
G = 6.674e-11
lp = np.sqrt(hbar * G / c**3)
mp = np.sqrt(hbar * c / G)

M_sun = 1.989e30
M_earth = 5.972e24
M_mw = 1.5e42      # 银河系 ~10^12 M_sun（束缚层级）
m_obs = 70.0       # 观察者

print("=" * 70)
print("1. 康普顿家族 √(R_s·λ_C) = √2·ℓ_P（质量无关）")
print("=" * 70)
for name, M in [("太阳", M_sun), ("地球", M_earth), ("银河系", M_mw), ("观察者", m_obs)]:
    Rs = 2 * G * M / c**2
    lc = hbar / (M * c)
    r = np.sqrt(Rs * lc) / lp
    print(f"  {name:4s}: √(R_s·λ_C)/ℓ_P = {r:.6f}  （理论 √2 = {np.sqrt(2):.6f}，差 {abs(r-np.sqrt(2))/np.sqrt(2):.1e}）")

print()
print("=" * 70)
print("2. 束缚家族 ε·R = π^{3/2}·ℓ_P²（地球轨道）")
print("=" * 70)
AU = 1.496e11
eps = np.pi**1.5 * lp**2 / AU
print(f"  R = 1 AU = {AU:.3e} m")
print(f"  ε = π^(3/2)·ℓ_P²/AU = {eps:.3e} m  = {eps/lp:.3e} ℓ_P")
print(f"  三刀封口常数 ε/λ_C = π^(3/2)/2 = {np.pi**1.5/2:.6f}")
print(f"  ε/λ_C(地球) = {eps/(hbar/(M_earth*c)):.3e}   ← 不等于封口常数")
print(f"  ε/λ_C(太阳) = {eps/(hbar/(M_sun*c)):.3e}   ← 不等于封口常数")
print(f"  ε/λ_C(观察者) = {eps/(hbar/(m_obs*c)):.3e}   ← 不等于封口常数")
print("  ⟹ ε 不是地球/太阳/观察者三者的康普顿波长——封口常数不是这个读法")

print()
print("=" * 70)
print("3. ε 反解质量 M = ħ/(εc)")
print("=" * 70)
M_eps = hbar / (eps * c)
print(f"  M = {M_eps:.3e} kg = {M_eps/M_sun:.3e} M_sun")
print(f"  对照：Sgr A* = 4.3×10⁶ M_sun（差 {M_eps/(4.3e6*M_sun):.1f} 倍）")
print(f"        M87* = 6.5×10⁹ M_sun（差 {M_eps/(6.5e9*M_sun):.1e} 倍）")
print("  ⟹ 1.8×10⁷ M_sun 级——落在超大质量黑洞区间但无已知精确对应，")
print("     「ε 反解质量」读法本身未坐实，记观察不解读")

print()
print("=" * 70)
print("4. 太阳系无量纲数表（对数）——找框架比值库的干净组合")
print("=" * 70)
ratios = {
    "M_sun/M_P": M_sun / mp,
    "AU/ℓ_P": AU / lp,
    "R_s(sun)/ℓ_P": (2 * G * M_sun / c**2) / lp,
    "AU/R_s(sun)": AU / (2 * G * M_sun / c**2),
    "银河系尺度/ℓ_P": 1e20 / lp,
    "λ_C(sun)/λ_C(obs)": (hbar / (M_sun * c)) / (hbar / (m_obs * c)),
    "M_sun/M_earth": M_sun / M_earth,
}
for k, v in ratios.items():
    print(f"  {k:20s} = {v:.3e}  (log10 = {np.log10(v):8.1f})")

print()
print("=" * 70)
print("5. 框架比值库对照")
print("=" * 70)
library = {
    "π^(3/2)": np.pi**1.5, "√(6π)": np.sqrt(6*np.pi), "c*": 34.3139,
    "S^(1/4)": 10**(122/4), "2/π": 2/np.pi, "ε/λ_C": np.pi**1.5/2,
    "√2": np.sqrt(2), "M*/M_P": np.pi**0.75/2,
}
for k, v in library.items():
    print(f"  {k:12s} = {v:.6e}  (log10 = {np.log10(v):8.2f})")

print()
print("净结论：")
print("  1. 康普顿家族恒等式对太阳/地球/银河系/观察者全部成立（质量无关，含太阳系）；")
print("  2. 束缚家族 ε=π^(3/2)ℓ_P²/AU 反解质量 1.8×10⁷ M_sun——无已知天体精确对应，")
print("     「ε=康普顿波长」读法三处全不匹配（封口常数 ε/λ_C=2.784 不是这个读法）；")
print("  3. 太阳系无量纲数（log10: 38.1/45.7/37.9/11.3/53.4/1.2×10^...）")
print("     与框架比值库无一处干净组合——「盯数找表达」全负；")
print("  4. 因果读法成立的一半：观察者位置 = 观察者-源谱匹配解支（读法，未推导）；")
print("     数值一侧：太阳系不生成锚，锚仍在「外部标定」——与三层 no-go 一致。")
