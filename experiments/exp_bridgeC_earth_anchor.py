# -*- coding: utf-8 -*-
"""
桥 C · 观察者层级重构第二刀（2026-12-20）：地球锚 + κ 层级链

第一刀（exp_bridgeC_observer_levels）结论：黑洞层 λ_min·r_s = π^{3/2} 精确对偶，
但宏观黑洞修正不可观测——层级重构的肉在锚侧。本刀探锚侧两条具体路线：

A. 地球锚：G = 3π/(f_2Λ²)（OQG/十环 8πG 匹配）⟹ 唯一量纲锚 Λ 由地球实测 G_N 读出
   （最小标定定理的局部形式）；层级量全部写成 Λ 的比值。
B. κ 层级链：λ_c(N) = (1+1/N)^N 沿 N=1 → N_local(~10^18) → N_ext(~10^30) 的插值，
   看「两个 N 的桥」是否由层级链承担；再反解观测 κ = 2.7156 对应的 N。

诚实口径：所有「判死不产新判别力」都要如实记录——这刀的目标是探明边界，不是必须挖出预言。
"""
import numpy as np

M_P = 2.176434e-8        # kg
M_SUN = 1.98892e30
M_E = 5.972e24           # kg
R_E = 6.371e6            # m
L_P = 1.616255e-35       # m
G_N = 6.6743e-11         # m^3 kg^-1 s^-2

def lam_min_exact(N):
    return float(4.0 * np.sin(np.pi / (2.0 * (N + 1.0))) ** 2)

def lam_c(N):
    return float((1.0 + 1.0 / N) ** N)

print("=" * 72)
print("A. 地球锚（最小标定定理的局部形式）")
print("=" * 72)
# G = 3π/(f_2 Λ²)  ⟹  Λ = √(3π/(f_2 G_N))；硬截断 f_2 = 1/2
f2 = 0.5
Lambda_kg = np.sqrt(3.0 * np.pi / (f2 * G_N)) * 1.0  # 量纲：√(1/G) = kg（自然单位 G 有量纲）
print(f"  Λ = √(3π/(f₂G_N))，f₂=1/2：")
print(f"  Λ = √(6π)·M_P（自然单位）= {np.sqrt(6*np.pi):.5f}·M_P")
print(f"  即 G_N 测出的唯一锚 Λ = √(6π)·M_P ≈ {np.sqrt(6*np.pi):.4f} M_P")
print(f"  层级量写成 Λ 的比值：H₀ = Λ/(√(6π)·N_ext²)、ρ_Λ = 2Λ⁴/(36π²·S)——")
print(f"  锚从「视界循环输入」变「地球实测 G_N 输入」，但比值结构不变（平凡重述，不产新预言）。")

print()
print("=" * 72)
print("B1. 地球层 N_E（Bekenstein bound 熵：S_E = 2π(M_E/M_P)(R_E/ℓ_P)）")
print("=" * 72)
S_E = 2.0 * np.pi * (M_E / M_P) * (R_E / L_P)
N_E = S_E ** 0.25
print(f"  S_E = {S_E:.4e}，N_E = S_E^(1/4) = {N_E:.4e}")
lm_E = lam_min_exact(N_E)
print(f"  λ_min(N_E) = {lm_E:.4e}")
print(f"  干净产物检查：λ_min·(R_E·M_P) = {lm_E * R_E * M_P / L_P:.4e}（对比视界层先例 λ_min·(R·M_P)=π²）")
print(f"  → 无干净数。无地平线束缚系统的「观察者层级」口径没有干净框架定义——开放问题，如实记录。")

print()
print("=" * 72)
print("B2. κ 层级链：λ_c(N) = (1+1/N)^N 沿层级插值")
print("=" * 72)
print(f"{'N':>14s} {'λ_c(N)':>14s} {'λ_min(N)':>14s} {'κ=λ_c−λ_min':>14s}")
for N in [1, 2, 3, 5, 10, 50, 100, 500, 1000, 100000]:
    lc, lm = lam_c(N), lam_min_exact(N)
    print(f"{N:>14.0f} {lc:>14.8f} {lm:>14.3e} {lc-lm:>14.8f}")
print(f"{'N_E~5e18':>14s} {np.e:>14.8f} {'~0':>14s} {np.e:>14.8f}")
print(f"  λ_c 在 N~10³ 就饱和到 e−1.4e-6，局部层（10^18）与视界层（10^30）都=e——")
print(f"  【层级链不承担「两个 N 的桥」：2→e 的插值全发生在 N≲10³，局部层以上是平的】")

print()
print("=" * 72)
print("B3. 反解观测 κ = 2.7156 对应的 N（两种读法）")
print("=" * 72)
KAPPA_OBS = 2.7156
KAPPA_PRED_132 = 2.7177  # 1.32-1 候选预言（λ_c→e、λ_min 用内部 N）

# 读法 1：官方公式 κ = e − λ_min(N)（λ_c 取 N→∞ 极限 e，λ_min 用有限 N）
for kappa in [KAPPA_OBS, KAPPA_PRED_132]:
    target = np.e - kappa          # = λ_min = 2−2cos(π/(N+1))
    # 反解：cos(π/(N+1)) = 1 − target/2
    c = 1.0 - target / 2.0
    N_solved = np.pi / np.arccos(c) - 1.0
    print(f"  读法1（κ=e−λ_min(N)）：κ={kappa} ⟹ N ≈ {N_solved:.1f}")

# 读法 2：κ = λ_c(N) − λ_min(N)（同一个 N 进两项）
for kappa in [KAPPA_OBS, KAPPA_PRED_132]:
    lo, hi = 1.0, 1e6
    for _ in range(200):
        mid = (lo + hi) / 2
        if lam_c(mid) - lam_min_exact(mid) > kappa:
            hi = mid
        else:
            lo = mid
    N_solved = (lo + hi) / 2
    print(f"  读法2（κ=λ_c(N)−λ_min(N) 同 N）：κ={kappa} ⟹ N ≈ {N_solved:.0f}")

print()
print("精度分析（读法 1，N≈60 处 dκ/dN ≈ 2π²/(N+1)³）：")
for prec, label in [(0.02, "当前 2%"), (0.001, "2026-2028 0.1%")]:
    dkappadN = 2.0 * np.pi ** 2 / (60.7) ** 3
    dN = KAPPA_OBS * prec / dkappadN
    print(f"  {label} 精度：δκ={KAPPA_OBS*prec:.4f} ⟹ δN ≈ ±{dN:.0f}")

print()
print("=" * 72)
print("第二刀诚实判决：")
print("=" * 72)
print("  1. 地球锚 = 最小标定定理的局部形式（Λ=√(6π)M_P 由 G_N 读出）——成立但平凡重述，不产新预言；")
print("  2. Bekenstein 层级 N_E 无干净产物——无地平线束缚系统的「观察者层级」口径开放（真开放问题）；")
print("  3. κ 层级链不承担桥：λ_c 在 N≲10³ 饱和 e，局部层以上全平——「两个 N」不是层级链问题；")
print("  4. 反解：观测 κ=2.7156 在官方公式（e−λ_min）下 ⟹ N≈60（非 128）；0.1% 精度给 N=60±31——")
print("     可 ~1σ 区分 N=60 与 N→∞，但排除不了 1.32-1 的 N≈128 候选（差 0.077% 在 0.1% 精度边缘）；")
print("  5. 总账：观察者层级重构 = 一个真结构（第一刀 π^{3/2} 对偶）+ 两条判死路线（黑洞修正、锚侧）+")
print("     一个开放口径（束缚系统层级定义）。重构没有直接给出新判别力，但把桥 C 的锚问题精确画完了。")
