# -*- coding: utf-8 -*-
"""
桥 C · 观察者层级重构第一刀（2026-12-20）：黑洞层观察者截断

灵感（[[理论整体评估与推进计划（2026-12）]] §6.1 观察者层级重构）：
  宇宙学卡点（H₀ 循环、κ 两个 N 桥）的根 = 观察者层级指派在视界层（空层级）。
  引力真实存在/被测量的层级是局部层（地球/太阳/黑洞）——把观察者层级改到局部层。

本脚本算黑洞层：
  N_BH = S_BH^{1/4}（沿用 N_ext = S^{1/4} 先例；S_BH = 4π(M/M_P)²）
  λ_min(N) = 2 − 2cos(π/(N+1))（精确形式；数值用 4sin²(π/(2(N+1))) 防浮点灾难）
  考察：
    (1) λ_min·r_s 的精确系数（r_s = 2M/M_P，Planck 单位）——干不干净；
    (2) 有限 N 修正（O(1/N²) 量级）；
    (3) 标度律 ε·r_s = O(1)·ℓ_P²（口径 S^{1/4} 下的、与 O(1) 约定无关的结构）；
    (4) 对照框架已有对偶 √(R_s·λ_C) = √2·ℓ_P（质量无关）。
"""
import numpy as np

M_P = 2.176434e-8          # kg
M_SUN = 1.98892e30         # kg

def lam_min_exact(N):
    # 2 − 2cos(π/(N+1))，数值稳定形式
    return float(4.0 * np.sin(np.pi / (2.0 * (N + 1.0))) ** 2)

def lam_min_leading(N):
    return float(np.pi ** 2 / N ** 2)

def N_bh(M, power=0.25):
    # N = S^power，S = 4π(M/M_P)²
    S = 4.0 * np.pi * (M / M_P) ** 2
    return float(S ** power)

print("=" * 72)
print("黑洞层观察者截断（口径 N_BH = S^{1/4}，S = 4π(M/M_P)²）")
print("=" * 72)
masses = [
    ("10 太阳质量黑洞", 10 * M_SUN),
    ("太阳质量黑洞", M_SUN),
    ("Sgr A*（4.3×10⁶ M☉）", 4.3e6 * M_SUN),
    ("M87*（6.5×10⁹ M☉）", 6.5e9 * M_SUN),
]
print(f"{'系统':22s} {'N_BH':>14s} {'λ_min':>16s} {'λ_min·r_s':>14s} {'有限N修正':>14s}")
for name, M in masses:
    N = N_bh(M)
    lm = lam_min_exact(N)
    lm_lead = lam_min_leading(N)
    rs = 2.0 * M / M_P
    print(f"{name:22s} {N:14.5e} {lm:16.8e} {lm*rs:14.8f} {(lm_lead-lm)/lm:14.3e}")

print()
print("大 N 极限（解析）：")
print("  λ_min ≈ π²/N²，N² = (4π)^{1/2}·(M/M_P) = 2√π·(M/M_P)")
print("  λ_min·r_s → π²/N² · 2M/M_P = 2π²/(2√π) = π^{3/2} ≈ 5.5683")
print(f"  π^(3/2) = {np.pi**1.5:.8f}")

print()
print("口径敏感性（O(1) 约定 vs 幂次；一般规律 ε/r_s = λ_min ∝ (ℓ_P/r_s)^{4p}，p = S 的幂次）：")
for power, label in [(0.25, "S^{1/4}（先例口径）"), (0.5, "S^{1/2}"), (0.125, "S^{1/8}")]:
    N = N_bh(10 * M_SUN, power)
    lm = lam_min_exact(N)
    rs = 2.0 * 10 * M_SUN / M_P
    print(f"  {label:18s}: N={N:.3e}  λ_min·r_s={lm*rs:.4e}  （ε/r_s ∝ (ℓ_P/r_s)^{4*power:.2f}）")

print()
print("对照框架已有对偶（补六十二）：√(R_s·λ_C) = √2·ℓ_P（质量无关）")
print("本结果：ε·r_s = π^{3/2}·ℓ_P² ——观察者最小尺度 × 视界尺度 = O(1)·ℓ_P²（质量无关）")
print("同一个「视界 × 对偶尺度 = ℓ_P²」家族：R_s·λ_C = 2ℓ_P²、ε·r_s = π^{3/2}ℓ_P²")

print()
print("诚实评估：")
print("  1. 系数 π^{3/2} 干净（大 N 极限精确成立），但它是 S^{1/4} 口径约定下的产物——")
print("     干净度不能独立钉口径；真正与约定无关的是【标度律】ε ∝ ℓ_P²/r_s（幂次 1/4 ⟹ 1/M）；")
print("  2. ε ~ ℓ_P²/r_s 是「双倍压制」：太阳质量黑洞 ε/r_s ~ 10^{-76}——")
print("     作为近视界截断，它对熵/QNM 的修正是幂次压制（~ε/r_s 的幂），宏观黑洞不可观测；")
print("  3. 结构意义（真收获）：黑洞层观察者截断是视界的「对偶伴侣」——")
print("     与 √(R_s·λ_C)=√2·ℓ_P 同族。截断不是手放普朗克尺度，是观察者层级的推论；")
print("  4. 对主线 4 的修正：熵/QNM 修正指望 ε 给出 O(1) 系数——本刀判【不支持】；")
print("     ε 的自然栖息地是超晚期回声/极小黑洞（r_s ~ ℓ_P 时 ε ~ r_s，修正变 O(1)）。")
