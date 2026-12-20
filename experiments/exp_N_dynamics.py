# -*- coding: utf-8 -*-
"""
N 的演化方程推导尝试（2026-12-20 终）：从迹态唯一 / 模流 / 自指递归逼出 N 的动力学

问题（对话提出）：无之无绝对尺度在观察下分裂成有/无两支，「有绝对尺度」支的绝对尺度
= 观察者层级 N，它应随观察动态变化——N 的演化方程能否从框架内逼出？

三步尝试：
  [1] 模流保谱：σ_t(x)=ρ^{it}xρ^{-it} 保本征值 ⟹ 观察者自身模流不动自己的谱（λ_min/λ_c/N 守恒）；
  [2] 切割唯一 ⟹ N 守恒：迹态唯一 ⟹ 条件期望 E 唯一 ⟹ 切割唯一（九步严格化引理）⟹
      N=dim 由唯一性钉死，无自身动力学；
  [3] 层级链的 κ 轨迹 + 区分速率 ansätze：若把「观察=一次有向区分」读成离散序列
      （N 沿层级链递增），κ(N) 单调逼近 e——观测 κ=2.7156 是「未走到无穷」的位置；
      试速率 dN/dτ=λ_mod(N)=ln(λ_c/λ_min) 与 dN/dτ=Δ_min=ln(N/(N−1))，看有无自然吸引子选 N≈60。
"""
import numpy as np

def lam_min(N):
    return float(4.0 * np.sin(np.pi / (2.0 * (N + 1.0))) ** 2)

def lam_c(N):
    return float((1.0 + 1.0 / N) ** N)

print("=" * 72)
print("[1] 模流保谱：σ_t(x)=ρ^{it}xρ^{-it} 保本征值")
print("=" * 72)
rng = np.random.default_rng(0)
for trial in range(3):
    N = 8
    rho = np.diag(np.exp(rng.uniform(-2, 2, N)))
    x = rng.normal(size=(N, N)); x = (x + x.T) / 2
    t = 0.7
    rhot = np.diag(np.exp(1j * t * np.log(np.diag(rho))))
    xt = rhot @ x @ np.conj(rhot.T)
    ev0 = np.sort(np.linalg.eigvalsh(x).real)
    ev1 = np.sort(np.linalg.eigvalsh(xt).real)
    print(f"  试验 {trial}: 本征值差 max |Δλ| = {np.abs(ev0 - ev1).max():.2e}")
print("  ⟹ 观察者自身模流不动谱 ⟹ λ_min、λ_c、N 在自身模流下守恒（N 无自身动力学）")

print()
print("=" * 72)
print("[2] 切割唯一 ⟹ N 守恒（迹态唯一 ⟹ E 唯一，九步严格化引理）")
print("=" * 72)
print("  迹态唯一（解空间 1 维，命题 1）⟹ 保迹条件期望 E 唯一（Takesaki）")
print("  ⟹ Jones 投影唯一 ⟹ 塔唯一。E 唯一 ⟹ 切割 D=E(R) 唯一 ⟹ N=dim 由唯一性钉死。")
print("  ⟹ 观察（切割）不改变自己的 N——N 的「演化」在单观察者内是恒等映射。")
print("  （N 的变化只可能是「换观察者」，即层级比——又回到比值结构。）")

print()
print("=" * 72)
print("[3] 层级链的 κ 轨迹（若 N 沿层级递增，κ(N) 单调逼近 e）")
print("=" * 72)
KAPPA_OBS = 2.7156
print(f"{'N':>10s} {'λ_c':>12s} {'λ_min':>12s} {'κ=λ_c−λ_min':>14s} {'e−λ_min':>12s}")
for N in [10, 50, 100, 500, 513, 1000, 2000, 5000]:
    print(f"{N:>10d} {lam_c(N):>12.6f} {lam_min(N):>12.3e} {lam_c(N)-lam_min(N):>14.6f} {np.e-lam_min(N):>12.6f}")
print(f"  观测 κ={KAPPA_OBS}：读法2（κ=λ_c−λ_min）落在 N≈513；读法1（e−λ_min）落在 N≈60。")
print("  ⟹ 「观察序列」图景自洽：κ 沿层级链单调逼近 e，观测值是「有限 N 处」的位置；")
print("     但这是静态重参数化——缺区分速率方程才成动力学。")

print()
print("=" * 72)
print("[4] 区分速率 ansätze（看有无自然吸引子选 N≈60）")
print("=" * 72)
for name, rate in [
    ("dN/dτ = λ_mod(N) = ln(λ_c/λ_min)（模流频率当区分速率）",
     lambda N: np.log(lam_c(N) / lam_min(N))),
    ("dN/dτ = Δ_min ≈ ln(N/(N−1))（模流谱隙当区分速率）",
     lambda N: np.log(N / (N - 1)) if N > 1 else 1.0),
    ("dN/dτ = 1（每模流单位一次区分）", lambda N: 1.0),
]:
    N = 10.0
    traj = [N]
    for _ in range(2000):
        N += 0.02 * rate(N)  # 小步欧拉
        traj.append(N)
    traj = np.array(traj)
    hit = np.where(traj >= 60)[0]
    print(f"  {name}")
    print(f"    N(τ) 从 10 出发：τ=40 时 N≈{traj[2000]:.1f}；到 60 需 τ≈{hit[0]*0.02 if len(hit) else '∞':}")
    if len(hit):
        print(f"    （N≈60 只是路过，非吸引子——流过即走）")

print()
print("=" * 72)
print("推导尝试净结论：")
print("=" * 72)
print("  1. [1][2] 严格：单观察者内 N 守恒（模流保谱 + 切割唯一）——N 无自身动力学；")
print("  2. 观察者的尺度位置沿模流以单位速度流动（时间=尺度方向），1/t 遗忘是尺度不变的签名——")
print("     锚 = 模流时间原点 = 规范自由度（平移不变），动态化不破 no-go；")
print("  3. [3] 唯一的动力学图景 = 「观察序列」：N 沿层级链递增、κ 单调逼近 e——观测 κ=2.7156")
print("     是有限 N 处的位置（自洽但不预言）；[4] 三个自然速率 ansätze 都不给 N≈60 吸引子；")
print("  4. 结论：N 的演化方程在现有公设内逼不出非平凡形式——能逼出的是「N 守恒」+「锚=规范自由度」。")
print("     「N≈60 vs 128」是两个观察者/两个角色，不是演化；κ 反解的动力学来源（吸引子）未找到。")
