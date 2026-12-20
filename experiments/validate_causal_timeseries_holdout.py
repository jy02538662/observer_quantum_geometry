# -*- coding: utf-8 -*-
"""
因果方向 · 时序 hold-out（2026-12-20 续，实验 3 降级版）

CauseMe 数据源已关闭（causeme.uv.es 下线、webdav.tuebingen.mpg.de/causeme 全 403），
降级为合成 bivariate AR 时序 hold-out，诚实标注。

preregister 精神：操作化冻结 =「自相关时间 τ，慢→快」（与 validate_causal_direction_timeseries
在 Tübingen 时序 12 对上的操作化完全一致，8/12=66.67%），不在新数据上再调。

数据生成（两分类平衡，各 50 对）：
  A. 慢因→快果（判据应判对）：X ~ AR(1) φ∈[0.85,0.97]（慢），
     Y_t = f(X_{t-lag}) + η_t，η ~ AR(1) φ_η∈[0.1,0.4]（快），f = 线性/平方/tanh 随机；
  B. 快因→慢果（判据应判错）：X 快、Y 慢（Y 积分 X：Y_t = φ_Y·Y_{t-1} + c·X_t，φ_Y∈[0.85,0.97]）。
判据：自相关时间 τ(x) ≥ τ(y) ⟹ 预测 x→y。
"""
import numpy as np

rng = np.random.default_rng(42)

def autocorr_time(x, max_lag=50):
    x = x - np.mean(x)
    n = len(x)
    lag = min(max_lag, n // 2)
    var = np.dot(x, x) / n
    if var == 0:
        return 0.0
    for k in range(1, lag + 1):
        ac = np.dot(x[:-k], x[k:]) / (n - k) / var
        if ac < 1 / np.e:
            return k
    return lag

def ar1(n, phi, rng, scale=1.0):
    x = np.zeros(n)
    for t in range(1, n):
        x[t] = phi * x[t - 1] + rng.normal(0, 1, 1)[0]
    return x * scale

n_pairs = 100
n = 800
preds, truths = [], []

# A. 慢因→快果（50 对）
for i in range(n_pairs // 2):
    phi_x = rng.uniform(0.85, 0.97)
    x = ar1(n, phi_x, rng)
    lag = int(rng.integers(1, 4))
    ftype = int(rng.integers(0, 3))
    xs = np.roll(x, lag)
    xs[:lag] = 0.0
    if ftype == 0:
        fx = 1.0 * xs
    elif ftype == 1:
        fx = 0.5 * xs + 0.5 * xs ** 2
    else:
        fx = np.tanh(xs)
    eta = ar1(n, rng.uniform(0.1, 0.4), rng)
    y = fx + 0.7 * eta
    preds.append(1 if autocorr_time(x) >= autocorr_time(y) else -1)
    truths.append(1)

# B. 快因→慢果（50 对）
for i in range(n_pairs // 2):
    phi_y = rng.uniform(0.85, 0.97)
    x = ar1(n, rng.uniform(0.1, 0.4), rng)          # 快因
    y = np.zeros(n)
    for t in range(1, n):
        y[t] = phi_y * y[t - 1] + rng.uniform(0.5, 1.5) * x[t] + rng.normal(0, 0.3)
    preds.append(1 if autocorr_time(x) >= autocorr_time(y) else -1)
    truths.append(1)

preds = np.array(preds)
truths = np.array(truths)
acc = np.mean(preds == truths)
acc_A = np.mean(preds[:50] == truths[:50])
acc_B = np.mean(preds[50:] == truths[:50])

print("=" * 72)
print("时序 hold-out（合成 bivariate AR，100 对；操作化冻结 = 自相关时间 τ，慢→快）")
print("=" * 72)
print(f"  总准确率：{acc:.2%}（{int(np.sum(preds==truths))}/100）")
print(f"  A 类（慢因→快果，判据应判对）：{acc_A:.2%}")
print(f"  B 类（快因→慢果，判据应判错）：{acc_B:.2%}")
print(f"  对照：Tübingen 时序 12 对 τ 判据 = 66.67%（8/12）；随机 = 50%")
print()
print("诚实边界：")
print("  1. CauseMe 已下线（webdav 403），本测试是合成 AR hold-out，非真实数据；")
print("  2. 操作化与方向均冻结自 Tübingen 时序轮（τ、慢→快），未在新数据上调参；")
print("  3. 合成 AR 的结构（慢=大 φ、快=小 φ）是判据的原型设定——判据在这种设定下应高，")
print("     测试的是「换数据后是否退化」，不是「真实数据上的绝对水平」。")
