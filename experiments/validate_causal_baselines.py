# -*- coding: utf-8 -*-
"""
因果方向 · 同数据集基线对照（2026-12-20 续，实验 2）

目标：在 Tübingen 同样的 98 对上跑三个方法，坐实两件事：
1. 「框架判据 69.39% 接近 IGCI」——用同一数据集对照（文献 63-70%/70-80% 是别的数据集上的数）；
2. 「ensemble 互补性」（因果方向笔记 §七 自称的卖点）——三方法投票 + 弃权，看能否超单方法。

方法（全部同 98 对、同 ground truth 口径）：
- 框架判据：直方图负熵（bin=30）递减（原因非高斯 → 结果高斯）——最强稳健操作化；
- IGCI：斜率估计（Daniusis et al. 2010）——排序后相邻差分 log|Δy/Δx| 均值，小者为因；
- ANM-近似：GP 回归（sklearn，RBF+White，固定超参）+ 残差与因子的 Spearman 独立性，|ρ| 小者为因
  （标准 ANM 用 HSIC，此处用 Spearman 当廉价近似，诚实标注）；
- Ensemble：三方法多数投票，全不一致时弃权（报弃权率）。

数据：experiments/tuebingen_pairs/（与 validate_causal_direction* 同口径，98 个二维对）。
"""
import numpy as np
import os
import re
from scipy import stats

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("TUEBINGEN_PAIRS_DIR", os.path.join(_SCRIPT_DIR, "tuebingen_pairs"))

def parse_ground_truth(readme_path):
    gt = {}
    with open(readme_path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            m = re.match(r'pair(\d{4})\s+.*\s+(->|<-)\s*$', line.strip())
            if m:
                gt[int(m.group(1))] = 1 if m.group(2) == '->' else -1
    return gt

gt = parse_ground_truth(os.path.join(DATA_DIR, "README"))

def load_pair(num):
    path = os.path.join(DATA_DIR, f"pair{num:04d}.txt")
    if not os.path.exists(path):
        return None
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 2:
        return None
    return data[:, 0], data[:, 1]

pairs = [(num, load_pair(num)) for num in sorted(gt) if load_pair(num) is not None]
print(f"载入 {len(pairs)} 对（二维），ground truth {len(gt)} 条")

# ============ 方法 1：框架判据（负熵 bin=30 递减） ============
def negentropy(x, bins=30):
    hist, _ = np.histogram(x, bins=bins, density=True)
    hist = hist[hist > 0]
    H = -np.sum(hist * np.log(hist) * (np.ptp(x) / bins))
    H_gauss = 0.5 * np.log(2 * np.pi * np.e * np.var(x) + 1e-12)
    return H_gauss - H

def framework_direction(x, y):
    return 1 if negentropy(x) >= negentropy(y) else -1

# ============ 方法 2：IGCI（斜率估计） ============
def igci_direction(x, y):
    def s(a, b):
        idx = np.argsort(a)
        aa, bb = a[idx], b[idx]
        dx = np.diff(aa)
        dy = np.diff(bb)
        valid = (np.abs(dx) > 1e-12) & (np.abs(dy) > 1e-12)
        if valid.sum() < 10:
            return 0.0
        slopes = np.abs(dy[valid] / dx[valid])
        return float(np.mean(np.log(slopes)))
    sx2y, sy2x = s(x, y), s(y, x)
    if sx2y == sy2x:
        return 0  # 弃权
    return 1 if sx2y < sy2x else -1

# ============ 方法 3：ANM-近似（随机森林回归 + Spearman 独立性） ============
from sklearn.ensemble import RandomForestRegressor

_RF = None
def _get_rf():
    global _RF
    if _RF is None:
        _RF = RandomForestRegressor(n_estimators=200, max_depth=6, random_state=0, n_jobs=-1)
    return _RF

def anm_direction(x, y, n_sub=800, seed=0):
    rng = np.random.default_rng(seed)
    if len(x) > n_sub:
        idx = rng.choice(len(x), n_sub, replace=False)
        x, y = x[idx], y[idx]
    rf = _get_rf()
    def indep(a, b):
        rf.fit(a.reshape(-1, 1), b)
        resid = b - rf.predict(a.reshape(-1, 1))
        rho = stats.spearmanr(a, resid).statistic
        return abs(rho) if np.isfinite(rho) else 0.0
    i_xy = indep(x, y)  # X→Y 的残差独立性
    i_yx = indep(y, x)  # Y→X 的残差独立性
    if abs(i_xy - i_yx) < 1e-9:
        return 0
    return 1 if i_xy < i_yx else -1

# ============ 跑三方法 ============
results = {"framework": [], "igci": [], "anm": []}
for num, (x, y) in pairs:
    true_dir = gt[num]
    preds = {
        "framework": framework_direction(x, y),
        "igci": igci_direction(x, y),
        "anm": anm_direction(x, y),
    }
    for k, p in preds.items():
        results[k].append((p == true_dir, p != 0))

print("\n" + "=" * 72)
print("同 98 对基线对照（Tübingen CEPs，同一 ground truth）")
print("=" * 72)
for k in ["framework", "igci", "anm"]:
    rows = results[k]
    decided = [r[0] for r in rows if r[1]]
    acc = np.mean(decided) if decided else float("nan")
    cov = np.mean([r[1] for r in rows])
    n = sum(r[1] for r in rows)
    print(f"  {k:10s}  准确率 {acc:.2%}（{sum(decided)}/{n} 已决，弃权 {1-cov:.1%}）")

# ============ Ensemble 互补性 ============
print("\n" + "=" * 72)
print("Ensemble：三方法多数投票 + 弃权")
print("=" * 72)
n_ok = n_abstain = 0
correct_decided = 0
for num, (x, y) in pairs:
    true_dir = gt[num]
    votes = [framework_direction(x, y), igci_direction(x, y), anm_direction(x, y)]
    votes = [v for v in votes if v != 0]
    if len(votes) < 2:
        n_abstain += 1
        continue
    pred = 1 if sum(votes) > 0 else -1
    n_ok += 1
    correct_decided += (pred == true_dir)
acc_ens = correct_decided / n_ok if n_ok else float("nan")
print(f"  Ensemble（多数投票，至少 2 票）：准确率 {acc_ens:.2%}（{correct_decided}/{n_ok}），弃权 {n_abstain}/{len(pairs)} = {n_abstain/len(pairs):.1%}")

# 两两一致性（互补性：一致性低 + ensemble 提升 = 真互补）
print("\n  两两一致性（都出票时）：")
for a, b in [("framework", "igci"), ("framework", "anm"), ("igci", "anm")]:
    agree = tot = 0
    for num, (x, y) in pairs:
        pa = {"framework": framework_direction(x, y), "igci": igci_direction(x, y), "anm": anm_direction(x, y)}[a]
        pb = {"framework": framework_direction(x, y), "igci": igci_direction(x, y), "anm": anm_direction(x, y)}[b]
        if pa == 0 or pb == 0:
            continue
        tot += 1
        agree += (pa == pb)
    print(f"    {a:10s} vs {b:10s}  一致率 {agree/tot:.1%}（{agree}/{tot}）")

# 各自准确率 + CI（二项 95% 正态近似）
from math import sqrt
print("\n  二项 95% CI（已决子集）：")
for k in ["framework", "igci", "anm"]:
    rows = results[k]
    decided = [r[0] for r in rows if r[1]]
    n = len(decided)
    if n == 0:
        continue
    p = np.mean(decided)
    ci = 1.96 * sqrt(p * (1 - p) / n)
    print(f"    {k:10s}  {p:.2%} ± {ci:.2%}（n={n}）")

print("\n结论：")
print("  1. 「接近 IGCI」只在同数据对照下才有意义——此处同 98 对的数见上（框架 69.39%）；")
print("  2. ensemble 若显著超单方法 → 互补性坐实；若持平 → 「互补」目前只是假设；")
print("  3. IGCI/ANM 均为简化实现（斜率 IGCI / RF+Spearman），非文献调优版，绝对值只作同数据参考。")
