"""
完整类空 · 真实数据测试（2026-12-20）

完整类空核心类比：「对易（统计独立）⟺ 类空（尺度递增/对称）」。
操作化：尺度差异 = 负熵差异 |neg(x)−neg(y)|，统计相关性 = 互信息 MI(x,y)。

测试命题：因果（尺度递减，负熵差异大）⟹ 统计相关（MI 高）；类空（尺度递增/对称，负熵差异小）⟹ 统计独立（MI 低）。

方法：
  1. 用 Tübingen CEPs（因果对，负熵差异大）+ 模拟「独立对」（x⊥y，负熵差异≈0）混合；
  2. 看「负熵差异」能否区分「因果对」和「独立对」（即完整类空的「对易⟺类空」判据）；
  3. 顺带看 Tübingen 内部：负熵差异 与 MI 的相关性（因果方向越明确→越相关？）。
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

def negentropy(x, bins=30):
    hist, _ = np.histogram(x, bins=bins, density=True)
    hist = hist[hist > 0]
    H = -np.sum(hist * np.log(hist) * (np.ptp(x) / bins))
    H_gauss = 0.5 * np.log(2 * np.pi * np.e * np.var(x) + 1e-12)
    return H_gauss - H

def mutual_information(x, y, bins=20):
    """2D 直方图互信息。"""
    c_xy, _, _ = np.histogram2d(x, y, bins=bins)
    pxy = c_xy / c_xy.sum()
    px = pxy.sum(axis=1, keepdims=True)
    py = pxy.sum(axis=0, keepdims=True)
    mask = pxy > 0
    mi = np.sum(pxy[mask] * np.log(pxy[mask] / (px @ py)[mask]))
    return mi

# ============ 1. Tübingen 因果对：负熵差异 vs MI ============
print("=" * 70)
print("1. Tübingen 因果对（98 对）：负熵差异 vs 互信息")
print("=" * 70)

neg_diffs = []
mis = []
for num, true_dir in sorted(gt.items()):
    pair = load_pair(num)
    if pair is None:
        continue
    x, y = pair
    neg_diffs.append(abs(negentropy(x) - negentropy(y)))
    mis.append(mutual_information(x, y))

neg_diffs = np.array(neg_diffs)
mis = np.array(mis)

# 相关性：负熵差异 vs MI
r, p = stats.spearmanr(neg_diffs, mis)
print(f"  负熵差异 与 互信息 的 Spearman 相关：ρ={r:.3f}（p={p:.3f}）")

# 分高低组看 MI 差异
median_diff = np.median(neg_diffs)
high = mis[neg_diffs >= median_diff]
low = mis[neg_diffs < median_diff]
print(f"  负熵差异高组 MI 中位数：{np.median(high):.3f}")
print(f"  负熵差异低组 MI 中位数：{np.median(low):.3f}")

# ============ 2. 因果对 vs 独立对（模拟）的区分 ============
print("\n" + "=" * 70)
print("2. 因果对（Tübingen）vs 独立对（模拟）：负熵差异能否区分")
print("=" * 70)

rng = np.random.default_rng(0)
# 模拟独立对：x 和 y 独立同分布（负熵差异 ≈ 0，MI ≈ 0）
indep_neg_diffs = []
indep_mis = []
for _ in range(200):
    # 模拟和 Tübingen 类似的非高斯分布（如指数分布）
    x = rng.exponential(1.0, 200)
    y = rng.exponential(1.0, 200)  # 独立同分布
    indep_neg_diffs.append(abs(negentropy(x) - negentropy(y)))
    indep_mis.append(mutual_information(x, y))

indep_neg_diffs = np.array(indep_neg_diffs)
indep_mis = np.array(indep_mis)

print(f"  因果对负熵差异：中位数 {np.median(neg_diffs):.3f}，MI 中位数 {np.median(mis):.3f}")
print(f"  独立对负熵差异：中位数 {np.median(indep_neg_diffs):.3f}，MI 中位数 {np.median(indep_mis):.3f}")

# 用负熵差异分类「因果 vs 独立」的准确率（阈值 = 两类中位数中点）
threshold = (np.median(neg_diffs) + np.median(indep_neg_diffs)) / 2
correct_causal = np.sum(neg_diffs > threshold)  # 因果对：负熵差异大
correct_indep = np.sum(indep_neg_diffs <= threshold)  # 独立对：负熵差异小
acc = (correct_causal + correct_indep) / (len(neg_diffs) + len(indep_neg_diffs))
print(f"\n  用负熵差异区分「因果 vs 独立」的准确率：{acc:.2%}")

print("\n" + "=" * 70)
print("结论：")
print("  - 若负熵差异与 MI 正相关 → 「尺度递减（因果）⟹ 相关、尺度递增（类空）⟹ 独立」有信号；")
print("  - 若负熵差异能区分因果对/独立对 → 完整类空的「对易⟺类空」判据在真实数据上可用。")
