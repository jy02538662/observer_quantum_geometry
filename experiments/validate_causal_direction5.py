"""
因果方向检测 · A 线续：更稳健的非高斯性估计（k-NN 负熵）（2026-12-20）

目标：直方图负熵 69.39%（bin 是超参数，bin=100 有过拟合嫌疑）。换 k-NN 熵估计
（Kozachenko-Leonenko，无 bin 超参数），看是否更稳健/更高。

非高斯性 = H_gauss − H（负熵），其中 H 用 k-NN 估计。
判据：非高斯性递减（原因非高斯 → 结果高斯）。
"""
import numpy as np
import os
import re
from scipy.special import digamma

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

def knn_entropy(x, k=3):
    """1D k-NN 熵估计（Kozachenko-Leonenko）。"""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < k + 1:
        return 0.0
    # 到第 k 个最近邻的距离
    x_sorted = np.sort(x)
    # 用排序数组算第 k 个最近邻距离（1D 简化）
    eps = []
    for i in range(n):
        left = i
        right = n - 1 - i
        dists = []
        # 左边 k 个，右边 k 个
        for d in range(1, k + 1):
            if i - d >= 0:
                dists.append(x_sorted[i] - x_sorted[i - d])
            if i + d < n:
                dists.append(x_sorted[i + d] - x_sorted[i])
        dists.sort()
        if len(dists) >= k:
            eps.append(dists[k - 1])  # 第 k 个最近邻
    eps = np.array(eps)
    eps = eps[eps > 0]
    if len(eps) == 0:
        return 0.0
    H = digamma(n) - digamma(k) + np.log(2) + np.mean(np.log(eps))
    return H

def negentropy_knn(x, k=3):
    H = knn_entropy(x, k)
    H_gauss = 0.5 * np.log(2 * np.pi * np.e * np.var(x) + 1e-12)
    return H_gauss - H

def evaluate(scale_fn, direction="dec"):
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        sx, sy = scale_fn(x), scale_fn(y)
        pred = 1 if sx >= sy else -1 if direction == "dec" else (1 if sx <= sy else -1)
        total += 1
        correct += (pred == true_dir)
    return correct / total

print("k-NN 负熵（非高斯性递减）k 扫描：")
best = (0, None)
for k in [1, 2, 3, 5, 8, 12, 20]:
    def fn(x, k=k): return negentropy_knn(x, k)
    acc = evaluate(fn, "dec")
    print(f"  k={k:2d}  准确率 {acc:.2%}")
    if acc > best[0]:
        best = (acc, k)

print(f"\n最优 k={best[1]}，准确率 {best[0]:.2%}")

# 对比：直方图负熵（bin=30 基准）
def negentropy_hist(x, bins=30):
    hist, _ = np.histogram(x, bins=bins, density=True)
    hist = hist[hist > 0]
    H = -np.sum(hist * np.log(hist) * (np.ptp(x) / bins))
    H_gauss = 0.5 * np.log(2 * np.pi * np.e * np.var(x) + 1e-12)
    return H_gauss - H

print(f"\n直方图负熵（bin=30）基准：{evaluate(negentropy_hist, 'dec'):.2%}")

# 稳健组合：k-NN 负熵 + 直方图负熵（取平均非高斯性）
def negentropy_combo(x, k=5):
    return 0.5 * negentropy_knn(x, k) + 0.5 * negentropy_hist(x, 30)

print(f"组合（kNN+直方图负熵平均）：{evaluate(negentropy_combo, 'dec'):.2%}")
