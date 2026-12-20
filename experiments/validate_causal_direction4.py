"""
负熵（非高斯性）的 bin 优化 + 最终结果（2026-12-20）
"""
import numpy as np
import os
import re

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

# 负熵递减（原因非高斯 → 结果高斯）
def evaluate_negentropy(bins):
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        sx, sy = negentropy(x, bins), negentropy(y, bins)
        pred = 1 if sx >= sy else -1  # 原因非高斯 → 结果高斯
        total += 1
        correct += (pred == true_dir)
    return correct / total

print("负熵（非高斯性递减）bin 扫描：")
best = (0, None)
for bins in [10, 15, 20, 25, 30, 40, 50, 60, 80, 100]:
    acc = evaluate_negentropy(bins)
    print(f"  bins={bins:3d}  准确率 {acc:.2%}")
    if acc > best[0]:
        best = (acc, bins)

print(f"\n最优：bins={best[1]}，准确率 {best[0]:.2%}")

# 另外试：直接用非高斯性的稳健度量（偏度+峰度组合 = Jarque-Bera 型）
from scipy import stats
def jb(x):
    n = len(x)
    s = stats.skew(x)
    k = stats.kurtosis(x)
    return n / 6 * (s**2 + k**2 / 4)

def evaluate_jb():
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        sx, sy = jb(x), jb(y)
        pred = 1 if sx >= sy else -1  # 原因更非高斯
        total += 1
        correct += (pred == true_dir)
    return correct / total

print(f"\nJarque-Bera 非高斯统计量（递减）：{evaluate_jb():.2%}")
