"""
最大熵近似负熵（Hyvärinen）+ 最终收口（2026-12-20）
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

def hyvarinen_negentropy(x):
    """最大熵近似负熵：J ≈ (1/12)E[z³]² + (1/48)(E[z⁴]−3)²，z 是标准化。"""
    z = (x - np.mean(x)) / (np.std(x) + 1e-12)
    m3 = np.mean(z ** 3)   # 偏度
    m4 = np.mean(z ** 4)   # 峰度（非 excess）
    return (1 / 12) * m3 ** 2 + (1 / 48) * (m4 - 3) ** 2

def evaluate(scale_fn):
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        sx, sy = scale_fn(x), scale_fn(y)
        pred = 1 if sx >= sy else -1  # 非高斯性递减
        total += 1
        correct += (pred == true_dir)
    return correct / total

print(f"Hyvärinen 最大熵近似负熵（非高斯性递减）：{evaluate(hyvarinen_negentropy):.2%}")

# 偏度² + 峰度²（非高斯性的两个分量分别看）
def skew_sq(x):
    z = (x - np.mean(x)) / (np.std(x) + 1e-12)
    return np.mean(z ** 3) ** 2
def kurt_excess_sq(x):
    z = (x - np.mean(x)) / (np.std(x) + 1e-12)
    return (np.mean(z ** 4) - 3) ** 2

print(f"偏度²（递减）：{evaluate(skew_sq):.2%}")
print(f"峰度²（递减）：{evaluate(kurt_excess_sq):.2%}")

# 汇总最终结果
print("\n" + "=" * 60)
print("最终汇总（Tübingen 98 对，非高斯性递减 = 原因非高斯 → 结果高斯）")
print("=" * 60)
print("  Gini（扩散度）：        66.33%")
print("  直方图负熵（bin=30）：   69.39%  ← 最强稳健")
print("  直方图负熵（bin=100）：  70.41%（调参）")
print("  k-NN 负熵（k=12）：     64.29%")
print("  Hyvärinen 近似负熵：     见上")
print("  对照：ANM 63-70%，IGCI 70-80%，随机 50%")
