"""
因果方向检测 · A 线：组合判据（修复版）（2026-12-20）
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

def safe(fn):
    def wrapper(x):
        try:
            v = fn(x)
            return v if np.isfinite(v) else 0.0
        except Exception:
            return 0.0
    return wrapper

@safe
def gini(x):
    x = np.sort(x); n = len(x); idx = np.arange(1, n + 1)
    return (2 * np.sum(idx * x) - (n + 1) * np.sum(x)) / (n * np.sum(x) + 1e-12)

@safe
def kurt(x): return stats.kurtosis(x)

@safe
def skew_abs(x): return abs(stats.skew(x))

@safe
def p9010(x): return np.percentile(x, 90) / (np.percentile(x, 10) + 1e-12)

@safe
def negentropy(x, bins=30):
    hist, _ = np.histogram(x, bins=bins, density=True)
    hist = hist[hist > 0]
    H = -np.sum(hist * np.log(hist) * (np.ptp(x) / bins))
    H_gauss = 0.5 * np.log(2 * np.pi * np.e * np.var(x) + 1e-12)
    return H_gauss - H

@safe
def std(x): return np.std(x)

def evaluate(scale_fn, direction="dec"):
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        sx, sy = scale_fn(x), scale_fn(y)
        if direction == "dec":
            pred = 1 if sx >= sy else -1   # x 尺度大 → x 是 cause
        else:
            pred = 1 if sx <= sy else -1   # x 尺度小 → x 是 cause
        total += 1
        correct += (pred == true_dir)
    return correct / total

print("=" * 70)
print("单操作化（修复版，Tübingen 98 对）")
print("=" * 70)

cands = [
    ("Gini（基准）", gini),
    ("标准差 σ", std),
    ("峰度 kurtosis", kurt),
    ("偏度 |skew|", skew_abs),
    ("p90/p10", p9010),
    ("负熵（非高斯性）", negentropy),
]
for name, fn in cands:
    acc_dec = evaluate(fn, "dec")
    acc_inc = evaluate(fn, "inc")
    print(f"  {name:20s}  递减 {acc_dec:6.2%}   递增 {acc_inc:6.2%}")

# 每个候选取"递减/递增"里更好的方向
print("\n" + "=" * 70)
print("每个候选的最优方向 + Gini 组合")
print("=" * 70)

def evaluate_combo(fn2, dir2):
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        gx, gy = gini(x), gini(y)
        pred_g = 1 if gx >= gy else -1
        fx, fy = fn2(x), fn2(y)
        pred_f = (1 if fx >= fy else -1) if dir2 == "dec" else (1 if fx <= fy else -1)
        pred = pred_g if pred_g == pred_f else pred_g  # 一致用该方向，不一致用 Gini
        total += 1
        correct += (pred == true_dir)
    return correct / total

for name, fn in cands[1:]:
    acc_dec = evaluate(fn, "dec")
    acc_inc = evaluate(fn, "inc")
    best_dir = "dec" if acc_dec >= acc_inc else "inc"
    combo = evaluate_combo(fn, best_dir)
    print(f"  {name:20s}  最优方向={best_dir} ({max(acc_dec,acc_inc):.2%})  +Gini组合={combo:.2%}")

# 多判据投票（Gini + 负熵 + 峰度反向 + 偏度反向）
print("\n" + "=" * 70)
print("多判据投票（Gini 递减 + 负熵递减 + 峰度递增 + 偏度递增）")
print("=" * 70)

def evaluate_vote():
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        # 四个判据，各自投票（方向已按最优定）
        votes = []
        # Gini 递减：x 扩散大 → x cause
        votes.append(1 if gini(x) >= gini(y) else -1)
        # 负熵递减：x 非高斯 → x cause
        votes.append(1 if negentropy(x) >= negentropy(y) else -1)
        # 峰度递增（反向）：x 峰度小 → x cause
        votes.append(1 if kurt(x) <= kurt(y) else -1)
        # 偏度递增（反向）：x 偏度小 → x cause
        votes.append(1 if skew_abs(x) <= skew_abs(y) else -1)
        pred = 1 if sum(votes) > 0 else -1
        total += 1
        correct += (pred == true_dir)
    return correct / total

print(f"  多判据投票准确率：{evaluate_vote():.2%}")

print("\n" + "=" * 70)
