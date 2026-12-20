"""
因果方向检测 · 尺度操作化改进 + 多操作化对比（2026-12-20）

改进目标：σ 给 59.18%（弱信号），尝试更细/更稳健/更对应框架的「尺度」操作化，
看能否提高准确率。

框架直觉：「尺度」λ 是「观察者态谱」ρ=C/λ（尺度不变 = 对数均匀）。
所以「尺度」的本质 = 分布的「扩散度」/「特征尺度」，更对应的操作化是：
  - 对数尺度 log σ（尺度不变的度量）
  - 相对尺度（变异系数 σ/|μ|，消除量纲）
  - 稳健扩散（IQR、MAD，抗异常值）

本脚本系统试多个操作化，报告各自准确率。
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

# ============ 尺度操作化（多个候选） ============
def safe(fn):
    def wrapper(x):
        try:
            v = fn(x)
            return v if np.isfinite(v) else 0.0
        except Exception:
            return 0.0
    return wrapper

@safe
def s_std(x): return np.std(x)

@safe
def s_iqr(x): return np.subtract(*np.percentile(x, [75, 25]))

@safe
def s_mad(x): return np.median(np.abs(x - np.median(x)))

@safe
def s_gini(x):
    x = np.sort(x)
    n = len(x)
    index = np.arange(1, n + 1)
    return (2 * np.sum(index * x) - (n + 1) * np.sum(x)) / (n * np.sum(x) + 1e-12)

@safe
def s_cv(x):  # 变异系数 σ/|μ|
    return np.std(x) / (np.abs(np.mean(x)) + 1e-12)

@safe
def s_logstd(x): return np.log(np.std(x) + 1e-12)

@safe
def s_logiqr(x):
    iqr = np.subtract(*np.percentile(x, [75, 25]))
    return np.log(iqr + 1e-12)

@safe
def s_range(x): return np.max(x) - np.min(x)

@safe
def s_logrange(x): return np.log(np.max(x) - np.min(x) + 1e-12)

# ============ 判据 + 评估 ============
def evaluate(scale_fn, direction="decreasing"):
    """direction='decreasing': 原因尺度≥结果尺度（大→小）；'increasing': 反向"""
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        sx, sy = scale_fn(x), scale_fn(y)
        if direction == "decreasing":
            pred = 1 if sx >= sy else -1
        else:
            pred = 1 if sx <= sy else -1
        total += 1
        correct += (pred == true_dir)
    return correct / total, total, correct

print("=" * 70)
print("多尺度操作化对比（Tübingen CEPs）")
print("=" * 70)

results = []
for name, fn in [
    ("标准差 σ", s_std),
    ("四分位距 IQR", s_iqr),
    ("中位数绝对偏差 MAD", s_mad),
    ("Gini 系数", s_gini),
    ("变异系数 σ/|μ|", s_cv),
    ("log σ", s_logstd),
    ("log IQR", s_logiqr),
    ("极差 range", s_range),
    ("log range", s_logrange),
]:
    acc_dec, tot, cor = evaluate(fn, "decreasing")
    acc_inc, _, _ = evaluate(fn, "increasing")
    results.append((name, acc_dec, acc_inc, tot, cor))

for name, acc_dec, acc_inc, tot, cor in results:
    print(f"  {name:22s}  递减(大→小) {acc_dec:6.2%}   递增(小→大) {acc_inc:6.2%}")

# ============ 组合判据（投票） ============
print("\n" + "=" * 70)
print("组合判据（多数投票：多个尺度操作化投票）")
print("=" * 70)

# 用所有「递减」方向的判据投票
def evaluate_vote(scale_fns, direction="decreasing"):
    correct = total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        votes = 0
        for fn in scale_fns:
            sx, sy = fn(x), fn(y)
            if direction == "decreasing":
                votes += 1 if sx >= sy else -1
            else:
                votes += 1 if sx <= sy else -1
        pred = 1 if votes > 0 else -1
        total += 1
        correct += (pred == true_dir)
    return correct / total

# 投票组合1：扩散度全家（σ, IQR, MAD, Gini, range）
combo1 = [s_std, s_iqr, s_mad, s_gini, s_range]
print(f"  组合1（扩散度投票：σ+IQR+MAD+Gini+range）：{evaluate_vote(combo1):.2%}")

# 投票组合2：对数尺度（log σ, log IQR, log range）
combo2 = [s_logstd, s_logiqr, s_logrange]
print(f"  组合2（对数尺度投票：logσ+logIQR+logrange）：{evaluate_vote(combo2):.2%}")

# 投票组合3：全部
combo3 = [s_std, s_iqr, s_mad, s_gini, s_range, s_cv, s_logstd, s_logiqr, s_logrange]
print(f"  组合3（全部投票）：{evaluate_vote(combo3):.2%}")

print("\n" + "=" * 70)
