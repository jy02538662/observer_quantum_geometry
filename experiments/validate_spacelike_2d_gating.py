# -*- coding: utf-8 -*-
"""
具身智能补缺口（2026-12-20 续）：
  ①（负熵差异, MI）二维判据：因果 vs 共同原因 vs 独立 三分类（common-cause 对照的升级）
  ② 置信度门控：Gini 与负熵两操作化一致才出票、冲突弃权——准确率-覆盖率曲线
数据：Tübingen 98 对（experiments/tuebingen_pairs/）+ 合成 common-cause/独立对（同 validate_spacelike_controls 口径）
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
    c_xy, _, _ = np.histogram2d(x, y, bins=bins)
    pxy = c_xy / c_xy.sum()
    px = pxy.sum(axis=1, keepdims=True)
    py = pxy.sum(axis=0, keepdims=True)
    mask = pxy > 0
    return float(np.sum(pxy[mask] * np.log(pxy[mask] / (px @ py)[mask])))

def gini(x):
    x = np.sort(x); n = len(x); idx = np.arange(1, n + 1)
    return (2 * np.sum(idx * x) - (n + 1) * np.sum(x)) / (n * np.sum(x) + 1e-12)

# ============ 数据：因果 98 + common-cause 200 + 独立 200 ============
causal_pts, cc_pts, indep_pts = [], [], []
for num in sorted(gt):
    pair = load_pair(num)
    if pair is None:
        continue
    x, y = pair
    causal_pts.append((abs(negentropy(x) - negentropy(y)), mutual_information(x, y)))
rng = np.random.default_rng(1)
for _ in range(200):
    Z = rng.exponential(1.0, 200)
    aX, bX = rng.uniform(0.2, 1.5, 2)
    aY, bY = rng.uniform(0.2, 1.5, 2)
    X = aX * Z + bX * Z ** 2 + rng.laplace(0, 0.2, 200)
    Y = aY * Z + bY * Z ** 2 + rng.laplace(0, 0.2, 200)
    cc_pts.append((abs(negentropy(X) - negentropy(Y)), mutual_information(X, Y)))
rng0 = np.random.default_rng(0)
for _ in range(200):
    x = rng0.exponential(1.0, 200)
    y = rng0.exponential(1.0, 200)
    indep_pts.append((abs(negentropy(x) - negentropy(y)), mutual_information(x, y)))

causal_pts, cc_pts, indep_pts = map(np.array, [causal_pts, cc_pts, indep_pts])

print("=" * 72)
print("① 二维判据（负熵差异, MI）：三组中位数")
print("=" * 72)
for name, pts in [("因果", causal_pts), ("共同原因", cc_pts), ("独立", indep_pts)]:
    print(f"  {name:8s} 负熵差异 {np.median(pts[:,0]):.3f}  MI {np.median(pts[:,1]):.3f}")

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

X = np.vstack([causal_pts, cc_pts, indep_pts])
y = np.hstack([np.zeros(len(causal_pts)), np.ones(len(cc_pts)), 2 * np.ones(len(indep_pts))]).astype(int)
perm = np.random.RandomState(0).permutation(len(y))
X, y = X[perm], y[perm]
cut = int(0.7 * len(y))
sc = StandardScaler().fit(X[:cut])
clf = LogisticRegression(C=1.0, max_iter=1000).fit(sc.transform(X[:cut]), y[:cut])
pred = clf.predict(sc.transform(X[cut:]))
acc3 = np.mean(pred == y[cut:])
# 逐类
print(f"\n  三分类（逻辑回归，30% 留出）：总准确率 {acc3:.2%}")
for c, name in enumerate(["因果", "共同原因", "独立"]):
    m = y[cut:] == c
    print(f"    {name}: {np.mean(pred[m] == c):.2%}（{m.sum()} 个）")
# 关键问题：共同原因 vs 因果 能否分开
m2 = y[cut:] <= 1
acc2 = np.mean((pred[m2] <= 1) == (y[cut:][m2] <= 1))
print(f"\n  关键对照（因果 vs 共同原因，二分类）：")
b = (y < 2)
Xb, yb = X[b], y[b].astype(int)
perm2 = np.random.RandomState(0).permutation(len(yb))
Xb, yb = Xb[perm2], yb[perm2]
cut2 = int(0.7 * len(yb))
sc2 = StandardScaler().fit(Xb[:cut2])
clf2 = LogisticRegression(C=1.0, max_iter=1000).fit(sc2.transform(Xb[:cut2]), yb[:cut2])
acc2 = clf2.score(sc2.transform(Xb[cut2:]), yb[cut2:])
print(f"  二维（负熵差异, MI）区分因果 vs 共同原因：{acc2:.2%}")
print(f"  （对照：单维负熵差异 ≈ {np.mean((cc_pts[:,0] < 0.133).astype(int) == 0):.2%} 把共同原因划为因果——二维把 MI 加进来应显著提升）")

print()
print("=" * 72)
print("② 置信度门控：Gini 与负熵一致才出票（98 对，方向=递减）")
print("=" * 72)
pairs98 = [(num, load_pair(num)) for num in sorted(gt) if load_pair(num) is not None]
agree = dis = 0
correct_agree = correct_all = 0
results = []
for num, (x, y) in pairs98:
    d_gini = 1 if gini(x) >= gini(y) else -1
    d_neg = 1 if negentropy(x) >= negentropy(y) else -1
    true = gt[num]
    if d_gini == d_neg:
        agree += 1
        correct_agree += (d_gini == true)
        results.append((num, d_gini, true, d_gini == true, "agree"))
    else:
        dis += 1
        results.append((num, None, true, None, "abstain"))
    correct_all += (d_gini == true)
print(f"  一致出票：{agree}/{len(pairs98)}，出票准确率 {correct_agree/agree:.2%}（全出票 69.39% 对照）")
print(f"  弃权：{dis}/{len(pairs98)}")
print(f"  若弃权当错（保守口径）：总准确率 {correct_agree/len(pairs98):.2%}")
# 覆盖率-准确率曲线（出票阈值放宽：仅 Gini 出票 = 基线）
print(f"\n  基线对照：Gini 单独 66.33%、负熵单独 69.39%、门控出票 {correct_agree/agree if agree else float('nan'):.2%}")
print("  结论：若门控出票准确率显著 > 69.39%，「置信度门控」形态的互补性成立（弃权换精度）。")
