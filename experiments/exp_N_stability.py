# -*- coding: utf-8 -*-
"""
N 精确化收尾（2026-12-20 续）：τ 平台 + 判别器容量稳定性（CIFAR 8 变换域）

两个缺的统计规范：
  1. τ 平台：N(τ) 在 τ∈{0.55..0.90} 的扫描（此前只报了 0.6/0.7/0.8 三个点）；
  2. 判别器容量稳定性（「N 是数据内禀性质」的弱证）：线性 LR vs 小 MLP 判别器给出的 N 是否一致。
数据：experiments/cifar_domains/（F_*.npy 特征缓存 + hf 标签）。
"""
import os
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("FEAT_CACHE", os.path.join(_SCRIPT_DIR, "cifar_domains") if not os.path.isdir(r"D:\OQG_data\cifar_domains") else r"D:\OQG_data\cifar_domains")
dnames = ["D0_orig", "D1_bright", "D2_contsat", "D3_hue", "D4_noise05", "D5_noise15", "D6_blur", "D7_rot10"]
F = {d: np.load(os.path.join(OUT, "F_" + d + ".npy")) for d in dnames}

from datasets import load_dataset
ds = load_dataset("uoft-cs/cifar10", cache_dir=os.path.join(OUT, "hf"))["train"]
y_raw = np.array([ds[i]["label"] for i in range(len(ds))])
idx = []
for c in range(10):
    idx.extend(list(np.where(y_raw == c)[0][:300]))
y0 = y_raw[np.array(idx)]

def pair_acc(a, b, clf):
    X = np.vstack([F[a], F[b]])
    y = np.hstack([np.zeros(len(F[a])), np.ones(len(F[b]))])
    perm = np.random.RandomState(0).permutation(len(y)); X, y = X[perm], y[perm]
    cut = int(0.8 * len(y))
    sc = StandardScaler().fit(X[:cut])
    c = clf()
    c.fit(sc.transform(X[:cut]), y[:cut])
    return float(c.score(sc.transform(X[cut:]), y[cut:]))

def cluster_N(acc_mat, tau, names):
    adj = {d: set() for d in names}
    for i in range(8):
        for j in range(i + 1, 8):
            if acc_mat[(names[i], names[j])] <= tau:
                adj[names[i]].add(names[j]); adj[names[j]].add(names[i])
    visited, clusters = set(), []
    for d in names:
        if d in visited: continue
        stack, comp = [d], []
        while stack:
            u = stack.pop()
            if u in visited: continue
            visited.add(u); comp.append(u)
            stack.extend(adj[u] - visited)
        clusters.append(sorted(comp))
    return len(clusters), clusters

print("=" * 72)
print("判别器容量稳定性：线性 LR vs 小 MLP（CIFAR 8 域，28 对判别）")
print("=" * 72)

from sklearn.neural_network import MLPClassifier

variants = {
    "线性 LR（C=1）": lambda: LogisticRegression(C=1.0, max_iter=500),
    "小 MLP（64 隐单元）": lambda: MLPClassifier(hidden_layer_sizes=(64,), max_iter=300, random_state=0),
    "中 MLP（256 隐单元）": lambda: MLPClassifier(hidden_layer_sizes=(256,), max_iter=300, random_state=0),
}

acc_mats = {}
for vname, mk in variants.items():
    mat = {}
    for i in range(8):
        for j in range(i + 1, 8):
            mat[(dnames[i], dnames[j])] = pair_acc(dnames[i], dnames[j], mk)
    acc_mats[vname] = mat
    vals = np.array(list(mat.values()))
    print(f"\n  [{vname}] acc: min {vals.min():.3f} / median {np.median(vals):.3f} / max {vals.max():.3f}")
    print(f"    τ 平台：", end="")
    Ns = []
    for tau in [0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]:
        N, _ = cluster_N(mat, tau, dnames)
        Ns.append(N)
        print(f" τ={tau}→N={N}", end="")
    print()
    # 聚类结构（τ=0.7）
    N70, clusters = cluster_N(mat, 0.70, dnames)
    print(f"    τ=0.7 聚类：{clusters}")

print()
print("判决：若三种判别器的 N(τ) 平台一致（都 N=5@0.7、聚类结构相同）→ N 对判别器容量稳定，")
print("「N 是数据内禀性质」获得弱证；若 MLP 给出更小 N → N 依赖判别器强度（方法需标定判别器）。")
