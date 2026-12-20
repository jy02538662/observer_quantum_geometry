# -*- coding: utf-8 -*-
"""CIFAR-10 变换域：压缩演示 + R vs N 初检

预印本《具身智能泛化的可学习性判据》§六·七。
8 个变换域（原图 + 7 档变换）× 10 类；预训练 ResNet18 冻结特征 + 逻辑回归。
A. Algorithm 1：8 域两两判别 → τ 聚类（压缩演示 8→5）
B. R vs N：固定评测空间（3 留出域 × 10 类 = 30 组合），R 三样（cnt/cov/logit）
Code: `py -m experiments.exp_cifar_domains`
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, time, itertools
import numpy as np
import torch
import torchvision.transforms as T
from torchvision.models import resnet18, ResNet18_Weights
from datasets import load_dataset
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from experiments._common import report

OUT = os.environ.get("FEAT_CACHE", os.path.join(os.path.dirname(os.path.abspath(__file__)), "cifar_domains") if not os.path.isdir(r"D:\OQG_data\cifar_domains") else r"D:\OQG_data\cifar_domains")
os.makedirs(OUT, exist_ok=True)
torch.manual_seed(42); np.random.seed(42)

R = {}

ds = load_dataset("uoft-cs/cifar10", cache_dir=os.path.join(OUT, "hf"))["train"]
y_raw = np.array([ds[i]["label"] for i in range(len(ds))])
idx = []
for c in range(10):
    idx.extend(list(np.where(y_raw == c)[0][:300]))
y0 = y_raw[np.array(idx)]


def make_domains():
    X_raw = np.stack([np.asarray(ds[i]["img"]) for i in range(len(ds))])[np.array(idx)]
    def apply(X, fn):
        out = []
        for img in X:
            p = torch.from_numpy(img).permute(2, 0, 1).float() / 255.0
            out.append(np.asarray(fn(p).permute(1, 2, 0) * 255).astype(np.uint8))
        return np.stack(out)
    return {
        "D0_orig": X_raw,
        "D1_bright": apply(X_raw, T.ColorJitter(brightness=0.4)),
        "D2_contsat": apply(X_raw, T.ColorJitter(contrast=0.4, saturation=0.4)),
        "D3_hue": apply(X_raw, T.ColorJitter(hue=0.15)),
        "D4_noise05": apply(X_raw, lambda p: p + 0.05 * torch.randn_like(p)),
        "D5_noise15": apply(X_raw, lambda p: p + 0.15 * torch.randn_like(p)),
        "D6_blur": apply(X_raw, T.GaussianBlur(kernel_size=3, sigma=1.0)),
        "D7_rot10": apply(X_raw, T.RandomRotation(10)),
    }


F = {}
cache_names = ["D0_orig","D1_bright","D2_contsat","D3_hue","D4_noise05","D5_noise15","D6_blur","D7_rot10"]
if all(os.path.exists(os.path.join(OUT, "F_" + d + ".npy")) for d in cache_names):
    F = {d: np.load(os.path.join(OUT, "F_" + d + ".npy")) for d in cache_names}
else:
    domains = make_domains()
    MEAN, STD = [0.485, 0.456, 0.406], [0.229, 0.224, 0.225]
    tf = T.Compose([T.Resize(224), T.Normalize(MEAN, STD)])
    model = resnet18(weights=ResNet18_Weights.IMAGENET1K_V1)
    model.fc = torch.nn.Identity()
    model.eval()
    for d, Xd in domains.items():
        feats = []
        with torch.no_grad():
            for i in range(0, len(Xd), 250):
                batch = torch.from_numpy(Xd[i:i + 250]).permute(0, 3, 1, 2).float() / 255.0
                feats.append(model(tf(batch)).numpy())
        F[d] = np.vstack(feats)
    for d, v in F.items():
        np.save(os.path.join(OUT, "F_" + d + ".npy"), v)

dnames = list(F.keys())


def pair_acc(a, b):
    X = np.vstack([F[a], F[b]])
    y = np.hstack([np.zeros(len(F[a])), np.ones(len(F[b]))])
    perm = np.random.permutation(len(y)); X, y = X[perm], y[perm]
    cut = int(0.8 * len(y))
    sc = StandardScaler().fit(X[:cut])
    clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(X[:cut]), y[:cut])
    return float(clf.score(sc.transform(X[cut:]), y[cut:]))


acc_matrix = {}
for i in range(8):
    for j in range(i + 1, 8):
        acc_matrix[f"{dnames[i]} vs {dnames[j]}"] = round(pair_acc(dnames[i], dnames[j]), 3)
R["step1_pairwise_acc"] = acc_matrix

clusters_by_tau = {}
for tau in [0.60, 0.70, 0.80]:
    adj = {d: set() for d in dnames}
    for key, m in acc_matrix.items():
        a, b = key.split(" vs ")
        if m <= tau:
            adj[a].add(b); adj[b].add(a)
    visited = set(); clusters = []
    for d in dnames:
        if d in visited:
            continue
        stack = [d]; comp = []
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u); comp.append(u)
            stack.extend(adj[u] - visited)
        clusters.append(sorted(comp))
    clusters_by_tau[str(tau)] = {"N": len(clusters), "clusters": clusters}
R["step2_clustering"] = clusters_by_tau

eval_domains = ["D0_orig", "D4_noise05", "D7_rot10"]
train_pool = [d for d in dnames if d not in eval_domains]


def train_eval(train_domains):
    Xtr = np.vstack([F[d] for d in train_domains])
    ytr = np.concatenate([y0] * len(train_domains))
    sc = StandardScaler().fit(Xtr)
    clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(Xtr), ytr)
    per_class = []
    for d in eval_domains:
        for c in range(10):
            ci = np.where(y0 == c)[0]
            per_class.append(float(clf.score(sc.transform(F[d][ci]), y0[ci])))
    return per_class


RvsN = {}
for k in [1, 2, 3, 4, 5]:
    runs = [train_eval(list(c)) for c in itertools.combinations(train_pool, k)]
    RvsN[str(k)] = {}
    for s in [0.6, 0.7]:
        cnt = float(np.mean([sum(1 for v in a if v >= s) for a in runs]))
        cov = cnt / 30.0
        RvsN[str(k)][f"cnt_{s}"] = round(cnt, 1)
        RvsN[str(k)][f"cov_{s}"] = round(cov, 3)
    RvsN[str(k)]["avg"] = round(float(np.mean([np.mean(a) for a in runs])), 3)
R["step3_RvsN"] = RvsN

xs = np.log(np.arange(1, 6, dtype=float))
R["slope"] = {
    "log cnt(0.6) ~ log N 斜率": round(np.polyfit(xs, np.log(np.array([RvsN[str(k)]["cnt_0.6"] for k in [1, 2, 3, 4, 5]])), 1)[0], 2),
    "框架候选斜率": 2.0,
    "读法": "簇数档位下初步读数 0.2–0.3；按有效维度重排后降至 ≈0（见 exp_cifar_effN）——受『簇数高估 N』伪影影响，不构成对框架候选的判决也不构成支持；图像侧无法给出可靠 R–N 幂律",
}
report(R, "exp_cifar_domains")
