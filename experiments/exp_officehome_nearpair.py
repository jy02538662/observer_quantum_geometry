# -*- coding: utf-8 -*-
"""
Office-Home 近域对压缩演示（2026-12-20 续，实验 4）

预印本 1.32-6 §六·六「下一步」：真实近域数据上演示「表面域压缩成真实维度」——
候选 = VLCS 的 Caltech vs PASCAL、Office-Home 的 Art vs Clipart。
VLCS 的 HF 镜像不存在（Yooniel 系列为空壳），改用已缓存的 Office-Home（flwrlabs/office-home）。

本脚本：Art vs Clipart（已知最难/最近的域对）的两两判别 + τ 聚类：
  - 若 acc 低（≤τ=0.70）→ 近域压缩演示成功（N=1，两域合并）；
  - 若 acc 高 → 全量域对层面压缩仍不演示（PACS 同结论），记录为诚实负结果。
特征：预训练 ResNet18（冻结，全局平均池化 512 维，缓存 F1_Art/F1_Clipart）；
判别器：逻辑回归（C=1，标准化，80/20 留出，5 次类平衡 150/类划分）。
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, json
import numpy as np
from datasets import load_dataset
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CACHE = os.environ.get("HF_CACHE", os.path.join(_SCRIPT_DIR, "officehome_hf") if not os.path.isdir(r"D:\OQG_data\officehome_hf") else r"D:\OQG_data\officehome_hf")
FEAT = os.environ.get("OFFICEHOME_FEAT", os.path.join(_SCRIPT_DIR, "officehome_feat") if not os.path.isdir(r"D:\OQG_data\officehome_feat") else r"D:\OQG_data\officehome_feat")
np.random.seed(42)

print("[1/3] 加载 Office-Home（flwrlabs/office-home）...", flush=True)
ds = load_dataset("flwrlabs/office-home", cache_dir=CACHE)["train"]
domains = list(dict.fromkeys(ds["domain"]))
print("域:", domains, "| 类数:", len(set(ds["label"])), "| 样本:", len(ds))

F = {}
lab = {}
for d in domains:
    fpath = os.path.join(FEAT, "F1_" + d + ".npy")
    if os.path.exists(fpath):
        F[d] = np.load(fpath)
        lab[d] = np.array([ds["label"][i] for i in range(len(ds)) if ds["domain"][i] == d])
        print(f"  {d}: 特征缓存 {len(F[d])} 张", flush=True)

# 只有 Art 与 Clipart 两个域的特征已缓存（Product/Real World 未提取）
if "Art" in F and "Clipart" in F:
    a, b = "Art", "Clipart"
else:
    print("Art/Clipart 特征缺失，退出"); sys.exit(1)

print(f"\n[2/3] {a} vs {b} 两两判别（5 次类平衡 150/类划分）...", flush=True)
def pair_acc(d1, d2, per_class=150, trials=5):
    accs = []
    n_classes = len(set(lab[d1]) | set(lab[d2]))
    for _ in range(trials):
        sel1, sel2 = [], []
        for c in range(n_classes):
            i1 = np.where(lab[d1] == c)[0]
            i2 = np.where(lab[d2] == c)[0]
            if len(i1) > per_class: i1 = np.random.choice(i1, per_class, replace=False)
            if len(i2) > per_class: i2 = np.random.choice(i2, per_class, replace=False)
            sel1.append(i1); sel2.append(i2)
        sel1 = np.concatenate(sel1); sel2 = np.concatenate(sel2)
        X = np.vstack([F[d1][sel1], F[d2][sel2]])
        y = np.hstack([np.zeros(len(sel1)), np.ones(len(sel2))])
        perm = np.random.permutation(len(y)); X, y = X[perm], y[perm]
        cut = int(0.8 * len(y))
        sc = StandardScaler().fit(X[:cut])
        clf = LogisticRegression(C=1.0, max_iter=1000).fit(sc.transform(X[:cut]), y[:cut])
        accs.append(clf.score(sc.transform(X[cut:]), y[cut:]))
    return float(np.mean(accs)), float(np.std(accs))

m, s = pair_acc(a, b)
print(f"  {a} vs {b}: acc = {m:.3f} ± {s:.3f}")

print(f"\n[3/3] τ 聚类（{a},{b} 两域）...", flush=True)
for tau in [0.60, 0.70, 0.80, 0.90]:
    merged = m <= tau
    clusters = [[a, b]] if merged else [[a], [b]]
    print(f"  τ={tau}: {'合并（N=1）' if merged else '不合并（N=2）'} {clusters}")

print("\n对照（PACS §六·六）：最低对 art_painting vs photo = 0.966 ± 0.003（压缩不演示）；")
print(f"结论：{a} vs {b} 的 acc={m:.3f}" + ("——近域压缩演示成功（N=1）" if m <= 0.70 else
      f"——全量域对层面仍高度可分，压缩不演示（诚实负结果：近域压缩需要更近的域对或更弱判别器）"))
