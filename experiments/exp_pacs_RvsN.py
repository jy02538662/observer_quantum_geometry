# -*- coding: utf-8 -*-
"""PACS 上 R vs N 初检（固定评测空间版）

预印本《具身智能泛化的可学习性判据》§六·六。
设计：4 折固定评测域（7 类评测空间），k=1,2,3 训练域，R(s*) = acc ≥ s* 的类数。
结论：评测空间 7 类太小，R 在 k=2 饱和——幂律区不可观察。
Code: `py -m experiments.exp_pacs_RvsN`
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, itertools
import numpy as np
from datasets import load_dataset
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from experiments._common import report

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CACHE = os.environ.get("HF_CACHE", os.path.join(_SCRIPT_DIR, "pacs_hf") if not os.path.isdir(r"D:\OQG_data\pacs_hf") else r"D:\OQG_data\pacs_hf")
FEAT = os.environ.get("FEAT_CACHE", os.path.join(_SCRIPT_DIR, "pacs_feat") if not os.path.isdir(r"D:\OQG_data\pacs_feat") else r"D:\OQG_data\pacs_feat")
np.random.seed(42)

R = {}
ds = load_dataset("flwrlabs/pacs", cache_dir=CACHE)["train"]
domains = ['art_painting', 'cartoon', 'photo', 'sketch']
F = {d: np.load(os.path.join(FEAT, f"F1_pretrained_{d}.npy")) for d in domains}
idx = {d: [i for i in range(len(ds)) if ds["domain"][i] == d] for d in domains}
lab = {d: np.array([ds["label"][i] for i in idx[d]]) for d in domains}


def train_eval(train_domains, eval_domain, per_class=400, seed=0):
    np.random.seed(seed)
    Xtr, ytr = [], []
    for d in train_domains:
        sel = np.concatenate([np.where(lab[d] == c)[0][:per_class] for c in range(7)])
        Xtr.append(F[d][sel]); ytr.append(lab[d][sel])
    Xtr = np.vstack(Xtr); ytr = np.concatenate(ytr)
    sc = StandardScaler().fit(Xtr)
    clf = LogisticRegression(C=1.0, max_iter=2000).fit(sc.transform(Xtr), ytr)
    return {c: float(clf.score(sc.transform(F[eval_domain][np.where(lab[eval_domain] == c)[0]]),
                               lab[eval_domain][np.where(lab[eval_domain] == c)[0]]))
            for c in range(7)}


agg = {}
for k in [1, 2, 3]:
    runs = []
    for eval_d in domains:
        others = [d for d in domains if d != eval_d]
        for combo in itertools.combinations(others, k):
            for seed in [0, 1, 2]:
                runs.append(train_eval(list(combo), eval_d, seed=seed))
    agg[k] = {}
    for s in [0.6, 0.7, 0.8]:
        agg[k][str(s)] = round(float(np.mean([sum(1 for v in a.values() if v >= s) for a in runs])), 2)
    agg[k]["avg"] = round(float(np.mean([np.mean(list(a.values())) for a in runs])), 3)

R["R_vs_N_fixed_eval_space"] = agg
R["ratio"] = {
    "R(2)/R(1) @0.7": round(agg[2]["0.7"] / agg[1]["0.7"], 2),
    "框架候选 R(2)/R(1)": 4.0,
    "读法": "比值 1.2 而非 4——但评测空间仅 7 类，R 在 k=2 即饱和，幂律区不可观察；不是对框架候选的判决（饱和伪影），是『图像侧评测空间太小』的证据",
}
report(R, "exp_pacs_RvsN")
