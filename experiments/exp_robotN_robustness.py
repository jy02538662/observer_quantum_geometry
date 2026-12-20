# -*- coding: utf-8 -*-
"""
主线 3 判决做实（2026-12-20 续）：pour_water 运动学层 N=1 的稳健性

三个做实检查：
  1. 采样 seed 稳健性：B 变体（速度+开合）在 3 个不同采样 seed 下的 496 对 acc 分布；
  2. τ 平台：N(τ) 在 τ∈{0.50..0.75} 的稳定性（N=1 维持到哪个 τ、第一个分离边在哪）；
  3. 演示级聚合：特征按演示平均（120 点/对）再判别——样本量降 12 倍后 N 是否仍 =1。
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, json, time, zipfile
import numpy as np

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("ROBOT_WORK", os.path.join(_SCRIPT_DIR, "robotN_work") if not os.path.isdir(r"D:\OQG_data\robotN_work") else r"D:\OQG_data\robotN_work")
ZIP_PATH = os.path.join(WORK, "pour_water_dataset.zarr.zip")
COUNT_PATH = os.path.join(WORK, "count.txt")
LOG_PATH = os.path.join(WORK, "run.log")

def log(msg):
    line = f"[{time.strftime('%m-%d %H:%M:%S')}] {msg}"
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(line + "\n")
    print(line, flush=True)

zf = zipfile.ZipFile(ZIP_PATH)
ee_meta = json.loads(zf.read("meta/episode_ends/.zarray").decode())
ee = np.frombuffer(zf.read("meta/episode_ends/0"), dtype=np.dtype(ee_meta["dtype"]))[:ee_meta["shape"][0]]
counts = [int(x) for x in open(COUNT_PATH, encoding="utf-8") if x.strip().isdigit()]
if len(ee) == sum(counts) + 1:
    counts[-1] += 1

starts = np.concatenate([[0], ee[:-1]]).astype(np.int64)
demo_ranges_all = list(zip(starts.tolist(), ee.tolist()))
pairs, idx = [], 0
for c in counts:
    pairs.append(demo_ranges_all[idx:idx + c]); idx += c

ARR = {}
for name in ["robot0_eef_pos", "robot0_gripper_width"]:
    ARR[name] = json.loads(zf.read(f"data/{name}/.zarray").decode())

def read_rows(name, idxs):
    m = ARR[name]
    chunk_t = m["chunks"][0]
    dtype = np.dtype(m["dtype"])
    by_chunk = {}
    for t in idxs:
        by_chunk.setdefault(t // chunk_t, []).append(t)
    out = {}
    for c, ts in by_chunk.items():
        arr = np.frombuffer(zf.read(f"data/{name}/{c}.0"), dtype=dtype).reshape(chunk_t, -1)
        for t in ts:
            out[t] = arr[t % chunk_t].astype(np.float64)
    return np.stack([out[t] for t in idxs])

def motion_features(seed=0, per_demo_agg=False):
    """B 变体：速度+开合。per_demo_agg=True 时按演示平均。"""
    rng = np.random.default_rng(seed)
    feats = {}
    for i in range(32):
        fv = []
        for a, b in pairs[i]:
            if b - a < 4:
                continue
            picks = np.linspace(a, b - 2, 12).astype(int) + rng.integers(0, 2)
            picks = np.clip(picks, a, b - 2)
            pos = read_rows("robot0_eef_pos", list(picks))
            pos_m = read_rows("robot0_eef_pos", [max(k - 1, a) for k in picks])
            grip = read_rows("robot0_gripper_width", list(picks))
            v = pos - pos_m
            if per_demo_agg:
                fv.append(np.concatenate([v.mean(axis=0), grip.mean(axis=0)]))
            else:
                fv.append(np.hstack([v, grip]))
        feats[i] = np.vstack(fv)
    return feats

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

def discriminate(feats):
    accs = {}
    for i in range(32):
        for j in range(i + 1, 32):
            X = np.vstack([feats[i], feats[j]])
            y = np.hstack([np.zeros(len(feats[i])), np.ones(len(feats[j]))])
            perm = np.random.RandomState(0).permutation(len(y))
            X, y = X[perm], y[perm]
            cut = int(0.8 * len(y))
            sc = StandardScaler().fit(X[:cut])
            clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(X[:cut]), y[:cut])
            accs[(i, j)] = float(clf.score(sc.transform(X[cut:]), y[cut:]))
    return accs

def cluster_N(accs, tau):
    adj = {i: set() for i in range(32)}
    for (i, j), v in accs.items():
        if v <= tau:
            adj[i].add(j); adj[j].add(i)
    visited, n = set(), 0
    for i in range(32):
        if i in visited: continue
        n += 1
        stack = [i]
        while stack:
            u = stack.pop()
            if u in visited: continue
            visited.add(u)
            stack.extend(adj[u] - visited)
    return n

log("=" * 70)
log("做实检查 1：采样 seed 稳健性（B 变体，3 seeds）")
for seed in [0, 1, 2]:
    t0 = time.time()
    feats = motion_features(seed=seed)
    accs = discriminate(feats)
    vals = np.array(list(accs.values()))
    log(f"  seed={seed}: min {vals.min():.3f} / median {np.median(vals):.3f} / max {vals.max():.3f}（{time.time()-t0:.0f}s）")

log("做实检查 2：τ 平台（seed=0，N(τ)）")
feats = motion_features(seed=0)
accs = discriminate(feats)
for tau in [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85]:
    log(f"  τ={tau}: N={cluster_N(accs, tau)}")
vals = np.array(list(accs.values()))
log(f"  第一个分离边：acc 最大的边 = {vals.max():.3f}（N=1 维持到 τ 超过它为止）")

log("做实检查 3：演示级聚合（每对 120 点，B 变体，3 seeds）")
for seed in [0, 1, 2]:
    feats = motion_features(seed=seed, per_demo_agg=True)
    accs = discriminate(feats)
    vals = np.array(list(accs.values()))
    log(f"  seed={seed}: min {vals.min():.3f} / median {np.median(vals):.3f} / max {vals.max():.3f}；τ=0.7 时 N={cluster_N(accs, 0.7)}")

log("做实结论：若三个 seed 的 N 恒 =1 且 τ 平台宽（N=1 维持到 τ≥0.7+），判决稳健。")
