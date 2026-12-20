# -*- coding: utf-8 -*-
"""
具身智能主线 3 · 结果层（物体响应）判别（2026-12-20 续，最后一块实验缺口）

动作层已做实：pour_water / fold_towel 任务内运动学 N=1（32 对 = 同一交互维度的 32 档）。
结果层问题：**物体响应（水怎么流、杯怎么动）在 32 对之间是否也可分？**
  - 若响应层也 ≈ 随机 ⟹ 32 对在动作和结果两层都是同一交互维度的档位（最强冗余陈述）；
  - 若响应层明显可分 ⟹ 档位在「结果」上有真差异（档位冗余只成立在动作层）。

方法（外观无关，只测「怎么动」）：
  1. 盲中心裁剪（上下左右各去 20% 边框）——去掉背景指纹；
  2. 帧差 |obs_{t+1}−obs_t| 上算运动描述子（13 维）：总能量 + 8 bin 幅度直方图 + 运动质心(x,y) + 下半占比；
  3. 两两判别（LR，80/20）→ acc 分布 + τ 聚类 N。
对照：动作层 B（median 0.53）/ 相机外观指纹（1.00）。
采样：每演示 6 个连续帧对（12 帧）——解码快，~5 分钟全程。
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, json, time, zipfile, datetime
import numpy as np

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("ROBOT_WORK", os.path.join(_SCRIPT_DIR, "robotN_work") if not os.path.isdir(r"D:\OQG_data\robotN_work") else r"D:\OQG_data\robotN_work")
ZIP_PATH = os.path.join(WORK, "pour_water_dataset.zarr.zip")
COUNT_PATH = os.path.join(WORK, "count.txt")
LOG_PATH = os.path.join(WORK, "run.log")

def log(msg):
    line = f"[{datetime.datetime.now().strftime('%m-%d %H:%M:%S')}] {msg}"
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
demo_all = list(zip(starts.tolist(), ee.tolist()))
pairs, idx = [], 0
for c in counts:
    pairs.append(demo_all[idx:idx + c]); idx += c

import imagecodecs

def motion_descriptor(d):
    """帧差灰度图 → 13 维外观无关运动描述子。"""
    g = d.mean(axis=2)  # (H, W) 平均幅度
    H, W = g.shape
    energy = float(g.mean())
    hist, _ = np.histogram(g.flatten(), bins=8, range=(0, 60), density=True)
    total = g.sum() + 1e-12
    ys, xs = np.mgrid[:H, :W]
    cy = float((ys * g).sum() / total / H)
    cx = float((xs * g).sum() / total / W)
    bottom_frac = float(g[H // 2:].sum() / total)
    return np.concatenate([[energy], hist, [cx, cy, bottom_frac]])

def pair_response_features(pair_idx, demo_ranges):
    feats = []
    for a, b in demo_ranges:
        if b - a < 4:
            continue
        picks = np.clip(np.linspace(a, b - 2, 6).astype(int), a, b - 2)
        for k in picks:
            f1 = imagecodecs.jpegxl_decode(zf.read(f"data/camera0_rgb/{int(k)}.0.0.0")).astype(np.float32)
            f2 = imagecodecs.jpegxl_decode(zf.read(f"data/camera0_rgb/{int(k+1)}.0.0.0")).astype(np.float32)
            H, W = f1.shape[:2]
            h0, h1 = int(H * 0.2), int(H * 0.8)
            w0, w1 = int(W * 0.2), int(W * 0.8)
            d = np.abs(f2[h0:h1, w0:w1] - f1[h0:h1, w0:w1])
            feats.append(motion_descriptor(d))
    return np.vstack(feats)

log("=" * 70)
log("结果层判别：盲中心裁剪 + 运动描述子（13 维，外观无关）")
log("提取 32 对响应特征（每演示 6 帧对）...")
t0 = time.time()
RF = {}
for i in range(32):
    RF[i] = pair_response_features(i, pairs[i])
    log(f"pair {i:02d}: {len(RF[i])} 个响应帧对（{(time.time()-t0)/60:.1f} 分钟）")

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

log("两两判别（496 对）...")
accs = {}
for i in range(32):
    for j in range(i + 1, 32):
        X = np.vstack([RF[i], RF[j]])
        y = np.hstack([np.zeros(len(RF[i])), np.ones(len(RF[j]))])
        perm = np.random.RandomState(0).permutation(len(y))
        X, y = X[perm], y[perm]
        cut = int(0.8 * len(y))
        sc = StandardScaler().fit(X[:cut])
        clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(X[:cut]), y[:cut])
        accs[(i, j)] = float(clf.score(sc.transform(X[cut:]), y[cut:]))

vals = np.array(list(accs.values()))
log(f"  响应层 acc: min {vals.min():.3f} / median {np.median(vals):.3f} / max {vals.max():.3f}")
for tau in [0.55, 0.60, 0.70, 0.75, 0.80, 0.85]:
    adj = {i: set() for i in range(32)}
    for (i, j), v in accs.items():
        if v <= tau:
            adj[i].add(j); adj[j].add(i)
    visited, clusters = set(), []
    for i in range(32):
        if i in visited: continue
        comp = []
        stack = [i]
        while stack:
            u = stack.pop()
            if u in visited: continue
            visited.add(u); comp.append(u)
            stack.extend(adj[u] - visited)
        clusters.append(sorted(comp))
    log(f"  τ={tau}: N={len(clusters)}，簇 {sorted([len(c) for c in clusters], reverse=True)}")
    if tau in (0.75, 0.80):
        for c in clusters:
            if len(c) > 1:
                log(f"    簇（{len(c)} 个对）: {[f'{i:02d}' for i in c]}")

log("")
log("三层对照：")
log("  动作层（速度+开合，B 变体）: median 0.53 → N=1")
log("  结果层（运动描述子，本实验）: 见上")
log("  相机外观指纹（CNN 特征）: 1.000 → N=32")
log("判决：")
log("  ① 响应层 ≈ 0.5-0.6 → 32 对在动作+结果两层都是同一交互维度的档位（最强冗余陈述）；")
log("  ② 响应层 0.7+ → 档位在「结果」上有真差异（冗余只成立在动作层）。")
