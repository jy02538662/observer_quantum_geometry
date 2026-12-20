# -*- coding: utf-8 -*-
"""
主线 3 判决做实 · 多任务对照（2026-12-20 续）

pour_water 运动学层 N=1（32 对全部冗余）做实后，最后一块 = 多任务对照：
  - 任务内：fold_towel 的 32 对运动学判别 → 预期 N=1（同「折叠」交互维度的 32 档）；
  - 跨任务：pour_water vs fold_towel 运动学判别 → 预期高 acc（倒水 ≠ 折叠的交互物理）；
  - 判决做实：**N 测的是交互维度——任务间可分、任务内冗余**。

下载：fold_towel/dataset.zarr.zip（8.5 GB，Range 断点续传，中断重跑自动续）。
运行：
  $env:PYTHONIOENCODING="utf-8"; $env:PYTHONUTF8="1"; py -m experiments.exp_robotN_multitask
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, json, time, zipfile, urllib.request, datetime
import numpy as np

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("ROBOT_WORK", os.path.join(_SCRIPT_DIR, "robotN_work") if not os.path.isdir(r"D:\OQG_data\robotN_work") else r"D:\OQG_data\robotN_work")
LOG_PATH = os.path.join(WORK, "run.log")
PW_ZIP = os.path.join(WORK, "pour_water_dataset.zarr.zip")
PW_COUNT = os.path.join(WORK, "count.txt")
FT_ZIP = os.path.join(WORK, "fold_towel_dataset.zarr.zip")
FT_COUNT = os.path.join(WORK, "fold_towel_count.txt")
FT_URL = ("https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/"
          "resolve/main/fold_towel/dataset.zarr.zip?download=true")
FT_COUNT_URL = ("https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/"
                "resolve/main/fold_towel/count.txt")
FT_EXPECTED = 8547.9 * 1e6

def log(msg):
    line = f"[{datetime.datetime.now().strftime('%m-%d %H:%M:%S')}] {msg}"
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(line + "\n")
    print(line, flush=True)

# ============ 下载（断点续传） ============
def download(url, path, expected):
    if os.path.exists(path) and os.path.getsize(path) >= expected * 0.999:
        log(f"已存在完整（{os.path.getsize(path)/1e9:.2f} GB），跳过下载")
        return
    part = path + ".part"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    log(f"开始下载 fold_towel（预期 8.5 GB），断点 {have/1e9:.2f} GB")
    t0, last = time.time(), time.time()
    with open(part, "ab") as f:
        while True:
            headers = {"User-Agent": "Mozilla/5.0"}
            if have > 0:
                headers["Range"] = f"bytes={have}-"
            try:
                req = urllib.request.Request(url, headers=headers)
                with urllib.request.urlopen(req, timeout=180) as r:
                    if r.status == 200 and have > 0:
                        log("服务器不支持 Range，从头下载")
                        f.seek(0); f.truncate(); have = 0
                    elif r.status not in (200, 206):
                        log(f"状态码 {r.status}，60s 后重试")
                        time.sleep(60)
                        continue
                    while True:
                        chunk = r.read(1 << 20)
                        if not chunk:
                            break
                        f.write(chunk); have += len(chunk)
                        now = time.time()
                        if now - last > 60:
                            speed = have / max(now - t0, 1e-9) / 1e6
                            pct = have / expected * 100
                            eta = (expected - have) / max(speed * 1e6, 1) / 60
                            log(f"下载 {pct:5.1f}%  {have/1e9:.2f} GB  {speed:.1f} MB/s  剩约 {eta:.0f} 分钟")
                            last = now
            except Exception as e:
                log(f"下载中断（{type(e).__name__}），30s 后续传（已收 {have/1e9:.2f} GB）")
                time.sleep(30)
            if have >= expected * 0.999:
                break
    os.replace(part, path)
    log(f"下载完成：{os.path.getsize(path)/1e9:.2f} GB，用时 {(time.time()-t0)/60:.1f} 分钟")

# ============ 运动学特征（同 exp_robotN_motion 口径） ============
def load_counts(path):
    return [int(x) for x in open(path, encoding="utf-8") if x.strip().isdigit()]

def load_episode_ends(zf):
    meta = json.loads(zf.read("meta/episode_ends/.zarray").decode())
    ee = np.frombuffer(zf.read("meta/episode_ends/0"), dtype=np.dtype(meta["dtype"]))[:meta["shape"][0]]
    return ee

def pair_ranges(zf, counts):
    ee = load_episode_ends(zf)
    counts = list(counts)
    if len(ee) == sum(counts) + 1:
        counts[-1] += 1
    starts = np.concatenate([[0], ee[:-1]]).astype(np.int64)
    demo_all = list(zip(starts.tolist(), ee.tolist()))
    pairs, idx = [], 0
    for c in counts:
        pairs.append(demo_all[idx:idx + c]); idx += c
    return pairs

def motion_features(zf, pairs, seed=0):
    rng = np.random.default_rng(seed)
    m_pos = json.loads(zf.read("data/robot0_eef_pos/.zarray").decode())
    m_grip = json.loads(zf.read("data/robot0_gripper_width/.zarray").decode())
    def read(name, idxs, meta):
        chunk_t = meta["chunks"][0]
        dtype = np.dtype(meta["dtype"])
        by_chunk = {}
        for t in idxs:
            by_chunk.setdefault(t // chunk_t, []).append(t)
        out = {}
        for c, ts in by_chunk.items():
            arr = np.frombuffer(zf.read(f"data/{name}/{c}.0"), dtype=dtype).reshape(chunk_t, -1)
            for t in ts:
                out[t] = arr[t % chunk_t].astype(np.float64)
        return np.stack([out[t] for t in idxs])
    feats = {}
    for i in range(len(pairs)):
        fv = []
        for a, b in pairs[i]:
            if b - a < 4:
                continue
            picks = np.clip(np.linspace(a, b - 2, 12).astype(int) + rng.integers(0, 2), a, b - 2)
            pos = read("robot0_eef_pos", list(picks), m_pos)
            pos_m = read("robot0_eef_pos", [max(k - 1, a) for k in picks], m_pos)
            grip = read("robot0_gripper_width", list(picks), m_grip)
            fv.append(np.hstack([pos - pos_m, grip]))
        feats[i] = np.vstack(fv)
    return feats

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

def discriminate(fA, fB):
    X = np.vstack([fA, fB])
    y = np.hstack([np.zeros(len(fA)), np.ones(len(fB))])
    perm = np.random.RandomState(0).permutation(len(y))
    X, y = X[perm], y[perm]
    cut = int(0.8 * len(y))
    sc = StandardScaler().fit(X[:cut])
    clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(X[:cut]), y[:cut])
    return float(clf.score(sc.transform(X[cut:]), y[cut:]))

def cluster_N(accs, tau, n):
    adj = {i: set() for i in range(n)}
    for (i, j), v in accs.items():
        if v <= tau:
            adj[i].add(j); adj[j].add(i)
    visited, k = set(), 0
    for i in range(n):
        if i in visited: continue
        k += 1
        stack = [i]
        while stack:
            u = stack.pop()
            if u in visited: continue
            visited.add(u)
            stack.extend(adj[u] - visited)
    return k

# ============ 主流程 ============
log("=" * 70)
log("多任务做实：fold_towel 下载 + 任务内/跨任务运动学判别")

if not os.path.exists(FT_COUNT):
    urllib.request.urlretrieve(FT_COUNT_URL, FT_COUNT)
download(FT_URL, FT_ZIP, FT_EXPECTED)

log("读 fold_towel zip...")
ft = zipfile.ZipFile(FT_ZIP)
ft_counts = load_counts(FT_COUNT)
ft_pairs = pair_ranges(ft, ft_counts)
log(f"fold_towel: {len(ft_pairs)} 对（count 和 {sum(ft_counts)}）")

pw = zipfile.ZipFile(PW_ZIP)
pw_pairs = pair_ranges(pw, load_counts(PW_COUNT))

log("提取 fold_towel 运动学特征（32 对）...")
t0 = time.time()
FT = motion_features(ft, ft_pairs)
log(f"fold_towel 特征完成（{(time.time()-t0)/60:.1f} 分钟）")

log("提取 pour_water 运动学特征（32 对，对照）...")
PW = motion_features(pw, pw_pairs)
log("pour_water 特征完成")

log("")
log("【任务内】fold_towel 32 对运动学判别（B 变体，速度+开合）：")
accs = {}
for i in range(len(ft_pairs)):
    for j in range(i + 1, len(ft_pairs)):
        accs[(i, j)] = discriminate(FT[i], FT[j])
vals = np.array(list(accs.values()))
log(f"  acc: min {vals.min():.3f} / median {np.median(vals):.3f} / max {vals.max():.3f}")
for tau in [0.55, 0.60, 0.70, 0.80]:
    log(f"  τ={tau}: N={cluster_N(accs, tau, len(ft_pairs))}")

log("")
log("【跨任务】pour_water vs fold_towel 运动学判别：")
# 每对 pour_water 的 32 个对 vs fold_towel 的 32 个对 → 抽 10×10 子集判别
rng = np.random.default_rng(0)
pw_idx = rng.choice(32, 10, replace=False)
ft_idx = rng.choice(len(ft_pairs), 10, replace=False)
cross = []
for i in pw_idx:
    for j in ft_idx:
        cross.append(discriminate(PW[i], FT[j]))
cross = np.array(cross)
log(f"  pour_water×fold_towel 判别（10×10=100 对子集）: min {cross.min():.3f} / median {np.median(cross):.3f} / max {cross.max():.3f}")
# 对照：任务内 pour_water 10 对子集
within_pw = []
for a, i in enumerate(pw_idx):
    for j in pw_idx[a+1:]:
        within_pw.append(discriminate(PW[i], PW[j]))
within_pw = np.array(within_pw)
log(f"  对照（pour_water 任务内 10 对）: median {np.median(within_pw):.3f}")

log("")
log("判决做实标准：")
log("  ① fold_towel 任务内 N=1（同「折叠」维度的 32 档）→ 档位冗余跨任务成立；")
log("  ② 跨任务 acc 显著 > 任务内 acc（倒水 ≠ 折叠的交互物理可区分）→ N 测的是交互维度；")
log("  ③ 两者都坐实 ⟹ 「多样性怎么数」的答案 = 数交互维度（任务级），不数环境-对象对数（档位级）。")
