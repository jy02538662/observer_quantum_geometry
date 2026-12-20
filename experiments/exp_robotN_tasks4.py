# -*- coding: utf-8 -*-
"""
收口动作 1：4 任务多任务验证「N = 可区分交互类型数」（2026-12-20 终）

用同一数据集 2410.18647 的 4 个任务（同机器人、同 UMI 采集——避开 Open X-Embodiment 的异构指纹陷阱）：
  pour_water（已下）+ fold_towel（已下）+ arrange_mouse（21.9 GB，本脚本下载）+ unplug_charger（9.4 GB，本脚本下载）。

验证：
  ① 任务内：每任务 32 对的运动学判别（B 变体速度+开合）→ 预期全 N=1（同一交互维度的 32 档）；
  ② 跨任务：6 对任务两两判别（10×10 子集）→ 预期明显高于任务内 acc；
  ③ 判决做实：任务内 N=1、跨任务 N=4 ⟹ **「N 数的是可区分交互类型数」**（判据四从单任务实证升为跨任务理论）。

运行：
  $env:PYTHONIOENCODING="utf-8"; $env:PYTHONUTF8="1"; py -m experiments.exp_robotN_tasks4
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, json, time, zipfile, urllib.request, datetime
import numpy as np

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("ROBOT_WORK", os.path.join(_SCRIPT_DIR, "robotN_work")
                      if not os.path.isdir(r"D:\OQG_data\robotN_work") else r"D:\OQG_data\robotN_work")
LOG_PATH = os.path.join(WORK, "run.log")

TASKS = {
    "pour_water":  {"zip": "pour_water_dataset.zarr.zip",  "count": "count.txt",         "have": True},
    "fold_towel":  {"zip": "fold_towel_dataset.zarr.zip",  "count": "fold_towel_count.txt", "have": True},
    "arrange_mouse": {"zip": "arrange_mouse_dataset.zarr.zip", "count": "arrange_mouse_count.txt",
                      "url": "https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/resolve/main/arrange_mouse/dataset.zarr.zip?download=true",
                      "curl": "https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/resolve/main/arrange_mouse/count.txt",
                      "size": 21895.6e6},
    "unplug_charger": {"zip": "unplug_charger_dataset.zarr.zip", "count": "unplug_charger_count.txt",
                      "url": "https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/resolve/main/unplug_charger/dataset.zarr.zip?download=true",
                      "curl": "https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/resolve/main/unplug_charger/count.txt",
                      "size": 9399.9e6},
}

def log(msg):
    line = f"[{datetime.datetime.now().strftime('%m-%d %H:%M:%S')}] {msg}"
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(line + "\n")
    print(line, flush=True)

def download(url, path, expected):
    if os.path.exists(path) and os.path.getsize(path) >= expected * 0.999:
        log(f"  已存在（{os.path.getsize(path)/1e9:.2f} GB），跳过")
        return
    part = path + ".part"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    log(f"  下载（预期 {expected/1e9:.1f} GB），断点 {have/1e9:.2f} GB")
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
                        log("  服务器不支持 Range，从头下载")
                        f.seek(0); f.truncate(); have = 0
                    elif r.status not in (200, 206):
                        log(f"  状态码 {r.status}，60s 后重试")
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
                            log(f"  {pct:5.1f}%  {have/1e9:.2f} GB  {speed:.1f} MB/s  剩约 {eta:.0f} 分钟")
                            last = now
            except Exception as e:
                log(f"  中断（{type(e).__name__}），30s 后续传（{have/1e9:.2f} GB）")
                time.sleep(30)
            if have >= expected * 0.999:
                break
    os.replace(part, path)
    log(f"  完成：{os.path.getsize(path)/1e9:.2f} GB（{(time.time()-t0)/60:.1f} 分钟）")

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

log("=" * 70)
log("收口动作 1：4 任务多任务验证「N = 可区分交互类型数」")

# 下载缺的
for name, t in TASKS.items():
    if t.get("have", False):
        continue
    log(f"[{name}] 准备 count + zip...")
    if not os.path.exists(os.path.join(WORK, t["count"])):
        urllib.request.urlretrieve(t["curl"], os.path.join(WORK, t["count"]))
    download(t["url"], os.path.join(WORK, t["zip"]), t["size"])

# 加载四任务
data = {}
for name, t in TASKS.items():
    zf = zipfile.ZipFile(os.path.join(WORK, t["zip"]))
    counts = [int(x) for x in open(os.path.join(WORK, t["count"]), encoding="utf-8") if x.strip().isdigit()]
    pairs = pair_ranges(zf, counts)
    log(f"[{name}] {len(pairs)} 对（count 和 {sum(counts)}），提取运动学特征...")
    feats = motion_features(zf, pairs)
    data[name] = (feats, len(pairs))
    log(f"[{name}] 特征完成")

# 任务内判别
log("")
log("【任务内】各任务 32 对运动学判别（B 变体）+ N(τ)：")
within_accs = {}
for name, (feats, n) in data.items():
    accs = {}
    for i in range(n):
        for j in range(i + 1, n):
            accs[(i, j)] = discriminate(feats[i], feats[j])
    vals = np.array(list(accs.values()))
    Ns = {tau: cluster_N(accs, tau, n) for tau in [0.55, 0.70, 0.85]}
    within_accs[name] = vals
    log(f"  {name:16s} min {vals.min():.3f} / median {np.median(vals):.3f} / max {vals.max():.3f}；N(0.55/0.70/0.85)={Ns[0.55]}/{Ns[0.70]}/{Ns[0.85]}")

# 跨任务判别
log("")
log("【跨任务】四任务两两判别（10×10 子集）：")
rng = np.random.default_rng(0)
names = list(data.keys())
cross = {}
for a, name_a in enumerate(names):
    for name_b in names[a+1:]:
        fA, nA = data[name_a]
        fB, nB = data[name_b]
        ia = rng.choice(nA, 10, replace=False)
        ib = rng.choice(nB, 10, replace=False)
        accs = [discriminate(fA[i], fB[j]) for i in ia for j in ib]
        cross[(name_a, name_b)] = np.median(accs)
        log(f"  {name_a:16s} × {name_b:16s} median {cross[(name_a, name_b)]:.3f}")

log("")
log("判决做实标准：")
log("  ① 任务内全部 N=1（同一交互维度的 32 档）→ 档位冗余四任务坐实；")
log("  ② 跨任务 median 明显高于任务内 median（四任务可区分）→「N 数的是交互类型」；")
log("  ③ 两者坐实 ⟹ 判据四从「单任务实证」升为「跨任务理论」——收口动作 1 完成。")
