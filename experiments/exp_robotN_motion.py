# -*- coding: utf-8 -*-
"""
具身智能主线 3 · 运动学层判别（2026-12-20 续）：帧级判别器失效后的正确特征层

帧级（相机图 + 帧差）判别 496/496 对全部 acc≈1.000——背景/域指纹主导，测不到「交互物理」。
按计划三结局标准：acc 全≈1 ⟹ 帧级不适用，换序列级/运动学特征。本脚本用数据自带的
机器人状态（无背景）：robot0_eef_pos / eef_rot_axis_angle / gripper_width / demo_start_pose / demo_end_pose。

假说的正确测试层：**不同对象上执行相同的倒水交互 ⟹ 机器人运动学应该相似**。
若运动学特征判别显著低于相机特征（甚至 ≤τ 合并），档位冗余假说获支持；若仍全 1.0，假说真被排除。

三种变体：
  A. 全运动特征（22 维：位姿3+速度3+旋转3+开合1+起止目标位姿12）——含标定/目标位置混杂
  B. 纯速度+开合（4 维：vel3+grip1）——最「交互物理」，不受绝对标定影响
  C. 速度+旋转+开合（7 维）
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

# episode_ends + counts（与 exp_robotN_run 同口径）
ee_meta = json.loads(zf.read("meta/episode_ends/.zarray").decode())
ee = np.frombuffer(zf.read("meta/episode_ends/0"), dtype=np.dtype(ee_meta["dtype"]))[:ee_meta["shape"][0]]
counts = [int(x) for x in open(COUNT_PATH, encoding="utf-8") if x.strip().isdigit()]
if len(ee) == sum(counts) + 1:
    counts[-1] += 1  # 多出的末演示并入 pair31（同主线流程）
n_ep = len(ee)

# 数组元数据
ARR = {}
for name in ["robot0_eef_pos", "robot0_eef_rot_axis_angle", "robot0_gripper_width",
             "robot0_demo_start_pose", "robot0_demo_end_pose"]:
    m = json.loads(zf.read(f"data/{name}/.zarray").decode())
    ARR[name] = m

def read_rows(name, idxs):
    """按帧号读数组行（chunk 缓存，未压缩）。返回 (n_frames, dims)"""
    m = ARR[name]
    chunk_t = m["chunks"][0]
    dtype = np.dtype(m["dtype"])
    out = {}
    by_chunk = {}
    for t in idxs:
        c = t // chunk_t
        by_chunk.setdefault(c, []).append(t)
    for c, ts in by_chunk.items():
        buf = zf.read(f"data/{name}/{c}.0")
        arr = np.frombuffer(buf, dtype=dtype).reshape(chunk_t, -1)
        for t in ts:
            out[t] = arr[t % chunk_t].astype(np.float64)
    return np.stack([out[t] for t in idxs])

def pair_features(pair_idx, demo_ranges):
    """采样 12 位置/演示，每个位置取帧 k（及 k-1 算速度）。返回特征矩阵。"""
    f_pos, f_vel, f_rot, f_grip, f_start, f_end = [], [], [], [], [], []
    for a, b in demo_ranges:
        if b - a < 4:
            continue
        picks = np.linspace(a, b - 2, 12).astype(int)
        ks = list(picks)
        kms = [max(k - 1, a) for k in ks]
        pos = read_rows("robot0_eef_pos", ks)
        pos_m = read_rows("robot0_eef_pos", kms)
        rot = read_rows("robot0_eef_rot_axis_angle", ks)
        grip = read_rows("robot0_gripper_width", ks)
        start = read_rows("robot0_demo_start_pose", ks)
        end = read_rows("robot0_demo_end_pose", ks)
        f_pos.append(pos); f_vel.append(pos - pos_m); f_rot.append(rot)
        f_grip.append(grip); f_start.append(start); f_end.append(end)
    return {
        "pos": np.vstack(f_pos), "vel": np.vstack(f_vel), "rot": np.vstack(f_rot),
        "grip": np.vstack(f_grip), "start": np.vstack(f_start), "end": np.vstack(f_end),
    }

# 32 对演示范围
starts = np.concatenate([[0], ee[:-1]]).astype(np.int64)
demo_ranges_all = list(zip(starts.tolist(), ee.tolist()))
pairs, idx = [], 0
for c in counts:
    pairs.append(demo_ranges_all[idx:idx + c]); idx += c

log("=" * 70)
log("运动学层判别：提取 32 对运动特征...")
t0 = time.time()
PF = {}
for i in range(32):
    PF[i] = pair_features(i, pairs[i])
    log(f"pair {i:02d}: {len(PF[i]['pos'])} 个运动帧（{(time.time()-t0)/60:.1f} 分钟）")

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

def discriminate(variant, dims, n_pairs=32):
    feats = {}
    for i in range(n_pairs):
        feats[i] = np.hstack([PF[i][k] for k in dims])
    accs = {}
    for i in range(n_pairs):
        for j in range(i + 1, n_pairs):
            X = np.vstack([feats[i], feats[j]])
            y = np.hstack([np.zeros(len(feats[i])), np.ones(len(feats[j]))])
            perm = np.random.RandomState(0).permutation(len(y))
            X, y = X[perm], y[perm]
            cut = int(0.8 * len(y))
            sc = StandardScaler().fit(X[:cut])
            clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(X[:cut]), y[:cut])
            accs[f"{i:02d}-{j:02d}"] = float(clf.score(sc.transform(X[cut:]), y[cut:]))
    vals = np.array(list(accs.values()))
    return vals, accs

def verdict(vals):
    log(f"  acc 分布: min {vals.min():.3f} / median {np.median(vals):.3f} / max {vals.max():.3f}")
    Ns = {}
    for tau in [0.60, 0.70, 0.80, 0.85]:
        Ns[tau] = 32 - 0  # 占位，下面算
    # 用传递闭包聚类（同主线流程）
    acc_map = {f"{i:02d}-{j:02d}": v for i in range(32) for j in range(i+1, 32) for v in [vals[(i*31 - i*(i+1)//2) + (j-i-1)]]}
    for tau in [0.60, 0.70, 0.80, 0.85]:
        adj = {i: set() for i in range(32)}
        for i in range(32):
            for j in range(i + 1, 32):
                if acc_map[f"{i:02d}-{j:02d}"] <= tau:
                    adj[i].add(j); adj[j].add(i)
        visited, clusters = set(), []
        for i in range(32):
            if i in visited: continue
            stack, comp = [i], []
            while stack:
                u = stack.pop()
                if u in visited: continue
                visited.add(u); comp.append(u)
                stack.extend(adj[u] - visited)
            clusters.append(sorted(comp))
        log(f"  τ={tau}: N={len(clusters)}，簇大小 {sorted([len(c) for c in clusters], reverse=True)[:10]}")
    return clusters

log("")
for name, dims in [
    ("A 全运动特征（22 维：含绝对位姿+目标位姿）", ["pos", "vel", "rot", "grip", "start", "end"]),
    ("B 纯速度+开合（4 维，最「交互物理」）", ["vel", "grip"]),
    ("C 速度+旋转+开合（7 维）", ["vel", "rot", "grip"]),
]:
    log(f"变体 {name}")
    vals, accs = discriminate(name, dims)
    verdict(vals)
    log("")

log("对照：相机帧特征 obs 判别 = 496/496 全 1.000（背景指纹）")
log("判决要点：B/C 变体若明显低于 1.0 或出现 τ 合并 → 档位冗余假说在运动学层获支持；")
log("若仍全 1.0 → 每对的机器人运动本身可分（假说真被排除或还需更高层特征）。")
