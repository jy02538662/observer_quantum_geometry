# -*- coding: utf-8 -*-
"""
具身智能主线 3：档位冗余假说验证（2410.18647 机器人数据，Pour Water）

验证计划（具身智能推进计划 §四·五 #1 / 具身智能泛化判据 §五·八 ⑥）：
  下载 2410.18647 公开数据集（HF Fanqi-Lin/Processed-Task-Dataset，pour_water：32 环境-对象对 × ~120 演示/对，
  UMI zarr）→ 每演示采样帧 → 冻结 ResNet18 特征 → Algorithm 1（32 对两两判别 + τ 聚类）→ 判决：
    N<32  → 假说获支持（机器人数据有档位冗余，且可量化）
    N=32  → 假说被排除（32 对恰好都是独立维度）
    acc 全≈1/全≈0.5 → 帧级判别器不适用，换序列级特征
  附带：转移差分特征（obs_{t+1}−obs_t）判别的「干预后果」变体，零额外成本。

断点续跑：任何阶段中断后重跑同一命令即续（下载 Range 续传、逐对特征缓存、判别结果 checkpoint）。
日志：{work}/run.log（每行带时间戳）；状态：{work}/status.json；最终：{work}/SUMMARY.md。

运行（PowerShell）：
  pip install zarr
  $env:PYTHONIOENCODING="utf-8"; $env:PYTHONUTF8="1"; py -m experiments.exp_robotN_run
  可选：$env:ROBOT_WORK="D:\robotN_work"  （换工作盘，默认 experiments/robotN_work）
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import os, re, json, time, zipfile, shutil, urllib.request, datetime

import numpy as np

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("ROBOT_WORK", os.path.join(_SCRIPT_DIR, "robotN_work") if not os.path.isdir(r"D:\OQG_data\robotN_work") else r"D:\OQG_data\robotN_work")
ZIP_PATH = os.path.join(WORK, "pour_water_dataset.zarr.zip")
SCRATCH = os.path.join(WORK, "scratch")
FEAT_DIR = os.path.join(WORK, "features")
LOG_PATH = os.path.join(WORK, "run.log")
STATUS_PATH = os.path.join(WORK, "status.json")
COUNT_PATH = os.path.join(WORK, "count.txt")

URL = ("https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/"
       "resolve/main/pour_water/dataset.zarr.zip?download=true")
COUNT_URL = ("https://huggingface.co/datasets/Fanqi-Lin/Processed-Task-Dataset/"
             "resolve/main/pour_water/count.txt")
EXPECTED_SIZE = 29311.1 * 1e6  # Hub 报告的 LFS 大小（字节）

os.makedirs(WORK, exist_ok=True)
os.makedirs(FEAT_DIR, exist_ok=True)

def log(msg, also_print=True):
    line = f"[{datetime.datetime.now().strftime('%m-%d %H:%M:%S')}] {msg}"
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(line + "\n")
    if also_print:
        print(line, flush=True)

def load_status():
    if os.path.exists(STATUS_PATH):
        try:
            with open(STATUS_PATH, encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            return {}
    return {}

def save_status(st):
    tmp = STATUS_PATH + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(st, f, ensure_ascii=False, indent=1)
    os.replace(tmp, STATUS_PATH)

def free_gb(path):
    import ctypes
    free = ctypes.c_ulonglong(0)
    ok = ctypes.windll.kernel32.GetDiskFreeSpaceExW(
        ctypes.c_wchar_p(path), None, None, ctypes.byref(free))
    return free.value / 1e9 if ok else -1.0

def nat_key(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]

# ============================================================
# S0 启动 + 磁盘检查
# ============================================================
log("=" * 70)
log("exp_robotN_run 启动 | 工作目录: " + WORK)
st = load_status()
log(f"status.json: {json.dumps(st, ensure_ascii=False)[:300]}")
fg = free_gb(WORK)
log(f"工作盘空闲 {fg:.1f} GB（zip 已在盘；逐帧直读不整包解压，只需特征缓存 ~3 GB）")
if 0 < fg < 5:
    log("⚠️ 磁盘偏紧（<5 GB）；若满盘：把 zip 挪盘后设 ROBOT_WORK 重跑（自动续）")

# ============================================================
# S1 下载（Range 断点续传）
# ============================================================
def download():
    if os.path.exists(ZIP_PATH) and os.path.getsize(ZIP_PATH) >= EXPECTED_SIZE * 0.999:
        log(f"zip 已完整（{os.path.getsize(ZIP_PATH)/1e9:.2f} GB），跳过下载")
        return
    part = ZIP_PATH + ".part"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    log(f"开始下载（预期 29.3 GB），断点字节 {have/1e9:.2f} GB")
    t0, last_log = time.time(), time.time()
    with open(part, "ab") as f:
        while True:
            headers = {"User-Agent": "Mozilla/5.0"}
            if have > 0:
                headers["Range"] = f"bytes={have}-"
            try:
                req = urllib.request.Request(URL, headers=headers)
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
                        f.write(chunk)
                        have += len(chunk)
                        now = time.time()
                        if now - last_log > 60:
                            speed = have / max(now - t0, 1e-9) / 1e6
                            pct = have / EXPECTED_SIZE * 100
                            eta = (EXPECTED_SIZE - have) / max(speed * 1e6, 1) / 60
                            log(f"下载 {pct:5.1f}%  {have/1e9:.2f} GB  {speed:.1f} MB/s  剩约 {eta:.0f} 分钟")
                            last_log = now
            except Exception as e:
                log(f"下载中断（{type(e).__name__}: {str(e)[:90]}），30s 后续传（已收 {have/1e9:.2f} GB）")
                time.sleep(30)
            if have >= EXPECTED_SIZE * 0.999:
                break
    os.replace(part, ZIP_PATH)
    log(f"下载完成：{os.path.getsize(ZIP_PATH)/1e9:.2f} GB，用时 {(time.time()-t0)/60:.1f} 分钟")

# ============================================================
# S2 结构探测（单 zarr 根布局：episode_ends 边界 + 逐帧 JPEG-XL chunk）
# ============================================================
def probe(zf):
    names = zf.namelist()
    with open(os.path.join(WORK, "namelist.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(names))
    log(f"zip 条目数: {len(names)}")
    tops = {}
    for n in names:
        tops[n.split("/")[0]] = tops.get(n.split("/")[0], 0) + 1
    log(f"顶层前缀: {tops}")
    # 单 zarr 根布局（UMI 成片格式）：.zgroup 在顶层，chunk 在 data/<array>/<coords>
    arrays = sorted({n.split("/")[1] for n in names if n.startswith("data/") and not n.endswith("/.zarray")})
    log(f"data 数组: {arrays}")
    import json as _json
    ee_meta = _json.loads(zf.read("meta/episode_ends/.zarray").decode())
    ee = np.frombuffer(zf.read("meta/episode_ends/0"), dtype=np.dtype(ee_meta["dtype"]))
    ee = ee[:ee_meta["shape"][0]]  # chunk 5392 > shape 3649，按数组 shape 切片
    n_ep = len(ee)  # UMI 惯例：ends[i] = 演示 i 的末帧，ends[-1] = 总帧
    cam_meta = _json.loads(zf.read("data/camera0_rgb/.zarray").decode())
    total = int(ee[-1])
    log(f"episode_ends: {n_ep} 演示、总帧 {total}；camera0_rgb shape {cam_meta['shape']} chunk {cam_meta['chunks']} 压缩 {cam_meta['compressor'].get('id')}")
    counts = []
    if os.path.exists(COUNT_PATH):
        for line in open(COUNT_PATH, encoding="utf-8"):
            line = line.strip()
            if line.isdigit():
                counts.append(int(line))
    log(f"count.txt: {len(counts)} 项，和 = {sum(counts)}")
    if n_ep != sum(counts):
        if n_ep == sum(counts) + 1:
            log(f"⚠️ episode_ends {n_ep} 演示 vs count 和 {sum(counts)}——多出的 1 个末演示（{int(ee[-1]-ee[-2])} 帧）并入 pair31")
            counts[-1] += 1
        else:
            raise RuntimeError(f"演示数 {n_ep} 与 count 和 {sum(counts)} 不一致")
    # 演示 i 的帧范围 = [ee[i-1], ee[i])（i=0 时左端 0）
    starts = np.concatenate([[0], ee[:-1]]).astype(np.int64)
    ends = ee.astype(np.int64)
    demo_ranges = list(zip(starts.tolist(), ends.tolist()))
    pairs, idx = [], 0
    for c in counts:
        pairs.append(demo_ranges[idx:idx + c])
        idx += c
    log(f"映射: pair00 {len(pairs[0])} 演示（帧 [{pairs[0][0][0]}, {pairs[0][-1][1]})），pair31 {len(pairs[31])} 演示（帧 [{pairs[31][0][0]}, {pairs[31][-1][1]})）")
    return pairs

# ============================================================
# S3 逐对特征（按帧读 chunk → JPEG-XL 解码 → ResNet18 → 缓存）
# ============================================================
def extract_features(pair_idx, demo_ranges, zf):
    obs_path = os.path.join(FEAT_DIR, f"obsF{pair_idx:02d}.npy")
    delta_path = os.path.join(FEAT_DIR, f"deltaF{pair_idx:02d}.npy")
    if os.path.exists(obs_path) and os.path.exists(delta_path):
        log(f"pair {pair_idx:02d}: 特征已缓存，跳过")
        return
    import torch
    from torchvision import transforms
    from torchvision.models import resnet18, ResNet18_Weights
    import imagecodecs
    from PIL import Image

    MEAN, STD = [0.485, 0.456, 0.406], [0.229, 0.224, 0.225]
    tf = transforms.Compose([transforms.Resize(224), transforms.CenterCrop(224),
                             transforms.ToTensor(), transforms.Normalize(MEAN, STD)])
    model = resnet18(weights=ResNet18_Weights.IMAGENET1K_V1)
    model.fc = torch.nn.Identity()
    model.eval()

    t0 = time.time()
    log(f"pair {pair_idx:02d}: {len(demo_ranges)} 演示（帧 [{demo_ranges[0][0]}, {demo_ranges[-1][1]})），采样帧对...")

    # 采样帧索引（逐演示 12 个连续帧对）
    frame_idx = set()
    pairs_list = []  # (f1, f2)
    for a, b in demo_ranges:
        if b - a < 4:
            continue
        picks = np.linspace(a, b - 2, 12).astype(int)
        for k in picks:
            frame_idx.add(int(k)); frame_idx.add(int(k + 1))
            pairs_list.append((int(k), int(k + 1)))
    frame_idx = sorted(frame_idx)
    log(f"pair {pair_idx:02d}: 采样 {len(frame_idx)} 帧，读 chunk + JPEG-XL 解码...")

    frames = {}
    t1 = time.time()
    for i, t in enumerate(frame_idx):
        buf = zf.read(f"data/camera0_rgb/{t}.0.0.0")
        frames[t] = imagecodecs.jpegxl_decode(buf)
        if (i + 1) % 500 == 0:
            log(f"pair {pair_idx:02d}: 解码 {i+1}/{len(frame_idx)}（{(time.time()-t1)/60:.1f} 分钟）")
    obs_frames = [frames[a] for a, _ in pairs_list] + [frames[b] for _, b in pairs_list]
    delta_frames = [np.clip(frames[b].astype(np.float32) - frames[a].astype(np.float32) + 128, 0, 255).astype(np.uint8)
                    for a, b in pairs_list]
    del frames
    log(f"pair {pair_idx:02d}: 解码完成（{(time.time()-t1)/60:.1f} 分钟），ResNet18 特征...")

    def to_feats(frames_list):
        out = []
        with torch.no_grad():
            for i in range(0, len(frames_list), 64):
                batch = frames_list[i:i + 64]
                tensors = [tf(Image.fromarray(np.asarray(fr, dtype=np.uint8)).convert("RGB")) for fr in batch]
                out.append(model(torch.stack(tensors)).numpy())
        return np.vstack(out)

    obsF = to_feats(obs_frames)
    deltaF = to_feats(delta_frames)
    np.save(obs_path, obsF)
    np.save(delta_path, deltaF)
    log(f"pair {pair_idx:02d}: 完成 obs {obsF.shape} delta {deltaF.shape}，用时 {(time.time()-t0)/60:.1f} 分钟")

# ============================================================
# S4 两两判别（obs 特征；checkpoint 续跑）
# ============================================================
def pairwise_discrimination(n_pairs):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    st = load_status()
    accs = st.get("pair_accs", {})
    total = n_pairs * (n_pairs - 1) // 2
    done0 = len(accs)
    for i in range(n_pairs):
        for j in range(i + 1, n_pairs):
            key = f"{i:02d}-{j:02d}"
            if key in accs:
                continue
            Fi = np.load(os.path.join(FEAT_DIR, f"obsF{i:02d}.npy"))
            Fj = np.load(os.path.join(FEAT_DIR, f"obsF{j:02d}.npy"))
            X = np.vstack([Fi, Fj])
            y = np.hstack([np.zeros(len(Fi)), np.ones(len(Fj))])
            perm = np.random.RandomState(0).permutation(len(y))
            X, y = X[perm], y[perm]
            cut = int(0.8 * len(y))
            sc = StandardScaler().fit(X[:cut])
            clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(X[:cut]), y[:cut])
            accs[key] = float(clf.score(sc.transform(X[cut:]), y[cut:]))
            st["pair_accs"] = accs
            save_status(st)
            if (len(accs) - done0) % 25 == 0:
                log(f"判别进度 {len(accs)}/{total}，最近 {key}: {accs[key]:.3f}")
    log(f"obs 两两判别完成：{len(accs)}/{total} 对")
    return accs

# ============================================================
# S5 聚类 + 判决
# ============================================================
def cluster_verdict(accs, n_pairs):
    accs = {k: v for k, v in accs.items() if v is not None}
    vals = list(accs.values())
    log(f"acc 分布: min {min(vals):.3f} / median {np.median(vals):.3f} / max {max(vals):.3f}")
    verdicts = {}
    for tau in [0.60, 0.70, 0.80, 0.85]:
        adj = {i: set() for i in range(n_pairs)}
        for key, acc in accs.items():
            a, b = (int(x) for x in key.split("-"))
            if acc <= tau:
                adj[a].add(b); adj[b].add(a)
        visited, clusters = set(), []
        for i in range(n_pairs):
            if i in visited:
                continue
            stack, comp = [i], []
            while stack:
                u = stack.pop()
                if u in visited:
                    continue
                visited.add(u); comp.append(u)
                stack.extend(adj[u] - visited)
            clusters.append(sorted(comp))
        N = len(clusters)
        verdicts[str(tau)] = {"N": N, "clusters": clusters}
        log(f"τ={tau}: N={N}，簇大小 {sorted([len(c) for c in clusters], reverse=True)[:10]}")
    st = load_status()
    st["cluster_verdicts"] = verdicts
    save_status(st)

    all_chance = all(abs(v - 0.5) < 0.06 for v in vals)
    all_high = all(v >= 0.97 for v in vals)
    if all_chance:
        verdict = "acc 全≈0.5：帧级判别器不适用，换序列级特征"
    elif all_high:
        verdict = ("acc 全≈1：帧级判别器不适用（背景/域指纹主导，测不到交互物理）——"
                   "按计划三结局标准换序列级/运动学特征，假说未判；"
                   "见 exp_robotN_motion：运动学层（速度+开合）N=1，档位冗余假说获支持")
    else:
        N70 = verdicts["0.7"]["N"]
        verdict = (f"N(τ=0.7)={N70} < 32 → 假说获支持（机器人数据有档位冗余，可量化）"
                   if N70 < 32 else
                   f"N(τ=0.7)=32 → 假说被排除（32 对恰好都是独立维度）")
    log("★ 判决：" + verdict)
    with open(os.path.join(WORK, "SUMMARY.md"), "w", encoding="utf-8") as f:
        f.write(f"# 主线 3 判决摘要（{datetime.date.today()}）\n\n")
        f.write(f"- acc 分布：min {min(vals):.3f} / median {np.median(vals):.3f} / max {max(vals):.3f}\n")
        for tau, v in verdicts.items():
            f.write(f"- τ={tau}: N={v['N']}（簇 {sorted([len(c) for c in v['clusters']], reverse=True)}）\n")
        f.write(f"\n**判决：{verdict}**\n")
    return verdict

# ============================================================
# 主流程
# ============================================================
def main():
    # count.txt（小文件，先拿）
    if not os.path.exists(COUNT_PATH) or os.path.getsize(COUNT_PATH) < 10:
        try:
            urllib.request.urlretrieve(COUNT_URL, COUNT_PATH)
            log("count.txt 已下载")
        except Exception as e:
            log(f"count.txt 下载失败: {e}")

    download()
    log("打开 zip 读中央目录...")
    zf = zipfile.ZipFile(ZIP_PATH)
    pairs = probe(zf)

    n_pairs = len(pairs)
    st = load_status()
    st["n_pairs"] = n_pairs
    st["pair_mapping"] = {f"{i:02d}": [len(pairs[i]), [pairs[i][0][0], pairs[i][-1][1]]] for i in range(n_pairs)}
    save_status(st)

    log(f"逐对特征提取开始（共 {n_pairs} 对；每对：按帧读 chunk → JPEG-XL 解码 → ResNet18 → 缓存）")
    for i in range(n_pairs):
        extract_features(i, pairs[i], zf)
        st = load_status()
        done = st.setdefault("features_done", [])
        if i not in done:
            done.append(i)
            st["features_done"] = sorted(done)
        save_status(st)

    log("obs 特征两两判别开始")
    accs = pairwise_discrimination(n_pairs)

    log("delta 转移特征（干预后果变体）两两判别开始")
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    st = load_status()
    daccs = st.get("delta_pair_accs", {})
    for i in range(n_pairs):
        for j in range(i + 1, n_pairs):
            key = f"{i:02d}-{j:02d}"
            if key in daccs:
                continue
            Fi = np.load(os.path.join(FEAT_DIR, f"deltaF{i:02d}.npy"))
            Fj = np.load(os.path.join(FEAT_DIR, f"deltaF{j:02d}.npy"))
            X = np.vstack([Fi, Fj])
            y = np.hstack([np.zeros(len(Fi)), np.ones(len(Fj))])
            perm = np.random.RandomState(0).permutation(len(y))
            X, y = X[perm], y[perm]
            cut = int(0.8 * len(y))
            sc = StandardScaler().fit(X[:cut])
            clf = LogisticRegression(C=1.0, max_iter=500).fit(sc.transform(X[:cut]), y[:cut])
            daccs[key] = float(clf.score(sc.transform(X[cut:]), y[cut:]))
            st["delta_pair_accs"] = daccs
            save_status(st)
    log(f"delta 变体完成：{len(daccs)} 对，中位数 {np.median(list(daccs.values())):.3f}")
    st = load_status()
    st["delta_pair_accs"] = daccs
    save_status(st)

    verdict = cluster_verdict(accs, n_pairs)
    log("全部完成。判决：" + verdict)
    log(f"日志文件: {LOG_PATH}；摘要: {os.path.join(WORK, 'SUMMARY.md')}")

if __name__ == "__main__":
    main()
