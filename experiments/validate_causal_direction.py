"""
因果方向检测 · Tübingen cause-effect pairs 验证（2026-12-20）

验证「因果方向 = 尺度递减」判据能否在真实数据（Tübingen CEPs，108 对）上检测因果方向。

判据（六件套⑥ + 判据方向1，见 exp_causal_direction_detection）：
  因果方向 = 尺度递减（时间箭头 = 尺度递减），即「原因（大尺度）→ 结果（小尺度）」。
  定量形式：|log(λ_i/λ_j)| ≤ |λ_i − λ_j| ⟺ λ_i ≥ λ_j。

本脚本的「尺度 λ」操作化（类比识别，非推导——「尺度 ↔ 统计量」是对应）：
  候选 1：标准差 σ（大尺度 = 分布扩散）
  候选 2：熵 H（直方图熵，大尺度 = 高熵）
  候选 3：绝对均值 |μ|（大尺度 = 大量级）

判据：因果方向 = 从「大尺度」到「小尺度」（原因尺度 ≥ 结果尺度）。
  对每对 (x, y)：若 scale(x) ≥ scale(y)，预测 x → y；否则 y → x。
  对比 ground truth 算准确率。

诚实边界：这是「候选判据」的验证，不是「坐实」——「尺度 ↔ 统计量」是类比，
判据方向（大→小 还是 小→大）本身也要靠数据裁决（若准确率 <50%，说明方向反了或操作化不对）。
"""
import numpy as np
import os
import re

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("TUEBINGEN_PAIRS_DIR", os.path.join(_SCRIPT_DIR, "tuebingen_pairs"))

# ============================================================
# 1. 解析 ground truth（从 README 的方向标注）
# ============================================================
def parse_ground_truth(readme_path):
    """解析 README，返回 {pair_number: direction}，direction=1 表示第一列是 cause，-1 表示第二列。"""
    gt = {}
    with open(readme_path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            m = re.match(r'pair(\d{4})\s+.*\s+(->|<-)\s*$', line.strip())
            if m:
                num = int(m.group(1))
                direction = 1 if m.group(2) == '->' else -1
                gt[num] = direction
    return gt

gt = parse_ground_truth(os.path.join(DATA_DIR, "README"))
print(f"解析到 {len(gt)} 对 ground truth")

# ============================================================
# 2. 读取数据（二维 pair，跳过高维）
# ============================================================
def load_pair(num):
    """读取 pairXXXX.txt，返回 (x, y) 两列。若列数 != 2，返回 None（高维跳过）。"""
    path = os.path.join(DATA_DIR, f"pair{num:04d}.txt")
    if not os.path.exists(path):
        return None
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 2:
        return None  # 高维 pair，跳过
    return data[:, 0], data[:, 1]

# ============================================================
# 3. 尺度操作化
# ============================================================
def scale_std(x):
    """标准差"""
    return np.std(x)

def scale_entropy(x, bins=20):
    """直方图熵"""
    hist, _ = np.histogram(x, bins=bins, density=True)
    hist = hist[hist > 0]
    return -np.sum(hist * np.log(hist))

def scale_absmean(x):
    """绝对均值"""
    return np.abs(np.mean(x))

# ============================================================
# 4. 判据：因果方向 = 尺度递减（大尺度 → 小尺度）
# ============================================================
def predict_direction(x, y, scale_fn):
    """若 scale(x) >= scale(y)，预测 x → y（第一列是 cause，direction=+1）；否则 y → x（direction=-1）。"""
    return 1 if scale_fn(x) >= scale_fn(y) else -1

# ============================================================
# 5. 验证：对每个操作化，算准确率
# ============================================================
def evaluate(scale_fn, scale_name):
    correct = 0
    total = 0
    results = []
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        pred_dir = predict_direction(x, y, scale_fn)
        total += 1
        if pred_dir == true_dir:
            correct += 1
        results.append((num, pred_dir, true_dir, pred_dir == true_dir))
    acc = correct / total if total > 0 else 0
    return acc, total, correct, results

# 跑三个操作化
for scale_fn, scale_name in [
    (scale_std, "标准差 σ"),
    (scale_entropy, "熵 H"),
    (scale_absmean, "绝对均值 |μ|"),
]:
    acc, total, correct, _ = evaluate(scale_fn, scale_name)
    print(f"\n【{scale_name}】判据「大尺度 → 小尺度」（原因尺度 ≥ 结果尺度）")
    print(f"  准确率：{correct}/{total} = {acc:.2%}")

# ============================================================
# 6. 反向判据（尺度递增 = 小尺度 → 大尺度）对照
# ============================================================
print("\n" + "=" * 60)
print("反向对照：「小尺度 → 大尺度」（若正向 <50%，反向可能 >50%）")
for scale_fn, scale_name in [
    (scale_std, "标准差 σ"),
    (scale_entropy, "熵 H"),
    (scale_absmean, "绝对均值 |μ|"),
]:
    # 反向：若 scale(x) <= scale(y)，预测 x → y
    def predict_reverse(x, y, scale_fn=scale_fn):
        return 1 if scale_fn(x) <= scale_fn(y) else -1
    correct = 0
    total = 0
    for num, true_dir in sorted(gt.items()):
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        pred_dir = predict_reverse(x, y)
        total += 1
        if pred_dir == true_dir:
            correct += 1
    acc = correct / total if total > 0 else 0
    print(f"  【{scale_name}】反向「小 → 大」准确率：{correct}/{total} = {acc:.2%}")

print("\n" + "=" * 60)
print("结论：若某操作化准确率显著 >50%，则「因果方向 = 尺度递减」在该操作化下有信号；")
print("若 ≈50%，则该操作化不承载因果方向信息（需换「尺度」定义或判据本身不成立）。")
