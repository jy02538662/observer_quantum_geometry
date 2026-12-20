"""
因果方向检测 · 时序子集验证（Tübingen CEPs 的时序 pair）（2026-12-20）

「尺度递减」在时序数据上的操作化：尺度 = 自相关时间 τ（序列衰减到 e^{-1} 的时间）。
  大尺度 = 慢变量（长自相关、低频），小尺度 = 快变量（短自相关、高频）。
  判据：因果方向 = 尺度递减（慢变量 → 快变量），即原因自相关时间 ≥ 结果自相关时间。

时序 pair（从 README 识别，两个不同时序变量的非平凡因果）：
  pair0065-0067：股票收益率（Hang Seng → HSBC 等）
  pair0072：太阳黑子 → 全球温度
  pair0043-0046：ncep-ncar（Temperature at t → t+1，同一变量时间滞后，平凡时间箭头）

诚实边界：时序 pair 数量少（统计意义有限），这是「换数据」的零成本第一步；
具身智能专门的因果数据需另找。
"""
import numpy as np
import os
import re

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("TUEBINGEN_PAIRS_DIR", os.path.join(_SCRIPT_DIR, "tuebingen_pairs"))

def parse_ground_truth(readme_path):
    gt = {}
    with open(readme_path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            m = re.match(r'pair(\d{4})\s+.*\s+(->|<-)\s*$', line.strip())
            if m:
                gt[int(m.group(1))] = 1 if m.group(2) == '->' else -1
    return gt

gt = parse_ground_truth(os.path.join(DATA_DIR, "README"))

def load_pair(num):
    path = os.path.join(DATA_DIR, f"pair{num:04d}.txt")
    if not os.path.exists(path):
        return None
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 2:
        return None
    return data[:, 0], data[:, 1]

def autocorr_time(x, max_lag=50):
    """自相关时间：自相关函数衰减到 1/e 的滞后数（越大 = 越慢 = 大尺度）。"""
    x = x - np.mean(x)
    n = len(x)
    lag = min(max_lag, n // 2)
    var = np.dot(x, x) / n
    if var == 0:
        return 0.0
    for k in range(1, lag + 1):
        ac = np.dot(x[:-k], x[k:]) / (n - k) / var
        if ac < 1 / np.e:
            return k
    return lag

def spectral_scale(x):
    """频谱尺度：FFT 峰值频率的倒数（越大 = 越慢 = 大尺度）。"""
    x = x - np.mean(x)
    n = len(x)
    fft = np.abs(np.fft.rfft(x))
    freqs = np.fft.rfftfreq(n)
    fft[0] = 0  # 去掉 DC
    peak_idx = np.argmax(fft)
    if peak_idx == 0 or fft[peak_idx] == 0:
        return 0.0
    return 1.0 / (freqs[peak_idx] + 1e-12)

# 时序 pair（两个不同时序变量）
time_series_pairs = [43, 44, 45, 46, 65, 66, 67, 72, 89, 90, 91, 92, 93]

print("=" * 70)
print("时序子集验证：尺度 = 自相关时间 / 频谱峰值周期（慢→快 = 大尺度→小尺度）")
print("=" * 70)

for scale_name, scale_fn in [("自相关时间 τ", autocorr_time), ("频谱峰值周期 1/f", spectral_scale)]:
    correct = total = 0
    details = []
    for num in time_series_pairs:
        if num not in gt:
            continue
        pair = load_pair(num)
        if pair is None:
            continue
        x, y = pair
        sx, sy = scale_fn(x), scale_fn(y)
        pred = 1 if sx >= sy else -1  # 尺度递减：慢→快
        true_dir = gt[num]
        total += 1
        correct += (pred == true_dir)
        details.append((num, pred, true_dir, pred == true_dir))
    acc = correct / total if total else 0
    print(f"\n【{scale_name}】慢→快（大尺度→小尺度）")
    print(f"  准确率：{correct}/{total} = {acc:.2%}")
    for num, pred, true_dir, ok in details:
        mark = "✓" if ok else "✗"
        print(f"    pair{num:04d}: 预测{'→' if pred==1 else '←'} 真值{'→' if true_dir==1 else '←'} {mark}")

print("\n" + "=" * 70)
print("说明：时序 pair 数量少（~13 对），统计意义有限，只作「换数据」的零成本第一步。")
