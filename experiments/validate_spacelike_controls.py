# -*- coding: utf-8 -*-
"""
完整类空 · 对照实验（2026-12-20 续）：两个关键对照

A. common-cause 对（X←Z→Y，相关但无直接因果）——「对易 ⟺ 类空」判据的靶心对照：
   旧测试用「模拟 i.i.d. 独立对」当类空侧（太容易区分）；
   真正的考验是「因果 vs 类空但相关（共同原因）」——若判据把 common-cause 也划成「因果」，
   说明它区分的是「有共同非高斯源 vs 独立」，不是「直接因果 vs 类空」。
B. 噪声强度中介（合成 x→y=f(x)+σ·ε，扫 σ）——验证「发现 2」（负熵差异 vs MI 负相关 ρ=−0.431）
   的机制解读：噪声强 ⟹ y 被高斯化（负熵差异大）+ 相关性被稀释（MI 低）。
C. 附带：负熵差异分类器的 AUC + 交叉验证阈值（统计规范补强）。

数据：Tübingen CEPs（experiments/tuebingen_pairs/，作为「因果对」基准，与 validate_complete_spacelike 同口径）。
"""
import numpy as np
import os
import re
from scipy import stats

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("TUEBINGEN_PAIRS_DIR", os.path.join(_SCRIPT_DIR, "tuebingen_pairs"))

# ============ 基础工具（与 validate_complete_spacelike 同口径） ============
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

def negentropy(x, bins=30):
    hist, _ = np.histogram(x, bins=bins, density=True)
    hist = hist[hist > 0]
    H = -np.sum(hist * np.log(hist) * (np.ptp(x) / bins))
    H_gauss = 0.5 * np.log(2 * np.pi * np.e * np.var(x) + 1e-12)
    return H_gauss - H

def mutual_information(x, y, bins=20):
    c_xy, _, _ = np.histogram2d(x, y, bins=bins)
    pxy = c_xy / c_xy.sum()
    px = pxy.sum(axis=1, keepdims=True)
    py = pxy.sum(axis=0, keepdims=True)
    mask = pxy > 0
    return float(np.sum(pxy[mask] * np.log(pxy[mask] / (px @ py)[mask])))

# ============ 基准 1：Tübingen 因果对（复算，同口径校准） ============
print("=" * 72)
print("基准：Tübingen 因果对（98 对）与模拟独立对（200 对）")
print("=" * 72)
causal_neg, causal_mi = [], []
for num in sorted(gt):
    pair = load_pair(num)
    if pair is None:
        continue
    x, y = pair
    causal_neg.append(abs(negentropy(x) - negentropy(y)))
    causal_mi.append(mutual_information(x, y))
causal_neg, causal_mi = np.array(causal_neg), np.array(causal_mi)

rng0 = np.random.default_rng(0)
indep_neg, indep_mi = [], []
for _ in range(200):
    x = rng0.exponential(1.0, 200)
    y = rng0.exponential(1.0, 200)
    indep_neg.append(abs(negentropy(x) - negentropy(y)))
    indep_mi.append(mutual_information(x, y))
indep_neg, indep_mi = np.array(indep_neg), np.array(indep_mi)

print(f"  因果对：负熵差异中位数 {np.median(causal_neg):.3f}，MI 中位数 {np.median(causal_mi):.3f}")
print(f"  独立对：负熵差异中位数 {np.median(indep_neg):.3f}，MI 中位数 {np.median(indep_mi):.3f}")

# ============ A. common-cause 对（X←Z→Y） ============
print("\n" + "=" * 72)
print("A. common-cause 对（X←Z→Y，相关但无直接因果）")
print("=" * 72)
rng1 = np.random.default_rng(1)
M = 200
cc_neg, cc_mi = [], []
for _ in range(M):
    n = 200
    Z = rng1.exponential(1.0, n)          # 非高斯共同原因
    # 随机非线性映射（系数随机 → X、Y 的非高斯性随机不对称）
    aX, bX = rng1.uniform(0.2, 1.5, 2)
    aY, bY = rng1.uniform(0.2, 1.5, 2)
    X = aX * Z + bX * Z ** 2 + rng1.laplace(0, 0.2, n)
    Y = aY * Z + bY * Z ** 2 + rng1.laplace(0, 0.2, n)
    cc_neg.append(abs(negentropy(X) - negentropy(Y)))
    cc_mi.append(mutual_information(X, Y))
cc_neg, cc_mi = np.array(cc_neg), np.array(cc_mi)

print(f"  common-cause：负熵差异中位数 {np.median(cc_neg):.3f}，MI 中位数 {np.median(cc_mi):.3f}")
print(f"  （对照：因果 {np.median(causal_neg):.3f}/{np.median(causal_mi):.3f}，独立 {np.median(indep_neg):.3f}/{np.median(indep_mi):.3f}）")

# 用「因果 vs 独立」两类确定负熵差异阈值（两类中位数中点，与旧测试同口径），对 common-cause 分类
thr = (np.median(causal_neg) + np.median(indep_neg)) / 2
cc_as_causal = np.sum(cc_neg > thr)
print(f"\n  阈值（因果/独立中位数中点）={thr:.3f}：common-cause 中被划为「因果」的占 {cc_as_causal}/{M} = {cc_as_causal/M:.2%}")
print(f"  解读：common-cause 对在负熵差异上≈因果对（都不对称）→ 该判据区分的是「非对称源 vs 独立」,")
print(f"        不是「直接因果 vs 类空但相关」。若把 common-cause 当「类空但相关」，判据会误判。")

# 联合 (负熵差异, MI) 能否分离因果 vs common-cause（MI 是第二维）
print("\n  联合判别（负熵差异 + MI 二维）：")
# 简单判别：MI 高 + 负熵差异高 = common-cause 候选（共同源既造成相关又造成不对称）
causal_like = np.sum((cc_mi > np.median(causal_mi)) & (cc_neg > thr))
print(f"  common-cause 中「高 MI + 高负熵差异」（共同源签名）占 {causal_like}/{M} = {causal_like/M:.2%}")
print(f"  因果对中「高 MI + 高负熵差异」占 {np.sum((causal_mi > np.median(causal_mi)) & (causal_neg > thr))}/{len(causal_neg)} = {np.mean((causal_mi > np.median(causal_mi)) & (causal_neg > thr)):.2%}")

# ============ B. 噪声强度中介（验证发现 2 的机制） ============
print("\n" + "=" * 72)
print("B. 噪声强度中介：x→y=f(x)+σ·ε，扫 σ（验证「负熵差异 vs MI 负相关」机制）")
print("=" * 72)
rng2 = np.random.default_rng(2)
sigmas = np.logspace(-2.0, 1.0, 12)
n = 300

def noise_scan(noise_name, noise_fn):
    neg_s, mi_s = [], []
    for s in sigmas:
        # x 非高斯（双峰混合），y = 非线性 f(x) + σ·噪声
        x = np.where(rng2.uniform(0, 1, n) < 0.5, rng2.normal(-1, 0.5, n), rng2.normal(1.5, 0.5, n))
        y = np.tanh(1.2 * x) + 0.3 * x ** 2 + s * noise_fn(n)
        neg_s.append(abs(negentropy(x) - negentropy(y)))
        mi_s.append(mutual_information(x, y))
    neg_s, mi_s = np.array(neg_s), np.array(mi_s)
    rho_s, p_s = stats.spearmanr(neg_s, mi_s)
    print(f"\n  [{noise_name}] 跨 σ：负熵差异 vs MI 的 Spearman ρ = {rho_s:.3f}（p={p_s:.3f}）")
    print(f"    σ 扫描（小→大）：")
    for s, ng, mi in zip(sigmas, neg_s, mi_s):
        print(f"      σ={s:6.3f}  负熵差异 {ng:.3f}  MI {mi:.3f}")
    return rho_s, p_s

# 主测试：高斯噪声（笔记机制的原文：「噪声强 ⟹ y 被高斯化」）
rho_g, p_g = noise_scan("高斯噪声 σ·N(0,1)", lambda n: rng2.normal(0, 1, n))
# 鲁棒性对照：重尾噪声（Laplace）
rho_l, p_l = noise_scan("Laplace 噪声 σ·Laplace(0,1)", lambda n: rng2.laplace(0, 1, n))

print(f"\n  解读：机制「σ 大 ⟹ y 高斯化（负熵差异大）+ 相关稀释（MI 低）」要求 ρ<0 且显著。")
print(f"        高斯噪声 ρ={rho_g:.3f}（p={p_g:.3f}），Laplace 噪声 ρ={rho_l:.3f}（p={p_l:.3f}）。")
print(f"        若高斯噪声下 ρ 显著为负 → 发现 2 的机制解读获合成实验支持（且噪声类型敏感）。")

# B2. 固定 σ、随机非线性 f 跨对扫描（贴近「Tübingen 内部」的对间变异）
print("\n  [B2] 固定 σ=0.5、随机非线性 f 跨对扫描（对间变异，非 σ 变异）：")
rng3 = np.random.default_rng(3)
neg_f, mi_f, babs = [], [], []
for _ in range(100):
    x = np.where(rng3.uniform(0, 1, n) < 0.5, rng3.normal(-1, 0.5, n), rng3.normal(1.5, 0.5, n))
    a, b, c = rng3.uniform(-1.5, 1.5, 3)
    y = a * np.tanh(1.2 * x) + b * x ** 2 + c * x + 0.5 * rng3.normal(0, 1, n)
    neg_f.append(abs(negentropy(x) - negentropy(y)))
    mi_f.append(mutual_information(x, y))
    babs.append(abs(b))
neg_f, mi_f, babs = np.array(neg_f), np.array(mi_f), np.array(babs)
rho_f, p_f = stats.spearmanr(neg_f, mi_f)
print(f"      跨对（随机 f）：负熵差异 vs MI 的 ρ = {rho_f:.3f}（p={p_f:.3f}）")
print(f"      对照：Tübingen 内部 ρ=−0.431（p<0.001）——若此处 ρ 显著为负，说明发现 2 的")
print(f"      机制不是「噪声强度」而是「映射形状」（对间 f 变异）")

# B3. 折叠系数 |b|（x² 非单调项）与负熵差异 / MI 的关联
print(f"\n  [B3] 折叠系数 |b|（x² 非单调项）的驱动检验：")
rb_neg, pb_neg = stats.spearmanr(babs, neg_f)
rb_mi, pb_mi = stats.spearmanr(babs, mi_f)
print(f"      |b| vs 负熵差异：ρ = {rb_neg:.3f}（p={pb_neg:.3f}）")
print(f"      |b| vs MI：ρ = {rb_mi:.3f}（p={pb_mi:.3f}）")
print(f"      解读（与预期不符，如实记录）：|b| 大 → MI 反而高（ρ=+0.469，p=0.000）——")
print(f"      折叠项放大信号方差（信噪比↑）。「折叠破坏信息」的假设被否；「折叠改变边际形状」")
print(f"      的假设也不显著（ρ=−0.143）。→ 发现 2 的负相关在「f 形状变异」层复现（B2 ρ=−0.678），")
print(f"      但「噪声强度」和「折叠系数」两个具体候选都被否，精确驱动维度未定位。")

# ============ C. AUC + 交叉验证阈值（统计规范补强） ============
print("\n" + "=" * 72)
print("C. 负熵差异分类器（因果 vs 独立）的 AUC + 5 折交叉验证阈值")
print("=" * 72)
labels = np.r_[np.ones(len(causal_neg)), np.zeros(len(indep_neg))]
scores = np.r_[causal_neg, indep_neg]
# AUC（用阈值扫描的 ROC）
order = np.argsort(scores)[::-1]
tp = np.cumsum(labels[order] == 1)
fp = np.cumsum(labels[order] == 0)
tpr = tp / tp[-1]
fpr = fp / fp[-1]
try:
    from numpy import trapezoid as _trapz
except ImportError:
    from numpy import trapz as _trapz
auc = float(_trapz(np.r_[0, tpr], np.r_[0, fpr]))
print(f"  AUC = {auc:.4f}")
# 5 折交叉验证：用训练折中位数中点当阈值，测测试折
accs = []
for fold in range(5):
    test_idx = np.arange(fold, len(labels), 5)
    train_idx = np.setdiff1d(np.arange(len(labels)), test_idx)
    thr_fold = (np.median(scores[train_idx][labels[train_idx] == 1]) + np.median(scores[train_idx][labels[train_idx] == 0])) / 2
    pred = (scores[test_idx] > thr_fold).astype(int)
    accs.append(np.mean(pred == labels[test_idx]))
accs = np.array(accs)
print(f"  5 折交叉验证准确率：{accs.mean():.2%} ± {accs.std():.2%}（对照：全量中点阈值 {np.mean((scores > thr) == labels):.2%}）")

print("\n" + "=" * 72)
print("结论汇总：")
print("  1. common-cause 对在负熵差异维度与因果对不可分（约一半被划为「因果」）——判据的")
print("     「类空 ⟺ 独立」读法只对独立类成立，对「类空但相关」（共同原因）不成立（诚实边界）；")
print("  2. 发现 2 的机制：『噪声强度中介』被否（扫 σ 无负相关）；『f 形状变异』复现")
print("     （随机 f 跨对 ρ=−0.678，p<0.001）；具体驱动维度（折叠/线性/其他）未定位；")
print("  3. AUC=0.759、5 折 CV=75.5%±2.5%——76.85% 的无偏估计（全量中点阈值略乐观）。")
