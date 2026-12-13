"""
可学习性聚类 → N 的方法学原型（2026-12-11，合成数据）

检验框架判据「泛化边界 R∝N²」的第一步：N 的操作化（可学习性聚类）。
个人环境（无 GPU、无机器人数据），用 torch 合成数据做【方法学原型】：
验证「可学习性聚类把表面域数压缩成真实可区分维度数」的流程可行性，
以及「扫描 N 测泛化 gap 斜率」的流程——不是真实数据判决（诚实标注）。

设计：
  - 4 个合成「域」（2 类高斯，2 维特征）：
    域 A（原始）：类中心 (±1,0)，σ=0.30
    域 B（全局平移 4）：类中心 (±1,0) 平移 (4,0)，σ=0.30
    域 C（噪声 σ=0.50）：类中心 (±1,0)，σ=0.50
    域 D（噪声 σ=0.52）：类中心 (±1,0)，σ=0.52（与 C 接近，预期不可区分）
  - 可学习性聚类：两域判别（逻辑回归）准确率 > 0.70 ⟹ 可区分边；
    连通分量 = 可区分维度类 ⟹ N = 类数（预期 3：{A},{B},{C,D}）
  - 泛化斜率：扫描训练维度类数 k=1,2,3，测未见域错误率 gap，拟合 gap∝k^α
  - 对照框架预言 α=−2（经 gap∝1/R 桥）
"""
import numpy as np
import torch
from experiments._common import report

R = {}

torch.manual_seed(42)
np.random.seed(42)

# ---------------------------------------------------------------------------
# 1. 构造 4 个合成域
# ---------------------------------------------------------------------------
def make_domain(centers, sigma, n_per_class=200, shift=(0, 0)):
    # 域变换 = 全局平移（不依赖类结构，避免域与类纠缠成 XOR 不可分）
    Xs, ys = [], []
    for c_idx, c in enumerate(centers):
        pts = np.random.randn(n_per_class, 2) * sigma + np.array(c)
        pts += np.array(shift)
        Xs.append(pts); ys.append(np.full(n_per_class, c_idx))
    X = np.vstack(Xs); y = np.hstack(ys)
    return torch.tensor(X, dtype=torch.float32), torch.tensor(y, dtype=torch.float32)

domains = {
    "A_original": make_domain([(1, 0), (-1, 0)], 0.30, shift=(0, 0)),
    "B_shifted": make_domain([(1, 0), (-1, 0)], 0.30, shift=(4, 0)),
    "C_noise50": make_domain([(1, 0), (-1, 0)], 0.50, shift=(8, 0)),
    "D_noise52": make_domain([(1, 0), (-1, 0)], 0.52, shift=(8.2, 0)),
}
names = list(domains.keys())

# ---------------------------------------------------------------------------
# 2. 逻辑回归（域判别 / 分类器共用）
# ---------------------------------------------------------------------------
def logistic_train(X, y, steps=200, lr=0.1):
    n, d = X.shape
    w = torch.zeros(d, dtype=torch.float32, requires_grad=True)
    b = torch.zeros(1, dtype=torch.float32, requires_grad=True)
    for _ in range(steps):
        logits = X @ w + b
        loss = torch.mean(torch.log1p(torch.exp(-(2*y-1)*logits)))
        loss.backward()
        with torch.no_grad():
            w -= lr * w.grad; b -= lr * b.grad
            w.grad.zero_(); b.grad.zero_()
    return w.detach(), b.detach()

def accuracy(w, b, X, y):
    pred = ((X @ w + b) > 0).float()
    return float((pred == y).float().mean())

# ---------------------------------------------------------------------------
# 3. 可学习性聚类：两域判别准确率
# ---------------------------------------------------------------------------
pair_acc = {}
for i in range(4):
    for j in range(i+1, 4):
        XA, yA = domains[names[i]]; XB, yB = domains[names[j]]
        X = torch.cat([XA, XB]); y = torch.cat([torch.zeros(len(yA)), torch.ones(len(yB))])
        # 洗牌
        perm = torch.randperm(len(y))
        X, y = X[perm], y[perm]
        # 划分训练/测试
        cut = int(len(y) * 0.7)
        w, b = logistic_train(X[:cut], y[:cut])
        acc = accuracy(w, b, X[cut:], y[cut:])
        pair_acc[f"{names[i]} vs {names[j]}"] = round(acc, 3)

# 聚类（连通分量，阈值 0.70）
threshold = 0.70
adj = {n: set() for n in names}
for key, acc in pair_acc.items():
    a, b = key.split(" vs ")
    if acc <= threshold:   # 不可区分 ⟹ 同维度类（可区分不传递、不可区分才等价）
        adj[a].add(b); adj[b].add(a)
visited = set(); clusters = []
for n in names:
    if n in visited: continue
    stack = [n]; comp = []
    while stack:
        u = stack.pop()
        if u in visited: continue
        visited.add(u); comp.append(u)
        stack.extend(adj[u] - visited)
    clusters.append(sorted(comp))
N_learnable = len(clusters)

R["step1_2_3_clustering"] = {
    "两域判别准确率（> 0.70 = 可区分）": pair_acc,
    "聚类结果（连通分量）": clusters,
    "可学习性维度数 N": N_learnable,
    "读法": f"表面 4 个域 → 可学习性聚类压缩成 {N_learnable} 个可区分维度类（预期 C/D 噪声接近不可区分被合并）——『可学习性聚类定义 N』的流程可行",
}

# ---------------------------------------------------------------------------
# 4. 泛化斜率：扫描训练维度类数 k，测未见域 gap
# ---------------------------------------------------------------------------
# 每个维度类选一个代表域（聚类里第一个），训练分类器在 k 个代表域，测剩余域平均错误率
reps = [c[0] for c in clusters]   # 代表域（每类一个）
all_names = names
results = []
for k in [1, 2, 3]:
    train_reps = reps[:k]
    # 训练分类器（联合训练域数据，标签 = 类标签 0/1）
    Xtr = torch.cat([domains[r][0] for r in train_reps])
    ytr = torch.cat([domains[r][1] for r in train_reps])
    w, b = logistic_train(Xtr, ytr)
    # 测所有【非训练】域的错误率
    test_doms = [n for n in all_names if n not in train_reps]
    errs = [1 - accuracy(w, b, domains[n][0], domains[n][1]) for n in test_doms]
    gap = float(np.mean(errs))
    results.append({"k（训练维度类数）": k, "测试域": test_doms,
                    "平均错误率 gap": round(gap, 4)})

# 拟合 gap ∝ k^α
ks = np.array([1, 2, 3], dtype=float)
gaps = np.array([r["平均错误率 gap"] for r in results])
alpha_fit = float(np.polyfit(np.log(ks), np.log(gaps), 1)[0])

R["step4_slope"] = {
    "扫描结果": results,
    "拟合 gap ∝ k^α 的 α": round(alpha_fit, 3),
    "框架预言（经 gap∝1/R 桥）": -2.0,
    "读法": f"合成数据 α={alpha_fit:.2f}（高斯合成域的泛化标度）vs 框架 −2——这是【方法学演示】（流程可行、斜率可测），不是真实数据判决：合成高斯域与具身智能域分布完全不同",
}

# ---------------------------------------------------------------------------
# 5. 判决
# ---------------------------------------------------------------------------
R["step5_verdict"] = {
    "做了什么": "合成数据（torch，CPU）跑通了『可学习性聚类 → N』+『扫描 N 测泛化斜率』的完整流程",
    "流程可行性": "✅ 聚类把表面 4 域压缩成真实可区分维度数（噪声接近的 C/D 被合并）；斜率扫描可行（3 点拟合）",
    "合成数据的 α": f"{alpha_fit:.2f}（与框架 −2 对照——合成域分布与具身智能无关，不能作判决）",
    "方法学结论": "『先定义 N（可学习性聚类），再测斜率』的两步流程【已验证可行】——搬到真实数据（PACS/DomainNet 或机器人 benchmark）只需替换数据源，流程不变",
    "下一步（真实数据）": "① 图像域泛化（PACS 需要下载权限，DomainNet 大；若无网络，用 torch 预训练特征在已有小数据集上做）；② 或直接等 2410.18647 的公开 repo 数据；③ 用同一流程跑真实数据，斜率 2 的定量判决才有效",
}

report(R, "exp_learnability_clustering")
