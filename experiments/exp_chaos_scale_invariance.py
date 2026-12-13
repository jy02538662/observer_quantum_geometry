"""
靶子 B：混沌（能级排斥 ⟨r⟩）是「比值判据」，不是「绝对值判据」。

核心问题：「无绝对尺度」（框架只能给比值，给不了绝对值）到底挡不挡「混沌」？

验证两件事：
  1. 尺度不变性：H → cH（整体缩放），⟨r⟩ 严格不变（间隔比在缩放下不变）。
  2. 比值依赖：⟨r⟩(t, t₂) 只依赖比值 t₂/t，不依赖 t、t₂ 各自的绝对值。

若两者都成立 → 混沌（⟨r⟩）是「比值判据」，不需要「绝对值 U」，所以「无绝对尺度」不挡混沌。

Code: `py -m experiments.exp_chaos_scale_invariance`
"""
import numpy as np
from experiments._common import report

R = {}

def mean_r(evals):
    evals = np.sort(np.asarray(evals, dtype=float))
    evals = np.unique(evals)
    if len(evals) < 3:
        return float("nan")
    d = np.diff(evals)
    d = d[d > 1e-12]
    if len(d) < 2:
        return float("nan")
    r = np.minimum(d[:-1], d[1:]) / np.maximum(d[:-1], d[1:])
    return float(np.mean(r))

def chain_nn(N, t, t2):
    """1D 开边界链：t 最近邻 + t2 次近邻（t2≠0 非可积）。"""
    H = np.zeros((N, N))
    for i in range(N - 1):
        H[i, i + 1] = H[i + 1, i] = -t
    for i in range(N - 2):
        H[i, i + 2] = H[i + 2, i] = -t2
    return H

N = 150

# ---------------------------------------------------------------------------
# 验证 1：尺度不变性（H → cH，⟨r⟩ 不变）
# ---------------------------------------------------------------------------
H = chain_nn(N, t=1.0, t2=1.0)          # 非可积
r_base = mean_r(np.linalg.eigvalsh(H))

R["1_scale_invariance"] = {}
for c in [0.3, 1.0, 3.0, 10.0]:
    rc = mean_r(np.linalg.eigvalsh(c * H))
    R["1_scale_invariance"][f"H × {c}"] = round(rc, 4)

R["1_verdict"] = {
    "结论": "⟨r⟩ 在整体缩放 H→cH 下严格不变（间隔比不变）——⟨r⟩ 是「尺度不变」的判据",
}

# ---------------------------------------------------------------------------
# 验证 2：比值依赖（⟨r⟩ 只依赖 t2/t，不依赖绝对值）
# ---------------------------------------------------------------------------
# 三组 (t, t2)，t2/t 都是 0.5：
pairs = [(1.0, 0.5), (2.0, 1.0), (0.5, 0.25)]
R["2_ratio_dependence"] = {}
for (t, t2) in pairs:
    r = mean_r(np.linalg.eigvalsh(chain_nn(N, t, t2)))
    R["2_ratio_dependence"][f"t={t}, t2={t2}（t2/t={t2/t}）"] = round(r, 4)

# 对照：比值不同（t2/t = 0.2 和 1.0），⟨r⟩ 应该不同
r_low = mean_r(np.linalg.eigvalsh(chain_nn(N, 1.0, 0.2)))
r_high = mean_r(np.linalg.eigvalsh(chain_nn(N, 1.0, 1.0)))
R["2_ratio_dependence"]["对照：t2/t=0.2"] = round(r_low, 4)
R["2_ratio_dependence"]["对照：t2/t=1.0"] = round(r_high, 4)

R["2_verdict"] = {
    "结论": "⟨r⟩ 只依赖比值 t2/t（三组 t2/t=0.5 的 ⟨r⟩ 相同），不依赖 t、t2 各自的绝对值",
    "含义": "混沌（非可积）的判据是「无量纲比值」超阈值，不是「绝对值」超阈值——「无绝对尺度」不挡混沌",
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "坐实了什么": "① ⟨r⟩ 尺度不变（H→cH 不变）；② ⟨r⟩ 只依赖比值 t2/t（不依赖绝对值）",
    "核心结论": "混沌（能级排斥）是「比值判据」（t2/t、K/t 超阈值），不是「绝对值判据」（U 超阈值）——所以「无绝对尺度」（只能给比值）【不挡】混沌",
    "对卡点的修正": "之前说「混沌需要绝对强度 U 超阈值」是错的（建立在「绝对能标」这个伪概念上）。混沌只需要「比值」超阈值，而比值是框架能给的",
    "剩的坎": "「无绝对尺度」不挡混沌了，但「比值 K/t 能不能内生（不手放）」是另一个问题——那是「强度比值手放」的坎，不是「绝对能标」的坎",
}
report(R, "exp_chaos_scale_invariance")
