"""
验证「E 的欠缺度（Jones index）能不能是『非可积比值』」。

Jones index [M_n : M_k] = (n/k)² 度量「从 k×k 块到 n×n 的中间层数」。
「块对角投影」E_k（保留 k×k 块内、丢掉块间）就是「有限 Jones index 的切割」：
  - k=1（对角）→ Jones index = n²（对角，交换 → 可积）
  - k=n（无投影）→ Jones index = 1（非可积）
  - 中间 k → 有限 Jones index

问题：块对角投影 E_k 的谱统计 ⟨r⟩ 是「可积/泊松」还是「非可积 GOE」？
  - ⟨r⟩ ≈ 0.386 = 泊松（独立随机，可积/局域）
  - ⟨r⟩ ≈ 0.53  = GOE（非可积，能级排斥）
  - ⟨r⟩ → 1.0  = 规则（确定性）

Code: `py -m experiments.exp_jones_index_nonintegrable`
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

N = 120
rng = np.random.default_rng(1)
A = rng.normal(0, 1, (N, N))
A = (A + A.T) / 2
H = A - np.diag(np.diag(A)) + np.diag(rng.normal(0, np.sqrt(2), N))   # GOE（非可积）

def block_diag(H, k):
    """把 H 投影到 k×k 块对角（保留块内、丢掉块间）。"""
    Hk = np.zeros_like(H)
    for i in range(0, H.shape[0], k):
        Hk[i:i + k, i:i + k] = H[i:i + k, i:i + k]
    return Hk

R["1_block_diagonal_projection"] = {}
for k in [1, 2, 3, 5, 8, 15, 30, 60, 120]:
    Hk = block_diag(H, k)
    r = mean_r(np.linalg.eigvalsh(Hk))
    R["1_block_diagonal_projection"][f"块大小 k={k}（Jones index=({N//k})²）"] = round(r, 4)

R["1_verdict"] = {
    "参考值": {"泊松(可积/独立随机)": 0.386, "GOE(非可积/能级排斥)": 0.53, "规则(确定性)": 1.0},
    "关键观察": "看 ⟨r⟩ 随 k 增大（Jones index 减小）是「升向 0.53（非可积）」还是「停在 0.386（泊松）」",
}

R["verdict"] = {
    "要回答的问题": "「有限 Jones index 的切割」（块对角投影 E_k）能不能产生「非可积」（⟨r⟩→0.53）？",
    "判断依据": "若 ⟨r⟩ 随 k 增大单调升到 0.53 → 块对角投影「非可积化」；若停在 0.386（泊松）→ 投影是「可积化/解耦」，不是非可积化",
}
report(R, "exp_jones_index_nonintegrable")
