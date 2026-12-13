"""
「E 不同 / D 不同」能不能产生非可积（混沌）？

用户质疑：之前都假设「E 等同」（平移不变投影）、「D 唯一」，但框架里 E、D 都不止一个。

本实验把「不等同」的变体都试一遍，看哪个能出 ⟨r⟩→0.53（非可积）：
  参考值：泊松 0.386（可积/独立）· GOE 0.53（非可积/混沌）· 规则 1.0（确定性周期）

变体：
  A. 两个不等同 D 耦合（1D 链 vs 1D 链+交错质量），边界耦合 t_p
  B. 三个 D 链式耦合（多个不等同 D）
  C. 非均匀块对角投影（位置依赖的 E，不同位置不同块大小）
  D. 随机投影（手放对照，随机正交投影）

Code: `py -m experiments.exp_unequal_E_D`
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

def chain(N, m=0.0):
    """1D 开边界链 + 交错质量 m（m=0 规则，m≠0 仍可积但谱不同）。"""
    H = np.zeros((N, N))
    for i in range(N - 1):
        H[i, i + 1] = H[i + 1, i] = -1.0
    for i in range(N):
        H[i, i] = m * ((-1) ** i)
    return H

N = 60
rng = np.random.default_rng(3)

# ---------------------------------------------------------------------------
# 变体 A：两个不等同 D 耦合（H_A vs H_A + 交错质量），边界耦合 t_p
# ---------------------------------------------------------------------------
HA = chain(N, 0.0)          # 规则
HB = chain(N, 1.5)          # 不等同（交错质量不同，仍可积）

def couple(HA, HB, tp):
    M = 2 * N
    H = np.zeros((M, M))
    H[:N, :N] = HA
    H[N:, N:] = HB
    H[N - 1, N] = H[N, N - 1] = -tp   # 边界耦合
    return H

R["A_two_unequal_D_coupled"] = {}
for tp in [0.0, 0.3, 1.0, 3.0]:
    r = mean_r(np.linalg.eigvalsh(couple(HA, HB, tp)))
    R["A_two_unequal_D_coupled"][f"t_p={tp}"] = round(r, 4)

# ---------------------------------------------------------------------------
# 变体 B：三个 D 链式耦合
# ---------------------------------------------------------------------------
HC = chain(N, 3.0)          # 第三个，更不同
def couple_three(tp):
    M = 3 * N
    H = np.zeros((M, M))
    H[0:N, 0:N] = HA
    H[N:2 * N, N:2 * N] = HB
    H[2 * N:3 * N, 2 * N:3 * N] = HC
    H[N - 1, N] = H[N, N - 1] = -tp
    H[2 * N - 1, 2 * N] = H[2 * N, 2 * N - 1] = -tp
    return H

R["B_three_D_coupled"] = {}
for tp in [0.0, 0.3, 1.0, 3.0]:
    r = mean_r(np.linalg.eigvalsh(couple_three(tp)))
    R["B_three_D_coupled"][f"t_p={tp}"] = round(r, 4)

# ---------------------------------------------------------------------------
# 变体 C：非均匀块对角投影（位置依赖的 E，不同位置不同块大小）
# ---------------------------------------------------------------------------
# 用非可积的 H（次近邻链）做底，看非均匀投影的效果
def chain_nn(N, t2):
    H = np.zeros((N, N))
    for i in range(N - 1):
        H[i, i + 1] = H[i + 1, i] = -1.0
    for i in range(N - 2):
        H[i, i + 2] = H[i + 2, i] = -t2
    return H

Hbase = chain_nn(N, 1.0)    # 非可积底（对照 ⟨r⟩≈0.53）

def nonuniform_block(H, sizes):
    """非均匀块对角投影：块大小按 sizes 序列（位置依赖 E）。"""
    Hk = np.zeros_like(H)
    i = 0
    for s in sizes:
        if i >= H.shape[0]:
            break
        Hk[i:i + s, i:i + s] = H[i:i + s, i:i + s]
        i += s
    return Hk

R["C_nonuniform_projection"] = {}
sizes_uniform = [1] * 60
sizes_mixed = [2, 3, 5, 2, 3, 5, 2, 3, 5, 2, 3, 5, 2, 3, 5, 2, 3, 5, 2, 3, 5]
r_uniform = mean_r(np.linalg.eigvalsh(nonuniform_block(Hbase, sizes_uniform)))
r_mixed = mean_r(np.linalg.eigvalsh(nonuniform_block(Hbase, sizes_mixed)))
R["C_nonuniform_projection"]["均匀块大小=1（对角）"] = round(r_uniform, 4)
R["C_nonuniform_projection"]["非均匀块 [2,3,5,...]"] = round(r_mixed, 4)
R["C_nonuniform_projection"]["底 H 无投影（非可积对照）"] = round(mean_r(np.linalg.eigvalsh(Hbase)), 4)

# ---------------------------------------------------------------------------
# 变体 D：随机投影（手放对照）
# ---------------------------------------------------------------------------
# 随机正交投影到 k 维子空间
k = 40
Q, _ = np.linalg.qr(rng.normal(0, 1, (N, k)))   # 随机 k 维正交基
P = Q @ Q.T                                     # 随机投影
Hrand = P @ Hbase @ P
R["D_random_projection"] = {
    "随机投影 ⟨r⟩": round(mean_r(np.linalg.eigvalsh(Hrand)), 4),
    "对照：底 H 无投影": round(mean_r(np.linalg.eigvalsh(Hbase)), 4),
}

R["verdict"] = {
    "参考值": {"泊松(可积)": 0.386, "GOE(非可积/混沌)": 0.53, "规则": 1.0},
    "要回答": "「E 不同 / D 不同」（不等同的 D 耦合、非均匀投影）能不能产生非可积（→0.53）？",
    "判断": "看变体 A/B/C 的 ⟨r⟩ 是否升向 0.53；若停在 0.386~1.0，则「不等同」不给混沌（还是规则/可积）",
}
report(R, "exp_unequal_E_D")
