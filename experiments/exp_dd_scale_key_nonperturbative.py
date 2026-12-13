"""
双 D-D 自反「尺度钥匙」· 非微扰精确对角化（关键验证）

文档 §2.3 的 t_p·(N+1)² = 3π²√(5/7) ≈ 25.02 是【二阶微扰】结果。
本脚本把 H = D + t_p·V 精确对角化，用「谱匹配」条件的精确版解 t_p(N)，
检验 c(N) = t_p(N)·(N+1)² 是否收敛、收敛到多少。

设定（与文档一致）：
  D = 1D 开链邻接矩阵（N×N），本征值 λ_i = 2cos(iπ/(N+1)) 降序；
  V = 谱基下最近邻（|V_ij|=1 当 |i−j|=1）——D-D 粒子转移在观察者态（谱）基。

谱匹配条件的两个精确版（二阶下等价，来自 t_p²(S1−S2)=λ1−λ2）：
  A. λ̃1 − λ̃2 = 2(λ1 − λ2)        （边缘差加倍）
  B. λ̃2/λ̃1 = (λ2/λ1)²            （比值偏离 1 加倍，二阶展开同 A）
二阶验证：t_p²(S1−S2) = λ1−λ2 ⟹ 两者在 t_p→0 都还原文档方程。

同时回答：
  1. 精确 c(N) 收敛吗？
  2. 收敛值 = 3π²√(5/7) ≈ 25.024？= 8π ≈ 25.133？还是别的？
  3. 二阶微扰的误差随 N 怎么衰？（大 N 时 t_p ~ 1/N² 很小，微扰应渐近精确）
"""
import numpy as np
from experiments._common import report

R = {}

def open_chain(N):
    """1D 开链邻接矩阵（N×N 实对称）"""
    A = np.zeros((N, N))
    for k in range(N - 1):
        A[k, k + 1] = 1.0
        A[k + 1, k] = 1.0
    return A

def spectral_nn_V(N):
    """谱基最近邻 V（升序本征值基下 |V_ij|=1 当 |i−j|=1）。
    注意：本征值降序排列时 V 与升序一致（邻接矩阵本征向量按 cos 单调）。"""
    V = np.zeros((N, N))
    for k in range(N - 1):
        V[k, k + 1] = 1.0
        V[k + 1, k] = 1.0
    return V

def edge_gap(N):
    """λ1 − λ2 = 2cos(π/(N+1)) − 2cos(2π/(N+1))（降序前两个本征值之差）"""
    return 2 * (np.cos(np.pi / (N + 1)) - np.cos(2 * np.pi / (N + 1)))

def exact_gap(tp, N, D, V):
    """H = D + tp·V 的最大两个本征值之差（D 在实空间 = 开链，V 谱基最近邻，
    但两者同基？——设定：H = diag(λ) + tp·V（本征基），D 对角。）"""
    H = np.diag(np.sort(np.linalg.eigvalsh(D))[::-1]) + tp * V
    e = np.linalg.eigvalsh(H)
    return e[-1] - e[-2], e[-1], e[-2]

def solve_tp(N, D, V, mode="A"):
    """解谱匹配精确条件，返回 t_p。mode A：差加倍；mode B：比值平方。"""
    lam = np.sort(np.linalg.eigvalsh(D))[::-1]
    d0 = lam[0] - lam[1]
    r0 = lam[1] / lam[0]

    def g(tp):
        gap, e1, e2 = exact_gap(tp, N, D, V)
        if mode == "A":
            return gap - 2 * d0
        else:
            return e2 / e1 - r0 * r0

    # 二分法（g 单调增，g(0) < 0；t_p 上界用二阶微扰估计 ×10）
    S1 = 1 / (lam[0] - lam[1])
    S2 = -1 / (lam[0] - lam[1]) + 1 / (lam[1] - lam[2])
    tp2_estimate = d0 / (S1 - S2)
    hi = np.sqrt(tp2_estimate) * 20 + 0.5
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

N_list = [8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256]
c_target_pert = 3 * np.pi**2 * np.sqrt(5.0 / 7.0)
c_8pi = 8 * np.pi

rows_A, rows_B, rows_pert = [], [], []
for N in N_list:
    D = open_chain(N)
    V = spectral_nn_V(N)
    lam = np.sort(np.linalg.eigvalsh(D))[::-1]
    d0 = lam[0] - lam[1]
    # 二阶微扰预测（文档公式）
    S1 = 1 / (lam[0] - lam[1])
    S2 = -1 / (lam[0] - lam[1]) + 1 / (lam[1] - lam[2])
    tp_pert = np.sqrt(d0 / (S1 - S2))
    # 精确解（两个口径）
    tpA = solve_tp(N, D, V, "A")
    tpB = solve_tp(N, D, V, "B")
    rows_A.append({"N": N, "t_p精确(A)": round(float(tpA), 8),
                   "c = t_p(N+1)²": round(float(tpA * (N + 1)**2), 6)})
    rows_B.append({"N": N, "t_p精确(B)": round(float(tpB), 8),
                   "c = t_p(N+1)²": round(float(tpB * (N + 1)**2), 6)})
    rows_pert.append({"N": N, "t_p二阶微扰": round(float(tp_pert), 8),
                      "c = t_p(N+1)²": round(float(tp_pert * (N + 1)**2), 6),
                      "与精确A差%": round(abs(tp_pert - tpA) / tpA * 100, 4)})

R["targets"] = {
    "二阶微扰目标 c = 3π²√(5/7)": round(c_target_pert, 6),
    "8π": round(c_8pi, 6),
    "二阶 vs 8π 差%": round(abs(c_target_pert - c_8pi) / c_8pi * 100, 4),
}
R["condition_A_gap_doubling"] = {
    "条件": "λ̃1−λ̃2 = 2(λ1−λ2)（边缘差加倍）",
    "结果": rows_A,
    "N→∞ 外推（1/N² 拟合最后 4 点）": None,  # 下面填
}
R["condition_B_ratio_square"] = {
    "条件": "λ̃2/λ̃1 = (λ2/λ1)²（比值偏离加倍）",
    "结果": rows_B,
}
R["perturbative_vs_exact"] = {
    "二阶微扰预测 vs 精确 A": rows_pert,
    "读法": "若大 N 下差% → 0，则二阶微扰渐近精确、文档 c 是极限；若差% 稳定非零，则精确极限 ≠ 文档值",
}

# N→∞ 外推：c(N) = c_∞ + a/N² 拟合最后 4 个点
xs = np.array([1.0 / (N + 1)**2 for N in N_list[-4:]])
ysA = np.array([r["c = t_p(N+1)²"] for r in rows_A[-4:]])
ysB = np.array([r["c = t_p(N+1)²"] for r in rows_B[-4:]])
coefA = np.polyfit(xs, ysA, 1)
coefB = np.polyfit(xs, ysB, 1)
R["extrapolation"] = {
    "口径 A 外推 c_∞": round(float(coefA[1]), 6),
    "口径 B 外推 c_∞": round(float(coefB[1]), 6),
    "口径 A 斜率（c 的 1/N² 系数）": round(float(coefA[0]), 4),
    "口径 B 斜率（c 的 1/N² 系数）": round(float(coefB[0]), 4),
    "对比二阶目标": round(c_target_pert, 6),
    "对比 8π": round(c_8pi, 6),
}

report(R, "exp_dd_scale_key_nonperturbative")
