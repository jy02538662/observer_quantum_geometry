# -*- coding: utf-8 -*-
"""
燃料 5：F(γ=2, Chebyshev) = 3.477 的闭式识别（2026-12-29，只做结构判定，不拟合）

对象：F = c*/π² = 34.3139/π² ≈ 3.477（c* 精确层值，1.32-5 §三/四）。
已知：2√3 = 3.4641 差 0.36%（无结构背书，盯数档）。
燃料 5 的判据（王超定）：**F 是不是某个已知结构函数的精确值**（SU(2)_k 量子维度 /
Chebyshev 系数 / π·黄金比组合 / c* 解析外推等）——找到 ≥10 位一致才算结构候选，
找不到先封存，不继续用数值凑。
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from experiments._common import report

R = {}

# ---------- 高精度重算 c*（口径 A，scipy 三对角 + Richardson） ----------
def edge_gap_doubled_c(N):
    """c(N) = t_p·N²，t_p 为谱匹配条件（边缘间隙加倍）的解。"""
    lam = np.array([2 * np.cos(i * np.pi / (N + 1)) for i in range(1, N + 1)])  # 降序
    d0 = lam[0] - lam[1]
    offd = np.ones(N - 1)

    def gap(tp):
        e = eigh_tridiagonal(lam, tp * offd, eigvals_only=True)
        return e[-1] - e[-2]

    lo, hi = 0.0, 1.0
    while gap(hi) < 2 * d0:
        hi *= 2.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if gap(mid) < 2 * d0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi) * (N + 1) ** 2   # 笔记口径：t_p·(N+1)²（文档公式同口径）

Ns = [128, 256, 512, 1024]
cs = [edge_gap_doubled_c(N) for N in Ns]
# Richardson: c(N) = c∞ + a/N² + b/N⁴（最小二乘）
A = np.array([[1.0, 1.0 / N ** 2, 1.0 / N ** 4] for N in Ns])
coef, *_ = np.linalg.lstsq(A, np.array(cs), rcond=None)
c_inf = coef[0]
F = c_inf / np.pi ** 2

R["F_high_precision"] = {
    "N 扫描 c(N)": {str(N): round(float(c), 6) for N, c in zip(Ns, cs)},
    "Richardson c∞": round(float(c_inf), 8),
    "F = c∞/π²": "%.10f" % F,
    "2√3 = 3.464101615": "差 %.4f%%" % (100 * (F - 2 * np.sqrt(3)) / F),
}

# ---------- 闭式识别：PSLQ 小系数整数关系 ----------
import mpmath as mp
mp.mp.dps = 40
F_mp = mp.mpf(F)
pool = [1, mp.pi, mp.pi ** 2, mp.sqrt(2), mp.sqrt(3), mp.sqrt(5), mp.sqrt(7),
        mp.log(2), mp.log(3), mp.phi, mp.e, mp.zeta(3), 1 / mp.pi]
names = ["1", "π", "π²", "√2", "√3", "√5", "√7", "ln2", "ln3", "φ", "e", "ζ(3)", "1/π"]

pslq_find = []
for maxcoeff in (10, 50, 200):
    try:
        rel = mp.pslq([F_mp] + pool, maxcoeff=maxcoeff, maxsteps=400)
        if rel is not None and int(rel[0]) != 0:   # F 的系数必须非零才算 F 的关系
            expr = " + ".join(f"{int(c)}·{n}" for c, n in zip(rel[1:], names) if c != 0)
            pslq_find.append({
                "maxcoeff": maxcoeff,
                "关系": f"F ≈ −({expr}) / {int(rel[0])}" if int(rel[0]) != 1 else f"F ≈ −({expr})",
                "系数向量": [int(c) for c in rel],
            })
    except Exception as ex:
        pslq_find.append({"maxcoeff": maxcoeff, "错误": str(ex)})
R["PSLQ_search"] = {
    "池": names,
    "结果": pslq_find if pslq_find else "无任何 maxcoeff≤200 的整数关系——F 不是小系数组合",
    "注": "此前 PSLQ 找到的 1+√5−2φ=0 是池内冗余（F 系数=0），已排除——不是 F 的关系",
}

# ---------- 候选表（诚实：差 ≥ 10 位一致才算） ----------
cands = {
    "2√3": 2 * np.sqrt(3),
    "π + 1/3": np.pi + 1 / 3,
    "√(7√3)": np.sqrt(7 * np.sqrt(3)),
    "2π/√3": 2 * np.pi / np.sqrt(3),
    "√(4π)": np.sqrt(4 * np.pi),
    "π√(5/4)": np.pi * np.sqrt(5 / 4),
    "7/2": 3.5,
    "e + 1/2": np.e + 0.5,
    "φ + 1": (1 + np.sqrt(5)) / 2 + 1,  # 2.618
    "ln(32.36)": np.log(32.36),
}
rows = []
for name, v in cands.items():
    if v is None:
        continue
    rel = abs(F - v) / F * 100
    rows.append({"候选": name, "值": round(float(v), 7), "与 F 差(%)": round(float(rel), 4)})
R["candidate_table"] = {
    "读法": "差 ≥10 位一致（<1e-8）才算结构候选；0.01%~0.4% 级全是盯数档",
    "对照": rows,
}

# ---------- 裁决 ----------
match = None
if pslq_find:
    match = "PSLQ 命中（见上）——若系数小且对象是框架已有常数，记结构候选待验"
else:
    match = "无闭式：F 不是小系数常数组的整数组合；候选表无一 ≤1e-8 一致 ⟹ 封存（盯数档保持，不升级）"
R["verdict"] = {
    "判据（算前写死）": "F 是已知结构函数的精确值（≥10 位）→ 结构候选；找不到 → 封存",
    "结果": match,
    "升级路径不变": "F(γ) 的解析推导 = 三对角矩阵渐近理论（1.32-5 §十 下一步①，硬解析，非本燃料范围）",
}

report(R, "exp_flavor_F_fingerprint")
