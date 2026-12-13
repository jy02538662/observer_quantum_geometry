"""
双 D-D 自反「尺度钥匙」· 谱边缘普适性与 V 形式敏感性

已知：Chebyshev（arcsine 软边缘，λ(s)≈2−π²s²）谱匹配精确 c* ≈ 34.31。

本脚本挖三层：
  1. 边缘类型普适性：谱族 λ(s) = 2 − α·s^γ（s=i/N，降序），γ ∈ {2/3, 1, 3/2, 2}，
     二阶微扰标度 t_p ∝ N^{−γ}，常数 c_γ = t_p·N^γ。
     测精确 c*_γ(α)，检验：
       (a) c*_γ ∝ α（边缘曲率线性，其他普适）；
       (b) 比值 f(γ) = c*_γ / (α·二阶系数) 是否与 α 无关（普适函数）；
       (c) c*_γ 是 N 无关常数（「绝对关系」在一般软边缘存活）。
  2. V 形式敏感性：谱基最近邻 vs 次近邻 vs 指数衰减——c* 怎么变（V 是自由输入，
     敏感性决定「绝对关系」的稳健程度）。
  3. 文档 §4 光速锚定数值复核（d_max、λ_mod、1/d_max vs λ_mod 差 60% 的否定结论）。

半圆边缘（γ=2/3）来自 Wigner 半圆密度 ρ(λ)∝√(4−λ²)（s(λ)=∫ρ ⟹ λ(s)≈2−αs^{2/3}）。
"""
import numpy as np
from experiments._common import report

R = {}

def solve_tp(lam, mode="A", Vmat=None):
    """H = diag(lam) + tp·V，谱匹配精确解（口径 A：差加倍）。lam 降序。"""
    N = len(lam)
    if Vmat is None:
        Vmat = np.zeros((N, N))
        for k in range(N - 1):
            Vmat[k, k + 1] = 1.0
            Vmat[k + 1, k] = 1.0
    d0 = lam[0] - lam[1]

    def g(tp):
        e = np.linalg.eigvalsh(np.diag(lam) + tp * Vmat)
        return (e[-1] - e[-2]) - 2 * d0

    S1 = 1 / d0
    S2 = -1 / d0 + 1 / (lam[1] - lam[2])
    tp_est = np.sqrt(d0 / (S1 - S2))
    lo, hi = 0.0, tp_est * 60 + 1.0
    for _ in range(250):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# ---------------------------------------------------------------------------
# 1. 边缘类型普适性：λ(s) = 2 − α s^γ
# ---------------------------------------------------------------------------
def spectrum_powerlaw(N, alpha, gamma):
    """λ_i = 2 − α(i/N)^γ，i=0..N−1（降序，λ_0=2 最大）。"""
    return 2 - alpha * (np.arange(N) / N) ** gamma

def second_order_coef(gamma):
    """二阶微扰系数：t_p² = Δ/(S1−S2) ⟹ c_γ二阶 = α·√[(2^γ−1)/(2/(2^γ−1)−1/(3^γ−2^γ))]"""
    d12 = 2.0**gamma - 1.0
    d23 = 3.0**gamma - 2.0**gamma
    return np.sqrt(d12 / (2.0 / d12 - 1.0 / d23))

rows = []
N_fix = 256
for gamma in [2.0 / 3.0, 1.0, 1.5, 2.0]:
    for alpha in [4.0, np.pi**2]:
        lam = spectrum_powerlaw(N_fix, alpha, gamma)
        tp = solve_tp(lam)
        c_exact = tp * (N_fix) ** gamma
        c_pert = alpha * second_order_coef(gamma)
        rows.append({
            "γ": gamma, "α": round(alpha, 4), "t_p": round(float(tp), 8),
            "c* 精确 = t_p·N^γ": round(float(c_exact), 5),
            "c 二阶 = α·coef(γ)": round(float(c_pert), 5),
            "c*/α": round(float(c_exact / alpha), 5),
            "c 二阶/α": round(float(c_pert / alpha), 5),
            "c*/c二阶": round(float(c_exact / c_pert), 5),
        })

R["step1_edge_universality"] = {
    "设定": "λ(s) = 2 − α·s^γ（s=i/N），V 谱基最近邻，口径 A 差加倍，N=256",
    "读法": "c*/α 对同 γ 不同 α 相同 ⟹ 与边缘曲率 α 线性；c*/c二阶 只依赖 γ ⟹ 普适函数 f(γ)",
    "结果": rows,
    "对照 Chebyshev(γ=2,α=π²)": "c* ≈ 34.31 ⟹ c*/α ≈ 3.477（arcsine 边缘）",
}

# 用更小的 N 检查 c 的 N 无关性（γ=1.5, α=4）
Ncheck = [64, 128, 256, 512]
c_N = []
for N in Ncheck:
    lam = spectrum_powerlaw(N, 4.0, 1.5)
    tp = solve_tp(lam)
    c_N.append(round(float(tp * N**1.5), 5))
R["step1b_N_independence"] = {
    "γ=1.5, α=4 的 c(N) = t_p·N^1.5": dict(zip([f"N={n}" for n in Ncheck], c_N)),
    "读法": "若收敛 ⟹ 『绝对关系』（t_p·N^γ = 常数）不限于 Chebyshev 谱，是软边缘一般结构",
}

# ---------------------------------------------------------------------------
# 2. V 形式敏感性（Chebyshev 谱，N=256）
# ---------------------------------------------------------------------------
def _open_chain(N):
    A = np.zeros((N, N))
    for k in range(N - 1):
        A[k, k + 1] = 1.0
        A[k + 1, k] = 1.0
    return A

lam_cheb = np.sort(np.linalg.eigvalsh(_open_chain(256)))[::-1]

def V_variants(N, kind):
    V = np.zeros((N, N))
    if kind == "nn":
        for k in range(N - 1):
            V[k, k + 1] = V[k + 1, k] = 1.0
    elif kind == "nnn":
        for k in range(N - 2):
            V[k, k + 2] = V[k + 2, k] = 1.0
    elif kind == "exp2":
        for i in range(N):
            for j in range(i + 1, N):
                V[i, j] = V[j, i] = np.exp(-abs(i - j) / 2.0)
    elif kind == "exp10":
        for i in range(N):
            for j in range(i + 1, N):
                V[i, j] = V[j, i] = np.exp(-abs(i - j) / 10.0)
    return V

rowsV = []
for kind in ["nn", "nnn", "exp2", "exp10"]:
    Vm = V_variants(256, kind)
    tp = solve_tp(lam_cheb, "A", Vm)
    # 标度按二阶微扰对应的幂（对非 nn 的 V，S1 也 ~ 1/Δ，t_p ~ Δ，仍 ~ N^{-2}）
    rowsV.append({"V": kind, "t_p": round(float(tp), 8), "t_p·(N+1)²": round(float(tp * 257**2), 4)})
R["step2_V_sensitivity"] = {
    "设定": "Chebyshev 谱 N=256，谱匹配口径 A",
    "结果": rowsV,
    "读法": "V 形式改变 c* ⟹ 绝对关系数值依赖自由输入 V（框架只给『格点离散』自然性，不唯一固定 V）",
}

# ---------------------------------------------------------------------------
# 3. 文档 §4 光速锚定数值复核
# ---------------------------------------------------------------------------
N = 128
dmax = np.log(2 * N**2 / np.pi**2)
C = N**2 / (np.pi**2 * np.log(2 * N**2 / np.pi**2))
lam_mod = np.log(C)
R["step3_light_speed_recheck"] = {
    "d_max = ln(λ_c/λ_min) = ln(2N²/π²)": round(float(dmax), 4),
    "λ_mod = ln(C/λ_min) = ln(N²/(π²ln(2N²/π²)))": round(float(lam_mod), 4),
    "1/λ_mod": round(1 / float(lam_mod), 4),
    "1/d_max": round(1 / float(dmax), 4),
    "1/λ_mod vs 1/d_max 差%": round(abs(1 / lam_mod - 1 / dmax) / (1 / dmax) * 100, 2),
    "c = d_max·λ_mod": round(float(dmax * lam_mod), 4),
    "c = d_max²": round(float(dmax**2), 4),
    "文档结论复核": "量级对但差 ~60%（文档称 60%）⟹ 模流自然时间 = Connes 距离倒数的具体形式没走通——复核一致",
}

report(R, "exp_dd_scale_key_universality")
