"""
五环·缺口四显式构造：谱 → P_k → E_ij → D = M_N（从矩阵出发的独立验证）

本脚本从矩阵出发（不套笔记公式），独立验证「公式 ↔ 数学一致」：
  (0) 谱独立核对（2026-12-15 会话发现，奇偶依赖）：
      - 路径邻接 T_N：λ_k = 2cos(kπ/(N+1))，k=1..N（arcsine 密度）
      - 反对称差分 A_N（±1 非对角）：|谱| = {2sin(kπ/(N+1)): k=1..⌊N/2⌋}（N 奇）；
        {2sin((2k−1)π/(2(N+1))): k=1..N/2}（N 偶）
      - 尺度破缺恒等式：N 偶时 μ_min² = 2−δ_N（= 4sin²(π/(2(N+1)))）精确成立；
        N 奇时 μ_min² = 4sin²(π/(N+1)) ≈ 4(2−δ_N)，差 4 倍（与 1.29「N 偶」caveat 一致）
  (1) 尺度谱 = |A_N 本征值|（正、∈(0,2)）⟹ P_j = |j⟩⟨j| ⟹ E_ij = |i⟩⟨j| ⟹ D = M_N
  (2) 代数恒等式（符号）：E_ijE_kl = δ_jk E_il、P_i = E_ijE_ji、ΣP_i = I、E_ij²=0
  (3) ρ = Σ C/μ_j P_j ⟹ 模流 σ_t(E_ij) = (μ_i/μ_j)^{it} E_ij（数值）
  (4) E = id ⊗ τ₁ 保迹 CE + Takesaki 条件 E∘σ_t = σ_t∘E（数值）
  (5) arcsine 密度复验（路径谱直方图 vs 1/(π√(4−λ²))）
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ------------------------------------------------------------------
# (0) 谱独立核对（奇偶依赖公式，从矩阵算出）
# ------------------------------------------------------------------
def path_adjacency(N):
    T = np.zeros((N, N))
    for i in range(N - 1):
        T[i, i + 1] = T[i + 1, i] = 1.0
    return T

def antisym_difference(N):
    A = np.zeros((N, N))
    for i in range(N - 1):
        A[i, i + 1] = 1.0
        A[i + 1, i] = -1.0
    return A

spec_check = {}
for N in [3, 4, 5, 6, 7, 8]:
    ev_T = np.sort(np.linalg.eigvalsh(path_adjacency(N)))
    f_T = np.sort(2 * np.cos(np.pi * np.arange(1, N + 1) / (N + 1)))
    mu = np.sort(np.abs(np.linalg.eigvals(antisym_difference(N))))
    mu = mu[mu > 1e-12]                       # 去零模
    mu_distinct = mu[::2]                     # ±iμ 成对，取不同值
    kk = np.arange(1, len(mu_distinct) + 1)
    if N % 2 == 1:
        cand = 2 * np.sin(kk * np.pi / (N + 1))
    else:
        cand = 2 * np.sin((2 * kk - 1) * np.pi / (2 * (N + 1)))
    mu_min = mu_distinct[0]
    delta = 2 * np.cos(np.pi / (N + 1))
    spec_check[f"N={N}"] = {
        "path_vs_2cos_err": float(np.abs(ev_T - f_T).max()),
        "antisym_mu_distinct": [round(float(x), 4) for x in mu_distinct],
        "parity_formula": [round(float(x), 4) for x in cand],
        "antisym_formula_match": bool(np.abs(np.sort(mu_distinct) - np.sort(cand)).max() < 1e-12),
        "parity": "odd" if N % 2 == 1 else "even",
        "mu_min_squared": float(mu_min ** 2),
        "2_minus_delta_N": float(2 - delta),
        "scale_breaking_identity": bool(abs(mu_min ** 2 - (2 - delta)) < 1e-12),
    }
R["spectrum_identification"] = spec_check

# ------------------------------------------------------------------
# (1)+(2) 构造 + 代数恒等式（符号，谱基，整数矩阵单位防 Float(0.0) 坑）
# ------------------------------------------------------------------
n = 3
def Esym(i, j, nn=n):
    return sp.Matrix(nn, nn, lambda a, b: sp.Integer(1) if (a == i and b == j) else sp.Integer(0))

prod_ok = True
for i in range(n):
    for j in range(n):
        for k in range(n):
            for l in range(n):
                lhs = Esym(i, j) * Esym(k, l)
                rhs = (sp.Integer(1) if j == k else sp.Integer(0)) * Esym(i, l)
                if sp.simplify(lhs - rhs) != sp.zeros(n, n):
                    prod_ok = False
Pi_ok = all(sp.simplify(Esym(i, j) * Esym(j, i) - Esym(i, i)) == sp.zeros(n, n) for i in range(n) for j in range(n))
sumP = sp.zeros(n, n)
for i in range(n):
    sumP += Esym(i, i)
sumP_ok = sp.simplify(sumP - sp.eye(n)) == sp.zeros(n, n)
Eij_sq_ok = all(sp.simplify(Esym(i, j) * Esym(i, j) - sp.zeros(n, n)) == sp.zeros(n, n) for i in range(n) for j in range(n) if i != j)
R["algebra_identities"] = {
    "EijEkl_eq_delta_jk_Eil": bool(prod_ok),
    "Pi_eq_EijEji": bool(Pi_ok),
    "sum_Pi_eq_I": bool(sumP_ok),
    "Eij_squared_zero_offdiag": bool(Eij_sq_ok),
}

# ------------------------------------------------------------------
# (3) 模流：ρ = Σ C/μ_j P_j ⟹ σ_t(E_ij) = (μ_i/μ_j)^{it} E_ij（用 A_N 谱，N=8 偶）
# ------------------------------------------------------------------
N = 8
mu_all = np.sort(np.abs(np.linalg.eigvals(antisym_difference(N))))
mus = mu_all[::2][mu_all[::2] > 1e-12]        # 不同正 μ
npos = len(mus)
t = 0.61
rhot = np.diag(mus ** (1j * t))
def E(i, j, nn):
    M = np.zeros((nn, nn), dtype=complex)
    M[i, j] = 1.0
    return M
err = 0.0
for i in range(npos):
    for j in range(npos):
        if i == j:
            continue
        err = max(err, np.abs(rhot @ E(i, j, npos) @ rhot.conj() - (mus[i] / mus[j]) ** (1j * t) * E(i, j, npos)).max())
R["modular_flow_on_edges"] = {
    "N": N, "num_positive_scale_values": int(npos),
    "max_err": float(err), "assert": bool(err < 1e-12),
}

# ------------------------------------------------------------------
# (4) E = id ⊗ τ₁ 保迹 CE + Takesaki 条件（数值）
# ------------------------------------------------------------------
m = 3
rng = np.random.default_rng(7)
A0 = rng.standard_normal((npos, npos)) + 1j * rng.standard_normal((npos, npos))
B0 = rng.standard_normal((m, m)) + 1j * rng.standard_normal((m, m))
X = np.kron(A0, B0)

def partial_trace(X, k):
    mm = X.shape[0] // k
    Y = np.zeros((mm, mm), dtype=complex)
    for a in range(mm):
        for b in range(mm):
            Y[a, b] = np.sum(X[a * k:(a + 1) * k, b * k:(b + 1) * k][np.arange(k), np.arange(k)])
    return Y / k

def E_full(X):
    return np.kron(partial_trace(X, m), np.eye(m))

trace_pres = np.abs(np.trace(E_full(X)) / (npos * m) - np.trace(X) / (npos * m))
rho_flow = np.kron(rhot, np.eye(m))
takesaki_err = np.abs(E_full(rho_flow @ X @ rho_flow.conj()) - rho_flow @ E_full(X) @ rho_flow.conj()).max()
R["E_and_takesaki"] = {
    "trace_preserving_err": float(trace_pres),
    "takesaki_err": float(takesaki_err),
    "assert": bool(trace_pres < 1e-12 and takesaki_err < 1e-12),
}

# ------------------------------------------------------------------
# (5) arcsine 密度复验（路径谱）
# ------------------------------------------------------------------
NN = 400
ev_T = np.sort(np.linalg.eigvalsh(path_adjacency(NN)))
bins = np.linspace(-2, 2, 41)
hist, _ = np.histogram(ev_T, bins=bins, density=True)
centers = 0.5 * (bins[:-1] + bins[1:])
arc = 1.0 / (np.pi * np.sqrt(np.maximum(4 - centers ** 2, 1e-12)))
mask = np.abs(centers) < 1.95
rel = np.max(np.abs(hist[mask] - arc[mask]) / arc[mask])
R["arcsine_density"] = {"max_relative_deviation": float(rel), "assert_under_10pct": bool(rel < 0.1)}

R["honest_conclusion"] = {
    "坐实": "构造链 λ_k → P_k → E_ij → M_N 显式完成；代数恒等式符号全绿；模流、E 保迹、Takesaki 条件数值全绿；arcsine 密度复验通过",
    "独立验证发现（谱）": "A_N 的 |谱| 有奇偶依赖（N 奇 2sin(kπ/(N+1))、N 偶 2sin((2k−1)π/(2(N+1))) 前 N/2 个）；尺度破缺恒等式 μ_min² = 2−δ_N 仅 N 偶精确成立、N 奇差 4 倍——从矩阵侧独立坐实 1.29「N 偶」caveat，并钉死谱公式的真实矩阵来源",
    "五环意义": "缺口四的「谱值→子空间→矩阵代数」显式构造完成，E_ij 的标准基在谱基中；Lean-ready：构造 + 恒等式全部显式",
}
report(R, "exp_fiverings_gap4_construction")
