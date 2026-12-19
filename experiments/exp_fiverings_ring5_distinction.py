"""
五环·环五交叉验证：单块 vs 直和（先坐实我第一稿的洞，再验证修正咬合点）

第一稿咬合点：「无外部 ⟹ 中心投影只能是 ρ 的函数（尺度标记）⟹ 排除 ⊕M_{n_k}」。
洞：若块 = 尺度分箱，块标签 Z = 1_{λ<λ*}(ρ) 就是 ρ 的函数（在 MASA 内）⟹
「中心 ⊆ MASA(ρ)」排除不了直和。本脚本先坐实这个洞，再验证修正后的咬合点：

修正咬合点：区分完备性——「尺度上可区分的 λ_i ≠ λ_j 必须有对应边 E_ij ∈ D」
  (a) 代数事实：span{P_i : i} ∪ {E_ij : i≠j} = M_N（全矩阵代数）
  (b) 块对角 D = ⊕M_{n_k}：λ_i ≠ λ_j 可区分但跨块 E_ij ∉ D ——「可区分却不可操作」
  (c) M_N 中心平凡（与所有 E_ij 对易 ⟹ 标量）
  (d) 洞坐实：块标签 Z = f(ρ)（尺度阶梯函数）⟹ 第一稿判据太弱

Lean-ready：
  P1: ∀i≠j: λ_i ≠ λ_j（尺度可区分）
  P2: 区分完备性公理：∀i≠j: E_ij ∈ D（观察=有向区分，尺度轴版本）
  C: D = M_N（P2 ⟹ D ⊇ span{P_i,E_ij} = M_N；D ⊆ M_N 子代数 ⟹ 相等）
  反例排除：块对角 D 违反 P2（缺跨块 E_ij）⟹ 非 M_N
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

N = 4
def E(i, j, n=N):
    M = np.zeros((n, n))
    M[i, j] = 1.0
    return M

# ------------------------------------------------------------------
# (d) 洞坐实：D = M_2 ⊕ M_2（块对角），块 = 尺度分箱，块标签 = ρ 的函数
# ------------------------------------------------------------------
lam = np.array([0.5, 0.8, 1.5, 1.9])   # 尺度值：前两块在 1 下、后两块在 1 上
Z = np.diag([1.0, 1.0, 0.0, 0.0])      # 块标签（中心投影）
f_rho = np.diag((lam < 1.0).astype(float))
R["hole_confirmed"] = {
    "block_label_Z": Z.tolist(),
    "f_of_rho": f_rho.tolist(),
    "Z_equals_f_rho": bool(np.allclose(Z, f_rho)),
    "conclusion": "块标签 Z = 1_{λ<1}(ρ) ∈ MASA(ρ) ⟹ 第一稿判据「中心 ⊆ MASA(ρ)」排除不了直和——洞坐实，判据太弱",
}

# ------------------------------------------------------------------
# (b) 块对角缺跨块 E_ij：λ_1 ≠ λ_3 可区分，但 E_13 跨块
# ------------------------------------------------------------------
D_block = np.zeros((N, N))
for i in range(N):
    for j in range(N):
        if (i < 2 and j < 2) or (i >= 2 and j >= 2):
            D_block[i, j] = 1.0   # 块内全有（含对角），块间全缺
E13 = E(0, 2)
R["blockdiag_lacks_cross_edges"] = {
    "lambda_1": float(lam[0]), "lambda_3": float(lam[2]),
    "distinct_on_scale": bool(lam[0] != lam[2]),
    "E_13_nonzero_offdiag": float(np.abs(E13 - np.diag(np.diag(E13))).sum()),
    "E_13_absent_in_block_diag_D": bool(D_block[0, 2] == 0.0 and D_block[2, 0] == 0.0),
    "conclusion": "λ₁≠λ₃ 尺度可区分，但 E_13 ∉ D（跨块，块对角支撑为 0）——「可区分却不可操作」= 区分不完备",
}

# ------------------------------------------------------------------
# (a) 代数事实：span{P_i, E_ij} = M_N（符号，N=3）
# ------------------------------------------------------------------
n = 3
A = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"a_{i}{j}"))
basis = [E(i, j, n) for i in range(n) for j in range(n)]
coeff = [A[i, j] for i in range(n) for j in range(n)]
recon = sum(c * b for c, b in zip(coeff, basis))
R["span_fact"] = {
    "any_A_equals_sum_aij_Eij": bool(sp.simplify(A - sp.Matrix(recon)) == sp.zeros(n, n)),
    "meaning": "P_i = E_ii 与 E_ij(i≠j) 张成全部 N×N 矩阵 ⟹ 区分完备性 P2 ⟹ D ⊇ M_N",
}

# ------------------------------------------------------------------
# (c) M_N 中心平凡：与所有 E_ij(i≠j) 对易 ⟹ 对角 ⟹ 再与 E_ij 对易 ⟹ 标量
# ------------------------------------------------------------------
# 注意：矩阵单位必须用 sympy 整数矩阵（numpy 数组转 sympy 会给 Float(0.0)，
# sympy 里 Float(0.0) == 0 结构上为 False，导致误判——已踩坑修正）
def Esym(i, j, nn):
    return sp.Matrix(nn, nn, lambda a, b: sp.Integer(1) if (a == i and b == j) else sp.Integer(0))

X = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"x_{i}{j}"))
eqs = []
for i in range(n):
    for j in range(n):
        if i != j:
            comm = X @ Esym(i, j, n) - Esym(i, j, n) @ X
            eqs.extend(list(comm))
sols = sp.solve(eqs, [X[i, j] for i in range(n) for j in range(n)], dict=True)
if sols:
    s0 = sols[0]
    offdiag_zero = all(sp.simplify(s0.get(X[i, j], 0)) == 0 for i in range(n) for j in range(n) if i != j)
    diag = [sp.simplify(s0.get(X[i, i], sp.Symbol(f"x_{i}{i}"))) for i in range(n)]
    diag_equal = (sp.simplify(diag[0] - diag[1]) == 0) and (sp.simplify(diag[1] - diag[2]) == 0)
else:
    offdiag_zero, diag_equal, diag = False, False, []
R["center_trivial"] = {
    "commute_with_all_Eij_offdiag_zero": bool(offdiag_zero),
    "diagonal_entries": [sp.srepr(x) for x in diag],
    "diagonal_equal": bool(diag_equal),
    "assert_center_is_scalar": bool(offdiag_zero and diag_equal),
    "conclusion": "M_N 中心 = ℂ·I（因子）——直和 ⊕M_{n_k} 中心非平凡（块标签），区分完备性排除直和",
}

R["honest_conclusion"] = {
    "洞坐实": "「中心 ⊆ MASA(ρ)」排除不了直和（块=尺度分箱时块标签就是 ρ 的函数）——第一稿判据太弱，已弃用",
    "修正咬合点": "区分完备性：∀i≠j（尺度可区分）⟹ E_ij ∈ D。其代数内容 = span 事实（平凡），其物理内容 = 「观察=有向区分」公设在尺度轴上的翻译——与环三同档（公设翻译，非推导）",
    "Lean-ready": "P1,P2 ⟹ C 已显式；反例（块对角）违反 P2 已坐实",
}
report(R, "exp_fiverings_ring5_distinction")
