"""
交叉验证 · 独立重算关键公式（2026-12-19）

按 AGENTS.md「符号验证 ≠ 独立验证」原则，不套笔记/脚本的公式，从定义直接重算，
检查「从 D 到 R」线的关键公式是否数学上正确（而非仅仅笔记↔代码自洽）。

重点独立验证：
(1) 迹态唯一：τ(xy)=τ(yx) ⟹ 解空间 1 维（独立重推约束）。
(2) [log ρ, σ_x] = ln(λ₁/λ₂)·i·σ_y（独立重算对易子）。
(3) J = iσ_y = −T_xT_y（独立重算）。
(4) ⚠️ 精确因子：∂_θ n = [iσ_z/2, n] 与 [log ρ, n] 的关系——笔记写「∂_λ n = (1/λ)[log ρ,n]」，
    独立重算检查这个等式是否精确（怀疑有 i/ln(λ₁/λ₂) 因子）。
"""
import sympy as sp
from experiments._common import report

R = {}

sx = sp.Matrix([[0, 1], [1, 0]])
sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
sz = sp.Matrix([[1, 0], [0, -1]])


# ============================================================
# (1) 迹态唯一：独立重推
# ============================================================
# τ 由 t_{ij}=τ(E_ij) 参数化，迹性质 τ(E_ij E_kl)=τ(E_kl E_ij)
# E_ij E_kl = δ_jk E_il，E_kl E_ij = δ_li E_kj
# ⟹ δ_jk t_il = δ_li t_kj
# 取 k=j, l=i (i≠j)：δ_jj t_ii = δ_ii t_jj ⟹ t_ii = t_jj（对角相等）
# 取 k=j, l=l (l≠i)：δ_jj t_il = δ_li t_jj = 0 ⟹ t_il = 0（非对角为零）
R["(1)_trace_unique_independent"] = {
    "constraint": "δ_jk t_il = δ_li t_kj",
    "diagonal_equal": "k=j,l=i ⟹ t_ii=t_jj（对角全相等）",
    "offdiag_zero": "k=j,l≠i ⟹ t_il=0（非对角全零）",
    "solution_dim": "1 维（唯一 up to 标量 τ(1)=1 ⟹ c=1/N）",
    "conclusion": "独立重推与脚本一致：迹态唯一 = 标准迹 τ(x)=tr(x)/N ✅",
}


# ============================================================
# (2) [log ρ, σ_x] = ln(λ₁/λ₂)·i·σ_y：独立重算
# ============================================================
lam1, lam2 = sp.symbols("lambda1 lambda2", positive=True)
log_rho = sp.Matrix([[sp.log(lam1), 0], [0, sp.log(lam2)]])
comm_x = sp.simplify(log_rho @ sx - sx @ log_rho)
# 期望：ln(λ₁/λ₂)·i·σ_y = ln(λ₁/λ₂)·[[0,1],[-1,0]]
expected = sp.Matrix([[0, sp.log(lam1 / lam2)], [-sp.log(lam1 / lam2), 0]])
R["(2)_comm_log_rho_sigma_x"] = {
    "computed": str(comm_x),
    "expected": str(expected),
    "assert": bool(sp.simplify(comm_x - expected) == sp.zeros(2)),
    "conclusion": "独立重算与脚本一致：[log ρ, σ_x] = ln(λ₁/λ₂)·i·σ_y ✅",
}


# ============================================================
# (3) J = iσ_y = −T_xT_y：独立重算
# ============================================================
J = sp.Matrix([[0, 1], [-1, 0]])
Tx = sx  # σ_x
Ty = sz  # σ_z
TxTy = sp.simplify(Tx @ Ty)
R["(3)_J_identity"] = {
    "J_equals_i_sigma_y": bool(sp.simplify(J - sp.I * sy) == sp.zeros(2)),
    "TxTy": str(TxTy),
    "minus_TxTy": str(sp.simplify(-TxTy)),
    "J_equals_minus_TxTy": bool(sp.simplify(J - (-TxTy)) == sp.zeros(2)),
    "conclusion": "独立重算与脚本一致：J = iσ_y = −T_xT_y ✅",
}


# ============================================================
# (4) ⚠️ 精确因子检查：∂_θ n = [iσ_z/2, n] vs [log ρ, n]
# ============================================================
# n(θ) = e^{iθσ_z/2} n_0·σ e^{−iθσ_z/2}，θ = ln(λ/λ₀)
theta = sp.symbols("theta", real=True)
nx, ny, nz = sp.symbols("n_x n_y n_z", real=True)
n0 = nx * sx + ny * sy + nz * sz
Rz = sp.cos(theta / 2) * sp.eye(2) + sp.I * sp.sin(theta / 2) * sz
n = sp.simplify(Rz @ n0 @ Rz.conjugate().T)

# ∂_θ n（直接求导）
partial_theta_n = sp.simplify(sp.diff(n, theta))
# [iσ_z/2, n]（旋转生成元）
gen = sp.simplify(sp.I / 2 * (sz @ n - n @ sz))

# 关键：log ρ 的 traceless 部分 = (ln(λ₁/λ₂)/2) σ_z
# 所以 [log ρ, n] = (ln(λ₁/λ₂)/2)[σ_z, n]
# 而 [σ_z, n] = (2/i)·∂_θ n = −2i·∂_θ n（因为 ∂_θ n = [iσ_z/2, n]）
# 所以 [log ρ, n] = −i·ln(λ₁/λ₂)·∂_θ n
# ⟹ ∂_θ n = (i/ln(λ₁/λ₂))·[log ρ, n]
# ⟹ ∂_λ n = ∂_θ n·(1/λ) = (i/(λ·ln(λ₁/λ₂)))·[log ρ, n]

R["(4)_exact_factor_check"] = {
    "partial_theta_n": str(partial_theta_n),
    "generator_i_sigma_z_over_2": str(gen),
    "assert_partial_theta_eq_generator": bool(sp.simplify(partial_theta_n - gen) == sp.zeros(2)),
    "sigma_z_commutator": "[σ_z, n] = (2/i)·∂_θ n = −2i·∂_θ n",
    "log_rho_traceless": "log ρ 的 traceless 部分 = (ln(λ₁/λ₂)/2)·σ_z",
    "log_rho_comm": "[log ρ, n] = (ln(λ₁/λ₂)/2)[σ_z, n] = −i·ln(λ₁/λ₂)·∂_θ n",
    "exact_relation": "∂_λ n = (i/(λ·ln(λ₁/λ₂)))·[log ρ, n]（精确因子含 i 和 ln，非简单的 1/λ）",
    "note_impression": "笔记/脚本写「∂_λ n = (1/λ)[log ρ, n]」是【定性正确（比例关系），定量因子不精确】——"
                       "精确因子是 i/(λ·ln(λ₁/λ₂))，笔记漏了 i/ln(λ₁/λ₂) 这一部分",
}


# ============================================================
# 结论
# ============================================================
R["crosscheck_conclusion"] = {
    "verified": "(1) 迹态唯一、(2) [log ρ,σ_x]、(3) J=iσ_y=−T_xT_y —— 独立重算全部与脚本一致 ✅",
    "found_imprecision": "(4) 「∂_λ n = (1/λ)[log ρ,n]」—— 定性对（径向梯度 ∝ 模流对易子），"
                          "但定量因子不精确：正确是 ∂_λ n = (i/(λ·ln(λ₁/λ₂)))·[log ρ, n]",
    "impact": "核心结论「观察者-系统耦合（径向梯度）= 模流」的【定性】不受影响（比例关系成立）；"
              "但【定量】等式需修正因子——这是「符号验证自洽但公式本身不精确」的一例（AGENTS.md 教训）",
    "fix_needed": "笔记五·九/五·八/五·七 的「∂_λ n = (1/λ)[log ρ,n]」应改为「∂_λ n ∝ (1/λ)[log ρ,n]（比例，精确因子 i/ln(λ₁/λ₂)）」",
}

report(R, "exp_crosscheck_derivations")
