"""
五环·环二交叉验证：E 由 ρ 生成的结构等式（Takesaki 条件）

环二陈述：E 是 ρ 的「什么函数」。Takesaki 定理把「与 σ^ρ 对易」提升为 ρ-保 CE
存在的充要条件；本脚本验证五环需要的最小事实集：
  (1) σ^ρ-不变性：ρ 对角（附属切割 MASA）⟹ σ_t(E_ij) = (λ_i/λ_j)^{it} E_ij ∈ M_N
  (2) Takesaki 条件：E∘σ_t = σ_t∘E（OQG 定理 C 的有限维版本，E = id ⊗ τ₁）
  (3) 诚实非唯一性：任意对角谱 {λ'} 都满足 (1)(2) ⟹ Takesaki 条件本身不选切割；
      切割由量子化链（Δ_N=0 ⟹ Chebyshev 零点，1.12 定理）给出，五环不声称唯一性
  (4) 量子化截断复验：Chebyshev 递推 Δ_N(δ)=0 ⟹ δ_N = 2cos(π/(N+1))，Δ_{N-1}=1

Lean-ready 命题（前提→结论）：
  P1: ρ = Σ_k c_k P_k 对角（附属切割 MASA，c_k ∈ ℝ⁺，谱值 λ_k = 1/c_k 型）
  P2: E = id ⊗ τ₁，τ₁ 归一化迹，M_N ⊂ M_N ⊗ M_m
  C1: σ_t(E_ij) = (λ_i/λ_j)^{it} E_ij ∈ M_N（模流保 M_N）
  C2: E(σ_t(x)) = σ_t(E(x)) ∀x ∈ M_N ⊗ M_m
  C3: 非唯一性——C1,C2 对任意对角谱成立（切割选择不在五环内，属 1.12 量子化）
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ------------------------------------------------------------------
# (1) σ^ρ-不变性：ρ^{it} E_ij ρ^{-it} = (λ_i/λ_j)^{it} E_ij
# ------------------------------------------------------------------
N = 3
lam = np.array([0.7, 1.3, 2.1])          # 任意正谱（不依赖 Chebyshev，验证普遍性）
t = 0.73

def E(i, j, n=N):
    M = np.zeros((n, n), dtype=complex)
    M[i, j] = 1.0
    return M

rhot = np.diag(lam ** (1j * t))
maxerr = 0.0
for i in range(N):
    for j in range(N):
        if i == j:
            continue
        lhs = rhot @ E(i, j) @ rhot.conj()
        rhs = (lam[i] / lam[j]) ** (1j * t) * E(i, j)
        maxerr = max(maxerr, np.abs(lhs - rhs).max())
R["sigma_invariance"] = {
    "claim": "σ_t(E_ij) = ρ^{it} E_ij ρ^{-it} = (λ_i/λ_j)^{it} E_ij",
    "max_err": float(maxerr),
    "assert": bool(maxerr < 1e-12),
    "note": "E_ij 映到自己的相位倍 ⟹ M_N 在模流下整体不变（σ^ρ-不变）",
}

# 符号版：(λ_i/λ_j)^{it} == exp(it·ln(λ_i/λ_j))
li, lj, tt = sp.symbols("lambda_i lambda_j t", positive=True)
R["symbolic_phase"] = {
    "assert_equal": sp.simplify((li / lj) ** (sp.I * tt) - sp.exp(sp.I * tt * (sp.log(li) - sp.log(lj)))) == 0,
}

# ------------------------------------------------------------------
# (2) Takesaki 条件：E∘σ_t = σ_t∘E，E = id ⊗ τ₁，R = M_N ⊗ M_m 有限维替身
# ------------------------------------------------------------------
m = 4
rng = np.random.default_rng(1)
A = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
B = rng.standard_normal((m, m)) + 1j * rng.standard_normal((m, m))
X = np.kron(A, B)

def partial_trace(X, k):
    mm = X.shape[0] // k
    Y = np.zeros((mm, mm), dtype=complex)
    for a in range(mm):
        for b in range(mm):
            Y[a, b] = np.sum(X[a * k:(a + 1) * k, b * k:(b + 1) * k][np.arange(k), np.arange(k)])
    return Y / k

def E_full(X):
    return np.kron(partial_trace(X, m), np.eye(m))

rho_flow = np.kron(np.diag(lam ** (1j * t)), np.eye(m))   # σ_t 只作用切割因子
sigmaX = rho_flow @ X @ rho_flow.conj()
lhs = E_full(sigmaX)
rhs = rho_flow @ E_full(X) @ rho_flow.conj()
R["takesaki_condition"] = {
    "claim": "E(σ_t(x)) = σ_t(E(x))",
    "err": float(np.abs(lhs - rhs).max()),
    "assert": bool(float(np.abs(lhs - rhs).max()) < 1e-12),
    "note": "OQG 定理 C 的有限维版本；ρ 附属切割 MASA 时成立",
}

# ------------------------------------------------------------------
# (3) 诚实非唯一性：任意对角谱都过 (1)(2)
# ------------------------------------------------------------------
lam2 = np.array([0.35, 0.9, 2.6])
rho2t = np.diag(lam2 ** (1j * t))
err1 = 0.0
for i in range(N):
    for j in range(N):
        if i == j:
            continue
        err1 = max(err1, np.abs((rho2t @ E(i, j) @ rho2t.conj()) - (lam2[i] / lam2[j]) ** (1j * t) * E(i, j)).max())
rho2_flow = np.kron(rho2t, np.eye(m))
err2 = np.abs(E_full(rho2_flow @ X @ rho2_flow.conj()) - rho2_flow @ E_full(X) @ rho2_flow.conj()).max()
R["honest_non_uniqueness"] = {
    "other_spectrum_sigma_err": float(err1),
    "other_spectrum_takesaki_err": float(err2),
    "assert_both_pass": bool(err1 < 1e-12 and err2 < 1e-12),
    "conclusion": "Takesaki 条件对任意对角谱成立——它约束「E 与模流对易」，不选「哪个切割」。切割选择 = 量子化链（Δ_N=0 ⟹ Chebyshev，1.12 定理），五环不声称唯一性。",
}

# ------------------------------------------------------------------
# (4) 量子化截断复验：Δ_n 递推、Δ_N(δ)=0 ⟹ δ_N = 2cos(π/(N+1))
# ------------------------------------------------------------------
d = sp.symbols("delta")
res = {}
for n in [3, 4, 5, 6]:
    Dn = [1, d]
    for k in range(2, n + 1):
        Dn.append(sp.expand(d * Dn[-1] - Dn[-2]))
    sols = sp.solve(Dn[n], d)
    target = [2 * sp.cos(sp.pi * k / (n + 1)) for k in range(1, n + 1)]
    res[f"N={n}"] = {
        "Delta_N_poly": sp.srepr(Dn[n]),
        "roots_numeric": sorted([complex(s.evalf()) for s in sols], key=lambda z: (z.real, z.imag)),
        "expect_2cos_numeric": sorted([complex(t.evalf()) for t in target], key=lambda z: (z.real, z.imag)),
        "match": all(
            abs(a - b) < 1e-9
            for a, b in zip(
                sorted([complex(s.evalf()) for s in sols], key=lambda z: (z.real, z.imag)),
                sorted([complex(t.evalf()) for t in target], key=lambda z: (z.real, z.imag)),
            )
        ),
    }
R["chebyshev_quantization"] = res

R["honest_conclusion"] = {
    "坐实": "σ^ρ-不变 + Takesaki 条件（E∘σ_t=σ_t∘E）+ 量子化截断 Δ_N=0 ⟹ Chebyshev，三个事实各自程序/符号坐实",
    "非唯一性（诚实）": "Takesaki 条件不选切割；环二的完整结构等式 = 「E = 保迹 CE onto Chebyshev 截断谱代数」，其切割唯一性由 1.12 量子化定理承担，五环只承担「给定有限维切割，切割必是 M_N」",
    "Lean-ready": "P1,P2 ⟹ C1,C2 已显式；C3 非唯一性作为命题标注，不进入闭合定理",
}
report(R, "exp_fiverings_ring2_takesaki")
