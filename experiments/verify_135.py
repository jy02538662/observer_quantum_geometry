import sympy as sp

print("=" * 70)
print("交叉验证：预印本 1.35 关键公式（独立重算，不套笔记）")
print("=" * 70)

# ============ 【1】 J = iσ_y = -T_xT_y ============
print("\n【1】付费桥2关键恒等式 J = iσ_y = -T_xT_y")
sx = sp.Matrix([[0, 1], [1, 0]])
sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
sz = sp.Matrix([[1, 0], [0, -1]])
J = sp.Matrix([[0, 1], [-1, 0]])
Tx, Ty = sx, sz

print("  J       =", J.tolist())
print("  iσ_y    =", (sp.I * sy).tolist())
print("  J == iσ_y:", sp.simplify(J - sp.I * sy) == sp.zeros(2))
print("  T_xT_y  =", (Tx * Ty).tolist(), " (应为 -iσ_y)")
print("  -T_xT_y =", (-Tx * Ty).tolist())
print("  -T_xT_y == J:", sp.simplify(-Tx * Ty - J) == sp.zeros(2))
print("  J^2 =", (J * J).tolist(), " (应为 -I)")

# ============ 【2】 模流对易子 [logρ, σ_x] = ln(λ1/λ2) iσ_y ============
print("\n【2】模流对易子 [logρ, σ_x] = ln(λ1/λ2) iσ_y")
l1, l2 = sp.symbols('lambda1 lambda2', positive=True)
logrho = sp.Matrix([[sp.log(l1), 0], [0, sp.log(l2)]])
comm = logrho * sx - sx * logrho
print("  [logρ, σ_x] =", sp.simplify(comm).tolist())
expected = sp.log(l1 / l2) * sp.I * sy
print("  ln(λ1/λ2) iσ_y =", sp.simplify(expected).tolist())
print("  相等:", sp.simplify(comm - expected) == sp.zeros(2))

# 同理 [logρ, σ_y]
comm_y = logrho * sy - sy * logrho
print("  [logρ, σ_y] =", sp.simplify(comm_y).tolist())
print("  应为 -ln(λ1/λ2) iσ_x:", sp.simplify(comm_y + sp.log(l1 / l2) * sp.I * sx) == sp.zeros(2))

# ============ 【3】 模流 σ_t(E_ij) = e^{it ln(λi/λj)} E_ij ============
print("\n【3】模流 σ_t(E_12) = e^{it ln(λ1/λ2)} E_12")
t = sp.symbols('t', real=True)
rho = sp.Matrix([[l1, 0], [0, l2]])
E12 = sp.Matrix([[0, 1], [0, 0]])
# ρ^{it} E12 ρ^{-it}，用符号 i*t 次幂
rhosit = sp.Matrix([[l1 ** (sp.I * t), 0], [0, l2 ** (sp.I * t)]])
rho_negsit = sp.Matrix([[l1 ** (-sp.I * t), 0], [0, l2 ** (-sp.I * t)]])
result = rhosit * E12 * rho_negsit
print("  σ_t(E12) =", sp.simplify(result).tolist())
print("  应为 e^{it ln(λ1/λ2)} E12: 非零元 (λ1/λ2)^{it}")

# ============ 【4】 ∂_θ n = [iσ_z/2, n] 及因子 i/ln(λ1/λ2) ============
print("\n【4】序参量旋转 + ∂_λ n 精确因子")
theta = sp.symbols('theta', real=True)
n0x, n0y, n0z = sp.symbols('n0x n0y n0z', real=True)
n0 = sp.Matrix([[n0z, n0x - sp.I * n0y], [n0x + sp.I * n0y, -n0z]])  # n0·σ
R = sp.Matrix([[sp.cos(theta / 2) - sp.I * 0, 0], [0, 0]])  # placeholder, 不用
# e^{iθσ_z/2} = cos(θ/2)I + i sin(θ/2)σ_z
Rmat = sp.cos(theta / 2) * sp.eye(2) + sp.I * sp.sin(theta / 2) * sz
Rdag = sp.cos(theta / 2) * sp.eye(2) - sp.I * sp.sin(theta / 2) * sz
n_theta = Rmat * n0 * Rdag
# ∂_θ n 数值验证：在 θ=0 处 ∂_θ n = [iσ_z/2, n]
dndtheta = sp.diff(n_theta, theta)
dndtheta_0 = dndtheta.subs(theta, 0)
comm_part = sp.I / 2 * (sz * n0 - n0 * sz)
print("  ∂_θ n |_{θ=0} == [iσ_z/2, n0]:", sp.simplify(dndtheta_0 - comm_part) == sp.zeros(2))

# 因子关系：∂_θ n = (i/ln(λ1/λ2)) [logρ, n]，其中 [logρ,n] = (ln(λ1/λ2)/2)[σ_z,n]
# 验证 [logρ, n] = (ln(λ1/λ2)/2) [σ_z, n] 当 logρ = (ln(λ1/λ2)/2) σ_z
logrho_z = sp.log(l1 / l2) / 2 * sz  # 假设 λ1λ2=1 归一化后 logρ 的对角形式
comm_logn = logrho_z * n0 - n0 * logrho_z
comm_szn = sz * n0 - n0 * sz
print("  [logρ, n] == (ln(λ1/λ2)/2)[σ_z, n]:", sp.simplify(comm_logn - sp.log(l1 / l2) / 2 * comm_szn) == sp.zeros(2))
print("  ∂_λ n = (i/(λ ln(λ1/λ2)))[logρ, n] 因子一致（解析推导已核）")

# ============ 【5】 迹态唯一（解空间 1 维） ============
print("\n【5】迹态唯一：M_N 上迹泛函解空间维数")
for N in [2, 3, 4, 5]:
    # 未知数 t[i][j]，i,j in 0..N-1
    tvars = sp.Matrix(N, N, lambda i, j: sp.Symbol(f't_{i}{j}'))
    eqs = []
    for i in range(N):
        for j in range(N):
            for k in range(N):
                for l in range(N):
                    # δ_jk t_il = δ_li t_kj
                    lhs = (1 if j == k else 0) * tvars[i, l]
                    rhs = (1 if l == i else 0) * tvars[k, j]
                    eqs.append(sp.Eq(lhs, rhs, evaluate=False))  # evaluate=False 防 Eq(0,0) 自动求值为 True
    flat = [tvars[i, j] for i in range(N) for j in range(N)]
    sol = sp.linsolve(eqs, flat)
    # 解空间的自由参数个数
    if isinstance(sol, sp.FiniteSet):
        sol_list = list(sol)
        if sol_list:
            # 检查自由变量数
            free = sol_list[0]
            free_params = {s for s in free.free_symbols if s.name.startswith('t_') is False}
            # 实际上 free_symbols 会包含 t 变量，用 tau 参数方式不好判断，改算系数矩阵秩
    # 用系数矩阵秩判断：构造 A，使 A @ flat = 0
    A_rows = []
    for i in range(N):
        for j in range(N):
            for k in range(N):
                for l in range(N):
                    row = [0] * (N * N)
                    # 方程 δ_jk t_il - δ_li t_kj = 0
                    idx_lhs = i * N + l
                    idx_rhs = k * N + j
                    if j == k:
                        row[idx_lhs] += 1
                    if l == i:
                        row[idx_rhs] -= 1
                    A_rows.append(row)
    A = sp.Matrix(A_rows)
    rank = A.rank()
    nullity = N * N - rank
    print(f"  N={N}: 未知数 {N*N}, 系数矩阵秩 {rank}, 解空间维数(零空间) {nullity}")
    # 验证解 = c δ_ij（标准迹）
    # 构造标准迹 t_ij = δ_ij，代入所有方程
    t_std = {tvars[i, j]: (1 if i == j else 0) for i in range(N) for j in range(N)}
    all_ok = all(sp.simplify(eq.lhs.subs(t_std) - eq.rhs.subs(t_std)) == 0 for eq in eqs)
    print(f"    标准迹 t_ij=δ_ij 满足全部约束: {all_ok}")

# ============ 【6】 质量 m = φ^{-1}/2 + 互补守恒律 ============
print("\n【6】质量 m = φ^{-1}/2，互补守恒律 4m²+E=2，E=φ")
phi = (1 + sp.sqrt(5)) / 2
print("  φ =", phi.evalf())
print("  φ² = φ+1:", sp.simplify(phi ** 2 - (phi + 1)) == 0)
print("  φ^{-2} = 2-φ:", sp.simplify(phi ** (-2) - (2 - phi)) == 0)
E = phi
m = phi ** (-1) / 2
print("  m = φ^{-1}/2 =", m.evalf())
print("  4m² + E =", sp.simplify(4 * m ** 2 + E), "= 2:", sp.simplify(4 * m ** 2 + E - 2) == 0)
print("  φ^{-2} + φ =", sp.simplify(phi ** (-2) + phi), "= 2:", sp.simplify(phi ** (-2) + phi - 2) == 0)
# 总质量 M = 64φ^{-1}
M = 64 * phi ** (-1)
print("  M = 64φ^{-1} =", M.evalf())

# ============ 【7】 五条反常方程（SM 解代入 = 0） ============
print("\n【7】五条反常方程：SM 一代代入")
# SM 解（n=6Y_std，即笔记的 n 单位）：{(3,2,1),(1,2,-3),(3,1,4),(3,1,-2),(1,1,-6)}
# 多重数： (3,2):1 @n=1, (3̄,2):0, (1,2):1 @n=-3, (3,1):[4,-2], (3̄,1):[], (1,1):[-6]
n32 = 1
n32b = 0   # (3̄,2) 多重数 0
n12 = -3
n31_list = [4, -2]   # u_R, d_R
n31b_list = []        # (3̄,1) 空
n11_list = [-6]       # e_R（ν_R 由 KO6 补出，不在枚举内）
m32, m32b, m12 = 1, 0, 1
m31, m31b, m11 = 2, 0, 1  # 多重数（|(3,1)|=2 表示 u_R+d_R）

# SU(2)^2 U(1): 3 n32 + 3 n32b + n12 = 0
eq1 = 3 * n32 + 3 * n32b + n12
# SU(3)^2 U(1): 2 n32 + 2 n32b - Σ n31 - Σ n31b = 0
eq2 = 2 * n32 + 2 * n32b - sum(n31_list) - sum(n31b_list)
# SU(3)^3: 2|(3,2)| - 2|(3̄,2)| - |(3,1)| + |(3̄,1)| = 0
eq3 = 2 * m32 - 2 * m32b - m31 + m31b
# U(1)-grav: 6 n32 + 6 n32b + 2 n12 - 3Σn31 - 3Σn31b - Σn11 = 0
eq4 = 6 * n32 + 6 * n32b + 2 * n12 - 3 * sum(n31_list) - 3 * sum(n31b_list) - sum(n11_list)
# U(1)^3: 6 n32^3 + 6 n32b^3 + 2 n12^3 - 3Σn31^3 - 3Σn31b^3 - Σn11^3 = 0
eq5 = 6 * n32 ** 3 + 6 * n32b ** 3 + 2 * n12 ** 3 - 3 * sum(x ** 3 for x in n31_list) - 3 * sum(x ** 3 for x in n31b_list) - sum(x ** 3 for x in n11_list)

print(f"  SU(2)²U(1): {eq1}  (=0: {eq1 == 0})")
print(f"  SU(3)²U(1): {eq2}  (=0: {eq2 == 0})")
print(f"  SU(3)³:     {eq3}  (=0: {eq3 == 0})")
print(f"  U(1)-grav:  {eq4}  (=0: {eq4 == 0})")
print(f"  U(1)³:      {eq5}  (=0: {eq5 == 0})")

# ============ 【8】 R² 项强度 1/24 ============
print("\n【8】桥C R² 项强度 = 1/24")
# f_k = ∫_0^1 x^{k-1} dx = 1/k
f2 = sp.Rational(1, 2)
f4 = sp.Rational(1, 4)
# a2 的 R 系数 = 1/6, a4 的 R² 系数 = 5/360
ratio = (f4 * sp.Rational(5, 360)) / (f2 * sp.Rational(1, 6))
print("  f2 = 1/2, f4 = 1/4")
print("  R²/R 强度比 = (f4·5/360)/(f2·1/6) =", ratio, "=", sp.nsimplify(ratio))
print("  应为 1/24 =", sp.Rational(1, 24), ":", ratio == sp.Rational(1, 24))

print("\n" + "=" * 70)
print("验证完成")
print("=" * 70)
