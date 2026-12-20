import sympy as sp

print("=" * 70)
print("交叉验证（续）：【5】迹态唯一 【6】质量 【7】反常方程 【8】R²项")
print("=" * 70)

# ============ 【5】 迹态唯一（解空间 1 维），用手工系数矩阵 ============
print("\n【5】迹态唯一：M_N 上迹泛函解空间维数")
for N in [2, 3, 4, 5]:
    # 未知数 t[i][j]，方程 δ_jk t_il - δ_li t_kj = 0
    # 构造系数矩阵 A，A @ flat = 0
    rows = []
    for i in range(N):
        for j in range(N):
            for k in range(N):
                for l in range(N):
                    row = [0] * (N * N)
                    if j == k:
                        row[i * N + l] += 1   # δ_jk t_il
                    if l == i:
                        row[k * N + j] -= 1   # - δ_li t_kj
                    # 跳过全零行（平凡的 0=0）
                    if any(x != 0 for x in row):
                        rows.append(row)
    A = sp.Matrix(rows)
    rank = A.rank()
    nullity = N * N - rank
    print(f"  N={N}: 未知数 {N*N}, 系数矩阵秩 {rank}, 零空间维数 {nullity}")
    assert nullity == 1, f"N={N} 零空间维数 != 1!"

# ============ 【6】 质量 m = φ^{-1}/2 + 互补守恒律 ============
print("\n【6】质量 m = φ^{-1}/2，互补守恒律 4m²+E=2，E=φ")
phi = (1 + sp.sqrt(5)) / 2
print("  φ =", phi.evalf())
print("  φ² = φ+1:", sp.simplify(phi ** 2 - (phi + 1)) == 0)
print("  φ^{-2} = 2-φ:", sp.simplify(phi ** (-2) - (2 - phi)) == 0)
E = phi
m = phi ** (-1) / 2
print("  m = φ^{-1}/2 =", m.evalf())
print("  4m² + E = 2:", sp.simplify(4 * m ** 2 + E - 2) == 0)
print("  φ^{-2} + φ = 2:", sp.simplify(phi ** (-2) + phi - 2) == 0)
M = 64 * phi ** (-1)
print("  M = 64φ^{-1} =", M.evalf())

# ============ 【7】 五条反常方程（SM 解代入 = 0） ============
print("\n【7】五条反常方程：SM 一代代入")
n32, n32b, n12 = 1, 0, -3
n31_list = [4, -2]
n31b_list = []
n11_list = [-6]
m32, m32b, m12 = 1, 0, 1
m31, m31b, m11 = 2, 0, 1

eq1 = 3 * n32 + 3 * n32b + n12
eq2 = 2 * n32 + 2 * n32b - sum(n31_list) - sum(n31b_list)
eq3 = 2 * m32 - 2 * m32b - m31 + m31b
eq4 = 6 * n32 + 6 * n32b + 2 * n12 - 3 * sum(n31_list) - 3 * sum(n31b_list) - sum(n11_list)
eq5 = 6 * n32 ** 3 + 6 * n32b ** 3 + 2 * n12 ** 3 - 3 * sum(x ** 3 for x in n31_list) - 3 * sum(x ** 3 for x in n31b_list) - sum(x ** 3 for x in n11_list)

print(f"  SU(2)²U(1): 3n32+3n32b+n12 = {eq1}  (=0: {eq1 == 0})")
print(f"  SU(3)²U(1): 2n32+2n32b-Σn31-Σn31b = {eq2}  (=0: {eq2 == 0})")
print(f"  SU(3)³:     2|32|-2|32b|-|31|+|31b| = {eq3}  (=0: {eq3 == 0})")
print(f"  U(1)-grav:  6n32+6n32b+2n12-3Σn31-3Σn31b-Σn11 = {eq4}  (=0: {eq4 == 0})")
print(f"  U(1)³:      6n32³+6n32b³+2n12³-3Σn31³-3Σn31b³-Σn11³ = {eq5}  (=0: {eq5 == 0})")

# ============ 【8】 R² 项强度 1/24 ============
print("\n【8】桥C R² 项强度 = 1/24")
f2 = sp.Rational(1, 2)
f4 = sp.Rational(1, 4)
ratio = (f4 * sp.Rational(5, 360)) / (f2 * sp.Rational(1, 6))
print("  f2 = 1/2, f4 = 1/4（硬截断 f_k = ∫_0^1 x^{k-1} dx = 1/k）")
print("  R²/R 强度比 = (f4·5/360)/(f2·1/6) =", sp.nsimplify(ratio))
print("  应为 1/24:", ratio == sp.Rational(1, 24))
# 额外核对中间步骤：f4/f2 = 1/2, 5/60 = 1/12
print("  f4/f2 =", sp.nsimplify(f4 / f2), "，5/60 =", sp.nsimplify(sp.Rational(5, 60)))
print("  (f4/f2)·(5/60) =", sp.nsimplify((f4 / f2) * sp.Rational(5, 60)))

print("\n" + "=" * 70)
print("验证完成")
print("=" * 70)
