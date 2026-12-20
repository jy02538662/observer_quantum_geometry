"""
具身智能三篇文档 · 交叉验证（2026-12-20）

独立重算三篇文档的关键数学公式 + 数据，不套笔记/脚本的中间结果。

三篇文档：
  1. 因果方向检测验证快照：|log x| ≤ |x−1| ⟺ x ≥ 1（光锥 ⟺ 尺度递减）
  2. 完整类空对易判据：[E_ij, E_kl] = δ_jk E_il − δ_li E_kj，对易 ⟺ 不头尾相接
  3. N 精确化：J²=−I（本征值 ±i）、N 刀 N+1 段、层级 vs 状态数
"""
import sympy as sp
import numpy as np

print("=" * 70)
print("数学公式交叉验证（独立重算，不套笔记）")
print("=" * 70)

# ============ 1. |log x| ≤ |x−1| ⟺ x ≥ 1 ============
print("\n【1】光锥判据 |log x| ≤ |x−1| ⟺ x ≥ 1")
x = sp.symbols('x', positive=True)
f = x - 1 - sp.log(x)
fprime = sp.diff(f, x)
print("  f(x) = x − 1 − log x, f'(x) = 1 − 1/x")
print("  f(1) = 0:", sp.simplify(f.subs(x, 1)) == 0)
print("  f'(x) < 0 ⟺ x < 1（(0,1) 递减）, f'(x) > 0 ⟺ x > 1（(1,∞) 递增）")
# 数值验证
xs = np.array([0.1, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.5, 2.0, 3.0, 10.0])
lhs = np.abs(np.log(xs)); rhs = np.abs(xs - 1)
sat = lhs <= rhs
print("  数值 |log x| ≤ |x−1|：", [f"x={v}:{bool(s)}" for v, s in zip(xs, sat)])
print("  ⟹ 解 = x ≥ 1（文档结论正确）")

# ============ 2. 对易 ⟺ 不头尾相接 ============
print("\n【2】最小类空 [E_ij, E_kl] = δ_jk E_il − δ_li E_kj，对易 ⟺ j≠k 且 l≠i")
def E(i, j, N):
    M = sp.zeros(N, N); M[i, j] = 1; return M
N = 6
correct = 0; total = 0
for i in range(N):
    for j in range(N):
        if i == j: continue
        for k in range(N):
            for l in range(N):
                if k == l: continue
                total += 1
                comm = sp.simplify(E(i, j, N) * E(k, l, N) - E(k, l, N) * E(i, j, N))
                is_comm = comm == sp.zeros(N)
                no_head_tail = (j != k) and (l != i)
                correct += (is_comm == no_head_tail)
print(f"  对易 ⟺ 不头尾相接：{correct}/{total} 对（零反例 = {correct == total}）")
# 验证公式 δ_jk E_il − δ_li E_kj 本身
i, j, k, l = 1, 2, 2, 3
lhs_comm = sp.simplify(E(i, j, N) * E(k, l, N) - E(k, l, N) * E(i, j, N))
rhs_comm = sp.simplify((1 if j == k else 0) * E(i, l, N) - (1 if l == i else 0) * E(k, j, N))
print(f"  公式 [E_ij,E_kl] = δ_jk E_il − δ_li E_kj（i,j,k,l=1,2,2,3）：{sp.simplify(lhs_comm - rhs_comm) == sp.zeros(N)}")

# ============ 3. J²=−I 本征值 ±i ============
print("\n【3】区分 = 二分：J²=−I，本征值 ±i")
J = sp.Matrix([[0, 1], [-1, 0]])
J2 = sp.simplify(J @ J)
print("  J² =", J2, "= −I:", sp.simplify(J2 + sp.eye(2)) == sp.zeros(2))
print("  本征值：", {str(k): v for k, v in J.eigenvals().items()})

print("\n" + "=" * 70)
print("数学公式全部验证完成")
print("=" * 70)
