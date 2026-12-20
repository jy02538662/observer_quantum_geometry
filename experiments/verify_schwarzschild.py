import sympy as sp

print("=" * 70)
print("交叉验证（史瓦西）：f=1-2M/r 是真空解 R_μν=0")
print("=" * 70)

r, M = sp.symbols('r M', positive=True)
f = 1 - 2 * M / r
fp = sp.diff(f, r)
fpp = sp.diff(fp, r)
print("f = 1 - 2M/r")
print("f' =", sp.simplify(fp))
print("f'' =", sp.simplify(fpp))

# R_tt = (f/2)(f'' + 2f'/r)
Rtt = (f / 2) * (fpp + 2 * fp / r)
print("f'' + 2f'/r =", sp.simplify(fpp + 2 * fp / r), " (=0:", sp.simplify(fpp + 2 * fp / r) == 0, ")")
print("R_tt =", sp.simplify(Rtt), " (=0:", sp.simplify(Rtt) == 0, ")")

# R_rr = -(1/(2f))(f'' + 2f'/r)
Rrr = -(1 / (2 * f)) * (fpp + 2 * fp / r)
print("R_rr =", sp.simplify(Rrr), " (=0:", sp.simplify(Rrr) == 0, ")")

# M=0 退化平直 f=1
print("\nM=0 时 f=1（平直闵可夫斯基）:", sp.simplify(f.subs(M, 0)) == 1)

# Jones index = 4cos²(π/(N+1))，δ_N = 2cos(π/(N+1))
print("\n【Jones index】δ_N = 2cos(π/(N+1))，index = δ_N² = 4cos²(π/(N+1))")
N = sp.symbols('N', integer=True, positive=True)
delta_N = 2 * sp.cos(sp.pi / (N + 1))
index = delta_N ** 2
print("  index =", sp.simplify(index), "= 4cos²(π/(N+1))")
# 最小非平凡值：N=2 时 δ=2cos(π/3)=1, index=1（平凡）；N=3 时 δ=2cos(π/4)=√2, index=2
print("  N=2: δ=2cos(π/3)=", sp.simplify(delta_N.subs(N, 2)), ", index=", sp.simplify(index.subs(N, 2)))
print("  N=3: δ=2cos(π/4)=", sp.simplify(delta_N.subs(N, 3)), ", index=", sp.simplify(index.subs(N, 3)))
print("  N=4: δ=2cos(π/5)=φ=", sp.simplify(delta_N.subs(N, 4)), "(黄金比)")
print("  N=5: δ=2cos(π/6)=", sp.simplify(delta_N.subs(N, 5)), ", index=", sp.simplify(index.subs(N, 5)))

print("\n" + "=" * 70)
print("验证完成")
print("=" * 70)
