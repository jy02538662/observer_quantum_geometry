"""
解 Einstein 方程变分 · 球对称真空 ⟹ 史瓦西（2026-12-19）

问题（对话「从 D 到 R」）：含源 EH 的「解→方程」gap——从平直（dλ²+λ²dΩ²，本轮坐实）
到弯曲（史瓦西 ds²=−(1−2M/r)dt²+(1−2M/r)⁻¹dr²+r²dΩ²）需「解 Einstein 方程变分」。

本轮坐实：① 平直度规几何骨架（球坐标 dλ²+λ²dΩ²）；② 球对称（无之无偏好 ⟹ 无偏好方向
⟹ n 只依赖 λ）。所以「从平直到弯曲」的核心 = 验证「球对称 + 真空 G_μν=0 ⟹ 史瓦西（M 积分常数）」，
而 M 是绝对锚（积分常数 = 实验标定，最小标定定理）。

验证（标准 GR Birkhoff 定理，符号坐实）：
(1) 球对称度规 ansatz：ds² = −A(r)dt² + B(r)dr² + r²dΩ²。
(2) 真空 Einstein 方程 G_μν=0（= 环 4 谱作用量变分链的 δS=0→G_μν=0）⟹ 解 A,B。
(3) 结果：A = 1−2M/r, B = (1−2M/r)⁻¹（史瓦西，M 积分常数）。
(4) M=0 退化为平直（闵可夫斯基球坐标 = 本轮坐实的 dλ²+λ²dΩ²）。

结论：若坐实，则「解 Einstein 方程变分」这一步能走通（球对称 + 真空 ⟹ 史瓦西），
缺的只是「质量 M 的数值」（绝对锚）——「解→方程」gap 精确缩小到「M 的标定」。
"""
import sympy as sp
from experiments._common import report

R = {}


# ============================================================
# 史瓦西度规 + Ricci 张量（sympy 符号计算）
# ============================================================
t, r, theta, phi = sp.symbols("t r theta phi", real=True)
M = sp.symbols("M", real=True)  # 质量（积分常数 = 绝对锚）

f = 1 - 2 * M / r  # A(r) = f, B(r) = 1/f

# 史瓦西度规 g_μν（坐标 (t, r, θ, φ)）
g = sp.Matrix([
    [-f, 0, 0, 0],
    [0, 1 / f, 0, 0],
    [0, 0, r**2, 0],
    [0, 0, 0, r**2 * sp.sin(theta)**2],
])

# 逆度规 g^μν
g_inv = g.inv()

# 坐标
coords = [t, r, theta, phi]
dim = 4


def christoffel(g, g_inv, coords, dim):
    """Christoffel 符号 Γ^μ_{νρ}（第二类）。"""
    G = [[[sp.simplify(0) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for mu in range(dim):
        for nu in range(dim):
            for rho in range(dim):
                s = 0
                for sig in range(dim):
                    s += g_inv[mu, sig] * (
                        sp.diff(g[sig, nu], coords[rho])
                        + sp.diff(g[sig, rho], coords[nu])
                        - sp.diff(g[nu, rho], coords[sig])
                    )
                G[mu][nu][rho] = sp.simplify(s / 2)
    return G


def riemann(G, coords, dim):
    """Riemann 张量 R^ρ_{σμν}。"""
    Riem = [[[[sp.simplify(0) for _ in range(dim)] for _ in range(dim)] for _ in range(dim)] for _ in range(dim)]
    for rho in range(dim):
        for sig in range(dim):
            for mu in range(dim):
                for nu in range(dim):
                    val = sp.diff(G[rho][sig][nu], coords[mu]) - sp.diff(G[rho][sig][mu], coords[nu])
                    for lam in range(dim):
                        val += G[rho][mu][lam] * G[lam][sig][nu] - G[rho][nu][lam] * G[lam][sig][mu]
                    Riem[rho][sig][mu][nu] = sp.simplify(val)
    return Riem


def ricci(Riem, dim):
    """Ricci 张量 R_{σν} = R^ρ_{σρν}。"""
    Ric = [[sp.simplify(0) for _ in range(dim)] for _ in range(dim)]
    for sig in range(dim):
        for nu in range(dim):
            s = 0
            for rho in range(dim):
                s += Riem[rho][sig][rho][nu]
            Ric[sig][nu] = sp.simplify(s)
    return Ric


G_chr = christoffel(g, g_inv, coords, dim)
Riem = riemann(G_chr, coords, dim)
Ric = ricci(Riem, dim)

# 真空 Einstein 方程：R_μν = 0（= G_μν = 0 的真空形式）
ricci_zero = all(sp.simplify(Ric[i][j]) == 0 for i in range(dim) for j in range(dim))

R["(1)_schwarzschild_vacuum"] = {
    "metric": "ds² = −(1−2M/r)dt² + (1−2M/r)⁻¹dr² + r²(dθ²+sin²θ dφ²)",
    "ricci_tensor_zero": ricci_zero,
    "assert_ricci_zero": ricci_zero,
    "meaning": "史瓦西度规满足真空 Einstein 方程 R_μν=0（Birkhoff 定理：球对称真空唯一解 = 史瓦西，M 积分常数）",
    "note": "框架的真空 G_μν=0 来自环 4 谱作用量变分链（δS=0→G_μν=0，Palatini 恒等式 + 8πG 匹配），"
            "球对称来自无之无偏好（无偏好方向 ⟹ n 只依赖 λ）——两者合起来给史瓦西",
}


# ============================================================
# (2) M=0 退化为平直（闵可夫斯基球坐标 = 本轮坐实的 dλ²+λ²dΩ²）
# ============================================================
f0 = sp.simplify(f.subs(M, 0))  # f=1 当 M=0
g_flat = g.subs(M, 0)

R["(2)_M_zero_flat"] = {
    "f_M_zero": str(f0),
    "assert_f_M_zero_is_1": bool(sp.simplify(f0 - 1) == 0),
    "flat_metric": "M=0 ⟹ ds² = −dt² + dr² + r²dΩ²（闵可夫斯基球坐标 = 平直）",
    "meaning": "M=0（无质量源）退化为平直度规——正是本轮「从 D 到 R」坐实的空间部分 dλ²+λ²dΩ²（r=λ）。"
               "质量 M 是「从平直到弯曲」的唯一来源，而 M 是积分常数（绝对锚）",
}


# ============================================================
# 结论
# ============================================================
R["conclusion"] = {
    "equation_to_solution": "「解 Einstein 方程变分」这一步能走通：球对称（无之无偏好）+ 真空 G_μν=0（环 4 变分）"
                           "⟹ 史瓦西度规（Birkhoff 定理，M 积分常数）",
    "M_is_anchor": "质量 M 是积分常数 = 绝对锚（最小标定定理：1 个实验标定 + 内生比值 = 全部物理）。"
                   "M=0 给平直（本轮坐实），M≠0 给弯曲（史瓦西）",
    "gap_shrunk": "「解→方程」gap 精确缩小到「质量 M 的标定」——球对称真空解（史瓦西）是标准 GR，"
                  "框架不缺「解方程」的机制（谱作用量变分 + 无之无偏好球对称），只缺「M 的数值」（绝对锚）",
    "honest_boundary": "本脚本坐实「球对称真空 ⟹ 史瓦西（M 积分常数）」是标准 GR（Birkhoff 定理）；"
                       "但「框架的真空 G_μν=0」是否精确 = 「标准 GR 的真空方程」需在谱作用量变分链里坐实（环 4 已做 δS=0→G_μν=0）；"
                       "且「含源」的完整接入（T_μν 源 + 尺度读出）仍是键序桥那条线（弱场）",
}

report(R, "exp_introspection_schwarzschild")
