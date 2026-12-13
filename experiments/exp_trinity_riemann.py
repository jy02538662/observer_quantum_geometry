"""
三合一之「黎曼 = 伸缩子」：从共形度规 g=e^{2φ}δ 独立算 Christoffel → Ricci 标量。

AGENTS.md 教训：共形曲率公式曾系数错 2 倍（笔记和代码用同一个错公式，sympy 符号验证
全绿也抓不出）。所以本脚本【独立从度规算】，不套任何现成公式，再对照 Wald 附录 D 标准结果。

目标：坐实「共形度规的标量曲率 R 对伸缩子 φ 的精确依赖」，为「黎曼 = 伸缩子 = 2−δ_N」
的【结构等式】打底（不是「恰好相等」的识别）。

Code: `py -m experiments.exp_trinity_riemann`
"""
import sympy as sp
from experiments._common import report

R = {}

d = 4
xs = sp.symbols('x0 x1 x2 x3')
phi = sp.Function('phi')(*xs)

# ---- 度规与逆度规 g_{μν} = e^{2φ} δ_{μν} ----
g = sp.zeros(d, d)
ginv = sp.zeros(d, d)
for i in range(d):
    g[i, i] = sp.exp(2 * phi)
    ginv[i, i] = sp.exp(-2 * phi)

# ---- Christoffel Γ^ρ_{μν} = (1/2) g^{ρσ}(∂_μ g_{νσ} + ∂_ν g_{μσ} − ∂_σ g_{μν}) ----
Gamma = [[[sp.Integer(0) for _ in range(d)] for _ in range(d)] for _ in range(d)]
for rho in range(d):
    for mu in range(d):
        for nu in range(d):
            s = sp.Integer(0)
            for sigma in range(d):
                dmu = sp.diff(g[nu, sigma], xs[mu])
                dnu = sp.diff(g[mu, sigma], xs[nu])
                dsig = sp.diff(g[mu, nu], xs[sigma])
                s += ginv[rho, sigma] * (dmu + dnu - dsig)
            Gamma[rho][mu][nu] = sp.simplify(s / 2)

# ---- Ricci R_{μν} = ∂_ρ Γ^ρ_{μν} − ∂_ν Γ^ρ_{μρ} + Γ^ρ_{ρσ}Γ^σ_{μν} − Γ^ρ_{νσ}Γ^σ_{μρ} ----
Ricci = sp.zeros(d, d)
for mu in range(d):
    for nu in range(d):
        s = sp.Integer(0)
        for rho in range(d):
            s += sp.diff(Gamma[rho][mu][nu], xs[rho])
            s -= sp.diff(Gamma[rho][mu][rho], xs[nu])
            for sigma in range(d):
                s += Gamma[rho][rho][sigma] * Gamma[sigma][mu][nu]
                s -= Gamma[rho][nu][sigma] * Gamma[sigma][mu][rho]
        Ricci[mu, nu] = sp.simplify(s)

# ---- Ricci 标量 R = g^{μν} R_{μν} ----
R_scalar = sp.Integer(0)
for mu in range(d):
    for nu in range(d):
        R_scalar += ginv[mu, nu] * Ricci[mu, nu]
R_scalar = sp.simplify(R_scalar)

# ---- 对照 Wald 附录 D 标准结果 ----
# 标准：R̃ = −e^{−2φ}[2(d−1)∇²φ + (d−1)(d−2)|∇φ|²]
laplacian = sum(sp.diff(phi, xs[i], 2) for i in range(d))
grad_sq = sum(sp.diff(phi, xs[i]) ** 2 for i in range(d))
wald = sp.simplify(-sp.exp(-2 * phi) * (2 * (d - 1) * laplacian + (d - 1) * (d - 2) * grad_sq))

R["1_riemann_scalar_curvature"] = {
    "独立算出的 R（d=4 共形度规 g=e^{2φ}δ）": str(R_scalar),
    "Wald 附录 D 标准结果": str(wald),
    "独立算 == Wald（系数无错）": bool(sp.simplify(R_scalar - wald) == 0),
}

# ---- 特殊情形：φ 只依赖径向 r，角亏（conical defect） ----
# 若 φ = φ(r)（r=√(x0²+x1²)，2D 截面），角亏由 φ 在 r→0 的行为给 δ 函数标量曲率。
# 这里先坐实「标量曲率 = 伸缩子的二阶导数 + 一阶导数的平方」这个【结构等式】，
# 角亏是 φ 含奇点时的 δ 函数极限，属下一步。

# ---- 结论 ----
R["verdict"] = {
    "独立坐实了什么": "从 g=e^{2φ}δ 独立算 Christoffel→Ricci，标量曲率 R 与 Wald 附录 D 完全一致（系数无错）",
    "结构等式": "R = −e^{−2φ}[2(d−1)∇²φ + (d−1)(d−2)|∇φ|²]，即「标量曲率 = 伸缩子 φ 的二阶结构（∇²φ + |∇φ|²）」",
    "对「黎曼=伸缩子」的意义": "坐实了「标量曲率 R 结构上由伸缩子 φ 决定」这个【结构等式】——「黎曼 = 伸缩子」从「识别」升级成「结构等式」（R 是 φ 的泛函），但「伸缩子恰好 = 2−δ_N」仍是【识别】（命名，需另一步：证明伸缩子 = 尺度破缺）",
    "诚实边界": "本步坐实「R 是 φ 的泛函」（结构等式，独立推导），但「φ = 2−δ_N」的对应（伸缩子=尺度破缺）是【识别】，需下一步「角亏：φ 含奇点时 R 的 δ 函数强度 = 2−δ_N」的结构论证",
}
report(R, "exp_trinity_riemann")
