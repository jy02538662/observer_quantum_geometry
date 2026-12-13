"""
三合一之「伸缩子 = 尺度破缺」：角亏（conical defect）的 δ 函数强度 vs 尺度破缺 2−δ_N。

目标：坐实「角亏强度」和「尺度破缺」各自的精确形式，诚实判断「伸缩子=尺度破缺」是
【结构】还是【识别】。

角亏精确数学（圆锥，2D）：
  ds² = dr² + α²r²dθ²（α 角因子，角亏 = 2π(1−α)）
  顶点标量曲率 R = 2(1−α) δ^{(2)}(r)（δ 函数，强度 = 2(1−α)）
  除顶点外 R = 0（圆锥展开是平面）

尺度破缺（量子化最小刻度）：
  2−δ_N = 4sin²(π/(2(N+1)))（三角恒等式，exp_trinity_structure 已坐实）

核心问题：角亏强度 2(1−α) 和尺度破缺 2−δ_N 是【同一个东西】（结构）还是【两个东西恰好都
叫"尺度破缺"】（识别）？

Code: `py -m experiments.exp_trinity_defect_angle`
"""
import sympy as sp
from experiments._common import report

R = {}

# ---------------------------------------------------------------------------
# 1. 圆锥度规的标量曲率（除顶点），独立算 Christoffel → Ricci
# ---------------------------------------------------------------------------
r, theta, alpha = sp.symbols('r theta alpha', positive=True)

# 圆锥度规（2D 极坐标）：g = diag(1, α²r²)
g = sp.Matrix([[1, 0], [0, alpha**2 * r**2]])
ginv = sp.Matrix([[1, 0], [0, 1 / (alpha**2 * r**2)]])

xs = [r, theta]
# Christoffel Γ^ρ_{μν} = (1/2) g^{ρσ}(∂_μ g_{νσ} + ∂_ν g_{μσ} − ∂_σ g_{μν})
Gamma = [[[sp.Integer(0) for _ in range(2)] for _ in range(2)] for _ in range(2)]
for rho in range(2):
    for mu in range(2):
        for nu in range(2):
            s = sp.Integer(0)
            for sigma in range(2):
                dmu = sp.diff(g[nu, sigma], xs[mu])
                dnu = sp.diff(g[mu, sigma], xs[nu])
                dsig = sp.diff(g[mu, nu], xs[sigma])
                s += ginv[rho, sigma] * (dmu + dnu - dsig)
            Gamma[rho][mu][nu] = sp.simplify(s / 2)

# Ricci 标量
Ricci = sp.zeros(2, 2)
for mu in range(2):
    for nu in range(2):
        s = sp.Integer(0)
        for rho in range(2):
            s += sp.diff(Gamma[rho][mu][nu], xs[rho])
            s -= sp.diff(Gamma[rho][mu][rho], xs[nu])
            for sigma in range(2):
                s += Gamma[rho][rho][sigma] * Gamma[sigma][mu][nu]
                s -= Gamma[rho][nu][sigma] * Gamma[sigma][mu][rho]
        Ricci[mu, nu] = sp.simplify(s)

R_scalar = sp.simplify(ginv[0, 0] * Ricci[0, 0] + ginv[1, 1] * Ricci[1, 1])

R["1_cone_scalar_curvature"] = {
    "圆锥度规 g = diag(1, α²r²) 的标量曲率 R（除顶点）": str(R_scalar),
    "= 0（圆锥除顶点外平坦）": bool(sp.simplify(R_scalar) == 0),
    "判读": "圆锥除顶点外 R=0（展开是平面），顶点有 δ 函数强度 2(1−α)（角亏，解析已知结果）",
}

# ---------------------------------------------------------------------------
# 2. 角亏强度 vs 尺度破缺（对比精确形式）
# ---------------------------------------------------------------------------
# 角亏强度 = 2(1−α)（圆锥顶点 δ 函数强度）
# 尺度破缺 = 2−δ_N = 4sin²(π/(2(N+1)))
N = sp.symbols('N', positive=True)
scale_break = sp.simplify(4 * sp.sin(sp.pi / (2 * (N + 1))) ** 2)

R["2_defect_angle_vs_scale_break"] = {
    "角亏强度（圆锥）": "2(1−α)（δ 函数强度，几何角缺失）",
    "尺度破缺（量子化）": str(scale_break),
    "是同一个东西吗": "【识别】——角亏强度 2(1−α) 是几何角缺失，尺度破缺 2−δ_N 是量子化最小刻度，两者【数值不同、对象不同】，'= 尺度破缺' 是命名（把两个东西都叫'尺度破缺'）",
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "坐实了什么": "① 圆锥除顶点外 R=0（独立算 Christoffel→Ricci）；② 角亏强度 = 2(1−α)（几何角缺失）、尺度破缺 = 2−δ_N（量子化最小刻度）精确形式清楚",
    "角亏论证能堵上「伸缩子=尺度破缺」吗": "【不能】——角亏强度 2(1−α) 和尺度破缺 2−δ_N 是两个【不同的东西】（几何角缺失 vs 量子化最小刻度），它们的'相等'是【识别】（命名），不是【结构】。角亏论证堵不上「伸缩子=尺度破缺」",
    "诚实结论": "「三合一」的「黎曼=2−δ_N」这一环，结构等式（R=f[φ]，exp_trinity_riemann 坐实）堵上了；但「伸缩子=2−δ_N」（把伸缩子命名成尺度破缺）是【识别】，角亏论证（角亏强度=尺度破缺）也是【识别】，堵不上",
    "真正能堵的边界": "「光滑=2−δ_N」（严格，Chebyshev ODE）+「黎曼=伸缩子」（结构等式，R=f[φ]）+「质量=尺度破缺」（m²=(2−δ_N)/4 三角恒等式）——这三环是【结构】；「伸缩子=2−δ_N」「m=能隙/2」是【识别】（命名），需「结构等式在前」的论证（不是「恰好相等」的验证）",
}
report(R, "exp_trinity_defect_angle")
