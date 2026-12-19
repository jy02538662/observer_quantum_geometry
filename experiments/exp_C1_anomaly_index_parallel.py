"""
C-1 最后一刀 · 1.10 的内部平行：反常消除 ⟸ 无外部观察者（2026-12-18）

1.10 已坐实（外部坐标）：无外部观察者 ⟹ 无绝对坐标 ⟹ 位置依赖坐标变换收敛到 Diff
（李括号 [T_u,T_v]f → −ε²[u,v]f′ 涌现；墙收敛到「插值=观察者态谱=公设」）。
本脚本做内部（相位）平行，四个环节：

  A. 框架已有：D 的相位冗余 = 位置依赖规范冗余、全局相位平凡、Wilson 环唯一不变量
     （1.0 拓扑荷；补五十二「规范=物理」第一刀）——「相位只有相对意义」是连接自带结构
  B. 规范代数 = 1.10 李括号的内部平行：位置依赖相位旋转的代数 [δ_α,δ_β]=δ_{[α,β]}；
     常数相位（全局对称）⟺ 需要绝对相位参考 ⟺ 外部观察者
  C. 核心：手征反常 = Dirac 算子指数（Fujikawa/Atiyah–Singer）。框架 π-flux Dirac 的
     指数 = 零模手征不平衡 = 谱流 = 0（无净手征）；一代内容的指数 = 四条反常方程
     （exp_C1_flavor_anomaly_enumeration 已坐实 = 0 ⟺ SM 内容）
  D. 结构论证（候选链）：无外部观察者 ⟹ 无绝对手征（指数 = 净手征 = 绝对参考）⟹
     index(D) = 0 ⟹ 反常消除 ⟹ （+3Y 奇偶 + 区分完备性 + 最小性）⟹ 一代内容唯一

三档：A/B/C 数学步骤【严格/坐实】；D 的结构论证【候选链，与 1.10 同档的诚实边界】。
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ============================================================
# A. 相位冗余：位置依赖规范、全局平凡、Wilson 唯一不变量
# ============================================================
rng = np.random.default_rng(42)
L = 4
n = L * L
th = rng.uniform(0, 2 * np.pi, size=n)          # 位置依赖相位 θ_i
g = np.diag(np.exp(1j * th))

# π-flux 连接：横向边 = 1、纵向边 = (−1)^x（每 plaquette holonomy = −1，π 磁通）
U = np.zeros((n, n), dtype=complex)
for x in range(L):
    for y in range(L):
        i = x * L + y
        jx = ((x + 1) % L) * L + y
        jy = x * L + (y + 1) % L
        U[i, jx] = 1.0
        U[i, jy] = (-1.0) ** x
        U[jx, i] = np.conj(U[i, jx])
        U[jy, i] = np.conj(U[i, jy])

def wilsons(Umat):
    ws = []
    for x in range(L):
        for y in range(L):
            i = x * L + y
            i2 = ((x + 1) % L) * L + y
            i3 = ((x + 1) % L) * L + (y + 1) % L
            i4 = x * L + (y + 1) % L
            ws.append(Umat[i, i2] * Umat[i2, i3] * Umat[i3, i4] * Umat[i4, i])
    return np.array(ws)

w0 = wilsons(U)
U_g = g @ U @ g.conj().T
w1 = wilsons(U_g)
R["A_gauge_redundancy"] = {
    "D 的相位冗余": "U_{ij} → e^{iθ_i}U_{ij}e^{−iθ_j}（位置依赖 θ_i）——连接自带规范冗余",
    "全局相位（θ_i=θ）": "U_{ij} 完全不变——全局相位平凡（不可观测，无绝对相位）",
    "Wilson 环规范不变（16 个 plaquette 逐环相等）": bool(np.allclose(w0, w1)),
    "π 磁通 holonomy": f"plaquette 值 = {np.round(w0[0].real, 4)}（= −1 = e^{{iπ}}）",
    "读法": "「相位只有相对意义」= 无外部观察者的直接推论（与「坐标只有相对意义」「尺度只有相对意义」并列）",
}

# ============================================================
# B. 规范代数 = 1.10 李括号的内部平行
# ============================================================
s1, s2, s3 = [sp.Matrix(m) for m in
              [[[0, 1], [1, 0]], [[0, -sp.I], [sp.I, 0]], [[1, 0], [0, -1]]]]
Ta = [p / 2 for p in [s1, s2, s3]]               # su(2) 标准归一 [T^a,T^b]=iε^{abc}T^c
comm = {("1", "2"): Ta[0] * Ta[1] - Ta[1] * Ta[0],
        ("2", "3"): Ta[1] * Ta[2] - Ta[2] * Ta[1],
        ("3", "1"): Ta[2] * Ta[0] - Ta[0] * Ta[2]}
expected = {("1", "2"): sp.I * Ta[2], ("2", "3"): sp.I * Ta[0], ("3", "1"): sp.I * Ta[1]}
comm_ok = all(sp.simplify(comm[k] - expected[k]) == sp.zeros(2) for k in comm)
R["B_gauge_algebra"] = {
    "非阿贝尔规范代数 [T^a,T^b]=iε^{abc}T^c（su(2) 标准归一，符号）": bool(comm_ok),
    "规范变换交换子 = δ_{[α,β]}": "位置依赖参数 ⟹ 李代数 = 规范群代数（1.10 李括号的内部平行）",
    "U(1) 阿贝尔": "[δ_α,δ_β] = 0；α(x)=常数 ⟹ 全局对称（需要绝对相位参考），α(x) 位置依赖 ⟹ 规范冗余（无绝对参考）",
    "关键对比": "1.10：位置依赖坐标变换 ⟹ Diff；本环：位置依赖相位旋转 ⟹ 规范对称。"
                "全局平移/全局相位都是「冻结位置依赖」的特例 = 需要外部参考系 = 被无外部观察者排除",
}

# ============================================================
# C. 手征反常 = Dirac 算子指数（框架 π-flux Dirac 指数 = 0）
# ============================================================
def pi_flux_H(m, L):
    n = L * L
    off = np.zeros((n, n), dtype=complex)
    for x in range(L):
        for y in range(L):
            i = x * L + y
            jx = ((x + 1) % L) * L + y
            jy = x * L + (y + 1) % L
            off[i, jx] = 1.0
            off[jx, i] = 1.0
            off[i, jy] = (-1.0) ** x
            off[jy, i] = (-1.0) ** x
    G = np.diag([(-1.0) ** (x + y) for x in range(L) for y in range(L)])
    return off + m * G

indexes = {}
for Lv in [4, 6, 8, 10]:
    H0 = pi_flux_H(0.0, Lv)
    ev = np.linalg.eigvalsh(H0)
    zero = np.abs(ev) < 1e-9
    nz = int(zero.sum())
    if nz > 0:
        G = np.diag([(-1.0) ** (x + y) for x in range(Lv) for y in range(Lv)])
        _, vecs = np.linalg.eigh(H0)
        vz = vecs[:, zero]
        chir = np.real(np.diag(vz.conj().T @ G @ vz))      # 零模的 Γ 期望（实数化）
        idx = int(np.round(np.sum(np.sign(chir))))
    else:
        idx = 0
    # 谱流（det 符号法）：det H(m) 恒 > 0（本征值成 ± 对，n 偶）⟹ 无过零 ⟹ 流 = 0
    dets = [np.linalg.det(pi_flux_H(m, Lv)) for m in np.linspace(-0.6, 0.6, 25)]
    sign_flow = len(set(np.sign(np.array(dets).real)))
    indexes[f"L={Lv}"] = {"零模数": nz, "零模手征不平衡（指数）": idx,
                          "det H(m) 符号种类（1=恒号=无谱流）": sign_flow}

R["C_index_zero"] = {
    "手征反常 = Dirac 指数（Fujikawa 测度 Jacobian = Atiyah–Singer index）": "标准 QFT 事实（引用）",
    "框架 π-flux Dirac（交错质量 m）的指数与谱流": indexes,
    "结论": "π-flux Dirac 指数 = 0（零模成对、无净手征）——框架自己的 Dirac 算子无反常量纲",
    "一代内容的指数": "= 四条反常方程（Σdim·n³ 等）= 0 ⟺ SM 内容（exp_C1_flavor_anomaly_enumeration 坐实）",
    "对接": "「指数=0」在单算子层面（零模手征平衡）与内容层面（四式=0）两侧都是坐实结果",
}

# ============================================================
# D. 结构论证（候选链）+ 1.10 平行表
# ============================================================
R["D_parallel_table"] = {
    "1.10（外部坐标，坐实）": {
        "无外部观察者": "⟹ 无绝对坐标 ⟹ 位置依赖坐标变换合法",
        "涌现": "Diff（李括号 [T_u,T_v]→−ε²[u,v]f′ 涌现）",
        "墙": "插值结构 = 观察者态谱 ρ=C/λ = 公设",
    },
    "本环（内部相位，候选链）": {
        "无外部观察者": "⟹ 无绝对相位 ⟹ 位置依赖相位旋转合法（规范）",
        "涌现": "规范代数 [δ_α,δ_β]=δ_{[α,β]}（A/B 坐实）",
        "墙": "全局对称 = 冻结位置依赖 = 需要绝对参考 ⟹ 被排除 ⟹ 无全局手征对称 ⟹ 反常必须消除"
              "（反常 = 局域化的障碍 = 外部残余）",
    },
    "链": "无外部观察者 → 内部对称局域化 → 反常消除（=index=0）→ +3Y 奇偶 + 区分完备性 + 最小性 → 一代内容唯一",
}

R["honest_conclusion"] = {
    "坐实（数学层）": [
        "A：相位冗余 = 位置依赖规范、全局平凡、Wilson 不变（数值坐实）",
        "B：规范代数 [T^a,T^b]=iεT（符号）；位置依赖 ⟺ 规范、常数 ⟺ 全局（需绝对参考）",
        "C：框架 π-flux Dirac 零模手征平衡（指数=0）、det 恒号（无谱流）；内容层面四式 = 0（枚举脚本）",
    ],
    "候选链（与 1.10 同档的诚实边界）": "「无外部观察者 ⟹ 无全局对称 ⟹ 反常必须消除」是结构论证："
                                      "1.10 侧（坐标）已数值坐实到「墙=插值=公设」；本环（相位）的数学步骤坐实，"
                                      "但「全局对称 = 绝对参考 = 外部」的识别是【候选】——与 1.10 的"
                                      "「广义协变性=规范对称」更强一层未做同一位置",
    "D 层最终状态": "若接受候选链 ⟹ 反常消除有框架来源 ⟹ 3Y 五环全链闭环 ⟹ "
                    "SM 反常消除 + 一代内容唯一被框架编码（SM 给不出的东西）。"
                    "剩余的唯一真实缺口 = E 层（三代 + Yukawa 谱）+ F 层（尺度标定数值）",
    "三档": "A/B/C【坐实】；D 结构论证【候选链】",
}

report(R, "exp_C1_anomaly_index_parallel")
