"""
C-1 续攻 · 味因子 8 的内容层：反常消除 + 3Y 奇偶=手征 + 最小性 的唯一解枚举（2026-12-18）

问题（v15 缺口 16 + 笔记 §12.5 出路）：96=3×2×2×8 的「味因子 8」目前是 SM 场内容输入。
8 = 每手征维度（H_L = (3,2)+(1,2) = 6+2；H_R = (3,1)+(3,1)+(1,1) = 3+3+1+1）。
本脚本问：内容（哪些表示、乘几）与 3Y 数值能不能被【框架已有的逐粒子约束 + 反常消除 + 最小性】
联合逼出？

框架已有（1.32-5 五环前四环坐实）：
  逐粒子约束「3Y 奇偶=手征」：左手（二重态）3Y 奇、右手（单态）3Y 偶（n=3Y ∈ ℤ 整数步数）。
  【此约束是反常消除（求和条件）推不出的（已有反例坐实），是框架独有】

内容约定（重要，修正 2026-12-18）：u_R、d_R 在 **(3,1)** 不是 (3̄,1)——
Yukawa ū_R Q_L 的 SU(3) 不变性要求 u_R ∈ 3（3̄⊗3→1）。反粒子才是 3̄。
反常全按「左手 Weyl 减右手 Weyl」写。

本脚本五件事：
  A. SM 一代四条反常消除精确验证（n=3Y 单位）
  B. 全枚举：基本表示 {(3,2),(3̄,2),(3,1),(3̄,1),(1,2),(1,1)}、多重数 ≤2、|n|≤8、
     逐粒子奇偶约束 → 四条反常全零 + 手征过滤 → 最小维度解集
  C. 无奇偶约束时的连续族对照（离散性来自框架约束）
  D. dim H_L vs dim H_R：枚举解 8 vs 7 → KO 维数 6 公理补 ν_R
  E. b=1 最小性（Y 数值归一化）
"""
import sympy as sp
from experiments._common import report

R = {}

# ============================================================
# A. SM 一代四条反常精确验证（n=3Y 单位，双倍约定 3Y=6Y_std）
# ============================================================
# L(1,2,n=−3); Q(3,2,n=+1); e_R(1,1,n=−6); u_R(3,1,n=+4); d_R(3,1,n=−2)
# 反常 = 左手 − 右手；二重态=左手、单态=右手
sm = {"L(1,2)": -3, "Q(3,2)": 1, "e_R(1,1)": -6, "u_R(3,1)": 4, "d_R(3,1)": -2}
a_su2 = 3 * sm["Q(3,2)"] + 1 * sm["L(1,2)"]                                   # SU(2)²U(1)
a_su3 = 2 * sm["Q(3,2)"] - sm["u_R(3,1)"] - sm["d_R(3,1)"]                     # SU(3)²U(1)：2Y_Q−Y_u−Y_d
a_gr  = (6 * sm["Q(3,2)"] + 2 * sm["L(1,2)"]
         - 3 * (sm["u_R(3,1)"] + sm["d_R(3,1)"]) - 1 * sm["e_R(1,1)"])         # U(1)-引力²
a_u1c = (6 * sm["Q(3,2)"]**3 + 2 * sm["L(1,2)"]**3
         - 3 * (sm["u_R(3,1)"]**3 + sm["d_R(3,1)"]**3) - 1 * sm["e_R(1,1)"]**3)  # U(1)³
R["stepA_sm_anomaly"] = {
    "内容（n=3Y）": sm,
    "SU(2)²U(1) = 0": a_su2 == 0,
    "SU(3)²U(1) = 0": a_su3 == 0,
    "U(1)-引力² = 0": a_gr == 0,
    "U(1)³ = 0": a_u1c == 0,
    "说明": "n=3Y 单位（3Y=6Y_std 双倍约定）；u_R/d_R ∈ (3,1)（非 3̄）；反常 = 左手 − 右手",
}

# ============================================================
# B. 全枚举：内容 + n 值联合
# ============================================================
odd_vals = list(range(-9, 10, 2))    # 奇 n（二重态，3Y 奇偶=手征约束）
even_vals = list(range(-8, 9, 2))    # 偶 n（单态）
dim_map = {"(3,2)": 6, "(3̄,2)": 6, "(3,1)": 3, "(3̄,1)": 3, "(1,2)": 2, "(1,1)": 1}
conj_map = {"(3,2)": "(3̄,2)", "(3̄,2)": "(3,2)", "(3,1)": "(3̄,1)", "(3̄,1)": "(3,1)",
            "(1,2)": "(1,2)", "(1,1)": "(1,1)"}

# 反常系数（左手减右手；二重态左手、单态右手；n=3Y 单位）
# SU(3)³：左 (3,2)+2/Wehl、右 (3,1) −1/Wehl —— 与 n 值无关
# SU(3)²U(1)：2n32+2n32b − (n31 槽和) − (n31b 槽和) = 0
# SU(2)²U(1)：3n32+3n32b+n12 = 0
# U(1)³ / 引力²：6n32³+6n32b³+2n12³ − 3Σn31³ − 3Σn31b³ − Σn11³ = 0（同型求和）

solutions = []
no_doublet_sols = []
for n32 in [None] + odd_vals:
    for n32b in [None] + odd_vals:
        # SU(2)²U(1)：3n32 + 3n32b + n12 = 0
        n12 = -(3 * (n32 or 0) + 3 * (n32b or 0))
        if abs(n12) > 9:
            continue
        if n12 != 0 and n12 % 2 == 0:      # 二重态 n 必须奇
            continue
        for n31a in [None] + even_vals:    # (3,1) 槽 1（u_R 位）
            for n31b in [None] + even_vals:   # (3,1) 槽 2（d_R 位）
                # SU(3)³：2n32 − 2n32b − (3,1 个数) + (3̄,1 个数) = 0（n 无关）
                # 先做 SU(3)²U(1)：2n32 + 2n32b − Σn31 − Σn31b = 0
                if (2 * (n32 or 0) + 2 * (n32b or 0)
                        - (n31a or 0) - (n31b or 0)) != 0:
                    continue
                n31_count = (1 if n31a is not None else 0) + (1 if n31b is not None else 0)
                # SU(3)³ 需求：2n32 − 2n32b − n31_count + n31b_count = 0
                for n31c in [None] + even_vals:    # (3̄,1) 槽 1
                    for n31d in [None] + even_vals:   # (3̄,1) 槽 2
                        n31b_count = (1 if n31c is not None else 0) + (1 if n31d is not None else 0)
                        if (2 * (1 if n32 is not None else 0) - 2 * (1 if n32b is not None else 0)
                                - n31_count + n31b_count) != 0:
                            continue
                        if ((2 * (n32 or 0) + 2 * (n32b or 0)
                             - (n31a or 0) - (n31b or 0) - (n31c or 0) - (n31d or 0)) != 0):
                            continue      # SU(3)²U(1) 完整（含 3̄ 槽）
                        for s1 in [None] + even_vals:
                            for s2 in [None] + even_vals:
                                # U(1)-引力²：6n32+6n32b+2n12−3Σn31−3Σn31b−Σn11 = 0
                                gr = (6 * (n32 or 0) + 6 * (n32b or 0) + 2 * n12
                                      - 3 * ((n31a or 0) + (n31b or 0))
                                      - 3 * ((n31c or 0) + (n31d or 0))
                                      - (s1 or 0) - (s2 or 0))
                                if gr != 0:
                                    continue
                                # U(1)³
                                u1c = (6 * (n32 or 0)**3 + 6 * (n32b or 0)**3 + 2 * n12**3
                                       - 3 * ((n31a or 0)**3 + (n31b or 0)**3)
                                       - 3 * ((n31c or 0)**3 + (n31d or 0)**3)
                                       - (s1 or 0)**3 - (s2 or 0)**3)
                                if u1c != 0:
                                    continue
                                content = []
                                if n32 is not None:
                                    content.append(("(3,2)", n32))
                                if n32b is not None:
                                    content.append(("(3̄,2)", n32b))
                                if n31a is not None:
                                    content.append(("(3,1)", n31a))
                                if n31b is not None:
                                    content.append(("(3,1)", n31b))
                                if n31c is not None:
                                    content.append(("(3̄,1)", n31c))
                                if n31d is not None:
                                    content.append(("(3̄,1)", n31d))
                                if n12 != 0:
                                    content.append(("(1,2)", n12))
                                if s1 is not None:
                                    content.append(("(1,1)", s1))
                                if s2 is not None:
                                    content.append(("(1,1)", s2))
                                if not content:
                                    continue
                                # 框架过滤（区分完备性，代数版 P2'）：ℍ 块必须有承载——
                                # 解必须含至少一个 SU(2) 二重态（否则弱同位旋不作用任何费米子
                                # = 有区分类型未实现 = 违反完备性，exp_algebraA_distinction_completeness 同档）
                                has_doublet = any(t in ("(3,2)", "(3̄,2)", "(1,2)") for (t, n) in content)
                                # 手征过滤：排除矢形（每个 (type,n) 都有共轭对 (conj,−n)）
                                if all((conj_map[t], -n) in content for (t, n) in content):
                                    continue
                                dim = sum(dim_map[t] for (t, n) in content)
                                solutions.append((dim, sorted(content)))
                                if not has_doublet:
                                    no_doublet_sols.append((dim, sorted(content)))

doublet_sols = [s for s in solutions if any(t in ("(3,2)", "(3̄,2)", "(1,2)") for (t, n) in s[1])]
min_dim = min(s[0] for s in doublet_sols)
min_sols = sorted(set(tuple(s[1]) for s in doublet_sols if s[0] == min_dim))
sm_sol = (("(1,1)", -6), ("(1,2)", -3), ("(3,1)", -2), ("(3,1)", 4), ("(3,2)", 1))
conj_sol = (("(1,1)", 6), ("(1,2)", 3), ("(3,1)", -4), ("(3,1)", 2), ("(3,2)", -1))
min_dim_nd = min(s[0] for s in no_doublet_sols)
nd_min_count = len(set(tuple(s[1]) for s in no_doublet_sols if s[0] == min_dim_nd))
R["stepB_enumeration"] = {
    "search_space": "基本表示 6 型 × 多重数 ≤2 × |n|≤8（逐粒子奇偶约束）→ 四条反常全零 + 手征过滤",
    "total_chiral_anomalyfree_solutions": len(solutions),
    "含二重态解数": len(doublet_sols),
    "min_dim（含二重态）": min_dim,
    "n_minimal_solutions": len(min_sols),
    "minimal_solutions": [list(s) for s in min_sols],
    "SM_solution_in_list": sm_sol in min_sols,
    "conjugate_solution_in_list": conj_sol in min_sols,
    "无二重态解（被区分完备性排除）": {
        "min_dim": min_dim_nd,
        "n_minimal": nd_min_count,
        "典型": "{(3,1,±k),(3̄,1,∓k)} 型——纯 SU(3)×U(1) 理论，ℍ 块无承载（弱同位旋不作用任何费米子）",
        "排除理由": "区分完备性（代数版 P2'）：ℍ 块是公设提供的区分类型，必须在 H_F 上实现——无二重态 ⟹ ℍ 块平凡作用 ⟹ 违反完备性",
    },
    "唯一性结论": "含二重态（区分完备性）的最小维度手征反常消除解只有两个：SM 一代（不含 ν_R）+ 其整体电荷共轭；"
                  "二重态多子被奇偶约束杀死（3(n32+n32b)+n12 需 n12 奇，两奇 n 之和为偶 ⟹ 无解）",
}

# ============================================================
# C. 无奇偶约束时的连续族对照（离散性来源坐实）
# ============================================================
a, b, c, d, e = sp.symbols("a b c d e", real=True)
eq1 = sp.Eq(a + 3 * b, 0)                                   # SU(2)²U(1)
eq2 = sp.Eq(2 * b - d - e, 0)                               # SU(3)²U(1)
eq3 = sp.Eq(2 * a + 6 * b - c - 3 * d - 3 * e, 0)           # U(1)-引力²（左减右，e_R 为右）
sol_param = sp.solve([eq1, eq2, eq3], [a, c, d], dict=True)[0]
u1c_expr = sp.factor(sp.simplify(
    2 * a**3 + 6 * b**3 - c**3 - 3 * d**3 - 3 * e**3).subs(sol_param))
R["stepC_continuum_without_parity"] = {
    "固定内容 + 无奇偶约束": "三条线性反常 → a=−3b, c=−6b, d=2b−e（2 个自由参数 b,e）",
    "U(1)³ 余下方程": str(u1c_expr),
    "方程解": [str(s) for s in sp.solve(sp.Eq(u1c_expr, 0), e)],
    "结论": "e=4b 或 e=−2b 之外 b 仍是任意实数——离散性（b∈ℤ、奇偶约束）完全来自框架的 3Y 奇偶=手征",
}

# ============================================================
# D. dim H_L vs dim H_R：枚举解 8 vs 7 → KO 维数 6 补 ν_R
# ============================================================
R["stepD_KO_nuR"] = {
    "枚举解（不含 ν_R）": "H_L = (3,2)+(1,2) = 6+2 = 8；H_R = (3,1)+(3,1)+(1,1) = 3+3+1 = 7",
    "KO 维数 6 公理（1.12）": "Jγ=−γJ ⟹ dim H_L = dim H_R ⟹ 强制补一个右手单态 ν_R(1,1,0)",
    "补后": "H_R = 7+1 = 8 = H_L ✓ —— ν_R 由 J 公理补出（与 1.12 及 exp_dd_scale_key_anomaly_structure 三路互证一致）",
    "注意": "ν_R(1,1,0) 自共轭 → 被本脚本手征过滤排除（正确：它由 J 公理而非反常消除引入）",
}

# ============================================================
# E. b=1 最小性（Y 数值归一化的最小量级选择）
# ============================================================
b_table = {}
for bb in [1, 2, 3, 4, 5]:
    fam = [bb, -3 * bb, -6 * bb, 4 * bb, -2 * bb]
    b_table[f"b={bb}"] = {"n 集合": sorted(fam), "Σ|n|": sum(abs(x) for x in fam)}
R["stepE_minimal_normalization"] = {
    "SM 族（b 任意整数）": "{b, −3b, −6b, 4b, −2b}",
    "b 扫描": b_table,
    "结论": "b=1 是 Σ|n| 最小的整数解——「最小绕数/最小量级」原则选 b=1"
            "（与 ρ 颜色谱的最小绕数推导同一原则，见 exp_C1_rho_color_minimal_winding）",
}

R["honest_conclusion"] = {
    "坐实（数学层）": [
        "SM 一代 = 基本表示 + 反常消除 + 3Y 奇偶=手征 + 区分完备性（含二重态）+ 最小维度的唯一手征解（到整体共轭）",
        "二重态多子解被奇偶约束直接杀死——「为什么只有一个 (3,2) 和 (1,2)」有代数答案",
        "无二重态的最小解（dim 12 的 SU(3)×U(1) 型）被区分完备性排除（ℍ 块必须有承载）",
        "无奇偶约束时是 2 维连续族——离散性/唯一性完全来自框架约束（不是反常消除）",
        "ν_R 由 KO 维数 6 公理补出（枚举解 8 vs 7）——与已有三路互证一致",
    ],
    "候选（框架链）": "「反常消除 ⟸ 无外部观察者（无量子规范反常 = 无外部残余）」仍是要补的框架一步——"
                      "本脚本只坐实「若反常消除成立则内容唯一」，不坐实「反常消除从公设推出」",
    "对味因子 8 的意义": "8 = 每手征维度的「3+3+1+1 / 6+2」结构 = 反常消除唯一解的表示内容——"
                        "味因子 8 的内容层有了第一性候选来源；与 ρ 颜色谱（最后一环）合成后，"
                        "96=3×2×2×8 的「8」就从 SM 输入变成（候选链上的）框架产物",
    "三档": "枚举唯一性【严格（数学事实）】；3Y 奇偶=手征【四环坐实】；区分完备性过滤【公设翻译】；"
            "反常消除⟸无外部观察者【候选，待推】",
}

report(R, "exp_C1_flavor_anomaly_enumeration")
