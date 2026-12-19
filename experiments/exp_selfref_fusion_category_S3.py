"""
自指循环·不设限推进：DD 自反的 fusion category = Rep(S₃)，N 的角色 = 3（代）

承接 exp_selfref_loop_jones_index（一个观察者自指 = Jones 塔，index = 4cos²(π/(N+1))）。
本脚本攻「两个观察者（DD 自反）」的正确结构——不是 Jones index（那是单观察者），
而是 subfactor 的 bimodule = fusion category（现成数学，非「需要新数学」的设限）。

关键：框架已有的链「三个 Z₂ → Aut(Z₂×Z₂) = S₃」（su(3)=S₃ 的来源，1.9）直接给出
fusion category = Rep(S₃)：
  - S₃ 的 3 个共轭类（阶 1,2,3）= 3 个不可约表示 = 3 个简单对象；
  - 3 个简单对象 = 3 代（框架已坐实：代 = S₃ 共轭类）；
  - fusion rule：标准表示 2⊗2 = 1 ⊕ sign ⊕ 2；
  - 维数验算 1²+1²+2² = 6 = |S₃|。

结论：缺口三的「两个 N」（128=2⁷、96=3×2⁵）里，「3」（代）是结构确定的
（Rep(S₃) 的简单对象数 = S₃ 共轭类）；而 128 的「2⁷」（7 个自由度，审计已判错误计数）
与 96 的「2⁵=32」（一代费米子态数）是「别的计数」，不是「结构确定的 N 角色」。

诚实卡点：Rep(S₃) 给出「3 代」（角色，结构确定）；「128 还是 96」（绝对值）推不出
——因为无大无小（无绝对尺度）下 N 无绝对值，128/96 是候选计数不是结构。
"""
import sympy as sp
from experiments._common import report

R = {}

# ---------------------------------------------------------------------------
# (1) S₃ = Aut(Z₂×Z₂)（三个 Z₂ 的自同构，框架已坐实）
# ---------------------------------------------------------------------------
# Z₂×Z₂ 的 3 个非平凡元素 {a,b,ab}，自同构 = 3 个非平凡元素的置换 = S₃
# Aut(Z₂×Z₂) = GL(2,F₂)，|GL(2,F₂)| = (4-1)(4-2) = 6 = |S₃|
gl2f2_order = (2**2 - 1) * (2**2 - 2)
R["S3_from_three_Z2"] = {
    "Aut(Z2xZ2) = GL(2,F2)": "三个 Z₂ 的自同构 = 3 个非平凡元素的置换 = S₃",
    "|GL(2,F2)| = (2²-1)(2²-2)": int(gl2f2_order),
    "|S3|": 6,
    "match": bool(gl2f2_order == 6),
}

# ---------------------------------------------------------------------------
# (2) Rep(S₃) 的 3 个不可约表示（字符表）+ fusion rules
# ---------------------------------------------------------------------------
# S₃ 字符表：共轭类 {e, 转置(3个), 3-循环(2个)}
# 平凡 1: (1, 1, 1)；符号 sign: (1, -1, 1)；标准 2: (2, 0, -1)
chi1 = (1, 1, 1)
chi_sign = (1, -1, 1)
chi_std = (2, 0, -1)
class_sizes = (1, 3, 2)   # e, 转置(3), 3-循环(2)

# 正交性：Σ_class size·χ_i(c)χ_j(c) = |S₃| δ_ij
def inner(chi_a, chi_b):
    return sum(s * a * b for s, a, b in zip(class_sizes, chi_a, chi_b))

orth = {
    "trivial_trivial": inner(chi1, chi1) // 6,
    "sign_sign": inner(chi_sign, chi_sign) // 6,
    "std_std": inner(chi_std, chi_std) // 6,
    "trivial_sign": inner(chi1, chi_sign),
    "trivial_std": inner(chi1, chi_std),
}
R["Rep_S3_irreps"] = {
    "3_irreps": "平凡(1维) / 符号(1维) / 标准(2维) —— 3 个简单对象",
    "char_table": {"trivial": chi1, "sign": chi_sign, "standard2": chi_std},
    "orthogonality": orth,
    "orthogonal": all(v == 0 for k, v in orth.items() if "trivial_sign" in k or "trivial_std" in k),
}

# fusion rule：标准表示 2⊗2 = 1 ⊕ sign ⊕ 2
# 张量积分解：χ_std ⊗ χ_std = (4,0,1)，分解为 χ1 + χ_sign + χ_std
chi_std_sq = tuple(a * a for a in chi_std)          # (4,0,1)
chi_sum = tuple(a + b + c for a, b, c in zip(chi1, chi_sign, chi_std))  # (1+1+2, 1-1+0, 1+1-1) = (4,0,1)
R["fusion_rule"] = {
    "std_sq": chi_std_sq,
    "1_plus_sign_plus_std": chi_sum,
    "fusion_rule_2x2_equals_1_oplus_sign_oplus_2": bool(chi_std_sq == chi_sum),
}

# 维数验算：1² + 1² + 2² = 6 = |S₃|
dim_sum = 1**2 + 1**2 + 2**2
R["dimension_check"] = {
    "1²+1²+2²": dim_sum,
    "|S3|": 6,
    "match": bool(dim_sum == 6),
}

# ---------------------------------------------------------------------------
# (3) 3 个简单对象 = 3 代（S₃ 共轭类，框架已坐实）
# ---------------------------------------------------------------------------
R["three_generations"] = {
    "Rep_S3_simple_objects": 3,
    "S3_conjugacy_classes": "阶 1,2,3（3 个共轭类）",
    "generations = S3_conjugacy_classes": "框架已坐实（1.16 族维度、1.21 质量谱）：代 = S₃ 共轭类",
    "conclusion": "DD 自反的 fusion category = Rep(S₃)，N 的角色 = 3（代），结构确定",
}

# ---------------------------------------------------------------------------
# (4) 诚实卡点
# ---------------------------------------------------------------------------
R["honest_stuck_point"] = {
    "推出来": "Rep(S₃) 的 3 个简单对象 = 3 代（结构确定，不是数值巧合）",
    "推不出": "128（2⁷=错误计数，7 个自由度审计已判错）vs 96（3×2⁵=费米子维数）的「绝对值」——无大无小（无绝对尺度）下 N 无绝对值，128/96 是候选计数不是结构",
    "卡点定位": "不是「推不动 fusion category」（Rep(S₃) 现成、已推），而是「N 的绝对值在无大无小下本来就不该有」——3 代是角色（可推），128/96 是候选（不可推、不该推）",
    "不设限的边界": "这条线能推到的尽头 = 「3 代 = Rep(S₃) 简单对象」；再往下的「128 还是 96」是候选计数，不是结构边界，是公设（无绝对尺度）边界",
}
report(R, "exp_selfref_fusion_category_S3")
