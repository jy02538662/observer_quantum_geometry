"""
C-1 审计 · 96 与 128 的结构关系 + Jones 谱成员性（负路径，2026-12-18）

问题（笔记「从R推出D」§12.3 C-1 出路）：dim H_F=96 与框架 N_int=128 之间有没有
「只用框架对象」的结构桥？每个候选桥过 AGENTS 三问：
  ① 两个量作用在同一个对象上吗？
  ② 计数（自由度/状态/元素）对吗？
  ③ 是「先有结构等式」还是「先有数、再找表达式」？

本脚本四件事：
  1. 因子分解溯源表：96 = 3·2⁵ 逐因子的「框架 vs SM 内容」出处
  2. Jones index 谱 {4cos²(π/(m+1))} 的有理值枚举（负路径：4/3、3/4 是否在谱里）
  3. dim M_N = N² 是否等于塔的 index（负路径：N≥2 无解，符号坐实）
  4. 候选桥逐条过三问（96=3·2⁷/4、128−96=32、3∈Jones谱等）——标【候选观察】不解读

诚实纪律（AGENTS 第 7 条）：候选连接先过三问，任一不过就是候选不是结果；
「同值巧合」（如 5=|S₃ 非平凡元素| 与 m=5 给 index=3）只记录、不解读。
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ============================================================
# (1) 因子分解溯源表
# ============================================================
R["factor_provenance"] = {
    "dim_HF": "96 = 3 × 2 × 2 × 8 = 3·2⁵",
    "factor_3": {
        "value": 3, "meaning": "代 = S₃ 共轭类 = Rep(S₃) 简单对象数", "source": "框架（1.16/1.21 族维度候选结构）",
    },
    "factor_2_K": {"value": 2, "meaning": "粒子/反粒子 = 复共轭 K（Z₂）", "source": "框架（1.12 J 实结构要求）"},
    "factor_2_Gamma": {"value": 2, "meaning": "左/右 = 手征 Γ（Z₂）", "source": "框架（1.11/1.12 KO 维数公理）"},
    "factor_8_flavor": {
        "value": 8, "meaning": "味 = 3色×2弱二重态 + 2轻子二重态 = 3+3+1+1",
        "source": "SM 场内容（Q_L,u_R,d_R,L_L,e_R,ν_R 的表示维数），非框架推导",
    },
    "flag_8_vs_8": "「味 8」与「dim su(3)=8（伴随）」同值——两个不同对象撞同一个 8，【同值巧合，不解读】（AGENTS 三问①）",
    "one_gen_weyl": "16 = 6+3+3+2+1+1 = 2⁴（和恰好是 2 的幂——同值巧合，不解读）",
    "summary": "96 的 3×2×2 三个因子是框架对象，最后一个因子 8 是 SM 内容 —— C-1 循环性的精确落点",
}

# ============================================================
# (2) Jones index 谱的有理值枚举（sympy 精确判定，Niven 型分类）
# ============================================================
# 定理：4cos²(π/(m+1)) ∈ ℚ ⟺ cos(π/(m+1))² ∈ ℚ ⟺ m+1 ∈ {3,4,6}（m≥2 范围），
#       值 = {1, 2, 3}；4 是 m→∞ 渐近值（有限 m 永不到）；黄金比² (m=4 时) 等是无理的。
# 数值上用 sp.nsimplify 精确判定 Rational（避免连分数收敛项误判）。
rational_hits = []
values = {}
for m in range(2, 301):
    expr = sp.nsimplify(4 * sp.cos(sp.pi / (m + 1)) ** 2)
    if isinstance(expr, sp.Rational):
        rational_hits.append([m, int(expr.p), int(expr.q)])
    if m <= 8:
        values[f"m={m} (N={m-1})"] = {"index": float(4 * np.cos(np.pi / (m + 1)) ** 2)}

R["jones_rational_spectrum"] = {
    "spectrum": "index = 4cos²(π/(m+1))，m=N+1≥3",
    "exact_classification": "4cos²(π/(m+1)) 有理 ⟺ m+1∈{3,4,6}（cos²(π/n) 的 Niven 型分类）⟹ 有理值 {1,2,3}；"
                           "4 是 m→∞ 渐近值（有限 m 永不到）；黄金比²=(3+√5)/2 等均无理（nsimplify 精确排除连分数收敛项）",
    "rational_indices_found_m2_300": rational_hits,
    "small_values": values,
}

# 具体候选比值是否在谱里（符号精确：cos(π/(m+1)) = √(r/4) 需要 m 整数）
def in_spectrum(r, m_max=10 ** 6):
    """r = 4cos²(π/(m+1)) 是否有整数解 m≥2。符号：cos=√(r/4) 需 √(r/4) 是 cos 有理角值。"""
    import math
    if r > 4.0 or r < 0.0:
        return None
    theta = math.acos(math.sqrt(r / 4.0))   # π/(m+1)
    if theta <= 0:
        return None
    m_float = math.pi / theta - 1.0
    m = int(round(m_float))
    if m >= 2 and abs(4.0 * math.cos(math.pi / (m + 1)) ** 2 - r) < 1e-10:
        return m
    return None

membership = {}
for r_name, r_val in [("4/3", 4 / 3), ("3/4", 3 / 4), ("3", 3.0), ("2", 2.0), ("4", 4.0), ("96/128", 0.75)]:
    m_sol = in_spectrum(r_val)
    membership[r_name] = f"m={m_sol}（在谱内）" if m_sol else "不在谱内（无整数 m）"

R["candidate_ratio_membership"] = {
    "question": "96 与 128 的比值（3/4、4/3）及其他候选数是否在 Jones index 谱里",
    "results": membership,
    "verdict": "96/128=3/4 ∉ 谱、128/96=4/3 ∉ 谱 —— 「两个 N 的比值 = Jones index」的直接候选不成立；"
               "3 ∈ 谱（m=5，δ=√3）与 4=渐近 index 在谱侧，但桥的「2⁵=32」不在框架里（见因子表）",
}

# ============================================================
# (3) dim M_N = N² 是否等于塔 index（负路径，符号坐实）
# ============================================================
# N² = 4cos²(π/(m+1)) ⟹ cos(π/(m+1)) = N/2。N≥2 ⟹ N/2≥1 ⟹ 只有 cos=1 ⟹ m→∞（非有限）
# 数值穷举确认：N=1..50 × m=2..200 无命中（除 N=1, m=2）
hits = []
for N in range(1, 51):
    for m in range(2, 201):
        if abs(N * N - 4.0 * np.cos(np.pi / (m + 1)) ** 2) < 1e-12:
            hits.append((N, m))
R["dim_MN_vs_index"] = {
    "question": "dim M_N = N² 是否落在 Jones index 谱 {4cos²(π/(m+1))}",
    "symbolic_argument": "N²=4cos²(π/(m+1)) ⟹ cos(π/(m+1))=N/2；N≥2 时 N/2≥1，只有 cos=1（m→∞，非有限 m）⟹ 无解",
    "numeric_scan_N1_50_m2_200_hits": hits,
    "conclusion": "dim M_N 从来不是塔的 index（除平凡 N=1,M₁=ℂ,m=2,index=1）——「N²=index」这条候选桥不存在",
}

# ============================================================
# (4) 候选桥过三问
# ============================================================
R["candidate_bridges"] = {
    "B1_96=3·2⁵": {
        "statement": "96 = |S₃ 共轭类| × 2⁵，2⁵=32=一代±反粒子",
        "三问": "① 对象混（S₃ 类 3 × H_F 内容 32）✗；② 计数对（32=2×16=K×Γ×8）✓；③ 先有数（8 是 SM 内容）✗",
        "verdict": "【候选观察，不解读】——2⁵ 的「8」无框架来源",
    },
    "B2_96=3·128/4": {
        "statement": "96 = 3 × 128 / lim-index（lim index=4，δ(128)²=3.9976 差 0.06%）",
        "数值": f"3×128/δ(128)² = {3*128/(4*np.cos(np.pi/129)**2):.3f}",
        "三问": "① 对象混（S₃ 类 × 行为空间 / 塔 index）✗；③ 先有 96 再找 3/4 ✗",
        "verdict": "【候选观察，不解读】——盯数风险（AGENTS 第 7 条 ③）",
    },
    "B3_128−96=32": {
        "statement": "128 − 96 = 32 = 2⁵ = 一代±反粒子",
        "三问": "③ 先有数 ✗；32 的 8 是 SM 内容 ✗",
        "verdict": "【同值巧合候选，不解读】",
    },
    "B4_3∈Jones谱": {
        "statement": "3 = 4cos²(π/6)（m=5）——「代 3」是有理 Jones index 之一；5=|S₃ 非平凡元素| 与 m=5 同值",
        "三问": "① 对象不同（塔 index vs 代数）✗；同值巧合（AGENTS 第 7 条 ① 教训）",
        "verdict": "【同值巧合，记录不解读】——但「3 是有理 Jones index」本身是严格事实（谱枚举坐实）",
    },
}

R["honest_conclusion"] = {
    "坐实的事实": [
        "有理 Jones index 只有 {1,2,3}（m=2,3,5），4 是渐近值（有限 m 永不到）——枚举 m≤300 坐实",
        "dim M_N=N² ∉ Jones 谱（N≥2 无解，符号+数值双坐实）",
        "96 与 128 的比值 3/4、4/3 ∉ Jones 谱——「比值=Jones index」的直接候选不成立",
    ],
    "C-1 结论": "96 与 128 之间目前【没有】只用框架对象的结构桥：3×2×2 是框架因子、8 是 SM 内容；"
                "所有候选桥（96=3·2⁷/4、128−96=32、3∈谱）都过不了三问 → 96 无法从 128 结构推出。"
                "「N=96」保持【假设】，出路 = 给味因子 8 找框架来源（代数 A 表示内容的第一性推导），"
                "这是含源 EH 环①（代数 A 三代 Yukawa 谱）的同一缺口。",
}

report(R, "exp_C1_N96_structure")
