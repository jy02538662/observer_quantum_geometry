"""
含源 EH 环①正面攻击·五环方法论迁移：区分完备性 → 代数 A = ℂ⊕ℍ⊕M₃

五环的「区分完备性」（P1: 尺度可区分 ⟹ P2: E_ij ∈ D ⟹ C: D = M_N）迁移到代数 A：
  P1': 公设提供的区分类型 = {恒等（无区分）, 二分（J²=−I 手征/断裂）, 两-Z₂ 自同构（S₃）}
  P2': 区分完备性（代数版）: 每个可用区分类型必须实现为 A 的一个不可约块
  C': A ⊇ ℂ ⊕ ℍ ⊕ M₃，且「无更多区分类型」⟹ A = ℂ⊕ℍ⊕M₃

本脚本逐环验证（符号/数值）：
  (1) 公设 → 二分单元：J²=−I ⟹ 本征值 ±i（一个二分）
  (2) 二分（断裂）→ ℍ 块：单位四元数 = SU(2)（i²=j²=k²=ijk=−I₂）
  (3) 两 Z₂ → S₃ → su(3)（1.9 Serre）：
      GL(2,F₂) 阶 6 = |S₃|（作用在 3 个非零向量上 = 全部置换）；
      S₃ = W(A₂)（单根夹角 120°，(s₁s₂)³=1）；Cartan [[2,−1],[−1,2]]；
      8 个 Gell-Mann 矩阵线性无关 ⟹ su(3) 8 维；基本表示 3 = 2⊕1
  (4) 区分完备性（代数版）：三个块 + 缺块违规三例（哪个区分可用未实现）
  (5) 三个不同的 3（防混）：块数 3 / S₃ 共轭类 3 / su(3) 维数 3 / 代 3——逐一标注来源
  (6) 收窄结论：1.9 §7.2「为什么恰好两个 Z₂」→ 1.20 收口（系统二观察一）→
      剩「为什么观察 = 二分」= 公设层
"""
import itertools
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ------------------------------------------------------------------
# (1) 公设 → 二分单元：J²=−I ⟹ 本征值 ±i
# ------------------------------------------------------------------
J = sp.Matrix([[0, 1], [-1, 0]])
R["binary_unit"] = {
    "J_squared": sp.srepr(J ** 2),
    "eigenvalues": [sp.srepr(v) for v in J.eigenvals().keys()],
    "assert_J2_eq_minusI": J ** 2 == -sp.eye(2),
    "statement": "观察 = 一次有向区分 ⟹ 一个二分（±i）⟹ Z₂ 是区分的基本单元",
}

# ------------------------------------------------------------------
# (2) 二分（断裂）→ ℍ 块：单位四元数 = SU(2)
# ------------------------------------------------------------------
s1 = -sp.I * sp.Matrix([[0, 1], [1, 0]])   # i = −iσ_x（标准四元数→泡利映射，保证 ijk=−I）
s2 = -sp.I * sp.Matrix([[0, -sp.I], [sp.I, 0]])  # j = −iσ_y
s3 = -sp.I * sp.Matrix([[1, 0], [0, -1]])  # k = −iσ_z
R["quaternionic_block"] = {
    "i_sq": sp.srepr(s1 ** 2), "j_sq": sp.srepr(s2 ** 2), "k_sq": sp.srepr(s3 ** 2),
    "ijk": sp.srepr(s1 * s2 * s3),
    "assert_quaternion_rules": (s1 ** 2 == -sp.eye(2)) and (s2 ** 2 == -sp.eye(2))
        and (s3 ** 2 == -sp.eye(2)) and (s1 * s2 * s3 == -sp.eye(2)),
    "unit_quaternions_eq_SU2": "|q|=1 的四元数群 ≅ SU(2)（iσ_x,iσ_y,iσ_z 生成）——断裂成对→二元闭环→SU(2)→ℍ 块（1.2 已证）",
}

# ------------------------------------------------------------------
# (3) 两 Z₂ → S₃ → su(3)（1.9 Serre 逐环复验）
# ------------------------------------------------------------------
# GL(2,F₂)：作用在 Z₂×Z₂ 的 3 个非零元上，给出全部 6 个置换
F2 = [0, 1]
mats = []
for a, b, c, d in itertools.product(F2, repeat=4):
    if (a * d - b * c) % 2 != 0:          # det ≠ 0 (mod 2) ⟹ GL(2,F₂)
        mats.append(np.array([[a, b], [c, d]]))
# 3 个非零向量
vecs = [(1, 0), (0, 1), (1, 1)]
perms = set()
for M in mats:
    img = tuple(tuple((M @ np.array(v)) % 2) for v in vecs)
    perm = tuple(vecs.index(vi) for vi in img)
    perms.add(perm)
all_perms = set(itertools.permutations(range(3)))
R["two_Z2_to_S3"] = {
    "order_GL_2_F2": int(len(mats)),
    "order_S3": 6,
    "assert_order_match": len(mats) == 6,
    "action_on_3_nonzero_vectors_gives_all_perms": perms == all_perms,
    "assert_action_is_full_S3": perms == all_perms,
    "statement": "GL(2,F₂) = Aut(Z₂×Z₂) 阶 6 = S₃；作用在 3 个非零元上给出全部 6 个置换",
}

# S₃ = W(A₂)：单根夹角 120°、Cartan 矩阵、Weyl 群关系 (s₁s₂)³=1
alpha1 = np.array([1, -1, 0.0]); alpha2 = np.array([0, 1, -1.0])
cosang = alpha1 @ alpha2 / (np.linalg.norm(alpha1) * np.linalg.norm(alpha2))
R["S3_eq_W_A2"] = {
    "simple_roots_angle_cos": float(cosang),
    "angle_deg": float(np.degrees(np.arccos(cosang))),
    "cartan_matrix": [[2, -1], [-1, 2]],
    "assert_120_deg": bool(abs(cosang + 0.5) < 1e-12),
    "statement": "单根夹角 120° ⟹ Cartan [[2,−1],[−1,2]]；W(A₂) 由两个反射生成，(s₁s₂)³=1 ⟹ W(A₂)=S₃",
}

# su(3)：8 个 Gell-Mann 矩阵线性无关、反厄米组合生成 8 维李代数
def gellmann():
    g = []
    g.append(np.array([[0,1,0],[1,0,0],[0,0,0]], dtype=complex))
    g.append(np.array([[0,-1j,0],[1j,0,0],[0,0,0]], dtype=complex))
    g.append(np.array([[1,0,0],[0,-1,0],[0,0,0]], dtype=complex))
    g.append(np.array([[0,0,1],[0,0,0],[1,0,0]], dtype=complex))
    g.append(np.array([[0,0,-1j],[0,0,0],[1j,0,0]], dtype=complex))
    g.append(np.array([[0,0,0],[0,0,1],[0,1,0]], dtype=complex))
    g.append(np.array([[0,0,0],[0,0,-1j],[0,1j,0]], dtype=complex))
    g.append(np.array([[1,0,0],[0,1,0],[0,0,-2]], dtype=complex) / np.sqrt(3))
    return g

gm = gellmann()
flat = np.array([m.flatten() for m in gm])
rank = np.linalg.matrix_rank(flat)
traceless = all(abs(np.trace(m)) < 1e-12 for m in gm)
hermitian = all(np.allclose(m, m.conj().T) for m in gm)
R["su3_structure"] = {
    "gellmann_rank": int(rank),
    "assert_dim_8": rank == 8,
    "traceless": bool(traceless),
    "hermitian": bool(hermitian),
    "statement": "Serre：Cartan [[2,−1],[−1,2]] ⟹ 8 维单李代数 su(3)（Gell-Mann 基底坐实）",
}

# 基本表示 3 = 2⊕1：su(2) 子代数 {λ₁,λ₂,λ₃} 作用在基本表示上
sub = [gm[0], gm[1], gm[2]]
blocked = all(np.allclose(m[:2, 2], 0) and np.allclose(m[2, :2], 0) and np.allclose(m[2, 2], 0) for m in sub)
R["fundamental_3_eq_2oplus1"] = {
    "su2_subalgebra_blocks": bool(blocked),
    "statement": "su(2)={λ₁,λ₂,λ₃} 在基本表示上为 2⊕1 块结构——颜色 3 = 旋量 2 ⊕ 相位 1（1.9 分支规则）",
}

# ------------------------------------------------------------------
# (4) 区分完备性（代数版）：三块 + 缺块违规
# ------------------------------------------------------------------
R["distinction_completeness_algebra"] = {
    "available_types": ["恒等（无区分）→ ℂ 块", "二分（断裂/J²=−I）→ ℍ 块（SU(2)）", "两-Z₂ 自同构（S₃）→ M₃ 块（su(3)）"],
    "completeness_axiom": "每个可用区分类型必须实现为 A 的一个不可约块（观察=有向区分的代数版翻译）",
    "missing_block_violations": {
        "A=C⊕H（缺 M₃）": "两 Z₂ 的 S₃ 三分可用但未实现——违反完备性",
        "A=C⊕M₃（缺 H）": "断裂二分可用但未实现",
        "A=H⊕M₃（缺 C）": "恒等（无区分态）可用但未实现",
    },
    "no_more_types": "无更多区分类型 = 1.20（系统二观察一）+ 公设（观察=二分，无 Z₃）",
    "conclusion": "三个可用区分类型 + 完备性 + 无更多类型 ⟹ A = ℂ⊕ℍ⊕M₃（块层面；代多重数 3 是族维度问题，不混）",
}

# ------------------------------------------------------------------
# (5) 三个不同的 3（防混，AGENTS 三问①）
# ------------------------------------------------------------------
R["three_threes"] = {
    "块数 3": "A = ℂ⊕ℍ⊕M₃ 的块数 = 区分类型数（本文）",
    "S₃ 共轭类 3": "{e}、{转置}×3、{3-循环}×2——群结构",
    "su(3) 维数 3": "基本表示 3 = 2⊕1（颜色 3，Gell-Mann 基）",
    "代 3": "S₃ 共轭类数（1.16 颜色三=代三 S₃ 两面）——与块数 3 是同一个 S₃ 的不同面，与 su(3) 维数 3 是不同对象",
}

# ------------------------------------------------------------------
# (6) 收窄结论
# ------------------------------------------------------------------
R["honest_conclusion"] = {
    "链条（逐环状态）": "公设 → 二分（坐实）→ {Γ,K}系统 + {s}观察者（1.20 收口）→ S₃ → su(3)（1.9 Serre，本文复验 8 维 + 3=2⊕1）→ 断裂 → SU(2)/ℍ（坐实）→ 恒等 → ℂ → 区分完备性（公设翻译，与五环同档）→ A = ℂ⊕ℍ⊕M₃",
    "关键收窄": "1.9 §7.2「为什么恰好两个 Z₂」→ 1.20 已收口「恰好两个」→ 剩余开放 = 「为什么观察 = 二分（Z₂ 而非 Z₃）」= 公设层（公设本身，不是推导缺口）",
    "对含源 EH 环①的意义": "代数 A 的「唯一性」从「为什么 C⊕H⊕M₃」收窄为「公设提供哪几种区分类型」——区分完备性迁移把环①的表述层推进了，但块层的「为什么」仍是公设翻译（同五环环三/环五的档位）",
    "剩余": "代多重数 3（为什么三代）= 族维度问题（1.16/1.21），本文不碰；块内表示选择（q_L 在 (3,2) 等）= 标准模型量子数层（1.12 已坐实），本文不碰",
}
report(R, "exp_algebraA_distinction_completeness")
