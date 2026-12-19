"""
C-1 收口线 · 29.2 结构推导：7 = 3+3+1（Fano/三 Z₂ 轨道分解）+ 分裂三数（2026-12-18）

用户确认（已采纳）：7 和 3 是「分裂」的两个数，e^{λ_mod} 是一次分裂的尺度——
三个数全来自分裂：一次（尺度 e^{λ_mod}）、二分（方向数 7）、三代（类数 3）。
本刀补 7 的结构：S₃ = Aut(Z₂×Z₂)（系统侧两个 Z₂）作用在 7 个非平凡态上的轨道分解
⟹ 7 = 3（系统侧轨道）+ 3（系统 × s）+ 1（观察者侧 s 不动点）——三个Z₂唯一性（1.20）的 Fano 结构。
推导读数：无偏好 ⟹ 朝向在 7 个非平凡方向上的分摊 = e^{λ_mod}/7（每代一次尺度 ÷ 方向数）。
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}
# 7 个非平凡 Z₂³ 态（Γ,K,s 及其乘积）
I2 = np.eye(2)
sz = np.array([[1, 0], [0, -1]])
def kron3(a, b, c):
    return np.kron(np.kron(a, b), c)
Gamma = kron3(sz, I2, I2)
K = kron3(I2, sz, I2)
s = kron3(I2, I2, sz)
I8 = np.eye(8)
seven = {"Γ": Gamma, "K": K, "s": s, "ΓK": Gamma @ K, "Γs": Gamma @ s,
         "Ks": K @ s, "ΓKs": Gamma @ K @ s}

# S₃ 作用：GL(2,F₂) 置换 {Γ, K, ΓK}（系统侧），s 不动
# GL(2,F₂) 的 6 个矩阵对 (a,b) → 3 个非零向量 (1,0),(0,1),(1,1) 的置换
import itertools
F2 = [0, 1]
perms = set()
for a, b, c, d in itertools.product(F2, repeat=4):
    if (a * d - b * c) % 2 != 0:
        img = [((a * v[0] + b * v[1]) % 2, (c * v[0] + d * v[1]) % 2)
               for v in [(1, 0), (0, 1), (1, 1)]]
        perms.add(tuple([(1, 0), (0, 1), (1, 1)].index(v) for v in img))
perms = sorted(perms)

# 轨道分解：把 {Γ,K,ΓK}（系统三态）和 {Γs,Ks,ΓKs}（系统×s）分别看成轨道
orbits = {
    "系统侧 {Γ, K, ΓK}（S₃ 传递作用）": ["Γ", "K", "ΓK"],
    "系统×s {Γs, Ks, ΓKs}（同构轨道）": ["Γs", "Ks", "ΓKs"],
    "观察者侧 {s}（不动点）": ["s"],
}
# 验证：S₃ 对系统侧三态的作用是传递的（任一态可达任一态）
def apply_perm(name, perm):
    vec = (1, 0) if name == "Γ" else (0, 1) if name == "K" else (1, 1)
    p = perms[perm]   # perm = S₃ 元素序号
    # 直接算：S₃ 的置换作用于 (1,0),(0,1),(1,1)
    v = [(1, 0), (0, 1), (1, 1)][p[["Γ", "K", "ΓK"].index(name)]]
    return ["Γ", "K", "ΓK"][[(1, 0), (0, 1), (1, 1)].index(v)]

# 传递性：从 Γ 出发可达 K 和 ΓK
reachable = set()
from_Gamma = []
for p in perms:
    idx = p[0]  # Γ=(1,0) 的像
    target = ["Γ", "K", "ΓK"][idx]
    from_Gamma.append(target)
    reachable.add(target)
R["orbit_structure"] = {
    "7 = 3+3+1": orbits,
    "S₃ 传递性（Γ 的轨道覆盖 {Γ,K,ΓK}）": sorted(reachable) == sorted(["Γ", "K", "ΓK"]),
    "与三个Z₂唯一性（1.20）一致": "系统侧两个 Z₂（Γ,K）→ S₃；观察者侧一个 s（不动点）",
    "Fano 结构": "7 点 = 3+3+1（族维度坐实：Fano 7 点 = 3+3+1）",
}

# 推导读数（结构先行版）
lam_mod = 5.32
R["derivation_reading"] = {
    "分裂三数": {
        "一次（尺度）": f"e^{{λ_mod}} = {np.exp(lam_mod):.1f}（1.28 质量指数）",
        "二分（方向数）": "7 = 3+3+1 = Z₂³ 非平凡态数（缺口 15 + Fano）",
        "三代（类数）": "3 = S₃ 共轭类（代）",
    },
    "机制": "无偏好 ⟹ 朝向（上下劈裂）在 7 个非平凡方向上分摊 ⟹ 每方向朝向差 = e^{λ_mod}/7（每代）；"
            "重代（3-循环）叠加颜色 ×3（族维度坐实）",
    "结构等式候选": "ln(m_up/m_down)(n) = ln R1 + (n−1)(λ_mod − ln 7) + θ(n−2)·ln 3",
    "离公设推导还差": "「朝向总量 = e^{λ_mod}」的识别（为什么劈裂继承质量指数）——最后一步",
}
R["honest_conclusion"] = {
    "坐实": "7 = 3+3+1 轨道分解（S₃ 传递性数值验证）+ 三数来源标注（全部框架坐实量）",
    "候选": "「无偏好 ⟹ 7 方向分摊」的机制（ρ=C/λ、Haar 的第三表现——均匀分摊）——结构先行读数",
    "最后一步": "「朝向总量 = e^{λ_mod}」的识别——语义层（朝向=偏好=观察的朝向，随一次尺度增长）",
    "三档": "轨道分解【严格】；分摊机制【候选读数】；朝向=质量指数【待用户语义裁决】",
}
report(R, "exp_C1_fano_orientation")
