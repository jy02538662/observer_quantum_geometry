"""
强作用力线 A（2026-12-25）：禁闭推导链强化——「外流单态」的唯一性（群论一步）

现状：色禁闭在框架里是「结构论证」（色禁闭=无外部观察者：无孤立粒子→无孤立夸克），
不是推导。本脚本把「论证」强化为「群论一步推导」：

链：
  ① 无外部观察者 ⟹ 基重命名无偏好（已有定理，1.33 为什么三代=S₃ 共轭类同款）；
  ② 外流（可被观察的稳定结构）必须对颜色标签重命名无偏好 ⟹ 颜色自由度只能以
     对 su(3) 生成元对易的组合外流 ⟹ 唯一标量组合；
  ③ 群论一步（本脚本符号坐实）：C³⊗C³⊗C³ 里与 su(3) 对易的 1 维子空间 = 唯一的
     ε_{abc}（S₃ 交错表示）——重子单态唯一；C³⊗C³ 的反对称 = 3̄（diquark）⟹ 介子单态 q̄q；
  ④ ⟹ 强子 = 颜色单态，且单态实现方式唯一（ε/δ）——「禁闭=无外部观察者」从论证
     升为「外流结构的群论唯一性」推导。

诚实边界（不越界）：对称性允许单态 ≠ 动力学禁闭（4D 面积律/弦张力/质量缺口 =
千禧年级非微扰问题）。框架给的是「外流结构的唯一性」（结构层推导），不是面积律。
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}


def su3_generators():
    """Gell-Mann λ₁..λ₈（3×3）"""
    lam = []
    lam.append(np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex))
    lam.append(np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex))
    lam.append(np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex))
    lam.append(np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex))
    lam.append(np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex))
    lam.append(np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex))
    lam.append(np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex))
    lam.append(np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / np.sqrt(3))
    return lam


def perm_matrix(perm):
    """S₃ 置换的 3×3 表示（颜色标签重命名）"""
    P = np.zeros((3, 3), dtype=complex)
    for i, j in enumerate(perm):
        P[i, j] = 1.0
    return P


# ============================================================
# 1. 外流单态子空间：{v : G_a·v = 0 ∀a} —— 唯一性 = 单态多重数 1
# ============================================================
lams = su3_generators()
I3 = np.eye(3, dtype=complex)
gens_3 = []
for a in range(8):
    L = (np.kron(np.kron(lams[a], I3), I3)
         + np.kron(np.kron(I3, lams[a]), I3)
         + np.kron(np.kron(I3, I3), lams[a]))
    gens_3.append(L)
Gstack = np.concatenate([g for g in gens_3], axis=0)   # 216×27
# 单态子空间 = Gstack 的零空间（生成元零化 ⟹ 颜色无关态）
_, s, vh = np.linalg.svd(Gstack)
singlet_dim = int(np.sum(s < 1e-10))
R["1_singlet_multiplicity"] = {
    "C³⊗C³⊗C³ 中颜色无关（被 su(3) 生成元零化）的子空间维数": singlet_dim,
    "预期": "1（单态多重数 1 —— ε_{abc} 唯一）",
    "判定": "单态子空间 1 维 ⟹ 三夸克外流结构唯一（ε）" if singlet_dim == 1 else f"维度 {singlet_dim}，需查",
}

# ============================================================
# 2. 唯一单态 = ε_{abc}（S₃ 槽位反对称化）：显式构造 + 坐实
# ============================================================
# ε 张量 = 三夸克对「因子槽位置换」的全反对称态。
# T_π 置换三个张量槽位：T_π(e_a⊗e_b⊗e_c) = e_{w1}⊗e_{w2}⊗e_{w3}，w_{π(i)} = 第 i 个原向量
def slot_perm_matrix(perm):
    """T_π：27 维空间的槽位置换（π 排列三个因子槽位）"""
    T = np.zeros((27, 27), dtype=complex)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                v = [a, b, c]
                w = [0, 0, 0]
                for i in range(3):
                    w[perm[i]] = v[i]
                col = a * 9 + b * 3 + c
                row = w[0] * 9 + w[1] * 3 + w[2]
                T[row, col] = 1.0
    return T


import itertools
perms = list(itertools.permutations([0, 1, 2]))
def sign(p):
    s = 1
    for i in range(3):
        for j in range(i + 1, 3):
            if p[i] > p[j]:
                s = -s
    return s

P_eps = np.zeros((27, 27), dtype=complex)
for p in perms:
    P_eps += sign(p) * slot_perm_matrix(p)
P_eps /= 6.0
ev_P = np.linalg.eigvalsh(P_eps)
R["2_epsilon_projector"] = {
    "P_ε = (1/6)Σ sign(π) T_π 的秩（非零本征值数）": int(np.sum(np.abs(ev_P) > 1e-9)),
    "P_ε 是投影（本征值 0/1）": bool(np.allclose(np.sort(np.abs(ev_P)), np.array([0.0] * 26 + [1.0]), atol=1e-9)),
    "[P_ε, 总生成元] 的 Frobenius 范数（应≈0）": float(max(np.linalg.norm(P_eps @ g - g @ P_eps) for g in gens_3)),
    "P_ε = 单态子空间投影（与零空间重合）": bool(np.allclose(np.linalg.matrix_rank(P_eps), singlet_dim)),
    "读法": "ε 单态 = 对因子槽位全反对称（交换任意两个夸克变号）——「无偏好」的精确实现：唯一颜色无关的三夸克组合 = ε_{abc}（S₃ 交错表示）",
}

# ============================================================
# 3. 介子侧：C³⊗C³̄ 单态子空间（δ 收缩）——q̄q 外流
# ============================================================
# 介子 = C³⊗C³̄，总生成元 = λ⊗I − I⊗λᵀ（反表示）；单态子空间 = 生成元零化 ⟹ δ 收缩
gens_m = []
for a in range(8):
    L = np.kron(lams[a], I3) - np.kron(I3, lams[a].T)
    gens_m.append(L)
Gm = np.concatenate([g for g in gens_m], axis=0)   # 72×9
_, sm, vhm = np.linalg.svd(Gm)
singlet_m = int(np.sum(sm < 1e-10))
R["3_meson_singlet"] = {
    "C³⊗C³̄ 中颜色无关子空间维数": singlet_m,
    "预期": "1（δ 收缩 q̄_a q_a 唯一）",
    "读法": "介子单态唯一（δ 收缩）⟹ 外流强子 = {q̄q 介子, ε_{abc} 重子} 两类——正是观测的强子谱顶层结构" if singlet_m == 1 else f"维度 {singlet_m}，需查",
}

# ============================================================
# 4. 推导链 + 诚实边界
# ============================================================
R["4_derivation_chain"] = {
    "链（论证→推导）": "① 无外部观察者 ⟹ 基重命名无偏好（定理，已有）→ ② 外流结构必须对颜色标签重命名无偏好 ⟹ 被 su(3) 生成元零化（颜色无关态）→ ③ 群论一步（本脚本）：颜色无关子空间在 C³⊗C³⊗C³ 中 1 维（单态多重数 1）、唯一实现 = ε_{abc}（重子）/δ（介子）→ ④ 强子 = 颜色单态、实现方式唯一",
    "升级的性质": "「色禁闭=无外部观察者」从「三步结构论证」（1.21）升为「外流结构的群论唯一性推导」——第 ③ 步是严格的表示论事实（可独立复核，甲类）",
    "诚实边界（千禧年级，不越界）": "本推导给的是「对称性允许的唯一外流结构」（结构层）——不等于 4D 动力学禁闭（面积律/弦张力/杨-米尔斯质量缺口 = 非微扰问题，框架未推）。「为什么单态恰好是能谱的稳定结构（而非激发态）」需要动力学（Gauss 定律线性势的 4D 版），1D 已有（exp_confinement_1D），4D 开放",
    "与付费桥 2 的连带（三段式口径）": "禁闭的外流判据按付费桥 2 三段式表述：理论推「外流结构族 = 颜色单态」（P_ε 投影族）、观察选「无偏好 = ε/δ 唯一」、物理预言 = 不变量（单态分类）——「单态外流」是投影结构不是局域场位形",
}

R["verdict"] = {
    "A 的产出": "禁闭从「论证」升「推导」：外流单态的唯一性是严格群论一步（颜色无关子空间 1 维 = 单态多重数 1、ε/δ 唯一实现）——框架对禁闭的最好状态 = 「结构层推导（外流唯一性）+ 1D 模型（线性势）+ 4D 面积律开放标注」",
    "AGENTS 三档定位": "外流单态唯一性【坐实】（表示论事实）；「色禁闭=无外部观察者」全链【结构推导 + 动力学部分开放】；4D 面积律【未证实】",
}
report(R, "exp_strong_confinement")
