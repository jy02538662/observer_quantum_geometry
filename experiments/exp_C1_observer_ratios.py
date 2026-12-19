"""
C-1 翻转线 · 观察者比值靶子：Z₂³ 空间上「观察者基 vs S₃ 类基」的结构旋转 + 比值候选（2026-12-18）

用户问题：29.2/θ₁₂ 是观察者侧的测量数值 ⟹ 能否归到观察者结构的比值（N=128 组合核心实物版）？
本刀两件事：
  A. 结构旋转（结构先行）：8 维 Z₂³ 空间（3 qubit，收口刀实物版）上，
     观察者基（计算基/比特串）与代基（S₃ 类基 = 置换 3 qubit 的不变子空间）之间的规范角；
  B. 比值候选（诚实检查）：sinθ₁₂=0.2266 vs 29/128=0.2266（29=2⁵−3，3=S₃ 类数）等，
     按 AGENTS 三问标注（结构等式 vs 盯数）。
CKM 参照（PDG）：θ₁₂≈13.0°（sin=0.225）、θ₂₃≈2.38°（sin=0.0415）、θ₁₃≈0.20°（sin=0.0035）。
"""
import itertools
import numpy as np
from experiments._common import report

R = {}

# ============================================================
# A. Z₂³ 空间上的两套基与结构旋转
# ============================================================
# 8 个比特串（计算基 = 观察者二分基）
bits = list(itertools.product([0, 1], repeat=3))
bmap = {b: i for i, b in enumerate(bits)}

def perm_matrix(perm):
    """perm = 位置置换（3 个 qubit 的置换），作用于比特串基。"""
    P = np.zeros((8, 8))
    for b, i in bmap.items():
        bp = tuple(b[p] for p in perm)
        P[bmap[bp], i] = 1.0
    return P

# S₃（置换 3 个 qubit）：恒等、3 转置、2 个 3-循环
perms = {
    "e": (0, 1, 2),
    "t01": (1, 0, 2), "t02": (2, 1, 0), "t12": (0, 2, 1),
    "c012": (1, 2, 0), "c021": (2, 0, 1),
}
transpositions = [perm_matrix(perms[k]) for k in ["t01", "t02", "t12"]]
cycles = [perm_matrix(perms[k]) for k in ["c012", "c021"]]
C_t = sum(transpositions)          # 转置类求和（类基的载体）
C_c = sum(cycles)                  # 3-循环类求和

# 类求和的对角化 → 不变子空间（= 代基的块结构）
evt, Vt = np.linalg.eigh(C_t)
evc, Vc = np.linalg.eigh(C_c)
R["A_class_structure"] = {
    "转置类求和 C_t 谱（各不变子空间的特征值）": sorted(np.round(evt, 3).tolist()),
    "3-循环类求和 C_c 谱": sorted(np.round(evc, 3).tolist()),
    "读法": "C_t、C_c 是 ℂ[S₃] 中心元素；其公共不变子空间 = 置换表示的不可约分解（权重块）",
}

# 观察者基（计算基）vs 代基（C_t 本征基）之间的规范角：
# 把 C_t 的本征空间按特征值分组，算每组子空间与计算基子空间（各比特串）之间的最大重叠 → 角
groups = {}
for v in sorted(set(np.round(evt, 6).tolist())):
    sel = np.abs(evt - v) < 1e-6
    groups[v] = Vt[:, sel]
angles = {}
for v, U in groups.items():
    # 子空间 U 与各计算基矢 |b⟩ 的最大夹角
    cos_max = 0.0
    best = None
    for b, i in bmap.items():
        e = np.zeros(8)
        e[i] = 1.0
        c = np.linalg.norm(U.T @ e)      # |U†|b⟩|
        if c > cos_max:
            cos_max = c
            best = b
    angles[f"C_t 本征值 {v} 的子空间（dim {U.shape[1]}）"] = {
        "与计算基最大重叠 cos": round(float(cos_max), 4),
        "对应比特串": best,
        "规范角（度）": round(float(np.degrees(np.arccos(min(cos_max, 1.0)))), 2),
    }
R["A_canonical_angles"] = {
    "方法": "S₃ 类基的不可约子空间与观察者计算基（比特串）之间的规范角（结构旋转，无自由参数）",
    "结果": angles,
    "CKM 参照（度）": "θ₁₂≈13.0、θ₂₃≈2.38、θ₁₃≈0.20",
    "读法": "若规范角与 CKM 同量级/同模式 ⟹ 混合角 = 观察者基与代基的结构旋转（无自由参数）；"
            "若差量级 ⟹ CKM 小角 = 代间耦合 t_p 的动力学效应（路3 定性），结构旋转只是骨架",
}

# ============================================================
# B. 比值候选（诚实检查，AGENTS 三问）
# ============================================================
sin12, sin23, sin13 = 0.2266, 0.0415, 0.0035
th12_rad = 0.2286
cands = {
    "sinθ₁₂=0.2266 vs 29/128=0.2266（29=2⁵−3，3=S₃ 类数）": abs(sin12 - 29 / 128) / sin12,
    "θ₁₂(rad)=0.2286 vs 29.2/128=0.2281": abs(th12_rad - 29.2 / 128) / th12_rad,
    "sinθ₁₂=0.2266 vs 7/31=0.2258": abs(sin12 - 7 / 31) / sin12,
    "sinθ₂₃=0.0415 vs 1/24=0.0417": abs(sin23 - 1 / 24) / sin23,
    "sinθ₁₃=0.0035 vs 1/128=0.0078": abs(sin13 - 1 / 128) / sin13,
}
R["B_ratio_candidates"] = {
    "候选（相对差）": {k: round(v * 100, 3) for k, v in cands.items()},
    "三问（AGENTS 第 7 条）": "① 对象是否同一：29.2=质量比 vs 2⁵−3=空间维数差——对象跨界 ✗；"
                             "③ 结构等式先行：否（先有 29.2 再找 2⁵−3）✗ ⟹ 【候选观察/盯数风险，不解读】"
                             "——除非先有结构等式（如「混合 = 观察者基与代基的规范角」A 部分给出），否则只是比值巧合候选",
}

R["honest_conclusion"] = {
    "A（结构旋转）": "S₃ 类基 vs 观察者计算基的规范角 = 无自由参数的结构量——数值如实记录；"
                    "与 CKM 同量级 ⟹ 混合角有观察者结构来源；差量级 ⟹ 骨架 + t_p 动力学（路3 定性不变）",
    "B（比值候选）": "sinθ₁₂≈29/128 差 0.004%——按三问是盯数风险候选（对象跨界 + 先有数），"
                    "记录不解读；要升级需 A 部分的结构等式先行",
    "三档": "A 规范角【严格计算】；B 比值候选【候选观察，三问不过】",
}
report(R, "exp_C1_observer_ratios")
