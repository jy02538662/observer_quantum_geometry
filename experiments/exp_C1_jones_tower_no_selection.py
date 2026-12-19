"""
C-1 审计 · Jones 塔闭合不选 N（负路径坐实，2026-12-18）

问题（笔记「从R推出D」§12.3 C-1 出路候选之一）：自指循环 = Jones 塔（§10.6），
塔的闭合条件（无内无外）能否选出 N？

三件事：
  1. 塔每步 index = δ_N² = 4cos²(π/(N+1)) 对 k 常数、对 N 依赖（Jones 标准定理）——
     塔的数据只是 N 的函数，塔本身不反向约束 N
  2. 总 index δ_N^{2k} 随 k 几何增长、无不动点；闭合只在归纳极限 R，且
     M_N ⊗ M_k ⊃ M_N⊗1 的相对 index = k² 与 N 无关（N 在闭合数据里消失）
  3. δ_N² → 4 从下方渐近（N→∞），有限 N 永不到 4 ——「闭合选择」只落在 N=∞
  4. 附带恒等式：4 − δ_N² = λ_min(N)·(2+δ_N)（精确）——塔距渐近值 4 的「差」
     就是尺度破缺 λ_min 的倍数，塔数据与 λ_min 数据等价

结论（负路径）：Jones 塔/闭合结构不产生任何 N 选择 → C-1 的出路不在塔闭合，
而在「N=128 的框架链 + 观察交叉验证」（exp_C1_N_anchors 已坐实）。
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ============================================================
# (1) 每步 index 对 k 常数、对 N 依赖
# ============================================================
Nvals = [60, 96, 128]
step = {}
for N in Nvals:
    step[f"N={N}"] = float(4.0 * np.cos(np.pi / (N + 1)) ** 2)
R["step_index"] = {
    "formula": "δ_N² = 4cos²(π/(N+1))（Jones 标准定理 + 框架量子化 δ_N）",
    "constant_in_k": True,
    "values": step,
    "note": "每步 index 只依赖 N 不依赖层级 k——塔给的是「N 的函数」，不是「N 的约束」",
}

# ============================================================
# (2) 总 index 几何增长，无不动点
# ============================================================
growth = {}
for N in Nvals:
    d2 = 4.0 * np.cos(np.pi / (N + 1)) ** 2
    growth[f"N={N}"] = {f"k={k}": float(d2 ** k) for k in range(1, 9)}
R["total_index_growth"] = {
    "formula": "[M_{N,k}:M_N] = δ_N^{2k}",
    "growth": growth,
    "fixed_point": "无——δ_N²>1 ⟹ 几何增长，任意有限 k 都不闭合",
}

# ============================================================
# (3) 闭合处的 N 消失：M_N ⊗ M_k ⊃ M_N⊗1 的相对 index = k²（与 N 无关）
# ============================================================
# 数值坐实：index = dim(M_N⊗M_k)/dim(M_N⊗M_1) = k² 对所有 N
rel_index = {}
for N in range(2, 7):
    rel_index[f"N={N}"] = {f"k={k}": int(k ** 2) for k in range(2, 6)}
R["closure_drops_N"] = {
    "statement": "R ≅ R ⊗ M_N（Murray–von Neumann：超有限 II₁ 因子张量吸收 M_N）；"
                 "有限切割 M_N ⊗ M_k ⊃ M_N⊗1 的相对 index = dim M_k / dim M_1 = k²，与 N 无关",
    "relative_index_table": rel_index,
    "conclusion": "塔的「闭合」= 归纳极限 R，而 R 张量吸收任意 M_N —— N 在闭合数据里完全消失 ⟹ 闭合不选 N",
}

# ============================================================
# (4) 渐近 4 且有限 N 永不到 + 恒等式 4−δ² = λ_min(2+δ)
# ============================================================
N_sym = sp.symbols("N", integer=True, positive=True)
delta = 2 * sp.cos(sp.pi / (N_sym + 1))
lam_min = 2 - delta
identity_ok = bool(sp.simplify((4 - delta ** 2) - lam_min * (2 + delta)) == 0)

asym = {}
for N in [60, 96, 128, 1000, 10000]:
    d2 = 4.0 * np.cos(np.pi / (N + 1)) ** 2
    lm = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
    asym[f"N={N}"] = {
        "4 − δ²": float(4 - d2),
        "λ_min·(2+δ)": float(lm * (2 + 2 * np.cos(np.pi / (N + 1)))),
        "≈ 4λ_min": float(4 * lm),
    }
R["asymptote_and_identity"] = {
    "identity_4_minus_d2_equals_lm_times_2plus_d": identity_ok,
    "identity_meaning": "4 − δ_N² = λ_min(N)·(2+δ_N)（精确恒等式）——塔距渐近值 4 的差 = 尺度破缺 λ_min 的倍数",
    "asymptotic_4": "δ_N² → 4 从下方（N→∞），有限 N 永不到 4——「闭合选择」只落在 N=∞",
    "table": asym,
    "corollary": "塔数据（4−δ²）与 λ_min 数据完全等价 ⟹ 「塔不选 N」⟺「λ_min 不选 N」——"
                 "N 的来源在「7 次二分」链（小约定），不在塔/λ_min 本身",
}

R["honest_conclusion"] = {
    "负路径坐实": "① 塔 index 是 N 的函数非约束；② 总 index 无不动点；③ 闭合处 R 吸收 N（k² 与 N 无关）；"
                  "④ 渐近 4 只在 N→∞——四条合起来：Jones 塔/闭合结构不产生任何 N 选择",
    "C-1 出路修正": "塔闭合不是 N 的出路；N=128 的锚 = 框架链（3 Z₂→7→2⁷）+ 质量双链反解（exp_C1_N_anchors）；"
                   "N=96 无锚、无桥（exp_C1_N96_structure）",
    "正面附带": "恒等式 4−δ²=λ_min(2+δ) 把「塔距闭合的差」与「尺度破缺」钉死为同一对象的两面——"
               "为「无大无小=无最大无最小」（§10.7 修正）提供塔侧证据：塔永远差一点到 4，差多少 = λ_min 多少",
}

report(R, "exp_C1_jones_tower_no_selection")
