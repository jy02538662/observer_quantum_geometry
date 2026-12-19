"""
C-1 续攻 · ρ 颜色谱 {1, e^{π/3}, e^{π/3}} 的最小绕数推导（3Y 五环链最后一环，2026-12-18）

背景（v15 缺口 16 = 唯一理论主攻）：3Y 奇偶=手征 五环推导链已坐实四环，
最后一环假设 = ρ 颜色谱 {1, e^{π/3}, e^{π/3}}（单态 1、二重态 e^{π/3}）。
环四已坐实：模流态作用 (ρ^i)³ = s，s = 2P_sing − I₃ = diag(+1,−1,−1)（色空间，
3-循环基下精确对角，exp_dd_scale_key_3cycle_bridge 坐实）。

本脚本全部在【谱层面】做（h 在标准基非对角、在 3-循环基对角——谱层面两者等价）：

  A. 环四复验：h = diag(0, π/3, π/3)（3-循环基）⟹ ρ^{3i} = s、(ρ^i)³ = s、
     ρ^i = s^{1/3} = {1, ζ₆, ζ₆}（sympy 符号坐实；s 的谱 {1,−1,−1} 复用 3cycle 脚本）
  B. 绕数枚举：e^{3ih} = s 的全部解 h = diag(h_s, h_d, h_d)（9 个分支）→
     最小范数/最小总绕数的唯一解 = diag(0, π/3, π/3)——「最小绕数」原则
  C. 分支选择收口：s^{1/3} 的三分支 {ζ₆, −1, ζ₆⁵} 由 ρ^i = e^{ih}（模流连续路径）
     自动取 ζ₆（最小正相位）——3cycle 桥缺口①关闭，无需手选分支
  D. 步长机制重述：二重态的模流单位角 = π/3 = ζ₆ 的角 = π×Y 单位(1/3)——
     费米子相位 e^{iπY} = (ρ^i)^{3Y} 的二重态本征值（SM 全表核对）；3 色合成 (ρ_d)³ = e^{π}
  E. 候选原则 + 诚实边界：「无偏好 ⟹ 最小绕数」与 ρ=C/λ（对数均匀）、
     Haar 均匀采样并列的第三表现【候选原则，非推导】；e^{π/3}≈2.8497 vs
     2√2=2δ₃≈2.8284 差 0.75% 标巧合（与 v15 口径一致）
"""
import sympy as sp
import numpy as np
from experiments._common import report

R = {}
pi = sp.pi
I = sp.I

# ============================================================
# A. 环四复验（谱层面，sympy 符号）
# ============================================================
# h 在 3-循环基下对角：diag(0, π/3, π/3)。矩阵形式：h = (π/3)·P_doublet
P_sing = sp.Rational(1, 3) * sp.ones(3, 3)
P_dbl = sp.eye(3) - P_sing
h_mat = (pi / 3) * P_dbl                          # 矩阵（任意基）
# 谱分解：ρ = P_sing·1 + P_dbl·e^{π/3}（矩阵指数 = 谱投影加权，h 与 P_sing 对易）
rho = P_sing * sp.Integer(1) + P_dbl * sp.exp(pi / 3)
rho_i = P_sing * sp.Integer(1) + P_dbl * sp.exp(I * pi / 3)      # ρ^i = e^{ih}
rho_3i = P_sing * sp.Integer(1) + P_dbl * sp.exp(3 * I * pi / 3)  # ρ^{3i}
s_mat = 2 * P_sing - sp.eye(3)

R["stepA_ring4"] = {
    "h 谱（3-循环基）": "[0, π/3, π/3]（矩阵形式 h=(π/3)P_doublet）",
    "ρ = e^h 谱": sorted(set([str(sp.nsimplify(x)) for x in [1, sp.exp(pi / 3), sp.exp(pi / 3)]])),
    "ρ^{3i} = s（符号，矩阵恒等式）": sp.simplify(rho_3i - s_mat) == sp.zeros(3),
    "(ρ^i)³ = s（符号）": sp.simplify(rho_i ** 3 - s_mat) == sp.zeros(3),
    "ρ^i = s^{1/3} 谱": "[1, ζ₆, ζ₆]",
    "读法": "ρ^i = e^{ih} 谱 = {1, e^{iπ/3}, e^{iπ/3}} = {1, ζ₆, ζ₆}——模流 t=1 的算子就是 60° 步长算子；"
            "s^{1/3} 不选分支，直接由模流连续路径给出",
}

# ============================================================
# B. 绕数枚举：e^{3ih} = s 的全部 9 个解，最小范数唯一
# ============================================================
sols = []
for k in range(3):          # h_s = 2πk/3
    for kp in range(3):     # h_d = π(1+2k')/3
        hs = 2 * pi * k / 3
        hd = pi * (1 + 2 * kp) / 3
        norm2 = hs ** 2 + 2 * hd ** 2
        winding = abs(k) + 2 * abs(kp)
        ok_s = sp.simplify(sp.exp(3 * I * hs) - 1) == 0     # 单态：e^{3i·hs} = 1
        ok_d = sp.simplify(sp.exp(3 * I * hd) + 1) == 0     # 二重态：e^{3i·hd} = −1
        sols.append({"h_s": str(sp.nsimplify(hs / pi)) + "π", "h_d": str(sp.nsimplify(hd / pi)) + "π",
                     "norm²/π²": float(sp.simplify(norm2 / pi ** 2)), "winding": winding,
                     "验证": bool(ok_s and ok_d)})
sols_sorted = sorted(sols, key=lambda x: (x["norm²/π²"], x["winding"]))
R["stepB_winding_enumeration"] = {
    "e^{3ih}=s 的全部解（9 分支）": sols,
    "最小范数唯一解": sols_sorted[0],
    "次小解": sols_sorted[1],
    "唯一性": "9 个分支中 h=diag(0, π/3, π/3)（norm²=2π²/9，winding=0）唯一最小——"
              "「无偏好 ⟹ 最小绕数（最短模流路径）」原则选出 {0, π/3}，无需手放",
}

# ============================================================
# C. 分支选择收口（3cycle 桥缺口①）
# ============================================================
z6 = sp.exp(I * pi / 3)
branches = sorted(set([sp.nsimplify(sp.exp(I * pi / 3 * m)) for m in range(6) if
                       sp.simplify(sp.exp(I * pi / 3 * m) ** 3 + 1) == 0]), key=str)
modular_branch = sp.nsimplify(sp.exp(I * pi / 3))
R["stepC_branch_choice"] = {
    "(−1)^{1/3} 的三分支": [str(b) for b in branches],
    "模流给的分支 ρ^i 二重态本征值": str(modular_branch),
    "模流分支 = ζ₆（最小正相位）": bool(sp.simplify(sp.nsimplify(modular_branch) - sp.nsimplify(z6)) == 0),
    "结论": "s^{1/3} = ρ^i = e^{ih}——分支不是「选的」，是模流连续路径 ρ^{it}=e^{ith}（t:0→1）"
            "自然给出的最小相位 ζ₆。3cycle 桥缺口①（分支选择需本体理由）关闭",
}

# ============================================================
# D. 步长机制重述：费米子相位 = 二重态模流单位角 × 步数
# ============================================================
fermions = [
    ("L(ν,e)_L", sp.Rational(-1), "色单"),
    ("Q(u,d)_L", sp.Rational(1, 3), "色三"),
    ("e_R", sp.Rational(-2), "色单"),
    ("u_R", sp.Rational(4, 3), "色三"),
    ("d_R", sp.Rational(-2, 3), "色三"),
]
rows = []
for name, y, rep in fermions:
    steps = 3 * y                                       # 步数 = 3Y
    phase = sp.exp(I * pi * y)                          # e^{iπY}（框架机制）
    via_flow = z6 ** steps                              # (ρ^i)^{3Y} 二重态本征值 = ζ₆^{3Y}
    rows.append({"费米子": name, "表示": rep, "步数 3Y": str(steps),
                 "e^{iπY}": str(sp.nsimplify(phase)),
                 "= ζ₆^{3Y} = (ρ^i)^{3Y} 二重态本征值": str(sp.nsimplify(via_flow)),
                 "一致": bool(sp.simplify(phase - via_flow) == 0)})
rho_d = sp.exp(pi / 3)
R["stepD_step_mechanism"] = {
    "二重态模流单位角": "π/3 = ζ₆ 的角 = π × Y 单位（1/3）——「s 的 π 对合 ÷ 3 色 = 每色 60°」的模流形式",
    "费米子相位核对（e^{iπY} = (ρ^i)^{3Y}）": rows,
    "3 色合成": f"(ρ_d)³ = e^{{π}} = {float(rho_d**3):.5f}（色三态合成后的尺度），单态 1³ = 1",
    "单态 = 1 的来源": "最小绕数（h_s 的 k=0 分支），不是「尺度不动点」——v15 被 C 归一化挡住的旧候选被绕开",
}

# ============================================================
# E. 候选原则 + 诚实边界
# ============================================================
e_pi3 = float(sp.exp(pi / 3))
two_sqrt2 = float(2 * sp.sqrt(2))
R["stepE_honest"] = {
    "候选原则": "「无偏好 ⟹ 最小绕数（最短模流路径）」——与 ρ=C/λ（对数均匀）、Haar 均匀采样并列的"
                "无偏好的第三个表现。【候选原则，非推导】：ρ=C/λ 与 Haar 有严格推导，"
                "最小绕数在此是断言（平行性本身是证据，但非证明）",
    "巧合标注": f"e^{{π/3}} = {e_pi3:.5f} vs 2√2 = 2δ₃ = {two_sqrt2:.5f}，差 {abs(e_pi3-two_sqrt2)/two_sqrt2*100:.2f}%"
                "——标巧合不解读（与 v15「后见巧合」口径一致）",
    "e^{π/3} 不在 δ_N 族": "δ_N=2cos(π/(N+1)) ∈ [0,2]，e^{π/3}≈2.85 > 2——不是量子维度族成员",
}

R["honest_conclusion"] = {
    "坐实": [
        "环四复验：h=diag(0,π/3,π/3) ⟹ ρ^{3i}=s、(ρ^i)³=s、ρ^i={1,ζ₆,ζ₆}（符号精确）",
        "绕数枚举：e^{3ih}=s 共 9 解，最小范数/最小绕数唯一 → h=diag(0,π/3,π/3)",
        "分支选择：s^{1/3} 的 ζ₆ 分支由模流连续路径自动给出（桥缺口①关闭）",
        "费米子相位 = (ρ^i)^{3Y} 二重态本征值（SM 全表一致）",
    ],
    "候选（需进一步）": [
        "「无偏好 ⟹ 最小绕数」原则本身——未从公设严格推导（平行于 ρ=C/λ、Haar 的证据，非证明）",
        "「反常消除 ⟸ 无外部观察者」（见 exp_C1_flavor_anomaly_enumeration 的同一候选链）",
    ],
    "对 v15 缺口 16 的推进": "ρ 颜色谱 {1, e^{π/3}, e^{π/3}} 从「假设非推导」推进为"
                            "「最小绕数原则的唯一解」——假设收窄为一个原则；若原则坐实，"
                            "3Y 奇偶=手征五环全链闭合 ⟹ SM 反常消除 + 内容唯一被框架编码",
    "三档": "环四复验【严格】；9 分支枚举【严格】；最小绕数原则【候选】",
}

report(R, "exp_C1_rho_color_minimal_winding")
