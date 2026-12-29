# -*- coding: utf-8 -*-
"""
谱基↔代基 t_p 块投影桥（第十五轮，外部意见①：最真的卡点）

外部意见直觉：代基 = 把 N 个谱段按 S₃ 共轭类（阶 {1,2,3}）分成 1+3+2 块后的块矩阵元；
谱基 t_p（c*/N²≈2e-3）经块粗粒化后量级放大 N²/ln(λ_c/λ_min)×块归一，可能接上代基侧（47 量级）。

本脚本验算三件事：
  ① S₃ 分层块投影的构造（1+3+2 层按什么映射到谱段）
  ② 块粗粒化后有效耦合的量级（谱基最近邻 V 的块投影矩阵元）
  ③ 放大因子 47/2e-3=22816 与 N²/ln、N²/λ_mod 等自然量的对照
"""
import numpy as np
from experiments._common import report

R = {}

N = 128
lam_min = 2 - 2 * np.cos(np.pi / (N + 1))
ln_ratio = np.log(2.0 / lam_min)
lam_mod = np.log(1 / lam_min) - np.log(ln_ratio)
c_star = 34.3139
tp_spectral = c_star / (N + 1)**2   # 2.06e-3
tp_generation = 47.0                # 反解标定值（θ₁₂×Δm）

R["target"] = {
    "谱基 t_p = c*/(N+1)²": round(float(tp_spectral), 6),
    "代基 t_p（反解 θ₁₂×Δm≈0.2265×207）": tp_generation,
    "放大因子 47/2.06e-3": round(float(tp_generation / tp_spectral), 1),
}

# ================= ① S₃ 分层与谱段的对应 =================
# 代 n 的质量 = e^{λ_mod·n}；谱段 s∈[0,λ_mod]（对数轴）。「指数深度」n×λ_mod 超出谱跨度（λ_mod, 2λ_mod, 3λ_mod）。
# 块划分候选 A：对数轴等分 3 块（每块 λ_mod/3）；候选 B：按 1+3+2 共轭类大小比例 1:3:2 分 6 块再合 3 层。
R["block_mapping"] = {
    "代 n 的指数深度": "λ_mod×n（n=1,2,3）= 5.34/10.67/16.01——代 2、3 在谱跨度 [0,λ_mod] 之外",
    "含义": "『代』不是谱内的段，是谱外的指数深度（隧穿层级）——块投影的『1+3+2 分层』若按谱段等分，"
          "与『代=指数深度』不对应；真正的粗粒化对象应是『隧穿层』而非『谱段』",
}

# ================= ② 块投影矩阵元（按谱段等分 3 块） =================
k = N // 3
V = np.zeros((N, N))
for i in range(N - 1):
    V[i, i + 1] = 1.0
    V[i + 1, i] = 1.0
# 块投影：P_b V P_b' 的范数（块间耦合）
block_norms = []
for a in range(3):
    for b in range(3):
        if a == b:
            continue
        Pa = np.zeros((N, N)); Pa[a*k:(a+1)*k, a*k:(a+1)*k] = np.eye(k)
        Pb = np.zeros((N, N)); Pb[b*k:(b+1)*k, b*k:(b+1)*k] = np.eye(k)
        M = Pa @ V @ Pb
        block_norms.append((a, b, float(np.linalg.norm(M)), float(np.linalg.norm(M, ord=2))))
R["block_projection_norms"] = {
    "3 等分块的块间耦合范数（Frobenius/谱）": block_norms,
    "读法": "谱基最近邻 V 的块间耦合 = 边界上的 1 个矩阵元（范数 1）——块粗粒化不放大耦合："
          "谱基 t_p 的 2e-3 不会因『分块』变 47。块投影不是这个桥（诚实判负）。",
}

# ================= ③ 放大因子对照 =================
factor = tp_generation / tp_spectral
R["factor_comparison"] = {
    "47/2e-3": round(float(factor), 1),
    "N²/ln(λ_c/λ_min)": round(float(N * N / ln_ratio), 1),
    "N²/λ_mod": round(float(N * N / lam_mod), 1),
    "N²·λ_min": round(float(N * N * lam_min), 3),
    "e^{λ_mod}·θ₁₂（=反解定义）": round(float(np.exp(lam_mod) * 0.2265), 1),
    "读法": "放大因子 22816 ≈ e^{λ_mod}·θ₁₂·N²/c*——其中 e^{λ_mod}·θ₁₂=47 是反解定义本身（循环），"
          "N²/c* 是谱匹配定义的倒数。**桥的实质 = 两个定义之间的恒等式，不是粗粒化**——"
          "块投影（②）已判负，桥仍需别的机制（隧穿层的投影）。",
}

R["conclusion"] = {
    "块投影桥": "判负（谱基最近邻的块投影不放大耦合，范数仍 1）——外部意见①的『粗粒化放大』具体形式不成立",
    "放大因子的实质": "47 = e^{λ_mod}·θ₁₂（反解定义）与 2e-3 = c*/N²（谱匹配定义）是两个不同定义的量，"
          "比值 = e^{λ_mod}·θ₁₂·N²/c*（恒等重组）——桥 = 两定义间的『翻译』，机制待找（隧穿层投影？）",
    "对意见①的修正": "块投影不是傅里叶、也不是谱段等分——真正的桥在『谱段（线性深度）→ 隧穿层（指数深度）』的投影，"
          "即 1.28 的『指数截断=隧穿』链。这个投影的具体算子在框架里没有现成对象（E 条件期望是谱段切割，不是隧穿层投影）。",
}

report(R, "exp_flavor_tp_bridge")
