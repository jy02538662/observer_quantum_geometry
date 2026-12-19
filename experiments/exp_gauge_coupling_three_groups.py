"""
判 2.76% 是真预言还是巧合：三个规范耦合的检验（实打实验算）

本轮 N=dim H_F=96 给出 g²=12π²λ_min(96)=0.1242，匹配超荷 g'²=0.1277 差 2.76%。
判它是「真预言」还是「巧合」的唯一办法 = 看 SU(2)/SU(3) 能不能用同一结构匹配。

标准模型的三个规范耦合（M_Z）：
  g'²（超荷）= 4πα/cos²θ_W；g₂² = 4πα/sin²θ_W；g₃² = 4πα_s
框架唯一候选结构 = 内容因子（Dynkin index 三代）：
  C₁（超荷 tr Y²）= 10；C₂（SU(2) tr I²）= 6；C₃（SU(3) tr T²）= 18
  ⟹ 耦合 g² ∝ 1/C（内容因子反比）⟹ g'²:g₂²:g₃² = 1/10 : 1/6 : 1/18 = 1 : 5/3 : 5/9

结果（诚实）：超荷差 2.76%（匹配），SU(2) 差 ~50%、SU(3) 差 ~95%（完全对不上）。
⟹ 2.76% 是巧合，不是真预言（只对超荷，SU(2)/SU(3) 未匹配）。
"""
import numpy as np
from experiments._common import report

R = {}

# 观测（M_Z）
alpha = 1 / 127.955
sw2 = 0.23122
alphas = 0.1179
gp2 = 4 * np.pi * alpha / (1 - sw2)
g22 = 4 * np.pi * alpha / sw2
g32 = 4 * np.pi * alphas

# 框架 N=96
N = 96
lam_min = 2 - 2 * np.cos(np.pi / (N + 1))
g2_framework = 12 * np.pi ** 2 * lam_min

R["observed_MZ"] = {
    "gprime_sq": float(gp2), "g2_sq": float(g22), "g3_sq": float(g32),
    "g2_over_gprime": float(g22 / gp2), "g3_over_gprime": float(g32 / gp2),
}

# 内容因子（Dynkin index 三代）
C1, C2, C3 = 10, 6, 18
ratio_pred = np.array([1 / C1, 1 / C2, 1 / C3])
ratio_pred = ratio_pred / ratio_pred[0]

R["content_factor_prediction"] = {
    "C1_hypercharge_trY2": C1, "C2_SU2_trI2": C2, "C3_SU3_trT2": C3,
    "predicted_ratio_gprime_g2_g3": f"1 : {ratio_pred[1]:.3f} : {ratio_pred[2]:.3f}",
    "observed_ratio": f"1 : {g22/gp2:.3f} : {g32/gp2:.3f}",
}

# 三个群的匹配度
R["three_group_match"] = {
    "hypercharge": f"框架 {g2_framework:.4f} vs 观测 {gp2:.4f}，差 {abs(g2_framework-gp2)/gp2*100:.2f}%",
    "SU2": f"内容因子预言 g₂²/g'²={ratio_pred[1]:.3f} vs 观测 {g22/gp2:.3f}，差 {abs(ratio_pred[1]-g22/gp2)/(g22/gp2)*100:.0f}%",
    "SU3": f"内容因子预言 g₃²/g'²={ratio_pred[2]:.3f} vs 观测 {g32/gp2:.3f}，差 {abs(ratio_pred[2]-g32/gp2)/(g32/gp2)*100:.0f}%",
}

R["honest_conclusion"] = {
    "结论": "2.76% 是巧合，不是真预言——只对超荷 g'²，SU(2)/SU(3) 用内容因子（唯一候选结构）差 50% 和 95%，完全对不上",
    "深层原因": "SU(2)/SU(3) 的观测比值（g₂²/g'²=3.33、g₃²/g'²=11.6）主要是「标准 RG 跑动」（对数，从 GUT 统一能标跑到 M_Z）的结果；框架只有「幂律 N 流」（β_N=4），给不出对数跑动——这是之前「幂律 vs 对数」卡点的直接后果",
    "判据兑现": "用户判据：SU(2)/SU(3) 能匹配（哪怕差 2~3 倍有统一解释）→ 真预言；只有超荷匹配、另两个差 50%/95% → 巧合。结果 = 巧合",
    "诚实处置": "N=dim H_F=96 的「结构分解」（96=3×2×2×8）和「128 群论错」仍是硬的；但「2.76% 超荷匹配」降级为「巧合候选」，不当作真预言",
}
report(R, "exp_gauge_coupling_three_groups")
