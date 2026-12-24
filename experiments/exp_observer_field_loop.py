"""
候选 4 后续（②③④）：相互作用项 + 连续极限对照 + 有限模谱的物理签名

解析谱：观察者态空间（λ ∈ [λ_min, λ_c]，平 ℝ³ 球坐标）的径向模
  (1/λ²)∂_λ(λ²∂_λ) R = −k²R ⟹ R(λ) = sin(kλ)/λ，k_n = nπ/L，L = λ_c − λ_min
  模数 N_r = L/λ_min（UV 截断 k_max = π/λ_min = 观察者最细分辨率）

② 相互作用：标量场 φ⁴ 的蝌蚪图（一圈质量修正）
  δm² = λ·(1/4π²)∫ k²dk/(2k)·(2ℓ+1 重数) —— 标准 QFT：Λ² 二次发散
  框架：有限和 ⟹ δm² = λ/(8λ_min²)（径向）× 角向因子 —— 有限、无发散
  且 λ_min = 2−δ_N ≈ π²/N² 是【推导的】截断，不是手放 ⟹ δm² = λ·N⁴/(8π⁴)（径向）

③ 连续极限：λ_c→∞（模间距→0）、λ_min→0（k_max→∞，发散回来）——标准 QFT 是极限

④ 物理签名：一圈修正 = λ·N⁴/(8π⁴) 型——跑动在 N 里，不在任意截断 Λ 里
"""
import numpy as np
from experiments._common import report

R = {}

lam_min = 1.0
lam_c = 207.0          # 示意：λ_c/λ_min = 207（μ/e 质量比）
L = lam_c - lam_min
N_r = int(L / lam_min)          # 径向模数（k_max = π/λ_min）
ks = np.pi * np.arange(1, N_r + 1) / L

R["spectrum"] = {
    "解析径向模 k_n = nπ/L": True,
    "模数 N_r = L/λ_min": N_r,
    "k_max = π/λ_min": round(float(np.pi / lam_min), 4),
    "模间距（IR 端）": round(float(np.pi / L), 6),
    "含义": "观察者态空间的场有有限个离散模——UV 截断 = 观察者最细分辨率 λ_min，不是手放的 Λ。",
}

# ============================================================
# ③ 连续极限对照
# ============================================================
for scale in (1, 10, 100):
    Lc = L * scale
    spacing = np.pi / Lc
    count = int(Lc / lam_min)
    R[f"limit_lamc_x{scale}"] = {"模间距": round(float(spacing), 6), "模数": count}
for lmin in (1, 0.1, 0.01):
    kmax = np.pi / lmin
    R[f"limit_lmin_{lmin}"] = {"k_max": round(float(kmax), 4), "含义（λ_min→0 发散回来）": "标准 QFT 的 Λ→∞ 发散 = 观察者最细分辨率取零的极限"}

# ============================================================
# ② 蝌蚪图（一圈质量修正）：有限和 vs 标准二次发散
# ============================================================
# 框架：δm² = λ · (1/4π²) Σ_n (k_n² Δk)/(2k_n)，Δk = π/L（径向部分）
dk = np.pi / L
sum_rad = np.sum(ks ** 2 * dk / (2 * ks)) / (4 * np.pi ** 2)
# 解析对照：∫₀^{k_max} k dk /(8π²) = k_max²/(16π²) = 1/(16λ_min²)
#（⚠️ 修正：第一版手推把 1/(2ω) 的 1/2 算重，正确是 1/(16λ_min²) 不是 1/(8λ_min²)）
analytical = 1.0 / (16.0 * lam_min ** 2)
R["2_tadpole"] = {
    "框架有限和 δm²/λ（径向）": round(float(sum_rad), 6),
    "解析 1/(16λ_min²)": round(float(analytical), 6),
    "assert_finite_sum_matches": bool(np.allclose(sum_rad, analytical, rtol=0.01)),
    "标准 QFT（同截断 Λ=π/λ_min）": round(float((np.pi / lam_min) ** 2 / (16 * np.pi ** 2)), 6),
    "标准 QFT（Λ→∞）": "二次发散 Λ²/(16π²) → ∞",
    "含义": "框架的圈图 = 有限和（值 = 1/(16λ_min²)）；标准 QFT 发散是因为 λ_min→0。框架的截断是推导的（λ_min=2−δ_N），不是手放。",
}

# 角向部分（S² 重数 2ℓ+1，ℓ_max 由断裂 SU(2) 谱定，同量级 L/λ_min）
ell_max = N_r
ang_factor = sum(2 * ell + 1 for ell in range(ell_max + 1))
R["2_angular"] = {
    "角向重数因子（ℓ_max = L/λ_min）": int(ang_factor),
    "完整蝌蚪 δm²/λ（径向×角向）": round(float(sum_rad * ang_factor), 4),
    "含义": "完整圈图 = 有限大数（~1/(8λ_min²)×(L/λ_min)² 型）——所有求和都有限，因为径向和角向的模数都有限。",
}

# ============================================================
# ④ 物理签名：λ_min = 2−δ_N ≈ π²/N² ⟹ 一圈修正的 N 依赖
# ============================================================
N_obs = 128
lam_min_framework = np.pi ** 2 / N_obs ** 2      # 框架 λ_min（2−δ_N 领头阶）
tadpole_N = 1.0 / (16.0 * lam_min_framework ** 2)
R["4_signature"] = {
    "框架 λ_min = π²/N²（N=128）": round(float(lam_min_framework), 8),
    "δm²/λ（径向）= N⁴/(16π⁴)": round(float(tadpole_N), 4),
    "含义": "框架的预言：一圈修正是【有限的、由 N 决定的数】——跑动在 N 里，不在任意截断 Λ 里。与候选 1（幂律 β）合流：有限 N 场论的全部紫外结构由 N 一个参数定。",
}

R["verdict"] = {
    "② 相互作用": "圈图 = 有限和（1/(16λ_min²) 型），无发散——不需要重正化手续。",
    "③ 连续极限": "λ_c→∞ 给模间距→0（连续谱恢复）；λ_min→0 给发散回来——标准 QFT = 观察者最细分辨率取零的极限。",
    "④ 签名": "一圈修正 = N⁴/(16π⁴) 型——框架独有：紫外结构由 N=128 一个参数定，标准 QFT 的 Λ 是自由参数。可检验性：任何对「圈图截断结构」敏感的观测（格点模拟对比、β 修正）可判。",
}
report(R, "exp_observer_field_loop")
