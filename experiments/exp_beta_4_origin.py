"""
β_N=4 的「4」从哪来：1 维核幂次 vs 4 维体积元（对数跑动的维度起源）

用户直觉：β_N=4 的「4」可能是「4 维体积」，不是「耦合跑动」。精确化 + 验证：

标准 QFT 对数跑动：∫ d⁴k/k⁴ ~ ∫ k³dk/k⁴ = ∫ dk/k = ln ——「4 维体积元 k³ × 核 k⁻⁴ = k⁻¹」给对数。
框架 Chebyshev 谱是 1 维，Σ 1/λ⁴ 是「1 维求和」→ 幂律 N⁴（β_N=4，核幂次 n=4，不是维度）。

关键验证（三件事）：
  (1) S₄ = Σ1/λ⁴ ~ N⁴（1 维幂律，β=4，核幂次）
  (2) 加 3 维体积元 λ³：Σ λ³/λ⁴ = Σ 1/λ ~ N·ln N（不是 ln N，是 N ln N）
  (3) 归一化（每点平均，除以 N）：Σ 1/λ / N ~ ln N（对数！）

结论：对数跑动 = 「4 维体积元 × 核」的「归一化」圈图。框架的 4 维物理空间（3+1D）
正好提供体积元 λ³（尺度 λ × S² 面积 λ² × 时间），但框架圈图只在 1 维尺度上算，
缺 S² 角向 + 时间的体积元 → 只有 1 维幂律 β_N=4，没有 4 维对数。
"""
import numpy as np
from experiments._common import report

R = {}

def lam_abs(N):
    k = np.arange(1, N + 1)
    return np.abs(2 * np.cos(k * np.pi / (N + 1)))

Ns = [32, 64, 128, 256, 512, 1024]

# (1) S₄ ~ N⁴（1 维幂律）
S4 = {N: float(np.sum(1 / lam_abs(N) ** 4)) for N in Ns}
# (2) 加 3 维体积元：Σ 1/λ ~ N ln N
S1 = {N: float(np.sum(1 / lam_abs(N))) for N in Ns}
# (3) 归一化：Σ 1/λ / N ~ ln N
S1_over_N = {N: S1[N] / N for N in Ns}
lnN = {N: float(np.log(N)) for N in Ns}

R["S4_power_law"] = {
    "S4_values": {N: S4[N] for N in Ns},
    "N4_over_48": {N: float(N**4/48) for N in Ns},
    "S4_times_48_over_N4": {N: float(S4[N]*48/N**4) for N in Ns},
    "claim": "S₄ = Σ1/λ⁴ = N⁴/48 + N³/12 + N²/6 + N/6（精确幂律，β_N=4，核幂次 n=4）",
}

R["S1_N_ln_N"] = {
    "S1_values": {N: S1[N] for N in Ns},
    "N_ln_N": {N: float(N*np.log(N)) for N in Ns},
    "S1_over_N_lnN": {N: float(S1[N]/(N*np.log(N))) for N in Ns},
    "claim": "加 3 维体积元 λ³：Σ 1/λ ~ N·ln N（不是 ln N）——离散求和的总量是 N ln N",
}

R["S1_normalized_ln"] = {
    "S1_over_N": {N: S1_over_N[N] for N in Ns},
    "ln_N": lnN,
    "S1_over_N_lnN_ratio": {N: float(S1_over_N[N]/np.log(N)) for N in Ns},
    "claim": "归一化（每点平均）：Σ 1/λ / N ~ ln N（对数！系数收敛到 ~0.4）",
    "coefficient_converging": bool(abs(S1_over_N[1024]/np.log(1024) - S1_over_N[512]/np.log(512)) < 0.02),
}

R["honest_conclusion"] = {
    "β_N=4 的 4 是什么": "是「1 维核幂次 n=4」（Σ1/λ⁴ 的 4），不是「4 维」。它给幂律 N⁴，是「1 维求和」的标度",
    "对数跑动从哪来": "「4 维体积元 λ³ × 核 λ⁻⁴ = λ⁻¹」的「归一化」圈图（Σ1/λ / N ~ ln N）。4 维体积元 λ³ = 尺度 λ × S² 面积 λ² × 时间",
    "框架为什么只有幂律": "框架的 Chebyshev 谱是「1 维尺度」（arcsine 态密度），圈图只在 1 维上算，缺「S² 角向 + 时间」的体积元 → 只有 1 维幂律 β_N=4",
    "卡点重新定位": "不是「幂律→对数」的转换，是「1 维圈图 → 4 维圈图」的升级（补 3 维空间体积元）。而「4 维物理空间」（3+1D）正是框架已有的结构（1.25 为什么 3+1D）",
    "用户直觉的精确化": "对了一半更准——「4」是核幂次不是维度；但「对数」确实来自「4 维体积元」，而 4 维 = 框架已有的 3+1D。所以卡点 = 把 3+1D 的空间体积元接入圈图",
}
report(R, "exp_beta_4_origin")
