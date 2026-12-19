"""
尺度锚内生线·第一步：离散谱真空极化与「跑动在 N 上」（框架独有 β 修正的第一块）

背景：exp_scale_running_ratio 判定「无绝对尺度只禁绝对标定、不禁比值跑动」，
λ_min = 2−δ_N 是跑动的种子（= 量纲嬗变）；唯一活路 = 内涨落 D→D+A 圈图。
本脚本做第一块：框架离散谱上的费米子环系数（F² 项的有限和版本）的 N 行为。

2026-12-15 会话发现（独立验证）：
  (0) 精确恒等式：Σ_{k=1}^{N} 1/λ_k² = (N/2)(N/2+1)（N 偶，λ_k = 路径谱 2cos(kπ/(N+1))）
  (1) 环系数 c(N) = Σ_k 1/λ_k²（4D 权重 λ²·λ^{-4}）⟹ c(N) = (N/2)(N/2+1) 精确整数
  (2) 结构常数：c(N)·λ_min → π²/4（N→∞，λ_min = 2−δ_N ≈ π²/N²）
  (3) arcsine 密度近似对奇异核失效：c_cont = ∫ρ x^{-2} dx ≈ 1/(2πλ_min)，
      比值 c_disc/c_cont → π³/2（N 无关常数因子）——密度近似只对光滑观测有效（1.8）
  (4) 「跑动在 N 上」：d ln c / d ln N → 2（离散与连续一致）

Lean-ready 命题：
  P1: 框架费米子谱 = 路径谱 {λ_k}（量子化截断，1.12）
  P2: 环系数 = F² 项的谱和（D^{-4} 型权重 × 4D 密度，exp_gauge_coupling_rederive 结构）
  C1: c(N) 有限 ∀N（无 UV 发散，观察者截断原生正则化）
  C2: c(N) = (N/2)(N/2+1)（N 偶，精确恒等式）
  C3: c(N)·λ_min → π²/4（N→∞）
"""
import numpy as np
from experiments._common import report

R = {}

# ------------------------------------------------------------------
# (0)+(1) 精确恒等式 + 环系数
# ------------------------------------------------------------------
def path_spectrum(N):
    T = np.zeros((N, N))
    for i in range(N - 1):
        T[i, i + 1] = T[i + 1, i] = 1.0
    return np.linalg.eigvalsh(T)

def c_disc(N):
    lam = np.abs(path_spectrum(N))
    delta = 2 * np.cos(np.pi / (N + 1))
    lam_min = 2 - delta
    mask = lam >= lam_min                       # 观察者截断（去零模/近零模）
    lk = lam[mask]
    return np.sum(1.0 / lk ** 2)                # λ²·λ^{-4} = λ^{-2}

ident = {}
for N in [2, 4, 6, 8, 16, 128]:
    cd = c_disc(N)
    pred = (N / 2) * (N / 2 + 1) if N % 2 == 0 else None
    ident[f"N={N}"] = {
        "c_disc": float(cd),
        "exact_formula_(N/2)(N/2+1)": pred,
        "match": bool(abs(cd - pred) < 1e-9) if pred is not None else "N 奇有零模，公式仅 N 偶",
    }
R["exact_identity"] = ident

# ------------------------------------------------------------------
# (2) 结构常数：c(N)·λ_min → π²/4
# ------------------------------------------------------------------
Ns = [16, 32, 64, 128, 256, 512]
prod = []
for N in Ns:
    delta = 2 * np.cos(np.pi / (N + 1))
    lam_min = 2 - delta
    prod.append(c_disc(N) * lam_min)
R["structural_constant"] = {
    "N_list": Ns,
    "c_times_lambda_min": prod,
    "limit_pi2_over_4": float(np.pi ** 2 / 4),
    "converging": bool(abs(prod[-1] - np.pi ** 2 / 4) < 0.02),
}

# ------------------------------------------------------------------
# (3) arcsine 密度近似对奇异核失效：比值 → π³/2
# ------------------------------------------------------------------
def c_cont(N, ngrid=400000):
    delta = 2 * np.cos(np.pi / (N + 1))
    lam_min = 2 - delta
    x = np.linspace(lam_min, 2 - 1e-15, ngrid)
    rho = 1.0 / (np.pi * np.sqrt(4 - x ** 2))
    return np.trapezoid(rho * x ** (-2), x)

ratio = []
for N in [16, 32, 64, 128, 256]:
    ratio.append(c_disc(N) / c_cont(N))
R["arcsine_approximation_failure"] = {
    "N_list": [16, 32, 64, 128, 256],
    "c_disc_over_c_cont": ratio,
    "expected_constant_pi3_over_2": float(np.pi ** 3 / 2),
    "note": "密度近似（arcsine）对光滑观测有效（1.8 Wasserstein/propinquity 域），对奇异核 1/λ² 差常数因子 π³/2——框架环系数必须用精确离散和，不用密度积分",
}

# ------------------------------------------------------------------
# (4) 「跑动在 N 上」：d ln c / d ln N → 2（离散与连续一致）
# ------------------------------------------------------------------
lnN = np.log(Ns)
beta_disc = np.gradient(np.log([c_disc(N) for N in Ns]), lnN)
# 连续版：c_cont ∝ 1/λ_min ∝ (N+1)²/π² ⟹ d ln c/d ln N = 2N/(N+1) → 2
beta_cont = 2 * np.array(Ns) / (np.array(Ns) + 1)
R["running_in_N"] = {
    "beta_disc_dlnc_dlnN": beta_disc.tolist(),
    "beta_cont_theory_2N_over_N1": beta_cont.tolist(),
    "max_diff": float(np.max(np.abs(np.array(beta_disc) - np.array(beta_cont)))),
    "note": "d ln c/d ln N → 2（c ∝ N²）；框架原生「跑动在 N 上」与连续量纲嬗变同标度",
}

# ------------------------------------------------------------------
# (5) 有限性（无 UV 发散）
# ------------------------------------------------------------------
R["finiteness"] = {
    "N=128_c_disc": float(c_disc(128)),
    "N=128_lambda_min": float(2 - 2 * np.cos(np.pi / 129)),
    "conclusion": "c(N) 有限（无 UV 发散，观察者截断原生正则化）；c·λ_min → π²/4 是有限和的普适结构常数",
}

R["honest_conclusion"] = {
    "坐实（精确）": "① Σ1/λ_k² = (N/2)(N/2+1)（N 偶，精确恒等式）；② c(N)·λ_min → π²/4（结构常数）；③ arcsine 密度近似对奇异核差 π³/2（N 无关）；④ d ln c/d ln N → 2",
    "含义": "框架环系数是精确离散和（非密度积分）；「环系数×尺度破缺」= π²/4 是 N 不变量——锚的比值部分出现第一个纯数（与 κ=e−λ_min、λ_BCS=2/π 同族，先记录不解读）",
    "未做": "完整内涨落 D→D+A 圈图（规范场 β 全版）、f(0) 软截断、N↔μ 字典——本脚本只做离散谱环系数第一块",
    "三档": "恒等式层（无绝对尺度）/ 结构层（比值跑动在 N 上 + π²/4）/ 开放层（N↔μ 字典、锚的涌现）",
}
report(R, "exp_scale_anchor_discrete_pp")
