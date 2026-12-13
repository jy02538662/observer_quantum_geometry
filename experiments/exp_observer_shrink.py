"""用户洞见「内缩外就涨」：膨胀 = 观察者有限性缩小（N 或 λ_min 演化）

候选机制链：
1. 观察的累积 = 循环圈数 = 时间（时间 = 自指循环，已证）；
2. 观察者有限性 N(a) 随宇宙演化增大（观察累积）⟹ λ_min(a) = π²/N(a)² 缩小（内缩）；
3. ρ_Λ(a) = (λ_c - λ_min(a))Λ⁴ 随 λ_min 缩小而增大（外涨）；
4. w(a) = -1 - (1/3) d ln ρ_Λ/d ln a —— 对照 ΛCDM 的 w=-1。

验证 N(a) 的几个候选形式，看 w 的差异大小：
- 候选 A：N ∝ a（线性）
- 候选 B：N ∝ a²（平方）
- 候选 C：λ_min ∝ a^{-k} 直接演化（跳过 N）
"""
import numpy as np
from experiments._common import report

results = {}

lambda_c = 2.0
N0 = 128.0
lambda_min0 = np.pi**2 / N0**2  # ≈ 6.02e-4（现在的红外截断）

# === 候选 A：N ∝ a（线性） ===
# λ_min(a) = π²/(N0·a)² = λ_min0/a²
# w(a) = -1 - (1/3)·a·(dρ_Λ/da)/ρ_Λ = -1 - (2/3)·λ_min(a)/(λ_c - λ_min(a))
def w_candidate(a, k):
    # λ_min(a) = λ_min0 / a^k（k=2 对应 N∝a）
    lm = lambda_min0 / a**k
    return -1.0 - (1.0/3.0) * k * lm / (lambda_c - lm)

results['candidate_N_linear'] = {
    'a=1（现在）w': float(w_candidate(1.0, 2)),
    'a=0.5 w': float(w_candidate(0.5, 2)),
    'a=0.1（过去）w': float(w_candidate(0.1, 2)),
    'ΛCDM w': -1.0,
    '现在差异': float(w_candidate(1.0, 2) - (-1.0)),
    '过去差异': float(w_candidate(0.1, 2) - (-1.0)),
}

# === 候选 B：N ∝ a²（平方，观察累积更快） ===
# λ_min(a) = λ_min0/a⁴，k=4
results['candidate_N_square'] = {
    'a=1（现在）w': float(w_candidate(1.0, 4)),
    'a=0.5 w': float(w_candidate(0.5, 4)),
    'a=0.1（过去）w': float(w_candidate(0.1, 4)),
    '现在差异': float(w_candidate(1.0, 4) - (-1.0)),
    '过去差异': float(w_candidate(0.1, 4) - (-1.0)),
}

# === 差异大小分析：w 差异 ∝ λ_min/λ_c ===
results['difference_scale'] = {
    'λ_min 现在': float(lambda_min0),
    'λ_c': float(lambda_c),
    'λ_min/λ_c': float(lambda_min0 / lambda_c),
    '结论': '无论 N 怎么演化，w 差异都是 O(λ_min/λ_c) ≈ 3e-4 量级——太小，DESI 误差 0.068 测不出',
}

# === 要测出差异（0.02 量级），需要什么 ===
# w 差异 = (k/3)·λ_min/(λ_c-λ_min) ≈ (k/3)·λ_min/λ_c
# 要差异 0.02：k·λ_min/λ_c/3 = 0.02 ⟹ k = 0.06·λ_c/λ_min = 0.06·2/6.02e-4 ≈ 200
# 即 N ∝ a^100（N 演化 100 次方）——极端快，无物理依据
results['what_needed'] = {
    '要差异 0.02 需要的 k': float(0.06 * lambda_c / lambda_min0),
    '含义': 'N ∝ a^100（观察者有限性演化极端快）才给可测差异——无物理依据',
    '诚实结论': '「内缩外涨」的简单形式（N 或 λ_min 演化）给 w 差异 O(λ_min/λ_c)≈3e-4，太小测不出；要可测差异需 N 演化极端快，无依据',
}

report(results, "exp_observer_shrink")
