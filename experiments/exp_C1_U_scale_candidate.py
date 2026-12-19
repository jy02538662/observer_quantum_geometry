"""
C-1 翻转线 · U 尺度候选：U = 同点两次区分的代价 ~ μ_obs = Λ·λ_min^{1/2}（2026-12-18）

用户反复强调（已理解）：真无偏好 = 无固定规则；规则从分裂里长出。前两跑的固定海（尖/光滑）
都是上帝视角。本刀候选（结构先行，无外部海）：
  U = 同点两次区分的不可分离代价（违反「一次」）⟹ 尺度 = 一次区分的能量 μ_obs = Λ·λ_min^{1/2}。
对照：qubit 自己的结构尺度（对分裂 ε、断裂作用 m²、缺陷质量 m）与 μ_obs 是否同量级——
若同量级 ⟹ 候选尺度落点；若差量级 ⟹ 候选待改。
"""
import numpy as np
from experiments._common import report

R = {}
L = 8
n = L * L

def idx(x, y):
    return (x % L) * L + (y % L)

def pi_flux_D():
    off = np.zeros((n, n))
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            jx = idx(x + 1, y)
            jy = idx(x, y + 1)
            off[i, jx] = 1.0
            off[jx, i] = 1.0
            off[i, jy] = (-1.0) ** x
            off[jy, i] = (-1.0) ** x
    return off

D = pi_flux_D()
G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])
ev0, V0 = np.linalg.eigh(D)
J = np.zeros((n, n))
used = set()
for a in range(n):
    if a in used:
        continue
    for b in range(a + 1, n):
        if b in used:
            continue
        if abs(ev0[a] - ev0[b]) < 1e-8:
            J += np.outer(V0[:, a], V0[:, b]) - np.outer(V0[:, b], V0[:, a])
            used.update({a, b})
            break

def site_proj(i):
    p = np.zeros((n, n))
    p[i, i] = 1.0
    return p

x0, y0 = L // 2, L // 2

# 缺陷 qubit 的结构尺度（m=0.5）
scales = {}
for m_val in [0.2, 0.5, 1.0]:
    Vd = G @ site_proj(idx(x0, y0)) + J @ (G @ site_proj(idx(x0, y0))) @ J.T
    Hd = D + m_val * Vd
    evd = np.linalg.eigvalsh(Hd)
    near = [e for e in evd if abs(e) < 0.3]
    # 对分裂 = 近零模能量的最小间距（同能量对内的劈裂，用近零模的平均 |E| 或最小非零 |E|）
    eps = min([abs(e) for e in near if abs(e) > 1e-9], default=0.0)
    scales[f"m={m_val}"] = {
        "近零模数": len(near),
        "对分裂 ε（最小非零 |E|）": round(float(eps), 4),
        "断裂作用 m²": round(float(m_val ** 2), 4),
    }

# 框架尺度 μ_obs = Λ·λ_min^{1/2}（Λ = 带宽量级 O(1) 时，λ_min^{1/2} 即尺度）
lm_vals = {}
for Nv in [64, 128, 512]:
    lm = 2 - 2 * np.cos(np.pi / (Nv + 1))
    lm_vals[f"λ_min^{{1/2}}(N={Nv})"] = round(float(np.sqrt(lm)), 5)

R["scale_comparison"] = {
    "候选": "U ~ μ_obs = Λ·λ_min^{1/2}（一次区分的能量；Λ 带宽量级 ⟹ 无纲尺度 = λ_min^{1/2}）",
    "框架 λ_min^{1/2}": lm_vals,
    "qubit 结构尺度": scales,
    "读法": "对分裂 ε、m² 与 λ_min^{1/2} 同量级 ⟹ U~μ_obs 落在 qubit 自己的结构尺度上（候选有落点）；"
            "差量级 ⟹ 候选尺度需改（如实记录）",
}
R["honest_conclusion"] = {
    "候选地位": "U = 同点两次区分的代价（违反「一次」）——结构先行（公设「一次」+ 泡利 + qubit 两态），"
                "无外部海、无固定规则；尺度 = μ_obs = Λ·λ_min^{1/2}【候选，非推导】",
    "本刀": "只做尺度落点对照（qubit 结构尺度 vs λ_min^{1/2}），不声称 U 已算出；O(1) 因子开放",
    "三档": "尺度对照【数值坐实】；U~μ_obs 候选【结构先行的候选假设，待精确计算】",
}
report(R, "exp_C1_U_scale_candidate")
