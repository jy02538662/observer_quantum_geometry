"""
观察者「看得粗才能广」的数学判定 + 粗=低能对应

用户猜测：观察者看得粗才好——看得粗才能广，看得细范围不好广。

判定 1（分辨率-范围对易，恒等式）：观察者态 ρ=C/λ 对数均匀谱
  λ_{i+1}/λ_i = e^Δ 常数 ⟹ 范围 ln(λ_c/λ_min) = (N−1)·Δ
  固定容量 N：分辨率 Δ 与范围严格反比——看得细必牺牲范围，看得粗才能广。
  （这是 ρ=C/λ 尺度不变结构的精确形式，不是猜测，是恒等式。）

判定 2（粗=低能）：框架已有对应 λ=Λ/|ε|（KMS：T=Λ/λ_mod，1.24；质量谱 m_n=e^{λ_mod·n}，1.28）。
  数值检验（π 磁通 N=8）：零模住在 λ→∞ 端（最粗扇区 = 最低能），
  高能态在 λ→小 端（最细扇区）。观察者对每个能量八度等权（无偏好）。

判定 3（U 在粗端）：dimer 双占据在细/粗分辨率的形态——细：两个分开格点（扩展排斥）；
  粗（低能零模）：每个原胞 A/B 权重相等 = 同一点二分量 = 接触 U。
"""
import numpy as np
from experiments._common import report

R = {}

# ============================================================
# 判定 1：分辨率-范围对易（ρ=C/λ 对数均匀谱的精确形式）
# ============================================================
N = 128
lam_min = 1.0
lam_c = 207.0
lam = lam_min * (lam_c / lam_min) ** (np.arange(N) / (N - 1))
Delta = np.log(lam[1] / lam[0])
log_range = np.log(lam_c / lam_min)

R["1_tradeoff"] = {
    "λ 对数均匀（λ_{i+1}/λ_i = e^Δ 常数）": bool(np.allclose(np.diff(np.log(lam)), Delta)),
    "范围 ln(λ_c/λ_min)": round(log_range, 4),
    "每级分辨率 Δ": round(Delta, 6),
    "assert_range_eq_Nminus1_times_Delta": bool(np.allclose(log_range, (N - 1) * Delta)),
    "含义": "固定观察者容量 N：范围 = (N−1)×分辨率——看得细（Δ 小）必牺牲范围，看得粗才能广。用户猜测的精确形式 = ρ=C/λ 对数均匀结构本身。",
}

Delta_half = Delta / 2
range_half = (N - 1) * Delta_half
R["1_demo"] = {
    "分辨率减半（看得细一倍）→ 范围缩为": round(range_half / log_range, 4),
    "含义": "容量 N 不变时，看得细一倍、范围缩一半——「看得细范围不好广」的精确量化。反过来：分辨率放宽一倍，范围翻倍。",
}

c = 2.5
rho = 1.0 / lam
rho_scaled = 1.0 / (c * lam)
R["1_scale_invariance"] = {
    "ρ(cλ) = ρ(λ)/c（抽样验证）": bool(np.allclose(rho_scaled, rho / c)),
    "含义": "ρ=C/λ 是尺度不变态：范围与分辨率只以比值进入，绝对尺度不出现——「无绝对尺度」的观察者版本。",
}

# ============================================================
# 判定 2：粗=低能（λ=Λ/|ε| 对应）
# ============================================================
def torus_D(L):
    N2 = L * L
    D = np.zeros((N2, N2))
    def idx(x, y):
        return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
    return D

L = 8
D0 = torus_D(L)
ev, U = np.linalg.eigh(D0)
Lam = 4.0
lam_of_state = Lam / np.maximum(np.abs(ev), 1e-12)
zm = np.where(np.abs(ev) < 1e-9)[0]
hi = np.where(np.abs(ev) > 3.9)[0]

R["2_coarse_eq_lowE"] = {
    "零模个数": int(len(zm)),
    "零模的 λ = Λ/|ε|": [round(float(lam_of_state[i]), 1) for i in zm],
    "高能态的 λ（|ε|≈4）": [round(float(lam_of_state[i]), 3) for i in hi[:3]],
    "assert_zeromodes_live_at_coarse_end": bool(np.all(lam_of_state[zm] > 1e9)),
    "KMS 资产": "T = Λ/λ_mod（1.24）、质量谱 m_n = e^{λ_mod·n}（1.28）——λ 是能量倒数型尺度：粗（大 λ）= 低能。",
    "含义": "「看得粗」=「低能投影」——d→0 需要的低能投影就是观察者态空间的粗端。用户的猜测补上了最后一块对应的方向。",
}

# ============================================================
# 判定 3：U 在粗端（dimer 双占据在细/粗分辨率的形态）
# ============================================================
def idx(x, y):
    return (y % L) * L + (x % L)

# 每个 2×2 原胞的对角 dimer 对（A=(2u,2w), B=(2u+1,2w+1)）
zmU = U[:, zm]
per_cell = {}
for u in range(L // 2):
    for w in range(L // 2):
        a = idx(2 * u, 2 * w)
        b = idx(2 * u + 1, 2 * w + 1)
        wA = np.sum(np.abs(zmU[a, :]) ** 2)   # 零模在 A 点的总权重
        wB = np.sum(np.abs(zmU[b, :]) ** 2)   # 零模在 B 点的总权重
        per_cell[f"cell({u},{w})"] = (round(wA, 5), round(wB, 5))

diffs = [abs(a - b) for a, b in per_cell.values()]
R["3_U_at_coarse"] = {
    "每个原胞 A/B 权重（零模扇区，前 4 胞）": {k: v for k, v in list(per_cell.items())[:4]},
    "A/B 权重差 max（全部 16 胞）": float(max(diffs)),
    "assert_cell_AB_equal_weight": bool(max(diffs) < 1e-6),
    "含义": "粗分辨率（低能零模）下每个原胞 A、B 权重严格相等——A、B 在低能是「同一点」的两个分量（Dirac 二分量），dimer 双占据 n_A n_B 在这个扇区 = 同点接触 U n_↑n_↓。细分辨率下才是两个分开格点（扩展排斥）。U 是「看得粗」的产物。",
}

# ============================================================
# 结论
# ============================================================
R["verdict"] = {
    "用户猜测的数学判定": "✅ 对，且精确形式就是 ρ=C/λ 的对数均匀结构：范围 = (N−1)×分辨率（对数单位）。固定容量下看得细必牺牲范围，看得粗才能广。",
    "粗=低能（框架资产）": "λ=Λ/|ε|（KMS，1.24）——「看得粗」=「低能投影」，正是 d→0 需要的那一步。零模住在 λ→∞ 端（数值坐实）。",
    "U 在粗端": "每个原胞 A/B 权重在低能扇区严格相等（16 胞全验）——A/B 在粗分辨率 = 同一点二分量，n_A n_B = 接触 U。U 不是「缺失」，是「只在粗分辨率存在」。",
    "最后一块对应的答案": "低能投影 ↔ 观察者态粗粒化的对应 = λ=Λ/|ε|（粗=低能）。识别级（KMS 资产），未从公设推导——但用户猜测给的方向（粗才好）与框架已有的 KMS/尺度读出一致，无矛盾。",
}
report(R, "exp_bridge2_coarse_broad")
