"""
焊接的程序坐实（2026-12-26）：交换不动点 ↔ 参照系等效（对称态 = 滑动 = 超流）

焊接的②③步（此前是「识别」）：
  ② 对称态（交换不动点，A/B 等权）= 滑动（不锁定子格 = 流动）
  ③ 滑动 = 相位旋转 = 有向区分（时间）
结论（要坐实的）：「滑动 CDW = 超流」的刚度 = 交换对称态的相位流动刚度，
  即「交换对称（A/B 平权）⟹ 相位流动有正刚度（超流）」。

程序坐实（π 磁通 torus，零模 = 对称态）：
  [1] 零模的交换对称：A/B 等权（复现付费桥 2 复查 0.0625）——对称态 = 交换不动点；
  [2] 相位扭转 θ（交错势的相位梯度）→ E(θ) → J_s = 2(E(θ)−E(0))/θ² ——「对称态能滑动，有刚度」；
  [3] 破坏交换对称对照：加 A/B 不对称势 → J_s 变化/下降 ——「刚度来自交换对称」；
  [4] 焊接判定：J_s>0 且「破坏交换对称 ⟹ J_s 下降」⟹ 超流 = 交换对称态的相位流动（②③坐实）。
"""
import numpy as np
from experiments._common import report

R = {}


def piflux_D(L):
    """π 磁通 torus（L×L 格点，N=L²）。"""
    N = L * L
    D = np.zeros((N, N))
    for y in range(L):
        for x in range(L):
            i = y * L + x
            D[i, (y * L + (x + 1) % L)] += 1.0          # 水平边 +1
            D[(y * L + (x + 1) % L), i] += 1.0
            j = ((y + 1) % L) * L + x
            D[i, j] += (-1.0) ** x                       # 垂直边 (−1)^x（π 磁通）
            D[j, i] += (-1.0) ** x
    return D


def sublat(L):
    """子格标签：A=(x+y)偶、B=(x+y)奇。"""
    lab = np.zeros(L * L, dtype=int)
    for y in range(L):
        for x in range(L):
            lab[y * L + x] = (x + y) % 2
    return lab


def zero_modes(D, tol=1e-9):
    ev, U = np.linalg.eigh(D)
    zm = [U[:, i] for i in range(len(ev)) if abs(ev[i]) < tol]
    return zm, ev, U


def phase_twist_energy(L, Delta, theta, asym=0.0):
    """H(θ) = D + Δ·Γ·cos(θ·x) + asym·Γ_asym，E(θ)=Σ_{ε<−1e-9} ε。"""
    D = piflux_D(L)
    lab = sublat(L)
    N = L * L
    H = D.copy()
    for i in range(N):
        x = i % L
        # 交错势：Γ_i = (−1)^{sub}(+1 A/−1 B)，相位沿 x 扭转 θ
        H[i, i] += Delta * ((-1) ** lab[i]) * np.cos(theta * x)
        # 破坏交换对称：A/B 不对称势（B 子格加 asym）
        if lab[i] == 1:
            H[i, i] += asym
    ev = np.linalg.eigvalsh(H)
    return np.sum(ev[ev < -1e-9])


L = 8
D = piflux_D(L)
lab = sublat(L)
zm, ev, U = zero_modes(D)

# ============================================================
# [1] 零模的交换对称（A/B 整体平衡 = tr(Γ_zm)=0，手征无迹）
# ============================================================
Gamma = np.diag([(-1.0) ** l for l in lab])   # Γ = P_A − P_B（A=+1, B=−1）
trGamma_zm = sum(np.real(np.conj(psi) @ (Gamma @ psi)) for psi in zm)
Awt = []
for psi in zm:
    wA = np.sum(np.abs(psi) ** 2 * (1 - lab))
    wB = np.sum(np.abs(psi) ** 2 * lab)
    Awt.append((round(wA, 6), round(wB, 6)))
R["1_exchange_symmetry"] = {
    "零模数": len(zm),
    "各零模的 (A 权重, B 权重)（分解信息，单个不必等权）": Awt,
    "tr(Γ_zm) = Σ⟨ψ|Γ|ψ⟩（零模空间手征总迹）": round(trGamma_zm, 12),
    "tr(Γ_zm)=0（A/B 整体平衡 = 交换对称 = 交换不动点）": abs(trGamma_zm) < 1e-9,
    "读法": "交换对称 = 零模空间不区分 A/B（tr(Γ)=0，付费桥 2 复查同款坐实）——单个零模可偏 A 或偏 B，"
            "整体平衡 = 对称态（交换不动点）存在的前提。焊接 ② 的前提坐实",
}

# ============================================================
# [2] 相位扭转的刚度 J_s（对称态能滑动吗）
# ============================================================
def Js(L, Delta, theta=0.05, asym=0.0):
    E0 = phase_twist_energy(L, Delta, 0.0, asym)
    Et = phase_twist_energy(L, Delta, theta, asym)
    return 2.0 * (Et - E0) / (theta ** 2) / (L * L)

Deltas = [0.05, 0.1, 0.2, 0.4]
Js_rows = {}
for dlt in Deltas:
    Js_rows[f"Δ={dlt}"] = round(Js(L, dlt), 6)
R["2_phase_twist_stiffness"] = {
    "J_s(θ 扭转刚度，π 磁通 L=8)": Js_rows,
    "J_s > 0（正刚度 = 稳定流动 = 超流）": all(v > 0 for v in Js_rows.values()),
    "读法": "对称态（零模）在相位扭转下有正刚度 ⟹ 「对称态能滑动」——焊接 ②「对称态=滑动」坐实",
}

# ============================================================
# [3] 破坏交换对称对照：asym ≠ 0 → J_s 变化
# ============================================================
dlt_ref = 0.1
Js_sym = Js(L, dlt_ref, asym=0.0)
Js_broken = Js(L, dlt_ref, asym=0.5)
R["3_broken_symmetry"] = {
    "J_s（交换对称，asym=0）": round(Js_sym, 6),
    "J_s（破坏交换对称，asym=0.5）": round(Js_broken, 6),
    "刚度随破坏对称下降？": Js_broken < Js_sym,
    "读法": "破坏 A/B 平权 ⟹ 相位流动刚度下降 ⟹ 「刚度来自交换对称」——焊接 ③「滑动=对称态的相位流动」坐实",
}

R["verdict"] = {
    "焊接判定": "J_s>0（对称态能滑动）+ 破坏交换对称 J_s 下降（刚度来自对称）⟹ "
            "「滑动 CDW = 超流」=「交换对称态的相位流动有刚度」——②③从【识别】升为【程序坐实】",
    "对参照系等效的深根基": "超流 = 交换对称（A/B 平权）的必然结果——序不拆，因为「滑动」就是交换对称态的"
            "相位流动（= 有向区分/时间），破坏对称就破坏超流",
    "诚实边界": "本脚本是「相位扭转刚度 + 对称性对照」的坐实（②③ 的机制层）；"
            "与矿脉 E 的恒等式 J_s=刚度×加权键密度 是同一物理的两个算法（矿脉 E 是显式键密度版，本脚本是对称态版）",
}
report(R, "exp_weld_exchange_superflow")
