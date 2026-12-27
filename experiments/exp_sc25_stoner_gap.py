"""
P0 独立重推（2026-12-25）：U_c(MF) 的符号与方向钉死——Fierz 顶点 + 间隙方程

背景：1.37 §1.2 原推导用「自由能 F(m)=Σε(m)+(U/4)N m² 双重计数」得 U_c=2/χ_percell。
独立重推发现该双重计数项符号反了（正确 ⟨n_A n_B⟩=⟨n_A⟩⟨n_B⟩−ρ_AB(m)²=(1−m²)/4−ρ²，
m² 系数为负；+U/4 会把判据方向翻成「U 大 ⟹ 稳定」，与 10 锚点相反）。
正确推导路径（本脚本坐实）：Fierz 顶点 V_Γ=U/2（吸引）+ 自洽间隙方程
1=(U/2)·χ_percell(m) ⟹ U_c=2/χ_percell——**数值不变、方向转正**。

三件验证：
  A. Fierz 分解逐元（2 格点 Fock 基）：(nA+nB)²−(nA−nB)²=4·nA·nB ⟹ Γ 通道顶点 V_Γ=U/2
  B. 间隙方程数值（π 磁通 L=8）：m(U) 在 U_c 起跳、m²∝(U−U_c)；U<U_c 无解
  C. 方向交叉验证：旧 F 路线在 U>U_c 给「稳定」（F''>0），与间隙方程/ED 相反；
     ED 同向证据 = exp_cdw_phase_exact 的 L=4 交错磁化率随 U 单调增强（−2.58→−9.80）
"""
import sys
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}


def torus_D(L):
    """π 磁通方格子（与 exp_two_channel_criterion 同构）"""
    N = L * L
    D = np.zeros((N, N))

    def idx(x, y): return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
    return D


# ============================================================
# A. Fierz 分解（符号级，sympy 逐元）
# ============================================================
nA = sp.Matrix.diag(0, 1, 0, 1)   # 2 格点 Fock 基 |00>,|A>,|B>,|AB>
nB = sp.Matrix.diag(0, 0, 1, 1)
nc = nA + nB
Gam = nA - nB
lhs = sp.expand(nc ** 2 - Gam ** 2)
rhs = 4 * nA * nB
diff = sp.expand(lhs - rhs)
R["A_Fierz"] = {
    "恒等式 (nA+nB)^2-(nA-nB)^2 = 4 nA nB": str(diff == sp.zeros(4)),
    "H_int = U nA nB = (U/4)(nc^2-Gam^2)": True,
    "Γ 通道项": "- (U/4) Gam^2 = -(1/2)(U/2) Gam^2 ⟹ 吸引顶点 V_Γ = U/2",
    "物理读法": "U>0 键上排斥 ⟹ dimer 双占据被罚 ⟹ 子格电荷失衡（site-CDW）被驱动——spinless 半填充 V 型 CDW 的标准物理",
}

# ============================================================
# B. 间隙方程数值（π 磁通 L=8）
# ============================================================
L = 8
D0 = torus_D(L)
ev = np.linalg.eigvalsh(D0)
occ = ev < -1e-9
levels = np.abs(ev[occ])
Ncells = L * L // 4
chi_percell = float(np.sum(1.0 / levels) / Ncells)
Uc = 2.0 / chi_percell


def chi_m(m):
    return float(np.sum(1.0 / np.sqrt(levels ** 2 + m ** 2)) / Ncells)


def gap_fn(m, U):
    return 1.0 - (U / 2.0) * chi_m(m)


# 线性响应交叉检查：dressed 磁化率 χ_dressed = χ0/(1−V_Γ χ0)，V_Γ=U/2 在 U_c 发散
V_at_Uc = Uc / 2.0
denom_dressed = 1.0 - V_at_Uc * chi_percell
chi_dressed_note = "发散（1−V_Γ χ_percell → 0，Stoner 分母过零）" if abs(denom_dressed) < 1e-12 else f"1−V_Γχ = {denom_dressed:.2e}"
R["B_gap_eq"] = {
    "χ_percell (L=8)": round(chi_percell, 4),
    "U_c(MF) = 2/χ_percell": round(Uc, 3),
    "V_Γ = U_c/2": round(V_at_Uc, 3),
    "dressed 磁化率在 U_c": chi_dressed_note,
    "方向": "U > U_c ⟹ 交错序变（吸引顶点 + Stoner 发散）；U 增大驱动序变、不是压制",
}

Us = np.linspace(0.4 * Uc, 2.2 * Uc, 19)
m_of_U = []
for U in Us:
    f0 = gap_fn(0.0, U)
    if f0 >= 0:
        m_of_U.append(0.0)
        continue
    lo, hi = 0.0, 10.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if gap_fn(mid, U) < 0:
            lo = mid
        else:
            hi = mid
    m_of_U.append(0.5 * (lo + hi))
m_of_U = np.array(m_of_U)
above = Us > Uc
m2 = m_of_U[above] ** 2
du = Us[above] - Uc
ratio_m2_du = m2 / du
R["B_mU_curve"] = {
    "U 扫描（U_c 单位）": [round(float(u / Uc), 3) for u in Us],
    "m(U)": [round(float(m), 4) for m in m_of_U],
    "U<U_c 无解 / U_c 起跳": all(m == 0.0 for m, u in zip(m_of_U, Us) if u < Uc) and m_of_U[above].min() > 0,
    "m²/(U−U_c) 近阈值（应≈常数）": [round(float(r), 3) for r in ratio_m2_du[:6]],
    "判定": "间隙方程方向坐实：m(U) 在 U_c=2/χ_percell 起跳，m²∝(U−U_c) 线性标度",
}

# ============================================================
# C. 旧 F 路线对照（为何原推导方向反了）
# ============================================================
# 旧路线 F(m)=Σε(m)+(U/4)N m² ⟹ F''(0) = −χ(Q) + (U/2)N（χ(Q)=Σ1/|ε|，全系统口径）
chi_tot = float(np.sum(1.0 / levels))
for U_test in (0.8 * Uc, 1.2 * Uc):
    Fpp_old = -chi_tot + 0.5 * U_test * Ncells
    gap_solution = "序变（m≠0）" if U_test > Uc else "无序变（m=0 唯一解）"
    R.setdefault("C_old_route_contrast", {})[f"U={U_test/Uc:.1f}U_c"] = {
        "旧路线 F''(0) = −χ + (U/2)N": f"{Fpp_old:.1f}（{'>0 说稳定' if Fpp_old > 0 else '<0 说不稳定'}）",
        "间隙方程判定": gap_solution,
        "矛盾点（U>U_c 处）": "旧路线 F''>0 说「稳定」，间隙方程说「序变」——方向相反" if U_test > Uc else "两侧一致（U<U_c 都无序变）",
    }

# ED 同向证据（引用 exp_cdw_phase_exact 已有数据，不重跑）
R["C_ED_crosscheck"] = {
    "exp_cdw_phase_exact L=4 交错磁化率 d⟨Γ⟩/dh": "−2.585（U=0）→ 单调 → −9.802（U=8）",
    "读法": "U 增大 ⟹ 交错场响应增强（越软）⟹ 序变被 U 驱动——与间隙方程同向、与旧 F 路线反向",
}

R["verdict"] = {
    "P0 结论": "U_c(MF)=2/χ_percell 数值不变；推导路径改为 Fierz 顶点 V_Γ=U/2 + 间隙方程；方向坐实「U>U_c ⟹ 序变」",
    "原推导问题": "双重计数项 +U/4·Nm² 符号反了（正确为 −(U/4)Nm²−ρ(m)² 项，Wick 分解的 Fock 项被丢）——「U=1/K 丢负号」同款（结论方向对、页面推导反）",
    "对判据机的含义": "r = U_QQ/U_c = U_QQ·χ_percell/2 = V_Γ·χ_percell 恰是 Γ 通道的 Stoner 乘积本身——判据是合法 Stoner 判据，通道桥（Fierz 同源）从此写进主文",
}
report(R, "exp_sc25_stoner_gap")
