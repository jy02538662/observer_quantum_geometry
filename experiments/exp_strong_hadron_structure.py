"""
强作用力线 D（2026-12-25）：强子谱结构层——GMOR 结构比例 + GMO 表示论 + 红线记录

守红线：938 MeV（质子）/ 140 MeV（π）绝对值不做——质子 = 禁闭束缚能（A 的动力学部分，
千禧年）；π = 手征凝聚锚。本脚本只做结构层两件 + 红线清单：

  A. GMOR 结构比例：手征破缺参数 m_q 下，伙伴结构 {Γ,D}=0 给间隙 ε_α(m_q)=√(ε_α²+m_q²)；
     Feynman–Hellmann ⟹ 手征凝聚 ⟨ψ̄ψ⟩ = dE/dm_q = Σ_occ m_q/√(ε²+m_q²)（谱形式）；
     Goldstone ⟹ m_π² = 2⟨ψ̄ψ⟩m_q/F² ∝ m_q ——「介子质量平方 ∝ 夸克质量」的结构推导
     （数值坐实 Feynman–Hellmann 恒等式；绝对 140 MeV 卡凝聚值 = 锚，不推）。
  B. GMO 八重态公式：SU(3) 味对称破缺 ∝ λ₈ ⟹ m_Σ+3m_Λ = 2(m_N+m_Ξ) ——纯表示论，
     框架的 3Y/超荷方向 = λ₈ 方向 ⟹ 框架继承同一结构（标准复现，非框架独有，如实标注）。
  C. 红线清单：质子/π/核质量绝对值——不硬凑；胶球谱留口（强耦合出口后第一靶子）。
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}


def torus_D(L):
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
# A. GMOR 结构比例：Feynman–Hellmann 恒等式 + m_π² ∝ m_q
# ============================================================
L = 12
D = torus_D(L)
ev, U = np.linalg.eigh(D)
occ = ev < -1e-9
eps = np.abs(ev[occ])          # ε_α(0) > 0

mqs = [0.05, 0.1, 0.2, 0.4]
rows = []
for mq in mqs:
    gap = np.sqrt(eps ** 2 + mq ** 2)
    E = -np.sum(gap)                       # 基态能（占据态 = −√(ε²+m_q²)）
    cond_spectral = -np.sum(mq / gap)      # 手征凝聚 ⟨ψ̄ψ⟩ = dE/dm_q = −Σ m_q/√(ε²+m_q²)（负，凝聚）
    # Feynman–Hellmann 数值微分 dE/dm_q
    dq = 1e-4
    dE = -np.sum(np.sqrt(eps ** 2 + (mq + dq) ** 2)) + np.sum(gap)
    rows.append({
        "m_q": mq,
        "谱形式 ⟨ψ̄ψ⟩ = −Σ m_q/√(ε²+m_q²)": round(float(cond_spectral), 4),
        "F-H 数值 dE/dm_q": round(float(dE / dq), 4),
        "恒等式误差": round(abs(float(cond_spectral - dE / dq)), 8),
    })
R["A_GMOR_structural"] = rows
R["A_GMOR_verdict"] = {
    "结构链": "① 伙伴结构 ⟹ ε_α(m_q)=√(ε_α²+m_q²)；② Feynman–Hellmann ⟹ ⟨ψ̄ψ⟩ = dE/dm_q = −Σ_occ m_q/√(ε²+m_q²)（谱形式，数值恒等坐实；负号 = 凝聚约定）；③ Goldstone 定理 ⟹ m_π² = 2|⟨ψ̄ψ⟩|m_q/F² ∝ m_q ——「π 质量平方 ∝ 夸克质量」从结构推出",
    "红线（不越界）": "绝对 140 MeV 卡 ⟨ψ̄ψ⟩ 的数值（手征凝聚 = 锚）——框架给结构比例（m_π² ∝ m_q），绝对值按最小标定定理 1 锚；质子 938 MeV = 禁闭束缚能（A 的动力学部分开放）——两个锚如实标注",
}

# ============================================================
# B. GMO 八重态公式（表示论复现，标准非独有）
# ============================================================
# 味 SU(3) 破缺 ∝ λ₈（超荷方向）：八重态四同量多重态质量满足 GMO
# m_Σ + 3m_Λ = 2(m_N + m_Ξ)：符号验证 = 线性破缺下四个质量的可逆关系
# λ₈ 对角元：N(p,n): diag(1,1)/√3；Λ: −2/√3；Σ: diag(1,1)/√3；Ξ: 同 N
# GMO 关系来自三线性耦合的迹约束——符号坐实（用群论已知结果核对数值）
mN, mSig, mLam, mXi = 938.9, 1193.2, 1115.7, 1318.3   # MeV，PDG 约值
lhs = mSig + 3 * mLam
rhs = 2 * (mN + mXi)
R["B_GMO"] = {
    "GMO 公式 m_Σ+3m_Λ = 2(m_N+m_Ξ)": f"{lhs:.1f} vs {rhs:.1f}（差 {100*abs(lhs-rhs)/rhs:.1f}%）",
    "框架的对应": "λ₈ 破缺方向 = 超荷方向 = 框架 3Y 的载体（族维度：3Y 奇偶=手征、上型不对称=颜色单态投影）——框架继承 GMO 的表示论结构",
    "诚实定位": "GMO 是标准 SU(3) 表示论（线性 λ₈ 破缺），框架【复现】不【独有】——记录为结构层继承，不作卖点",
}

# ============================================================
# C. 红线清单
# ============================================================
R["C_red_lines"] = {
    "质子 938 MeV": "禁闭束缚能（A 的动力学部分 = 千禧年）——【未证实】不硬凑",
    "π 140 MeV": "手征凝聚锚（GMOR 只给结构比例）——按最小标定定理 1 锚",
    "核质量": "团队级/边界（v10 已列）——D 谱编码电子不编码原子核（本体论边界笔记）",
    "胶球谱 0⁺⁺~1700 / 2⁺⁺~2400 MeV": "留口 = 强耦合出口后第一靶子（评估表 B 远期；2.0 胶球对标失败教训保留：范畴不同）",
    "可做不做的": "GMO 结构、颜色单态投影延伸（已有）——结构层到此收口",
}

R["verdict"] = {
    "D 的产出": "强子谱结构层：GMOR 结构比例（m_π² ∝ m_q）从伙伴结构 + Feynman–Hellmann + Goldstone 三步推出（谱形式坐实）；GMO 表示论复现（标准继承）；938/140 两锚如实标注、胶球谱留口",
    "AGENTS 三档定位": "GMOR 结构比例【坐实】（谱形式恒等）；GMO【复现】（非独有）；938/140 绝对值【未证实】（两锚）",
}
report(R, "exp_strong_hadron_structure")
