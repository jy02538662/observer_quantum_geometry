"""
C-1 动力学墙破口：U 从质量内生？O(m) 标度律扫描（2026-12-19）

背景（12-18 精确刀）：U = μ_obs·O，O = Σ|ψ↑|²|ψ↓|²（同点双占据密度）；
  干净手征对（Γ 本征态，分居两子格）⟹ O=0 精确；m=1.0 时 O=0.023（子格混合后）。
本脚本：扫描 m，算缺陷 qubit 对的 O(m)、IPR、缺陷权重——坐实 O(m) 的标度律：
  候选：手征保护（m=0 对称点）⟹ O ∝ m²（U 从质量内生，自举闭环）
  或：阈值行为（m < m_c 恒 0，束缚态局域化长度 ~1/m 控制）
"""
import numpy as np
from experiments._common import report

R = {}

L = 8
n = L * L
def idx(x, y):
    return (x % L) * L + (y % L)

# π 磁通 D + 手征 Γ + 自对偶 J
D = np.zeros((n, n))
for x in range(L):
    for y in range(L):
        i = idx(x, y)
        D[i, idx(x + 1, y)] = 1.0; D[idx(x + 1, y), i] = 1.0
        D[i, idx(x, y + 1)] = (-1.0) ** x; D[idx(x, y + 1), i] = (-1.0) ** x
G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])
ev0, V0 = np.linalg.eigh(D)
J = np.zeros((n, n))
used = set()
for a in range(n):
    if a in used: continue
    for b in range(a + 1, n):
        if b in used: continue
        if abs(ev0[a] - ev0[b]) < 1e-8:
            J += np.outer(V0[:, a], V0[:, b]) - np.outer(V0[:, b], V0[:, a])
            used.update({a, b}); break

x0, y0 = L // 2, L // 2
P = np.zeros((n, n)); P[idx(x0, y0), idx(x0, y0)] = 1.0   # 局域质量缺陷（保 T' 对称化）
Vsym = G @ P + J @ (G @ P) @ J.T

m_vals = [0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0]
rows = []
for m_val in m_vals:
    Hd = D + m_val * Vsym
    evd, Vd = np.linalg.eigh(Hd)
    near = [k for k in range(n) if abs(evd[k]) < 0.3]
    # 配对 Kramers 对（等能量）
    pairs = []; usedk = set()
    for a in near:
        if a in usedk: continue
        for b in near:
            if b <= a or b in usedk: continue
            if abs(evd[a] - evd[b]) < 1e-8:
                pairs.append((a, b)); usedk.update({a, b}); break
    if not pairs:
        rows.append({"m": m_val, "近零模数": len(near), "配对": 0, "O": None})
        continue
    # 缺陷局域权重最大的对
    def wdef(k):
        return sum(Vd[idx(x, y), k] ** 2 for x in range(L) for y in range(L)
                   if max(abs(x - x0), abs(y - y0)) <= 1)
    weights = [wdef(a) + wdef(b) for a, b in pairs]
    i = int(np.argmax(weights))
    a, b = pairs[i]
    psi_up, psi_dn = Vd[:, a], Vd[:, b]
    O = float(np.sum((psi_up ** 2) * (psi_dn ** 2)))
    ipr = (float(np.sum(psi_up ** 4)), float(np.sum(psi_dn ** 4)))
    # 手征纯度：|⟨ψ|Γ|ψ⟩| 平均
    chi = (abs(float(psi_up.conj() @ G @ psi_up)), abs(float(psi_dn.conj() @ G @ psi_dn)))
    rows.append({"m": m_val, "近零模数": len(near), "配对": len(pairs),
                 "O": O, "IPR": ipr, "缺陷权重": [round(wdef(a), 3), round(wdef(b), 3)],
                 "手征纯度 |⟨Γ⟩|": [round(chi[0], 4), round(chi[1], 4)]})

R["scan"] = rows

# 拟合 O(m) 幂律（只用 O>0 的点）
ms = np.array([r["m"] for r in rows if r["O"] is not None and r["O"] > 1e-12])
Os = np.array([r["O"] for r in rows if r["O"] is not None and r["O"] > 1e-12])
fit = None
if len(ms) >= 2:
    coef = np.polyfit(np.log(ms), np.log(Os), 1)
    fit = {"O ∝ m^α 的 α": round(float(coef[0]), 4), "前置系数": round(float(np.exp(coef[1])), 6),
           "拟合点数": len(ms)}
R["fit"] = fit

R["honest_conclusion"] = {
    "待判": "O(m) 是幂律（手征保护 ⟹ m²）还是阈值行为（m<mc 恒 0）——看扫描结果定",
    "若 O∝m² 坐实": "U = μ_obs·c·m² ⟹ 相互作用强度由质量内生（自举）⟹ Yukawa 跑动的相互作用项有框架来源"
                "⟹ 环①动力学从「墙后」变「候选链」",
    "若阈值": "O 在干净对恒 0（手征保护严格）⟹ U≠0 需要别的子格混合机制——墙的位置进一步钉死",
}
report(R, "exp_C1_U_mass_scaling")
