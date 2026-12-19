"""
C-1 非微扰计算框架第一实例：缺陷杂交 U_eff(d) 标度律（2026-12-19）

框架的非微扰计算 = 「无偏好 ⟹ 极值」+ 格点精确对角化（不微扰展开）。
第一实例：两个对称化质量缺陷（保 T'）的束缚态杂交能隙 Δ(d) = 缺陷间有效相互作用 U_eff(d)。
本脚本：扫描缺陷间距 d，算近零模成键/反键能级劈裂，拟合标度律。
物理预期：U_eff(d) ~ e^{−d/ξ}（束缚态指数衰减，ξ ~ 1/m = 局域长度）——相互作用标度律由质量内生。
"""
import numpy as np
from experiments._common import report

R = {}

L = 12
n = L * L
def idx(x, y):
    return (x % L) * L + (y % L)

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
m_val = 1.0

def sym_defect(cx, cy):
    P = np.zeros((n, n)); P[idx(cx, cy), idx(cx, cy)] = 1.0
    return G @ P + J @ (G @ P) @ J.T

rows = []
for d in [2, 3, 4, 5, 6]:
    Vd = sym_defect(x0, y0) + sym_defect(x0, y0 + d)
    Hd = D + m_val * Vd
    evd = np.linalg.eigvalsh(Hd)
    near = evd[np.abs(evd) < 0.3]
    near = np.sort(near)
    if len(near) >= 4:
        gap = float(near[3] - near[0])   # 4 个近零模的总展宽 ≈ 杂交劈裂
        rows.append({"间距 d": d, "近零模": len(near), "能级展宽 U_eff": round(gap, 6)})
    else:
        rows.append({"间距 d": d, "近零模": len(near), "能级展宽 U_eff": None})
R["scan"] = rows

# 拟合指数衰减
ds = np.array([r["间距 d"] for r in rows if r["能级展宽 U_eff"] is not None])
gs = np.array([r["能级展宽 U_eff"] for r in rows if r["能级展宽 U_eff"] is not None])
fit = None
if len(ds) >= 3 and np.all(gs > 0):
    coef = np.polyfit(ds, np.log(gs), 1)
    fit = {"U_eff ∝ e^{−d/ξ} 的 ξ": round(float(-1 / coef[0]), 3), "前置": round(float(np.exp(coef[1])), 5)}
R["fit"] = fit
R["expect"] = "预期 ξ ~ 1/m = 1.0（m=1）；若拟合 ξ≈1 ⟹ U_eff 标度律由质量内生（非微扰计算第一实例闭环）"

R["honest_conclusion"] = {
    "非微扰计算的定义（本框架）": "无微扰展开：极值原理（无偏好 ⟹ 全局最优）+ 格点精确对角化 ⟹ 直接得到相互作用标度律",
    "第一实例": "U_eff(d) = 缺陷杂交能级劈裂的间距标度律——相互作用（缺陷-缺陷耦合）的完整非微扰数据",
    "下一步（若 ξ≈1/m 坐实）": "把 U_eff(d) 代入四费米子 S_eff=−½ρK⁻¹ρ 的缺陷扇区，得到『相互作用由质量内生』的非微扰版"
              "——这是极值原理种子（结构选择门）系统化到相互作用的第一步",
}
report(R, "exp_C1_nonperturbative_Ueff")
