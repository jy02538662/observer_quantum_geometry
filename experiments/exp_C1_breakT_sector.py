"""
C-1 用户直觉检验：破 T′ 缺陷扇区的局域 U（2026-12-19 终）

用户洞察：无偏好 = 无存在之无偏好（公设不预设 T′）；存在之无偏好（保 T′）与有偏好（破 T′）对立统一。
⟹ 「局域 U 与 T′ 不相容」只钉死了「保 T′ 扇区」；Mott 型局域 U 不需要 T′ 保护，
   破 T′ 的缺陷态（手征混合单态）可能才是 U 的自然载体。
检验：π 磁通 + 破 T′ 局域质量缺陷（V=mΓP，不对称化），算束缚态的：
  ① 手征纯度 |⟨Γ⟩|（破 T′ ⟹ 混合，|⟨Γ⟩|<1）
  ② 同点重叠 O = Σ_i |ψ_+(i)|²|ψ_−(i)|²（Γ=±1 分量）
  ③ 局域化 IPR
对比：保 T′ 对称化缺陷（V_sym=V+JVJᵀ）的 O=0（干净手征对）。
若破 T′ 缺陷 O≠0 ⟹ 局域 U 在破 T′ 扇区内生 ⟹ D 篇结论修正为「U 需要破 T′ 扇区」。
"""
import numpy as np
from experiments._common import report

R = {}

L = 8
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
P = np.zeros((n, n)); P[idx(x0, y0), idx(x0, y0)] = 1.0

def analyze(Hd, label):
    evd, Vd = np.linalg.eigh(Hd)
    near = [k for k in range(n) if abs(evd[k]) < 0.3]
    row = {"标签": label, "近零模数": len(near)}
    if not near:
        return row
    # 缺陷局域权重最大的态
    def wdef(k):
        return sum(Vd[idx(x, y), k] ** 2 for x in range(L) for y in range(L)
                   if max(abs(x - x0), abs(y - y0)) <= 1)
    k0 = max(near, key=wdef)
    psi = Vd[:, k0]
    # 手征分量 ψ± = P_±ψ，P_±=(1±Γ)/2
    chi = float(psi.conj() @ G @ psi)              # ⟨Γ⟩
    psi_p = (psi + G @ psi) / 2
    psi_m = (psi - G @ psi) / 2
    O = float(np.sum((np.abs(psi_p)**2) * (np.abs(psi_m)**2)))   # 同点重叠
    IPR = float(np.sum(np.abs(psi)**4))
    row.update({"|⟨Γ⟩|（手征纯度）": round(abs(chi), 4), "同点重叠 O": round(O, 5), "IPR": round(IPR, 4),
                "缺陷权重": round(wdef(k0), 3)})
    return row

rows = []
# 保 T′（对称化）
Vsym = G @ P + J @ (G @ P) @ J.T
rows.append(analyze(D + 1.0 * Vsym, "保 T′（对称化）m=1"))
# 破 T′（不对称化）
for m_val in [1.0, 2.0]:
    rows.append(analyze(D + m_val * (G @ P), f"破 T′（不对称化）m={m_val}"))

R["scan"] = rows
R["honest_conclusion"] = {
    "判定": "若破 T′ 缺陷 |⟨Γ⟩|<1（手征混合）且 O>0 ⟹ 局域 U 在破 T′ 扇区内生——"
            "「局域 U 与 T′ 不相容」需修正为「局域 U 需要破 T′ 的缺陷扇区」——"
            "存在之无偏好（保 T′）与有偏好（破 T′）对立统一，两个扇区合起来才是无存在之无偏好",
    "若 O=0": "破 T′ 也不给局域 U（手征子格分离是比 T′ 更硬的约束）⟹ D 篇负结果保持，"
            "但「T′ 排除」的论证要降级为「手征排除」",
}
report(R, "exp_C1_breakT_sector")
