"""
C-1 翻转线 · U 精确计算刀：同点两次区分 = 重叠积分（2026-12-18）

用户辩证（已理解）：真无偏好 = 无固定规则；U = 同点两次区分的不可分离代价（违反公设「一次」）。
精确形式（结构先行，无外部海）：同点度量 = 两个 qubit 态的概率密度重叠积分
  O = Σ_i |ψ↑(i)|²·|ψ↓(i)|²   （两态「挤在同一点」的度量）
U 候选 = μ_obs × O，μ_obs = Λ·λ_min^{1/2}（一次区分的能量，Λ=带宽量级取 1）。
本刀：O 的数值（随缺陷质量 m）、局域化度量、U 候选值、符号与标度。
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

res = {}
for m_val in [0.2, 0.5, 1.0]:
    Vd = G @ site_proj(idx(x0, y0)) + J @ (G @ site_proj(idx(x0, y0))) @ J.T
    Hd = D + m_val * Vd
    evd, Vdmat = np.linalg.eigh(Hd)
    near = [k for k in range(n) if abs(evd[k]) < 0.3]
    pairs = []
    usedk = set()
    for a in near:
        if a in usedk:
            continue
        for b in near:
            if b <= a or b in usedk:
                continue
            if abs(evd[a] - evd[b]) < 1e-8:
                pairs.append((a, b))
                usedk.update({a, b})
                break
    a0, b0 = pairs[0]
    psi_up = Vdmat[:, a0]
    psi_dn = Vdmat[:, b0]
    # 同点重叠积分（「同点两次区分」的精确度量）
    O = float(np.sum((psi_up ** 2) * (psi_dn ** 2)))
    # 各态局域化（逆参与比）
    IPR_up = float(np.sum(psi_up ** 4))
    IPR_dn = float(np.sum(psi_dn ** 4))
    # 缺陷区权重
    def wdef(psi):
        w = 0.0
        for x in range(L):
            for y in range(L):
                if max(abs(x - x0), abs(y - y0)) <= 1:
                    w += psi[idx(x, y)] ** 2
        return w
    res[f"m={m_val}"] = {
        "对能量": [round(float(evd[a0]), 4), round(float(evd[b0]), 4)],
        "同点重叠 O = Σ|ψ↑|²|ψ↓|²": round(O, 5),
        "IPR↑ / IPR↓（局域化）": [round(IPR_up, 4), round(IPR_dn, 4)],
        "缺陷区权重": [round(float(wdef(psi_up)), 3), round(float(wdef(psi_dn)), 3)],
        "两态空间剖面重叠（O/(IPR↑·IPR↓)^{1/2}，归一化）": round(O / max(np.sqrt(IPR_up * IPR_dn), 1e-12), 4),
    }

# U 候选 = μ_obs × O（Λ=1）
lm = {Nv: 2 - 2 * np.cos(np.pi / (Nv + 1)) for Nv in [64, 128]}
U_cand = {}
for key, r in res.items():
    O = r["同点重叠 O = Σ|ψ↑|²|ψ↓|²"]
    U_cand[key] = {f"N={Nv}": round(float(O * np.sqrt(lm[Nv])), 6) for Nv in [64, 128]}

R["overlap_U"] = {
    "方法": "U = μ_obs·O；O = Σ|ψ↑|²|ψ↓|²（同点两次区分的不可分离度量，两态概率密度挤在同一点的量）；"
            "μ_obs = λ_min^{1/2}（Λ=1）",
    "重叠与局域化": res,
    "U 候选值": U_cand,
    "读法": "O > 0 ⟹ 两态同点共存有代价（排斥型，U>0）；归一化剖面重叠 ≈1 ⟹ 两态几乎同一空间剖面"
            "（Kramers 对的自然形态——两个偏好住在同一个点上）",
}
R["honest_conclusion"] = {
    "精确形式": "U = μ_obs × Σ|ψ↑|²|ψ↓|²——「同点两次区分」算符化：同点 = 概率密度重叠，代价 = 一次区分的能量",
    "候选地位": "结构先行（同点=重叠、尺度=μ_obs=一次区分能量），无外部海、无固定填充规则；"
                "μ_obs×O 的 O(1) 系数（相互作用耦合常数）仍未钉死——候选非推导",
    "三档": "O/IPR/权重【数值坐实】；U=μ_obs×O【候选公式，系数开放】",
}
report(R, "exp_C1_U_overlap_precise")
