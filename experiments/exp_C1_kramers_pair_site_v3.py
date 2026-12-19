"""
C-1 翻转线 · 第三刀：T′ 不变的质量缺陷（对称化缺陷）上的局域 Kramers 对（2026-12-18）

前两刀教训：
  刀 1：对象错（选了手征伙伴当观察者，配对条件写反）；
  刀 2：缺陷型错——「质量翻转」缺陷打破 T′（‖H_def·J − J·H_def‖≠0）⟹ 隙内态无伙伴。
本刀：把局域质量缺陷【对称化】——V_sym = V + J·V·Jᵀ 自动与 J 对易（保 T′），
再查：隙内是否出现【同能量 Kramers 对】+ 对上的局域 qubit（Pauli 代数）+ J̃₃ 对角。
"""
import numpy as np
from experiments._common import report

R = {}
L = 8
n = L * L

def idx(x, y):
    return (x % L) * L + (y % L)

def pi_flux_D():
    off = np.zeros((n, n))          # 实数（π 磁通相位 ±1）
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

# 观察者算符（厄米化 J₃）
Tx = np.zeros((n, n), dtype=complex)
Sy = np.zeros((n, n), dtype=complex)
for x in range(L):
    for y in range(L):
        i = idx(x, y)
        Tx[idx(x + 1, y), i] = 1.0
        Sy[idx(x, y + 1), i] = 1.0
P = np.diag([(-1.0) ** (i // L) for i in range(n)])
Ty = P @ Sy
J1, J2 = Tx, Ty
J3 = (0.5j) * (Tx @ Ty - (Tx @ Ty).conj().T)

# ============================================================
# 构造 J（自对偶）：简并对上 σ_y
# ============================================================
ev, V = np.linalg.eigh(D)
J = np.zeros((n, n))
used = set()
for a in range(n):
    if a in used:
        continue
    for b in range(a + 1, n):
        if b in used:
            continue
        if abs(ev[a] - ev[b]) < 1e-8:
            J += np.outer(V[:, a], V[:, b]) - np.outer(V[:, b], V[:, a])
            used.update({a, b})
            break
R["J_construction"] = {
    "JD = DJ": float(np.linalg.norm(J @ D - D @ J)),
    "J² = −I": float(np.linalg.norm(J @ J + np.eye(n))),
    "J 正交实反对称": float(np.linalg.norm(J + J.T)) + float(np.linalg.norm(J @ J.T - np.eye(n))),
    "读法": "J = 自对偶结构的实反对称正交实现（T′=JK 的骨架）",
}

# ============================================================
# 质量缺陷（无隙背景 m=0 + 局域交错质量）+ 对称化对照
# ============================================================
x0, y0 = L // 2, L // 2
m = 0.5

def site_proj(i):
    p = np.zeros((n, n))
    p[i, i] = 1.0
    return p

def block_proj():
    sites = [idx(x, y) for x in [x0, x0 + 1] for y in [y0, y0 + 1]]
    p = np.zeros((n, n))
    for s in sites:
        p[s, s] = 1.0
    return p

def gammaloc(proj):
    return G @ proj   # 局域交错质量 = Γ 乘局域投影

def symm(Vm):
    return Vm + J @ Vm @ J.T    # 对称化：自动 [V_sym, J] = 0（保 T′）

cases = {
    "单点质量（不保 T′）": gammaloc(site_proj(idx(x0, y0))),
    "单点质量（对称化，保 T′）": symm(gammaloc(site_proj(idx(x0, y0)))),
    "2×2 块质量（对称化，保 T′）": symm(gammaloc(block_proj())),
}

c2 = {}
for name, Vd in cases.items():
    Hd = D + m * Vd
    # T′ 保持度：‖H_d·J − J·H_d‖（H_d 实对称 ⟹ T′=JK 与 H_d 对易 ⟺ H_d J = J H_d）
    tprime_break = np.linalg.norm(Hd @ J - J @ Hd)
    evd, Vdmat = np.linalg.eigh(Hd)
    # 近零模 + 同能量 Kramers 对
    zero_states = [k for k in range(n) if abs(evd[k]) < 0.12]
    pairs = []
    used = set()
    for a in zero_states:
        if a in used:
            continue
        for b in zero_states:
            if b <= a or b in used:
                continue
            if abs(evd[a] - evd[b]) < 1e-8:
                pairs.append((a, b))
                used.update({a, b})
                break
    pair_info = []
    for (a, b) in pairs:
        psiA, psiB = Vdmat[:, a], Vdmat[:, b]
        def Jt(M):
            return np.array([[psiA.conj() @ M @ psiA, psiA.conj() @ M @ psiB],
                             [psiB.conj() @ M @ psiA, psiB.conj() @ M @ psiB]])
        m1, m2, m3 = Jt(J1), Jt(J2), Jt(J3)
        nrm = lambda M: np.linalg.norm(M, 'fro')
        pauli = False
        if nrm(m1) > 1e-9 and nrm(m2) > 1e-9:
            a1, a2 = m1 / nrm(m1), m2 / nrm(m2)
            pauli = bool(np.linalg.norm(a1 @ a2 + a2 @ a1) < 0.05
                         and np.linalg.norm(a1 @ a1 - np.eye(2)) < 0.05
                         and np.linalg.norm(a2 @ a2 - np.eye(2)) < 0.05)
        def wdef(k):
            w = 0.0
            for x in range(L):
                for y in range(L):
                    if max(abs(x - x0), abs(y - y0)) <= 1:
                        w += abs(Vdmat[idx(x, y), k]) ** 2
            return w
        pair_info.append({
            "能量": round(float(evd[a]), 4),
            "缺陷区权重": [round(float(wdef(a)), 3), round(float(wdef(b)), 3)],
            "局域 qubit（Pauli）": pauli,
            "|J̃₃ 对角|": [float(abs(m3[0, 0])), float(abs(m3[1, 1]))],
            "|J̃₃ 非对角|": float(abs(m3[0, 1])),
        })
    c2[name] = {
        "T′ 保持度 ‖H_d·J − J·H_d‖": float(tprime_break),
        "近零模数（|E|<0.12）": len(zero_states),
        "近零模同能量 Kramers 对数": len(pairs),
        "Kramers 对详情": pair_info,
    }

R["criterion2_symmetrized_defect"] = {
    "方法": "无隙（m=0）背景 + 局域交错质量；【对称化 V_sym = V + J·V·Jᵀ】保 T′ 对照非对称化",
    "结果": c2,
    "读法": "对称化缺陷（保 T′）⟹ 近零模应成对（Kramers）；对上 Pauli 代数 ⟹ 局域 qubit（site 的 2 维内禀空间种子）；"
            "|J̃₃ 对角|≠0 ⟹ 「对角从缺陷局域化涌现」在正确对象上的信号",
}

R["honest_conclusion"] = {
    "三刀合判": "刀 1（对象错）+ 刀 2（缺陷不保 T′）已修；本刀 = 对称化质量缺陷",
    "三档": "数值如实记录；对称化缺陷的近零模成对 + qubit + 对角 ⟹ 翻转进「算符层」；"
            "成对但非 qubit ⟹ 翻转停在态层；不成对 ⟹ 质量缺陷路线负（换缺陷族或接受付费桥 2 缺陷侧闭合）",
}
report(R, "exp_C1_kramers_pair_site_v3")
