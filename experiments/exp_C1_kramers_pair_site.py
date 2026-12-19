"""
C-1 翻转线 · 第一刀修正版：正确的对象 = 同能量 Kramers 对（2026-12-18）

上一刀的两个对象错误（自我审计）：
  ① 判据 2 选了「缺陷局域化最强的两个态」——对涡旋/断链缺陷它们恰是【手征伙伴】
     （±E，Γ 相连），不是观察者对象 ⟹ 测的是手征对上的量，零是必然的；
  ② 判据 3 的配对条件写反了：找的是 E_a=−E_b（手征配对），
     Kramers 对是【同能量简并 E_a=E_b】。

修正：
  缺陷型换成【质量缺陷】（交错质量符号翻转，补五十五同款：质量缺陷 1→2 对、2→4 对）；
  配对条件换成 E_a=E_b；
  判据对象换成【同能量 Kramers 对】上的局域 qubit 结构（Pauli 代数）+ J̃₃ 对角。
"""
import numpy as np
from experiments._common import report

R = {}
L = 8
n = L * L

def idx(x, y):
    return (x % L) * L + (y % L)

def pi_flux_D():
    off = np.zeros((n, n), dtype=complex)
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

# 观察者算符（修正版：J₃ 厄米化组合）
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
# 判据 1：均匀 + 均匀交错质量（基线，Kramers 对全谱）
# ============================================================
H_unif = D + 0.5 * G
ev_u, V_u = np.linalg.eigh(H_unif)
# 同能量简并对计数（Kramers 对，均匀交错质量下应全谱成对）
pairs_u = 0
used = set()
for a in range(n):
    if a in used:
        continue
    for b in range(a + 1, n):
        if b in used:
            continue
        if abs(ev_u[a] - ev_u[b]) < 1e-8:
            pairs_u += 1
            used.update({a, b})
            break
R["baseline_uniform_staggered"] = {
    "均匀交错质量下同能量简并对数（应 = n/2，Kramers 全谱成对）": pairs_u,
    "预期": f"n/2 = {n//2}",
    "读法": "基线成立 = 自对偶（T′²=−1）⟹ 均匀情形全谱 Kramers 成对（补五十五的地基）",
}

# ============================================================
# 质量缺陷（交错质量符号翻转）
# ============================================================
x0, y0 = L // 2, L // 2
m0 = 0.5

def mass_defect_H(flip_sites):
    mvec = np.full(n, m0)
    for s in flip_sites:
        mvec[idx(*s)] = -m0
    return D + np.diag(mvec) @ G

defect_cases = {
    "单点质量翻转（两个畴壁）": [ (x0, y0) ],
    "两点质量翻转（相距 2，四个畴壁）": [ (x0, y0), (x0 + 2, y0) ],
    "对照：纯标量势缺陷": None,
}

c2 = {}
for name, flips in defect_cases.items():
    if flips is None:
        Hd = D + 0.5 * G + 3.0 * np.outer(np.eye(n)[idx(x0, y0)], np.eye(n)[idx(x0, y0)])
    else:
        Hd = mass_defect_H(flips)
    ev, V = np.linalg.eigh(Hd)
    # 在隙内找缺陷局域态（|E| < m0 − 0.1）
    in_gap = [k for k in range(n) if abs(ev[k]) < m0 - 0.05]
    # 缺陷区权重
    def w_def(k):
        w = 0.0
        for x in range(L):
            for y in range(L):
                if max(abs(x - x0), abs(y - y0)) <= 1:
                    w += abs(V[idx(x, y), k]) ** 2
        return w
    # 同能量 Kramers 对（在隙内态里找）
    pairs = []
    used = set()
    for a in in_gap:
        if a in used:
            continue
        for b in in_gap:
            if b <= a or b in used:
                continue
            if abs(ev[a] - ev[b]) < 1e-8:
                pairs.append((a, b))
                used.update({a, b})
                break
    # 对每对检查局域 qubit 结构（Pauli 代数）
    pair_info = []
    for (a, b) in pairs:
        psiA, psiB = V[:, a], V[:, b]
        Jt = lambda M: np.array([[psiA.conj() @ M @ psiA, psiA.conj() @ M @ psiB],
                                 [psiB.conj() @ M @ psiA, psiB.conj() @ M @ psiB]])
        m1, m2, m3 = Jt(J1), Jt(J2), Jt(J3)
        def nrm(M):
            return np.linalg.norm(M, 'fro')
        if nrm(m1) > 1e-9 and nrm(m2) > 1e-9:
            a1, a2 = m1 / nrm(m1), m2 / nrm(m2)
            pauli = bool(np.linalg.norm(a1 @ a2 + a2 @ a1) < 0.05
                         and np.linalg.norm(a1 @ a1 - np.eye(2)) < 0.05
                         and np.linalg.norm(a2 @ a2 - np.eye(2)) < 0.05)
        else:
            pauli = False
        pair_info.append({
            "能量": round(float(ev[a]), 4),
            "缺陷区权重": [round(float(w_def(a)), 3), round(float(w_def(b)), 3)],
            "局域 qubit（Pauli 代数）": pauli,
            "|J̃₃ 对角|": [float(abs(m3[0, 0])), float(abs(m3[1, 1]))],
            "|J̃₃ 非对角|": float(abs(m3[0, 1])),
        })
    c2[name] = {
        "隙内态数（|E|<0.45）": len(in_gap),
        "隙内同能量 Kramers 对数": len(pairs),
        "Kramers 对详情": pair_info,
    }
R["criterion2_mass_defect"] = {
    "方法": "质量缺陷（交错质量符号翻转）→ 隙内同能量简并对（Kramers，E_a=E_b）→ 对上的局域 qubit 检查",
    "修正记录": "上一刀的两处对象错误：选了手征伙伴（±E）当观察者 + 配对条件 E_a=−E_b 写反。本刀修正。",
    "结果": c2,
    "读法": "Kramers 对存在 + 对上是局域 qubit（Pauli 代数）⟹ site 获得缺陷局域化的 2 维内禀空间（Fock 种子）；"
            "|J̃₃ 对角|≠0 ⟹ 「对角从缺陷局域化涌现」在正确对象上的信号",
}

R["honest_conclusion"] = {
    "判据 1": "基线 = 均匀交错质量全谱 Kramers 成对（自对偶）",
    "判据 2（修正对象）": "隙内同能量 Kramers 对数 + 局域 qubit 检查 + J̃₃ 对角",
    "三档": "数值如实记录；Kramers 对 + qubit + 对角三者都正 ⟹ 翻转进「算符层」；"
            "Kramers 对有但对上非 qubit ⟹ 翻转停在态层；无 Kramers 对 ⟹ 本缺陷型负",
    "大白话结论": "见会话总结（文档保留学术表述，会话用白话）",
}
report(R, "exp_C1_kramers_pair_site")
