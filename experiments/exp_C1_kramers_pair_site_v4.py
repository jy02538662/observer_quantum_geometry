"""
C-1 翻转线 · 活口 ④：缺陷局域 Kramers 对上的 J 结构（2026-12-18）

问题（三刀后）：对称化质量缺陷绑出了同能量 Kramers 对（态层成立），
但磁平移算符限制到对上 ≈ 0（算符层未成）。活口：对上的 **T′ 生成元 J 本身**是什么结构？
若 J 在对上 = ±σ_y（J ψa = ±ψb、⟨ψa|J|ψb⟩≈±1）⟹ 观察者 qubit 存在（内部自旋），
「算符层未成」的精确含义 = 磁平移不作用这个内部 qubit（而非「长不出算符」）。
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

# J 构造（简并对上 σ_y）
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

def symm(Vm):
    return Vm + J @ Vm @ J.T

cases = {
    "单点质量（对称化）": symm(G @ site_proj(idx(x0, y0))),
    "2×2 块质量（对称化）": symm(G @ block_proj()),
}

res = {}
for name, Vd in cases.items():
    Hd = D + m * Vd
    tprime_break = np.linalg.norm(Hd @ J - J @ Hd)
    evd, Vdmat = np.linalg.eigh(Hd)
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
    pinfo = []
    for (a, b) in pairs:
        psiA, psiB = Vdmat[:, a], Vdmat[:, b]
        Jd = np.array([[psiA.conj() @ J @ psiA, psiA.conj() @ J @ psiB],
                       [psiB.conj() @ J @ psiA, psiB.conj() @ J @ psiB]])
        def wdef(k):
            w = 0.0
            for x in range(L):
                for y in range(L):
                    if max(abs(x - x0), abs(y - y0)) <= 1:
                        w += abs(Vdmat[idx(x, y), k]) ** 2
            return w
        pinfo.append({
            "能量": round(float(evd[a]), 4),
            "缺陷区权重": [round(float(wdef(a)), 3), round(float(wdef(b)), 3)],
            "J̃ = [[⟨a|J|a⟩, ⟨a|J|b⟩],[⟨b|J|a⟩, ⟨b|J|b⟩]]": [
                [round(float(Jd[0, 0].real), 4), round(float(Jd[0, 1].real), 4)],
                [round(float(Jd[1, 0].real), 4), round(float(Jd[1, 1].real), 4)]],
            "|⟨a|J|b⟩|（T′ 配对度，=1 ⟹ ψb=T′ψa）": round(float(abs(Jd[0, 1])), 4),
            "⟨a|J|a⟩（=0，J 反对称必然）": round(float(abs(Jd[0, 0])), 6),
        })
    res[name] = {
        "T′ 保持度": float(tprime_break),
        "近零模数": len(zero_states),
        "Kramers 对数": len(pairs),
        "对上的 J 结构": pinfo,
    }

R["criterion_J_on_pair"] = {
    "方法": "对称化质量缺陷 → 同能量 Kramers 对 → 对上的 J（T′ 生成元）矩阵结构",
    "结果": res,
    "读法": "|⟨a|J|b⟩|≈1 且对角=0 ⟹ J 在对上 = ±σ_y = 观察者 qubit 存在（内部自旋对）；"
            "此时「算符层未成」的精确含义 = 磁平移（空间算符）不作用这个内部 qubit——"
            "缺的不是「算符」，是「内部 qubit 与空间算符的连接」",
}
R["honest_conclusion"] = {
    "判据": "J̃ = ±σ_y ⟹ 观察者 qubit 存在；否则对不是 T′ 对（配对程序或缺陷有问题）",
    "三档": "数值如实记录；此活口查完，翻转线的态层/算符层问题就有了精确的最后一笔",
}
report(R, "exp_C1_kramers_pair_site_v4")
