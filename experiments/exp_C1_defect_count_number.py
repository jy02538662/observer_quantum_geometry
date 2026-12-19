"""
C-1 翻转线 · 可算靶子 2（象数理·数）：缺陷 qubit 的数起来（2026-12-18）

象数理映射（用户直觉，翻译成框架语言）：
  象 = 缺陷局域 Kramers 对（坐实，v4：J=σ_y）；
  数 = 对上的自旋 ± = 二分 = 区分单位（公设「观察=一次有向区分」的局域载体）；
  理 = 缺的连接（空间算符不作用对 = 数还没数起来）。

本靶子查「数」：放 k 个分开的（对称化）质量缺陷，数局域 qubit 个数，查：
  (a) qubit 数 = 缺陷数（每缺陷 1 个 qubit = 1→2 对，补五十五）；
  (b) 各 qubit 互相独立（子空间正交 = 可分离区分 = 缺口 15 小约定的局域版）；
  (c) 每个 qubit 的 J = σ_y（单位性）。
若 (a)(b)(c) 全正 ⟹ 「数」的结构成立：可计数、可分离的区分单位——「理」的种子。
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

# J 构造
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

def site_proj(i):
    p = np.zeros((n, n))
    p[i, i] = 1.0
    return p

def symm(Vm):
    return Vm + J @ Vm @ J.T

m = 0.5
x0, y0 = L // 2, L // 2

def run(k, spacing=2):
    sites = [idx(x0 + j * spacing, y0) for j in range(k)]
    Vd = symm(sum((G @ site_proj(s) for s in sites), np.zeros((n, n))))
    Hd = D + m * Vd
    tbreak = np.linalg.norm(Hd @ J - J @ Hd)
    evd, Vdmat = np.linalg.eigh(Hd)
    near = [kk for kk in range(n) if abs(evd[kk]) < 0.12]
    # 同能量配对（qubit）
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
    # 每 qubit 的 J̃ 与独立性
    qubits = []
    for (a, b) in pairs:
        psiA, psiB = Vdmat[:, a], Vdmat[:, b]
        jab = psiA @ J @ psiB
        qubits.append({"对": (a, b), "能量": float(evd[a]), "⟨a|J|b⟩": float(abs(jab))})
    # qubit 间独立性：子空间重叠（取对的两态与其他对的两态的最大重叠）
    overlaps = []
    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            ov = 0.0
            for ka in pairs[i]:
                for kb in pairs[j]:
                    ov = max(ov, abs(Vdmat[:, ka] @ Vdmat[:, kb]))
            overlaps.append(round(float(ov), 4))
    return {
        "T′ 保持度": float(tbreak),
        "近零模数": len(near),
        "qubit 数（同能量对）": len(pairs),
        "预期 qubit 数（= 缺陷数）": k,
        "每个 qubit 的 |⟨a|J|b⟩|": [q["⟨a|J|b⟩"] for q in qubits],
        "qubit 间最大重叠（独立性，期望 ≈0）": overlaps,
    }

res = {}
for k in [1, 2, 4]:
    res[f"{k} 个缺陷"] = run(k)
R["counting_qubits"] = {
    "方法": "k 个分开的对称化质量缺陷 → 数局域 qubit 数 → 查单位性（J=σ_y）与独立性（子空间重叠≈0）",
    "结果": res,
    "读法": "qubit 数 = 缺陷数 + 各 qubit J=σ_y + 互相重叠≈0 ⟹ 「数」成立："
            "可计数、可分离的区分单位（公设「一次区分」的局域多份实现）——后继/计数的种子",
}
R["honest_conclusion"] = {
    "象（对）": "已坐实（v4）",
    "数（本靶子）": "qubit 个数 = 缺陷数？独立性？单位性？——数值如实记录",
    "理（连接）": "数的结构若成立 ⟹ 下一步 = 后继（S=×D）作用在 qubit 集合上能否生成计数链（接计数缺口/潜无穷线）；"
                  "若不独立 ⟹ 缺陷 qubit 相互纠缠，「可分离区分」在缺陷扇区不成立（缺口 15 小约定的局域版判负）",
    "三档": "数值如实记录；象数理是导航图不是证明，但导航出的测试是硬的",
}
report(R, "exp_C1_defect_count_number")
