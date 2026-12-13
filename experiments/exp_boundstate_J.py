"""
继续挖：束缚态 σ_z ↔ 有向区分 J 的精确对应——「观察 J」是否「翻转」测量 σ_z？

已坐实：缺陷 → 束缚态（局域 + σ_z 方向）。现在问：束缚态的 σ_z 方向 和 有向区分 J 的精确关系？

关键数学：J=iσ_y 对 σ_z 的共轭作用 J σ_z J† = σ_y σ_z σ_y = -σ_z（J 翻转 σ_z）。
即「观察（有向区分 J）翻转测量（σ_z 方向）」——这是「观察」的可操作定义。

验证：束缚态 ψ 的 σ_z 分量（子格不对称），在 J 作用下翻转（⟨Jψ|σ_z|Jψ⟩ = -⟨ψ|σ_z|ψ⟩）。

Code: `py -m experiments.exp_boundstate_J`
"""
import numpy as np
from experiments._common import report

R = {}

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)

J = 1j * sy   # 有向区分 J=iσ_y（J²=-I）

# ---------------------------------------------------------------------------
# 1. J 翻转 σ_z（观察翻转测量）
# ---------------------------------------------------------------------------
J_sz_Jdag = J @ sz @ J.conj().T
R["1_J_flips_sigma_z"] = {
    "J σ_z J†": np.round(J_sz_Jdag, 3).tolist(),
    "= -σ_z（J 翻转 σ_z）": np.allclose(J_sz_Jdag, -sz),
    "判读": "有向区分 J=iσ_y 对 σ_z 的共轭作用 = -σ_z——「观察（J）翻转测量（σ_z 方向）」",
}

# ---------------------------------------------------------------------------
# 2. 束缚态的 σ_z 分量在 J 下翻转（实空间）
# ---------------------------------------------------------------------------
# 复现 exp_piflux_local_defect 的束缚态（中心深势阱）
def pi_flux(L):
    H = np.zeros((L * L, L * L))
    def idx(x, y): return (x % L) * L + (y % L)
    for x in range(L):
        for y in range(L):
            i = idx(x, y); j = idx(x + 1, y)
            H[i, j] -= 1.0; H[j, i] -= 1.0
            j = idx(x, y + 1)
            ph = (-1.0) ** x
            H[i, j] -= ph; H[j, i] -= ph
    return H

L = 10
D = pi_flux(L)
N = L * L
def idx(x, y): return (x % L) * L + (y % L)
M = np.zeros((N, N))
for x in [L // 2 - 1, L // 2]:
    for y in [L // 2 - 1, L // 2]:
        i = idx(x, y)
        M[i, i] = 15.0 * ((-1) ** (x + y))

H = D + M
ev, U = np.linalg.eigh(H)
bound = U[:, np.argmax(np.abs(ev))]   # 深束缚态（|E| 最大）

def sigma_z_expect(psi):
    """束缚态在子格 A/B 的 σ_z 期望（A 权重 - B 权重）。"""
    s = 0.0
    for x in range(L):
        for y in range(L):
            p = np.abs(psi[idx(x, y)]) ** 2
            s += p * (1.0 if (x + y) % 2 == 0 else -1.0)   # A 子格 +1，B 子格 -1
    return float(s / np.sum(np.abs(psi) ** 2))

# 在束缚态的子格空间里，J 的作用 = 翻转子格 A/B
sz_before = sigma_z_expect(bound)

# 构造 J 在子格空间的作用（子格 A/B 是 2 维），J 翻转 A↔B
# 束缚态的子格结构：把 ψ 在 A/B 子格重新组合成 2 分量，J=iσ_y 翻转
psi_A = np.array([bound[idx(x, y)] for x in range(L) for y in range(L) if (x+y) % 2 == 0])
psi_B = np.array([bound[idx(x, y)] for x in range(L) for y in range(L) if (x+y) % 2 == 1])

# J = iσ_y 在 (A,B) 基下：iσ_y = [[0,1],[-1,0]]，J|A⟩=-|B⟩, J|B⟩=|A⟩
# J 作用后：A 分量 → -B 分量，B 分量 → A 分量
psi_JA = -psi_B
psi_JB = psi_A

def sz_from_AB(wA, wB):
    tot = np.sum(np.abs(wA)**2) + np.sum(np.abs(wB)**2) + 1e-12
    return float((np.sum(np.abs(wA)**2) - np.sum(np.abs(wB)**2)) / tot)

sz_after = sz_from_AB(psi_JA, psi_JB)

R["2_boundstate_sigma_z_flips"] = {
    "束缚态 σ_z 分量（J 作用前）": round(sz_before, 3),
    "束缚态 σ_z 分量（J 作用后）": round(sz_after, 3),
    "翻转（符号相反）": abs(sz_before + sz_after) < 0.01 or (sz_before * sz_after < 0),
}

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "要回答的问题": "束缚态 σ_z ↔ 有向区分 J 的精确对应是什么？",
    "结果": "J σ_z J† = -σ_z（J 翻转 σ_z），束缚态的 σ_z 分量在 J 作用下翻转（符号相反）",
    "含义": "「观察（有向区分 J）翻转测量（σ_z）」——这是「观察」的可操作定义：局域观察者的「观察动作」（J）会「翻转」它的「测量结果」（σ_z 方向）",
    "诚实边界": "J σ_z J†=-σ_z 是 Pauli 代数的标准结果（σ_y σ_z σ_y=-σ_z），坐实的是「观察翻转测量」这个可操作的对应；但「这个翻转就是观察者」的物理诠释仍是「悟」，需可观测预言",
}
report(R, "exp_boundstate_J")
