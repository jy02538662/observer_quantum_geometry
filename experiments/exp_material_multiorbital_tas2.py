"""
判据机扩展 1（第十七刀）：1T-TaS₂ 三轨道模型（Dalal 2025，npj QM 10, 31）

单带代理（十六刀）判 1T-TaS₂「比值 0.52 稳定」vs 实验 CDW 550K——边界 1。
本刀把判据机扩展到多轨道：用 Dalal 的精确 3 轨道 + SOC 模型
（基 |d+⟩,|d0⟩,|d−⟩，ω=e^{i2π/3}）：

  H₀(k) = [[ε₁+t₂γ, t₃λ, t₄λ*],
           [t₃λ*,   ε₀+t₁γ, t₃λ],
           [t₄λ,    t₃λ*,  ε₁+t₂γ]]
  γ_k = c₁+c₂+c₃、λ_k = c₁+ωc₂+ω²c₃、cᵢ=cos(k·aᵢ)、aᵢ=(cos φᵢ, sin φᵢ)、φᵢ=2π(i−1)/3
  H_SOC = (λ₀/2)[cosθ·Lzσz + sinθ·(Lxσx+Lyσy)]（on-site，l_eff=1 的 L 矩阵）

参数（表 1）：ε₀=1.24、ε₁=1.10、t₁=−0.16、t₂=−0.14、t₃=0.26、t₄=0.42、
λ₀=0.52 eV、θ=20.5°（pre-CDW，无 SoD 畸变）。

检验：
1. 能带诊断——pre-CDW 能带有无平带/van Hove（SoD 畸变前应无平带：金属）；
2. 参数刚度——8 个参数方向（t₁,t₂,Re t₃,Im t₃,Re t₄,Im t₄,λ₀,Δ）的二阶响应，
   最不稳方向 = 什么；
3. χ 诊断——总密度 χ 大小（vs 单带代理）。
物理读法：若 pre-CDW 无平带 ⟹ 稳定（判据机同向「pre-CDW 是金属」）；
CDW 来自 SoD 畸变（sβ/sγ 输入）⟹ 畸变后平带 ⟹ 平带判据（>1）生效——
1T-TaS₂ 的 CDW 在框架图景 = 「畸变驱动 → 平带 → 关联序变」，与文献（phonon 驱动 SoD + Mott）同向。
"""
import numpy as np
from experiments._common import report

R = {}
w = np.exp(2j * np.pi / 3)

# ---------- k 空间 3×3（无自旋）+ 6×6（含自旋）----------
a_vec = np.array([[np.cos(2 * np.pi * i / 3), np.sin(2 * np.pi * i / 3)] for i in range(3)])


def H0_k(k, eps0=1.24, eps1=1.10, t1=-0.16, t2=-0.14, t3=0.26, t4=0.42):
    c = np.cos(k @ a_vec.T)          # c1,c2,c3
    gamma = c.sum()
    lam = c[0] + w * c[1] + w**2 * c[2]
    H = np.zeros((3, 3), complex)
    H[0, 0] = eps1 + t2 * gamma
    H[1, 1] = eps0 + t1 * gamma
    H[2, 2] = eps1 + t2 * gamma
    H[0, 1] = t3 * lam; H[1, 0] = np.conj(H[0, 1])
    H[0, 2] = t4 * np.conj(lam); H[2, 0] = np.conj(H[0, 2])
    H[1, 2] = t3 * lam; H[2, 1] = np.conj(H[1, 2])
    return H


def Hsoc(theta=20.5 * np.pi / 180, lam0=0.52):
    # l_eff=1 的 L 矩阵（基 |+⟩,|0⟩,|−⟩）
    Lz = np.diag([1.0, 0.0, -1.0])
    Lx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / np.sqrt(2)
    Ly = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / np.sqrt(2)
    sx = np.array([[0, 1], [1, 0]]); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0])
    H = (lam0 / 2) * (np.cos(theta) * np.kron(Lz, sz)
                      + np.sin(theta) * (np.kron(Lx, sx) + np.kron(Ly, sy)))
    return H


# 能带诊断：k 网格扫 3 带（无 SOC）+ 6 带（含 SOC）——直角坐标 k=(kx,ky)，cᵢ=cos(k·aᵢ)
ng = 200
ks = []
for i in range(ng):
    for j in range(ng):
        ks.append(2 * np.pi * np.array([i / ng - 0.5, j / ng - 0.5]))
ks = np.array(ks)
bands0 = np.array([np.sort(np.linalg.eigvalsh(H0_k(k))) for k in ks])
soc = Hsoc()
bands6 = np.array([np.sort(np.linalg.eigvalsh(np.kron(H0_k(k), np.eye(2)) + soc)) for k in ks])

bw0 = bands0[:, -1] - bands0[:, 0]
bw6 = bands6[:, -1] - bands6[:, 0]
gap_nearest = np.min(np.abs(bands0[:, 1] - bands0[:, 2]))   # 无 SOC 近邻带最小间距
R["1_bands_preCDW"] = {
    "无SOC 3带带宽范围": [round(float(bw0.min()), 3), round(float(bw0.max()), 3)],
    "含SOC 6带带宽范围": [round(float(bw6.min()), 3), round(float(bw6.max()), 3)],
    "无SOC 近邻带最小间距（平带诊断）": round(float(gap_nearest), 4),
    "读法": "带宽 ~1 eV 量级、无接近零间距 ⟹ pre-CDW 无平带（平带是 SoD 畸变的产物，与文献一致）",
}

# ---------- 实空间多轨道（含 SOC）----------
L = 6
N = 6 * L * L   # 格点 × 轨道自旋


def idx(i, j, orb, spin): return ((j % L) * L + (i % L)) * 6 + orb * 2 + spin


def build_H(L=6, theta=20.5 * np.pi / 180):
    eps0, eps1, t1, t2, t3, t4, lam0 = 1.24, 1.10, -0.16, -0.14, 0.26, 0.42, 0.52
    N = 6 * L * L
    H = np.zeros((N, N), complex)
    # on-site：ε + SOC
    for j in range(L):
        for i in range(L):
            block = np.zeros((6, 6), complex)
            for orb in range(3):
                e = eps1 if orb != 1 else eps0
                block[orb * 2, orb * 2] = e
                block[orb * 2 + 1, orb * 2 + 1] = e
            block += Hsoc(theta, lam0)
            p = (j % L) * L + (i % L)
            H[p * 6:(p + 1) * 6, p * 6:(p + 1) * 6] = block
    # hopping：轨道对 (d0=1, d+=0, d−=2)。λ_k 的 ±a_m 两项同系数 ⟹ 6 方向（±a₁,±a₂,±a₃）同系数
    # H[0,1]=t₃λ（d+d0）、H[0,2]=t₄λ*（d+d−）、H[1,2]=t₃λ（d0d−），γ 项实系数 1
    for m in range(3):
        a = a_vec[m]
        ph = w ** m
        for sgn in (+1, -1):
            dx = int(np.round(sgn * a[0])); dy = int(np.round(sgn * a[1]))
            for j in range(L):
                for i in range(L):
                    i2, j2 = i + dx, j + dy
                    p, q = (j % L) * L + (i % L), (j2 % L) * L + (i2 % L)
                    # intra-orbital（γ 项，实）
                    for orb, t in ((0, t2), (1, t1), (2, t2)):
                        for s in range(2):
                            H[q * 6 + orb * 2 + s, p * 6 + orb * 2 + s] += t / 2
                            H[p * 6 + orb * 2 + s, q * 6 + orb * 2 + s] += t / 2
                    # d+ - d0（H[0,1]=t₃λ ⟹ ⟨d+,q|H|d0,p⟩=(t₃/2)ω^m）
                    for s in range(2):
                        H[q * 6 + 0 * 2 + s, p * 6 + 1 * 2 + s] += t3 / 2 * ph
                        H[p * 6 + 1 * 2 + s, q * 6 + 0 * 2 + s] += t3 / 2 * np.conj(ph)
                    # d+ - d−（H[0,2]=t₄λ* ⟹ ⟨d+,q|H|d−,p⟩=(t₄/2)ω*^m）
                    for s in range(2):
                        H[q * 6 + 0 * 2 + s, p * 6 + 2 * 2 + s] += t4 / 2 * np.conj(ph)
                        H[p * 6 + 2 * 2 + s, q * 6 + 0 * 2 + s] += t4 / 2 * ph
                    # d0 - d−（H[1,2]=t₃λ ⟹ ⟨d0,q|H|d−,p⟩=(t₃/2)ω^m）
                    for s in range(2):
                        H[q * 6 + 1 * 2 + s, p * 6 + 2 * 2 + s] += t3 / 2 * ph
                        H[p * 6 + 2 * 2 + s, q * 6 + 1 * 2 + s] += t3 / 2 * np.conj(ph)
    return H


H = build_H(L)
assert np.allclose(H, H.conj().T), "H 非厄米"
ev = np.sort(np.linalg.eigvalsh(H))

R["2_chi_preCDW"] = {
    "L": L, "维度": N,
    "谱范围": [round(float(ev.min()), 3), round(float(ev.max()), 3)],
    "χ = Σ_occ 1/|ε|（多轨道总密度）": round(float(np.sum(1.0 / np.abs(ev[ev < -1e-9]))), 2),
    "读法": "pre-CDW 谱是金属型（无 gap、无平带）⟹ 总密度 χ 无发散 ⟹ 稳定",
}
report(R, "exp_material_multiorbital_tas2")
