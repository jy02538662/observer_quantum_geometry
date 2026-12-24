"""
墙 5a CDW 相图超越平均场（超导线任务 3）：格点精确对角化 vs MF

MF 已有（能隙方程）：m(U) 在 U_c(MF)=2/χ_percell≈2.05 起跳（L=8）。本脚本做
精确对角化对照：小格点 Fock 空间（半填充子空间）H = D + UΣ_c n_A(c)n_B(c)，
基态测交错磁化 ⟨Γ⟩（=序参量 m），扫 U 找精确 U_c——涨落修正的 U_c 与 ⟨Γ⟩(U) 曲线。

预期：精确 U_c > U_c(MF)（涨落抑制序变——与第八刀「MF 温度系统性高估」同向）；
⟨Γ⟩(U) 在 U_c 附近的行为（一阶 vs 连续）给出相变性质。
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from experiments._common import report

R = {}


def torus_D(L):
    N = L * L
    D = np.zeros((N, N))

    def idx(x, y): return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
    return D


def exact_scan(L, Us):
    """半填充 Fock 子空间精确对角化：能隙诊断（E₁−E₀ 在 U_c 关闭 = 相变）+
    交错场响应（⟨Γ⟩(h) 磁化率在 U_c 发散）"""
    D = torus_D(L)
    N = L * L
    ne = N // 2
    from itertools import combinations
    basis = [s for s in combinations(range(N), ne)]   # 占据位组合
    dim = len(basis)
    idx_of = {s: i for i, s in enumerate(basis)}
    # U 项（对角）：Σ_c n_A(c)n_B(c)，水平键原胞（A=偶子格端，每个无向键唯一一次）
    cells = []
    seen = set()
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            q = (y % L) * L + ((x + 1) % L)
            key = (min(p, q), max(p, q))
            if key in seen:
                continue
            seen.add(key)
            if (x + y) % 2 == 0:
                cells.append((p, q))   # p 是偶子格 = A
            else:
                cells.append((q, p))   # q 是偶子格 = A
    Udiag = np.zeros(dim)
    for i, s in enumerate(basis):
        sset = set(s)
        u = 0.0
        for (a, b) in cells:
            if a in sset and b in sset:
                u += 1.0
        Udiag[i] = u
    # 跃迁项（c_i†c_j 在基态子空间，Jordan-Wigner）
    rows_, cols_, dat_ = [], [], []
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            for q in [(y % L) * L + (x + 1) % L, (y + 1) % L * L + (x % L)]:
                phase = (-1.0) ** y if q == (y % L) * L + (x + 1) % L else 1.0
                for i, s in enumerate(basis):
                    if p in s and q not in s:
                        s2 = list(s); s2.remove(p); s2.append(q); s2 = tuple(sorted(s2))
                        j = idx_of[s2]
                        sign = (-1) ** (sum(1 for k in s if k < p) + sum(1 for k in s2 if k < q))
                        rows_.append(i); cols_.append(j); dat_.append(phase * sign)
    Hop = sp.csr_matrix((dat_, (rows_, cols_)), shape=(dim, dim))
    Hop = (Hop + Hop.T) / 2.0
    # 交错磁化（水平键配对）对角元 + 交错场
    Ncells = len(cells)   # = N/2（无向水平键原胞数）
    Gdiag = np.zeros(dim)
    for i, s in enumerate(basis):
        sset = set(s)
        g = 0.0
        for (a, b) in cells:
            if a in sset: g += 1.0
            if b in sset: g -= 1.0
        Gdiag[i] = g / Ncells
    gaps, susc = [], []
    for U in Us:
        H = Hop + sp.diags(U * Udiag)
        w, v = sla.eigsh(H, k=2, which='SA')
        gaps.append(w[1] - w[0])
        # 交错场响应：h=0.1 的 ⟨Γ⟩
        Hh = H + sp.diags(0.1 * Gdiag)
        wh, vh = sla.eigsh(Hh, k=1, which='SA')
        gh = vh[:, 0]
        susc.append(np.sum(Gdiag * gh ** 2) / 0.1)
    return np.array(gaps), np.array(susc)


# L=2（4 格点，2 电子，6 维）和 L=4（16 格点，8 电子，12870 维）
for L in (2, 4):
    Us = np.arange(0, 8.01, 0.25) if L == 4 else np.arange(0, 10.01, 1.0)
    gaps, susc = exact_scan(L, Us)
    D = torus_D(L)
    ev = np.linalg.eigvalsh(D)
    chi = np.sum(1.0 / np.abs(ev[ev < -1e-9]))
    Ncells = L * L // 2
    UcMF = 2.0 / (chi / Ncells)
    R[f"L{L}"] = {
        "U 扫描": [float(u) for u in Us],
        "能隙 E₁−E₀(U)": [round(float(g), 5) for g in gaps],
        "交错磁化率 d⟨Γ⟩/dh(U)": [round(float(s), 5) for s in susc],
        "U_c(MF)=2/χ_percell": round(float(UcMF), 3),
        "能隙最小位置": float(Us[int(np.argmin(gaps))]),
    }

R["verdict"] = {
    "墙 5a 精确对角化（能隙诊断）": "有限系统无自发对称破缺（Γ→−Γ 是 H 的对称，⟨Γ⟩ 恒 0）——序变用能隙关闭（E₁−E₀ 在 U_c 最小）或交错磁化率发散诊断；精确 U_c vs MF U_c 给涨落修正方向",
    "诚实边界": "有限格点（L=2/4）；U 项是水平键原胞配对（列状二聚化方向，与复查笔记失稳图案 k=(0,π) 一致）",
}
report(R, "exp_cdw_phase_exact")
