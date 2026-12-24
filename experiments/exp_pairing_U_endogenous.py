"""
配对 U 独立内生（第十四刀后续·可选任务）：谷间配对通道的 K 型构造

问题：十三刀的两通道简并恒等式 r_CDW=λ_pair=0.9695 里，配对通道的耦合
**借用**了 U_QQ（λ_pair = U_QQ·Π_pair，Π_pair=χ/2）。本脚本把配对通道的
耦合**独立算出来**：仿 CDW 通道键序刚度 K，构造配对通道的配对刚度 K_pair，
取最负本征值 U_pair=−1/λ_min，与 U_QQ 对比。

CDW 通道（复查笔记 §五 5.3，键基 b=(i,j)，δD_b=e_i e_jᵀ+e_j e_iᵀ 对称）：
  K_bb' = 2 Σ_{α occ, β unocc} ⟨α|δD_b|β⟩⟨β|δD_b'|α⟩/(ε_α−ε_β)
  U_QQ = −1/λ_Q，λ_Q=min eig(K)

配对通道（本脚本推导，Nambu 空间二阶微扰，Δ_b=e_i e_jᵀ−e_j e_iᵀ 反对称，
费米统计 spinless；Δ 实反对称，H_BDG=[[D,ηΔ],[ηΔᵀ,−D]] 二阶能量修正）：
  K_pair[bb'] = 2 Σ_{α occ, β unocc} ⟨α|Δ_b|β⟩⟨α|Δ_b'|β⟩/(ε_α−ε_β)
  U_pair = −1/λ_p，λ_p=min eig(K_pair)

对照（谷间 vs 子格间）：
- 键序 δD_b 是「子格间」对称组合（bipartite：A-B 键）
- 配对 Δ_b 反对称组合：⟨α|Δ_b|β⟩=u_α(i)u_β(j)−u_α(j)u_β(i)

若 U_pair ≈ U_QQ：两通道耦合强度同源（恒等式从气泡层深化到耦合层）；
若 U_pair ≠ U_QQ：两通道各自耦合不同（气泡层简并 Π_pair=χ/2 仍在，
耦合层不同——记录比值）。
"""
import numpy as np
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


def bonds_of(L):
    bs = []
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            q = (y % L) * L + ((x + 1) % L)
            r = ((y + 1) % L) * L + (x % L)
            bs.append((p, q))   # 水平键（带 π 相位）
            bs.append((p, r))   # 垂直键
    return bs


def stiffness(D, bonds, antisym):
    """K_bb' = 2 Σ_{occ,unocc} ⟨α|M_b|β⟩⟨α|M_b'|β⟩/(ε_α−ε_β)
    M_b = e_i e_jᵀ + s·e_j e_iᵀ，s=+1（键序，对称）/ −1（配对，反对称）"""
    ev, U = np.linalg.eigh(D)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    n_occ = int(np.sum(occ))
    # 矩阵元 ⟨α|M_b|β⟩（α∈occ, β∈unocc）
    nb = len(bonds)
    M = np.zeros((nb, n_occ, int(np.sum(unocc))))
    for bi, (i, j) in enumerate(bonds):
        M[bi] = np.outer(U[i, occ], U[j, unocc]) + antisym * np.outer(U[j, occ], U[i, unocc])
    flat = M.reshape(nb, -1)
    den = (ev[occ][:, None] - ev[unocc][None, :]).ravel()  # ε_α − ε_β（负）
    K = 2.0 * (flat @ (flat.T / den[:, None]))
    return K


for L in (8, 12, 16):
    D = torus_D(L)
    bs = bonds_of(L)
    K_cdw = stiffness(D, bs, antisym=+1.0)
    K_pair = stiffness(D, bs, antisym=-1.0)
    lam_cdw = np.linalg.eigvalsh(K_cdw)[0]
    lam_pair = np.linalg.eigvalsh(K_pair)[0]
    U_QQ = -1.0 / lam_cdw
    U_pair = -1.0 / lam_pair
    # 气泡：χ(Q)（总数），伙伴结构 χ=Σ_occ 1/|ε|；Ncells = L²/4（π 磁通原胞 2×2）
    ev, _ = np.linalg.eigh(D)
    levels = np.abs(ev[ev < -1e-9])
    chi = np.sum(1.0 / levels)
    Ncells = L * L // 4
    Uc = 2.0 / (chi / Ncells)
    r_cdw = U_QQ / Uc
    lam_pair_borrowed = U_QQ * chi / 2.0          # 十三刀借 U_QQ 的 λ_pair
    lam_pair_indep = U_pair * chi / 2.0            # 独立 U_pair 的 λ_pair
    R[f"L{L}"] = {
        "键数": len(bs),
        "U_QQ（CDW 通道）": round(float(U_QQ), 4),
        "U_pair（配对通道，独立）": round(float(U_pair), 4),
        "U_pair/U_QQ": round(float(U_pair / U_QQ), 4),
        "U_c(MF)": round(float(Uc), 4),
        "r_CDW=U_QQ/U_c": round(float(r_cdw), 4),
        "λ_pair（借 U_QQ，十三刀）": round(float(lam_pair_borrowed), 4),
        "λ_pair（独立 U_pair）": round(float(lam_pair_indep), 4),
    }

R["verdict"] = {
    "配对 U 独立内生": "配对通道反对称（费米统计）刚度 K_pair 独立构造；U_pair=−1/λ_min 与 U_QQ 对比——若 ≈1 则两通道耦合同源（简并从气泡层深化到耦合层）；若 ≠ 记录比值",
    "两通道简并恒等式的位置": "气泡层恒等 Π_pair=χ/2 是伙伴结构推论（不受耦合影响）；耦合层 U_pair vs U_QQ 是新的独立检验",
}
report(R, "exp_pairing_U_endogenous")
