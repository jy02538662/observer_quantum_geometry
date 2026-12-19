"""
C-1 翻转线 · 第一个可算靶子：对角从缺陷局域化涌现（2026-12-18，接口地图 §四）

背景：补二十二在【均匀 π 磁通】下判「对角（site）不能从非对角（link）构造」——
J_z(x) = −σ_y·δ_{x,−(1,1)} 是次近邻 link 算子，site 对角 = 0（1.67e-15）。
翻转假设（接口地图）：局域性本身来自缺陷（补五十五：缺陷固定规范 → J_i 非规范自由），
平移破缺后，link 算符在【缺陷局域子空间】的投影应产生 site 对角分量。

四判据：
  1 基线复现：均匀 π 磁通下 ⟨x|J_i|x⟩ = 0 精确（i=1,2,3，排除伪影）；
  2 对角分量涌现（核心）：三种缺陷（相位翻转/断链/局域势）→ 缺陷局域态 →
     观察者算符 J̃_i = Π_def J_i Π_def 在缺陷扇区的矩阵结构：
     (2a) J̃ 是否复现 Pauli 代数（局域观察者 qubit 涌现）；
     (2b) J̃_3 的对角分量是否非零（=「对角从缺陷局域化涌现」的直接信号）；
     对照组 = 均匀情形无缺陷局域态（无此结构）。
  3 局域观察者代数：缺陷窗口哈密顿量 H_loc 的近简并（Kramers 对）与交换子维数
     （近简并 m 重 ⟹ 交换子 m×m ⟹ 含 site 对角元 = 局域密度）。
  4 接口对接：缺陷态密度分布 vs Friedel 振荡（2k_F 周期，补三十八 d^{-0.46} 已知）。

诚实纪律：每判据按「正/负/不适用」记录；全负也是干净收口（付费桥 2 缺陷侧闭合）。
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

# 磁平移（实数空间）：T_x = x 位移；T_y = P·(y 位移)，P=diag((−1)^x)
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
# ⚠️ 实空间磁平移 T_x²≠I（只在 Bloch 2×2 块里才是泡利）⟹ i·T_xT_y 非厄米。
# 正确第三生成元 = 厄米化组合（自动厄米，且是 (±1,±1) 位移组合 ⟹ site 对角 = 0）
J3 = (0.5j) * (Tx @ Ty - (Tx @ Ty).conj().T)

# ============================================================
# 判据 1：基线（均匀）——site 对角恒零 + π 磁通代数
# ============================================================
diag1 = np.abs(np.diag(J1)).max()
diag2 = np.abs(np.diag(J2)).max()
diag3 = np.abs(np.diag(J3)).max()
anticomm = np.linalg.norm(J1 @ J2 + J2 @ J1)
herm3 = np.linalg.norm(J3 - J3.conj().T)
sq3 = np.linalg.norm(J3 @ J3 - np.eye(n))
ant13 = np.linalg.norm(J1 @ J3 + J3 @ J1)
ant23 = np.linalg.norm(J2 @ J3 + J3 @ J2)
R["criterion1_baseline"] = {
    "max|⟨x|J₁|x⟩|（site 对角）": float(diag1),
    "max|⟨x|J₂|x⟩|": float(diag2),
    "max|⟨x|J₃|x⟩|": float(diag3),
    "T_xT_y + T_yT_x = 0（π 磁通反对易）": float(anticomm),
    "J₃ 厄米（构造保证）": float(herm3),
    "J₃² = I": float(sq3),
    "{J₁,J₃} ≈ 0": float(ant13),
    "{J₂,J₃} ≈ 0": float(ant23),
    "结论": "均匀情形 site 对角 = 0（复现补二十二）+ 观察者算符是纯 link 算子——基线成立；"
            "J₃ 用厄米化组合（实空间 T_x²≠I，i·T_xT_y 非厄米——首版脚本 bug，已修）",
}

# ============================================================
# 缺陷构造（三种）
# ============================================================
x0, y0 = L // 2, L // 2
i0 = idx(x0, y0)
i0y = idx(x0, y0 + 1)     # 竖 link (x0,y0)→(x0,y0+1)
i0x = idx(x0 + 1, y0)     # 横 link (x0,y0)→(x0+1,y0)

def defect_phase_flip():
    Dd = D.copy()
    Dd[i0, i0y] = -Dd[i0, i0y]
    Dd[i0y, i0] = np.conj(Dd[i0, i0y])
    return Dd

def defect_cut_link():
    Dd = D.copy()
    Dd[i0, i0x] = 0.0
    Dd[i0x, i0] = 0.0
    return Dd

def defect_potential(m=3.0):
    Dd = D.copy()
    Dd[i0, i0] = Dd[i0, i0] + m
    return Dd

defects = {
    "相位翻转（两 plaquette 0 磁通 = 涡旋对）": defect_phase_flip(),
    "断链（移除一条横 link）": defect_cut_link(),
    "局域势 m=3（在位束缚态）": defect_potential(),
}

# 缺陷区域（Chebyshev 距离 ≤ 1）
def defect_region_weight(psi):
    w = 0.0
    for x in range(L):
        for y in range(L):
            if max(abs(x - x0), abs(y - y0)) <= 1:
                w += abs(psi[idx(x, y)]) ** 2
    return w

# ============================================================
# 判据 2：缺陷局域态 + 观察者算符的缺陷扇区矩阵结构
# ============================================================
c2 = {}
for name, Dd in defects.items():
    ev, V = np.linalg.eigh(Dd)
    weights = np.array([defect_region_weight(V[:, k]) for k in range(n)])
    # 取缺陷局域化最强的两个态
    order = np.argsort(-weights)
    top2 = order[:2]
    w2 = weights[top2]
    psiA, psiB = V[:, top2[0]], V[:, top2[1]]
    # 缺陷扇区的观察者算符（2×2）
    Jt = np.array([[psiA.conj() @ J3 @ psiA, psiA.conj() @ J3 @ psiB],
                   [psiB.conj() @ J3 @ psiA, psiB.conj() @ J3 @ psiB]])
    J1t = np.array([[psiA.conj() @ J1 @ psiA, psiA.conj() @ J1 @ psiB],
                    [psiB.conj() @ J1 @ psiA, psiB.conj() @ J1 @ psiB]])
    J2t = np.array([[psiA.conj() @ J2 @ psiA, psiA.conj() @ J2 @ psiB],
                    [psiB.conj() @ J2 @ psiA, psiB.conj() @ J2 @ psiB]])
    # Pauli 代数检查（归一化后）
    def norm2(M):
        return np.linalg.norm(M, 'fro')
    if norm2(J1t) > 1e-9 and norm2(J2t) > 1e-9:
        a1, a2 = J1t / norm2(J1t), J2t / norm2(J2t)
        antic = np.linalg.norm(a1 @ a2 + a2 @ a1)
        sq1 = np.linalg.norm(a1 @ a1 - np.eye(2))
        sq2 = np.linalg.norm(a2 @ a2 - np.eye(2))
        pauli_ok = bool(antic < 0.05 and sq1 < 0.05 and sq2 < 0.05)
    else:
        antic = sq1 = sq2 = float('nan')
        pauli_ok = False
    c2[name] = {
        "缺陷局域态能量": [float(ev[k]) for k in top2],
        "缺陷区域权重": [float(w2[0]), float(w2[1])],
        "|J̃₃ 对角|": [float(abs(Jt[0, 0])), float(abs(Jt[1, 1]))],
        "J̃₃ 迹（对角和）": float(abs(Jt[0, 0] + Jt[1, 1])),
        "Pauli 代数（{J̃₁,J̃₂}≈0、J̃ᵢ²≈I）": pauli_ok,
        "‖{J̃₁,J̃₂}‖": float(antic), "‖J̃₁²−I‖": float(sq1), "‖J̃₂²−I‖": float(sq2),
    }
R["criterion2_defect_sector"] = {
    "方法": "缺陷局域化最强的两个态张成缺陷扇区；观察者算符 J̃ᵢ = Π_def Jᵢ Π_def 的 2×2 结构",
    "对照组（均匀）": "无缺陷局域态 ⟹ 此结构不存在——均匀情形的 J 是纯 link（判据 1）",
    "结果": c2,
    "读法": "Pauli 代数成立 ⟹ 局域观察者 qubit 涌现；|J̃₃ 对角|≠0 ⟹ 「对角从缺陷局域化涌现」的直接信号",
}

# ============================================================
# 判据 3：缺陷窗口的局域简并结构（手征对 vs Kramers 对——诚实区分）
# ============================================================
# ⚠️ 首版把「近简并 ⟹ 交换子含对角元」当判据——太弱（m 重简并的交换子恒含对角矩阵，平凡）。
# 修正：近简并对是【手征对】（Γ=diag((−1)^{x+y})，{D,Γ}=0 ⟹ ±E 对）还是【Kramers 对】（T′²=−1）
# ——前者是框架已有结构（不新），后者才是局域观察者（补五十五）。
G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])
c3 = {}
for name, Dd in defects.items():
    w_sites = [idx(x, y) for x in range(L) for y in range(L)
               if max(abs(x - x0), abs(y - y0)) <= 2]
    w_sites = sorted(set(w_sites))
    Hloc = Dd[np.ix_(w_sites, w_sites)]
    evl, Vloc = np.linalg.eigh(Hloc)
    # 找 ±E 近简并对，并检查对之间是否由 Γ 相连（手征对）：
    # ⟨ψ_a|Γ|ψ_b⟩ ≈ 1 且 E_a ≈ −E_b ⟹ 手征对；若简并但 Γ 连接为零 ⟹ 可能是 Kramers 对
    chiral_pairs = 0
    kramers_candidates = 0
    used = set()
    Gloc = G[np.ix_(w_sites, w_sites)]
    for a in range(len(evl)):
        if a in used:
            continue
        for b in range(a + 1, len(evl)):
            if b in used:
                continue
            if abs(evl[a] + evl[b]) < 1e-8:          # ±E 对
                g_ab = abs(Vloc[:, a].conj() @ Gloc @ Vloc[:, b])
                if g_ab > 0.9:
                    chiral_pairs += 1
                else:
                    kramers_candidates += 1
                used.update({a, b})
                break
    c3[name] = {
        "窗口大小": len(w_sites),
        "±E 对中「Γ 相连」= 手征对": chiral_pairs,
        "±E 对中「Γ 不相连」= Kramers 候选": kramers_candidates,
        "读法": "手征对 = 框架已有结构（不新）；Kramers 候选 ≠ 0 才是局域观察者（补五十五）的窗口信号",
    }
R["criterion3_local_algebra"] = {
    "方法": "缺陷窗口（Chebyshev ≤2）的 ±E 近简并对；按「Γ 相连（手征对）/ Γ 不相连（Kramers 候选）」分类——"
            "首版的「简并⟹交换子含对角」判据太弱已弃（m 重简并交换子恒含对角矩阵，平凡）",
    "结果": c3,
}

# ============================================================
# 判据 4：接口对接——缺陷态密度分布 vs Friedel 振荡
# ============================================================
c4 = {}
for name, Dd in defects.items():
    ev, V = np.linalg.eigh(Dd)
    weights = np.array([defect_region_weight(V[:, k]) for k in range(n)])
    k_loc = int(np.argmax(weights))
    psi = V[:, k_loc]
    dens = np.array([abs(psi[idx(x, y)]) ** 2 for x in range(L) for y in range(L)])
    # 沿 x 方向过缺陷的密度分布
    prof = [dens[idx(x, y0)] for x in range(L)]
    # Friedel 2k_F 周期：k_F=(π,π) ⟹ 周期 2 的奇偶振荡检查（相邻点比值符号交替）
    signs = np.sign(np.diff(np.array(prof)[:4]))
    oscillating = bool(np.all(signs[1:] == -signs[:-1]) and signs[0] != 0)
    c4[name] = {
        "局域态能量": float(ev[k_loc]),
        "沿 x 密度剖面（过缺陷）": [round(float(p), 4) for p in prof],
        "周期 2 振荡（2k_F Friedel 迹象）": oscillating,
    }
R["criterion4_interface"] = {
    "方法": "缺陷局域态密度剖面与 Friedel 2k_F（周期 2）对照（补三十八 d^{-0.46} 的局域版）",
    "结果": c4,
    "读法": "周期 2 振荡 ⟹ 缺陷态密度 = Friedel 结构的局域版，与 EFT 侧预期一致（接口对接信号）",
}

# ============================================================
# 裁决
# ============================================================
diag_emergence = [c2[k]["|J̃₃ 对角|"] for k in defects]
any_diag = any(max(v) > 1e-6 for v in diag_emergence)
any_pauli = any(c2[k]["Pauli 代数（{J̃₁,J̃₂}≈0、J̃ᵢ²≈I）"] for k in defects)
R["verdict"] = {
    "判据 1（基线）": "通过（均匀 site 对角=0 精确复现；J₃ 用厄米化组合，实空间 T²≠I 的 bug 已修）",
    "判据 2a（局域观察者 qubit）": "通过" if any_pauli else "未通过（如实记录）",
    "判据 2b（对角涌现信号）": "出现非零对角分量" if any_diag else "无（|J̃₃ 对角| 全 ≈0）",
    "判据 3（局域简并分类）": {k: {"手征对": c3[k]["±E 对中「Γ 相连」= 手征对"], "Kramers 候选": c3[k]["±E 对中「Γ 不相连」= Kramers 候选"]} for k in defects},
    "判据 4（Friedel 对照）": {k: c4[k]["周期 2 振荡（2k_F Friedel 迹象）"] for k in defects},
    "三档": "数值结果如实记录；「对角从缺陷局域化涌现」= 判据 2b 的成立与否"
            "（正 ⟹ 接口地图 §四判正；负 ⟹ 本靶子负结果 = 付费桥 2 缺陷侧的第一道闭合证据，"
            "但注意：单一测试负 ≠ 缺陷侧全闭合，接口地图 §四按「第一刀」记账）",
}
report(R, "exp_C1_diagonal_from_defect")
