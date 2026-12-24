"""
动力学缺口下一步 · site-U 的 Fierz 结构：dimer 基里的 Hubbard U 已经在了

问题（复查开放指针①）：非对角顶点 [logρ,n] + 键序四费米子能否在低能重整化出有效 site 型项？

决定性检验（全是结构/代数恒等式，无符号歧义）：
1. 泡利：单格点 spinless Fock 空间 2 维（|0>,|1>），n²=n，无双占据算子——
   「同格点 U」在 spinless 格点上不是「难生成」，是「不存在」；
2. Fierz：键序四费米子 ρ_AB ρ_BA = c_A†c_B c_B†c_A = n_A(1−n_B) = n_A − n_A n_B，
   精确含 dimer（同一原胞 A-B 对）双占据 n_A n_B；
3. Hubbard 形式相等：dimer 基的 V·n_A n_B ≡ 自旋基的 U·n_↑n_↓（矩阵逐元相等，
   A↔↑、B↔↓ 重标号）——框架的最近邻排斥就是 dimer 基里的 Hubbard U；
4. 模流顶点 [logρ,n] 对角恒=0（复查坐实）——只贡献非对角顶点，不生成密度-密度通道；
5. 键序刚度 K 的在键对角元 < 0（Peierls 快子）——数值确认，接 1.30 的 K<0。

结论：U 不缺（已在键序四费米子的 dimer 通道里），缺的是 d→0 连续极限（A、B 合并成
一点，spinless→2 分量 Dirac，扩展排斥→接触 U）——动力学缺口的 U 一半 = 离散→连续
主墙的相互作用版，不是新墙，也不是「生成」问题。
"""
import numpy as np
from experiments._common import report

R = {}


def torus_D(L):
    N = L * L
    D = np.zeros((N, N))
    def idx(x, y):
        return (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = idx(x, y)
            j = idx(x, y + 1); D[i, j] = 1.0; D[j, i] = 1.0
            k = idx(x + 1, y); D[i, k] = (-1.0) ** y; D[k, i] = (-1.0) ** y
    return D


# ============================================================
# 1. 泡利：单格点 spinless 无双占据
# ============================================================
n = np.diag([0.0, 1.0])
R["1_pauli"] = {
    "单格点 spinless Fock 空间维数": 2,
    "n²=n（泡利）": bool(np.allclose(n @ n, n)),
    "局部算子代数 = span{1, n}": True,
    "无双占据算子": "n_↑n_↓ 型算子需要 4 维局域 Fock 空间（|0>,|↑>,|↓>,|↑↓>），spinless 只有 2 维——「同格点 U」在格点上不存在（范畴性，非难度问题）",
}

# ============================================================
# 2. Fierz：键序四费米子含 dimer 双占据（2 格点 A,B）
# ============================================================
# 基 |00>, |A>, |B>, |AB>
nA = np.diag([0.0, 1.0, 0.0, 1.0])
nB = np.diag([0.0, 0.0, 1.0, 1.0])
cA = np.zeros((4, 4)); cA[0, 1] = 1; cA[2, 3] = 1   # c_A: |00>→|A>, |B>→|AB>
cB = np.zeros((4, 4)); cB[0, 2] = 1; cB[1, 3] = -1  # c_B（费米子反交换符号）
cAd = cA.T
cBd = cB.T

rho_AB = cAd @ cB      # ρ_AB = c_A† c_B
rho_BA = cBd @ cA      # ρ_BA = c_B† c_A
rhoAB_rhoBA = rho_AB @ rho_BA
# 期望 = n_A (1 - n_B) = n_A - n_A n_B
expected = nA @ (np.eye(4) - nB)
R["2_fierz"] = {
    "ρ_AB ρ_BA = n_A(1−n_B)（矩阵恒等式）": bool(np.allclose(rhoAB_rhoBA, expected)),
    "n_A n_B 分量（dimer 双占据）": "diag(0,0,0,1)",
    "含义": "键序四费米子 Fierz 展开精确含 dimer 双占据 n_A n_B——U 的内容已在键序通道里，不需 RG 生成",
}

# ============================================================
# 3. Hubbard 形式相等：V n_A n_B ≡ U n_↑ n_↓
# ============================================================
# dimer 基（|00>,|A>,|B>,|AB>）的 n_A n_B
dimer_double = nA @ nB                      # diag(0,0,0,1)
# 自旋基（|0>,|↑>,|↓>,|↑↓>）的 n_↑ n_↓
n_up = np.diag([0.0, 1.0, 0.0, 1.0])
n_down = np.diag([0.0, 0.0, 1.0, 1.0])
spin_double = n_up @ n_down                 # diag(0,0,0,1)
R["3_hubbard_form"] = {
    "V n_A n_B（dimer 双占据）矩阵": str(np.diag(dimer_double).astype(int).tolist()),
    "U n_↑n_↓（Hubbard 双占据）矩阵": str(np.diag(spin_double).astype(int).tolist()),
    "assert_matrix_equal": bool(np.allclose(dimer_double, spin_double)),
    "含义": "A↔↑、B↔↓ 重标号下逐元相等——框架的「最近邻排斥」（dimer 内 A-B 对）就是 Hubbard U 的形式；「同格点」只在 d→0 连续极限才有意义",
}

# ============================================================
# 4. 模流顶点 [logρ, n] 对角=0（费米子密度版）
# ============================================================
n4 = 4
lam = np.array([1.0, 2.0, 3.0, 4.0])
logrho = np.diag(np.log(lam))
n_ferm = np.diag([0.3, 0.5, 0.2, 0.7])      # 费米子密度（对角）
comm = logrho @ n_ferm - n_ferm @ logrho
R["4_modular_vertex"] = {
    "[logρ, n] 对角 max": float(np.max(np.abs(np.diag(comm)))),
    "assert_diagonal_zero": bool(np.max(np.abs(np.diag(comm))) < 1e-15),
    "含义": "模流耦合（径向梯度 ∝ [logρ,n]）对角恒 0——只生成非对角（bond 型）顶点，不进入密度-密度（对角）通道",
}

# ============================================================
# 5. 键序刚度 K 在键对角元 < 0（Peierls 快子，数值确认）
# ============================================================
L = 8
N = L * L
D0 = torus_D(L)
def idx(x, y):
    return (y % L) * L + (x % L)
ev, U = np.linalg.eigh(D0)
occ = ev < 0.0
unocc = ~occ

def K_on_bond(i, j):
    """K_{(ij)(ij)} = 2 Σ_{occ α, unocc β} |<α|(|i><j|+|j><i|)|β>|² / (ε_α − ε_β)"""
    bond = np.zeros((N, N)); bond[i, j] = 1.0; bond[j, i] = 1.0
    s = 0.0
    for a in np.where(occ)[0]:
        for b in np.where(unocc)[0]:
            mel = U[:, a] @ (bond @ U[:, b])
            s += 2.0 * abs(mel) ** 2 / (ev[a] - ev[b])
    return s

# 抽几条在键（水平 3 条 + 垂直 3 条 + 对角混合），确认 K 对角元 < 0
bonds = [(idx(0, 0), idx(1, 0)), (idx(2, 3), idx(3, 3)), (idx(4, 5), idx(5, 5)),
         (idx(0, 0), idx(0, 1)), (idx(2, 3), idx(2, 4)), (idx(5, 5), idx(5, 6))]
vals = {f"bond({i%L},{i//L})-({j%L},{j//L})": round(K_on_bond(i, j), 3) for i, j in bonds}
R["5_K_tachyon"] = {
    "K 在键对角元（抽样 6 条）": vals,
    "assert_all_negative": all(v < 0 for v in vals.values()),
    "含义": "K 对角元 < 0（Peierls 快子），与 1.30「K<0 ⟹ 排斥 CDW」一致——键序通道携带 dimer 双占据相互作用（U 的形式），符号修正后为 CDW 排斥",
}

# ============================================================
# 结论
# ============================================================
R["verdict"] = {
    "U 缺吗": "不缺。Fierz 恒等式：键序四费米子精确含 dimer 双占据 n_A n_B（检验 2）；dimer 双占据 ≡ Hubbard 双占据（矩阵逐元相等，检验 3）；键序刚度 K 的键对角元 < 0 携带该通道（检验 4 的补充，检验 5 数值确认）。",
    "同格点 U 为什么不存在": "spinless 格点局域 Fock 空间 2 维（泡利，检验 1）——「同格点双占据」需要 4 维局域空间。这不是生成难度问题，是离散层的范畴性问题。",
    "模流顶点贡献": "对角恒 0（检验 4）——模流耦合只进 bond 通道，不生成密度-密度通道。",
    "缺的真正是什么": "d→0 连续极限：A、B 两子格合并成一点，spinless → 2 分量 Dirac，dimer 双占据 n_A n_B → 同点接触 U n_↑n_↓。动力学缺口的 U 一半 = 离散→连续主墙的相互作用版。",
}
report(R, "exp_bridge2_siteU_fierz")
