"""
付费桥2 破解 × 动力学缺口 复查（2026-12-22）

问题：1.35 的付费桥2 破解（J=−T_xT_y + 模流旋转基变换 R(θ)=e^{iθσ_z/2}）有没有把
10 月的判定「对角（site）不能从非对角（link）构造」（动力学缺口）一起翻掉？

判定拆成三部分逐一检验：
(A) site 对角 = 0 判定：J_z=−iT_xT_y 是 (1,1) 平移（link 算子），P_x J_z P_x = 0。
    破解的基变换 R(θ)（格点层面 = cos(θ/2)I + i sin(θ/2)T_y，σ_z→T_y 的「双重身份」）
    作用后是否翻掉？
(B) 「site 对角=0 不随换基变」（10 月补二十四③）的精确化：
    在什么基变换类下成立、在什么类下不成立？
(C) V=0 解耦判定（补三十四~三十七：最小原则给 V=0）：
    破解的模流耦合（迹态唯一 ⟹ 模流 ⟹ 非零相位）是否反转它？
    反转后耦合的对角结构是什么形状（对角=0 还是非零）？
"""
import numpy as np
from experiments._common import report

R = {}


def torus_D(L):
    """2D π 磁通 torus：水平边相位 (−1)^y，垂直边相位 1。"""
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


def kramers_J(Dp):
    """全局 Kramers J：J²=−I，JD=DJ（对偶重数本征值配对）。"""
    n = Dp.shape[0]
    ev, V = np.linalg.eigh(Dp)
    J = np.zeros((n, n))
    used = np.zeros(n, bool)
    for i in range(n):
        if used[i]:
            continue
        for j in range(i + 1, n):
            if not used[j] and abs(ev[i] - ev[j]) < 1e-9:
                a, b = V[:, i], V[:, j]
                J += np.outer(a, b) - np.outer(b, a)
                used[i] = used[j] = True
                break
        else:
            used[i] = True
    return J


L = 8
N = L * L
def idx(x, y):
    return (y % L) * L + (x % L)

D0 = torus_D(L)

# 磁平移（与 D0 的规范一致）：
#   T_x |x,y> = (−1)^y |x+1,y>（水平边相位）
#   T_y |x,y> = |x,y+1>（垂直边相位 1）
Tx = np.zeros((N, N), dtype=complex)
Ty = np.zeros((N, N), dtype=complex)
for x in range(L):
    for y in range(L):
        i = idx(x, y)
        Tx[i, idx(x + 1, y)] = (-1.0) ** y
        Ty[i, idx(x, y + 1)] = 1.0

# ============================================================
# 0. 基准：反对易 + site 对角 = 0
# ============================================================
anticomm = np.linalg.norm(Tx @ Ty + Ty @ Tx)
Jz = -1j * (Tx @ Ty)
site0 = abs(Jz[idx(0, 0), idx(0, 0)])
R["0_baseline"] = {
    "assert_TxTy_anticommute_err": float(anticomm),
    "Jz_site_diagonal_at_origin": float(site0),
    "assert_site_diagonal_zero": bool(site0 < 1e-12),
    "meaning": "J_z=−iT_xT_y 是 (1,1) 平移（link 算子）：site 对角=0（旧判定基准复现）",
}

# ============================================================
# A. 破解的基变换 R(θ)（格点层面）作用后 site 对角是否翻掉？
#    破解主张：σ_z 双重身份（动量 T_y = 径向旋转生成元）
#    ⟹ 格点层面 R(θ)=cos(θ/2)I + i sin(θ/2)T_y
# ============================================================
thetas = [0.3, 1.0, np.log(2.0), np.pi / 2, 2.5]  # 含 θ=ln(λ_1/λ_2) 型
A = {}
for th in thetas:
    Rm = np.cos(th / 2) * np.eye(N) + 1j * np.sin(th / 2) * Ty
    Jz_rot = Rm @ Jz @ Rm.conj().T
    A[f"theta={th:.4f}"] = float(abs(Jz_rot[idx(0, 0), idx(0, 0)]))
# 解析：R J_z R† 展开为 T_y^a J_z T_y^b（a,b∈{0,1}）的线性组合，
# 每项都是平移 (1, 1+a−b)≠0 ⟹ site 对角恒 0（任意 θ）。
R["A_basis_transform"] = {
    "R(θ)J_zR(θ)† site 对角（各 θ）": A,
    "assert_all_zero": all(v < 1e-12 for v in A.values()),
    "meaning": "模流旋转 R(θ)（格点层面 = 平移组合）不产生 site 对角：平移复合仍是平移。旧判定未被翻掉。",
}

# ============================================================
# A'. 破解恒等式 J=iσ_y=−T_xT_y 在格点层面的检查：
#     2×2 内部代数成立；格点层面 −iT_xT_y 是平移，≠ 全局 Kramers J
# ============================================================
J_global = kramers_J(D0)
diff_global = np.linalg.norm(J_global + 1j * (Tx @ Ty))
R["A2_identity_level"] = {
    "‖J_global + iT_xT_y‖": float(diff_global),
    "assert_not_equal_at_lattice_level": bool(diff_global > 1.0),
    "meaning": "J=iσ_y=−T_xT_y 是 2×2 内部（原胞/断裂）代数的恒等式；格点层面 −iT_xT_y 是平移算子，≠ 全局 Kramers J（动量反转型）。「同一 SU(2)」是生成元代数层面的陈述，不是格点算子相等。",
}

# ============================================================
# B. 「site 对角=0 不随换基变」的精确化
# ============================================================
# B1. 位置置换（site 重标号）：对角保持 0（平移性质在重标号下保持）
rng = np.random.default_rng(42)
perm = rng.permutation(N)
P = np.zeros((N, N))
P[np.arange(N), perm] = 1.0
Jz_perm = P @ Jz @ P.T
diag_perm = abs(np.diag(Jz_perm)).max()
# B2. 磁 Bloch 基（T_x², T_y² 的共同本征基，显式构造）：
#     |kx,ky;a,b> = Σ_{u,w} e^{i kx(2u+a)} e^{i ky(2w+b)} |x=2u+a, y=2w+b>
#     kx, ky ∈ π·{0,1,2,3}/4（T_x² 本征相 e^{2ikx} 只区分 kx mod π，故 kx 步长 π/4），
#     (a,b) ∈ {0,1}² 是 2×2 原胞内的退化自由度
Lh = L // 2
klist = np.pi * np.arange(Lh) / Lh  # {0, π/4, π/2, 3π/4}
U_bloch = np.zeros((N, N), dtype=complex)
col = 0
for kx in klist:
    for ky in klist:
        for a in (0, 1):
            for b in (0, 1):
                v = np.zeros(N, dtype=complex)
                for u in range(Lh):
                    for w in range(Lh):
                        v[idx(2 * u + a, 2 * w + b)] = np.exp(1j * (kx * (2 * u + a) + ky * (2 * w + b)))
                v /= np.linalg.norm(v)
                U_bloch[:, col] = v
                col += 1
Jz_mom = U_bloch.conj().T @ Jz @ U_bloch
# 块对角占比：块 = (kx,ky) 标签的 4×4 原胞块
block_norm = 0.0
off_norm = 0.0
for kb in range(Lh * Lh):
    sl = slice(4 * kb, 4 * kb + 4)
    block_norm += np.linalg.norm(Jz_mom[sl, sl]) ** 2
off_norm = np.linalg.norm(Jz_mom) ** 2 - block_norm
# 块内形状：非对角（原胞 4×4 内无对角结构，σ_y 型）
diag_in_block = sum(abs(Jz_mom[4 * kb + c, 4 * kb + c]) ** 2 for kb in range(Lh * Lh) for c in range(4))
# B3. 随机酉基（非 site 基）：对角一般非零
Q, _ = np.linalg.qr(rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N)))
Jz_rand = Q.conj().T @ Jz @ Q
diag_rand = abs(np.diag(Jz_rand)).max()
R["B_basis_independence"] = {
    "site 重标号后 max 对角": float(diag_perm),
    "assert_permutation_keeps_zero": bool(diag_perm < 1e-12),
    "磁 Bloch 基：k 块内范数占比": float(block_norm / (block_norm + off_norm)),
    "assert_momentum_block_diagonal": bool(block_norm / (block_norm + off_norm) > 0.999),
    "块内对角占比（σ_y 型 = 块内仍非对角）": float(diag_in_block / block_norm),
    "随机酉基 max 对角": float(diag_rand),
    "meaning": "「site 对角=0」在 site 基类（位置重标号）下不变；磁 Bloch 基下 J_z 对角在 k 标签（4×4 原胞块内仍非对角，σ_y 型）；随机酉基（非位置基）对角非零但那是丢掉了「位置」结构。精确陈述：J_z 是平移算子，其「对角」只能搬到动量标签上，搬不到位置标签上。",
}

# ============================================================
# C. V=0 解耦判定 × 模流耦合（破解翻掉的是这一块）
# ============================================================
# 模流 σ_t(E_ij) = e^{it ln(λ_i/λ_j)} E_ij：非对角相位非零（N=4 小例子）
n4 = 4
lam = np.array([1.0, 2.0, 3.0, 4.0])  # 尺度态谱（示意，ρ=C/λ 型）
E12 = np.zeros((n4, n4)); E12[0, 1] = 1.0
t = 1.0
phases = np.exp(1j * t * (np.log(lam)[:, None] - np.log(lam)[None, :]))
sigma_t_E12 = phases * E12
nonz = abs(sigma_t_E12[0, 1])
# 模流耦合 [logρ, n] 的对角：对易子对角恒 0（logρ 对角）
logrho = np.diag(np.log(lam))
rng2 = np.random.default_rng(7)
nop = rng2.standard_normal((n4, n4)) + 1j * rng2.standard_normal((n4, n4))
nop = nop + nop.conj().T  # 厄米 n
comm = logrho @ nop - nop @ logrho
diag_comm = abs(np.diag(comm)).max()
R["C_modular_coupling"] = {
    "模流相位 |σ_t(E_12)|（t=1）": float(nonz),
    "assert_modular_phase_nonzero": bool(nonz > 1e-12),
    "[logρ, n] 对角 max": float(diag_comm),
    "assert_commutator_diagonal_zero": bool(diag_comm < 1e-12),
    "meaning": "破解反转了「V=0 解耦」：迹态唯一 ⟹ 模流给非零相位耦合（相互作用存在）。但耦合形状 = 对易子 [logρ, n]，对角恒 0（对易子与对角矩阵的性质）——耦合是非对角（link/相位）型，不是 site 型。",
}

# ============================================================
# 结论
# ============================================================
R["verdict"] = {
    "site 对角判定（动力学缺口核心）": "未翻。R(θ) 是平移组合，平移复合仍是平移 ⟹ P_x R J_z R† P_x = 0（任意 θ，数值坐实）。",
    "破解恒等式的层级": "J=−T_xT_y 是 2×2 内部（原胞/断裂）代数恒等式；格点层面 −iT_xT_y 是平移 ≠ 全局 Kramers J。",
    "被翻掉的部分": "「V=0 解耦」（补三十四~三十七：最小原则给 V=0）——模流耦合（迹态唯一）给非零相位，相互作用存在性被反转。",
    "动力学缺口新形状": "相互作用存在（模流耦合 + 键序四费米子），但都是非对角（link/相位）型；site 型（Hubbard 双占据/局域 U）仍然构造不出来。β/μ 计划未被桥破解直接解锁。",
}
report(R, "exp_bridge2_dynamics_recheck")
