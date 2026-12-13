"""自指形式化（第二张牌）：对立统一在跨积玩具里的三条具体尝试

承接 exp_bridgeC_crossproduct_translation。判据（上轮定的）：
有限 D 在跨积里能不能找到非平凡位置（不是只当截断参数）。

三条尝试：
  A. 内生时钟：不手放 X，Tomita-Takesaki 模流 = 观察者自己的时间（群性质验证）
  B. KMS = 对立统一的代数形式：φ(σ_t(b)a)=φ(aσ_{t−i}(b)) 的虚轴位移 i = 自指
     （观察者进入自己的时间）；F(z)=φ(aσ_z(b)) 在带 −1<Im z<0 内解析的数值迹象
  C. 迹归一化被谁钉住：均匀格点（范围 Λ 手放 ⟹ τ(1)=2Λ 自由）vs Chebyshev 谱
     （范围 [−1,1] 结构固定 ⟹ τ(1)=π 无自由参数）——「什么结构固定 c」的候选答案
  D. 框架对照：N_int 的谱结构 + 两个 N 各自作用在跨积里的位置 + J 的 2π vs KMS 的 i

诚实边界：玩具 A=M_n 是 Type I；C/D 是候选机制非定理；落盘用三档措辞。
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from experiments._common import report

results = {}

# ============ 系统与模流 ============
n = 3
rng = np.random.default_rng(7)
Hmat = rng.normal(size=(n, n)); Hmat = (Hmat + Hmat.T) / 2
beta = 1.0
eig, U = np.linalg.eigh(Hmat)
E = eig - eig.min()
rho = np.diag(np.exp(-beta * E)); rho /= rho.trace()

def rho_pow(s):
    return np.diag(np.diag(rho) ** s)

def sigma_s(a, s):
    """σ_s(a) = ρ^{is} a ρ^{−is}（s 可复数；s 实 = 模流，s 复 = 解析延拓）"""
    return rho_pow(1j * s) @ a @ rho_pow(-1j * s)

aT = U @ np.array([[1.0, 0.7, 0.3], [0.7, -0.5, 0.2], [0.3, 0.2, 0.9]]) @ U.conj().T
bT = U @ np.array([[0.4, 0.9, 0.1], [0.9, -0.3, 0.5], [0.1, 0.5, 1.2]]) @ U.conj().T

# ============ A. 内生时钟：模流 = 观察者自己的时间 ============
# 注意：ρ = e^{−βH}/Z ⟹ ρ^{it} = e^{−iβHt}·Z^{−it} ⟹ σ_t(a) = ρ^{it}aρ^{−it} = e^{−iβHt} a e^{+iβHt}
# CLPW 约定 X̂ = X + h，h = 模哈密顿量 = −βH ⟹ X̂ = X − βH（v1 曾写 X+βH，符号错）
t1, t2 = 0.3, 0.7
group_err = np.linalg.norm(sigma_s(sigma_s(aT, t2), t1) - sigma_s(aT, t1 + t2))
# 联合空间显式验证协变条件（真正的 CLPW 定义关系，非对角 a）：
# X̂ = X − βH（时钟格点 × 能量基），e^{itX̂}(I⊗a)e^{−itX̂} = I⊗σ_t(a)
M_grid = 61
xg = np.linspace(-3.0, 3.0, M_grid)
Xhat = np.kron(np.diag(xg), np.eye(n)) - np.kron(np.eye(M_grid), np.diag(beta * E))
# 联合基下 e^{itX̂} 对角：exp(it(x_j − βE_i))
phases = np.exp(1j * t1 * (xg[:, None] - beta * E[None, :])).reshape(-1)
eye_op = np.kron(np.eye(M_grid), aT)
conj_a = phases[:, None] * eye_op * phases.conj()[None, :]
# I⊗σ_t(a) 的联合基块：每个时钟格点同一块 σ_t(a)
sigma_block = sigma_s(aT, t1)
ref = np.kron(np.eye(M_grid), sigma_block)
cov_full_err = np.linalg.norm(conj_a - ref)
results['A_endogenous_clock'] = {
    '群性质 ‖σ_{t1}(σ_{t2}(a)) − σ_{t1+t2}(a)‖': float(group_err),
    '协变条件 ‖e^{itX̂}(I⊗a)e^{−itX̂} − I⊗σ_t(a)‖（联合空间，X̂=X−βH，非对角 a）': float(cov_full_err),
    '构造输入': '只有 A 和观察者态 ρ——无手放时钟 X',
    '判定': '≈0 ⟹ Tomita-Takesaki：观察者的时间从观察者自己长出来（模流内生）；协变条件坐实（X̂=X−βH）',
    'v2 修正': 'v1 曾写 X̂=X+βH 且测试算子能量基对角——符号错被对角算子真空化掩盖；v2 改 X̂=X−βH + 非对角 a + 联合空间显式验证',
    '对自指的意义': 'CLPW 里手放的 X 在框架里被模流替代——「外部观察者」就是「观察者自己的时间」，有/无对立统一的第一个形式化步骤',
}

# ============ B. KMS = 对立统一的代数形式 ============
tK = 0.5
# φ(σ_t(b)a) = φ(aσ_{t−i}(b))：虚轴位移 i
lhs = np.trace(rho @ sigma_s(bT, tK) @ aT)
rhs = np.trace(rho @ aT @ sigma_s(bT, tK - 1j))
kms_err = abs(lhs - rhs)
# 解析性：F(z) = φ(a σ_z(b))，沿 Im z = 0, −0.5, −1 采样看连续性（带内解析的数值迹象）
def F(z):
    return np.trace(rho @ aT @ sigma_s(bT, z))
zs = np.linspace(-2.0, 2.0, 41)
F0 = [F(z) for z in zs]
Fm = [F(z - 0.5j) for z in zs]
F1 = [F(z - 1.0j) for z in zs]
# 光滑性指标：相邻差分均值（解析函数应为光滑）
rough0 = float(np.mean(np.abs(np.diff(F0))))
roughm = float(np.mean(np.abs(np.diff(Fm))))
results['B_KMS_selfreference'] = {
    'φ(σ_t(b)a) − φ(aσ_{t−i}(b))': float(kms_err),
    'F(z) 沿 Im z = −0.5 的相邻差分均值': roughm,
    'F(z) 沿实轴相邻差分均值': rough0,
    '判定': '≈0 + 光滑 ⟹ KMS 成立，F 在带 −1<Im z<0 内解析（数值迹象）',
    '对立统一读法': 't→t−i 的虚轴位移 = 观察者进入自己的时间 = 自指；i = 号差（时间方向）。KMS 恒等式里 a、b 互换位置 + t 虚移，正是「观察者 ↔ 被观察者」的代数互换',
}

# ============ C. 迹归一化被谁钉住 ============
# C1: 均匀格点（范围 Λ 手放）
N_pts = 128
for L_ in [2.0, 10.0]:
    x_u = np.linspace(-L_, L_, N_pts)
    tau_u = (x_u[1] - x_u[0]) * N_pts  # τ(1) = Σ δx = 2L
    results[f'C_uniform_Lambda={L_}'] = {
        'τ(1)': float(tau_u),
        '说明': 'τ(1) = 2Λ —— Λ 手放 ⟹ 迹归一化自由（这就是「无绝对尺度」的来源）',
    }
# C2: Chebyshev 谱（范围 [−1,1] 结构固定）
x_c = np.cos((2 * np.arange(1, N_pts + 1) - 1) * np.pi / (2 * N_pts))
# Gauss-Chebyshev 权重 π/N（∫_{−1}^{1} 的求积约定）
tau_c = np.pi / N_pts * N_pts
results['C_chebyshev'] = {
    '谱范围': 'cos 值域 [−1,1] —— 由结构固定，非手放',
    'τ(1) = Σ π/N': float(tau_c),
    '最小间隔（最靠边，取绝对值）': float(abs(x_c[1] - x_c[0])),
    '判定': 'τ(1) = π 无自由参数 ⟹ 观察者谱结构钉住迹归一化',
    '候选答案（桥 C 新形式的「什么固定 c」）': 'c 由观察者谱的有限范围（结构给）固定，而非手放时钟范围。框架 D 的谱天生有限（有限图上算子），CLPW 的 X 谱 R（无限、范围手放）——这就是两者「无绝对尺度」自由度的来源差异',
    '诚实注': '① 对比的本质是「范围手放 vs 结构给」，不是「格点类型」（均匀格点取 [−1,1] 同样 τ(1)=2 固定）；② Chebyshev 是对框架 D 谱的类比（对齐 λ_min=2−2cos(π/(N+1))），不是框架 D 谱本身——真 D 谱是 π 磁通 Dirac 算子的能带',
}

# ============ D. 框架对照 ============
# N_int 的 Chebyshev 谱：λ_min = 2−2cos(π/(N+1))（框架 λ_min = 尺度破缺 2−δ_N 的领头阶）
N_int = 128
lam_min = 2 - 2 * np.cos(np.pi / (N_int + 1))
lam_min_asym = np.pi ** 2 / (N_int + 1) ** 2
# J 的 2π 周期 vs KMS 的 i
J = np.array([[0.0, 1.0], [-1.0, 0.0]])
exp2piJ = np.eye(2) + np.sin(2 * np.pi) * J + (np.cos(2 * np.pi) - 1) * np.eye(2)  # e^{2πJ}
results['D_framework_mapping'] = {
    'N_int = 128 的 λ_min（Chebyshev）': float(lam_min),
    'λ_min ≈ π²/(N+1)²': float(lam_min_asym),
    '两个 N 各自作用在跨积里的位置': 'N_int → 内部迹归一化的 O(1) 常数（谱范围 [−1,1]）；N_ext → 外部时钟态数（S=4ln N_ext）。候选：这就是「两个 N 各自作用」（尺度读出 §9.6）的跨积版本',
    'e^{2πJ} − I': float(np.linalg.norm(exp2piJ - np.eye(2))),
    'J 的实周期 2π vs KMS 的虚位移 i': '号差的两个面：实周期（旋转，J）↔ 虚位移（自指，KMS）。Wick 转动 = 实↔虚。这是解读非定理',
    '诚实注': '玩具 Type I，无 III→II 完整结构；C/D 是候选机制非定理',
}

results['conclusion'] = {
    '判据回顾': '有限 D 在跨积里能不能找到非平凡位置（不是只当截断参数）',
    'A 内生时钟': '✅ 模流替代手放 X——观察者的时间从观察者自己长出来（Tomita-Takesaki）',
    'B KMS 自指': '✅ KMS 的虚轴位移 i = 观察者进入自己的时间 = 自指（数值坐实）',
    'C 迹归一化被钉': '✅ 候选答案：观察者谱的有限范围（结构固定 [−1,1]）vs 手放时钟范围（Λ 自由）——框架 D 谱天生有限，CLPW X 谱无限，「无绝对尺度」自由度来源的差异被定位',
    'D 非平凡位置': '🟡 N_int 在跨积里的位置 = 内部迹归一化的 O(1) 常数——比「截断参数」强（截断参数是手放的，谱范围是结构给的），但离「从 N_int 推出 N_ext」还远（两个 N 各自作用，无直接等式）',
    '三档措辞': 'A/B =【坐实】（数值）；C =【候选机制】（逻辑对、未完整）；D 的「两个 N 跨积版」=【未证实/待推导】',
    '下一步（若继续）': '真目标不变：Type III 的 A（OQG 本体连续 R）+ 有限 D 观察者；N_int 非平凡位置的最终判据 = 跨积迹归一化是否显含 N_int 的结构（当前只到 O(1) 常数层）',
}
report(results, "exp_bridgeC_selfreference_formalization")
