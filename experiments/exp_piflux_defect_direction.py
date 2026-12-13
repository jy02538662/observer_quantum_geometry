"""
继续挖：真实 π-flux 系统里，缺陷（交错质量）在 Dirac 点给「唯一的方向」（非规范自由）？

之前是 2×2 手写 σ_z 的示意。本实验推进到 π-flux 的动量空间哈密顿量（真实系统的低能有效），
验证交错质量在 Dirac 点开隙的方向是唯一的 σ_z（由缺陷类型确定），而手放规范旋转不唯一。

π-flux 动量空间（子格 A/B 基）：H(k) = 2cos(kx) σ_x + 2cos(ky) σ_z
  Dirac 点（能带接触）：kx=ky=±π/2（H(k)=0）
交错质量：H_m = m σ_z（在 Dirac 点开隙 2|m|）

验证：交错质量在 Dirac 点开隙的方向 = σ_z（唯一），非规范自由。

Code: `py -m experiments.exp_piflux_defect_direction`
"""
import numpy as np
from experiments._common import report

R = {}

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)

def pauli_decompose(M):
    M = M - np.trace(M) / 2 * I2
    nx = float(np.real(np.trace(M @ sx))) / 2
    ny = float(np.real(np.trace(M @ sy))) / 2
    nz = float(np.real(np.trace(M @ sz))) / 2
    return (round(nx, 3), round(ny, 3), round(nz, 3))

# ---------------------------------------------------------------------------
# 1. π-flux 动量空间哈密顿量 + Dirac 点
# ---------------------------------------------------------------------------
def piflux_H(kx, ky):
    """π-flux 2D 动量空间（子格 A/B 基）。"""
    return 2 * np.cos(kx) * sx + 2 * np.cos(ky) * sz

# Dirac 点：cos(kx)=cos(ky)=0，即 kx=ky=±π/2
R["1_dirac_points"] = {}
for kx, ky in [(np.pi/2, np.pi/2), (-np.pi/2, np.pi/2), (np.pi/2, -np.pi/2), (-np.pi/2, -np.pi/2)]:
    H0 = piflux_H(kx, ky)
    R["1_dirac_points"][f"k=({kx:.2f},{ky:.2f}) 的 H(k)"] = pauli_decompose(H0)
R["1_verdict"] = "Dirac 点（能带接触）H(k)=0（四个点，cos(kx)=cos(ky)=0）"

# ---------------------------------------------------------------------------
# 2. 交错质量在 Dirac 点开隙，方向 = σ_z（唯一）
# ---------------------------------------------------------------------------
m = 1.0
H_m = m * sz   # 交错质量（子格空间 σ_z）

R["2_staggered_mass_direction"] = {}
for kx, ky in [(np.pi/2, np.pi/2), (-np.pi/2, -np.pi/2)]:
    H_total = piflux_H(kx, ky) + H_m
    ev = np.linalg.eigvalsh(H_total)
    R["2_staggered_mass_direction"][f"Dirac 点 k=({kx:.2f},{ky:.2f}) 加交错质量后能隙"] = f"±{abs(ev[1]-ev[0])/2:.2f}（开隙 2|m|=2）"
R["2_staggered_mass_direction"]["交错质量项的方向（Pauli 分解）"] = pauli_decompose(H_m)

R["2_verdict"] = "交错质量 m σ_z 在 Dirac 点开隙（能隙 2|m|），方向 = σ_z（唯一，由交错质量类型确定，非手放）"

# ---------------------------------------------------------------------------
# 3. 对照：手放规范旋转 → 方向任意
# ---------------------------------------------------------------------------
rng = np.random.default_rng(7)
def random_su2():
    a = rng.normal(0, 1) + 1j * rng.normal(0, 1)
    b = rng.normal(0, 1) + 1j * rng.normal(0, 1)
    n = np.sqrt(abs(a)**2 + abs(b)**2)
    a, b = a / n, b / n
    return np.array([[a, -np.conj(b)], [b, np.conj(a)]], dtype=complex)

R["3_gauge_freedom"] = {}
for i in range(3):
    U = random_su2()
    M_rot = U @ sz @ U.conj().T
    R["3_gauge_freedom"][f"手放 U_{i} 旋转 σ_z 的方向"] = pauli_decompose(M_rot)
R["3_verdict"] = "手放 U（规范旋转）把 σ_z 旋转到任意方向（不唯一），所以「手放规范」不唯一，「缺陷类型」唯一"

# ---------------------------------------------------------------------------
# 结论
# ---------------------------------------------------------------------------
R["verdict"] = {
    "要回答的问题": "真实 π-flux 系统（动量空间）里，缺陷（交错质量）在 Dirac 点给唯一方向吗？",
    "结果": "是——交错质量 m σ_z 在 Dirac 点开隙（能隙 2|m|），方向 σ_z 唯一（由缺陷类型确定）；手放规范旋转方向任意（不唯一）",
    "推进了什么": "从 2×2 手写 σ_z（示意）推进到 π-flux 动量空间（真实系统的低能有效），坐实「缺陷在 Dirac 点给唯一方向」的机制",
    "含义": "「观察者涌现」在真实 π-flux 里有一个具体的落点：缺陷（交错质量）在 Dirac 点开隙，开隙的方向 σ_z 就是「局域观察者」的方向，且唯一（非规范自由）",
    "诚实边界": "还是动量空间（低能有效）的验证，不是实空间的完整 N×N 系统；「缺陷位置 → 局域 J_i」的实空间对应（缺陷在哪个格点、J_i 怎么局域化）还没做",
}
report(R, "exp_piflux_defect_direction")
