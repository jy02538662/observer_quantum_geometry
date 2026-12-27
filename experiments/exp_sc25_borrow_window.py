"""
P4 借力窗口定量（2026-12-25）：λ_d(μ) 曲线沿 π 磁通掺杂 + 叙事精确化

借力直觉（[[超导借力直觉（2026-12-25）：负价值用好了是动力]]）可算题 1 的落地：
λ_d(χ) = (3/2)U_QQ²χ/(1−U_QQχ)，χ=χ(Q,μ) 随掺杂单调降（掺杂杀浅层嵌套对，§3.4 同款逻辑）。

χ(Q, μ) 口径（exp_attraction_endogenous 同款：每格点 Lindhard，连续色散 k 网格）：
  ε(k) = 2√(sin²kx+sin²ky)（π 磁通）；嵌套对 (k,k+Q) 跨费米面 ⟺ ε(k) > |μ|
  ⟹ χ(Q, μ) = (1/N_k²) Σ_{k: ε(k)>|μ|} 1/(2ε(k))；μ=0 复现 0.3166（N=128）。

产出：
  A. λ_d(μ) 曲线：半填充 x=U_QQ·χ=0.628 处 λ_d=5.04 最强，掺杂单调衰减——甜点在 μ=0；
  B. μ→p 映射（§8.1 口径）⟹ λ_d(p)：过掺杂侧配对核衰减（穹顶右侧的框架版压制机制）；
  C. 借力窗口的形式化：x=U_QQχ∈[0,1)，λ_d=(3/2)x/(1−x) 是 x 的纯函数；
     π 磁通 x=0.628（阈值 1/U_QQ 的 63% 处）；kagome van Hove x=3.06>1 ⟹ 越过阈值「用坏」；
  D. 叙事精确化：λ_d<0 的读法 = 越过自旋 Stoner 阈值（1−Uχ<0，RPA 发散）= 自旋/电荷序变竞争
     压制配对，不是「配对道自身变排斥」。
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}
UQQ = 1.985


def eps(kx, ky):
    return 2.0 * np.sqrt(np.sin(kx) ** 2 + np.sin(ky) ** 2)


N = 128
ks = 2 * np.pi * np.arange(N) / N
EK = np.zeros((N, N))
for i, kx in enumerate(ks):
    for j, ky in enumerate(ks):
        EK[i, j] = eps(kx, ky)

chi0 = float(np.sum(1.0 / (2.0 * EK[EK > 1e-12])) / (N * N))
R["A_chi0_check"] = {"χ(Q, μ=0) 复现（应≈0.3166）": round(chi0, 4)}


def chi_mu(mu):
    thr = max(abs(mu), 1e-12)   # 排除 Dirac 点浮点残差（ε~1e-16）
    m = EK[np.abs(EK) > thr]
    return float(np.sum(1.0 / (2.0 * m)) / (N * N))


def lam_d(x):
    return 1.5 * UQQ ** 2 * (x / UQQ) / (1.0 - x)   # λ_d = (3/2)U_QQ²χ/(1−U_QQχ)，x=U_QQχ


# ---------- A. λ_d(μ) 曲线 ----------
mus = np.linspace(0.0, 1.8, 19)
rows = []
for mu in mus:
    c = chi_mu(mu)
    x = UQQ * c
    ld = lam_d(x) if x < 1 else None
    rows.append({
        "μ (t)": round(float(mu), 2),
        "χ(Q,μ)": round(float(c), 4),
        "x = U_QQ·χ": round(float(x), 4),
        "λ_d": round(float(ld), 4) if ld is not None else "—（越过阈值）",
    })
R["A_lambda_mu"] = rows

# ---------- B. μ→p 映射（§8.1 口径：磁 BZ，p=0.5·mean(ε≤μ)）⟹ λ_d(p) ----------
def p_doping(mu, M=2000):
    """§8.1 口径：p(μ) = (1/2)·份额(ε≤μ)，ε=2√(cos²kx+cos²ky)，磁 BZ kx∈[0,π)×ky∈[0,2π)。"""
    kx = np.linspace(0.0, np.pi, M, endpoint=False)
    ky = np.linspace(0.0, 2 * np.pi, M, endpoint=False)
    KX, KY = np.meshgrid(kx, ky)
    eps = 2.0 * np.sqrt(np.cos(KX) ** 2 + np.cos(KY) ** 2)
    return 0.5 * np.mean(eps <= mu)


# 半填充 p=0 校准：Dirac 点 ε=0 占比极小，直接令 p(μ)=#{ε≤μ}/N_k²
R["B_mu_p_map"] = [
    {"μ (t)": round(float(mu), 3), "p（每格点，§8.1 口径）": round(p_doping(mu), 5),
     "λ_d": round(float(lam_d(UQQ * chi_mu(mu))), 3) if UQQ * chi_mu(mu) < 1 else None}
    for mu in (0.29, 0.5, 1.0, 1.5, 1.71)
]
R["B_dome_reading"] = {
    "λ_d(p) 单调降": "λ_d 随掺杂单调衰减（χ 杀浅层嵌套对）——过掺杂侧配对核衰减 = 框架版穹顶右侧的压制机制",
    "与 §3.4 交叉点分工": "§3.4 的 S_pair/S_CDW 交叉（μ_c≈0.29t）= 欠掺杂侧（CDW/AFM 竞争压制配对）与配对相空间升起的交叉；本节的 λ_d(p) = 过掺杂侧压制——两者合成框架版穹顶：两侧各一个压制机制",
    "诚实边界": "定性结构（两侧压制）；不产出 Tc(p) 数值（Tc 换算步未收敛，§8.2）",
}

# ---------- C. 借力窗口形式化 ----------
R["C_borrow_window"] = {
    "窗口形式": "x = U_QQ·χ ∈ [0,1)，λ_d = (3/2)x/(1−x) 是 x 的纯函数（U_QQ 只定 x 的尺度）——窗口 = 1−U_QQχ>0 的整个区间，增强在 x→1⁻",
    "π 磁通（半填充）": f"x = U_QQ·χ(Q,0) = {UQQ * chi0:.3f}——在阈值 x_c=1 的 {UQQ * chi0 * 100:.0f}% 处（χ=0.317 vs χ_c=1/U_QQ=0.504 的 63%），λ_d={lam_d(UQQ * chi0):.2f}（甜点即半填充）",
    "kagome van Hove": "x = 3.03·1.01 = 3.06 > 1 ⟹ 越过阈值（1−Uχ<0，RPA 发散）——「离不稳定性太近反而死」（借力直觉原话的定量版）",
    "判读（叙事精确化，⚠️ 修正 §8.3 用词）": "λ_d<0 的机制 = 越过自旋 Stoner 阈值（1−U_QQχ<0 ⟹ RPA 几何级数发散，系统进入自旋/电荷序变区）= 序变竞争压制配对——不是「配对道自身变排斥」。两标度分离骨架不变，用词从『配对道符号翻转（吸引→排斥）』改为『自旋 Stoner 阈值越过 ⟹ 序变竞争』",
}

R["verdict"] = {
    "P4 结论": "① 借力窗口定量 = x∈[0,1) 区间 + λ_d=(3/2)x/(1−x)；π 磁通甜点在 μ=0（x=0.63）；② λ_d(p) 单调降 = 过掺杂侧压制机制（穹顶右侧的框架版）；③ kagome x=3.06 用坏、λ_d<0 读法修正为『序变竞争』",
    "与借力直觉对齐": "直觉的「甜点在 χ 增强最大处（0<Uχ<1）」坐实为 x→1⁻ 增强；但 π 磁通系统 χ 的极大值恰在半填充（掺杂只降不升）——「借力窗口」对 π 磁通 = 半填充本身，掺杂的胜利不在 λ_d（核变弱），在 §3.4 的相空间交叉（CDW 被抑制得更快）",
    "诚实边界": "χ(Q,μ) 用连续色散 k 网格 + 嵌套对对角近似（1.30 口径）；λ_d 定量值只作量级参考（§3.3 三层边界）；λ_d(p) 定性结构可靠、Tc(p) 数值不做",
}
report(R, "exp_sc25_borrow_window")
