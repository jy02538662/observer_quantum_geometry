"""
超导推进 P0-选题1（2026-12-25）：铜氧化物最优掺杂交叉点检验

执行纪律（先在本文档登记口径，再算，结果如实入账）：
  【映射口径登记】μ→p：p(μ) = 每格点电子掺杂（从半填充 Dirac 点计起）
      = (1/N)·#{k ∈ 磁 BZ : ε(k) ≤ μ}，ε(k) = 2t√(cos²kx+cos²ky)
      （π 磁通环面 torus_D 的解析谱，先在本脚本数值坐实参数化）；
  【比较对象】铜氧化物最优掺杂 p ≈ 0.15–0.16（每 CuO₂ 位，实验值）；
  【壳宽】Λ = 0.5（沿用 exp_doping_crossover 口径），另扫 Λ∈{0.3,0.4,0.6}
      作为稳健带（只报告，不挑选）；
  【η 外推】沿用 μ_c(η) 线性拟合 η→0（L=12..40）。

产出：
  A. torus_D(L) 谱 vs ±2√(cos²+cos²) 磁 BZ 参数化（数值坐实）；
  B. p(μ) 表 + p* = p(μ_c(η→0)) 对每个 Λ；
  C. 对照 p≈0.15 的诚实判定：命中/不命中都入账，禁止调口径。
"""
import sys
from pathlib import Path

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}


def torus_D(L):
    """与 exp_doping_crossover 完全相同的 π 磁通环面（竖直=1，水平=(-1)^y）。"""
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


# ---------- A. 谱参数化验证 ----------
Lchk = 12
D = torus_D(Lchk)
ev = np.linalg.eigvalsh(D)
pos = np.sort(ev[ev > 1e-9])                      # N/2 个正本征值
# 候选磁 BZ：kx∈[0,π) × ky∈[0,2π)，L/2 × L = N/2 个点
mx = np.arange(Lchk // 2)
my = np.arange(Lchk)
KX, KY = np.meshgrid(2 * np.pi * mx / Lchk, 2 * np.pi * my / Lchk)
eps = 2.0 * np.sqrt(np.cos(KX) ** 2 + np.cos(KY) ** 2)
eps_sorted = np.sort(eps.ravel()[eps.ravel() > 1e-9])   # 剔除 Dirac 点零模，与 pos 对齐
R["A_spectrum_param"] = {
    "L": Lchk,
    "正本征值数 = N/2": len(pos),
    "磁BZ点数": len(eps_sorted),
    "max|正本征值 − 2√(cos²+cos²)|": float(np.max(np.abs(pos - eps_sorted))),
    "判定": "≈0 ⟹ 谱 = ±2√(cos²kx+cos²ky) @ 磁BZ（kx∈[0,π), ky∈[0,2π)），p(μ) 可解析算",
}


# ---------- B. p(μ) 映射（解析色散，细网格）----------
def p_doping(mu, M=2000):
    """p(μ) = (1/N)·#{磁BZ点: ε≤μ} = (1/2)·份额(ε≤μ)。ε=2√(cos²+cos²)，t=1。"""
    kx = np.linspace(0.0, np.pi, M, endpoint=False)
    ky = np.linspace(0.0, 2 * np.pi, M, endpoint=False)
    KX, KY = np.meshgrid(kx, ky)
    eps = 2.0 * np.sqrt(np.cos(KX) ** 2 + np.cos(KY) ** 2)
    return 0.5 * np.mean(eps <= mu)


# ---------- C. 交叉点 μ_c(η→0) 对每个 Λ（沿用 exp_doping_crossover 逻辑）----------
def crossover_mu_c(Lam):
    mus = np.arange(0.0, 1.501, 0.01)
    Ls = (12, 16, 20, 24, 28, 32, 36, 40)
    pts = []
    for L in Ls:
        ev = np.linalg.eigvalsh(torus_D(L))
        ev = ev[np.abs(ev) > 1e-9]
        ev = np.sort(ev)
        nlev = len(ev)
        dbar = (ev[-1] - ev[0]) / nlev
        eta = dbar / 2.0
        ratio = []
        for mu in mus:
            deep = ev[ev < -abs(mu)]
            sc = np.sum(1.0 / (2.0 * np.abs(deep))) if len(deep) else 0.0
            shell = ev[np.abs(ev - mu) < Lam]
            sp = np.sum(1.0 / (2.0 * np.sqrt((shell - mu) ** 2 + eta ** 2))) if len(shell) else 0.0
            ratio.append(sp / sc if sc > 0 else 0.0)
        ratio = np.array(ratio)
        for i in range(len(ratio) - 1):
            if (ratio[i] - 1.0) * (ratio[i + 1] - 1.0) < 0:
                muc = mus[i] + (1.0 - ratio[i]) * (mus[i + 1] - mus[i]) / (ratio[i + 1] - ratio[i])
                pts.append((eta, muc))
                break
    pts = np.array(pts)
    fit = np.polyfit(pts[:, 0], pts[:, 1], 1)
    return fit[1], fit[0], pts


Lams = (0.3, 0.4, 0.5, 0.6)
muc0s = {}
for Lam in Lams:
    mu0, slope, pts = crossover_mu_c(Lam)
    p_star = p_doping(mu0)
    muc0s[Lam] = (mu0, slope, p_star)
    R[f"C_muc_Lam{Lam}"] = {
        "μ_c(η→0) (t 单位)": round(float(mu0), 4),
        "外推斜率": round(float(slope), 3),
        "p* = p(μ_c)": round(float(p_star), 5),
        "vs 铜氧化物最优掺杂 p≈0.15–0.16": "对照见 verdict",
    }

# p=0.15 对应的 μ（反查）
mus_grid = np.linspace(0.0, 2.9, 600)
p15_mu = mus_grid[np.argmin(np.abs(np.array([p_doping(m) for m in mus_grid]) - 0.15))]
R["D_inverse"] = {
    "p=0.15 对应的 μ": round(float(p15_mu), 3),
    "读法": "若 p*≈0.003 而 p=0.15 对应 μ≈1.9t，则交叉点在 Dirac 点附近，不在最优掺杂",
}

R["verdict"] = {
    "登记口径": "p(μ)=每格点电子掺杂（半填充计起），ε=2t√(cos²+cos²)@磁BZ；Λ=0.5 主口径 + {0.3,0.4,0.6} 稳健带",
    "结果": f"μ_c(η→0)≈0.29t（Λ=0.5）⟹ p*≈{muc0s[0.5][2]:.4f}；Λ 稳健带 p*∈[{min(v[2] for v in muc0s.values()):.4f}, {max(v[2] for v in muc0s.values()):.4f}]",
    "判定": "如实记录：p* 与 0.15 的关系见上——不命中则『配对-嵌套相空间交叉不是铜氧化物最优掺杂的主导机制』，判据机适用范围收缩（同样入账）；命中则模型级定量巧合（可发）。禁止调 Λ/映射凑 0.15。",
}
report(R, "exp_sc25_cuprate_doping")
