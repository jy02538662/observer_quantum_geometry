"""
超导推进 主线A（2026-12-25）：钉 U=φ 的 O(1) 系数——精确计数 + 独立交叉检验

U=φ 链条（非微扰框架 §五 / exp_C1_U_first_principles）：
  公设「一次」→ 双占据 = 同点两次区分 = 违反一次 → 代价 = 模式容量 E=δ₄=φ
  → U = E = φ，U/W = φ/(4√2) = 0.286。
待钉：系数 φ / φ/2 / 2φ。

本脚本三部分：
  A. 精确恒等式（互补守恒律 4m²+E=2、m·E=1/2、β=−φ−½ln6、e^β=e^{−φ}/√6、
     SU(2)₃ 量子维度 [2]₃=[3]₃=φ、黄金比 φ²=φ+1）——把系数 1 的代数底座坐实；
  B. 排除逻辑（φ/2、2φ 各自与哪条坐实冲突）——文档级；
  C. 独立交叉检验：键序侧 U_QQ=−1/λ_Q（K=键序刚度最负本征值，L=8/12/16/20 热力学趋势）
     vs φ=1.618——U_QQ 与 U=φ 是「两个不同的 U」（理论整体评估 §5.1 口径），若热力学
     值收敛 φ 附近，是独立数值交叉（结构同源候选）；若收敛别处，如实记录为两个量。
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
phi = (1 + np.sqrt(5)) / 2

# ---------- A. 精确恒等式 ----------
N4 = 4
delta4 = 2 * np.cos(np.pi / (N4 + 1))          # δ₄ = 2cos(π/5)
m = np.sqrt((2 - delta4) / 4)                  # 质量 = 能隙/2
E = delta4
R["A_identities"] = {
    "δ₄ = 2cos(π/5)": float(delta4),
    "δ₄ = φ（误差）": float(abs(delta4 - phi)),
    "m = √((2−δ₄)/4)": float(m),
    "m = φ⁻¹/2（误差）": float(abs(m - 0.5 / phi)),
    "E = δ₄ = φ": float(E),
    "互补守恒律 4m²+E = 2（误差）": float(abs(4 * m * m + E - 2)),
    "m·E = 1/2（误差）": float(abs(m * E - 0.5)),
    "β = −φ − ½ln6": float(-phi - 0.5 * np.log(6)),
    "e^β = e^{−φ}/√6（误差）": float(abs(np.exp(-phi - 0.5 * np.log(6)) - np.exp(-phi) / np.sqrt(6))),
    "[2]₃ = sin(2π/5)/sin(π/5) = φ（误差）": float(abs(np.sin(2 * np.pi / 5) / np.sin(np.pi / 5) - phi)),
    "[3]₃ = sin(3π/5)/sin(π/5) = φ（误差）": float(abs(np.sin(3 * np.pi / 5) / np.sin(np.pi / 5) - phi)),
    "φ² = φ+1（误差）": float(abs(phi * phi - phi - 1)),
}

# ---------- B. 排除逻辑（φ/2 与 2φ） ----------
R["B_exclusion"] = {
    "φ/2（每次区分 φ/2）排除理由": "Hubbard U 的定义口径 = 每个双占据格点的总能量代价（对，非每费米子）——φ/2 是「每费米子」口径，与 Hubbard U 不是同一个量；且单占据免费（U=0）意味着第一次区分无代价，则「每次 φ/2」的自洽版本应给单占据 φ/2≠0，与手征子格分离 U=0 坐实冲突",
    "2φ（两个单位各 φ）排除理由": "双占据的违反事件是「同点被区分了两次」这一件事——超出「一次」的只有第二次区分；2φ 对两次区分各收 φ，等于把第一次区分也收费，与单占据免费（U=0）矛盾",
    "系数 1 的自洽性": "第二次区分消耗一个模式容量 = δ₄ = φ ⟹ U = φ（每对总代价）。三条独立支柱：互补守恒律 E=φ、三代谱 β=−φ（指数精确 −φ）、m·E=1/2 恒等式",
}

# ---------- C. U_QQ 热力学趋势（键序侧独立交叉） ----------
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


def UQQ_of_L(L):
    N = L * L
    D = torus_D(L)
    evD, U = np.linalg.eigh(D)
    occ = evD < -1e-9
    unocc = evD > 1e-9
    bonds = []
    for y in range(L):
        for x in range(L):
            p = (y % L) * L + (x % L)
            bonds.append((p, (y % L) * L + (x + 1) % L))
            bonds.append((p, ((y + 1) % L) * L + (x % L)))
    nb = len(bonds)
    nc = int(occ.sum()) * int(unocc.sum())
    M = np.zeros((nb, nc))
    for bi, (i_, j_) in enumerate(bonds):
        M[bi] = (np.outer(U[i_, occ], U[j_, unocc]) + np.outer(U[j_, occ], U[i_, unocc])).ravel()
    den = (evD[occ][:, None] - evD[unocc][None, :]).ravel()
    # K = 2·M·diag(1/den)·Mᵀ（den<0）
    K = 2.0 * ((M / den[None, :]) @ M.T)
    lamQ = np.linalg.eigvalsh(K)[0]
    return -1.0 / lamQ


Ls = (8, 12, 16, 20)
uqq = {}
for L in Ls:
    uqq[L] = UQQ_of_L(L)
    R[f"C_UQQ_L{L}"] = {"U_QQ = −1/λ_Q": round(float(uqq[L]), 4),
                        "vs φ=1.618": f"{(uqq[L] / phi - 1) * 100:+.2f}%"}
# 1/L 线性外推（先看趋势，不硬拟合）
inv = np.array([1.0 / L for L in Ls])
vals = np.array([uqq[L] for L in Ls])
fit = np.polyfit(inv, vals, 1)
R["C_extrap"] = {
    "U_QQ(L) 趋势": {f"L={L}": round(float(uqq[L]), 4) for L in Ls},
    "1/L 线性外推截距": round(float(fit[1]), 4),
    "φ =": round(float(phi), 4),
    "外推值 vs φ": f"{(fit[1] / phi - 1) * 100:+.2f}%",
    "读法": "外推只作趋势参考（键序刚度 K 的 L 收敛慢，非强外推）；U_QQ 与 U=φ 是「两个不同的 U」（理论整体评估口径），若收敛 φ 附近 = 独立数值交叉（结构同源候选，需再立结构等式才能升级）；否则如实记录为两个量",
}

R["verdict"] = {
    "钉系数结论": "U = φ，系数 1。φ/2 被 Hubbard 每对口径 + 单占据免费排除；2φ 被「违反事件 = 第二次区分一件事」排除；系数 1 的三条支柱：互补守恒律 E=φ、三代谱 β=−φ（轻子谱 0.3–0.4% 命中坐实指数精确为 −φ）、m·E=1/2 恒等式",
    "升级判定": "「同点两次区分代价 = 模式容量 φ」仍是【结构论证】（识别：代价=容量），不是纯代数推导——本脚本把系数钉在 1（排除另两个），但『代价=容量』这步本身仍是一环识别。三档：恒等式/β=−φ【坐实】；U=φ 系数 1【第一性候选→系数已钉，仅剩『代价=容量』识别环】",
}
report(R, "exp_sc25_U_phi_pin")
