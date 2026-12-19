"""
C-1 通量模型诊断：裸谱 ε_min 的尺寸依赖（2026-12-19）
分清「能隙通量依赖」是有限尺寸伪影（Dirac 点是否在动量网格）还是真信号。
"""
import numpy as np
from experiments._common import report

R = {}

def idx(x, y, L):
    return (x % L) * L + (y % L)

def flux_D(phase, L):
    w = np.exp(1j * phase)
    n = L * L
    D = np.zeros((n, n), dtype=complex)
    for x in range(L):
        for y in range(L):
            i = idx(x, y, L)
            D[i, idx(x + 1, y, L)] = 1.0; D[idx(x + 1, y, L), i] = 1.0
            D[i, idx(x, y + 1, L)] = w ** x; D[idx(x, y + 1, L), i] = w ** (-x)
    return D

rows = {}
for L in [6, 8, 10, 12]:
    r = {}
    for name, phase in [("0", 0.0), ("π", np.pi), ("2π/3", 2 * np.pi / 3)]:
        D = flux_D(phase, L)
        ev = np.linalg.eigvalsh((D + D.conj().T) / 2).real
        r[name] = round(float(min(abs(ev))), 4)
    rows[f"L={L}"] = r

R["bare_eps_min"] = rows
R["read"] = "ε_min（裸 D 最小|本征值|）：0 通量 Dirac 点 k=(0,0) 恒在网格 ⟹ ε_min=0 恒成立；" \
            "π 通量 Dirac 点 (±π/2,±π/2) 在 x 动量 πn/3 网格上不存在（L=6 的 n 整数）⟹ ε_min>0 是有限尺寸伪影，L 增大应下降；" \
            "2π/3 通量 Dirac 点位置待看。若 L→∞ 三个 ε_min 都 →0 ⟹ 能隙全 →m ⟹ 「代=通量」判负确认"
report(R, "exp_C1_flux_diagnostic")
