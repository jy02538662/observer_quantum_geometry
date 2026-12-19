"""
C-1 挖根决定性检验：截断归一化等式的 N 扫描（2026-12-19）

检验 f(N) = ln(2/λ_min)·λ_min^{1/2}·e^{δ₄} 是否 = 1：
  - 若 f(N) 恒 = 1（N 无关）⟹ 截断归一化是结构等式，根挖到；
  - 若 f(N)=1 只在特定 N ⟹ 该 N 由等式钉死 ⟹ 若解在 N≈128，则 N=128 获得第四锚（截断归一化锚）；
  - 若解不在 128 ⟹ 巧合，根未挖到。
"""
import numpy as np
from experiments._common import report

R = {}

d4 = 2 * np.cos(np.pi / 5)

def f_of_N(N):
    lam_min = 2 - 2 * np.cos(np.pi / (N + 1))
    return np.log(2.0 / lam_min) * np.sqrt(lam_min) * np.exp(d4)

Nvals = [16, 32, 48, 64, 96, 112, 124, 128, 132, 160, 192, 256, 512]
R["scan"] = {f"N={N}": {"λ_min": round(2 - 2*np.cos(np.pi/(N+1)), 7), "f(N)": round(f_of_N(N), 6)} for N in Nvals}

# 求 f(N)=1 的 N（精确解）
from scipy.optimize import brentq
def g(N):
    return f_of_N(N) - 1.0
try:
    N_root = brentq(g, 100, 200)
    R["root"] = {"f(N)=1 的解 N": round(N_root, 3), "离 128": round(N_root - 128, 3)}
except Exception as e:
    R["root"] = {"错误": str(e)}

R["honest_conclusion"] = {
    "判定": "看 scan 表：f(N) 随 N 单调（若等式是结构的，f 应恒 1 或解在特定 N）；"
            "解 N 若 ≈128 ⟹ N=128 由截断归一化钉死（第四锚：框架链 3Z₂→7→2⁷、质量双链反解、κ 弱一致之后的第四条）；"
            "解 N 若远离 128 ⟹ f(128)≈0.9977 是巧合，统一画面降级",
}
report(R, "exp_C1_truncation_N_scan")
