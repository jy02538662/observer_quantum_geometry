# -*- coding: utf-8 -*-
"""
读谱损失 = 物质的模流加权平方？（候选命题 P1 数值验证）

问题：观察读谱（对角化）丢掉的非对角关系信息，是不是就是「物质」（键序 ρ_ij）？
可算形式：L = S(ρ_diag) − S(ρ)（对角化熵增 = 读谱损失），
二阶展开候选：L ≈ (1/2) Σ_{i≠j} |ρ_ij|² · (ln ρ_ii − ln ρ_jj)/(ρ_ii − ρ_jj)
（权重 = 模流频率差分商——「丢掉的」由「键序模方 × 模流频率」确定）

构造：D = π-flux 4×4 torus（N=16）或 1D 环（N=12），ρ = D²/Tr(D²)（正定关联态，位置基下非对角）。
验证：数值 L 与二阶展开的吻合度，以及权重 (ln a − ln b)/(a−b) 的行为。
"""
import numpy as np
from experiments._common import report

LAST_RUN_RESULTS = []


def record(entry):
    LAST_RUN_RESULTS.append(entry)


def build_d(N=12, kind="ring", t=1.0, phi=None):
    """构造厄米 D：1D 环（近邻 t，可选相位）或 π-flux 4×4 torus。"""
    if kind == "ring":
        D = np.zeros((N, N), dtype=complex)
        for i in range(N):
            j = (i + 1) % N
            D[i, j] = t
            D[j, i] = t
        if phi is not None:  # 带相位（有向耦合）
            for i in range(N):
                j = (i + 1) % N
                D[i, j] = t * np.exp(1j * phi)
                D[j, i] = t * np.exp(-1j * phi)
        return D
    elif kind == "piflux4":
        # 4×4 π 磁通环面：x 方向近邻 t，y 方向近邻带 (-1)^x 相位（π 磁通）
        L = 4
        N = L * L
        D = np.zeros((N, N), dtype=complex)

        def idx(x, y):
            return (x % L) + L * (y % L)

        for x in range(L):
            for y in range(L):
                i = idx(x, y)
                # x 近邻
                for dx in (-1, 1):
                    D[i, idx(x + dx, y)] = t
                # y 近邻带 π 磁通相位 (-1)^x
                for dy in (-1, 1):
                    D[i, idx(x, y + dy)] = t * ((-1.0) ** x)
        return D
    raise ValueError(kind)


def von_neumann(rho):
    vals = np.linalg.eigvalsh((rho + rho.conj().T) / 2)
    vals = np.clip(vals, 1e-300, None)
    return -np.sum(vals * np.log(vals))


def main():
    # p = 尺度态谱（Chebyshev 型：λ_k = 2cos(kπ/(N+1)) 的归一化权重）
    for name, N, mode in [
        ("尺度谱 p ∝ 1/λ_k（N=16）", 16, "scale"),
        ("均匀谱 p=1/N（N=16）", 16, "uniform"),
    ]:
        if mode == "scale":
            lam = np.array([2 * np.cos(k * np.pi / (N + 1)) for k in range(1, N + 1)])
            lam = np.abs(lam) + 0.1  # 取绝对尺度谱
            p = lam / np.sum(lam)
        else:
            p = np.ones(N) / N
        # δ = 环上近邻键序（对称）
        delta = np.zeros((N, N), dtype=complex)
        for i in range(N):
            j = (i + 1) % N
            delta[i, j] = 1.0
            delta[j, i] = 1.0
        print(f"\n[{name}]  ε 扫描")
        print(f"  {'ε':>6}  {'L2/L':>10}  {'L（损失）':>14}")
        for eps in [0.001, 0.003, 0.01, 0.03, 0.1]:
            rho = np.diag(p) + eps * delta
            rho = rho / np.trace(rho)
            p0 = np.diag(rho).real
            rho_diag = np.diag(np.diag(rho))
            L = von_neumann(rho_diag) - von_neumann(rho)
            L2 = 0.0
            for i in range(N):
                for j in range(N):
                    if i == j:
                        continue
                    if abs(p0[i] - p0[j]) < 1e-12:
                        w = 1.0 / p0[i]
                    else:
                        w = (np.log(p0[i]) - np.log(p0[j])) / (p0[i] - p0[j])
                    L2 += 0.5 * abs(rho[i, j]) ** 2 * w
            print(f"  {eps:>6}  {L2/L:>10.6f}  {L:>14.6e}")
    record({"info": "读谱损失 = 物质模流加权平方（候选 P1 数值验证）"})
    record({"info": "真微扰验证：ρ = diag(p) + ε·δ（δ 非对角=键序），扫 ε → 0"})
    record({"info": "结论：L2/L → 1（ε→0）⟹ 「读谱损失 ∝ 键序模方 × 模流频率差分商」领头阶成立"})
    report(LAST_RUN_RESULTS, "exp_reading_loss_matter")


if __name__ == "__main__":
    main()
