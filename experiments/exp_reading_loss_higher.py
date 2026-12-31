# -*- coding: utf-8 -*-
"""
读谱损失的高阶项 = 键序自相互作用（环图）？（候选 P2 数值检验）

P1 坐实：L = S(ρ_diag) − S(ρ) 的 ε² 项 = ½Σ|δ_ij|² w_ij（w = 模流频率 × 谱匹配核）。
P2 待检：ε⁴ 项是否 = 键序的环图项（δ_ij δ_jk δ_ki 闭合环）？
方法：数值拟合 L(ε) = c₂ε² + c₄ε⁴ + ...，对比环图组合量的系数。
"""
import numpy as np
from experiments._common import report

LAST_RUN_RESULTS = []


def record(entry):
    LAST_RUN_RESULTS.append(entry)


def von_neumann(rho):
    vals = np.linalg.eigvalsh((rho + rho.conj().T) / 2)
    vals = np.clip(vals, 1e-300, None)
    return -np.sum(vals * np.log(vals))


def main():
    N = 4
    p = np.array([0.4, 0.3, 0.2, 0.1])  # 对角权重
    # δ = 环上键序（近邻）
    delta = np.zeros((N, N))
    for i in range(N):
        j = (i + 1) % N
        delta[i, j] = 1.0
        delta[j, i] = 1.0

    # 扫 ε，收集 L(ε)
    eps_list = np.array([0.002, 0.004, 0.006, 0.008, 0.010, 0.014, 0.02])
    L_list = []
    for eps in eps_list:
        rho = np.diag(p) + eps * delta
        rho = rho / np.trace(rho)
        rho_diag = np.diag(np.diag(rho))
        L_list.append(von_neumann(rho_diag) - von_neumann(rho))
    L_arr = np.array(L_list)

    # 多项式拟合 L = c2 ε² + c4 ε⁴ + c6 ε⁶
    A = np.stack([eps_list**2, eps_list**4, eps_list**6], axis=1)
    c = np.linalg.lstsq(A, L_arr, rcond=None)[0]
    print(f"拟合系数：c₂={c[0]:.6e}, c₄={c[1]:.6e}, c₆={c[2]:.6e}")

    # 环图组合量：环上 4 键序闭合 δ12 δ23 δ34 δ41
    ring4 = delta[0, 1] * delta[1, 2] * delta[2, 3] * delta[3, 0]  # 单环
    # ε⁴ 阶的环图项应该 ∝ ring4（每个环出现一次）——4 顶点环数=1
    print(f"环图组合 δ12δ23δ34δ41 = {ring4:.6f}")

    # 对比：c₄ 与环图的比值（看是否同源）
    # 也检查「四键序两两配对」项 Σ|δ_ij|⁴
    delta4 = np.sum(delta**4)  # = Σ|δ_ij|⁴
    print(f"Σ|δ_ij|⁴ = {delta4:.6f}")

    # 残差检查：L − c2ε² − c4ε⁴ 的 ε⁶ 量级
    resid = L_arr - A @ c
    print(f"拟合残差范数 = {np.linalg.norm(resid):.3e}（应为 ε⁸ 量级）")
    record({"info": "读谱损失高阶项 = 键序环图？（P2 检验）", "c2": float(c[0]), "c4": float(c[1]), "c6": float(c[2]), "ring4": float(ring4), "delta4": float(delta4), "residual_norm": float(np.linalg.norm(resid))})
    record({"info": "读法：若 c₄ 与「环图项」同构（符号为负 = 交错级数），则高阶 = 键序环图自相互作用"})
    record({"info": "即「读谱损失的全级数 = 键序的环展开」——损失 = 物质的圈图有效作用量。"})
    report(LAST_RUN_RESULTS, "exp_reading_loss_higher")


if __name__ == "__main__":
    main()
