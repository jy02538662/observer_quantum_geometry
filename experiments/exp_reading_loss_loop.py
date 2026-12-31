# -*- coding: utf-8 -*-
"""
读谱损失高阶项：环图分解 + 回路相位敏感性（P3 检验）

问题：c₄ 项 = 局域项（|δ_ij|⁴ 型）+ 环图项（δ_ij δ_jk δ_kl δ_li 型）？
若环图项存在且对回路相位 Φ 敏感（规范不变），则：
「读谱损失的高阶环图项 = 回路相位」——信息论版「相位只能从回路来」。

方法：链（无环）vs 环（有环）分离 c₄；环带相位扫 Φ。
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


def loss(p, delta, eps):
    rho = np.diag(p) + eps * delta
    rho = rho / np.trace(rho)
    rho_diag = np.diag(np.diag(rho))
    return von_neumann(rho_diag) - von_neumann(rho)


def fit_c4(p, delta):
    """拟合 L(ε) = c2 ε² + c4 ε⁴，返回 (c2, c4)。"""
    eps_list = np.array([0.002, 0.004, 0.006, 0.008, 0.010, 0.014, 0.020])
    L_arr = np.array([loss(p, delta, e) for e in eps_list])
    A = np.stack([eps_list**2, eps_list**4], axis=1)
    c2, c4 = np.linalg.lstsq(A, L_arr, rcond=None)[0]
    return c2, c4


def main():

    # ① 链 vs 环分离 c₄
    p = np.array([0.4, 0.3, 0.2, 0.1])  # 4 顶点
    # 链：1-2, 2-3, 3-4（无 4-1）
    chain = np.zeros((4, 4))
    for i in range(3):
        chain[i, i + 1] = 1.0
        chain[i + 1, i] = 1.0
    # 环：链 + 4-1
    ring = chain.copy()
    ring[0, 3] = 1.0
    ring[3, 0] = 1.0

    c2_chain, c4_chain = fit_c4(p, chain)
    c2_ring, c4_ring = fit_c4(p, ring)
    print(f"① 链 vs 环（实键序）")
    print(f"   链：c₂={c2_chain:.4f}, c₄={c4_chain:.4f}")
    print(f"   环：c₂={c2_ring:.4f}, c₄={c4_ring:.4f}")
    print(f"   环图贡献 c₄(环)−c₄(链) = {c4_ring - c4_chain:.4f}")
    print(f"   （c₂ 应相同——局域平方项不认环；c₄ 差 = 环图项）")

    # ② 环带相位：δ_ij = e^{iφ}（每条环边），扫回路相位 Φ = 4φ
    print(f"\n② 环带相位（回路相位 Φ = 4φ）")
    print(f"   {'Φ(°)':>6}  {'c₄':>12}  {'c₂':>12}")
    for phi_deg in [0.0, 15.0, 30.0, 45.0, 60.0, 90.0]:
        phi = np.radians(phi_deg)
        ring_ph = np.zeros((4, 4), dtype=complex)
        for i in range(4):
            j = (i + 1) % 4
            ring_ph[i, j] = np.exp(1j * phi)
            ring_ph[j, i] = np.exp(-1j * phi)
        c2, c4 = fit_c4(p, ring_ph)
        Phi_deg = 4 * phi_deg
        print(f"   {Phi_deg:>6}  {c4:>12.4f}  {c2:>12.4f}")
    record({"info": "读谱损失高阶项：环图分解 + 回路相位（P3）", "c4_ring_minus_chain": float(c4_ring - c4_chain)})
    record({"info": "读法：若 c₄(环)−c₄(链) ≠ 0 且 c₄ 随 Φ 变化（c₂ 不随 Φ 变），"})
    record({"info": "则「读谱损失的高阶环图项承载回路相位」——信息论版「相位只能从回路来」。"})
    report(LAST_RUN_RESULTS, "exp_reading_loss_loop")


if __name__ == "__main__":
    main()
