# -*- coding: utf-8 -*-
"""
a 收尾：B 的解析形式 = ln 的三阶分差商（四顶点）？

结构猜测：二阶权重 w_ij = (ln p_i − ln p_j)/(p_i − p_j) = ln 的一阶分差商 f[p_i,p_j]；
环图项 B 应该 = c × ln 的三阶分差商 f[p1,p2,p3,p4]（四顶点环）。
分差商：f[x0..xn] = Σ_i f(x_i) / Π_{j≠i} (x_i − x_j)。

验证：数值 B vs 三阶分差商，扫多组非简并 p，看比例是否恒定。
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


def fit_B(p):
    def c4_at(phi):
        d = np.zeros((4, 4), dtype=complex)
        for i in range(4):
            j = (i + 1) % 4
            d[i, j] = np.exp(1j * phi)
            d[j, i] = np.exp(-1j * phi)
        eps_list = np.array([0.002, 0.004, 0.006, 0.008, 0.010, 0.014, 0.020])
        L_arr = np.array([loss(p, d, e) for e in eps_list])
        A_ = np.stack([eps_list**2, eps_list**4], axis=1)
        c2, c4 = np.linalg.lstsq(A_, L_arr, rcond=None)[0]
        return c4
    return (c4_at(0.0) - c4_at(np.pi / 4)) / 2  # Φ=0 vs Φ=π（φ=π/4）


def divided_diff_3(p):
    """ln 的三阶分差商 f[p1,p2,p3,p4] = Σ_i ln(p_i)/Π_{j≠i}(p_i−p_j)。"""
    d = 0.0
    for i in range(4):
        denom = 1.0
        for j in range(4):
            if j != i:
                denom *= (p[i] - p[j])
        d += np.log(p[i]) / denom
    return d


def main():
    print(f"  {'p 谱':>30}  {'B':>12}  {'三阶分差商':>12}  {'B/分差商':>10}")
    ratios = []
    for label, p in [
        ("倾斜 (0.4,0.3,0.2,0.1)", np.array([0.4, 0.3, 0.2, 0.1])),
        ("更强倾斜 (0.55,0.25,0.15,0.05)", np.array([0.55, 0.25, 0.15, 0.05])),
        ("对称峰 (0.1,0.4,0.4,0.1) [简并]", np.array([0.1, 0.4, 0.4, 0.1])),
        ("微倾斜 (0.28,0.26,0.24,0.22)", np.array([0.28, 0.26, 0.24, 0.22])),
        ("随机 (0.37,0.29,0.21,0.13)", np.array([0.37, 0.29, 0.21, 0.13])),
    ]:
        if np.min(np.abs(np.diff(np.sort(p)))) < 1e-8:
            print(f"  {label:>30}  跳过（简并）")
            continue
        B = fit_B(p)
        dd = divided_diff_3(p)
        r = B / dd
        ratios.append(r)
        print(f"  {label:>30}  {B:>12.6f}  {dd:>12.6f}  {r:>10.6f}")

    if ratios:
        print(f"\n  比例均值 = {np.mean(ratios):.6f}，散布 = {np.std(ratios):.2e}")
        print("  若比例恒定 ⟹ B = c·f[p1,p2,p3,p4]（ln 三阶分差商），解析式钉死")
    record({"info": "a 收尾：B = c × ln 三阶分差商？", "ratio_mean": float(np.mean(ratios)), "ratio_std": float(np.std(ratios))})
    report(LAST_RUN_RESULTS, "exp_reading_loss_dd3")


if __name__ == "__main__":
    main()
