# -*- coding: utf-8 -*-
"""
分差商塔完整化：ε³ 阶（3-环）是否 = ln 的二阶分差商？

已坐实：ε² 项 = 一阶分差商（2 顶点）、ε⁴ 环图 = 三阶分差商（4 顶点）。
待验：ε³ 项（3 环 δ12δ23δ31）是否 = c·ln[p1,p2,p3]（二阶分差商，3 顶点）？
若成立：L = Σ_n (键序 n-环) × ln 的 (n−1) 阶分差商——分差商塔完整。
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


def divided_diff(p, order):
    """ln 的 order 阶分差商。order=1：f[p_i,p_j]；order=2：f[p_i,p_j,p_k]。"""
    pts = p[: order + 1]
    d = 0.0
    for i in range(len(pts)):
        denom = 1.0
        for j in range(len(pts)):
            if j != i:
                denom *= (pts[i] - pts[j])
        d += np.log(pts[i]) / denom
    return d


def fit_c3(p, delta3):
    """拟合 L(ε) 的 ε³ 系数：L = c2 ε² + c3 ε³ + c4 ε⁴。"""
    eps_list = np.array([0.002, 0.004, 0.006, 0.008, 0.010, 0.014, 0.020])
    L_arr = np.array([loss(p, delta3, e) for e in eps_list])
    A = np.stack([eps_list**2, eps_list**3, eps_list**4], axis=1)
    c = np.linalg.lstsq(A, L_arr, rcond=None)[0]
    return c[1]  # c3


def main():
    # 3 顶点环（1-2, 2-3, 3-1），顶点 p 只用 3 个
    print(f"  {'p 谱':>28}  {'c₃(数值)':>12}  {'二阶分差商':>12}  {'c₃/分差商':>10}")
    ratios = []
    for label, p in [
        ("(0.5,0.3,0.2)", np.array([0.5, 0.3, 0.2])),
        ("(0.45,0.35,0.20)", np.array([0.45, 0.35, 0.20])),
        ("(0.6,0.25,0.15)", np.array([0.6, 0.25, 0.15])),
        ("(0.4,0.35,0.25)", np.array([0.4, 0.35, 0.25])),
    ]:
        delta3 = np.zeros((3, 3))
        for i in range(3):
            j = (i + 1) % 3
            delta3[i, j] = 1.0
            delta3[j, i] = 1.0
        c3 = fit_c3(p, delta3)
        dd = divided_diff(p, 2)  # 二阶分差商（3 顶点）
        r = c3 / dd if abs(dd) > 1e-10 else float("nan")
        ratios.append(r)
        print(f"  {label:>28}  {c3:>12.6f}  {dd:>12.6f}  {r:>10.6f}")

    if ratios:
        print(f"\n  比例均值 = {np.mean(ratios):.6f}，散布 = {np.std(ratios):.2e}")
        print("  若恒定 ⟹ ε³ 环图项 = c·ln[p1,p2,p3]（二阶分差商）——分差商塔完整")
    record({"info": "分差商塔 ε³ 阶：3-环 = ln 二阶分差商？", "ratio_mean": float(np.mean(ratios)), "ratio_std": float(np.std(ratios))})
    report(LAST_RUN_RESULTS, "exp_reading_loss_dd2")


if __name__ == "__main__":
    main()
