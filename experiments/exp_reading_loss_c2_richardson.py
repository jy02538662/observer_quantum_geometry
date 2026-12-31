# -*- coding: utf-8 -*-
"""
c 精确值收敛检查：c₃/f[ln;p1,p2,p3] 在 ε→0 的极限

用两段 ε 范围 + Richardson 外推，看 c 是否精确收敛到 2。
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


def dd2(p1, p2, p3):
    return (np.log(p1) / ((p1 - p2) * (p1 - p3))
            + np.log(p2) / ((p2 - p1) * (p2 - p3))
            + np.log(p3) / ((p3 - p1) * (p3 - p2)))


def fit_c3(p, delta, eps_max):
    n = 20
    eps_list = np.geomspace(eps_max * 0.3, eps_max, n)
    L_arr = np.array([loss(p, delta, e) for e in eps_list])
    A = np.stack([eps_list**2, eps_list**3, eps_list**4], axis=1)
    c = np.linalg.lstsq(A, L_arr, rcond=None)[0]
    return c[1]


def main():
    p = np.array([0.5, 0.3, 0.2])
    delta = np.zeros((3, 3))
    for i in range(3):
        j = (i + 1) % 3
        delta[i, j] = 1.0
        delta[j, i] = 1.0
    f = dd2(0.5, 0.3, 0.2)

    print(f"  二阶分差商 f = {f:.6f}")
    print(f"  {'ε范围':>14}  {'c₃':>12}  {'c₃/f':>10}")
    scans, c_list, e_list = [], [], []
    for eps_max in [0.02, 0.01, 0.005, 0.002]:
        c3 = fit_c3(p, delta, eps_max)
        c_list.append(c3)
        e_list.append(eps_max)
        scans.append({"eps_max": eps_max, "c3": float(c3), "ratio": float(c3 / f)})
        print(f"  [0.3ε,{eps_max:>6}]  {c3:>12.6f}  {c3/f:>10.6f}")

    # Richardson：假设 c₃(ε) = c₃(0) + a ε²，用两组外推
    if len(c_list) >= 2:
        c01, c02 = c_list[1], c_list[2]  # ε=0.01, 0.005
        e1, e2 = e_list[1], e_list[2]
        c0 = (c01 * e2**2 - c02 * e1**2) / (e2**2 - e1**2)
        print(f"\n  Richardson 外推 c₃(0) = {c0:.6f}，c₃(0)/f = {c0/f:.6f}")
    record({"info": "c 精确值收敛（ε→0 Richardson）", "divided_difference": float(f), "scans": scans, "richardson_c3": float(c0), "richardson_ratio": float(c0 / f)})
    record({"info": "若 c₃/f → 2.000 ⟹ c=2 精确"})
    report(LAST_RUN_RESULTS, "exp_reading_loss_c2_richardson")


if __name__ == "__main__":
    main()
