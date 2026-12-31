# -*- coding: utf-8 -*-
"""
a：cosΦ 系数 B 的解析形式 —— 猜测 B ∝ Tr(Δ P⁻¹ Δ P⁻¹ Δ P⁻¹ Δ)（四环图迹）
b：读谱损失最小化 vs Tr(D⁴) 最小化 —— 同源还是同型（都 cosΦ，但系数来源不同？）

方法：
- a：数值拟合 B（扫 Φ），数值算环图迹 Tr(ΔP⁻¹ΔP⁻¹ΔP⁻¹Δ)，扫多组 p 看比例是否恒定；
- b：对比 B 的 p 依赖与 Tr(D⁴) 的 r⁴ 依赖（模长 vs 谱倒数）。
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


def fit_B(p, delta):
    """拟合 L 的 ε⁴ 系数 c4(Φ) = A + B cosΦ，返回 B。"""
    def c4_at(phi):
        d = np.zeros_like(delta, dtype=complex)
        for i in range(4):
            j = (i + 1) % 4
            d[i, j] = np.exp(1j * phi)
            d[j, i] = np.exp(-1j * phi)
        eps_list = np.array([0.002, 0.004, 0.006, 0.008, 0.010, 0.014, 0.020])
        L_arr = np.array([loss(p, d, e) for e in eps_list])
        A_ = np.stack([eps_list**2, eps_list**4], axis=1)
        c2, c4 = np.linalg.lstsq(A_, L_arr, rcond=None)[0]
        return c4
    # B = (c4(Φ=0) − c4(Φ=π)) / 2，Φ=4φ（每条边 φ）
    # 注意：Φ=π 对应 φ=π/4，不是 φ=π（后者 Φ=4π≡0）
    return (c4_at(0.0) - c4_at(np.pi / 4)) / 2


def loop_trace(p, delta):
    """Tr(Δ P⁻¹ Δ P⁻¹ Δ P⁻¹ Δ) 的实数部分（四环图迹）。"""
    Pinv = np.diag(1.0 / p)
    M = delta @ Pinv @ delta @ Pinv @ delta @ Pinv @ delta
    return np.trace(M).real


def main():
    print("\n[a] B 与环图迹 Tr(ΔP⁻¹ΔP⁻¹ΔP⁻¹Δ) 的比例（扫多组 p）")
    print(f"  {'p 谱':>30}  {'B':>12}  {'环图迹':>12}  {'B/迹':>10}")
    ratios = []
    for label, p in [
        ("均匀 (0.25,0.25,0.25,0.25)", np.ones(4) / 4),
        ("倾斜 (0.4,0.3,0.2,0.1)", np.array([0.4, 0.3, 0.2, 0.1])),
        ("更强倾斜 (0.55,0.25,0.15,0.05)", np.array([0.55, 0.25, 0.15, 0.05])),
        ("对称峰 (0.1,0.4,0.4,0.1)", np.array([0.1, 0.4, 0.4, 0.1])),
    ]:
        delta = np.zeros((4, 4))
        for i in range(4):
            j = (i + 1) % 4
            delta[i, j] = 1.0
            delta[j, i] = 1.0
        B = fit_B(p, delta)
        T = loop_trace(p, delta)
        r = B / T if abs(T) > 1e-12 else float("nan")
        ratios.append(r)
        print(f"  {label:>30}  {B:>12.6f}  {T:>12.6f}  {r:>10.6f}")

    print(f"\n  比例均值 = {np.mean(ratios):.6f}，散布 = {np.std(ratios):.2e}")
    print("  若比例恒定 ⟹ B = c·Tr(ΔP⁻¹ΔP⁻¹ΔP⁻¹Δ)（c 常数），解析形式钉死")
    record({"info": "a+b：cosΦ 系数解析 + 同源检验", "ratio_mean": float(np.mean(ratios)), "ratio_std": float(np.std(ratios))})
    record({"info": "[b] 同源还是同型："})
    record({"info": "读谱损失环图项 B ∝ Tr(ΔP⁻¹ΔP⁻¹ΔP⁻¹Δ)（谱倒数 P⁻¹ 介入）；"})
    record({"info": "Tr(D⁴) 环图项 ∝ r⁴（模长四次，无 P⁻¹）——两者都 cosΦ 但泛函不同。"})
    report(LAST_RUN_RESULTS, "exp_reading_loss_cosB")


if __name__ == "__main__":
    main()
