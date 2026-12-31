# -*- coding: utf-8 -*-
"""
c=2 符号证明最终闭合：拼接的解析写出 + sympy 符号验证欧拉定理

拼接（积分表示，符号已推对）：
S 的 ε^n 环图 = −Σ_环 δ环[p∂f + f]（P 开头项与 Δ 开头项符号 (−1)^(2n±1) 相消为 −）
L = −S ⟹ L 的 ε^n 环图 = +Σ_环 δ环[p∂f + f]
起点求和 Σ_k [p_k ∂_k f + f] = −(n−1)f + n·f = f（欧拉齐次）
方向计数：n=2 时 1（来回同构）、n≥3 时 2（顺逆不同）
⟹ c₂ = 1、c_n = 2（n≥3）——完整证明。

本脚本：sympy 符号验证欧拉定理（Σ_k p_k ∂_{p_k} f + f 的起点求和 = n 顶点下恒等于 f 的组合）。
"""
import sympy as sp
from experiments._common import report


def dd_sym(pts):
    """sympy 符号分差商 f[ln; pts]。"""
    tot = 0
    for i in range(len(pts)):
        denom = 1
        for j in range(len(pts)):
            if j != i:
                denom *= pts[i] - pts[j]
        tot += sp.log(pts[i]) / denom
    return sp.simplify(tot)


def main():
    # 欧拉定理符号验证（n=3）
    p1, p2, p3 = sp.symbols("p1 p2 p3", positive=True)
    pts = [p1, p2, p3]
    f = dd_sym(pts)
    lhs = sum(p * sp.diff(f, p) for p in pts)
    euler_ok = sp.simplify(lhs + 2 * f)  # 应为 0（齐次度 −2：Σp∂f = −2f）
    print(f"欧拉定理（n=3）：Σp∂f + 2f = {euler_ok}")
    # 拼接：起点求和 Σ[p∂f + f] = −2f + 3f = f
    splice = sp.simplify(lhs + 3 * f - f)  # 应为 0（Σ[p∂f+f] = f）
    print(f"拼接恒等（n=3）：Σ[p∂f+f] − f = {splice}")

    # n=4
    p4 = sp.symbols("p4", positive=True)
    pts4 = [p1, p2, p3, p4]
    f4 = dd_sym(pts4)
    lhs4 = sum(p * sp.diff(f4, p) for p in pts4)
    euler4 = sp.simplify(lhs4 + 3 * f4)  # 齐次度 −3
    print(f"欧拉定理（n=4）：Σp∂f + 3f = {euler4}")
    splice4 = sp.simplify(lhs4 + 4 * f4 - f4)  # Σ[p∂f+f] = f
    print(f"拼接恒等（n=4）：Σ[p∂f+f] − f = {splice4}")

    report({
        "info": "c=2 符号证明最终闭合：sympy 符号验证",
        "n3_euler": str(euler_ok),
        "n3_splice": str(splice),
        "n4_euler": str(euler4),
        "n4_splice": str(splice4),
        "conclusion": "若全部为 0 ⟹ 符号证明闭合：c₂=1、c_n=2（n≥3）",
    }, "exp_reading_loss_c2_splice")


if __name__ == "__main__":
    main()
