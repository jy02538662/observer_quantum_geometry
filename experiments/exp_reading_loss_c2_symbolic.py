# -*- coding: utf-8 -*-
"""
c=2 符号证明（3-环）：手推积分公式 + sympy 验证

∫₀^∞ 1/((a+s)(b+s)) ds = −(ln a − ln b)/(a−b)（a≠b）
∫₀^∞ p1/((p1+s)(p2+s)(p3+s)) ds = −[A ln p1 + B ln p2 + C ln p3]，
A = p1/((p2−p1)(p3−p1))、B = p1/((p1−p2)(p3−p2))、C = p1/((p1−p3)(p2−p3))。
环图系数 = 6 方向 × [I1 + I2]，验证是否 = c × f[ln;p1,p2,p3]，c 是否 = 2。
"""
import sympy as sp
from experiments._common import report

LAST_RUN_RESULTS = []


def record(entry):
    LAST_RUN_RESULTS.append(entry)


def one_dir(p1, p2, p3):
    """环 1→2→3→1 的积分贡献（I1 + I2）。"""
    # I1 = ∫ p1/((p1+s)(p2+s)(p3+s)) ds = −(A ln p1 + B ln p2 + C ln p3)
    A = p1 / ((p2 - p1) * (p3 - p1))
    B = p1 / ((p1 - p2) * (p3 - p2))
    C = p1 / ((p1 - p3) * (p2 - p3))
    I1 = -(A * sp.log(p1) + B * sp.log(p2) + C * sp.log(p3))
    # I2 = ∫ 1/((p1+s)(p2+s)(p3+s)) ds = −f[ln; p1,p2,p3]（三分母，修正）
    I2 = -dd2(p1, p2, p3)
    return sp.simplify(I1 + I2)


def dd2(p1, p2, p3):
    """ln 二阶分差商 f[ln; p1,p2,p3]。"""
    tot = (sp.log(p1) / ((p1 - p2) * (p1 - p3))
           + sp.log(p2) / ((p2 - p1) * (p2 - p3))
           + sp.log(p3) / ((p3 - p1) * (p3 - p2)))
    return sp.simplify(tot)


def main():
    p1, p2, p3 = sp.symbols("p1 p2 p3", positive=True)

    od = one_dir(p1, p2, p3)
    total = 6 * od  # 2 方向 × 3 起点
    f = dd2(p1, p2, p3)
    ratio = sp.simplify(total / f)

    print(f"单方向积分 = {od}")
    print(f"二阶分差商 = {f}")
    print(f"总系数（6 方向）/ 分差商 = {ratio}")

    # 数值交叉验证：p=(0.5,0.3,0.2) 处，c₃ 数值 = −9.934640
    vals = {p1: 0.5, p2: 0.3, p3: 0.2}
    num_total = float(total.subs(vals))
    num_f = float(f.subs(vals))
    print(f"\n数值交叉（p=0.5,0.3,0.2）：总系数 = {num_total:.6f}，分差商 = {num_f:.6f}，比值 = {num_total/num_f:.6f}")
    print(f"数值脚本 c₃ = −9.934640（对照）")
    record({"info": "c=2 符号证明（3-环，手推积分 + sympy 化简）", "symbolic_ratio": str(ratio), "numeric_ratio": float(num_total / num_f)})
    record({"info": "若 ratio = 2（符号）⟹ c=2 证明完成"})
    report(LAST_RUN_RESULTS, "exp_reading_loss_c2_symbolic")


if __name__ == "__main__":
    main()
