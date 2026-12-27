"""
两圈落日图（setting sun）正确计算——解析角度积分版（2026-12-26）

上一版空间积分在 k=q、θ=π（反向）处 K=0 出数值奇点（Inf）。该奇点是平方根型
（可积），用变量代换 K dK = −kq sinθ dθ 解析消掉：

  角度积分 A(k,q) = ∫₀^π sinθ dθ /(K(k+q+K))，K=√(k²+q²+2kq cosθ)
                 = (1/(kq)) ln[(k+q)/max(k,q)]     （解析，无奇点）

  空间积分 I_spatial = ∫₀^Λ dk ∫₀^Λ dq ln[(k+q)/max(k,q)] = (2ln2−1)Λ²  （解析）

  完整落日图 I = I_spatial/(32π⁴) = (2ln2−1)Λ²/(32π⁴) ⟹ Λ²（跟一圈同阶）。

本脚本：① sympy 验证角度积分解析式；② 数值验证空间积分 = (2ln2−1)Λ²；③ 报系数。
"""
import numpy as np
import sympy as sp
from experiments._common import report

R = {}

# ============================================================
# 步骤 1：sympy 验证角度积分解析式（变量代换 K dK = −kq sinθ dθ）
# ============================================================
# ∫₀^π sinθ dθ/(K(k+q+K))，K²=k²+q²+2kq cosθ
# K dK = −kq sinθ dθ ⟹ sinθ dθ = −K dK/(kq)
# θ:0→π ⟹ K:k+q→|k−q|
# ∫ = (1/(kq)) ∫_{|k−q|}^{k+q} dK/(k+q+K) = (1/(kq)) ln[(k+q+K)]_{|k−q|}^{k+q}
#   = (1/(kq)) ln[2(k+q)/(k+q+|k−q|)]
k, q = sp.symbols("k q", positive=True)
# 直接对 θ 积分验证（sympy 做定积分）
theta = sp.symbols("theta", real=True)
K_expr = sp.sqrt(k**2 + q**2 + 2 * k * q * sp.cos(theta))
integrand = sp.sin(theta) / (K_expr * (k + q + K_expr))
# sympy 定积分可能做不动，用变量代换后的解析式 + 数值点对照
A_analytic = (1 / (k * q)) * sp.log((k + q) / sp.Max(k, q))
# 数值点对照（k=2, q=1 和 k=1, q=2）
def A_num(kv, qv, ngrid=200000):
    th = np.linspace(0, np.pi - 1e-9, ngrid)   # 避开 θ=π 端点（k=q 时 K=0 的平方根奇点）
    K = np.sqrt(kv**2 + qv**2 + 2 * kv * qv * np.cos(th))
    return np.sum(np.sin(th) / (K * (kv + qv + K))) * (th[1] - th[0])

pts = [(2.0, 1.0), (1.0, 2.0), (3.0, 3.0)]
checks = []
for kv, qv in pts:
    anum = A_num(kv, qv)
    aana = float((1 / (kv * qv)) * np.log((kv + qv) / max(kv, qv)))
    checks.append({"k,q": (kv, qv), "数值": round(anum, 5), "解析": round(aana, 5)})
R["step1_angular"] = {
    "角度积分解析式": "A(k,q) = (1/(kq)) ln[(k+q)/max(k,q)]",
    "数值对照（三点）": checks,
    "坐实": all(abs(c["数值"] - c["解析"]) / c["解析"] < 0.01 for c in checks),
}

# ============================================================
# 步骤 2：空间积分 = (2ln2−1)Λ²（数值扫 Λ 验证）
# ============================================================
def spatial_integral(Lambda, ngrid=150):
    """∫₀^Λ dk ∫₀^Λ dq ln[(k+q)/max(k,q)]（被积函数无奇点）"""
    kk = np.linspace(1e-9, Lambda, ngrid)
    qq = np.linspace(1e-9, Lambda, ngrid)
    dk = kk[1] - kk[0]
    dq = qq[1] - qq[0]
    # 向量化：对每 k，积分 q
    total = 0.0
    for kv in kk:
        m = np.maximum(kv, qq)
        integ = np.log((kv + qq) / m)
        total += np.sum(integ) * dq * dk
    return total

two_ln2_minus_1 = 2 * np.log(2) - 1
Lambdas = [2.0, 4.0, 8.0, 16.0, 32.0]
Is = [spatial_integral(L) for L in Lambdas]

def fit_power(vals, lams):
    x = np.log(np.array(lams)); y = np.log(np.array(vals))
    return np.polyfit(x, y, 1)[0]

R["step2_spatial"] = {
    "Λ 扫描": Lambdas,
    "I_spatial（数值）": [round(v, 4) for v in Is],
    "拟合幂律 p": round(fit_power(Is, Lambdas), 3),
    "I_spatial/Λ²（应≈2ln2−1=0.38629）": [round(v / L**2, 5) for v, L in zip(Is, Lambdas)],
    "解析 (2ln2−1)Λ² 系数": round(two_ln2_minus_1, 5),
}

# ============================================================
# 步骤 3：完整落日图 + 系数 + N 依赖
# ============================================================
full_coeff = two_ln2_minus_1 / (32 * np.pi**4)
R["step3_full"] = {
    "完整落日图 I = I_spatial/(32π⁴)": f"(2ln2−1)Λ²/(32π⁴) = {full_coeff:.6e} × Λ²",
    "两圈质量修正（对称因子 1/6）": f"δm²₂ = −(λ²/6)·I = −λ²·{full_coeff/6:.6e}·Λ²",
    "一圈蝌蚪（分离口径）对照": "δm²₁ = λ·Λ²/(8π²) = λ·1.2665e-2·Λ²",
    "两圈/一圈（除以 λ 幂）": "δm²₂ ∝ λ²Λ²，δm²₁ ∝ λΛ² —— 都是 Λ²，圈数只改 λ 幂不改发散度",
}

R["N_dependence"] = {
    "Λ = π/λ_min，λ_min = π²/N²": "⟹ Λ² = π²/λ_min² = N⁴/π²",
    "一圈": "δm²₁ ∝ λ·N⁴",
    "两圈": "δm²₂ ∝ λ²·N⁴（同阶 N⁴！）",
    "上一轮 p₂=3（N⁶）": "对象错（共线近似丢 k≈−q 反向区），已纠正",
    "结论": "框架 φ⁴ 质量修正，一圈、两圈都 N⁴（都二次发散），圈数只改 λ 幂不改 N 幂——坐实「框架独有性在边界条件（N 流），不在发散结构」",
}

R["verdict"] = {
    "做了": "钉死口径下真算两圈落日图：角度积分变量代换解析消奇点 + 空间积分数值扫 Λ",
    "结果": "两圈落日图 = (2ln2−1)Λ²/(32π⁴) = N⁴，跟一圈同阶（都是 Λ² 二次发散）——上上轮 N⁶ 是对象错，已独立纠正",
    "系数（解析）": f"δm²₂ = −λ²·(2ln2−1)Λ²/(192π⁴) ≈ −λ²·{full_coeff/6:.3e}·Λ²",
    "双圈/β 对接的落点": "两圈不发散得比一圈更凶 ⟹ β 的 λ² 项也是 Λ²（标准 RG 结构），框架不产生新的 N 幂律——「幂律 β 修正」的独有性确实只在边界条件 N 流，不在发散结构，双圈计算坐实了这一判断",
}
report(R, "exp_two_loop_correct")
