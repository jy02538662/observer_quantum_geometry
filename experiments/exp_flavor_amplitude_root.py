# -*- coding: utf-8 -*-
"""
幅度根五洞见验算（味结构线第三轮，验算轮）

王超五洞见：
  一、模流复时间：实部给相位、虚部给幅度（KMS 的 -i 位移）
  二、t_p = r·e^{iθ} 拆两根：θ=模流（回路）、r=模长相等（定理 1）
  三、c* ≈ 2π·λ_mod 候选
  四、KMS 虚位移 = 观察者<->被观察者互换（语义）
  五、幅度来自 Fock 内容修正（β=-φ 幅度谱）

收手纪律沿用：先验结构等式才算数；量级不对/标度不匹配/后见 = 判负记录；不升级。
"""
import numpy as np
from experiments._common import report

R = {}

# ---------- 框架常数 ----------
def lam_mod_of(N):
    lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
    ln_ratio = np.log(2.0 / lam_min)
    return np.log(1.0 / lam_min) - np.log(ln_ratio)

lam_mod128 = lam_mod_of(128)
c_star = 34.3139  # 1.32-5 精确值（Richardson 外推，N 无关）

# ================= 洞见三：c* vs 2πλ_mod（N 标度检验） =================
rows3 = []
for N in [32, 64, 128, 192, 256, 512, 1024]:
    lm = lam_mod_of(N)
    rows3.append({
        "N": N,
        "λ_mod(N)": round(float(lm), 4),
        "2π·λ_mod": round(float(2 * np.pi * lm), 4),
        "c*（N 无关常数）": c_star,
        "差%": round(float(abs(2 * np.pi * lm - c_star) / c_star * 100), 2),
    })
R["III_cstar_vs_2pi_lam_mod"] = {
    "结构预判": "c* 是 N 无关常数（Richardson 外推）；λ_mod 随 N 对数增长 ⟹ 不可能是恒等式",
    "N 扫描": rows3,
    "判决": "N=128 差 2.3% 是巧合（N=64 差 24%、N=256 差 20%）——标度不匹配，判负",
}

# ================= 洞见一：模流复时间实/虚分解 =================
# Ad(ρ^{iz})(E_ij)，z = t - iτ ⟹ iz = it + τ
# ρ^{it}ρ^τ E_ij ρ^{-it}ρ^{-τ} = e^{it·ln(λ_i/λ_j)} · (λ_i/λ_j)^τ · E_ij
N1 = 4
lam = np.linspace(1.0, 2.0, N1)  # 任意非退化谱
rho = np.diag(lam)
E = np.zeros((N1, N1), complex)
E[0, 1] = 1.0  # E_12

t_vals = [0.3, 1.0, 2.5]
tau_vals = [0.0, 1.0]
checks = []
for t in t_vals:
    for tau in tau_vals:
        z = t - 1j * tau
        iz = 1j * z  # = it + τ
        L = np.linalg.matrix_power(rho, 0)  # 占位
        # 数值实现：rho^{iz} = exp(iz·log(rho))，对角 = λ_i^{it+τ}
        rho_iz = np.diag(np.exp(iz * np.log(lam)))
        Ad = rho_iz @ E @ np.linalg.inv(rho_iz)
        # 解析预期：e^{it ln(λ1/λ2)}·(λ1/λ2)^τ·E_12
        expected = np.exp(1j * t * np.log(lam[0] / lam[1])) * (lam[0] / lam[1]) ** tau * E
        checks.append({
            "t": t, "τ": tau,
            "数值 vs 解析（矩阵元 (0,1)）误差": round(float(np.abs(Ad[0, 1] - expected[0, 1])), 15),
            "幅度 |Ad|（τ=1 应为 (λ1/λ2)^τ 正定）": round(float(np.abs(Ad[0, 1])), 6),
        })
R["I_complex_time_decomposition"] = {
    "恒等式": "Ad(ρ^{it+τ})(E_ij) = e^{it·ln(λ_i/λ_j)}·(λ_i/λ_j)^τ·E_ij（实部相位、虚部正定幅度）",
    "验证": checks,
    "诊断修正": "『模流只给相位』不精确——复时间两侧都给：实部幺正相位、虚部正定幅度。"
                 "KMS 恒等式 φ(σ_t(b)a)=φ(aσ_{t-i}(b)) 的 -i 位移 = τ=1。",
    "幅度数值通道检查": "虚部权重的自然对象 = 相邻谱段比 (λ_{i+1}/λ_i)^τ ≈ e^{-τ·Δs}，Δs=λ_mod/N：τ=1、N=128 时 ≈ 0.959（O(1)）"
                       "——与 |t_p| 两候选（谱匹配 2e-3、反解 47）量级都不对 ⟹ 直接版『幅度=虚部权重』未接上数值",
}

# ================= 洞见五：Fock 内容幅度量级 =================
m_u, m_c, m_t = 2.16, 1270.0, 173000.0
m_d, m_s, m_b = 4.67, 93.4, 4180.0
g1 = 0.5 * np.log(m_u / m_d)
g2 = 0.5 * np.log(m_c / m_s)
g3 = 0.5 * np.log(m_t / m_b)
R["V_fock_content_magnitudes"] = {
    "候选": "幅度来自内容面（Fock γ 谱差）",
    "e^{γ₂−γ₁}": round(float(np.exp(g2 - g1)), 4),
    "e^{γ₃−γ₂}": round(float(np.exp(g3 - g2)), 4),
    "对照 |t_p| 谱匹配（c*/N²，N=128）": round(c_star / 129**2, 6),
    "对照 |t_p| 反解（θ₁₂×Δm≈47）": 47.0,
    "判决": "内容幅度 O(1-5) 与两候选（2e-3 / 47）量级都不对——判负（保留『代依赖耦合 t_p(n)』记录，不强推）",
}

# ================= 洞见二 + 公理 4：E 保模流是否约束 |V| =================
# 公理 4：ρ∈R，E 由 ρ 生成（模流不变条件期望）。
# 检验：σ_t∘E = E∘σ_t 是否给 |V_ij| 约束？
# 显式：块对角 E（保迹条件期望），ρ 对角。σ_t∘E(E_ij) = e^{it ln(λ_i/λ_j)}E(E_ij)；
#       E∘σ_t(E_ij) = e^{it ln(λ_i/λ_j)}E(E_ij)。两边恒等（E(E_ij)=E_ij 块内、0 跨块）。
N4 = 4
rho4 = np.diag([1.0, 2.0, 3.0, 4.0])
E_block = np.zeros((N4, N4))
E_block[:2, :2] = np.eye(2) / 2.0   # 块 {0,1}
E_block[2:, 2:] = np.eye(2) / 2.0   # 块 {2,3}
maxdev = 0.0
for t in [0.1, 0.7, 1.3]:
    rho_it = np.diag(np.array([1.0, 2.0, 3.0, 4.0]) ** (1j * t))
    for i in range(N4):
        for j in range(N4):
            Eij = np.zeros((N4, N4), complex)
            Eij[i, j] = 1.0
            lhs = rho_it @ E_block @ Eij @ np.linalg.inv(rho_it)      # σ_t∘E
            rhs = E_block @ (rho_it @ Eij @ np.linalg.inv(rho_it))    # E∘σ_t
            maxdev = max(maxdev, float(np.abs(lhs - rhs).max()))
R["II_E_modular_flow_no_constraint"] = {
    "命题": "E 保模流（σ_t∘E=E∘σ_t）对块对角保迹 E 与对角 ρ 自动成立（矩阵元级验证）",
    "最大偏差（全矩阵元×3 个 t）": round(maxdev, 16),
    "结论": "E 保模流不约束块划分、更不约束 |V|——『谱匹配条件=E 保模流的谱形式』这个公设级候选出路判负。"
           "洞见二的结构归位（θ 根=模流、r 根=模长相等）成立，但『条件为什么是选的』原样保留。",
}

# ================= 汇总 =================
R["summary"] = {
    "洞见三（c*=2πλ_mod）": "判负（N 标度不匹配：c* N 无关、2πλ_mod 对数增长，N=128 的 2.3% 是巧合）",
    "洞见一（复时间）": "数学形式坐实（Ad(ρ^{it+τ}) 实部相位/虚部幅度是恒等式）；『模流只给相位』诊断修正；"
                   "但幅度数值通道未接上（虚部权重 O(1)，与 |t_p| 候选量级不对）",
    "洞见二（r/θ 两分）": "结构归位成立（θ 根=模流回路、r 根=模长相等定理 1）；数值不动；"
                   "公设级候选出路（E 保模流⟹谱匹配条件）判负",
    "洞见四（KMS=观察者互换）": "语义层与洞见一同族（KMS 恒等式本身是标准数学，无独立数值），记录",
    "洞见五（Fock 内容幅度）": "判负（量级不对：e^{γ差}~1.7-5.4 vs 2e-3/47）；保留『代依赖耦合』记录",
    "净产出": "①『模流只给相位』的表述修正为『模流复结构：实部相位（已闭合）+虚部幅度（数值未接上）』；"
             "② 幅度根的三条候选（2πλ_mod/内容幅度/E 保模流）全判负——幅度根仍开放，回种子篮；"
             "③ 洞见一的修正版诊断是最有价值的产出：幅度与相位同源于模流复时间，『同根』升级为同一对象的两面。",
}

report(R, "exp_flavor_amplitude_root")
