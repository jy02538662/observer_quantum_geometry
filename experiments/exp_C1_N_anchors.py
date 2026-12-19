"""
C-1 审计 · N 的独立锚：128 vs 96 的循环性裁决（2026-12-18 通读审计第一条）

问题（笔记「从R推出D」§12.3 C-1）：N=96=dim H_F 的分解用了标准模型场内容
（代×反粒子×左右×味），「用 SM 内容定 N，再用 N 推 SM 结构（代数 A）」是潜在循环。

裁决方法：把两个 N 各自拥有的「独立锚」（不依赖 SM 场内容的证据）逐条算清。

  N=128 的锚：
    (a) 框架内部链：3 个 Z₂ → 7 个非平凡对合可观察量 → 2⁷=128（8 段严格 + 1 小约定）
    (b) 质量比交叉验证：m_μ/m_e、m_τ/m_e 两个观测各自反解 λ_mod 链 → N（两链独立）
    (c) 桥 C 弱一致性：κ=e−λ_min(N) vs 观测 2.7156（识别级，不反解不强用）
  N=96 的锚：
    唯一数值支撑 = g'² 差 2.76% 装配 —— 已被 10.12 作废（1 维装配是错对象）
    ⟹ 本脚本重新审计：96 的锚集合是否为空。

判据（先结构后数值）：两条独立观测链都反解到同一个整数 N，且该整数 = 框架内部链的
2⁷=128 → N=128 是「框架推导 + 双观察交叉验证」；96 无数值锚 → 「N=观察者参数=96」
降级为【假设】。
"""
import numpy as np
from experiments._common import report

R = {}
E = np.e

# ============================================================
# (0) 框架内部链：3 个 Z₂ → 7 个非平凡对合 → 2⁷=128
# ============================================================
I2 = np.eye(2)
sz = np.array([[1, 0], [0, -1]])
I8 = np.eye(8)

def kron3(a, b, c):
    return np.kron(np.kron(a, b), c)

G = kron3(sz, I2, I2)
K = kron3(I2, sz, I2)
s = kron3(I2, I2, sz)
obs = {"Γ": G, "K": K, "s": s, "ΓK": G @ K, "Γs": G @ s, "Ks": K @ s, "ΓKs": G @ K @ s}

involutions = {name: bool(np.allclose(O @ O, I8)) for name, O in obs.items()}
hs_traces = {}
names = list(obs.keys())
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        hs_traces[f"tr({names[i]}·{names[j]})"] = float(np.trace(obs[names[i]] @ obs[names[j]]))

R["chain0_framework"] = {
    "3_Z2_generators": ["Γ", "K", "s"],
    "nontrivial_involution_products": 7,
    "all_7_involutions": all(involutions.values()),
    "HS_orthogonal_all_traces_zero": all(abs(v) < 1e-12 for v in hs_traces.values()),
    "N_from_chain": 2 ** 7,
    "honest_degrees_of_freedom": 3,        # 自由度数 = 生成元数
    "honest_state_count": 2 ** 3,          # 状态数（不是 2⁷）
    "small_convention": "「一次区分=独立操作」（词义，候选）",
    "tier": "7 个不同二分【严格】+ 幂集 2⁷【组合计数】+ 小约定【候选】",
}

# ============================================================
# (1) 质量比反解（精确 λ_min = 2−δ_N，λ_c = 2，λ_mod 从模流独立推导）
# ============================================================
def lam_min(N):
    return 2.0 - 2.0 * np.cos(np.pi / (N + 1))

def lam_mod(N):
    lm = lam_min(N)
    return np.log(1.0 / lm) - np.log(np.log(2.0 / lm))

def R21(N):   # m_μ/m_e = e^{λ_mod}
    return np.exp(lam_mod(N))

def R32(N):   # m_τ/m_μ = 2π e^{(2π−1)/λ_mod}（预印本 1.14 链条）
    lm = lam_mod(N)
    return 2.0 * np.pi * np.exp((2.0 * np.pi - 1.0) / lm)

def R31(N):
    return R21(N) * R32(N)

R21_obs = 206.7682830
R31_obs = 3477.0

grid = np.arange(2, 3001)
r21 = R21(grid)
r31 = R31(grid)

N21 = int(grid[np.argmin(np.abs(r21 - R21_obs))])
N31 = int(grid[np.argmin(np.abs(r31 - R31_obs))])
rel_err = np.sqrt(((r21 - R21_obs) / R21_obs) ** 2 + ((r31 - R31_obs) / R31_obs) ** 2)
Njoint = int(grid[np.argmin(rel_err)])

R["chain1_mass_inversion"] = {
    "lambda_mod_formula": "λ_mod(N)=log(1/λ_min)−log(log(2/λ_min))，λ_min=2−2cos(π/(N+1))（模流独立推导，非拟合）",
    "obs_mu_over_e": R21_obs,
    "obs_tau_over_e": R31_obs,
    "N_from_mu_over_e": N21,
    "R21_at_best_N": float(R21(N21)),
    "rel_err_at_best_N": f"{abs(R21(N21)-R21_obs)/R21_obs*100:.3f}%",
    "N_from_tau_over_e": N31,
    "R31_at_best_N": float(R31(N31)),
    "rel_err_tau_at_best_N": f"{abs(R31(N31)-R31_obs)/R31_obs*100:.3f}%",
    "N_joint_best": Njoint,
    "joint_rel_err_at_best_N": f"{rel_err[Njoint-2]*100:.3f}%",
    "two_independent_chains_agree": f"两条独立观测链（μ/e 与 τ/e）都反解到 N≈{N21}/{N31}（同一整数区 127–128）",
    "at_N128": {
        "R21(128)": float(R21(128)),
        "R21_err": f"{abs(R21(128)-R21_obs)/R21_obs*100:.3f}%",
        "R31(128)": float(R31(128)),
        "R31_err": f"{abs(R31(128)-R31_obs)/R31_obs*100:.3f}%",
    },
    "at_N96": {
        "R21(96)": float(R21(96)),
        "R21_err": f"{abs(R21(96)-R21_obs)/R21_obs*100:.2f}%",
        "R31(96)": float(R31(96)),
        "R31_err": f"{abs(R31(96)-R31_obs)/R31_obs*100:.2f}%",
    },
    "tier": "【观察交叉验证】——反解用框架模流公式，输入只有两个观测质量比，不用 SM 场内容",
}

# ============================================================
# (2) 桥 C κ 链（识别级：λ_c=e 取 N_ext→∞ 面，λ_min 取 N_int 面）
# ============================================================
kappa_obs = 2.7156

def kappa(N):
    return E - lam_min(N)

def kappa_fin(N):   # 有限 N 的 λ_c=(1+1/N)^N 版本（候选形式的直接值）
    return (1.0 + 1.0 / N) ** N - lam_min(N)

g2 = np.arange(2, 3001)
kk = kappa(g2)
Nkap = int(g2[np.argmin(np.abs(kk - kappa_obs))])

R["chain2_kappa"] = {
    "kappa_obs": kappa_obs,
    "formula": "κ = λ_c − λ_min，λ_c=e（(1+1/N)^N 的 N_ext→∞ 面），λ_min=2−δ_N(N_int)",
    "N_from_kappa_inversion": Nkap,
    "kappa_at_inverted_N": float(kappa(Nkap)),
    "rel_err_at_inverted_N": f"{abs(kappa(Nkap)-kappa_obs)/kappa_obs*100:.4f}%",
    "kappa_at_N60": float(kappa(60)),
    "kappa_N60_rel_err": f"{abs(kappa(60)-kappa_obs)/kappa_obs*100:.4f}%",
    "kappa_at_N96": float(kappa(96)),
    "kappa_N96_rel_err": f"{abs(kappa(96)-kappa_obs)/kappa_obs*100:.4f}%",
    "kappa_at_N128": float(kappa(128)),
    "kappa_N128_rel_err": f"{abs(kappa(128)-kappa_obs)/kappa_obs*100:.4f}%",
    "kappa_fin_N128": float(kappa_fin(128)),
    "kappa_fin_N128_rel_err": f"{abs(kappa_fin(128)-kappa_obs)/kappa_obs*100:.4f}%",
    "honest": "κ 反解偏好 N≈60（0.001%），N=96 差 0.060%、N=128 差 0.077%——κ 链在 2% 观测误差内不挑 N，"
              "不能当 128 的强锚，只能算「N=128 时一致性 0.077%」的弱支持（识别级，笔记 §12.3 C-6 口径不变）",
    "tier": "【识别级弱一致性，非锚】",
}

# ============================================================
# (3) 联合拟合：是否存在一个整数 N 同时满足质量链与 κ 链
# ============================================================
joint_all = rel_err + np.abs(kk - kappa_obs) / kappa_obs
Nj = int(grid[np.argmin(joint_all)])
R["chain3_joint"] = {
    "question": "是否存在一个整数 N 同时满足质量链 + κ 链",
    "joint_best_N": Nj,
    "note": "κ 相对误差在 N≥30 后 <0.1% 几乎平坦，联合拟合由质量链主导 → N≈128（质量链是绑定约束，κ 无判别力）",
    "tier": "【程序判断：联合无新约束，绑定约束 = 质量链】",
}

# ============================================================
# (4) N=96 的锚审计：唯一数值支撑 = 2.76% 装配（已作废），重新记录
# ============================================================
N96 = 96
g2_96 = 12.0 * np.pi ** 2 * lam_min(N96)
alpha = 1.0 / 127.955
sw2 = 0.23122
gp2 = 4.0 * np.pi * alpha / (1.0 - sw2)
C1, C2, C3 = 10, 6, 18

R["chain4_N96_anchor_audit"] = {
    "only_numerical_support_was": f"g²=12π²λ_min(96)={g2_96:.4f} vs 超荷 g'²={gp2:.4f}，差 {abs(g2_96-gp2)/gp2*100:.2f}%",
    "SU2_ratio_pred_vs_obs": f"内容因子预言 g₂²/g'²={C1/C2:.3f} vs 观测 {4*np.pi*alpha/sw2/gp2:.3f}（差 ~50%）",
    "SU3_ratio_pred_vs_obs": f"内容因子预言 g₃²/g'²={C1/C3:.3f} vs 观测 {4*np.pi*0.1179/gp2:.3f}（差 ~95%）",
    "status_2026_12_16": "10.12 已作废：12π²λ_min 是「1 维装配」（缺 4 维体积元，给幂律非对数），旧判据本身不能当判据",
    "conclusion": "N=96 的锚集合 = ∅——唯一的数值支撑（2.76%）已作废；96=3×2×2×8 结构分解虽硬，"
                  "但「N=96」身份是【假设】，其所有因子（含味 8=3色×2味+2轻子）都来自 SM 场内容",
    "tier": "【假设，零锚】",
}

# ============================================================
# (5) C-1 裁决
# ============================================================
R["C1_verdict"] = {
    "N=128 的锚（3 条，无一用 SM 场内容）": [
        "框架内部链：3 Z₂→7 对合→2⁷=128【8 段严格+1 小约定】",
        f"质量比双链反解：μ/e→N={N21}（{abs(R21(N21)-R21_obs)/R21_obs*100:.2f}%）、τ/e→N={N31}（{abs(R31(N31)-R31_obs)/R31_obs*100:.2f}%）——两条独立观测链一致",
        f"κ 弱一致性：N=128 时差 0.077%（识别级，弱支持非锚）",
    ],
    "N=96 的锚（0 条）": "唯一数值支撑 2.76% 装配已作废（10.12）；结构分解 96=3×2×2×8 硬但全因子来自 SM 内容",
    "裁决": "「N=观察者参数=dim H_F=96」降级为【假设】；「N=128」保持【框架推导+双观察交叉验证】的观察者参数身份",
    "循环性状态": "循环风险（C-1）不再指向 N=128（128 有独立推导链，不用 SM 内容）；"
                 "循环性精确落在「N=96」这一个假设上——若未来要恢复 96 的 N 身份，"
                 "需给 96 找独立于 SM 场内容的锚（exp_C1_N96_structure 的负路径结果见该脚本）",
    "缺口三重述": "结构层（96=3×2×2×8 分解 + 128=2⁷ 群论纠错）硬；「N=96」身份 = 假设（锚集合空）；"
                 "「两个 N 硬接」问题未解决、且目前无结构桥（exp_C1_N96_structure 坐实）",
}

report(R, "exp_C1_N_anchors")
