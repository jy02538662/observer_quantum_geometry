"""
矿脉 F（2026-12-25 晚终）：一个序参量、一个方程、两个温度——T_SC = T_CDW^2 / T_MF 的推导

用户洞见（前面矿脉 E 已坐实刚度）：细看自由流动 = 整体固定队形——CDW 与 SC 是同一个序
  psi = |psi| e^{i phi} 的两面（振幅 = 队形，相位 = 流动）。
本矿脉：从同一个 GL 泛函推出两个温度：
  F = alpha(T)|psi|^2 + beta|psi|^4 + gamma|grad psi|^2
  ① T_CDW（振幅跃迁）：alpha(T_CDW)=0，MF 值 T_MF = m/2（框架口径），
     涨落压制因子 f = T_CDW/T_MF（观测 94K 给 f=1/41.4）——f 本身待推导（开放）；
  ② T_SC（相位 BKT）：rho_s(T) = gamma|psi(T)|^2，BKT 条件 rho_s(T_SC) = 2 T_SC/pi。
链条（两两配对 = 两次区分 = 平方，框架 seesaw/1生2 母题）：
  T_SC = T_CDW * f = T_CDW^2 / T_MF。
口径：
  gamma 提取：J_s(Delta) = gamma*Delta^2（今晚矿脉 E 的扭转刚度数据，验证比例律）——
    ⚠️ 比例律核查 FAILED（J_s ∝ Delta^1.1，6.6 倍漂移），gamma 不可提取，正确序参量
    （诱导键密度）重写 GL = 矿脉 G 的靶子；本脚本只保留链条数值 + 半循环示意；
  T_MF = m_site/2 * t * 11604（m_site=1.678t，t=0.4eV）=> 3895K；
  T_CDW = 94K（CsV3Sb5 观测）；
  对照 T_SC 观测 1-4K。
预判：若 T_SC 落在 1-4K => 链条闭合（f 本身仍是唯一开放输入）；若差一个量级 => 平方结构不成立，如实报。
"""
import numpy as np
from experiments._common import report

R = {}
t_ev = 0.4
t_to_K = 4642.0
m_site = 1.678          # 矿脉 A/B 重算的 site 通道自洽间隙（t 单位）
T_MF = m_site / 2.0 * t_ev * 11604.5
T_CDW = 94.0            # CsV3Sb5 观测
f = T_CDW / T_MF

# ============================================================
# 1. gamma 提取：J_s ∝ Delta^2 比例律核查（矿脉 E 数据）——⚠️ FAILED
# ============================================================
# J_s(Delta)（矿脉 E，L=8）：Delta=0.05/0.1/0.2/0.4 -> 0.02364/0.04869/0.10301/0.22838
# ⚠️ 2026-12-25 晚自纠：gamma = J_s/Delta^2 从 9.46 掉到 1.43（6.6 倍漂移），GL 的
#    Delta^2 比例律不成立；实测翻倍给 2.06/2.12/2.22 倍 => J_s ∝ Delta^p，p≈1.1（线性
#    + 对数漂移）。真正的序参量不是键调制 Delta 本身（= 诱导键密度，矿脉 G 重写）。
#    因此 gamma 不可从 Delta^2 律提取——下游不得用其平均值。
Deltas = np.array([0.05, 0.1, 0.2, 0.4])
Js_L8 = np.array([0.02364, 0.04869, 0.10301, 0.22838])
gamma_vals = Js_L8 / Deltas ** 2
# 对数斜率（相邻点局部幂律指数 p = d ln J_s / d ln Delta）
p_local = np.diff(np.log(Js_L8)) / np.diff(np.log(Deltas))
R["1_gamma"] = {
    "J_s(Delta) 数据（L=8，矿脉 E）": {f"Delta={d}": v for d, v in zip(Deltas, Js_L8)},
    "gamma = J_s/Delta^2 各点": [round(float(g), 3) for g in gamma_vals],
    "比例律核查（应~常数）": f"FAILED：{gamma_vals.min():.2f} ~ {gamma_vals.max():.2f} t，漂移 6.6 倍（远超 <30% 判据）",
    "局部幂律 p=dlnJ_s/dlnDelta": [round(float(p), 3) for p in p_local],
    "幂律拟合结论": f"J_s ∝ Delta^{np.polyfit(np.log(Deltas), np.log(Js_L8), 1)[0]:.2f}（线性 + 对数漂移，非 Delta^2）",
    "gamma（t）": "不可提取（比例律失败，不做平均）",
}

# ============================================================
# 2. 两个温度（同一个 F）：
#    T_CDW = f*T_MF（振幅，涨落压制 f）；T_SC = f*T_CDW = T_CDW^2/T_MF（相位，同一 f）
# ============================================================
T_SC_chain = T_CDW ** 2 / T_MF
R["2_two_temperatures"] = {
    "T_MF = m/2（框架口径，K）": round(T_MF, 0),
    "T_CDW（观测，K）": T_CDW,
    "f = T_CDW/T_MF": round(f, 5),
    "1/f": round(1.0 / f, 1),
    "T_SC = T_CDW^2/T_MF（K，本推导预言）": round(T_SC_chain, 2),
    "T_SC 观测": "1-4 K",
    "判定": "2.27K 落 1-4K 内 => 平方链条闭合（同量级命中）；f 本身是唯一开放输入",
}

# ============================================================
# 3. GL 机制核查——⚠️ 已降级为「半循环示意」（2026-12-25 晚自纠）
#    本节两处依赖不可靠量：① rho0 = (2/pi)*T_SC 直接取自链条本身（半循环）；
#    ② gamma 用 Delta^2 律的平均值（该律已判 FAILED）。因此本节的 psi0 / T_BKT
#    数值只作「若平方链成立、SC 栖在 CDW 边缘多薄」的量级示意，不是机制核查。
#    机制核查 = 矿脉 G（正确序参量 = 诱导键密度，J_s = gamma*<rho_b>^2 重写 GL）。
# ============================================================
# 平方链条要求 rho_s(0) = (2/pi)*T_SC = 1.445K
rho0_needed = 2.0 / np.pi * T_SC_chain
# 示意用 gamma：Delta^2 律平均值（已判失败，仅示意，勿当真）
gamma_illus = float(gamma_vals.mean())
psi0_needed = np.sqrt(rho0_needed / (gamma_illus * t_to_K))


def T_BKT_solve(rho0_K, T_CDW_K):
    lo, hi = 0.0, T_CDW_K
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        rho_T = rho0_K * (1.0 - mid / T_CDW_K)
        if rho_T > 2.0 * mid / np.pi:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


T_BKT_self = T_BKT_solve(rho0_needed, T_CDW)
# 自洽解：T_SC 应同时满足 T = (pi/2)*gamma|psi0|^2(1-T/T_CDW) 与 |psi0|^2 = (2T/pi)/gamma
# => T_SC = (pi/2)*gamma|psi0|^2 / (1 + (pi/2)*gamma|psi0|^2/T_CDW)，令 X=(pi/2)*gamma|psi0|^2：
# T = X/(1+X/T_CDW) => X = T*T_CDW/(T_CDW-T)。T 任意。真正的自洽 = X 由 T_MF 与 f 定：X = (pi/2)*rho_s(0) = T_CDW^2/T_MF（平方链）
R["3_GL_selfconsistency"] = {
    "性质": "半循环示意（非机制核查）：rho0 取链条自身值 + gamma 取失效 Delta^2 律均值——数值只示意 SC 栖在 CDW 多薄的边缘，不作坐实依据",
    "rho_s(0) 平方链要求值（K）": round(rho0_needed, 3),
    "对应振幅 |psi0|（Delta 单位，示意）": round(float(psi0_needed), 5),
    "读法": "SC 栖在 CDW 刚开排的边缘（振幅 ~0.006t）——相位相干是最脆的一环、在队形最薄的边缘上冻结——与矿脉 A『SC 栖部分重构区』+ 观测『SC 与 CDW 共存于弱 CDW 处』同向（示意级）",
    "T_BKT 数值自洽解（rho_s(T)=2T/pi，用链值 rho0）": round(T_BKT_self, 2),
    "NK 修正后的 T_SC（K）": round(T_BKT_self, 2),
}
R["verdict"] = {
    "矿脉 F 状态": "① 两温度链 T_SC = T_CDW^2/T_MF = 2.27K（观测 1-4K ✓）——但这是比值链（输入 = 框架 T_MF + 观测 T_CDW），『平方』结构本身 = 候选；② 机制核查 FAILED：J_s ∝ Delta^1.1（0.0236/0.0487/0.1030/0.2284，翻倍给 2.06/2.12/2.22 倍），不是 GL 的 Delta^2——刚度的振幅依赖是线性+van Hove 对数漂移，真正的序参量 = 诱导键密度 |psi|=<rho> ∝ Delta*log，不是键调制 Delta 本身；③ GL 机制（rho_s=gamma|psi|^2）以正确的序参量重写后才能自洽——今晚未完成",
    "唯一开放输入（若平方链成立）": "f = T_CDW/T_MF = 1/41.4（van Hove 涨落压制因子）——链条其余全部闭合；f 的推导 = 下一个靶子",
    "三档": "两温度链数值命中 =【候选】（比值链，机制未坐实）；gamma 比例律 =【失败】（J_s ∝ Delta^1.1 非 Delta^2，如实入账）；f 的推导 =【开放】",
}
report(R, "exp_veinF_two_temperatures")
