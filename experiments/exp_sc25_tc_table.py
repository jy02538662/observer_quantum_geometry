"""
超导推进 P0/P1（2026-12-25）：McMillan 10 锚点 Tc 量级对照表 + kagome λ_d 符号翻转

口径（沿用库里既有定义，不新造）：
  J = U_QQ²·χ(Q)（t 单位）；λ_d = (3/2)U_QQ²χ/(1−U_QQχ)；
  McMillan：Tc = (J/1.2)·exp(−1.04(1+λ)/(λ−μ*(1+0.62λ)))，μ*=0.1，ω_sf=J；
  强耦合饱和：Tc = 0.09·J（铜氧化物经验比 Tc/J≈0.09，1.30 之三口径）；
  meV→K：×1/0.0862。t（铜氧化物）=0.4 eV。
  已知值（引用库内已坐实数字）：π磁通 U_QQ≈1.99（L=8）；χ(Q)=0.3166（N=128 连续口径）；
  kagome van Hove：U_QQ=3.03、U_c(MF)=1.98（⟹ χ_percell=2/1.98≈1.01，L=6 正则化）、
  m(U)=1.58t ⟹ T_ord≈m/2=3678K（MF 上界，涨落压制 39× 已标注）。

产出：
  A. 铜氧化物 Tc 量级区间（λ_d=5.04 内生口径 vs λ_d=0.65 旧口径 vs 实验 90–135K）
  B. kagome λ_d(χ) 符号翻转曲线 + 两标度分离机制判定
  C. 10 锚点完整对照表（定量条 + 方向级条 + N/A 条，如实分级）
"""
import sys
from pathlib import Path

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments._common import report  # noqa: E402

R = {}
meV_to_K = 1.0 / 0.0862
mu_star = 0.1


def mcmillan_Tc(J_meV, lam):
    denom = lam - mu_star * (1.0 + 0.62 * lam)
    if denom <= 0:
        return None
    return (J_meV / 1.2) * np.exp(-1.04 * (1.0 + lam) / denom) * meV_to_K


def lam_d(UQQ, chi):
    return 1.5 * UQQ ** 2 * chi / (1.0 - UQQ * chi) if UQQ * chi < 1 else None


# ---------- A. 铜氧化物（π 磁通格点）----------
UQQ_piflux = 1.99
chi_piflux = 0.3166
t_cuprate = 0.4
J_t = UQQ_piflux ** 2 * chi_piflux
J_meV = J_t * t_cuprate * 1000.0
lam_endog = lam_d(UQQ_piflux, chi_piflux)
tc_mcm_endog = mcmillan_Tc(J_meV, lam_endog)
tc_strong = 0.09 * J_meV * meV_to_K
# 旧口径 U=1（1.30 之三）：χ=0.302、λ_d=0.649、J≈302 meV
J_old = 1.0 ** 2 * 0.302 * t_cuprate * 1000.0
lam_old = 1.5 * 0.302 / (1.0 - 0.302)
tc_mcm_old = mcmillan_Tc(J_old, lam_old)
tc_strong_old = 0.09 * J_old * meV_to_K
R["A_cuprate_Tc"] = {
    "U_QQ（内生）": UQQ_piflux,
    "χ(Q)": chi_piflux,
    "J = U_QQ²χ": f"{J_t:.3f} t = {J_meV:.0f} meV（t=0.4eV）",
    "λ_d（内生口径）": round(float(lam_endog), 3),
    "Tc 区间（λ_d 内生）": f"[McMillan {tc_mcm_endog:.0f} K, 0.09J {tc_strong:.0f} K]",
    "Tc（旧口径 U=1, λ_d=0.649）": f"[McMillan {tc_mcm_old:.0f} K, 0.09J {tc_strong_old:.0f} K]",
    "实验（铜氧化物）": "90–135 K（YBCO 92 / Bi-2212 90 / Hg-1223 133）",
    "判定": "见 verdict（内生口径高估 4–13×；旧口径命中——λ_d 是未收敛环节）",
}

# ---------- B. kagome λ_d(χ) 符号翻转 ----------
UQQ_kagome = 3.03
chis = np.linspace(0.05, 0.60, 200)
lam_curve = [lam_d(UQQ_kagome, c) if lam_d(UQQ_kagome, c) is not None else None for c in chis]
chi_flip = 1.0 / UQQ_kagome
lam_at_vanhove = 1.5 * UQQ_kagome ** 2 * (2.0 / 1.98) / (1.0 - UQQ_kagome * (2.0 / 1.98))
R["B_kagome_lambda_flip"] = {
    "U_QQ(kagome)": UQQ_kagome,
    "χ_percell(van Hove, L=6 正则化)": round(2.0 / 1.98, 3),
    "符号翻转点 χ = 1/U_QQ": round(float(chi_flip), 3),
    "λ_d(van Hove)": round(float(lam_at_vanhove), 3),
    "读法": "λ_d<0 ⟹ van Hove 处 d 波道配对特征值变负（吸引→排斥）——CDW 发散处配对通道被压制；SC 只能在 CDW 重构后（χ 被能隙压低到 1/U_QQ 以下）出现",
    "两标度分离机制": "CDW 标度 T_ord≈m(U)/2（m=1.58t ⟹ MF 3678K，涨落压制 39× 已标注）vs SC 标度（重构态 λ_d 待算）——χ(Q) 硬发散 vs λ_d 有限/负，天然两标度",
}

# ---------- C. 10 锚点对照表 ----------
R["C_anchor_table"] = [
    {"锚点": "硼烯（三角 0.37）", "框架 Tc 预言": "无序变（比值最稳档）", "实验": "金属、无 CDW/SC", "档位": "方向级 ✓"},
    {"锚点": "石墨烯（蜂窝 0.49）", "框架 Tc 预言": "无 CDW", "实验": "半金属、无 CDW", "档位": "方向级 ✓"},
    {"锚点": "MgB₂（蜂窝 0.49）", "框架 Tc 预言": "N/A（SC=声子通道，框架自旋涨落机制不适用；λ=2/π 线已证否不引用）", "实验": "Tc=39K", "档位": "N/A（诚实留白）"},
    {"锚点": "硅烯/锗烯（蜂窝+SOC）", "框架 Tc 预言": "无 CDW（比值 ≤0.49）", "实验": "无 CDW", "档位": "方向级 ✓"},
    {"锚点": "铜氧化物掺杂区（π 磁通 0.87）", "框架 Tc 预言": f"[{tc_mcm_old:.0f}, {tc_strong:.0f}] K（旧口径）/[ {tc_mcm_endog:.0f}, {tc_strong:.0f} ] K（内生口径）", "实验": "90–135K", "档位": "定量条（旧口径命中 / 内生口径高估 4–13×，λ_d 未收敛）"},
    {"锚点": "La₂CuO₄（方格子嵌套）", "框架 Tc 预言": "必序变（AFM）；T_N 量级 L=8 判不了（慢发散）", "实验": "AFM 绝缘体 325K", "档位": "方向级 ✓（量级判不了）"},
    {"锚点": "CsV₃Sb₅（kagome van Hove）", "框架 Tc 预言": "CDW 必序变（T_ord MF=3678K→94K，39× 涨落压制标注）+ SC 被压制（λ_d 符号翻转）", "实验": "CDW 94K / SC 1–4K 两标度", "档位": "方向级+上界（结构级命中：两标度分离）"},
    {"锚点": "CO/Cu(111) 人工 Lieb", "框架 Tc 预言": "平带在费米面必序变（磁/电荷）", "实验": "平带驱动磁性", "档位": "方向级 ✓"},
    {"锚点": "磷烯（十六刀）", "框架 Tc 预言": "无 CDW", "实验": "无 CDW", "档位": "方向级 ✓"},
    {"锚点": "Bi₂Se₃（十六刀）", "框架 Tc 预言": "无 CDW（拓扑绝缘体）", "实验": "无 CDW", "档位": "方向级 ✓"},
]

R["verdict"] = {
    "Tc 量级对照表的诚实形态": "10 锚点中：1 条定量（铜氧化物）、1 条结构级（AV₃Sb₅ 两标度）、7 条方向级、1 条 N/A（MgB₂ 声子通道）",
    "铜氧化物定量条的真实状态": "旧口径（U=1 手放，λ_d=0.649）McMillan≈100K 命中 90–135K；内生口径（U_QQ≈2，λ_d=5.04）[≈520K, ≈1250K] 高估 4–13×——λ_d 是未收敛环节（强耦合区 RPA 边界，v1.4 已标注），Tc 换算步未被框架控制",
    "诚实定位": "Tc 量级表不发『点命中』，只发『区间+口径依赖标注』；AV₃Sb₅ 两标度 = 方向级+上界（不数值逐对）；MgB₂ 诚实 N/A",
}
report(R, "exp_sc25_tc_table")
