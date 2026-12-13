"""推干净最后两个待钉：① 视界口径（已 grep 确认）；② 框架 wa 对照 DESI DR1。

① 视界口径：grep 尺度读出笔记结果——笔记只说「视界半径 R」「S~10^122 宇宙熵」「S=(R/L_P)^2」，
   没有明确钉死「事件视界」还是「哈勃视界」。16π 矛盾证明「哈勃半径」不自洽 ⟹ R 应为事件视界。
   （桥 C 候选笔记已选事件视界，但尺度读出笔记本身待补口径。）

② DESI DR1（arXiv:2404.03002）摘要关键数据：
   - 常数 w：DESI BAO alone 给 w = -0.99^{+0.15}_{-0.13}
   - w0-wa 参数化：DESI+CMB / DESI+SN Ia 单独组合都偏好 w0 > -1 且 wa < 0，
     DESI+CMB 组合 2.6σ；加 Pantheon+/Union3/DES-SN5YR 后 2.5/3.5/3.9σ 偏离 ΛCDM。
   - DESI+CMB+Pantheon+ 的中心值（文献）：w0 = -0.827 ± 0.063, wa = -0.75 ± 0.28

   框架事件视界候选：w(a) = -1/3 - 2√Ω_Λ(a)/(3c)，c=√(2/3)
   - w0 = w(a=1) = -1.016（< -1，phantom 方向）
   - w 随 a 增大而减小（过去 w=-0.53 → 现在 -1.02）⟹ dw/da < 0 ⟹ wa > 0
   本脚本坐实 wa 符号和量级，对照 DESI 偏好。
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from experiments._common import report

results = {}

c = np.sqrt(2.0/3.0)
Omega_L0, Omega_m0 = 0.7, 0.3

def Omega_Lambda_at(a):
    return Omega_L0 / (Omega_L0 + Omega_m0 * a**(-3))

def w_from_Omega(om):
    return -1.0/3.0 - 2.0*np.sqrt(om)/(3.0*c)

# === 框架 w0 ===
w0 = w_from_Omega(Omega_Lambda_at(1.0))
results['frame_w0'] = {
    'w0 = w(a=1)': float(w0),
    '方向': 'w0 < -1（phantom 方向）',
}

# === w 演化 + wa 估计（w(a)=w0+wa(1-a) 参数化下的有效 wa）===
wa_estimates = {}
for a in [0.3, 0.5, 0.7, 0.9]:
    w_a_val = w_from_Omega(Omega_Lambda_at(a))
    wa_est = (w_a_val - w0) / (1.0 - a)
    wa_estimates[f'a={a}'] = {'w(a)': float(w_a_val), 'wa_est': float(wa_est)}
results['frame_wa_estimates'] = wa_estimates

# === 准确 wa：解析导数 dw/da|_{a=1} ===
# dΩ_Λ/da|_{a=1} = Ω_L0·3Ω_m0·a^{-4}/(Ω_L0+Ω_m0·a^{-3})²|_{a=1} = 0.7·0.9 = 0.63
dOmega_da = Omega_L0 * 3*Omega_m0 / (Omega_L0+Omega_m0)**2
dw_da = -(1.0/(3.0*c)) * (1.0/np.sqrt(Omega_L0)) * dOmega_da
wa_exact = -dw_da  # w(a)=w0+wa(1-a) ⟹ dw/da = -wa
results['frame_wa_exact'] = {
    'dOmega_da @ a=1': float(dOmega_da),
    'dw/da @ a=1': float(dw_da),
    'wa = -dw/da': float(wa_exact),
    '符号': 'wa > 0 —— w 随 a 增大而减小（过去更接近 0）',
}

# === 对照 DESI DR1 ===
desi_w0, desi_w0_err = -0.827, 0.063   # DESI+CMB+Pantheon+
desi_wa, desi_wa_err = -0.75, 0.28     # DESI+CMB+Pantheon+
sig_w0 = abs(w0 - desi_w0) / desi_w0_err
sig_wa = abs(wa_exact - desi_wa) / desi_wa_err
results['vs_DESI'] = {
    'DESI+CMB+Pantheon+ w0': (desi_w0, '±', desi_w0_err),
    'DESI+CMB+Pantheon+ wa': (desi_wa, '±', desi_wa_err),
    '框架 w0': float(w0),
    '框架 wa': float(wa_exact),
    'w0 差/σ': f'{abs(w0-desi_w0):.3f} / {sig_w0:.1f}σ',
    'wa 差/σ': f'{abs(wa_exact-desi_wa):.3f} / {sig_wa:.1f}σ',
    '符号对照': '框架 (w0<-1, wa>0) vs DESI 偏好 (w0>-1, wa<0) —— 两参数方向都相反',
}

results['conclusion'] = {
    '① 视界口径': '尺度读出笔记没钉死「事件视界 vs 哈勃视界」；16π 矛盾否定哈勃 ⟹ 应补口径 R=事件视界（现在≈哈勃、过去≈2H⁻¹，两者在 S~10^122 处接近不矛盾）',
    '② 桥 C 终局判定': f'框架事件视界候选给 wa≈+{wa_exact:.2f}（>0），DESI DR1 偏好 wa<0（中心值 -0.75±0.28）——wa 方向相反约 {sig_wa:.1f}σ；w0 也差 {sig_w0:.1f}σ。框架 w 演化候选预言被 DESI 数据方向排斥',
    '诚实话': '被排斥的是「w 演化」这个候选预言，不是面积律暗能量本身（层级 10^122 是 w≈-1 常数近似下的结构结果，不受 wa 符号影响）。桥 C 的判别力出口（w 演化）被 DESI DR1 关闭',
}
report(results, "exp_bridgeC_final_check")
