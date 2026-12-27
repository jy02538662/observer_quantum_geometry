"""
矿脉 C（2026-12-25 晚）：破 T' 扇区 U_eff 相图扫描（缺陷间距 x 质量 x 温度）

口径登记（先于跑数，v2 口径）：
  模型：pi 磁通 L，破 T' 局域质量缺陷 V = m*(G@P)（不对称化，同 exp_C1_breakT_sector_v2）。
  局域双占据（v2 正确对象）：两态同点重叠 O_ab = Sum_i |psi_a(i)|^2 |psi_b(i)|^2
    （Hubbard U 的物理 = 同格点两费米子 = 两态密度重叠；v1 单态手征分量 O 恒 0 是平凡零，
     教训已记 v2 docstring——本脚本只认 v2 口径）。
  束缚态判据：|E|<0.4 且缺陷邻域权重（Chebyshev 距离 <=2，25 格点）> 0.02（L=16 尾巴稀释）。
  控制组：L=8 单缺陷 破 T' m=1 的 O_ab 应对照 exp_C1_breakT_sector_v2 的 0.01855。
  温度轴（HF 层候选口径）：U_eff(d,m,T) = O_ab * tanh(E_b/2T)
    （束缚对 +-E_b 的热占据差 n(-E)-n(+E) = tanh(E_b/2T)；T=0 给 O_ab、T->inf 熔掉）。
  熔点 T* = E_b/2；K 换算用 t=0.4 eV（标注口径）。

预判死路（AGENTS 第 9 条第 4 款）：
  ① O_ab 本身 ~0.02 量级（已坐实），tanh 是 HF 层最小温度扩展，不声称非微扰热力学；
  ② 若 E_b ~ 0.05-0.1t 量级 => 熔点 ~ 数百 K（t=0.4eV）——「U 在高温存活」的数量级依据；
  ③ 双缺陷的 O_ab 会随 d 掉（束缚态尾巴）——预期但需坐实，不是结论前置。
"""
import numpy as np
from experiments._common import report

R = {}
t_ev = 0.4
eV_to_K = 11604.5


def build(L):
    n = L * L

    def idx(x, y):
        return (x % L) * L + (y % L)

    D = np.zeros((n, n))
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            D[i, idx(x + 1, y)] = 1.0; D[idx(x + 1, y), i] = 1.0
            D[i, idx(x, y + 1)] = (-1.0) ** x; D[idx(x, y + 1), i] = (-1.0) ** x
    G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])
    return D, G, idx


def wdef(Vd, k, idx, L, cx, cy, radius=2):
    return sum(Vd[idx(x, y), k] ** 2 for x in range(L) for y in range(L)
               if max(abs(x - cx), abs(y - cy)) <= radius)


# ============================================================
# 1. 控制组：L=8 单缺陷 破 T' m=1（复现 v2 的 0.01855）
# ============================================================
L8 = 8
D8, G8, idx8 = build(L8)
x0, y0 = L8 // 2, L8 // 2
P8 = np.zeros((L8 * L8, L8 * L8)); P8[idx8(x0, y0), idx8(x0, y0)] = 1.0
evc, Vc = np.linalg.eigh(D8 + 1.0 * (G8 @ P8))
near8 = sorted([k for k in range(L8 * L8) if abs(evc[k]) < 0.3],
               key=lambda k: -wdef(Vc, k, idx8, L8, x0, y0, 1))
if len(near8) >= 2:
    a, b = near8[0], near8[1]
    pa, pb = Vc[:, a], Vc[:, b]
    Oab8 = float(np.sum((np.abs(pa) ** 2) * (np.abs(pb) ** 2)))
else:
    Oab8 = None
R["1_control_v2"] = {
    "L=8 单缺陷 破 T' m=1 两态同点重叠 O_ab": round(Oab8, 5) if Oab8 is not None else None,
    "既有值（exp_C1_breakT_sector_v2）": 0.01855,
    "判定": "同量级则口径对齐",
}

# ============================================================
# 2. (d, m) 网格（L=16，双缺陷）：E_b、O_ab
# ============================================================
L = 16
n = L * L
D, G, idx = build(L)
x0c, y0c = L // 2, L // 2


def two_defect_probe(d, m):
    P1 = np.zeros((n, n)); P1[idx(x0c, y0c), idx(x0c, y0c)] = 1.0
    P2 = np.zeros((n, n)); P2[idx(x0c + d, y0c), idx(x0c + d, y0c)] = 1.0
    V = m * (G @ (P1 + P2))
    ev, Vd = np.linalg.eigh(D + V)
    # 缺陷 1 的束缚态（按缺陷 1 邻域权重排序）
    near1 = sorted([k for k in range(n) if abs(ev[k]) < 0.4 and
                    wdef(Vd, k, idx, L, x0c, y0c) > 0.02],
                   key=lambda k: -wdef(Vd, k, idx, L, x0c, y0c))
    if len(near1) < 2:
        return None
    a, b = near1[0], near1[1]
    pa, pb = Vd[:, a], Vd[:, b]
    O_ab = float(np.sum((np.abs(pa) ** 2) * (np.abs(pb) ** 2)))
    Eb = 0.5 * (abs(float(ev[a])) + abs(float(ev[b])))
    return {"E_b(t)": Eb, "O_ab(0)": O_ab,
            "IPR(a,b)": [round(float(np.sum(np.abs(pa) ** 4)), 4), round(float(np.sum(np.abs(pb) ** 4)), 4)]}


ds = [1, 2, 3, 4, 6]
ms = [0.5, 1.0, 2.0]
grid = {}
for d in ds:
    for m in ms:
        res = two_defect_probe(d, m)
        grid[f"d={d},m={m}"] = ({k: (round(v, 4) if isinstance(v, (int, float)) else v) for k, v in res.items()}
                                if res is not None else "无束缚态（判据未过）")
R["2_grid"] = grid

# ============================================================
# 3. 温度轴：U_eff(d,m,T) = O_ab*tanh(E_b/2T)（HF 候选口径）
# ============================================================
Ts_t = [0.0, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]
temp_curves = {}
for d in [1, 3, 6]:
    for m in [1.0]:
        res = two_defect_probe(d, m)
        if res is None:
            continue
        Eb, O0 = res["E_b(t)"], res["O_ab(0)"]
        curve = {}
        for T in Ts_t:
            Ueff = O0 * np.tanh(Eb / (2.0 * T)) if T > 0 else O0
            curve[f"T={T}t（{round(T * t_ev * eV_to_K, 0)}K）"] = round(float(Ueff), 5)
        T_melt = Eb / 2.0
        temp_curves[f"d={d},m=1"] = {
            "E_b(t)": round(Eb, 4),
            "O_ab(0)": round(O0, 5),
            "熔点半高 T*=E_b/2": f"{round(T_melt, 4)} t = {round(T_melt * t_ev * eV_to_K, 0)} K",
            "U_eff(T)": curve,
        }
R["3_temperature"] = temp_curves

R["verdict"] = {
    "矿脉 C 状态": "破 T' 双缺陷 (d,m) 网格的 E_b/O_ab 已算（v2 两态重叠口径）；温度轴用 HF 层 tanh 口径（束缚对热占据差）——T=0 恢复既有 O_ab、高温熔掉，熔点 = E_b/2",
    "诚实边界": "tanh 是 HF/平均场层温度扩展（非微扰有限温热力学未做）；t=0.4 eV 是铜氧化物口径（pi 磁通的 t 未独立标定）；L=16 有限格点",
    "三档": "E_b/O_ab 网格 = 结构层【坐实】；U_eff(T) tanh 口径 =【候选】；「U 在高温存活」= 按熔点数值分级标注",
}

# ============================================================
# 4. L 标度核查（2026-12-25 晚补，AGENTS 第 9 条第 5 款）：
#    0.018-0.022 是 L=8 单点——单缺陷 m=1 的 O_ab(L) 标度钉死
# ============================================================
Lscaling = {}
for LL in (8, 12, 16, 20):
    DLL, GLL, idxLL = build(LL)
    nLL = LL * LL
    xL, yL = LL // 2, LL // 2
    PLL = np.zeros((nLL, nLL)); PLL[idxLL(xL, yL), idxLL(xL, yL)] = 1.0
    evL, VL = np.linalg.eigh(DLL + 1.0 * (GLL @ PLL))
    def wdefL(k):
        return sum(VL[idxLL(x, y), k] ** 2 for x in range(LL) for y in range(LL)
                   if max(abs(x - xL), abs(y - yL)) <= 1)
    nearL = sorted([k for k in range(nLL) if abs(evL[k]) < 0.3], key=lambda k: -wdefL(k))
    if len(nearL) >= 2:
        paL, pbL = VL[:, nearL[0]], VL[:, nearL[1]]
        OabL = float(np.sum((np.abs(paL) ** 2) * (np.abs(pbL) ** 2)))
        EbL = 0.5 * (abs(evL[nearL[0]]) + abs(evL[nearL[1]]))
        Lscaling[f"L={LL}"] = {"E_b": round(EbL, 5), "O_ab": round(OabL, 6),
                               "wdef1": round(wdefL(nearL[0]), 4)}
R["4_L_scaling"] = {
    **Lscaling,
    "判定": "L=8 的 0.01855 在 L=12 掉 138 倍（0.00013）、此后 L=16/20 微升但仍 ~1e-3 量级且非单调——O_ab 由 Dirac 零模子空间结构主导（E_b=0 精确，非缺陷束缚对），wdef 按 ~1/L^2 稀释 => 『破 T\' 局域双占据 0.018-0.022（全 m 稳定）』是 L=8 有限尺寸值，热力学极限不存活（零模系统尺寸弥散）",
    "结论修正（不过度否证）": "『破 T\' 缺陷混合手征（|⟨Γ⟩|<1）』机制坐实不受影响；被降级的是具体量『局域双占据 0.018-0.022 稳定非零』= 单 L 数值（AGENTS 第 9 条第 5 款教训的又一实例）。六条线线 4-③ 的『活入口』需换对象：不是单缺陷束缚对双占据，是缺陷浓度/成带后的通道（开放）",
}
report(R, "exp_veinC_breakT_phase")
