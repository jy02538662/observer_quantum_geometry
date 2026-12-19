"""
C-1 识别①压缩：朝向总量 = 一次尺度（2026-12-19，v2 修正）

v2 修正：① Im(D) 用逐元素复共轭 (D − conj(D))/2（v1 误用厄米共轭恒零）；
       ② J 本征基 → σ_z 基的酉变换 U = (1/√2)[[1,1],[i,−i]]（v1 构造错）。

结构坐实（2×2 有向模型 D = εI + d·σ）：
  Im(D) = −i·d_y·J；谱 ε±|d|；劈裂 = 2|d| 旋转不变（截面选择）；
  关键事实：|d| 含区分分量（d_x,d_z）贡献——「劈裂=有向强度」仅在完全有向（|d_y|=|d|）时成立。
"""
import numpy as np
from experiments._common import report

R = {}

J = np.array([[0.0, 1.0], [-1.0, 0.0]])
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)

# ---------- ① Im(D) = −i·d_y·J（逐元素共轭取虚部） ----------
d = np.array([0.3, 0.5, 0.4]); eps = 1.0
D = eps * np.eye(2) + d[0] * sx + d[1] * sy + d[2] * sz
ImD = (D - np.conj(D)) / 2                    # 虚部 = 逐元素共轭差
R["1_ImD"] = {
    "Im(D)": ImD.tolist(),
    "−i·d_y·J": (-1j * d[1] * J).tolist(),
    "max|Im(D) − (−i·d_y·J)|": float(np.max(np.abs(ImD - (-1j * d[1] * J)))),
}

# ---------- ② 谱 ε±|d| ----------
ev = np.linalg.eigvalsh(D).real
R["2_spectrum"] = {
    "本征值（升序）": sorted(ev.tolist()),
    "ε±|d|": [eps - float(np.linalg.norm(d)), eps + float(np.linalg.norm(d))],
    "劈裂 = 2|d|": float(ev.max() - ev.min()),
    "平均 = ε": float(ev.mean()),
}

# ---------- ③ 上下基自由（J 两极点 vs σ_z 两极点）= 截面选择 ----------
U = (1 / np.sqrt(2)) * np.array([[1, 1], [-1j, 1j]], dtype=complex)   # J 本征基 → 计算基
check = U.conj().T @ (1j * J) @ U
R["3_basis_freedom"] = {
    "J 谱 ±i（有向两极点）": np.linalg.eigvals(1j * J).tolist(),
    "σ_z 谱 ±1（手征/I₃ 两极点）": [1, -1],
    "max|U†(iJ)U − σ_z|": float(np.max(np.abs(check - sz))),
    "物理读数": "劈裂 = 本征值差 = 2|d| 与基无关（旋量不变量）；「上下是 J 还是 σ_z/I₃」= 观察选截面（付费桥2三段式②），"
                "物理（劈裂大小）截面无关",
}

# ---------- ④ 完全有向 vs 区分分量 ----------
d_y = 0.5
D_y = eps * np.eye(2) + d_y * sy
ev_y = np.linalg.eigvalsh(D_y).real
D_x = eps * np.eye(2) + 0.4 * sx
ev_x = np.linalg.eigvalsh(D_x).real
R["4_directedness"] = {
    "纯有向 d=(0,0.5,0)：本征值": sorted(ev_y.tolist()),
    "纯有向劈裂 = 2d_y = 2|d| = 2r（完全有向）": float(ev_y.max() - ev_y.min()),
    "无向 d=(0.4,0,0)：本征值": sorted(ev_x.tolist()),
    "无向劈裂 = 2|d_x|（区分分量贡献，非有向）": float(ev_x.max() - ev_x.min()),
    "关键事实": "劈裂 2|d| 含区分分量（d_x,d_z）贡献；「劈裂 = 有向强度」仅当完全有向（|d_y|=|d|）成立",
}

# ---------- ⑤ 整体缩放（无绝对尺度） ----------
c = 3.0
Dc = c * D
ev_c = np.linalg.eigvalsh(Dc).real
R["5_overall_scaling"] = {
    "D → 3D 的本征值": sorted(ev_c.tolist()),
    "ε、d 同因子缩放": [c * (eps - np.linalg.norm(d)), c * (eps + np.linalg.norm(d))],
    "读数": "无绝对尺度（ρ=C/λ）⟹ 缩放是整体的 ⟹ ε 与 d 同因子；「朝向总量（|d|）与质量（ε）共享指数 e^{λ_mod}」"
          "= 整体缩放的平凡推论（本征值整体 ×c）——识别①的『共享指数』部分不需要词义裁决",
}

# ---------- 结论 ----------
R["honest_conclusion"] = {
    "识别①压缩结果": "① Im(D)=−i·d_y·J【坐实】② 谱 ε±|d|、劈裂=2|d|、平均=ε【坐实】③ 旋转不变【坐实】"
                "④ 整体缩放 ⟹ ε、d 同因子 ⟹ 共享指数 e^{λ_mod} 是平凡推论【坐实】"
                "⑤ 剩余唯一非平凡假设 = 「劈裂 = 有向强度」的对应 + 「一次分裂 = 完全有向（|d_y|=|d|）」"
                "——若成立，夸克 1/7 稀释 = Haar 7 方向分摊（已有）",
    "剩余候选连接（待用户裁决或未来结构支撑）": "『上下劈裂的跑动量 = 有向强度 d_y（而非区分分量 d_x/d_z）』——"
                "这是把 29.2 链接到 Im(D) 公式的对应选择；「一次 = 完全有向」是它的一半（方向纯净性假设）",
    "三档": "Im(D) 分解 / 谱 ε±|d| / 旋转不变 / 整体缩放同因子【坐实】；"
            "「劈裂=有向强度」+「一次=完全有向」【候选连接，非定理】；7 稀释【Haar，链内已有】",
}
report(R, "exp_C1_orientation_total")
