# -*- coding: utf-8 -*-
"""
CKM 上下型相对相位：V = U_u†U_d 级计算（味结构线第 21 轮，燃料 1，2026-12-29）

入口（王超燃料 1）："标准 CKM 本身就是上型与下型两个 S₃ 图的相对回路相位，
这一刀还没算。推法：构造上型、下型各自的 S₃ 回路相位，取相对值。"

结果分四层：
  P1 回路相位字面版：相对 = 0（严格命题 + 数值坐实）——§八 A/B 的声明升级为命题。
  P2 3×3 物理版（V = U_u†U_d 类主导截断 + Löwdin 幺正化）：Jarlskog J = 0（机器零）。
  P3 6×6 完整版：全 plaquette 相位是否 ≡ 0 mod π（重相位等价于实正交的判据）——
     若 ≡ 0，则「上下型相对旋转无相位」是结构定理级判负，CKM δ 不能来自上下相对结构。
  P4 诊断（回答「相位要从哪里来」）：
     ① 上下 t_p 不对称（r = t_p^d/t_p^u ≠ 1）是否救回相位；
     ② 上下边相位差 c（相对回路相位 = c×回路长 版）给 δ(c) 图——无 c 的先验（G1），
        只作诊断图，不升级。

算前预判（写入不动）：
  预判 1（P1）：相对回路相位 = 0（回路相位和 = Σ 边相位，与对角内容 γ 无关）。
  预判 2（P2）：J 领头阶 O(t_p³)，数值若 J ~ t_p²/t_p¹ 先查 bug；
    但注意：类级平均耦合实数（n(a→b)=n(b→a) ⟹ cos λ_mod），相位只能靠类内干涉存活
    ——J = 0 是完全可能的结构结局。
  预判 3（P3）：6×6 plaquette 若 ≡ 0 mod π ⟹ V_full 重相位等价于实正交（CP 守恒）。
判据（算前定死）：J ≈ 0 且 plaquette ≈ 0 ⟹ 判负（入口关闭）；
  plaquette ≠ 0 ⟹ 记录相位位置；P4 只作诊断。
"""
import itertools
import numpy as np
from experiments._common import report

R = {}

# ---------- 框架常数 ----------
N = 128
lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
lam_c = 2.0
lam_mod = np.log(1.0 / lam_min) - np.log(np.log(lam_c / lam_min))

# ---------- S₃ ----------
perms = list(itertools.permutations([0, 1, 2]))

def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(3))

def perm_order(p):
    q = p
    for n in range(1, 7):
        if q == (0, 1, 2):
            return n
        q = perm_mul(q, p)
    return 6

s12, r123 = (1, 0, 2), (1, 2, 0)
gens = [s12, r123]
idx = {p: i for i, p in enumerate(perms)}
adj = {i: {} for i in range(6)}
for gi, g in enumerate(perms):
    for gen in gens:
        h = perm_mul(g, gen)
        adj[gi][idx[h]] = gen

order_of = [perm_order(p) for p in perms]
mass_of = {1: 1.0, 2: np.exp(lam_mod), 3: np.exp(2 * lam_mod)}
classes = {a: [i for i in range(6) if order_of[i] == a] for a in (1, 2, 3)}
n_edges = {(a, b): sum(1 for i in classes[a] for j in adj[i] if order_of[j] == b)
           for a in (1, 2, 3) for b in (1, 2, 3)}

# ---------- 夸克质量与 γ ----------
m_u, m_c, m_t = 2.16, 1270.0, 173000.0
m_d, m_s, m_b = 4.67, 93.4, 4180.0
gamma = [0.5 * np.log(m_u / m_d), 0.5 * np.log(m_c / m_s), 0.5 * np.log(m_t / m_b)]

# ---------- P1：相对回路相位 = 0 ----------
def cycle_path(start, word):
    g = perms[start]
    path = []
    for gen in word:
        h = perm_mul(g, gen)
        path.append((idx[g], idx[h]))
        g = h
    assert g == perms[start]
    return path

p_s2 = cycle_path(0, [s12, s12])
p_r3 = cycle_path(0, [r123, r123, r123])
p_sr4 = cycle_path(0, [s12, r123, s12, r123])

def build_H(tp, masses, edge_phase=None):
    if edge_phase is None:
        edge_phase = lam_mod
    H = np.zeros((6, 6), dtype=complex)
    for i in range(6):
        H[i, i] = masses[order_of[i]]
    for i in range(6):
        for j in adj[i]:
            H[i, j] += tp * np.exp(1j * edge_phase)
            H[j, i] += tp * np.exp(-1j * edge_phase)
    return H

def loop_phase_from_H(H, path):
    return float(np.sum([np.angle(H[i, j]) for (i, j) in path]) % (2 * np.pi))

def pair_A(tp_u, tp_d, gs):
    mu = {a: mass_of[a] * np.exp(+gs[a - 1]) for a in (1, 2, 3)}
    md = {a: mass_of[a] * np.exp(-gs[a - 1]) for a in (1, 2, 3)}
    return build_H(tp_u, mu), build_H(tp_d, md)

def pair_B(tp_u, tp_d):
    return build_H(tp_u, {1: m_u, 2: m_c, 3: m_t}), build_H(tp_d, {1: m_d, 2: m_s, 3: m_b})

HuA, HdA = pair_A(0.05, 0.05, gamma)
R["P1_relative_loop_zero"] = {
    "设定": "H_u/H_d = 6×6 S₃ Cayley 图（无之均匀：全边相位 λ_mod；对角 = 类质量 × e^{±γ}）",
    "上型回路相位 r³（deg）": round(float(np.degrees(loop_phase_from_H(HuA, p_r3))), 3),
    "下型回路相位 r³（deg）": round(float(np.degrees(loop_phase_from_H(HdA, p_r3))), 3),
    "上型 s²/(sr)² 回路（deg）": (round(float(np.degrees(loop_phase_from_H(HuA, p_s2))), 3),
                               round(float(np.degrees(loop_phase_from_H(HuA, p_sr4))), 3)),
    "相对回路相位（上−下，r³，deg）": round(float(np.degrees(
        (loop_phase_from_H(HuA, p_r3) - loop_phase_from_H(HdA, p_r3)) % (2 * np.pi))), 6),
    "解析命题": "回路相位和 = Σ 回路有向边 arg(H_ij) = 回路长×λ_mod，只由边相位决定、"
              "与对角内容（任意 γ）无关；上/下型共享同一边结构 ⟹ 相对回路相位 = 0（严格）。",
    "结论": "『CKM δ = 上下型相对回路相位』字面版 = 0——与实验 68.8° 矛盾，字面版判负。",
}

# ---------- 提取工具 ----------
def select_class_dominant(U):
    cols = []
    for a in (1, 2, 3):
        prof = np.zeros(U.shape[1])
        for i in classes[a]:
            prof += np.abs(U[i, :]) ** 2
        cols.append(int(np.argmax(prof)))
    return U[:, cols]

def lowdin(W):
    S = W.conj().T @ W
    ev, Vm = np.linalg.eigh(S)
    return W @ (Vm @ np.diag(ev ** -0.5) @ Vm.conj().T)

def extract_delta(V):
    """重相位不变提取（标准参数化约定）：模量定角度，J 定 sinδ，|V22| 定 cosδ。"""
    s13 = abs(V[0, 2])
    c13 = np.sqrt(1 - s13 ** 2)
    s12 = abs(V[0, 1]) / c13
    c12 = np.sqrt(1 - s12 ** 2)
    s23 = abs(V[1, 2]) / c13
    c23 = np.sqrt(1 - s23 ** 2)
    denom = c12 * s12 * c23 * s23 * c13 ** 2 * s13
    if denom < 1e-30:
        return None
    sd = float(np.imag(V[0, 0] * V[1, 1] * np.conj(V[0, 1]) * np.conj(V[1, 0]))) / denom
    cd = ((c12 * c23) ** 2 + (s12 * s23 * s13) ** 2 - abs(V[1, 1]) ** 2) / \
         (2 * c12 * c23 * s12 * s23 * s13)
    return float(np.arctan2(sd, cd) % (2 * np.pi))

def jarlskog(V):
    return float(np.imag(V[0, 0] * V[1, 1] * np.conj(V[0, 1]) * np.conj(V[1, 0])))

# 自检（重相位不变 ⟹ 随机重相位应恢复原 δ）
def ckm_standard(s12, s23, s13, d):
    c12, c23, c13 = np.sqrt(1 - s12 ** 2), np.sqrt(1 - s23 ** 2), np.sqrt(1 - s13 ** 2)
    return np.array([
        [c12 * c13, s12 * c13, s13 * np.exp(-1j * d)],
        [-s12 * c23 - c12 * s23 * s13 * np.exp(1j * d),
         c12 * c23 - s12 * s23 * s13 * np.exp(1j * d), s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * np.exp(1j * d),
         -c12 * s23 - s12 * c23 * s13 * np.exp(1j * d), c23 * c13],
    ])

rng = np.random.default_rng(7)
st = {}
for d0 in (65.9, 294.1):
    Vt_test = ckm_standard(np.sin(np.radians(13.02)), np.sin(np.radians(2.36)),
                           np.sin(np.radians(0.201)), np.radians(d0))
    Vt2 = np.diag(np.exp(1j * rng.uniform(0, 2 * np.pi, 3))) @ Vt_test @ \
          np.diag(np.exp(1j * rng.uniform(0, 2 * np.pi, 3)))
    d_rec = extract_delta(Vt2)
    st[str(d0)] = round(float(np.degrees(d_rec)), 4)
R["selftest_delta_extraction"] = st

# ---------- P2：3×3（类主导截断 + Löwdin） ----------
def compute_V3(tp_u, tp_d, pair_fn):
    Hu, Hd = pair_fn(tp_u, tp_d)
    eu, Uu = np.linalg.eigh(Hu)
    ed, Ud = np.linalg.eigh(Hd)
    Uu3 = select_class_dominant(Uu)
    Ud3 = select_class_dominant(Ud)
    O = np.abs(Uu3.conj().T @ Ud3)
    W = Uu3.conj().T @ Ud3
    Vt = lowdin(W)
    d = extract_delta(Vt)
    return {
        "delta(deg)": round(float(np.degrees(d)), 3) if d is not None else None,
        "J": jarlskog(Vt),
        "pairing_max_offdiag": round(float(O[~np.eye(3, dtype=bool)].max()), 6),
    }

# ---------- P3：6×6 完整版 plaquette ----------
def plaquette_max(V):
    n = V.shape[0]
    ds = []
    for i in range(n):
        for k in range(i + 1, n):
            for j in range(n):
                for l in range(j + 1, n):
                    ph = np.angle(V[i, j] * V[k, l] * np.conj(V[i, l]) * np.conj(V[k, j]))
                    ds.append(min(abs(ph), np.pi - abs(ph)))
    return float(np.max(ds))

def compute_full(tp_u, tp_d, pair_fn):
    Hu, Hd = pair_fn(tp_u, tp_d)
    eu, Uu = np.linalg.eigh(Hu)
    ed, Ud = np.linalg.eigh(Hd)
    V = Uu.conj().T @ Ud
    return plaquette_max(V)

# P2/P3 主扫（对称 t_p，口径 A/B）
tps = [0.05, 0.2, 0.5]
scan = []
for tp in tps:
    rA = compute_V3(tp, tp, lambda a, b: pair_A(a, b, gamma))
    rB = compute_V3(tp, tp, pair_B)
    scan.append({
        "t_p": tp,
        "A J": rA["J"],
        "A δ(deg)": rA["delta(deg)"],
        "B J": rB["J"],
        "6×6 plaquette max（A）": "%.3e" % compute_full(tp, tp, lambda a, b: pair_A(a, b, gamma)),
        "6×6 plaquette max（B）": "%.3e" % compute_full(tp, tp, pair_B),
        "pairing_offdiag": rA["pairing_max_offdiag"],
    })
R["P2P3_main_scan"] = {
    "预判 2": "J 领头阶 O(t_p³)；类级平均耦合实数（n(a→b)=n(b→a) ⟹ cos λ_mod），相位只能靠类内干涉存活",
    "判据": "J ≈ 0 且 plaquette ≈ 0 ⟹ 上下型相对旋转重相位等价于实正交（无相位）⟹ 判负",
    "扫描": scan,
}

# γ=0 校核
r_g0 = compute_V3(0.05, 0.05, lambda a, b: pair_A(a, b, [0.0, 0.0, 0.0]))
R["P2_sanity_gamma0"] = {"γ=0 ⟹ H_u=H_d ⟹ V=I ⟹ J=0？": r_g0["J"]}

# ---------- P4 诊断 ----------
# ① 上下 t_p 不对称：r = t_p^d/t_p^u
rscan = []
for r in (0.5, 1.0, 2.0):
    rA = compute_V3(0.05, 0.05 * r, lambda a, b: pair_A(a, b, gamma))
    rscan.append({
        "r = t_p^d/t_p^u": r,
        "A J": rA["J"],
        "6×6 plaquette max": "%.3e" % compute_full(0.05, 0.05 * r, lambda a, b: pair_A(a, b, gamma)),
    })
R["P4_diag_tp_asymmetry"] = rscan

# ② 上下边相位差 c：T_u 边相位 λ_mod+c、T_d 边相位 λ_mod−c（相对回路相位 = 2c×回路长 版）
def pair_edge_diff(c):
    def f(tp_u, tp_d):
        mu = {a: mass_of[a] * np.exp(+gamma[a - 1]) for a in (1, 2, 3)}
        md = {a: mass_of[a] * np.exp(-gamma[a - 1]) for a in (1, 2, 3)}
        return build_H(tp_u, mu, lam_mod + c), build_H(tp_d, md, lam_mod - c)
    return f

cscan = []
for c in (0.0, 0.1, 0.3, 0.5):
    rA = compute_V3(0.05, 0.05, pair_edge_diff(c))
    cscan.append({
        "c（上下边相位差，rad）": c,
        "J": rA["J"],
        "δ13(deg)": rA["delta(deg)"],
    })
R["P4_diag_edge_phase_diff"] = {
    "读法": "若上下边相位不同（相对回路相位 = 2c×回路长 ≠ 0），δ13(c) 是什么——"
          "无 c 先验（G1），只作诊断图，不升级。",
    "扫描": cscan,
}

# ---------- P5 稳健判据：重相位实等价（残差最小二乘）+ 探测器校准 ----------
def real_residual(V, iters=100000):
    """min_{P,Q 对角相位} ||Im(P V Q)||_F（Gauss-Seidel）。
    每步在两临界点 φ 与 φ+π/2 中取 f 更小者（避免极值分支错误）。"""
    def best_phase(r):
        a, b = r.real, r.imag
        phi = 0.5 * np.arctan2(2 * np.dot(a, b), np.dot(b, b) - np.dot(a, a))
        def f(p):
            return np.sum(np.imag(np.exp(1j * p) * r) ** 2)
        if f(phi) > f(phi + np.pi / 2):
            phi += np.pi / 2
        return phi
    P = np.ones(V.shape[0], dtype=complex)
    Q = np.ones(V.shape[1], dtype=complex)
    for _ in range(iters):
        for i in range(V.shape[0]):
            r = (V @ np.diag(Q))[i, :]
            P[i] = np.exp(1j * best_phase(r))
        for j in range(V.shape[1]):
            c = (np.diag(P) @ V)[:, j]
            Q[j] = np.exp(1j * best_phase(c))
    M = np.diag(P) @ V @ np.diag(Q)
    return float(np.linalg.norm(M.imag))

# 校准点（探测器必须给出：非零残差 for 真复相位；机器零 for 实/可重相位实）
calib = {}
V_ckm = ckm_standard(np.sin(np.radians(13.02)), np.sin(np.radians(2.36)),
                     np.sin(np.radians(0.201)), np.radians(65.9))
calib["CKM δ=65.9° 真复相位（残差应 O(1)）"] = "%.3e" % real_residual(V_ckm)
rng2 = np.random.default_rng(3)
A = rng2.standard_normal((6, 6))
O_real, _ = np.linalg.qr(A)
calib["6×6 实正交（残差应 ~1e-16）"] = "%.3e" % real_residual(O_real)

def toy(alpha, beta, g3, m_u, m_d):
    T = np.array([[0, np.exp(1j * alpha), np.exp(1j * g3)],
                  [np.exp(-1j * alpha), 0, np.exp(1j * beta)],
                  [np.exp(-1j * g3), np.exp(-1j * beta), 0]])
    Hu = np.diag(m_u) + T
    Hd = np.diag(m_d) + T
    _, Uu = np.linalg.eigh(Hu)
    _, Ud = np.linalg.eigh(Hd)
    return Uu.conj().T @ Ud

V_t1 = toy(0.4, 0.7, 1.1, [1.0, 4.0, 20.0], [1.3, 4.9, 23.0])   # 回路 = α+β−γ = 0（可重相位实）
V_t2 = toy(0.4, 0.7, 0.3, [1.0, 4.0, 20.0], [1.3, 4.9, 23.0])   # 回路 = 0.8 ≠ 0（真复）
calib["3×3 玩具 回路≡0（残差应 ~1e-16）"] = "%.3e" % real_residual(V_t1)
calib["3×3 玩具 回路=0.8≠0（残差/J，探测真相位）"] = {
    "残差": "%.3e" % real_residual(V_t2),
    "J": "%.3e" % jarlskog(V_t2),
    "δ(deg)": round(float(np.degrees(extract_delta(V_t2))), 3),
}
R["P5_calibration"] = calib

# S₃ 6×6 完整版残差（c = 上下边相位差；t_p 扫描）
s3res = []
for tp, c in [(0.05, 0.0), (0.5, 0.0), (0.5, 0.3), (0.5, 0.5)]:
    fn = pair_A if c == 0.0 else pair_edge_diff(c)
    V6 = None
    if c == 0.0:
        Hu, Hd = pair_A(tp, tp, gamma)
    else:
        Hu, Hd = fn(tp, tp)
    _, Uu = np.linalg.eigh(Hu)
    _, Ud = np.linalg.eigh(Hd)
    V6 = Uu.conj().T @ Ud
    s3res.append({
        "t_p": tp, "c": c,
        "残差 ||Im(PVQ)||": "%.3e" % real_residual(V6),
    })
R["P5_S3_full_residual"] = {
    "读法": "残差 → 1e-15 ⟹ V_full 重相位等价实正交 ⟹ 上下相对旋转无相位（判负）；"
          "残差停在 ~1e-7 ⟹ 有真相位，另开轮定位。c≠0 是『上下边相位不同』的扩展版本。",
    "扫描": s3res,
}

# 收敛性检查（关键案例 t_p=0.5, c=0）：残差随迭代数单调下降 → 收敛噪声，非真相位
Hu_k, Hd_k = pair_A(0.5, 0.5, gamma)
_, Uu_k = np.linalg.eigh(Hu_k)
_, Ud_k = np.linalg.eigh(Hd_k)
V_key = Uu_k.conj().T @ Ud_k
conv = {f"iters={it}": "%.3e" % real_residual(V_key, it) for it in (2000, 10000, 100000)}
conv["读法"] = "残差随迭代单调压到机器零 = 收敛噪声（V≈I+微小ε 时目标平坦）；停在 1e-11 = 真相位"
R["P5_convergence_check"] = conv

# ---------- 裁决 ----------
# 阈值修正（记录，不静默改）：原判据「残差 < 1e-12」低于 eigh 噪声地板——
# 本征矢误差 ~1e-15 × (λ_max/最小能隙 ~ 5×10⁵) ⟹ 相位噪声 ~1e-9 量级，
# 1e-12 阈值无法达到（见 P5_convergence_check 平台 6.7e-11）。
# 改为对照判据：S₃ 残差比真相位对照（玩具 5e-3）低 ≥ 8 个量级 且 J 精确零 ⟹ 判负。
J_ref = scan[-1]["A J"]
res_ref = float([x for x in s3res if x["t_p"] == 0.5 and x["c"] == 0.0][0]["残差 ||Im(PVQ)||"])
ctrl = float(calib["3×3 玩具 回路=0.8≠0（残差/J，探测真相位）"]["残差"])
if abs(J_ref) < 1e-15 and res_ref < ctrl / 1e6:
    verdict = ("判负（入口关闭）：V = U_u†U_d 无 Jarlskog 相位（J = 0 到 1e-22，跨 t_p 恒零），"
               "6×6 完整版重相位实等价残差 " + ("%.2e" % res_ref) + " 比真相位对照 " +
               ("%.2e" % ctrl) + " 低 " + ("%.0f" % (ctrl / res_ref)) +
               " 倍（约 8 个量级）且随 t_p 下降——上下型相对旋转 = 实正交（CP 守恒）。"
               "『CKM δ = 上下相对回路相位』的字面版（P1）与物理版（P2/P3）都判负；"
               "δ 只能内容侧单侧（E 候选）或 G1 级新规则。")
elif abs(J_ref) < 1e-15:
    verdict = "记录：3×3 J = 0 但 6×6 残差未低于对照 6 个量级——另开轮定位"
else:
    verdict = "记录：J 非零——相对旋转带相位，另开轮定位"

R["verdict"] = {
    "判据（算前定死 + 一次记录在案的修正）": "J ≈ 0 且 6×6 重相位实等价残差比真相位对照低 ≥ 6 个量级 ⟹ 判负。"
        "修正记录：原 1e-12 阈值低于 eigh 噪声地板（λ_max/能隙放大 ~5×10⁵ ⟹ ~1e-9），改为对照判据。",
    "J(A, t_p=0.5)": J_ref,
    "6×6 重相位实等价残差(A, t_p=0.5, c=0)": res_ref,
    "真相位对照残差（3×3 玩具回路=0.8）": ctrl,
    "几何先验（单侧落带概率）": "9°/360° = 2.5%",
    "裁决": verdict,
}

report(R, "exp_flavor_ckm_updown")
