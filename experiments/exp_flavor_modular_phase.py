# -*- coding: utf-8 -*-
"""
味结构·模流相位一试（阶段一第 5 件，洞见问题）

洞见问题：「代间耦合 t_p 的复相位是不是模流相位的投影」

判据（AGENTS 第 7 条）：先结构等式、后数值；三问（同一对象？计数对？结构在先？）。
本脚本按结构次序组织：
  §A 对象匹配：λ_mod 复算 + 质量基模流相位平移合法性 + 「代=指数深度」一致性
  §B 复相位谱匹配：链（树）无回路 ⟹ t_p(θ) 严格 θ 无关（相位规范自由）；
     三角回路 ⟹ θ 进谱（相位物理）——「离散链拉不出相位」的精确形式与出路
  §C S₃ Cayley 图回路相位：6 元素 Cayley 图 + 模流边相位 + 规范不变性验证
     （树边相位可消、回路相位不变）；回路相位数值
  §D 全候选对照表：候选相位谱 vs CKM/PMNS δ_CP（含自由度记账）+ 三问裁决
"""
import numpy as np
from experiments._common import report

R = {}

# ================= §A 对象匹配 =================
N = 128
lam_min = 2.0 - 2.0 * np.cos(np.pi / (N + 1))
lam_c = 2.0
ln_ratio = np.log(lam_c / lam_min)
lam_mod = np.log(1.0 / lam_min) - np.log(ln_ratio)

m_lepton = np.array([0.511, 105.658, 1776.86])          # MeV（PDG）
m_quark_u = np.array([2.16, 1270.0, 173000.0])          # MeV（MSbar 2GeV，u,c,t）
m_quark_d = np.array([4.67, 93.4, 4180.0])              # MeV（MSbar 2GeV，d,s,b）

R["A_lambda_mod"] = {
    "N": N,
    "lambda_min = 2-2cos(pi/(N+1))": round(float(lam_min), 10),
    "lambda_c": lam_c,
    "lambda_mod = log(1/lambda_min) - log(log(lambda_c/lambda_min))": round(float(lam_mod), 6),
    "exp(lambda_mod)": round(float(np.exp(lam_mod)), 4),
    "观测 m_mu/m_e": round(float(m_lepton[1] / m_lepton[0]), 4),
    "读法": "e^{lambda_mod} ≈ m_mu/m_e：'代=模流跨度的整数倍'（1.28 质量指数链）的数值一致性",
}

# A2：质量基模流相位平移——模流 σ_t 对任意算子谱 X 给相位 t·ln(x_i/x_j)。
# 质量基相位 = t·ln(m_n/m_m)（t=1）：
phi_12_lepton = np.log(m_lepton[1] / m_lepton[0])
phi_23_lepton = np.log(m_lepton[2] / m_lepton[1])
phi_12_quark_u = np.log(m_quark_u[1] / m_quark_u[0])
phi_23_quark_u = np.log(m_quark_u[2] / m_quark_u[1])
phi_12_quark_d = np.log(m_quark_d[1] / m_quark_d[0])
phi_23_quark_d = np.log(m_quark_d[2] / m_quark_d[1])

R["A2_mass_basis_phases"] = {
    "对象": "模流相位平移到质量基：phi_nm = t·ln(m_n/m_m)，t=1",
    "轻子 phi_12 = ln(m_mu/m_e)": round(float(phi_12_lepton), 4),
    "轻子 phi_23 = ln(m_tau/m_mu)": round(float(phi_23_lepton), 4),
    "夸克上型 phi_12 = ln(m_c/m_u)": round(float(phi_12_quark_u), 4),
    "夸克上型 phi_23 = ln(m_t/m_c)": round(float(phi_23_quark_u), 4),
    "夸克下型 phi_12 = ln(m_s/m_d)": round(float(phi_12_quark_d), 4),
    "夸克下型 phi_23 = ln(m_b/m_s)": round(float(phi_23_quark_d), 4),
    "关键恒等式": "回路相位 = phi_12 + phi_23 + phi_31 = ln(m2/m1)+ln(m3/m2)+ln(m1/m3) = ln(1) = 0（恒等！）",
    "含义": "质量比版回路相位恒 0——非零回路相位只能来自'均匀跨度 lambda_mod'版本（见 §C）",
}

# A3：均匀跨度假定与 Fock 修正的矛盾（诚实记录）
R["A3_uniform_span_caveat"] = {
    "均匀跨度假定": "m_n = e^{lambda_mod·n}（严格指数，每边相位 = lambda_mod）",
    "观测": "m_mu/m_e = 206.77 ≈ e^{lambda_mod}，但 m_tau/m_mu = 16.82 ≠ e^{lambda_mod}",
    "Fock 修正": "M = e^{lambda_mod·N + beta·U + gamma·S}（1.34-1，beta=-phi-½ln6 三代修正）",
    "诚实": "3·lambda_mod 类组合依赖'均匀跨度'假设，与三代 Fock 修正不一致——记为候选裂缝",
}

# ================= §B 复相位谱匹配 =================
# 设定：H = diag(λ) + t_p·(e^{iθ}·V_dir + e^{-iθ}·V_dir†)，V_dir = 上三角（有向跳变）
# 链（开链 1-2-...-N 最近邻 = 树，无回路）vs 三角（加一条边闭合 3-循环）

def open_chain_D(Nd):
    A = np.zeros((Nd, Nd))
    for k in range(Nd - 1):
        A[k, k + 1] = 1.0
        A[k + 1, k] = 1.0
    return A

def build_hermitian_H(tp, theta, V_dir, D):
    """H = D + tp(e^{iθ}V_dir + e^{-iθ}V_dir†)，D 对角谱。"""
    Vh = np.exp(1j * theta) * V_dir + np.exp(-1j * theta) * V_dir.conj().T
    return np.diag(D) + tp * Vh

def edge_gap_eig(H):
    e = np.linalg.eigvalsh(H)
    return e[-1] - e[-2]

# B1 链（树）：V_dir = 上三角最近邻，N=40 观察者态谱
N_B = 40
lam_chain = np.sort(np.linalg.eigvalsh(open_chain_D(N_B)))[::-1]
d0 = lam_chain[0] - lam_chain[1]
V_dir_chain = np.zeros((N_B, N_B))
for k in range(N_B - 1):
    V_dir_chain[k, k + 1] = 1.0

def solve_tp_theta(theta, mode="A"):
    """复相位下解谱匹配（差加倍口径）：λ̃1−λ̃2 = 2d0。返回 t_p。"""
    def g(tp):
        gap = edge_gap_eig(build_hermitian_H(tp, theta, V_dir_chain, lam_chain))
        return gap - 2 * d0
    lo, hi = 0.0, 0.2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

theta_scan = [0.0, 0.3, 0.6, 0.9, 1.2, 1.5, np.pi / 2, np.pi / 3, 2.0, 2.5]
tp_chain_theta = [solve_tp_theta(th) for th in theta_scan]
R["B1_tree_phase_gauge_free"] = {
    "构造": "H = diag(λ) + t_p(e^{iθ}V_dir + e^{-iθ}V_dir†)，V_dir=上三角最近邻（链=树，无回路）",
    "谱匹配解 t_p(θ)": {str(round(th, 3)): round(float(tp), 8) for th, tp in zip(theta_scan, tp_chain_theta)},
    "结论": "t_p(θ) 不依赖 θ（10 个 θ 全同）——树（无回路）的边相位可被顶点重相位吸收，谱匹配钉不住相位",
    "结构命题": "「离散链拉不出相位」的精确形式：树规范自由 ⟹ t_p 相位是模空间",
}

# B2 三角（3 循环回路）：3 点，V_dir = 1→2、2→3、3→1（回路）
N_tri = 3
lam_tri = np.array([3.0, 1.0, -1.0])  # 任意 3 能级
d0_tri = lam_tri[0] - lam_tri[1]
V_dir_tri = np.zeros((3, 3))
V_dir_tri[0, 1] = 1.0
V_dir_tri[1, 2] = 1.0
V_dir_tri[2, 0] = 1.0  # 闭合回路

def solve_tp_tri(theta):
    def g(tp):
        gap = edge_gap_eig(build_hermitian_H(tp, theta, V_dir_tri, lam_tri))
        return gap - 2 * d0_tri
    lo, hi = 0.0, 500.0
    if g(hi) < 0:
        return None  # 无解：gap 上限达不到 2d0
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

tp_tri_theta = [solve_tp_tri(th) for th in theta_scan]
R["B2_loop_phase_physical"] = {
    "构造": "同 B1，但 3 点三角（1→2→3→1 闭合 3-循环回路）",
    "谱匹配解 t_p(θ)": {str(round(th, 3)): (round(float(tp), 6) if tp is not None else "无解（gap 上限 < 2d0）")
                          for th, tp in zip(theta_scan, tp_tri_theta)},
    "结论": "t_p(θ) 依赖 θ——回路相位进谱、规范不变。θ=π/3（=ζ₆ 颜色步长）处谱匹配无解（gap 上限 2.31 < 目标 8）——记录观察不解读",
}

# ================= §C S₃ Cayley 图回路相位 =================
# S₃ = {e, (12), (13), (23), (123), (132)}，生成元 {(12), (123)}
# Cayley 图：右乘生成元的邻接。3-循环 (123) 的三次幂 = e ⟹ 回路 e→(123)→(132)→e
# 每边相位 = ±lambda_mod（模流跨度，按代阶方向），回路相位 = 3·lambda_mod

import itertools
perms = list(itertools.permutations([0, 1, 2]))  # 6 个，按 S₃
def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(3))
def perm_inv(p):
    return tuple(p.index(i) for i in range(3))
def perm_order(p):
    q = p
    for n in range(1, 7):
        if q == (0, 1, 2):
            return n
        q = perm_mul(q, p)
    return 6

e = (0, 1, 2)
s12 = (1, 0, 2)               # (12) 转置
r123 = (1, 2, 0)               # (123)
gens = [s12, r123]
# Cayley 邻接（右乘生成元）：g -> g·gen
idx = {p: i for i, p in enumerate(perms)}
adj = {i: {} for i in range(6)}
for gi, g in enumerate(perms):
    for gen in gens:
        h = perm_mul(g, gen)
        adj[gi][idx[h]] = gen

# 质量按阶：阶1 → m1、阶2 → m2、阶3 → m3
order_of = [perm_order(p) for p in perms]
mass_of = {1: 1.0, 2: np.exp(lam_mod), 3: np.exp(2 * lam_mod)}  # 均匀跨度（m_n = e^{λ_mod·n}）

# 边相位：g -> g·gen 的相位 = +lambda_mod（沿代阶方向，右乘 (123) 是升阶方向，右乘 (12) 相位 = ?）
# 只给 3-循环边（gen=r123）配模流相位 lambda_mod；转置边（gen=s12）相位 0（转置=号差面不沿尺度）。
def build_S3_H(tp, phases=None):
    """6×6 Cayley 图哈密顿量。phases: dict (i,j)->相位（有向边 i→j）。
    默认 r123 边相位 +lambda_mod、s12 边 0（转置不改阶，质量按阶指数化）。
    有向边：H[i,j] += tp·e^{iφ}，H[j,i] += tp·e^{−iφ}（对所有 i→j 边，不筛 j>i）。"""
    H = np.zeros((6, 6), dtype=complex)
    for i in range(6):
        H[i, i] = mass_of[order_of[i]]
    for i in range(6):
        for j, gen in adj[i].items():
            if phases is not None:
                phi = phases[(i, j)]
            else:
                phi = lam_mod if gen == r123 else 0.0
            H[i, j] = H[i, j] + tp * np.exp(1j * phi)
            H[j, i] = H[j, i] + tp * np.exp(-1j * phi)
    return H

# C1 回路元素识别：e -> r -> r² -> e（3-循环回路）
r_edges = []
g = e
path = []
for step in range(3):
    h = perm_mul(g, r123)
    path.append((idx[g], idx[h]))
    g = h
assert g == e
R["C1_three_cycle_path"] = {
    "S3 元素数": 6,
    "3-循环回路 e->(123)->(132)->e 的边（有向）": path,
    "回路相位 = 3·lambda_mod": round(float(3 * lam_mod), 6),
    "3·lambda_mod mod 2pi（rad）": round(float(3 * lam_mod % (2 * np.pi)), 6),
    "3·lambda_mod mod 2pi（deg）": round(float(np.degrees(3 * lam_mod % (2 * np.pi))), 3),
}

# C2 规范不变性验证：顶点重相位 D=diag(e^{iχ_g}) 变换 H → D†HD。
# 树边（转置边）相位可被 χ 吸收；回路相位不变。
# 验证：给所有有向边加任意相位，回路不变量 = Σ 回路有向边相位（mod 2π），
# 在顶点重相位下不变。
def gauge_invariant_loop(H_phases, path):
    return sum(H_phases[x] for x in path) % (2 * np.pi)

# 随机相位赋值 + 随机规范变换，验证回路和不变
rng = np.random.default_rng(42)
results = []
for trial in range(20):
    # 随机边相位（每条有向边 i→j 一个）
    ph = {}
    for i in range(6):
        for j, gen in adj[i].items():
            ph[(i, j)] = rng.uniform(0, 2 * np.pi)
    loop_before = gauge_invariant_loop(ph, path)
    # 随机顶点重相位：ph(i→j) → ph(i→j) + χ_i − χ_j
    chi = {i: rng.uniform(0, 2 * np.pi) for i in range(6)}
    ph_gauge = {}
    for i in range(6):
        for j, gen in adj[i].items():
            ph_gauge[(i, j)] = (ph[(i, j)] + chi[i] - chi[j]) % (2 * np.pi)
    loop_after = gauge_invariant_loop(ph_gauge, path)
    results.append(abs(loop_before - loop_after) < 1e-9)
R["C2_gauge_invariance"] = {
    "命题": "回路相位和 = Σ 回路边相位（mod 2π）在顶点重相位（D=diag(e^{iχ})）下不变；树边相位可被完全吸收",
    "20 次随机规范变换回路和不变": all(results),
    "回路相位（结构值，3-循环边各 lambda_mod）": round(float(3 * lam_mod % (2 * np.pi)), 6),
}

# C3 谱验证：S₃ Cayley 图哈密顿量的谱是否依赖回路相位（对照：回路相位 0 vs 3λ_mod）
H_loop0 = build_S3_H(0.05, phases={(i, j): 0.0 for i in range(6) for j in adj[i]})
H_loop3 = build_S3_H(0.05, phases=None)  # r123 边 = λ_mod
spec0 = np.sort(np.linalg.eigvalsh(H_loop0))
spec3 = np.sort(np.linalg.eigvalsh(H_loop3))
R["C3_spectrum_depends_on_loop"] = {
    "回路相位 0 的谱（t_p=0.05）": [round(float(x), 4) for x in spec0],
    "回路相位 3λ_mod 的谱（t_p=0.05）": [round(float(x), 4) for x in spec3],
    "谱是否依赖回路相位": bool(np.max(np.abs(spec0 - spec3)) > 1e-6),
    "最大谱差": round(float(np.max(np.abs(spec0 - spec3))), 8),
}

# ================= §D 全候选对照表 + 三问裁决 =================
# 实验数据
delta_cqm_pdg = 68.8  # deg（PDG 2024：68.4-68.8；这里用 68.8±4.5）
delta_cqm_rad = np.radians(delta_cqm_pdg)
delta_cqm_sig = np.radians(4.5)
delta_pmns_deg = 197.0   # NuFIT 5.3 NO 中心
delta_pmns_rad = np.radians(delta_pmns_deg)
delta_pmns_sig = np.radians(25.0)  # 1σ 宽（诚实：PMNS δ 约束很宽）

# 候选相位（结构等式族，全部列出）
cands = {
    "回路相位 3λ_mod mod 2π（S₃ 3-循环，本脚本 §C）": 3 * lam_mod % (2 * np.pi),
    "链边相位 λ_mod mod 2π（树边，规范可消 → 非物理 δ）": lam_mod % (2 * np.pi),
    "颜色 3-循环步长投影 λ_mod mod 2π/3（s^{1/3}=ζ₆ 步长）": lam_mod % (2 * np.pi / 3),
    "29.2 链 λ_mod − ln7": (lam_mod - np.log(7.0)) % (2 * np.pi),
    "质量比 ln(m_tau/m_mu)": phi_23_lepton % (2 * np.pi),
    "2π − ln(m_tau/m_mu)": (2 * np.pi - phi_23_lepton) % (2 * np.pi),
    "质量比 ln(m3/m1) 轻子 mod 2π": np.log(m_lepton[2] / m_lepton[0]) % (2 * np.pi),
    "夸克上下型相位差 ln29.2（上-下 ln 比）": np.log(29.2) % (2 * np.pi),
}

rows = []
for name, val in cands.items():
    d_cqm = abs(val - delta_cqm_rad)
    d_pmns = abs(val - delta_pmns_rad)
    rows.append({
        "候选": name,
        "值(rad)": round(float(val), 4),
        "值(deg)": round(float(np.degrees(val)), 2),
        "vs CKM δ(68.8°)差(deg)": round(float(np.degrees(d_cqm)), 2),
        "vs PMNS δ(197°)差(deg)": round(float(np.degrees(d_pmns)), 2),
        "CKM 1σ(±4.5°)内": bool(d_cqm < delta_cqm_sig),
        "PMNS 1σ(±25°)内": bool(d_pmns < delta_pmns_sig),
    })
R["D_candidate_table"] = {
    "数据": {
        "CKM δ_CP": "68.8° ± 4.5° (PDG)",
        "PMNS δ_CP": "197° ± ~25° (NuFIT 5.3 NO，宽)",
    },
    "对照表": rows,
}

# 自由度记账：k·λ_mod mod 2π，k=1..11，落在 PMNS/CKM 1σ 带内的个数
ks = np.arange(1, 12)
kvals = (ks * lam_mod) % (2 * np.pi)
hits_pmns = [(int(k), round(float(abs(v - delta_pmns_rad) / delta_pmns_sig), 2))
             for k, v in zip(ks, kvals) if abs(v - delta_pmns_rad) < delta_pmns_sig]
hits_cqm = [(int(k), round(float(abs(v - delta_cqm_rad) / delta_cqm_sig), 2))
            for k, v in zip(ks, kvals) if abs(v - delta_cqm_rad) < delta_cqm_sig]
R["D_dof_accounting"] = {
    "族 k·λ_mod mod 2π（k=1..11）落在 PMNS 1σ 带内的 (k, 差/σ)": hits_pmns,
    "族 k·λ_mod mod 2π（k=1..11）落在 CKM 1σ 带内的 (k, 差/σ)": hits_cqm,
    "读法": "k=3 差 0.002σ（强命中，有 S₃ 3-循环回路结构背书）；k=10 差 0.80σ（弱命中、无独立结构背书）。"
           "CKM 族内零命中。命中率 2/11（若 k 均匀随机）不算强——k=3 的强度来自结构前见而非命中率。",
}

# ================= §F 无之均匀口径（王超纠正：均匀=无之均匀，非均匀与不均匀的对立） =================
# 边相位不应有偏好区分（"转置边 0、3-循环边 λ_mod"是外部规定）；
# 无之均匀 = 无外部观察者 ⟹ 无偏好 ⟹ 无标度 ⟹ 所有边同相位 λ_mod。
# 回路相位 = 回路长 × λ_mod = 绕数 × λ_mod——与幅度面 e^{阶×λ_mod} 平行的相位面。

def build_S3_H_uniform(tp, phase):
    """全边无偏好口径：所有生成元边相位 = phase（同一无标度对象）。"""
    H = np.zeros((6, 6), dtype=complex)
    for i in range(6):
        H[i, i] = mass_of[order_of[i]]
    for i in range(6):
        for j, gen in adj[i].items():
            H[i, j] = H[i, j] + tp * np.exp(1j * phase)
            H[j, i] = H[j, i] + tp * np.exp(-1j * phase)
    return H

# F1 基本回路族：s²（2 边）、r³（3 边）、(sr)³（6 边）
def cycle_path(start, word):
    """沿 Cayley 字（生成元序列）走的回路，返回有向边序列。"""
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
p_sr4 = cycle_path(0, [s12, r123, s12, r123])  # (sr)²=e（sr 是转置，阶 2）

def loop_phase_uniform(path):
    return (len(path) * lam_mod) % (2 * np.pi)

R["F1_loop_family"] = {
    "口径": "无之均匀：所有生成元边同相位 λ_mod（无偏好，无 r/s 之分）",
    "回路族": {
        "s² 回路（2 边）：2λ_mod mod 2π（deg）": round(float(np.degrees(loop_phase_uniform(p_s2))), 3),
        "r³ 回路（3 边）：3λ_mod mod 2π（deg）": round(float(np.degrees(loop_phase_uniform(p_r3))), 3),
        "(sr)² 回路（4 边）：4λ_mod mod 2π（deg）": round(float(np.degrees(loop_phase_uniform(p_sr4))), 3),
    },
    "结构读法": "回路相位 = 回路长 × λ_mod = 绕数 × λ_mod——与幅度面质量 e^{阶×λ_mod}（1.28）平行："
               "『阶×λ_mod』结构的幅度面（质量）与相位面（回路相位 mod 2π）",
}

# F2 规范不变性（全边口径）
results_u = []
for trial in range(20):
    ph = {(i, j): rng.uniform(0, 2 * np.pi) for i in range(6) for j in adj[i]}
    loop_before = gauge_invariant_loop(ph, p_r3)
    chi = {i: rng.uniform(0, 2 * np.pi) for i in range(6)}
    ph_gauge = {(i, j): (ph[(i, j)] + chi[i] - chi[j]) % (2 * np.pi)
                for i in range(6) for j in adj[i]}
    loop_after = gauge_invariant_loop(ph_gauge, p_r3)
    results_u.append(abs(loop_before - loop_after) < 1e-9)
R["F2_gauge_invariance_uniform"] = {
    "全边口径 r³ 回路 20 次随机规范变换不变": all(results_u),
}

# F3 谱依赖（全边口径：回路相位 0 vs 3λ_mod）
H_u0 = build_S3_H_uniform(0.05, 0.0)
H_u3 = build_S3_H_uniform(0.05, lam_mod)
spec_u0 = np.sort(np.linalg.eigvalsh(H_u0))
spec_u3 = np.sort(np.linalg.eigvalsh(H_u3))
R["F3_spectrum_uniform"] = {
    "回路相位 0 vs 3λ_mod（全边口径）谱是否不同": bool(np.max(np.abs(spec_u0 - spec_u3)) > 1e-6),
    "最大谱差": round(float(np.max(np.abs(spec_u0 - spec_u3))), 8),
}

# F4 主结果存活确认 + 两个 δ 分属两侧
delta_pmns_deg_2 = 197.0
delta_cqm_deg_2 = 68.8
R["F4_two_sides"] = {
    "图景": "相位对象二分：跨度侧（无之均匀 λ_mod，无标度对象）vs 内容侧（颜色 ζ₆=60° 步长，1.32-5 坐实）",
    "跨度侧 r³ 回路 = 3λ_mod mod 2π": round(float(np.degrees(loop_phase_uniform(p_r3))), 2),
    "vs PMNS δ_CP": f"{delta_pmns_deg_2}°（差 {round(abs(float(np.degrees(loop_phase_uniform(p_r3))) - delta_pmns_deg_2), 2)}°）——轻子无色，内容侧无相位，只剩跨度侧",
    "内容侧 λ_mod mod 2π/3（颜色步长投影）": round(float(np.degrees(lam_mod % (2 * np.pi / 3))), 2),
    "vs CKM δ_CP": f"{delta_cqm_deg_2}°（差 {round(abs(float(np.degrees(lam_mod % (2*np.pi/3))) - delta_cqm_deg_2), 2)}°）——夸克带色，内容侧有相位",
    "结构前见": "轻子无色无劈裂（γ=0）、夸克带色带劈裂（1.16/1.34-1 坐实）——两侧分配有独立结构背书，非为命中而分配",
    "诚实": "仍是后验对照（δ 数据在前），分配逻辑有前见但命中仍是单点；宽带不升级",
}

# ================= 三问裁决（结构化） =================
R["E_adjudication"] = {
    "问① 同一对象？": {
        "模流相位（λ_mod 谱）与代间耦合（S₃ 代空间）的桥": "m_n = e^{λ_mod·n}（1.28 坐实）把'代阶 n'与'模流跨度 λ_mod'组合在同一对象（质量）上",
        "无之均匀修正（王超 2026-12-28）": "λ_mod 不是外部网格间距，是无标度对象（尺度不变 ρ=C/λ 的对数跨度）；边相位 = λ_mod（所有边无偏好同相位）是无外部观察者的推论，不是'均匀假设'。Fock β/γ 修正的是内容（幅度谱），不是跨度（相位）——'均匀 vs 不均匀'的对立是外部观察者框架，对象混淆。",
        "判定": "桥成立；原'裂缝'是对象混淆（跨度侧 vs 内容侧），非真裂缝",
    },
    "问② 计数对？": {
        "S₃ 元素 6、共轭类 3、3-循环回路长 3": "群论计数无误（本脚本 permutation 显式构造）",
        "物理相位自由度": "树边相位可规范掉（§B1 坐实），只回路相位物理——3×3 混合矩阵 1 个物理 δ 与 1 个回路不变量计数相符",
        "判定": "计数对",
    },
    "问③ 先结构还是先数？": {
        "时间序": "λ_mod（2026-10-03）、S₃ 代结构（2026-10）、(ρ^i)³=s（2026-12-13）全部先于本脚本；PMNS/CKM δ 是公开数据",
        "结构先行的部分": "『树无相位、回路有相位』（§B1/B2 本轮新证）+ 回路相位=绕数×λ_mod（=阶×λ_mod 的相位面，与 1.28 幅度面平行）+ 两侧分配（轻子无色/夸克带色 1.16 前见）",
        "后见风险": "『mod 2π』约定 + 两侧分配仍是后验对照；k=10 弱命中、6λ_mod 巧合提醒单点命中不升级；PMNS δ 带太宽（±25°）",
        "判定": "PMNS δ（跨度侧）与 CKM δ（内容侧）各有一个结构归属【候选】——图景闭合度提升，但命中仍是单点、带宽；不坐实",
    },
    "总判": "『t_p 复相位 = 模流相位的投影』在无之均匀口径下获得完整形式：树边相位规范自由（§B1 严格）、"
           "边相位 = λ_mod（无偏好推论，非均匀假设）、回路相位 = 绕数 × λ_mod（与幅度面 e^{阶×λ_mod} 平行）、"
           "r³ 回路 = 3λ_mod mod 2π = 197.1° ≈ PMNS δ_CP（差 0.06°）；CKM δ 归内容侧（λ_mod mod 2π/3 = 65.7°，差 3.1°=0.7σ）。"
           "两侧分配有结构前见（轻子无色/夸克带色），但均为后验单点对照、PMNS 带宽（±25°）——按 AGENTS 第 7 条：候选档，"
           "结构松动度 = 弱偏中（机制形式完整：相位只能从 S₃ 回路来；数值层未闭环）。不判否证、不判坐实。",
}

report(R, "exp_flavor_modular_phase")
