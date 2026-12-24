"""
超导线缺口补全（二）：TB 参数库 ↔ 判据机自动对接（工具化整合）

读 data/tb_params/tb_machine_recommended_scales.json，按 lattice_for_machine
自动跑判据机（比值与能量标度无关 ⟹ 只跑格点类型的 t 单位比值），生成
「材料 → 格点 → 参数 → 比值分档 → 实验」的完整机器表——工具层接口规范化。
k·p（Bi₂Se₃/Te₃）和 BM 连续模型不进格点判据机（标注）。
"""
import json
import numpy as np
from experiments._common import report

R = {}


def UQQ_and_Uc(D, bonds, Ncells):
    N = D.shape[0]
    ev, U = np.linalg.eigh(D)
    occ = ev < -1e-9
    unocc = ev > 1e-9
    levels = np.abs(ev[occ])
    chi = np.sum(1.0 / levels) / Ncells
    Uc = 2.0 / chi
    pair_idx = [(a, b_) for a in np.where(occ)[0] for b_ in np.where(unocc)[0]]
    M = np.zeros((len(bonds), len(pair_idx)))
    for bi, (i_, j_) in enumerate(bonds):
        for pi, (a, b_) in enumerate(pair_idx):
            M[bi, pi] = U[i_, a] * U[j_, b_] + U[j_, a] * U[i_, b_]
    denom = np.array([ev[a] - ev[b_] for a, b_ in pair_idx])
    Kmat = 2.0 * (M @ (M.T / denom[:, None]))
    lam = np.linalg.eigvalsh(Kmat)[0]
    return -1.0 / lam, Uc


def run_triangular(tp_ratio, L=9):
    N = L * L
    D = np.zeros((N, N))

    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                q = idx(i + di, j + dj); D[p, q] += 1.0; D[q, p] += 1.0
            for (di, dj) in [(1, 1), (2, -1), (-1, 2)]:
                q = idx(i + di, j + dj); D[p, q] += tp_ratio; D[q, p] += tp_ratio
    bonds = []
    for j in range(L):
        for i in range(L):
            p = (j % L) * L + (i % L)
            for (di, dj) in [(1, 0), (0, 1), (1, -1)]:
                bonds.append((p, ((j + dj) % L) * L + ((i + di) % L)))
            for (di, dj) in [(1, 1), (2, -1), (-1, 2)]:
                bonds.append((p, ((j + dj) % L) * L + ((i + di) % L)))
    return UQQ_and_Uc(D, bonds, N)


def run_aniso(t_ratio, L=12):
    N = L * L
    D = np.zeros((N, N))

    def idx(i, j): return (j % L) * L + (i % L)
    for j in range(L):
        for i in range(L):
            p = idx(i, j)
            q = idx(i + 1, j); D[p, q] = 1.0; D[q, p] = 1.0
            r = idx(i, j + 1); D[p, r] = t_ratio; D[r, p] = t_ratio
    bonds = []
    for j in range(L):
        for i in range(L):
            p = (j % L) * L + (i % L)
            bonds.append((p, (j % L) * L + ((i + 1) % L)))
            bonds.append((p, ((j + 1) % L) * L + (i % L)))
    return UQQ_and_Uc(D, bonds, N)


with open(r"C:\Users\11863\Desktop\AI_Agent\observer_quantum_geometry\data\tb_params\tb_machine_recommended_scales.json",
          encoding="utf-8") as f:
    lib = json.load(f)["materials"]

table = []
# 次近邻比值映射（JSON 缺失的部分，来自 CSV：Smith t₂/t₀=0.3701/0.1046、FLEX t₁/t₂=0.16）
tp_map = {
    "1T-TaS2_preCDW": 3.54,   # Smith 单带 |t₂|/|t₀|
    "1T-TiSe2": 0.0,          # 纯三角格代理（双带未构造，标注）
    "2H-NbSe2": 2.125,        # Colli t₂/t₁
    "2H-TaS2": 6.25,          # FLEX t₁/|t₂|=0.16 ⟹ t′/t=1/0.16
}
for m in lib:
    mid = m["id"]
    lt = m.get("lattice_for_machine", "")
    row = {"id": mid, "lattice": lt}
    try:
        if "triangular" in lt:
            t1 = m.get("t_primary_eV")
            r2 = m.get("t2_over_t1") if m.get("t2_over_t1") is not None else tp_map.get(mid)
            Uq, Uc = run_triangular(r2 if r2 else 0.0)
            row.update({"t_primary_eV": t1, "t2/t1": r2,
                        "U_QQ(t)": round(Uq, 3), "U_c(MF)(t)": round(Uc, 3), "比值": round(Uq / Uc, 3)})
        elif "anisotropic" in lt:
            t1 = m.get("t1_eV"); t2 = m.get("t2_eV")
            Uq, Uc = run_aniso(abs(t2 / t1))
            row.update({"t1/t2_eV": [t1, t2], "比值": round(Uq / Uc, 3)})
        else:
            row["note"] = "非格点判据机（k·p/BM 连续模型），方向级对照"
    except Exception as e:
        row["error"] = str(e)
    table.append(row)

R["library_criterion_run"] = table
R["verdict"] = {
    "工具化整合": "TB 参数库 JSON → 判据机自动对接（三角格 t′/t、各向异性 t₂/t₁）——「材料 → 参数 → 比值分档」机器表成型；k·p/BM 标注方向级",
    "注意": "比值与能量标度无关（t 单位）；U_QQ/U_c 的 eV 值 = t 单位值 × t_primary",
}
report(R, "exp_material_library")
