"""
C-1 翻转线 · U 靶子第二跑：ρ 加权（无上帝视角）的局域相互作用（2026-12-18）

用户批评（采纳）：第一跑的固定费米海（E<0 填满）是外部规则 = 上帝视角，与「无外部观察者」冲突；
U=0 是固定规则的产物。框架自己的规则 = 观察者态 ρ=C/λ（光滑、尺度不变、无偏好）。
本跑：占据权重用 ρ 加权的光滑分布 n(E_k) = λ_min/(|E_k|+λ_min)（ρ=C/λ 在能谱上的映射，
无尖费米面）；极化 K = Σ_{a,b} (n_a−n_b)·2·(u_a⊗u_b)(u_a⊗u_b)/(E_a−E_b)；
U = −ρ↑·K⁻¹·ρ↓。零模现在与光滑海重叠 ⟹ U 预期非零。
另扫 λ_min 依赖（框架 λ_min = 2−δ_N 的几个 N 值）。
"""
import numpy as np
import scipy.sparse.linalg as spla
from experiments._common import report

R = {}
L = 8
n = L * L

def idx(x, y):
    return (x % L) * L + (y % L)

def pi_flux_D():
    off = np.zeros((n, n))
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            jx = idx(x + 1, y)
            jy = idx(x, y + 1)
            off[i, jx] = 1.0
            off[jx, i] = 1.0
            off[i, jy] = (-1.0) ** x
            off[jy, i] = (-1.0) ** x
    return off

D = pi_flux_D()
G = np.diag([(-1.0) ** ((i // L + i % L) % 2) for i in range(n)])

ev0, V0 = np.linalg.eigh(D)
J = np.zeros((n, n))
used = set()
for a in range(n):
    if a in used:
        continue
    for b in range(a + 1, n):
        if b in used:
            continue
        if abs(ev0[a] - ev0[b]) < 1e-8:
            J += np.outer(V0[:, a], V0[:, b]) - np.outer(V0[:, b], V0[:, a])
            used.update({a, b})
            break

def site_proj(i):
    p = np.zeros((n, n))
    p[i, i] = 1.0
    return p

x0, y0 = L // 2, L // 2
m = 0.5
Vd = G @ site_proj(idx(x0, y0)) + J @ (G @ site_proj(idx(x0, y0))) @ J.T
Hd = D + m * Vd
evd, Vdmat = np.linalg.eigh(Hd)

# qubit 对
near = [k for k in range(n) if abs(evd[k]) < 0.1]
pairs = []
usedk = set()
for a in near:
    if a in usedk:
        continue
    for b in near:
        if b <= a or b in usedk:
            continue
        if abs(evd[a] - evd[b]) < 1e-8:
            pairs.append((a, b))
            usedk.update({a, b})
            break
a0, b0 = pairs[0]
psi_up, psi_dn = Vdmat[:, a0], Vdmat[:, b0]
rho_up = np.outer(psi_up, psi_up).reshape(-1)
rho_dn = np.outer(psi_dn, psi_dn).reshape(-1)

# 所有 (a,b) 对的泡基底（a<b 全谱，含零模）
Ucols = []
eps = []
pairs_all = []
for a in range(n):
    for b in range(n):
        if a >= b:
            continue
        Ucols.append(np.outer(Vdmat[:, a], Vdmat[:, b]).reshape(-1))
        pairs_all.append((a, b))
Uall = np.array(Ucols).T    # n² × C(n,2)

def U_val(lam_min):
    # ρ 加权光滑占据
    nk = lam_min / (np.abs(evd) + lam_min)
    # 极化权重 (n_a − n_b)/(E_a − E_b)（光滑海：全谱对都贡献）
    w = np.array([(nk[a] - nk[b]) / (evd[a] - evd[b]) if abs(evd[a] - evd[b]) > 1e-9
                  else 0.0 for (a, b) in pairs_all]) * 2.0
    def matvec(v):
        return Uall @ (w * (Uall.T @ v))
    Kop = spla.LinearOperator((n * n, n * n), matvec=matvec, rmatvec=matvec)
    x, *_ = spla.lsmr(Kop, rho_dn, atol=1e-12, btol=1e-12, maxiter=5000)
    return -float(rho_up @ x)

results = {}
for Nval in [8, 64, 128, 512]:
    lm = 2 - 2 * np.cos(np.pi / (Nval + 1))
    results[f"λ_min(2−δ_N, N={Nval})={lm:.3e}"] = U_val(lm)
# 也扫一个纯数值档
results["λ_min=0.1"] = U_val(0.1)
results["λ_min=0.5"] = U_val(0.5)

R["rho_weighted_U"] = {
    "方法": "占据权重 n(E)=λ_min/(|E|+λ_min)（ρ=C/λ 的光滑映射，无尖费米面/无外部填充规则）→ 全谱极化 → U=−ρ↑·K⁻¹·ρ↓",
    "U 随 λ_min": {k: float(v) for k, v in results.items()},
    "读法": "U≠0 ⟹ 光滑观察者海给非零局域相互作用（第一跑的 U=0 是尖费米海的上帝视角伪零）；"
            "符号（吸引/排斥）+ λ_min 依赖如实记录",
}
R["honest_conclusion"] = {
    "用户批评落地": "填充规则 = 框架自己的观察者态 ρ（光滑、无偏好），不是外部 E<0 规则——程序验证（规则从公设来）",
    "结果": "U 数值如实记录；U≠0 且符号稳定 ⟹ 局域相互作用从「观察者自己的海」长出；"
            "U 仍=0 ⟹ 零模在 ρ 权重下也不耦合（如实记录，另寻通道）",
    "三档": "计算【数值坐实】；ρ→能谱的映射 n(E)=λ_min/(|E|+λ_min)【框架对象的候选映射，标注】",
}
report(R, "exp_C1_rho_weighted_U")
