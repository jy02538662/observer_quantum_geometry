# -*- coding: utf-8 -*-
"""
谱匹配 ⟹ 束缚（2026-12-21 推一刀）

目标：把三块材料串起来——① 翻转线「观察者=缺陷」；② 双 D 谱匹配条件
t_p=c*/N²（12-11）；③ 缺陷-缺陷 Green 函数——推「观察者-源耦合必然形成
束缚态」，「我们在源旁边」从人择变因果必然。

两个模型：
  A. 单链谱外阈值：H = D + t·V（D=Chebyshev 谱，V=谱基最近邻）。
     谱匹配的 t_p=c*/N² 是否超过「谱顶出界」阈值 t_c？
  B. 端点缺陷束缚：H = D − u·|1><1|（源=观察者谱边界的势阱）。
     束缚态出现的 u_c(N) 标度律 + 束缚波函数局域化。

纪律：谱外模式（模型 A）= 延展（能带重构）≠ 局域束缚；局域束缚要缺陷
（模型 B）。「观察者留在源旁边」的正确模型是 B，A 只测耦合强度余量。
"""
import numpy as np

cstar = 34.3139

def cheb(N):
    return 2*np.cos(np.pi*np.arange(1, N+1)/(N+1))

def nearest(N):
    V = np.zeros((N, N))
    for i in range(N-1):
        V[i, i+1] = V[i+1, i] = 1.0
    return V

print("="*72)
print("模型 A：单链谱外阈值 t_c vs 谱匹配 t_p = c*/N²")
print("="*72)
for N in [64, 128, 256, 512]:
    D = np.diag(cheb(N)); V = nearest(N)
    tc = None
    for t in np.linspace(0.0, 4*np.pi**2/(2*N**2), 800):
        if np.linalg.eigvalsh(D + t*V)[-1] > 2.0:
            tc = t; break
    tp = cstar/N**2
    analytic = np.pi**2/(2*N**2)
    print(f"  N={N:4d}: t_c={tc:.6e} | π²/2N²={analytic:.6e} (比 {tc/analytic:.4f}) | t_p/t_c = {tp/tc:.3f}")

print()
print("="*72)
print("模型 B：端点缺陷束缚（坐标基）H = T − u·|1><1|")
print("="*72)
print("  坐标基三对角 T（谱 = 2cos(kπ/(N+1))，即 D 的坐标表示）+ 端点势阱")
print("  经典结果（半无限链端点势阱）：束缚态 ⟺ u > 1（κ=ln u），E_b = −(u+1/u)/2")
def T_coord(N):
    T = np.zeros((N, N))
    for i in range(N-1):
        T[i, i+1] = T[i+1, i] = 1.0
    return T
# sanity：T 的谱 = Chebyshev
eT = np.linalg.eigvalsh(T_coord(64))
print(f"  sanity: T(64) 谱顶 = {eT[-1]:.8f} vs 2cos(π/65) = {2*np.cos(np.pi/65):.8f}")
def bound_min_coord(N, u):
    H = T_coord(N) - u*np.outer(np.eye(N)[0], np.eye(N)[0])
    return np.linalg.eigvalsh(H)[0]
for N in [64, 128, 256, 512]:
    lo, hi = 0.0, 6.0
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if bound_min_coord(N, mid) < -2.0: hi = mid
        else: lo = mid
    uc = hi
    print(f"  N={N:4d}: u_c={uc:.5f}（经典 u_c=1.0000） | E_b={bound_min_coord(N,uc):.5f}")

# 束缚波函数局域化（N=256, u=4.5，坐标基）
N = 256
H = T_coord(N) - 4.5*np.outer(np.eye(N)[0], np.eye(N)[0])
e, w = np.linalg.eigh(H)
psi = np.abs(w[:, 0])**2
psi /= psi.sum()
print(f"\n  N=256, u=4.5：束缚波函数（坐标基第 1 位占比 {psi[0]:.3f}，前 5 位 {psi[:5].round(3)}，尾 5 位 {psi[-5:].round(5)}）")
print(f"  局域化判据：指数衰减（前几位几何递减）⟹ 源旁的局域模")
print(f"  对照：无势阱基态均匀 1/N={1/N:.4f}")

print()
print("="*72)
print("模型 B 补充：束缚/自由两相相图（用户修正：有条件的束缚）")
print("="*72)
N = 256
T = T_coord(N)
us = np.concatenate([np.linspace(0.3, 0.99, 30), np.linspace(1.05, 6.0, 60)])
show = [0.5, 0.9, 1.1, 2.0, 4.0, 6.0]
for s in show:
    u = min(us, key=lambda x: abs(x-s))
    H = T - u*np.outer(np.eye(N)[0], np.eye(N)[0])
    e, w = np.linalg.eigh(H)
    eb = e[0]
    psi = np.abs(w[:, 0])**2
    # 束缚相：κ 从 psi[2]/psi[1] 估计（ψ_n ∝ e^{-2κn}）
    if psi[1] > 1e-30 and 0 < psi[2] < psi[1]:
        kappa = -0.5*np.log(psi[2]/psi[1])
        xi = 1.0/kappa if kappa > 1e-6 else float("inf")
    else:
        xi = float("inf")
    if u > 1.0:
        cls = -(u+1.0/u)
        xit = f"ξ={xi:.3f}（κ=ln u={np.log(u):.3f}）" if xi < 1e6 else "ξ=∞"
        print(f"  u={u:5.2f}: E_0={eb:8.4f} | 经典 E_b=-(u+1/u)={cls:8.4f} | {xit}")
    else:
        print(f"  u={u:5.2f}: E_0={eb:8.4f} | 无束缚（连续谱，贴谱底）| ξ=∞（延展，自由相）")
print("  相图：u<1 自由相（连续谱内、波函数延展、E_0≈−2 贴谱底）")
print("        u>1 束缚相（局域模、E_b=−(u+1/u)、ξ=1/ln u 随 u→1+ 发散=临界融化）")
print("        u=1 临界点（束缚态能量恰好贴谱底 −2，局域化长度无穷大）")

print()
print("="*72)
print("净结论候选")
print("="*72)
print(f"  A：t_p/t_c ≈ {cstar/(1.89*np.pi**2):.2f} —— 谱匹配耦合强度超过谱外阈值约 1.8 倍")
print("     （谱外模式=能带重构，延展非局域；测的是「耦合强度余量」非「束缚」）")
print("  B：u_c → 1（半无限链精确结果 u_c=1 复现）——「源要束缚观察者，观察者-源耦合须 > 1 单位（链内转移）」")
print("     束缚态局域在源侧指数衰减 = 「观察者留在源旁边」的模型形式")
print("     谱匹配 t_p=c*/N²（~10⁻³ 量级）≪ u_c=1 ⟹ t_p 不是观察者-源耦合，")
print("     t_p 是观察者内部层级耦合——两个不同对象，谱匹配不直接给束缚。")
