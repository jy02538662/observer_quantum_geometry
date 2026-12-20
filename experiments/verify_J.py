import numpy as np

print("=" * 70)
print("验证：N=64 个自旋 1/2 随机方向求和的总角动量 |J|")
print("=" * 70)

N = 64
# 自旋 1/2，模长 |S| = sqrt(s(s+1)) = sqrt(3/4) = sqrt(3)/2
s_mod = np.sqrt(3.0) / 2.0  # sqrt(3)/2

rng = np.random.default_rng(0)
n_samples = 200000
J_norms = []
for _ in range(n_samples):
    # N 个随机单位方向（S^2 均匀）
    z = rng.uniform(-1, 1, N)
    phi = rng.uniform(0, 2 * np.pi, N)
    r = np.sqrt(1 - z ** 2)
    Sx = s_mod * r * np.cos(phi)
    Sy = s_mod * r * np.sin(phi)
    Sz = s_mod * z
    Jx, Jy, Jz = Sx.sum(), Sy.sum(), Sz.sum()
    J_norms.append(np.sqrt(Jx ** 2 + Jy ** 2 + Jz ** 2))

J_norms = np.array(J_norms)
print(f"  蒙特卡洛 |J| 均值 E[|J|] = {J_norms.mean():.4f}")
print(f"  蒙特卡洛 |J| rms (sqrt(E[|J|^2])) = {np.sqrt((J_norms ** 2).mean()):.4f}")
print(f"  理论 rms = sqrt(3N/4) = sqrt({3 * N / 4}) = {np.sqrt(3 * N / 4):.4f}")
print(f"  理论 E[|J|] ~ sqrt(8/(3pi))*rms = {np.sqrt(8 / (3 * np.pi)) * np.sqrt(3 * N / 4):.4f}")
print(f"  笔记写的 |J| ~ (1/2)sqrt(N/3) = {0.5 * np.sqrt(N / 3):.4f}")
print(f"  笔记写的 32（全部同向）作为对比")
print()
print(f"  结论：笔记的 (1/2)sqrt(N/3)≈2.3 与正确 rms≈6.93 差 3 倍，数值错误")
print(f"  正确量级 |J| ≈ 6.4~6.9，仍远小于 32，核心结论(黑洞=史瓦西)不变")
