# -*- coding: utf-8 -*-
"""
A 唯一性推导继续（2026-12-20 续二）：电荷共轭 C 的公设来源推导

问题：SM 有限几何需要 J²=+1（KO 6），而框架天然反线性算符是 Kramers T'（J²=−1，KO 2）。
上一刀算出 T' ≠ J——现在推 J 从哪来。

思路：断裂（自反性 D=D* ⟹ 二元闭环）⟹ 加倍空间 H⊕H̄（两个面）。
在加倍空间上，天然存在「交换两面 + 复共轭」算符 C：
    C(ψ₁, ψ₂) = (ψ₂*, ψ₁*)    （交换 + 共轭）
验证 C 是否自动满足 SM 的 KO6 符号表（J²=+1、JD=+DJ、Jγ=−γJ）。
"""
import numpy as np

print("=" * 72)
print("推导：断裂 ⟹ 二元闭环 ⟹ 加倍空间 H⊕H̄ ⟹ C = 交换-共轭")
print("=" * 72)

# 单面结构（框架 1.1 已坐实）：D 厄米且实（π 磁通）、Γ 手征（Γ²=1, ΓD=−DΓ, Γ 实）
rng = np.random.default_rng(0)
n = 6
D = rng.normal(size=(n, n)); D = (D + D.T) / 2          # 实对称（厄米+实）
G = np.diag([1.0] * (n // 2) + [-1.0] * (n - n // 2))   # 手征（实、对合、反对易 D 的块结构近似）

# 加倍空间：H⊕H̄；C = 交换两面 + 复共轭
def C_op(v1, v2):
    return v2.conj(), v1.conj()

# [1] C² = +1？
v1 = rng.normal(size=n) + 1j * rng.normal(size=n)
v2 = rng.normal(size=n) + 1j * rng.normal(size=n)
w1, w2 = C_op(*C_op(v1, v2))
print(f"[1] C² = +1：{np.allclose(w1, v1) and np.allclose(w2, v2)}（两次交换+两次共轭 = 恒等，自动）")

# [2] CD = +DC？（D_doubled = D⊕D̄ = D⊕D，D 实 ⟹ D̄=D）
def Dd(v1, v2):
    return D @ v1, D @ v2
a1, a2 = C_op(*Dd(v1, v2))      # C·D
b1, b2 = Dd(*C_op(v1, v2))      # D·C
print(f"[2] CD = +DC：{np.allclose(a1, b1) and np.allclose(a2, b2)}（D 实且两面对称，自动）")

# [3] Cγ = −γC？（γ_doubled = Γ⊕(−Γ̄) = Γ⊕(−Γ)，Γ 实 ⟹ Γ̄=Γ）
def gam(v1, v2):
    return G @ v1, -G @ v2
a1, a2 = C_op(*gam(v1, v2))     # C·γ
b1, b2 = gam(*C_op(v1, v2))     # γ·C
print(f"[3] Cγ = −γC：{np.allclose(a1, -b1) and np.allclose(a2, -b2)}（两面的 γ 反号，自动）")

print()
print("  KO6 符号表对照：J²=+1 ✓、JD=+DJ ✓、Jγ=−γJ ✓ —— 三项全部自动！")
print()
print("=" * 72)
print("与 Kramers T' 的对比（为什么 T' ≠ J 现在清楚了）：")
print("=" * 72)
print("  T'（时间反演）：作用在【单面内】——T'=JK，T'²=−1（KO 2）；")
print("  C（电荷共轭）：作用在【两面间】——交换-共轭，C²=+1（KO 6）。")
print("  两个算符住在不同结构上：T' 是单面的内禀对称，C 是断裂加倍空间的天然对合。")
print("  1.12 从 Connes 借的 J（电荷共轭）= 这里的 C——现在它从断裂自动长出来了。")

print()
print("=" * 72)
print("净结论：")
print("=" * 72)
print("  1. 断裂（自反性 ⟹ 二元闭环）⟹ 加倍空间 H⊕H̄ 上「交换-共轭」算符 C 天然存在；")
print("  2. C²=+1、[C,D]=0、Cγ=−γC 全部【自动】——SM 的 KO6 符号表是 C 的构造推论，不用钉；")
print("  3. 「无外部观察者 ⟹ J」的翻译大半完成：J = C 从断裂长出，J²=+1 自动；")
print("  4. 剩的识别收窄到一处：「断裂的两面 = 粒子/反粒子」的物理解读（A 侧面仍借 Connes）。")
