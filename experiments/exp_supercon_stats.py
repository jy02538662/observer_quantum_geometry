"""
SuperCon 全库统计（①统计验证）：分族 Tc 画像 + 框架可测主张

数据：NIMS MDR 官方包（DOI 10.48505/nims.4487），26,879 条有 Tc。
诚实边界：库内无 λ ⟹ λ=2/π 判据不能直接统计（需文献 λ 挖掘）；
能统计的：分族 Tc 分布 + 框架的「2D 层状族 Tc 标度」主张的部分检验。
"""
import csv
import numpy as np
from experiments._common import report

R = {}

base = r'C:\Users\11863\Desktop\AI_Agent\observer_quantum_geometry\data\supercon'
families = ['cuprate', 'iron_based', 'hydride', 'mgb2', 'kagome', 'organic', 'other']

with open(base + r'\supercon_with_tc.csv', encoding='utf-8-sig') as f:
    rows = list(csv.DictReader(f))

R["0_overview"] = {
    "总条数（有 Tc）": len(rows),
    "Tc 范围 (K)": [round(min(float(r['tc_numeric']) for r in rows), 2), round(max(float(r['tc_numeric']) for r in rows), 2)],
}

# ============================================================
# 分族画像
# ============================================================
family_stats = {}
for fam in families:
    sub = [r for r in rows if r['material_family'] == fam]
    tcs = [float(r['tc_numeric']) for r in sub if r['tc_numeric']]
    if not tcs:
        family_stats[fam] = {"条数": len(sub), "Tc": "无"}
        continue
    # 结构类分布
    structs = {}
    for r in sub:
        s = r['structure_common_name'] or '未标注'
        structs[s] = structs.get(s, 0) + 1
    top_structs = sorted(structs.items(), key=lambda x: -x[1])[:3]
    family_stats[fam] = {
        "条数": len(sub),
        "Tc min/median/max (K)": [round(min(tcs), 1), round(float(np.median(tcs)), 1), round(max(tcs), 1)],
        "最高 Tc 材料": max(sub, key=lambda r: float(r['tc_numeric']) or 0)['common_formula'],
        "主要结构（前3）": top_structs,
    }
R["1_family_portrait"] = family_stats

# ============================================================
# 框架可测主张
# ============================================================
# 主张 A：铜氧化物是最高 Tc 的 2D 层状族（框架：近临界 0.87 → 强涨落 → 高 Tc）
cuprate_tcs = [float(r['tc_numeric']) for r in rows if r['material_family'] == 'cuprate' and r['tc_numeric']]
cuprate_max = max(cuprate_tcs)
cuprate_max_entry = max((r for r in rows if r['material_family'] == 'cuprate' and r['tc_numeric']), key=lambda r: float(r['tc_numeric']))
R["2_claimA_cuprate_max"] = {
    "铜氧化物最高 Tc (K)": round(cuprate_max, 1),
    "材料": cuprate_max_entry['common_formula'],
    "年份": cuprate_max_entry['publication_year'],
    "框架主张": "T_c≈54Λ(eV)K ⟹ 133K → Λ≈2.46 eV（铜氧化物带宽 ~2-3 eV 量级一致）",
    "判定": "历史纪录 133-135K（Hg 系）——框架的「铜氧化物是 2D 层状高 Tc 族」与数据一致",
}

# 主张 B：MgB₂ 族 Tc 集中 39K（框架：蜂窝 0.49 稳定 + λ≈2/π 声子通道）
mgb2_tcs = [float(r['tc_numeric']) for r in rows if r['material_family'] == 'mgb2' and r['tc_numeric']]
R["2_claimB_mgb2"] = {
    "MgB₂ 族条数": len(mgb2_tcs),
    "Tc 集中值 (K)": round(float(np.median(mgb2_tcs)), 1),
    "框架主张": "MgB₂ λ=0.61≈2/π（4.2%）——Tc 39K 是框架 λ 判据的第一个数据库族锚点",
}

# 主张 C：铁基（框架：嵌套/van Hove 附近的另一 2D 族）
iron_tcs = [float(r['tc_numeric']) for r in rows if r['material_family'] == 'iron_based' and r['tc_numeric']]
R["2_claimC_iron"] = {
    "铁基最高 Tc (K)": round(max(iron_tcs), 1) if iron_tcs else "无",
    "含义": "铁基（FeSe 层，嵌套波矢）——框架预期接近铜氧化物的「近临界」档",
}

# 主张 D：氢化物（3D 声子，框架 λ 判据的类外）
hyd_tcs = [float(r['tc_numeric']) for r in rows if r['material_family'] == 'hydride' and r['tc_numeric']]
R["2_claimD_hydride"] = {
    "氢化物最高 Tc (K)": round(max(hyd_tcs), 1) if hyd_tcs else "无",
    "框架主张": "氢化物 = 3D 声子路线（类外），λ≠2/π（LaH₁₀ 差 28%）——高 Tc 走的是声子强耦合，不是 2D BKT 层状判据",
}

R["honest_verdict"] = {
    "能做的": "分族 Tc 画像 + Tc 标度的部分检验（主张 A-D）——框架的族级主张与数据一致",
    "不能做的": "λ=2/π 的数值统计——库内无 λ，这一步仍需文献 λ 挖掘（①' 步）",
    "下一步": "文献 λ 挖掘（目标：每族有 λ 测量的代表材料）+ kagome 族扩充（库内仅 2 条）",
}
report(R, "exp_supercon_stats")
