"""第十一刀：AV₃Sb₅ 族画像（SuperCon2 合并后）——框架 kagome 判据的主测试材料就位"""
import csv
import numpy as np
from experiments._common import report

R = {}
base = r'C:\Users\11863\Desktop\AI_Agent\observer_quantum_geometry\data\supercon'
with open(base + r'\by_family\supercon_kagome_merged.csv', encoding='utf-8-sig') as f:
    rows = list(csv.DictReader(f))

R["0_count"] = {
    "合并 kagome 总条数": len(rows),
    "列名": list(rows[0].keys()) if rows else [],
}

# 分化学式画像
formulas = {}
tc_by_formula = {}
for r in rows:
    f = (r.get('common_formula') or r.get('chemical_formula') or '?').strip()
    formulas[f] = formulas.get(f, 0) + 1
    t = r.get('tc_numeric') or ''
    try:
        tv = float(t)
        tc_by_formula.setdefault(f, []).append(tv)
    except (ValueError, TypeError):
        pass

R["1_formulas"] = {f: c for f, c in sorted(formulas.items(), key=lambda x: -x[1])}

# Tc 分布（AV₃Sb₅ 家族）
av3_tcs = []
for r in rows:
    f = (r.get('common_formula') or r.get('chemical_formula') or '?').strip().lower().replace(' ', '')
    if 'v3sb5' in f or 'av3sb5' in f:
        t = r.get('tc_numeric') or ''
        try:
            av3_tcs.append(float(t))
        except (ValueError, TypeError):
            pass

if av3_tcs:
    R["2_AV3Sb5_Tc"] = {
        "AV₃Sb₅ 条目 Tc 数": len(av3_tcs),
        "Tc min/median/max (K)": [round(min(av3_tcs), 2), round(float(np.median(av3_tcs)), 2), round(max(av3_tcs), 2)],
        "含义": "AV₃Sb₅ 族的超导 Tc 分布——框架判据对照用",
    }

# 其他 kagome（非 AV₃Sb₅）对照
other_tcs = []
for r in rows:
    f = (r.get('common_formula') or r.get('chemical_formula') or '?').strip().lower().replace(' ', '')
    if 'v3sb5' not in f and 'av3sb5' not in f:
        t = r.get('tc_numeric') or ''
        try:
            other_tcs.append(float(t))
        except (ValueError, TypeError):
            pass
if other_tcs:
    R["3_other_kagome_Tc"] = {
        "非 AV₃Sb₅ kagome Tc median (K)": round(float(np.median(other_tcs)), 2),
    }

R["4_framework_check"] = {
    "框架判据": "kagome 平带/van Hove ⟹ 必序变 ⟹ CDW（78-103K）+ SC 共存、SC 低 Tc（1-3K）",
    "数据检验点": "① AV₃Sb₅ 族 SC Tc 集中在 1-3K（低 Tc，序变压制）；② 与 MDR 的 LaRu₃Si₂ 族（2.5-7K）同量级——kagome 超导族整体低 Tc；③ CDW 温度（78-103K）需文献字段（若库内无 T_CDW，标注）",
    "判定": "看 AV₃Sb₅ Tc 分布是否 1-3K 集中",
}
report(R, "exp_av3sb5_family")
