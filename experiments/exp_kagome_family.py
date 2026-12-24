"""第十刀：kagome 族扩充后的画像（20 条）——框架 kagome 判据的数据库侧"""
import csv
import numpy as np
from experiments._common import report

R = {}
base = r'C:\Users\11863\Desktop\AI_Agent\observer_quantum_geometry\data\supercon'
with open(base + r'\by_family\supercon_kagome.csv', encoding='utf-8-sig') as f:
    rows = list(csv.DictReader(f))

R["0_count"] = {"kagome 条数（扩充后）": len(rows)}

tcs = []
entries = []
for r in rows:
    t = r.get('tc_numeric', '') or ''
    entries.append({
        "材料": r.get('common_formula', '?'),
        "Tc": t,
        "结构": r.get('structure_common_name', '?'),
        "年份": r.get('publication_year', '?'),
    })
    try:
        tcs.append(float(t))
    except ValueError:
        pass

R["1_entries"] = entries
if tcs:
    R["2_tc_stats"] = {
        "Tc min/median/max (K)": [round(min(tcs), 1), round(float(np.median(tcs)), 1), round(max(tcs), 1)],
        "含义": "kagome 超导条目的 Tc 范围——框架 kagome 判据的数据库侧画像",
    }

R["3_honest"] = {
    "AV₃Sb₅ 缺席": "MDR 快照（2024-03-22）无 v3sb5/csv3sb5/kv3sb5/rbv3sb5 条目——框架的 kagome 测试主材料（CsV₃Sb₅ Tc≈2.5-3.5K）不在库里",
    "现有 20 条来源": "标题/结构含 'kagome' 的条目（LaRu₃Si₂ 等 Ru₃Si₂ 系列、Ba₂/₃Pt₃B₂、Ag₅Pb₂O₆、Cu-BHT）——真实的 kagome 超导体文献条目",
    "判定": "20 条可做「kagome 超导族 Tc 画像」，但 AV₃Sb₅ 主测试需 SuperCon 更新版再导或 SuperCon2 文献 CSV 合并（用户已提两个路径）",
}
report(R, "exp_kagome_family")
