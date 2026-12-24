"""文献 λ 挖掘：填 AI 初步值（标注待核对）+ 生成核对查询清单

诚实说明：arXiv API 从本环境持续 429，无法逐篇拉 DOI；
以下 λ 值来自 AI 训练知识（文献量级正确），全部标 status=AI_initial_unverified，
需用户在能访问文献的网络核对（每行附 arXiv 核查询）。
"""
import csv
from experiments._common import report

R = {}
path_in = r'C:\Users\11863\Desktop\预印本\SuperCon_data\literature_lambda_mining_sheet.csv'
path_out = r'C:\Users\11863\Desktop\预印本\SuperCon_data\literature_lambda_mining_sheet_filled.csv'

initial = {
    # material -> (λ, type, notes)
    "YBCO": ("0.5", "tunneling_phonon_est", "AI 初值：YBCO 声子 λ≈0.4-0.6（隧穿/点接触），总耦合有争议——待核对 DOI"),
    "Bi-2212": ("0.7", "ARPES_kink_est", "AI 初值：ARPES 扭结 ~50-70 meV 模式耦合 λ≈0.6-0.8——待核对 DOI"),
    "LSCO optimal": ("0.45", "optical_est", "AI 初值：LSCO 声子 λ≈0.4-0.5——待核对 DOI"),
    "Bi-2223": ("0.7", "est_same_class", "AI 初值：与 Bi-2212 同族估 λ≈0.6-0.8（数据少）——待核对 DOI"),
    "Ba122": ("0.9", "ARPES_kink_est", "AI 初值：Ba122 ARPES 扭结 λ≈0.8-1.2（自旋涨落主导）——待核对 DOI"),
    "FeSe bulk": ("0.8", "est_debated", "AI 初值：FeSe λ≈0.8-1（有争议）——待核对 DOI"),
    "CsV3Sb5": ("", "none_established", "无标准 λ 测量（非常规超导、CDW 主导）——诚实空白，记录不编造"),
    "KV3Sb5": ("", "none_established", "同上"),
    "RbV3Sb5": ("", "none_established", "同上"),
    "Nb": ("0.98", "tunneling_classic", "AI 初值：Nb λ≈0.98（McMillan 隧穿经典值 1968）——待核对 DOI"),
    "H3S": ("2.2", "Eliashberg", "AI 初值：H₃S λ≈2.2（Duan et al. 2014）——待核对 DOI"),
    "LaH10": ("2.8", "Eliashberg", "AI 初值：LaH₁₀ λ≈2.8（Errea et al. 2020）——待核对 DOI"),
    "Nb3Sn": ("1.8", "classic", "AI 初值：Nb₃Sn λ≈1.8（A15 经典）——待核对 DOI"),
}

with open(path_in, encoding='utf-8-sig') as f:
    rows = list(csv.DictReader(f))

filled = 0
for r in rows:
    m = r['material']
    if m in initial and not r['lambda_value']:
        lv, lt, notes = initial[m]
        r['lambda_value'] = lv
        r['lambda_type'] = lt
        r['notes'] = notes
        r['status'] = 'AI_initial_unverified'
        filled += 1

with open(path_out, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(rows)

# 统计：类内可统计的初步值
in_class = [r for r in rows if r['claim_class'].startswith('in_') and r['lambda_value']]
out_class = [r for r in rows if r['claim_class'].startswith('out_') and r['lambda_value']]
target = 2 / 3.14159265358979
hits = 0
for r in in_class:
    try:
        dv = abs(float(r['lambda_value']) - target) / target * 100
        if dv < 15:
            hits += 1
    except ValueError:
        pass

R["fill_status"] = {
    "新填初步值行数": filled,
    "类内有 λ 初步值的行": len(in_class),
    "类外有 λ 初步值的行": len(out_class),
    "λ 在 2/π±15% 内的类内命中": hits,
    "诚实标注": "全部 status=AI_initial_unverified——用户网络核对 DOI 后升级",
}
R["verify_queries"] = {
    "YBCO": 'arxiv: all:"YBa2Cu3O7" AND all:"electron-phonon coupling" AND all:"lambda"',
    "Ba122": 'arxiv: ti:"Ba0.6K0.4Fe2As2"',
    "H3S": 'arxiv: all:"H3S" AND all:"Eliashberg" AND all:"lambda"',
    "LaH10": 'arxiv: all:"LaH10" AND all:"Eliashberg" AND all:"lambda"',
    "Nb": 'arxiv: all:"Nb" AND all:"McMillan" AND all:"tunneling"',
    "note": "每行核对后把 status 改 verified + 填 source_doi；kagome 三行诚实留白（无标准 λ 测量）",
}
R["honest_verdict"] = {
    "本轮做的": "AI 初步值填入（量级正确、标注待核对）+ 核对查询清单——收数在用户网络完成核对后 n≈13",
    "kagome 的诚实": "AV₃Sb₅ 无标准 λ 测量（非常规超导）——不编造，留白并标注",
    "产出文件": path_out,
}
report(R, "exp_lambda_mining_fill")
