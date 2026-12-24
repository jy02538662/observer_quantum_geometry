# -*- coding: utf-8 -*-
"""Build curated CSV from MDR SuperCon Datasheet (Ver.240322)."""
from __future__ import annotations

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def load_supercon_tsv(path: Path, source: str) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        return []
    code = lines[1].split("\t")

    def col_index(name: str) -> int | None:
        try:
            return code.index(name)
        except ValueError:
            return None

    def get(row: list[str], name: str) -> str:
        i = col_index(name)
        if i is None or i >= len(row):
            return ""
        return row[i].strip()

    out: list[dict[str, str]] = []
    for line in lines[2:]:
        if not line.strip():
            continue
        row = line.split("\t")
        tc = get(row, "tc") or get(row, "t2") or get(row, "t1") or get(row, "t3")
        out.append(
            {
                "source": source,
                "data_number": get(row, "num"),
                "common_formula": get(row, "name"),
                "chemical_formula": get(row, "element"),
                "tc_K": tc,
                "tc_unit": get(row, "utc") or "K",
                "crystal_structure_type": get(row, "str1"),
                "structure_common_name": get(row, "str3"),
                "space_group": get(row, "spaceg"),
                "publication_year": get(row, "year"),
                "journal": get(row, "journal"),
                "keyword": get(row, "keyword"),
                "title": get(row, "title"),
                "comments": (get(row, "comments") + " " + get(row, "commt")).strip(),
            }
        )
    return out


def compact_formula(*parts: str) -> str:
    return re.sub(r"[^a-z0-9]", "", "".join(parts).lower())


def is_av3sb5_family(common: str, chemical: str) -> bool:
    """AV3Sb5 (Cs/K/RbV3Sb5 etc.): match V3Sb5 stoichiometry in normalized formula."""
    c = compact_formula(common, chemical)
    if not c:
        return False
    if "v3sb5" in c or "sb5v3" in c:
        return True
    # e.g. Cs1-V3-Sb5 with punctuation/spaces already stripped
    if re.search(r"(cs|rb|k|na|tl|fr)\d*v3sb5", c):
        return True
    if re.search(r"v3sb5(cs|rb|k|na|tl)", c):
        return True
    return False


def parse_tc(tc: str) -> float | None:
    if not tc:
        return None
    tc = tc.strip().replace(",", "")
    m = re.match(r"^([0-9]+(?:\.[0-9]*)?)", tc)
    if not m:
        return None
    try:
        return float(m.group(1))
    except ValueError:
        return None


def classify_family(r: dict[str, str]) -> str:
    common = r.get("common_formula", "")
    chemical = r.get("chemical_formula", "")
    fc = compact_formula(common, chemical)
    blob = " ".join(
        [
            common,
            chemical,
            r.get("crystal_structure_type", ""),
            r.get("structure_common_name", ""),
            r.get("keyword", ""),
            r.get("journal", ""),
            r.get("title", ""),
            r.get("comments", ""),
        ]
    ).lower()
    if "kagome" in blob or is_av3sb5_family(common, chemical):
        return "kagome"
    if "mgb2" in fc or re.search(r"\bmgb2\b", blob):
        return "mgb2"
    if "hydride" in blob or re.search(r"\bh\d", fc) or "lah" in fc or "sh3" in fc:
        return "hydride"
    if (
        "pnictide" in blob
        or "fese" in fc
        or "fete" in fc
        or "feas" in fc
        or ("fe" in fc and any(el in fc for el in ("as", "se", "te")))
    ):
        return "iron_based"
    if "cu" in fc and "o" in fc:
        return "cuprate"
    if r.get("source") == "organic":
        return "organic"
    return "other"


def main() -> None:
    rows = load_supercon_tsv(ROOT / "20240322_MDR_OAndM.txt", "oxide_metallic")
    rows += load_supercon_tsv(ROOT / "240322_MDR_Organic.txt", "organic")

    fieldnames = [
        "material_family",
        "source",
        "data_number",
        "tc_K",
        "tc_numeric",
        "tc_unit",
        "common_formula",
        "chemical_formula",
        "crystal_structure_type",
        "structure_common_name",
        "space_group",
        "publication_year",
        "journal",
        "keyword",
        "title",
        "comments",
    ]

    enriched: list[dict[str, str]] = []
    for r in rows:
        fam = classify_family(r)
        tc_num = parse_tc(r["tc_K"])
        enriched.append(
            {
                **r,
                "material_family": fam,
                "tc_numeric": "" if tc_num is None else str(tc_num),
            }
        )

    all_path = ROOT / "supercon_all_entries.csv"
    with all_path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(enriched)

    with_tc = [r for r in enriched if r["tc_numeric"]]
    tc_path = ROOT / "supercon_with_tc.csv"
    with tc_path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(with_tc)

    families = ["cuprate", "iron_based", "hydride", "mgb2", "kagome", "organic", "other"]
    by_dir = ROOT / "by_family"
    by_dir.mkdir(exist_ok=True)
    counts: dict[str, int] = {}
    for fam in families:
        subset = [r for r in with_tc if r["material_family"] == fam]
        counts[fam] = len(subset)
        out = by_dir / f"supercon_{fam}.csv"
        with out.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(subset)

    summary = ROOT / "README_来源与引用.txt"
    summary.write_text(
        "MDR SuperCon Datasheet Ver.240322 (NIMS MatNavi SuperCon 再版)\n"
        "https://doi.org/10.48505/nims.4487\n"
        "Readme: https://doi.org/10.48505/nims.4488\n"
        "CC BY 4.0\n\n"
        f"总条目: {len(enriched)}；含可解析 Tc: {len(with_tc)}\n"
        "按族计数(含Tc): " + ", ".join(f"{k}={v}" for k, v in counts.items()) + "\n\n"
        "原始: 20240322_MDR_OAndM.txt, 240322_MDR_Organic.txt, primary.tsv, data.zip\n"
        "生成: build_supercon_csv.py -> supercon_all_entries.csv, supercon_with_tc.csv, by_family/*.csv\n",
        encoding="utf-8",
    )
    print(f"wrote {all_path} ({len(enriched)} rows)")
    print(f"wrote {tc_path} ({len(with_tc)} rows)")
    for fam, n in counts.items():
        print(f"  {fam}: {n}")


if __name__ == "__main__":
    main()