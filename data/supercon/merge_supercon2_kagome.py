# -*- coding: utf-8 -*-
"""Merge SuperCon2 literature CSV (DOI 10.48505/nims.3735) AV3Sb5 into kagome exports."""
from __future__ import annotations

import csv
import re
from pathlib import Path

from build_supercon_csv import classify_family, compact_formula, is_av3sb5_family, parse_tc

ROOT = Path(__file__).resolve().parent
SC2 = ROOT / "supercon2" / "supercon2_v22.12.03.csv"
MDR_KAGOME = ROOT / "by_family" / "supercon_kagome.csv"

OUT_AV3SB5 = ROOT / "supercon2" / "supercon2_av3sb5_literature.csv"
OUT_KAGOME_MERGED = ROOT / "by_family" / "supercon_kagome_merged.csv"
OUT_SC2_NORM = ROOT / "supercon2" / "supercon2_normalized.csv"

FIELDNAMES = [
    "data_source",
    "material_family",
    "source",
    "record_id",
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
    "doi",
    "authors",
]


def parse_sc2_tc(raw: str) -> tuple[str, float | None]:
    if not raw:
        return "", None
    raw = raw.strip()
    nums = re.findall(r"([0-9]+(?:\.[0-9]*)?)", raw.replace(",", ""))
    if not nums:
        return raw, None
    vals = [float(x) for x in nums]
    # literature ranges: keep string, numeric = max reported K (conservative for Tc)
    return raw, max(vals)


def supercon2_row_to_unified(row: dict[str, str]) -> dict[str, str]:
    formula = (row.get("formula") or row.get("name") or row.get("rawMaterial") or "").strip()
    name = (row.get("name") or "").strip()
    tc_raw, tc_num = parse_sc2_tc(row.get("criticalTemperature") or "")
    comments = "; ".join(
        filter(
            None,
            [
                f"doping={row.get('doping')}" if row.get("doping") else "",
                f"fab={row.get('fabrication')}" if row.get("fabrication") else "",
                f"substrate={row.get('substrate')}" if row.get("substrate") else "",
                f"pressure={row.get('appliedPressure')}" if row.get("appliedPressure") else "",
                f"Tc_method={row.get('criticalTemperatureMeasurementMethod')}"
                if row.get("criticalTemperatureMeasurementMethod")
                else "",
            ],
        )
    )
    base = {
        "data_source": "supercon2_literature",
        "source": "literature_extract",
        "record_id": row.get("id") or row.get("materialId") or "",
        "tc_K": tc_raw,
        "tc_numeric": "" if tc_num is None else str(tc_num),
        "tc_unit": "K" if tc_raw and "k" in tc_raw.lower() else "",
        "common_formula": name or formula,
        "chemical_formula": formula,
        "crystal_structure_type": "",
        "structure_common_name": row.get("materialClass") or "",
        "space_group": "",
        "publication_year": row.get("year") or "",
        "journal": row.get("journal") or "",
        "keyword": row.get("materialClass") or "",
        "title": row.get("title") or "",
        "comments": comments,
        "doi": row.get("doi") or "",
        "authors": row.get("authors") or "",
    }
    base["material_family"] = classify_family(base)
    return base


def load_mdr_kagome() -> list[dict[str, str]]:
    if not MDR_KAGOME.is_file():
        return []
    return list(csv.DictReader(MDR_KAGOME.open(encoding="utf-8-sig")))


def main() -> None:
    if not SC2.is_file():
        raise SystemExit(f"missing {SC2}")

    sc2_raw = list(csv.DictReader(SC2.open(encoding="utf-8", errors="replace")))
    sc2_norm = [supercon2_row_to_unified(r) for r in sc2_raw]

    with OUT_SC2_NORM.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES, extrasaction="ignore")
        w.writeheader()
        for r in sc2_norm:
            w.writerow({k: r.get(k, "") for k in FIELDNAMES})

    av3sb5 = [
        r
        for r in sc2_norm
        if is_av3sb5_family(r.get("common_formula", ""), r.get("chemical_formula", ""))
    ]

    with OUT_AV3SB5.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES, extrasaction="ignore")
        w.writeheader()
        for r in av3sb5:
            w.writerow({k: r.get(k, "") for k in FIELDNAMES})

    mdr_out: list[dict[str, str]] = []
    for r in load_mdr_kagome():
        row = {k: r.get(k, "") for k in FIELDNAMES}
        row["data_source"] = "mdr_supercon_240322"
        row["record_id"] = r.get("data_number", "")
        mdr_out.append(row)

    merged = mdr_out + av3sb5
    with OUT_KAGOME_MERGED.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES, extrasaction="ignore")
        w.writeheader()
        for r in merged:
            w.writerow({k: r.get(k, "") for k in FIELDNAMES})

    uniq = {compact_formula(r["chemical_formula"], r["common_formula"]) for r in av3sb5}
    summary = ROOT / "supercon2" / "README_supercon2.txt"
    summary.write_text(
        "SuperCon2 literature CSV (Grobid extraction)\n"
        "https://doi.org/10.48505/nims.3735\n"
        f"Source file: {SC2.name} ({len(sc2_raw)} records)\n\n"
        f"AV3Sb5 literature rows (formula match): {len(av3sb5)}\n"
        f"Distinct compact formulas (AV3Sb5): {len(uniq)}\n\n"
        f"Outputs:\n"
        f"  {OUT_AV3SB5.name}\n"
        f"  {OUT_SC2_NORM.name}\n"
        f"  {OUT_KAGOME_MERGED.name} (MDR kagome {len(mdr_out)} + SC2 AV3Sb5 {len(av3sb5)})\n",
        encoding="utf-8",
    )
    print(f"supercon2 total: {len(sc2_raw)}")
    print(f"AV3Sb5 literature: {len(av3sb5)} rows, {len(uniq)} distinct formulas")
    print(f"wrote {OUT_AV3SB5}")
    print(f"wrote {OUT_KAGOME_MERGED} ({len(merged)} rows)")


if __name__ == "__main__":
    main()