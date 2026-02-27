#!/usr/bin/env python3
"""
Generate AlphaFold Server batch JSON for best designs with:
    total_liabilities <= 1
Maximum 30 designs.

Input:
    sorted_list_csv.csv  (already sorted best->worst)

Output:
    alphafoldserver_batch_leq1_liability_top30.json
"""

from __future__ import annotations

import csv
import json
import os
import re
import zlib
from typing import Dict, List, Optional, Tuple


# =============================
# PATHS
# =============================
IN_CSV = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\Scripts\output\sorted_list_csv.csv"
OUT_JSON = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\output\Scripts\alphafoldserver_batch_leq1_liability_top18.json"

MAX_JOBS = 18


# =============================
# VH/VL splitting motifs
# =============================
VL_START_MOTIFS = [
    "DIQMTQSP", "DVVMTQSP", "EIVLTQSP", "DIVLTQSP",
    "QIVLTQSP", "DIQLTQSP", "AIQMTQSP"
]


def clean_aa(seq: str) -> str:
    return re.sub(r"[^A-Za-z]", "", (seq or "")).upper()


def split_vh_vl(binder_seq: str) -> Tuple[str, str]:
    s = clean_aa(binder_seq)
    best_idx: Optional[int] = None
    for motif in VL_START_MOTIFS:
        idx = s.find(motif)
        if idx != -1 and idx > 60:
            if best_idx is None or idx < best_idx:
                best_idx = idx
    if best_idx is None:
        raise ValueError("Could not find VL start motif to split VH/VL.")
    return s[:best_idx], s[best_idx:]


def deterministic_seed(design_name: str) -> str:
    return str(zlib.crc32(design_name.encode("utf-8")) & 0xFFFFFFFF)


def read_rows_leq1_liability(csv_path: str) -> List[Dict[str, str]]:
    if not os.path.isfile(csv_path):
        raise FileNotFoundError(f"CSV not found: {csv_path}")

    selected: List[Dict[str, str]] = []

    with open(csv_path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                total = int(row.get("total_liabilities", "999"))
            except ValueError:
                continue

            if total <= 2:
                selected.append(row)

            if len(selected) >= MAX_JOBS:
                break  # cap at 30

    return selected


def make_job(row: Dict[str, str]) -> Dict:
    design_name = (row.get("design_name") or row.get("design_header") or "design").strip()
    binder = clean_aa(row.get("binder_sequence", ""))
    antigen = clean_aa(row.get("antigen_sequence", ""))

    if not binder:
        raise ValueError(f"{design_name}: binder_sequence missing/empty")
    if not antigen:
        raise ValueError(f"{design_name}: antigen_sequence missing/empty")

    vh, vl = split_vh_vl(binder)

    return {
        "name": design_name,
        "modelSeeds": [deterministic_seed(design_name)],
        "sequences": [
            {
                "proteinChain": {
                    "sequence": vh,
                    "count": 1,
                    "useStructureTemplate": True
                }
            },
            {
                "proteinChain": {
                    "sequence": vl,
                    "count": 1,
                    "useStructureTemplate": True
                }
            },
            {
                "proteinChain": {
                    "sequence": antigen,
                    "count": 1,
                    "useStructureTemplate": True
                }
            }
        ],
        "dialect": "alphafoldserver",
        "version": 1
    }


def main() -> None:
    rows = read_rows_leq1_liability(IN_CSV)

    if not rows:
        print("No designs found with total_liabilities <= 1.")
        return

    jobs: List[Dict] = []
    errors: List[str] = []

    for row in rows:
        try:
            jobs.append(make_job(row))
        except Exception as e:
            dn = row.get("design_name") or row.get("design_header") or "UNKNOWN"
            errors.append(f"{dn}: {e}")

    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(jobs, f, indent=2)

    print(f"Created {len(jobs)} AlphaFold jobs (max 30) with total_liabilities <= 1.")
    print(f"Wrote: {OUT_JSON}")

    if errors:
        print("\nSkipped due to errors:")
        for e in errors:
            print(" -", e)


if __name__ == "__main__":
    main()