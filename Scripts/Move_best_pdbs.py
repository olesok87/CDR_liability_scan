#!/usr/bin/env python3
"""
move_best_pdbs.py

Moves top N PDBs with total_liabilities <= MAX_LIABILITIES (from sorted_list_csv.csv)
from:
  \\wsl$\\Ubuntu\\home\\aszyk\\rosetta\\RF_Diffusion_new_interfaces\\Round_X\\pdb
to:
  \\wsl$\\Ubuntu\\home\\aszyk\\rosetta\\RF_Diffusion_new_interfaces\\Round_X\\best_pdb

PDB naming example:
  design0_n0.pdb
  design15_n14_rank_001.pdb
"""

from __future__ import annotations

import csv
import os
import re
import shutil
from typing import List, Tuple


CSV_PATH = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\Scripts\output\sorted_by_aggrescan.csv"
TOP_N = 70
WSL_BASE = r"\\wsl$\Ubuntu\home\aszyk\rosetta\Novel_RF_Diffusion"

MAX_LIABILITIES_DEFAULT = 3  # user can override at runtime


def list_pdb_files(folder: str) -> List[str]:
    if not os.path.isdir(folder):
        return []
    return [f for f in os.listdir(folder) if f.lower().endswith(".pdb")]


def parse_designname_to_stem(design_name: str) -> str:
    """
    Convert "design:11 n:12" -> "design11_n12"
    """
    s = design_name.strip()
    m = re.search(r"design\s*:?\s*(\d+)\s*n\s*:?\s*(\d+)", s, flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"Cannot parse design_name: {design_name}")
    return f"design{m.group(1)}_n{m.group(2)}"


def read_filtered_design_stems(csv_path: str, top_n: int, max_liabilities: int) -> List[Tuple[str, str]]:
    """
    Returns list of (design_name, stem) for top rows with total_liabilities <= max_liabilities.
    Assumes CSV is already sorted best->worst.
    """
    if not os.path.isfile(csv_path):
        raise FileNotFoundError(f"CSV not found: {csv_path}")

    out: List[Tuple[str, str]] = []
    with open(csv_path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                total = int(row.get("total_liabilities", "999"))
            except ValueError:
                continue

            if total <= max_liabilities:
                dn = (row.get("design_name") or "").strip()
                if not dn:
                    continue
                try:
                    stem = parse_designname_to_stem(dn)
                except ValueError:
                    continue
                out.append((dn, stem))

            if len(out) >= top_n:
                break

    return out


def normalize(s: str) -> str:
    """
    Remove non-alphanumerics so these all match:
      design15_n14
      design15_n14.pdb
      design15-n14_rank_001.pdb
      design_15_n_14_rank001.pdb
    """
    return re.sub(r"[^a-z0-9]", "", s.lower())


def find_matches(pdb_files: List[str], stem: str) -> List[str]:
    """
    Normalized substring matching.
    """
    target = normalize(stem)
    return [fn for fn in pdb_files if target in normalize(fn)]


def add_round_prefix(filename: str, round_number: str) -> str:
    prefix = f"Round{round_number}_"
    return filename if filename.startswith(prefix) else prefix + filename


def ask_int(prompt: str, default: int) -> int:
    s = input(f"{prompt} [default {default}]: ").strip()
    if s == "":
        return default
    try:
        return int(s)
    except ValueError:
        print(f"Invalid integer '{s}', using default {default}.")
        return default


def main() -> None:
    round_number = input("Enter round number (e.g., 4): ").strip()
    if not round_number.isdigit():
        print("ERROR: round number must be numeric.")
        return

    max_liabilities = ask_int("Max liabilities allowed", MAX_LIABILITIES_DEFAULT)

    round_dir = os.path.join(WSL_BASE, f"Round_{round_number}")
    source_dir = os.path.join(round_dir, "pdb")
    dest_dir = os.path.join(round_dir, "best_pdb")

    print("\nPlease move/copy ALL PDB files for this round into:")
    print(f"  {source_dir}")
    input("\nPress ENTER when ready to continue...")

    pdb_files = list_pdb_files(source_dir)
    if not pdb_files:
        print(f"ERROR: No .pdb files found in:\n  {source_dir}")
        return

    # --- Sanity check: show what designs exist in the folder (first ~20) ---
    found_stems = []
    for fn in pdb_files:
        m = re.search(r"(design\d+_n\d+)", fn, flags=re.IGNORECASE)
        if m:
            found_stems.append(m.group(1).lower())
        if len(found_stems) >= 20:
            break
    print("\nExample design stems present in source folder (first 20):")
    print("  " + ", ".join(found_stems) if found_stems else "  (could not parse stems from filenames)")

    os.makedirs(dest_dir, exist_ok=True)

    selected = read_filtered_design_stems(CSV_PATH, TOP_N, max_liabilities)
    if not selected:
        print(f"ERROR: No designs found with total_liabilities <= {max_liabilities} (or could not parse names).")
        return

    moved = 0
    missing: List[str] = []
    ambiguous: List[Tuple[str, List[str]]] = []

    for dn, stem in selected:
        matches = find_matches(pdb_files, stem)

        if not matches:
            missing.append(f"{dn} -> {stem}")
            continue

        if len(matches) > 1:
            exact = [m for m in matches if normalize(m) == normalize(stem + ".pdb")]
            if len(exact) == 1:
                matches = exact
            else:
                ambiguous.append((f"{dn} -> {stem}", matches))
                continue

        fn = matches[0]
        src_path = os.path.join(source_dir, fn)
        dst_path = os.path.join(dest_dir, add_round_prefix(fn, round_number))

        try:
            shutil.move(src_path, dst_path)
            moved += 1
            pdb_files.remove(fn)
        except Exception as e:
            print(f"ERROR moving {fn}: {e}")

    print("\n=== SUMMARY ===")
    print(f"Liability threshold:             <= {max_liabilities}")
    print(f"Selected designs:                {len(selected)} (cap {TOP_N})")
    print(f"PDBs moved:                      {moved}")
    print(f"Missing:                         {len(missing)}")
    print(f"Ambiguous (multi matches):       {len(ambiguous)}")
    print(f"Destination:                     {dest_dir}")

    if missing:
        print("\nMissing (no matching pdb found):")
        for x in missing:
            print(" -", x)

    if ambiguous:
        print("\nAmbiguous (multiple matches; nothing moved for these):")
        for key, files in ambiguous:
            print(" -", key)
            for f in files[:15]:
                print("    *", f)
            if len(files) > 15:
                print(f"    ... (+{len(files) - 15} more)")


if __name__ == "__main__":
    main()