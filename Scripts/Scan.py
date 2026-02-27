#!/usr/bin/env python3
from __future__ import annotations

import csv
import math
import os
import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple


# =============================
# PATHS
# =============================
DESIGN_FASTA = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\Scripts\input\design.fasta"
OUT_DIR = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\Scripts\output"

OUT_REPORT = os.path.join(OUT_DIR, "cdr_liabilities_report.csv")
OUT_SORTED = os.path.join(OUT_DIR, "sorted_list_csv.csv")


# =============================
# FRAMEWORK FLEXIBILITY
# Allow mismatches ONLY at FR ends
# =============================
FR_END_FLEX = 3  # increase to 3 if too many FR matches fail


# =============================
# FRAMEWORK TEMPLATES
# =============================
FRAMEWORK_TEMPLATES: Dict[str, Dict[str, Dict[str, str]]] = {
    "DESIGN_FASTA_CONSENSUS": {
        "VH": {
            "FR1": "EVQLLESGGGLVQPGGSLRLSC",
            "FR2": "WVRQAPGKGLEWV",
            "FR3": "RFTISRDNSKNTLYLQMNSLRAEDTAVYYC",
            "FR4": "WGQGTLVTVSS",
        },
        "VL": {
            "FR1": "DIQMTQSPSSLSASVGDRVTITC",
            "FR2": "WYQQKPGKAPKLLIY",
            "FR3": "VPSRFSGSGSGTDFTLTISSLQPEDFATYYC",
            "FR4": "FGQGTKLEIK",
        },
    },
    "SCFV_EXAMPLE": {
        "VH": {
            "FR1": "EVQLLESGGGLVQPGGSLRLSCAAS",
            "FR2": "WVRQAPGKGLEWV",
            "FR3": "GRVHPRYAGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCA",
            "FR4": "WGQGTLVTVSS",
        },
        "VL": {
            "FR1": "DIQMTQSPSSLSASVGDRVTITC",
            "FR2": "WYQQKPGKAPKLLIY",
            "FR3": "PSRFSGSGSGTDFTLTISSLQPEDFATYYC",
            "FR4": "FGQGTKLEIK",
        },
    },
}

VL_START_MOTIFS = [
    "DIQMTQSP", "DVVMTQSP", "EIVLTQSP", "DIVLTQSP",
    "QIVLTQSP", "DIQLTQSP", "AIQMTQSP"
]


# =============================
# LIABILITY COLUMNS
# =============================
LIAB_COLUMNS = [
    "Unpaired_Cys_C",
    "N_linked_glyco_NXS_NXT_XnotP",
    "Met_oxidation_M",
    "Trp_oxidation_W",
    "Asn_deamidation_NG_NS_NT",
    "Asp_isomerisation_DG_DS_DT_DD_DH",
    "Lysine_glycation_KE_KD_EK_ED",
    "N_terminal_glutamate_E",
    "Integrin_binding_RGD_RYD_LDV",
    "CD11c_CD18_binding_GPR",
    "Fragmentation_DP",
    "Polyreactivity_RR_VG_VV_VW_WV_WW_WWW_WXW",
]


# =============================
# DATA STRUCTS
# =============================
@dataclass
class FrameworkHit:
    fr_name: str
    start: int
    end: int
    template_seq: str
    matched_seq: str


@dataclass
class ChainRegions:
    template_name: str
    chain_type: str  # VH or VL
    sequence: str
    fr_hits: Dict[str, FrameworkHit]
    cdrs: Dict[str, Tuple[int, int, str]]  # CDR1/2/3 -> (start,end,seq)


# =============================
# FASTA
# =============================
def read_fasta(path: str) -> List[Tuple[str, str]]:
    if not os.path.isfile(path):
        raise FileNotFoundError(f"FASTA not found: {path}")

    recs: List[Tuple[str, str]] = []
    header: Optional[str] = None
    seq_parts: List[str] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    recs.append((header, "".join(seq_parts)))
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)
        if header is not None:
            recs.append((header, "".join(seq_parts)))
    return recs


def clean_aa(seq: str) -> str:
    return re.sub(r"[^A-Za-z/]", "", (seq or "")).upper()


def split_antigen_antibody(seq: str) -> Tuple[str, str]:
    s = clean_aa(seq)
    if "/" in s:
        antigen, binder = s.split("/", 1)
    else:
        antigen, binder = "", s
    return antigen, binder


def split_vh_vl(binder: str) -> Tuple[str, str]:
    binder = clean_aa(binder).replace("/", "")
    best_idx: Optional[int] = None
    for motif in VL_START_MOTIFS:
        idx = binder.find(motif)
        if idx != -1 and idx > 60:
            if best_idx is None or idx < best_idx:
                best_idx = idx
    if best_idx is None:
        raise ValueError("VL motif not found (e.g., DIQMTQSP...) to split VH/VL.")
    return binder[:best_idx], binder[best_idx:]


def extract_design_name(header: str) -> str:
    return header.split("|", 1)[0].strip()


def parse_stats(header: str) -> Dict[str, float]:
    stats = {}
    for key in ["mpnn", "plddt", "ptm", "pae", "rmsd"]:
        m = re.search(rf"{key}:(-?\d+(\.\d+)?)", header)
        stats[key] = float(m.group(1)) if m else float("nan")
    return stats


# =============================
# FUZZY FR MATCHING (ENDS ONLY)
# =============================
def hamming(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y)


def find_fr_fuzzy(chain_seq: str, fr_seq: str, start_pos: int, end_flex: int) -> Optional[Tuple[int, int]]:
    L = len(fr_seq)
    if L == 0 or start_pos < 0:
        return None

    left = min(end_flex, L)
    right = min(end_flex, max(0, L - left))

    core_start = left
    core_end = L - right
    core = fr_seq[core_start:core_end]

    if not core:
        for i in range(start_pos, len(chain_seq) - L + 1):
            window = chain_seq[i:i + L]
            if hamming(window, fr_seq) <= 2 * end_flex:
                return i, i + L
        return None

    pos = chain_seq.find(core, start_pos)
    while pos != -1:
        fr_start = pos - core_start
        fr_end = fr_start + L
        if fr_start >= start_pos and fr_end <= len(chain_seq):
            window = chain_seq[fr_start:fr_end]
            left_ok = hamming(window[:left], fr_seq[:left]) <= left
            right_ok = hamming(window[core_end:], fr_seq[core_end:]) <= right
            if left_ok and right_ok:
                return fr_start, fr_end
        pos = chain_seq.find(core, pos + 1)

    return None


def match_frameworks_in_order(chain_seq: str, frs: Dict[str, str]) -> Optional[Dict[str, FrameworkHit]]:
    hits: Dict[str, FrameworkHit] = {}
    cursor = 0
    for fr_name in ("FR1", "FR2", "FR3", "FR4"):
        templ = frs[fr_name]
        found = find_fr_fuzzy(chain_seq, templ, cursor, FR_END_FLEX)
        if found is None:
            return None
        start, end = found
        hits[fr_name] = FrameworkHit(fr_name, start, end, templ, chain_seq[start:end])
        cursor = end
    return hits


def pick_best_template(chain_seq: str, chain_type: str) -> Optional[ChainRegions]:
    candidates: List[ChainRegions] = []
    for tmpl_name, tmpl in FRAMEWORK_TEMPLATES.items():
        frs = tmpl.get(chain_type)
        if not frs:
            continue
        hits = match_frameworks_in_order(chain_seq, frs)
        if hits:
            candidates.append(ChainRegions(tmpl_name, chain_type, chain_seq, hits, {}))

    if not candidates:
        return None

    def spec_score(c: ChainRegions) -> int:
        frs = FRAMEWORK_TEMPLATES[c.template_name][chain_type]
        return sum(len(frs[k]) for k in ("FR1", "FR2", "FR3", "FR4"))

    candidates.sort(key=spec_score, reverse=True)
    return candidates[0]


def extrapolate_cdrs(reg: ChainRegions) -> None:
    fr1, fr2, fr3, fr4 = (
        reg.fr_hits["FR1"],
        reg.fr_hits["FR2"],
        reg.fr_hits["FR3"],
        reg.fr_hits["FR4"],
    )
    reg.cdrs = {
        "CDR1": (fr1.end, fr2.start, reg.sequence[fr1.end:fr2.start]),
        "CDR2": (fr2.end, fr3.start, reg.sequence[fr2.end:fr3.start]),
        "CDR3": (fr3.end, fr4.start, reg.sequence[fr3.end:fr4.start]),
    }


# =============================
# LIABILITY SCAN
# =============================
def format_site(letter: str, pos: int, tag: str) -> str:
    return f"{letter}{pos}({tag})"


def scan_cdr(seq: str, tag: str, offset: int) -> Dict[str, List[str]]:
    hits = {k: [] for k in LIAB_COLUMNS}

    for i, aa in enumerate(seq):
        pos = offset + i + 1
        if aa == "C":
            hits["Unpaired_Cys_C"].append(format_site("C", pos, tag))
        if aa == "M":
            hits["Met_oxidation_M"].append(format_site("M", pos, tag))
        if aa == "W":
            hits["Trp_oxidation_W"].append(format_site("W", pos, tag))

    for i in range(len(seq) - 2):
        if seq[i] == "N" and seq[i + 1] != "P" and seq[i + 2] in ("S", "T"):
            hits["N_linked_glyco_NXS_NXT_XnotP"].append(f"{seq[i:i+3]}{offset+i+1}({tag})")

    for motif in ("NG", "NS", "NT"):
        for m in re.finditer(motif, seq):
            hits["Asn_deamidation_NG_NS_NT"].append(f"{motif}{offset+m.start()+1}({tag})")

    for motif in ("DG", "DS", "DT", "DD", "DH"):
        for m in re.finditer(motif, seq):
            hits["Asp_isomerisation_DG_DS_DT_DD_DH"].append(f"{motif}{offset+m.start()+1}({tag})")

    for motif in ("KE", "KD", "EK", "ED"):
        for m in re.finditer(motif, seq):
            hits["Lysine_glycation_KE_KD_EK_ED"].append(f"{motif}{offset+m.start()+1}({tag})")

    if seq.startswith("E"):
        hits["N_terminal_glutamate_E"].append(format_site("E", offset + 1, tag))

    for motif in ("RGD", "RYD", "LDV"):
        for m in re.finditer(motif, seq):
            hits["Integrin_binding_RGD_RYD_LDV"].append(f"{motif}{offset+m.start()+1}({tag})")

    for m in re.finditer("GPR", seq):
        hits["CD11c_CD18_binding_GPR"].append(f"GPR{offset+m.start()+1}({tag})")

    for m in re.finditer("DP", seq):
        hits["Fragmentation_DP"].append(f"DP{offset+m.start()+1}({tag})")

    for motif in ("RR", "VG", "VV", "VW", "WV", "WW", "WWW"):
        for m in re.finditer(motif, seq):
            hits["Polyreactivity_RR_VG_VV_VW_WV_WW_WWW_WXW"].append(f"{motif}{offset+m.start()+1}({tag})")

    for i in range(len(seq) - 2):
        if seq[i] == "W" and seq[i + 2] == "W":
            hits["Polyreactivity_RR_VG_VV_VW_WV_WW_WWW_WXW"].append(f"{seq[i:i+3]}{offset+i+1}({tag})")

    return hits


def join_hits(xs: List[str]) -> str:
    return ";".join(xs)


# =============================
# SORTING (NaN-safe)
# =============================
def safe_float(x, default: float) -> float:
    try:
        v = float(x)
        return default if math.isnan(v) else v
    except Exception:
        return default


def safe_int(x, default: int) -> int:
    try:
        return int(x)
    except Exception:
        return default


# =============================
# MAIN
# =============================
def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    records = read_fasta(DESIGN_FASTA)

    rows: List[Dict[str, str]] = []

    for header, seq in records:
        design_name = extract_design_name(header)
        stats = parse_stats(header)

        antigen_seq, binder_seq = split_antigen_antibody(seq)
        antigen_seq = antigen_seq.replace("/", "")
        binder_seq = binder_seq.replace("/", "")

        row: Dict[str, str] = {"design_name": design_name}
        for k in LIAB_COLUMNS:
            row[k] = ""

        row.update({
            "total_liabilities": "",
            "mpnn": stats["mpnn"],
            "plddt": stats["plddt"],
            "ptm": stats["ptm"],
            "pae": stats["pae"],
            "rmsd": stats["rmsd"],
            "design_header": header,
            "status": "FAIL",
            "fail_reason": "",
            "vh_template": "",
            "vl_template": "",
            "VH_sequence": "",
            "VL_sequence": "",
            "VH_CDR1": "", "VH_CDR2": "", "VH_CDR3": "",
            "VL_CDR1": "", "VL_CDR2": "", "VL_CDR3": "",
            "binder_sequence": binder_seq,
            "antigen_sequence": antigen_seq,
        })

        try:
            vh_seq, vl_seq = split_vh_vl(binder_seq)
            row["VH_sequence"] = vh_seq
            row["VL_sequence"] = vl_seq
            row["binder_sequence"] = vh_seq + vl_seq
        except Exception as e:
            row["fail_reason"] = f"SPLIT_VH_VL: {e}"
            rows.append(row)
            continue

        vh_reg = pick_best_template(vh_seq, "VH")
        vl_reg = pick_best_template(vl_seq, "VL")
        if vh_reg is None or vl_reg is None:
            row["fail_reason"] = f"FRAMEWORK_MATCH_FAILED (FR_END_FLEX={FR_END_FLEX})"
            rows.append(row)
            continue

        extrapolate_cdrs(vh_reg)
        extrapolate_cdrs(vl_reg)

        row["vh_template"] = vh_reg.template_name
        row["vl_template"] = vl_reg.template_name

        row["VH_CDR1"] = vh_reg.cdrs["CDR1"][2]
        row["VH_CDR2"] = vh_reg.cdrs["CDR2"][2]
        row["VH_CDR3"] = vh_reg.cdrs["CDR3"][2]
        row["VL_CDR1"] = vl_reg.cdrs["CDR1"][2]
        row["VL_CDR2"] = vl_reg.cdrs["CDR2"][2]
        row["VL_CDR3"] = vl_reg.cdrs["CDR3"][2]

        agg = {k: [] for k in LIAB_COLUMNS}
        vh_len = len(vh_seq)

        for cdr in ("CDR1", "CDR2", "CDR3"):
            c_start, _, c_seq = vh_reg.cdrs[cdr]
            hits = scan_cdr(c_seq, f"H-{cdr}", offset=c_start)
            for k in LIAB_COLUMNS:
                agg[k].extend(hits[k])

        for cdr in ("CDR1", "CDR2", "CDR3"):
            c_start, _, c_seq = vl_reg.cdrs[cdr]
            hits = scan_cdr(c_seq, f"L-{cdr}", offset=vh_len + c_start)
            for k in LIAB_COLUMNS:
                agg[k].extend(hits[k])

        total = sum(len(agg[k]) for k in LIAB_COLUMNS)
        row["total_liabilities"] = str(total)
        for k in LIAB_COLUMNS:
            row[k] = join_hits(agg[k])

        row["status"] = "OK"
        row["fail_reason"] = ""
        rows.append(row)

    fieldnames = (
        ["design_name"]
        + LIAB_COLUMNS
        + ["total_liabilities", "mpnn", "plddt", "ptm", "pae", "rmsd"]
        + [
            "design_header", "status", "fail_reason",
            "vh_template", "vl_template",
            "VH_sequence", "VL_sequence",
            "VH_CDR1", "VH_CDR2", "VH_CDR3",
            "VL_CDR1", "VL_CDR2", "VL_CDR3",
            "binder_sequence", "antigen_sequence",
        ]
    )

    with open(OUT_REPORT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    # ✅ Sorting (robust + OK first):
    def is_ok(r: Dict[str, str]) -> int:
        return 0 if r.get("status") == "OK" else 1  # OK first

    def fmt_num(v, ndp: int = 3) -> str:
        try:
            f = float(v)
            if math.isnan(f):
                return ""
            # avoid scientific notation, keep stable
            return f"{f:.{ndp}f}"
        except Exception:
            return ""

    # Normalize numeric fields to strings (prevents Excel-ish 1.0 issues downstream)
    for r in rows:
        r["mpnn"] = fmt_num(r.get("mpnn", ""), ndp=3)
        r["plddt"] = fmt_num(r.get("plddt", ""), ndp=2)
        r["ptm"] = fmt_num(r.get("ptm", ""), ndp=3)
        r["pae"] = fmt_num(r.get("pae", ""), ndp=3)
        r["rmsd"] = fmt_num(r.get("rmsd", ""), ndp=3)

    rows_sorted = sorted(rows, key=lambda r: (
        is_ok(r),
        safe_int(r.get("total_liabilities"), default=10**9),            # 0 best
        safe_float(r.get("pae"), default=float("inf")),                 # low best
        -safe_float(r.get("plddt"), default=float("-inf")),             # high best
        safe_float(r.get("mpnn"), default=float("inf")),                # low best
        -safe_float(r.get("ptm"), default=float("-inf")),               # high best
        safe_float(r.get("rmsd"), default=float("inf")),                # low best
    ))

    with open(OUT_SORTED, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows_sorted)

    ok = sum(1 for r in rows if r.get("status") == "OK")
    fail = len(rows) - ok
    print(f"Finished.\nWrote:\n  {OUT_REPORT}\n  {OUT_SORTED}")
    print(f"Records: {len(rows)} | OK: {ok} | FAIL: {fail} | FR_END_FLEX={FR_END_FLEX}")


if __name__ == "__main__":
    main()
