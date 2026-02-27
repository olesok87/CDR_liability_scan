# ============================================================
# InterfaceAnalyzer scorefile ranking (WT-referenced filtering, RAW-value scoring)
#
# KEEP:
#   - Initial filtering: keep designs with Δ dG_separated vs WT < DDG_WINDOW
#   - Graph unchanged: x = Δ dG_separated vs WT, y = composite_score
#
# CHANGE:
#   - Composite score is now computed from RAW values (not WT deltas) using:
#       dG_separated                 (0.2)  lower is better
#       dG_separated/dSASAx100       (0.1)  lower is better
#       delta_unsatHbonds            (0.2)  lower is better
#       dSASA_hphobic                (0.1)  higher is better
#       dSASA_polar                  (0.1)  higher is better
#       hbonds_int                   (0.1)  higher is better
#       sc_value                     (0.1)  higher is better
#       packstat                     (0.1)  higher is better
#       side2_normalized             (0.1)  lower is better
#
#   - In CSV outputs: after side2_normalized, include (no scoring):
#       fa_rep, fa_dun, rama_prepro
#
#   - Final CSV includes ALL .sc columns (the SCORE: ... list), plus computed columns.
#   - Terminal printing keeps same behavior, but prints scoring columns first, then the rest.
# ============================================================

import os
import matplotlib
matplotlib.use("Agg")  # avoid Tk/Tcl backend issues; saves PNG without GUI

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# =========================
# USER SETTINGS (UNCHANGED)
# =========================
SCOREFILE = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\Scripts\Interface_Analyzer\input\pack_input_score.sc"

BASE_DIR = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\Scripts\Interface_Analyzer"
OUT_CSV_COMPARE = os.path.join(BASE_DIR, "best_compare_scores.csv")
OUT_CSV_TOP = os.path.join(BASE_DIR, "best_composite_calculated.csv")
OUT_FIG = os.path.join(BASE_DIR, "best_compare_figure.png")

DDG_WINDOW = 3     # Filter 1 threshold (REU)
TOP_N = 10         # highlight top N as winners (orange)

# ensure output folder exists
os.makedirs(BASE_DIR, exist_ok=True)

# =========================
# LOAD ROSETTA SCORE FILE
# =========================
with open(SCOREFILE, "r") as f:
    lines = f.readlines()

header = next(l for l in lines if l.startswith("SCORE:") and "description" in l)
cols = header.strip().split()[1:]  # all .sc columns (everything after SCORE:)

rows = []
for l in lines:
    if l.startswith("SCORE:") and "description" not in l:
        parts = l.strip().split()[1:]
        if len(parts) == len(cols):
            rows.append(parts)

df = pd.DataFrame(rows, columns=cols)

# numeric conversion
for c in df.columns:
    if c != "description":
        df[c] = pd.to_numeric(df[c], errors="coerce")

# =========================
# FIND WT
# =========================
wt_rows = df[df["description"].str.contains("WT", case=False, na=False)]
if wt_rows.empty:
    raise ValueError("WT row not found. Ensure WT description contains 'WT'.")

wt = wt_rows.iloc[0]
wt_name = wt["description"]

# =========================
# REQUIRED COLUMNS (for filtering/scoring/extra diagnostics)
# =========================
DG_COL = "dG_separated"
DG_PER_SASA_COL = "dG_separated/dSASAx100"
UNSAT_COL = "delta_unsatHbonds"
SASA_HPHOBIC_COL = "dSASA_hphobic"
SASA_POLAR_COL = "dSASA_polar"
HBONDS_INT_COL = "hbonds_int"
SC_COL = "sc_value"
PACKSTAT_COL = "packstat"
SIDE2_COL = "side2_normalized"

# diagnostics to appear after side2_normalized (no scoring)
FA_REP_COL = "fa_rep"
FA_DUN_COL = "fa_dun"
RAMA_COL = "rama_prepro"

required = [
    "description",
    DG_COL,
    DG_PER_SASA_COL,
    UNSAT_COL,
    SASA_HPHOBIC_COL,
    SASA_POLAR_COL,
    HBONDS_INT_COL,
    SC_COL,
    PACKSTAT_COL,
    SIDE2_COL,
    FA_REP_COL,
    FA_DUN_COL,
    RAMA_COL,
]
missing = [c for c in required if c not in df.columns]
if missing:
    raise ValueError(f"Missing required columns in .sc: {missing}")

# =========================
# DATA QUALITY FILTERS
# =========================
clean_df = df.dropna(subset=required).copy()

# split WT vs designs
designs_raw = clean_df[clean_df["description"] != wt_name].copy()

# =========================
# ADD Δ dG_separated vs WT (for filtering + plot X axis)
# =========================
designs_raw["d_dG_separated"] = designs_raw[DG_COL] - wt[DG_COL]

# =========================
# ROBUST SCALING (RAW VALUES) FOR COMPOSITE SCORE
#   Composite convention: 1.0 best, 0.0 worst
# =========================
def robust_scale(series: pd.Series, higher_is_better: bool) -> np.ndarray:
    lo = np.nanpercentile(series, 5)
    hi = np.nanpercentile(series, 95)
    if np.isclose(hi, lo):
        scaled = np.zeros(len(series))
    else:
        clipped = np.clip(series.to_numpy(dtype=float), lo, hi)
        scaled = (clipped - lo) / (hi - lo)

    # Return "badness" in [0..1] where 0 = best, 1 = worst
    # If higher is better, invert so bigger -> smaller badness.
    return 1.0 - scaled if higher_is_better else scaled

# =========================
# COMPOSITE WEIGHTS (as requested) + internal normalization
# =========================
W_DG = 0.20
W_DG_PER_SASA = 0.10
W_UNSAT = 0.20
W_SASA_H = 0.10
W_SASA_P = 0.10
W_HBONDS = 0.10
W_SC = 0.10
W_PACK = 0.10
W_SIDE2 = 0.10

W_SUM = (W_DG + W_DG_PER_SASA + W_UNSAT + W_SASA_H + W_SASA_P +
         W_HBONDS + W_SC + W_PACK + W_SIDE2)

# normalized weights used for scoring (ratios preserved)
wDG = W_DG / W_SUM
wDGps = W_DG_PER_SASA / W_SUM
wUN = W_UNSAT / W_SUM
wSH = W_SASA_H / W_SUM
wSP = W_SASA_P / W_SUM
wHB = W_HBONDS / W_SUM
wSC = W_SC / W_SUM
wPK = W_PACK / W_SUM
wS2 = W_SIDE2 / W_SUM

# =========================
# SCORE ALL DESIGNS (so plot stays "all designs")
# =========================
designs_all = designs_raw.copy()

# scaled "badness" terms (0 best -> 1 worst)
designs_all["s_dG"] = robust_scale(designs_all[DG_COL], higher_is_better=False)
designs_all["s_dG_per_sasa"] = robust_scale(designs_all[DG_PER_SASA_COL], higher_is_better=False)
designs_all["s_unsat"] = robust_scale(designs_all[UNSAT_COL], higher_is_better=False)
designs_all["s_sasa_h"] = robust_scale(designs_all[SASA_HPHOBIC_COL], higher_is_better=True)
designs_all["s_sasa_p"] = robust_scale(designs_all[SASA_POLAR_COL], higher_is_better=True)
designs_all["s_hbonds"] = robust_scale(designs_all[HBONDS_INT_COL], higher_is_better=True)
designs_all["s_sc"] = robust_scale(designs_all[SC_COL], higher_is_better=True)
designs_all["s_pack"] = robust_scale(designs_all[PACKSTAT_COL], higher_is_better=True)
designs_all["s_side2"] = robust_scale(designs_all[SIDE2_COL], higher_is_better=False)

# raw composite "badness"
designs_all["score_raw"] = (
    wDG   * designs_all["s_dG"] +
    wDGps * designs_all["s_dG_per_sasa"] +
    wUN   * designs_all["s_unsat"] +
    wSH   * designs_all["s_sasa_h"] +
    wSP   * designs_all["s_sasa_p"] +
    wHB   * designs_all["s_hbonds"] +
    wSC   * designs_all["s_sc"] +
    wPK   * designs_all["s_pack"] +
    wS2   * designs_all["s_side2"]
)

# Convert to: 1 best, 0 worst
designs_all["composite_score"] = 1.0 - designs_all["score_raw"]

# =========================
# APPLY FILTER 1 FOR OUTPUTS + WINNERS (UNCHANGED FILTER)
# =========================
rank_df = designs_all[designs_all["d_dG_separated"] < DDG_WINDOW].copy()
rank_df = rank_df.sort_values("composite_score", ascending=False)  # higher is better

winners_df = rank_df.head(TOP_N).copy()
winners = set(winners_df["description"].tolist())

# =========================
# BUILD WT ROW FOR OUTPUTS (WT has composite_score set to 1.0; deltas = 0)
# =========================
wt_row = pd.Series(dtype=object)
wt_row["description"] = wt_name

# add all original .sc columns into WT row
for c in df.columns:
    wt_row[c] = wt[c]

# computed columns
wt_row["d_dG_separated"] = 0.0
wt_row["s_dG"] = np.nan
wt_row["s_dG_per_sasa"] = np.nan
wt_row["s_unsat"] = np.nan
wt_row["s_sasa_h"] = np.nan
wt_row["s_sasa_p"] = np.nan
wt_row["s_hbonds"] = np.nan
wt_row["s_sc"] = np.nan
wt_row["s_pack"] = np.nan
wt_row["s_side2"] = np.nan
wt_row["score_raw"] = np.nan
wt_row["composite_score"] = 1.0

# =========================
# OUTPUT COLUMN ORDERING
#   - scoring columns first
#   - then side2_normalized, then (fa_rep, fa_dun, rama_prepro)
#   - then all remaining .sc columns (in original header order)
#   - then the scaling columns at the end
# =========================
scoring_cols_order = [
    "description",
    "composite_score",
    DG_COL,
    DG_PER_SASA_COL,
    UNSAT_COL,
    SASA_HPHOBIC_COL,
    SASA_POLAR_COL,
    HBONDS_INT_COL,
    SC_COL,
    PACKSTAT_COL,
    SIDE2_COL,
    FA_REP_COL,
    FA_DUN_COL,
    RAMA_COL,
    "d_dG_separated",  # keep close to scoring block (also used by plot)
]

# all .sc columns in original order (from file header)
all_sc_cols_in_order = [c for c in cols if c in df.columns]  # should match df.columns order

# avoid duplicates: keep scoring_cols_order first, then remaining .sc columns
remaining_sc = [c for c in all_sc_cols_in_order if c not in scoring_cols_order]

# scaling columns (computed)
scale_cols = [
    "s_dG", "s_dG_per_sasa", "s_unsat", "s_sasa_h", "s_sasa_p",
    "s_hbonds", "s_sc", "s_pack", "s_side2", "score_raw"
]

final_cols = scoring_cols_order + remaining_sc + [c for c in scale_cols if c in designs_all.columns]

# =========================
# SAVE best_compare_scores.csv  (WT + Filter1-passing, ranked)
# includes ALL .sc columns + computed columns
# =========================
combined_df = pd.concat([pd.DataFrame([wt_row]), rank_df], ignore_index=True)

# ensure all needed columns exist (if any missing due to concat)
for c in final_cols:
    if c not in combined_df.columns:
        combined_df[c] = np.nan

combined_df = combined_df[final_cols]

# round numeric columns to 1 decimal for CSV
num_cols = combined_df.select_dtypes(include=[np.number]).columns
combined_df[num_cols] = combined_df[num_cols].round(1)

combined_df.to_csv(OUT_CSV_COMPARE, index=False)

# =========================
# SAVE best_composite_calculated.csv  (Top N winners table)
# ALSO includes ALL .sc columns (requested) + computed columns, same order
# =========================
top_df = pd.concat([pd.DataFrame([wt_row]), winners_df], ignore_index=True)
for c in final_cols:
    if c not in top_df.columns:
        top_df[c] = np.nan
top_df = top_df[final_cols]
top_num_cols = top_df.select_dtypes(include=[np.number]).columns
top_df[top_num_cols] = top_df[top_num_cols].round(1)
top_df.to_csv(OUT_CSV_TOP, index=False)

# =========================
# GRAPH (UNCHANGED LOOK)
# x = Δ dG_separated vs WT (d_dG_separated)
# y = composite_score (0..1; 1 best)
# winners highlighted from Filter1-passing
# =========================
FIG_W, FIG_H = 3.6, 2.1
DPI = 600

x_all = designs_all["d_dG_separated"]
y_all = designs_all["composite_score"]
is_winner_all = designs_all["description"].isin(winners)

plt.figure(figsize=(FIG_W, FIG_H), dpi=DPI)

plt.scatter(
    x_all,
    y_all,
    s=20,
    alpha=0.8,
    color="grey",
    edgecolors="none"
)

plt.scatter(
    x_all[is_winner_all],
    y_all[is_winner_all],
    s=40,
    color="orange",
    edgecolors="black",
    linewidths=0.4
)

plt.axvline(0, linewidth=0.8)

plt.ylim(0, 1)
plt.gca().yaxis.set_major_formatter(lambda v, pos: f"{v:.1f}")
plt.gca().xaxis.set_major_formatter(lambda v, pos: f"{v:.1f}")

plt.title("Binding vs Composite Score", fontsize=14, pad=6)
plt.xlabel("Δ dG_separated (REU)", fontsize=12)
plt.ylabel("Composite score", fontsize=12)

plt.xticks(fontsize=10)
plt.yticks(fontsize=10)

plt.tight_layout()
plt.savefig(OUT_FIG, dpi=DPI, bbox_inches="tight")
plt.close()

# =========================
# PRINTING (keep printing; scoring first; then everything else)
# =========================
pd.set_option("display.float_format", lambda v: f"{v:.1f}")

print("WT:", wt_name)
print("\nSaved outputs:")
print("  CSV (WT + Filter1 + ranked):", OUT_CSV_COMPARE)
print("  CSV (WT + Top winners):     ", OUT_CSV_TOP)
print("  Figure (all designs):       ", OUT_FIG)

# Console table: WT + winners, scoring columns first, then all the rest (same as CSV order)
console_table = top_df.copy()
print("\nWT + Top {} winners (ALL .sc values; scoring columns first):".format(TOP_N))
print(console_table.to_string(index=False))