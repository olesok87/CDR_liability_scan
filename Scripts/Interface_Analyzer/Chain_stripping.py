import os

# ---------- USER INPUT ----------
input_dir = r"C:\Users\aszyk\PycharmProjects\CDR_liability_scan\Best_candidates\Best_8\pdb"

# Recommend separate output folder to avoid reprocessing
output_dir = os.path.join(input_dir, "chain_filtered")
os.makedirs(output_dir, exist_ok=True)

chain_to_keep = input("Enter chain ID to keep (e.g., B): ").strip().upper()

if len(chain_to_keep) != 1 or not chain_to_keep.isalnum():
    raise ValueError("Please enter a single chain letter/number (e.g., A, B, C, 1).")

print(f"\nKeeping chain: {chain_to_keep}")
print(f"Processing folder: {input_dir}")
print(f"Writing outputs to: {output_dir}\n")


def is_already_filtered(fname: str) -> bool:
    # Avoid processing outputs like xxx_B.pdb or xxx_A.pdb
    base = os.path.splitext(fname)[0]
    return base.endswith(f"_{chain_to_keep}")


# ---------- PROCESS FILES ----------
for filename in os.listdir(input_dir):
    if not filename.lower().endswith(".pdb"):
        continue

    if is_already_filtered(filename):
        continue  # skip outputs from previous runs

    input_path = os.path.join(input_dir, filename)

    base_name = os.path.splitext(filename)[0]
    output_filename = f"{base_name}_{chain_to_keep}.pdb"
    output_path = os.path.join(output_dir, output_filename)

    kept_atoms = 0
    wrote_ter = False

    with open(input_path, "r", encoding="utf-8", errors="ignore") as infile, open(output_path, "w", encoding="utf-8") as outfile:
        for line in infile:
            rec = line[:6].strip()

            if rec in ("ATOM", "HETATM"):
                # PDB chain ID is column 22 (0-based index 21) but guard for short lines
                chain_id = line[21] if len(line) > 21 else ""
                chain_id = chain_id.strip()

                if chain_id == chain_to_keep:
                    outfile.write(line)
                    kept_atoms += 1

            elif rec == "TER":
                # Only write TER if we actually wrote atoms
                if kept_atoms > 0 and not wrote_ter:
                    outfile.write("TER\n")
                    wrote_ter = True

        # Always terminate PDB file cleanly if anything was written
        if kept_atoms > 0:
            outfile.write("END\n")

    if kept_atoms == 0:
        # Remove empty output so folder doesn't fill with junk
        try:
            os.remove(output_path)
        except OSError:
            pass
        print(f"Skipped (no atoms for chain {chain_to_keep}): {filename}")
    else:
        print(f"Saved: {output_filename}  (atoms kept: {kept_atoms})")

print("\nDone.")