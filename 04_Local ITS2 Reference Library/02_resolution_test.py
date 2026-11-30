#!/usr/bin/env python3
import numpy as np
import pandas as pd
from Bio import AlignIO

ALN_FILE = "aligned.fasta"
META    = "metadata.tsv"

# --- read data ---
meta = pd.read_csv(META, sep="\t")
meta["Genus"] = meta["Genus"].fillna("NA").astype(str)
meta["Species"] = meta["Species"].fillna("NA").astype(str)

aln = AlignIO.read(ALN_FILE, "fasta")
ids = [r.id for r in aln]
seqs = np.array([list(str(r.seq).upper()) for r in aln])

valid = np.isin(seqs, list("ACGT"))

def p_distance(i, j):
    vi = valid[i] & valid[j]
    n = vi.sum()
    if n == 0:
        return np.nan
    return (seqs[i, vi] != seqs[j, vi]).sum() / n

n = len(ids)
D = np.full((n, n), np.nan)
for i in range(n):
    D[i, i] = 0.0
    for j in range(i + 1, n):
        d = p_distance(i, j)
        D[i, j] = D[j, i] = d

df = meta.set_index("SequenceID").reindex(ids).reset_index()

# --- distance classes ---
pairs = []
for i in range(n):
    for j in range(i + 1, n):
        si, gi = df.loc[i, "Species"], df.loc[i, "Genus"]
        sj, gj = df.loc[j, "Species"], df.loc[j, "Genus"]
        d = D[i, j]
        if pd.isna(d):
            continue
        if si != "NA" and si == sj:
            cls = "within_species"
        elif gi != "NA" and gi == gj:
            cls = "within_genus_between_species"
        else:
            cls = "between_genus"
        pairs.append((cls, d))

pairs_df = pd.DataFrame(pairs, columns=["class", "p_distance"])
pairs_df.to_csv("distance_pairs.tsv", sep="\t", index=False)

# --- summary ---
summary = pairs_df.groupby("class")["p_distance"].agg(
    n="count", min="min", median="median", max="max"
)
summary.to_csv("distance_summary.tsv", sep="\t")

# --- LOOCV nearest neighbor ---
pred_rows = []
species_correct = genus_correct = resolved = 0

for i in range(n):
    di = D[i].copy()
    di[i] = np.nan
    j = np.nanargmin(di)

    true_sp, true_g = df.loc[i, ["Species", "Genus"]]
    pred_sp, pred_g = df.loc[j, ["Species", "Genus"]]

    sp_ok = (true_sp != "NA" and true_sp == pred_sp)
    g_ok  = (true_g  != "NA" and true_g  == pred_g)

    if true_sp != "NA":
        resolved += 1
        species_correct += int(sp_ok)
        genus_correct   += int(g_ok)

    pred_rows.append({
        "Query": ids[i],
        "TrueSpecies": true_sp,
        "TrueGenus": true_g,
        "NearestNeighbor": ids[j],
        "NN_Species": pred_sp,
        "NN_Genus": pred_g,
        "p_distance": di[j],
        "SpeciesCorrect": sp_ok,
        "GenusCorrect": g_ok
    })

pred = pd.DataFrame(pred_rows)
pred.to_csv("loocv_predictions.tsv", sep="\t", index=False)

species_acc = species_correct / resolved if resolved else np.nan
genus_acc   = genus_correct / resolved if resolved else np.nan

with open("resolution_report.txt", "w") as f:
    f.write("=== RESOLUTION REPORT (ITS2 Sanger reference) ===\n\n")
    f.write(f"N sequences: {n}\n")
    f.write(f"N with species label: {resolved}\n\n")
    f.write("LOOCV nearest-neighbor accuracy:\n")
    f.write(f"Species-level accuracy: {species_acc:.3f}\n")
    f.write(f"Genus-level accuracy:   {genus_acc:.3f}\n")

print("DONE: resolution_report.txt created")

