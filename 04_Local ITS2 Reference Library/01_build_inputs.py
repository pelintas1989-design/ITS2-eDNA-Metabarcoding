#!/usr/bin/env python3
import re, glob
import pandas as pd
from Bio import SeqIO

FASTA_DIR = "haplotip_analizi"
TAX_FILE  = "sanger.taxonomy.txt"

# -------------------------------
# 1) Taxonomy parse (robust)
# sample:##  +  Genus  +  Species
# -------------------------------
meta_tax = []
with open(TAX_FILE, "r", encoding="cp1254", errors="replace") as f:
    header = f.readline()  # başlığı geç
    for line in f:
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) < 3:
            continue

        sample = parts[0].lower()  # sample:1

        last = parts[-1]
        prev = parts[-2]
        genus = prev

        if last.lower() in ("sp.", "sp", "spp.", "spp"):
            species = f"{genus} sp."
        else:
            species = f"{genus} {last}"

        if genus.upper() == "NA":
            genus = "NA"
        if species.upper() == "NA":
            species = "NA"

        meta_tax.append((sample, genus, species))

tax = pd.DataFrame(meta_tax, columns=["Sample_norm", "Genus", "Species"]).drop_duplicates()
tax = tax.set_index("Sample_norm", drop=True)

# -------------------------------
# 2) Read FASTAs and build all_sequences.fasta
# -------------------------------
records = []
meta_rows = []

fasta_files = sorted(glob.glob(f"{FASTA_DIR}/*.fasta"))
sample_pat = re.compile(r"(sample:\d+)", re.IGNORECASE)

for fp in fasta_files:
    for rec in SeqIO.parse(fp, "fasta"):
        hdr = rec.description
        m = sample_pat.search(hdr)
        if not m:
            raise ValueError(f"Header içinde sample:## yok: {fp} :: {hdr}")

        sample = m.group(1).lower()   # sample:1
        rec.id = sample
        rec.name = sample
        rec.description = ""
        records.append(rec)

# -------------------------------
# 3) Merge taxonomy → metadata.tsv
# -------------------------------
for rec in records:
    s = rec.id  # sample:#
    if s in tax.index:
        row = tax.loc[s]
        meta_rows.append({
            "SequenceID": rec.id,
            "Sample": s,
            "Genus": str(row["Genus"]),
            "Species": str(row["Species"])
        })
    else:
        meta_rows.append({
            "SequenceID": rec.id,
            "Sample": s,
            "Genus": "NA",
            "Species": "NA"
        })

meta = pd.DataFrame(meta_rows)

# -------------------------------
# 4) Write outputs
# -------------------------------
SeqIO.write(records, "all_sequences.fasta", "fasta")
meta.to_csv("metadata.tsv", sep="\t", index=False)

print(f"OK: all_sequences.fasta ({len(records)} seq) + metadata.tsv")
print("Example metadata:")
print(meta.head(5).to_string(index=False))

