"""Single mode theseus chimera filter (TPT, Dixit et al. 2016).

Input : collapse_umis_single.py output (gRNA_name cell umi Num_Obs), one row per molecule
Output: molecules with TPT >= threshold (cell umi gRNA_name Num_Obs total_reads tpt),
        plus a TPT histogram (tpt, transcripts).

TPT per (cell, UMI) = reads of the guide / reads of all guides in that cell+UMI.

Usage: theseus_impl.py <in.tsv> <out.tsv> <threshold> <out_hist.tsv>
"""
import sys

import numpy as np
import pandas as pd

infile, out_file, thresh, out_hist = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]

umi_obs = pd.read_csv(infile, sep="\t")
for c in ("cell", "umi", "gRNA_name", "Num_Obs"):
    if c not in umi_obs.columns:
        raise ValueError(f"Missing required column: {c}")

counts = umi_obs.groupby(["cell", "umi", "gRNA_name"], as_index=False)["Num_Obs"].sum()
counts["total_reads"] = counts.groupby(["cell", "umi"])["Num_Obs"].transform("sum")
counts["tpt"] = counts["Num_Obs"] / counts["total_reads"]

hist = counts["tpt"].value_counts().rename_axis("tpt").reset_index(name="transcripts")
hist.sort_values("tpt", ascending=False).to_csv(out_hist, sep="\t", index=False)

keep = counts["tpt"] >= thresh
print(f"Theseus (min TPT {thresh}): removed {np.round(100 * (1 - keep.mean()), 3)}% of molecules")
counts[keep].to_csv(out_file, sep="\t", index=False)
print("Done!")
