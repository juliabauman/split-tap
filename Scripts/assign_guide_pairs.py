"""Paired mode guide assignment: CROP_read_counts.txt -> per-molecule calls and counts.

Steps
  1. SPACER1 / SPACER2 are each snapped to the library (position-specific lists,
     unique match within 1 substitution or 1-base insertion/deletion; see
     spacer_correction.py).
  2. Corrected pair looked up in spacer_pairs_csv -> Guide1-Guide2_Name.
     Pairs not in the library are dropped.
  3. UMIs collapsed within (cell, pair) at Hamming <= 1 (reads summed).
  4. Theseus chimera filter: TPT per (cell, UMI) = reads of pair / reads of all
     pairs in that cell+UMI; keep TPT >= threshold.
  5. Write one row per surviving molecule (majority tRNA by reads) and
     per-cell pair UMI counts.

Usage: assign_guide_pairs.py <CROP_read_counts.txt> <spacer_pairs.csv> <out_ids> <out_counts> <out_tpt_hist> <threshold>
Input columns: cell umi SPACER1 SPACER2 tRNA ... Num_Obs
"""
import csv
import sys
from collections import Counter, defaultdict

from spacer_correction import SpacerCorrector, collapse_umis

read_counts, pairs_csv, out_ids, out_counts, out_hist = sys.argv[1:6]
threshold = float(sys.argv[6])
intern = sys.intern

# ── library: (Seq1, Seq2_rc) -> pair name ──────────────────────────────────────
pairs = {}
with open(pairs_csv, newline="", encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        s1, s2 = r["Seq1"].strip(), r["Seq2_rc"].strip()
        if s1 + s2 != r["Seq1-Seq2_rc"].strip():
            raise ValueError(f"Seq1+Seq2_rc != Seq1-Seq2_rc for {r['Guide1-Guide2_Name']}")
        pairs[(s1, s2)] = intern(r["Guide1-Guide2_Name"].strip())
corr1 = SpacerCorrector({k[0] for k in pairs})
corr2 = SpacerCorrector({k[1] for k in pairs})

# ── 1-2: correct + assign, aggregate reads by (cell, pair, umi, tRNA) ───────────
agg = defaultdict(int)
with open(read_counts) as f:
    h = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(h)}
    iC, iU, i1, i2, iT, iN = (ix[c] for c in ("cell", "umi", "SPACER1", "SPACER2", "tRNA", "Num_Obs"))
    for line in f:
        x = line.rstrip("\n").split("\t")
        if len(x) != len(h):
            continue
        c1, _ = corr1.correct(x[i1])
        c2, _ = corr2.correct(x[i2])
        label = pairs.get((c1, c2)) if (c1 and c2) else None
        if label is not None:
            agg[(intern(x[iC]), label, x[iU], intern(x[iT]))] += int(x[iN])

# ── 3: UMI collapse within (cell, pair; distance =1) ────────────────────────
groups = defaultdict(lambda: defaultdict(int))
for (cell, label, umi, _t), r in agg.items():
    groups[(cell, label)][umi] += r
parents = {}
for key, ur in groups.items():
    if len(ur) > 1:
        p = collapse_umis(ur)
        if any(k != v for k, v in p.items()):
            parents[key] = p
del groups

mol_reads = defaultdict(int)
mol_trna = defaultdict(int)
for (cell, label, umi, t), r in agg.items():
    p = parents.get((cell, label))
    pu = p[umi] if p else umi
    mol_reads[(cell, pu, label)] += r
    mol_trna[(cell, pu, label, t)] += r
del agg, parents
print(f"Molecules after UMI collapse: {len(mol_reads):,}", flush=True)

# ── 4: theseus (TPT) ───────────────────────────────────────────────────────────
tot = defaultdict(int)
for (cell, umi, _l), r in mol_reads.items():
    tot[(cell, umi)] += r
hist = Counter()
keep = set()
for mol, r in mol_reads.items():
    tpt = r / tot[(mol[0], mol[1])]
    hist[round(tpt, 4)] += 1
    if tpt >= threshold:
        keep.add(mol)
print(f"Theseus (min TPT {threshold}): removed "
      f"{100 * (1 - len(keep) / max(len(mol_reads), 1)):.3f}% of molecules", flush=True)
del tot, mol_reads

with open(out_hist, "w") as f:
    f.write("tpt\ttranscripts\n")
    for k in sorted(hist, reverse=True):
        f.write(f"{k}\t{hist[k]}\n")

# ── 5: outputs ─────────────────────────────────────────────────────────────────
best = {}
for (cell, umi, label, t), r in mol_trna.items():
    mol = (cell, umi, label)
    if mol in keep:
        b = best.get(mol)
        if b is None or r > b[0] or (r == b[0] and t < b[1]):
            best[mol] = (r, t)
del mol_trna

counts = Counter()
with open(out_ids, "w") as f:
    f.write("cell\tumi\ttRNA\tGuide1-Guide2_Name\n")
    for (cell, umi, label) in keep:
        f.write(f"{cell}\t{umi}\t{best[(cell, umi, label)][1]}\t{label}\n")
        counts[(cell, label)] += 1
with open(out_counts, "w") as f:
    f.write("cell\tGuide1-Guide2_Name\tUMI_Count\n")
    for (cell, label), c in counts.items():
        f.write(f"{cell}\t{label}\t{c}\n")
print("Done!")
