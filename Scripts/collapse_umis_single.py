"""Single mode: collapse UMIs before theseus.

Input : guides.txt from process_guides_new.py (spacer cell umi gRNA_name; one row per
        assigned read, already library-corrected)
Output: one row per (gRNA, cell, UMI) molecule with its read count (Num_Obs),
        for theseus_impl.py.

UMIs are collapsed within (cell, gRNA) at Hamming <= 1 (reads summed).

Usage: collapse_umis_single.py <guides.txt> <out.tsv>
"""
import sys
from collections import defaultdict

from spacer_correction import collapse_umis

guides_txt, out_tsv = sys.argv[1:3]
intern = sys.intern

# (cell, gRNA) -> {umi: reads}
groups = defaultdict(lambda: defaultdict(int))
with open(guides_txt) as f:
    h = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(h)}
    iC, iU, iG = ix["cell"], ix["umi"], ix["gRNA_name"]
    for line in f:
        x = line.rstrip("\n").split("\t")
        if len(x) == len(h):
            groups[(intern(x[iC]), intern(x[iG]))][x[iU]] += 1

with open(out_tsv, "w") as f:
    f.write("gRNA_name\tcell\tumi\tNum_Obs\n")
    for (cell, name), ur in groups.items():
        p = collapse_umis(ur) if len(ur) > 1 else {u: u for u in ur}
        mol = defaultdict(int)
        for u, r in ur.items():
            mol[p[u]] += r
        for u, r in mol.items():
            f.write(f"{name}\t{cell}\t{u}\t{r}\n")
print("Done!")
