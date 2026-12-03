"""Library-aware spacer correction and UMI collapsing helpers.

SpacerCorrector snaps an observed spacer to the library ("whitelist") spacer within
1 edit (substitution, and optionally a single-base insertion/deletion), only when
that library spacer is unique. Exact library matches always win. All 1-edit
neighbors are precomputed, so each lookup is a single dict access (indels cost
no extra runtime per read).
"""
BASES = "ACGTN"


def _neighbors(seq, indels):
    """Yield (variant, kind) for every sequence within 1 edit of seq."""
    for i, b in enumerate(seq):
        for x in BASES:
            if x != b:
                yield seq[:i] + x + seq[i + 1:], "sub"
    if indels:
        for i in range(len(seq)):
            yield seq[:i] + seq[i + 1:], "indel"          # observed read skipped a base
        for i in range(len(seq) + 1):
            for x in BASES:
                yield seq[:i] + x + seq[i:], "indel"      # observed read gained a base


class SpacerCorrector:
    def __init__(self, library_seqs, indels=True):
        self.exact = set(library_seqs)
        nb = {}
        for s in self.exact:
            for v, kind in _neighbors(s, indels):
                if v in self.exact:
                    continue
                prev = nb.get(v)
                if prev is None:
                    nb[v] = (s, kind)
                elif prev[0] != s:
                    nb[v] = (None, "ambiguous")
        self.nb = nb
        self.cache = {}

    def correct(self, seq):
        """Return (library_seq or None, kind); kind in exact/sub/indel/ambiguous/none."""
        hit = self.cache.get(seq)
        if hit is not None:
            return hit
        if seq in self.exact:
            hit = (seq, "exact")
        else:
            t = self.nb.get(seq)
            hit = t if t is not None else (None, "none")
        self.cache[seq] = hit
        return hit


def hamming1(a, b):
    """True if equal-length a, b differ at <= 1 position."""
    if len(a) != len(b):
        return False
    d = 0
    for x, y in zip(a, b):
        if x != y:
            d += 1
            if d > 1:
                return False
    return True


def collapse_umis(umi_reads):
    """Greedy UMI collapse: the most-read UMI absorbs any not-yet-assigned UMI
    within Hamming 1, then the next, and so on. Returns {umi: parent_umi}."""
    if len(umi_reads) == 1:
        u = next(iter(umi_reads))
        return {u: u}
    order = sorted(umi_reads, key=lambda u: (-umi_reads[u], u))
    parent = {}
    for u in order:
        if u in parent:
            continue
        parent[u] = u
        for v in order:
            if v not in parent and hamming1(u, v):
                parent[v] = u
    return parent
