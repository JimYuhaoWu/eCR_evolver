#!/usr/bin/env python3
"""Recompute the kept columns of an alignment and name each one by a reference
sequence's residue number, then measure per-column conservation.

The trim rule is trim_alignment.py's, imported rather than restated: same
LOWCOMP set, same gap test, same order. This writes the kept indices that
script reports but does not emit, which is what the ancestral states need in
order to be named as SNH residues.
"""
import sys, collections
sys.path.insert(0, "/public/home/wuyuhao/snh_phylo")
from trim_alignment import read_fasta, LOWCOMP
from pathlib import Path

aln, ref, maxgap, lowcomp, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
lowcomp = None if lowcomp == "none" else float(lowcomp)

recs = read_fasta(Path(aln))
width = len(recs[0][1])
names = [n for n, _ in recs]
seqs = [s for _, s in recs]
print("%s: %d taxa x %d columns" % (aln, len(recs), width))

ri = names.index(ref)
refseq = seqs[ri]

# column -> reference residue number (1-based over non-gap positions of ref)
col2ref = {}
n = 0
for i, c in enumerate(refseq):
    if c not in "-.":
        n += 1
        col2ref[i] = (n, c)
print("reference %s: %d residues" % (ref, n))

keep, by_gap, by_lc = [], 0, 0
for i in range(width):
    col = [s[i] for s in seqs]
    gap = sum(1 for c in col if c in "-.") / len(col)
    if gap > maxgap:
        by_gap += 1; continue
    if lowcomp is not None:
        res = [c for c in col if c not in "-."]
        if res and sum(1 for c in res if c in LOWCOMP) / len(res) > lowcomp:
            by_lc += 1; continue
    keep.append(i)
print("kept %d (%d over gaps, %d low-complexity)" % (len(keep), by_gap, by_lc))

with open(out, "w") as fh:
    fh.write("site\taln_col\tref_pos\tref_aa\tn_nongap\tfrac_identical_to_ref\tmodal_aa\tmodal_frac\tn_distinct\n")
    for k, i in enumerate(keep, 1):
        col = [s[i] for s in seqs]
        res = [c for c in col if c not in "-."]
        rp, ra = col2ref.get(i, ("NA", "-"))
        cnt = collections.Counter(res)
        modal, mc = cnt.most_common(1)[0] if res else ("-", 0)
        fid = (sum(1 for c in res if c == ra) / len(res)) if res and ra != "-" else ""
        fh.write("%d\t%d\t%s\t%s\t%d\t%s\t%s\t%.4f\t%d\n" % (
            k, i, rp, ra, len(res),
            ("%.4f" % fid) if fid != "" else "NA",
            modal, mc / len(res) if res else 0.0, len(cnt)))
print("wrote", out)
