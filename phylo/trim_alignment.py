#!/usr/bin/env python3
"""Trim alignment columns. Stands in for trimAl, which is not installed.

Two independent filters, each reported so the effect is visible rather than
assumed:

  --max-gap F     drop a column whose gap fraction exceeds F (default 0.5).
                  Standard practice; a column present in under half the taxa
                  carries more alignment uncertainty than signal.

  --mask-lowcomp F  drop a column where the share of Q, P, G, Y and M among its
                  non-gap residues exceeds F. Off by default.

The second exists because human SS18 residues 71-418 are 73% Q+P+G+Y+M -- the
QPGY and Met-rich region. It aligns within Metazoa and not to plants, and
low-complexity sequence is weak phylogenetic evidence even where it does align.
Rather than pick one treatment, the pipeline builds the tier-1 tree both ways:
if the SS18/SS18L1 duplication node survives masking, it does not rest on the
low-complexity region.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

LOWCOMP = set("QPGYM")


def read_fasta(path: Path) -> list:
    out, name, buf = [], None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        out.append((name, "".join(buf)))
    return out


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("infile")
    p.add_argument("outfile")
    p.add_argument("--max-gap", type=float, default=0.5)
    p.add_argument("--mask-lowcomp", type=float, default=None)
    a = p.parse_args()

    recs = read_fasta(Path(a.infile))
    if not recs:
        sys.exit("ABORT: no sequences in %s" % a.infile)
    width = len(recs[0][1])
    if any(len(s) != width for _, s in recs):
        sys.exit("ABORT: %s is not an alignment (ragged lengths)" % a.infile)

    keep, by_gap, by_lc = [], 0, 0
    for i in range(width):
        col = [s[i] for _, s in recs]
        gap = sum(1 for c in col if c in "-.") / len(col)
        if gap > a.max_gap:
            by_gap += 1
            continue
        if a.mask_lowcomp is not None:
            res = [c for c in col if c not in "-."]
            if res and sum(1 for c in res if c in LOWCOMP) / len(res) > a.mask_lowcomp:
                by_lc += 1
                continue
        keep.append(i)

    if not keep:
        sys.exit("ABORT: every column was trimmed")

    with open(a.outfile, "w", encoding="utf-8", newline="") as fh:
        for name, s in recs:
            t = "".join(s[i] for i in keep)
            fh.write(">%s\n" % name)
            for j in range(0, len(t), 60):
                fh.write(t[j:j + 60] + "\n")

    # A taxon reduced to nothing but gaps would make IQ-TREE's tree meaningless
    # for it while still placing it somewhere, so say so loudly.
    empty = [n for n, s in recs
             if not any(s[i] not in "-." for i in keep)]
    print("%s: %d taxa, %d columns -> %d kept "
          "(%d over %.0f%% gaps, %d low-complexity)"
          % (Path(a.infile).name, len(recs), width, len(keep), by_gap,
             100 * a.max_gap, by_lc))
    if empty:
        print("WARNING: %d taxa are all-gap after trimming: %s"
              % (len(empty), ", ".join(empty[:5])))
    return 0


if __name__ == "__main__":
    sys.exit(main())
