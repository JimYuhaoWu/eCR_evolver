#!/usr/bin/env python3
"""Read node support for named clades out of an IQ-TREE tree.

The trees are inferred UNROOTED (see run_phylo.sh), so a "node" here is an
edge's bipartition: the set of tips on one side. A group is recovered by the
tree exactly when one side of some bipartition equals that group's tip set --
no rooting needed, and no rooting assumed.

Where a group is NOT recovered exactly, printing nothing would hide the result.
So we also report the smallest clade that does contain all of the group, and
how many foreign tips it drags in. That number is the finding when the clean
one is unavailable.

Support on the ML tree (.treefile) is "SH-aLRT/UFBoot"; on .contree it is
UFBoot alone.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from Bio import Phylo


def popcount(x: int) -> int:
    return bin(x).count("1")


def load_bipartitions(path: Path):
    """-> (tip_index, bipartitions) where each entry is (mask, label, n_tips)."""
    tree = Phylo.read(str(path), "newick")
    tips = tree.get_terminals()
    idx = {t.name: i for i, t in enumerate(tips)}
    full = (1 << len(tips)) - 1

    masks: dict[int, int] = {}          # id(clade) -> mask
    biparts = []
    for clade in reversed(list(tree.find_clades(order="level"))):
        if clade.is_terminal():
            masks[id(clade)] = 1 << idx[clade.name]
            continue
        m = 0
        for ch in clade.clades:
            m |= masks[id(ch)]
        masks[id(clade)] = m
        label = clade.name if clade.name else (
            str(clade.confidence) if clade.confidence is not None else "")
        if m != full:                   # the root clade is not an edge
            biparts.append((m, label, popcount(m)))
    return idx, full, biparts


def report(name: str, members: set, idx: dict, full: int, biparts: list) -> None:
    missing = sorted(m for m in members if m not in idx)
    present = [m for m in members if m in idx]
    if not present:
        print(f"\n{name}: NO tips of this group are in the tree")
        return
    target = 0
    for m in present:
        target |= 1 << idx[m]
    n = len(present)
    comp = full ^ target

    print(f"\n{name}: {n} tips"
          + (f" ({len(missing)} named tips absent from this tree)" if missing else ""))

    exact = [(lab, sz) for (mask, lab, sz) in biparts
             if mask == target or mask == comp]
    if exact:
        lab, sz = exact[0]
        print(f"  RECOVERED as a clade. support (SH-aLRT/UFBoot) = {lab or 'n/a'}")
        return

    # Not recovered. Smallest clade containing all of it, on either side.
    best = None
    for (mask, lab, sz) in biparts:
        for side, ssz in ((mask, sz), (comp_of := full ^ mask, popcount(comp_of))):
            if side & target == target:          # superset
                if best is None or ssz < best[0]:
                    best = (ssz, lab)
    print("  NOT recovered as a clade.")
    if best:
        ssz, lab = best
        print(f"  smallest clade containing all {n}: {ssz} tips "
              f"(+{ssz - n} foreign), support = {lab or 'n/a'}")
    else:
        print("  no clade contains all of it (it spans the whole tree)")


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("tree")
    p.add_argument("--report", default="build_report.tsv")
    p.add_argument("--tier", default="tier1", choices=("tier1", "tier2"))
    a = p.parse_args()

    rows = [r for r in csv.DictReader(open(a.report, encoding="utf-8"),
                                      delimiter="\t") if r[a.tier] == "yes"]
    idx, full, biparts = load_bipartitions(Path(a.tree))
    print(f"{Path(a.tree).name}: {len(idx)} tips, {len(biparts)} internal edges")

    by_gene: dict[str, set] = {}
    by_clade: dict[str, set] = {}
    for r in rows:
        g = r["gene"].strip().upper()
        if g:
            by_gene.setdefault(g, set()).add(r["label"])
        by_clade.setdefault(r["clade"], set()).add(r["label"])

    if a.tier == "tier1":
        groups = [
            ("SS18 (by symbol)", by_gene.get("SS18", set())),
            ("SS18L1 (by symbol)", by_gene.get("SS18L1", set())),
            ("SS18 + SS18L1 together", by_gene.get("SS18", set())
                                       | by_gene.get("SS18L1", set())),
            ("non-Bilateria (Cnidaria+Porifera+Ctenophora)",
             by_clade.get("Cnidaria", set()) | by_clade.get("Porifera", set())
             | by_clade.get("Ctenophora", set())),
            ("Vertebrata", by_clade.get("Vertebrata", set())),
            ("Insecta", by_clade.get("Insecta", set())),
            ("Nematoda", by_clade.get("Nematoda", set())),
        ]
    else:
        groups = [
            ("Viridiplantae", by_clade.get("Viridiplantae", set())),
            ("Metazoa (all animal clades)",
             set().union(*[v for k, v in by_clade.items() if k in {
                 "Vertebrata", "Insecta", "Arthropoda", "Nematoda",
                 "Platyhelminthes", "Mollusca", "Cnidaria", "Echinodermata",
                 "Annelida", "Cephalochordata", "Porifera", "Tunicata",
                 "Ctenophora", "Metazoa"}] or [set()])),
            ("Fungi", by_clade.get("Fungi", set())),
            ("Rhodophyta", by_clade.get("Rhodophyta", set())),
        ]

    for name, members in groups:
        report(name, members, idx, full, biparts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
