#!/usr/bin/env python3
"""Build the two sequence sets for the SNH family phylogeny and ASR.

Runs offline from the committed cache; `--fetch` refreshes it from UniProt.

Two tiers, because one alignment cannot do both jobs. Full-length SS18 aligns
over 405 of 418 residues to Nematostella but only 16-164 to Arabidopsis GIF1,
since human SS18 residues 71-418 are 73% Q+P+G+Y+M. So:

  tier 1  full-length, Metazoa only      -> SS18/SS18L1 duplication, bilaterian node
  tier 2  SNH window, all eukaryotes     -> plant-animal split, deepest ancestor

Neither set is filtered by gene symbol. The paralogues are what the tree is
meant to resolve: if the SS18 and SS18L1 clades each hold only vertebrates and
are sisters, the duplication is vertebrate-specific; if invertebrate sequences
fall inside them, it is older. Deciding membership by symbol beforehand would
assume the answer, and the symbols are unreliable anyway (eCR_mod_lib's
P10070/GLI2 defect came from trusting a published symbol-to-accession mapping).

Fragments are the main hazard. 859 of 2,939 vertebrate records are under 120 aa
-- isoform and partial-gene entries. On the panel alignment the same hazard cost
281 species, and "rescuing" them by slicing would have injected non-homologous
sequence into every estimate. Here a record is kept only if its SNH is
essentially complete and sits near the N terminus, where every characterised
family member carries it.
"""
from __future__ import annotations

import argparse
import collections
import csv
import sys
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices

HERE = Path(__file__).resolve().parent
RAW = HERE / "ssxt_family_raw.tsv"
TIER1_FA = HERE / "tier1_metazoa_fulllength.fasta"
TIER2_FA = HERE / "tier2_snh_eukaryote.fasta"
REPORT = HERE / "build_report.tsv"

QUERY = "xref:pfam-PF05030 AND keyword:KW-1185"
FIELDS = "accession,id,gene_primary,organism_name,lineage,length,sequence,reviewed"

# The mouse SNH parent, identical to panel/calibration_panel_v1.tsv's parent_wt.
MOUSE_SNH = ("MSVAFAAPRQRGKGEITPAAIQKMLDENNHLIQCIMDYQNKGKASECSQYQQILHTNLV"
             "YLATIADSNQN")

# A record is kept only if the local alignment to MOUSE_SNH covers at least this
# many of the 70 parent positions. 70 would demand an ungapped full-length match
# and throw away every invertebrate: the deep homologues align over 48-56 of 70.
# 45 keeps those and still excludes fragments, which align over far less.
SNH_MIN_COVER = 45
# and the matched block must begin within this many residues of the N terminus.
SNH_MAX_START = 150
# Tier 1 needs a protein with a body, not a lone SNH. Human SS18L2 is 77 aa and
# is essentially a bare SNH domain; in a full-length alignment it would be 80%
# gaps. It belongs in tier 2.
TIER1_MIN_LEN = 200
# Tier 2 keeps the SNH plus this much flank on each side where it exists.
TIER2_FLANK = 15

CLADES = ["Vertebrata", "Tunicata", "Cephalochordata", "Echinodermata",
          "Insecta", "Arthropoda", "Nematoda", "Platyhelminthes", "Mollusca",
          "Annelida", "Cnidaria", "Placozoa", "Porifera", "Ctenophora",
          "Metazoa", "Fungi", "Viridiplantae", "Rhodophyta",
          "Glaucocystophyceae"]
METAZOA = set(CLADES[:15])


def clade_of(lineage: str) -> str:
    for k in CLADES:
        if k in lineage:
            return k
    return "other"


def aligner() -> Align.PairwiseAligner:
    return Align.PairwiseAligner(
        mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-11, extend_gap_score=-1)


def fetch(path: Path) -> None:
    import requests
    url = "https://rest.uniprot.org/uniprotkb/stream"
    s = requests.Session()
    s.headers.update({"User-Agent": "eCR-evolver-phylo/1.0"})
    r = s.get(url, timeout=600, params={"query": QUERY, "fields": FIELDS,
                                        "format": "tsv"})
    r.raise_for_status()
    rel = r.headers.get("X-UniProt-Release", "unknown")
    path.write_text(r.text, encoding="utf-8", newline="")
    print("fetched %s, UniProt release %s" % (path.name, rel))


def load(path: Path) -> list:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def snh_hit(seq: str, al) -> tuple:
    """(start, end, covered, identities) of the SNH block, or None."""
    if not seq:
        return None
    a = al.align(seq, MOUSE_SNH)[0]
    q, t = str(a[0]), str(a[1])
    covered = sum(1 for y in t if y != "-")
    ident = sum(1 for x, y in zip(q, t) if x == y and x != "-")
    qa = a.aligned[0]
    return (int(qa[0][0]), int(qa[-1][-1]), covered, ident)


def slug(s: str) -> str:
    out = "".join(c if (c.isalnum() or c in "._-") else "_" for c in s)
    while "__" in out:
        out = out.replace("__", "_")
    return out.strip("_")


def build(rows: list) -> tuple:
    al = aligner()
    kept, dropped = [], collections.Counter()
    for r in rows:
        seq = (r["Sequence"] or "").strip().upper()
        if not seq:
            dropped["no sequence"] += 1
            continue
        hit = snh_hit(seq, al)
        if hit is None:
            dropped["no SNH alignment"] += 1
            continue
        start, end, cover, ident = hit
        if cover < SNH_MIN_COVER:
            dropped["SNH incomplete in entry"] += 1
            continue
        if start > SNH_MAX_START:
            dropped["SNH not N-terminal"] += 1
            continue
        kept.append({
            "accession": r["Entry"], "entry_name": r["Entry Name"],
            "gene": (r["Gene Names (primary)"] or "").strip(),
            "organism": r["Organism"], "clade": clade_of(r["Taxonomic lineage"]),
            "length": len(seq), "reviewed": r["Reviewed"],
            "snh_start": start + 1, "snh_end": end,
            "snh_cover": cover, "snh_identity": ident, "sequence": seq,
        })

    # One representative per (species, gene symbol): reviewed first, then the
    # longest. A species with two genuine paralogues keeps both; a species with
    # six isoform records under one symbol keeps one.
    groups = collections.defaultdict(list)
    for k in kept:
        groups[(k["organism"], k["gene"].upper())].append(k)
    reps = []
    for key, members in groups.items():
        members.sort(key=lambda m: (m["reviewed"] != "reviewed", -m["length"],
                                    m["accession"]))
        reps.append(members[0])
        dropped["redundant isoform of same species+symbol"] += len(members) - 1
    reps.sort(key=lambda m: (m["clade"], m["organism"], m["gene"], m["accession"]))
    return reps, dropped


def label(r: dict) -> str:
    """The FASTA name for a record.

    Written into build_report.tsv as well, so downstream steps read the label
    instead of rebuilding it. run_phylo.sh picks outgroup taxa out of the
    report; a second implementation of this function in awk would differ on
    some punctuation and silently rebuild the root of the tree.
    """
    return "%s_%s_%s" % (r["accession"], slug(r["gene"] or "na"),
                         slug(r["organism"].split("(")[0].strip())[:34])


def tier2_window(r: dict) -> str:
    lo = max(0, r["snh_start"] - 1 - TIER2_FLANK)
    hi = min(len(r["sequence"]), r["snh_end"] + TIER2_FLANK)
    return r["sequence"][lo:hi]


def write_fasta(path: Path, records: list, extract_snh: bool,
                dedup: bool = False) -> list:
    """Write the FASTA; returns the records actually written.

    `dedup` collapses records whose sequence is byte-identical. Two identical
    sequences are phylogenetically indistinguishable -- they add tips and
    runtime without adding information -- and tier 2 is 2,359 sequences for
    1,441 distinct windows. The representative is the first in the sorted
    order, so the choice is deterministic, and the collapse count is reported.
    """
    seen, written, by_seq = set(), [], {}
    for r in records:
        seq = tier2_window(r) if extract_snh else r["sequence"]
        if dedup:
            if seq in by_seq:
                by_seq[seq]["collapsed"] += 1
                continue
            r = dict(r, collapsed=0)
            by_seq[seq] = r
        name = label(r)
        if name in seen:
            sys.exit("ABORT: duplicate FASTA label %s; IQ-TREE would reject "
                     "the alignment" % name)
        seen.add(name)
        written.append(r)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        for r in written:
            seq = tier2_window(r) if extract_snh else r["sequence"]
            fh.write(">%s\n" % label(r))
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    return written


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--fetch", action="store_true",
                   help="refresh the UniProt cache instead of using it")
    args = p.parse_args()
    if args.fetch:
        fetch(RAW)
    if not RAW.exists():
        sys.exit("ABORT: %s missing; run with --fetch" % RAW.name)

    rows = load(RAW)
    print("raw records: %d" % len(rows))
    reps, dropped = build(rows)
    print("kept after SNH and redundancy filters: %d" % len(reps))
    for reason, n in dropped.most_common():
        print("   dropped %5d  %s" % (n, reason))

    tier1 = [r for r in reps
             if r["clade"] in METAZOA and r["length"] >= TIER1_MIN_LEN]
    tier2 = reps

    # The parent must survive its own filters, or the sets are not comparable
    # with the panel.
    for acc in ("Q62280", "Q15532"):
        if not any(r["accession"] == acc for r in tier2):
            sys.exit("ABORT: parent %s did not survive the filters" % acc)
    if not any(r["clade"] == "Viridiplantae" for r in tier2):
        sys.exit("ABORT: tier 2 has no plant sequence, so it cannot root the "
                 "plant-animal split it exists to place")
    if not any(r["clade"] == "Fungi" for r in tier2):
        sys.exit("ABORT: tier 2 has no fungal outgroup")
    outgroup1 = [r for r in tier1
                 if r["clade"] in ("Cnidaria", "Porifera", "Ctenophora",
                                   "Placozoa")]
    if not outgroup1:
        sys.exit("ABORT: tier 1 has no non-bilaterian animal to root on")

    w1 = write_fasta(TIER1_FA, tier1, extract_snh=False)
    w2 = write_fasta(TIER2_FA, tier2, extract_snh=True, dedup=True)
    n1, n2 = len(w1), len(w2)
    tier1, tier2_written = w1, w2

    # Dedup must not cost a clade its only representative, or the deep nodes
    # tier 2 exists to place would vanish.
    for needed in ("Viridiplantae", "Fungi", "Rhodophyta"):
        if not any(r["clade"] == needed for r in tier2_written):
            sys.exit("ABORT: %s lost every representative to dedup" % needed)

    cols = ["accession", "entry_name", "gene", "organism", "clade", "length",
            "reviewed", "snh_start", "snh_end", "snh_cover", "snh_identity"]
    with open(REPORT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols + ["label", "tier1", "tier2"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        t1 = {r["accession"] for r in tier1}
        t2 = {r["accession"] for r in tier2_written}
        for r in reps:
            row = {c: r[c] for c in cols}
            row["label"] = label(r)
            row["tier1"] = "yes" if r["accession"] in t1 else "no"
            row["tier2"] = "yes" if r["accession"] in t2 else "no"
            w.writerow(row)

    print()
    print("tier 1  %s  %d sequences, %d species, Metazoa, full length"
          % (TIER1_FA.name, n1, len({r["organism"] for r in tier1})))
    for c, n in collections.Counter(r["clade"] for r in tier1).most_common():
        print("          %-20s %4d" % (c, n))
    print("          non-bilaterian outgroup candidates: %d" % len(outgroup1))
    print("tier 2  %s  %d distinct sequences from %d records, %d species, "
          "all eukaryotes, SNH window"
          % (TIER2_FA.name, n2, len(tier2),
             len({r["organism"] for r in tier2_written})))
    for c, n in collections.Counter(r["clade"]
                                    for r in tier2_written).most_common():
        print("          %-20s %4d" % (c, n))
    print("report  %s" % REPORT.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
