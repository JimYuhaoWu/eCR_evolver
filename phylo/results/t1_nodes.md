# Tier 1, full-length Metazoa — node support

Source: SH cluster job 89, `~/snh_phylo/t1.*` (snapshot in `~/snh_phylo/t1_final/`),
read 2026-12-04. Alignment `t1.trim.aln`: **1,348 sequences × 401 amino-acid
sites** (396 parsimony-informative, 1 constant). Model **JTT+F+I+R8** (BIC).
Best score −113,970.831; consensus tree logL −113,963.844.
Wall clock **14h 06m** on 96 cores.

## How the run terminated

- **Completed after 1,001 iterations — the `--nmax 1000` cap.**
- **UFBoot did not converge**: 0.983 then 0.981 at the last two checks, against
  the 0.99 default target. It sat in 0.981–0.983 for the final 300 iterations.
- The ML search rule *was* satisfied at iteration 900, then reset by a better
  tree at iteration 944 (−113,970.854, an improvement of **2.5 log-likelihood
  units** on a score of 113,971 — about 0.002%). So the search exited inside its
  own 100-iteration window, not by converging.
- **347 near-zero internal branches (<0.0025)**.

Trees are unrooted; a "node" below is an edge's bipartition, so nothing here
depends on a rooting choice.

## SS18 / SS18L1 — the one solid result

| | |
|---|---|
| SS18L1 clade | **574 tips, recovered** |
| support | **SH-aLRT 99.7 / UFBoot 100** |
| membership | **574 of 574 Vertebrata**; 0 non-vertebrates, 0 non-bilaterians |

Three consecutive edges separate the 279 SS18 tips from the 416 cleanly
annotated SS18L1 tips, supported **99.7/100**, **99.8/100** and 16.6/48. All
379 non-vertebrate tips fall on the SS18 side.

Four tips annotated `SS18L1` sit on the SS18 side and were excluded as
annotation artefacts: `A0A2B4RU37` (*Stylophora pistillata*), `A0A6A4W3U0`
(*Amphibalanus amphitrite*), `A0A9Q0RYU7` (*Pseudolycoriella hygida*),
`A0A4C1ZJC3` (*Eumeta variegata*) — all unreviewed invertebrates, i.e. automated
symbol propagation onto the single invertebrate family member.

### This result is robust where the rest of the tree is not

The masked tree (`t1mask`, 207 sites, different model Q.YEAST+F+R7, separate
job) returns **the identical clade**: 574 tips, all vertebrate, support
99.7/100. Yet the two trees share only **514 of 1,345 bipartitions (38%)**.

So the SS18L1 clade survives both the removal of the QPGY/Met-rich region and
the large topological uncertainty elsewhere. That is a stronger claim than its
support value alone, and it is the reason this one node can be reported while
most of this tree cannot.

## The duplication node itself — not placeable

| | |
|---|---|
| edges separating Vertebrata from non-vertebrates | **0** |
| smallest clade holding all 969 vertebrates | 1,068 tips, **99 invertebrates inside** |
| its support | **SH-aLRT 0 / UFBoot 38** |

The duplication node would be the node whose two daughters are vertebrate SS18
and vertebrate SS18L1. SS18L1 is resolved; vertebrate SS18 is not — it is
interleaved with the invertebrate single-copy genes at SH-aLRT 0. The masked
tree fails the same way (UFBoot 21), so this is not a masking artefact.

**No date can be put on the duplication from this tree.**

## Bilaterian node — not recovered

| | |
|---|---|
| edges separating non-Bilateria from Bilateria | **0** |
| smallest clade holding all 14 non-bilaterians | 383 tips, **360 of them bilaterian** |

14 non-bilaterian tips (Cnidaria 10, Porifera 3, Ctenophora 1) do not carry
this node at either 401 or 207 sites. The bilaterian ancestor is **not**
addressed. Fixing it needs more non-bilaterian taxa, not more sites.

## Bearing on the literature dispute

de Bruijn & Geurts van Kessel 2006 read the SS18/SS18L1 duplication as
vertebrate-specific; GeneCards places the last common ancestor in Bilateria.

A vertebrate-only SS18L1 clade at UFBoot 100, replicated across two alignments,
with every one of 379 invertebrates and all 14 non-bilaterians outside it,
**leans toward the vertebrate-specific reading**. It does not settle it:

1. The evidence is the **absence** of invertebrate SS18L1 orthologues, which
   lineage-specific loss or incomplete proteome sampling would also produce.
2. The **reciprocal** clade (vertebrate SS18) is unresolved at SH-aLRT 0, so
   the duplication node is not placed — only one of its two daughters is.
3. Both runs exited on iteration caps with UFBoot short of target.

So: consistent with a vertebrate-specific duplication, not a demonstration of
one. Saying otherwise would overstate what 401 columns of a QPGY-rich protein
can carry.

## ASR

Job 93 (`t1.asr.*`), ancestral states on this fixed topology under
JTT+F+I+R8. Mapping its sites back to SNH residue numbers requires recomputing
the 401 kept columns from `t1.aln` (1,348 × 10,657, unmodified since
2026-12-03 12:02:19) and reading the residue of `Q62280_Ss18_Mus_musculus` —
the same mouse parent `panel/snh_positions.tsv` is indexed on. The ancestral
states for the SS18L1 clade's own ancestor are interpretable; those at the
unresolved deep nodes are not.
