# Tier 1, low-complexity masked — node support

Source: SH cluster job 92, `~/snh_phylo_fast/t1mask.*`, read 2026-12-03.
Alignment `t1mask.trim.aln`: **1,348 sequences × 207 amino-acid sites**
(202 parsimony-informative, 1 constant). Model **Q.YEAST+F+R7** (BIC).
Best score −60,080.556; consensus tree logL −60,073.923.

## How the run terminated — read this before the numbers

- **UFBoot converged**: correlation 0.972 against the `--bcor 0.97` target.
- **The ML tree search did NOT satisfy its own stopping rule.** Last
  improvement was iteration 311; the run stopped at iteration 401 because
  `--nmax 400` capped it, 10 iterations short of the 100 quiet iterations the
  rule requires. The topology may not be the global optimum.
- IQ-TREE warns of **426 near-zero internal branches (<0.0048)**. On 207 sites
  with 1,348 tips a large part of this tree is effectively unresolved, and no
  single node should be read as though the rest were solid.

Trees are **unrooted** (see `run_phylo.sh`). A "node" below is an edge's
bipartition, so nothing here depends on a rooting choice.

## SS18 / SS18L1 duplication

| | |
|---|---|
| SS18L1 clade | **574 tips, recovered** |
| support | **SH-aLRT 99.7 / UFBoot 100** |
| membership | **574 of 574 are Vertebrata**; 0 non-vertebrates |
| contents | all 416 cleanly annotated SS18L1 tips + 158 unannotated vertebrates |

All **379 non-vertebrate tips** and all **14 non-bilaterian tips** fall
**outside** this clade. There is no recovered invertebrate SS18L1 orthologue.

Four tips annotated `SS18L1` sit on the SS18 side: `A0A2B4RU37`
(*Stylophora pistillata*, coral), `A0A6A4W3U0` (*Amphibalanus amphitrite*,
barnacle), `A0A9Q0RYU7` (*Pseudolycoriella hygida*), `A0A4C1ZJC3`
(*Eumeta variegata*). All four are unreviewed invertebrates — automated symbol
propagation onto the single invertebrate family member, not topological
conflict. With them excluded the SS18/SS18L1 split is clean across three
consecutive candidate edges, supported 92.4/98, 99.7/100 and 100/100.

**The duplication node itself is not identifiable.** It would be the node whose
two daughters are vertebrate SS18 and vertebrate SS18L1. SS18L1 is resolved;
its reciprocal is not — see below. What this tree supports is the existence and
vertebrate-exclusive membership of the SS18L1 clade, not a dated duplication.

## Vertebrata — not monophyletic

| | |
|---|---|
| edges separating Vertebrata from non-vertebrates | **0** |
| smallest clade holding all 969 vertebrates | 1,071 tips, **102 invertebrates inside** |
| its support | **SH-aLRT 23.3 / UFBoot 21** |

So vertebrate SS18 is interleaved with the invertebrate single-copy genes. This
is why the duplication node cannot be placed from this tree.

## Bilaterian node — not recovered

| | |
|---|---|
| edges separating non-Bilateria from Bilateria | **0** |
| smallest clade holding all 14 non-bilaterians | 383 tips, **360 of them bilaterian** |
| its support | SH-aLRT 88 / UFBoot 100 (for a clade that is *not* the bilaterian node) |

14 non-bilaterian tips (Cnidaria 10, Porifera 3, Ctenophora 1) on 207 sites do
not carry this node. The bilaterian ancestor is **not** addressed by this tree.

## What this does and does not say about the literature dispute

de Bruijn & Geurts van Kessel 2006 read the SS18/SS18L1 duplication as
vertebrate-specific; GeneCards places the last common ancestor in Bilateria.
A vertebrate-only SS18L1 clade at 100 UFBoot, with every invertebrate outside
it, leans toward the vertebrate-specific reading.

It is **not** decisive, for three reasons: the evidence is the *absence* of
invertebrate SS18L1 orthologues, which gene loss or incomplete proteome
sampling would also produce; the reciprocal vertebrate-SS18 clade is
unresolved (UFBoot 21), so the duplication node is not placed; and the search
hit its iteration cap. The unmasked tier-1 tree (job 89, 401 sites) is the
better test and was still running when this was written.

## ASR

`t1mask.asr.state` — 48,384,835 B, marginal posteriors over all 20 amino acids
for **1,346 internal nodes** × 207 sites. Not yet mapped back to SNH residue
positions: `trim_alignment.py` reports kept-column counts but does not write
the kept indices, so the 207 retained columns must be recomputed from `t1.aln`
before any ancestral state can be assigned to an SNH position.
