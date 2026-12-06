# SNH phylogeny and ASR — outcome

Three analyses, SH cluster, 2026-12-03/04. All six artefacts produced; all
three trees read out. Details per tier in `t1_nodes.md`, `t1mask_nodes.md`,
`t2_nodes.md`.

| | t1 | t1mask | t2 |
|---|---|---|---|
| scope | Metazoa, full length | same, QPGY masked | all eukaryotes, SNH only |
| tips × sites | 1,348 × **401** | 1,348 × **207** | 1,441 × **75** |
| model | JTT+F+I+R8 | Q.YEAST+F+R7 | JTT+R7 |
| best logL | −113,970.831 | −60,080.556 | −39,625.497 |
| wall clock | 14h 06m | 4h 50m | 5h 21m |
| ML search rule | **unmet** (cap at 1001) | **unmet** (cap at 401) | **unmet** (cap at 401) |
| UFBoot | **0.981** (target 0.99) | 0.972 ✓ (target 0.97) | **0.794** (target 0.97) |
| near-zero branches | 347 | 426 | 563 |
| ASR state | 94 MB, 1,346 nodes × 401 | 48 MB, 1,346 × 207 | 19 MB, 1,439 × 75 |

**Every run exited on an iteration cap.** t1 missed UFBoot by 0.007 after its
search rule was reset by a 2.5-logL improvement (0.002% of the score) at
iteration 944. t2 missed both rules by a wide margin.

## The three target nodes

### SS18/SS18L1 duplication — recovered

> **Correction, 2026-12-04.** This section previously read "half recovered,
> not datable". That was an artefact of the test, not a property of the tree.
> See "The duplication node" below; the superseded reasoning is kept at the
> end of the section so the change is visible.

| | t1 | t1mask |
|---|---|---|
| SS18L1 clade | **574 tips, SH-aLRT 99.7 / UFBoot 100** | **574 tips, SH-aLRT 99.7 / UFBoot 100** |
| membership | 574/574 Vertebrata | 574/574 Vertebrata |
| non-vertebrates inside | 0 | 0 |
| SS18 daughter of the duplication node | **388 tips, SH-aLRT 97.1 / UFBoot 98** | 388 tips, 87.9 / 93 |
| clade holding *all 969* vertebrates | 1,068 tips, SH-aLRT 0 / UFBoot 38 | 1,071 tips, 23.3 / 21 |

The two trees share only **514 of 1,345 bipartitions (38%)** yet return the
*identical* SS18L1 clade with the identical support. The clade is therefore
robust to masking the low-complexity region and to the topological uncertainty
elsewhere — a stronger statement than its support value alone.

#### The duplication node

Walking up from the SS18L1 clade for as long as every tip in the clade is a
vertebrate stops at a clade of **965 tips, 965 of 965 Vertebrata**, whose two
daughters are the **SS18L1 group (577 tips, 416 annotated `SS18L1`)** and the
**SS18 group (388 tips, 261 annotated `SS18`)**. A node whose two daughters are
the two paralogue groups is the duplication node, and it has both daughters.

| | t1 | t1mask |
|---|---|---|
| the node | 965 tips, **SH-aLRT 98.3 / UFBoot 91** | 965 tips, **88.0 / 100** |
| membership | 965/965 Vertebrata | 965/965 Vertebrata |
| SS18L1 daughter | 577 tips, 16.6 / 48 | 577 tips, 92.4 / 98 |
| SS18 daughter | 388 tips, **97.1 / 98** | 388 tips, 87.9 / 93 |

Both consensus trees (`t1.contree`, `t1mask.contree`) contain the same clade with
the same two daughters. Four trees, one answer, including the same four tips left
outside.

The same four vertebrate tips fall outside in every tree. All four are
unreviewed, and none is evidence against the node:

| tip | domain coverage | identity to mouse | conspecific inside |
|---|---|---|---|
| `A0ACM8AH33` *Petromyzon marinus* | 70/70 | 47% | yes — `A0AAJ7T949`, 70/70 at 54% |
| `A0A4W3JY42` *Callorhinchus milii* | 70/70 | 52% | yes — `A0A4W3GV52`, 49/70 at 39% |
| `A0ACE2XIY2` *Leuciscus chuanchicus* | 32/70 | 30% | congener only — *L. waleckii*, 70/70 at 56% |
| `A0A8C4PXK1` *Eptatretus burgeri* | 70/70 | 53% | **no** — the only hagfish record |

Three of the four are second, more divergent records from a species or genus
already inside the clade. *L. chuanchicus* is a 1,486-residue entry covering 32
of 70 domain positions at 30% identity, which reads as mis-annotated or fused.

**Superseded reasoning.** The first pass asked for an edge separating *all 969*
vertebrate tips from all non-vertebrates. There is none, and the smallest clade
holding all 969 admits 99 invertebrates at SH-aLRT 0. Both figures are correct;
the all-or-nothing requirement is what turned a supported node into an absent
one, because those four tips are enough to destroy the bipartition.

Four `SS18L1`-annotated tips were excluded as annotation artefacts — all
unreviewed invertebrates (*Stylophora pistillata*, *Amphibalanus amphitrite*,
*Pseudolycoriella hygida*, *Eumeta variegata*), i.e. automated symbol
propagation onto a single-copy invertebrate gene.

### Bilaterian node — not recovered

Zero separating edges at 401 sites and at 207. The smallest clade containing all
14 non-bilaterians (Cnidaria 10, Porifera 3, Ctenophora 1) holds 383 tips, 360
of them bilaterian. **This needs more non-bilaterian taxa, not more sites or
more compute.**

**Re-tested the corrected way, 2026-12-05.** The duplication node above was
missed by an all-or-nothing bipartition test, so this node was re-asked the same
way `group_monophyly.py` asks it: the largest clade admitting *no* member of the
other group, read on both sides of every edge. The vertebrate control returns
965 of 969 at 98.3 / 91, reproducing the duplication result through independent
code. For bilaterians the answer is **965 of 1,325 (72.8%)** — and the clade it
finds is that same vertebrate clade. In all four trees.

So the two cases are not alike. Vertebrates need 4 of 969 tips removed (0.4%)
to form a clean clade; bilaterians need 360 of 1,325 (27%), and the largest
bilaterian-only group in the tree is just the vertebrates. **The negative
stands**, and it is not an artefact of the test that produced the false negative
for the duplication.

(The 9 tips whose clade is recorded only as `Metazoa` are unassigned below
Metazoa and are counted on neither side.)

### Plant–animal split — not usable

The tier-2 tree **fails a positive control**: Opisthokonta (animals + fungi) has
**zero separating edges**, and the 42 fungi sit on the *plant* side. The edge
that does separate plants from animals is that same artefactual edge, at
**SH-aLRT 88.1 / UFBoot 50** (alternative candidate 77/17). Metazoa itself
comes out at UFBoot 17, Viridiplantae at 50; only fungal monophyly is clean
(95.5/100).

75 amino-acid sites cannot resolve eukaryote-deep relationships for 1,441 tips.
**The plant–animal split should not be reported from this tree**, and the
deepest states in `t2.asr.state` inherit the defect.

## Bearing on the literature

de Bruijn & Geurts van Kessel 2006 call the duplication vertebrate-specific;
GeneCards places the last common ancestor in Bilateria. The duplication node is
recovered in four trees and **both of its daughters are vertebrate-only**: 965 of
965 inside, every one of the 379 invertebrate tips outside. That is a stronger
version of the vertebrate-specific reading than the first pass could offer — the
node itself is no longer missing. It still rests on the *absence* of invertebrate
SS18L1 orthologues, which gene loss or proteome sampling would also produce, so
it remains consistent with, not a demonstration of.

The plant homology stands on **identity, not topology**: SNH ↔ *Arabidopsis*
GIF1 at 54%, independently matching Kim & Kende's reported 53–57%. That is an
alignment measurement and does not depend on any tree here.

## Nothing here touches `panel/`

`panel/snh_positions.tsv` and its recorded sha256 are prereg freeze artefacts.
No reconstruction above has been used to revise them; that would be a §10
amendment to discuss, not a silent rebuild.

## Next step for ASR, and its one blocker

`trim_alignment.py` reports kept-column counts but does not write the kept
indices, so ASR site *n* cannot yet be named as an SNH residue. Both inputs are
in place: `t1.aln` (1,348 × 10,657, unmodified since 2026-12-03 12:02:19) and
`Q62280_Ss18_Mus_musculus`, the same mouse parent the panel is indexed on.
Recomputing the 401 kept columns and reading that sequence's residue at each
gives the mapping. Ancestral states for the SS18L1 ancestor are interpretable;
those at the unresolved deep nodes are not.
