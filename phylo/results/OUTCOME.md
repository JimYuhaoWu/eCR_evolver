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

### SS18/SS18L1 duplication — half recovered, not datable

| | t1 | t1mask |
|---|---|---|
| SS18L1 clade | **574 tips, SH-aLRT 99.7 / UFBoot 100** | **574 tips, SH-aLRT 99.7 / UFBoot 100** |
| membership | 574/574 Vertebrata | 574/574 Vertebrata |
| non-vertebrates inside | 0 | 0 |
| reciprocal (vertebrate SS18) | **SH-aLRT 0 / UFBoot 38** | SH-aLRT 23.3 / UFBoot 21 |

The two trees share only **514 of 1,345 bipartitions (38%)** yet return the
*identical* SS18L1 clade with the identical support. The clade is therefore
robust to masking the low-complexity region and to the topological uncertainty
elsewhere — a stronger statement than its support value alone.

The duplication **node** needs both daughters. Vertebrate SS18 is not resolved:
**zero edges separate vertebrates from non-vertebrates** in either tree, and the
smallest clade holding all 969 vertebrates admits 99 invertebrates at SH-aLRT 0.
**No date can be placed on the duplication.**

Four `SS18L1`-annotated tips were excluded as annotation artefacts — all
unreviewed invertebrates (*Stylophora pistillata*, *Amphibalanus amphitrite*,
*Pseudolycoriella hygida*, *Eumeta variegata*), i.e. automated symbol
propagation onto a single-copy invertebrate gene.

### Bilaterian node — not recovered

Zero separating edges at 401 sites and at 207. The smallest clade containing all
14 non-bilaterians (Cnidaria 10, Porifera 3, Ctenophora 1) holds 383 tips, 360
of them bilaterian. **This needs more non-bilaterian taxa, not more sites or
more compute.**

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
GeneCards places the last common ancestor in Bilateria. A vertebrate-only
SS18L1 clade at UFBoot 100, replicated across two alignments, with all 379
invertebrates outside it, **leans to the vertebrate-specific reading** — but the
evidence is the *absence* of invertebrate SS18L1 orthologues, which gene loss or
proteome sampling would also produce, and the reciprocal clade is unsupported.
Consistent with, not a demonstration of.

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
