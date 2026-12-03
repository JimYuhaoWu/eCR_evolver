# SNH ancestral-sequence reconstruction and family phylogeny

Additive to the pre-registration. **Nothing here touches `panel/`.** The panel's
`snh_positions.tsv` and its recorded sha256 are freeze artefacts; if a
reconstruction changes our view of which positions are conserved, that is an
amendment to discuss under prereg §10, never a silent rebuild.

Status: **datasets built, pipeline validated, first run submitted** (SH cluster
job 89, `~/snh_phylo/`, 96 cores on `n1`). Nothing interpreted yet.

## The datasets, as built

`build_phylo.py` turns the 5,465-record cache into the two tiers. Drops: 561
records whose SNH is **incomplete in the entry**, 89 whose SNH is not
N-terminal, and 2,456 redundant isoforms of the same species and gene symbol.

| | tier 1 | tier 2 |
|---|---|---|
| sequences | 1,348 | 1,441 distinct of 2,359 records |
| species | 1,092 | 1,146 |
| scope | Metazoa, full length, ≥ 200 aa | all eukaryotes, SNH ± 15 aa |
| largest clades | Vertebrata 969, Insecta 210, Arthropoda 45, Nematoda 42 | Vertebrata 507, Viridiplantae 458, Insecta 163, Fungi 42, Rhodophyta 9 |

Neither set is filtered by gene symbol: the paralogues are what the tree has to
resolve, and deciding membership beforehand would assume the answer.

**The full-length alignment is mostly gaps.** MAFFT spreads the 1,348 tier-1
proteins over **10,657 columns**, because the QPGY region varies enormously in
length between taxa; gap-trimming at 50% keeps **401**. Of those 401, **194
(48%) are low-complexity** by the Q/P/G/Y/M test, leaving 207 when masked. So
roughly half of what survives gap-trimming in a "full-length" tier-1 alignment
is still low-complexity sequence, which is why the masked run is a necessary
sensitivity check rather than a formality — and why a duplication node that
survives masking means considerably more than one that does not.

## Why the existing alignment cannot carry a tree

`panel/snh_orthologs.tsv` is 175 vertebrate SNH sequences, each *pairwise*
aligned to the mouse parent and required to be ungapped over all 70 positions.
That is the right input for per-position conservation and the wrong input for a
tree, because it holds almost no phylogenetic signal:

| | |
|---|---|
| species | 175 |
| **distinct 70-mers** | **31** |
| species sharing the single commonest sequence | 84 |
| variable columns | 20 of 70 |
| parsimony-informative columns | **19** |

144 of 175 taxa carry a sequence identical to at least one other, so they can
only form unresolved polytomies, and 19 informative characters cannot resolve
175 tips. Adding more vertebrates does not help — the new taxa carry sequences
already present. The expansion has to be **taxonomic depth**, not more
vertebrates.

## The domain is far older than Vertebrata

The SNH is the Pfam **SSXT** domain (PF05030). Across reference proteomes it
returns **5,465** records: Vertebrata 2,939, Viridiplantae 1,754, Insecta 238,
Nematoda 110, Platyhelminthes 68, Arthropoda (non-insect) 67, Fungi 79,
Mollusca 32, non-vertebrate chordates 25, Cnidaria 11, Echinodermata 7.

Pairwise identity of the 70-aa SNH to the mouse parent (BLOSUM62, local):

| Clade | Organism | Gene | Identity |
|---|---|---|---|
| Cnidaria | *Nematostella vectensis* | — | 43/69 = **62%** |
| Insecta | *Drosophila melanogaster* | CG10565 | 32/56 = 57% |
| Viridiplantae | *Arabidopsis thaliana* | **GIF1** | 28/52 = 54% |
| Viridiplantae | *Oryza sativa* | GIF1 | 28/52 = 54% |
| Platyhelminthes | *Schistosoma haematobium* | SS18 | 28/56 = 50% |
| Nematoda | *Caenorhabditis elegans* | — | 22/48 = 46% |

The plant figure is an independent reproduction of the literature: Kim & Kende
(PNAS 2004) report the GIF N-terminus at **53–57%** identity to the SYT SNH
domain. We measured 54% without reference to that number.

## The constraint that shapes the design

Full-length SS18 is alignable across Metazoa and **not** to plants:

| Comparison | Aligned block | Coverage of the longer protein | Identity |
|---|---|---|---|
| human SS18 ↔ *Nematostella* | 1–405 of 418 | **97%** | 29% |
| human SS18 ↔ *Arabidopsis* GIF1 | 16–164 of 418 | **36%** | 31% |

Because human SS18 residues 71–418 are **73% Q+P+G+Y+M** — the QPGY and
Met-rich low-complexity region. It aligns within Metazoa and not to plants, and
low-complexity sequence should not be trusted for tree inference even where it
does align.

So "build the tree from full-length SS18" and "show the plant–animal split"
cannot be the same tree. The design is two-tier:

- **Tier 1, backbone.** Full-length SS18 / SS18L1 / SS18L2 across Metazoa, with
  the QPGY/Met-rich region masked rather than aligned. This is what dates the
  **SS18/SS18L1 duplication** and places the **bilaterian ancestor**.
- **Tier 2, deep root.** SNH-only alignment adding Viridiplantae GIF, the
  rhodophyte and glaucophyte GIF homologues, and a fungal outgroup, to place the
  **plant–animal split**. It rests on ~70 columns and its deepest ancestral
  states will carry wide posterior uncertainty, which must be reported, not
  smoothed.

ASR runs on Tier 1 for the metazoan nodes and on Tier 2 for the deepest node.

### Two traps already identified

- **Fragment records.** The human SSXT set alone contains entries of 35, 45, 55,
  58, 60, 61, 68, 70, 84, 94, 130 and 152 aa beside the 418-aa canonical SS18 —
  isoform and fragment records. These must be filtered before alignment. This is
  the same truncation trap that dropped 281 species from the panel alignment:
  there, N-terminally truncated gene predictions began *inside* the domain.
- **Paralogue sampling.** The family set is split three ways across the
  vertebrate paralogues — `SS18` 810, `SS18L1` 551, `SS18L2` 453 records
  (case-folded, full 5,465-record set) — and 453 of those are SS18L2, which in
  human is only 77 aa and *is* essentially a lone SNH domain. Sampling by gene
  symbol, or mixing SS18L2 into a full-length alignment, would distort the tree.
  Tier 1 must sample the three paralogues deliberately, and SS18L2 belongs in
  the SNH-only tier.

## Prior work — the gap this sits in

| Work | What it covers | What it leaves open |
|---|---|---|
| Chen et al. 2024, *BMC Genomics* 25:74 ([PMC10795294](https://pmc.ncbi.nlm.nih.gov/articles/PMC10795294/)) | GRF and GIF families across **29 Archaeplastida genomes** (26 green plants, 2 rhodophytes, 1 glaucophyte). 78 GIF genes in two groups: A = 26, angiosperm-only, incl. AtGIF2/3; B = 52, most lineages, incl. AtGIF1. GIF already present in the rhodophyte *C. merolae*, so GIF predates green plants and is older than GRF. Ka/Ks for GIF 0.294 (A) and 0.207 (B) — strong purifying selection, GIF more conserved than GRF. | **No animal sequences. No opisthokont outgroup. No ancestral reconstruction.** No specific conserved SNH residues identified. |
| de Bruijn & Geurts van Kessel 2006, *Cytogenet Genome Res* 112:222 ([PMID 16484776](https://pubmed.ncbi.nlm.nih.gov/16484776/)) | Vertebrate SS18 and SS18L1 lie in **co-linear segments**, read as a "relatively recent genomic duplication". Used the SNH domain to find SS18L1, SS18L2 and orthologues. | Which invertebrates were searched is not stated in the abstract. No phylogeny. |
| Kim & Kende 2004, *PNAS* 101:13374–13379 ([10.1073/pnas.0405450101](https://doi.org/10.1073/pnas.0405450101)) | AtGIF1 is a functional homologue of human SYT; GIF N-terminus 53–57% identical to the SNH domain. The SNH binds the **QLQ domain** of GRF in plants, and the BRM region reported to bind SYT is aa 156–205 — the same region as the SMARCA4 172–213 segment resolved in PDB 7VRB. | No phylogeny, no ASR. |

**The duplication date is genuinely unsettled in the literature.** de Bruijn &
Geurts van Kessel read the co-linear segments as a recent vertebrate
duplication; GeneCards places the SS18/SS18L1 last common ancestor in
**Bilateria**. Tier 1 is directly able to discriminate these, which makes it
worth doing rather than merely decorative.

No cross-kingdom SSXT phylogeny and no ASR of this domain was found in either
the plant or the animal literature.

## Tooling

Installed on the SH cluster (`ssh shserver`), 2026-12-03. The cluster has **no
outbound internet**, so both archives were fetched elsewhere and copied in;
sha256 verified on both sides.

| Tool | Version | sha256 of the archive |
|---|---|---|
| MAFFT | 7.526 (linux portable) | `bf59d016f1b2030bc7fc83b7715ae1f0823570de3bd059c26eb522a72f9c2952` |
| IQ-TREE | 3.1.4 (generic Linux) | `eb47d5e28c992d9b7abf61f94dcecde7897c6f36f8ddca1282bdc09f0e1d2457` |

```bash
source ~/tools/env.sh      # puts iqtree3 and mafft.bat on PATH
```

Call `bin/iqtree3`. It is not a binary but a dispatcher script: it reads
`uname -m` and runs **`iqtree3_intel`** on any x86_64 host, `iqtree3_arm` on
aarch64. So the Intel-compiled binary is what actually executes on these Hygon
C86-4G nodes (AMD Zen-derived x86_64, glibc 2.35), and it runs correctly — it
selects the AVX+FMA kernel and completes. An earlier version of this file said
`iqtree3_intel` was "not for this machine"; that was wrong, and the logs
(`Command: iqtree3_intel …`) show what ran.

**Thread count.** IQ-TREE warns repeatedly that 96 threads is too many, and its
own `-T AUTO` benchmark on `t1.trim.aln` reports `BEST NUMBER OF THREADS: 2`
(1 thread 97.6 s, 2 threads 84.7 s / 58% efficiency, 3 threads 72.2 s / 45%).
That measures the **per-site likelihood** phase only, which 401 columns limits.
It is not a reason to drop the thread count: other phases use the cores well
(the ML distance matrix ran at 8915% CPU) and 1000 UFBoot replicates
parallelise across *replicates* rather than sites. ModelFinder completed in
42m 34s on 96 threads. Reducing `-T` to 2 would cripple the bootstrap to fix a
phase that is not the bottleneck.

Verified on compute node `n1` through Slurm (`-p queue_cpu -A hpctest01`), not
merely on the login node: MAFFT aligns, ModelFinder selects a model, and
`iqtree3 --ancestral` writes a `.state` file of per-node, per-site posterior
probabilities over all 20 amino acids. A `libarcher.so: cannot open shared
object file` line appears on stderr; it is an OpenMP diagnostic, exit status is
0 and all outputs are produced.

Phylogenetics here is CPU work and belongs in `queue_cpu` via Slurm. The DCU
accelerators are irrelevant to it.
