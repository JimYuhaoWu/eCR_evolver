# Tier 2, SNH-only across eukaryotes — node support

Source: SH cluster job 91, `~/snh_phylo_fast/t2.*`, read 2026-12-03.
Alignment `t2.trim.aln`: **1,441 sequences × 75 amino-acid sites**
(all 75 parsimony-informative, 0 constant). Model **JTT+R7** (BIC).
Best score −39,625.497; consensus tree logL −39,595.720.

## Neither stopping rule was satisfied

- **UFBoot did not converge.** The correlation went 0.849 → 0.905 → 0.838 →
  **0.794**, i.e. *away* from the `--bcor 0.97` target, and the log ends with
  `UFBoot does not converge, continue at least 100 more iterations`.
- **The ML search was cut off too**: last improvement at iteration 390, exit at
  401 on the `--nmax 400` cap — 11 quiet iterations out of the 100 required.
- **563 near-zero internal branches (<0.0133)**.

Every support value below therefore comes from a run that hit its ceiling with
both rules unmet. They are reported for completeness, not as settled estimates.

## The positive control fails

Opisthokonta — animals plus fungi, one of the best-established clades in
eukaryote phylogeny — is **not recovered**:

| Test | Separating edges | Support |
|---|---|---|
| **Opisthokonta (Metazoa+Fungi) vs Viridiplantae** | **0** | — |
| Fungi + plants vs Metazoa | 2 | 88.1/**50**, 77/**17** |
| Archaeplastida (plants+Rhodophyta) vs Metazoa | 1 | 77/**17** |
| Fungi monophyly | recovered | 95.5/100 |

The tree groups the **42 Fungi on the plant side**, to the exclusion of
animals. Fungal monophyly itself is fine (95.5/100); its *placement* is wrong.

## Plant–animal split — not usable

The edge that separates all 458 Viridiplantae from all 877 animals is the same
edge that puts fungi with the plants:

| Candidate edge | plant side | animal side | Support |
|---|---|---|---|
| best | 522 tips: Viridiplantae 458, **Fungi 42**, other 17, Rhodophyta 5 | 919 | **SH-aLRT 88.1 / UFBoot 50** |
| next | 528 tips: Viridiplantae 458, **Fungi 42**, other 19, Rhodophyta 9 | 913 | **SH-aLRT 77 / UFBoot 17** |

So this is **not** the plant–animal split. It is a split between
(plants + fungi + some red algae and stramenopiles) and animals — an artefact,
and weakly supported even as that: UFBoot 50 and 17, far below the
conventional ≥95 threshold.

Other clades, for scale: **Viridiplantae not recovered** (smallest containing
clade 522 tips, UFBoot 50); **Metazoa not recovered** (913 tips, UFBoot **17**);
**Rhodophyta not recovered** (9 tips scattered across a 528-tip clade).
Only Fungi is clean.

*Capsaspora owczarzaki*, the filasterean closest to animals, does sit near
them — the smallest clade holding it plus all Metazoa is 924 tips against 877
for Metazoa alone — so the shallow signal is not pure noise. The deep signal is.

## Verdict

**75 amino-acid sites cannot resolve eukaryote-deep relationships for 1,441
tips.** The README anticipated wide uncertainty at the deepest nodes; the
measurement is worse than that — the tree is *wrong* on a control, not merely
uncertain. The plant–animal split should not be reported from this tree, and
the deepest ancestral states in `t2.asr.state` (18,683,468 B, 1,439 internal
nodes × 75 sites) inherit the same problem: states at a node whose placement is
an artefact describe nothing.

What tier 2 can still support is the *shallow* claim the panel already rests
on — that the SNH is deeply conserved in sequence — and the pairwise identities
in `README.md`, which are alignment measurements and do not depend on this
topology.

## If this is to be fixed

The alignment, not the search, is the binding constraint. Options, in rough
order of cost: restrict tier 2 to one sequence per genus (1,441 → a few
hundred tips, same 75 columns, far fewer near-zero branches); add a
slow-evolving partner domain that is co-conserved across the same taxa to
lengthen the alignment; or drop the cross-kingdom node as unanswerable from
SNH sequence alone and report the plant homology from identity instead.
