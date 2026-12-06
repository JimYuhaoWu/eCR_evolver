# SNH position priors

`snh_position_priors.tsv` — one row per position of the 70-aa SNH domain,
joining the frozen calibration panel to the phylogeny read-out. Built by
[`scripts/build_position_priors.py`](../scripts/build_position_priors.py):

```
python scripts/build_position_priors.py
```

It exists to answer one question the campaign has to answer before a library is
designed: **which of the 70 positions are load-bearing for BRG1 docking, which
are conserved for other reasons, and which are free.** The fitness function is
differential — activity minus activity under BRG1 loss — so a position that
carries the docking mechanism is one the library should disturb deliberately
rather than accidentally.

## Inputs

| Source | Contributes |
|---|---|
| `panel/snh_positions.tsv` | mouse and human residue, identity across 175 vertebrate SS18 orthologues, BRG1 contact and secondary structure from 7VRB |
| `phylo/results/snh_joined.json` | identity at two deeper taxonomic levels (1,348 metazoan, 1,441 eukaryote sequences) and the reconstructed SS18L1 ancestor |

`panel/` is read only. Its columns are copied through unchanged, and no
reconstruction here has been used to revise them — that would be a §10
amendment to `prereg_calibration_panel.md`, to discuss rather than do silently.

## Tiers

`tier` is a categorical label derived by the rules below. It is **not a score**,
and nothing is merged: every measurement it rests on stays in its own column, so
a reader who disagrees with the rules still has the data.

| tier | n | rule |
|---|---|---|
| `paralogue_switch` | 4 | panel-invariant, and the reconstructed SS18L1 ancestor carries a different residue |
| `interface_core` | 20 | a BRG1 contact in 7VRB and panel-invariant |
| `conserved_noninterface` | 18 | panel-invariant, measured as a non-contact |
| `conserved_unresolved` | 8 | panel-invariant, not resolved in 7VRB — contact status unmeasured, not negative |
| `variable` | 15 | the panel sees more than one residue |
| `unassigned` | 5 | the panel could not class the position |

Precedence runs down that table. A position that is both a BRG1 contact and a
paralogue switch is labelled `paralogue_switch`, because for library design a
tested alternative is the more actionable fact; positions 18 and 29 are both.
`brg1_interface` remains its own column, so that choice hides nothing.

## What the table says

**The panel cannot rank the interface, and deeper taxa can.** All 22 BRG1
contacts are invariant across the 175 vertebrate orthologues, so within the
panel they are indistinguishable from any other invariant position. Measured
over wider taxon sets they separate:

| | Metazoa (1,348) | eukaryotes (1,441) |
|---|---|---|
| BRG1 contacts (n=22) | **0.887** | **0.761** |
| measured non-contacts (n=35) | 0.725 | 0.516 |

The 13 positions unresolved in 7VRB are excluded from both rows; their contact
status is unknown, not negative.

**The panel's classes predict deep conservation.** Panel-invariant positions
(n=50) average 0.864 / 0.687 at the two depths, against 0.570 / 0.344 for the 15
the panel calls variable — 0.602 / 0.342 if the 5 unassigned positions are
pooled in with them, which is the grouping the phylogeny read-out used. Either
way the freeze's class assignment holds up against evidence it was not built
from.

**The structural interface is the oldest-held part of the domain.** By tier:

| tier | Metazoa | eukaryotes |
|---|---|---|
| `interface_core` | 0.938 | 0.820 |
| `conserved_noninterface` | 0.896 | 0.681 |
| `conserved_unresolved` | 0.860 | 0.606 |
| `variable` | 0.570 | 0.344 |
| `paralogue_switch` | 0.361 | 0.194 |

**The four paralogue switches.** These are the positions at which the one
natural experiment in changing this domain's identity — the vertebrate
SS18/SS18L1 duplication — actually changed something:

| pos | SS18 (mouse) | SS18L1 ancestor | posterior | BRG1 contact | element |
|---|---|---|---|---|---|
| 16 | I | V | 1.0000 | no | N-terminal coil |
| 18 | P | Q | 0.9999 | **yes** | helix α1 |
| 29 | N | H | 0.9992 | **yes** | helix α1 |
| 48 | S | T | 0.9976 | no | helix α2 |

Counted directly across the tier-1 alignment, inside the SS18L1 clade against
outside it, the two paralogues are near-fixed for different residues at all
four: 16 V 96.0% vs I 87.7%; 18 Q 94.9% vs P 72.6%; 29 H 98.4% vs N 54.9%;
48 T 96.5% vs S 51.6%.

### Read the deep-conservation columns with care at these four rows

`metazoa_frac_identical` and `eukaryote_frac_identical` are identity **to the
mouse SS18 residue**, measured over sets that contain SS18L1 orthologues as well
as SS18 ones. At a paralogue-switch position every SS18L1 sequence counts as a
mismatch by construction, and the SS18L1 clade is 574 of the 1,348 tier-1
sequences — so at one of these positions the figure cannot exceed about 0.57
even if every non-SS18L1 sequence matched. The 0.361 / 0.194 in the tier table
above is therefore not a measure of how unconstrained those positions are; the
in-clade / out-clade figures just above are the ones that bear on that.

## Limits

- The SS18L1 side is a **reconstruction**, not an observation. It is well
  supported — 68 of 70 positions, mean posterior 0.9974, and the maximum-posterior
  residue agrees at 50 of 50 positions reconstructed independently on the masked
  tree — but it is still a model output. `ss18l1_anc_posterior` and
  `asr_replicated` carry that per position.
- Positions 9 and 10 have no reconstruction: their alignment columns did not
  survive the trim, so `ss18l1_anc_aa` is empty there.
- `conserved_unresolved` is not a weaker form of `interface_core`. Eight
  invariant positions simply are not resolved in 7VRB, and nothing here says
  whether they touch BRG1.
- Nothing in this table measures **activity**. It is a constraint map, not a
  prediction of fitness, and it does not substitute for the calibration panel
  that decides the architecture.
