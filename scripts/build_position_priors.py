#!/usr/bin/env python3
"""Join the frozen calibration panel to the phylogeny read-out, one row per
SNH position, as a prior for the directed-evolution campaign.

Two inputs, both read-only here:

  panel/snh_positions.tsv       the freeze artefact: mouse/human residue,
                                identity across 175 vertebrate SS18 orthologues,
                                BRG1 contact and secondary structure from 7VRB
  phylo/results/snh_joined.json identity at two deeper taxonomic levels and the
                                reconstructed SS18L1 ancestor, from the tier-1
                                and tier-2 trees

Nothing in `panel/` is revised. The panel's own columns are copied through
unchanged; every column this script adds is named for where it came from.

The `tier` column is a categorical label derived by the stated rules below, not
a score. The measurements it is derived from are all kept as their own columns,
so a reader can disagree with the rules without losing the data.

  paralogue_switch       panel-invariant, and the reconstructed SS18L1 ancestor
                         carries a different residue. The one natural experiment
                         in changing this domain's identity went through these
                         positions.
  interface_core         a BRG1 contact in 7VRB and panel-invariant. The docking
                         mechanism the fitness function is built to protect.
  conserved_unresolved   panel-invariant, not resolved in 7VRB, so its contact
                         status is unmeasured rather than negative.
  conserved_noninterface panel-invariant and not a BRG1 contact. Conserved for
                         some reason other than docking.
  variable               the panel sees more than one residue here.
  unassigned             the panel could not class the position.

Precedence runs top to bottom: a position that is both a BRG1 contact and a
paralogue switch is labelled `paralogue_switch`, because for library design the
tested alternative is the more actionable fact. `brg1_interface` stays its own
column, so nothing is hidden by that choice.
"""
import csv, json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
panel = {int(r['pos']): r for r in csv.DictReader(
    open(ROOT / 'panel' / 'snh_positions.tsv', encoding='utf-8'), delimiter='\t')}
phylo = {r['pos']: r for r in json.load(
    open(ROOT / 'phylo' / 'results' / 'snh_joined.json', encoding='utf-8'))}

COLS = ['pos', 'mouse_aa', 'human_aa', 'structural_element',
        'brg1_interface', 'brg1_min_dist_A',
        'panel_frac_identical', 'panel_class', 'panel_top_alt_aa',
        'panel_top_alt_frac',
        'metazoa_frac_identical', 'metazoa_n',
        'eukaryote_frac_identical', 'eukaryote_n',
        'ss18l1_anc_aa', 'ss18l1_anc_posterior', 'asr_replicated',
        'paralogue_diagnostic', 'tier']


def fmt(v, nd=4):
    return '' if v is None else ('%.*f' % (nd, v) if isinstance(v, float) else str(v))


out = []
for pos in range(1, 71):
    p, q = panel[pos], phylo.get(pos, {})
    anc = q.get('a1')
    cls = p['conservation_class']
    iface = p['brg1_interface']
    switch = bool(anc) and anc != p['mouse_aa'] and cls == 'invariant'

    if switch:
        tier = 'paralogue_switch'
    elif cls == 'invariant' and iface == 'yes':
        tier = 'interface_core'
    elif cls == 'invariant' and iface == 'unknown':
        tier = 'conserved_unresolved'
    elif cls == 'invariant':
        tier = 'conserved_noninterface'
    elif cls == 'variable':
        tier = 'variable'
    else:
        tier = 'unassigned'

    am = q.get('a1mask')
    out.append({
        'pos': pos, 'mouse_aa': p['mouse_aa'], 'human_aa': p['human_aa'],
        'structural_element': p['structural_element'],
        'brg1_interface': iface, 'brg1_min_dist_A': p['brg1_min_dist_A'],
        'panel_frac_identical': p['frac_identical_to_mouse'],
        'panel_class': cls, 'panel_top_alt_aa': p['top_alt_aa'],
        'panel_top_alt_frac': p['top_alt_frac'],
        'metazoa_frac_identical': fmt(q.get('t1_frac')),
        'metazoa_n': fmt(q.get('t1_n')),
        'eukaryote_frac_identical': fmt(q.get('t2_frac')),
        'eukaryote_n': fmt(q.get('t2_n')),
        'ss18l1_anc_aa': anc or '',
        'ss18l1_anc_posterior': fmt(q.get('a1_p')),
        'asr_replicated': ('' if not anc else
                           ('na' if am is None else ('yes' if am == anc else 'no'))),
        'paralogue_diagnostic': 'yes' if switch else 'no',
        'tier': tier,
    })

dest = ROOT / 'docs' / 'snh_position_priors.tsv'
with open(dest, 'w', encoding='utf-8', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=COLS, delimiter='\t', lineterminator='\n')
    w.writeheader()
    w.writerows(out)

import collections
print('wrote %s' % dest.relative_to(ROOT))
for t, n in collections.Counter(r['tier'] for r in out).most_common():
    ps = [str(r['pos']) for r in out if r['tier'] == t]
    print('  %-22s %2d  %s' % (t, n, ' '.join(ps) if n <= 24 else ''))
rep = [r for r in out if r['asr_replicated']]
print('ASR positions %d; replicated in the masked tree %d; disagreeing %d'
      % (len(rep), sum(1 for r in rep if r['asr_replicated'] == 'yes'),
         sum(1 for r in rep if r['asr_replicated'] == 'no')))
