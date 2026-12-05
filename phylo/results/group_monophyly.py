"""Corrected test: the largest clade of one group that admits no member of the
other, read on BOTH sides of every edge because the trees are unrooted.

Run with the vertebrate group as a control: it must return 965 of 969, which is
the figure the duplication-node correction rests on."""
import csv, re, sys
from pathlib import Path
from Bio import Phylo

NONBIL = {'Cnidaria', 'Porifera', 'Ctenophora'}
REPORT = Path(__file__).resolve().parent.parent / 'build_report.tsv'
rows = [r for r in csv.DictReader(open(REPORT, encoding='utf-8'),
                                  delimiter='\t') if r['tier1'] == 'yes']
clade = {r['label']: r['clade'] for r in rows}

def groups(mode):
    if mode == 'vert':
        ingrp = {l for l, c in clade.items() if c == 'Vertebrata'}
        outgrp = {l for l, c in clade.items() if c != 'Vertebrata'}
        unk = set()
    else:
        # 'Metazoa' is unassigned below Metazoa: neither side, reported apart
        unk = {l for l, c in clade.items() if c == 'Metazoa'}
        outgrp = {l for l, c in clade.items() if c in NONBIL}
        ingrp = {l for l in clade if l not in outgrp and l not in unk}
    return ingrp, outgrp, unk

def sup(cl):
    n = cl.confidence if cl.confidence is not None else cl.name
    m = re.match(r'^([\d.]+)/([\d.]+)$', str(n)) if n is not None else None
    return '%.1f / %.0f' % (float(m.group(1)), float(m.group(2))) if m else 'n/a'

for tf in sys.argv[1:]:
    t = Phylo.read(tf, 'newick')
    tips = [x.name for x in t.get_terminals()]
    allt = set(tips)
    order = [c for c in t.find_clades(order='level')]
    sets = []
    for cl in order:
        if cl.is_terminal():
            continue
        s = frozenset(x.name for x in cl.get_terminals())
        if 1 < len(s) < len(tips):
            sets.append((s, cl))
    print('=== %s ===' % tf)
    for mode in ('vert', 'bilat'):
        ingrp, outgrp, unk = groups(mode)
        best = (0, None, None)
        for s, cl in sets:
            for side, lab in ((s, 'clade'), (allt - s, 'complement')):
                if side & outgrp:
                    continue              # admits a member of the other group
                n = len(side & ingrp)
                if n > best[0]:
                    best = (n, cl, lab)
    # the clade that does contain every out-group member, for comparison
        worst = min((len(s2) for s2, _ in
                     [(x, c) for x, c in sets] if outgrp <= s2), default=None)
        worst2 = min((len(allt - s2) for s2, _ in sets if outgrp <= (allt - s2)),
                     default=None)
        smallest = min([v for v in (worst, worst2) if v is not None], default=None)
        print('  %-6s group=%-5d other=%-3d unknown=%d' %
              (mode, len(ingrp), len(outgrp), len(unk)))
        print('         largest clade with 0 of the other group: %d of %d (%.1f%%), support %s, as %s'
              % (best[0], len(ingrp), 100.0 * best[0] / len(ingrp),
                 sup(best[1]) if best[1] is not None else 'n/a', best[2]))
        print('         smallest clade containing ALL %d of the other group: %s tips'
              % (len(outgrp), smallest))
