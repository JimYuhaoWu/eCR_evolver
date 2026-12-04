#!/usr/bin/env python3
"""Lay out the tier-1 ML tree as a radial phylogram and emit the segments.

Layout is done here, not in the page's JavaScript, so the figure cannot drift
from the tree: the page only draws the lines it is given. Each segment carries a
group code so the SS18L1 clade can be drawn against the rest.

group: 0 inside the SS18L1 clade | 1 vertebrate outside it | 2 invertebrate
bilaterian | 3 non-bilaterian | 4 internal edge outside the clade

Also emits, for the readable figures: per-tip name/angle/radius so tips can be
searched and labelled, a per-segment flag for edges clearing 95/95 so the
backbone can be drawn against the unsupported remainder, and `t1_ladder.json`
-- the duplication node and the edges below it, with sizes and support read off
this same tree.
"""
import csv, json, math, re, collections
from Bio import Phylo

ART = {'A0A2B4RU37', 'A0A6A4W3U0', 'A0A9Q0RYU7', 'A0A4C1ZJC3'}
NONBIL = {'Cnidaria', 'Porifera', 'Ctenophora'}

rows = [r for r in csv.DictReader(open('../build_report.tsv', encoding='utf-8'),
                                 delimiter='\t') if r['tier1'] == 'yes']
clade = {r['label']: r['clade'] for r in rows}
gene = {r['label']: r['gene'].strip().upper() for r in rows}
l1 = {r['label'] for r in rows
      if gene[r['label']] == 'SS18L1' and not any(a in r['label'] for a in ART)}

t = Phylo.read('t1.treefile', 'newick')
tips = t.get_terminals()
idx = {x.name: i for i, x in enumerate(tips)}
target = 0
for m in l1:
    target |= 1 << idx[m]

masks, parent = {}, {}
order = list(t.find_clades(order='level'))
for cl in order:
    for ch in cl.clades:
        parent[id(ch)] = cl
for cl in reversed(order):
    masks[id(cl)] = (1 << idx[cl.name]) if cl.is_terminal() else \
        0 if not cl.clades else eval('|'.join(['0'] + [str(masks[id(c)]) for c in cl.clades]))

best = None
for cl in order:
    if not cl.is_terminal() and masks[id(cl)] & target == target:
        sz = bin(masks[id(cl)]).count('1')
        if best is None or sz < best[0]:
            best = (sz, cl)
l1_node = best[1]
in_l1 = set()
stack = [l1_node]
while stack:
    c = stack.pop()
    in_l1.add(id(c))
    stack.extend(c.clades)
print('SS18L1 clade: %d tips' % best[0])

def sup(cl):
    n = cl.confidence if cl.confidence is not None else cl.name
    m = re.match(r'^([\d.]+)/([\d.]+)$', str(n)) if n is not None else None
    return (float(m.group(1)), float(m.group(2))) if m else None

# angles: leaves evenly spaced in tree order; internal node = mean of children
ang, rad = {}, {}
for i, x in enumerate(tips):
    ang[id(x)] = 2 * math.pi * i / len(tips)
for cl in reversed(order):
    if not cl.is_terminal():
        ang[id(cl)] = sum(ang[id(c)] for c in cl.clades) / len(cl.clades)
for cl in order:
    p = parent.get(id(cl))
    rad[id(cl)] = (rad[id(p)] if p is not None else 0.0) + (cl.branch_length or 0.0)
mx = max(rad.values())
depth = {}
for cl in order:
    p = parent.get(id(cl))
    depth[id(cl)] = 0 if p is None else depth[id(p)] + 1
mxd = max(depth.values())
print('max root-to-tip length %.4f, max depth %d edges' % (mx, mxd))
tiprads = sorted(rad[id(x)] / mx for x in tips)
print('tip radius quartiles: %.3f %.3f %.3f' % (
    tiprads[len(tiprads)//4], tiprads[len(tiprads)//2], tiprads[3*len(tiprads)//4]))

def grp(cl):
    if id(cl) in in_l1:
        return 0
    if cl.is_terminal():
        c = clade.get(cl.name, '')
        if c in NONBIL:
            return 3
        return 1 if c == 'Vertebrata' else 2
    return 4

# The duplication node: walk up from the SS18L1 clade for as long as every tip
# is a vertebrate. The node where that stops having an invertebrate-free parent
# is the one whose two daughters are the two paralogue groups.
vert = {r['label'] for r in rows if r['clade'] == 'Vertebrata'}
dup = l1_node
while True:
    p = parent.get(id(dup))
    if p is None or any(x.name not in vert for x in p.get_terminals()):
        break
    dup = p


def desc(cl):
    nm = [x.name for x in cl.get_terminals()]
    g = collections.Counter(gene.get(n, '') or '-' for n in nm)
    c = collections.Counter(clade.get(n, '?') for n in nm)
    return {'tips': len(nm), 'support': sup(cl),
            'genes': dict(g.most_common(3)), 'clades': dict(c.most_common(4))}


ladder = {'dup': desc(dup), 'daughters': [desc(c) for c in dup.clades],
          'l1_core': desc(l1_node),
          'outside': sorted(v for v in vert
                            if v not in {x.name for x in dup.get_terminals()}),
          'complement': {'tips': len(tips) - desc(dup)['tips']}}
nonv = [x.name for x in t.get_terminals() if x.name not in vert]
ladder['complement']['nonvertebrate'] = len(nonv)
print('duplication node: %d tips, support %s, daughters %s' % (
    ladder['dup']['tips'], ladder['dup']['support'],
    [d['tips'] for d in ladder['daughters']]))
print('vertebrates outside it: %d' % len(ladder['outside']))

REFS = ['O75177_SS18L1_Homo_sapiens', 'Q8BW22_Ss18l1_Mus_musculus',
        'Q15532_SS18_Homo_sapiens', 'Q62280_Ss18_Mus_musculus',
        'A0A6P4Z4Z5_LOC109473556_Branchiostoma_belcheri',
        'A0A7M7N6A7_na_Strongylocentrotus_purpuratus',
        'Q9W3G1_Dmel_CG10555_Drosophila_melanogaster',
        'Q9N4L9_na_Caenorhabditis_elegans',
        'A7SAM5_na_Nematostella_vectensis',
        'A0A1X7TZC7_105314145_Amphimedon_queenslandica',
        'A0ACF8ZDR5_na_Mnemiopsis_leidyi']
inl1 = {x.name for x in l1_node.get_terminals()}
indup = {x.name for x in dup.get_terminals()}
d0 = {x.name for x in dup.clades[0].get_terminals()}
ladder['refs'] = [{'name': r, 'in_l1': r in inl1, 'in_dup': r in indup,
                   'daughter': (0 if r in d0 else 1) if r in indup else None,
                   'clade': clade.get(r, '?'), 'gene': gene.get(r, '') or '-'}
                  for r in REFS if r in idx]
json.dump(ladder, open('t1_ladder.json', 'w'), indent=1)
print('reference tips placed: %d of %d' % (len(ladder['refs']), len(REFS)))

radial, arcs, supok = [], [], []
for cl in order:
    p = parent.get(id(cl))
    if p is None:
        continue
    g = grp(cl)
    radial += [round(rad[id(p)] / mx, 4), round(rad[id(cl)] / mx, 4),
               round(ang[id(cl)], 4), g]
    s = sup(cl)
    supok.append(1 if (s and s[0] >= 95 and s[1] >= 95) else 0)
    if cl.is_terminal():
        continue
for cl in order:
    if cl.is_terminal() or len(cl.clades) < 2:
        continue
    a = [ang[id(c)] for c in cl.clades]
    arcs += [round(rad[id(cl)] / mx, 4), round(min(a), 4), round(max(a), 4), grp(cl)]

json.dump({'radial': radial, 'arcs': arcs, 'ntips': len(tips),
           'supok': supok,
           'tipnames': [x.name for x in tips],
           'tipang': [round(ang[id(x)], 4) for x in tips],
           'tiprad': [round(rad[id(x)] / mx, 4) for x in tips],
           'tipgrp': [grp(x) for x in tips],
           'l1_a0': round(min(ang[id(x)] for x in l1_node.get_terminals()), 4),
           'l1_a1': round(max(ang[id(x)] for x in l1_node.get_terminals()), 4)},
          open('t1_tree_layout.json', 'w'), separators=(',', ':'))
print('segments: %d radial (%d clearing 95/95), %d arcs' % (
    len(radial)//4, sum(supok), len(arcs)//4))
