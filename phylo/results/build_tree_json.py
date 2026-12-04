#!/usr/bin/env python3
"""Lay out the tier-1 ML tree as a radial phylogram and emit the segments.

Layout is done here, not in the page's JavaScript, so the figure cannot drift
from the tree: the page only draws the lines it is given. Each segment carries a
group code so the SS18L1 clade can be drawn against the rest.

group: 0 inside the SS18L1 clade | 1 vertebrate outside it | 2 invertebrate
bilaterian | 3 non-bilaterian | 4 internal edge outside the clade
"""
import csv, json, math
from Bio import Phylo

ART = {'A0A2B4RU37', 'A0A6A4W3U0', 'A0A9Q0RYU7', 'A0A4C1ZJC3'}
NONBIL = {'Cnidaria', 'Porifera', 'Ctenophora'}

rows = [r for r in csv.DictReader(open('../build_report.tsv', encoding='utf-8'),
                                 delimiter='\t') if r['tier1'] == 'yes']
clade = {r['label']: r['clade'] for r in rows}
l1 = {r['label'] for r in rows
      if r['gene'].strip().upper() == 'SS18L1' and not any(a in r['label'] for a in ART)}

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

radial, arcs = [], []
for cl in order:
    p = parent.get(id(cl))
    if p is None:
        continue
    g = grp(cl)
    radial += [round(rad[id(p)] / mx, 4), round(rad[id(cl)] / mx, 4),
               round(ang[id(cl)], 4), g]
    if cl.is_terminal():
        continue
for cl in order:
    if cl.is_terminal() or len(cl.clades) < 2:
        continue
    a = [ang[id(c)] for c in cl.clades]
    arcs += [round(rad[id(cl)] / mx, 4), round(min(a), 4), round(max(a), 4), grp(cl)]

json.dump({'radial': radial, 'arcs': arcs, 'ntips': len(tips),
           'l1_a0': round(min(ang[id(x)] for x in l1_node.get_terminals()), 4),
           'l1_a1': round(max(ang[id(x)] for x in l1_node.get_terminals()), 4)},
          open('t1_tree_layout.json', 'w'), separators=(',', ':'))
print('segments: %d radial, %d arcs' % (len(radial)//4, len(arcs)//4))
