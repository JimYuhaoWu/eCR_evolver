#!/usr/bin/env python3
"""Join the three readouts onto the 70 SNH positions.

Per position: the panel's frozen vertebrate conservation (read only -- panel/ is
a prereg freeze artefact), conservation measured across the two phylogeny
datasets, and the marginal ancestral state at the SS18L1 clade's ancestor in
both tier-1 trees. Positions the alignments dropped are reported as dropped
rather than filled in.
"""
import csv, json

AA = list("ARNDCQEGHILKMFPSTWYV")

panel = {int(r["pos"]): r for r in csv.DictReader(
    open("../../panel/snh_positions.tsv", encoding="utf-8"), delimiter="\t")}

def sitemap(path):
    out = {}
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if r["ref_pos"] != "NA" and int(r["ref_pos"]) <= 70:
            out[int(r["ref_pos"])] = r
    return out

t1m, t1mk, t2m = sitemap("t1_sitemap.tsv"), sitemap("t1mask_sitemap.tsv"), sitemap("t2_sitemap.tsv")

def states(path):
    out = {}
    rd = csv.DictReader(open(path, encoding="utf-8"), delimiter="\t")
    for r in rd:
        probs = {a: float(r["p_" + a]) for a in AA}
        top = max(probs, key=probs.get)
        out[int(r["Site"])] = (r["State"], top, probs[top], probs)
    return out

st1, st1mk = states("node43_t1.state"), states("node40_t1mask.state")

rows = []
for p in range(1, 71):
    pr = panel[p]
    r = {"pos": p, "mouse": pr["mouse_aa"], "human": pr["human_aa"],
         "panel_frac": float(pr["frac_identical_to_mouse"]),
         "cls": pr["conservation_class"], "iface": pr["brg1_interface"],
         "elem": pr["structural_element"]}
    for tag, m in (("t1", t1m), ("t1mask", t1mk), ("t2", t2m)):
        if p in m:
            r[tag + "_frac"] = round(float(m[p]["frac_identical_to_ref"]), 4)
            r[tag + "_n"] = int(m[p]["n_nongap"])
            r[tag + "_site"] = int(m[p]["site"])
        else:
            r[tag + "_frac"] = None
    for tag, m, sm in (("a1", t1m, st1), ("a1mask", t1mk, st1mk)):
        if p in m:
            site = int(m[p]["site"])
            state, top, pp, _ = sm[site]
            r[tag] = state if state != "?" else top
            r[tag + "_p"] = round(pp, 4)
        else:
            r[tag] = None
    rows.append(r)

json.dump(rows, open("snh_joined.json", "w", encoding="utf-8"), indent=0)

anc = "".join(r["a1"] or "." for r in rows)
mouse = "".join(r["mouse"] for r in rows)
cov = [r for r in rows if r["a1"]]
diff = [r for r in cov if r["a1"] != r["mouse"]]
lowp = [r for r in cov if r["a1_p"] < 0.95]
print("SNH positions reconstructed (tier 1): %d of 70" % len(cov))
print("ancestor :", anc)
print("mouse    :", mouse)
print("differences from the mouse parent: %d -> %s" % (
    len(diff), ", ".join("%s%d%s" % (r["mouse"], r["pos"], r["a1"]) for r in diff)))
print("posterior < 0.95 at %d of %d reconstructed positions: %s" % (
    len(lowp), len(cov), ", ".join("%d(%s %.2f)" % (r["pos"], r["a1"], r["a1_p"]) for r in lowp)))
import statistics
print("mean posterior over reconstructed positions: %.4f" % statistics.mean(r["a1_p"] for r in cov))
both = [r for r in rows if r["a1"] and r["a1mask"]]
agree = sum(1 for r in both if r["a1"] == r["a1mask"])
print("masked tree reconstructs %d of these positions; MAP state agrees at %d/%d" % (
    len(both), agree, len(both)))
inv = [r for r in rows if r["cls"] == "invariant"]
print("panel invariant positions: %d" % len(inv))
for tag in ("t1", "t2"):
    vals = [r[tag + "_frac"] for r in inv if r[tag + "_frac"] is not None]
    print("  of those, mean identity to mouse in %s: %.3f over %d positions"
          % (tag, sum(vals) / len(vals), len(vals)))
nv = [r for r in rows if r["cls"] != "invariant"]
for tag in ("t1", "t2"):
    vals = [r[tag + "_frac"] for r in nv if r[tag + "_frac"] is not None]
    print("  panel-variable positions, mean identity in %s: %.3f over %d"
          % (tag, sum(vals) / len(vals), len(vals)))
