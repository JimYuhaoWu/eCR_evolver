#!/bin/bash
#SBATCH --job-name=snh_phylo
#SBATCH --partition=queue_cpu
#SBATCH --account=hpctest01
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --output=%x-%j.out
#
# SNH family phylogeny and ancestral sequence reconstruction.
#
# Inputs, built by build_phylo.py and copied here beside the scripts:
#   tier1_metazoa_fulllength.fasta   1348 seqs, 1092 species, Metazoa, full length
#   tier2_snh_eukaryote.fasta        2359 seqs, 1661 species, eukaryotes, SNH window
#   build_report.tsv                 per-sequence provenance; `label` = FASTA name
#
# Four analyses:
#   t1       tier 1, gap-trimmed            -> SS18/SS18L1 duplication, bilaterian node
#   t1mask   tier 1, low-complexity masked  -> sensitivity check on the above
#   t2       tier 2, gap-trimmed            -> plant-animal split, deepest ancestor
#   t*.asr   ancestral states on the fixed ML topology of t1 and t2
#
# The trees are inferred UNROOTED and rooted afterwards by root_and_label.py.
# Passing -o makes IQ-TREE fail outright when the named outgroup is not
# monophyletic, which would throw away the whole run after hours; and whether
# the fungi or the non-bilaterians come out monophyletic is a result worth
# reporting, not a precondition to assert. Marginal ancestral states at an
# internal node are rooting-invariant under a time-reversible model, so the
# reconstruction does not depend on this.
set -euo pipefail

source "$HOME/tools/env.sh"
# Slurm copies the batch script into a read-only spool directory, so $0 is NOT
# in the work tree and `dirname $0` lands somewhere unwritable. Use the submit
# directory, falling back to the script's own directory for a direct bash run.
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"

PY=python3
T=${SLURM_CPUS_PER_TASK:-96}
echo "node $(hostname)  threads $T  started $(date -Is)"
iqtree3 --version | head -1
mafft.bat --version 2>&1 | head -1

# Limit ModelFinder to empirical protein models; the full default set spends
# hours on candidates that do not win for a protein alignment of this size.
MSET="LG,WAG,JTT,Q.pfam,Q.yeast,JTTDCMut,DCMut,VT"
IQ_COMMON="-m MFP --mset $MSET -B 1000 --alrt 1000 -T $T --seed 20261203 -redo"

align () {   # align <in.fasta> <out.aln>
  echo "=== mafft $1 -> $2  $(date -Is)"
  mafft.bat --auto --thread "$T" --quiet "$1" > "$2"
  echo "    sequences aligned: $(grep -c '^>' "$2")"
}

best_model () {   # best_model <prefix>.log -> model name only
  sed -n 's/^Best-fit model: \([^ ]*\) .*/\1/p' "$1" | head -1
}

# ---------------------------------------------------------------- tier 1
align tier1_metazoa_fulllength.fasta t1.aln
$PY trim_alignment.py t1.aln t1.trim.aln --max-gap 0.5
$PY trim_alignment.py t1.aln t1mask.trim.aln --max-gap 0.5 --mask-lowcomp 0.6

echo "=== iqtree t1  $(date -Is)"
iqtree3 -s t1.trim.aln $IQ_COMMON --prefix t1
echo "=== iqtree t1mask (sensitivity)  $(date -Is)"
iqtree3 -s t1mask.trim.aln $IQ_COMMON --prefix t1mask

# ---------------------------------------------------------------- tier 2
align tier2_snh_eukaryote.fasta t2.aln
$PY trim_alignment.py t2.aln t2.trim.aln --max-gap 0.5

echo "=== iqtree t2  $(date -Is)"
iqtree3 -s t2.trim.aln $IQ_COMMON --prefix t2

# ------------------------------------------------- ancestral reconstruction
# On the fixed ML topology, so the states belong to the tree that was reported
# rather than to a second, independent search.
for t in t1 t2; do
  M=$(best_model "$t.log")
  [ -n "$M" ] || { echo "ABORT: no best-fit model parsed from $t.log"; exit 1; }
  echo "=== ASR $t under $M  $(date -Is)"
  iqtree3 -s "$t.trim.aln" -te "$t.treefile" --ancestral -m "$M" \
          -T "$T" --prefix "$t.asr" -redo
done

# Rooting and node identification are deliberately NOT done here: the cluster
# has no Biopython or numpy (and no pip or outbound internet to add them), so
# tree parsing happens off-cluster against the returned .treefile. Only
# trim_alignment.py runs here, and it is pure standard library for that reason.

echo "=== done $(date -Is)"
ls -la t1.treefile t1mask.treefile t2.treefile t1.asr.state t2.asr.state 2>/dev/null
