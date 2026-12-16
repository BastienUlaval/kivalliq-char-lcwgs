#!/bin/bash
#SBATCH -J 10H_merge
#SBATCH -p small
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --time=0-04:00
#SBATCH -o 99_logs/10H_%j.out
#SBATCH -e 99_logs/10H_%j.err
# =============================================================================
# 10H_merge_diagnostic.sh - Merge the per-chromosome anchor frequencies of 10G
# into 28_triangle_anchors/diagnostic_snps.tsv, in the same format as
# 28_triangle_anchors/diagnostic_snps.tsv (input of 10I_sfs_prepare.sh):
#   chromo position major minor freq_LLS freq_JAY deltaAF
# freq_* = frequency of the "minor" allele (knownEM, -doMajorMinor 3).
# Only sites with data in both anchors are kept. 26E applies the thresholds.
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export DIAG_DIR="${DIAG_DIR:-28_triangle_anchors}"   # 29_triangle_allmaf001 for the all-fish version
python3 - <<'PY'
import gzip, glob, os
d = os.environ["DIAG_DIR"] + "/per_chr"
def read(f):
    out = {}
    with gzip.open(f, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t"); c = {k: i for i, k in enumerate(h)}
        fcol = "knownEM" if "knownEM" in c else [k for k in h if "EM" in k][0]
        for l in fh:
            x = l.rstrip("\n").split("\t")
            out[(x[0], x[1])] = (x[2], x[3], float(x[c[fcol]]))
    return out
n = 0
with open(os.environ["DIAG_DIR"] + "/diagnostic_snps.tsv", "w") as o:
    o.write("chromo\tposition\tmajor\tminor\tfreq_LLS\tfreq_JAY\tdeltaAF\n")
    for fj in sorted(glob.glob(f"{d}/*_JAY.mafs.gz")):
        fl = fj.replace("_JAY.mafs.gz", "_LLS.mafs.gz")
        if not os.path.exists(fl): print("missing", fl); continue
        J, L = read(fj), read(fl)
        for k in J:
            if k not in L: continue
            maj, mnr, pj = J[k]; pl = L[k][2]
            o.write(f"{k[0]}\t{k[1]}\t{maj}\t{mnr}\t{pl:.4f}\t{pj:.4f}\t{abs(pl-pj):.4f}\n"); n += 1
print("sites with both anchors:", n)
PY
awk 'NR>1 && (($5>0.95 && $6<0.05) || ($6>0.95 && $5<0.05))' "$DIAG_DIR/diagnostic_snps.tsv" | wc -l \
  | xargs echo "strict diagnostic (0.95/0.05) before masking/thinning:"
