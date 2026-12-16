#!/bin/bash
#SBATCH --job-name=10I_sfs_prep
#SBATCH --partition=small
#SBATCH --time=0-06:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=99_logs/10I_%j.out
#SBATCH --error=99_logs/10I_%j.err
# =============================================================================
# 10I_sfs_prepare.sh - Prepare the per-individual SFS approach for the
#   triangle plot (hybrid index HI and interancestry heterozygosity IH).
#
# 1. Strict diagnostic SNPs from 28_triangle_anchors/diagnostic_snps.tsv:
#      one anchor > DIAG_HI and the other < DIAG_LO (default 0.95 / 0.05)
#    then remove sex chromosomes and deviant (ngsParalog) regions.
# 2. Polarisation: a copy of the reference in which each diagnostic site
#    carries the ARCTIC (JAY) allele. Used as -anc in ANGSD, so the "derived"
#    allele counted by realSFS is the Atlantic allele.
#
# In diagnostic_snps.tsv, freq_LLS and freq_JAY are frequencies of the
# "minor" column allele (-doMajorMinor 3, known major/minor).
#
# Outputs (26_triangle_sfs/):
#   diag.sites (+ .bin/.idx)   chr  pos           (ANGSD -sites)
#   diag.chrs                  chromosomes        (ANGSD -rf)
#   diag_alleles.tsv           chr pos arctic atlantic freq_LLS freq_JAY
#   diag_majmin.sites (+ idx)  chr pos arctic atlantic  (-doMajorMinor 3)
#   arctic_anc.fa (+ .fai)     polarised reference (kept for the -doSaf 1 check)
#
# Options (environment variables):
#   DIAG_HI / DIAG_LO   anchor thresholds (default 0.95 / 0.05)
#   THIN_BP             keep SNPs at least THIN_BP bp apart (default 0 = all)
#   DIAG                diagnostic table (default 28_triangle_anchors/diagnostic_snps.tsv)
#   SFS_DIR             output folder (default 26_triangle_sfs)
# Example (anchor-based set, SNPs >= 50 kb apart; normally run through
# 10_RUN_triangle_sfs.sh):
#   DIAG=28_triangle_anchors/diagnostic_snps.tsv SFS_DIR=26_triangle_sfs_v2 THIN_BP=50000 \
#     sbatch --export=ALL 01_scripts/bash/10I_sfs_prepare.sh
#
# Run from the pipeline root:  sbatch 01_scripts/bash/10I_sfs_prepare.sh
# =============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source config/00_config.sh
module load samtools 2>/dev/null || true

OUTDIR="${SFS_DIR:-26_triangle_sfs}"
DIAG="${DIAG:-28_triangle_anchors/diagnostic_snps.tsv}"
export THIN_BP="${THIN_BP:-0}"   # keep SNPs at least THIN_BP apart (0 = no thinning)
MASK_BED="${MASK_BED:-02_info/mask_deviants_combined.bed}"
export DIAG_HI="${DIAG_HI:-0.95}"
export DIAG_LO="${DIAG_LO:-0.05}"
mkdir -p "$OUTDIR" 99_logs

[[ -s "$DIAG"     ]] || { echo "Missing $DIAG" >&2; exit 1; }
[[ -s "$MASK_BED" ]] || { echo "Missing $MASK_BED (deviant regions)" >&2; exit 1; }
[[ -s "$GENOME"   ]] || { echo "Missing GENOME=$GENOME" >&2; exit 1; }
[[ -s "${GENOME}.fai" ]] || samtools faidx "$GENOME"

export DIAG MASK_BED GENOME OUTDIR SEX_CHRS

python3 - <<'PYEOF'
import os, bisect, sys
from collections import defaultdict

diag, bed, genome, out = (os.environ[k] for k in ("DIAG", "MASK_BED", "GENOME", "OUTDIR"))
hi, lo = float(os.environ["DIAG_HI"]), float(os.environ["DIAG_LO"])
sex = set(os.environ.get("SEX_CHRS", "").split())

# chromosome order of the reference (ANGSD needs sites in this order)
chr_order = [l.split("\t")[0] for l in open(genome + ".fai")]
rank = {c: i for i, c in enumerate(chr_order)}

# deviant intervals (BED, 0-based half-open)
iv = defaultdict(list)
for l in open(bed):
    f = l.split()
    if len(f) >= 3 and not l.startswith(("#", "track")):
        iv[f[0]].append((int(f[1]), int(f[2])))
starts, ends = {}, {}
for c in iv:
    iv[c].sort()
    starts[c] = [s for s, e in iv[c]]
    ends[c]   = [e for s, e in iv[c]]

def deviant(c, pos):              # pos is 1-based
    if c not in starts: return False
    i = bisect.bisect_right(starts[c], pos - 1) - 1
    return i >= 0 and pos - 1 < ends[c][i]

n = dict(total=0, not_strict=0, sex=0, deviant=0, kept=0)
keep = []
with open(diag) as fh:
    head = fh.readline().rstrip("\n").split("\t")
    col = {h: i for i, h in enumerate(head)}
    for l in fh:
        f = l.rstrip("\n").split("\t")
        n["total"] += 1
        c, pos = f[col["chromo"]], int(f[col["position"]])
        maj, mnr = f[col["major"]], f[col["minor"]]
        fl, fj = float(f[col["freq_LLS"]]), float(f[col["freq_JAY"]])
        if fl > hi and fj < lo:   atl, arc = mnr, maj      # minor = Atlantic
        elif fj > hi and fl < lo: atl, arc = maj, mnr      # minor = Arctic
        else: n["not_strict"] += 1; continue
        if c in sex: n["sex"] += 1; continue
        if deviant(c, pos): n["deviant"] += 1; continue
        if c not in rank: continue
        keep.append((rank[c], pos, c, arc, atl, fl, fj))
keep.sort()
# optional distance thinning (light LD pruning): first SNP kept, then the next
# SNP at least THIN_BP downstream on the same chromosome
thin = int(os.environ.get("THIN_BP", "0"))
if thin > 0:
    out_k, last = [], {}
    for k in keep:
        c, pos = k[2], k[1]
        if c not in last or pos - last[c] >= thin:
            out_k.append(k); last[c] = pos
    n["thinned_out"] = len(keep) - len(out_k)
    keep = out_k
n["kept"] = len(keep)

with open(f"{out}/diag.sites", "w") as s, open(f"{out}/diag_alleles.tsv", "w") as a:
    a.write("chromo\tposition\tarctic\tatlantic\tfreq_LLS\tfreq_JAY\n")
    for _, pos, c, arc, atl, fl, fj in keep:
        s.write(f"{c}\t{pos}\n")
        a.write(f"{c}\t{pos}\t{arc}\t{atl}\t{fl}\t{fj}\n")
chrs = sorted({k[2] for k in keep}, key=lambda c: rank[c])
open(f"{out}/diag.chrs", "w").write("\n".join(chrs) + "\n")

for k, v in n.items(): print(f"  {k:12s} {v:>12,d}")

# polarised reference: Arctic allele at each diagnostic site
by_chr = defaultdict(list)
for _, pos, c, arc, *_ in keep: by_chr[c].append((pos, arc))
mism = 0
def flush(name, seq, outfh):
    global mism
    if name is None: return
    s = bytearray("".join(seq), "ascii")
    for pos, arc in by_chr.get(name, []):
        if chr(s[pos - 1]).upper() not in "ACGT": mism += 1
        s[pos - 1] = ord(arc)
    outfh.write(f">{name}\n")
    for i in range(0, len(s), 60): outfh.write(s[i:i+60].decode() + "\n")

with open(genome) as g, open(f"{out}/arctic_anc.fa", "w") as o:
    name, seq = None, []
    for l in g:
        if l.startswith(">"):
            flush(name, seq, o); name, seq = l[1:].split()[0], []
        else:
            seq.append(l.strip())
    flush(name, seq, o)
print(f"  sites on N/ambiguous reference bases: {mism}")
PYEOF

samtools faidx "$OUTDIR/arctic_anc.fa"
${ANGSD:-angsd} sites index "$OUTDIR/diag.sites"
# chr pos major minor, with major = Arctic, minor = Atlantic (-doMajorMinor 3)
tail -n +2 "$OUTDIR/diag_alleles.tsv" | cut -f1-4 > "$OUTDIR/diag_majmin.sites"
${ANGSD:-angsd} sites index "$OUTDIR/diag_majmin.sites"

echo "Diagnostic sites kept: $(wc -l < "$OUTDIR/diag.sites")"
echo "Chromosomes:           $(wc -l < "$OUTDIR/diag.chrs")"
echo "Next: SFS_DIR=$OUTDIR sbatch --export=ALL --array=1-$(wc -l < 02_info/bamlists/triangle.popmap)%50 01_scripts/bash/10J_sfs_individual.sh"
