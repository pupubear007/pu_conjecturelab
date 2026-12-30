#!/bin/bash -l
#SBATCH --job-name=c092_gate0_depth
#SBATCH --array=0-180%8
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24g
#SBATCH --partition=msismall
#SBATCH --output=log/gate0_03_depth_%A_%a.out
#SBATCH --error=log/gate0_03_depth_%A_%a.err
#
# Gate 0 step 3 -- per-locus SPANNING depth, and the isolate-level facts the
# design turns out to depend on.
#
# WHAT IT MEASURES
#   G0.2  spanning depth at every array and control locus, per isolate.
#         Criterion: >= 20x in >= 40 of the isolates. A locus below it is
#         EXCLUDED, not scored.
#   Also, per isolate: the fraction of reads at each array locus that support
#         the parental exon order. That is residual heterokaryosis, and
#         detection_c092_gate0.py RESULT 4 shows rule R2 fails almost regardless
#         of depth once it passes 10% -- and that deeper sequencing makes it
#         worse, not better. It is not recorded anywhere in the registration and
#         it should be.
#
# WHICH parameters.json NUMBERS IT REPLACES
#   change_calling.minimum_spanning_depth   its FEASIBILITY (the value stays 20)
#   the depth that detection_c092_gate0.py reads detection off: that script uses
#     the mean depth implied by the published yield, which is a CEILING on
#     spanning depth inside a tandem repeat. This measures the real thing.
#   nothing about detection_probability directly -- that is Gate 0 step 5.
#
# ARRAY SIZING. --array=0-180%8 assumes 181 runs, the figure the publication
# gives for this project, NOT the 48 the registration records. Set the upper
# bound from the run table that gate0_01_runinfo.sh produced:
#   N=$(tail -n +2 data/PRJNA1120954_runinfo.csv | grep -c .)
#   sbatch --array=0-$((N-1))%8 scripts/gate0_03_spanning_depth.sbatch
# The %8 is not negotiable: at most 8 concurrent tasks, as every array job in
# these repositories uses (parameters.json -> cluster_conventions).

set -euo pipefail

REPO="${REPO:-/home/mmccaghe/wan00965/pu_conjecturelab}"
CONJ="${REPO}/conjectures/c092_het_one_codon_exons"
cd "${CONJ}"
mkdir -p data/bam data/depth log

RUNINFO="data/PRJNA1120954_runinfo.csv"
[ -s "${RUNINFO}" ] || { echo "run gate0_01_runinfo.sh first" >&2; exit 1; }
[ -s "log/gate0_discovery_arrays.tsv" ] || {
  echo "run gate0_02_discovery.sbatch first -- there are no loci to measure" >&2
  exit 1; }

INDEX="${SLURM_ARRAY_TASK_ID:-0}"
RUN=$(tail -n +2 "${RUNINFO}" | cut -d, -f1 | sed -n "$((INDEX + 1))p")
[ -n "${RUN}" ] || { echo "no run at index ${INDEX}; array is larger than the table"; exit 0; }

echo "=== ${RUN} (task ${INDEX}) === $(date)"

module load sratoolkit 2>/dev/null || module load sra-toolkit 2>/dev/null || true
module load bwa samtools bedtools || true

REF="data/reference.fna"
[ -s "${REF}.bwt" ] || bwa index "${REF}"
[ -s "${REF}.fai" ] || samtools faidx "${REF}"

# --- the loci to measure, from the discovery step ---------------------------
if [ ! -s data/gate0_loci.bed ]; then
  { tail -n +2 log/gate0_discovery_arrays.tsv \
      | awk -F'\t' '{print $1"\t"($2-1)"\t"$3"\tarray_"$1"_"$2}'
    tail -n +2 log/gate0_discovery_controls.tsv \
      | awk -F'\t' '{gsub(" ","",$1); print $2"\t"($3-1)"\t"$4"\t"$1"_"$2"_"$3}'
  } | sort -k1,1 -k2,2n > data/gate0_loci.bed
fi
echo "loci to measure: $(wc -l < data/gate0_loci.bed)"

# --- reads ------------------------------------------------------------------
# Only the loci matter, but short-read aligners need the whole genome to place
# reads correctly, so the full run is downloaded and mapped. --split-files keeps
# the mates separate, which the paired-end 2 x 150 layout requires.
if [ ! -s "data/bam/${RUN}.bam" ]; then
  prefetch --max-size 50G -O data/sra "${RUN}"
  fasterq-dump --split-files --threads "${SLURM_CPUS_PER_TASK:-8}" \
    -O data/fastq "data/sra/${RUN}"
  bwa mem -t "${SLURM_CPUS_PER_TASK:-8}" "${REF}" \
      "data/fastq/${RUN}_1.fastq" "data/fastq/${RUN}_2.fastq" \
    | samtools sort -@ 4 -o "data/bam/${RUN}.bam" -
  samtools index "data/bam/${RUN}.bam"
  rm -f "data/fastq/${RUN}"_*.fastq
  rm -rf "data/sra/${RUN}"
fi

# --- depth, twice: all reads, and uniquely mapping reads only ---------------
# WHY TWICE: G0.3 may report more than one paralogous copy of the array. Where it
# does, reads inside the array can place against the wrong copy, and depth
# counted from all reads then overstates the evidence actually available. The
# adjacency calls use uniquely mapping reads, so the depth that matters is the
# second figure. Reporting both makes the size of the problem visible per locus
# rather than assumed.
#
# MAPQ 20: *** this is a convention, not a measurement. *** bwa gives a low
# mapping quality to a read it could place elsewhere nearly as well, and 20 is
# the usual cut for "placed with confidence". RANGE 0-60. CHECK: both columns are
# reported, so a locus where the two differ sharply is identifiable, and that
# difference is itself the mis-mapping measurement G0.3 asks about.
MAPQ=20

samtools bedcov -d 1 data/gate0_loci.bed "data/bam/${RUN}.bam" \
  > "data/depth/${RUN}_all.bedcov"
samtools view -b -q ${MAPQ} "data/bam/${RUN}.bam" \
  > "data/bam/${RUN}.uniq.bam" && samtools index "data/bam/${RUN}.uniq.bam"
samtools bedcov -d 1 data/gate0_loci.bed "data/bam/${RUN}.uniq.bam" \
  > "data/depth/${RUN}_uniq.bedcov"

python3 - "${RUN}" "data/depth/${RUN}_all.bedcov" "data/depth/${RUN}_uniq.bedcov" <<'PY' \
  > "data/depth/${RUN}_summary.tsv"
import sys

run, all_path, uniq_path = sys.argv[1], sys.argv[2], sys.argv[3]

def read(path):
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 5:
            continue
        chrom, start, end, name = f[0], int(f[1]), int(f[2]), f[3]
        total = float(f[4])
        width = max(1, end - start)
        out[name] = total / width
    return out

a, u = read(all_path), read(uniq_path)
print("\t".join(["run", "locus", "mean_depth_all", "mean_depth_unique",
                 "unique_fraction", "meets_20x_unique"]))
for name in sorted(set(a) | set(u)):
    da, du = a.get(name, 0.0), u.get(name, 0.0)
    frac = (du / da) if da > 0 else 0.0
    print("\t".join([run, name, "%.2f" % da, "%.2f" % du, "%.3f" % frac,
                     "yes" if du >= 20 else "no"]))
PY

echo "wrote data/depth/${RUN}_summary.tsv"
echo "=== done === $(date)"
echo
echo "After every task finishes, collate across isolates:"
echo "  cat data/depth/*_summary.tsv | grep -v '^run' > log/gate0_03_depth_all.tsv"
echo "  python3 scripts/gate0_collate_depth.py log/gate0_03_depth_all.tsv"
