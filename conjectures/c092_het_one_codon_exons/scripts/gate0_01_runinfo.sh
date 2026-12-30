#!/bin/bash
# Gate 0 step 1 -- the run table of PRJNA1120954.
#
# WHAT IT MEASURES, and why it is first: read length, library layout, platform
# and bases per run. Read length decides whether exon ADJACENCY can be read at
# all (criterion G0.1), and the run count settles a contradiction found while
# this was being written -- see below.
#
# WHICH parameters.json NUMBERS IT REPLACES
#   change_calling.minimum_read_length_nt      confirms the measured 150
#   calibration_from_the_conjecture.observed_isolates  *** CONTRADICTED ***
#   calibration_from_the_conjecture.observed_clonal_lineages  likewise
#
# THE CONTRADICTION. parameters.json records 48 isolates in 7 clonal lineages,
# taken from the conjecture entry. The publication that deposited this project
# (Jenkins et al., BMC Biology 2025, PMC12036203) describes "181 of which were
# sequenced in this study (available in NCBI under BioProject PRJNA1120954)",
# inside a 215-strain set in which "We identified 120 clonal lineages". It also
# states the sequencing: "Paired end Illumina sequencing was conducted at
# Genomics WA on a NovaSeq 6000 flowcell at 2 x 150 cycles", yielding "1.2 Gb
# per sample". The run table is what settles whether the project really holds
# 181 runs of Illumina whole-genome reads, or whether the conjecture's 48 is a
# subset of it. power_c092_gate0_update.py RESULT 2 shows this is the single
# measurement with the largest effect on what the panel can deliver.
#
# This runs on a LOGIN NODE, not through SLURM: it fetches a few kilobytes of
# metadata and downloads no reads. The National Center for Biotechnology
# Information is not reachable from the cloud drafting environment, which is why
# this step is yours and not mine.

set -euo pipefail

REPO="${REPO:-/home/mmccaghe/wan00965/pu_conjecturelab}"
CONJ="${REPO}/conjectures/c092_het_one_codon_exons"
PROJECT="${PROJECT:-PRJNA1120954}"

mkdir -p "${CONJ}/data" "${CONJ}/log"
cd "${CONJ}"

module load sratoolkit 2>/dev/null || module load sra-toolkit 2>/dev/null || true

echo "Gate 0 step 1 -- run table for ${PROJECT}"
echo "written to data/${PROJECT}_runinfo.csv, transcript in log/"

esearch -db sra -query "${PROJECT}" \
  | efetch -format runinfo \
  > "data/${PROJECT}_runinfo.csv"

python3 - "data/${PROJECT}_runinfo.csv" <<'PY' | tee "log/gate0_01_runinfo.txt"
import csv, sys
from collections import Counter

rows = list(csv.DictReader(open(sys.argv[1])))
rows = [r for r in rows if r.get("Run")]
print("runs in the project: %d" % len(rows))
print()

def column(name):
    return [r.get(name, "") for r in rows]

for field in ("Platform", "Model", "LibraryLayout", "LibraryStrategy",
              "LibrarySource", "LibrarySelection"):
    counts = Counter(column(field))
    print("%-18s %s" % (field, ", ".join("%s x%d" % (k or "(blank)", v)
                                         for k, v in counts.most_common())))
print()

lengths = sorted(int(float(r["avgLength"])) for r in rows if r.get("avgLength"))
if lengths:
    print("avgLength (both mates summed for paired runs):")
    print("  min %d   median %d   max %d"
          % (lengths[0], lengths[len(lengths) // 2], lengths[-1]))
    paired = sum(1 for r in rows if r.get("LibraryLayout") == "PAIRED")
    per_mate = [l // 2 if r.get("LibraryLayout") == "PAIRED" else l
                for l, r in zip(lengths, rows)]
    print("  per mate, median %d bp" % sorted(per_mate)[len(per_mate) // 2])
    print()
    print("  G0.1 requires >= 150 bp per mate.")
    print("  VERDICT: %s" % ("PASS" if sorted(per_mate)[len(per_mate) // 2] >= 150
                             else "FAIL -- stop here and report it as the result"))
print()

bases = [int(r["bases"]) for r in rows if r.get("bases", "").isdigit()]
if bases:
    bases.sort()
    genome_mb = 38.3
    print("bases per run, and the depth it implies over a %.1f Mb assembly:" % genome_mb)
    for label, value in (("min", bases[0]),
                         ("median", bases[len(bases) // 2]),
                         ("max", bases[-1])):
        print("  %-7s %14d  = %.1fx" % (label, value, value / (genome_mb * 1e6)))
    print()
    print("  This is MEAN depth. Spanning depth inside a tandem repeat is lower,")
    print("  and G0.2 (>= 20x spanning) is measured by gate0_03_spanning_depth.sbatch.")
    print("  detection_c092_gate0.py reads detection off a depth ladder, so put the")
    print("  measured spanning depth into it rather than this figure.")
print()

samples = Counter(column("SampleName"))
print("distinct samples: %d" % len(samples))
if len(samples) != len(rows):
    print("  some samples carry several runs; merge them before counting exposure")
print()
print("AGAINST THE REGISTRATION")
print("  parameters.json records 48 isolates in 7 clonal lineages.")
print("  This project holds %d runs over %d samples." % (len(rows), len(samples)))
if len(samples) > 60:
    print("  The registered figure is CONTRADICTED. It is a subset, not the panel.")
    print("  Two things follow, and neither is settled by this table:")
    print("   - how many samples sit in multi-member clonal groups, which is what")
    print("     exposure counts. hypothesis.md section 3 requires the clone")
    print("     structure to be rebuilt here, not inherited from the publication.")
    print("   - whether the extra samples carry the same library type. Any run")
    print("     that is bisulfite rather than ordinary whole-genome sequencing")
    print("     cannot be used for adjacency; the LibraryStrategy counts above")
    print("     say how many.")
PY

echo
echo "Next: gate0_02_discovery.sbatch (locus discovery; needs no reads)."
