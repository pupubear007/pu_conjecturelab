#!/bin/bash -l
#SBATCH --job-name=c092_gate0_discovery
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32g
#SBATCH --partition=msismall
#SBATCH --output=log/gate0_02_discovery_%j.out
#SBATCH --error=log/gate0_02_discovery_%j.err
#
# Gate 0 step 2 -- array and control locus discovery.
#
# WHAT IT MEASURES
#   G0.5  how many one-codon-exon array loci the reference genome carries.
#         This is the number the whole power grid turns on: at one locus the
#         panel needs a rate ratio above 200x, at five it needs 3.4x.
#   G0.3  how many paralogous copies of the array-bearing HET gene exist, which
#         decides whether cross-copy mis-mapping is a live confound.
#   G0.4  whether 30 control loci exist PER CLASS passing hypothesis.md R1.5.
#         The design assumes they do. Nobody has checked, and if the genome does
#         not hold them the design changes.
#
# WHICH parameters.json NUMBERS IT REPLACES
#   control_loci.minimum_loci_per_class       its FEASIBILITY (the value stays 30)
#   the array locus count that the power grid currently carries as the scenario
#     set [1, 3, 5, 10] -- it stops being a scenario once this runs
#   the 38.3 Mb assembly-size estimate in detection_c092_gate0.py
#   NOT calibration_from_the_conjecture.array_loci_the_changes_fell_on, which
#     this cannot answer: it counts loci in the genome, not the loci the
#     conjecture's two changes fell on. That one stays null until the catalogue
#     maintainers answer it.
#
# NEEDS NO READS. Reference genome and one Pfam model only, so it runs before
# anything is downloaded.
#
# Partition: msismall is the general small-job partition. Check `sinfo -s` and
# change it if your allocation puts you elsewhere.

set -euo pipefail

REPO="${REPO:-/home/mmccaghe/wan00965/pu_conjecturelab}"
CONJ="${REPO}/conjectures/c092_het_one_codon_exons"
cd "${CONJ}"
mkdir -p data log

# --- fixed numbers, each with value / why / range / check -------------------
# Authoritative copies are in ../parameters.json; these are the ones specific to
# running the tools and are documented here because they have no home there yet.

ASSEMBLY="${ASSEMBLY:-GCF_000146945.2}"
# WHY: the RefSeq assembly of Sclerotinia sclerotiorum 1980 UF-70, which carries
#      an annotation (GFF and protein FASTA) and so supports the HET domain scan
#      and the coding/non-coding split that Class C and Class N need. The
#      publication behind PRJNA1120954 maps short reads to a pan-genome graph
#      built on GCA_001857865.1; that assembly is the more contiguous but is not
#      annotated in the same way, so it is the cross-check, not the primary.
# RANGE: any annotated assembly of this species. A different assembly changes
#      the locus count, which is the measurement, so the accession is recorded
#      with the result.
# CHECK: the discovery report prints the measured assembly length, which must
#      match the accession's published length.

PFAM_ACC="${PFAM_ACC:-PF06985}"
# WHY: the HET domain model, fixed in hypothesis.md section 3 as PF06985.18.
#      The unversioned accession is fetched because InterPro serves the current
#      version at that address; the version actually retrieved is printed and
#      recorded, so a model update cannot pass unnoticed.
# RANGE: as registered.
# CHECK: the report prints the model's NAME and LENG lines from the HMM header.

TRF_MATCH=2 ; TRF_MISMATCH=7 ; TRF_DELTA=7
TRF_PM=80 ; TRF_PI=10 ; TRF_MINSCORE=50 ; TRF_MAXPERIOD=500
# WHY: Tandem Repeats Finder's recommended parameters for a genome-wide scan.
#      MAXPERIOD must exceed the 130 nt top of the registered unit-length band
#      by a wide margin so that repeats just outside it are still reported and
#      can be rejected with a recorded reason rather than never seen. PM 80 is
#      below the 70% purity criterion in effect once units are compared to their
#      consensus, so the criterion and not the tool does the filtering.
# RANGE: as TRF 4.09 documents.
# CHECK: the discovery report prints how many repeats were parsed and how many
#      lines were skipped, so a parameter that silently returns nothing shows up.

module load hmmer || true
module load trf   || true
module load ncbi_datasets 2>/dev/null || module load datasets 2>/dev/null || true

echo "=== Gate 0 step 2 === $(date)"
echo "assembly ${ASSEMBLY}, HET model ${PFAM_ACC}"
echo

# --- 1. reference genome ----------------------------------------------------
if [ ! -s data/reference.fna ]; then
  echo "fetching ${ASSEMBLY}"
  if command -v datasets >/dev/null 2>&1; then
    datasets download genome accession "${ASSEMBLY}" \
      --include genome,protein,gff3 --filename data/ref.zip
    unzip -o data/ref.zip -d data/ref_unpacked >/dev/null
    find data/ref_unpacked -name '*_genomic.fna' ! -name '*_cds_*' ! -name '*_rna_*' \
      -exec cp {} data/reference.fna \;
    find data/ref_unpacked -name 'protein.faa'  -exec cp {} data/reference.faa \;
    find data/ref_unpacked -name 'genomic.gff'  -exec cp {} data/reference.gff \;
  else
    echo "NCBI datasets not available -- fetch by FTP instead:" >&2
    echo "  the assembly's directory under" >&2
    echo "  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/945/" >&2
    echo "  and place reference.fna, reference.faa, reference.gff in data/" >&2
    exit 1
  fi
fi
for f in reference.fna reference.faa reference.gff; do
  [ -s "data/${f}" ] || { echo "missing data/${f}" >&2; exit 1; }
done
echo "genome   $(grep -c '^>' data/reference.fna) sequences"
echo "proteins $(grep -c '^>' data/reference.faa)"
echo

# --- 2. HET domain model ----------------------------------------------------
if [ ! -s data/${PFAM_ACC}.hmm ]; then
  curl -fsSL "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/${PFAM_ACC}?annotation=hmm" \
    | gunzip -c > data/${PFAM_ACC}.hmm \
    || curl -fsSL "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz" \
         | gunzip -c > data/Pfam-A.hmm && hmmfetch data/Pfam-A.hmm ${PFAM_ACC} > data/${PFAM_ACC}.hmm
fi
echo "HET model as retrieved:"
grep -E '^(NAME|ACC|DESC|LENG)' data/${PFAM_ACC}.hmm | sed 's/^/  /'
echo

# --- 3. HET domain search ---------------------------------------------------
if [ ! -s data/het_${PFAM_ACC}.domtbl ]; then
  hmmsearch --cpu "${SLURM_CPUS_PER_TASK:-8}" --cut_ga \
    --domtblout data/het_${PFAM_ACC}.domtbl \
    data/${PFAM_ACC}.hmm data/reference.faa > log/hmmsearch_${PFAM_ACC}.txt
fi
echo "HET proteins hit: $(grep -vc '^#' data/het_${PFAM_ACC}.domtbl || true)"
echo

# --- 4. tandem repeats ------------------------------------------------------
# TRF writes into the working directory and returns a non-zero exit status on
# success, which is a known quirk; `|| true` is deliberate and the output file
# is checked instead.
if [ ! -s data/reference.trf.dat ]; then
  ( cd data && trf reference.fna ${TRF_MATCH} ${TRF_MISMATCH} ${TRF_DELTA} \
      ${TRF_PM} ${TRF_PI} ${TRF_MINSCORE} ${TRF_MAXPERIOD} -h -d -ngs \
      > reference.trf.dat ) || true
fi
[ -s data/reference.trf.dat ] || { echo "TRF produced nothing" >&2; exit 1; }
echo "TRF output $(wc -l < data/reference.trf.dat) lines"
echo

# --- 5. the logic, already checked on synthetic sequence --------------------
python3 scripts/test_gate0_lib.py > log/gate0_lib_selftest.txt 2>&1 \
  || { echo "gate0_lib self-test FAILED -- see log/gate0_lib_selftest.txt" >&2; exit 1; }
echo "gate0_lib self-test passed"
echo

python3 scripts/gate0_discover.py \
  --trf    data/reference.trf.dat \
  --genome data/reference.fna \
  --domtbl data/het_${PFAM_ACC}.domtbl \
  --gff    data/reference.gff \
  --out    log/gate0_discovery \
  | tee log/gate0_02_discovery.txt

echo
echo "=== done === $(date)"
echo "Read log/gate0_02_discovery.txt. The three verdicts are G0.3, G0.4, G0.5."
echo "If G0.4 is NOT MET, do not loosen the tolerance from the command line:"
echo "the report prints what each step would yield, and hypothesis.md R1.5"
echo "requires the step to be dated in the registration first."
