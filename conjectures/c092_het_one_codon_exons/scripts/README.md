# Gate 0 protocol — run on MSI before any analysis

Status: **protocol, not yet executed.** No script here has been run against real
data. Parameters are fixed in `../hypothesis.md` §4 with their reasons; do not
change a value here without changing it there first and dating the change.

The National Center for Biotechnology Information (NCBI) is not reachable from
the drafting environment, so the read length and depth of PRJNA1120954 are
unverified. Confirming them is Gate 0 step 1 and the gate that decides whether
the rest of the work is possible at all.

## Order of operations

Sync first, then run. Nothing below depends on anything in the cloud workspace.

### 1. Sync this repository from the Mac to MSI

```bash
rsync -avz --delete \
  ~/pu_conjecturelab/ \
  wan00965@agate.msi.umn.edu:/home/mmccaghe/wan00965/pu_conjecturelab/
```

### 2. Gate 0 step 1 — read length and platform (G0.1)

Metadata only; no reads downloaded yet. Pass criterion: read length ≥ 150 bp.

```bash
cd /home/mmccaghe/wan00965/pu_conjecturelab/conjectures/c092_het_one_codon_exons
mkdir -p data log

module load sratoolkit
esearch -db sra -query PRJNA1120954 \
  | efetch -format runinfo \
  > data/PRJNA1120954_runinfo.csv

# Columns of interest: Run, avgLength, Platform, LibraryLayout, spots, bases
cut -d, -f1,7,13,16,19,20 data/PRJNA1120954_runinfo.csv | column -t -s,
```

If `avgLength` is below 150, stop. Record the finding in `../REPORT.md` as the
result of Gate 0 and do not proceed: the conclusion is that this dataset cannot
answer the question, and that is itself reportable (`hypothesis.md` §4).

### 3. Gate 0 step 2 — array and control locus discovery (G0.3, G0.4)

Needs the reference genome and the HET domain model, not the isolate reads.

```bash
# HET domain: Pfam-A PF06985.18 — fixed in hypothesis.md §3
# Array criteria: >=8 AG-exon-GT units, 45-130 nt spacing, flanks >=70% identical,
#                 >=5 distinct exon sequences, no low-complexity
# Control criteria: hypothesis.md §5
```

Two questions to settle here, both pre-registered:

- **G0.3** — how many paralogous copies of the array-bearing HET gene does the
  reference carry? More than one makes cross-copy mis-mapping a live confound
  (it occurs in all eight long-read genomes of *Fusarium oxysporum* f. sp.
  *lactucae*).
- **G0.4** — are there at least 30 control loci passing §5, split across
  Class N and Class C? Fewer leaves the control arm underpowered.

### 4. Gate 0 step 3 — per-locus spanning depth (G0.2)

Only after steps 2 and 3 pass. Pass criterion: ≥ 20× spanning depth in ≥ 40 of
48 isolates.

## Cluster conventions

- All job output and logs go to `log/`, never beside the data.
- SLURM array jobs: **at most 8 concurrent tasks** (`--array=0-47%8`).
- Every fixed number in any script added here carries, in a comment: what it is,
  why that value (or that it is a guess), its range of validity, and the check
  that shows it behaves.
