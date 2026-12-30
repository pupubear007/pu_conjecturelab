# Gate 0 protocol — run on MSI before any analysis

Status: **protocol, not yet executed.** No script here has been run against real
data, with one exception: `power_c092_aim1.py` has been run, because it uses no
experimental data at all — only the conjecture's own reported counts and the
design parameters. Its output is committed at `../log/power_c092_aim1.txt`.

Parameters are fixed in `../hypothesis.md` §4 and Revision 1, with their reasons;
the authoritative machine-readable copy is `../parameters.json`. Do not change a
value here without changing it there first and dating the change.

**Order of work changed 2026-12-30** (`../hypothesis.md` R1.1): the translation
gate (92-C) now runs **before** the rate test, because it uses RNA sequencing
already on the cluster and decides whether the conjecture's protein-level claim
has an object in this organism. Gate 0 step 2 (locus discovery, reference only)
is shared by both and still comes first.

The National Center for Biotechnology Information (NCBI) is not reachable from
the drafting environment, so the read length and depth of PRJNA1120954 are
unverified. Confirming them is Gate 0 step 1 and the gate that decides whether
the rest of the work is possible at all.

## Order of operations

Sync first, then run. Nothing below depends on anything in the cloud workspace.

Revised sequence:

| Step | What | Needs |
|---|---|---|
| 0 | `rsync` this repository to MSI | — |
| 1 | Gate 0 step 2 — array and control locus discovery (G0.3, G0.4) | reference genome, Pfam PF06985.18 |
| 2 | **92-C translation gate** — in-frame splicing to HET, own RNA sequencing | step 1 |
| 3 | Gate 0 step 1 — read length and platform of PRJNA1120954 (G0.1) | NCBI reachable |
| 4 | Gate 0 step 3 — per-locus spanning depth (G0.2) | steps 1, 3 |
| 5 | Per-locus detection simulation → replaces the guessed 0.80 | step 4 |
| 6 | 92-A adjacency genotypes, then 92-B rate test or bound | step 5 |

Step 2 moved ahead of steps 3–4 because it needs no download. Step 5 is what
turns every power figure in `../log/power_c092_aim1.txt` from an upper bound into
a real number.

### 0. Power calculation — already done, no data needed

Runs anywhere, Python standard library only, no environment to build:

```bash
cd /home/mmccaghe/wan00965/pu_conjecturelab/conjectures/c092_het_one_codon_exons/scripts
python3 power_c092_aim1.py > ../log/power_c092_aim1.txt
```

Re-run it after Gate 0 with the measured detection probability substituted for
the guessed 0.80, and after locus discovery with the real array-locus count. Both
change the answer, and the committed output records which values produced it.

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
# Control criteria: hypothesis.md R1.5 (supersedes the original section 5)
#   matched:  unit length 45-130 nt; unit count >=8 AND within 1.5x of the array;
#             purity >=70% over flanking 50 nt; >=5 distinct unit sequences
#   recorded: guanine-cytosine content, distance to nearest HET domain, coding or
#             non-coding, chromosome and position, distance to telomere and
#             centromere, local recombination estimate, replication-strand context
#   excluded: inside a HET gene, or within 4 kb of a HET domain
#   target:   >=30 loci PER CLASS (Class N intronic/intergenic, Class C coding)
```

Two questions to settle here, both pre-registered, plus one added in Revision 1:

- **G0.3** — how many paralogous copies of the array-bearing HET gene does the
  reference carry? More than one makes cross-copy mis-mapping a live confound
  (it occurs in all eight long-read genomes of *Fusarium oxysporum* f. sp.
  *lactucae*).
- **G0.4** — are there at least **30 control loci per class** passing the revised
  criteria (`../hypothesis.md` R1.5: unit length 45–130 nt; unit count ≥ 8 and
  within a factor of 1.5 of the array's; purity ≥ 70%; **≥ 5 distinct unit
  sequences**), split across Class N and Class C? *Changed from 30 in total:*
  the classes are scored separately, so 30 split two ways leaves each test with
  only 15 loci of control exposure, and control loci are the cheap arm.
- **G0.5 (new)** — **how many array loci does the genome carry?** This is now the
  number that decides what the rate test can deliver: at one array locus the
  panel's power ceiling is below the registered threshold against any
  alternative; at five it reaches a detectable ratio of 3.3×. See
  `../log/power_c092_aim1.txt` RESULT 1.

Guanine-cytosine content is **recorded for every locus, not matched** (R1.5), so
the discovery script reports it rather than filtering on it.

### 4. Gate 0 step 3 — per-locus spanning depth (G0.2)

Only after steps 2 and 3 pass. Pass criterion: ≥ 20× spanning depth in ≥ 40 of
48 isolates.

### 5. Per-locus detection simulation (R1.4) — the step that fixes the power figures

Every power figure currently committed uses a **guessed** detection probability
of 0.80 and is therefore an upper bound. This step replaces it:

For each array and control locus, take its real sequence, real read length and
real spanning depth; implant a known adjacency change; simulate reads with the
platform error profile; recover with the identical pipeline and calling rule;
repeat. Report the recovered fraction as a distribution per arm.

**The two arms' distributions must overlap.** If control detection is
systematically lower, the rate ratio is not reported at all — a ratio built on
asymmetric detection is not a rate ratio. Matching criterion 4 (≥ 5 distinct unit
sequences) exists to prevent exactly that asymmetry, and this simulation is the
check that it worked.

Then re-run `power_c092_aim1.py` with the measured value.

## Cluster conventions

- All job output and logs go to `log/`, never beside the data.
- SLURM array jobs: **at most 8 concurrent tasks** (`--array=0-47%8`).
- Every fixed number in any script added here carries, in a comment: what it is,
  why that value (or that it is a guess), its range of validity, and the check
  that shows it behaves — with the authoritative copy in `../parameters.json`.
  Where a script and that file disagree, the file is right and the script is stale.
