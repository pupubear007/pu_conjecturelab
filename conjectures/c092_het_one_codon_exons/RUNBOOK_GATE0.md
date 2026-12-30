# Gate 0 runbook — what is left to run, in order

Everything below runs on the Minnesota Supercomputing Institute cluster, because
it needs either the National Center for Biotechnology Information (not reachable
from the cloud session that wrote these scripts) or your own data. What could be
settled without the cluster has been settled already and is listed at the end.

**Sync first.** Nothing else here works until the repository is on the cluster.

```bash
rsync -avz --delete \
  ~/pu_conjecturelab/ \
  wan00965@agate.msi.umn.edu:/home/mmccaghe/wan00965/pu_conjecturelab/
```

Then:

```bash
ssh wan00965@agate.msi.umn.edu
cd /home/mmccaghe/wan00965/pu_conjecturelab/conjectures/c092_het_one_codon_exons
```

---

## Step 1 — run table of PRJNA1120954

Login node, a few kilobytes, no SLURM.

```bash
bash scripts/gate0_01_runinfo.sh
```

**Measures:** read length, library layout, platform, bases per run, and how many
runs and samples the project actually holds.

**Replaces in `parameters.json`:**

| field | what happens to it |
|---|---|
| `change_calling.minimum_read_length_nt` | confirms the measured 150 |
| `calibration_from_the_conjecture.observed_isolates` | **expected to contradict the recorded 48** |
| `calibration_from_the_conjecture.observed_clonal_lineages` | likewise, the recorded 7 |

**Report the branch count, not the strain count.** What every power figure
consumes is the number of isolates beyond one per lineage, because a change is
called by comparing isolates *within* a lineage and a singleton supports no
comparison. So report **the number of lineages with two or more members, the
branch count that follows, and the clone-calling cutoff that produced it** — not
the headline 181 or 215. And do not raise the registered branch count to that
figure while the change count stays at 2: the rate's numerator and denominator
come from the same panel, and `design_notes.md` §4.1 sets out why.

**What to look at:** the script prints a verdict against the registered 48. The
publication that deposited the project describes 181 newly sequenced strains
inside a 215-strain set with 120 clonal lineages. If the run table bears that
out, the panel is roughly four times the registered size and
`log/power_c092_gate0_update.txt` RESULT 2 says what that does: at three or more
array loci the existing public data reach the registered target, and no new
material is needed for a verdict. Check the `LibraryStrategy` counts too — any
bisulfite run cannot be used for adjacency.

---

## Step 2 — array and control locus discovery

```bash
sbatch scripts/gate0_02_discovery.sbatch
```

Four hours, 8 cores, 32 GB. Needs no reads, so it can run while step 1's
findings are being read. Check the partition first with `sinfo -s`; the script
asks for `msismall`.

**Measures:** G0.5 (how many array loci the genome carries), G0.3 (how many
paralogous copies, and so whether cross-copy mis-mapping is live), G0.4 (whether
30 control loci exist **per class**).

**Replaces in `parameters.json`:**

| field | what happens to it |
|---|---|
| `control_loci.minimum_loci_per_class` | its **feasibility**; the value stays 30 |
| the array-locus count carried as the scenario set `[1, 3, 5, 10]` | stops being a scenario |
| the 38.3 Mb assembly size in `detection_c092_gate0.py` | measured from the FASTA |
| `calibration_from_the_conjecture.array_loci_the_changes_fell_on` | **not replaced.** This counts loci in the genome, not the loci the conjecture's two changes fell on. Only the catalogue maintainers can answer that. |

**What to look at:** the three verdicts, and the rejection table. If G0.4 comes
back NOT MET, the report prints what each loosening of the unit-count tolerance
would yield. Do not pass a looser tolerance on the command line: R1.5 requires
the step to be dated in `hypothesis.md` first, and anything past 2.0× readmits
the confound the tolerance exists to remove.

Also read the measured false-call rate the report prints beside the array count.
If the two are the same order of magnitude, the array calls are not
distinguishable from chance and have to wait for transcript evidence, which is
the 92-C gate.

---

## Step 3 — per-locus spanning depth

Size the array from the run table rather than assuming:

```bash
N=$(tail -n +2 data/PRJNA1120954_runinfo.csv | grep -c .)
sbatch --array=0-$((N-1))%8 scripts/gate0_03_spanning_depth.sbatch
```

The `%8` holds at 8 concurrent tasks. Then:

```bash
cat data/depth/*_summary.tsv | grep -v '^run' > log/gate0_03_depth_all.tsv
python3 scripts/gate0_collate_depth.py log/gate0_03_depth_all.tsv \
  | tee log/gate0_03_depth_summary.txt
```

**Measures:** G0.2, spanning depth at every locus in every isolate, counted
twice — all reads, and uniquely mapping reads only. The second is the one the
adjacency calls can use.

**Replaces in `parameters.json`:**

| field | what happens to it |
|---|---|
| `change_calling.minimum_spanning_depth` | its **feasibility**; the value stays 20 |
| the depth `detection_c092_gate0.py` reads detection off | the real per-locus spanning depth, in place of a mean implied by a published yield |

**What to look at:** the gap between the two depth columns. A locus where
uniquely mapping depth is far below total depth is a locus where reads can place
against another array copy, which is G0.3's confound appearing as a number.

This step also records, per isolate, what fraction of reads at an array locus
still support the parental order. That is residual heterokaryosis, and it is not
in the registration anywhere. `log/detection_c092_gate0.txt` RESULT 4 shows why
it matters: once it passes 10%, rule R2 fails almost regardless of depth, and
**deeper sequencing makes it worse rather than better**, because more depth makes
the parental fraction easier to see. An isolate that was not single-hyphal-tip
purified contributes exposure to the denominator while being unable to yield a
call — which is the direction that favours the conjecture.

---

## Step 4 — the detection simulation, which is the one thing arithmetic could not settle

Not scripted here, because it needs the real locus sequences that step 2
produces. `scripts/README.md` section 5 has the specification. What this
session could add is a sharper statement of what is left:

`detection_c092_gate0.py` computes the **geometric** part of detection — whether
reads can anchor an exon-order change at all — and finds it is **0.97 at the
Gate 0 minimum depth of 20× and 0.999 at the implied mean depth**, for a 49 nt
unit at 150 bp reads. The registered guess of 0.80 was recorded as "deliberately
optimistic". On geometry it is the opposite: pessimistic. So the whole of the
0.20 shortfall the guess budgets has to come from **mapping and calling** —
mis-assignment between units that are only 70% identical, and mis-mapping
between paralogous copies. That term is what step 4 measures, and nothing
computable without sequence can stand in for it.

Build it on top of step 2's output and step 3's measured depth, and keep the
registered requirement that **the two arms' detection distributions must
overlap**: if control detection is systematically lower, the rate ratio is not
reported at all.

---

## What was settled without the cluster

| Question | Answer | Where |
|---|---|---|
| Read length and platform of PRJNA1120954 | Illumina NovaSeq 6000, paired end, **2 × 150 bp**, ~1.2 Gb per sample. **G0.1 passes, exactly at the criterion with nothing to spare.** | publication behind the accession |
| Geometric detection probability | 0.97 at 20×, 0.999 at the implied ~31× mean depth, for a 49 nt unit | `log/detection_c092_gate0.txt` |
| What the measured detection does to the power ceiling | ceiling rises from 0.78 to **0.84**, which clears the registered 0.80 — so the recorded headline no longer holds as written | `log/power_c092_gate0_update.txt` RESULT 1 |
| What the published panel size would do | far more than detection: at 3+ array loci the existing data would reach the target | same file, RESULT 2 |
| Does the scan's logic work | yes, checked on synthetic sequence with planted arrays and controls | `scripts/test_gate0_lib.py` |

## What is still a guess

- **The mapping and calling term of detection.** Step 4.
- **`meiotic_rate_multiplier`.** Untouched, still the span [1, 3, 10, 30].
- **`array_loci_the_changes_fell_on`.** Still null. Still the question that
  decides the experiment. Still only answerable by the catalogue maintainers,
  and still on the reporting list.
- **Residual heterokaryosis per isolate.** New to the list, added by step 3.
