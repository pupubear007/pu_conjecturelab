# Progress record

Running record so that finished goals are not redone. Newest entry at the top.
Review this file from the start before listing what is open or missing.

## Status summary

| Milestone | Description | State |
|---|---|---|
| M0 | Plan, repository skeleton, conventions | **done** 2026-12-30 |
| M1 | Conjecture 92 pre-registration committed before any data seen | **done** 2026-12-30 |
| M1b | Research proposal, three aims | **done** 2026-12-30 |
| M1c | Power calculation, revised control definition, short-read assessment, ascospore design, manuscript draft | **done** 2026-12-30 |
| M2 | Gate 0 — read length, depth, array copy number, control locus count | **part done** 2026-12-30 — read length measured and G0.1 passes; detection's geometric term computed; locus discovery written, checked on synthetic sequence and **not yet run** (needs the reference genome, which the cloud session cannot reach) |
| M3 | **92-C translation gate** — in-frame splicing to HET from own RNA sequencing | open — moved ahead of the rate test; needs M2 locus discovery only |
| M4 | 92-A array adjacency genotypes, own and public isolates | blocked by M2 |
| M5 | 92-B matched-repeat rate test → **bound, or verdict if exposure allows** | blocked by M4 |
| M6 | 92-D AlphaFold 3 predictions across array lengths | blocked by M3 |
| M7 | Ascospore families raised and sequenced — the route to a decisive test | blocked by M3, M5 |
| M8 | Aim 3a array length vs mycelial compatibility group | blocked by M5, M6 |
| M9 | Aim 3b strain construction | conditional, not promised |

**Order changed 2026-12-30.** The translation gate (was M5) now runs before the
rate test (was M3–M4), because it uses RNA sequencing already on the cluster and
decides whether the conjecture's protein-level claim has an object in this
organism. The Stage 1 power analysis is done rather than pending, and its answer
changed what the rate test can deliver.

Documents in force: [`PLAN.md`](PLAN.md) (scope and rules),
[`PROPOSAL.md`](PROPOSAL.md) (the three aims),
[`conjectures/c092_het_one_codon_exons/hypothesis.md`](conjectures/c092_het_one_codon_exons/hypothesis.md)
(pre-registration — original **plus Revision 1 plus Revision 2**; thresholds and
decision rules; do not change a parameter anywhere else without dating a change
there first. Revisions are **appended, never substituted**, so the record shows
what moved and when),
[`conjectures/c092_het_one_codon_exons/RUNBOOK_GATE0.md`](conjectures/c092_het_one_codon_exons/RUNBOOK_GATE0.md)
(**what is left to run on the cluster**, in order, with the `rsync` first and with
each step's effect on `parameters.json` named),
[`conjectures/c092_het_one_codon_exons/parameters.json`](conjectures/c092_het_one_codon_exons/parameters.json)
(**single source of truth for every fixed number** — where a script or document
disagrees with it, it is right and they are stale),
[`conjectures/c092_het_one_codon_exons/design_notes.md`](conjectures/c092_het_one_codon_exons/design_notes.md)
(reasoning and sources behind the control matching, the short-read limits and the
ascospore design),
[`conjectures/c092_het_one_codon_exons/MANUSCRIPT.md`](conjectures/c092_het_one_codon_exons/MANUSCRIPT.md)
(pre-data draft — Methods at protocol level, Results and Discussion are
placeholders carrying no findings).

## Open questions, in the order they block work

Three of the five original questions are now answered, two by the power
calculation and one by arithmetic. Answers are recorded here rather than deleted,
so the record shows what moved.

1. **How many array loci did the conjecture's two changes fall across?**
   **NEW, and it is now the question that decides the experiment.** The catalogue
   entry does not say. If both fell on one locus and the genome carries several,
   genotyping the rest multiplies exposure for the price of a genome scan and
   brings the detectable rate ratio to 3.3× on the existing panel. If the two
   changes already span every array locus in the genome, that route is closed and
   the detectable ratio is unreachable at every locus count. Goes to the
   catalogue maintainers; Gate 0 step 2 settles how many loci the genome carries.
1b. **Is PRJNA1120954 a panel of 48 isolates in 7 lineages, or of 181 strains?**
   **NEW on 2026-12-30, and it ranks with question 1.** The deposit publication
   says 181 newly sequenced strains inside a 215-strain, 120-lineage set; the
   registration says 48 in 7. If the larger figure holds, three or more array
   loci make the existing public data sufficient for a verdict. Gate 0 step 1,
   and it is the first thing to run.
2. **Does PRJNA1120954 have reads of 150 bp or longer?** **ANSWERED
   2026-12-30 — yes, exactly 150.** 2 × 150 bp paired end on an Illumina NovaSeq
   6000, ~1.2 Gb per sample, from the deposit publication (Revision 2 §R2.1).
   G0.1 passes with nothing to spare. Still to confirm against the run table
   itself at Gate 0 step 1, which also reports the library strategy of every run,
   since a bisulfite run cannot be used for adjacency.
   *Answered in scope earlier:* even at 150 bp, short reads can read array
   *adjacency* but can never give an exon *count* (§R1.6).
3. **How many paralogous copies of the array-bearing HET gene does the
   *S. sclerotiorum* reference carry?** Unanswered. More than one makes
   cross-copy mis-mapping a live confound. The scan that answers it is written
   and verified on synthetic sequence (`scripts/gate0_discover.py`, G0.3) and
   needs the reference genome, so it is Gate 0 step 2 on the cluster.
4. **Are there ≥ 30 control loci meeting the matching criteria?** Unanswered, and
   the target changed: **≥ 30 per class**, not 30 in total, because the two
   classes are scored separately and control loci are the cheap arm. The criteria
   themselves changed too (Revision 1 §R1.5): matched on unit length, unit count
   within a factor of 1.5, purity, and **distinct unit sequences ≥ 5**;
   guanine-cytosine content demoted to recorded. *And a fifth criterion is now
   proposed* (Revision 2 §R2.3): unit length matched **within a factor** rather
   than inside a shared band, because above 74 nt a control cannot be read at a
   150 bp read at any depth, and an unreadable control inflates the ratio toward
   the conjecture. **Proposed, not adopted** — it is a matching criterion and the
   decision is the registration's.
4b. **Were the panel's isolates single-hyphal-tip purified?** **NEW 2026-12-30.**
   Rule R2 fails almost regardless of depth once a culture carries over 10% of
   the parental exon order, and deeper sequencing makes that worse rather than
   better (Revision 2 §R2.5). Nothing in the registration records it. Measured
   per isolate at Gate 0 step 3.
5. **Which of my own whole-genome-sequenced isolates are clonal relatives?** Not
   blocking for the rate test, which starts on public data; matters for Aim 3a.
6. **Are long reads available for any isolate?** *Answer sharpened:* not merely
   desirable but the only way to obtain an exon **count**. Specification if
   sought: spanning the array plus ≥ 1 kb of each flank, ≥ 20 spanning reads per
   locus per isolate, needed for perhaps a dozen isolates to calibrate the
   short-read inference for the rest.

### Answered on 2026-12-30 by Gate 0

- **"What detection probability does the measured read length give?"** Answered
  for the geometric term: **0.9718 at 20× spanning depth and 0.9989 at the
  implied mean depth**, for a 49 nt unit at 150 bp reads. The guessed 0.80 was
  recorded as optimistic and on geometry is pessimistic. The **mapping and
  calling** term is untouched and is now the whole of the shortfall. Revision 2
  §R2.2.
- **"Is the panel's power capped below the registered threshold against any
  alternative?"** Answered: **no, not at the measured detection.** The ceiling is
  0.84, above the 0.80 target. The panel at one array locus still cannot deliver
  a verdict, but because the detectable ratio exceeds 200×, not because the
  ceiling is too low. Revision 2 §R2.7.
- **"How should a tandem repeat be called a one-codon-exon array?"** Answered,
  after the obvious rule was measured and failed: a random 49 nt sequence carries
  the splice signature at some rotation 63% of the time. Registered rule is
  **phase agreement among the units**, which drops the false-call rate to 0.0003
  per repeat. Revision 2 §R2.6.

### Answered on 2026-12-30

- **"What rate ratio can this design detect?"** (was Stage 1 of the
  pre-registration). Answered: on PRJNA1120954 alone, with one array locus,
  **none** — the power ceiling is 0.85 at perfect detection and 0.78 at a
  detection probability of 0.80, i.e. below the registered 80% threshold against
  *any* alternative whatever, because the panel sees fewer than two array changes
  about 40% of the time. With 5 array loci the detectable ratio is 3.3×.
- **"How much material would a decisive test need?"** Answered: 208 isolates in
  7 clonal lineages at one array locus, or 54 at five loci; **or** 20–58
  single-ascospore progeny from one sclerotium, which is ordinary bench work and
  is now the recommended route.
- **"Is the per-unit denominator right?"** Answered: no. It imposes a rate
  proportional to unit count, which the minisatellite literature contradicts.
  Changed to per locus-branch, with unit count matched instead.

## Log

### 2026-12-30 — M2 (part): Gate 0 measurements, and two contradictions

Branch `c092-gate0-measurements`. Registered as
[`hypothesis.md`](conjectures/c092_het_one_codon_exons/hypothesis.md) **Revision 2**,
appended; Revision 1 and the original are untouched. **No sequence data were
analysed.** The National Center for Biotechnology Information and the European
Nucleotide Archive are both unreachable from the cloud session, so the genome
scan is written, verified on synthetic sequence and left to be run on the
cluster; the runbook is
[`RUNBOOK_GATE0.md`](conjectures/c092_het_one_codon_exons/RUNBOOK_GATE0.md).

What was settled, in the order it matters.

- **The panel size is contradicted, and it is the largest thing Gate 0 found.**
  The registration records 48 isolates in 7 clonal lineages, from the conjecture
  entry. The publication that deposited PRJNA1120954 describes **181 newly
  sequenced strains** inside a 215-strain set with **120 clonal lineages** — 95
  branches against the registered 41. At the measured detection, three or more
  array loci on a panel that size reach the registered target at the registered
  3× minimum ratio, which would mean **the existing public data suffice for a
  verdict and no new material is needed.** The recorded requirement of 208 field
  isolates or 20–58 ascospore progeny rests on the panel being 48. The registered
  figures are **not changed**: the run table has not been read, and §3 requires
  clone structure to be rebuilt rather than inherited. Gate 0 step 1 settles it,
  and it is the first thing to run. **How the figure may and may not be used** is
  set out in `design_notes.md` §4 and registered as the R2.4 addendum, because two
  readings of it are wrong and one is the kind of mistake made while tidying up:
  the rate's denominator stays tied to the 41 branches the 2 reported changes came
  from, so raising the registered branch count to 95 while the change count stays
  at 2 would halve the estimated rate; and exposure is isolates minus lineages,
  never the headline 215 or 181, because a singleton lineage supports no
  within-lineage comparison. Step 1 therefore reports the count of lineages with
  two or more members and the clone-calling cutoff behind it.
- **G0.1 passes, exactly.** 2 × 150 bp paired end on an Illumina NovaSeq 6000,
  about 1.2 Gb per sample, implying ~31× mean depth — a *ceiling* on per-locus
  spanning depth inside a repeat. Measured from the deposit publication, not the
  run table.
- **The detection guess was wrong in its direction.** 0.80 was recorded as
  "deliberately optimistic". Detection splits in two, and the **geometric** term —
  whether reads can anchor a change at all — is **0.9718 at 20× and 0.9989 at the
  implied mean depth** for a 49 nt unit. So on geometry 0.80 is *pessimistic*,
  and the entire 0.20 shortfall it budgets has to come from the **mapping and
  calling** term, which is unmeasurable without the sequences. The registered
  value stays at 0.80, because replacing it with a geometric ceiling would state
  a measurement of the wrong quantity. What this does is narrow what Gate 0
  step 5 still has to do.
- **The recorded headline no longer holds as written.** "Below the registered 80%
  threshold against any alternative whatever" becomes a ceiling of **0.84**, which
  clears the threshold. The conclusion survives but its reason changes: at one
  array locus the detectable ratio is still above 200×, so the panel still cannot
  deliver a verdict — it *needs an absurd effect size* rather than being *capped
  below the threshold*. Corrected in that direction, not rescued.
- **A gap in the control matching, running in the conjecture's favour.** R1.5
  criterion 1 matches unit length by a shared 45–130 nt *band*, not by value. A
  150 bp read can hold two complete adjacent units only up to **74 nt**, and above
  80 nt detection is **zero at any depth**. Array units sit at 49 nt and read
  well; a longer control contributes exposure and no possible call, depressing
  the control rate and inflating the ratio — the same one-sided bias criterion 4
  was added to close. A remedy is **proposed and not adopted**: match unit length
  within a factor, as unit count already is. The code rejects unreadable loci and
  lists them, which is one line to reverse, and no result depends on it yet.
- **Residual heterokaryosis is load-bearing and was not recorded anywhere.** Rule
  R2 fails almost regardless of depth once a culture carries over 10% of the
  parental order, and **deeper sequencing makes it worse** rather than better. Now
  carried as a span and measured per isolate at step 3.
- **The array-calling rule had to be measured before it could be trusted.** The
  obvious rule — count units carrying a GT…AG pair — fails: a *random* 49 nt
  sequence carries the signature at some rotation **63%** of the time, so it would
  have called about a third of random tandem repeats an array. Rotation
  invariance is unavoidable (a repeat finder cannot know where the unit begins)
  and is what destroys specificity. Registered fix: **the units must agree on the
  phase**, within 2 nt. False-call rate drops to **0.0003** per repeat, a factor of
  about two thousand. The scan reports that measured rate beside every call.

New files, all standard-library Python or plain shell:
`scripts/detection_c092_gate0.py` (+ `log/detection_c092_gate0.txt`),
`scripts/power_c092_gate0_update.py` (+ `log/power_c092_gate0_update.txt`, which
imports the committed power script unchanged rather than replacing it),
`scripts/gate0_lib.py` with `scripts/test_gate0_lib.py` (26 checks on synthetic
sequence, all passing — it caught the two real defects above),
`scripts/gate0_discover.py`, `scripts/gate0_collate_depth.py`, and the three
cluster scripts `gate0_01_runinfo.sh`, `gate0_02_discovery.sbatch`,
`gate0_03_spanning_depth.sbatch`. Every fixed number introduced is in
`parameters.json` with its value, reason, range and check; the new
`array_discovery` section holds those, and `gate0_lib.py` reads its constants
from that file at import so the two cannot drift.

Still a guess after Gate 0: the mapping-and-calling term of detection; the
meiotic rate multiplier, untouched; residual heterokaryosis, new to the list;
and `array_loci_the_changes_fell_on`, still null and still answerable only by the
catalogue maintainers.

### 2026-12-30 — M1c: power calculation, revised controls, manuscript draft

Branch `c092-power-and-controls`. Seven changes, in the order they matter.
**No sequence data were analysed**; everything below rests on the conjecture
entry, the existing registration and published literature.

- **The power calculation exists now, and its answer is unwelcome.**
  `scripts/power_c092_aim1.py`, output in `log/power_c092_aim1.txt`. Exact
  conditional binomial test for a Poisson rate ratio, chosen because at two
  expected events every normal approximation is wrong. Two checks pass: realised
  type I error 0.029–0.038 (conservative, never above 0.05), and exact summation
  agrees with 200,000 Monte Carlo replicates to within 0.001.
  **On PRJNA1120954 alone, power at a rate ratio of 3 is 0.27.** Worse, the
  limitation is a *ceiling*, not a high threshold: with two expected array
  changes the panel sees fewer than two about 40% of the time, so even against a
  thousandfold effect it reaches only 0.85 power at perfect detection and 0.78 at
  a detection probability of 0.80 — **below the registered 80% threshold against
  any alternative whatever.** Enlarging the control arm does not help; the curve
  saturates by about 60 loci per class. Stage 2 of §7 is therefore not entered on
  this dataset, and the registered deliverable is the bound plus the required
  material, which §7 had already declared a complete result.
- **The statistical unit is now locus × isolate-branch.** Two consequences.
  Exposure counts 41 branches, not 48 isolates, because a lineage-wide change is
  one event. And exposure is a *product*, so one further array locus found by a
  genome scan is worth as much as a whole further set of clonal isolates and
  costs nothing to sequence — which is why the unanswered question above is now
  the first one.
- **The per-unit denominator was wrong and is replaced.** Dividing changes by
  unit count imposes a rate proportional to unit count; at the human CEB1
  minisatellite instability rises steeply and non-linearly with array size across
  three orders of magnitude between alleles (Buard *et al.* 1998, EMBO J). Since
  control loci are matched *on* unit count, the per-locus rate needs no unit
  correction. Unit-count matching tightened to a factor of 1.5 so the assumption
  behind it holds.
- **Control matching rebuilt on published predictors.** Legendre *et al.* 2007
  (Genome Res) predict tandem repeat variability from exactly three features:
  unit count, unit length and purity. Guanine-cytosine content is not among them,
  so it is **demoted from a matching criterion to a recorded covariate** —
  matching on it shrank the eligible control set for no gain, and a smaller
  control set costs power directly. **New criterion: ≥ 5 distinct unit sequences,
  matched.** This is the substantive correction: the genotyping reads exon
  *order*, so a control repeat with fewer distinguishable units yields fewer
  called changes not because it changes less but because changes in it are harder
  to see — which would have depressed the control rate and **inflated the ratio in
  exactly the direction favouring the conjecture.** Without it the design could
  have manufactured its own positive result invisibly. Also **≥ 30 loci per
  class**, not 30 in total; the classes are scored separately.
- **Short reads cannot count array units, at any depth.** An array of 8–27 units
  at a median 49 nt spans 390–1,320 nt; no 150 bp read and no ~300 bp fragment
  spans it with both flanks, and repeats longer than the fragment are
  systematically underestimated (Halman *et al.* 2024, Curr Protoc). The design
  was already assembly-free and reads adjacency, so this does not sink it, but
  every length statement from short reads is now explicitly a lower bound —
  including against the conjecture's report of a change "losing about eight
  codons", which short reads can corroborate as a change but cannot reproduce as
  a count. Long-read specification written down: array plus ≥ 1 kb of each flank,
  ≥ 20 spanning reads per locus per isolate, a dozen isolates sufficing to
  calibrate the rest.
- **92-C moved ahead of 92-A and 92-B.** It runs on RNA sequencing already on the
  cluster and decides whether the protein-level claim has an object in this
  organism. **The gate is asymmetric and that is registered:** only a negative
  *with sufficient transcript depth* is evidence against, because the conjecture
  itself reports a median of only 10% of short reads fully spliced in frame.
  Thresholds fixed — supported at ≥ 10 in-frame junctions, depth sufficient at
  ≥ 100 array-overlapping reads, loci between 30 and 100 reads reported as
  indeterminate rather than forced either way.
- **Single-sclerotium ascospore families added as the internal control, and they
  are now the recommended route to a decisive test.** Progeny of one sclerotium
  share a generation count, so culture passage history stops being a limitation
  to declare and becomes a variable the design holds fixed. The ascospore rate
  adds one meiosis and so is not the same quantity as the mitotic rate, but the
  *ratio* survives because both arms pass through the same meiosis — which is the
  whole point. Requirement: 20–58 progeny with five array loci, against **208
  field isolates** for the public-panel route. Isolating 50–200 single ascospores
  is ordinary bench work in this species; collecting 208 clonal field isolates is
  not.

Also: `parameters.json` added, holding every fixed number with its value, reason
or admission of guesswork, range of validity and check, after the `budgets.json`
pattern from `pu_ue5quality`; `design_notes.md` holding the reasoning and sources;
`MANUSCRIPT.md`, a pre-data draft with Methods at protocol level, the statistical
equations written out, Results and Discussion as explicit placeholders carrying
no findings, and an aims/timeline/resources section for proposal reuse.

Two numbers remain guesses and are labelled as such everywhere: the detection
probability of 0.80, which makes every power figure an **upper bound** until
Gate 0 replaces it with a simulated per-locus value; and the meiotic rate
multiplier, reported as a span and to be measured from the control loci in the
same progeny rather than assumed.

**Exploratory-work clause recorded in the registration.** Analysis was also under
way in a separate interactive session on the maintainer's own machine while this
revision was drafted. Anything that session read before this revision was
committed is exploratory and does not count as a test of anything registered;
if it later bears on a result it is reported as exploratory.


### 2026-12-30 — M1, M1b: pre-registration and proposal

- Extracted the full data inputs and methods of conjecture 92. Key accession for
  Aim 1: **PRJNA1120954**, 48 *S. sclerotiorum* isolates from seven clones —
  the conjecture's own input, so Aim 1 needs no new sequencing to begin.
  Secondary: PRJNA953043 with SRR24284048 (*Macrophomina*). Domain model
  PF06985.18.
- Noted that the conjecture's own control against its stated weak point is a
  33-codon ankyrin repeat, against an array unit of one codon plus a 45–130 nt
  intron (median 49 nt). Unit length is the dominant driver of tandem-repeat
  slippage rate, so that comparison cannot settle the question. **This is the
  gap the work addresses.**
- Noted that the *Sclerotinia* data give only two array changes across 48
  isolates. Two events cannot establish a rate ratio, so the pre-registration
  builds in a two-stage design: power first, then either the test or a stated
  bound plus the isolate count a decisive test would need. Registered in advance
  so a null cannot later be presented as a positive.
- Wrote `hypothesis.md`: hypotheses, Gate 0 criteria, control locus definition
  with two classes, change-calling rule, per-locus detection-power correction,
  decision rule with a 3× minimum rate ratio and its reason, abandonment
  criteria, and five pre-committed alternative explanations.
- Wrote `PROPOSAL.md`: Aim 1 (matched-control rate test), Aim 2 (in-frame
  splicing through to HET in planta, plus AlphaFold 3 across array lengths as an
  early, cheap off-ramp), Aim 3a (array length versus mycelial compatibility
  group — correlative, computational, scheduled before any strain construction)
  and Aim 3b (allelic series by fusion PCR and protoplast transformation,
  explicitly conditional).
- Wrote the Gate 0 protocol for MSI. Not executed; labelled as such.
- **No sequence data downloaded or inspected.** The pre-registration is
  genuinely prior to the data.

### 2026-12-30 — M0: repository opened

- Retrieved the Claude Conjectures catalogue (270 entries) and filtered it for
  fungal and plant–microbe entries.
- Assessed conjectures 92, 157 and 239 in detail. None had `being_tested: true`
  when checked.
- Selected 92 as Tier 1: its evidence already runs through *S. sclerotiorum* and
  *Fusarium graminearum*, and its stated weak point is testable with an isolate
  panel in hand.
- Wrote `PLAN.md` v1.0 and `README.md`.
