# Design notes — Conjecture 92

Supporting reasoning for the parameter changes registered in
[`hypothesis.md`](hypothesis.md) Revision 1. The thresholds themselves live in
the pre-registration and in [`parameters.json`](parameters.json); this document
holds the argument and the sources behind them, so that the registration stays
readable and a reader can check the reasoning separately from the numbers.

Written 2026-12-30, **before any sequence data were analysed.**

Three sections:

1. Why control repeats are matched on unit length, unit count and purity
2. What short-read sequencing can and cannot settle about these arrays
3. Single-sclerotium ascospore families as an internal control

---

## 1. Matching the control repeats

### 1.1 The problem this has to solve

Conjecture 92 names its own weak point: array variation may be ordinary repeat
instability rather than a dedicated diversification mechanism. Its one test
against that is a comparison in *Macrophomina phaseolina*, where the array
changed about as often as an intron-free ankyrin repeat in the same clone.

That comparison cannot settle the question, for a reason of structure rather
than of statistics. The ankyrin unit is 33 codons, around 99 nt of coding
sequence. An array unit is one codon plus an intron of 45–130 nt, median about
49 nt. These are different kinds of object, and the rate at which a tandem
repeat slips is not a constant across them.

So the whole value of Aim 1 rests on whether the control repeats are matched on
the right variables. Matching on the wrong ones produces a number that looks
like a rate ratio and is not one.

### 1.2 What actually predicts repeat variability

There is a published answer. Legendre, Pochet, Pak and Verstrepen built a model
(SERV) to predict the variability of a tandem repeat from its sequence alone,
and validated it against a large set of artificial repeats placed in the
*Saccharomyces cerevisiae* `URA3` gene. The model uses **three** features:

1. the **number of repeat units** in the array,
2. the **unit length**,
3. the **purity** — how similar the units are to one another.

Base composition is not among them.

The direction of the first two is documented experimentally at the human CEB1
minisatellite. Buard, Bourdet, Yardley, Dubrova and Jeffreys measured mutation
rates across CEB1 alleles in sperm and found that rates varied by about **three
orders of magnitude** between alleles, and that instability "increases steadily
with the size of the tandem array". They also found that intra-allelic
duplication events **cluster within homogeneous segments** of an allele — which
is the purity term, observed directly.

Two consequences follow for this design.

**First, match on those three and not on base composition.** The original §5 of
the pre-registration required guanine-cytosine content within ±5 percentage
points. That criterion costs something real: every additional matching
constraint shrinks the eligible control set, and a smaller control set costs
power directly — `log/power_c092_aim1.txt` RESULT 2 shows power falling from
0.30 to 0.26 as control loci per class drop from 60 to 15. Spending that on a
variable with no published predictive role is a bad trade. Composition is now
recorded for every locus and reported, and enters the model as a covariate only
if the two arms turn out to differ grossly.

**Second, the per-unit denominator has to go.** If instability rises
non-linearly with array size across three orders of magnitude, then dividing a
change count by the number of units does not standardise anything — it imposes a
model that the measurements contradict. Since the control loci are matched *on*
unit count, the two arms carry comparable unit counts by construction and the
per-locus rate needs no unit correction at all. Hence the locus-branch
denominator registered in R1.3, with the unit-count match tightened to a factor
of 1.5 so that the assumption behind it actually holds.

### 1.3 The criterion the original registration was missing

Matching on length, count and purity is necessary and still not sufficient,
because of how this particular design reads a change.

The method is assembly-free. It does not count units; it reads the **order** of
units, by extracting reads that carry an `exon_i – intron – exon_j` junction and
comparing the adjacency multiset between isolates of a lineage. That works only
where the units are distinguishable from one another. The conjecture's own
strict scan required **at least five distinct exon sequences** per array, so the
arrays are distinguishable by selection.

The control repeats, as originally defined, were not. A repeat passing
"inter-unit identity ≥ 70%" could have far fewer distinct unit sequences than an
array — identity of 70% is a floor, and a repeat sitting near 100% identity
passes it comfortably while being nearly unreadable by adjacency.

**The direction of that error is the problem.** A less distinguishable control
repeat yields fewer called changes, not because it changes less often but
because changes in it are harder to see. That depresses the control rate, which
**inflates the array-to-control ratio — in exactly the direction that favours
the conjecture.** A design meant to test the conjecture's weak point would
instead have manufactured support for it, and the artefact would have been
invisible in the output.

Hence matching criterion 4 in R1.5: **at least five distinct unit sequences,
matched to the array's.** The check that goes with it matters as much as the
criterion: per-locus detection probability is simulated separately for each arm,
the two distributions must overlap, and if control detection is systematically
lower the rate ratio is not reported at all.

This is the single change in Revision 1 that would most likely have changed the
answer.

### 1.4 What is recorded rather than matched

Matching on everything leaves no control set. These are recorded for each
control locus and reported with the matching table: distance to the nearest HET
domain; coding or non-coding; chromosome and position; distance to the nearest
telomere and centromere; local recombination estimate where available;
replication-strand context where available.

Recording them costs nothing and lets a reader check for a confound that the
matching did not cover. It also leaves the option of a post-hoc covariate model
without pretending in advance that one was planned.

### Sources for §1

- Legendre M, Pochet N, Pak T, Verstrepen KJ (2007) Sequence-based estimation
  of minisatellite and microsatellite repeat variability. *Genome Research*
  17:1787–1796. <https://genome.cshlp.org/content/17/12/1787>
- Buard J, Bourdet A, Yardley J, Dubrova Y, Jeffreys AJ (1998) Influences of
  array size and homogeneity on minisatellite mutation. *EMBO Journal*
  17:3495–3502. <https://pmc.ncbi.nlm.nih.gov/articles/PMC1170686>

---

## 2. Short-read genotyping of these arrays

### 2.1 The question

Can a short read span the whole array plus both flanks? Because the array unit
and the control repeat unit differ in length in the general case, genotyping
error can differ between the two arms, and that error would contaminate the very
rate ratio Aim 1 rests on.

### 2.2 The arithmetic, which settles it

The conjecture reports arrays of at least 8 units, with fully spliced
transcripts seen for arrays of up to 27 exons, and exon spacing of 45–130 nt
with a median near 49 nt.

| Array size | Approximate genomic length |
|---|---|
| 8 units | ~390 nt |
| 15 units | ~740 nt |
| 27 units | ~1 320 nt |

Add the ≥ 50 bp anchor needed on each flank and the shortest case needs about
490 nt in one read.

**No Illumina read spans that.** A 150 bp read does not, a 250 bp read does not,
and the ~300 bp insert of a standard paired-end library does not either. Halman,
Lonsdale and Oshlack, reviewing tandem repeat analysis from short reads, note
that standard analysis is limited to the fragment length — "typically up to
∼300 bp" — and that repeats longer than the fragment are **systematically
underestimated**; in their worked example a pathogenic allele of 30 or more
repeats was called at 16. They also note that in-repeat reads, made up entirely
of repeat units, can align to the wrong locus and cause overestimation in the
other direction.

**Conclusion: the exon count of one of these arrays cannot be read from short
reads at any depth.** Not a limitation of depth, of aligner or of pipeline — the
information is not in the data.

### 2.3 What follows for the design

This does not sink Aim 1, because Aim 1 was already assembly-free and reads
*order*, not count. A 150 bp read carrying one `exon_i – intron – exon_j`
junction with 50 bp of anchor is enough to say that two particular units are
adjacent, and a change in the adjacency multiset is enough to say the array
changed. That is a statement about *whether*, not *how many*.

Three things are registered as a result (R1.6):

- Every statement about array **length** from short reads is a **lower bound**,
  and is reported as one. The conjecture's claim is partly about counts — one
  change "losing about eight codons" — and that figure cannot be reproduced from
  short reads, only corroborated as "a change occurred".
- Gate 0 criterion G0.1 (read length ≥ 150 bp) is sufficient **for adjacency
  only**. The original registration did not say so, and the omission could have
  supported a stronger claim than the data allow.
- The asymmetry between arms is controlled, not by read length — criterion 1
  already matches that — but by distinguishability, criterion 4 of R1.5. That
  was the live bias and §1.3 above sets out why.

### 2.4 What long reads would settle, and the specification

PacBio HiFi or Oxford Nanopore reads spanning the whole array plus ≥ 1 kb of
each flank give the exon count directly, with no inference. At a maximum array
length near 1.3 kb, a 15 kb read is ample, and unit length of ~49 nt is far
above the homopolymer scale where long-read base accuracy is weakest.

Specification, if long reads are sought: **≥ 20 spanning reads per locus per
isolate**, which at the 3-read calling rule puts the probability of missing a
real variant below 1%. This need not be done for all 48 isolates — a dozen
isolates spanning the observed adjacency changes would calibrate the short-read
inference for the rest.

**Registered prediction, so it cannot be claimed afterwards:** where both
short-read adjacency and long-read counts are obtained for the same isolate,
they will agree on *whether* a change occurred and disagree on *how many* units
changed, with the short-read estimate biased low. This is a testable statement
about the method itself, and it is worth reporting whichever way it falls.

### Sources for §2

- Halman A, Lonsdale A, Oshlack A (2024) Analysis of Tandem Repeats in
  Short-Read Sequencing Data: From Genotyping Known Pathogenic Repeats to
  Discovering Novel Expansions. *Current Protocols*, doi:10.1002/cpz1.70010.
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC11602959/>

---

## 3. Single-sclerotium ascospore families

### 3.1 What problem this solves

Pre-committed alternative explanation 4 in `hypothesis.md` §9 is culture passage
history: isolates propagated longer accumulate more changes. For public panels
this can only be declared as a limitation, because the BioSample metadata rarely
states passage history.

A design can remove it instead of declaring it. *Sclerotinia sclerotiorum* is
homothallic: a sclerotium, given the right conditioning, produces apothecia that
release ascospores, and those ascospores are the products of meiosis in a single
individual. Progeny raised from **one sclerotium** therefore share a generation
count by construction — one meiosis, plus the mitotic divisions needed to raise
a colony from a single spore.

The arrays and the control repeats in those progeny have passed through **the
same** meiosis and the same number of divisions. Passage history stops being a
covariate to apologise for and becomes a variable the design holds fixed. The
comparison of interest — array rate against matched control rate — is then made
within a single genetic background, with a single shared history.

### 3.2 The rate being measured is not the same rate

This has to be stated plainly, because it is easy to slide over.

- The clonal-panel rate is **mitotic**: changes accumulating during vegetative
  growth and culture.
- The ascospore-family rate adds **one meiosis**, during which unequal crossing
  over between misaligned units is available as a mechanism that mitotic growth
  largely lacks.

At human minisatellites the germline rate exceeds the somatic rate by orders of
magnitude, and the CEB1 work above measured mutation in sperm for exactly that
reason. So the ascospore family is expected to yield **more events per branch**
than a clonal panel of the same size — which is what makes it affordable — but
the number it produces is a per-meiosis rate, not a per-mitotic-generation rate,
and the two must never be pooled or compared directly.

**The rate ratio survives this.** Arrays and control repeats in the same progeny
pass through the same meiosis, so whatever the meiotic multiplier is, it applies
to both arms and cancels in the ratio. That is precisely why this is a good
internal control rather than merely a cheaper panel. The multiplier itself is
**measured, not assumed** — estimated from the control loci in the same progeny
— which is a further reason the control arm is carried through this design.

### 3.3 How many progeny

By the same locus-branch arithmetic as the clonal panel, with each progeny
isolate as one branch (`log/power_c092_aim1.txt` RESULT 4), for 80% power at a
rate ratio of 3 and detection 0.80:

| Meiotic multiplier (guess) | 1 array locus | 3 array loci | 5 array loci |
|---|---|---|---|
| 1× | 251 | 90 | 58 |
| 3× | 84 | 30 | 20 |
| 10× | 26 | 9 | 6 |
| 30× | 9 | 3 | 2 |

The multiplier is a guess and is reported as a span rather than a point.

The number that matters: isolating and culturing **50–200 single ascospores** is
ordinary bench work in this species. Collecting **208 field isolates in 7 clonal
lineages**, which is what the public-panel route requires, is not. The ascospore
family is the practical route to a decisive test, and it supersedes "collect
more isolates" as the recommended next step.

### 3.4 Bench outline

Steps, at the level needed to cost the work. Figures marked as needing
confirmation are not treated as settled.

1. **Source sclerotia.** Harvest sclerotia from a single isolate of the typed
   panel, grown on a defined medium. One sclerotium founds one family; raise
   three or four families from different isolates so that a result is not a
   property of one genotype.
2. **Condition for carpogenic germination.** Cold conditioning followed by
   incubation at moderate temperature under near-ultraviolet light on moist
   sand. *Temperature and duration to be taken from a current protocol before
   the work is scheduled — they vary with isolate origin and are not assumed
   here.*
3. **Collect ascospores.** Discharge onto water agar from apothecia of **one**
   sclerotium, kept separate per sclerotium throughout.
4. **Single-spore isolation.** Pick germinating ascospores individually under a
   dissecting microscope to separate plates. Target 100 per family, allowing for
   loss, to land inside the table above at a multiplier of 1–3 with 5 array loci.
5. **Minimal passage.** Each progeny goes to DNA extraction after the fewest
   transfers that yield enough mycelium, and the transfer count is **recorded
   per isolate**. The design controls passage history; recording it is what
   demonstrates the control held.
6. **Parental reference.** Sequence the founding isolate deeply, and from the
   same mycelium that produced the sclerotium, so the parental array state is
   known rather than inferred from the progeny.
7. **Genotype arrays and controls together,** in the same libraries, same run,
   same pipeline. Shared library preparation is part of why this design is
   cleaner than cross-panel comparison, and it is lost if the arms are
   sequenced separately.

### 3.5 Registered limitations

- **Homothallism.** Ascospore progeny of one sclerotium are near-isogenic, so
  the design measures array change against very little other variation. That is
  a strength for the rate comparison and a weakness for any claim about
  population-level diversity; no such claim is made from it.
- **One meiosis.** The design cannot separate meiotic unequal crossing over from
  mitotic slippage. Doing so needs a vegetative-passage arm beside the ascospore
  arm, which is a further experiment and is not promised here.
- **Mating-type locus behaviour.** The *S. sclerotiorum* mating-type locus
  contains a 3.6-kb region reported to invert in every meiotic generation,
  flanked by 250-bp inverted repeats that the authors suggest may mediate the
  inversion, with the two forms segregating 1:1 in progeny of either parent
  (Chitrampalam *et al.* 2013). So this organism's meiosis involves programmed,
  repeat-flanked rearrangement at at least one locus, and an ascospore family is
  a population in which that machinery has just operated. Whether it bears on
  repeat behaviour elsewhere in the genome is unknown and is not assumed either
  way; it is noted because a reader will ask, and because it is a reason to
  measure the meiotic multiplier rather than assume it.
- **Apothecium production is the practical risk.** Carpogenic germination is
  reliably achieved but not guaranteed for a given isolate, and an isolate that
  will not produce apothecia cannot found a family. Raising several families in
  parallel is the mitigation.

### Sources for §3

- Buard *et al.* 1998, as above, for the germline-versus-somatic rate contrast
  at minisatellites.
- Chitrampalam P, Inderbitzin P, Maruthachalam K, Wu B-M, Subbarao KV (2013)
  The *Sclerotinia sclerotiorum* mating type locus (MAT) contains a 3.6-kb
  region that is inverted in every meiotic generation. *PLoS ONE* 8(2):e56895.
  <https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0056895>

---

## 4. Exposure, once the panel turns out to be larger than registered — 2026-12-30

Added at Gate 0. Revision 2 §R2.4 records that the deposit publication describes
181 newly sequenced strains in PRJNA1120954, inside a 215-strain set with 120
clonal lineages, against the registered 48 isolates in 7 lineages. **Two ways of
using that figure are wrong, and one of them is the kind of mistake a later
session makes while tidying up.** Both are written out here because the
arithmetic is easy to get backwards and the error is invisible in the output.

### 4.1 The rate's denominator must stay tied to the panel the changes came from

The conjecture reports **2 array changes**. Those were seen in its 48-isolate,
7-lineage subset, which is **41 branches**. The per-branch rate is therefore

    rate = 2 changes / (41 branches x 1 locus)  =  0.0488 per locus-branch

A larger panel does **not** come with more observed changes. It supplies more
**exposure at that estimated rate**. So a projection onto 95 branches is

    expected changes = 0.0488 x 95 x detection  ~=  4.5

and that is what `power_c092_gate0_update.py` RESULT 2 computes: the calibration
stays at 41 branches, and only the exposure the test is evaluated over grows.
`array_rate_per_locus_branch` keeps `branches=OBSERVED_BRANCHES` by default while
`power_for` takes the test's branch count as an argument, which is why the two
can differ without anything being mixed.

**The trap, stated plainly for whoever edits this next.** If a later session
"updates" `OBSERVED_BRANCHES` from 41 to 95 while leaving
`OBSERVED_ARRAY_CHANGES` at 2, it silently halves the estimated rate:

    2 / 95  =  0.021 per locus-branch, against 0.0488

and every power figure falls with it. **Numerator and denominator have to come
from the same panel.** `OBSERVED_BRANCHES` belongs to the panel in which the two
changes were observed and is not the panel the test will run on. If the two
changes turn out to have been found across a different subset than 48/7, that
changes the numerator's panel and both numbers move together.

The reverse error is just as available: carrying 95 branches *and* claiming the
2 changes as if they had been found in all of them would overstate exposure for
the observed events. Neither is a judgement call; one of them is simply true.

### 4.2 Singleton lineages contribute nothing, so the headline count is not the exposure

A change is called by comparing isolates **within** a clonal lineage, so a
lineage with one member supports no comparison at all. The exposure is the number
of isolates **beyond one per lineage**:

    branches = isolates - lineages  =  215 - 120  =  95

This already excludes every singleton, whatever the size distribution: 120
singletons would give 95 branches only if the other lineages held 95 extra
members between them. So **the 215 is not the exposure and must never be used as
one** — nor is the 181, which is the count of runs deposited in this project and
says nothing about clone structure by itself.

Two consequences for Gate 0 step 1:

- The run table report should give **the number of lineages with two or more
  members and the resulting branch count**, not the headline strain count. The
  branch count is what every power figure consumes.
- That count is sensitive to where the clone-calling threshold is drawn. The
  publication's 120 lineages came from a dendrogram cutoff chosen in that study,
  and `hypothesis.md` §3 requires the clone structure to be **rebuilt
  independently** rather than inherited. A different cutoff moves the branch count
  a long way, so the rebuilt figure is reported with the cutoff that produced it.

### 4.3 What is actually verified about the 181, and what is not

The publication's statements have now been read twice from the source and are not
a transcription error on this side. That is **two readings of one source, not two
independent sources**. What remains unread is the **run table itself**: whether
the deposited project really holds 181 runs of ordinary whole-genome sequencing,
and whether any of them are bisulfite runs, which cannot be used for adjacency.
Both the National Center for Biotechnology Information and the European
Nucleotide Archive were unreachable from the environment this was drafted in, so
the figure stands as a published statement and Gate 0 step 1 is what turns it
into a count.
