# Pre-registration — Conjecture 92

**Conjecture.** *Tandem arrays of one-codon exons may encode a variable segment
in fungal proteins with the HET cell-death domain.*
Source: <https://conjectures.claude.com/c/92> (version 1, published 2026-12-17;
`being_tested: false` when checked 2026-12-30)

**Registered:** 2026-12-30 · **Author:** Hsuan-Fu Wang
**Status:** registered before any sequence data were examined. No data from
PRJNA1120954 or any other input listed below had been downloaded or inspected
at the time of writing. Revisions, if any, are appended as dated sections and
never overwrite this text.

---

## 1. What is being tested, and what is not

The conjecture bundles several claims. This registration tests **one**, and the
choice matters, so it is stated plainly.

| Claim | Tested here? |
|---|---|
| Arrays of one-codon exons lie upstream of HET domains | No — accept as reported |
| Arrays are spliced | No — accept as reported |
| Arrays are translated in frame with HET | Partly (Aim 2, separate registration) |
| **Arrays vary between and within strains because of a dedicated diversification mechanism** | **Yes — this document** |
| Array variation alters self/nonself recognition | No — downstream, only if this one survives |

The conjecture states its own weak point:

> Array variation more likely reflects ordinary repeat instability than a
> dedicated diversification mechanism.

and reports a single comparison against it — in *Macrophomina phaseolina*, the
array changed about as often as an intron-free ankyrin repeat in the same clone.
That control has a structural mismatch: the ankyrin unit is 33 codons, whereas
an array unit is one codon plus a 45–130 nt intron. Tandem-repeat slippage rate
depends strongly on unit length, so a 33-codon unit is not a fair yardstick for
a ~49 nt unit. **The conjecture's central weak point therefore has not yet been
properly tested, and that is the gap this work fills.**

## 2. Hypotheses

- **H0 (null, favoured by parsimony).** One-codon-exon arrays change at the same
  per-unit, per-generation rate as structurally matched tandem repeats in the
  same genomes. Their variation is ordinary repeat instability.
- **H1 (conjecture).** They change faster than matched repeats, by a margin not
  explained by unit length, unit count, inter-unit identity, or detection power.

H0 is the default. H1 requires evidence to displace it.

## 3. Organism and data

Primary dataset: **PRJNA1120954** — raw reads of 48 isolates from seven clones
of *Sclerotinia sclerotiorum*, named by the conjecture as its own input. Clone
structure was established there from 481 single-nucleotide polymorphisms in
short-read contigs; this work rebuilds that structure independently rather
than inheriting it.

Secondary, for cross-species comparison only: **PRJNA953043** (107 isolates of
one *M. phaseolina* clone) with **SRR24284048** (long reads of the parental
array).

Domain model: Pfam-A **PF06985.18** (HET).

*S. sclerotiorum* is the right organism for this test for three reasons: it is
homothallic and largely clonal in the field, so clonal panels exist; the
conjecture's own strain-pair analysis already found array differences in 51 of
70 *Sclerotinia* pairs with identical 2.1 kb downstream flanks; and mycelial
compatibility groups are a long-established, scorable phenotype in this species,
which makes the downstream recognition test realistic rather than hypothetical.

## 4. Gate 0 — feasibility, settled before anything else

The whole design depends on reads that span two consecutive exons **and** the
intron between them. With exons spaced 45–130 nt apart, this needs read lengths
and depth that must be confirmed, not assumed.

**Gate 0 criteria, all required to proceed:**

| # | Criterion | Value | Why this value |
|---|---|---|---|
| G0.1 | Read length | ≥ 150 bp | A 150 bp read spans the median 49 nt unit with ≥ 50 bp anchoring on each side; shorter reads cannot anchor two distinct exons unambiguously |
| G0.2 | Per-locus spanning depth | ≥ 20× in ≥ 40 of 48 isolates | At 20× the probability of missing a true non-parental order present in the culture, at the 3-read detection rule of §6, is below 1% under a binomial model; below this a locus is **excluded, not scored** |
| G0.3 | Array copy number in the reference | resolved | If the HET-upstream array is present in more than one paralogous copy (as in all eight long-read genomes of *Fusarium oxysporum* f. sp. *lactucae*, whose two copies differ by two codons), cross-copy mis-mapping can manufacture apparent changes |
| G0.4 | Matched control loci available | ≥ 30 loci passing §5 | Fewer than 30 leaves the control arm underpowered; see §7 |

If G0.1 or G0.2 fails, the test is not possible on this dataset and that
finding is reported as the result, together with the sequencing specification
that would be required.

## 5. Control loci — definition fixed in advance

Control repeats are drawn from the same genomes and the same isolates, so that
mutational opportunity, culture history, library preparation and depth are
shared with the arrays.

**Matching criteria (all required):**

1. Unit length 45–130 nt — the spacing the conjecture's own strict scan used
   for array exons.
2. At least 8 units — the conjecture's strict scan minimum.
3. Inter-unit identity ≥ 70% over the 50 nt flanking each unit — again the
   conjecture's own strict-scan threshold, reused so that the control is matched
   on the parameter most likely to drive slippage.
4. Guanine-cytosine content within ±5 percentage points of the array's.
5. Not inside a HET-containing gene, and not within 4 kb of a HET domain.

**Two control classes, scored separately:**

- **Class N (neutral-ish).** Intronic or intergenic repeats — no protein-level
  selection. These estimate the raw slippage rate.
- **Class C (coding).** Repeats inside coding sequence of non-HET genes. These
  carry the same purifying-selection burden as the arrays.

Reason for two classes: if arrays exceed Class N, the excess cannot be ascribed
to relaxed selection; if they exceed Class C but not Class N, the result is
about selection, not mechanism. Reporting one class alone would make the finding
uninterpretable.

**Range of validity.** These criteria are calibrated for ascomycete genomes with
arrays of 8–30 units. They are not claimed to hold for arrays outside that range,
and the conjecture reports fully spliced arrays of up to 27 exons, so the range
covers the observed cases.

## 6. Calling a change — rule fixed in advance

Assembly-free, because a tandem array is exactly where an assembler collapses
repeats and where short-read mapping between units is unreliable.

Procedure: exon sequences differ from one another (the strict scan required at
least five distinct exon sequences per array), so the **order** of exons is the
signal. For each locus, extract reads containing an `exon_i – intron – exon_j`
junction, build the observed adjacency multiset per isolate, and compare
isolates within a clone.

**A change is called when both hold:**

- **R1** ≥ 3 independent read pairs support a non-parental adjacency.
  *Reason:* one or two reads are within the range of polymerase and sequencing
  error at a repeat junction; three independent pairs make a chimeric-artifact
  origin unlikely. *Valid where* per-locus spanning depth ≥ 20× (G0.2).
  *Check:* the same rule applied to Class N and Class C controls must not
  produce a systematically different false-positive rate; this is verified by
  applying R1 to simulated reads from the unchanged reference.
- **R2** < 10% of spanning reads at that position support the parental adjacency.
  *Reason:* the conjecture counted a change "only if few or no reads supported
  the parental order"; 10% makes "few" explicit and tolerates residual
  heterokaryosis in a culture. *Valid where* depth ≥ 20×. *Check:* re-score at
  5% and 20% and report whether any conclusion flips; if it does, the conclusion
  is reported as threshold-dependent.

## 7. The decision — the part that matters

Rate of change is expressed per unit, per isolate, corrected for detection power.

```
rate = changes_called / ( units × isolates × P_detect )
```

`P_detect` is estimated **per locus** by simulating reads at that locus's actual
length and depth, introducing known changes, and recovering them with the same
pipeline. Without this term an apparent rate difference between arrays and
controls can be nothing but a difference in detection power, which is the most
likely way this analysis would go wrong.

**Test.** One-sided Poisson rate-ratio test of array rate against each control
class, α = 0.05.

**Minimum rate ratio of interest: 3×.** *Reason:* the conjecture's own control
gave a ratio near 1 ("about as often"). The unit-length mismatch in that control
could plausibly account for a two- to threefold difference on its own, since
slippage rate scales with unit length over this range. A dedicated
diversification mechanism worth the name should produce an excess that survives
proper matching, and 3× is the smallest ratio that a properly matched design can
attribute to mechanism rather than to residual mismatch. *Range of use:* ratios
1–20. *Below 1.5 this design has no power at any realistic isolate count*, which
is itself a reportable limit.

### Expected power — stated before looking

The conjecture reports only **2 array changes across 7 clones (48 isolates)** in
*S. sclerotiorum*. Two events cannot establish a rate ratio. The realistic
outcome is therefore a **bound**, not a point estimate, and this is registered
in advance so that a null result is not later dressed up as a positive one.

**Stage 1 (power).** Compute, from the Gate 0 depths and the observed array
dimensions, the minimum rate ratio detectable at 80% power with 48 isolates, and
the number of clonal isolates required to reach 80% power at a ratio of 3×.

**Stage 2 (test), conditional:**

- If Stage 1 power at 3× is **≥ 80%** → run the test, report the verdict.
- If power is **< 80%** → report an upper bound on the rate ratio and the
  required isolate count. **This is a complete result**, not a failure: it tells
  anyone else attempting this follow-up what it actually costs, and the
  catalogue entry currently does not say.

## 8. What would make me abandon the conjecture

Pre-committed, so that the goalposts cannot move:

- Array rate is **not** above Class N controls at 3× with adequate power →
  the diversification claim fails; variation is ordinary repeat instability.
- Apparent array changes are traced to paralogous copies (G0.3) or to
  low-depth loci → the published variation is an artifact.
- The excess over Class C disappears against Class N → the phenomenon is about
  selection on coding repeats generally, not about one-codon exons.

## 9. Pre-committed alternative explanations

Registered now so they are not invented afterwards to rescue a result:

1. **Paralogue mis-mapping.** Two array-bearing copies in one genome, as in
   *F. oxysporum* f. sp. *lactucae*. Addressed by G0.3.
2. **Heterokaryosis.** A culture carrying two nuclei of differing array length
   would look like a change. Addressed by R2 and by requiring consistency across
   independent cultures where available.
3. **Detection-power asymmetry.** Arrays and controls differ in how easily a
   change is seen. Addressed by the per-locus `P_detect` term.
4. **Culture passage history.** Isolates propagated longer accumulate more
   changes. Recorded per isolate from the BioSample metadata where stated, and
   reported as a covariate; where unstated, this is declared a limitation rather
   than modelled.
5. **Selection on the encoded segment**, not elevated mutation. Addressed by the
   Class N / Class C split.

## 10. Outputs, whichever way it falls

- Array adjacency genotypes per isolate, with read-level support.
- The matched control locus set, with the matching table.
- Per-locus detection power.
- The rate ratio or its bound, with uncertainty carried through to the final
  number.
- `REPORT.md` with the verdict, written with the same care for a null as for a
  positive.

Two verdicts are reported separately and must not be merged:

- **V1** — does the conjecture's reported evidence reproduce?
- **V2** — is the diversification claim supported?

V1 can be yes while V2 is no. That is in fact the most likely outcome, and
saying so now is the point of registering in advance.

---

# Revision 1 — 2026-12-30

**Nothing above this line has been altered.** Rule 1 of `PLAN.md` §2 requires
revisions to be appended as dated sections rather than written over the
original, and this is that section. Where a parameter below supersedes one
above, both remain readable and the change is stated with its reason.

**Still no data analysed.** No sequence data from PRJNA1120954, PRJNA953043 or
my own whole-genome or RNA sequencing had been downloaded or inspected when
this revision was written. The revision rests on the published conjecture
entry, the original registration, and published literature only.

**Exploratory-work clause.** Analysis of this conjecture is also under way in a
separate interactive session on my own machine, running at the same time as
this revision was drafted. Anything that session reads, computes or observes
before this revision is committed is **exploratory** and does not count as a
test of anything registered here. If any of it later bears on a result, it is
reported as exploratory and labelled as such in `REPORT.md`. The pre-registration
keeps its force only if that line is drawn explicitly, so it is drawn here.

---

## R1.1 Order of work — Aim 2's frame test moves ahead of the rate test

The original registration and `PROPOSAL.md` put the matched-repeat rate test
(Aim 1) first and the in-frame splicing test (Aim 2) after it. **That order is
reversed**, for two reasons and with one important caveat.

**Reason 1 — cost.** The rate test needs the 48-isolate read set downloaded,
Gate 0 cleared on read length and depth, control loci discovered, and a
per-locus read simulation built. The frame test needs infection-stage RNA
sequencing that is already on the cluster, and the array loci located in the
reference. One of these can be done this month and the other cannot.

**Reason 2 — what it rules out.** The conjecture's claim is about *a variable
segment in a protein*. If the array is not spliced in frame through to the HET
domain in this organism, the rate test is measuring the slippage of an element
that is not part of a protein. That is still repeat biology, but it is no
longer the conjecture.

**The caveat, which matters and is registered here so it cannot be forgotten:**
a negative frame result is far weaker than a positive one. The conjecture
itself reports a median of only **10% of short reads per gene fully spliced in
frame**, so finding no in-frame transcripts could mean the array is not
translated, or merely that there was not enough depth at the right infection
stage. **The gate is therefore asymmetric**, and the asymmetry is pre-committed:

| Frame-test outcome | Consequence for the rate test |
|---|---|
| In-frame array-to-HET transcripts found above the threshold in R1.2 | Proceed. The conjecture has an object in this organism. |
| Not found, **and** depth sufficient to have seen them at 10% splicing (R1.2) | The protein-level claim fails for *S. sclerotiorum*. Report that; do not run the rate test to support a claim about a protein segment. |
| Not found, **and** depth insufficient | **Nothing is concluded.** Report the depth shortfall and proceed to the rate test anyway, as a test of repeat dynamics rather than of a protein segment. |

Only the middle row stops the work, and only the middle row is evidence against
the conjecture. The third row is the likeliest, and writing it down now prevents
a shortfall in depth from later being presented as a negative result.

## R1.2 Detection threshold for the frame test — fixed in advance

- **Support threshold.** An array locus counts as supported when at least
  **10 independent reads or contigs** carry a spliced array-to-HET junction in
  the HET reading frame. *Reason:* the conjecture's own ribosome-profiling
  evidence rests on 32 footprints in *Fusarium graminearum* and 22 in
  *Neurospora crassa*, so 10 is below its own standard of evidence and does not
  set a bar the conjecture would itself fail. *Range of use:* loci whose total
  transcript depth exceeds the sufficiency threshold below. *Check:* the same
  count is made in all three frames and against shuffled exon orders; the
  in-frame count must exceed both.
- **Depth sufficiency.** Depth is sufficient to have seen in-frame splicing
  when the locus has at least **100 array-overlapping reads**. *Reason:* at the
  conjecture's own median of 10% fully spliced in frame, 100 reads gives an
  expectation of 10, which is the support threshold; so a locus at or above 100
  reads with zero in-frame junctions is genuine evidence of absence, and a
  locus below it is not. *Range of use:* assumes the 10% figure transfers to
  this organism, which is itself uncertain — so loci between 30 and 100 reads
  are reported as indeterminate rather than forced into either category.
  *Check:* recomputed at 5% and 20% splicing; the set of loci called
  indeterminate is reported at each.

## R1.3 Denominator — per locus, not per unit

§7 above expressed the rate per unit per isolate. **Superseded.** The rate is
now per **locus-branch**: one array locus along one independent clonal branch.

*Reason.* Dividing by unit count imposes a rate strictly proportional to the
number of units. The minisatellite literature contradicts this: at the human
CEB1 minisatellite, instability rises steeply and non-linearly with array size,
spanning three orders of magnitude between alleles (Buard *et al.* 1998). A
per-unit denominator would build a false model into the analysis. Since §5
already matches control loci **on** unit count, the two arms carry comparable
unit counts by construction and need no unit correction.

*Range of use.* Valid while array and control unit counts match within a factor
of 1.5 (new criterion, R1.5). *Check.* Results are reported per locus-branch
and, secondarily, per unit-branch; a conclusion that differs between the two is
reported as denominator-dependent rather than settled.

**Branches, not isolates.** Exposure counts independent branches: 48 isolates in
7 clonal lineages give **41** branches, not 48. A change shared by every isolate
of a lineage is one event, not *n* events, and counting isolates would overstate
exposure by 17%.

## R1.4 The power calculation, and what it does to the decision rule

§7 Stage 1 called for a power calculation. It has been done:
`scripts/power_c092_aim1.py`, output committed at `log/power_c092_aim1.txt`.
Method: exact conditional binomial test for the ratio of two Poisson rates,
because at two expected events every normal approximation is wrong. Checks:
realised type I error 0.029–0.038 (conservative, as a discrete test should be,
never above 0.05); exact summation agreed with 200,000 Monte Carlo replicates to
within 0.001.

**The result, and it is not the one the original registration hoped for:**

| Design | Expected array events | Power at 3× | Detectable ratio at 80% |
|---|---|---|---|
| 1 array locus, perfect detection | 2.0 | **0.27** | **> 200×** |
| 1 array locus, detection 0.80 | 1.6 | 0.22 | **unreachable — ceiling 0.78** |
| 3 array loci, perfect detection | 6.0 | 0.57 | 5.6× |
| 5 array loci, perfect detection | 10.0 | 0.75 | **3.3×** |
| 5 array loci, detection 0.80 | 8.0 | 0.66 | 4.2× |
| 10 array loci, perfect detection | 20.0 | 0.93 | 2.3× |

The limitation is a **ceiling**, not a large threshold. With two expected array
events the panel sees fewer than two about 40% of the time, and one event cannot
reject at a one-sided 0.05 against a large control arm. So even against a
thousandfold effect, one array locus at perfect detection reaches only **0.85**
power, and at the guessed detection of 0.80 only **0.78** — below the registered
threshold **against any alternative whatever**.

Enlarging the control arm does not help: power at 3× runs 0.26, 0.27, 0.30, 0.32,
0.32 at 15, 30, 60, 120 and 300 control loci per class. The curve saturates,
because the array arm's two events are the whole limitation.

**Consequence for the decision rule in §7, pre-committed:**

- **Stage 2 is not entered on PRJNA1120954 alone.** Power at 3× is 0.27 at
  best. The registered outcome is therefore the **upper bound and the required
  material**, which §7 already declared a complete result. It is the result.
- **The number that enters the decision rule** is the detectable ratio above,
  reported with the array-locus count and detection probability it assumes.
  No verdict on H1 is issued from this panel.
- **Material for a decisive test at 3×, 80% power** (control arm 30 loci per
  class, two reported changes assumed to fall on one locus): 201 branches, i.e.
  **208 isolates in 7 lineages**, at perfect detection; 251 branches at
  detection 0.80. With 5 array loci: 47 branches (54 isolates).

**The open question that decides the experiment.** The catalogue entry does not
state **how many array loci the two observed changes were distributed over**.
If both fell on one locus and the genome carries several, genotyping the rest
multiplies exposure for the price of a genome scan and brings the detectable
ratio to 3.3× on the existing panel. If the two changes already span every array
locus in the genome, that route is closed — the right-hand columns of
`log/power_c092_aim1.txt` RESULT 1 show the detectable ratio becoming unreachable
at **every** locus count in that case, because more loci then mean a lower
per-locus rate rather than more exposure. This question goes to the catalogue
maintainers, and Gate 0 step 2 settles how many array loci the genome carries.

**3× is retained, on changed grounds.** §7 justified the 3× floor by the
unit-length mismatch in the conjecture's own control. Once control loci are
matched on unit length that justification lapses. The floor now stands on power
alone: nothing below about 3× is reachable with any realistic material. That is
a weaker and more honest basis and is recorded as such.

## R1.5 Control loci — matching criteria revised

§5 is superseded as follows. Reasoning and sources are in
[`design_notes.md`](design_notes.md) §1.

**Matched on** — the three features published as predictors of tandem repeat
variability (Legendre *et al.* 2007):

1. **Unit length** 45–130 nt. *Unchanged.*
2. **Unit count** ≥ 8, **and within a factor of 1.5 of the array's**. *New.*
   The factor is needed because the per-locus denominator (R1.3) assumes
   comparable unit counts; at CEB1 instability spans three orders of magnitude
   across array sizes, so a loose tolerance reintroduces the confound this
   design exists to remove. *Range:* 1.0–2.0. *Check:* if fewer than 30 control
   loci per class survive, the tolerance is loosened in dated steps and the
   final value reported, never relaxed silently.
3. **Purity**, inter-unit identity ≥ 70% over the 50 nt flanking each unit.
   *Unchanged.*
4. **Distinct unit sequences ≥ 5**. *New, and this is the substantive
   correction.* The conjecture's strict scan required at least five distinct
   exon sequences per array, and the assembly-free method depends on exactly
   that: distinguishable units are what make exon *order* readable from reads.
   A control repeat with fewer distinct units is harder to read, so a real
   change in it is less likely to be called — which would depress the control
   rate and **inflate the array-to-control ratio in precisely the direction that
   favours the conjecture.** Matching on this removes a bias that would
   otherwise have manufactured a positive result. *Check:* per-locus detection
   probability is simulated separately for each arm and the two distributions
   must overlap; if control detection is systematically lower, the ratio is not
   reported at all.

**Demoted from matching to recorded:**

5. **Guanine-cytosine content.** Formerly required within ±5 percentage points.
   Base composition is not among the published predictors of repeat
   variability, and spending a matching criterion on it shrinks the eligible
   control set for no gain — and a smaller control set costs power directly.
   Now **recorded and reported** for every locus. *Check:* if the two arms
   differ by more than 10 percentage points on average, composition enters the
   model as a covariate and that is reported.

**Recorded for every control locus** (new): distance to the nearest HET domain,
whether coding or non-coding, chromosome and position, distance to the nearest
telomere and centromere, local recombination estimate where available, and
replication-strand context where available. Locus context is recorded rather
than matched, because matching on everything leaves no control set.

**Unchanged:** the exclusion of repeats inside HET-containing genes or within
4 kb of a HET domain; the Class N / Class C split.

**Changed:** **≥ 30 loci per class**, not 30 in total. §5 asked for "≥ 30
control loci" split across two separately scored classes, which read literally
gives 15 per class and leaves each test carrying only 15 loci of control
exposure. Control loci are the cheap arm — found by scanning a reference genome
that is already sequenced — so there is no reason to economise on them.

## R1.6 Short-read genotyping — what it can and cannot settle

Assessment in [`design_notes.md`](design_notes.md) §2. The registered
consequences:

- **The exon count of an array cannot be read from short reads, at any depth.**
  An array of 8–27 units at a median 49 nt is 392–1323 nt long. No 150 bp read
  and no ~300 bp fragment spans it with both flanks, and repeats longer than the
  fragment are systematically **underestimated** (Halman *et al.* 2024). The
  design is therefore restricted to **adjacency** — whether the *order* of
  distinguishable exons has changed — and every statement about array length
  from short reads is reported as a lower bound. This was implicit in §6; it is
  now explicit, because the conjecture's own claim is about counts.
- **G0.1 is amended.** Read length ≥ 150 bp remains the criterion, but it is
  recorded as sufficient *for adjacency only*, never for counting.
- **The bias that mattered is now controlled** by matching criterion 4 above.
  Array and control repeats share a unit-length range by criterion 1, so
  spanning geometry is comparable; the residual asymmetry was in
  distinguishability, and it ran in the conjecture's favour.
- **What long reads would settle, and the specification.** PacBio HiFi or
  Oxford Nanopore reads spanning the whole array plus ≥ 1 kb of each flank give
  the exon count directly. At 1.3 kb maximum array length a 15 kb read is ample.
  Requirement: ≥ 20 spanning reads per locus per isolate. **Registered
  prediction:** if short-read adjacency and long-read counts are both obtained
  for any isolate, they will agree on *whether* a change occurred and disagree
  on *how many units* changed, with short reads biased low. This is a testable
  statement about the method, and it is registered so it cannot be claimed
  afterwards.

## R1.7 Single-sclerotium ascospore families — a cleaner internal control

Design and bench protocol in [`design_notes.md`](design_notes.md) §3; added to
the pre-registration because it changes what is being measured.

Ascospore progeny raised from a **single sclerotium** share a generation count
by construction. Arrays and control repeats in those progeny have passed through
the same meiosis and the same number of mitotic divisions, so **culture passage
history**, pre-committed alternative explanation 4 in §9, stops being a
limitation to declare and becomes a variable held fixed by the design.

Two rates are in play and they are **not the same quantity**: the clonal-panel
rate is mitotic; the ascospore rate adds one meiosis. At human minisatellites
the germline rate exceeds the somatic rate by orders of magnitude, so the
ascospore panel is expected to yield more events per branch. **The ratio stays
interpretable because both arms pass through the same meiosis** — which is the
whole reason the design is worth running. The multiplier is a guess and is
reported as a span, never a point; it is **estimated from the control loci in
the same progeny**, which is a further reason the control arm is carried here.

**Progeny required** for 80% power at 3×, detection 0.80, by the same
locus-branch arithmetic: 251 at a multiplier of 1 with one array locus, falling
to 58 with five array loci, 20 at a multiplier of 3, and 6 at a multiplier of 10.
Single-ascospore isolation of **50–200 progeny is ordinary bench work in this
species**, so this design is reachable where 208 field-collected clonal isolates
are not. This is the practical route to a decisive test and it supersedes
"collect more isolates" as the recommended next step.

**Registered limitation:** *S. sclerotiorum* is homothallic, so ascospore
progeny of one sclerotium are near-isogenic and the design measures array change
against a background of very little other variation. That is a strength for the
rate comparison and a weakness for anything else; it is not used to make claims
about population-level diversity.

## R1.8 What would make me abandon the conjecture — unchanged, plus one

§8 stands as written. One addition:

- **The array is not spliced in frame to HET in *S. sclerotiorum*, at loci with
  depth sufficient to have seen it** (R1.2 middle row) → the protein-level claim
  fails for this organism, whatever the rate test would have shown. The arrays
  may still be real and variable, but they are not a variable protein segment
  here, and the conjecture's own framing does not survive.

## R1.9 Summary of parameter changes

Every fixed number, with its value, reason, range of validity and check, is in
[`parameters.json`](parameters.json), which is the single source of truth. Where
that file and any script or document disagree, that file is correct.

| Parameter | Was | Now | Why |
|---|---|---|---|
| Rate denominator | per unit per isolate | per locus-branch | per-unit imposes a linear model the literature contradicts |
| Exposure count | 48 isolates | 41 branches | a lineage-wide change is one event |
| Control loci | ≥ 30 total | ≥ 30 **per class** | classes are scored separately; controls are the cheap arm |
| Unit count | ≥ 8 | ≥ 8 **and within 1.5× of the array** | per-locus denominator needs comparable counts |
| Distinct unit sequences | not specified | **≥ 5, matched** | removes a bias that favoured the conjecture |
| Guanine-cytosine content | matched ±5 points | **recorded, not matched** | not a published predictor; costs power |
| Work order | Aim 1 then Aim 2 | **Aim 2 frame test first**, asymmetric gate | cheapest, and decides whether the claim has an object |
| 3× floor | justified by unit-length mismatch | retained, justified by **power** | matching removed the original reason |
| Frame support | not specified | **≥ 10 in-frame junctions**, sufficiency at **100 reads** | fixes what counts as absence of evidence |
