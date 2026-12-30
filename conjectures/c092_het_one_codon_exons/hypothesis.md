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
