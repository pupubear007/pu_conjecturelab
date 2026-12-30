# Research Proposal

## Do one-codon-exon arrays generate self/nonself diversity in *Sclerotinia sclerotiorum*?

A test of Claude Conjecture 92, and of what follows if it holds

Hsuan-Fu Wang (王宣富) · Plant Pathology, University of Minnesota
Proposal version 1.0 · 2026-12-30
Pre-registration for Aim 1: [`conjectures/c092_het_one_codon_exons/hypothesis.md`](conjectures/c092_het_one_codon_exons/hypothesis.md)

---

> **Note added 2026-12-30, after the Stage 1 power analysis. The text below is
> unchanged; read it with these four corrections.**
>
> 1. **Order of work.** Aim 2's in-frame splicing test now runs **before** Aim 1,
>    as the cheapest gate on whether the conjecture's protein-level claim has an
>    object in this organism. The gate is asymmetric: only a negative with
>    sufficient transcript depth is evidence against.
>    ([`hypothesis.md`](conjectures/c092_het_one_codon_exons/hypothesis.md) R1.1.)
> 2. **What Aim 1 can deliver.** The power calculation is done
>    ([`log/power_c092_aim1.txt`](conjectures/c092_het_one_codon_exons/log/power_c092_aim1.txt)).
>    On PRJNA1120954 alone the power ceiling is 0.78–0.85 **against any
>    alternative whatever**, so "Stage 2 runs the test only if power at 3×
>    reaches 80%" resolves to **not entered**: the deliverable on that panel is an
>    upper bound plus the material a decisive test needs. A verdict requires more
>    array loci, or a single-sclerotium ascospore family of 20–58 progeny — which
>    is now the recommended route, against 208 field isolates otherwise.
> 3. **Control matching.** Matched on unit length, unit count (within a factor of
>    1.5) and purity — the three published predictors — plus **≥ 5 distinct unit
>    sequences**. Guanine-cytosine content is **recorded, not matched**. Thirty
>    loci **per class**, not thirty in total. (R1.5.)
> 4. **Array length from short reads.** Not obtainable at any depth; the method
>    reads exon *adjacency*, and every length statement from short reads is a
>    lower bound. (R1.6.)
>
> Aim numbering here is the original. The mapping to the manuscript's numbering
> and to the 92-A–92-E labels is in
> [`MANUSCRIPT.md`](conjectures/c092_het_one_codon_exons/MANUSCRIPT.md) §2.

---

## Abstract

Filamentous fungi decide whether to fuse with a neighbour, and so whether to
share cytoplasm and viruses, through heterokaryon incompatibility (HET) proteins.
Claude Conjecture 92 proposes that some fungal HET genes carry, upstream of the
HET domain, tandem arrays in which each repeat unit is one intron plus an exon
just one codon long — so that gaining or losing a unit adds or removes a single
amino acid while preserving the reading frame. The conjecture's evidence runs
directly through *Sclerotinia sclerotiorum*: arrays differed in 51 of 70 strain
pairs with identical downstream flanks, and changed twice within seven clonal
lineages.

The conjecture also names its own weak point — array variation may be nothing
more than ordinary repeat instability — and tests it with a single, poorly
matched control. This proposal closes that gap, and then asks the question the
conjecture leaves open: if these arrays do vary, does that variation change
which strains the fungus rejects as foreign?

Three aims. Aim 1 asks whether the arrays change faster than structurally
matched repeats in the same genomes. Aim 2 asks whether the spliced array is
in frame with HET in planta. Aim 3 asks whether array length tracks, and then
whether it causes, mycelial compatibility. Aims 1 and 2 use public data and
data already in hand; Aim 3 begins with a correlative test on an existing
isolate panel before any strain construction.

---

## 1. Background

### 1.1 Why self/nonself recognition in this fungus matters

*S. sclerotiorum* causes white mould on soybean, oilseed rape, sunflower and
several hundred other hosts. It is homothallic and largely clonal in the field.
Mycelial compatibility grouping — whether two isolates fuse or form a rejection
barrier on a plate — has been the standard population marker in this species for
decades, and it does more than mark populations: an incompatibility barrier
restricts the movement of cytoplasm, and with it the spread of the mycoviruses
that can reduce the fungus's aggressiveness. What sets the boundary therefore
bears on both population biology and biological control.

### 1.2 What the conjecture proposes

Genes carrying the HET domain (Pfam PF06985) are common in filamentous
ascomycetes, and some are known to diversify by reshuffling long protein-coding
repeats — in *Podospora anserina*, spontaneous changes in recognition
specificity mostly rearrange WD40 repeats. Conjecture 92 proposes a second,
much finer mode: arrays in which each repeat is an intron plus a single codon.

Its supporting evidence, as published:

- Genome scans across roughly 1,400 fungal genera find such arrays upstream of
  HET far more often than in random windows — 40% of arrays versus 0.8% of
  windows in ascomycetes outside the truffle class Pezizomycetes.
- Nearly all array-bearing ascomycete HET genes (152 of 173) fall in one
  subfamily, so the cases share descent and are not independent observations.
- Public RNA sequencing shows the arrays are spliced in 26 to 36 genera, and
  some transcripts continue into HET in frame.
- Ribosome footprints cross array splice junctions in *Fusarium graminearum*
  (32 footprints) and *Neurospora crassa* (22), matching none of 20 shuffled
  codon orders.
- Arrays differ between strains and change within clonal lineages, including in
  *S. sclerotiorum*.

### 1.3 The gap

The conjecture states:

> Array variation more likely reflects ordinary repeat instability than a
> dedicated diversification mechanism. Such a mechanism should make arrays
> change faster than other repeats, but the *Macrophomina* array changed about
> as often as an intron-free ankyrin repeat in the same clone. This single
> comparison does not rule out a dedicated mechanism.

That control is mismatched in the one parameter that most strongly governs
tandem-repeat slippage: unit length. The ankyrin unit is 33 codons; an array
unit is one codon plus a 45–130 nt intron, median 49 nt. Rates are not
comparable across a difference of that size, and the comparison rests on one
locus in one species.

**So the conjecture's central claim is neither supported nor refuted at
present.** Aim 1 is designed to settle it, in whichever direction.

A second gap is honest to name: the conjecture's own data give only **two array
changes across 48 *S. sclerotiorum* isolates**. Two events cannot establish a
rate. Part of the contribution here is to determine what a decisive test would
actually cost — a question the catalogue entry does not address and which any
other group attempting this follow-up will hit immediately.

---

## 2. Aim 1 — Do the arrays change faster than matched repeats?

*Pre-registered in full before any data were examined; the decision rule,
thresholds and abandonment criteria are fixed in the linked document and are
summarised here.*

### Approach

Primary data are the raw reads of 48 isolates from seven *S. sclerotiorum*
clones (PRJNA1120954), the conjecture's own input. Clone structure is rebuilt
independently rather than inherited.

**Assembly-free genotyping.** A tandem array is precisely where an assembler
collapses repeats and where reads from one unit mis-map to another. Because the
array's exons differ in sequence, the informative signal is their *order*. For
each locus, reads carrying an `exon_i – intron – exon_j` junction are extracted,
an adjacency multiset is built per isolate, and isolates within a clone are
compared. A change is called on ≥ 3 independent supporting read pairs with
< 10% residual support for the parental adjacency.

**The matched control, which is the actual novelty.** Control repeats are drawn
from the same genomes and the same isolates — sharing culture history, library
preparation and depth — and matched on unit length (45–130 nt), unit count
(≥ 8), inter-unit identity (≥ 70%) and guanine-cytosine content (± 5 percentage
points). Thirty or more loci, not one. They are split into two classes scored
separately: **Class N**, intronic or intergenic, estimating raw slippage; and
**Class C**, coding sequence of non-HET genes, carrying comparable purifying
selection. The split is what makes the result interpretable — an excess over
Class C but not Class N would be a story about selection, not mechanism.

**Detection power, carried explicitly.** Rate is computed per unit per isolate
and divided by a per-locus detection probability estimated by simulating reads
at each locus's real length and depth and recovering known implanted changes.
Omitting this term is the most likely way this analysis would produce a
spurious difference, since arrays and control repeats do not present equally to
a sequencer.

### Decision

One-sided Poisson rate-ratio test, α = 0.05, minimum ratio of interest 3× —
chosen because the published control gave a ratio near 1 and because the
unit-length mismatch there could itself account for a two- to threefold
difference. Stage 1 computes achievable power; Stage 2 runs the test only if
power at 3× reaches 80%, and otherwise reports an upper bound on the ratio plus
the clonal isolate count a decisive test would need.

### Outcomes, both publishable

- **Arrays exceed Class N at ≥ 3×** → the diversification claim is supported,
  and Aims 2 and 3 are justified.
- **No excess, with adequate power** → the claim fails; array variation is
  ordinary repeat instability, and the catalogue entry should say so.
- **Insufficient power** → a quantified bound and a specification for what would
  settle it.

Three deliverables, three directions, none of them an empty result.

---

## 3. Aim 2 — Is the array translated in frame with HET during infection?

### Rationale

The conjecture is careful here: splicing is often incomplete — a median of only
10% of short reads per gene were fully spliced in frame — and it states that
whether arrays are translated as part of HET proteins is a separate question
that spliced RNA alone does not answer. Its ribosome-profiling evidence comes
from two short arrays, and it notes an inconclusive *N. crassa* test in which
only one footprint was positioned to decode a one-codon exon against about 18
expected.

If the array is spliced but not translated in frame with HET, the protein-level
story collapses whatever Aim 1 finds. This aim is therefore a gate on Aim 3,
not an ornament.

### Approach

1. Identify the array-bearing HET genes in *S. sclerotiorum* by profile search
   against PF06985.18, with the array detected by the same criteria as Aim 1.
2. Quantify, in infection-stage RNA sequencing already in hand, the fraction of
   transcripts fully spliced and in frame through to HET. Short reads are
   insufficient on their own for arrays of this length, so this is reported as a
   lower bound and interpreted as such.
3. Assemble long contigs spanning array-to-HET and score frame in all three
   frames, with shuffled-exon-order controls.
4. Test whether the spliced fraction shifts between infection stages. A change
   in splicing efficiency during host colonisation would be a new observation,
   neither claimed nor excluded by the conjecture.
5. Predict structures of the encoded protein with arrays of differing exon count
   (AlphaFold 3, already running on the Minnesota Supercomputing Institute
   cluster), asking whether added or removed residues sit on an exposed surface
   or are buried. **A buried position would argue against a role in recognition
   and would weaken Aim 3 before any strain is made** — which is the point of
   doing this prediction early and cheaply.

### Honest limitation

Ribosome profiling of *S. sclerotiorum* during infection is not available and is
outside the scope proposed here. Aim 2 can show that an in-frame, array-spanning
transcript exists and is abundant; it cannot by itself prove translation. This
is stated as a boundary of the claim rather than argued around.

---

## 4. Aim 3 — Does array length set compatibility?

The conjecture's own follow-up question:

> Can gaining or losing one-codon exons change which strains a fungus rejects as
> foreign? … changes like those seen within *Sclerotinia* clones could create
> new compatibility types without sex.

*S. sclerotiorum* is an unusually good system for this, because mycelial
compatibility grouping is already a routine, scorable plate phenotype in this
species — the readout does not have to be invented.

### Aim 3a — Correlative, and done first because it is cheap

Genotype array length across an existing, compatibility-typed isolate panel
(a multi-isolate *S. sclerotiorum* screening panel is in hand, with whole-genome
sequencing on the cluster) and ask whether array length co-varies with
compatibility group.

- **Prediction under the conjecture:** isolates sharing a compatibility group
  share array length more often than chance, after controlling for overall
  genetic relatedness — the control that matters, since compatibility group and
  clonal lineage are themselves correlated in this fungus.
- **If array length is independent of compatibility group**, the recognition
  story is substantially weakened and Aim 3b is not worth its cost. This is a
  deliberate off-ramp.

Aim 3a costs computation, not bench time, and is therefore scheduled before any
construct is designed.

### Aim 3b — Causal, conditional on 1, 2 and 3a

Construct otherwise isogenic strains differing only in array exon count at the
native locus, then score compatibility against a common tester set. Construct
assembly by fusion polymerase chain reaction and protoplast transformation —
techniques in hand from targeted *Fusarium* mutant work.

**Risks, stated rather than glossed:**

| Risk | Response |
|---|---|
| *S. sclerotiorum* transformation is less efficient than *Fusarium*, and hyphal cells are multinucleate, so primary transformants may be heterokaryotic | Purify by hyphal tip passage with selection, confirm array genotype by reads across the array, and treat a failure to obtain homokaryons as a reported negative rather than a hidden one |
| Altering a HET gene may be deleterious or trigger self-incompatibility | Build the allelic series as a graded set (± 1, ± 2, ± 4 units) rather than a knockout, so a lethal endpoint does not sink the experiment |
| Compatibility scoring is partly subjective | Score blind to genotype, with a second scorer, and report inter-scorer agreement |
| Requires laboratory access beyond the current degree | Scheduled as a postdoctoral-stage or collaborative component, not as a commitment of this repository |

---

## 5. Why this group

| Aim needs | Available |
|---|---|
| *S. sclerotiorum* clonal and diverse isolate panels | Multi-isolate screening panel in hand (published in *Plant Health Progress*) |
| Whole-genome sequencing of those isolates | On the Minnesota Supercomputing Institute cluster |
| Infection-stage RNA sequencing | Own dissertation data |
| Comparative genomics across *Sclerotinia* and *Botrytis* | `pu_bcss_ortholog` pipeline, already running |
| Protein structure prediction | AlphaFold 3 installed on the cluster |
| Targeted fungal mutants at the bench | Protoplast transformation and fusion polymerase chain reaction, hands-on |
| Controlled-environment pathology | Growth chamber and greenhouse |

The conjecture's evidence passes through *S. sclerotiorum* and *Fusarium
graminearum*. Holding the isolates, the sequence data, and the transformation
experience for those two genera is an unusual combination, and it is the reason
this conjecture was selected over the other 269.

---

## 6. Timeline

| Phase | Work | Depends on |
|---|---|---|
| P1 | Gate 0 feasibility on PRJNA1120954; array and control locus discovery | — |
| P2 | Aim 1 Stage 1 power analysis | P1 |
| P3 | Aim 1 Stage 2 test or bound → **first verdict** | P2 |
| P4 | Aim 2 splicing and frame from own RNA sequencing | P1 |
| P5 | Aim 2 structural predictions | P4 |
| P6 | Aim 3a correlative test on the typed panel | P3, P5 |
| P7 | Aim 3b strain construction — only if P3, P5 and P6 all support it | all above |

P3 is the first real deliverable. P7 is explicitly conditional and is not
promised.

---

## 7. Reporting

Results are returned to the catalogue maintainers whichever way they fall, with
two verdicts stated separately and never merged: whether the published evidence
reproduced, and whether the claim is supported. Where a result stands alone it
is written up for a journal, citing the conjecture as the stated origin of the
hypothesis and the catalogue's own statement that its entries are candidate
discoveries that have not been peer reviewed.

A negative Aim 1 is a result worth publishing. A conjecture catalogue is only
useful if the tests reported back include the ones that failed.

---

## 8. Scope and attribution

Conjecture 92 was published by Anthropic in the Claude Conjectures catalogue and
is quoted here briefly with links to the source entry. Nothing in this proposal
should be read as a claim that the conjecture is established — it is a candidate
hypothesis, and this document is a plan for testing it. All analysis design,
controls, thresholds, decision rules and conclusions are my own. This work is
not affiliated with or endorsed by Anthropic.
