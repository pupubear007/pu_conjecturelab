# Do tandem arrays of one-codon exons diversify faster than matched repeats in *Sclerotinia sclerotiorum*? A pre-registered test of a machine-generated conjecture

Hsuan-Fu Wang (王宣富)
Department of Plant Pathology, University of Minnesota, St Paul, MN, USA

Draft version 0.1 · 2026-12-30

---

> ## ⚠ PRE-DATA DRAFT — READ THIS FIRST
>
> **No sequence data have been analysed.** Not one read has been downloaded,
> mapped or counted. This document is a manuscript *skeleton* written before
> data collection, for three purposes: to fix the Methods in enough detail that
> the experiments can be planned and costed from them; to make the analysis
> plan public before the data can influence it; and to be reusable as the
> methods section of a grant proposal.
>
> **Results and Discussion contain no findings.** They are placeholders stating
> what will be reported, in what form, and against which pre-committed decision
> rule. There are no figures with invented values, no example numbers presented
> as outcomes, and no placeholder statistics. Every number that appears
> anywhere in this document is either (a) taken from the published conjecture
> entry, (b) taken from cited literature, (c) a design parameter fixed in
> advance, or (d) output of the power calculation, which uses only (a)–(c) and
> no experimental data. The table in §9 marks which is which.
>
> The pre-registration this draft implements is
> [`hypothesis.md`](hypothesis.md) (original + Revision 1), committed before any
> data were examined. Where this draft and the pre-registration differ, the
> pre-registration governs.

---

## Abstract

*(To be written after Results. The structure below is fixed now so that the
claim cannot grow to fit the outcome.)*

Filamentous fungi decide whether to fuse with a neighbour — and so whether to
share cytoplasm and mycoviruses — through heterokaryon incompatibility (HET)
proteins. Entry 92 of Anthropic's Claude Conjectures catalogue proposes that
some fungal HET genes carry, upstream of the HET domain, tandem arrays in which
each repeat unit is one intron plus an exon exactly one codon long, so that
gaining or losing a unit adds or removes a single amino acid while preserving
the reading frame. The catalogue entry names its own weak point: array variation
may be ordinary repeat instability rather than a dedicated diversification
mechanism, and the single control it reports — an intron-free ankyrin repeat of
33 codons, against an array unit of one codon plus a 45–130 nt intron — cannot
settle the question. We test that weak point directly in *Sclerotinia
sclerotiorum*, with control repeats matched on the three sequence features
published as predictors of tandem repeat variability. We report **(i)** whether
the array is spliced in frame to the HET domain during infection, **(ii)** the
rate ratio between arrays and matched repeats or a bound on it, and **(iii)**
the material a decisive test requires. *Conclusions to follow; the decision rule
is fixed in §6 and was registered before any data were seen.*

---

## 1. Introduction

### 1.1 Self and nonself in a clonal plant pathogen

*Sclerotinia sclerotiorum* causes white mould on soybean, oilseed rape,
sunflower and several hundred other hosts. It is homothallic and largely clonal
in the field. Whether two isolates fuse on a plate or raise a rejection barrier
— mycelial compatibility grouping — has been the standard population marker in
this species for decades, and it does more than mark populations: an
incompatibility barrier restricts the movement of cytoplasm, and with it the
spread of the mycoviruses that can reduce the fungus's aggressiveness. What sets
that boundary therefore bears on population biology and on biological control
alike.

Heterokaryon incompatibility proteins, carrying the HET domain (Pfam PF06985),
are common in filamentous ascomycetes. Some are known to diversify by
reshuffling long protein-coding repeats; in *Podospora anserina*, spontaneous
changes in recognition specificity mostly rearrange WD40 repeats.

### 1.2 The conjecture under test

Claude Conjectures entry 92 proposes a second and much finer mode of
diversification: arrays in which each repeat unit is an intron plus a single
codon. Its published evidence, which we restate as the conjecture's claims and
not as established fact:

- Genome scans across roughly 1,400 fungal genera find such arrays upstream of
  HET domains far more often than in random windows — 40% of arrays versus 0.8%
  of windows in ascomycetes outside the Pezizomycetes.
- Nearly all array-bearing ascomycete HET genes (152 of 173) fall in a single
  subfamily, so the cases share descent and are not independent observations.
- Public RNA sequencing shows the arrays spliced in 26–36 genera, with some
  transcripts continuing into the HET domain in frame, at a median of about 10%
  of short reads per gene fully spliced in frame.
- Ribosome footprints cross array splice junctions in *Fusarium graminearum*
  (32 footprints) and *Neurospora crassa* (22), matching none of 20 shuffled
  codon orders. A further *N. crassa* test was inconclusive: one footprint was
  positioned to decode a one-codon exon against roughly 18 expected.
- Arrays differ between strains and change within clonal lineages, including in
  *S. sclerotiorum*: arrays differed in 51 of 70 strain pairs whose flanking
  2.1 kb were identical, and across seven clonal lineages (48 isolates) the
  array changed twice, once losing one codon and once about eight.

The catalogue states that its entries are candidate discoveries that have not
been peer reviewed. Nothing here should be read as a claim that the conjecture
is established.

### 1.3 The gap this study addresses

The conjecture states its own limitation:

> Array variation more likely reflects ordinary repeat instability than a
> dedicated diversification mechanism. Such a mechanism should make arrays
> change faster than other repeats, but the *Macrophomina* array changed about
> as often as an intron-free ankyrin repeat in the same clone. This single
> comparison does not rule out a dedicated mechanism.

That control is mismatched on the variable that most strongly governs tandem
repeat slippage. Unit length, unit count and purity are the three sequence
features that predict repeat variability ([Legendre *et al.* 2007]); at the
human CEB1 minisatellite, instability rises steadily with array size across
three orders of magnitude between alleles, and duplication events cluster within
homogeneous segments ([Buard *et al.* 1998]). An ankyrin unit of 33 codons is
not a yardstick for a unit of one codon plus a ~49 nt intron, and the comparison
rests on one locus in one species.

So the conjecture's central claim is at present **neither supported nor
refuted**, and that — not the existence of the arrays — is what this study
addresses.

### 1.4 What this study can and cannot decide

Stated plainly at the outset, because the distinction governs the whole design
and is required by rule 6 of our analysis plan:

| Claim | Addressed here |
|---|---|
| Arrays of one-codon exons lie upstream of HET domains | No — accepted as reported |
| Arrays are spliced | No — accepted as reported |
| Arrays are translated in frame with HET during infection | **Yes — Aim 1** |
| Arrays vary faster than matched repeats because of a dedicated mechanism | **Yes — Aim 2** |
| Array variation alters self/nonself recognition | Aim 3, correlative only; causal test conditional |

Two verdicts are reported separately and are never merged: **V1**, whether the
conjecture's reported evidence reproduces, and **V2**, whether the
diversification claim is supported. V1 can be yes while V2 is no, and on our own
power analysis that is the most likely outcome.

---

## 2. Aims

**Aim 1 — Translation gate.** Is the array spliced in frame through to the HET
domain in *S. sclerotiorum* during infection? Runs first, because it is the
cheapest step and because it decides whether the conjecture's protein-level
claim has an object in this organism at all. *The gate is asymmetric:* a
positive result licenses Aim 2; a negative result stops the protein-level claim
**only** where transcript depth was sufficient to have seen in-frame splicing at
the conjecture's own 10% rate (§5.6).

**Aim 2 — Rate test.** Do the arrays change faster than tandem repeats matched
on unit length, unit count and purity, in the same genomes and the same
isolates? This is the conjecture's stated weak point and the study's principal
contribution.

**Aim 3 — Recognition.** (3a) Does array length co-vary with mycelial
compatibility group across a typed isolate panel, after controlling for overall
relatedness? (3b, conditional) Do otherwise isogenic strains differing only in
array exon count differ in compatibility?

Aim 2 is the deliverable. Aim 3b is explicitly not promised.

**Aim numbering, so the documents in this repository can be read together.** The
order of work changed on 2026-12-30, and this manuscript numbers the aims in the
order they are now run. `PROPOSAL.md` numbers them in the original order and is
not renumbered, because it was committed before the change. `PLAN.md` uses the
92-A to 92-E labels. The mapping:

| This manuscript | `PROPOSAL.md` | `PLAN.md` label | Work |
|---|---|---|---|
| **Aim 1** | Aim 2, parts 1–4 | **92-C** | Translation gate — in-frame splicing to HET |
| **Aim 2** | Aim 1 | **92-A + 92-B** | Array genotyping and the matched-repeat rate test |
| **Aim 3a** | Aim 3a | — | Array length vs mycelial compatibility group |
| **Aim 3b** | Aim 3b | **92-E** | Allelic series and compatibility testing |
| §7 (structural) | Aim 2, part 5 | **92-D** | AlphaFold 3 across array lengths |

Where the two differ on substance and not merely on numbering, this manuscript
and `hypothesis.md` Revision 1 govern.

---

## 3. Materials

### 3.1 Public sequence data

| Accession | Content | Used for |
|---|---|---|
| PRJNA1120954 | Raw reads, 48 *S. sclerotiorum* isolates from 7 clonal lineages | Aim 2, primary |
| PRJNA953043 | 107 isolates of one *Macrophomina phaseolina* clonal lineage | Aim 2, cross-species comparison only |
| SRR24284048 | Long reads, parental *M. phaseolina* array | Array structure reference |

PRJNA1120954 is the conjecture's own input. Clonal structure there was
established from 481 single-nucleotide polymorphisms in short-read contigs; we
**rebuild that structure independently** rather than inheriting it, because the
clone assignment sets the exposure denominator of the whole rate test (§6.1).

### 3.2 Isolates and material in hand

- A multi-isolate *S. sclerotiorum* screening panel, typed for mycelial
  compatibility group, with whole-genome sequencing already on the Minnesota
  Supercomputing Institute (MSI) cluster. Used for Aim 3a.
- Infection-stage RNA sequencing of *S. sclerotiorum* on host tissue, generated
  for dissertation Chapter 3. Used for Aim 1.

### 3.3 Clonal sets — definition

A **clonal lineage** is a set of isolates whose genome-wide single-nucleotide
polymorphism distance falls below the within-lineage threshold determined in
§5.2. A **branch** is one isolate within a lineage beyond that lineage's
inferred founder; a lineage of *k* isolates contributes *k* − 1 branches. The
distinction matters because a change shared by every isolate of a lineage is one
event and not *k* events: 48 isolates in 7 lineages give **41 branches**, and
counting isolates instead would overstate exposure by 17%.

### 3.4 Single-sclerotium ascospore families — definition and production

An **ascospore family** is the set of single-ascospore progeny raised from the
apothecia of **one** sclerotium. Because *S. sclerotiorum* is homothallic, such
progeny are the products of meiosis in one individual, and therefore share a
generation count by construction: one meiosis plus the mitotic divisions needed
to raise a colony from a single spore. Arrays and control repeats within a
family have passed through the **same** history, which converts culture passage
history from a limitation to be declared into a variable the design holds fixed.

Production, as steps:

1. **Grow the founder.** Culture one isolate of the typed panel on a defined
   medium; harvest mature sclerotia.
2. **Condition for carpogenic germination.** Cold conditioning, then incubation
   at moderate temperature under near-ultraviolet light on moist sand.
   *Temperature and duration are to be taken from a current published protocol
   at the time the work is scheduled; they vary with isolate origin and are not
   fixed here.*
3. **Keep sclerotia separate.** One sclerotium founds one family. Raise three or
   four families from different isolates, so that a result is not a property of
   one genotype.
4. **Discharge ascospores** onto water agar from the apothecia of one sclerotium.
5. **Single-spore isolation.** Pick germinating ascospores individually under a
   dissecting microscope onto separate plates. Target 100 per family, allowing
   for loss (§6.6 gives the required number).
6. **Minimal passage.** Take each progeny to DNA extraction after the fewest
   transfers yielding sufficient mycelium, and **record the transfer count per
   isolate**. The design controls passage history; recording it is what shows
   the control held.
7. **Parental reference.** Sequence the founding isolate deeply, from the same
   mycelium that produced the sclerotium, so the parental array state is known
   rather than inferred from the progeny.

Practical risk: carpogenic germination is reliable but not guaranteed for a
given isolate, and an isolate that will not produce apothecia cannot found a
family. Raising several families in parallel is the mitigation.

---

## 4. Methods — nucleic acids and sequencing

### 4.1 DNA extraction

Mycelium from each isolate grown in liquid culture, vacuum-filtered,
lyophilised, ground under liquid nitrogen. High-molecular-weight extraction
(cetyltrimethylammonium bromide, or a column kit rated for high molecular
weight), because the long-read option in §4.4 requires fragments well above the
longest array. Quantify by fluorometry, not by absorbance, and check integrity
by gel or capillary electrophoresis. Record the extraction method per isolate:
extraction chemistry affects fragment length, fragment length affects spanning
depth, and spanning depth is a term in the rate denominator (§6.1).

### 4.2 RNA extraction (Aim 1)

Already-generated infection-stage RNA sequencing is used as the primary
resource. Where further sampling is needed: infected host tissue flash-frozen at
each sampled stage, extraction by a method retaining small and structured RNAs,
with DNase treatment and confirmation of RNA integrity. Library: stranded,
polyadenylation-selected or ribosomal-depleted as available; **paired-end, read
length ≥ 150 bp**, because splice-junction detection across a 45–130 nt intron
needs an anchor on both exons.

### 4.3 Short-read library and depth requirement (Aim 2)

Paired-end, insert size as long as the platform allows, **read length ≥ 150 bp**.

The depth requirement follows from the calling rule, not from convention. A
change is called on ≥ 3 independent supporting read pairs (§5.4). At per-locus
spanning depth of **20×**, the probability of missing a true non-parental
adjacency present in the culture falls below 1% under a binomial model. Below
20× a locus is **excluded, not scored** — scoring it would contribute exposure
without contributing detection, which biases the rate downward in whichever arm
has the shallower loci.

**Required: ≥ 20× spanning depth at each scored locus in ≥ 40 of 48 isolates.**

### 4.4 Where short reads stop sufficing, and what long reads would settle

This is a hard limit of the data type and is stated here because it bounds every
claim the study can make.

An array of 8–27 units at a median unit length of ~49 nt spans approximately
390–1,320 nt of genomic sequence. With the ≥ 50 bp anchor needed on each flank,
even the shortest case requires about **490 nt in a single read**.

| Array size | Approximate length | Spanned by a 150 bp read? | By a ~300 bp fragment? |
|---|---|---|---|
| 8 units | ~390 nt | No | No |
| 15 units | ~740 nt | No | No |
| 27 units | ~1,320 nt | No | No |

No Illumina read or standard paired-end fragment spans any of these with both
flanks, and tandem repeats longer than the fragment length are **systematically
underestimated** from short reads ([Halman *et al.* 2024]). Reads consisting
only of repeat units can also mis-align to another locus with the same motif,
biasing in the opposite direction.

**Consequence: the exon count of one of these arrays cannot be determined from
short reads at any depth.** This is not a limitation of depth, aligner or
pipeline — the information is absent from the data. The study is therefore
restricted to **adjacency** (§5.3): whether the *order* of distinguishable exons
has changed, which a 150 bp read carrying one `exon_i – intron – exon_j`
junction with 50 bp of anchor does establish. Every statement about array
*length* from short reads is reported as a lower bound and labelled as such,
including when comparing against the conjecture's report of a change "losing
about eight codons", which short reads can corroborate as a change but cannot
reproduce as a count.

**Long-read specification, if sought.** PacBio HiFi or Oxford Nanopore reads
spanning the whole array plus ≥ 1 kb of each flank give the exon count directly.
At a maximum array length near 1.3 kb a 15 kb read is ample, and a ~49 nt unit
is far above the homopolymer scale at which long-read base accuracy is weakest.
Requirement: **≥ 20 spanning reads per locus per isolate**. This need not be done
for all 48 isolates; a dozen isolates covering the observed adjacency changes
would calibrate the short-read inference for the rest.

**Registered methodological prediction.** Where short-read adjacency and
long-read counts are both obtained for the same isolate, they will agree on
*whether* a change occurred and disagree on *how many* units changed, with the
short-read estimate biased low. Registered so it cannot be asserted afterwards.

### 4.5 Computing

All work on the MSI cluster. **Sync first, then run** — the transfer precedes
every command that depends on it:

```bash
rsync -avz --delete \
  ~/pu_conjecturelab/ \
  wan00965@agate.msi.umn.edu:/home/mmccaghe/wan00965/pu_conjecturelab/
```

Conventions, carried from our other repositories so that scripts behave
identically across projects: all job output and run logs go to `log/`, never
beside the data; SLURM array jobs run **at most 8 concurrent tasks**
(`--array=0-47%8`); every fixed number in every script carries its value, the
reason for that value or an admission that it is a guess, its range of validity,
and the check that shows it behaves, with the authoritative copy in
[`parameters.json`](parameters.json).

---

## 5. Methods — locus discovery, genotyping and translation

### 5.1 Array and HET locus discovery

1. Search the *S. sclerotiorum* reference proteome against Pfam-A **PF06985.18**
   (HET) with a profile hidden Markov model; retain hits at the family's gathering
   threshold.
2. In the genomic sequence upstream of each HET domain, identify candidate
   arrays by the conjecture's own strict criteria, reused unchanged so that a
   difference in outcome cannot be attributed to a difference in definition:
   ≥ 8 units of the form `AG–exon–GT`; unit spacing 45–130 nt; flanking 50 nt
   ≥ 70% identical between units; ≥ 5 distinct exon sequences; low-complexity
   sequence excluded.
3. **Count paralogous copies.** Where the array-bearing HET gene is present in
   more than one copy, reads from one copy can mis-map to another and manufacture
   an apparent change. This occurs in all eight long-read genomes of *Fusarium
   oxysporum* f. sp. *lactucae*, whose two copies differ by two codons. Resolve
   copy number before genotyping; where copies cannot be separated, the locus is
   excluded and the exclusion reported.
4. Record, per array locus: unit count, unit-length distribution, inter-unit
   identity, number of distinct unit sequences, guanine-cytosine content,
   chromosome and position.

### 5.2 Rebuilding clonal structure

Map reads to the reference, call single-nucleotide polymorphisms with standard
filters, and cluster isolates by genome-wide distance **excluding** all array and
control loci — those are the variables under test and must not inform the
grouping. The within-lineage threshold is chosen from the distance distribution
as the gap between the within-lineage and between-lineage modes, with the chosen
value and the distribution reported. Lineage assignment is compared against the
conjecture's own 7 lineages; **any disagreement is reported and the rate test is
run under both assignments**, because the assignment sets the denominator.

### 5.3 Array genotyping — assembly-free, from reads, not from a consensus

An assembler collapses tandem repeats, and a consensus genotype at a repeat is
the one number least to be trusted. Genotyping is therefore done from reads
only.

For each locus and isolate:

1. Extract reads whose sequence contains a junction `exon_i – intron – exon_j`,
   requiring ≥ 50 bp anchored in each of the two exons. Identify the units by
   their distinct sequences (≥ 5 per array by the discovery criteria), not by
   position.
2. Build the **adjacency multiset** `A(locus, isolate) = { (i, j) → count }`.
3. Compare each isolate's multiset with its lineage's parental multiset,
   inferred as the majority adjacency set across the lineage.
4. Report, per isolate and locus: the adjacency multiset; total spanning depth;
   supporting read-pair count for every non-parental adjacency; and the fraction
   of spanning reads supporting the parental adjacency. **Read-level support is
   reported for every call, including negative calls** — a genotype without its
   supporting depth cannot be re-assessed by a reader.

### 5.4 Calling a change — rule fixed in advance

A change is called when **both** hold:

- **R1 — support.** ≥ **3** independent read pairs support a non-parental
  adjacency. *Reason:* one or two reads lie within the range of polymerase and
  sequencing error at a repeat junction; three independent pairs make a chimeric
  artefact unlikely. *Valid where* spanning depth ≥ 20×. *Check:* the same rule
  applied to simulated reads from the unchanged reference must not give a
  systematically different false-positive rate between arms.
- **R2 — parental depletion.** < **10%** of spanning reads at that position
  support the parental adjacency. *Reason:* the conjecture counted a change only
  where few or no reads supported the parental order; 10% makes "few" explicit
  and tolerates residual heterokaryosis in a culture. *Valid where* depth ≥ 20×.
  *Check:* re-score at 5% and 20%; a conclusion that flips is reported as
  threshold-dependent.

### 5.5 Control repeats — selection, matching and context

Control repeats are drawn from the **same genomes and the same isolates**, so
that mutational opportunity, culture history, library preparation and sequencing
depth are shared with the arrays rather than modelled.

**Drawing the set.** Scan the reference genome for tandem repeats; filter to
those meeting the matching criteria below; exclude any repeat inside a
HET-containing gene or within **4 kb** of a HET domain, so that a control cannot
be a disguised array; then partition into two classes and sample to the required
number, retaining all candidates where fewer than the target survive.

**Matched on** — the three published predictors of tandem repeat variability
([Legendre *et al.* 2007]), and a fourth that this method requires:

| # | Criterion | Value |
|---|---|---|
| 1 | Unit length | 45–130 nt |
| 2 | Unit count | ≥ 8, **and within a factor of 1.5 of the array's** |
| 3 | Purity (inter-unit identity over the flanking 50 nt) | ≥ 70% |
| 4 | **Distinct unit sequences** | **≥ 5, matched to the array's** |

Criterion 4 exists because the genotyping reads *order*, so distinguishable
units are what make a change visible. A control repeat with fewer distinct units
yields fewer called changes not because it changes less often but because
changes in it are harder to see — which would depress the control rate and
**inflate the array-to-control ratio in exactly the direction that favours the
conjecture.** Without this criterion the design could have manufactured its own
positive result invisibly.

**Recorded, not matched:** guanine-cytosine content (not among the published
predictors; matching on it shrinks the eligible set and costs power directly —
see §6.5); distance to the nearest HET domain; coding or non-coding; chromosome
and position; distance to the nearest telomere and centromere; local
recombination estimate where available; replication-strand context where
available. Matching on everything leaves no control set; recording costs nothing
and lets a reader check a confound the matching did not cover.

**Two classes, scored separately, ≥ 30 loci per class:**

- **Class N** — intronic or intergenic repeats, under no protein-level
  selection. Estimates the raw slippage rate.
- **Class C** — repeats within the coding sequence of non-HET genes. Carries a
  comparable purifying-selection burden to the arrays.

The split is what makes a result interpretable. An excess over Class C but not
over Class N would be a finding about selection on coding repeats generally, not
about one-codon exons. Reporting one class alone would leave the result
uninterpretable. **30 per class, not 30 in total:** the classes are tested
separately, so 30 split across two leaves each test carrying only 15 loci of
control exposure; and control loci are the cheap arm, found by scanning a
reference genome that is already sequenced.

*Range of validity:* these criteria are calibrated for ascomycete genomes with
arrays of 8–30 units, which covers the arrays the conjecture reports (up to 27
exons). They are not claimed to hold outside it. *Check:* the matching table
reports array and control distributions side by side for criteria 1–4; a
two-sample test must not separate them.

### 5.6 Aim 1 — in-frame splicing to the HET domain

1. Map infection-stage RNA sequencing reads to the reference with a
   splice-aware aligner; also assemble transcripts *de novo*, because an aligner
   guided by a reference annotation that collapses the array will not report
   junctions the annotation does not contain.
2. **Count junctions, in all three frames.** For each array locus, count reads
   and assembled contigs carrying a spliced array-to-HET junction, and determine
   the reading frame of the spliced product relative to the HET domain. Report
   counts in all three frames, not only the expected one.
3. **Negative controls.** Repeat the count against shuffled exon orders, as the
   conjecture did for its ribosome-profiling evidence. In-frame counts must
   exceed both the other two frames and the shuffled-order counts.
4. **Long contigs where possible.** Short reads cannot span array-to-HET for
   longer arrays (§4.4), so assembled contigs carry this analysis and the
   short-read figure is a lower bound.
5. **Stage comparison.** Test whether the spliced fraction shifts between
   infection stages. A change in splicing efficiency during colonisation would
   be a new observation, neither claimed nor excluded by the conjecture.

**Thresholds, fixed in advance:**

- **Support.** A locus counts as supported at ≥ **10** independent reads or
  contigs carrying an in-frame spliced array-to-HET junction. *Reason:* the
  conjecture's own ribosome-profiling evidence rests on 32 and 22 footprints, so
  10 is below its own standard of evidence and does not set a bar the conjecture
  would itself fail.
- **Depth sufficiency.** Depth suffices to have *seen* in-frame splicing at
  ≥ **100** array-overlapping reads. *Reason:* at the conjecture's own median of
  10% fully spliced in frame, 100 reads gives an expectation of 10, which is the
  support threshold. So a locus at ≥ 100 reads with zero in-frame junctions is
  genuine evidence of absence; a locus below it is not. *Range:* assumes the 10%
  figure transfers to this organism, itself uncertain, so loci between 30 and
  100 reads are reported as **indeterminate** rather than forced either way.
  *Check:* recomputed at 5% and 20% splicing, with the indeterminate set
  reported at each.

**The gate is asymmetric** (registered, `hypothesis.md` R1.1):

| Aim 1 outcome | Consequence |
|---|---|
| Supported above threshold | Proceed to Aim 2; the claim has an object in this organism |
| Not found, depth sufficient | Protein-level claim fails for *S. sclerotiorum*; report it, and do not run Aim 2 in support of a claim about a protein segment |
| Not found, depth insufficient | **Conclude nothing.** Report the shortfall; run Aim 2 as a test of repeat dynamics, not of a protein segment |

Only the middle row is evidence against the conjecture. The third is the
likeliest, and writing it down in advance prevents a depth shortfall from later
being presented as a negative result.

### 5.7 Aim 3a — array length against mycelial compatibility group

Genotype array adjacency across the compatibility-typed panel and test whether
isolates sharing a compatibility group share array state more often than chance,
**after controlling for overall genetic relatedness** — the control that
matters, since compatibility group and clonal lineage are themselves correlated
in this fungus. Implementation: permutation test of the association between
array state and compatibility group, with permutations constrained within
relatedness strata derived from the genome-wide distance matrix of §5.2.
If array state is independent of compatibility group, the recognition story is
substantially weakened and Aim 3b is not worth its cost. This is a deliberate
off-ramp, scheduled before any construct is designed.

---

## 6. Methods — statistics

Every equation below is specified before data collection. The unit of analysis
is **locus × isolate-branch**.

### 6.1 Rate and exposure

For arm *a* ∈ {array, control-N, control-C}, let

- *C<sub>a</sub>* = number of changes called,
- *L<sub>a</sub>* = number of loci scored,
- *B* = number of independent branches (§3.3),
- *D<sub>a</sub>* = mean per-locus detection probability (§6.4).

Exposure and rate:

$$E_a \;=\; L_a \times B \times D_a \qquad\qquad \hat{\rho}_a \;=\; \frac{C_a}{E_a}$$

ρ̂ has units of called changes per locus per branch.

**Why per locus and not per unit.** An earlier version of our analysis plan
divided by the number of repeat units. That imposes a rate strictly
proportional to unit count, which the minisatellite literature contradicts:
instability rises steeply and non-linearly with array size, across three orders
of magnitude between alleles ([Buard *et al.* 1998]). Because the control loci
are matched **on** unit count (§5.5, criterion 2), the two arms carry comparable
unit counts by construction and need no unit correction. The per-unit rate is
reported as a secondary figure; a conclusion differing between the two
denominators is reported as denominator-dependent rather than settled.

### 6.2 The rate ratio and its exact test

The quantity of interest:

$$\mathrm{RR} \;=\; \frac{\rho_{\text{array}}}{\rho_{\text{control}}}
\qquad\qquad
\widehat{\mathrm{RR}} \;=\; \frac{C_A / E_A}{C_C / E_C}$$

Counts are modelled as Poisson:

$$X \sim \mathrm{Poisson}(\rho_A E_A), \qquad Y \sim \mathrm{Poisson}(\rho_C E_C)$$

The counts are **small** — the conjecture reports two array changes in total —
so no normal-approximation test is used. Conditioning on the total removes the
nuisance parameter:

$$N = X + Y, \qquad X \mid N \sim \mathrm{Binomial}(N, p),
\qquad p \;=\; \frac{\mathrm{RR}\, E_A}{\mathrm{RR}\, E_A + E_C}$$

Under the null RR = 1 this is a fully specified binomial with no unknowns:

$$p_0 \;=\; \frac{E_A}{E_A + E_C}$$

**Test.** One-sided exact binomial test of *X* against *p₀*, α = 0.05, rejecting
for *X* ≥ *c<sub>N</sub>* where

$$c_N \;=\; \min\{\, c : \Pr(X \ge c \mid N, p_0) \le \alpha \,\}$$

One-sided because the conjecture makes a directional prediction; a control arm
faster than the arrays refutes it as a null result does and is reported
descriptively rather than tested. *Check, already performed:* the realised type I
error of this test across our design points is **0.029–0.038** — conservative, as
a discrete test should be, and never above 0.05.

### 6.3 Confidence interval, and the upper bound that is the likely deliverable

The interval is obtained by inverting the same exact test, so that the interval
and the *p*-value cannot disagree. With (*p<sub>L</sub>*, *p<sub>U</sub>*) the
Clopper–Pearson interval for *p* given *X* of *N*:

$$\mathrm{RR}_{L} \;=\; \frac{p_L}{1-p_L}\cdot\frac{E_C}{E_A}
\qquad\qquad
\mathrm{RR}_{U} \;=\; \frac{p_U}{1-p_U}\cdot\frac{E_C}{E_A}$$

Where *X* = 0, the one-sided 95% upper bound uses
*p<sub>U</sub>* = 1 − 0.05<sup>1/N</sup>, giving a finite RR<sub>U</sub> and no
lower bound. **This is the form the result is most likely to take** (§6.5), and
it is a complete result: an upper bound on how much faster the arrays could be
changing and still be consistent with the data.

Uncertainty in *D<sub>a</sub>* is carried into the interval, not reported only
where it was measured, by recomputing the bounds at the 5th and 95th percentiles
of the simulated per-locus detection distribution and reporting the widest
resulting interval.

### 6.4 Detection probability

*D<sub>a</sub>* is estimated **per locus**, by simulation, because arrays and
control repeats do not present equally to a sequencer and an uncorrected
difference in detection is the most likely way this analysis would produce a
spurious rate difference:

1. Take the locus's real sequence, real read length and real spanning depth.
2. Implant a known adjacency change.
3. Simulate reads at that length and depth, with the platform's error profile.
4. Recover with the identical pipeline and calling rule (§5.3–5.4).
5. Repeat; *D* is the recovered fraction.

Reported as a distribution per arm, not a single figure. **The two arms'
distributions must overlap; if control detection is systematically lower, the
rate ratio is not reported at all** — a ratio built on asymmetric detection is
not a rate ratio.

### 6.5 Power — computed, with the result already in hand

Power was computed before data collection, from the conjecture's own reported
evidence only. Script: [`scripts/power_c092_aim1.py`](scripts/power_c092_aim1.py)
(Python standard library only, no dependencies, so it runs anywhere). Output:
[`log/power_c092_aim1.txt`](log/power_c092_aim1.txt).

Exact power, by summation rather than approximation:

$$\text{power} \;=\; \sum_{N=0}^{\infty}
\Pr\!\big(N \mid \lambda_A + \lambda_C\big)\cdot
\Pr\!\big(X \ge c_N \mid N,\, p_{H_1}\big)$$

with λ<sub>A</sub> = ρ<sub>A</sub>E<sub>A</sub>,
λ<sub>C</sub> = (ρ<sub>A</sub>/RR)E<sub>C</sub> and
*p<sub>H₁</sub>* = λ<sub>A</sub>/(λ<sub>A</sub>+λ<sub>C</sub>).
*Check, performed:* exact summation agreed with 200,000 Monte Carlo replicates
to within 0.001 at every ratio tested.

Calibration: 2 array changes, 41 branches, giving
ρ̂<sub>A</sub> = 2/41 = 0.049 per locus-branch if those changes fell on one
locus. Detection at 1.0 is used as the conservative calibration: had the
conjecture's own detection been imperfect, the true rate would be higher and the
test easier.

**Result (control arm 30 loci per class):**

| Design | Expected array events | Power at RR = 3 | Detectable RR at 80% power |
|---|---|---|---|
| 1 array locus, detection 1.00 | 2.0 | 0.27 | **> 200×** |
| 1 array locus, detection 0.80 | 1.6 | 0.22 | **unreachable, ceiling 0.78** |
| 3 array loci, detection 1.00 | 6.0 | 0.57 | 5.6× |
| 5 array loci, detection 1.00 | 10.0 | 0.75 | **3.3×** |
| 5 array loci, detection 0.80 | 8.0 | 0.66 | 4.2× |
| 10 array loci, detection 1.00 | 20.0 | 0.93 | 2.3× |

The limitation is a **ceiling**, not a high threshold. With two expected array
events the panel observes fewer than two about 40% of the time, and one event
cannot reject at a one-sided 0.05 against a large control arm. Even against a
thousandfold effect, one array locus at perfect detection reaches only **0.85**
power, and **0.78** at a detection probability of 0.80 — below the registered
threshold against *any* alternative whatever.

Enlarging the control arm does not rescue it: power at RR = 3 runs 0.26, 0.27,
0.30, 0.32, 0.32 at 15, 30, 60, 120 and 300 control loci per class. The curve
saturates once the control rate is better estimated than the array rate, after
which the array arm's two events are the whole limitation.

**Minimum ratio of interest: 3×, retained on changed grounds.** Our earlier plan
justified the 3× floor by the unit-length mismatch in the conjecture's own
control, reasoning that the mismatch alone could produce a two- to threefold
difference. Once control loci are matched on unit length that justification
lapses. The floor now rests on power alone: nothing below about 3× is reachable
with any realistic material. That is a weaker and more honest basis and we state
it as such.

### 6.6 Material required for a decisive test

Branches needed for 80% power at RR = 3, control arm 30 loci per class, assuming
the two reported changes fell on one locus:

| Array loci | Detection | Branches | Isolates (7 lineages) |
|---|---|---|---|
| 1 | 1.00 | 201 | 208 |
| 1 | 0.80 | 251 | 258 |
| 3 | 1.00 | 72 | 79 |
| 5 | 1.00 | 47 | 54 |
| 5 | 0.80 | 58 | 65 |
| 10 | 1.00 | 28 | 35 |

Because exposure is the **product** *L* × *B*, loci and branches are
interchangeable routes to the same power. This is the practical consequence of
making the unit locus × isolate rather than isolate: **one further array locus
found by a genome scan is worth as much as a whole further set of clonal
isolates, and costs nothing to sequence.**

**Ascospore families**, by the same arithmetic with each progeny as one branch,
at detection 0.80:

| Meiotic multiplier (guess) | 1 array locus | 3 array loci | 5 array loci |
|---|---|---|---|
| 1× | 251 | 90 | 58 |
| 3× | 84 | 30 | 20 |
| 10× | 26 | 9 | 6 |

Two rates are at work and are not the same quantity: the clonal-panel rate is
mitotic, the ascospore rate adds one meiosis. At human minisatellites the
germline rate exceeds the somatic rate by orders of magnitude, so more events
per branch are expected — which is what makes this design affordable — but the
number produced is a per-meiosis rate and must not be pooled with the mitotic
one. **The ratio survives**, because both arms pass through the same meiosis and
the multiplier cancels; that is precisely why this is an internal control and
not merely a cheaper panel. The multiplier is **measured, not assumed** —
estimated from the control loci in the same progeny.

Isolating 50–200 single ascospores is ordinary bench work in this species.
Collecting 208 field isolates across 7 clonal lineages is not. **The ascospore
family is the practical route to a decisive test**, and it supersedes "collect
more isolates" as the recommended next step.

### 6.7 Secondary model

Alongside the exact test, a Poisson regression with a log exposure offset, for
covariates and for the locus-level random effect the exact test cannot carry:

$$\log \mathbb{E}[C_{i}] \;=\; \beta_0 + \beta_1 \,\mathrm{arm}_i + \mathbf{x}_i^{\top}\boldsymbol{\gamma} + \log E_i,
\qquad \widehat{\mathrm{RR}} = e^{\hat{\beta_1}}$$

with **x** holding the recorded covariates of §5.5. Overdispersion is tested
(Pearson χ²/df); where present, a negative binomial or a locus-level random
intercept replaces the Poisson. **The exact test of §6.2 is the registered
primary analysis** and the regression is secondary, because at these counts the
regression's asymptotics are not trustworthy and a disagreement between them is
resolved in favour of the exact test.

### 6.8 Multiple testing

Two primary comparisons (array versus Class N, array versus Class C), reported
with Holm adjustment and also unadjusted, since the two are not independent. The
threshold re-scorings of §5.4 are sensitivity analyses, not additional tests,
and are reported as such.

---

## 7. Methods — structural prediction (Aim 2 off-ramp)

Asks whether residues added or removed by array change sit on an exposed surface
that could plausibly take part in recognition, or are buried. **A buried
position would weaken the recognition story before any strain is made**, which is
why this is done early and cheaply.

1. **Input.** For each array-bearing HET protein, construct the predicted
   sequence at the parental array length and at ± 1, ± 2 and ± 4 units,
   generated from the observed exon sequences in their observed order, not from a
   consensus. Where Aim 1 shows the array is not in frame, this is not run.
2. **Prediction.** AlphaFold 3 on the MSI cluster, as installed. Single chain
   first; where a partner is implicated, the complex. Five predictions per
   sequence; retain the top-ranked by predicted template modelling score.
3. **Confidence filter.** Only residues with pLDDT ≥ **70** enter the surface
   analysis. *Reason:* below 70 local backbone placement is not reliable enough
   to call a residue's exposure, and a buried-versus-exposed call on a
   low-confidence residue is not evidence. *Check:* report the pLDDT
   distribution across the array region; if the array region is predominantly
   below 70 — which is a real possibility for a low-complexity repeat segment —
   then **this aim yields no answer and that is reported**, rather than
   interpreting low-confidence coordinates.
4. **Surface criterion, numerical.** Compute relative solvent accessibility
   (RSA) per residue, as accessible surface area divided by the residue's
   maximum in a Gly-X-Gly tripeptide. **Exposed: RSA ≥ 25%. Buried: RSA < 25%.**
   *Reason:* 25% is the long-standing convention for this split in the structural
   literature; it is a convention and not a measurement, and is labelled as such.
   *Range:* globular domains; a disordered segment has no meaningful RSA and is
   reported as disordered instead. *Check:* re-score at 20% and 30% and report
   whether the exposed/buried call for any array residue changes.
5. **Report.** Per array length: the RSA of each array-encoded residue, the
   pLDDT at that residue, whether the changed residues fall on one face, and the
   distance from the HET domain's own surface.

---

## 8. Methods — bench work (Aim 3b, conditional)

Attempted only if Aim 1 is positive, Aim 2 supports elevated array change, and
Aim 3a finds an association. Written out here because a proposal must cost it.

### 8.1 Construct design by fusion polymerase chain reaction

Builds otherwise isogenic strains differing **only** in array exon count at the
native locus. Technique in hand from targeted *Fusarium* mutant work.

1. **Three fragments per construct.** Amplify (i) ~1 kb of 5′ flank ending at
   the array's start, (ii) the array at the intended exon count, (iii) ~1 kb of
   3′ flank beginning at the array's end and continuing into the HET domain.
2. **Array variants.** Generate the ± 1, ± 2 and ± 4 unit variants by
   synthesising the array segment, rather than by PCR from the native template —
   a tandem repeat is exactly where polymerase slippage would introduce
   uncontrolled length variation, and the construct's exon count is the
   experimental variable. **Sequence-verify every array segment by a long read
   spanning it**, for the reason in §4.4: short reads cannot confirm the count.
3. **Selectable marker** in the 3′ flank, outside the coding sequence, with the
   identical marker and insertion point in every variant **including the
   parental-length control**, so that marker insertion is not confounded with
   array length.
4. **Fusion.** Join the three fragments with overlapping tails in a nested
   reaction; confirm the junctions by sequencing.
5. **Graded allelic series, not a knockout.** ± 1, ± 2, ± 4 units, because
   altering a HET gene may be deleterious or may itself trigger
   self-incompatibility, and a lethal endpoint must not sink the experiment.

### 8.2 Protoplast transformation

1. Harvest young mycelium from liquid culture; digest the cell wall with a lytic
   enzyme mix in an osmotic stabiliser; filter and wash protoplasts; count.
2. Polyethylene-glycol-mediated transformation with the fusion construct;
   regenerate on osmotically stabilised medium under selection.
3. **Purify to homokaryon.** *S. sclerotiorum* hyphae are multinucleate, so
   primary transformants may be heterokaryotic. Purify by hyphal-tip passage
   under selection, repeated until the array genotype is uniform.
4. **Confirm by reads across the array** — long reads, per §4.4 — not by PCR
   product size, which a slipped amplicon can falsify.
5. **Report failure as a result.** If homokaryons cannot be obtained, that is
   reported, not hidden. *S. sclerotiorum* transformation is less efficient than
   *Fusarium*, and this is the step most likely to fail.

### 8.3 Vegetative compatibility testing

1. Pair each transformant against a common tester set and against the parental
   strain, on the standard medium for mycelial compatibility testing in this
   species, replicated.
2. Score the contact zone for a rejection barrier after the standard incubation.
3. **Score blind to genotype**, with a **second independent scorer**, and report
   **inter-scorer agreement** (Cohen's κ). Compatibility scoring is partly
   subjective, and an unblinded single scorer is not acceptable evidence for a
   claim of this kind.
4. Analyse as the proportion of pairings showing rejection, by array length,
   against the parental-length marker control.

---

## 9. Every fixed number in this study

Authoritative copy with full reasoning, range of validity and check for each:
[`parameters.json`](parameters.json). Where that file and this table disagree,
that file is correct.

Provenance key — **(a)** from the conjecture entry, **(b)** from cited
literature, **(c)** design parameter fixed in advance, **(d)** power-calculation
output, **(g)** **guess**.

| Parameter | Value | Prov. | Where |
|---|---|---|---|
| Array changes observed | 2 | (a) | §6.5 |
| Isolates / clonal lineages | 48 / 7 | (a) | §3.1 |
| Independent branches | 41 | (c) | §3.3 |
| Array loci the changes fell on | **not stated** | (a) | §6.5, §10.3 |
| HET domain model | PF06985.18 | (a) | §5.1 |
| Array unit spacing | 45–130 nt | (a) | §5.1 |
| Minimum array units | 8 | (a) | §5.1 |
| Distinct exon sequences | ≥ 5 | (a) | §5.1 |
| Inter-unit identity | ≥ 70% | (a) | §5.5 |
| Unit-count match tolerance | 1.5× | (c) | §5.5 |
| Guanine-cytosine content | recorded, not matched | (b) | §5.5 |
| Control loci per class | ≥ 30 | (c) | §5.5 |
| HET exclusion zone | 4 kb | (c) | §5.5 |
| Supporting read pairs | ≥ 3 | (c) | §5.4 |
| Parental support ceiling | < 10% | (a) | §5.4 |
| Read length | ≥ 150 bp | (c) | §4.3 |
| Spanning depth | ≥ 20× | (c) | §4.3 |
| Max array length spannable by short reads | **none** | (b) | §4.4 |
| Long-read spanning depth | ≥ 20 per locus | (c) | §4.4 |
| In-frame junction support | ≥ 10 | (a) | §5.6 |
| Frame depth sufficiency | ≥ 100 reads | (a) | §5.6 |
| Detection probability | **0.80** | **(g)** | §6.4 |
| α (one-sided) | 0.05 | (c) | §6.2 |
| Target power | 0.80 | (c) | §6.5 |
| Minimum ratio of interest | 3× | (c) | §6.5 |
| Max ratio searched | 200× | (c) | §6.5 |
| Realised type I error | 0.029–0.038 | (d) | §6.2 |
| Power at RR = 3, panel as published | 0.27 | (d) | §6.5 |
| Power ceiling, 1 locus | 0.85 / 0.78 | (d) | §6.5 |
| Detectable RR, 5 loci | 3.3× | (d) | §6.5 |
| Isolates for a decisive test | 208 | (d) | §6.6 |
| Ascospore progeny required | 20–251 | (d) | §6.6 |
| Meiotic rate multiplier | **not fixed** | **(g)** | §6.6 |
| pLDDT floor | 70 | (c) | §7 |
| Surface RSA threshold | 25% | (b) | §7 |
| SLURM concurrent tasks | 8 | (c) | §4.5 |

Two values are guesses and are labelled as guesses wherever they appear: the
detection probability, which Gate 0 replaces with a simulated per-locus value
and which makes every power figure in §6.5 an **upper bound** until then; and the
meiotic rate multiplier, reported as a span and measured from the control loci
rather than assumed.

---

## 10. Results

**No data have been analysed. This section is a specification of what will be
reported, written before data collection so that the reporting cannot be shaped
by the outcome. It contains no findings and no example values.**

### 10.1 What will be reported, in order

1. **Gate 0.** Read length and platform of PRJNA1120954; per-locus spanning
   depth across isolates; paralogous copy count of each array-bearing HET gene;
   number of control loci passing §5.5 per class. **If read length or depth
   fails, that is the result** and is reported with the sequencing specification
   a test would require.
2. **Locus inventory.** Array loci in the *S. sclerotiorum* reference with their
   unit count, unit-length distribution, purity and distinct-unit count; the
   matched control set with the full matching table; the recorded context
   variables.
3. **Clonal structure.** The rebuilt lineage assignment, the distance
   distribution it came from, and its agreement or disagreement with the
   conjecture's 7 lineages. Where it disagrees, the rate test under **both**
   assignments.
4. **Aim 1.** Per locus: in-frame, out-of-frame and shuffled-order junction
   counts; array-overlapping depth; and the supported / not-supported /
   indeterminate call by §5.6.
5. **Array genotypes.** Per isolate and locus: adjacency multiset, spanning
   depth, supporting read pairs for each non-parental adjacency, parental
   support fraction. Released as data, for negative calls as well as positive.
6. **Detection probability.** The simulated per-locus distribution for each
   arm, with the overlap test of §6.4.
7. **Aim 2.** Change counts and exposures per arm; ρ̂ per locus-branch and per
   unit-branch; RR̂ or its one-sided upper bound by §6.3, with detection
   uncertainty carried through; the exact test result; the secondary regression
   and its overdispersion check.
8. **Aim 3a**, if reached: the association test and its relatedness-stratified
   permutation null.
9. **Verdicts V1 and V2, separately.**

### 10.2 The form the principal result will most likely take

Our own power analysis (§6.5) says the panel as published cannot support a
verdict on H1. The expected principal result is therefore **an upper bound on
the rate ratio plus the material a decisive test requires**, not a point
estimate and not a rejection. This was registered in advance as a complete
result, and reporting it as such — rather than presenting a null as a refutation
or hunting for a subset that reaches significance — is the point of having
registered it.

### 10.3 The question we cannot answer and the catalogue can

The catalogue entry does not state **how many array loci the two observed
changes were distributed across**. The difference decides the experiment:

- If both fell on **one** locus and the genome carries several, genotyping the
  rest multiplies exposure for the price of a genome scan, and brings the
  detectable ratio to 3.3× on the existing panel.
- If the two changes already span **every** array locus in the genome, that route
  is closed: more loci then mean a lower per-locus rate rather than more
  exposure, and the detectable ratio becomes unreachable at every locus count
  (`log/power_c092_aim1.txt`, RESULT 1, right-hand columns).

This question goes to the catalogue maintainers, and Gate 0 settles how many
array loci the *S. sclerotiorum* genome carries.

---

## 11. Discussion

**Placeholder. No findings exist to discuss.** Written now only to fix which
claims each outcome does and does not license, so that the interpretation cannot
be enlarged after the fact.

### 11.1 The decision rule, fixed in advance

From `hypothesis.md` §7–§8 and Revision 1:

| Outcome | What may be concluded |
|---|---|
| Array rate exceeds Class N at ≥ 3× with adequate power | The diversification claim is supported in this organism. Aims 2 and 3 are justified. |
| No excess over Class N, with adequate power | The claim fails: array variation is ordinary repeat instability, and the catalogue entry should say so. |
| Excess over Class C but not Class N | A finding about selection on coding repeats generally, **not** about one-codon exons. |
| Power inadequate (expected) | An upper bound and a specification of what would settle it. **A complete result, not a failure.** |
| Changes trace to paralogous copies or low-depth loci | The published variation is an artefact. |
| Array not in frame to HET, with sufficient depth | The protein-level claim fails for *S. sclerotiorum*. |

### 11.2 Alternative explanations, pre-committed

Registered before data so they cannot be invented afterwards to rescue a result:
paralogue mis-mapping (addressed by §5.1 step 3); heterokaryosis (by rule R2 and
by consistency across independent cultures); detection-power asymmetry (by §6.4
and matching criterion 4); culture passage history (declared as a limitation for
public panels, **removed by design** in ascospore families, §3.4); selection on
the encoded segment rather than elevated mutation (by the Class N / Class C
split).

### 11.3 Boundaries of any claim this study can make

- **Translation.** Ribosome profiling of *S. sclerotiorum* during infection is
  not available and is outside this scope. Aim 1 can show that an in-frame,
  array-spanning transcript exists and is abundant; it **cannot prove
  translation**. The conjecture's own evidence on this point rests on two short
  arrays in two other species, one of them with an inconclusive follow-up test.
- **Array length.** Not measurable from short reads (§4.4). Claims about *how
  many* units changed require long reads.
- **One species.** A result in *S. sclerotiorum* bears on the conjecture's
  *Sclerotinia* evidence. The conjecture's cross-genus scans are not tested here.
- **Homothally.** Ascospore families are near-isogenic, a strength for the rate
  comparison and a weakness for any claim about population-level diversity; no
  such claim is drawn from them.
- **Evidence versus truth.** V1 and V2 are reported separately and never merged.

### 11.4 Why a negative result is worth publishing

A catalogue of machine-generated conjectures is only useful if the tests
reported back include the ones that failed. The conjecture named its own weak
point and supplied one mismatched control against it; a properly matched control,
reported in whichever direction it falls, is the contribution. If the arrays turn
out to change no faster than matched repeats, that is a finished result about a
real biological question and it should appear with the same care as a
confirmation.

---

## 12. For proposal reuse — aims, timeline, resources

Condensed for a proposal's project-description and budget-justification
sections.

### 12.1 Specific aims

> **Aim 1. Determine whether one-codon-exon arrays are spliced in frame to the
> HET domain during infection in *Sclerotinia sclerotiorum*.** Using
> infection-stage RNA sequencing in hand, count spliced array-to-HET junctions
> in all three reading frames against shuffled-order controls. *Outcome:* the
> conjecture's protein-level claim either has an object in this organism or it
> does not. *Asymmetric gate:* only a negative with sufficient depth is evidence
> against.
>
> **Aim 2. Measure the rate of array change against tandem repeats matched on
> unit length, unit count and purity, in the same genomes and isolates.** This
> tests the conjecture's own stated weak point, which its single mismatched
> control cannot. *Outcome:* a rate ratio, or an upper bound plus the material a
> decisive test needs. Both are publishable; the latter is the likelier and was
> registered as a complete result.
>
> **Aim 3. Determine whether array length relates to mycelial compatibility.**
> (3a) Correlative, on a compatibility-typed panel in hand, controlling for
> relatedness — a deliberate off-ramp. (3b) Causal, by an allelic series at the
> native locus, conditional on Aims 1 and 2 and on 3a.

### 12.2 Timeline

| Phase | Work | Depends on | Indicative duration |
|---|---|---|---|
| P1 | Gate 0; array and control locus discovery | — | 1 month |
| P2 | **Aim 1** splicing and frame, own RNA sequencing | P1 locus discovery | 1–2 months |
| P3 | Aim 2 detection simulation and rate test, or bound | P1 | 2–3 months |
| P4 | Structural prediction across array lengths | P2 | 1 month |
| P5 | Ascospore families raised and sequenced | P2, P3 | 6–9 months |
| P6 | Aim 3a on the typed panel | P3, P4 | 2 months |
| P7 | Aim 3b strain construction and compatibility testing | all above | 12–18 months |

P2 is now first, ahead of P3; P3 is the first deliverable on the conjecture's
central claim; P7 is explicitly conditional and is not promised. Durations are
indicative planning figures, not commitments.

### 12.3 What each aim needs

| Aim | Compute | Material | Bench time |
|---|---|---|---|
| Gate 0 | Modest: metadata, one reference scan, profile search | None | None |
| Aim 1 | Moderate: splice-aware mapping plus *de novo* assembly of RNA already held | None — data in hand | None |
| Aim 2 | **The heaviest step:** download and map 48 isolate read sets, plus per-locus read simulation across ~60+ loci × 48 isolates. SLURM arrays at ≤ 8 concurrent tasks; storage for raw reads the main constraint | PRJNA1120954, public | None |
| Aim 2 extension (ascospores) | Mapping of 50–200 progeny, same pipeline | Sclerotia from panel isolates; sequencing of 50–200 progeny plus deep parental reference — **the main new cost** | ~2 months to raise families; ~1 month isolation and extraction |
| Aim 3a | Light: association test with stratified permutation | Typed panel and its sequencing, in hand | None |
| Aim 3b | Light | Synthesised array segments; transformation reagents; tester strain set; long-read verification of each construct | **Substantial**: construct assembly, transformation, homokaryon purification, replicated blind compatibility scoring |
| AlphaFold 3 | GPU hours on MSI, as installed | None | None |

Existing infrastructure: MSI cluster account; AlphaFold 3 installed and running;
`pu_bcss_ortholog` *Sclerotinia*–*Botrytis* ortholog pipeline; compatibility-typed
isolate panel with whole-genome sequencing; infection-stage RNA sequencing;
protoplast transformation and fusion polymerase chain reaction experience from
targeted *Fusarium* work.

**The honest budget headline:** Aims 1 and 2 need compute and public data, not
money. The decisive version of Aim 2 needs **sequencing of 50–200 ascospore
progeny**, which is the single item that converts a bounded result into a
verdict, and is far cheaper than the 208 field isolates the public-panel route
would require. Aim 3b needs bench access beyond the current degree and is
scheduled as a postdoctoral or collaborative component.

---

## 13. Data, code and reporting

All analysis code, parameters and logs: `pu_conjecturelab`,
`conjectures/c092_het_one_codon_exons/`. The pre-registration and its dated
revision were committed before any data were examined. Array genotypes with
read-level support, the matched control set with its matching table, and
per-locus detection probabilities are released whichever way the result falls.

Results are returned to the catalogue maintainers in either direction, stating
plainly which parts reproduced, which did not, and which remain untested, and
including the question in §10.3.

## 14. Scope and attribution

Conjecture 92 was published by Anthropic in the Claude Conjectures catalogue and
is quoted here briefly with links to the source entry. The catalogue states that
its entries are candidate discoveries that have not been peer reviewed. Nothing
in this manuscript should be read as a claim that the conjecture is established.
All analysis design, controls, thresholds, decision rules and conclusions are
the author's own. This work is not affiliated with or endorsed by Anthropic.

---

## References

[Buard *et al.* 1998]: https://pmc.ncbi.nlm.nih.gov/articles/PMC1170686
[Legendre *et al.* 2007]: https://genome.cshlp.org/content/17/12/1787
[Halman *et al.* 2024]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11602959/

- Buard J, Bourdet A, Yardley J, Dubrova Y, Jeffreys AJ (1998) Influences of
  array size and homogeneity on minisatellite mutation. *EMBO Journal*
  17:3495–3502. <https://pmc.ncbi.nlm.nih.gov/articles/PMC1170686>
- Chitrampalam P, Inderbitzin P, Maruthachalam K, Wu B-M, Subbarao KV (2013) The
  *Sclerotinia sclerotiorum* mating type locus (MAT) contains a 3.6-kb region
  that is inverted in every meiotic generation. *PLoS ONE* 8(2):e56895.
  <https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0056895>
- Halman A, Lonsdale A, Oshlack A (2024) Analysis of tandem repeats in
  short-read sequencing data: from genotyping known pathogenic repeats to
  discovering novel expansions. *Current Protocols*, doi:10.1002/cpz1.70010.
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC11602959/>
- Legendre M, Pochet N, Pak T, Verstrepen KJ (2007) Sequence-based estimation of
  minisatellite and microsatellite repeat variability. *Genome Research*
  17:1787–1796. <https://genome.cshlp.org/content/17/12/1787>
- Claude Conjectures catalogue, entry 92. <https://conjectures.claude.com/c/92>
