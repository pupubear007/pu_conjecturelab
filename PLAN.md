# pu_conjecturelab — Research Plan

Independent, reproducible tests of candidate discoveries from Anthropic's
**Claude Conjectures** catalogue (<https://conjectures.claude.com>).

Maintainer: Hsuan-Fu Wang (王宣富) · Plant Pathology, University of Minnesota
Plan version: 1.1 · 2026-12-30

---

## 1. Purpose

The Claude Conjectures catalogue holds 270 candidate discoveries in biology
(as of 2026-12-30). Each is generated from reanalysis of public data, is
explicitly **not peer reviewed**, and carries its own stated limitations.
Most are unclaimed: none of the three targets below had `being_tested: true`
when this plan was written.

This repository does one thing: **take a small number of conjectures that fall
inside my actual area of competence and test them properly** — computationally
first, at the bench where a computation cannot settle the question.

What this repository is *not*:

- not a mirror or index of the catalogue
- not a commentary blog on conjectures I cannot test
- not affiliated with or endorsed by Anthropic

## 2. Rules of engagement

These rules exist so that a reader can tell a real test from a plausible story.

1. **Pre-register before analysing.** Each target gets a `hypothesis.md`
   written *before* any new data is touched, stating the prediction, the
   decision rule, and what result would make me abandon the conjecture.
   Committed and timestamped first; no edits after data are seen (revisions
   go in a new, dated section).
2. **State every fixed number.** For each cut-off, threshold or parameter in
   any script: what it is, why that value (or that it is a guess), the range
   of conditions it is valid over, and the check that shows it behaves.
   Thresholds are reasoned backwards from the final decision criterion, not
   picked for convenience.
3. **Negative results are the product.** A conjecture that fails a fair test
   is a finished result and gets written up with the same care as one that
   survives. The repository's value is destroyed if only confirmations appear.
4. **Reproducible from the raw accession.** Every analysis starts from public
   accession numbers and ends in a script that another person can run. No
   intermediate file enters a conclusion unless a committed script produced it.
5. **Carry the error through.** Uncertainty is propagated to the final number,
   not reported only at the step where it was measured.
6. **Separate "the conjecture's evidence reproduces" from "the conjecture is
   true."** These are two distinct claims and get two distinct verdicts.
7. **Controls before conclusions.** Each conjecture's own stated limitation
   is the first thing I try to make true, not the last.

## 3. What I can actually bring to this

| Capability | Detail |
|---|---|
| *Sclerotinia sclerotiorum* isolate panel | Multi-isolate screening panel (published in *Plant Health Progress*); isolates in hand |
| Whole-genome sequencing | Own *S. sclerotiorum* WGS data on MSI |
| RNA sequencing | Own infection-stage RNA-seq (dissertation Chapter 3); experienced with reanalysis of public runs |
| Comparative genomics | `pu_bcss_ortholog` — *S. sclerotiorum* ↔ *Botrytis cinerea* ortholog pipeline, already running on MSI |
| Protein structure prediction | AlphaFold 3 installed and running on MSI |
| Fungal genetics at the bench | Targeted *Fusarium* mutants by protoplast transformation and fusion polymerase chain reaction (fusion PCR) |
| Controlled-environment pathology | Growth chamber and greenhouse infection assays |
| Compute | Minnesota Supercomputing Institute (MSI) cluster account |

The selection below follows from that table. A conjecture qualifies only if
I hold the organism, the data type, or the assay it turns on.

## 4. Selection criteria

A conjecture enters this repository only if all four hold:

- **C1 — Competence.** It sits in filamentous fungal genetics, plant–microbe
  interaction, or an analysis type I run routinely.
- **C2 — Decidability.** A defined computation or experiment can move it, not
  merely add commentary.
- **C3 — Public data exist**, or I already hold the material.
- **C4 — Unclaimed**, or no duplicate effort is visible.

## 5. Targets

### Tier 1 — Conjecture 92

> *Tandem arrays of one-codon exons may encode a variable segment in fungal
> proteins with the HET cell-death domain.*
> <https://conjectures.claude.com/c/92>

**Why this one is first.** The conjecture's own evidence already runs through
my two organisms. Its strain-variation section reports that arrays differed in
51 of 70 *Sclerotinia* strain pairs whose flanking 2.1 kb were identical, and
that across seven clones of *S. sclerotiorum* (48 isolates) the array changed
twice — once losing one codon, once about eight. Its ribosome-profiling
section rests on *Fusarium graminearum* (32 footprints crossing array splice
junctions) and *Neurospora crassa* (22). I have an *S. sclerotiorum* isolate
panel, WGS of those isolates, and hands-on experience making targeted mutants
in *Fusarium*. Very few people hold all three.

**The conjecture's own stated weak point** is the one I can attack directly:
array variation may reflect ordinary repeat instability rather than a
dedicated diversification mechanism, and the single comparison available —
the *Macrophomina phaseolina* array changing about as often as an intron-free
ankyrin repeat in the same clone — does not settle it.

**Work plan.**

*Order revised 2026-12-30 (see `conjectures/c092_het_one_codon_exons/hypothesis.md`
Revision 1): **92-C runs first.** It uses RNA sequencing already on the cluster,
needs no download, and decides whether the conjecture's protein-level claim has
an object in this organism before any effort goes into the rate test. The gate
is asymmetric — only a negative with sufficient transcript depth counts as
evidence against, because the conjecture itself reports a median of just 10% of
short reads fully spliced in frame.*

- **92-A (computational).** Genotype the HET-upstream arrays across my
  own *S. sclerotiorum* WGS isolates and the public clonal panels. Report
  per-isolate exon counts with read-level support, not assembly consensus
  alone, because a tandem array is exactly where an assembler collapses
  repeats. Note, established in Revision 1: **short reads cannot give an exon
  count at all** (an array of 8–27 units spans 390–1,320 nt, which no read or
  standard fragment spans), so this step reads exon *adjacency*, and every
  length statement from short reads is a lower bound.
- **92-B (the rate control the conjecture lacks).** Within the same isolates,
  measure the change rate of the one-codon-exon arrays against a matched set
  of tandem repeats in the same genomes, matched on **unit length, unit count
  and purity** — the three published predictors of repeat variability — and on
  the number of distinct unit sequences. *Revised in Revision 1: guanine-cytosine
  content is recorded rather than matched, because it is not a predictor of
  repeat variability and matching on it shrinks the control set and costs power.* This is the comparison that distinguishes a
  dedicated mechanism from generic repeat slippage, and one organism with a
  real clonal panel is enough to make it. *Prediction if the conjecture is
  right:* arrays change measurably faster. *If they change at the same rate,
  the diversification claim fails* — and that is a publishable result.
- **92-C (translation) — RUNS FIRST.** Test whether the spliced array is in
  frame with the HET domain in my own infection-stage RNA-seq, using long
  contigs rather than short reads where possible, since the conjecture reports
  only a median 10% of short reads per gene fully spliced in frame. Thresholds
  fixed in Revision 1 §R1.2: a locus counts as supported at ≥ 10 in-frame
  junctions, and depth suffices to have *seen* in-frame splicing at ≥ 100
  array-overlapping reads — below that, absence of evidence is not evidence of
  absence and the locus is reported as indeterminate.
- **92-D (structure).** AlphaFold 3 predictions of the HET protein with
  arrays of differing exon count, asking whether added or removed single
  amino acids sit on a surface that could plausibly take part in recognition,
  or are buried. A buried position would weaken the recognition story.
- **92-E (bench, only if A–C survive).** The conjecture's own follow-up asks
  whether gaining or losing one-codon exons changes which strains a fungus
  rejects as foreign. Protoplast transformation with fusion-PCR constructs
  differing by single codons, then vegetative compatibility tests between
  otherwise isogenic strains. This is the step that turns correlation into
  cause, and it is the step most groups cannot take.

**Definition of done.** A verdict on 92-B regardless of direction, with the
array genotypes and the matched-repeat control released as data. *Revision 1
qualifies this: the power calculation shows that PRJNA1120954 alone cannot
support a verdict — its power ceiling is 0.78–0.85 against any alternative
whatever — so the registered deliverable on that panel is an upper bound on the
rate ratio plus the material a decisive test needs. A verdict requires either
more array loci or a single-sclerotium ascospore family of 50–200 progeny.*

### Tier 2 — Conjecture 157

> *A deaminase secreted by some* Colletotrichum *fungi may edit the mRNA of
> walnut and other hosts.*
> <https://conjectures.claude.com/c/157>

**Why.** This is an infection-stage RNA-seq reanalysis problem, which is
precisely my dissertation Chapter 3 skill set, and it needs no new material.
It also has an obvious extension into my own system: does *S. sclerotiorum*,
a broad-host-range necrotroph, carry a secreted deaminase of the same kind,
and does its own infection RNA-seq show clustered cytidine-to-uridine changes
in host messenger RNA?

**Work plan.**

- **157-A.** Reproduce the primary signal from the stated accession
  (walnut, PRJNA612972): clustered cytidine-to-uridine changes at the middle
  cytidine of CCC and CCU motifs, with the guanosine-to-adenosine control at
  reverse-complement motifs, and the plastid and fungal RNA controls. Either
  the 0.1% → 5–6% rise reproduces from raw reads or it does not.
- **157-B.** Attack the conjecture's stated limitation: the changes may arise
  in breached or dying cells rather than living ones, and the depletion of
  newly created stop codons expected in living cells was *not* seen in
  walnut, blueberry, pepper, or late-stage lupin. Test the living-cell
  prediction across more host–strain pairs before accepting the editing
  interpretation.
- **157-C (extension into my system).** Search *S. sclerotiorum* and
  *B. cinerea* genomes for YwqJ-like deaminases using `pu_bcss_ortholog`, and
  if any are found and expressed, apply the same motif analysis to soybean
  and oilseed rape infection RNA-seq. The conjecture notes that *Fusarium*-
  infected wheat showed many *types* of RNA–DNA difference rather than one
  clean motif, so a negative result here is informative rather than empty.

**Definition of done.** A reproduction report on 157-A plus the
*Sclerotinia*/*Botrytis* deaminase survey, published either way.

### Tier 3 — Conjecture 239

> *Some root bacteria may use T-DNAs tipped with telomere repeats to transform
> fungi in nature.*
> <https://conjectures.claude.com/c/239>

**Why, and why third.** One strand of its evidence comes from RNA of
**fungus-rich dead oilseed rape stems** — which is the overwintering niche of
*S. sclerotiorum*, the subject of my dissertation. I may be able to identify
the eukaryote doing the splicing, which the conjecture explicitly leaves
unidentified. But the question is mainly bacterial genomics rather than
fungal genetics, so it is a side project, not a commitment.

**Work plan.** Screen *S. sclerotiorum* genome assemblies, including my own,
for transferred-DNA-like inserts flanked by TTAGGG telomere repeats, and
check whether the spliced transcripts reported from dead oilseed rape stems
can be assigned to a *Sclerotinia* genome. Priority: opportunistic, after
Tier 1 and Tier 2.

### Watch list (titles only — not yet assessed in detail)

Catalogue entries inside or near my field, kept for later triage:

| № | Title (abbreviated) |
|---|---|
| 66, 67 | Fungal mitochondrial code: AGU/AGC split; valine tRNAs skipping stop codons |
| 100 | Double-stranded RNA viruses of plants may have host-spliced introns — adjacent to mycovirus work in *Sclerotinia* |
| 117 | Fungal helicases near chromosome ends may also carry a tyrosine recombinase fold |
| 122 | A third spliceosome in corals, early-diverging fungi, social amoebae |
| 150 | Group I intron-like elements splicing onto fungal and protist RNAs |
| 171 | A *Beauveria* deaminase editing host fat-body mRNA — companion to 157 |
| 175 | Fungal spliceosomal introns that may catalyse their own splicing |
| 198 | *Neurospora* recombination hot-spot genes as homing-endonuclease relatives |
| 217 | Microbe-induced land-plant proteins related to bacterial anti-phage proteins |
| 223 | An oomycete and diatom deaminase containing a CARF relative |
| 254 | *Mortierellaceae* soil fungi transcribing bacterial injection-system needle genes |

## 6. Repository layout

```
pu_conjecturelab/
├── PLAN.md                     # this file
├── README.md
├── PROGRESS.md                 # running record — updated every session
├── conjectures/
│   └── c092_het_one_codon_exons/
│       ├── hypothesis.md       # pre-registered, before any analysis
│       ├── data/               # accessions and checksums only, no large files
│       ├── scripts/            # analysis, one step per script
│       ├── log/                # all job and run logs
│       └── REPORT.md           # verdict, including negative verdicts
├── common/                     # shared helpers
└── docs/
```

## 7. Conventions

Carried over from my other repositories so that scripts here behave the same:

- Cluster job output and logs go to a `log/` folder, never beside the data.
- SLURM array jobs run at most **8 concurrent tasks**.
- Any workflow that must be synced from laptop to MSI states the `rsync`
  command **first**, before the commands that depend on it.
- Every fixed number in a script is documented per rule 2 of section 2, with the
  authoritative copy kept in one file per conjecture
  (`conjectures/<id>/parameters.json`) rather than scattered through the code,
  following the `budgets.json` pattern used in `pu_ue5quality`. Where a script
  and that file disagree, the file is correct and the script is stale.
- Terms and acronyms are spelled out on first use.

## 8. Milestones

*Order revised 2026-12-30. The translation gate and the power calculation moved
ahead of the rate test; see `PROGRESS.md` for the current milestone table, which
is authoritative.*

| Stage | Output |
|---|---|
| M0 | This plan, repository skeleton, conventions — *done at v1.0* |
| M1 | `c092/hypothesis.md` pre-registered and committed — *done* |
| M1c | Power calculation, revised control definition, manuscript draft — *done* |
| M2 | Gate 0: read length, depth, array copy number, control locus count |
| M3 | **92-C translation gate** — in-frame splicing to HET from own RNA sequencing |
| M4 | 92-A array adjacency genotypes across own and public *Sclerotinia* isolates |
| M5 | 92-B matched-repeat rate control → **bound or verdict** |
| M6 | 92-D structural predictions; decide whether 92-E bench work is justified |
| M7 | 157-A reproduction report from PRJNA612972 |
| M8 | 157-C *Sclerotinia*/*Botrytis* deaminase survey |

M3 is the cheapest gate and runs first. M5 is the first result on the
conjecture's central claim, and on the power analysis it will be a bound rather
than a verdict unless the array-locus count or an ascospore family enlarges the
exposure.

## 9. Reporting

Results go back to the catalogue maintainers whichever way they fall, and each
report states plainly which parts reproduced, which did not, and which remain
untested. Where a result is substantial enough to stand alone, it is written
up for a journal with the conjecture cited as the stated origin of the
hypothesis.

## 10. Attribution and scope

The conjectures tested here were published by Anthropic in the Claude
Conjectures catalogue and are reproduced only as short quotations with links
to the source entry. The catalogue states that its entries are candidate
discoveries that have not been peer reviewed; nothing in this repository
should be read as a claim that any conjecture is established. All analysis
code, data selections, controls, errors and conclusions in this repository
are my own.
