# pu_conjecturelab

Independent, reproducible tests of candidate discoveries from Anthropic's
[Claude Conjectures](https://conjectures.claude.com) catalogue.

Maintained by **Hsuan-Fu Wang** (王宣富) — Plant Pathology, University of Minnesota.

## What this is

The Claude Conjectures catalogue holds candidate biological discoveries
generated from reanalysis of public data. They are **not peer reviewed**, and
each entry carries its own stated limitations.

This repository takes a small number of conjectures that fall inside filamentous
fungal genetics and plant–microbe interaction — where I hold the organisms, the
data, or the assays — and tests them properly. Computationally first; at the
bench where a computation cannot settle the question.

**Negative results are the product.** A conjecture that fails a fair test is a
finished result here, written up with the same care as one that survives.

## Current targets

| № | Conjecture | Status |
|---|---|---|
| [92](https://conjectures.claude.com/c/92) | Tandem arrays of one-codon exons may encode a variable segment in fungal HET cell-death domain proteins | Tier 1 — active |
| [157](https://conjectures.claude.com/c/157) | A secreted *Colletotrichum* deaminase may edit host plant mRNA | Tier 2 — queued |
| [239](https://conjectures.claude.com/c/239) | Some root bacteria may transform fungi with telomere-tipped T-DNA | Tier 3 — opportunistic |

Each is tested against its own stated limitation first, not last.

## Read next

- **[conjectures/c092_het_one_codon_exons/MANUSCRIPT.md](conjectures/c092_het_one_codon_exons/MANUSCRIPT.md)**
  — **pre-data manuscript draft** for the Tier 1 target. Methods at protocol
  level, statistics written out as equations, Results and Discussion as explicit
  placeholders carrying no findings, and an aims/timeline/resources section.
- **[conjectures/c092_het_one_codon_exons/hypothesis.md](conjectures/c092_het_one_codon_exons/hypothesis.md)**
  — the pre-registration, committed before any data were examined, plus a dated
  Revision 1 that does not overwrite it.
- **[conjectures/c092_het_one_codon_exons/parameters.json](conjectures/c092_het_one_codon_exons/parameters.json)**
  — every fixed number with its value, its reason or an admission that it is a
  guess, its range of validity and its check. The single source of truth.
- **[conjectures/c092_het_one_codon_exons/design_notes.md](conjectures/c092_het_one_codon_exons/design_notes.md)**
  — why control repeats are matched on unit length, unit count and purity; what
  short reads can and cannot settle; the ascospore internal control.
- **[PROPOSAL.md](PROPOSAL.md)** — the research proposal: three aims on whether
  one-codon-exon arrays generate self/nonself diversity in *Sclerotinia
  sclerotiorum*. Carries a dated note on what the power analysis changed.
- **[PLAN.md](PLAN.md)** — scope, rules of engagement, selection criteria, the
  other targets.
- **[PROGRESS.md](PROGRESS.md)** — running record of what has been done.

## Method, in short

1. Pre-register the prediction and the decision rule before touching data.
2. Document every fixed threshold: its value, the reason for it, its range of
   validity, and the check that shows it behaves.
3. Start from public accession numbers; end in a script someone else can run.
4. Report "the evidence reproduces" and "the conjecture is true" as two
   separate verdicts.

## Attribution

Conjectures are quoted briefly and linked to their source entries. Nothing here
should be read as a claim that any conjecture is established. All analysis code,
data selections, controls and conclusions are my own. Not affiliated with or
endorsed by Anthropic.
