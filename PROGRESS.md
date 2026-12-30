# Progress record

Running record so that finished goals are not redone. Newest entry at the top.
Review this file from the start before listing what is open or missing.

## Status summary

| Milestone | Description | State |
|---|---|---|
| M0 | Plan, repository skeleton, conventions | **done** 2026-12-30 |
| M1 | Conjecture 92 pre-registration committed before any data seen | **done** 2026-12-30 |
| M1b | Research proposal, three aims | **done** 2026-12-30 |
| M2 | Gate 0 — read length, depth, array copy number, control locus count | open — protocol written, needs a run on MSI |
| M3 | Aim 1 Stage 1 power analysis | blocked by M2 |
| M4 | Aim 1 Stage 2 test or bound → **first verdict** | blocked by M3 |
| M5 | Aim 2 splicing and frame from own RNA sequencing | blocked by M2 (locus discovery) |
| M6 | Aim 2 AlphaFold 3 predictions across array lengths | blocked by M5 |
| M7 | Aim 3a array length vs mycelial compatibility group | blocked by M4, M6 |
| M8 | Aim 3b strain construction | conditional, not promised |

Documents in force: [`PLAN.md`](PLAN.md) (scope and rules),
[`PROPOSAL.md`](PROPOSAL.md) (the three aims),
[`conjectures/c092_het_one_codon_exons/hypothesis.md`](conjectures/c092_het_one_codon_exons/hypothesis.md)
(pre-registration — thresholds and decision rules; do not change a parameter
anywhere else without dating a change there first).

## Open questions, in the order they block work

1. **Does PRJNA1120954 have reads of 150 bp or longer?** Unverified — NCBI is
   not reachable from the drafting environment. This is Gate 0 step 1 and it
   decides whether Aim 1 is possible on public data at all. Commands are in
   `conjectures/c092_het_one_codon_exons/scripts/README.md`.
2. **How many paralogous copies of the array-bearing HET gene does the
   *S. sclerotiorum* reference carry?** More than one makes cross-copy
   mis-mapping a live confound.
3. **Are there ≥ 30 control loci meeting the §5 matching criteria**, split
   across Class N (intronic/intergenic) and Class C (coding)? Fewer leaves the
   control arm underpowered.
4. **Which of my own whole-genome-sequenced isolates are clonal relatives?**
   Not blocking: PRJNA1120954 is already clone-resolved, so Aim 1 can start on
   public data alone. Own isolates matter for Aim 3a, where compatibility
   typing is the variable of interest.
5. **Are long reads available for any isolate?** Would resolve array exon counts
   directly rather than by adjacency inference. Not required; the Aim 1 design
   is deliberately assembly-free and short-read-compatible.

## Log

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
