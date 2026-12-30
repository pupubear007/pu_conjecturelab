# Progress record

Running record so that finished goals are not redone. Newest entry at the top.
Review this file from the start before listing what is open or missing.

## Status summary

| Milestone | Description | State |
|---|---|---|
| M0 | Plan, repository skeleton, conventions | **done** (2026-12-30) |
| M1 | `c092/hypothesis.md` pre-registered and committed | open |
| M2 | 92-A array genotypes, own + public *Sclerotinia* isolates | open |
| M3 | 92-B matched-repeat rate control → first verdict | open |
| M4 | 157-A reproduction from PRJNA612972 | open |
| M5 | 157-C *Sclerotinia*/*Botrytis* deaminase survey | open |
| M6 | 92-D structural predictions; decide on 92-E bench work | open |

## Open questions to settle before M1

- Which of my *S. sclerotiorum* whole-genome sequencing isolates are clonal
  relatives? The 92-B rate control needs a clonal set, not merely a diverse one.
- Are long reads available for any of my isolates? Short reads alone may not
  resolve array exon counts.
- Which matched intron-free tandem repeats will serve as the 92-B control, and
  on what basis are they matched (unit count, guanine-cytosine content, locus
  context)? This must be fixed *before* genotyping, not after.

## Log

### 2026-12-30 — repository opened

- Retrieved the Claude Conjectures catalogue (270 entries as of this date) and
  filtered it for fungal and plant–microbe entries.
- Assessed three candidates in detail. None had `being_tested: true` at the
  time of checking: 92, 157, 239.
- Selected conjecture 92 as Tier 1: its own evidence already runs through
  *Sclerotinia sclerotiorum* and *Fusarium graminearum*, and its stated weak
  point (array variation may be ordinary repeat instability) is directly
  testable with an isolate panel I hold.
- Wrote `PLAN.md` v1.0 and `README.md`.
- Nothing analysed yet. No data touched.
