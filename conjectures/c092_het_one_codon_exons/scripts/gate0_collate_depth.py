#!/usr/bin/env python3
"""Collate the per-isolate depth tables and give the G0.2 verdict.

    cat data/depth/*_summary.tsv | grep -v '^run' > log/gate0_03_depth_all.tsv
    python3 scripts/gate0_collate_depth.py log/gate0_03_depth_all.tsv

G0.2 asks for >= 20x spanning depth in >= 40 of the isolates, per locus. This
reports it per locus and in total, and then feeds the measured depth into
detection_c092_gate0.py so the detection figure stops resting on the mean depth
implied by a published yield.
"""

import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MIN_DEPTH = 20
# WHY: parameters.json -> change_calling.minimum_spanning_depth. At 20x the
#      chance of missing a true non-parental order, under the 3-read rule, is
#      below 1% under a binomial model.
# RANGE: per locus.
# CHECK: this script reports the distribution, so the criterion's effect on the
#      locus count is visible rather than asserted.

MIN_ISOLATES = 40
# WHY: parameters.json -> change_calling.minimum_spanning_depth, range field:
#      ">= 40 of 48 isolates". *** THIS FIGURE IS TIED TO A PANEL OF 48 AND THE
#      PANEL MAY BE 181. *** Kept as an absolute count here, and the fraction is
#      printed beside it, so whichever reading the registration settles on can
#      be read off. Raising it is a change to the registration.
# RANGE: 1 to the panel size.
# CHECK: both the count and the fraction of isolates passing are reported.


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    rows = []
    for line in open(sys.argv[1]):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or f[0] == "run":
            continue
        rows.append((f[0], f[1], float(f[2]), float(f[3]), float(f[4])))

    if not rows:
        print("no rows read from %s" % sys.argv[1])
        return 1

    isolates = sorted(set(r[0] for r in rows))
    per_locus = defaultdict(list)
    for run, locus, d_all, d_uniq, frac in rows:
        per_locus[locus].append((run, d_all, d_uniq, frac))

    print("Gate 0 step 3 -- spanning depth, collated")
    print("=" * 78)
    print()
    print("isolates measured   %d" % len(isolates))
    print("loci measured       %d" % len(per_locus))
    print("criterion           >= %dx unique-mapping depth in >= %d isolates"
          % (MIN_DEPTH, MIN_ISOLATES))
    print()

    passing, failing = [], []
    for locus, entries in sorted(per_locus.items()):
        n_ok = sum(1 for _, _, d_uniq, _ in entries if d_uniq >= MIN_DEPTH)
        (passing if n_ok >= MIN_ISOLATES else failing).append((locus, n_ok, entries))

    print("loci meeting G0.2   %d" % len(passing))
    print("loci excluded       %d  (excluded, NOT scored -- hypothesis.md G0.2)"
          % len(failing))
    print()
    print("VERDICT: %s" % ("PASS" if passing else
                           "FAIL -- no locus has enough depth; report that as the result"))
    print()

    arrays = [p for p in passing if p[0].startswith("array")]
    print("of the loci that pass, %d are arrays and %d are controls"
          % (len(arrays), len(passing) - len(arrays)))
    if not arrays:
        print("  NO ARRAY LOCUS HAS SUFFICIENT DEPTH. The rate test has no numerator")
        print("  arm. That is a complete, reportable result under hypothesis.md")
        print("  section 4, and it is not a failure of the work.")
    print()

    all_uniq = sorted(d for _, _, d, _ in
                      [(a, b, c, d) for entries in per_locus.values()
                       for a, b, c, d in entries])
    if all_uniq:
        print("unique-mapping depth across every locus and isolate:")
        print("  min %.1fx   median %.1fx   max %.1fx"
              % (all_uniq[0], all_uniq[len(all_uniq) // 2], all_uniq[-1]))
        print()
        print("  PUT THE MEDIAN INTO detection_c092_gate0.py. That script currently")
        print("  reads detection off the mean depth implied by a published yield,")
        print("  which is a ceiling. This is the real per-locus spanning depth, and")
        print("  at the ladder it prints you can read the detection ceiling straight")
        print("  off the median above.")
    print()

    fractions = [frac for entries in per_locus.values() for _, _, _, frac in entries]
    if fractions:
        fractions.sort()
        low = sum(1 for f in fractions if f < 0.9)
        print("fraction of reads mapping uniquely at a locus:")
        print("  median %.3f   lowest %.3f" % (fractions[len(fractions) // 2], fractions[0]))
        print("  locus-isolate pairs below 0.90: %d of %d" % (low, len(fractions)))
        if low:
            print()
            print("  A locus where the unique fraction is well below 1 is a locus where")
            print("  reads can place against another copy. That is the G0.3 mis-mapping")
            print("  confound showing up as a number. The per-locus detection")
            print("  simulation of Gate 0 step 5 must include those other copies in its")
            print("  reference, or it will report a detection probability the real")
            print("  pipeline cannot achieve.")
    print()

    if failing:
        print("Excluded loci, worst first:")
        for locus, n_ok, entries in sorted(failing, key=lambda x: x[1])[:20]:
            med = sorted(d for _, _, d, _ in entries)
            print("  %-34s %3d isolates at depth, median %.1fx"
                  % (locus, n_ok, med[len(med) // 2]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
