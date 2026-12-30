#!/usr/bin/env python3
"""Power, recomputed with what Gate 0 has actually measured.

Does not replace power_c092_aim1.py or its committed output. It imports that
script's functions unchanged and re-evaluates them at the measured values, so
the two outputs can be compared line for line and the difference is attributable
to the measurements and to nothing else.

Two measurements move the answer, and they move it in opposite directions.

  1. DETECTION. The registration's 0.80 was a guess, recorded as "deliberately
     optimistic" so that power figures computed with it were upper bounds.
     detection_c092_gate0.py shows that on geometry it is the opposite --
     pessimistic: at the measured 2 x 150 bp and 20x or better, geometry loses
     almost no calls at a 49 nt unit. Raising detection raises exposure and so
     raises power.

  2. PANEL SIZE. The registration records 48 isolates in 7 clonal lineages,
     taken from the conjecture entry. The publication that deposited
     PRJNA1120954 describes 181 newly sequenced strains, part of a 215-strain
     set in which 120 clonal lineages were identified. If the project really
     offers more clonal redundancy than 48 isolates in 7 lineages, exposure is
     larger than registered and power is higher again. This is the measurement
     with the largest effect, and it is the one least settled: the run table
     could not be read from this environment, and clone structure has in any
     case to be rebuilt independently (hypothesis.md section 3) rather than
     inherited.

Standard library only.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from power_c092_aim1 import (            # noqa: E402
    ALPHA,
    CONTROL_LOCI_PER_CLASS,
    DETECTION_PROBABILITY_GUESS,
    MIN_RATIO_OF_INTEREST,
    OBSERVED_ARRAY_CHANGES,
    OBSERVED_BRANCHES,
    OBSERVED_CLONES,
    OBSERVED_ISOLATES,
    TARGET_POWER,
    describe_ratio,
    power_ceiling,
    power_for,
    required_branches,
)


# ---------------------------------------------------------------------------
# What Gate 0 measured.  Value, why, range, check -- authoritative copy in
# ../parameters.json.
# ---------------------------------------------------------------------------

DETECTION_GEOMETRIC_AT_20X = 0.9718
# WHY: computed by detection_c092_gate0.py RESULT 1 at the measured read length
#      of 150 bp, a 49 nt unit, and the Gate 0 minimum spanning depth of 20x.
# RANGE: a CEILING. Mis-assignment between units only >= 70% identical, and
#      mis-mapping between paralogous array copies, are not modelled and can
#      only lower it.
# CHECK: the exact calculation agrees with a read-placement simulation to
#      within 0.0022 at 120,000 replicates; degenerate cases and monotonicity
#      asserted in that script.

DETECTION_GEOMETRIC_AT_MEAN_DEPTH = 0.9989
# WHY: the same calculation at the mean depth implied by the published yield of
#      1.2 Gb per sample over a 38.3 Mb assembly, about 31x.
# RANGE: mean depth is itself a ceiling on per-locus spanning depth inside a
#      tandem repeat, so this is a ceiling on a ceiling.
# CHECK: as above.

PUBLISHED_PROJECT_STRAINS = 181
# WHY: measured from the publication that deposited PRJNA1120954 -- "181 of
#      which were sequenced in this study (available in NCBI under BioProject
#      PRJNA1120954)". It CONTRADICTS the registered 48.
# RANGE: as published. The per-run table, which would confirm it and give the
#      library type of every run, could not be read from the drafting
#      environment; Gate 0 step 1 on the cluster settles it.
# CHECK: Gate 0 step 1 counts runs in the run table directly.

PUBLISHED_STUDY_STRAINS = 215
PUBLISHED_STUDY_LINEAGES = 120
# WHY: measured from the same publication -- "It includes 215 strains" and "We
#      identified 120 clonal lineages". The branch count of a panel is isolates
#      minus lineages whatever the size distribution of the lineages, so the
#      whole 215-strain set carries 95 branches.
# RANGE: the 120 lineages were called at a dendrogram cutoff chosen in that
#      study. hypothesis.md section 3 requires clone structure to be rebuilt
#      independently, so this figure is a guide to the order of magnitude and
#      not a number to inherit.
# CHECK: the clone rebuild at Aim 1 replaces it. Scenarios below are printed
#      across a branch ladder so a different rebuild can be read off.

BRANCHES_WHOLE_PUBLISHED_STUDY = PUBLISHED_STUDY_STRAINS - PUBLISHED_STUDY_LINEAGES  # 95
# WHY isolates MINUS lineages: a change is called by comparing isolates WITHIN a
#      lineage, so a lineage with one member supports no comparison. This counts
#      the isolates beyond one per lineage and so already excludes every
#      singleton, whatever the size distribution. The headline 215, and the 181,
#      are NOT exposures and must never be used as one.
#
# *** DO NOT RAISE OBSERVED_BRANCHES TO THIS NUMBER. *** The 2 reported changes
#      were seen in the 48-isolate, 7-lineage subset, which is 41 branches, and
#      the rate's numerator and denominator have to come from the same panel.
#      Setting OBSERVED_BRANCHES to 95 while OBSERVED_ARRAY_CHANGES stays at 2
#      silently halves the estimated rate, from 0.0488 to 0.021 per locus-branch,
#      and drags every power figure down with it. A larger panel does not come
#      with more observed changes; it supplies more EXPOSURE at the rate
#      estimated from the subset, which is what this script evaluates by keeping
#      the calibration at OBSERVED_BRANCHES and passing the test's branch count
#      to power_for separately. Written out in design_notes.md section 4.1.

BRANCHES_PROJECT_PRORATED = int(round(
    PUBLISHED_PROJECT_STRAINS * BRANCHES_WHOLE_PUBLISHED_STUDY / PUBLISHED_STUDY_STRAINS))  # 80
# WHY: *** THIS IS AN ESTIMATE, NOT A MEASUREMENT. *** It assumes the 181 newly
#      sequenced strains carry clonal redundancy in the same proportion as the
#      215-strain set they sit in. They need not: a study may sequence singletons
#      preferentially, or clones preferentially.
# RANGE: 0 to 95. It cannot exceed the whole set's 95.
# CHECK: Gate 0 step 1 plus the clone rebuild replaces it with a count. Until
#      then every figure that uses it is labelled an estimate.


def banner(text, char="="):
    print(char * 78)
    print(text)
    print(char * 78)


def main():
    banner("Power for conjecture 92 Aim 1, recomputed at the Gate 0 measurements")
    print()
    print("Registered design, for comparison:")
    print("  observed array changes        %d" % OBSERVED_ARRAY_CHANGES)
    print("  isolates / clonal lineages   %d / %d  (from the conjecture entry)"
          % (OBSERVED_ISOLATES, OBSERVED_CLONES))
    print("  independent branches         %d" % OBSERVED_BRANCHES)
    print("  control loci per class       %d" % CONTROL_LOCI_PER_CLASS)
    print("  detection probability        %.2f  (A GUESS)" % DETECTION_PROBABILITY_GUESS)
    print("  alpha / target power         %.2f / %.2f" % (ALPHA, TARGET_POWER))
    print("  minimum ratio of interest    %.1fx" % MIN_RATIO_OF_INTEREST)
    print()
    print("Gate 0 measurements entering here:")
    print("  read length                  150 bp paired end, measured -- G0.1 PASSES")
    print("  detection, geometric, 20x    %.4f" % DETECTION_GEOMETRIC_AT_20X)
    print("  detection, geometric, 31x    %.4f" % DETECTION_GEOMETRIC_AT_MEAN_DEPTH)
    print("  strains in the BioProject    %d, published -- CONTRADICTS the registered %d"
          % (PUBLISHED_PROJECT_STRAINS, OBSERVED_ISOLATES))
    print("  branches, whole 215-strain study   %d" % BRANCHES_WHOLE_PUBLISHED_STUDY)
    print("  branches, 181 strains, prorated    %d  (AN ESTIMATE)" % BRANCHES_PROJECT_PRORATED)
    print()

    # -- RESULT 1 ---------------------------------------------------------
    banner("RESULT 1 -- what the measured detection alone does, panel as registered",
           "-")
    print("Branches fixed at the registered %d. Only detection changes."
          % OBSERVED_BRANCHES)
    print()
    print("  %-34s %10s %10s %16s" % ("detection", "power at 3x", "ceiling", "detectable ratio"))
    for label, det in (("0.50, pessimistic bound", 0.50),
                       ("0.80, the registered GUESS", DETECTION_PROBABILITY_GUESS),
                       ("%.4f, geometric at 20x" % DETECTION_GEOMETRIC_AT_20X,
                        DETECTION_GEOMETRIC_AT_20X),
                       ("%.4f, geometric at 31x" % DETECTION_GEOMETRIC_AT_MEAN_DEPTH,
                        DETECTION_GEOMETRIC_AT_MEAN_DEPTH),
                       ("1.00, perfect", 1.00)):
        power, _, _ = power_for(MIN_RATIO_OF_INTEREST, 1, CONTROL_LOCI_PER_CLASS,
                                OBSERVED_BRANCHES, det)
        ceiling = power_ceiling(1, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES, det)
        ratio = describe_ratio(1, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES, det)
        print("  %-34s %10.4f %10.4f %16s" % (label, power, ceiling, ratio))
    print()
    print("  The ceiling crosses the registered %.0f%% threshold between a detection of"
          % (100 * TARGET_POWER))
    print("  0.80 and 1.00, so the headline in PROGRESS.md and parameters.json --")
    print("  'below the registered 80% threshold against any alternative whatever' --")
    print("  NO LONGER HOLDS as written. At the measured detection the ceiling clears")
    print("  the threshold. What does not change is the conclusion that matters: the")
    print("  smallest ratio reaching the target is still far outside any defensible")
    print("  biological range, so the panel at one array locus still cannot deliver a")
    print("  verdict. The reason shifts from 'capped below the threshold' to 'needs an")
    print("  absurd effect size', and the correction is in that direction, not a rescue.")
    print()

    # -- RESULT 2 ---------------------------------------------------------
    banner("RESULT 2 -- what the panel size does, which is far more", "-")
    print("Detection fixed at the geometric value for 20x, %.4f, the conservative of"
          % DETECTION_GEOMETRIC_AT_20X)
    print("the two measured figures. Array loci and branches both vary, because")
    print("exposure is their product (parameters.json -> statistical_unit).")
    print()
    header = "  %-44s" % "branches"
    for loci in (1, 3, 5, 10):
        header += " %11s" % ("%d locus" % loci if loci == 1 else "%d loci" % loci)
    print(header)
    for label, branches in (("41, registered (48 isolates, 7 lineages)", OBSERVED_BRANCHES),
                            ("80, 181 strains prorated (ESTIMATE)", BRANCHES_PROJECT_PRORATED),
                            ("95, whole 215-strain study", BRANCHES_WHOLE_PUBLISHED_STUDY)):
        row = "  %-44s" % label
        for loci in (1, 3, 5, 10):
            power, _, _ = power_for(MIN_RATIO_OF_INTEREST, loci, CONTROL_LOCI_PER_CLASS,
                                    branches, DETECTION_GEOMETRIC_AT_20X)
            row += " %11.4f" % power
        print(row)
    print()
    print("  Power at the registered 3x minimum ratio. The target is %.2f." % TARGET_POWER)
    print()
    print("  Detectable rate ratio, same grid:")
    print()
    header = "  %-44s" % "branches"
    for loci in (1, 3, 5, 10):
        header += " %11s" % ("%d locus" % loci if loci == 1 else "%d loci" % loci)
    print(header)
    for label, branches in (("41, registered", OBSERVED_BRANCHES),
                            ("80, prorated (ESTIMATE)", BRANCHES_PROJECT_PRORATED),
                            ("95, whole study", BRANCHES_WHOLE_PUBLISHED_STUDY)):
        row = "  %-44s" % label
        for loci in (1, 3, 5, 10):
            row += " %11s" % describe_ratio(loci, CONTROL_LOCI_PER_CLASS, branches,
                                            DETECTION_GEOMETRIC_AT_20X)
        print(row)
    print()
    print("  THIS IS THE RESULT THAT MATTERS. PROGRESS.md records that")
    print("  'PRJNA1120954 alone cannot give a verdict' and that a decisive test needs")
    print("  208 field isolates or 20-58 ascospore progeny. That rests on a panel of 48")
    print("  isolates in 7 lineages. The publication that deposited the project")
    print("  describes 181 newly sequenced strains inside a 215-strain, 120-lineage set.")
    print("  If the clonal redundancy of the project is anywhere near the prorated")
    print("  estimate, then at three or more array loci the EXISTING PUBLIC DATA reach")
    print("  the registered target at the registered minimum ratio, and no new material")
    print("  is needed for a verdict at all.")
    print()
    print("  TWO WAYS OF USING THAT FIGURE ARE WRONG, and design_notes.md section 4")
    print("  writes both out. The rate above is calibrated on the 41 branches the 2")
    print("  reported changes came from; a larger panel supplies more EXPOSURE at")
    print("  that rate and brings no further observed changes with it. Raising")
    print("  OBSERVED_BRANCHES to 95 while the change count stays at 2 would halve the")
    print("  estimated rate and understate power. And the exposure is isolates minus")
    print("  lineages, never the headline 215 or 181: a singleton lineage supports no")
    print("  within-lineage comparison and contributes nothing.")
    print()
    print("  Two things have to be settled before that is acted on, and neither is")
    print("  settled here:")
    print("    (a) how many of the 181 strains sit in MULTI-MEMBER clonal groups, from")
    print("        the run table and an independent clone rebuild, not inherited. The")
    print("        report wanted is the count of lineages with two or more members and")
    print("        the branch count that follows, with the clone-calling cutoff that")
    print("        produced it; and")
    print("    (b) how many array loci the genome carries -- Gate 0 step 2, still open,")
    print("        and the question the whole grid turns on.")
    print()

    # -- RESULT 3 ---------------------------------------------------------
    banner("RESULT 3 -- material needed for a verdict, measured against registered", "-")
    print("Branches needed for %.0f%% power at a %.1fx ratio, control arm %d loci per class."
          % (100 * TARGET_POWER, MIN_RATIO_OF_INTEREST, CONTROL_LOCI_PER_CLASS))
    print("Isolates assume the registered 7 founding lineages; at %d lineages, as the"
          % PUBLISHED_STUDY_LINEAGES)
    print("publication reports, the same branch count needs that many more isolates.")
    print()
    print("  %-14s %22s %22s" % ("array loci", "at detection 0.80 (GUESS)",
                                 "at %.4f (measured)" % DETECTION_GEOMETRIC_AT_20X))
    for loci in (1, 3, 5, 10):
        need_guess = required_branches(MIN_RATIO_OF_INTEREST, loci,
                                       CONTROL_LOCI_PER_CLASS,
                                       DETECTION_PROBABILITY_GUESS)
        need_meas = required_branches(MIN_RATIO_OF_INTEREST, loci,
                                      CONTROL_LOCI_PER_CLASS,
                                      DETECTION_GEOMETRIC_AT_20X)
        def fmt(n):
            if n is None:
                return "not reached"
            return "%d branches" % n
        print("  %-14s %22s %22s" % (loci, fmt(need_guess), fmt(need_meas)))
    print()
    available = BRANCHES_WHOLE_PUBLISHED_STUDY
    print("  Against %d branches in the whole published study, and %d in the 181-strain"
          % (available, BRANCHES_PROJECT_PRORATED))
    print("  project on the prorated estimate:")
    for loci in (1, 3, 5, 10):
        need = required_branches(MIN_RATIO_OF_INTEREST, loci, CONTROL_LOCI_PER_CLASS,
                                 DETECTION_GEOMETRIC_AT_20X)
        if need is None:
            verdict = "unreachable at this ratio"
        elif need <= BRANCHES_PROJECT_PRORATED:
            verdict = "MET by the project on the estimate"
        elif need <= available:
            verdict = "met only by the whole 215-strain study"
        else:
            verdict = "needs %d more branches than the study holds" % (need - available)
        print("    %2d array %-5s needs %-14s -- %s"
              % (loci, "locus:" if loci == 1 else "loci:",
                 "%d branches" % need if need else "n/a", verdict))
    print()

    # -- RESULT 4 ---------------------------------------------------------
    banner("RESULT 4 -- what is still a guess after Gate 0", "-")
    print("  detection_probability: the GEOMETRIC term is now measured. The MAPPING")
    print("  AND CALLING term is not, and it is the one that can be small. Gate 0")
    print("  step 5 on the cluster measures it by implanting known changes in the real")
    print("  locus sequences and recovering them with the real pipeline. Nothing in")
    print("  this environment can substitute for that.")
    print()
    print("  meiotic_rate_multiplier: untouched, still carried as the span [1, 3, 10, 30].")
    print()
    print("  array_loci_the_changes_fell_on: untouched, still null, still the question")
    print("  that decides the experiment, and still only answerable by the catalogue")
    print("  maintainers.")
    print()
    print("  residual heterokaryosis per isolate: NEW, and it was not on the list.")
    print("  detection_c092_gate0.py RESULT 4 shows rule R2 fails almost regardless of")
    print("  depth once a culture carries more than 10% of the parental order, and that")
    print("  deeper sequencing makes it worse rather than better. Whether the panel's")
    print("  isolates were single-hyphal-tip purified is therefore load-bearing, and it")
    print("  is not recorded anywhere in the registration.")
    print()


if __name__ == "__main__":
    main()
