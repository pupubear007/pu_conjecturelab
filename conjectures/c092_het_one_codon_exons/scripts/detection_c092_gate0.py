#!/usr/bin/env python3
"""Gate 0 step 5, the geometric part: what detection probability does the
measured read length and depth actually give?

WHY THIS SCRIPT EXISTS
----------------------
`parameters.json` -> change_calling.detection_probability is 0.80 and is marked
*** THIS IS A GUESS ***, with the note that it is "a deliberately optimistic
placeholder, so that every power figure computed with it is an upper bound".
Every power figure in log/power_c092_aim1.txt therefore carries that guess.

Gate 0 step 5 of scripts/README.md replaces the guess by simulating reads from
the real locus sequences. That simulation needs the reference genome and the
isolate reads, so it runs on the Minnesota Supercomputing Institute cluster, not
here. This script does the part that needs no sequence at all: the GEOMETRY of
whether a read can see an exon-order change in the first place, given

  * the measured read length of the primary dataset,
  * the depth implied by the published per-sample yield,
  * the unit length of the repeat, and
  * the calling rule already registered (>= 3 independent read pairs).

WHAT IT DOES AND DOES NOT MODEL
-------------------------------
Modelled:   where reads fall, how many of them can anchor an adjacency, the
            >= 3 read rule (R1), the < 10% parental support rule (R2) under a
            stated fraction of residual heterokaryosis.
NOT modelled: whether a read that covers a junction can be assigned to the right
            locus and the right pair of units. In a tandem array of units that
            are only >= 70% identical to one another, that is a sequence
            question, and it is the part the cluster simulation must measure.

So the number this script prints is an UPPER BOUND on detection, and the gap
between it and the guessed 0.80 is the budget the guess implicitly allots to
mapping and calling. Reporting it that way is the point: it says which part of
Gate 0 step 5 can be settled by arithmetic and which part cannot.

Standard library only. No data files. Runs anywhere.
"""

import math
import random


# ---------------------------------------------------------------------------
# Fixed numbers.  Each carries: value, why that value (or that it is a guess),
# the range of conditions it is valid over, and the check that shows it behaves.
# The authoritative copy of every one of these is ../parameters.json; where this
# file and that file disagree, that file is right and this one is stale.
# ---------------------------------------------------------------------------

READ_LENGTH_NT = 150
# WHY: measured, not assumed.  The primary dataset PRJNA1120954 was sequenced
#      "on a NovaSeq 6000 flowcell at 2 x 150 cycles", paired end, per the
#      publication that deposited it (Jenkins et al., BMC Biology 2025,
#      PMC12036203).  This satisfies Gate 0 criterion G0.1 (>= 150 bp) exactly,
#      with nothing to spare.
# RANGE: 50 to 300.  Below ~2x the unit length the geometry collapses; above
#      300 no short-read platform in the dataset applies.
# CHECK: detection is printed at 100, 150 and 250 nt so the dependence on this
#      number is visible rather than buried.
# SOURCE: parameters.json -> change_calling.minimum_read_length_nt, measured at
#      Gate 0 step 1, 2026-12-30.

PER_SAMPLE_YIELD_GB = 1.2
# WHY: measured.  The same publication states the Illumina run "yielded 1.2 Gb
#      per sample".  This is the only per-sample figure published for this
#      dataset; no coverage figure is given anywhere in it.
# RANGE: as published, for the samples sequenced in that study.
# CHECK: Gate 0 step 1 on the cluster reads `bases` per run straight from the
#      Sequence Read Archive run table and replaces this with the real
#      distribution rather than one headline figure.

GENOME_SIZE_MB = 38.3
# WHY: the Sclerotinia sclerotiorum reference assembly is about 38.3 megabases.
#      Used only to turn the yield above into a depth.
# RANGE: 37 to 40; the published assemblies of this species sit in that band.
# CHECK: Gate 0 step 2 reads the real assembly length from the reference FASTA
#      index and prints it, so this estimate is replaced by a measurement.

RAW_DEPTH = PER_SAMPLE_YIELD_GB * 1000.0 / GENOME_SIZE_MB   # ~31x
# WHY: derived, not chosen.  1.2 Gb over 38.3 Mb is about 31-fold mean depth.
# RANGE: this is a CEILING on the depth available at any one locus.  Spanning
#      depth inside a tandem repeat is lower than mean depth, because reads that
#      cannot be placed uniquely are discarded.  How much lower is a mapping
#      question and is exactly what Gate 0 step 3 measures.
# CHECK: detection is printed across a depth ladder, so the answer can be read
#      off at whatever spanning depth Gate 0 step 3 returns.

MIN_SUPPORTING_READ_PAIRS = 3
# WHY: registered rule R1, hypothesis.md section 6 and parameters.json ->
#      change_calling.minimum_supporting_read_pairs.  One or two reads are
#      within the range of polymerase and sequencing error at a repeat junction.
# RANGE: valid where per-locus spanning depth is at least 20x.
# CHECK: detection is printed at 2, 3 and 5 so the cost of the rule is visible.

MAX_PARENTAL_SUPPORT_FRACTION = 0.10
# WHY: registered rule R2, hypothesis.md section 6.  A change is called only if
#      under 10% of spanning reads still support the parental order.
# RANGE: re-scored at 0.05 and 0.20 by the registration; both are printed here.
# CHECK: at a heterokaryosis fraction above the threshold, detection must fall
#      to approximately zero however deep the sequencing.  Asserted below.

MEDIAN_UNIT_LENGTH_NT = 49
# WHY: the conjecture reports a median spacing of 49 nt between consecutive
#      one-codon exons, i.e. a repeat unit of one 3 nt exon plus a 45 to 130 nt
#      intron.  This is the array arm's unit length.
# RANGE: 45 to 130, the band the registration matches control loci within
#      (hypothesis.md R1.5 criterion 1).
# CHECK: detection is printed across that whole band, which is what exposes the
#      asymmetry reported at the end of this script.

CONTROL_UNIT_LENGTH_BAND_NT = (45, 130)
# WHY: hypothesis.md R1.5 criterion 1 matches control repeats to the arrays on
#      unit length by requiring both to lie in 45 to 130 nt.  It matches the
#      BAND, not the VALUE.
# RANGE: as registered.
# CHECK: this script computes detection at both ends of the band; if the two
#      ends differ materially the band is too loose and that is reported.

HETEROKARYOSIS_FRACTIONS = (0.0, 0.05, 0.10, 0.20)
# WHY: *** THE NON-ZERO VALUES ARE A GUESS. ***  The fraction of a culture still
#      carrying the parental exon order.  Sclerotinia sclerotiorum cultures are
#      routinely single-hyphal-tip purified, so 0 is the design assumption, but
#      no measurement of residual heterokaryosis in this panel exists.
# RANGE: 0 to 1.  Reported as a span rather than a point, like the meiotic
#      multiplier in parameters.json.
# CHECK: detection must be a decreasing function of this fraction and must reach
#      approximately zero once it exceeds MAX_PARENTAL_SUPPORT_FRACTION.

MONTE_CARLO_REPLICATES = 200000
# WHY: matches RANDOM_SEED/MONTE_CARLO_REPLICATES in power_c092_aim1.py, whose
#      exact/simulated agreement was checked to within 0.001 at that count.
# RANGE: 10,000 upwards.
# CHECK: the exact and simulated columns are printed side by side and their
#      largest disagreement is asserted below.

RANDOM_SEED = 20261230
# WHY: fixed so the figures reproduce.  Same seed as power_c092_aim1.py.
# RANGE: any.
# CHECK: rerunning gives identical output.

AGREEMENT_TOLERANCE = 0.005
# WHY: the exact calculation and the read-placement simulation must agree to
#      within this.  Looser than the power script's 0.001 because this
#      simulation places individual reads rather than drawing Poisson counts,
#      so it carries binomial noise at 200,000 replicates (standard error about
#      0.001 near p = 0.5, so 0.005 is about four standard errors).
# RANGE: 0.001 to 0.01.
# CHECK: asserted; the script fails loudly rather than printing a wrong number.


# ---------------------------------------------------------------------------
# The geometry.
# ---------------------------------------------------------------------------

def informative_start_positions(read_length, anchor_nt):
    """How many read start positions let a read see one junction.

    A read of length L sees the junction at position p only if it covers at
    least `anchor_nt` of sequence on each side of p.  Its start must therefore
    lie in a window of L - 2*anchor + 1 positions.  Where the anchor
    requirement exceeds half the read, no placement works and the answer is 0 --
    the junction is unreadable at that read length, at any depth whatever.
    """
    return max(0, read_length - 2 * anchor_nt + 1)


def anchor_for_mode(mode, unit_length_nt):
    """The anchor each read must carry on each side of a junction.

    Two modes, because the registration and the sequence disagree about how much
    flanking sequence is needed to say WHICH two units are adjacent.

    'registered'  anchor = 50 nt, the figure hypothesis.md section 4 reasons
                  from: "a 150 bp read spans the median 49 nt unit with >= 50 bp
                  anchoring on each side".  Independent of unit length.

    'full_unit'   anchor = the whole unit.  The stricter and, inside a tandem
                  array, the more defensible requirement: the positions that
                  tell one unit from another are spread through the unit, not
                  gathered at its edge, so a partial unit need not be
                  identifiable.  With units only >= 70% identical (the purity
                  criterion) a half unit may carry no distinguishing position at
                  all.  Depends on unit length, and that dependence is the
                  finding.
    """
    if mode == "registered":
        return 50
    if mode == "full_unit":
        return unit_length_nt
    raise ValueError("unknown anchor mode: %r" % (mode,))


def expected_informative_reads(depth, read_length, anchor_nt):
    """Expected read pairs that can anchor one junction, at a given depth.

    Per-base depth D from reads of length L means D/L read starts per base.
    Each junction accepts `informative_start_positions` of them.  Paired ends do
    not change this expectation: the two mates of a pair cover different bases,
    and D already counts the bases of both.
    """
    if read_length <= 0:
        return 0.0
    return depth * informative_start_positions(read_length, anchor_nt) / read_length


def poisson_at_least(k, lam):
    """P(X >= k) for X ~ Poisson(lam), by complement.  Exact, no approximation."""
    if lam <= 0.0:
        return 1.0 if k <= 0 else 0.0
    if k <= 0:
        return 1.0
    term = math.exp(-lam)
    cumulative = term
    for i in range(1, k):
        term *= lam / i
        cumulative += term
    return max(0.0, min(1.0, 1.0 - cumulative))


def detection_probability_exact(depth, read_length, unit_length_nt,
                                anchor_mode="full_unit",
                                heterokaryosis=0.0,
                                min_support=MIN_SUPPORTING_READ_PAIRS,
                                max_parental=MAX_PARENTAL_SUPPORT_FRACTION):
    """Probability that a real exon-order change is CALLED, on geometry alone.

    Both registered rules are applied.  R1 needs at least `min_support`
    informative read pairs carrying the new adjacency.  R2 needs fewer than
    `max_parental` of the informative reads to carry the parental adjacency,
    which under a culture carrying a parental fraction f is a binomial event.

    Returns a probability in [0, 1].  It is an UPPER BOUND on true detection:
    every unmodelled effect -- mis-assignment between units, mis-mapping from
    paralogous copies, sequencing error at the junction -- can only lose calls,
    never create them.
    """
    anchor = anchor_for_mode(anchor_mode, unit_length_nt)
    lam = expected_informative_reads(depth, read_length, anchor)
    if lam <= 0.0:
        return 0.0

    if heterokaryosis <= 0.0:
        # Every informative read carries the new order; R2 is satisfied outright.
        return poisson_at_least(min_support, lam)

    # Total informative reads N ~ Poisson(lam); of those, each independently
    # carries the parental order with probability f.  Summing over N:
    #   detected  <=>  (N - parental) >= min_support  AND  parental/N < max_parental
    total = 0.0
    weight = math.exp(-lam)
    n = 0
    while n < 2000:
        if n > 0:
            weight *= lam / n
        if n >= min_support:
            # Count how many of the n reads may be parental.
            inner = 0.0
            for parental in range(0, n - min_support + 1):
                if parental / n >= max_parental:
                    break
                inner += (math.comb(n, parental)
                          * heterokaryosis ** parental
                          * (1.0 - heterokaryosis) ** (n - parental))
            total += weight * inner
        n += 1
        if n > lam * 10 + 50 and weight < 1e-15:
            break
    return max(0.0, min(1.0, total))


def detection_probability_simulated(depth, read_length, unit_length_nt,
                                    anchor_mode="full_unit",
                                    heterokaryosis=0.0,
                                    min_support=MIN_SUPPORTING_READ_PAIRS,
                                    max_parental=MAX_PARENTAL_SUPPORT_FRACTION,
                                    replicates=MONTE_CARLO_REPLICATES,
                                    seed=RANDOM_SEED,
                                    locus_span_nt=2000):
    """The same quantity, by placing individual reads at random.

    Independent of the exact calculation above in the way that matters: it draws
    a read COUNT over the locus and a uniform START POSITION for each read, then
    asks of each read whether it covers the junction with the anchor on both
    sides.  Nothing about Poisson tails or binomial sums is assumed.  Agreement
    between the two is the check that neither contains an arithmetic slip.
    """
    rng = random.Random(seed)
    anchor = anchor_for_mode(anchor_mode, unit_length_nt)
    if read_length - 2 * anchor + 1 <= 0:
        return 0.0

    junction = locus_span_nt // 2
    reads_over_locus = depth * locus_span_nt / read_length
    detected = 0

    for _ in range(replicates):
        # Number of reads starting in the window, Poisson by the standard
        # product-of-uniforms method for small means, Gaussian for large.
        n_reads = _poisson_draw(reads_over_locus, rng)
        supporting = 0
        parental = 0
        for _ in range(n_reads):
            start = rng.randrange(0, locus_span_nt)
            if start + anchor <= junction <= start + read_length - anchor:
                if heterokaryosis > 0.0 and rng.random() < heterokaryosis:
                    parental += 1
                else:
                    supporting += 1
        informative = supporting + parental
        if supporting >= min_support and informative > 0:
            if parental / informative < max_parental:
                detected += 1
    return detected / replicates


def _poisson_draw(lam, rng):
    if lam <= 0.0:
        return 0
    if lam < 30.0:
        target = math.exp(-lam)
        k, product = 0, rng.random()
        while product > target:
            k += 1
            product *= rng.random()
        return k
    return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))


# ---------------------------------------------------------------------------
# Checks.  These run every time; the script refuses to print figures it has not
# verified.
# ---------------------------------------------------------------------------

def run_checks():
    failures = []

    # 1. Unreadable geometry gives exactly zero, at any depth.
    for depth in (20, 100, 10000):
        p = detection_probability_exact(depth, 150, 80, anchor_mode="full_unit")
        if p != 0.0:
            failures.append("unit 80 nt at 150 bp should be unreadable, got %.6f" % p)

    # 2. Zero depth gives zero.
    if detection_probability_exact(0, 150, 49) != 0.0:
        failures.append("zero depth should give zero detection")

    # 3. Very deep sequencing approaches one when the culture is pure.
    deep = detection_probability_exact(5000, 150, 49, heterokaryosis=0.0)
    if deep < 0.9999:
        failures.append("deep sequencing of a pure culture should approach 1, got %.6f" % deep)

    # 4. Heterokaryosis above the R2 threshold must kill the call however deep.
    swamped = detection_probability_exact(5000, 150, 49, heterokaryosis=0.20)
    if swamped > 0.001:
        failures.append("20%% parental fraction should fail R2, got %.6f" % swamped)

    # 5. Monotone in depth.
    previous = -1.0
    for depth in (1, 5, 10, 20, 31, 60, 120):
        p = detection_probability_exact(depth, 150, 49)
        if p < previous - 1e-12:
            failures.append("detection fell as depth rose, at depth %s" % depth)
        previous = p

    # 6. Monotone decreasing in heterokaryosis.
    previous = 2.0
    for f in (0.0, 0.02, 0.05, 0.08):
        p = detection_probability_exact(31, 150, 49, heterokaryosis=f)
        if p > previous + 1e-12:
            failures.append("detection rose as heterokaryosis rose, at f = %s" % f)
        previous = p

    # 7. Exact against read-placement simulation, which is the real check.
    worst = 0.0
    comparisons = []
    for depth, unit, f in ((5, 49, 0.0), (10, 49, 0.0), (31, 49, 0.0),
                           (20, 60, 0.0), (8, 70, 0.0),
                           (31, 49, 0.05), (20, 49, 0.08)):
        exact = detection_probability_exact(depth, 150, unit, heterokaryosis=f)
        sim = detection_probability_simulated(depth, 150, unit, heterokaryosis=f,
                                              replicates=120000)
        comparisons.append((depth, unit, f, exact, sim, abs(exact - sim)))
        worst = max(worst, abs(exact - sim))
    if worst > AGREEMENT_TOLERANCE:
        failures.append("exact and simulated disagree by %.4f, tolerance %.4f"
                        % (worst, AGREEMENT_TOLERANCE))

    return failures, comparisons, worst


# ---------------------------------------------------------------------------
# Report.
# ---------------------------------------------------------------------------

def rule(char="-", width=78):
    print(char * width)


def main():
    print("Gate 0 step 5, geometric part -- detection probability from the")
    print("measured read length and depth of PRJNA1120954")
    rule("=")
    print()
    print("Replaces, in part, parameters.json -> change_calling.detection_probability,")
    print("whose value of 0.80 is marked a guess. What is computed here is the")
    print("GEOMETRIC ceiling on detection: whether reads can anchor an exon-order")
    print("change at all. Mis-assignment between near-identical units and")
    print("mis-mapping from paralogous copies are NOT modelled and can only lower")
    print("it, so every figure below is an upper bound.")
    print()
    print("Measured inputs")
    print("  read length            %d bp, paired end (NovaSeq 6000, 2 x 150 cycles)" % READ_LENGTH_NT)
    print("  yield per sample       %.1f Gb" % PER_SAMPLE_YIELD_GB)
    print("  assembly size          %.1f Mb (estimate, replaced at Gate 0 step 2)" % GENOME_SIZE_MB)
    print("  implied mean depth     %.1fx  -- a CEILING on per-locus spanning depth" % RAW_DEPTH)
    print("  calling rule           >= %d supporting read pairs, < %.0f%% parental"
          % (MIN_SUPPORTING_READ_PAIRS, 100 * MAX_PARENTAL_SUPPORT_FRACTION))
    print()

    failures, comparisons, worst = run_checks()

    rule()
    print("CHECK -- exact calculation against read-placement simulation")
    rule()
    print("  %6s %6s %6s %10s %10s %9s" % ("depth", "unit", "f", "exact", "simulated", "diff"))
    for depth, unit, f, exact, sim, diff in comparisons:
        print("  %6s %6s %6.2f %10.4f %10.4f %9.4f" % (depth, unit, f, exact, sim, diff))
    print()
    print("  largest disagreement %.4f, tolerance %.4f" % (worst, AGREEMENT_TOLERANCE))
    print("  degenerate cases, monotonicity in depth and in heterokaryosis: see below")
    if failures:
        print()
        print("  *** CHECKS FAILED ***")
        for f in failures:
            print("    - " + f)
        raise SystemExit(1)
    print("  all checks pass")
    print()

    # -- RESULT 1 ----------------------------------------------------------
    rule()
    print("RESULT 1 -- the array arm, at the median unit length of %d nt" % MEDIAN_UNIT_LENGTH_NT)
    rule()
    print("Detection against per-locus SPANNING depth. Gate 0 step 3 measures that")
    print("depth; the mean depth implied by the yield, %.0fx, is its ceiling." % RAW_DEPTH)
    print()
    print("  %8s  %22s  %22s" % ("depth", "anchor = whole unit", "anchor = 50 nt (as registered)"))
    for depth in (5, 10, 15, 20, 25, 31, 50, 100):
        full = detection_probability_exact(depth, READ_LENGTH_NT, MEDIAN_UNIT_LENGTH_NT,
                                           anchor_mode="full_unit")
        reg = detection_probability_exact(depth, READ_LENGTH_NT, MEDIAN_UNIT_LENGTH_NT,
                                          anchor_mode="registered")
        print("  %7.0fx  %22.4f  %22.4f" % (depth, full, reg))
    print()
    measured_array = detection_probability_exact(RAW_DEPTH, READ_LENGTH_NT,
                                                 MEDIAN_UNIT_LENGTH_NT,
                                                 anchor_mode="full_unit")
    at_gate_minimum = detection_probability_exact(20, READ_LENGTH_NT,
                                                 MEDIAN_UNIT_LENGTH_NT,
                                                 anchor_mode="full_unit")
    print("  At the implied mean depth:        %.4f" % measured_array)
    print("  At the Gate 0 minimum of 20x:     %.4f" % at_gate_minimum)
    print()
    print("  READ THIS CAREFULLY. The guessed 0.80 was recorded as 'deliberately")
    print("  optimistic', making every power figure an upper bound. On geometry the")
    print("  guess is the opposite: PESSIMISTIC. At 2 x 150 bp and 20x or better,")
    print("  geometry loses essentially no calls at a 49 nt unit. The whole of the")
    print("  0.20 shortfall the guess budgets must therefore come from mapping and")
    print("  calling -- mis-assignment between units that are only 70% identical,")
    print("  and mis-mapping between paralogous array copies. Arithmetic cannot")
    print("  settle that. Gate 0 step 5 on the cluster is not replaceable here, and")
    print("  this result says precisely which part of it remains.")
    print()

    # -- RESULT 2 ----------------------------------------------------------
    rule()
    print("RESULT 2 -- unit length, and an asymmetry the design does not control")
    rule()
    print("hypothesis.md R1.5 criterion 1 matches control repeats to the arrays by")
    print("requiring both to lie in the %d-%d nt band. It matches the BAND, not the"
          % CONTROL_UNIT_LENGTH_BAND_NT)
    print("VALUE. At a %d bp read, that band is not uniform:" % READ_LENGTH_NT)
    print()
    print("  %10s  %12s  %12s  %12s" % ("unit (nt)", "depth 20x", "depth 31x", "depth 100x"))
    for unit in (45, 49, 55, 60, 65, 70, 74, 75, 80, 100, 130):
        row = [detection_probability_exact(d, READ_LENGTH_NT, unit, anchor_mode="full_unit")
               for d in (20, RAW_DEPTH, 100)]
        print("  %10d  %12.4f  %12.4f  %12.4f" % (unit, row[0], row[1], row[2]))
    print()
    longest_readable = (READ_LENGTH_NT - 1) // 2
    print("  A read must hold two complete adjacent units to say which two units")
    print("  are adjacent, so the longest readable unit at %d bp is %d nt."
          % (READ_LENGTH_NT, longest_readable))
    print("  Above that, detection is ZERO at any depth whatever.")
    print()
    print("  THIS IS A GAP IN THE REGISTERED DESIGN, and it runs in the same")
    print("  direction as the one R1.5 criterion 4 was added to close. Array units")
    print("  sit at a median of %d nt and are read well. Control repeats are allowed" % MEDIAN_UNIT_LENGTH_NT)
    print("  anywhere in %d-%d nt, and any control above %d nt cannot be read at all."
          % (CONTROL_UNIT_LENGTH_BAND_NT[0], CONTROL_UNIT_LENGTH_BAND_NT[1], longest_readable))
    print("  An unreadable control yields no called changes, which DEPRESSES THE")
    print("  CONTROL RATE and INFLATES THE ARRAY-TO-CONTROL RATIO -- exactly the")
    print("  direction that favours the conjecture. Criterion 4 closed this hole for")
    print("  distinguishability; unit length reopens it.")
    print()
    print("  Remedy, for the registration to accept or reject before any data:")
    print("  match control unit length to the array's within a factor, as unit")
    print("  COUNT already is (R1.5 criterion 2), rather than inside a shared band.")
    print("  A factor of 1.5 on a %d nt array unit gives %d-%d nt, every value of"
          % (MEDIAN_UNIT_LENGTH_NT, int(MEDIAN_UNIT_LENGTH_NT / 1.5),
             int(MEDIAN_UNIT_LENGTH_NT * 1.5)))
    print("  which is readable at %d bp. The alternative is to keep the band and" % READ_LENGTH_NT)
    print("  weight each locus by its own simulated detection, which is heavier work")
    print("  and leaves the thin end of the band contributing almost no exposure.")
    print()

    # -- RESULT 3 ----------------------------------------------------------
    rule()
    print("RESULT 3 -- read length, if other datasets are ever added")
    rule()
    print("  %12s  %14s  %14s  %16s" % ("read length", "unit 49 nt", "unit 130 nt", "longest readable"))
    for length in (75, 100, 125, 150, 200, 250, 300):
        a = detection_probability_exact(RAW_DEPTH, length, 49, anchor_mode="full_unit")
        b = detection_probability_exact(RAW_DEPTH, length, 130, anchor_mode="full_unit")
        print("  %11dbp  %14.4f  %14.4f  %13d nt" % (length, a, b, (length - 1) // 2))
    print()
    print("  At 150 bp the array arm is comfortable and the top of the control band")
    print("  is unreachable. No short read length in use reaches a 130 nt unit with")
    print("  two complete units in one read; that needs 261 bp.")
    print()

    # -- RESULT 4 ----------------------------------------------------------
    rule()
    print("RESULT 4 -- residual heterokaryosis, the one place R2 bites")
    rule()
    print("Rule R2 calls a change only where under %.0f%% of informative reads still"
          % (100 * MAX_PARENTAL_SUPPORT_FRACTION))
    print("carry the parental order. A culture that is not clonally pure fails it.")
    print()
    print("  %22s  %12s  %12s  %12s" % ("parental fraction f", "depth 20x", "depth 31x", "depth 100x"))
    for f in HETEROKARYOSIS_FRACTIONS:
        row = [detection_probability_exact(d, READ_LENGTH_NT, MEDIAN_UNIT_LENGTH_NT,
                                           anchor_mode="full_unit", heterokaryosis=f)
               for d in (20, RAW_DEPTH, 100)]
        print("  %21.2f   %12.4f  %12.4f  %12.4f" % (f, row[0], row[1], row[2]))
    print()
    print("  The pattern is not a gentle decline. Once f passes the %.0f%% threshold the"
          % (100 * MAX_PARENTAL_SUPPORT_FRACTION))
    print("  call fails almost regardless of depth, and DEEPER SEQUENCING MAKES IT")
    print("  WORSE, because more depth makes the parental fraction easier to see.")
    print("  That is the rule working as designed, but it means single-hyphal-tip")
    print("  purification is load-bearing, not hygiene. Any isolate not purified")
    print("  that way contributes exposure to the denominator while being unable to")
    print("  yield a call -- which, once again, is the direction that favours the")
    print("  conjecture. Worth recording per isolate at Gate 0.")
    print()

    # -- Summary -----------------------------------------------------------
    rule("=")
    print("WHAT TO PUT IN parameters.json")
    rule("=")
    print("  detection_probability, geometric ceiling, array arm, 49 nt unit:")
    print("    at the implied mean depth of %.0fx      %.4f" % (RAW_DEPTH, measured_array))
    print("    at the Gate 0 minimum depth of 20x    %.4f" % at_gate_minimum)
    print("  This is a CEILING, not the value to use in a final power figure. The")
    print("  value to use is this times the mapping and calling term, and that term")
    print("  is what Gate 0 step 5 on the cluster measures. Until it does, a power")
    print("  figure computed at detection = %.2f is an upper bound for the same" % measured_array)
    print("  reason one computed at 0.80 was claimed to be -- but a tighter one, and")
    print("  honest about which term is missing.")
    print()
    print("  Unit-length ceiling at %d bp: %d nt. Control loci above it contribute"
          % (READ_LENGTH_NT, longest_readable))
    print("  exposure and no possible call. Registered remedy is proposed in RESULT 2")
    print("  and is not adopted unilaterally.")
    print()


if __name__ == "__main__":
    main()
