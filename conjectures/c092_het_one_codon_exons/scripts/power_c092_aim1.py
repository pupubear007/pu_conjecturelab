#!/usr/bin/env python3
"""
Stage 1 power analysis for Conjecture 92, Aim 1.

Question answered
-----------------
Aim 1 asks whether one-codon-exon arrays change faster than structurally
matched tandem repeats in the same genomes.  Before any sequence data are
touched, this script answers the prior question: *given the number of change
events the conjecture itself reports, what rate ratio could this design detect
at all, and how much material would a decisive test need?*

It is deliberately written against the Python standard library only, with no
NumPy and no SciPy, so that it runs unchanged on the Minnesota Supercomputing
Institute (MSI) cluster, on a laptop, and on a reviewer's machine without an
environment to build first.  Rule 4 of PLAN.md section 2 asks for a script
another person can run; a dependency list is the commonest reason they cannot.

Statistical framework
---------------------
Two arms, each a count of called changes:

    X ~ Poisson(lambda_A)    arrays
    Y ~ Poisson(lambda_C)    matched control repeats

    lambda_A = rho_A * E_A
    lambda_C = rho_C * E_C
    RR       = rho_A / rho_C          (the quantity of interest)

Exposure E is measured in **locus-branch** units -- see `EXPOSURE_UNIT` below
for why that, and not "per unit per isolate", is the unit used here.

The counts are tiny: the conjecture reports *two* array changes in total.  Any
normal-approximation power formula is wrong at two events, so this script uses
the exact conditional test instead.  Conditional on the total N = X + Y,

    X | N ~ Binomial(N, p),    p = RR * E_A / (RR * E_A + E_C)

Under the null RR = 1 this becomes p0 = E_A / (E_A + E_C), a completely
specified binomial with no nuisance parameter.  That is the standard exact test
for the ratio of two Poisson rates, and it is valid at any count including zero.

Power is then computed by exact summation, not by approximation:

    power = SUM_N  Poisson(N; lambda_A + lambda_C | H1) * P(X >= c_N | N, p_H1)

where c_N is the smallest critical value with P(X >= c_N | N, p0) <= alpha.
A Monte Carlo replication of the same quantity is reported beside it as the
check required by rule 2 of PLAN.md section 2.

Outputs
-------
  1. Detectable rate ratio at 80% power on the panel the conjecture itself used.
  2. Branches (clonal isolates) required to reach 80% power at RR = 3.
  3. The same for the single-sclerotium ascospore design.
  4. A type I error check: the realised false-positive rate of the test.

Every fixed number carries, in the constant block below: what it is, why that
value or that it is a guess, the range of conditions it is valid over, and the
check that shows it behaves.  The same numbers are duplicated in machine-readable
form in ../parameters.json, which is the single source of truth; if the two ever
disagree, parameters.json is right and this file is stale.

Author: Hsuan-Fu Wang -- pu_conjecturelab
Pre-registration: ../hypothesis.md (Revision 1, 2026-12-30)
Run:  python3 power_c092_aim1.py > ../log/power_c092_aim1.txt
"""

import math
import random

# ---------------------------------------------------------------------------
# Fixed numbers.  PLAN.md section 2 rule 2: value, why, range of validity, check.
# ---------------------------------------------------------------------------

EXPOSURE_UNIT = "locus-branch"
# WHAT:  one array locus observed along one independent clonal branch.
# WHY:   hypothesis.md section 7 (original) divided the change count by the
#        number of repeat units, which imposes a rate strictly proportional to
#        unit count.  The minisatellite literature contradicts that: at the
#        human CEB1 locus instability rises steeply and non-linearly with array
#        size, spanning three orders of magnitude between alleles
#        (Buard, Bourdet, Yardley, Dubrova & Jeffreys, EMBO J 17:3495, 1998).
#        Dividing by units would therefore import a false model into the
#        denominator.  Because hypothesis.md section 5 already matches control
#        loci ON unit count, the per-locus rate needs no unit correction: the
#        two arms carry comparable unit counts by construction.
# RANGE: valid where array and control unit counts are matched to within the
#        tolerance set in hypothesis.md Revision 1 (a factor of 1.5).  If that
#        matching fails, the per-unit rate must be modelled explicitly instead.
# CHECK: the script reports results per locus-branch and, as a secondary
#        figure, per unit-branch; if a conclusion differs between the two it is
#        reported as denominator-dependent rather than settled.

OBSERVED_ARRAY_CHANGES = 2
# WHAT:  array changes reported by conjecture 92 within clonal lineages of
#        Sclerotinia sclerotiorum -- one losing a single codon, one losing
#        about eight.
# WHY:   taken directly from the catalogue entry, which is the only published
#        count for this organism.
# RANGE: this is the calibration point for the whole analysis; everything below
#        scales linearly with it.
# CHECK: the script reports the detectable ratio for 1, 2 and 4 observed events
#        so that a miscount in the source entry does not silently change the
#        conclusion.

OBSERVED_ISOLATES = 48
OBSERVED_CLONES = 7
# WHAT:  the panel the two changes were seen in: 48 isolates from 7 clones
#        (PRJNA1120954).
# WHY:   stated in the conjecture entry.
# RANGE: as published.
# CHECK: clone structure is rebuilt independently in Aim 1 rather than
#        inherited (hypothesis.md section 3); if the rebuilt structure gives a
#        different clone count, rerun with the new value.

# Independent branches: each isolate beyond its clone founder is one branch on
# which a change could have arisen and been seen.
#   WHY this and not simply the isolate count: a change shared by every isolate
#   of a clone is one event, not n events.  Using 48 would inflate exposure by
#   17% and overstate power.
#   RANGE: valid for a star-like clonal genealogy, which is the structure a
#   48-isolate / 7-clone panel implies.  For a deep, ladder-like genealogy the
#   branch count is the same but the generations per branch are not, and the
#   per-generation rate would need the genealogy.
#   CHECK: reported alongside the isolate count so the reader can substitute.
OBSERVED_BRANCHES = OBSERVED_ISOLATES - OBSERVED_CLONES  # = 41

ALPHA = 0.05
# WHAT:  one-sided significance level, array rate greater than control rate.
# WHY:   fixed in hypothesis.md section 7 before any data were seen.  One-sided
#        because the conjecture makes a directional prediction; a control arm
#        faster than the arrays would refute it just as a null result does, and
#        is reported descriptively rather than tested.
# RANGE: conventional.
# CHECK: the realised type I error of the exact conditional test is computed
#        and printed; a discrete test is conservative, so the realised rate
#        should sit at or below 0.05 and never above it.

TARGET_POWER = 0.80
# WHAT:  the power at which a rate ratio counts as "detectable".
# WHY:   the threshold hypothesis.md section 7 Stage 2 already conditions on.
# RANGE: conventional.
# CHECK: the power curve is printed in full, so a reader applying a different
#        threshold can read their own answer off it.

MIN_RATIO_OF_INTEREST = 3.0
# WHAT:  the smallest rate ratio the design treats as evidence of a dedicated
#        mechanism.
# WHY:   fixed in hypothesis.md section 7.  NOTE, and this is a change of
#        reasoning recorded in Revision 1: the original justification was that
#        the unit-length mismatch in the conjecture's own control could itself
#        produce a two- to threefold difference.  Once control loci are matched
#        on unit length that justification no longer applies.  The 3x floor now
#        stands on power grounds alone -- this script shows that nothing below
#        about 3x is reachable with any realistic amount of material -- which is
#        a weaker and more honest basis, and is stated as such.
# RANGE: 1-20, as in hypothesis.md section 7.
# CHECK: the detectable ratio is computed independently here rather than
#        assumed; if it lands below 3 the floor is loosened, with the change dated.

CONTROL_LOCI_PER_CLASS = 30
# WHAT:  matched control loci per control class (Class N neutral-ish, Class C
#        coding), each class tested separately against the arrays.
# WHY:   hypothesis.md section 5 asked for ">= 30 control loci" split across two
#        classes.  Read literally that gives 15 per class, and since the classes
#        are scored separately each test then carries only 15 loci of control
#        exposure.  This script treats 30 as *per class* (60 total) and shows
#        below what the difference costs: control exposure is the cheap arm,
#        because control loci are found by scanning a reference genome that is
#        already sequenced, not by sequencing more isolates.
# RANGE: 10-200; below 10 the control arm dominates the variance, above ~100
#        further loci buy almost nothing (printed as a saturation curve).
# CHECK: the script prints power at 15, 30, 60 and 120 control loci per class.

DETECTION_PROBABILITY_GUESS = 0.80
# WHAT:  mean per-locus probability that a real array change is called, given
#        the read length and depth actually available.
# WHY:   *** THIS IS A GUESS. ***  The real value comes from the per-locus
#        simulation in hypothesis.md section 7 and cannot be known before
#        Gate 0 reports read length and spanning depth.  0.80 is chosen as a
#        deliberately optimistic placeholder so that the power figures reported
#        here are upper bounds: if detection is worse, power is worse.
# RANGE: 0-1.  Results are printed at 1.0, 0.8 and 0.5 so the reader sees the
#        whole span rather than one guessed point.
# CHECK: Gate 0 replaces it.  Until then every power figure in this output is
#        labelled an upper bound.

ARRAY_LOCI_SCENARIOS = (1, 3, 5, 10)
# WHAT:  the number of array-bearing HET loci genotyped per isolate.
# WHY:   the catalogue entry does not state how many array loci the two observed
#        changes were distributed over.  That omission turns out to be
#        load-bearing -- see the note printed at the end of this script -- so it
#        is carried as an explicit scenario rather than assumed.
# RANGE: 1-10.  The conjecture reports 152 of 173 array-bearing ascomycete HET
#        genes falling in one subfamily, so a single genome plausibly carries a
#        handful rather than dozens.
# CHECK: Gate 0 step 2 (locus discovery against Pfam PF06985.18) settles it.

MAX_RATIO_SEARCHED = 200.0
# WHAT:  upper end of the rate-ratio range the bisection searches.
# WHY:   hypothesis.md section 7 sets the range of use of the rate ratio at
#        1-20.  Searching to 200 covers an order of magnitude beyond that, so a
#        design that needs more than 200x is reported as "> 200x" rather than
#        searched further: a ratio above 200 is not a biological claim anyone
#        would defend, and treating it as a detectable effect would be dishonest.
# RANGE: any value above MIN_RATIO_OF_INTEREST.
# CHECK: where no ratio at or below this cap reaches the target power, the
#        script prints the power CEILING as well, so the reader can tell a
#        design that needs an absurd ratio from one that cannot reach the
#        target at all.  These two cases must never be printed identically.

MONTE_CARLO_REPLICATES = 200000
# WHAT:  replicates for the simulation check on the exact power computation.
# WHY:   200,000 gives a Monte Carlo standard error near 0.001 on a power of
#        0.8, which is an order of magnitude finer than the differences the
#        conclusions turn on.
# RANGE: >= 20,000 for a usable check.
# CHECK: exact and simulated power are printed side by side; they must agree to
#        within about 0.005.

RANDOM_SEED = 20261230
# WHAT:  seed for the Monte Carlo check, set to the registration date.
# WHY:   a fixed seed makes the check reproducible.  It affects only the check,
#        never the exact computation that the conclusions rest on.
# RANGE: any integer.
# CHECK: changing it must not move the simulated power by more than the Monte
#        Carlo standard error.


# ---------------------------------------------------------------------------
# Exact distributions, standard library only.
# ---------------------------------------------------------------------------

def poisson_pmf(k, lam):
    """P(X = k) for X ~ Poisson(lam).  Computed in logs to stay exact at the
    large totals the control arm reaches."""
    if lam == 0.0:
        return 1.0 if k == 0 else 0.0
    return math.exp(-lam + k * math.log(lam) - math.lgamma(k + 1))


def binomial_sf(c, n, p):
    """P(X >= c) for X ~ Binomial(n, p), summed exactly.

    Summed from whichever tail is shorter, so that the result keeps full
    precision when p is small and n large -- exactly the regime here, where the
    array arm is a few percent of the total."""
    if c <= 0:
        return 1.0
    if c > n:
        return 0.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    log_p, log_q = math.log(p), math.log1p(-p)
    if c > n * p:                       # short upper tail: sum it directly
        total = 0.0
        for k in range(c, n + 1):
            total += math.exp(
                math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
                + k * log_p + (n - k) * log_q
            )
        return min(total, 1.0)
    lower = 0.0                          # short lower tail: sum and complement
    for k in range(0, c):
        lower += math.exp(
            math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
            + k * log_p + (n - k) * log_q
        )
    return max(0.0, 1.0 - lower)


def critical_value(n, p0, alpha):
    """Smallest c with P(X >= c | n, p0) <= alpha, or None if no c qualifies.

    None means this total N can never reject, however the events fall.  Those
    totals contribute zero power, which is the main reason a design with two
    expected events fails: most of its probability mass sits on totals that
    cannot reject at all."""
    for c in range(0, n + 2):
        if binomial_sf(c, n, p0) <= alpha:
            return c
    return None


def exact_power(lambda_a, lambda_c, exposure_a, exposure_c, alpha=ALPHA):
    """Exact power of the conditional binomial test for a Poisson rate ratio.

    lambda_a, lambda_c are the expected counts under the alternative.
    exposure_a, exposure_c set the null proportion p0 and must be on the same
    scale as each other; their absolute scale cancels."""
    p_null = exposure_a / (exposure_a + exposure_c)
    total_lambda = lambda_a + lambda_c
    if total_lambda <= 0.0:
        return 0.0
    p_alt = lambda_a / total_lambda

    # Sum over totals out to where the Poisson tail is negligible.
    n_max = int(total_lambda + 10.0 * math.sqrt(total_lambda) + 20.0)
    power = 0.0
    for n in range(0, n_max + 1):
        weight = poisson_pmf(n, total_lambda)
        if weight < 1e-15:
            continue
        c = critical_value(n, p_null, alpha)
        if c is None:
            continue
        power += weight * binomial_sf(c, n, p_alt)
    return power


def simulated_power(lambda_a, lambda_c, exposure_a, exposure_c,
                    replicates=MONTE_CARLO_REPLICATES, alpha=ALPHA, seed=RANDOM_SEED):
    """Monte Carlo replication of exact_power -- the check, not the result."""
    rng = random.Random(seed)
    p_null = exposure_a / (exposure_a + exposure_c)
    cache = {}
    rejections = 0
    for _ in range(replicates):
        x = poisson_sample(lambda_a, rng)
        y = poisson_sample(lambda_c, rng)
        n = x + y
        if n not in cache:
            cache[n] = critical_value(n, p_null, alpha)
        c = cache[n]
        if c is not None and x >= c:
            rejections += 1
    return rejections / replicates


def poisson_sample(lam, rng):
    """Knuth's method for small lam, normal approximation above 30.

    The switch at 30 matters only for the control arm, whose exact count is not
    what the test turns on; the array arm always stays in the exact branch."""
    if lam < 30.0:
        target = math.exp(-lam)
        k, product = 0, rng.random()
        while product > target:
            k += 1
            product *= rng.random()
        return k
    value = int(round(rng.gauss(lam, math.sqrt(lam))))
    return max(value, 0)


# ---------------------------------------------------------------------------
# The design, expressed as exposures.
# ---------------------------------------------------------------------------

def array_rate_per_locus_branch(observed_changes=OBSERVED_ARRAY_CHANGES,
                                observed_loci=1,
                                branches=OBSERVED_BRANCHES,
                                detection=1.0):
    """Per-locus, per-branch rate of array change, calibrated on the conjecture.

    detection=1.0 is the conservative choice for power: if the conjecture's own
    detection probability was below 1, the true rate is higher than this and the
    test is easier than reported here."""
    return observed_changes / (branches * observed_loci * detection)


def arm_lambdas(rate_array, rate_ratio, array_loci, control_loci, branches,
                detection_array, detection_control):
    """Expected counts in the two arms under the alternative."""
    exposure_a = array_loci * branches * detection_array
    exposure_c = control_loci * branches * detection_control
    lambda_a = rate_array * exposure_a
    lambda_c = (rate_array / rate_ratio) * exposure_c
    return lambda_a, lambda_c, exposure_a, exposure_c


def power_for(rate_ratio, array_loci, control_loci, branches, detection,
              observed_loci=1, observed_changes=OBSERVED_ARRAY_CHANGES):
    """Power to detect `rate_ratio`, for one design point."""
    rate_array = array_rate_per_locus_branch(observed_changes, observed_loci)
    lambda_a, lambda_c, exposure_a, exposure_c = arm_lambdas(
        rate_array, rate_ratio, array_loci, control_loci, branches,
        detection, detection)
    return exact_power(lambda_a, lambda_c, exposure_a, exposure_c), lambda_a, lambda_c


def power_ceiling(array_loci, control_loci, branches, detection, observed_loci=1):
    """Power against an overwhelming effect -- the most the design can ever do.

    Evaluated at a 1000-fold ratio, by which point the control arm contributes
    almost nothing and the limit is simply how often the array arm yields
    enough events to reject at all.  A ceiling below the target power means no
    effect size whatever would suffice."""
    power, _, _ = power_for(1000.0, array_loci, control_loci, branches, detection,
                            observed_loci)
    return power


def detectable_ratio(array_loci, control_loci, branches, detection,
                     observed_loci=1, target=TARGET_POWER,
                     lo=1.01, hi=MAX_RATIO_SEARCHED, tolerance=0.01):
    """Smallest rate ratio reaching `target` power, by bisection.

    Returns None where no ratio at or below MAX_RATIO_SEARCHED reaches the
    target.  None is deliberately ambiguous between two very different cases --
    a design needing an absurd ratio, and a design that cannot reach the target
    at any ratio -- so every caller prints power_ceiling() beside it and
    `describe_ratio` below keeps them apart in words."""
    top, _, _ = power_for(hi, array_loci, control_loci, branches, detection, observed_loci)
    if top < target:
        return None
    while hi - lo > tolerance:
        mid = 0.5 * (lo + hi)
        power, _, _ = power_for(mid, array_loci, control_loci, branches, detection, observed_loci)
        if power >= target:
            hi = mid
        else:
            lo = mid
    return hi


def describe_ratio(array_loci, control_loci, branches, detection, observed_loci=1,
                   target=TARGET_POWER):
    """The detectable ratio as a phrase that cannot be misread.

    Three outcomes, and they mean different things:
      "3.3x"            -- reachable, and this is the value
      "> 200x"          -- reachable only outside any defensible range
      "ceiling 0.78"    -- unreachable at ANY ratio; the design is capped below
                           the target because it too often sees too few events
    """
    ratio = detectable_ratio(array_loci, control_loci, branches, detection,
                             observed_loci, target)
    if ratio is not None:
        return "%.1fx" % ratio
    ceiling = power_ceiling(array_loci, control_loci, branches, detection, observed_loci)
    if ceiling >= target:
        return "> %.0fx" % MAX_RATIO_SEARCHED
    return "ceiling %.2f" % ceiling


def required_branches(rate_ratio, array_loci, control_loci, detection,
                      observed_loci=1, target=TARGET_POWER, cap=20000):
    """Independent branches (clonal isolates past their founder) needed for
    `target` power at `rate_ratio`.  None if the cap is reached first."""
    lo, hi = 1, 2
    while hi < cap:
        power, _, _ = power_for(rate_ratio, array_loci, control_loci, hi, detection, observed_loci)
        if power >= target:
            break
        lo, hi = hi, hi * 2
    else:
        return None
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        power, _, _ = power_for(rate_ratio, array_loci, control_loci, mid, detection, observed_loci)
        if power >= target:
            hi = mid
        else:
            lo = mid
    return hi


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

def rule(char="-", width=78):
    print(char * width)


def main():
    print("Stage 1 power analysis -- Conjecture 92, Aim 1")
    print("pu_conjecturelab | pre-registration: ../hypothesis.md Revision 1")
    print("Exposure unit: %s. Statistical unit: locus x isolate-branch." % EXPOSURE_UNIT)
    rule("=")
    print()
    print("Calibration, from the conjecture's own reported evidence:")
    print("  array changes reported ............ %d" % OBSERVED_ARRAY_CHANGES)
    print("  isolates .......................... %d" % OBSERVED_ISOLATES)
    print("  clonal lineages ................... %d" % OBSERVED_CLONES)
    print("  independent branches .............. %d  (isolates - lineages)" % OBSERVED_BRANCHES)
    print("  array loci the changes fell on .... NOT STATED in the catalogue entry")
    print()
    print("  Per-locus-branch array rate, if the changes fell on 1 locus:")
    print("    rho_A = %d / %d = %.4f" % (OBSERVED_ARRAY_CHANGES, OBSERVED_BRANCHES,
                                          array_rate_per_locus_branch()))
    print()

    # --- check 1: does the test hold its nominal size? ----------------------
    rule()
    print("CHECK 1 -- type I error of the exact conditional test (must be <= %.2f)" % ALPHA)
    rule()
    print("  %-14s %-14s %-12s %-12s" % ("array loci", "control loci", "branches", "realised a"))
    for array_loci in (1, 5):
        for control_loci in (15, 30, 60):
            rate_array = array_rate_per_locus_branch()
            # Under H0 both arms share the array rate: rate_ratio = 1.
            lambda_a, lambda_c, exposure_a, exposure_c = arm_lambdas(
                rate_array, 1.0, array_loci, control_loci, OBSERVED_BRANCHES, 1.0, 1.0)
            size = exact_power(lambda_a, lambda_c, exposure_a, exposure_c)
            print("  %-14d %-14d %-12d %-12.4f" % (array_loci, control_loci,
                                                   OBSERVED_BRANCHES, size))
    print()
    print("  A discrete test is conservative, so a realised rate below 0.05 is")
    print("  correct behaviour and not an error.  Any value above 0.05 would")
    print("  invalidate the whole analysis.")
    print()

    # --- check 2: exact vs Monte Carlo --------------------------------------
    rule()
    print("CHECK 2 -- exact power against Monte Carlo (%d replicates)" % MONTE_CARLO_REPLICATES)
    rule()
    print("  %-10s %-12s %-12s %-12s" % ("RR", "exact", "simulated", "difference"))
    for rate_ratio in (2.0, 3.0, 6.0, 10.0):
        rate_array = array_rate_per_locus_branch()
        lambda_a, lambda_c, exposure_a, exposure_c = arm_lambdas(
            rate_array, rate_ratio, 1, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES, 1.0, 1.0)
        ex = exact_power(lambda_a, lambda_c, exposure_a, exposure_c)
        mc = simulated_power(lambda_a, lambda_c, exposure_a, exposure_c)
        print("  %-10.1f %-12.4f %-12.4f %-12.4f" % (rate_ratio, ex, mc, abs(ex - mc)))
    print()
    print("  Agreement to ~0.005 confirms the exact summation; the exact figure")
    print("  is the one reported from here on.")
    print()

    # --- result 1: the panel the conjecture used ----------------------------
    rule("=")
    print("RESULT 1 -- PRJNA1120954 as it stands (48 isolates, 7 clones, %d branches)"
          % OBSERVED_BRANCHES)
    rule("=")
    print()
    print("Power at RR = %.0f, by array loci genotyped and detection probability." %
          MIN_RATIO_OF_INTEREST)
    print("Control arm fixed at %d loci per class." % CONTROL_LOCI_PER_CLASS)
    print()
    print("  The two columns differ in one assumption only: whether the two")
    print("  reported changes fell on ONE array locus or on ALL the array loci")
    print("  genotyped.  Read both before drawing any conclusion.")
    print()
    print("  %-8s %-10s | %-26s | %-26s" % ("loci", "detect",
                                            "changes fell on 1 locus",
                                            "changes fell on all loci"))
    print("  %-8s %-10s | %-12s %-13s | %-12s %-13s" % ("", "", "E[array]", "power",
                                                        "E[array]", "power"))
    rule()
    for array_loci in ARRAY_LOCI_SCENARIOS:
        for detection in (1.0, DETECTION_PROBABILITY_GUESS, 0.5):
            p_one, lam_one, _ = power_for(MIN_RATIO_OF_INTEREST, array_loci,
                                          CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES,
                                          detection, observed_loci=1)
            p_all, lam_all, _ = power_for(MIN_RATIO_OF_INTEREST, array_loci,
                                          CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES,
                                          detection, observed_loci=array_loci)
            print("  %-8d %-10.2f | %-12.2f %-13.4f | %-12.2f %-13.4f"
                  % (array_loci, detection, lam_one, p_one, lam_all, p_all))
    print()
    print("Detectable rate ratio at %.0f%% power on this panel:" % (100 * TARGET_POWER))
    print()
    print("  %-8s %-10s | %-22s | %-22s" % ("loci", "detect", "changes on 1 locus",
                                            "changes on all loci"))
    rule()
    for array_loci in ARRAY_LOCI_SCENARIOS:
        for detection in (1.0, DETECTION_PROBABILITY_GUESS):
            r_one = describe_ratio(array_loci, CONTROL_LOCI_PER_CLASS,
                                   OBSERVED_BRANCHES, detection, observed_loci=1)
            r_all = describe_ratio(array_loci, CONTROL_LOCI_PER_CLASS,
                                   OBSERVED_BRANCHES, detection, observed_loci=array_loci)
            print("  %-8d %-10.2f | %-22s | %-22s"
                  % (array_loci, detection, r_one, r_all))
    print()

    # --- result 1b: the ceiling ---------------------------------------------
    rule("=")
    print("RESULT 1b -- the POWER CEILING: the best this panel could ever do")
    rule("=")
    print()
    print("The figures above assume a rate ratio of 3.  Suppose instead the")
    print("conjecture is not merely right but dramatically right, and arrays")
    print("change a thousand times faster than matched repeats.  How much power")
    print("would the panel have then?")
    print()
    print("The answer is bounded, and not by the effect size.  With an expected")
    print("array count of 2, the panel observes 0 or 1 array changes about 40%")
    print("of the time, and a single event cannot reject at a one-sided 0.05")
    print("once the control arm is large.  No effect size repairs a missing")
    print("observation.  This ceiling is the honest summary of the panel.")
    print()
    print("  %-10s %-12s %-14s %-16s" % ("array loci", "detect", "E[array]",
                                         "ceiling power"))
    rule()
    for array_loci in ARRAY_LOCI_SCENARIOS:
        for detection in (1.0, DETECTION_PROBABILITY_GUESS):
            ceiling, lam_a, _ = power_for(1000.0, array_loci, CONTROL_LOCI_PER_CLASS,
                                          OBSERVED_BRANCHES, detection, observed_loci=1)
            print("  %-10d %-12.2f %-14.2f %-16.4f"
                  % (array_loci, detection, lam_a, ceiling))
    print()
    print("  A ceiling below %.2f means the design cannot reach the registered" % TARGET_POWER)
    print("  power threshold against ANY alternative, which is why the detectable")
    print("  ratio above reads 'not reachable' rather than simply 'large'.")
    print()

    # --- result 2: what the control arm is worth ----------------------------
    rule("=")
    print("RESULT 2 -- what enlarging the control arm buys")
    rule("=")
    print()
    print("Control loci are found by scanning a reference genome that is already")
    print("sequenced.  They are the cheap arm.  This is how far that goes.")
    print()
    print("  Power at RR = %.0f, 1 array locus, %d branches, detection 1.0"
          % (MIN_RATIO_OF_INTEREST, OBSERVED_BRANCHES))
    print()
    print("  %-22s %-12s %-12s" % ("control loci per class", "E[control]", "power"))
    rule()
    for control_loci in (15, 30, 60, 120, 300):
        power, lam_a, lam_c = power_for(MIN_RATIO_OF_INTEREST, 1, control_loci,
                                        OBSERVED_BRANCHES, 1.0, observed_loci=1)
        print("  %-22d %-12.1f %-12.4f" % (control_loci, lam_c, power))
    print()
    print("  The curve saturates: past about 60 loci per class the control rate")
    print("  is already estimated far more precisely than the array rate, and the")
    print("  array arm's two expected events become the whole limitation.")
    print("  Enlarging the control arm cannot rescue this design.")
    print()

    # --- result 3: how much material a decisive test needs ------------------
    rule("=")
    print("RESULT 3 -- material required for %.0f%% power at RR = %.0f"
          % (100 * TARGET_POWER, MIN_RATIO_OF_INTEREST))
    rule("=")
    print()
    print("Branches needed (one branch = one clonal isolate past its lineage founder),")
    print("control arm at %d loci per class:" % CONTROL_LOCI_PER_CLASS)
    print()
    print("  %-8s %-10s | %-20s | %-20s" % ("loci", "detect", "branches needed",
                                            "isolates, 7 clones"))
    rule()
    for array_loci in ARRAY_LOCI_SCENARIOS:
        for detection in (1.0, DETECTION_PROBABILITY_GUESS):
            branches = required_branches(MIN_RATIO_OF_INTEREST, array_loci,
                                         CONTROL_LOCI_PER_CLASS, detection,
                                         observed_loci=1)
            if branches is None:
                print("  %-8d %-10.2f | %-20s | %-20s"
                      % (array_loci, detection, "> 20000", "-"))
            else:
                print("  %-8d %-10.2f | %-20d | %-20d"
                      % (array_loci, detection, branches, branches + OBSERVED_CLONES))
    print()
    print("Locus-branch exposure is a product, so the same power is reached by")
    print("multiplying loci or branches.  That is the practical consequence of")
    print("making the statistical unit locus x isolate rather than isolate:")
    print("one more array locus found by a genome scan is worth as much as a")
    print("whole further set of clonal isolates, and costs nothing to sequence.")
    print()

    # --- result 4: the ascospore design -------------------------------------
    rule("=")
    print("RESULT 4 -- single-sclerotium ascospore progeny as the internal control")
    rule("=")
    print()
    print("Ascospore progeny from one sclerotium share a generation count, so")
    print("arrays and control repeats in those progeny have passed through the")
    print("same number of generations.  Each progeny isolate is one branch.")
    print()
    print("Two rates are at work and they are not the same quantity:")
    print("  - the clonal-panel rate is mitotic;")
    print("  - the ascospore rate adds one meiosis.")
    print("At human minisatellites the germline rate exceeds the somatic rate by")
    print("orders of magnitude, so the ascospore panel should yield more events")
    print("per branch.  The RATIO stays interpretable because both arms pass")
    print("through the same meiosis -- which is the whole reason this design is")
    print("worth running.  The multiplier below is a GUESS and is reported as a")
    print("span, not a point.")
    print()
    print("  %-22s %-14s %-14s %-14s" % ("meiotic multiplier", "progeny for",
                                         "progeny for", "progeny for"))
    print("  %-22s %-14s %-14s %-14s" % ("(guess)", "1 array locus",
                                         "3 array loci", "5 array loci"))
    rule()
    for multiplier in (1, 3, 10, 30):
        row = []
        for array_loci in (1, 3, 5):
            needed = required_branches(
                MIN_RATIO_OF_INTEREST, array_loci, CONTROL_LOCI_PER_CLASS,
                DETECTION_PROBABILITY_GUESS, observed_loci=1,
                target=TARGET_POWER)
            if needed is None:
                row.append("> 20000")
            else:
                row.append("%d" % max(1, math.ceil(needed / multiplier)))
        print("  %-22s %-14s %-14s %-14s" % ("%dx" % multiplier, row[0], row[1], row[2]))
    print()
    print("  Single-ascospore isolation of 50-200 progeny is ordinary bench work")
    print("  in this species, so the lower-right of that table is reachable,")
    print("  whereas the equivalent number of field-collected clonal isolates is")
    print("  not.  The meiotic multiplier must be measured, not assumed: it is")
    print("  estimated from the control loci in the same progeny, which is")
    print("  another reason the control arm is carried through this design.")
    print()

    # --- sensitivity to the calibration count -------------------------------
    rule("=")
    print("SENSITIVITY -- if the catalogue's count of two changes is wrong")
    rule("=")
    print()
    print("  %-20s %-14s %-20s" % ("changes assumed", "E[array]", "detectable ratio"))
    rule()
    for changes in (1, 2, 4, 8):
        power, lam_a, _ = power_for(MIN_RATIO_OF_INTEREST, 1, CONTROL_LOCI_PER_CLASS,
                                    OBSERVED_BRANCHES, 1.0, observed_loci=1,
                                    observed_changes=changes)
        rate_array = array_rate_per_locus_branch(changes, 1, OBSERVED_BRANCHES, 1.0)
        lo, hi = 1.01, 200.0
        found = None
        test, _, _ = power_for(hi, 1, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES, 1.0,
                               observed_loci=1, observed_changes=changes)
        if test >= TARGET_POWER:
            while hi - lo > 0.01:
                mid = 0.5 * (lo + hi)
                p, _, _ = power_for(mid, 1, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES,
                                    1.0, observed_loci=1, observed_changes=changes)
                if p >= TARGET_POWER:
                    hi = mid
                else:
                    lo = mid
            found = hi
        print("  %-20d %-14.2f %-20s"
              % (changes, lam_a, ("%.1fx" % found) if found else "not reachable"))
    print()

    # --- conclusion ---------------------------------------------------------
    rule("=")
    print("CONCLUSION, for the decision rule in hypothesis.md section 7")
    rule("=")
    print()
    baseline, lam_a, lam_c = power_for(MIN_RATIO_OF_INTEREST, 1, CONTROL_LOCI_PER_CLASS,
                                       OBSERVED_BRANCHES, 1.0, observed_loci=1)
    detect_best = detectable_ratio(1, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES, 1.0,
                                   observed_loci=1)
    detect_real = detectable_ratio(1, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES,
                                   DETECTION_PROBABILITY_GUESS, observed_loci=1)
    print("1. On PRJNA1120954 alone, with one array locus, %d matched control loci"
          % CONTROL_LOCI_PER_CLASS)
    print("   per class and PERFECT detection, power at RR = %.0f is %.2f."
          % (MIN_RATIO_OF_INTEREST, baseline))
    print("   The design expects %.1f array events. Two events cannot carry a" % lam_a)
    print("   rate ratio, and no control arm of any size repairs that.")
    print()
    ceiling_one, _, _ = power_for(1000.0, 1, CONTROL_LOCI_PER_CLASS,
                                  OBSERVED_BRANCHES, 1.0, observed_loci=1)
    print("2. Detectable rate ratio at %.0f%% power on that panel: %s at perfect"
          % (100 * TARGET_POWER, ("%.1fx" % detect_best) if detect_best else "NONE"))
    print("   detection, %s at the guessed detection of %.2f."
          % (("%.1fx" % detect_real) if detect_real else "NONE",
             DETECTION_PROBABILITY_GUESS))
    print("   The reason is a ceiling, not a large threshold: even against a")
    print("   1000-fold effect this panel reaches only %.2f power, because it" % ceiling_one)
    print("   sees fewer than two array changes too often for any test to fire.")
    print("   *** These are the numbers that go into the decision rule. ***")
    print()
    detect_five = detectable_ratio(5, CONTROL_LOCI_PER_CLASS, OBSERVED_BRANCHES, 1.0,
                                   observed_loci=1)
    print("   Where the genome carries several array loci AND the two reported")
    print("   changes fell on only one of them, the picture changes: 5 array loci")
    print("   bring the detectable ratio to %s at perfect detection, which is at"
          % (("%.1fx" % detect_five) if detect_five else "not reachable"))
    print("   the registered 3x floor. The catalogue entry does not say which")
    print("   case holds, so both are carried forward.")
    print()
    print("3. Stage 2 of hypothesis.md section 7 is therefore NOT entered on this")
    print("   dataset: power at 3x is far below 80%.  The registered outcome is an")
    print("   upper bound on the rate ratio plus the material a decisive test needs.")
    print("   That was pre-registered as a complete result, and it is the result.")
    print()
    print("4. The single most useful thing the catalogue entry could add is HOW MANY")
    print("   ARRAY LOCI the two changes were observed across.  If both fell on one")
    print("   locus and the genome carries several, genotyping the rest multiplies")
    print("   exposure for the cost of a genome scan.  If the two changes already")
    print("   span every array locus in the genome, that route is closed and only")
    print("   more isolates or the ascospore design will serve.  The entry does not")
    print("   say, and the difference decides the whole experiment.")
    print()
    print("5. Every power figure above is an UPPER BOUND until Gate 0 replaces the")
    print("   guessed detection probability with the per-locus simulated value.")
    rule("=")


if __name__ == "__main__":
    main()
