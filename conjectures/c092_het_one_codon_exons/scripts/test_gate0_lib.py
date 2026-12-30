#!/usr/bin/env python3
"""Check gate0_lib.py on synthetic sequence, where the answer is known.

The real discovery runs on the reference genome, on the cluster. This test
plants loci whose category is known in advance and requires the library to
recover each one, so the logic is verified before it is ever pointed at real
data. Run it anywhere, standard library only:

    python3 test_gate0_lib.py

It exits non-zero on the first failure and prints what it expected.
"""

import io
import random
import sys

import gate0_lib as lib


FAILURES = []


def check(condition, message):
    if condition:
        print("  pass  %s" % message)
    else:
        print("  FAIL  %s" % message)
        FAILURES.append(message)


def random_dna(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def one_codon_exon_unit(rng, intron_length=46, exon_length=3):
    """exon(3 nt) + GT ... intron ... AG -- the architecture of the conjecture."""
    exon = random_dna(exon_length, rng)
    middle = random_dna(intron_length - 4, rng)
    return exon + "GT" + middle + "AG"


def plain_unit(rng, length):
    """A repeat unit with no splice-site signature anywhere in it."""
    while True:
        unit = "".join(rng.choice("ACT") for _ in range(length))
        if "GT" not in unit and "AG" not in unit:
            return unit


def variant_of(consensus, rng, identity=0.88, protect=()):
    """A unit that differs from the consensus but stays close to it.

    Real tandem repeat units are variants of one consensus: the purity criterion
    requires them to be >= 70% identical to one another, while the distinct-unit
    criterion requires >= 5 of them to be distinguishable. Both hold at once --
    at a 49 nt unit, 88% identity leaves about six differing positions, which is
    ample to tell units apart. Synthetic units drawn independently at random
    satisfy the second criterion and fail the first, which is not what a genome
    contains. Positions listed in `protect` are never mutated, which is how
    splice sites behave.
    """
    chars = list(consensus)
    protected = set(protect)
    changeable = [i for i in range(len(chars)) if i not in protected]
    n_changes = max(1, int(round(len(chars) * (1.0 - identity))))
    for i in rng.sample(changeable, min(n_changes, len(changeable))):
        chars[i] = rng.choice([b for b in "ACGT" if b != chars[i]])
    return "".join(chars)


def build_array(rng, units=12, intron_length=46, exon_length=3, distinct=6):
    """A tandem array of one-codon exons, `distinct` variants among them.

    The GT at the intron start and the AG at its end are protected, as conserved
    splice sites are, so every variant keeps the signature the scan looks for.
    """
    consensus = one_codon_exon_unit(rng, intron_length, exon_length)
    gt = exon_length
    ag = len(consensus) - 2
    protect = (gt, gt + 1, ag, ag + 1)
    pool = [consensus] + [variant_of(consensus, rng, protect=protect)
                          for _ in range(distinct - 1)]
    return "".join(pool[i % distinct] for i in range(units))


def build_plain_repeat(rng, units=12, period=49, distinct=6):
    """A tandem repeat with no splice-site signature, units >= 70% identical."""
    consensus = plain_unit(rng, period)
    pool = [consensus] + [variant_of(consensus, rng) for _ in range(distinct - 1)]
    return "".join(pool[i % distinct] for i in range(units))


def main():
    rng = random.Random(20261230)

    print("gate0_lib checks -- synthetic sequence, known answers")
    print("=" * 70)
    print()
    print("Parameters read from ../parameters.json, not restated here:")
    print("  unit length band        %d-%d nt" % lib.UNIT_LENGTH_BAND_NT)
    print("  minimum units           %d" % lib.MIN_UNIT_COUNT)
    print("  minimum distinct units  %d" % lib.MIN_DISTINCT_UNITS)
    print("  minimum purity          %.2f" % lib.MIN_INTER_UNIT_IDENTITY)
    print("  unit count tolerance    %.1fx" % lib.UNIT_COUNT_TOLERANCE)
    print("  HET exclusion zone      %d kb" % lib.HET_EXCLUSION_KB)
    print("  read length             %d bp" % lib.READ_LENGTH_NT)
    print()

    # -- 1. The exon-intron signature ------------------------------------
    print("1. One-codon-exon signature")
    good = one_codon_exon_unit(rng, intron_length=46)
    check(lib.looks_like_one_codon_exon_unit(good),
          "a 3 nt exon plus a 46 nt GT..AG intron is recognised")
    check(not lib.looks_like_one_codon_exon_unit(plain_unit(rng, 49)),
          "a unit with no splice sites is rejected")
    no_ag = random_dna(3, rng) + "GT" + "".join(rng.choice("CT") for _ in range(44))
    check(not lib.looks_like_one_codon_exon_unit(no_ag),
          "GT with no AG to close the intron is rejected")
    print()

    # -- 1b. The specificity of the signature, MEASURED ------------------
    print("1b. How often random sequence passes, measured not assumed")
    per_unit = lib.signature_chance_rate(49, replicates=4000)
    in_phase = lib.signature_chance_rate(49, replicates=4000, phase_consistent=True)
    print("     a random 49 nt unit carries the signature at SOME rotation: %.4f"
          % per_unit)
    print("     a random 12-unit repeat clears the IN-PHASE array call:     %.4f"
          % in_phase)
    check(per_unit > 0.4,
          "the per-unit signature is near-worthless on its own, as measured (%.2f)"
          % per_unit)
    check(in_phase < 0.01,
          "requiring the units to agree on phase restores specificity (%.4f < 0.01)"
          % in_phase)
    print("     This is why classify() calls arrays from array_phase_support and")
    print("     never from array_unit_fraction. The first version of this library")
    print("     used the fraction, and would have called about a third of random")
    print("     tandem repeats an array.")
    print()

    # -- 2. Finding a planted array --------------------------------------
    print("2. Recovering a planted array from sequence")
    array_seq = build_array(rng, units=12, intron_length=46, distinct=6)
    flank = random_dna(600, rng)
    contig = flank + array_seq + flank
    array_start = len(flank) + 1
    found = lib.find_tandem_repeats("chr1", contig)
    hit = [r for r in found if abs(r.start - array_start) <= 60]
    check(bool(hit), "the planted array is found at the planted position")
    if hit:
        repeat = hit[0]
        check(repeat.period == 49,
              "unit length read as 49 nt, planted 49 (got %d)" % repeat.period)
        check(repeat.unit_count >= lib.MIN_UNIT_COUNT,
              "unit count %d meets the minimum of %d"
              % (repeat.unit_count, lib.MIN_UNIT_COUNT))
        check(repeat.distinct_units_exact >= lib.MIN_DISTINCT_UNITS,
              "distinct units %d meets the minimum of %d, planted 6"
              % (repeat.distinct_units_exact, lib.MIN_DISTINCT_UNITS))
        offset, support = lib.array_phase_support(repeat)
        check(support >= lib.ARRAY_UNIT_FRACTION_MINIMUM,
              "in-phase support %.2f reaches the array cut of %.2f, at offset %s"
              % (support, lib.ARRAY_UNIT_FRACTION_MINIMUM, offset))
        plain_repeat = lib.Repeat("chrX", 1, 12 * 49, 49, 12, 95.0, "",
                                  build_plain_repeat(rng, units=12, period=49,
                                                     distinct=6))
        _, plain_support = lib.array_phase_support(plain_repeat)
        check(plain_support < lib.ARRAY_UNIT_FRACTION_MINIMUM,
              "a repeat with no splice sites scores %.2f, below the cut"
              % plain_support)
    print()

    # -- 3. Classification -----------------------------------------------
    print("3. Classification into the design's categories")
    het_regions = [("chr1", array_start - 200, array_start + len(array_seq) + 200)]
    cds_regions = [("chr2", 1, 5000)]
    if hit:
        category, reasons = lib.classify(hit[0], het_regions, cds_regions)
        check(category == "array",
              "a signature repeat inside a HET gene is called 'array' (got %r)" % category)

    plain = lib.Repeat("chr3", 1000, 1000 + 12 * 49 - 1, 49, 12, 95.0, "",
                       build_plain_repeat(rng, units=12, period=49, distinct=6))
    category, reasons = lib.classify(plain, het_regions, cds_regions)
    check(category == "control_class_N",
          "an eligible non-coding repeat far from HET is Class N (got %r, %s)"
          % (category, reasons))

    coding = lib.Repeat("chr2", 2000, 2000 + 12 * 49 - 1, 49, 12, 95.0, "",
                        build_plain_repeat(rng, units=12, period=49, distinct=6))
    category, reasons = lib.classify(coding, het_regions, cds_regions)
    check(category == "control_class_C",
          "the same repeat inside a non-HET coding region is Class C (got %r)" % category)

    near_het = lib.Repeat("chr1", array_start + len(array_seq) + 2000,
                          array_start + len(array_seq) + 2000 + 12 * 49 - 1,
                          49, 12, 95.0, "",
                          build_plain_repeat(rng, units=12, period=49, distinct=6))
    category, reasons = lib.classify(near_het, het_regions, cds_regions)
    check(category == "excluded_het",
          "a repeat 2 kb from a HET domain is excluded, not used as a control (got %r)"
          % category)
    print()

    # -- 4. The criteria that reject -------------------------------------
    print("4. Each matching criterion rejects what it should")
    few_distinct = lib.Repeat("chr3", 1, 12 * 49, 49, 12, 99.0, "",
                              build_plain_repeat(rng, units=12, period=49, distinct=3))
    category, reasons = lib.classify(few_distinct, het_regions, cds_regions)
    check(category == "rejected" and any("distinct" in r for r in reasons),
          "3 distinct units is rejected, needing %d" % lib.MIN_DISTINCT_UNITS)

    short = lib.Repeat("chr3", 1, 6 * 49, 49, 6, 99.0, "",
                       build_plain_repeat(rng, units=6, period=49, distinct=6))
    category, reasons = lib.classify(short, het_regions, cds_regions)
    check(category == "rejected" and any("units" in r for r in reasons),
          "6 units is rejected, needing %d" % lib.MIN_UNIT_COUNT)

    # The new criterion from detection_c092_gate0.py RESULT 2.
    long_unit = lib.Repeat("chr3", 1, 12 * 100, 100, 12, 99.0, "",
                           build_plain_repeat(rng, units=12, period=100, distinct=6))
    category, reasons = lib.classify(long_unit, het_regions, cds_regions)
    check(category == "rejected" and any("unreadable" in r for r in reasons),
          "a 100 nt unit is rejected as unreadable at %d bp reads -- the gap"
          % lib.READ_LENGTH_NT)
    check(not long_unit.readable_at(150) and lib.Repeat(
              "c", 1, 1, 74, 12, 99.0, "", "A" * 74 * 12).readable_at(150),
          "the readable cut sits at 74 nt for a 150 bp read")

    wide_count = lib.Repeat("chr3", 1, 40 * 49, 49, 40, 99.0, "",
                            build_plain_repeat(rng, units=40, period=49, distinct=6))
    category, reasons = lib.classify(wide_count, het_regions, cds_regions,
                                     array_unit_count=12)
    check(category == "rejected" and any("unit count" in r for r in reasons),
          "40 units against an array's 12 is rejected by the %.1fx tolerance"
          % lib.UNIT_COUNT_TOLERANCE)
    print()

    # -- 5. The summary that answers G0.4 and G0.5 ------------------------
    print("5. The summary that answers G0.4 and G0.5")
    population = [plain, coding, near_het, few_distinct, short, long_unit]
    if hit:
        population.append(hit[0])
    summary = lib.summarise(population, het_regions, cds_regions)
    check(summary["G0_5_array_loci"] == (1 if hit else 0),
          "G0.5 array locus count is %d" % summary["G0_5_array_loci"])
    check(summary["class_N"] == 1 and summary["class_C"] == 1,
          "control counts are 1 and 1 by class")
    check(summary["G0_4_met"] is False,
          "G0.4 correctly reports NOT met at 1 locus per class, needing %d"
          % lib.MIN_LOCI_PER_CLASS)

    many = [lib.Repeat("chr3", 1 + i * 10000, i * 10000 + 12 * 49, 49, 12, 99.0, "",
                       build_plain_repeat(rng, units=12, period=49, distinct=6))
            for i in range(lib.MIN_LOCI_PER_CLASS)]
    many += [lib.Repeat("chr2", 1 + i * 10, i * 10 + 12 * 49, 49, 12, 99.0, "",
                        build_plain_repeat(rng, units=12, period=49, distinct=6))
             for i in range(lib.MIN_LOCI_PER_CLASS)]
    summary = lib.summarise(many, het_regions, [("chr2", 1, 10 ** 7)])
    check(summary["G0_4_met"] is True,
          "G0.4 reports met at %d per class" % lib.MIN_LOCI_PER_CLASS)
    print()

    # -- 6. The TRF parser ------------------------------------------------
    print("6. Tandem Repeats Finder .dat parser")
    dat = io.StringIO(
        "Tandem Repeats Finder Program written by:\n"
        "Sequence: chr1 something\n"
        "\n"
        "Parameters: 2 7 7 80 10 50 500\n"
        "\n"
        "1001 1588 49 12.0 49 95 2 1050 25 25 25 25 1.99 "
        + "A" * 49 + " " + "A" * 588 + "\n"
        "garbage line with too few fields\n"
    )
    repeats, skipped = lib.parse_trf_dat(dat)
    check(len(repeats) == 1, "one data line parsed (got %d)" % len(repeats))
    check(skipped == 1, "one malformed line counted as skipped (got %d)" % skipped)
    if repeats:
        check(repeats[0].chrom == "chr1" and repeats[0].start == 1001
              and repeats[0].period == 49,
              "chromosome, start and period read correctly")
    print()

    # -- 7. hmmsearch and GFF parsers -------------------------------------
    print("7. hmmsearch and GFF parsers")
    domtbl = io.StringIO(
        "# target name        accession   tlen query name ...\n"
        + " ".join(["XP_001.1", "-", "500", "HET", "PF06985.18", "120",
                    "1e-20", "70.1", "0.1", "1", "2", "1e-22", "5e-19",
                    "68.0", "0.0", "5", "110", "200", "305", "198", "307",
                    "0.95", "description"]) + "\n"
        + " ".join(["XP_001.1", "-", "500", "HET", "PF06985.18", "120",
                    "1e-20", "70.1", "0.1", "2", "2", "1e-18", "4e-15",
                    "55.0", "0.0", "8", "112", "400", "505", "398", "507",
                    "0.93", "description"]) + "\n")
    hits = lib.parse_hmmsearch_domtbl(domtbl)
    check(hits.get("XP_001.1") == 2,
          "a protein with two HET domains is counted twice (got %s)" % hits)

    gff = io.StringIO(
        "##gff-version 3\n"
        "chr1\tRefSeq\tCDS\t100\t400\t.\t+\t0\tID=cds-XP_001.1;protein_id=XP_001.1\n"
        "chr1\tRefSeq\tCDS\t900\t1200\t.\t+\t0\tID=cds-XP_002.1;protein_id=XP_002.1\n"
        "chr1\tRefSeq\tgene\t100\t400\t.\t+\t.\tID=gene-A\n")
    regions = lib.parse_gff_regions(gff)
    check(len(regions) == 2, "two CDS regions read, genes skipped (got %d)" % len(regions))
    het = lib.het_regions_from(regions, hits)
    check(het == [("chr1", 100, 400)],
          "only the HET-carrying protein's CDS becomes a HET region (got %s)" % het)
    print()

    print("=" * 70)
    if FAILURES:
        print("%d CHECK(S) FAILED" % len(FAILURES))
        for f in FAILURES:
            print("  - " + f)
        return 1
    print("all checks pass -- the logic behaves on sequence whose answer is known")
    print()
    print("What this does NOT show: that the real genome contains any arrays, or")
    print("30 control loci per class. That is Gate 0 step 2 and it needs the")
    print("reference genome, which this environment cannot reach. The point of")
    print("this test is that when the cluster runs the scan, the scan is already")
    print("known to classify correctly.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
