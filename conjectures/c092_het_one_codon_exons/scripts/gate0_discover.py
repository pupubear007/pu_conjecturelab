#!/usr/bin/env python3
"""Gate 0 step 2 driver -- answers G0.3, G0.4 and G0.5 on the real genome.

Run by gate0_02_discovery.sbatch on the cluster, after Tandem Repeats Finder and
hmmsearch have produced their outputs. All the logic lives in gate0_lib.py and
is verified by test_gate0_lib.py on synthetic sequence before this ever touches
real data.

    python3 gate0_discover.py \
        --trf      data/reference.trf.dat \
        --genome   data/reference.fna \
        --domtbl   data/het_PF06985.domtbl \
        --gff      data/reference.gff \
        --out      ../log/gate0_discovery

Writes four files next to --out:
    _summary.txt    the counts, and the G0.3/G0.4/G0.5 verdicts
    _arrays.tsv     every array locus called, with its phase support
    _controls.tsv   every eligible control locus, by class, with recorded covariates
    _rejected.tsv   every repeat rejected, with the criterion it failed

Nothing is dropped silently: a repeat appears in exactly one of the three tables.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import gate0_lib as lib    # noqa: E402


def write_table(path, header, rows):
    with open(path, "w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trf", required=True, help="Tandem Repeats Finder .dat output")
    parser.add_argument("--genome", required=True, help="reference FASTA")
    parser.add_argument("--domtbl", required=True, help="hmmsearch --domtblout for PF06985")
    parser.add_argument("--gff", required=True, help="reference annotation GFF3")
    parser.add_argument("--out", required=True, help="output prefix")
    parser.add_argument("--chance-replicates", type=int, default=4000,
                        help="replicates for the measured false-call rate")
    args = parser.parse_args()

    print("Gate 0 step 2 -- array and control locus discovery")
    print("=" * 78)
    print()

    with open(args.genome) as handle:
        sequences = lib.read_fasta(handle)
    total_nt = sum(len(s) for s in sequences.values())
    print("Reference: %d sequences, %d nt (%.1f Mb)"
          % (len(sequences), total_nt, total_nt / 1e6))
    print("  parameters.json records the assembly size as an estimate of 38.3 Mb;")
    print("  this line is the measurement that replaces it.")
    print()

    with open(args.trf) as handle:
        repeats, skipped = lib.parse_trf_dat(handle, sequences)
    print("Tandem repeats: %d parsed, %d lines skipped as non-data" % (len(repeats), skipped))
    print()

    with open(args.domtbl) as handle:
        het_hits = lib.parse_hmmsearch_domtbl(handle)
    with open(args.gff) as handle:
        cds_all = lib.parse_gff_regions(handle)
    het_regions = lib.het_regions_from(cds_all, het_hits)
    cds_regions = [(c, s, e) for c, s, e, _ in cds_all]

    print("HET domain (Pfam PF06985):")
    print("  proteins hit                %d" % len(het_hits))
    print("  domain hits in total        %d" % sum(het_hits.values()))
    print("  proteins with >= 2 domains  %d"
          % sum(1 for n in het_hits.values() if n >= 2))
    print("  CDS regions belonging to them %d" % len(het_regions))
    print()

    # -- classify ---------------------------------------------------------
    summary = lib.summarise(repeats, het_regions, cds_regions)
    arrays = summary["buckets"].get("array", [])
    indeterminate = summary["buckets"].get("array_indeterminate", [])

    # Re-run the control matching against the real arrays' unit counts, which
    # could not be known until the arrays were called.
    array_unit_counts = [r.unit_count for r, _ in arrays]
    median_array_units = (sorted(array_unit_counts)[len(array_unit_counts) // 2]
                          if array_unit_counts else None)
    if median_array_units is not None:
        print("Re-matching controls against the median array unit count of %d,"
              % median_array_units)
        print("within the registered %.1fx tolerance." % lib.UNIT_COUNT_TOLERANCE)
        print()
        summary = lib.summarise(repeats, het_regions, cds_regions,
                                array_unit_count=median_array_units)
        arrays = summary["buckets"].get("array", [])
        indeterminate = summary["buckets"].get("array_indeterminate", [])

    # -- G0.5 -------------------------------------------------------------
    print("-" * 78)
    print("G0.5 -- how many array loci does the genome carry?")
    print("-" * 78)
    print("  called arrays            %d" % summary["G0_5_array_loci"])
    print("  indeterminate           %d  (phase support 0.40 to %.2f; reported, not forced)"
          % (summary["G0_5_indeterminate"], lib.ARRAY_UNIT_FRACTION_MINIMUM))
    print()
    if arrays:
        periods = sorted(r.period for r, _ in arrays)
        chance = lib.signature_chance_rate(periods[len(periods) // 2],
                                           replicates=args.chance_replicates,
                                           phase_consistent=True)
        print("  Measured false-call rate at the median array unit length of %d nt:"
              % periods[len(periods) // 2])
        print("    %.4f per random %d-unit repeat. Expected false arrays among %d"
              % (chance, 12, len(repeats)))
        print("    repeats scanned: %.1f." % (chance * len(repeats)))
        print("    If that is of the same order as the array count above, the calls")
        print("    are not distinguishable from chance and must be confirmed by")
        print("    transcript evidence before being used -- which is the 92-C gate.")
    print()

    # -- G0.3 -------------------------------------------------------------
    print("-" * 78)
    print("G0.3 -- array copy number, and the mis-mapping confound")
    print("-" * 78)
    het_array_chroms = sorted(set(r.chrom for r, _ in arrays))
    print("  array loci sit on %d sequence(s): %s"
          % (len(het_array_chroms), ", ".join(het_array_chroms) or "none"))
    print("  array-bearing HET proteins, by CDS overlap:")
    carriers = set()
    for repeat, _ in arrays:
        for chrom, start, end, name in cds_all:
            if chrom == repeat.chrom and lib.overlaps(repeat.start, repeat.end, start, end):
                if name in het_hits or name.split(":")[-1] in het_hits:
                    carriers.add(name)
    for name in sorted(carriers):
        print("    %s" % name)
    print("  paralogous copies: %d" % len(carriers))
    if len(carriers) > 1:
        print("  MORE THAN ONE COPY. Cross-copy mis-mapping is a live confound, as")
        print("  hypothesis.md G0.3 anticipated. Every adjacency call must be")
        print("  restricted to reads that map uniquely, and the per-locus detection")
        print("  simulation of Gate 0 step 5 must include the other copies in its")
        print("  reference or it will overstate detection.")
    print()

    # -- G0.4 -------------------------------------------------------------
    print("-" * 78)
    print("G0.4 -- are there 30 control loci PER CLASS?")
    print("-" * 78)
    print("  Class N, intronic or intergenic   %4d" % summary["class_N"])
    print("  Class C, coding of non-HET genes  %4d" % summary["class_C"])
    print("  required per class                %4d" % summary["minimum_per_class"])
    print("  VERDICT: %s" % ("MET" if summary["G0_4_met"] else "NOT MET"))
    if not summary["G0_4_met"]:
        print()
        print("  The design assumes 30 per class and the genome does not supply them.")
        print("  hypothesis.md R1.5 criterion 2 says what to do: loosen the unit-count")
        print("  tolerance IN DATED STEPS and report the final value, never silently.")
        print("  Below is what each tolerance would yield, so the step is chosen with")
        print("  its cost in view rather than by trial:")
        print()
        print("    %10s %10s %10s" % ("tolerance", "Class N", "Class C"))
        for tolerance in (1.5, 2.0, 2.5, 3.0, 5.0):
            saved = lib.UNIT_COUNT_TOLERANCE
            lib.UNIT_COUNT_TOLERANCE = tolerance
            try:
                trial = lib.summarise(repeats, het_regions, cds_regions,
                                      array_unit_count=median_array_units)
                print("    %9.1fx %10d %10d" % (tolerance, trial["class_N"], trial["class_C"]))
            finally:
                lib.UNIT_COUNT_TOLERANCE = saved
        print()
        print("  Loosening past 2.0x admits the confound R1.5 added the tolerance to")
        print("  remove, so a tolerance above 2.0 is a change to the registration and")
        print("  belongs in a dated revision, not in a script argument.")
    print()

    # -- why repeats were rejected ----------------------------------------
    print("-" * 78)
    print("Why repeats were rejected -- the unreadable ones matter most")
    print("-" * 78)
    reason_counts = {}
    for repeat, reasons in summary["buckets"].get("rejected", []):
        for reason in reasons:
            key = reason.split(",")[0].split(" nt ")[0]
            key = ("unreadable at this read length" if "unreadable" in reason
                   else "unit length outside band" if "unit length" in reason
                   else "too few units" if "units, need" in reason
                   else "purity below threshold" if "purity" in reason
                   else "too few distinct units" if "distinct" in reason
                   else "unit count outside tolerance" if "unit count" in reason
                   else key)
            reason_counts[key] = reason_counts.get(key, 0) + 1
    for key in sorted(reason_counts, key=lambda k: -reason_counts[k]):
        print("  %-36s %6d" % (key, reason_counts[key]))
    print()
    unreadable = reason_counts.get("unreadable at this read length", 0)
    if unreadable:
        print("  %d repeats were rejected for a unit longer than %d nt, the longest a"
              % (unreadable, (lib.READ_LENGTH_NT - 1) // 2))
        print("  %d bp read can span two complete copies of. Under the registration as"
              % lib.READ_LENGTH_NT)
        print("  written they would have been ELIGIBLE CONTROLS contributing exposure")
        print("  and no possible call, which depresses the control rate and inflates")
        print("  the ratio toward the conjecture. See detection_c092_gate0.py RESULT 2.")
    print()

    # -- tables -------------------------------------------------------------
    write_table(args.out + "_arrays.tsv",
                ["chrom", "start", "end", "unit_length_nt", "units", "distinct_units",
                 "purity", "phase_offset", "phase_support", "gc_fraction",
                 "readable_at_%d" % lib.READ_LENGTH_NT],
                [[r.chrom, r.start, r.end, r.period, r.unit_count,
                  r.distinct_units_exact, "%.3f" % r.inter_unit_identity,
                  lib.array_phase_support(r)[0], "%.3f" % lib.array_phase_support(r)[1],
                  "%.3f" % r.gc_fraction, r.readable_at()]
                 for r, _ in arrays + indeterminate])

    control_rows = []
    for klass in ("control_class_N", "control_class_C"):
        for r, _ in summary["buckets"].get(klass, []):
            control_rows.append([
                klass.replace("control_class_", "Class "), r.chrom, r.start, r.end,
                r.period, r.unit_count, r.distinct_units_exact,
                "%.3f" % r.inter_unit_identity, "%.3f" % r.gc_fraction,
                lib.distance_to_nearest(r, het_regions), r.readable_at()])
    write_table(args.out + "_controls.tsv",
                ["class", "chrom", "start", "end", "unit_length_nt", "units",
                 "distinct_units", "purity", "gc_fraction", "nt_to_nearest_HET",
                 "readable_at_%d" % lib.READ_LENGTH_NT],
                control_rows)

    write_table(args.out + "_rejected.tsv",
                ["chrom", "start", "end", "unit_length_nt", "units", "reasons"],
                [[r.chrom, r.start, r.end, r.period, r.unit_count, "; ".join(reasons)]
                 for r, reasons in summary["buckets"].get("rejected", [])
                 + summary["buckets"].get("excluded_het", [])])

    print("Tables written beside %s" % args.out)
    print()
    print("WHICH parameters.json NUMBERS THIS REPLACES")
    print("  calibration_from_the_conjecture.array_loci_the_changes_fell_on -- NO.")
    print("    This counts the loci the GENOME carries, not the loci the")
    print("    conjecture's two changes fell on. Only the catalogue maintainers")
    print("    can answer that, and it stays null until they do.")
    print("  The array locus count feeds the power grid's `array_loci` scenarios,")
    print("  which stop being scenarios once this number exists.")
    print("  control_loci.minimum_loci_per_class -- its FEASIBILITY, not its value.")
    print("  The assembly size estimate in detection_c092_gate0.py.")


if __name__ == "__main__":
    main()
