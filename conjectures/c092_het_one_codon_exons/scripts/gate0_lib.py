#!/usr/bin/env python3
"""Gate 0 steps 2 and 3: find the arrays, find the control loci, count both.

Answers the three open questions of scripts/README.md section 3:

  G0.3  how many paralogous copies of the array-bearing HET gene does the
        reference carry?  More than one makes cross-copy mis-mapping a live
        confound.
  G0.4  are there at least 30 control loci PER CLASS passing hypothesis.md
        R1.5?  The design assumes there are. Nobody has checked.
  G0.5  how many array loci does the genome carry?  This is the number the
        whole power grid turns on.

This file is the logic only, with no dependence on the cluster, so it can be
checked on synthetic sequence where the right answer is known in advance. That
check is test_gate0_lib.py and it runs anywhere. The cluster script
gate0_02_discovery.sbatch feeds it Tandem Repeats Finder output and a HET-domain
table from the real genome.

Every fixed number here is read from ../parameters.json at import, not written
out again, so there is one copy and this file cannot drift from it. The two
exceptions carry their own value/why/range/check comments below, because they
are new at Gate 0 and have to be added to that file before they are relied on.

Standard library only.
"""

import json
import os
import re
from collections import Counter

PARAMETERS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               "..", "parameters.json")


def load_parameters(path=PARAMETERS_PATH):
    with open(path) as handle:
        return json.load(handle)


_P = load_parameters()
_CONTROL = _P["control_loci"]
_CALLING = _P["change_calling"]

UNIT_LENGTH_BAND_NT = tuple(_CONTROL["unit_length_nt"]["value"])          # (45, 130)
MIN_UNIT_COUNT = _CONTROL["minimum_unit_count"]["value"]                  # 8
UNIT_COUNT_TOLERANCE = _CONTROL["unit_count_matching_tolerance"]["value"]  # 1.5
MIN_INTER_UNIT_IDENTITY = _CONTROL["inter_unit_identity_minimum"]["value"]  # 0.70
MIN_DISTINCT_UNITS = _CONTROL["distinct_unit_sequences_minimum"]["value"]  # 5
MIN_LOCI_PER_CLASS = _CONTROL["minimum_loci_per_class"]["value"]          # 30
HET_EXCLUSION_KB = _CONTROL["exclusion_zone_from_het_domain_kb"]["value"]  # 4
READ_LENGTH_NT = _CALLING["minimum_read_length_nt"]["value"]             # 150

MAX_EXON_LENGTH_NT = 6
# WHY: *** NEW AT GATE 0, not yet in parameters.json. *** A "one-codon exon" is
#      3 nt. 6 nt allows a two-codon exon, so that an array is not missed
#      because one unit carries a second codon, while still excluding ordinary
#      small exons, which in fungi are tens of nucleotides.
# RANGE: 3 to 15. Above about 15 the scan stops being specific for the
#      one-codon architecture the conjecture describes.
# CHECK: the discovery report prints the exon-length distribution of every
#      array it calls, so a value chosen too loosely is visible rather than
#      silent. test_gate0_lib.py plants a 30 nt exon and requires it to be
#      rejected.

MIN_READABLE_PERIOD_MARGIN_NT = 1
# WHY: *** NEW AT GATE 0, not yet in parameters.json. *** A read of length L can
#      hold two complete adjacent units only where 2 * period <= L, so the
#      longest readable period is (L - margin) // 2. The margin of 1 nt keeps
#      the boundary case -- a read exactly as long as two units, with no base to
#      spare for the junction itself -- on the unreadable side.
# RANGE: 0 to 20. Larger is more conservative.
# CHECK: detection_c092_gate0.py computes detection at 74 and 75 nt units for a
#      150 bp read and gets 0.0079 and 0.0004 at 20x depth, so the cut sits
#      where the geometry puts it.

TRF_DAT_FIELDS = 15
# WHY: Tandem Repeats Finder .dat data lines carry 15 whitespace-separated
#      fields. Lines with any other count are headers or blanks and are skipped.
# RANGE: as TRF 4.09.
# CHECK: the parser counts what it skipped and the discovery report prints it,
#      so a format change shows up as a skip count instead of silently empty
#      output.


class Repeat(object):
    """One tandem repeat locus, with everything the criteria need."""

    def __init__(self, chrom, start, end, period, copies, percent_matches,
                 consensus, sequence):
        self.chrom = chrom
        self.start = int(start)          # 1-based inclusive, as TRF reports
        self.end = int(end)
        self.period = int(period)
        self.copies = float(copies)
        self.percent_matches = float(percent_matches)
        self.consensus = consensus.upper()
        self.sequence = sequence.upper()

    # -- derived ----------------------------------------------------------

    @property
    def units(self):
        """The repeat cut into units of one period each.

        A trailing partial unit is dropped: a partial unit cannot be compared
        with a whole one, and counting it would inflate the distinct-unit count
        with a fragment.
        """
        n = len(self.sequence) // self.period
        return [self.sequence[i * self.period:(i + 1) * self.period]
                for i in range(n)]

    @property
    def conforming_units(self):
        """Units that really belong to this repeat.

        A repeat finder places the boundaries of a locus approximately: it will
        extend a call a little way into the flank where flanking bases happen to
        match. The first and last "unit" of a call can therefore be a chimera of
        flank and repeat, and such a chimera inflates the distinct-unit count by
        one and depresses the signature fraction. A unit that is not at least as
        identical to the consensus as the purity criterion demands is not a unit
        of this repeat, so it is dropped here rather than counted.

        WHY THIS MATTERS: distinct_unit_sequences_minimum is a matching
        criterion (hypothesis.md R1.5 criterion 4). Counting a chimera towards
        it would let a repeat with four real distinct units pass as five.
        """
        units = self.units
        if not units:
            return []
        consensus = self.consensus or majority_consensus(units)
        keep = []
        for unit in units:
            width = min(len(unit), len(consensus))
            if width == 0:
                continue
            same = sum(1 for a, b in zip(unit[:width], consensus[:width]) if a == b)
            if same / float(len(consensus)) >= MIN_INTER_UNIT_IDENTITY:
                keep.append(unit)
        return keep

    @property
    def unit_count(self):
        return len(self.conforming_units)

    @property
    def unit_count_raw(self):
        return len(self.units)

    @property
    def distinct_units_exact(self):
        return len(set(self.conforming_units))

    @property
    def inter_unit_identity(self):
        """Mean identity of each unit to the consensus, as a fraction.

        TRF's percent_matches already reports this; it is recomputed here so a
        repeat built by the fallback scanner, which has no TRF line, gets the
        same figure by the same definition.
        """
        units = self.units
        if not units:
            return 0.0
        consensus = self.consensus or majority_consensus(units)
        total = 0.0
        for unit in units:
            width = min(len(unit), len(consensus))
            if width == 0:
                continue
            same = sum(1 for a, b in zip(unit[:width], consensus[:width]) if a == b)
            total += same / float(len(consensus))
        return total / len(units)

    @property
    def gc_fraction(self):
        bases = [b for b in self.sequence if b in "ACGT"]
        if not bases:
            return 0.0
        return sum(1 for b in bases if b in "GC") / float(len(bases))

    def readable_at(self, read_length=READ_LENGTH_NT):
        """Can a read of this length hold two complete adjacent units?

        If not, an exon-order change at this locus cannot be called at any
        depth whatever, so the locus contributes exposure and no possible call.
        See detection_c092_gate0.py RESULT 2.
        """
        longest = (read_length - MIN_READABLE_PERIOD_MARGIN_NT) // 2
        return self.period <= longest

    def __repr__(self):
        return ("Repeat(%s:%d-%d period=%d units=%d distinct=%d id=%.2f)"
                % (self.chrom, self.start, self.end, self.period,
                   self.unit_count, self.distinct_units_exact,
                   self.inter_unit_identity))


def majority_consensus(units):
    if not units:
        return ""
    width = min(len(u) for u in units)
    out = []
    for i in range(width):
        out.append(Counter(u[i] for u in units).most_common(1)[0][0])
    return "".join(out)


# ---------------------------------------------------------------------------
# Reading repeats.
# ---------------------------------------------------------------------------

def parse_trf_dat(handle, sequences=None):
    """Read Tandem Repeats Finder .dat output.

    Returns (repeats, skipped_lines). `sequences` maps chromosome name to its
    sequence; where given, each repeat's sequence is taken from the genome
    rather than from TRF's own column, because TRF wraps and trims it.
    """
    repeats = []
    skipped = 0
    chrom = None
    for line in handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith("Sequence:"):
            chrom = line.split(":", 1)[1].strip().split()[0]
            continue
        if line.startswith(("Parameters:", "Tandem Repeats Finder",
                            "Program written", "Boston", "Version", "@")):
            continue
        fields = line.split()
        if len(fields) != TRF_DAT_FIELDS or chrom is None:
            skipped += 1
            continue
        try:
            start, end, period = int(fields[0]), int(fields[1]), int(fields[2])
            copies, percent_matches = float(fields[3]), float(fields[5])
            consensus, sequence = fields[13], fields[14]
        except (ValueError, IndexError):
            skipped += 1
            continue
        if sequences is not None and chrom in sequences:
            sequence = sequences[chrom][start - 1:end]
        repeats.append(Repeat(chrom, start, end, period, copies,
                              percent_matches, consensus, sequence))
    return repeats, skipped


def read_fasta(handle):
    """Minimal FASTA reader. Returns an ordered dict of name -> sequence."""
    sequences = {}
    name = None
    chunks = []
    for line in handle:
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                sequences[name] = "".join(chunks).upper()
            name = line[1:].split()[0]
            chunks = []
        elif line:
            chunks.append(line)
    if name is not None:
        sequences[name] = "".join(chunks).upper()
    return sequences


def find_tandem_repeats(chrom, sequence,
                        min_period=None, max_period=None,
                        min_units=None, min_identity=None):
    """Fallback tandem-repeat scanner, for verification on short sequence.

    NOT for a 38 Mb genome: it is O(length x periods) in pure Python and Tandem
    Repeats Finder does the same job properly and far faster. It exists so that
    test_gate0_lib.py can plant repeats in synthetic sequence and confirm the
    criteria recover them, without TRF installed. gate0_02_discovery.sbatch uses
    TRF and parse_trf_dat on the real genome.
    """
    min_period = min_period or UNIT_LENGTH_BAND_NT[0]
    max_period = max_period or UNIT_LENGTH_BAND_NT[1]
    min_units = min_units or MIN_UNIT_COUNT
    min_identity = min_identity if min_identity is not None else MIN_INTER_UNIT_IDENTITY

    sequence = sequence.upper()
    found = []
    claimed = [False] * len(sequence)

    for period in range(min_period, max_period + 1):
        i = 0
        while i + period * min_units <= len(sequence):
            if claimed[i]:
                i += 1
                continue
            # Extend while each next unit matches the first well enough.
            first = sequence[i:i + period]
            units = 1
            while i + (units + 1) * period <= len(sequence):
                nxt = sequence[i + units * period:i + (units + 1) * period]
                same = sum(1 for a, b in zip(first, nxt) if a == b)
                if same / float(period) < min_identity:
                    break
                units += 1
            if units >= min_units:
                start, end = i, i + units * period
                if not any(claimed[start:end]):
                    block = sequence[start:end]
                    unit_list = [block[k * period:(k + 1) * period]
                                 for k in range(units)]
                    found.append(Repeat(chrom, start + 1, end, period, units,
                                        0.0, majority_consensus(unit_list), block))
                    for k in range(start, end):
                        claimed[k] = True
                i = end
            else:
                i += 1
    for repeat in found:
        repeat.percent_matches = 100.0 * repeat.inter_unit_identity
    return sorted(found, key=lambda r: r.start)
PHASE_TOLERANCE_NT = 2
# WHY: *** NEW AT GATE 0, not yet in parameters.json. *** How far the intron
#      start of one unit may sit from the array's phase and still count as being
#      in phase. A unit that has gained or lost a nucleotide shifts by that much
#      without ceasing to belong to the array, and the conjecture's own report
#      of a change "losing about eight codons" shows units are gained and lost.
#      Zero would reject a real array that carries one indel; a large value
#      would give back the specificity the phase test exists to supply.
# RANGE: 0 to about 5. Above 5 at a 49 nt unit the tolerated window is a fifth
#      of the unit and the phase test stops discriminating.
# CHECK: signature_chance_rate(phase_consistent=True) measures, on random
#      sequence, how often the phase test is fooled at this tolerance. The
#      discovery report prints that rate beside every array call.

RANDOM_SEED_SIGNATURE = 20261230
# WHY: fixed so the measured chance rates reproduce. Same seed as the other
#      scripts in this directory.
# RANGE: any.
# CHECK: rerunning gives identical rates.

ARRAY_UNIT_FRACTION_MINIMUM = 0.60



# ---------------------------------------------------------------------------
# The one-codon-exon signature.
# ---------------------------------------------------------------------------

_GT = "GT"
_AG = "AG"


def looks_like_one_codon_exon_unit(unit, min_intron=None, max_intron=None,
                                   max_exon=MAX_EXON_LENGTH_NT):
    """Is this unit one short exon plus one intron?

    The architecture the conjecture describes is an exon of a single codon
    followed by an intron of 45-130 nt. A unit matching it therefore contains a
    GT ... AG pair covering nearly the whole unit, with only a few nucleotides
    of exon left over.

    THE TEST IS ROTATION-INVARIANT, and it has to be. A tandem repeat unit is
    circular: a repeat finder reports a locus boundary wherever its own seed
    landed and has no way of knowing that the biological unit begins at the
    exon. Cutting a real array at the wrong phase puts the GT and the AG at
    arbitrary positions inside each reported unit, and a test anchored to the
    start of the reported unit then finds the signature in none of them. That is
    not a hypothetical: this function was written non-rotational first and
    test_gate0_lib.py scored a planted, perfectly good array at a signature
    fraction of 0.00. Searching the doubled unit covers every rotation at once.
    """
    return bool(one_codon_exon_offsets(unit, min_intron, max_intron, max_exon))


def one_codon_exon_offsets(unit, min_intron=None, max_intron=None,
                           max_exon=MAX_EXON_LENGTH_NT):
    """Every rotation at which this unit reads as exon + GT..AG intron.

    Returns the set of positions, modulo the unit length, at which an intron's
    GT could start. An empty set means the unit carries no such reading.
    """
    min_intron = min_intron or UNIT_LENGTH_BAND_NT[0] - max_exon
    max_intron = max_intron or UNIT_LENGTH_BAND_NT[1]
    unit = unit.upper()
    n = len(unit)
    if n < min_intron:
        return set()
    doubled = unit + unit
    offsets = set()
    for i in range(n):
        if doubled[i:i + 2] != _GT:
            continue
        lo = i + min_intron
        hi = min(i + max_intron, i + n)
        for j in range(lo, hi + 1):
            if j > len(doubled):
                break
            if doubled[j - 2:j] == _AG:
                exon_nt = n - (j - i)
                if 0 < exon_nt <= max_exon:
                    offsets.add(i % n)
                    break
    return offsets


def array_unit_fraction(repeat):
    """Fraction of conforming units carrying the signature at ANY rotation.

    *** THIS NUMBER IS NEARLY WORTHLESS ON ITS OWN AND IS KEPT ONLY FOR THE
    REPORT. *** Measured on random sequence, a 49 nt unit carries a GT..AG pair
    in a valid geometry at some rotation 62% of the time, rising to 93% at 130
    nt (measure it with signature_chance_rate below). A repeat of 12 random
    units therefore clears a 0.60 fraction often enough to make this criterion
    useless for calling arrays. Use array_phase_support instead.
    """
    units = repeat.conforming_units
    if not units:
        return 0.0
    hits = sum(1 for u in units if one_codon_exon_offsets(u))
    return hits / float(len(units))


def array_phase_support(repeat):
    """The discriminating test: do the units agree on WHERE the intron starts?

    Returns (best_offset, fraction_of_units_supporting_it).

    A real array is in phase by construction: the exon occupies the same
    position in every unit, because that is what makes it a repeat of an
    exon-intron module. A chance GT..AG pair in a unit of ordinary sequence
    falls at a random rotation, so chance hits do not agree with one another.
    Requiring agreement is what separates the two, and it is the whole
    specificity of the scan.

    Phases within a few nucleotides of one another are counted together,
    because a unit that has gained or lost a base shifts the intron start
    slightly without ceasing to be a unit of the array.
    """
    units = repeat.conforming_units
    if not units:
        return (None, 0.0)
    offset_sets = [one_codon_exon_offsets(u) for u in units]
    period = repeat.period
    best_offset, best_count = None, 0
    for candidate in range(period):
        count = 0
        for offsets in offset_sets:
            for offset in offsets:
                shift = (offset - candidate) % period
                if min(shift, period - shift) <= PHASE_TOLERANCE_NT:
                    count += 1
                    break
        if count > best_count:
            best_offset, best_count = candidate, count
    return (best_offset, best_count / float(len(units)))


def signature_chance_rate(period, replicates=20000, seed=RANDOM_SEED_SIGNATURE,
                          phase_consistent=False, units_per_repeat=12):
    """How often random sequence passes the signature test, measured not assumed.

    With phase_consistent=False this is the per-unit rate, which is the number
    that condemns array_unit_fraction. With phase_consistent=True it is the rate
    at which a whole repeat of `units_per_repeat` random units clears the
    array call, which is the number that matters for the scan's specificity.
    """
    import random as _random
    rng = _random.Random(seed)
    hits = 0
    for _ in range(replicates):
        if not phase_consistent:
            unit = "".join(rng.choice("ACGT") for _ in range(period))
            if one_codon_exon_offsets(unit):
                hits += 1
            continue
        block = "".join(rng.choice("ACGT") for _ in range(period * units_per_repeat))
        fake = Repeat("sim", 1, len(block), period, units_per_repeat, 100.0,
                      majority_consensus([block[i * period:(i + 1) * period]
                                          for i in range(units_per_repeat)]),
                      block)
        # Bypass the purity filter: random units are not >= 70% identical, and
        # the question here is only whether the PHASE test can be fooled.
        offset_sets = [one_codon_exon_offsets(block[i * period:(i + 1) * period])
                       for i in range(units_per_repeat)]
        best = 0
        for candidate in range(period):
            count = 0
            for offsets in offset_sets:
                for offset in offsets:
                    shift = (offset - candidate) % period
                    if min(shift, period - shift) <= PHASE_TOLERANCE_NT:
                        count += 1
                        break
            best = max(best, count)
        if best / float(units_per_repeat) >= ARRAY_UNIT_FRACTION_MINIMUM:
            hits += 1
    return hits / float(replicates)


# WHY: *** NEW AT GATE 0, not yet in parameters.json, and it is a judgement. ***
#      How many of a repeat's units must carry the exon-intron signature before
#      the repeat is called an array. Not 1.0, because a real array tolerates a
#      degraded unit and because splice sites are read here from sequence alone
#      rather than from transcripts. Not 0.5, because at half the units the call
#      rests on a coin toss.
# RANGE: 0.5 to 1.0. The discovery report prints every candidate's fraction, so
#      moving the cut shows the loci it adds or drops rather than hiding them.
# CHECK: test_gate0_lib.py plants an array in which every unit carries the
#      signature and a control with none, and requires the two to separate. On
#      the real genome, loci between 0.4 and 0.6 are listed as INDETERMINATE and
#      reported, not forced either way -- the same treatment hypothesis.md R1.2
#      gives borderline loci in the translation gate.
#      IMPORTANT: this fraction is applied to the PHASE-CONSISTENT support from
#      array_phase_support, never to array_unit_fraction. Applied to the latter
#      it calls roughly a third of random tandem repeats an array, because a
#      random 49 nt unit carries a GT..AG pair at some rotation 62% of the time.
#      That rate is measured by signature_chance_rate and printed in the report.


# ---------------------------------------------------------------------------
# Classification.
# ---------------------------------------------------------------------------

def overlaps(a_start, a_end, b_start, b_end):
    return a_start <= b_end and b_start <= a_end


def distance_to_nearest(repeat, regions):
    """Nucleotides from this repeat to the nearest region on its chromosome.

    0 where they overlap. None where the chromosome carries no region.
    """
    best = None
    for chrom, start, end in regions:
        if chrom != repeat.chrom:
            continue
        if overlaps(repeat.start, repeat.end, start, end):
            return 0
        gap = start - repeat.end if start > repeat.end else repeat.start - end
        if best is None or gap < best:
            best = gap
    return best


def classify(repeat, het_regions, cds_regions, array_unit_count=None,
             read_length=READ_LENGTH_NT):
    """Sort one repeat into the design's categories.

    Returns (category, reasons) where reasons lists every criterion it failed,
    so a locus is never dropped without a recorded reason.

      array            carries the one-codon-exon signature and sits in or by a
                       HET gene
      array_indeterminate  signature fraction between 0.4 and the cut
      excluded_het     passes nothing but lies inside a HET gene or within the
                       exclusion zone, so it cannot serve as a control either
      control_class_C  eligible control inside coding sequence of a non-HET gene
      control_class_N  eligible control intronic or intergenic
      rejected         fails a matching criterion; reasons say which
    """
    reasons = []
    low, high = UNIT_LENGTH_BAND_NT
    if not (low <= repeat.period <= high):
        reasons.append("unit length %d nt outside %d-%d" % (repeat.period, low, high))
    if repeat.unit_count < MIN_UNIT_COUNT:
        reasons.append("only %d units, need %d" % (repeat.unit_count, MIN_UNIT_COUNT))
    if repeat.inter_unit_identity < MIN_INTER_UNIT_IDENTITY:
        reasons.append("purity %.2f below %.2f"
                       % (repeat.inter_unit_identity, MIN_INTER_UNIT_IDENTITY))
    if repeat.distinct_units_exact < MIN_DISTINCT_UNITS:
        reasons.append("only %d distinct units, need %d"
                       % (repeat.distinct_units_exact, MIN_DISTINCT_UNITS))
    if not repeat.readable_at(read_length):
        reasons.append("unit %d nt unreadable at %d bp reads"
                       % (repeat.period, read_length))

    het_distance = distance_to_nearest(repeat, het_regions)
    in_exclusion = het_distance is not None and het_distance <= HET_EXCLUSION_KB * 1000

    _, phase_support = array_phase_support(repeat)
    if phase_support >= ARRAY_UNIT_FRACTION_MINIMUM and in_exclusion:
        return "array", reasons
    if 0.4 <= phase_support < ARRAY_UNIT_FRACTION_MINIMUM and in_exclusion:
        return "array_indeterminate", reasons

    if in_exclusion:
        return "excluded_het", reasons + ["within %d kb of a HET domain" % HET_EXCLUSION_KB]

    if array_unit_count is not None:
        ratio = repeat.unit_count / float(array_unit_count)
        if not (1.0 / UNIT_COUNT_TOLERANCE <= ratio <= UNIT_COUNT_TOLERANCE):
            reasons.append("unit count %d outside %.1fx of the array's %d"
                           % (repeat.unit_count, UNIT_COUNT_TOLERANCE, array_unit_count))

    if reasons:
        return "rejected", reasons

    in_cds = any(chrom == repeat.chrom and overlaps(repeat.start, repeat.end, s, e)
                 for chrom, s, e in cds_regions)
    return ("control_class_C" if in_cds else "control_class_N"), reasons


def summarise(repeats, het_regions, cds_regions, array_unit_count=None,
              read_length=READ_LENGTH_NT):
    """Counts per category, plus the per-class verdict G0.4 asks for."""
    buckets = {}
    for repeat in repeats:
        category, reasons = classify(repeat, het_regions, cds_regions,
                                     array_unit_count, read_length)
        buckets.setdefault(category, []).append((repeat, reasons))

    class_n = len(buckets.get("control_class_N", []))
    class_c = len(buckets.get("control_class_C", []))
    return {
        "counts": {k: len(v) for k, v in sorted(buckets.items())},
        "buckets": buckets,
        "class_N": class_n,
        "class_C": class_c,
        "minimum_per_class": MIN_LOCI_PER_CLASS,
        "G0_4_met": class_n >= MIN_LOCI_PER_CLASS and class_c >= MIN_LOCI_PER_CLASS,
        "G0_5_array_loci": len(buckets.get("array", [])),
        "G0_5_indeterminate": len(buckets.get("array_indeterminate", [])),
    }


# ---------------------------------------------------------------------------
# HET domains, from an hmmsearch table plus a GFF.
# ---------------------------------------------------------------------------

def parse_hmmsearch_domtbl(handle):
    """Protein names hit by the HET model, from hmmsearch --domtblout.

    Returns a dict of protein name -> number of domain hits, so a protein
    carrying the domain twice is visible.
    """
    hits = Counter()
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 23:
            continue
        hits[fields[0]] += 1
    return dict(hits)


def parse_gff_regions(handle, feature_types=("CDS",), attribute_keys=("protein_id", "ID")):
    """Regions of the named feature types, with the attribute that names them.

    Returns a list of (chrom, start, end, name). Coordinates stay 1-based
    inclusive, as GFF gives them, matching TRF.
    """
    regions = []
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        chrom, _, feature, start, end = fields[0], fields[1], fields[2], fields[3], fields[4]
        if feature not in feature_types:
            continue
        name = ""
        for key in attribute_keys:
            match = re.search(r"(?:^|;)%s=([^;]+)" % re.escape(key), fields[8])
            if match:
                name = match.group(1)
                break
        regions.append((chrom, int(start), int(end), name))
    return regions


def het_regions_from(gff_regions, het_protein_hits):
    """Regions of the genome belonging to a HET-domain-carrying protein."""
    names = set(het_protein_hits)
    out = []
    for chrom, start, end, name in gff_regions:
        base = name.split(":")[-1]
        if name in names or base in names:
            out.append((chrom, start, end))
    return out
