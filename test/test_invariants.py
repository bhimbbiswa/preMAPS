#!/usr/bin/env python3
"""Regression tests for preMAPS invariants. Run: python3 -I test/test_invariants.py

These are deliberately self-contained (no reference data needed) because the
invariant they protect is a scoring rule, not a database. The bug they encode was
real: it produced 271-563 false mitochondrial hits per sample.
"""
import io
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from classify_mito import aligned_length, classify  # noqa: E402

FAILURES = []


def check(name, got, want):
    if got != want:
        FAILURES.append(f"{name}: got {got!r}, want {want!r}")
        print(f"  FAIL {name}: got {got!r}, want {want!r}")
    else:
        print(f"  ok   {name}")


def sam(qname, rname, cigar, seq, nm, flag=0, mapq=60):
    return f"{qname}\t{flag}\t{rname}\t1\t{mapq}\t{cigar}\t*\t0\t0\t{seq}\t*\tNM:i:{nm}\n"


print("I1 - aligned length is CIGAR-derived (M+I+D+=+X), clips excluded")
check("full match", aligned_length("150M"), 150)
check("the real bug: 12S25M114S", aligned_length("12S25M114S"), 25)
check("trailing clip 125S26M", aligned_length("125S26M"), 26)
check("with indels 50M2I48M2D48M", aligned_length("50M2I48M2D48M"), 150)
check("hard clip 10H140M", aligned_length("10H140M"), 140)
check("unmapped", aligned_length("*"), 0)

print("\nI1 - the chance 25 bp match must NOT pass the filter")
acc2genus = {"NC_012920.1": ("Homo", "Homo sapiens"),
             "NC_005089.1": ("Mus", "Mus musculus")}
spurious = io.StringIO(sam("r1", "NC_012920.1", "12S25M114S", "A" * 150, 0))
counts, sp, n_reads, n_pass = classify(spurious, acc2genus, 0.95, 120)
check("spurious 25 bp hit rejected", n_pass, 0)
check("no genus counted", dict(counts), {})

print("\nI1 - a genuine full-length hit must pass")
real = io.StringIO(sam("r2", "NC_012920.1", "150M", "A" * 150, 3))
counts, sp, n_reads, n_pass = classify(real, acc2genus, 0.95, 120)
check("real hit accepted", n_pass, 1)
check("genus assigned", dict(counts), {"Homo": 1})

print("\nI1 - identity is over aligned length, so a 130M hit with 6 NM fails 0.95")
borderline = io.StringIO(sam("r3", "NC_005089.1", "130M20S", "A" * 150, 7))
counts, sp, n_reads, n_pass = classify(borderline, acc2genus, 0.95, 120)
check("7/130 = 0.946 identity rejected", n_pass, 0)
borderline2 = io.StringIO(sam("r4", "NC_005089.1", "130M20S", "A" * 150, 6))
counts, sp, n_reads, n_pass = classify(borderline2, acc2genus, 0.95, 120)
check("6/130 = 0.954 identity accepted", n_pass, 1)

print("\nI2 - a lower threshold recovers an ONT-like hit the Illumina one rejects")
ont = sam("r5", "NC_012920.1", "150M", "A" * 150, 9)       # 94% identity
check("rejected at 0.95", classify(io.StringIO(ont), acc2genus, 0.95, 120)[3], 0)
check("accepted at 0.90", classify(io.StringIO(ont), acc2genus, 0.90, 120)[3], 1)

print("\nI4 - unmapped and no-NM records are never counted")
check("unmapped '*'", classify(io.StringIO(sam("r6", "*", "*", "A" * 150, 0)),
                               acc2genus, 0.95, 120)[3], 0)
no_nm = "r7\t0\tNC_012920.1\t1\t60\t150M\t*\t0\t0\t" + "A" * 150 + "\t*\n"
check("missing NM tag", classify(io.StringIO(no_nm), acc2genus, 0.95, 120)[3], 0)

print("\nunknown reference accession falls back to 'unknown', never to the host")
counts, _, _, n_pass = classify(io.StringIO(sam("r8", "NC_999999.9", "150M", "A" * 150, 0)),
                             acc2genus, 0.95, 120)
check("unknown accession", dict(counts), {"unknown": 1})

print("\nspecies is reported alongside genus")
counts, sp, _, n_pass = classify(
    io.StringIO(sam("r9", "NC_005089.1", "150M", "A" * 150, 2)), acc2genus, 0.95, 120)
check("genus", dict(counts), {"Mus": 1})
check("species", dict(sp), {"Mus musculus": 1})

print("\nI9 - host reads are written ONLY for an explicitly non-human host")
from host_policy import keep_host_reads  # noqa: E402
# the default and the documented human setting: never keep
check("default (absent -> 'human')", keep_host_reads("human"), False)
check("Homo sapiens spelled out", keep_host_reads("Homo sapiens"), False)
check("None", keep_host_reads(None), False)
check("empty string", keep_host_reads(""), False)
# the fail-safe: a typo must DISCARD, not keep and not crash
check("typo 'mose' discards", keep_host_reads("mose"), False)
check("typo 'humn' discards", keep_host_reads("humn"), False)
check("unanticipated host discards", keep_host_reads("zebrafish"), False)
check("number does not crash", keep_host_reads(7), False)
# explicitly non-human hosts keep the CRAM, case and whitespace tolerant
check("mouse", keep_host_reads("mouse"), True)
check("Mus musculus underscore", keep_host_reads("Mus_musculus"), True)
check("  MOUSE  (case/space)", keep_host_reads("  MOUSE  "), True)
check("rat", keep_host_reads("rat"), True)
check("other", keep_host_reads("other"), True)

print("\nread accounting - qc_summary reports measured figures, and never 0 for 'unknown'")
from read_stats import parse_host_split, parse_trim_report, pct, summarise  # noqa: E402

_R1 = """### s_1.fastq.gz
Total reads processed:              40,207,799
Reads written (passing filters):    40,207,799 (100.0%)
Total basepairs processed: 6,071,377,649 bp
Total written (filtered):  6,014,401,439 bp (99.1%)
"""
_R2 = """### s_2.fastq.gz
Total reads processed:              40,207,799
Reads written (passing filters):    40,207,799 (100.0%)
Total basepairs processed: 6,071,377,649 bp
Total written (filtered):  6,000,000,000 bp (98.8%)

Number of sequence pairs removed because at least one read was shorter than the length
cutoff (20 bp): 207,799 (0.52%)
"""
both = _R1 + _R2
t = parse_trim_report(both)
check("raw reads summed over both mates", t["raw_reads"], 80415598)
check("raw bases summed over both mates", t["raw_bases"], 12142755298)
check("trimmed bases summed", t["trimmed_bases"], 12014401439)
check("mates counted", t["mates_in_report"], 2)
# the pair-filter line is per PAIR, so it is taken once even if both reports carry it
check("pairs dropped taken once, not summed", t["pairs_dropped"], 207799)
check("R1 alone sees no dropped pairs", parse_trim_report(_R1)["pairs_dropped"], None)
check("R1 alone counts one mate", parse_trim_report(_R1)["mates_in_report"], 1)
# an absent field must be None, never 0 - 0 is a real measurement
check("empty report -> raw_reads None", parse_trim_report("")["raw_reads"], None)
check("empty report -> raw_bases None", parse_trim_report("")["raw_bases"], None)
check("garbage report does not crash", parse_trim_report("not a report")["raw_reads"], None)

hs = ("host_reads\t1000\nweak_kept\t50\n"
      "clean_reads_1\t39000000\nclean_bases_1\t5800000000\n"
      "clean_reads_2\t39000000\nclean_bases_2\t5790000000\n")
h = parse_host_split(hs)
check("host_split host_reads", h["host_reads"], 1000)
check("host_split clean_bases_2", h["clean_bases_2"], 5790000000)
check("non-integer value -> None, no crash",
      parse_host_split("host_reads\tNA\n")["host_reads"], None)
check("blank line ignored", "" in parse_host_split("\nhost_reads\t5\n"), False)

check("pct normal", pct(1, 4), 25.0)
check("pct zero denominator -> None not 0", pct(1, 0), None)
check("pct None numerator -> None", pct(None, 10), None)
check("pct zero numerator is a real 0.0", pct(0, 10), 0.0)

row = summarise("s1", "illumina", both, hs)
check("raw_read_pairs halves the two-mate total", row["raw_read_pairs"], 40207799)
check("trimmed_reads excludes dropped pairs", row["trimmed_reads"], 2 * (40207799 - 207799))
check("clean_reads summed over mates", row["clean_reads"], 78000000)
check("clean_bases summed over mates", row["clean_bases"], 11590000000)
# host removal acts on TRIMMED reads, so the raw count is the wrong denominator
check("host_pct_reads uses the trimmed denominator", row["host_pct_reads"], pct(1000, 80000000))
check("retained_pct_bases vs raw bases",
      row["retained_pct_bases"], pct(11590000000, 12142755298))
# a sample whose clean counts never got written must read empty, not 100% retained
bare = summarise("s2", "illumina", both, "host_reads\t10\nweak_kept\t0\n")
check("missing clean counts -> clean_reads None", bare["clean_reads"], None)
check("missing clean counts -> retained_pct_bases None", bare["retained_pct_bases"], None)
check("host_reads still reported", bare["host_reads"], 10)

print("\nmodule 5 - sex determination (sex_call.py), frozen operating point")
from sex_call import call_sex, row as sex_row  # noqa: E402

# GRCm39 mappable lengths, and three REAL samples from the 439-CRAM calibration. The ratios
# checked below are the ones that table holds, so this test also proves the arithmetic here
# reproduces the calibration rather than merely being self-consistent.
_YBP, _XBP, _ABP = 91455967, 169476592, 2462482285


def _counts(y, x, a, **kw):
    d = {"sex_y_reads": y, "sex_x_reads": x, "sex_a_reads": a,
         "sex_y_bp": _YBP, "sex_x_bp": _XBP, "sex_a_bp": _ABP,
         "sex_contigs_missing_n": 0, "sex_min_mapq": 30}
    d.update(kw)
    return d


_MALE = _counts(74509, 758648, 23207542)       # ERR16780269: y 0.08645, x 0.47498
_FEMALE = _counts(5141, 1003014, 17297864)     # ERR16780257: y 0.00800, x 0.84252
_MIXED = _counts(5244, 176675, 3870311)        # ERR16780714: y 0.03648, x 0.66327

check("male y_ratio matches the calibration table",
      round(call_sex(_MALE)["y_ratio"], 5), 0.08645)
check("male x_ratio matches the calibration table",
      round(call_sex(_MALE)["x_ratio"], 5), 0.47498)
check("male is called male", call_sex(_MALE)["sex"], "male")
check("female y_ratio matches the calibration table",
      round(call_sex(_FEMALE)["y_ratio"], 5), 0.00800)
check("female is called female", call_sex(_FEMALE)["sex"], "female")

# The whole point of the two-statistic rule: x_ratio between the cuts is NOT forced into a
# call. Every one of the 14 calibration disagreements sat in this band.
check("intermediate x_ratio -> undetermined", call_sex(_MIXED)["sex"], "undetermined")
check("...and says why", "intermediate band" in call_sex(_MIXED)["sex_reason"], True)

# A contig named in the config but absent from the reference counts as zero chrY, which
# would call EVERY sample female. It must be refused instead.
_absent = _counts(0, 1003014, 17297864, sex_contigs_missing_n=1,
                  sex_contigs_missing="NC_000087.8")
check("missing contig is NOT called female", _absent and call_sex(_absent)["sex"],
      "undetermined")
check("missing contig names the contig",
      "NC_000087.8" in call_sex(_absent)["sex_reason"], True)

# Thresholds are properties of GRCm39, not of biology.
check("uncalibrated reference withholds the call",
      call_sex(_MALE, calibrated=False)["sex"], "undetermined")
check("uncalibrated reference still reports the ratio",
      round(call_sex(_MALE, calibrated=False)["y_ratio"], 5), 0.08645)

# Depth floor, and the None-not-0 discipline from read_stats.
check("below the autosome floor -> undetermined",
      call_sex(_counts(74509, 758648, 1000))["sex"], "undetermined")
check("absent counts -> ratio None, not 0",
      call_sex({"sex_y_reads": None})["y_ratio"], None)
check("absent counts -> undetermined", call_sex({})["sex"], "undetermined")
check("zero autosomal reads does not raise",
      call_sex(_counts(10, 10, 0))["sex"], "undetermined")
check("sex row keeps every column",
      sorted(sex_row(_MALE)), sorted(["sex_y_reads", "sex_x_reads", "sex_a_reads",
                                      "y_ratio", "x_ratio", "sex", "sex_reason"]))

print()
if FAILURES:
    print(f"{len(FAILURES)} FAILURE(S)")
    sys.exit(1)
print("all invariant tests passed")
