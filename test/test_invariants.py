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

print()
if FAILURES:
    print(f"{len(FAILURES)} FAILURE(S)")
    sys.exit(1)
print("all invariant tests passed")
