"""Parsers for the per-sample read accounting in report/qc_summary.tsv.

Kept out of the Snakefile so the workflow and the test suite exercise the SAME code, the way
host_policy.py is used for I9.

Two inputs are parsed:

* ``trim/<sample>_trimming_report.txt`` - Trim Galore's own report, concatenated for both mates.
  It supplies the raw and post-trim totals for free, with no extra pass over the FASTQs.
* ``host/<sample>.host_split.tsv`` - key/value counts written by rule host_split: the host and
  weak-alignment read counts, plus the clean read and base counts measured there.

WHY THE CLEAN COUNTS ARE MEASURED AND NOT DERIVED. Estimating clean bases from a read count times
a sampled mean read length was tried on the mouse catalogue and overestimates by up to 3.8% on
poly-G samples, because reads at the head of a file are longer than the file average (Trim Galore
removes more from later reads). rule host_split counts the uncompressed FASTQ it has just written,
which costs no decompression at all.

READS VERSUS PAIRS - the trap this module exists to remove. ``host_reads`` and ``weak_kept`` count
SAM records, so for paired input they are READS, roughly twice the pair count. The raw and clean
figures are reported BOTH ways here (``*_read_pairs`` and ``*_reads``) so that no ratio is ever
formed from one of each.
"""
from __future__ import annotations

import re

# "Total reads processed:   40,207,799"  /  "Total basepairs processed: 6,071,377,649 bp"
_READS = re.compile(r"^Total reads processed:\s+([\d,]+)", re.M)
_BASES = re.compile(r"^Total basepairs processed:\s+([\d,]+)", re.M)
_WRITTEN = re.compile(r"^Total written \(filtered\):\s+([\d,]+)", re.M)
# Trim Galore's paired filter, reported once at the end of the second mate's report
_PAIRS_DROPPED = re.compile(
    r"Number of sequence pairs removed because at least one read was shorter than[^:]*:\s*([\d,]+)")


def _ints(pattern, text):
    return [int(m.replace(",", "")) for m in pattern.findall(text)]


def parse_trim_report(text):
    """Totals from a Trim Galore report, summed over however many mates it contains.

    Returns raw_reads / raw_bases / trimmed_bases / pairs_dropped, or None for any field the
    report does not contain. A missing field is reported as None rather than 0, because 0 is a
    legitimate measurement and silently conflating the two would understate a library.
    """
    reads = _ints(_READS, text)
    bases = _ints(_BASES, text)
    written = _ints(_WRITTEN, text)
    dropped = _ints(_PAIRS_DROPPED, text)
    return {
        "raw_reads": sum(reads) if reads else None,
        "raw_bases": sum(bases) if bases else None,
        "trimmed_bases": sum(written) if written else None,
        # one report per mate repeats the same pair-filter line; take it once, not summed
        "pairs_dropped": max(dropped) if dropped else None,
        "mates_in_report": len(reads),
    }


def parse_host_split(text):
    """Key/value counts from host_split.tsv. Unknown keys are kept; missing ones are absent."""
    out = {}
    for line in text.splitlines():
        k, _, v = line.rstrip("\n").partition("\t")
        k = k.strip()
        if not k:
            continue
        v = v.strip()
        try:
            out[k] = int(v)
        except ValueError:
            out[k] = None
    return out


def pct(numerator, denominator, places=2):
    """Percentage, or None when it cannot be formed. Never silently returns 0."""
    if numerator is None or denominator is None:
        return None
    try:
        if denominator <= 0:
            return None
        return round(100.0 * numerator / denominator, places)
    except TypeError:
        return None


def summarise(sample, platform, trim_text, host_text):
    """One qc_summary row.

    ``host_pct_reads`` uses the POST-TRIM read count as its denominator, not the raw count,
    because host removal is applied to trimmed reads; dividing by the raw count would understate
    the host fraction by however much trimming dropped.
    """
    t = parse_trim_report(trim_text)
    h = parse_host_split(host_text)

    raw_reads = t["raw_reads"]
    dropped = t["pairs_dropped"] or 0
    # Trim Galore reports reads per mate; with two mates present the pair count is half the sum.
    raw_pairs = (raw_reads // t["mates_in_report"]) if (raw_reads and t["mates_in_report"]) else None
    trimmed_pairs = (raw_pairs - dropped) if raw_pairs is not None else None
    trimmed_reads = (trimmed_pairs * t["mates_in_report"]) if trimmed_pairs is not None else None

    c1, c2 = h.get("clean_reads_1"), h.get("clean_reads_2")
    clean_reads = (c1 + c2) if (c1 is not None and c2 is not None) else None
    b1, b2 = h.get("clean_bases_1"), h.get("clean_bases_2")
    clean_bases = (b1 + b2) if (b1 is not None and b2 is not None) else None

    return {
        "sample": sample,
        "platform": platform,
        "raw_read_pairs": raw_pairs,
        "raw_reads": raw_reads,
        "raw_bases": t["raw_bases"],
        "pairs_dropped_by_trim": t["pairs_dropped"],
        "trimmed_reads": trimmed_reads,
        "trimmed_bases": t["trimmed_bases"],
        "host_reads": h.get("host_reads"),
        "weak_kept_reads": h.get("weak_kept"),
        "clean_read_pairs": c1,
        "clean_reads": clean_reads,
        "clean_bases": clean_bases,
        "host_pct_reads": pct(h.get("host_reads"), trimmed_reads),
        "weak_kept_pct_reads": pct(h.get("weak_kept"), trimmed_reads),
        "retained_pct_reads": pct(clean_reads, raw_reads),
        "retained_pct_bases": pct(clean_bases, t["raw_bases"]),
    }


COLUMNS = [
    "sample", "platform",
    "raw_read_pairs", "raw_reads", "raw_bases",
    "pairs_dropped_by_trim", "trimmed_reads", "trimmed_bases",
    "host_reads", "weak_kept_reads",
    "clean_read_pairs", "clean_reads", "clean_bases",
    "host_pct_reads", "weak_kept_pct_reads",
    "retained_pct_reads", "retained_pct_bases",
]
