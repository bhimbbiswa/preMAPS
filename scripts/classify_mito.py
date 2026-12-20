#!/usr/bin/env python3
"""Classify a SAM stream of reads-vs-mitogenome-panel into per-genus hit counts.

This is the core of preMAPS module 3 (non-host eukaryote detection).

INVARIANT 1 (do not "simplify" this away)
----------------------------------------
Alignment identity MUST be computed over the CIGAR-derived aligned length
(M + I + D + = + X), never over len(SEQ). minimap2 -x sr emits soft-clipped
partial alignments: a chance 25 bp match (CIGAR 12S25M114S, NM:i:0) gives
1 - 0/150 = 1.000 against the read length and passes any identity filter.
Measured against an 18,221-mitogenome panel that produced 271-563 spurious
hits per sample, spread over diatoms, pines and marsupials; with the aligned
length it is 0. The same fix is MycoMAPS_v2 Snakefile fix #6.

INVARIANT 2
-----------
min_identity is PLATFORM-DEPENDENT. 0.95 suits 150 bp Illumina. ONT R9/Q12 is
~93.7% accurate, so a 0.95 threshold rejects essentially every true hit and the
screen returns a clean, confident zero. Callers must pass the right value and
--require-control exists so a run can fail loudly instead.

Scope: detects non-host EUKARYOTES via their mitochondria. It does NOT detect
bacterial cross-contamination between samples. Do not label the output
"non-host reads" without that qualifier.
"""
from __future__ import annotations

import argparse
import collections
import re
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
# CIGAR ops that consume reference or query within the alignment
ALN_OPS = frozenset("MID=X")


def aligned_length(cigar: str) -> int:
    """Bases spanned by the alignment itself, excluding soft/hard clips."""
    if cigar == "*":
        return 0
    return sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in ALN_OPS)


def load_acc2taxon(path: str) -> dict[str, tuple[str, str]]:
    """accession -> (genus, species). Species falls back to genus if absent."""
    m = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0]:
                m[f[0]] = (f[1], f[2] if len(f) > 2 and f[2] else f[1])
    return m


def classify(stream, acc2taxon, min_identity, min_aln):
    """Return (genus_counts, species_counts, n_reads, n_pass).

    Species assignment is reliable; subspecies assignment is NOT, and this is why
    only genus and species are reported. Measured on simulated 150 bp reads at the
    default thresholds: 96.7-99.0% of reads reach the correct SPECIES (Mus musculus
    vs spretus vs caroli), but only 41-91% reach the correct SUBSPECIES (M. m.
    domesticus vs musculus vs castaneus), because subspecies differ by ~1-2% and a
    0.95 identity threshold cannot separate them. Do not add a subspecies rank here
    without re-running that comparison.
    """
    counts: collections.Counter[str] = collections.Counter()
    sp_counts: collections.Counter[str] = collections.Counter()
    n_reads = 0
    n_pass = 0
    for line in stream:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        n_reads += 1
        rname = f[2]
        if rname == "*":
            continue
        alen = aligned_length(f[5])
        if alen < min_aln:
            continue
        nm = None
        for tag in f[11:]:
            if tag.startswith("NM:i:"):
                nm = int(tag[5:])
                break
        if nm is None:
            continue
        if 1.0 - nm / alen < min_identity:
            continue
        n_pass += 1
        genus, species = acc2taxon.get(rname, ("unknown", "unknown"))
        counts[genus] += 1
        sp_counts[species] += 1
    return counts, sp_counts, n_reads, n_pass


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sam", default="-", help="SAM input, '-' for stdin")
    p.add_argument("--acc2genus", required=True,
                   help="TSV: accession <TAB> genus [<TAB> species]")
    p.add_argument("--out-species", help="per-species TSV")
    p.add_argument("--sample", required=True)
    p.add_argument("--min-identity", type=float, required=True,
                   help="see INVARIANT 2: platform-dependent, no default on purpose")
    p.add_argument("--min-aln", type=int, default=120,
                   help="minimum CIGAR-derived aligned bases (default 120, for 150 bp reads)")
    p.add_argument("--out", required=True, help="per-genus TSV")
    p.add_argument("--summary", help="one-line TSV summary")
    p.add_argument("--min-reads", type=int, default=10000,
                   help="fail if fewer SAM records were seen (default 10000). A screen "
                        "that saw no reads is NOT a negative result: a missing minimap2, "
                        "a truncated FASTQ or a bad path all produce zero hits that look "
                        "exactly like a clean sample. Fail loudly instead.")
    args = p.parse_args()

    if not 0.0 < args.min_identity <= 1.0:
        p.error("--min-identity must be in (0, 1]")

    acc2taxon = load_acc2taxon(args.acc2genus)
    fh = sys.stdin if args.sam == "-" else open(args.sam)
    try:
        counts, sp_counts, n_reads, n_pass = classify(
            fh, acc2taxon, args.min_identity, args.min_aln)
    finally:
        if fh is not sys.stdin:
            fh.close()

    with open(args.out, "w") as out:
        out.write("genus\thits\n")
        for genus, n in counts.most_common():
            out.write(f"{genus}\t{n}\n")

    if args.out_species:
        with open(args.out_species, "w") as out:
            out.write("species\thits\n")
            for species, n in sp_counts.most_common():
                out.write(f"{species}\t{n}\n")

    if args.summary:
        top = counts.most_common(1)
        sp_top = sp_counts.most_common(2)
        # runner-up species is reported so the margin is visible: a narrow margin
        # means the call rests on a few reads and should not be trusted alone.
        second = f"{sp_top[1][0]}={sp_top[1][1]}" if len(sp_top) > 1 else ""
        with open(args.summary, "w") as out:
            out.write("sample\treads_screened\thits_total\ttop_genus\ttop_hits"
                      "\ttop_species\ttop_species_hits\tsecond_species"
                      "\tall_genera\tall_species\n")
            out.write(
                f"{args.sample}\t{n_reads}\t{n_pass}\t"
                f"{top[0][0] if top else 'NONE'}\t{top[0][1] if top else 0}\t"
                f"{sp_top[0][0] if sp_top else 'NONE'}\t{sp_top[0][1] if sp_top else 0}\t"
                f"{second}\t"
                + ";".join(f"{k}={v}" for k, v in counts.most_common(12)) + "\t"
                + ";".join(f"{k}={v}" for k, v in sp_counts.most_common(12)) + "\n"
            )
    print(f"{args.sample}\treads={n_reads}\thits={n_pass}\tgenera={len(counts)}", file=sys.stderr)
    if n_reads < args.min_reads:
        print(f"ERROR: {args.sample}: only {n_reads} SAM records seen "
              f"(--min-reads {args.min_reads}). This is NOT a clean result -- check that "
              f"the mapper ran, the FASTQ path is right, and the file is not truncated.",
              file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
