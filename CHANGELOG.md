# Changelog

## v0.1.0 (unreleased)

**`report/qc_summary.tsv` now gives a full read accounting.** It previously held four
columns - sample, platform, `host_reads`, `weak_kept` - so `host_reads` was reported with
**no denominator**: the host fraction, the number anyone reviewing a host-removal pipeline
asks for first, could not be computed without going back to the FASTQs. There were no raw
counts, no clean counts, no base counts and no retention figures. The rule also declared the
clean FASTQs as an input and imported `gzip` without using either, so the files were forced
to exist and then never counted.

The table now runs raw -> trimmed -> host-split -> clean, in reads, pairs and bases, with
`host_pct_reads`, `weak_kept_pct_reads`, `retained_pct_reads` and `retained_pct_bases`.
Every figure is measured: raw and post-trim totals are parsed from Trim Galore's report, and
`host_split` counts the clean reads and bases from the uncompressed FASTQ it has just
written, so there is no extra pass and no decompression. Deriving bases from a read count
times a sampled mean read length was tested against a full pass on the mouse catalogue and
overestimates by up to **3.8%** on poly-G libraries, because reads at the head of a file are
longer than the file average; it is not used.

`trim` now keeps **both** mates' Trim Galore reports rather than R1's alone. Trim Galore
reports its paired length filter only in the second mate's report, so with R1 alone the
dropped pairs were invisible and `trimmed_reads` would have been overstated.

Reads and pairs are separate columns because `host_reads` and `weak_kept` count SAM records
and are therefore reads, about twice the pair count - the previous two-column table invited
exactly that ratio error. A column the inputs do not supply is written empty, never 0, since
0 is a legitimate measurement. The parsing lives in `scripts/read_stats.py` and is covered by
27 cases in `test/test_invariants.py`.

**Invariant I9 - human host reads are never written to disk.** `host_split` previously
declared `host/<sample>.cram` as an unconditional output and the README advertised it as
"the host reads, kept". Since preMAPS runs on human samples with a human host reference
by default, every run wrote identifiable human genomic data to disk. The CRAM output is
now declared only when `host.species` names an explicitly non-human host; with the
default `human` there is no CRAM output, no fifo and no CRAM writer, and the host stream
is discarded inside the pipeline rather than written and later removed. `host_reads` and
`weak_kept` counts are unchanged, so no reporting is lost.

The check is an allowlist of non-human hosts, so an unset, misspelled or unanticipated
`species` discards the host reads: a config mistake can cost a CRAM you wanted, never
leak one you did not. `species` is deliberately neither `required` nor an enum in the
schema so a typo falls through to the safe branch instead of aborting the run. The
decision lives in `scripts/host_policy.py` and is covered by 13 cases in
`test/test_invariants.py`. Module 4's host-CRAM input is likewise requested only for a
non-human host, so a human run reaches its "not implemented" error rather than failing
on a missing path.

**Behaviour change from the Trim Galore upgrade:** 2.7.0 auto-detects and trims
two-colour poly-G by default; 0.6.10 did not. On a two-colour library this removed
99.94% of reads carrying a >=20 bp G-run. Reads processed with the old version are not
equivalent. Disable with `--no_poly_g` if you need the old behaviour.

Pinned tool versions, all current as of 2026-12-20: Snakemake 9.27.2,
Trim Galore 2.7.0, Cutadapt 5.2, bwa-mem2 2.3, minimap2 2.31, SAMtools 1.25.
Note that the bwa-mem2 2.3 binary still reports "2.2.1" internally; the conda
package version is the authoritative one.


Numbered fixes/invariants, in the MycoMAPS_v2 style. Each has a test in `test/`.

1. **Identity over CIGAR-derived aligned length, never `len(SEQ)`.** `minimap2 -x sr`
   emits soft-clipped partial alignments, so a chance 25 bp match (`12S25M114S`,
   `NM:i:0`) scores `1 - 0/150 = 1.000` against read length. Measured: 271-563
   spurious hits per sample against an 18,221-mitogenome panel; 0 after the fix.
   Same as MycoMAPS_v2 fix #6.
2. **`min_identity` is platform-dependent, with no global default.** ONT R9/Q12 is
   ~93.7% accurate; screening it at 0.95 returns a confident zero.
3. **Weak-alignment rescue in host removal.** A read is host only if
   `(matched >= 60 bp or >= 0.8*len) and NM/aligned <= 0.05`; anything weaker is
   kept as microbial, so bacterial reads sharing a short stretch with the host survive.
4. **Module 3 is scoped to non-host eukaryotes via mitochondria.** It does not
   detect bacterial cross-contamination; the output column is named accordingly.
5. **Module 4 gates on host background.** Same-individual calling is impossible for
   inbred/F1 mice and must degrade to technical-duplicate detection.
6. **Lean panel validated against the broad panel**, not assumed: identical results
   on 1,800 spiked reads and on 32 informative real samples (`docs/PANEL.md`).
7. **`bwa-mem2` with `-K 100000000`** for deterministic seeding, as in MycoMAPS_v2.
8. **Reference data is fetched, not vendored.** Host genomes and the panel are
   downloaded with checksums; `.mmi` indexes are built locally because minimap2
   index files are tied to the minimap2 version that wrote them.
