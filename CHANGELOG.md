# Changelog

## v0.1.0 (unreleased)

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
