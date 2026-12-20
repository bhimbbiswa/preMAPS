# Invariants

Each is enforced in code and covered by `test/test_invariants.py`.

**I1. Identity over CIGAR-derived aligned length, never `len(SEQ)`.**
`minimap2 -x sr` reports soft-clipped partial alignments. `12S25M114S` with `NM:i:0`
scores 1.000 against read length. Cost when violated: 271-563 false hits per sample.
Also MycoMAPS_v2 fix #6 — treat it as a house rule, not a per-tool discovery.

**I2. `min_identity` is platform-dependent, no global default.**
ONT R9/Q12 ~93.7% accurate; 0.95 returns a confident zero.

**I3. Weak-alignment rescue keeps reads as microbial unless confidently host.**
`(matched >= 60 bp or >= 0.8*len) and NM/aligned <= 0.05`. Protects bacterial reads
that share a short stretch with the host genome.

**I4. Module 3 is scoped to non-host eukaryotes via mitochondria.**
Not bacterial cross-contamination. The output column name must say so.

**I5. Module 4 gates on host background.** See `MODULE4.md`.

**I6. Panel reductions are validated against the superset, not assumed.** See `PANEL.md`.

**I7. `bwa-mem2 -K 100000000`** for deterministic seeding.

**I8. Reference data is fetched with checksums; indexes are built locally**, because
`.mmi` and `bwa-mem2` index files are tied to the tool version that wrote them.
