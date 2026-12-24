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

**I6b. Nothing below species is reported.** Measured on simulated 150 bp reads:
96.7-99.0% reach the correct species, but only 41-91% reach the correct subspecies,
because subspecies differ by ~1-2% and a 0.95 identity threshold cannot separate them.
Do not add a subspecies rank without re-running that comparison.

**I6c. The host question is answered from RAW reads only.** Host removal strips host
mitochondria, so clean reads give ~0 host hits for a correctly labelled sample -
indistinguishable from the wrong species. In `clean` mode the report says
CANNOT_DETERMINE rather than omitting the file.

**I7. `bwa-mem2 -K 100000000`** for deterministic seeding.

**I8. Reference data is fetched with checksums; indexes are built locally**, because
`.mmi` and `bwa-mem2` index files are tied to the tool version that wrote them.

**I9. Host reads are never written out for a human host.** preMAPS runs on human
samples, so the reads that align to the host are identifiable human genomic data.
With `host.species: human` (the default) they are counted in
`host/<sample>.host_split.tsv` as `host_reads` / `weak_kept` and then discarded: no
CRAM output is declared, no CRAM writer is created, and the host stream is dropped
inside the pipeline rather than written and later deleted. `mouse`, `rat` or `other`
restore the kept `host/<sample>.cram`, which is what feeds host-genetics work on
non-human hosts.

Module 5 (sex determination) reads that same host stream, so with `sex.enabled: true`
the fifo now exists for a human host too - the counter is its consumer. What I9 forbids
is a host read reaching disk, and that still holds: the counter emits integers only
(`PASSTHRU` is `keep_host`, so for a human host it prints nothing), there is no sink
behind it and no CRAM output is declared. `sex.enabled: false` restores the earlier
behaviour exactly, with no fifo at all.

The test is "is this explicitly a non-human host?", never "is this human?", so an
unset, misspelled or unrecognised `species` discards the host reads. A config mistake
can only cost a CRAM you wanted; it cannot leak one you did not. For the same reason
`species` is not `required` in the schema and is not an enum - a typo must fall
through to the safe branch, not abort the run.

The QC numbers are identical either way: `host_reads` and `weak_kept` are computed
downstream of the split, so discarding the host stream costs no reporting.
