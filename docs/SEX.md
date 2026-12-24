# Module 5 — sex determination from host reads

Short version: preMAPS already aligns every read to the host genome, so the sex chromosomes
are counted for free. Module 5 counts MAPQ≥30 reads on chrY, chrX and the autosomes as the
host alignments stream past, normalises each to the autosomes of the same sample, and calls
sex. Counts are always reported; a call is emitted only for a reference the thresholds were
calibrated on.

It exists because metagenomic sample sheets routinely lack sex. Of the 2,373 mouse runs in
the catalogue preMAPS was built alongside, **460 have no sex recorded**, 262 of them
contributing MAGs. Sex is a first-order covariate in gut microbiome work, and the reads
needed to recover it have already been computed and thrown away.

## It works on a human host too

This is the part that needed design rather than arithmetic. Invariant **I9** forbids writing
host reads to disk when the host is human, so for a human run there is no CRAM to count
afterwards. The counter therefore sits **in the stream**: `scripts/sex_count.awk` reads the
host SAM as it is produced and writes only integers.

* For a non-human host the counter passes the stream through unchanged to the CRAM writer.
  `test/test_sex_count.sh` checks that pass-through is byte-exact, so the CRAM is the same
  file it was before module 5 existed.
* For a human host the counter is the stream's only consumer and emits nothing. No sink, no
  CRAM, no host read on disk at any point — counted on the way to being discarded.

The counter is a separate consumer from the I3 weak-alignment classification awk, which is
untouched.

## The statistic

```
y_ratio = (y_reads / y_Mb) / (a_reads / a_Mb)
x_ratio = (x_reads / x_Mb) / (a_reads / a_Mb)
```

Normalising to the autosomes of the **same** sample cancels library depth, host fraction and
duplicate rate, none of which are comparable between samples. Lengths come from the SAM
header the reads were actually mapped against, not from a config file, so they cannot drift
out of step with the reference.

### Why MAPQ and not a mappability mask

Y repeats shared with the autosomes map ambiguously, get MAPQ 0 and are excluded by the MAPQ
threshold alone, with no coordinate file to maintain per reference.

**It does not remove the mouse PAR, and an earlier version of this document wrongly said it
did.** Measured on the 439 CRAMs in 1 Mb windows (see below): the distal megabase of GRCm39
chrY, 90.0–91.46 Mb, carries equal signal in both sexes — male/female = 1.03 — so those reads
are clearing MAPQ 30 rather than being thrown out as ambiguous. The chrY PAR is effectively
uniquely mappable on this reference. It supplies **5.00% of a male's chrY reads and 18.21% of
a female's**, and that asymmetry is part of why the two `y_ratio` ranges overlap at all. The
same PAR on chrX is only 0.30% / 0.18%, because chrX has 169 Mb of mappable sequence to
measure it against and chrY has very little.

It is nonetheless **not excluded**, because excluding it does not help the rule that ships —
see "What a region restriction would and would not buy" below.

## Calibration — and what it cost

Calibrated on **439 host CRAMs** (239 male, 192 female by the ENA `sex` field, 8 blank)
mapped to GRCm39, from 2,373 mouse gut metagenome runs.

**chrY alone does not separate the sexes.**

| | min | q1 | median | q3 | max |
|---|---|---|---|---|---|
| male `y_ratio` | 0.01930 | | 0.04098 | | 0.08645 |
| female `y_ratio` | 0.00275 | | 0.01971 | | 0.07083 |

The ranges overlap by **0.0515**. The best single cut, `y_ratio ≥ 0.03171`, agrees with the
submitted sex for **96.8%** of samples (sensitivity 97.5%, specificity 95.8%).

Depth is not the explanation. Requiring more host reads — tested up to ≥1,000,000 — did not
improve agreement at any threshold. What the 14 disagreements do share is an **intermediate
`x_ratio`, 0.59–0.78**, which is what mixed or pooled DNA looks like: three bioprojects
account for all of them (PRJNA1078419 10/276, PRJNA1522370 3/11, PRJEB102564 1/143).

So `x_ratio` is used as a **quality flag, not a second discriminator**. A sample is called
only when `x_ratio` is clearly on one side and is left undetermined in the middle:

| `x_male_max` / `x_female_min` | called | agreement |
|---|---|---|
| y alone, no x gate | 100% | 96.8% |
| 0.65 / 0.72 **(shipped)** | **84%** | **98.4%** |
| 0.62 / 0.75 | 66% | 98.6% |
| 0.60 / 0.78 | 46% | 99.0% |
| 0.58 / 0.80 | 39% | 100.0% |

The shipped operating point was chosen for coverage: 364 of 431 called, 67 undetermined.

**"Agreement", not accuracy.** The comparator is the submitted `sex` field, which is itself
unverified. These figures bound the error rate; they do not measure it. A disagreement may
be the metadata's.

## What a region restriction would and would not buy

Scanned chrY and chrX in 1 Mb windows across all 439 CRAMs to ask whether a sub-region beats
the whole chromosome. Window choice and the cut were fitted on a random half and applied to
the other half, 200 times.

Restricting to the male-specific short arm makes things **worse**, which is the opposite of
the obvious expectation. Females carry heavy chrY signal over the first 6 Mb — male/female is
only 1.64 at 1–2 Mb and 1.77 at 2–3 Mb — because the X–Y gametologs (*Uty/Utx*,
*Ddx3y/Ddx3x*, *Kdm5d/Kdm5c*, *Eif2s3y/Eif2s3x*, *Zfy/Zfx*) are similar enough to attract
chrX reads and divergent enough that some clear MAPQ 30. The short arm is the least specific
part of chrY, not the most.

| chrY region, y-alone best cut | held-out agreement |
|---|---|
| whole chrY | 96.12% |
| chrY minus the PAR megabase | 96.93% |
| 25 windows where females have zero median signal | 95.87% |
| 0–9 Mb | 94.7% (fitted) |
| 0–2 Mb | 91.4% (fitted) |

Dropping the PAR is the only restriction that gains anything on that metric — and under the
**two-statistic rule that actually ships** the gain vanishes, because `x_ratio` is already
screening out the samples the PAR hurts:

| | called | agreement |
|---|---|---|
| whole chrY, x gates 0.65/0.72 (shipped) | 84.1% | **98.37%** |
| chrY minus the PAR, same gates | 84.5% | 98.31% |

So the counter stays on whole chromosomes. Selecting windows by where females happen to have
no signal also fails: those windows are specific but shallow, and the lost depth cancels the
gained specificity.

### Why the reference cannot be upgraded either

The obvious alternative — switch the mouse host reference to T2T — is not available.
**C57BL_6J_T2T_v1 (GCA_964188535.1, EMBL-EBI, 2024-06-23) contains chr1–chr19 and 218
unplaced scaffolds, with no chrX or chrY assembled molecule at all.** The only mouse T2T
assembly carrying both is `T2T_mhaESC_v1.5` (GCA_056825265.1, Westlake University, 2026-04),
a haploid embryonic stem cell line of *Mus musculus domesticus* rather than C57BL/6J.
GRCm39 is both the calibrated reference and the only practical one.

## Two failure modes that are made loud on purpose

Both would otherwise produce a confident wrong answer rather than an error.

1. **A contig named in the config but absent from the reference** counts as zero chrY, which
   calls *every* sample female. `sex_count.awk` compares the configured names against the
   SAM header's `@SQ` lines and reports any that are missing; `sex_call.py` then refuses to
   call and names the contig. A reference label with no entry in `sex.contigs` fails at parse
   time, before any sample runs.
2. **A reference the thresholds were not derived on.** They are properties of GRCm39's Y
   assembly, not of biology: a reference with a more complete Y puts more mappable Y bases
   under the same reads and moves `y_ratio` directly. Each entry in `sex.contigs` carries
   `calibrated:`, and when it is false the counts and ratios are reported but `sex` stays
   `undetermined`. This is why the shipped T2T-CHM13v2 entry calls nothing: it is the correct
   contig set with no calibration behind it.

A third, milder guard: `min_autosome_reads` (default 100,000) stops a ratio being formed from
a handful of reads. It is **not** a calibrated value — the calibration found no accuracy gain
with depth anywhere in its range — but its own shallowest sample still had 368,697 autosomal
reads, so anything below that is extrapolation.

## Output

Four columns in `report/qc_summary.tsv`, plus the raw counts:

`sex_y_reads`, `sex_x_reads`, `sex_a_reads`, `y_ratio`, `x_ratio`, `sex`, `sex_reason`

`sex` is `male`, `female` or `undetermined`. `sex_reason` is populated for every row,
including positive calls, so a table of calls can be audited without re-running anything.

## Configuration

See the `sex:` block in `config.yml`. `sex.reference` must name the entry in `sex.contigs`
matching `references.host_fasta`; a mismatch with `host.species` prints a warning at parse
time. Set `sex.enabled: false` to restore the pre-module-5 behaviour exactly — no fifo at all
for a human host.

## Tests

* `test/test_invariants.py` — the call: both calibration fixtures reproduce the published
  ratios to 5 decimal places, the intermediate band is refused, a missing contig is not
  called female, an uncalibrated reference withholds the call, the depth floor holds, and
  absent counts give `None` rather than `0`.
* `test/test_sex_count.sh` — the stream: MAPQ cut, PAR exclusion at MAPQ 0, lengths read from
  `@SQ`, byte-exact pass-through, nothing emitted when the host is human, and a missing
  contig named rather than silently zeroed.
