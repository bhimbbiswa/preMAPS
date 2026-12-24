# preMAPS

Pre-assembly metagenome QC, host removal, and sample-provenance screening.

preMAPS answers three questions about a metagenome before you assemble it:

1. **Is the read QC and host removal right?** — `trim_galore`, then one `bwa-mem2` pass
   that splits host from microbial reads, keeping the host reads as CRAM.
2. **Does this sample contain a non-host eukaryote, and is it the species it claims to
   be?** — reads are screened against a curated mitogenome panel and reported per genus
   and species, so a mis-trapped animal, a human-contaminated library, a parasite or a
   mislabelled sample shows up as a flag.
3. **Are two samples from the same animal?** — *not implemented in v0.1; see
   [`docs/MODULE4.md`](docs/MODULE4.md).*

A Snakemake 9 workflow. Host removal uses `bwa-mem2`; the mitogenome screen uses
`minimap2 -x sr`.

---

## Install

```bash
git clone https://github.com/bhimbbiswa/preMAPS.git
cd preMAPS
mamba env create -f envs/premaps.yml
conda activate premaps
```

## Run it

### Step 1 — get the mitogenome panel

```bash
bash scripts/fetch_refs.sh panel
```

This downloads the panel from the GitHub release and builds the minimap2 index. The
index is built locally rather than distributed, because a `.mmi` is tied to the
minimap2 version that wrote it.

Build the index locally as shown; it is not distributed, because a `.mmi` is tied to
the minimap2 version that wrote it.

If you are starting from raw reads, also fetch a host genome:

```bash
bash scripts/fetch_refs.sh human      # or: mouse
bwa-mem2 index resources/host/<your_host>.fna
```

### Step 2 — write `samples.tsv`

Tab-separated, one row per sample:

```tsv
sample	fastq_1	fastq_2	platform	host_background	individual_id
M001	/data/reads/M001_1.fastq.gz	/data/reads/M001_2.fastq.gz	illumina	inbred	mouse_17
M002	/data/reads/M002_1.fastq.gz	/data/reads/M002_2.fastq.gz	illumina	inbred	mouse_17
W014	/data/reads/W014_1.fastq.gz	/data/reads/W014_2.fastq.gz	illumina	wild	
```

For many samples, generate it:

```bash
READS=/path/to/reads
{ printf 'sample\tfastq_1\tfastq_2\tplatform\thost_background\tindividual_id\n'
  while read -r s; do
      printf '%s\t%s/%s_1.fastq.gz\t%s/%s_2.fastq.gz\tillumina\tunknown\t\n' \
          "$s" "$READS/$s" "$s" "$READS/$s" "$s"
  done < accessions.txt
} > samples.tsv
```

### Step 3 — set the entry point in `config.yml`

```yaml
start_from: raw      # raw FASTQ: QC + host removal + screening
# start_from: clean  # already host-removed: screening only
```

Also set `flags.host_genus` to your host (`Mus`, `Homo`, …) and point
`references.host_fasta` / `host_bwa_index` at the genome from step 1.

### Step 4 — check, then run

```bash
snakemake --use-conda -c 32 -n     # dry run: lists jobs, changes nothing
snakemake --use-conda -c 32        # run
```

A bad sample sheet aborts before any job starts, naming the offending rows.

### On a cluster

```bash
snakemake --use-conda --profile <your-slurm-profile> -j 100
```

## Output

Everything lands in `results/`. The file to read is **`results/report/flags.tsv`**:

```
sample       reads_screened  host_genus_hits  foreign_eukaryote  flag
SRR0000001   500002          0                Homo=129           FOREIGN_EUKARYOTE
SRR0000002   500011          0                                   ok
```

| file | contents |
|---|---|
| `report/flags.tsv` | one row per sample: clean, or which foreign genus and how many reads |
| `report/host_check.tsv` | declared host vs observed host (`raw` mode only) |
| `report/mito_screen.tsv` | per-sample genus **and species** counts (`all_genera`, `all_species`) |
| `report/qc_summary.tsv` | **full read accounting: raw → trimmed → host → clean**, with percentages (`raw` mode only) |
| `clean/<sample>_clean_{1,2}.fastq.gz` | host-removed reads, ready to assemble |
| `host/<sample>.host_split.tsv` | host, weak-kept and clean read/base counts (always written) |
| `trim/<sample>_trimming_report.txt` | Trim Galore's report for **both** mates |
| `host/<sample>.cram` | the host reads — **only for a non-human host** (invariant I9) |
| `mito/<sample>.genus.tsv` | per-sample genus table |
| `logs/<rule>/<sample>.log` | per-rule logs |

**No host CRAM is written for a human host.** preMAPS runs on human samples, and the
reads that align to the host are identifiable human genomic data, so with the default
`host.species: human` they are counted in `host/<sample>.host_split.tsv` and then
discarded — no CRAM output is declared and the host stream never reaches the disk.
Set `host.species` to `mouse`, `rat` or `other` to keep it. The read counts are the
same either way. See [invariant I9](docs/INVARIANTS.md).

### Read accounting

`report/qc_summary.tsv` gives one row per sample:

| column | meaning |
|---|---|
| `raw_read_pairs`, `raw_reads`, `raw_bases` | input, from Trim Galore's report |
| `pairs_dropped_by_trim` | pairs removed by the paired length filter |
| `trimmed_reads`, `trimmed_bases` | what entered host removal |
| `host_reads` | confidently host — **removed** |
| `weak_kept_reads` | aligned to host but below the I3 threshold — **kept as microbial** |
| `clean_read_pairs`, `clean_reads`, `clean_bases` | output |
| `host_pct_reads`, `weak_kept_pct_reads` | of `trimmed_reads`, the denominator host removal acted on |
| `retained_pct_reads`, `retained_pct_bases` | clean ÷ raw |

Every figure is **measured**, not inferred: the raw and post-trim totals come from Trim
Galore's own report, and the clean read and base counts are produced by `host_split` from the
uncompressed FASTQ it has just written, so there is no second pass and no decompression cost.
Estimating bases from a read count times a sampled mean read length was tested and rejected —
it overestimates by up to **3.8%** on poly-G libraries, because reads at the head of a file are
longer than the file average.

Two things to read carefully. **`host_reads` and `weak_kept_reads` count reads, not pairs** —
they come from SAM records, so for paired input they are roughly twice the pair count; that is
why pairs and reads are separate columns rather than one ambiguous number. And **`weak_kept`
reads were kept, not removed**, so `host_reads + weak_kept_reads` is not the amount discarded.
A column the inputs do not supply is written **empty, never 0**, because 0 is a real
measurement.

## Poly-G and two-colour chemistry

**Yes — preMAPS removes poly-G from raw reads, automatically.** NovaSeq and NextSeq use
two-colour chemistry, where "no signal" is called as **G at high quality** (Q26–34), so
quality trimming cannot remove it: `-q 20` leaves it untouched because the bases do not
look bad.

Trim Galore 2.7.0 auto-detects poly-G from the data and trims it by default. Measured on
a real two-colour library, per 100,000 reads:

| | reads with a ≥20 bp G-run |
|---|---|
| raw | 1,755 |
| after preMAPS defaults | **1** (99.94% removed) |
| after `--nextseq 20` | 0 |

`--nextseq 20` reaches zero but applies quality-based G trimming, which **removes real
sequence from four-colour data**: on a four-colour control it trimmed 0.27% more bases
than the default. Only set it (via `trim.extra` in `config.yml`) for genuinely
two-colour libraries. `--no_poly_g` disables the auto-detection.

This matters for anything read-level. For assembly it matters less — short-read
assemblers already collapse poly-G — but a QC report that silently counts poly-G reads
as real data will misstate yield and duplication.

## Confirming the host is what it says it is

As well as flagging foreign eukaryotes, preMAPS checks the positive direction: that each
sample really comes from the species it is labelled as. Declare the expected genus per
sample in `samples.tsv`:

```tsv
sample	fastq_1	fastq_2	platform	host_background	individual_id	expected_host
M001	...	...	illumina	inbred		Mus
```

or leave the column blank to use `flags.host_genus` from `config.yml` for every sample.
`results/report/host_check.tsv` then reports:

```
sample     expected_host  expected_host_reads  observed_top_genus  observed_top_reads  host_check
SIM_MOUSE  Mus            400                  Mus                 400                 CONFIRMED
SIM_WRONG  Rattus         0                    Mus                 400                 MISMATCH(top=Mus)
```

| verdict | meaning |
|---|---|
| `CONFIRMED` | the declared genus is present and is the dominant mitochondrial signal |
| `MISMATCH(top=X)` | the declared genus is absent; the reads say X — a mislabelled or swapped sample |
| `AMBIGUOUS(top=X)` | the declared genus is present but X dominates — possible mixture |
| `CANNOT_DETERMINE(...)` | the question cannot be answered, with the reason given: too few mitochondrial reads, or clean reads were used |

`host_check.tsv` is always written, including in `clean` mode where every row is
`CANNOT_DETERMINE`. A missing file would read as "nothing to report", which is the
wrong conclusion.

### How far down does it resolve?

**To species, not below.** The reports name the species (`Mus musculus`,
`Homo sapiens`) alongside the genus, with the runner-up species so the margin is
visible.

Measured on simulated 150 bp reads at the default thresholds:

| level | example | reads assigned correctly |
|---|---|---|
| Species | *M. musculus* vs *spretus* vs *caroli* | **96.7–99.0%** |
| Subspecies | *M. m. domesticus* vs *musculus* vs *castaneus* | **41–91%** |

Species-level calls are reliable. **Subspecies calls are not**, because subspecies
differ by only ~1–2% and the 0.95 identity threshold cannot separate them — so no rank
below species is reported. Two further limits apply to any species call: it can only
name a species that is *in the panel*, since reads from an absent species go to the
nearest relative; and mitochondria are maternally inherited, so for a laboratory strain
this is the maternal lineage, not the nuclear background.

**This runs in `raw` mode only, and that limitation is not avoidable.** Host removal
strips host mitochondria, so clean reads cannot carry positive evidence of the host —
screening them returns ~0 host reads for a correctly labelled sample, which is
indistinguishable from the wrong species. The two screens read in opposite directions
and need different inputs:

| screen | input | question |
|---|---|---|
| `host_check.tsv` | raw reads | is this the species it claims to be? |
| `flags.tsv` | clean reads | is anything *else* in here? |

## How it works

```
                  ┌──▶ host_confirm ──────────────────────────▶ host_check.tsv
                  │    (raw reads: is it the declared species?)
samples.tsv ──▶ trim ─────────▶ host_split ─────────▶ mito_screen ──▶ flags.tsv
                trim_galore     bwa-mem2              minimap2 +       mito_screen.tsv
                                ├─ clean FASTQ ────▶  classify_mito    qc_summary.tsv
                                ├─ chrX/chrY counts ─────────────────▶ (module 5: sex)
                                └─ host CRAM ──────▶  [module 4, v0.2]
```

Module 5 counts the sex chromosomes **in the stream**, so it also runs on a human host, where
invariant I9 means no host read is ever written to disk and there is no CRAM to count
afterwards. See [`docs/SEX.md`](docs/SEX.md) — including why chrY alone is not enough.

In `clean` mode, modules 1–2 are skipped and `qc_summary.tsv` is not produced, so a run
is never credited with QC it did not perform.

## Sample sheet columns

| column | required | notes |
|---|---|---|
| `sample` | yes | unique; `[A-Za-z0-9._-]` only. Names every output file. |
| `fastq_1` | yes | R1. Raw FASTQ in `raw` mode, host-removed FASTQ in `clean` mode. |
| `fastq_2` | yes | R2. Still required in `clean` mode, though only R1 is screened. |
| `platform` | yes | `illumina`. Long-read platforms are refused in v0.1 rather than run with short-read settings. |
| `host_background` | module 4 only | `inbred`, `f1`, `outbred`, `wild`, `unknown`. Ignored by modules 1–3. |
| `expected_host` | no | declared host genus, e.g. `Mus`. Blank falls back to `flags.host_genus`. Checked in `raw` mode. |
| `individual_id` | no | known groupings, to validate module 4 when it lands. |

Paths may be absolute or relative to the working directory.

## Repository layout

```
preMAPS/
├── Snakefile                    # the workflow
├── config.yml                   # paths, thresholds, entry point
├── samples.tsv                  # your sample sheet
├── envs/premaps.yml             # pinned conda environment
├── schemas/                     # config and sample-sheet validation
├── scripts/
│   ├── classify_mito.py         # SAM → per-genus hits
│   ├── build_panel.py           # rebuild the panel from RefSeq + taxonomy
│   ├── sex_count.awk            # in-stream chrX/chrY/autosome counter (module 5)
│   ├── sex_call.py              # counts → sex call
│   └── fetch_refs.sh            # download references, verify checksums
├── resources/                   # reference data (not in git)
│   ├── panel/                   # mitogenome panel + index
│   └── host/                    # host genome + index
├── docs/
│   ├── INVARIANTS.md            # rules the code must keep
│   ├── PANEL.md                 # panel composition
│   ├── SEX.md                   # sex determination: calibration and limits
│   └── MODULE4.md               # same-individual detection
├── test/
│   ├── test_invariants.py
│   └── test_sex_count.sh
└── results/                     # output
```

## Reference data

Nothing large is kept in the repository.

| asset | size | where |
|---|---|---|
| Mitogenome panel | 8.6 MB gz | Zenodo, mirrored as a GitHub Release asset |
| `acc2genus.tsv` | 85 KB | in the repository |
| Host genomes | GB | fetched from ENA / NCBI |
| `.mmi` and `bwa-mem2` indexes | 87 MB+ | built locally |

`scripts/build_panel.py` rebuilds the panel from RefSeq and NCBI taxonomy, so the
hosted copy is a convenience rather than a dependency.

### Why the panel is lean

The full RefSeq mitochondrion release is 18,221 sequences and a 1.5 GB index. Fish and
insects are 49% of the sequences and cannot be a mouse-study host. Plants are 70.6% of
the **bytes** (685 sequences averaging 376 kb) and are actively misleading: plant
mitochondrial coding regions are so conserved across land plants that a wheat read maps
to pine at >95% identity, so plant mito cannot resolve diet to species — that needs
chloroplast markers.

The lean panel keeps all Mammalia, Nematoda, Platyhelminthes and Apicomplexa plus four
poultry species: **2,096 sequences covering 2,007 species in 896 genera**, an 87 MB
index. Rodent coverage is deep — 19 *Rattus*, 14 *Microtus*, 13 *Mus*, 11 *Peromyscus*,
8 *Apodemus* species, and all four *M. musculus* subspecies. It reproduces the full panel's calls
on both spiked controls and real samples ([`docs/PANEL.md`](docs/PANEL.md)).

## Scope

preMAPS is built for **human samples**, and the default host reference is human
(masked T2T-CHM13v2 + PhiX). Host reads are therefore treated as identifiable human
genomic data: they are counted and discarded, never written out. A non-human host
(`host.species: mouse | rat | other`) restores the kept `host/<sample>.cram`, because
retaining host reads is only acceptable when they are not human. Invariant I9.

Module 3 detects **non-host eukaryotes via their mitochondria**. It does **not** detect
bacterial cross-contamination between samples.

Long-read platforms are declared in the schema but refused at runtime in v0.1: they need
platform-specific identity thresholds, and running them with short-read settings returns
a false negative rather than an error.

## Tests

```bash
python3 -I test/test_invariants.py
```

## Citation

preMAPS was written by **Bhim Bahadur Biswa**
([ORCID 0000-0002-5582-3982](https://orcid.org/0000-0002-5582-3982)), Pedicord Lab.

Parts of this code were written and optimised with the assistance of Claude Opus 5
(Anthropic). The author is solely responsible for the content.

### Please also cite the tools preMAPS depends on

preMAPS is a workflow around other people's software. If you use it, please cite them
too — they did the hard part.

| tool | version | citation |
|---|---|---|
| Snakemake | ≥9.27 | Mölder F, Jablonski KP, Letcher B, *et al.* Sustainable data analysis with Snakemake. *F1000Research* 2021;**10**:33. doi:10.12688/f1000research.29032.1 |
| bwa-mem2 | 2.3 | Vasimuddin M, Misra S, Li H, Aluru S. Efficient architecture-aware acceleration of BWA-MEM for multicore systems. *IEEE IPDPS* 2019. |
| minimap2 | 2.31 | Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 2018;**34**(18):3094–3100. doi:10.1093/bioinformatics/bty191 |
| SAMtools | 1.25 | Danecek P, Bonfield JK, Liddle J, *et al.* Twelve years of SAMtools and BCFtools. *GigaScience* 2021;**10**(2):giab008. doi:10.1093/gigascience/giab008 |
| Cutadapt | 5.2 | Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 2011;**17**(1):10–12. doi:10.14806/ej.17.1.200 |
| Trim Galore | 2.7.0 | Krueger F. Trim Galore. Babraham Bioinformatics. https://github.com/FelixKrueger/TrimGalore |

The mitogenome panel is derived from NCBI RefSeq:

> O'Leary NA, Wright MW, Brister JR, *et al.* Reference sequence (RefSeq) database at
> NCBI: current status, taxonomic expansion, and functional annotation.
> *Nucleic Acids Research* 2016;**44**(D1):D733–D745. doi:10.1093/nar/gkv1189

A machine-readable list is in [`CITATION.cff`](CITATION.cff) under `references`.

## Licence

MIT. See [`LICENSE`](LICENSE).
