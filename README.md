# preMAPS

Pre-assembly metagenome QC, host removal, and sample-provenance screening.

preMAPS answers three questions about a metagenome before you assemble it:

1. **Is the read QC and host removal right?** — `trim_galore`, then one `bwa-mem2` pass
   that splits host from microbial reads, keeping the host reads as CRAM.
2. **Does this sample contain a non-host eukaryote?** — reads are screened against a
   curated mitogenome panel and reported per genus, so a mis-trapped animal, a
   human-contaminated library, or a parasite shows up as a flag.
3. **Are two samples from the same animal?** — *not implemented in v0.1; see
   [`docs/MODULE4.md`](docs/MODULE4.md).*

A Snakemake 9 workflow.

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
minimap2 -x sr -d resources/panel/mito_lean.sr.mmi resources/panel/mito_lean.fa
```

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
| `report/mito_screen.tsv` | full per-sample genus counts |
| `report/qc_summary.tsv` | host vs microbial read counts (`raw` mode only) |
| `clean/<sample>_clean_{1,2}.fastq.gz` | host-removed reads, ready to assemble |
| `host/<sample>.cram` | the host reads, kept |
| `mito/<sample>.genus.tsv` | per-sample genus table |
| `logs/<rule>/<sample>.log` | per-rule logs |

## How it works

```
samples.tsv ──▶ trim ─────────▶ host_split ─────────────▶ mito_screen ──▶ report
                trim_galore     bwa-mem2                  minimap2 +       flags.tsv
                                ├─ clean FASTQ ─────────▶ classify_mito    mito_screen.tsv
                                └─ host CRAM ───────────▶ [module 4, v0.2] qc_summary.tsv
```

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
│   └── fetch_refs.sh            # download references, verify checksums
├── resources/                   # reference data (not in git)
│   ├── panel/                   # mitogenome panel + index
│   └── host/                    # host genome + index
├── docs/
│   ├── INVARIANTS.md            # rules the code must keep
│   ├── PANEL.md                 # panel composition
│   └── MODULE4.md               # same-individual detection
├── test/test_invariants.py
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
poultry species: **2,096 sequences, 87 MB index**. It reproduces the full panel's calls
on both spiked controls and real samples ([`docs/PANEL.md`](docs/PANEL.md)).

## Scope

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

Cite it using [`CITATION.cff`](CITATION.cff), which GitHub renders as a *"Cite this
repository"* button. If you extend preMAPS, add yourself there.

Parts of this code were written and optimised with the assistance of Claude Opus 5
(Anthropic). The author is solely responsible for the content.

## Licence

MIT. See [`LICENSE`](LICENSE).
