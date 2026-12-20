# preMAPS

Pre-assembly metagenome QC, host removal, and sample-provenance screening.

preMAPS answers three questions about a metagenome before you assemble it:

1. **Is the read QC and host removal right?** — `trim_galore`, then one `bwa-mem2`
   pass that splits host from microbial reads while keeping the host reads as CRAM.
2. **Does this sample contain a non-host eukaryote?** — reads are screened against a
   curated mitogenome panel and reported per genus, so a mis-trapped animal, a
   human-contaminated library, or a parasite shows up as a flag.
3. **Are two samples from the same animal?** — *not implemented in v0.1; see
   [`docs/MODULE4.md`](docs/MODULE4.md) for why this is only answerable for
   outbred and wild backgrounds.*

Built as a Snakemake 9 workflow, sharing conventions with MycoMAPS.

## Quick start

```bash
mamba env create -f envs/premaps.yml && conda activate premaps
bash scripts/fetch_refs.sh panel            # mitogenome panel
bash scripts/fetch_refs.sh human            # T2T-CHM13v2, if screening human studies
# edit samples.tsv and config.yml, then:
snakemake --use-conda -c 32 -n              # dry run
snakemake --use-conda -c 32
```

Outputs land in `results/report/`: `flags.tsv`, `mito_screen.tsv`, and `qc_summary.tsv`
(the last only in `raw` mode).

## How it works

```
samples.tsv ──▶ trim ─────────▶ host_split ─────────────▶ mito_screen ──▶ report
                trim_galore     bwa-mem2                  minimap2 +       flags.tsv
                                ├─ clean FASTQ ─────────▶ classify_mito    mito_screen.tsv
                                └─ host CRAM (+chrM) ───▶ [module 4, v0.2] qc_summary.tsv
```

`start_from` in `config.yml` chooses the entry point:

| value | starts at | use when |
|---|---|---|
| `raw` | `trim` | you have raw FASTQ and want QC + host removal + screening |
| `clean` | `mito_screen` | reads are already host-removed (raw FASTQ deleted, or an upstream pipeline did it) |

In `clean` mode modules 1–2 are skipped and `qc_summary.tsv` is not produced, so a run
is never credited with QC it did not perform.

## Repository layout

```
preMAPS/
├── Snakefile                    # the workflow; all logic in native rules
├── config.yml                   # paths, thresholds, entry point
├── samples.tsv                  # YOUR sample sheet (see below)
├── envs/
│   └── premaps.yml              # pinned conda environment
├── schemas/
│   ├── config.schema.yml        # validated at startup
│   └── samples.schema.yml
├── scripts/
│   ├── classify_mito.py         # SAM → per-genus hits (invariants I1, I2)
│   ├── build_panel.py           # rebuild the panel from RefSeq + taxonomy
│   └── fetch_refs.sh            # download references, verify checksums
├── resources/                    # NOT in git — populated by fetch_refs.sh
│   ├── MANIFEST.sha256
│   ├── panel/
│   │   ├── mito_lean.fa         # 33 MB  (8.6 MB gzipped, from Zenodo)
│   │   ├── mito_lean.sr.mmi     # 87 MB  built locally, never downloaded
│   │   └── acc2genus.tsv        # 85 KB  in git
│   └── host/
│       └── <host>.fna + indexes # GB, fetched from ENA/NCBI
├── docs/
│   ├── INVARIANTS.md            # the rules that must not be "simplified"
│   ├── PANEL.md                 # panel composition and its validation
│   └── MODULE4.md               # why same-individual is partly unanswerable
├── test/
│   └── test_invariants.py       # 17 regression tests, no reference data needed
└── results/                     # output, gitignored
    ├── trim/                    # temp, removed on success
    ├── clean/<sample>_clean_{1,2}.fastq.gz
    ├── host/<sample>.cram
    ├── mito/<sample>.{genus,summary}.tsv
    ├── logs/<rule>/<sample>.log
    └── report/{flags,mito_screen,qc_summary}.tsv
```

## Sample sheet

`samples.tsv` is **tab-separated** with a header. One row per sample.

| column | required | notes |
|---|---|---|
| `sample` | yes | unique; `[A-Za-z0-9._-]` only. Names every output file. |
| `fastq_1` | yes | R1. Raw FASTQ in `raw` mode, host-removed FASTQ in `clean` mode. |
| `fastq_2` | yes | R2. Still required in `clean` mode even though only R1 is screened. |
| `platform` | yes | `illumina`. `ont_r9` / `ont_r10` / `pacbio_hifi` pass schema validation but are **refused at runtime** in v0.1 — see below. |
| `host_background` | module 4 only | `inbred`, `f1`, `outbred`, `wild`, `unknown`. Ignored by modules 1–3. |
| `individual_id` | no | known groupings, to validate module 4 when it lands. |

Paths may be absolute or relative to the working directory. Use absolute paths if you
run Snakemake from elsewhere.

```tsv
sample	fastq_1	fastq_2	platform	host_background	individual_id
M001	/data/reads/M001_1.fastq.gz	/data/reads/M001_2.fastq.gz	illumina	inbred	mouse_17
M002	/data/reads/M002_1.fastq.gz	/data/reads/M002_2.fastq.gz	illumina	inbred	mouse_17
W014	/data/reads/W014_1.fastq.gz	/data/reads/W014_2.fastq.gz	illumina	wild	
```

`M001` and `M002` share `individual_id` — two samples declared to be from one animal.
Because their background is `inbred`, module 4 will report `not_callable` for
same-individual rather than a false negative (see [`docs/MODULE4.md`](docs/MODULE4.md)).

Building one from a list of accessions whose reads follow a fixed layout:

```bash
{ printf 'sample\tfastq_1\tfastq_2\tplatform\thost_background\tindividual_id\n'
  while read -r s; do
      printf '%s\t%s/%s_clean_1.fastq.gz\t%s/%s_clean_2.fastq.gz\tillumina\tunknown\t\n' \
          "$s" "$READS/$s" "$s" "$READS/$s" "$s"
  done < accessions.txt
} > samples.tsv
```

A sample sheet problem — unknown platform, a platform with no identity threshold, an
unimplemented long-read platform — aborts before any job runs, with the offending rows
named.

## Two things that will bite you

**Identity must be computed over CIGAR-derived aligned length, not read length.**
`minimap2 -x sr` emits soft-clipped partial alignments, so a chance 25 bp match
(`12S25M114S`, `NM:i:0`) scores `1 - 0/150 = 1.000` against read length and passes any
identity filter. Measured against an 18,221-mitogenome panel, that produced **271-563
false hits per sample**, spread across diatoms, pines and marsupials; zero after the fix.
Locked by `test/test_invariants.py`.

**Identity thresholds are platform-dependent and there is no global default.** ONT
R9/Q12 is ~93.7% accurate, so screening it at the Illumina threshold of 0.95 rejects
essentially every true hit and the screen returns a clean, confident zero. preMAPS v0.1
therefore **refuses to run long-read samples** rather than silently applying short-read
settings. A long-read path that returns a false negative is worse than no long-read path.

## Reference data

Nothing large is vendored in this repository.

| asset | size | where | why |
|---|---|---|---|
| Mitogenome panel (2,096 seqs) | 8.6 MB gz | Zenodo record (DOI), mirrored as a GitHub Release asset | small, citable, versioned |
| `acc2genus.tsv` | 85 KB | in the repo | tiny, and changes with the panel |
| Host genomes (mouse/human T2T) | GB | fetched from ENA / NCBI | never redistribute reference genomes |
| `.mmi` / `bwa-mem2` indexes | 87 MB+ | **built locally** | index files are tied to the tool version that wrote them |

`scripts/fetch_refs.sh` downloads and verifies against `resources/MANIFEST.sha256`.
`scripts/build_panel.py` rebuilds the panel from RefSeq + NCBI taxonomy, so the
Zenodo copy is a convenience, not a dependency.

### Why the panel is lean

The full RefSeq mitochondrion release is 18,221 sequences and a 1.5 GB index. Fish and
insects are 49% of the sequences and cannot be a mouse-study host. Plants are 70.6% of
the **bytes** (685 sequences averaging 376 kb) and are actively misleading: plant
mitochondrial coding regions are so conserved across land plants that a wheat read maps
to pine at >95% identity, so plant mito cannot resolve diet to species — that needs
chloroplast markers. The lean panel keeps all Mammalia, Nematoda, Platyhelminthes and
Apicomplexa plus four poultry species: **2,096 sequences, 87 MB index**.

This was verified, not assumed. The lean panel reproduces the 18,221-sequence panel
exactly on 1,800 spiked reads (1,794 to the correct genus, both) and on 32 informative
real samples (**32/32 identical** human and host counts). See [`docs/PANEL.md`](docs/PANEL.md).

## Scope

Module 3 detects **non-host eukaryotes via their mitochondria**. It does **not** detect
bacterial cross-contamination between samples. Report it that way.

## Tests

```bash
python3 -I test/test_invariants.py
```

## Authorship and attribution

preMAPS was written by **Bhim Bahadur Biswa** (Pedicord Lab).

Cite it with the metadata in [`CITATION.cff`](CITATION.cff) — GitHub renders this as a
"Cite this repository" button, and it is what propagates into reference managers, so it
is the attribution that actually survives into other people's papers.

If you extend preMAPS, add yourself to `CITATION.cff` rather than only to the commit log.

Parts of this code were written and optimised with the assistance of Claude Opus 5
(Anthropic). The author is solely responsible for the content, and the tool is not
credited as an author: accountability for the code cannot be delegated to a model.

## Licence

MIT. See [`LICENSE`](LICENSE).
