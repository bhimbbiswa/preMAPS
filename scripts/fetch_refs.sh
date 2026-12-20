#!/usr/bin/env bash
# Fetch preMAPS reference data. Nothing large is vendored in the repository.
#
#   bash scripts/fetch_refs.sh panel  [DIR]   # mitogenome panel (Zenodo)
#   bash scripts/fetch_refs.sh mouse  [DIR]   # mouse T2T (ENA PRJEB47108)
#   bash scripts/fetch_refs.sh human  [DIR]   # human T2T-CHM13v2 (NCBI)
#
# Indexes are BUILT here, never downloaded: a minimap2 .mmi is tied to the
# minimap2 version that wrote it, and a bwa-mem2 index to its own version.
set -euo pipefail

WHAT=${1:?usage: fetch_refs.sh <panel|mouse|human> [dir]}
DIR=${2:-resources}
UA="preMAPS/0.1"
PANEL_DOI_URL="${PREMAPS_PANEL_URL:-}"   # set after the Zenodo record exists

get() {  # get <url> <outfile>
    curl -fsSL -A "$UA" --retry 8 --retry-connrefused --retry-delay 15 \
         --max-time 3600 -o "$2" "$1"
}

case $WHAT in
panel)
    mkdir -p "$DIR/panel"
    if [[ -z $PANEL_DOI_URL ]]; then
        cat >&2 <<'MSG'
No panel URL configured yet.
Either set PREMAPS_PANEL_URL to the Zenodo file URL, or build the panel locally:

  curl -fsSLO https://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/mitochondrion.1.1.genomic.fna.gz
  curl -fsSLO https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
  mkdir -p taxdump && tar -xzf taxdump.tar.gz -C taxdump names.dmp nodes.dmp
  python3 -I scripts/build_panel.py --refseq mitochondrion.1.1.genomic.fna.gz \
      --taxdump taxdump --outdir resources/panel --extra-fasta resources/panel/extra_mito.fa
MSG
        exit 1
    fi
    get "$PANEL_DOI_URL" "$DIR/panel/mito_lean.fa.gz"
    gunzip -f "$DIR/panel/mito_lean.fa.gz"
    ;;
mouse)
    # T2T C57BL/6J, Nature Genetics 2025, ENA BioProject PRJEB47108.
    mkdir -p "$DIR/host"
    cat >&2 <<'MSG'
Mouse T2T (C57BL/6J) lives under ENA BioProject PRJEB47108. ENA does not expose a
single stable FASTA URL for it, so resolve the assembly accession first:

  curl -fsSL -A "preMAPS/0.1" \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB47108&result=assembly&fields=accession,assembly_name,fasta_ftp&format=tsv"

then fetch the FASTA it names into resources/host/ and re-run with --skip-download.
MSG
    exit 1
    ;;
human)
    mkdir -p "$DIR/host"
    get "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/914/755/GCA_009914755.4_T2T-CHM13v2.0/GCA_009914755.4_T2T-CHM13v2.0_genomic.fna.gz" \
        "$DIR/host/T2T-CHM13v2.0.fna.gz"
    ;;
*)
    echo "unknown target: $WHAT" >&2; exit 1 ;;
esac

if [[ -f $DIR/MANIFEST.sha256 ]]; then
    echo "verifying against $DIR/MANIFEST.sha256"
    (cd "$DIR" && sha256sum -c MANIFEST.sha256 --ignore-missing)
fi
echo "done: $WHAT -> $DIR"
