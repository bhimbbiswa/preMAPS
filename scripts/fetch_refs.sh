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
PANEL_REPO="${PREMAPS_PANEL_REPO:-bhimbbiswa/preMAPS}"
PANEL_TAG="${PREMAPS_PANEL_TAG:-panel-v1.0}"
PANEL_URL="${PREMAPS_PANEL_URL:-https://github.com/bhimbbiswa/preMAPS/releases/download/panel-v1.0/mito_lean.fa.gz}"
PANEL_MAP_URL="${PREMAPS_PANEL_MAP_URL:-https://github.com/bhimbbiswa/preMAPS/releases/download/panel-v1.0/acc2genus.tsv}"

get() {  # get <url> <outfile>
    curl -fsSL -A "$UA" --retry 8 --retry-connrefused --retry-delay 15 \
         --max-time 3600 -o "$2" "$1"
}

case $WHAT in
panel)
    mkdir -p "$DIR/panel"
    echo "fetching mitogenome panel (8.6 MB)..."
    # While the repository is private, release assets are not publicly downloadable
    # and curl gets a 404. gh uses the authenticated token, so prefer it; plain curl
    # is the fallback and is what works once the repository is public.
    if command -v gh >/dev/null && gh auth status >/dev/null 2>&1; then
        gh release download "$PANEL_TAG" --repo "$PANEL_REPO" \
           --pattern 'mito_lean.fa.gz' --pattern 'acc2genus.tsv' \
           --dir "$DIR/panel" --clobber
    else
        get "$PANEL_URL"     "$DIR/panel/mito_lean.fa.gz"
        get "$PANEL_MAP_URL" "$DIR/panel/acc2genus.tsv"
    fi
    gunzip -f "$DIR/panel/mito_lean.fa.gz"
    if command -v minimap2 >/dev/null; then
        echo "building minimap2 index (not distributed: an .mmi is tied to the"
        echo "minimap2 version that wrote it)"
        minimap2 -x sr -d "$DIR/panel/mito_lean.sr.mmi" "$DIR/panel/mito_lean.fa"
    else
        echo "minimap2 not on PATH; build the index yourself:" >&2
        echo "  minimap2 -x sr -d $DIR/panel/mito_lean.sr.mmi $DIR/panel/mito_lean.fa" >&2
        exit 1
    fi
    echo "panel ready: $(grep -c '^>' "$DIR/panel/mito_lean.fa") sequences"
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
