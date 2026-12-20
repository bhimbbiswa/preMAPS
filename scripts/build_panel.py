#!/usr/bin/env python3
"""Build preMAPS's mitogenome panel from RefSeq + NCBI taxonomy.

Produces the LEAN panel: all Mammalia, Nematoda, Platyhelminthes and Apicomplexa,
plus a few poultry species, plus any extra accessions given with --extra-fasta.

Why lean and not the full RefSeq mitochondrion release (18,221 sequences):
  - Fish (3,946) and insects (4,937) are 49% of the sequences and cannot be a
    mouse-study host or contaminant.
  - Plants are 70.6% of the BYTES (685 sequences averaging 376 kb). They were
    also misleading: plant mitochondrial coding regions are so conserved across
    land plants that a wheat read maps to pine at >95% identity, so plant mito
    cannot resolve diet to species. Diet belongs in a separate chloroplast panel.
  - Dropping distant taxa cannot create false positives at >=95% identity over
    >=120 aligned bases, because cross-phylum mitochondrial identity is far below
    that. Verified: the lean panel reproduced the 18,221-sequence panel exactly
    on 1,800 spiked reads and on 32 informative real samples.

Result: 2,096 sequences, 33 MB FASTA, 87 MB minimap2 index (vs 1.5 GB).

Usage:
  python3 -I build_panel.py --refseq mitochondrion.1.1.genomic.fna.gz \
      --taxdump taxdump/ --outdir resources/panel [--extra-fasta extra.fa]
"""
from __future__ import annotations

import argparse
import gzip
import os
import sys

# Mammalia, Nematoda, Platyhelminthes, Apicomplexa
KEEP_TAXA = {40674, 6231, 6157, 5794}
# poultry, as realistic feed-derived animal protein
KEEP_SPECIES = {
    "Gallus gallus", "Anas platyrhynchos", "Meleagris gallopavo", "Coturnix japonica",
}


def load_taxonomy(taxdump: str):
    name2tax: dict[str, int] = {}
    with open(os.path.join(taxdump, "names.dmp"), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = [x.strip() for x in line.split("|")]
            if len(f) > 3 and f[3] == "scientific name":
                name2tax[f[1]] = int(f[0])
    parent: dict[int, int] = {}
    with open(os.path.join(taxdump, "nodes.dmp"), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = [x.strip() for x in line.split("|")]
            if len(f) > 1:
                parent[int(f[0])] = int(f[1])
    return name2tax, parent


def in_keep(taxid: int, parent: dict[int, int]) -> bool:
    seen: set[int] = set()
    t = taxid
    while t and t not in seen:
        seen.add(t)
        if t in KEEP_TAXA:
            return True
        t = parent.get(t)
        if t == 1:
            return False
    return False


def iter_fasta(path: str):
    op = gzip.open if path.endswith(".gz") else open
    header, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if header:
                    yield header, seq
                header, seq = line, []
            else:
                seq.append(line)
    if header:
        yield header, seq


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--refseq", required=True, help="mitochondrion.N.1.genomic.fna.gz")
    p.add_argument("--taxdump", required=True, help="dir with names.dmp and nodes.dmp")
    p.add_argument("--outdir", required=True)
    p.add_argument("--extra-fasta", action="append", default=[],
                   help="extra mitogenomes to force in (e.g. Apodemus flavicollis "
                        "MN122902.1, which RefSeq lacks but which is a real exclusion "
                        "species in mouse trapping studies)")
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    name2tax, parent = load_taxonomy(args.taxdump)

    fa_path = os.path.join(args.outdir, "mito_lean.fa")
    map_path = os.path.join(args.outdir, "acc2genus.tsv")
    kept = dropped = unresolved = 0

    with open(fa_path, "w") as fa, open(map_path, "w") as mp:
        def emit(header: str, seq: list[str]) -> bool:
            nonlocal kept, dropped, unresolved
            parts = header[1:].split()
            acc = parts[0]
            organism = " ".join(parts[1:3]) if len(parts) >= 3 else (parts[1] if len(parts) > 1 else "")
            genus = organism.split()[0] if organism else "unknown"
            taxid = name2tax.get(organism) or name2tax.get(genus)
            if taxid is None:
                unresolved += 1
                return False
            if not (in_keep(taxid, parent) or organism in KEEP_SPECIES):
                dropped += 1
                return False
            fa.write(header)
            fa.writelines(seq)
            mp.write(f"{acc}\t{genus}\t{organism}\n")
            kept += 1
            return True

        for header, seq in iter_fasta(args.refseq):
            emit(header, seq)
        for extra in args.extra_fasta:
            for header, seq in iter_fasta(extra):
                acc = header[1:].split()[0]
                parts = header[1:].split()
                organism = " ".join(parts[1:3]) if len(parts) >= 3 else ""
                genus = organism.split()[0] if organism else "unknown"
                fa.write(header)
                fa.writelines(seq)
                mp.write(f"{acc}\t{genus}\t{organism}\n")
                kept += 1

    print(f"kept {kept}, dropped {dropped}, unresolved {unresolved}", file=sys.stderr)
    print(f"-> {fa_path}\n-> {map_path}", file=sys.stderr)
    print("Now build the index:\n  minimap2 -x sr -d "
          f"{os.path.join(args.outdir, 'mito_lean.sr.mmi')} {fa_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
