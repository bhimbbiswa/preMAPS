# The mitogenome panel

## Composition of the full RefSeq mitochondrion release (18,221 sequences)

| clade | sequences | Mbp | kept in lean panel |
|---|---|---|---|
| Actinopterygii (bony fish) | 3,946 | — | no |
| Insecta | 4,937 | — | no |
| Mammalia | 1,632 | 27.1 | **yes** |
| Aves | 1,105 | 18.9 | 4 poultry species only |
| Fungi | 866 | 55.0 | no |
| Viridiplantae | 685 | 257.8 | no — see below |
| Nematoda | 215 | 3.1 | yes |
| Platyhelminthes | 190 | 2.8 | yes |
| Apicomplexa | 54 | 0.3 | yes |

Plants are only 685 sequences but **70.6% of the bytes**, averaging 376 kb each.

## Why dropping taxa is safe

At >=95% identity over >=120 aligned bases, cross-phylum mitochondrial identity is far
below threshold, so a read whose true source was dropped does not get reassigned to a
retained taxon — it simply fails to map. The danger would be dropping a close relative
of a retained taxon, which the lean panel does not do: all Mammalia are retained.

## Why plants were dropped rather than trimmed

Plant mitochondrial coding regions are highly conserved across land plants, so hits
scatter across pine, moss, hornwort and *Pulsatilla* regardless of the true source.
Plant mito therefore flags "plant material present" but **cannot resolve diet to
species**. Diet identification needs chloroplast markers (rbcL / matK) and belongs in a
separate optional panel, not in the host screen.

## Validation

| test | broad panel (18,221 seqs, 1.5 GB) | lean panel (2,096 seqs, 87 MB) |
|---|---|---|
| 1,800 spiked reads at 2% divergence | 1,794 to correct genus | **1,794** |
| *Microtus arvalis* / *Myodes glareolus* | 200 / 200 | 199 / 199 |
| *Apodemus* (2 species) | 397 | 399 |
| 100k real reads, no spike (specificity) | 0 | 0 |
| 32 informative real samples (human + host counts) | reference | **32/32 identical** |

The spiked species deliberately include *Apodemus agrarius*, *Microtus arvalis* and
*Myodes glareolus*, i.e. the animals most likely to be mis-trapped alongside wild mice.


## Species-level content

The panel resolves to **species**, and the reports name the species alongside the genus.

| | count |
|---|---|
| sequences | 2,096 |
| genera | 896 |
| **species** | **2,007** |
| species represented by more than one mitogenome | 56 |

Coverage of the genera that matter most for rodent work:

| genus | species | genomes |
|---|---|---|
| *Rattus* | 19 | 19 |
| *Crocidura* (white-toothed shrews) | 19 | 19 |
| *Microtus* (voles) | 14 | 16 |
| *Mus* | 13 | 17 |
| *Peromyscus* (deer mice) | 11 | 11 |
| *Sorex* (red-toothed shrews) | 11 | 11 |
| *Apodemus* (field mice) | 8 | 8 |
| *Myodes* | 5 | 5 |
| *Homo* | 3 | 4 |

The four *Mus musculus* subspecies (*domesticus*, *musculus*, *castaneus*,
*molossinus*) are all present, as is an unspecified *M. musculus* reference.

## How far down the panel resolves

Measured on simulated 150 bp reads at the default thresholds (≥95% identity over ≥120
CIGAR-derived aligned bases), 300 reads per taxon, ~1.3% simulated error:

| level | taxa compared | reads to the correct taxon |
|---|---|---|
| **Species** | *M. musculus* / *M. spretus* / *M. caroli* | 98.0% / 96.7% / 99.0% |
| **Subspecies** | *M. m. domesticus* / *musculus* / *castaneus* | 41% / 63% / 91% |

Species assignment is reliable. **Subspecies assignment is not**, and no rank below
species is reported. Subspecies differ by only ~1–2%, which a 0.95 identity threshold
cannot separate: most *M. m. domesticus* reads landed on the unspecified *M. musculus*
reference rather than on the *domesticus* one.

Two limits apply to every species call:

- **A species can only be named if it is in the panel.** Reads from a species that is
  absent map to the nearest relative present, which produces a confident-looking call
  for the wrong species. Check the runner-up species and the margin before trusting a
  call for anything unusual.
- **Mitochondria are maternally inherited.** For a laboratory strain the call describes
  the maternal lineage, not the nuclear background. Classical inbred strains carry
  *M. m. domesticus* mitochondria regardless of the rest of their genome.

Cross-mapping between very close relatives is expected and visible in the output. A real
human-contaminated sample gives
`Homo sapiens=118; Homo sp.=7; Homo heidelbergensis=4` — the archaic-human references
pick up a few modern human reads. This is why `all_species` is reported in full rather
than only the top hit.
