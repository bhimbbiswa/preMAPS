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
