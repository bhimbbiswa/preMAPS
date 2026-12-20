# Module 4 — "two samples from one individual"

Not implemented in v0.1, deliberately. The feature as usually stated is partly
impossible, and a tool that answers it anyway will be confidently wrong.

## The hard limit

Two C57BL/6 mice are genetically identical. Genotype concordance between two samples
of the same inbred strain is indistinguishable from two samples of the same animal.
So "same individual" is **not answerable from sequence** for inbred or F1 backgrounds.

That is not a corner case for mouse gut work:

| background | same-individual callable? |
|---|---|
| inbred (C57BL/6J, BALB/c, …) | **no** — genetically identical |
| F1 of two inbred strains (e.g. B6D2F1) | **no** — uniform within the cross |
| outbred stock (CD-1, Swiss) | yes |
| wild / wild-derived | yes |

Mitochondrial haplotype does not rescue it: littermates share maternal mito exactly,
so chrM gives maternal lineage, never individual identity. It is useful only as a cheap
pre-filter to rule pairs *out*.

## What the module must therefore do

Two tests behind one gate on `host_background`:

- **Same individual** (emitted only for `outbred` / `wild`): genotype concordance over
  a common-SNP panel from the Mouse Genomes Project. Host coverage from gut metagenomes
  is roughly 1x, so this needs an allele-fraction method in the NGSCheckMate / somalier
  style, not hard genotype calls.
- **Technical duplicate** (emitted for any background): the same library sequenced
  twice, detected by read-sequence fingerprinting or a sketch of the raw reads. A
  different question, but it catches the pseudoreplication people usually mean.

For `inbred` and `f1`, the module must report `not_callable` for same-individual and
fall back to the duplicate test. It must never silently downgrade to "no evidence of
same individual", which reads as a negative result rather than an unanswerable question.

## Input

preMAPS already keeps host reads as CRAM, so the input for both tests exists without
re-running anything. Keep the CRAMs if you expect to need this later; host reads
discarded at QC time cannot be recovered.
