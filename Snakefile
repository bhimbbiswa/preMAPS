# =============================================================================
# preMAPS - pre-assembly metagenome QC, host removal and provenance screening
#   - Snakemake >= 9.0
#   - bwa-mem2 for host removal (identical alignments to bwa mem, ~2-3x faster,
#     so output stays comparable with references filtered using bwa mem)
#   - minimap2 -x sr for the mitogenome screen
#   - All logic in native rules; shared conventions with MycoMAPS_v2
#
# INVARIANTS (see docs/INVARIANTS.md; each has a test in test/)
#   I1. Identity is computed over CIGAR-derived aligned length, never len(SEQ).
#   I2. min_identity is platform-dependent; there is no global default.
#   I3. Host removal keeps a read as microbial unless it is a confident host
#       alignment ("weak-alignment rescue"), so bacterial reads are not lost.
#   I4. Module 3 detects non-host EUKARYOTES via mitochondria. It does not
#       detect bacterial cross-contamination.
#   I5. Module 4 refuses to report "same individual" for inbred backgrounds.
#   I9. Host reads are NEVER written out for a human host. preMAPS runs on human
#       samples; host reads from a human sample are identifiable human genomic
#       data, so they are counted and discarded, never saved to disk.
# =============================================================================

from pathlib import Path
import os
import sys

import pandas as pd

configfile: "config.yml"


validate_ok = True
try:
    from snakemake.utils import validate
    validate(config, "schemas/config.schema.yml")
except Exception as e:                                        # pragma: no cover
    print(f"[preMAPS] config schema validation skipped/failed: {e}")
    validate_ok = False

OUT = Path(config["outdir"])
REF = config["references"]
PANEL = config["panel"]
THRESH = config["identity_by_platform"]

# INVARIANT I9. Host reads leave the machine only for a NON-HUMAN host.
#
# preMAPS screens human samples, so by default the reads that align to the host are
# identifiable human genomic data. They are counted (host_reads / weak_kept in the
# per-sample stats) and then discarded; no CRAM is produced and nothing host-derived
# is written to disk.
#
# FAIL-SAFE BY CONSTRUCTION: the test is "is this explicitly a non-human host?", not
# "is this human?". Anything unset, misspelled or unrecognised therefore discards the
# host reads. Getting the config wrong can only ever lose a host CRAM you wanted; it
# can never leak one you did not.
#
# The decision lives in scripts/host_policy.py so that this and
# test/test_invariants.py exercise the same function - a test that re-stated the rule
# could pass while the pipeline did something else.
sys.path.insert(0, os.path.join(workflow.basedir, "scripts"))
from host_policy import keep_host_reads                       # noqa: E402
# Imported at parse time, not inside rule qc_summary's run block, so a missing or broken
# scripts/read_stats.py fails the workflow immediately instead of after every sample has run.
from read_stats import COLUMNS as QC_COLUMNS                  # noqa: E402
from read_stats import summarise as qc_row                    # noqa: E402
from read_stats import parse_host_split                       # noqa: E402
from sex_call import COLUMNS as SEX_COLUMNS                    # noqa: E402
from sex_call import row as sex_row                            # noqa: E402

HOST_SPECIES = config.get("host", {}).get("species", "human")
KEEP_HOST_READS = keep_host_reads(HOST_SPECIES)
print(f"[preMAPS] I9: host.species={HOST_SPECIES!r} -> host reads "
      f"{'KEPT as CRAM' if KEEP_HOST_READS else 'COUNTED AND DISCARDED (no CRAM)'}")

# MODULE 5, sex determination. The contig set is resolved HERE, at parse time, so a
# reference label that does not exist stops the workflow before any sample runs rather than
# after. A contig that is named here but absent from the reference itself cannot be caught
# at parse time - the FASTA is not read - so scripts/sex_count.awk catches that from the SAM
# header and the call is withheld. Both failure modes are loud, because the quiet version of
# this bug is a zero chrY count, which calls every sample female.
SEX_CFG = config.get("sex", {}) or {}
SEX_ENABLED = bool(SEX_CFG.get("enabled", False))
SEX_CONTIGS = {"y": [], "x": [], "autosomes": []}
SEX_CALIBRATED = False
if SEX_ENABLED:
    _ref = SEX_CFG.get("reference")
    _sets = SEX_CFG.get("contigs", {}) or {}
    if _ref not in _sets:
        raise WorkflowError(
            f"sex.reference={_ref!r} has no entry under sex.contigs "
            f"(available: {sorted(_sets)}). Add the chrY/chrX/autosome names for the "
            f"reference in references.host_fasta, or set sex.enabled: false.")
    _c = _sets[_ref]
    for _k in ("y", "x", "autosomes"):
        if not _c.get(_k):
            raise WorkflowError(f"sex.contigs.{_ref}.{_k} is empty")
        SEX_CONTIGS[_k] = [str(v) for v in _c[_k]]
    SEX_CALIBRATED = bool(_c.get("calibrated", False))
    print(f"[preMAPS] module 5: sex counting ON against {_ref} "
          f"(MAPQ>={SEX_CFG.get('min_mapq', 30)}); thresholds "
          f"{'CALIBRATED on this reference' if SEX_CALIBRATED else 'NOT calibrated here - counts only, no call'}")
    # A coherence warning, not an error: the contig set has to match the reference the reads
    # are mapped to, and host.species is the only other place the host is named. They can
    # legitimately disagree - a combined mouse+human reference is one host_fasta with both
    # contig sets in it - so this warns and runs rather than refusing.
    if KEEP_HOST_READS and _ref == "chm13v2":
        print("[preMAPS] WARNING: sex.reference is the human set but host.species is "
              "non-human. Check that it matches references.host_fasta.")
    elif not KEEP_HOST_READS and _ref != "chm13v2":
        print(f"[preMAPS] WARNING: host.species={HOST_SPECIES!r} (human) but "
              f"sex.reference={_ref!r} is not the human contig set. If the reads are mapped "
              f"to a human reference these contigs will be absent and no sex will be called.")

samples = pd.read_csv(config["samples"], sep="\t", dtype=str).set_index("sample", drop=False)
samples = samples.fillna("")

SUPPORTED_PLATFORMS = {"illumina"}
UNIMPLEMENTED_PLATFORMS = {"ont_r9", "ont_r10", "pacbio_hifi"}


def _check_samples():
    bad = []
    for s, row in samples.iterrows():
        p = row.get("platform", "")
        if p in UNIMPLEMENTED_PLATFORMS:
            bad.append(
                f"  {s}: platform '{p}' is declared but NOT IMPLEMENTED in v0.1.\n"
                f"      Long reads need platform-specific identity thresholds "
                f"(I2) and a fraction-of-read-aligned host rule (I3); running them "
                f"with short-read defaults silently returns zero contamination."
            )
        elif p not in SUPPORTED_PLATFORMS:
            bad.append(f"  {s}: unknown platform '{p}'")
        if p and p not in THRESH:
            bad.append(f"  {s}: no identity_by_platform entry for '{p}' (I2)")
    if bad:
        raise WorkflowError("preMAPS sample sheet problems:\n" + "\n".join(bad))


_check_samples()
SAMPLES = list(samples.index)

# Entry point. "raw" runs the whole thing: trim -> host removal -> screen.
# "clean" starts from already host-removed reads, for datasets whose raw FASTQs are
# gone or where host removal was done by an upstream pipeline. In "clean" mode modules 1-2 are skipped and the
# QC report records that, so a run is never silently credited with QC it did not do.
START = config.get("start_from", "raw")
if START not in {"raw", "clean"}:
    raise WorkflowError("config start_from must be 'raw' or 'clean'")


def min_identity(wildcards):
    return THRESH[samples.loc[wildcards.sample, "platform"]]


def screen_input(wildcards):
    """Reads fed to the mitogenome screen."""
    if START == "clean":
        return samples.loc[wildcards.sample, "fastq_1"]
    return str(OUT / "clean" / f"{wildcards.sample}_clean_1.fastq.gz")


def r1(wildcards):
    return samples.loc[wildcards.sample, "fastq_1"]


def r2(wildcards):
    return samples.loc[wildcards.sample, "fastq_2"]


def expected_host(sample):
    """Declared host genus: per-sample column if given, else the config default."""
    v = samples.loc[sample].get("expected_host", "")
    return v if v else config["flags"]["host_genus"]


# ---------------------------------------------------------------------------
def final_targets():
    t = [OUT / "report" / "mito_screen.tsv", OUT / "report" / "flags.tsv",
         OUT / "report" / "host_check.tsv"]
    if START == "raw":
        t.append(OUT / "report" / "qc_summary.tsv")
    return t


rule all:
    input:
        final_targets(),


# --- module 1: raw FASTQ QC -------------------------------------------------
rule trim:
    """trim_galore, matching the settings used to build the reference catalogue."""
    input:
        r1=r1,
        r2=r2,
    output:
        r1=temp(OUT / "trim" / "{sample}_val_1.fq.gz"),
        r2=temp(OUT / "trim" / "{sample}_val_2.fq.gz"),
        report=OUT / "trim" / "{sample}_trimming_report.txt",
    params:
        extra=config["trim"]["extra"],
        d=lambda w: str(OUT / "trim"),
    threads: config["threads"]["trim"]
    conda:
        "envs/premaps.yml"
    log:
        OUT / "logs" / "trim" / "{sample}.log",
    shell:
        r"""
        trim_galore --paired {params.extra} -j {threads} \
            -o {params.d} --basename {wildcards.sample} \
            {input.r1} {input.r2} > {log} 2>&1
        # BOTH mates' reports are kept, not just R1's. qc_summary sums the raw read and base
        # totals across mates, and Trim Galore reports its paired length filter ("sequence pairs
        # removed") only in the second mate's report - with R1 alone those pairs are invisible.
        : > {output.report}
        for m in {input.r1} {input.r2}; do
            f={params.d}/$(basename $m)_trimming_report.txt
            if [ -s "$f" ]; then
                echo "### $(basename $m)" >> {output.report}
                cat "$f" >> {output.report}
            fi
        done
        """


# --- module 2: host removal -------------------------------------------------
rule host_split:
    """
    One bwa-mem2 pass -> microbial FASTQ, plus a host CRAM for a NON-HUMAN host only.

    I3, the weak-alignment rescue: a read is host only if it is a CONFIDENT host
    alignment, i.e. (matched >= 60 bp or matched >= 0.8*len) AND NM/aligned <= 0.05.
    Anything weaker is forced back to unmapped and KEPT as microbial, because a
    bacterial read sharing a short stretch with the host would otherwise be lost.
    PhiX (NC_001422.1) is discarded outright: it is neither host nor microbiome.

    I9: with a human host NO CRAM output is declared at all, so there is no path by which
    human reads reach the disk. The host_reads / weak_kept counts in {output.stats} are
    unaffected - they are computed downstream of the split, so the QC numbers are identical
    either way.

    MODULE 5, sex determination. The host stream also feeds scripts/sex_count.awk, which
    counts MAPQ>=30 reads on chrY, chrX and the autosomes as they go past and appends the
    counts to {output.stats}. It is a SEPARATE consumer from the I3 classification awk above,
    which is untouched. Counting in stream is what makes the module work on a human host at
    all: there is no CRAM to count afterwards, so the reads are counted on the way to being
    discarded. With the counter enabled the host fifo is therefore always built; what the
    host species decides is only the SINK the counter feeds - the CRAM writer for a non-human
    host, /dev/null for a human one.
    """
    input:
        r1=rules.trim.output.r1,
        r2=rules.trim.output.r2,
    output:
        clean1=OUT / "clean" / "{sample}_clean_1.fastq.gz",
        clean2=OUT / "clean" / "{sample}_clean_2.fastq.gz",
        stats=OUT / "host" / "{sample}.host_split.tsv",
        # I9: declared only for a non-human host. Snakemake cannot produce, and the
        # shell below cannot reference, an output that does not exist.
        **({"cram": OUT / "host" / "{sample}.cram"} if KEEP_HOST_READS else {}),
    params:
        idx=REF["host_bwa_index"],
        fa=REF["host_fasta"],
        phix=config["phix_contig"],
        min_match=config["host"]["min_match_bp"],
        min_frac=config["host"]["min_match_frac"],
        max_div=config["host"]["max_divergence"],
        keep_host=int(KEEP_HOST_READS),
        cram=lambda w: str(OUT / "host" / f"{w.sample}.cram") if KEEP_HOST_READS else "",
        tmp=lambda w: str(OUT / "tmp" / w.sample),
        sex=int(SEX_ENABLED),
        sex_awk=os.path.join(workflow.basedir, "scripts", "sex_count.awk"),
        sex_y=",".join(SEX_CONTIGS["y"]),
        sex_x=",".join(SEX_CONTIGS["x"]),
        sex_a=",".join(SEX_CONTIGS["autosomes"]),
        sex_mapq=SEX_CFG.get("min_mapq", 30),
    threads: config["threads"]["host"]
    conda:
        "envs/premaps.yml"
    log:
        OUT / "logs" / "host" / "{sample}.log",
    shell:
        r"""
        mkdir -p {params.tmp} $(dirname {output.stats}) $(dirname {output.clean1})
        # The sink for the host stream. keep_host=1 (non-human) writes the CRAM, exactly as
        # before. keep_host=0 (human, or any unrecognised host) discards it: nothing
        # host-derived is written to disk and then removed, because nothing is written.
        # With keep_host=0 the CRAM branch renders with an EMPTY -o and is deliberately left
        # that way: it is unreachable, and a malformed command that fails loudly is safer
        # here than a well-formed one that would quietly write host reads somewhere.
        host_sink() {{
            if [ {params.keep_host} -eq 1 ]; then
                awk -F'\t' 'BEGIN{{OFS="\t"}} /^@/ || (!and($2,4) && $3!="{params.phix}")' \
                  | samtools sort -@ 4 -m 2G -T {params.tmp}/hostsort -O cram \
                      --reference {params.fa} -o {params.cram} - 2>> {log}
            else
                cat > /dev/null
            fi
        }}
        # I9 + module 5. With the sex counter on, the fifo exists for every host, because the
        # counter reads it; PASSTHRU is keep_host, so for a human host the counter consumes
        # the stream and emits nothing - no sink, no CRAM, no host read on disk. With the
        # counter off this is the original behaviour: a fifo only when a CRAM is wanted.
        fifo={params.tmp}/host.fifo; rm -f $fifo; mkfifo $fifo
        if [ {params.sex} -eq 1 ]; then
            awk -v Y={params.sex_y} -v X={params.sex_x} -v A={params.sex_a} \
                -v MINQ={params.sex_mapq} -v OUT={params.tmp}/sex.tsv \
                -v PASSTHRU={params.keep_host} -f {params.sex_awk} $fifo \
              | host_sink &
            hostpid=$!
        elif [ {params.keep_host} -eq 1 ]; then
            host_sink < $fifo &
            hostpid=$!
        else
            rm -f $fifo; fifo=/dev/null; hostpid=
        fi
        bwa-mem2 mem -M -K 100000000 -t {threads} {params.idx} {input.r1} {input.r2} 2>> {log} \
          | samtools view -h -F 2304 - \
          | tee $fifo \
          | awk -F'\t' -v MM={params.min_match} -v MF={params.min_frac} -v MD={params.max_div} \
              'BEGIN{{OFS="\t"}}
               /^@/ {{ print; next }}
               !and($2,4) {{
                   nm=0; for(i=12;i<=NF;i++) if($i ~ /^NM:i:/) nm=substr($i,6)
                   m=0; ai=0; c=$6
                   while (match(c, /[0-9]+[MI]/)) {{
                       x=substr(c, RSTART, RLENGTH)
                       if (x ~ /M$/) m += x+0
                       ai += x+0
                       c = substr(c, RSTART+RLENGTH)
                   }}
                   L=length($10)
                   if (!((m>=MM || m>=MF*L) && ai>0 && nm/ai<=MD)) {{ $2=or($2,4); weak++ }} else host++
               }}
               {{ print }}
               END {{ print "host_reads\t" host+0 "\nweak_kept\t" weak+0 > "/dev/stderr" }}' 2> {output.stats} \
          | samtools view -@ 4 -b -f 4 -o {params.tmp}/unmapped.bam -
        if [ -n "$hostpid" ]; then wait $hostpid; rm -f $fifo; fi
        # Module 5 counts, appended to the same key/value stats file. Appended AFTER the
        # pipeline above has closed {output.stats}, never concurrently with it.
        if [ -s {params.tmp}/sex.tsv ]; then cat {params.tmp}/sex.tsv >> {output.stats}; fi
        samtools sort -@ {threads} -n {params.tmp}/unmapped.bam -o {params.tmp}/unmapped_n.bam 2>> {log}
        samtools fastq -@ 4 -1 {params.tmp}/c1.fq -2 {params.tmp}/c2.fq -s /dev/null -0 /dev/null \
            -n {params.tmp}/unmapped_n.bam >> {log} 2>&1
        pigz -p 4 -c {params.tmp}/c1.fq > {output.clean1}
        pigz -p 4 -c {params.tmp}/c2.fq > {output.clean2}
        # Clean read and base counts, appended to the same stats file. Counted HERE, on the
        # uncompressed FASTQ this rule has just written, so there is no decompression cost and no
        # second pass. Estimating bases from a sampled mean read length instead overestimates by
        # up to 3.8% on poly-G libraries, because head reads are longer than the file average.
        awk 'NR%4==2 {{ n++; b += length($0) }}
             END {{ printf "clean_reads_1\t%d\nclean_bases_1\t%d\n", n+0, b+0 }}' \
            {params.tmp}/c1.fq >> {output.stats}
        awk 'NR%4==2 {{ n++; b += length($0) }}
             END {{ printf "clean_reads_2\t%d\nclean_bases_2\t%d\n", n+0, b+0 }}' \
            {params.tmp}/c2.fq >> {output.stats}
        if [ {params.keep_host} -eq 1 ]; then samtools index {params.cram} 2>> {log} || true; fi
        rm -rf {params.tmp}
        """


# --- module 3: non-host eukaryote screen ------------------------------------
rule mito_screen:
    """
    Screen a prefix of the CLEAN reads against the mitogenome panel.

    Clean reads, not raw, on purpose: host QC strips host mito but leaves the far
    more divergent non-host mito, which makes this the sensitive test. The
    trade-off is that host mito counts are near zero by construction, so a null
    result means "no non-host eukaryote detected", not "confirmed host".
    """
    input:
        r1=screen_input,
        panel=PANEL["index"],
        acc2genus=PANEL["acc2genus"],
    output:
        genus=OUT / "mito" / "{sample}.genus.tsv",
        species=OUT / "mito" / "{sample}.species.tsv",
        summary=OUT / "mito" / "{sample}.summary.tsv",
    params:
        reads=config["mito"]["reads"],
        min_aln=config["mito"]["min_aln"],
        min_reads=config["mito"]["min_reads"],
        ident=min_identity,
    threads: config["threads"]["mito"]
    conda:
        "envs/premaps.yml"
    log:
        OUT / "logs" / "mito" / "{sample}.log",
    shell:
        # Deliberately TWO stages with a temp file, not one `zcat | head | minimap2` pipe.
        # `head` closes the pipe, `zcat` dies of SIGPIPE, and Snakemake runs shell under
        # `set -euo pipefail`, so the whole rule fails even though the screen succeeded.
        # Worse, the reverse also happens: with pipefail off, a missing mapper yields
        # "0 hits", which is indistinguishable from a clean sample. Staging the read
        # subset gives every step an exit code that means what it says, and
        # --min-reads turns an empty screen into a loud failure rather than a clean bill.
        r"""
        mkdir -p $(dirname {output.genus})
        sub={output.genus}.reads.fq
        trap 'rm -f "$sub"' EXIT
        zcat {input.r1} 2>/dev/null | head -n $(( {params.reads} * 4 )) > "$sub" || true
        [[ -s $sub ]] || {{ echo "empty read subset for {wildcards.sample}" >> {log}; exit 1; }}
        minimap2 -t {threads} -x sr --secondary=no -a {input.panel} "$sub" 2>> {log} \
          | python3 -I {workflow.basedir}/scripts/classify_mito.py \
              --acc2genus {input.acc2genus} --sample {wildcards.sample} \
              --min-identity {params.ident} --min-aln {params.min_aln} \
              --min-reads {params.min_reads} \
              --out {output.genus} --out-species {output.species} \
              --summary {output.summary} 2>> {log}
        """


# --- host confirmation (raw mode only) --------------------------------------
rule host_confirm:
    """Confirm the sample really comes from the host species it is declared to be.

    This screens the RAW reads, not the clean ones. Host removal strips host
    mitochondria, so clean reads cannot carry positive evidence of the host: the
    mito_screen rule sees ~0 host hits by construction and a null result there means
    "no non-host eukaryote found", never "host confirmed".

    The two screens are therefore complementary and read opposite directions:
      raw reads   -> positive evidence FOR the declared host  (this rule)
      clean reads -> sensitive detection of anything else     (rule mito_screen)
    """
    input:
        r1=r1,
        panel=PANEL["index"],
        acc2genus=PANEL["acc2genus"],
    output:
        genus=OUT / "hostcheck" / "{sample}.genus.tsv",
        species=OUT / "hostcheck" / "{sample}.species.tsv",
        summary=OUT / "hostcheck" / "{sample}.summary.tsv",
    params:
        reads=config["host_check"]["reads"],
        min_aln=config["mito"]["min_aln"],
        min_reads=config["mito"]["min_reads"],
        ident=min_identity,
    threads: config["threads"]["mito"]
    conda:
        "envs/premaps.yml"
    log:
        OUT / "logs" / "hostcheck" / "{sample}.log",
    shell:
        r"""
        mkdir -p $(dirname {output.genus})
        sub={output.genus}.reads.fq
        trap 'rm -f "$sub"' EXIT
        zcat {input.r1} 2>/dev/null | head -n $(( {params.reads} * 4 )) > "$sub" || true
        [[ -s $sub ]] || {{ echo "empty read subset for {wildcards.sample}" >> {log}; exit 1; }}
        minimap2 -t {threads} -x sr --secondary=no -a {input.panel} "$sub" 2>> {log} \
          | python3 -I {workflow.basedir}/scripts/classify_mito.py \
              --acc2genus {input.acc2genus} --sample {wildcards.sample} \
              --min-identity {params.ident} --min-aln {params.min_aln} \
              --min-reads {params.min_reads} \
              --out {output.genus} --out-species {output.species} \
              --summary {output.summary} 2>> {log}
        """


if START == "clean":

  rule host_report_clean_mode:
    """In clean mode the host question cannot be answered, and the report says so.

    Writing the file with an explicit CANNOT_DETERMINE is deliberate: an absent
    host_check.tsv reads as "nothing to report", which is the wrong conclusion.
    """
    output:
        OUT / "report" / "host_check.tsv",
    run:
        pd.DataFrame([{
            "sample": s,
            "expected_host": expected_host(s),
            "expected_host_reads": "NA",
            "observed_top_genus": "NA",
            "observed_top_reads": "NA",
            "observed_top_species": "NA",
            "observed_top_species_reads": "NA",
            "next_species": "",
            "host_check": "CANNOT_DETERMINE(clean reads: host mitochondria "
                          "were removed by host filtering; re-run with "
                          "start_from: raw to confirm the host)",
        } for s in SAMPLES]).to_csv(output[0], sep="\t", index=False)


if START == "raw":

  rule host_report:
    """Declared host vs observed host, per sample."""
    input:
        expand(str(OUT / "hostcheck" / "{sample}.summary.tsv"), sample=SAMPLES),
    output:
        OUT / "report" / "host_check.tsv",
    params:
        min_hits=config["host_check"]["min_hits_to_confirm"],
    run:
        rows = []
        for s in SAMPLES:
            df = pd.read_csv(OUT / "hostcheck" / f"{s}.summary.tsv", sep="\t")
            r = df.iloc[0]
            genera = {}
            if isinstance(r["all_genera"], str) and r["all_genera"]:
                for kv in r["all_genera"].split(";"):
                    if "=" in kv:
                        k, v = kv.split("=")
                        genera[k] = int(v)
            want = expected_host(s)
            got = genera.get(want, 0)
            top = r["top_genus"]
            if got >= params.min_hits and top == want:
                verdict = "CONFIRMED"
            elif got >= params.min_hits:
                # declared host is present but is not the dominant mitochondrial signal
                verdict = f"AMBIGUOUS(top={top})"
            elif r["hits_total"] == 0:
                # no mitochondrial reads at all: too shallow, or already host-depleted
                verdict = "CANNOT_DETERMINE(no mitochondrial reads)"
            elif got == 0:
                verdict = f"MISMATCH(top={top})"
            else:
                verdict = (f"CANNOT_DETERMINE(only {got} {want} reads, "
                           f"need {params.min_hits})")
            rows.append({
                "sample": s,
                "expected_host": want,
                "expected_host_reads": got,
                "observed_top_genus": top,
                "observed_top_reads": r["top_hits"],
                # Species is reliable (96.7-99.0% of reads); subspecies is not
                # (41-91%), so nothing below species is reported.
                "observed_top_species": r["top_species"],
                "observed_top_species_reads": r["top_species_hits"],
                "next_species": r["second_species"] if isinstance(r["second_species"], str) else "",
                "host_check": verdict,
            })
        pd.DataFrame(rows).to_csv(output[0], sep="\t", index=False)


# --- module 4: same-individual / duplicate detection ------------------------
rule individual_id:
    """NOT IMPLEMENTED in v0.1. See docs/MODULE4.md.

    Same-individual calling is impossible from sequence for inbred backgrounds
    (two C57BL/6 mice are genetically identical), so this module must gate on
    strain background and fall back to technical-duplicate detection. Shipping it
    ungated would emit confident nonsense on inbred cohorts.

    I9: the host CRAM input is requested only for a non-human host, where it exists.
    Without this the rule would fail with "missing input files" on a human run, which
    hides the real reason (the module is not implemented) behind a path that was never
    supposed to be there. When module 4 lands it must get its genotypes from somewhere
    other than retained human host reads.
    """
    input:
        **({"cram": expand(str(OUT / "host" / "{sample}.cram"), sample=SAMPLES)}
           if KEEP_HOST_READS else {}),
    output:
        OUT / "report" / "individual_pairs.tsv",
    run:
        raise WorkflowError(
            "module 4 (same-individual detection) is not implemented in v0.1; "
            "see docs/MODULE4.md. Remove it from your target list."
        )


# --- reports ----------------------------------------------------------------
rule qc_summary:
    """Per-sample read accounting: raw -> trimmed -> host-split -> clean.

    Every figure here is MEASURED. The raw and post-trim totals come from Trim Galore's own
    report (free, no extra pass); the clean read and base counts are produced by rule host_split
    from the uncompressed FASTQ it writes. Nothing is inferred from a sampled read length.

    Reads and pairs are reported as separate columns on purpose. host_reads and weak_kept count
    SAM records, so for paired input they are reads, about twice the pair count - mixing the two
    in one ratio was the easiest mistake to make against the previous two-column version of this
    table, which gave host_reads with no denominator at all.

    A field the inputs do not contain is written EMPTY, never 0: 0 is a real measurement and
    conflating the two would silently understate a library.
    """
    input:
        stats=expand(str(OUT / "host" / "{sample}.host_split.tsv"), sample=SAMPLES),
        trim=expand(str(OUT / "trim" / "{sample}_trimming_report.txt"), sample=SAMPLES),
    output:
        OUT / "report" / "qc_summary.tsv",
    run:
        rows = []
        for s in SAMPLES:
            trim_text = (OUT / "trim" / f"{s}_trimming_report.txt").read_text()
            host_text = (OUT / "host" / f"{s}.host_split.tsv").read_text()
            r = qc_row(s, samples.loc[s, "platform"], trim_text, host_text)
            # Module 5 reads the same host_split.tsv - the counts were appended to it by
            # rule host_split - so no extra file and no extra pass over anything.
            if SEX_ENABLED:
                r.update(sex_row(parse_host_split(host_text),
                                 thresholds=SEX_CFG, calibrated=SEX_CALIBRATED))
            rows.append(r)
        cols = QC_COLUMNS + (SEX_COLUMNS if SEX_ENABLED else [])
        pd.DataFrame(rows, columns=cols).to_csv(
            output[0], sep="\t", index=False, na_rep="")


rule mito_report:
    input:
        expand(str(OUT / "mito" / "{sample}.summary.tsv"), sample=SAMPLES),
    output:
        OUT / "report" / "mito_screen.tsv",
    run:
        frames = [pd.read_csv(f, sep="\t") for f in input]
        pd.concat(frames, ignore_index=True).to_csv(output[0], sep="\t", index=False)


rule flags:
    """Turn per-sample genus counts into reviewable flags."""
    input:
        # qc_summary only exists in "raw" mode; flagging depends on the screen alone
        mito=rules.mito_report.output,
    output:
        OUT / "report" / "flags.tsv",
    params:
        host_genus=config["flags"]["host_genus"],
        min_hits=config["flags"]["min_hits_to_flag"],
        watch=config["flags"]["watch_genera"],
    run:
        mito = pd.read_csv(input.mito[0], sep="\t")
        out = []
        for _, r in mito.iterrows():
            genera = {}
            if isinstance(r["all_genera"], str) and r["all_genera"]:
                for kv in r["all_genera"].split(";"):
                    if "=" in kv:
                        k, v = kv.split("=")
                        genera[k] = int(v)
            foreign = {k: v for k, v in genera.items()
                       if k in params.watch and k != params.host_genus and v >= params.min_hits}
            sp = pd.read_csv(OUT / "mito" / f"{r['sample']}.species.tsv", sep="\t")
            foreign_sp = "; ".join(
                f"{row.species}={row.hits}" for row in sp.itertuples()
                if row.species.split()[0] in foreign)
            out.append({
                "sample": r["sample"],
                "reads_screened": r["reads_screened"],
                "host_genus_hits": genera.get(params.host_genus, 0),
                "foreign_species": foreign_sp,
                "foreign_eukaryote": ";".join(f"{k}={v}" for k, v in sorted(
                    foreign.items(), key=lambda x: -x[1])) or "",
                "flag": "FOREIGN_EUKARYOTE" if foreign else "ok",
            })
        pd.DataFrame(out).to_csv(output[0], sep="\t", index=False)
