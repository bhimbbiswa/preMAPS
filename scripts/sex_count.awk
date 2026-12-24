# preMAPS module 5 - sex determination: the in-stream counter.
#
# Reads the SAM stream of HOST alignments and writes per-chromosome read counts to OUT.
# It is a pass-through filter: with PASSTHRU=1 every input line is reprinted unchanged, so
# whatever consumes it downstream (the host CRAM writer) sees exactly the stream it saw
# before this counter existed.
#
# WHY IT IS A STREAM COUNTER AND NOT A PASS OVER A CRAM. For a human host no CRAM exists -
# invariant I9 - so there is nothing to count afterwards. Counting here is the only way to
# report the sex of a human sample without ever writing a human read to disk. For a mouse
# host it also saves a second pass over the alignments.
#
# WHAT IS COUNTED. Records with MAPQ >= MINQ whose RNAME is one of the configured contigs.
# Secondary and supplementary records are already gone upstream (samtools view -F 2304) and
# unmapped records carry RNAME "*", so no bit test is needed here and this file is plain
# POSIX awk.
#
# WHY MAPQ AND NOT COORDINATE MASKING. Y repeats shared with the autosomes map ambiguously,
# get MAPQ 0 and are excluded by the MAPQ filter alone, with no coordinate file to keep in
# step with the reference.
#
# IT DOES NOT, HOWEVER, REMOVE THE MOUSE PAR - measured, not assumed. On GRCm39 the distal
# megabase of chrY (90.0-91.46 Mb) carries equal signal in both sexes (male/female = 1.03),
# so those reads are reaching MAPQ >= 30 rather than being discarded as ambiguous; the chrY
# PAR is effectively uniquely mappable there. It supplies 5.00% of a male's chrY reads and
# 18.21% of a female's, and that asymmetry is part of why the male and female y_ratio ranges
# overlap at all. On chrX the same PAR is only 0.30% / 0.18%, because chrX has far more
# uniquely mappable sequence to measure it against.
#
# It is deliberately NOT excluded. Under the two-statistic rule the x_ratio gate already
# screens out the samples the PAR hurts, and excluding it changes held-out performance by
# +0.4 pp of coverage and -0.06 pp of agreement - i.e. not at all. See docs/SEX.md.
#
# Inputs (all -v):
#   Y, X, A  comma-separated contig names for chrY, chrX and the autosomes
#   MINQ     minimum MAPQ
#   OUT      file to write the counts to
#   PASSTHRU 1 to reprint the stream, 0 to consume it
#
# Lengths are taken from the stream's own @SQ header, not from a config file or a .fai, so
# they can never disagree with the reference the reads were actually mapped to.

BEGIN {
    FS = "\t"; OFS = "\t"
    nY = split(Y, yy, ","); for (i = 1; i <= nY; i++) if (yy[i] != "") { want[yy[i]] = "y"; need[yy[i]] = 1 }
    nX = split(X, xx, ","); for (i = 1; i <= nX; i++) if (xx[i] != "") { want[xx[i]] = "x"; need[xx[i]] = 1 }
    nA = split(A, aa, ","); for (i = 1; i <= nA; i++) if (aa[i] != "") { want[aa[i]] = "a"; need[aa[i]] = 1 }
    if (MINQ == "") MINQ = 30
}

/^@/ {
    if ($1 == "@SQ") {
        sn = ""; ln = 0
        for (i = 2; i <= NF; i++) {
            if (substr($i, 1, 3) == "SN:") sn = substr($i, 4)
            else if (substr($i, 1, 3) == "LN:") ln = substr($i, 4) + 0
        }
        if (sn in want) { seen[sn] = 1; len[want[sn]] += ln }
    }
    if (PASSTHRU == 1) print
    next
}

{
    if ($5 + 0 >= MINQ && ($3 in want)) n[want[$3]]++
    if (PASSTHRU == 1) print
}

END {
    # A contig named in the config but absent from the reference would otherwise be counted as
    # zero, and a zero on chrY calls every sample female. Name the missing contigs instead; the
    # caller refuses to emit a call when this field is non-empty.
    miss = ""; nmiss = 0
    for (c in need) if (!(c in seen)) { miss = (miss == "" ? c : miss "," c); nmiss++ }
    # BOTH a count and the names. read_stats.parse_host_split turns any non-integer value
    # into None, so the names alone would be invisible to the caller; the count is what the
    # call is withheld on, and the names are what tells you which contig to fix.
    printf "sex_contigs_missing_n\t%d\n", nmiss  > OUT
    printf "sex_min_mapq\t%d\n",     MINQ        > OUT
    printf "sex_y_reads\t%d\n",      n["y"] + 0  > OUT
    printf "sex_x_reads\t%d\n",      n["x"] + 0  > OUT
    printf "sex_a_reads\t%d\n",      n["a"] + 0  > OUT
    printf "sex_y_bp\t%d\n",         len["y"] + 0 > OUT
    printf "sex_x_bp\t%d\n",         len["x"] + 0 > OUT
    printf "sex_a_bp\t%d\n",         len["a"] + 0 > OUT
    printf "sex_contigs_missing\t%s\n", miss     > OUT
    close(OUT)
}
