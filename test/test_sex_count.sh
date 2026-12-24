#!/usr/bin/env bash
# Module 5 - the in-stream counter. Run: bash test/test_sex_count.sh
#
# test_invariants.py covers the call; this covers the part of module 5 that lives in the
# stream, where the risk is different: a counter that silently drops or alters records would
# corrupt the host CRAM, and a counter that silently counts an absent contig as zero would
# call every sample female.
#
# No reference data and no aligner: the input is a hand-written SAM.
set -uo pipefail
cd "$(dirname "$0")/.."
AWK=scripts/sex_count.awk
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fails=0
ck(){ if [ "$2" = "$3" ]; then echo "  ok   $1"; else echo "  FAIL $1: got '$2', want '$3'"; fails=$((fails+1)); fi; }

Y=NC_000087.8; X=NC_000086.8; A1=NC_000067.7; A2=NC_000068.8

{
  printf '@HD\tVN:1.6\tSO:unsorted\n'
  printf '@SQ\tSN:%s\tLN:91455967\n'   $Y
  printf '@SQ\tSN:%s\tLN:169476592\n'  $X
  printf '@SQ\tSN:%s\tLN:195154279\n'  $A1
  printf '@SQ\tSN:%s\tLN:181755017\n'  $A2
  printf '@SQ\tSN:NC_001422.1\tLN:5386\n'
  # counted: MAPQ >= 30 on a configured contig
  printf 'y1\t0\t%s\t100\t60\t150M\t*\t0\t0\tA\t*\n' $Y
  printf 'y2\t0\t%s\t200\t30\t150M\t*\t0\t0\tA\t*\n' $Y
  printf 'x1\t0\t%s\t100\t60\t150M\t*\t0\t0\tA\t*\n' $X
  printf 'a1\t0\t%s\t100\t60\t150M\t*\t0\t0\tA\t*\n' $A1
  printf 'a2\t0\t%s\t100\t45\t150M\t*\t0\t0\tA\t*\n' $A2
  # NOT counted: MAPQ below the cut. A pseudoautosomal read maps equally to X and Y and so
  # arrives with MAPQ 0 - this is the mechanism that replaces a PAR coordinate mask.
  printf 'par1\t0\t%s\t1000\t0\t150M\t*\t0\t0\tA\t*\n' $Y
  printf 'par2\t0\t%s\t1000\t0\t150M\t*\t0\t0\tA\t*\n' $X
  printf 'y_low\t0\t%s\t300\t29\t150M\t*\t0\t0\tA\t*\n' $Y
  # NOT counted: not a configured contig, and unmapped
  printf 'phix\t0\tNC_001422.1\t10\t60\t150M\t*\t0\t0\tA\t*\n'
  printf 'un\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*\n'
} > "$T/in.sam"

echo "counts at MAPQ>=30"
awk -v Y=$Y -v X=$X -v A=$A1,$A2 -v MINQ=30 -v OUT="$T/sex.tsv" -v PASSTHRU=1 \
    -f $AWK "$T/in.sam" > "$T/out.sam"
g(){ awk -F'\t' -v k="$1" '$1==k{print $2}' "$T/sex.tsv"; }
ck "chrY counted (MAPQ 60 and 30, not 29 and not 0)" "$(g sex_y_reads)" 2
ck "chrX counted, PAR MAPQ 0 excluded"               "$(g sex_x_reads)" 1
ck "autosomes counted across both contigs"           "$(g sex_a_reads)" 2
ck "lengths come from the stream's own @SQ header"   "$(g sex_y_bp)" 91455967
ck "autosome length is the SUM of the set"           "$(g sex_a_bp)" $((195154279 + 181755017))
ck "nothing missing"                                 "$(g sex_contigs_missing_n)" 0

echo "pass-through is byte-exact: the host CRAM must see the stream it saw before"
ck "PASSTHRU=1 reprints the input unchanged" "$(cmp -s "$T/in.sam" "$T/out.sam" && echo same)" same

echo "PASSTHRU=0 consumes the stream (the human-host path: no sink, no CRAM)"
awk -v Y=$Y -v X=$X -v A=$A1,$A2 -v MINQ=30 -v OUT="$T/sex0.tsv" -v PASSTHRU=0 \
    -f $AWK "$T/in.sam" > "$T/out0.sam"
ck "no output at all"              "$(wc -c < "$T/out0.sam")" 0
ck "but the counts are identical"  "$(awk -F'\t' '$1=="sex_y_reads"{print $2}' "$T/sex0.tsv")" 2

echo "a contig absent from the reference is NAMED, never counted as a silent zero"
awk -v Y=NC_000087.9 -v X=$X -v A=$A1,$A2 -v MINQ=30 -v OUT="$T/sexm.tsv" -v PASSTHRU=0 \
    -f $AWK "$T/in.sam" > /dev/null
ck "missing count" "$(awk -F'\t' '$1=="sex_contigs_missing_n"{print $2}' "$T/sexm.tsv")" 1
ck "missing name"  "$(awk -F'\t' '$1=="sex_contigs_missing"{print $2}' "$T/sexm.tsv")" NC_000087.9
ck "chrY reads read as 0, which is why the call must be withheld" \
   "$(awk -F'\t' '$1=="sex_y_reads"{print $2}' "$T/sexm.tsv")" 0

echo
if [ $fails -gt 0 ]; then echo "$fails FAILURE(S)"; exit 1; fi
echo "all sex_count.awk tests passed"
