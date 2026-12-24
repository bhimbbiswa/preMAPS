#!/usr/bin/env python3
"""preMAPS module 5 - sex determination from host reads.

Pure functions, kept out of the Snakefile so the workflow and test/test_invariants.py
exercise the SAME code, as with host_policy.py (I9) and read_stats.py.

WHAT IT DOES. rule host_split counts MAPQ>=30 reads on chrY, chrX and the autosomes while
the host alignments stream past (scripts/sex_count.awk). This module turns those counts into
a call. Nothing here touches reads, so it runs identically for a human host, where no host
read is ever written to disk (invariant I9).

THE STATISTIC. Reads per Mb on chrY and chrX, each divided by reads per Mb on the autosomes:

    y_ratio = (y_reads / y_Mb) / (a_reads / a_Mb)
    x_ratio = (x_reads / x_Mb) / (a_reads / a_Mb)

Normalising to the autosomes of the SAME sample removes library depth, host fraction and
duplicate rate, none of which are comparable between samples.

THE OPERATING POINT, AND WHAT IT COST. Calibrated on 439 mouse host CRAMs (239 M / 192 F by
the ENA sex field) mapped to GRCm39 - see docs/SEX.md. y_ratio does NOT separate the sexes
cleanly: male minimum 0.01930 against female maximum 0.07083, an overlap of 0.0515, and the
best single cut (y_ratio >= 0.03171) agrees with the submitted sex for only 96.8% of samples.
Every one of the 14 disagreements has an INTERMEDIATE x_ratio (0.59-0.78), which is what mixed
or pooled DNA looks like. x_ratio is therefore used as a quality flag, not as a second
discriminator: a sample is called only when x_ratio is clearly on one side, and is left
undetermined in the middle. At the shipped thresholds that calls 84% of samples and agrees
with the submitted sex for 98.4% of those.

"Agreement", not accuracy: the comparator is the ENA-submitted sex field, which is itself
unverified. The real error rate is bounded by, not equal to, these numbers.

WHY A CALL IS WITHHELD UNLESS THE REFERENCE IS CALIBRATED. The thresholds are properties of
GRCm39, not of mouse biology: a reference whose Y is assembled to a different completeness
puts a different number of mappable Y bases under the same reads, which moves y_ratio
directly. The counts are always reported; the call is emitted only for a reference whose
contig set is marked calibrated in config.yml.
"""
from __future__ import annotations

# Frozen 2026-12-24. Do not tune these against new samples without re-running the
# calibration and recording the new operating point in docs/SEX.md - moving a threshold to
# make one cohort agree is how a classifier stops meaning anything.
DEFAULTS = {
    "min_mapq": 30,
    "y_ratio_cut": 0.03171,
    "x_ratio_male_max": 0.65,
    "x_ratio_female_min": 0.72,
    # A guard against forming a ratio from a handful of reads, NOT a calibrated value: the
    # calibration found no accuracy gain with depth anywhere in its range, but its own
    # shallowest sample still had 368,697 autosomal reads, so anything below that is
    # extrapolation. Samples under this floor are reported with counts and no call.
    "min_autosome_reads": 100000,
}


def _ratio(reads, bp, a_reads, a_bp):
    """Reads per Mb divided by autosomal reads per Mb. None whenever it cannot be formed."""
    try:
        if None in (reads, bp, a_reads, a_bp):
            return None
        if bp <= 0 or a_bp <= 0 or a_reads <= 0:
            return None
        return (reads / bp) / (a_reads / a_bp)
    except (TypeError, ZeroDivisionError):
        return None


def call_sex(counts, thresholds=None, calibrated=True):
    """Call sex from the key/value counts rule host_split wrote.

    `counts` is the dict parsed from host_split.tsv. `calibrated` says whether the reference
    these reads were mapped to is one the thresholds were derived on.

    Returns a dict with y_ratio, x_ratio, sex and sex_reason. `sex` is one of "male",
    "female" or "undetermined"; `sex_reason` always says why, including for a positive call,
    so a table of calls can be audited without re-running anything. Ratios that cannot be
    formed are None, never 0.
    """
    t = dict(DEFAULTS)
    if thresholds:
        t.update({k: v for k, v in thresholds.items() if v is not None})

    y, x, a = counts.get("sex_y_reads"), counts.get("sex_x_reads"), counts.get("sex_a_reads")
    ybp, xbp, abp = counts.get("sex_y_bp"), counts.get("sex_x_bp"), counts.get("sex_a_bp")
    # The count, not the name list: read_stats.parse_host_split maps any non-integer value to
    # None, so sex_contigs_missing would read as None whether or not a contig was missing.
    n_missing = counts.get("sex_contigs_missing_n")
    missing = counts.get("sex_contigs_missing")

    y_ratio = _ratio(y, ybp, a, abp)
    x_ratio = _ratio(x, xbp, a, abp)
    out = {"y_ratio": y_ratio, "x_ratio": x_ratio, "sex": "undetermined", "sex_reason": ""}

    # Ordered so that the most serious problem is the one reported. A missing contig is
    # first because it is a configuration error, and silently counting it as zero would call
    # every sample female.
    if n_missing:
        out["sex_reason"] = ("contigs absent from the reference"
                             + (f": {missing}" if missing else f" ({n_missing})"))
        return out
    if y_ratio is None or x_ratio is None:
        out["sex_reason"] = "counts incomplete"
        return out
    if a is not None and a < t["min_autosome_reads"]:
        out["sex_reason"] = f"autosomal reads {a} below floor {t['min_autosome_reads']}"
        return out
    if not calibrated:
        out["sex_reason"] = "reference not calibrated; counts reported, call withheld"
        return out

    male = y_ratio >= t["y_ratio_cut"] and x_ratio <= t["x_ratio_male_max"]
    female = y_ratio < t["y_ratio_cut"] and x_ratio >= t["x_ratio_female_min"]
    if male:
        out["sex"] = "male"
        out["sex_reason"] = "y_ratio above cut, x_ratio low"
    elif female:
        out["sex"] = "female"
        out["sex_reason"] = "y_ratio below cut, x_ratio high"
    elif t["x_ratio_male_max"] < x_ratio < t["x_ratio_female_min"]:
        # The band that produced every one of the 14 calibration disagreements.
        out["sex_reason"] = (
            f"x_ratio {x_ratio:.3f} in the intermediate band "
            f"({t['x_ratio_male_max']}-{t['x_ratio_female_min']}): consistent with mixed "
            f"or pooled DNA")
    else:
        out["sex_reason"] = (
            f"y_ratio {y_ratio:.5f} and x_ratio {x_ratio:.3f} disagree with each other")
    return out


COLUMNS = ["sex_y_reads", "sex_x_reads", "sex_a_reads", "y_ratio", "x_ratio",
           "sex", "sex_reason"]


def row(counts, thresholds=None, calibrated=True):
    """One sex row for report/qc_summary.tsv, in COLUMNS order."""
    r = call_sex(counts, thresholds, calibrated)
    return {
        "sex_y_reads": counts.get("sex_y_reads"),
        "sex_x_reads": counts.get("sex_x_reads"),
        "sex_a_reads": counts.get("sex_a_reads"),
        "y_ratio": None if r["y_ratio"] is None else round(r["y_ratio"], 5),
        "x_ratio": None if r["x_ratio"] is None else round(r["x_ratio"], 4),
        "sex": r["sex"],
        "sex_reason": r["sex_reason"],
    }
