#!/usr/bin/env python3
"""Invariant I9 - whether host reads may be written to disk.

This lives in one importable place so the Snakefile and test/test_invariants.py use
the SAME decision, rather than the test re-stating the rule and passing while the
pipeline does something else.

preMAPS runs on human samples. Reads that align to a human host are identifiable
human genomic data, so they are counted and discarded; only a non-human host gets a
kept host/<sample>.cram.
"""

# Hosts whose reads may be retained. Keeping this as an allowlist, rather than
# blocklisting "human", is the whole point: the question asked is "is this explicitly
# a non-human host?", so anything unset, misspelled or simply unanticipated falls
# through to discarding. A config mistake can cost a CRAM you wanted; it can never
# leak one you did not.
NON_HUMAN_HOSTS = frozenset({
    "mouse", "mus", "mus_musculus",
    "rat", "rattus",
    "other", "non_human",
})


def keep_host_reads(species) -> bool:
    """True only when `species` names an explicitly non-human host.

    Accepts anything (None, numbers, odd casing, stray whitespace) and returns False
    unless it matches the allowlist. Never raises: an exception here would turn a
    typo into a crashed run instead of the conservative behaviour.
    """
    try:
        key = str(species).strip().lower()
    except Exception:                                         # pragma: no cover
        return False
    return key in NON_HUMAN_HOSTS
