"""A read spanning V, J and C must carry its isotype.

The V-J scaffolds end where the J ends and the J + C scaffolds have no V, so no scaffold can name
both. A read that keeps its V therefore lost its constant call: on a deposited 5'RACE IGH library
whose reads all start in CH1, 1.5 % of records had a `c_call`, and those were the ones with no V.
"""
from __future__ import annotations

import random

import pytest

from arda import _markup
from arda.annotate.mapper import annotate_records
from arda.annotate.reference import load_reference
from arda.annotate.transfer import _constant_from_tail
from arda.refbuild.imgt import read_fasta


@pytest.fixture(scope="module")
def ref():
    try:
        return load_reference("human")
    except FileNotFoundError:
        pytest.skip("human reference not available")


def _vj(ref, v="IGHV3-23*01", j="IGHJ4*02"):
    seqs = dict(read_fasta(ref.target_fasta))
    for sid, e in ref.entries.items():
        if "|" in sid or not e.v_call:
            continue
        if v in e.v_call.split(",") and e.j_call.startswith(j.split("*")[0]):
            s = seqs[sid]
            pad = s.count("N")
            return s.replace("N" * pad, ("GATCGGGGATACAGCTATGGT" * 3)[:pad]) if pad else s
    pytest.skip(f"no {v}/{j} scaffold")


def _ch1(ref, gene):
    return next(s for c, s in ref.constant_starts()["IGH"] if c.split("*")[0] == gene)


@pytest.mark.parametrize("gene,cls", [("IGHM", "IGHM"), ("IGHD", "IGHD"), ("IGHG1", "IGHG"),
                                      ("IGHG4", "IGHG"), ("IGHA1", "IGHA"), ("IGHE", "IGHE")])
@pytest.mark.parametrize("reverse", [False, True])
def test_a_v_j_c_read_keeps_its_v_and_gains_its_class(ref, gene, cls, reverse):
    read = _vj(ref)[60:] + _ch1(ref, gene)[:32]
    if reverse:
        read = _markup.reverse_complement(read)
    rec, = annotate_records([("r", read)], organism="human", threads=1)
    assert rec["v_call"].startswith("IGHV3-23")
    assert rec["junction"]
    assert rec["c_class"] == cls
    assert any(c.split("*")[0] == gene for c in rec["c_call"].split(","))
    assert rec["c_cigar"].endswith("M")


def test_a_subclass_the_tail_cannot_separate_is_reported_as_a_tie(ref):
    call, *_ = _constant_from_tail(_ch1(ref, "IGHG1")[:30], 0, ref.constant_starts()["IGH"])
    genes = {c.split("*")[0] for c in call.split(",")}
    assert {"IGHG1", "IGHG2"} <= genes and all(g.startswith("IGHG") for g in genes)


def test_a_mismatch_is_tolerated_and_a_stub_is_not(ref):
    starts = ref.constant_starts()["IGH"]
    tail = _ch1(ref, "IGHM")[:32]
    mutated = tail[:15] + ("A" if tail[15] != "A" else "C") + tail[16:]
    assert _constant_from_tail(mutated, 0, starts)[0].startswith("IGHM")
    assert _constant_from_tail(tail[:5], 0, starts) is None
    assert _constant_from_tail("", 0, starts) is None


def test_an_unspliced_or_unrelated_tail_earns_no_call(ref):
    """The bases after an unspliced J are intron. 2,000 random 30-mers stand in for them."""
    rnd = random.Random(7)
    starts = ref.constant_starts()["IGH"]
    called = sum(_constant_from_tail("".join(rnd.choices("ACGT", k=30)), 0, starts) is not None
                 for _ in range(2000))
    assert called <= 6          # the bound is 1e-3 per tail, so 2 expected at the very most
