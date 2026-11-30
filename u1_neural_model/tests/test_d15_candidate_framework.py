"""Tests for D15 provisional candidate-framework specification (read-only).

The framework is an architecture spec, not a simulator: tests assert it is
honestly provisional, exposes qualification + open decisions, tags provenance,
reuses D12/D13/D14, and that all frozen files are unchanged.
"""
from __future__ import annotations

import d12_cable_foundations as d12
import d13_branch_nonlinearity as d13
import d14_branch_coupling as d14
import d15_candidate_framework as d15


def test_is_provisional_not_validated():
    fw = d15.CandidateFramework()
    assert fw.is_validated() is False


def test_qualification_is_honest():
    q = d15.CandidateFramework().qualification().lower()
    assert "provisional" in q
    assert "local" in q and "not global" in q
    assert "no biological-validation" in q or "no biological" in q


def test_open_decisions_surface_discrimination():
    dec = " ".join(d15.CandidateFramework().open_decisions())
    assert "D7/D8" in dec
    assert "D9/D10" in dec
    assert "D5/D6" in dec


def test_provenance_tags_valid():
    rep = d15.CandidateFramework().provenance_report()
    valid = {"published", "calibrated", "illustrative"}
    for tag in rep.values():
        assert any(v in tag for v in valid)


def test_reuses_d12_d13_d14():
    # components reference the tested modules (no re-implementation)
    assert d15.d12 is d12
    assert d15.d13 is d13
    assert d15.d14 is d14
    fw = d15.CandidateFramework()
    assert fw.dendrite.source.startswith("D13/D14")
    assert fw.dendrite.reduction_valid_only_for == "L << lambda"


def test_frozen_integrity_unchanged():
    v = d15.CandidateFramework().validate_structure()
    assert all(v["frozen"].values()), v["frozen"]
    assert all(v["components"][k] for k in ("soma", "phase", "dendrite", "triangular"))


def test_triangularity_required():
    assert d15.CandidateFramework().soma.triangular is True