"""
Tests for the opt-in recording of failed evaluations in the molecular_factories optimisers.
"""

import numpy as np
import pytest
import buildamol as bam

from buildamol.extensions import molecular_factories as mf


@pytest.fixture(autouse=True)
def native_backend():
    mf.set_backend("buildamol-native")
    mf.set_tracing(True)
    np.random.seed(0)
    yield
    mf.set_tracing(True)


@pytest.fixture
def pipeline():
    acid = bam.Molecule.from_smiles("OC(=O)c1ccccc1", id="benzoic")
    frags = [
        bam.Molecule.from_smiles("NCCO", id="ethanolamine"),
        bam.Molecule.from_smiles("C", id="methane"),  # has no hydroxyl: always fails
        bam.Molecule.from_smiles("CC(C)O", id="ipa"),
    ]
    return (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(frags) | mf.FindLinkerAtoms("hydroxyl_O"))
        | mf.Forge()
    )


def score(mol):
    return -mol.count_atoms()


def test_failures_only_counted_by_default(pipeline):
    opt = mf.Optimizer(pipeline, score)
    opt.run("random", steps=30, verbose=False)
    assert opt.n_failures > 0
    assert opt.failures is None
    assert "record_failures=True" in opt.failure_summary()
    assert len(opt.top(5)) > 0  # the search went on


@pytest.mark.parametrize("n_workers", [1, 3])
def test_pipeline_failures_are_recorded(pipeline, n_workers):
    opt = mf.Optimizer(pipeline, score, record_failures=True, n_workers=n_workers)
    opt.run("random", steps=30, verbose=False)
    assert opt.n_failures == len(opt.failures) > 0
    location = "Connect > FindLinkerAtoms('hydroxyl_O')"
    assert all(f.location == location for f in opt.failures)
    failure = opt.failures[0]
    assert failure.stage == "pipeline"
    assert isinstance(failure.error, ValueError)
    assert failure.error.__traceback__ is None and "Traceback" in failure.traceback
    # the trace belongs to this very run
    assert failure.trace.failed.label == "FindLinkerAtoms('hydroxyl_O')"
    assert np.allclose(failure.trace.params, failure.params)
    assert int(failure.params[1]) == 1  # the methane option
    summary = opt.failure_summary()
    assert location in summary and "ValueError" in summary
    # re-running the parameters reproduces the failure
    assert pipeline.explain(failure.params, show=False).failed.label == (
        "FindLinkerAtoms('hydroxyl_O')"
    )


def test_scoring_failures_are_recorded(pipeline):
    def picky(mol):
        if mol.count_atoms() > 20:
            raise RuntimeError("too big for the model")
        return 1.0

    opt = mf.SOOptimizer(pipeline, picky, record_failures=True)
    opt.run("random", steps=30, verbose=False)
    scoring = opt.failures.where("scoring")
    assert scoring
    assert all(isinstance(f.error, RuntimeError) for f in scoring)
    assert scoring[0].trace is not None and scoring[0].trace.ok
    assert "scoring" in opt.failure_summary()


def test_batch_scoring_failures_are_recorded(pipeline):
    def broken(mols):
        raise RuntimeError("model offline")

    opt = mf.SOOptimizer(pipeline, scoring_batch_fn=broken, record_failures=True, n_workers=2)
    opt.run("random", steps=10, verbose=False)
    assert opt.failures.where("scoring")
    assert all(f.stage in ("pipeline", "scoring") for f in opt.failures)


def test_failure_limit_keeps_counting(pipeline):
    opt = mf.Optimizer(pipeline, score, record_failures=2)
    opt.run("random", steps=40, verbose=False)
    assert len(opt.failures) == 2
    assert opt.failures.total == opt.n_failures > 2
    assert str(opt.n_failures) in opt.failure_summary()


def test_record_failures_can_be_switched_on_later(pipeline):
    opt = mf.Optimizer(pipeline, score)
    opt.run("random", steps=10, verbose=False)
    assert opt.failures is None
    opt.record_failures = True
    opt.run("random", steps=30, verbose=False)
    assert len(opt.failures) > 0


def test_multi_objective_records_failures(pipeline):
    def objectives(mol):
        return np.array([mol.count_atoms(), -mol.count_atoms()])

    opt = mf.Optimizer(pipeline, objectives, mode="multi", record_failures=True)
    opt.run("random", steps=30, verbose=False)
    assert opt.n_failures == len(opt.failures) > 0
    assert opt.failures[0].location == "Connect > FindLinkerAtoms('hydroxyl_O')"


def test_failures_without_tracing(pipeline):
    mf.set_tracing(False)
    opt = mf.Optimizer(pipeline, score, record_failures=True)
    opt.run("random", steps=30, verbose=False)
    assert len(opt.failures) > 0
    assert all(f.trace is None and f.location == "pipeline" for f in opt.failures)
