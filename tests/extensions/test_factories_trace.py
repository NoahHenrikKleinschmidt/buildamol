"""
Tests for the traces of molecular_factories pipelines: every run is recorded block by block,
with the optimiser parameters attributed to the blocks that consumed them.
"""

import io
from concurrent.futures import ThreadPoolExecutor

import pytest
import buildamol as bam

from buildamol.extensions import molecular_factories as mf
from buildamol.extensions.molecular_factories.base import ChainableBlock


@pytest.fixture(autouse=True)
def native_backend():
    mf.set_backend("buildamol-native")
    mf.set_tracing(True)
    yield
    mf.set_backend("buildamol-native")
    mf.set_tracing(True)


@pytest.fixture
def acid():
    return bam.Molecule.from_smiles("OC(=O)c1ccccc1", id="benzoic")


@pytest.fixture
def fragments():
    return [
        bam.Molecule.from_smiles("NCCO", id="ethanolamine"),
        bam.Molecule.from_smiles("CC(C)O", id="ipa"),
    ]


def _labels(trace):
    return [node.label for node in trace.nodes()]


def test_trace_records_blocks_in_order(acid, fragments):
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
        | mf.Forge()
    )
    p()
    trace = p.trace()
    assert trace.ok
    assert _labels(trace) == [
        "Compound(benzoic)",
        "FindLinkerAtoms(reactive)",
        "Connect",
        "Choice(2 options)",
        "FindLinkerAtoms(reactive)",
        "Forge",
    ]
    connect = trace.roots[2]
    assert [c.label for c in connect.children] == [
        "Choice(2 options)",
        "FindLinkerAtoms(reactive)",
    ]
    assert any(n.startswith("bond C2-") for n in connect.notes)
    assert trace.product is not None


def test_params_are_attributed_to_the_blocks(acid, fragments):
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
        | mf.Forge()
    )
    trace = p.explain([0, 1, 0], show=False)
    assert trace.ok
    assert trace.params == [0, 1, 0]
    params = {node.label: node.params for node in trace.nodes() if node.params}
    assert len(params) == 2  # the two FindLinkerAtoms share a label
    nodes = [n for n in trace.nodes() if n.params]
    assert [n.params for n in nodes] == [[(0, 0)], [(1, 1)], [(2, 0)]]
    assert nodes[1].label == "Choice(2 options)"
    # the ester of benzoic acid with isopropanol (option 1)
    text = trace.render()
    assert "p1=1" in text and "mol ipa" in text and "ester" in text


def test_discarded_params_of_branch_and_random(acid, fragments):
    inner = mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Branch(lambda ctx: False, if_true=inner, if_false=mf.Random(mf.Forge()))
    )
    assert p.total_params() == 4
    trace = p.explain([0, 1, 0.5, 0.2], show=False)
    assert trace.ok
    branch = trace.roots[2]
    assert branch.outcome is False
    assert branch.discarded == [(1, 1), (2, 0.5)]
    assert branch.discard_reason == "if_true not taken"
    random_node = branch.children[0]
    assert random_node.params == [(3, 0.2)]
    assert random_node.outcome == "skipped"
    assert "p1-2=[1, 0.5] discarded (if_true not taken)" in trace.render()


def test_failure_is_located_and_rendered(fragments):
    p = mf.Compound(fragments[1]) | mf.SetLinkerAtoms(link="N1") | mf.Forge()
    out = io.StringIO()
    trace = p.explain(file=out)
    assert not trace.ok
    assert trace.failed.label == "SetLinkerAtoms(link='N1')"
    assert trace.failed.raised_here
    assert isinstance(trace.error, ValueError)
    assert "Forge" not in _labels(trace)
    text = out.getvalue()
    assert "!! ValueError" in text
    assert "FAILED in SetLinkerAtoms(link='N1')" in text


def test_direct_call_keeps_trace_and_annotates_error(acid, fragments):
    # Connect clears the linker, so a second Connect without a FindLinkerAtoms fails
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
    )
    with pytest.raises(ValueError) as info:
        p()
    assert any("Connect" in note for note in getattr(info.value, "__notes__", []))
    trace = p.trace()
    assert trace.failed.label == "Connect"
    assert trace.failed is trace.roots[3]
    assert "link, delete cleared" in trace.render()


def test_error_inside_nested_pipeline_marks_the_innermost_block(acid):
    bad = mf.Compound(bam.Molecule.from_smiles("C", id="methane")) | mf.SetLinkerAtoms(
        link="X9"
    )
    p = mf.Compound(acid) | mf.FindLinkerAtoms() | mf.Connect(bad)
    trace = p.explain(show=False)
    assert trace.failed.label == "SetLinkerAtoms(link='X9')"
    assert trace.failed.path == "Connect > SetLinkerAtoms(link='X9')"
    connect = trace.roots[2]
    assert connect.error is trace.error and not connect.raised_here


def test_trace_of_inner_block_stops_there(acid, fragments):
    find = mf.FindLinkerAtoms("any")
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | find)
        | mf.Forge()
    )
    p()
    sub = find.trace()
    assert sub is not p.trace()
    text = sub.render()
    assert "FindLinkerAtoms('any')" in text and "<<" in text
    assert "Forge" not in text
    assert "candidates:" in text
    assert "Forge" in p.trace().render()


def test_mermaid(acid, fragments):
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
        | mf.SetLinkerAtoms(link="X9")
    )
    trace = p.explain(show=False)
    chart = trace.to_mermaid()
    assert chart.startswith("flowchart TD")
    assert 'subgraph' in chart and '["source"]' in chart
    assert "style" in chart  # the failing SetLinkerAtoms is highlighted


def test_tracing_can_be_switched_off(acid):
    p = mf.Compound(acid) | mf.FindLinkerAtoms() | mf.Forge()
    p._trace = None
    mf.set_tracing(False)
    p()
    assert p.trace() is None
    assert p.explain(show=False) is None
    mf.set_tracing(True)
    p()
    assert p.trace() is not None


def test_param_alignment_unchanged(acid, fragments):
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
        | mf.Random(mf.Forge())
    )
    vector = [0.1, 1, 0.3, 0.9]
    trace = p.explain(vector, show=False)
    consumed = sorted(i for node in trace.nodes() for i, _ in node.params + node.discarded)
    assert consumed == list(range(p.total_params()))
    assert ChainableBlock._current_params() is None  # cleared after the run


def test_concurrent_runs_do_not_mix(acid, fragments):
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
    )

    def run(i):
        ChainableBlock._inject_params([0, i % 2, 0])
        try:
            p()
            return p._trace  # may already be the trace of another thread's run
        finally:
            ChainableBlock._clear_params()

    with ThreadPoolExecutor(max_workers=4) as exe:
        traces = list(exe.map(run, range(16)))
    # each trace holds exactly the parameters of its own run
    for trace in traces:
        assert trace.ok
        assert [v for node in trace.nodes() for _, v in node.params] == trace.params


def test_rdkit_backend_trace(acid, fragments):
    mf.set_backend("rdkit-accelerated")
    p = (
        mf.Compound(acid)
        | mf.FindLinkerAtoms()
        | mf.Connect(mf.Choice(fragments) | mf.FindLinkerAtoms())
        | mf.Forge()
    )
    trace = p.explain([0, 0, 0], show=False)
    assert trace.ok
    text = trace.render()
    assert "bond C#1-N#0 (amide" in text
    assert "mol ethanolamine" in text
    assert trace.product is not None
