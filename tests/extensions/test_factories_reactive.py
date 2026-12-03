"""
Tests for the reactivity-based (AutoReact) linking in the molecular_factories pipelines:
FindLinkerAtoms in reactive mode, Connect choosing the connection chemically, and
the site caches being kept on building block copies.
"""

from collections import Counter

import pytest
import buildamol as bam

from buildamol.core.autoreact import AutoReact
from buildamol.extensions.molecular_factories.base import ChainableBlock, Context
from buildamol.extensions.molecular_factories.sources import Choice, Compound
from buildamol.extensions.molecular_factories.modifiers import (
    Connect,
    FindLinkerAtoms,
    SetAttachResidue,
    SetLinkerAtoms,
)
from buildamol.structural.reactivity import (
    ReactionError,
    SiteMap,
    detect_sites,
)


def _formula(mol):
    counts = Counter(a.element.upper() for a in mol.get_atoms())
    return "".join(f"{el}{counts[el]}" for el in sorted(counts))


@pytest.fixture
def acid():
    return bam.read_smiles("CC(=O)O")


@pytest.fixture
def amino_alcohol():
    return bam.read_smiles("NCCCO")


@pytest.fixture
def aldehyde():
    return bam.read_smiles("CCC=O")


def _site_key(sites):
    return [(s.reactivity, s.role, s.bonder.serial_number) for s in sites]


def _run_with_params(pipeline, params):
    ChainableBlock._inject_params(params)
    try:
        return pipeline()
    finally:
        ChainableBlock._clear_params()


# ── FindLinkerAtoms ───────────────────────────────────────────────────────────


def test_default_is_reactive_and_optimisable():
    f = FindLinkerAtoms()
    assert f.is_reactive
    assert f.n_params == 1
    assert FindLinkerAtoms("reactive").is_reactive
    assert not FindLinkerAtoms("any").is_reactive
    assert FindLinkerAtoms("any").n_params == 1
    assert FindLinkerAtoms("random").n_params == 0


def test_find_stores_sites_of_attach_residue(acid, amino_alcohol):
    mol = bam.autoreact(acid, amino_alcohol)  # two residues
    res = mol.get_residue(2)
    mol.set_attach_residue(res)

    ctx = Context()
    ctx.molecule = mol
    out = FindLinkerAtoms()(ctx)

    assert out.sites
    assert all(s.bonder.parent is res for s in out.sites)
    expected = [s for s in detect_sites(mol) if s.bonder.parent is res]
    assert _site_key(out.sites) == _site_key(expected)
    # the linker / deleter come from one of the sites
    assert any(
        s.bonder is out.linker_atom and out.deleter_atom in s.deletes for s in out.sites
    )


def test_find_with_temperature_zero_picks_most_reactive_site(acid):
    ctx = Context()
    ctx.molecule = acid.copy()
    out = FindLinkerAtoms(temperature=0)(ctx)
    best = max(out.sites, key=lambda s: s.score)
    assert out.linker_atom is best.bonder


def test_other_strategy_clears_reactive_annotation(acid):
    ctx = Context()
    ctx.molecule = acid.copy()
    FindLinkerAtoms()(ctx)
    assert ctx.sites is not None
    FindLinkerAtoms("random")(ctx)
    assert ctx.sites is None


# ── Connect (reactive) ────────────────────────────────────────────────────────


def test_connect_forms_amide(acid, amino_alcohol):
    p = (
        Compound(acid)
        | FindLinkerAtoms(temperature=0)
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
    )
    mol = p().molecule
    # the acid loses its OH, the amine one H
    assert _formula(mol) == "C5H11N1O2"
    assert mol.to_smiles() == bam.autoreact(acid, amino_alcohol).to_smiles()


def test_connect_is_deterministic_at_temperature_zero(acid, amino_alcohol):
    p = (
        Compound(acid)
        | FindLinkerAtoms(temperature=0)
        | Connect(Choice([amino_alcohol]) | FindLinkerAtoms())
    )
    assert len({p().molecule.to_smiles() for _ in range(5)}) == 1


def test_connect_samples_favour_best_pair(acid, amino_alcohol):
    p = (
        Compound(acid)
        | FindLinkerAtoms(temperature=0.1)
        | Connect(Choice([amino_alcohol]) | FindLinkerAtoms())
    )
    counts = Counter(p().molecule.to_smiles() for _ in range(60))
    amide = bam.autoreact(acid, amino_alcohol).to_smiles()
    assert counts.most_common(1)[0][0] == amide


def test_connect_sets_bond_order(amino_alcohol, aldehyde):
    p = (
        Compound(amino_alcohol)
        | FindLinkerAtoms(temperature=0)
        | Connect(Compound(aldehyde) | FindLinkerAtoms())
    )
    mol = p().molecule
    N = next(a for a in mol.get_atoms() if a.element == "N")
    assert any(b.order == 2 for b in mol.get_bonds(N))


def test_custom_pairs_from_target_reactor(acid, amino_alcohol):
    R = AutoReact(pairs={("Hydroxyl", "Carboxyl"): (1.0, 1, "ester")}, replace_pairs=True)
    p = (
        Compound(acid)
        | FindLinkerAtoms(reactor=R, temperature=0)
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
    )
    mol = p().molecule
    # ester instead of the (default) amide: the amine keeps both its hydrogens
    N = next(a for a in mol.get_atoms() if a.element == "N")
    assert len(N.get_hydrogens()) == 2
    assert _formula(mol) == "C5H11N1O2"


def test_default_instance_is_used(acid, amino_alcohol, monkeypatch):
    R = AutoReact(pairs={("Hydroxyl", "Carboxyl"): (1.0, 1, "ester")}, replace_pairs=True)
    monkeypatch.setattr(AutoReact, "default", R)
    p = (
        Compound(acid)
        | FindLinkerAtoms(temperature=0)
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
    )
    N = next(a for a in p().molecule.get_atoms() if a.element == "N")
    assert len(N.get_hydrogens()) == 2


def test_no_compatible_sites_raises(acid, amino_alcohol):
    R = AutoReact(pairs={("Thiol", "AlkylHalide"): (1.0, 1, "thioether")}, replace_pairs=True)
    p = (
        Compound(acid)
        | FindLinkerAtoms(reactor=R)
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
    )
    with pytest.raises(ReactionError, match="No compatible reactive sites"):
        p()


def test_explicit_linker_uses_legacy_connect(acid):
    ethane = bam.read_smiles("CC", id="eth").autolabel()
    p = (
        Compound(ethane)
        | SetAttachResidue(1)
        | SetLinkerAtoms(link="C1", delete="H11")
        | Connect(Compound(acid) | FindLinkerAtoms(temperature=0))
    )
    mol = p().molecule
    C1 = mol.get_atom("C1", residue=1)
    assert any(n.parent is not C1.parent for n in C1.get_neighbors())


def test_overwritten_linker_disables_reactive_connect(acid, amino_alcohol):
    p = (
        Compound(amino_alcohol)
        | FindLinkerAtoms()
        | SetLinkerAtoms(link=lambda mol: mol.get_atom("C3"), delete=lambda mol, a: a.get_hydrogens().pop())
        | Connect(Compound(acid) | FindLinkerAtoms())
    )
    mol = p().molecule
    C3 = mol.get_atom("C3", residue=1)
    assert any(n.parent is not C3.parent for n in C3.get_neighbors())


def test_source_building_block_is_not_modified(acid, amino_alcohol):
    n = amino_alcohol.count_atoms()
    p = (
        Compound(acid)
        | FindLinkerAtoms()
        | Connect(Compound(amino_alcohol, copy=False) | FindLinkerAtoms())
    )
    p()
    assert amino_alcohol.count_atoms() == n


# ── optimisation ──────────────────────────────────────────────────────────────


def test_param_layout_is_unchanged(acid, amino_alcohol):
    p = (
        Compound(acid)
        | FindLinkerAtoms()
        | Connect(Choice([amino_alcohol]) | FindLinkerAtoms())
    )
    # FindLinkerAtoms + Choice + FindLinkerAtoms
    assert p.total_params() == 3
    assert p.param_bounds[0] == (0.0, 1.0)


def test_params_select_connection_deterministically(acid, amino_alcohol):
    p = (
        Compound(acid)
        | FindLinkerAtoms()
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
    )
    best = bam.autoreact(acid, amino_alcohol).to_smiles()
    # (0, 0) = the best target site and its best partner
    assert _run_with_params(p, [0.0, 0.0]).molecule.to_smiles() == best
    a = _run_with_params(p, [0.0, 0.5]).molecule.to_smiles()
    assert a == _run_with_params(p, [0.0, 0.5]).molecule.to_smiles()

    # with uniform weights the parameter space covers more than the best connection
    p = (
        Compound(acid)
        | FindLinkerAtoms(param_temperature=float("inf"))
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
    )
    products = {
        _run_with_params(p, [t, s]).molecule.to_smiles()
        for t in (0.0, 0.5, 0.99)
        for s in (0.0, 0.3, 0.6, 0.99)
    }
    assert best in products and len(products) > 2


def test_pick_by_param_weights():
    from buildamol.extensions.molecular_factories.modifiers import _pick_by_param

    items = ["best", "worse", "worst"]
    scores = [1.0, 0.9, 0.0]
    # uniform shares without scores or at infinite temperature
    assert [_pick_by_param(items, x) for x in (0, 0.34, 0.66, 1)] == [
        "best",
        "worse",
        "worse",
        "worst",
    ]
    assert _pick_by_param(items, 0.5, scores, float("inf")) == "worse"
    # weighted: best ~0.73, worse ~0.27, worst ~3e-5 of the range at T = 0.1
    assert _pick_by_param(items, 0.7, scores, 0.1) == "best"
    assert _pick_by_param(items, 0.99, scores, 0.1) == "worse"
    assert _pick_by_param(items, 1.0, scores, 0.1) == "worst"  # clamped like Choice
    assert {_pick_by_param(items, x, scores, 0) for x in (0, 0.5, 1)} == {"best"}


@pytest.mark.parametrize(
    "a, b",
    [
        ("CC(=O)O", "NCCCO"),
        ("OCC", "Oc1ccccc1"),  # ether (dehydration), weakly favoured over many C-H
        ("NCC", "OCC"),  # N-alkylation, weakly favoured
        ("Brc1ccccc1", "Cc1ccccc1"),  # C-C coupling
        ("OCC", "c1ccccc1"),  # no pair: AutoReact's own fallback
    ],
)
def test_default_pipeline_matches_autoreact(a, b):
    a, b = bam.read_smiles(a), bam.read_smiles(b)
    p = Compound(a) | FindLinkerAtoms() | Connect(Compound(b) | FindLinkerAtoms())
    expected = _canon(bam.autoreact(a, b).to_smiles())
    for _ in range(3):
        assert _native_and_rdkit(p) == (expected, expected)


def test_params_are_weighted_by_score(acid, amino_alcohol):
    best = bam.autoreact(acid, amino_alcohol).to_smiles()

    def share_of_best(param_temperature):
        p = (
            Compound(acid)
            | FindLinkerAtoms(param_temperature=param_temperature)
            | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
        )
        grid = [i / 10 for i in range(10)]  # 1.0 is the clamped edge (last option)
        products = [
            _run_with_params(p, [t, s]).molecule.to_smiles() for t in grid for s in grid
        ]
        return products.count(best) / len(products)

    weighted, uniform = share_of_best(0.1), share_of_best(float("inf"))
    assert weighted > 0.9 and uniform < 0.5
    assert share_of_best(0) == 1.0


# ── caching ───────────────────────────────────────────────────────────────────


def test_choice_keeps_site_cache_on_copies(acid, amino_alcohol):
    lib = [acid, amino_alcohol]
    block = Choice(lib, p=[0.0, 1.0]) | FindLinkerAtoms()

    ctx = block()
    # the sites were detected once on the building block itself ...
    assert SiteMap.lookup(amino_alcohol) is not None
    assert ctx.origin is amino_alcohol

    # ... and later copies receive them from Choice without re-detection
    calls = []
    orig = SiteMap.__init__

    def counting(self, mol=None, *args, **kwargs):
        if mol is not None:
            calls.append(mol)
        orig(self, mol, *args, **kwargs)

    SiteMap.__init__ = counting
    try:
        ctx = Choice(lib, p=[0.0, 1.0])()
        assert SiteMap.lookup(ctx.molecule) is not None
        ctx = FindLinkerAtoms()(ctx)
    finally:
        SiteMap.__init__ = orig
    assert calls == []
    assert _site_key(ctx.sites) == _site_key(detect_sites(ctx.molecule))


def test_site_map_transfer(amino_alcohol):
    SiteMap.cached(amino_alcohol)
    new = amino_alcohol.copy()
    assert SiteMap.lookup(new) is None
    assert SiteMap.transfer(amino_alcohol, new) == 1
    smap = SiteMap.lookup(new)
    assert smap is not None
    assert _site_key(smap.sites()) == _site_key(detect_sites(new))
    assert all(s.bonder in set(new.get_atoms()) for s in smap.sites())


def test_iterative_growth_keeps_target_cache_in_sync(acid, amino_alcohol):
    p = (
        Compound(amino_alcohol)
        | FindLinkerAtoms(temperature=0)
        | Connect(Choice([acid]) | FindLinkerAtoms())
        | SetAttachResidue(2)
        | FindLinkerAtoms(temperature=0)
        | Connect(Choice([amino_alcohol]) | FindLinkerAtoms())
    )
    mol = p().molecule
    assert mol.count_residues() == 3
    smap = SiteMap.lookup(mol)
    assert smap is not None
    assert _site_key(smap.sites()) == _site_key(detect_sites(mol))


# ── rdkit-accelerated backend ─────────────────────────────────────────────────

from buildamol.extensions.molecular_factories.backend import backend as _backend


def _canon(smiles):
    from rdkit import Chem

    return Chem.CanonSmiles(smiles)


def _native_and_rdkit(pipeline):
    with _backend("buildamol-native"):
        native = _canon(pipeline().molecule.to_smiles())
    with _backend("rdkit-accelerated"):
        from rdkit import Chem

        rd = _canon(Chem.MolToSmiles(pipeline().molecule))
    return native, rd


@pytest.mark.parametrize(
    "a, b",
    [
        ("CC(=O)O", "NCCCO"),  # amide (leaving OH in the target)
        ("NCCCO", "CC(=O)O"),  # amide (leaving OH in the source)
        ("NCC(=O)O", "CC(=O)C"),  # imine (double bond)
        ("CC(=O)OCC", "NCC"),  # aminolysis (leaving ethoxy group)
        ("c1cc[nH]c1", "CCBr"),  # aromatic N-H, leaving Br
        ("CCS", "CCBr"),  # thioether
        ("CCC", "CCC"),  # C-C fallback
    ],
)
def test_rdkit_backend_matches_native(a, b):
    p = (
        Compound(bam.read_smiles(a))
        | FindLinkerAtoms(temperature=0)
        | Connect(Compound(bam.read_smiles(b)) | FindLinkerAtoms())
    )
    native, rd = _native_and_rdkit(p)
    assert native == rd


def test_rdkit_backend_multi_step_matches_native(acid, amino_alcohol):
    gly = bam.read_smiles("NCC(=O)O")
    # the first connection removes target atoms (the acid OH), which shifts
    # the rdkit indices that the second FindLinkerAtoms relies on
    p = (
        Compound(gly)
        | FindLinkerAtoms(temperature=0)
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
        | FindLinkerAtoms(temperature=0)
        | Connect(Compound(acid) | FindLinkerAtoms())
    )
    native, rd = _native_and_rdkit(p)
    assert native == rd


def test_rdkit_backend_sets_reactive_annotation(acid):
    with _backend("rdkit-accelerated"):
        ctx = (Compound(acid) | FindLinkerAtoms())()
    assert ctx.sites
    assert isinstance(ctx.linker_atom, int)
    assert ctx.deleter_atom is None
    # the sites are detected (and cached) on the building block itself
    assert SiteMap.lookup(acid) is not None


def test_rdkit_backend_any_is_legacy(acid):
    with _backend("rdkit-accelerated"):
        ctx = (Compound(acid) | FindLinkerAtoms("any"))()
    assert ctx.sites is None
    assert isinstance(ctx.linker_atom, int)


def test_rdkit_backend_forge(acid, amino_alcohol):
    from buildamol.extensions.molecular_factories.modifiers import Forge

    p = (
        Compound(acid)
        | FindLinkerAtoms(temperature=0)
        | Connect(Compound(amino_alcohol) | FindLinkerAtoms())
        | Forge()
    )
    with _backend("rdkit-accelerated"):
        mol = p().molecule
    assert _formula(mol) == "C5H11N1O2"
