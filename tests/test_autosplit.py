"""
Tests for retrosynthetic fragmentation (`buildamol.core.autosplit`)

The contract these tests enforce is that AutoSplit is the inverse of AutoReact: cutting a molecule and
reconnecting the fragments must give the original molecule back. Scope is currently the oxygen linkages
(ester, ether, anhydride).
"""

import pytest
import buildamol as bam
import tests.base as base

from buildamol.core.autosplit import (
    AutoSplit,
    RetroRule,
    Cleavage,
    DEFAULT_RETRO,
    RESTORE_OPS,
    RESTORE_COSTS,
    autosplit,
)
from buildamol.core.autoreact import AutoReact, DEFAULT_PAIRS
from buildamol.structural.reactivity import ReactionError

# molecules whose linkages AutoSplit is expected to find
ESTERS = [
    "CCCC(=O)OCCCC",
    "CCCC(=O)OCC",
    "CC(=O)OCc1ccccc1",
    "CCOC(=O)c1ccccc1",
    "CCCOC(=O)CCCCC(=O)OCCC",
]
ETHERS = [
    "CCCCOCCCC",
    "CCCCOCc1ccccc1",
]
ANHYDRIDES = [
    "CCCC(=O)OC(=O)CCC",
]
AMIDES = [
    "CCCC(=O)NCCCC",
    "c1ccccc1C(=O)NCc1ccccc1",
    "CCCC(=O)N(CC)CC",
    "CCCCNC(=O)c1ccccc1",
    "CCCC(=O)Nc1ccccc1",
]
THIOESTERS = [
    "CCCC(=O)SCCCC",
    "CC(=O)SCc1ccccc1",
    "CCCC(=O)SCC",
]
SULFIDES = [
    "CCCCSCCCC",
    "CCCCSCc1ccccc1",
    "OCCSCCCC",
]
AMINES = [
    "CCCCNCCCC",
    "CCCCN(C)CCCC",
    "c1ccccc1CNCCCC",
]
# molecules that must *not* be cut
INTACT = [
    "c1ccccc1OCCCC",  # aryl ether
    "C1CCOC1",  # cyclic ether
    "O=C1OC(=O)CC1",  # cyclic anhydride
    "O=C1CCCO1",  # lactone
    "CCCCCCCC",  # nothing reactive
    "CC(=O)OC",  # fragments would be too small
    "O=C1CCCCCN1",  # lactam
    "CCNC(=O)NCC",  # urea
    "CCOC(=O)NCC",  # carbamate
    "C[N+](C)(C)CCCC",  # quaternary ammonium
    "Nc1ccc(S(N)(=O)=O)cc1",  # sulfonamide (not an amide)
    "CCCCN=C(C)C",  # imine
    "C1CCSC1",  # cyclic sulfide
    "O=C1CCCS1",  # thiolactone
    "c1ccccc1Sc1ccccc1",  # diaryl sulfide
    "CSSC",  # disulfide
    "CCCCS(=O)CCCC",  # sulfoxide
    "CCCCS(=O)(=O)NCCCC",  # sulfonamide
    "CCCC(=S)NCCCC",  # thioamide
    "CCCCSc1ccccc1",  # aryl sulfide
    "CC(=O)SC",  # fragments would be too small
]


def canon(mol) -> str:
    """Canonical SMILES of a molecule (or of a SMILES string)"""
    from rdkit import Chem

    return Chem.CanonSmiles(mol.to_smiles() if hasattr(mol, "to_smiles") else mol)


# ============================================================
# Detection
# ============================================================


def test_finds_ester_bonds():
    S = AutoSplit()
    mol = bam.read_smiles("CCCC(=O)OCCCC")
    bonds = S.bonds(mol)
    assert len(bonds) == 2, "an ester has two cleavable bonds"
    tags = {tag for _, _, _, tag in bonds}
    assert tags == {"leaving", "alkyl"}
    assert all(group == "Ester" for group, *_ in bonds)


def test_finds_ether_and_anhydride_bonds():
    S = AutoSplit()
    bonds = S.bonds(bam.read_smiles("CCCCOCCCC"))
    assert {g for g, *_ in bonds} == {"Ether"}
    bonds = S.bonds(bam.read_smiles("CCCC(=O)OC(=O)CCC"))
    assert {g for g, *_ in bonds} == {
        "Anhydride"
    }, "an anhydride must not also be read as an ester"


def test_finds_amide_bonds():
    S = AutoSplit()
    bonds = S.bonds(bam.read_smiles("CCCC(=O)NCCCC"))
    assert {g for g, *_ in bonds} == {"Amide"}, "an amide must not also be read as an amine"
    assert {tag for *_, tag in bonds} == {
        "leaving",
        "alkyl",
    }, "the acyl-nitrogen and the nitrogen-alkyl bond"
    # an N-aryl bond is not made by an alkylation, so only the acyl bond remains
    bonds = S.bonds(bam.read_smiles("CCCC(=O)Nc1ccccc1"))
    assert [tag for *_, tag in bonds] == ["leaving"]


def test_finds_amine_bonds_including_tertiary_ones():
    S = AutoSplit()
    for smiles, n in (("CCCCNCCCC", 2), ("CCCCN(CCCC)CCCC", 3)):
        bonds = S.bonds(bam.read_smiles(smiles))
        assert {g for g, *_ in bonds} == {"Amine"}
        assert len(bonds) == n, f"every N-C bond of {smiles} is an alkylation"
    # a tertiary amine is no forward nucleophile, so this one only works because `match_autosplit`
    # is consulted independently of `match`
    from buildamol.structural.reactivity import Amine, Perception

    mol = bam.read_smiles("CCCCN(CCCC)CCCC")
    N = mol.get_atoms("N", by="element")[0]
    ctx = Perception(mol)
    assert Amine().match(ctx, N) is None
    assert len(Amine().match_autosplit(ctx, N)) == 3


def test_finds_sulfur_bonds():
    S = AutoSplit()
    bonds = S.bonds(bam.read_smiles("CCCC(=O)SCCCC"))
    assert {g for g, *_ in bonds} == {
        "Thioester"
    }, "a thioester must not also be read as a sulfide"
    assert {tag for *_, tag in bonds} == {"leaving", "alkyl"}
    bonds = S.bonds(bam.read_smiles("CCCCSCCCC"))
    assert {g for g, *_ in bonds} == {"Sulfide"}
    assert {tag for *_, tag in bonds} == {"leaving"}


def test_thioester_sulfur_alkyl_bond_has_no_rule():
    """
    It is detected (inherited from `Ester`) but deliberately has no retro rule: the fragment would be a
    thioacid, which `Thiol` refuses, so no forward rule of the table could put the bond back.
    """
    S = AutoSplit()
    mol = bam.read_smiles("CCCC(=O)SCCCC")
    assert any(tag == "alkyl" for *_, tag in S.bonds(mol))
    assert all(c.rule.bond == "leaving" for c in S.cleavages(mol))


def test_imide_is_only_cut_at_the_alkyl_bond():
    S = AutoSplit()
    # cutting an acyl-nitrogen bond of an imide would leave an amide, not an amine
    bonds = S.bonds(bam.read_smiles("CC(=O)N(C(C)=O)CCCC"))
    assert [tag for *_, tag in bonds] == ["alkyl"]


@pytest.mark.parametrize("smiles", INTACT)
def test_does_not_cut(smiles):
    S = AutoSplit()
    mol = bam.read_smiles(smiles)
    assert S.cleavages(mol) == []
    with pytest.raises(ReactionError):
        S.best(mol)


def test_ring_bonds_are_never_cut():
    S = AutoSplit()
    # a sugar is full of ether-like C-O bonds, all of them in rings
    mol = bam.read_smiles("OCC1OC(O)C(O)C(O)C1O")
    for _, a, b, _ in S.bonds(mol):
        A, B = mol.split_at_bond(a, b)
        assert len(list(A.get_atoms())) > 1 and len(list(B.get_atoms())) > 1


# ============================================================
# The round-trip contract
# ============================================================


@pytest.mark.parametrize("smiles", ESTERS + ETHERS + ANHYDRIDES + AMIDES + AMINES + THIOESTERS + SULFIDES)
def test_every_cleavage_round_trips(smiles):
    """
    Every cleavage must be reconnectable to the original molecule by AutoReact.

    The intended reconnection must be *among* AutoReact's candidates. It need not be the top one: a
    fragment can carry several groups, and then AutoReact may legitimately prefer a different pairing
    (e.g. a fragment with both an alcohol and a bromide).
    """
    S, R = AutoSplit(), AutoReact(cache=False)
    mol = bam.read_smiles(smiles)
    target = canon(mol)
    cleavages = S.cleavages(mol)
    assert cleavages, f"no cleavage found for {smiles}"
    for cleavage in cleavages:
        A, B = cleavage.apply(mol)
        products = {
            canon(R.apply(A.copy(), B.copy(), candidate=i))
            for i in range(len(R.candidates(A, B)))
        }
        assert target in products, (
            f"{smiles} cut by '{cleavage.rule.label}' into {A.to_smiles()} + {B.to_smiles()} "
            f"cannot be reconnected to the original"
        )


@pytest.mark.parametrize("smiles", ESTERS + ETHERS + ANHYDRIDES + AMIDES + AMINES + THIOESTERS + SULFIDES)
def test_best_cleavage_round_trips_with_best_candidate(smiles):
    """The default split and the default reconnection must be exact inverses of each other."""
    S, R = AutoSplit(), AutoReact(cache=False)
    mol = bam.read_smiles(smiles)
    A, B = S.apply(mol)
    assert canon(R.apply(A, B)) == canon(mol)


def test_fragments_carry_the_functional_groups():
    """The point of the exercise: the fragments are an acid and an alcohol, not two bare carbons."""
    S = AutoSplit()
    A, B = S.apply(bam.read_smiles("CCCC(=O)OCCCC"))
    assert {canon(A), canon(B)} == {canon("CCCCO"), canon("CCCC(=O)O")}

    A, B = S.apply(bam.read_smiles("CCCCOCCCC"))
    assert {canon(A), canon(B)} == {canon("CCCCO"), canon("CCCCBr")}

    A, B = S.apply(bam.read_smiles("CCCC(=O)OC(=O)CCC"))
    assert canon(A) == canon(B) == canon("CCCC(=O)O")

    A, B = S.apply(bam.read_smiles("CCCC(=O)NCCCC"))
    assert {canon(A), canon(B)} == {canon("CCCCN"), canon("CCCC(=O)O")}

    A, B = S.apply(bam.read_smiles("CCCCNCCCC"))
    assert {canon(A), canon(B)} == {canon("CCCCN"), canon("CCCCBr")}

    A, B = S.apply(bam.read_smiles("CCCC(=O)SCCCC"))
    assert {canon(A), canon(B)} == {canon("CCCCS"), canon("CCCC(=O)O")}

    A, B = S.apply(bam.read_smiles("CCCCSCCCC"))
    assert {canon(A), canon(B)} == {canon("CCCCS"), canon("CCCCBr")}


def test_module_level_autosplit():
    A, B = autosplit(bam.read_smiles("CCCC(=O)OCCCC"))
    assert {canon(A), canon(B)} == {canon("CCCCO"), canon("CCCC(=O)O")}


# ============================================================
# Ranking
# ============================================================


def test_ester_prefers_the_acid_disconnection():
    """
    Forward reactivity is not retrosynthetic preference: an anhydride acylates an alcohol more readily
    than an acid does, but acid + alcohol is the simpler and better disconnection.
    """
    S = AutoSplit()
    mol = bam.read_smiles("CCCC(=O)OCCCC")
    best = S.best(mol)
    assert best.rule.label == "ester"
    assert best.rule.pair == ("Hydroxyl", "Carboxyl")


def test_amide_prefers_the_acid_disconnection():
    """The same preference for the simplest precursors, on the nitrogen side."""
    S = AutoSplit()
    best = S.best(bam.read_smiles("CCCC(=O)NCCCC"))
    assert best.rule.label == "amide"
    assert best.rule.pair == ("Amine", "Carboxyl")


def test_invention_penalty_can_be_disabled():
    mol = bam.read_smiles("CCCCOCCCC")
    with_penalty = AutoSplit().best(mol)
    without = AutoSplit(invention_penalty=0.0).best(mol)
    assert without.score > with_penalty.score
    assert without.score == pytest.approx(without.rule.score + 0.1 * without.balance)


def test_ranking_is_deterministic():
    S = AutoSplit()
    mol = bam.read_smiles("CCCOC(=O)CCCCC(=O)OCCC")
    first = [
        (c.rule.pair, c.nucleophile.id, c.electrophile.id) for c in S.cleavages(mol)
    ]
    for _ in range(3):
        again = [
            (c.rule.pair, c.nucleophile.id, c.electrophile.id)
            for c in S.cleavages(bam.read_smiles("CCCOC(=O)CCCCC(=O)OCCC"))
        ]
        assert again == first
    scores = [c.score for c in S.cleavages(mol)]
    assert scores == sorted(scores, reverse=True)


def test_min_heavy_atoms_is_a_parameter():
    mol = bam.read_smiles("CC(=O)OC")  # methyl acetate: both sides are tiny
    assert AutoSplit().cleavages(mol) == []
    assert AutoSplit(min_heavy_atoms=2).cleavages(mol)


def test_explain_lists_the_options():
    S = AutoSplit()
    text = S.explain(bam.read_smiles("CCCC(=O)OCCCC"))
    assert "ester" in text
    assert "carboxylate alkylation" in text
    text = S.explain(bam.read_smiles("CCCCCCCC"))
    assert "no cleavable bond" in text


def test_apply_rejects_a_cleavage_object():
    S = AutoSplit()
    mol = bam.read_smiles("CCCC(=O)OCCCC")
    with pytest.raises(TypeError):
        S.apply(mol, cleavage=S.best(mol))
    with pytest.raises(IndexError):
        S.apply(mol, cleavage=99)


def test_source_molecule_is_not_modified():
    S = AutoSplit()
    mol = bam.read_smiles("CCCC(=O)OCCCC")
    before = canon(mol)
    n_atoms = len(list(mol.get_atoms()))
    S.apply(mol)
    assert canon(mol) == before
    assert len(list(mol.get_atoms())) == n_atoms


# ============================================================
# The tables
# ============================================================


def test_every_retro_rule_inverts_a_known_forward_rule():
    """This is what keeps the retro table from drifting away from the forward one."""
    for group, rules in DEFAULT_RETRO.items():
        for rule in rules:
            assert (
                rule.pair in DEFAULT_PAIRS
            ), f"retro rule for {group} refers to unknown forward pair {rule.pair}"
            assert rule.score == DEFAULT_PAIRS[rule.pair].score
            assert rule.label == DEFAULT_PAIRS[rule.pair].label


def test_every_retro_rule_uses_known_restore_ops():
    for rules in DEFAULT_RETRO.values():
        for rule in rules:
            assert rule.restore_nucleophile in RESTORE_OPS
            assert rule.restore_electrophile in RESTORE_OPS
            assert rule.restore_nucleophile in RESTORE_COSTS
            assert rule.restore_electrophile in RESTORE_COSTS


def test_unknown_forward_pair_is_rejected():
    with pytest.raises(ReactionError):
        RetroRule("Ester", ("NotAReactivity", "Carboxyl")).resolved()


def test_rules_can_be_overridden_and_removed():
    mol = bam.read_smiles("CCCC(=O)OCCCC")
    assert AutoSplit(rules={"Ester": None}).cleavages(mol) == []

    only_acid = AutoSplit(
        rules={
            "Ester": [
                RetroRule("Ester", ("Hydroxyl", "Carboxyl"), restore_electrophile="OH")
            ]
        }
    )
    cleavages = only_acid.cleavages(mol)
    assert len(cleavages) == 1
    assert cleavages[0].rule.label == "ester"

    assert AutoSplit(replace_rules=True).cleavages(mol) == []


def test_restore_ops_build_the_expected_groups():
    """The restore ops are the existing modifiers, applied to the hydrogen the split added."""
    acyl = bam.read_smiles("CCC=O")
    C = next(
        a
        for a in acyl.get_atoms()
        if a.element == "C" and any(n.element == "O" for n in acyl.get_neighbors(a))
    )
    for op, expected in [
        ("H", "CCC=O"),
        ("OH", "CCC(=O)O"),
        ("OMe", "CCC(=O)OC"),
        ("OAc", "CCC(=O)OC(C)=O"),
    ]:
        frag = acyl.copy()
        RESTORE_OPS[op](frag, frag.get_atom(C.id))
        assert canon(frag) == canon(expected), f"restore op {op}"


# ============================================================
# Dev / visual
# ============================================================


def test__dev__gallery():
    if not base.ALLOW_VISUAL:
        pytest.skip("visual test")
    import matplotlib.pyplot as plt

    S = AutoSplit()
    for smiles in ["CCCC(=O)OCCCC", "CCCCOCCCC", "CCCC(=O)OC(=O)CCC"]:
        mol = bam.read_smiles(smiles)
        A, B = S.apply(mol)
        bam.visual.gallery_grid([A, B, mol])
        plt.show()
