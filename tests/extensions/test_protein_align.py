import numpy as np
import pytest

from buildamol.extensions.bio.proteins import peptide
from buildamol.extensions.bio.proteins.align import (
    _BLOSUM62,
    _needleman_wunsch,
    align,
)

SEQ = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"


def _random_transform(mol, seed=0):
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    t = rng.normal(scale=15.0, size=3)
    for atom in mol.get_atoms():
        atom.coord = q @ atom.coord + t
    return mol


def _ca_coords(mol, residue_numbers):
    return np.array([mol.get_residue(i).get_atom("CA").coord for i in residue_numbers])


@pytest.fixture(scope="module")
def reference():
    return peptide(SEQ)


def test_blosum62_is_symmetric():
    assert np.array_equal(_BLOSUM62, _BLOSUM62.T)


def test_needleman_wunsch_handles_deletion_and_free_end_gaps():
    a = "MKTAYIAKQRQISFVKSHF"
    b = "AYIAKQISFVKSHFGGG"  # N-terminal truncation, internal deletion, C-terminal extension
    _, pairs = _needleman_wunsch(a, b, 12.0, 1.0)
    aligned = [(a[i], b[j]) for i, j in pairs]
    assert all(x == y for x, y in aligned)
    assert len(pairs) == 14
    assert pairs[0] == (3, 0)


def test_align_recovers_rigid_transform(reference):
    mobile = _random_transform(reference.copy())
    _, info = align(reference, mobile, return_info=True)

    assert np.allclose(mobile.get_coords(), reference.get_coords(), atol=1e-3)
    assert info.rmsd < 1e-3
    assert len(info.core_pairs) == len(SEQ)


def test_align_with_deleted_residues(reference):
    mobile = reference.copy()
    mobile.remove_residues(10, 11, 12)
    _random_transform(mobile, seed=1)

    _, info = align(reference, mobile, return_info=True)
    kept = [i for i in range(1, len(SEQ) + 1) if i not in (10, 11, 12)]
    assert len(info.pairs) == len(kept)
    assert np.allclose(_ca_coords(mobile, kept), _ca_coords(reference, kept), atol=1e-3)


def test_align_ignores_flexible_region_through_pruning(reference):
    mobile = reference.copy()
    loop = range(14, 19)
    for i in loop:
        for atom in mobile.get_residue(i).get_atoms():
            atom.coord = atom.coord + np.array([8.0, -6.0, 5.0])
    _random_transform(mobile, seed=2)

    core = [i for i in range(1, len(SEQ) + 1) if i not in loop]

    unpruned = align(reference, mobile.copy(), cutoff=None)
    assert not np.allclose(
        _ca_coords(unpruned, core), _ca_coords(reference, core), atol=0.1
    )

    _, info = align(reference, mobile, return_info=True)
    assert np.allclose(_ca_coords(mobile, core), _ca_coords(reference, core), atol=1e-3)
    assert info.rmsd < 1e-3
    assert info.full_rmsd > 1.0
    assert all(r.serial_number not in loop for r, _ in info.core_pairs)


def test_align_raises_for_unknown_chain(reference):
    with pytest.raises(ValueError):
        align(reference, reference.copy(), reference_chain="Z")
