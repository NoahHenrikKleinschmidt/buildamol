"""
Sequence-guided superposition of protein structures.

The approach follows the strategy of the MatchMaker tool from UCSF Chimera/ChimeraX
(Meng et al., BMC Bioinformatics 2006, 7:339):

1. The chain sequences are aligned with Needleman-Wunsch (BLOSUM62, affine gap penalties).
2. The CA atoms of aligned residue pairs are superimposed by a least-squares (Kabsch) fit.
3. The fit is iterated, discarding the farthest pairs, until all remaining pairs lie within a cutoff.
   This focuses the fit on the conserved structural core rather than on flexible regions.
"""

from dataclasses import dataclass
from typing import Optional, Union

import numpy as np

import buildamol.core as core
import buildamol.base_classes as base_classes
from .peptides import _3to1
from .utils import __substitutions as _substitutions

__all__ = ["align", "ProteinAlignment"]

_BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""

# Index 20 is reserved for unknown residues ("X"), which score -1 against everything.
_BLOSUM62 = np.full((21, 21), -1.0)
_BLOSUM62[:20, :20] = np.array(_BLOSUM62_ROWS.split(), dtype=float).reshape(20, 20)
_AA_INDEX = {aa: i for i, aa in enumerate(_BLOSUM62_ORDER)}


@dataclass
class ProteinAlignment:
    """
    The result of a protein superposition.

    Attributes
    ----------
    reference_chain : Chain
        The chain of the reference protein that was used for the fit.
    mobile_chain : Chain
        The chain of the mobile protein that was used for the fit.
    sequence_score : float
        The score of the pairwise sequence alignment.
    pairs : list
        The (reference, mobile) residue pairs of the sequence alignment.
    core_pairs : list
        The residue pairs that remained after iterative pruning and that were used for the final fit.
    rmsd : float
        The CA RMSD over the core pairs.
    full_rmsd : float
        The CA RMSD over all aligned pairs after the final fit.
    rotation : np.ndarray
        The 3x3 rotation matrix that was applied to the mobile protein.
    translation : np.ndarray
        The translation vector that was applied after the rotation (x' = R @ x + t).
    """

    reference_chain: base_classes.Chain
    mobile_chain: base_classes.Chain
    sequence_score: float
    pairs: list
    core_pairs: list
    rmsd: float
    full_rmsd: float
    rotation: np.ndarray
    translation: np.ndarray

    def __repr__(self):
        return (
            f"ProteinAlignment({self.reference_chain.id} <- {self.mobile_chain.id}, "
            f"core={len(self.core_pairs)}/{len(self.pairs)} pairs, "
            f"rmsd={self.rmsd:.3f}, full_rmsd={self.full_rmsd:.3f})"
        )


def align(
    a: core.Molecule,
    b: core.Molecule,
    reference_chain: Union[str, base_classes.Chain] = None,
    mobile_chain: Union[str, base_classes.Chain] = None,
    cutoff: Optional[float] = 2.0,
    gap_open: float = 12.0,
    gap_extend: float = 1.0,
    return_info: bool = False,
):
    """
    Align two proteins. The second (b) is aligned to the first (a) in-place.

    The alignment works like ChimeraX's MatchMaker: residues are paired by a
    sequence alignment, the CA atoms of paired residues are superimposed, and
    the fit is iteratively refined to ignore poorly matching (e.g. flexible) regions.
    The entire molecule b (including other chains and ligands) is moved as a rigid body.

    Parameters
    ----------
    a : core.Molecule
        The reference protein.
    b : core.Molecule
        The protein to align to the reference.
    reference_chain : str or Chain, optional
        The chain (or chain id) in a to use. By default, the chain pair (one chain from a, one from b)
        with the highest sequence alignment score is used.
    mobile_chain : str or Chain, optional
        The chain (or chain id) in b to use. By default, see reference_chain.
    cutoff : float, optional
        The distance cutoff (in Angstrom) for iterative pruning. In each cycle, the farthest pairs are
        dropped (the lesser of 10% of all pairs or half of the pairs beyond the cutoff) and the fit is
        repeated until no pair is farther apart than the cutoff. Set to None to fit all pairs once.
    gap_open : float
        The penalty for opening a gap in the sequence alignment.
    gap_extend : float
        The penalty for each additional position of a gap. Gaps at the sequence ends are not penalized.
    return_info : bool
        If True, also return a ProteinAlignment object describing the fit.

    Returns
    -------
    core.Molecule or tuple
        The aligned molecule b, or a tuple (b, ProteinAlignment) if return_info is True.
    """
    ref_chains = _candidate_chains(a, reference_chain, "reference")
    mob_chains = _candidate_chains(b, mobile_chain, "mobile")

    best = None
    for ref_chain, ref_residues in ref_chains:
        for mob_chain, mob_residues in mob_chains:
            score, index_pairs = _needleman_wunsch(
                _sequence(ref_residues),
                _sequence(mob_residues),
                gap_open,
                gap_extend,
            )
            if best is None or score > best[0]:
                best = (score, index_pairs, ref_chain, ref_residues, mob_chain, mob_residues)

    score, index_pairs, ref_chain, ref_residues, mob_chain, mob_residues = best
    pairs = [(ref_residues[i], mob_residues[j]) for i, j in index_pairs]
    if len(pairs) < 3:
        raise ValueError(
            f"Only {len(pairs)} residues could be paired by sequence alignment; at least 3 are required."
        )

    ref_coords = np.array([r.get_atom("CA").coord for r, _ in pairs], dtype=float)
    mob_coords = np.array([m.get_atom("CA").coord for _, m in pairs], dtype=float)

    keep = np.arange(len(pairs))
    while True:
        rotation, translation = _kabsch(mob_coords[keep], ref_coords[keep])
        moved = mob_coords[keep] @ rotation.T + translation
        dists = np.linalg.norm(moved - ref_coords[keep], axis=1)
        if cutoff is None:
            break
        n_far = int(np.sum(dists > cutoff))
        if n_far == 0:
            break
        n_drop = max(1, min(len(keep) // 10, n_far // 2))
        if len(keep) - n_drop < 3:
            break
        keep = keep[np.argsort(dists)[: len(keep) - n_drop]]
        keep.sort()

    atoms = list(b.get_atoms())
    coords = np.array([atom.coord for atom in atoms], dtype=float)
    coords = coords @ rotation.T + translation
    for atom, coord in zip(atoms, coords):
        atom.coord = coord

    if not return_info:
        return b

    all_moved = mob_coords @ rotation.T + translation
    info = ProteinAlignment(
        reference_chain=ref_chain,
        mobile_chain=mob_chain,
        sequence_score=float(score),
        pairs=pairs,
        core_pairs=[pairs[i] for i in keep],
        rmsd=_rmsd(all_moved[keep], ref_coords[keep]),
        full_rmsd=_rmsd(all_moved, ref_coords),
        rotation=rotation,
        translation=translation,
    )
    return b, info


def _one_letter(residue) -> str:
    name = residue.resname.upper()
    name = _substitutions.get(name, name)
    return _3to1.get(name, "X")


def _is_amino_acid(residue) -> bool:
    name = residue.resname.upper()
    return name in _3to1 or name in _substitutions


def _sequence(residues) -> str:
    return "".join(_one_letter(r) for r in residues)


def _protein_residues(chain) -> list:
    """Amino acid residues of a chain that carry a CA atom, in chain order."""
    return [
        r
        for r in chain.get_residues()
        if _is_amino_acid(r) and r.get_atom("CA") is not None
    ]


def _candidate_chains(mol, chain, role: str) -> list:
    if chain is None:
        chains = list(mol.get_chains())
    else:
        if not isinstance(chain, base_classes.Chain):
            matches = [c for c in mol.get_chains() if c.id == chain]
            if not matches:
                raise ValueError(f"No chain with id '{chain}' in the {role} molecule.")
            chain = matches[0]
        chains = [chain]

    candidates = [(c, _protein_residues(c)) for c in chains]
    candidates = [(c, residues) for c, residues in candidates if len(residues) >= 3]
    if not candidates:
        raise ValueError(
            f"No protein chain with at least 3 CA-bearing residues found in the {role} molecule."
        )
    return candidates


def _needleman_wunsch(seq_a: str, seq_b: str, gap_open: float, gap_extend: float):
    """
    Global (Needleman-Wunsch) alignment with affine gaps (Gotoh) and free end gaps.
    A gap of length L costs gap_open + (L - 1) * gap_extend.

    Returns
    -------
    score : float
        The alignment score.
    pairs : list
        The (i, j) indices of aligned (non-gap) positions in seq_a and seq_b.
    """
    n, m = len(seq_a), len(seq_b)
    idx_a = np.array([_AA_INDEX.get(c, 20) for c in seq_a])
    idx_b = np.array([_AA_INDEX.get(c, 20) for c in seq_b])
    subst = _BLOSUM62[np.ix_(idx_a, idx_b)]

    neg = -np.inf
    # M: residue pair, X: residue of a against a gap, Y: residue of b against a gap
    M = np.full((n + 1, m + 1), neg)
    X = np.full((n + 1, m + 1), neg)
    Y = np.full((n + 1, m + 1), neg)
    M[0, 0] = 0.0
    X[1:, 0] = 0.0  # leading gaps are free
    Y[0, 1:] = 0.0

    # traceback pointers: predecessor state of M (0=M, 1=X, 2=Y), and whether X/Y extended a gap
    M_from = np.zeros((n + 1, m + 1), dtype=np.int8)
    X_ext = np.zeros((n + 1, m + 1), dtype=bool)
    Y_ext = np.zeros((n + 1, m + 1), dtype=bool)

    offsets = np.arange(1, m + 1) * gap_extend
    for i in range(1, n + 1):
        prev = np.stack([M[i - 1, :-1], X[i - 1, :-1], Y[i - 1, :-1]])
        M_from[i, 1:] = np.argmax(prev, axis=0)
        M[i, 1:] = prev.max(axis=0) + subst[i - 1]

        x_open = np.maximum(M[i - 1, 1:], Y[i - 1, 1:]) - gap_open
        x_extend = X[i - 1, 1:] - gap_extend
        X_ext[i, 1:] = x_extend > x_open
        X[i, 1:] = np.maximum(x_open, x_extend)

        # Y depends on its own row; Y[j] = max_{k<j}(open_k + k*ext) - j*ext,
        # with open_k the gap opened right after column k (Y[i, 0] is -inf for i > 0).
        y_open = np.maximum(M[i, :-1], X[i, :-1]) - gap_open
        best = np.maximum.accumulate(y_open + offsets - gap_extend)
        Y[i, 1:] = best - offsets + gap_extend
        Y_ext[i, 2:] = Y[i, 1:-1] - gap_extend > y_open[1:]

    # trailing gaps are free: the alignment may end anywhere on the last row or column
    states = np.stack([M, X, Y])
    last_row = states[:, n, :].max(axis=0)
    last_col = states[:, :, m].max(axis=0)
    if last_row.max() >= last_col.max():
        i, j = n, int(np.argmax(last_row))
    else:
        i, j = int(np.argmax(last_col)), m
    score = float(states[:, i, j].max())
    state = int(np.argmax(states[:, i, j]))

    pairs = []
    while i > 0 and j > 0:
        if state == 0:
            pairs.append((i - 1, j - 1))
            state = int(M_from[i, j])
            i, j = i - 1, j - 1
        elif state == 1:
            if X_ext[i, j]:
                state = 1
            else:
                state = 0 if M[i - 1, j] >= Y[i - 1, j] else 2
            i -= 1
        else:
            if Y_ext[i, j]:
                state = 2
            else:
                state = 0 if M[i, j - 1] >= X[i, j - 1] else 1
            j -= 1
    pairs.reverse()
    return score, pairs


def _kabsch(mobile: np.ndarray, reference: np.ndarray):
    """
    Least-squares rigid superposition of mobile onto reference.

    Returns
    -------
    rotation, translation
        Such that mobile @ rotation.T + translation best matches reference.
    """
    mob_center = mobile.mean(axis=0)
    ref_center = reference.mean(axis=0)
    H = (mobile - mob_center).T @ (reference - ref_center)
    U, _, Vt = np.linalg.svd(H)
    # correct for an improper rotation (reflection)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d if d != 0 else 1.0])
    rotation = Vt.T @ D @ U.T
    translation = ref_center - mob_center @ rotation.T
    return rotation, translation


def _rmsd(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((x - y) ** 2, axis=1))))
