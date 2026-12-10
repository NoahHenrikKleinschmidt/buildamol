"""
Retrosynthetic fragmentation: the inverse of `buildamol.core.autoreact.AutoReact`.

`AutoReact` connects two molecules by creating the bond that some pairing rule describes, deleting each
site's leaving group in the process. `AutoSplit` does the reverse: it finds bonds that a rule could
have formed, cuts them, and keeps the resulting fragments, while restoring parts of plausible functional groups that might have been involved in forming the broken bond.
The result is a pair of fragments that carry real functional groups (e.g. when splitting an ester the fragments are an acid and an alcohol rather than an aldehyde and an alcohol).

Although it will depend on the pairing tables used in the end, by default `AutoSplit` should produce fragments, that if reconnected with `AutoReact`, recreate the original molecule:
that is, for any molecule `mol`:

.. code-block:: python

    A, B = AutoSplit.default.apply(mol)
    AutoReact.default(A, B)  # == mol

Because several different reactions can produce the same bond, one bond usually has several
retrosynthetic readings (an ester C-O bond comes from an acid plus an alcohol, but also from an ester
plus an alcohol, and so on, you remember the chemistry...or not).
Hence, mirroring `AutoReact.candidates`, `AutoSplit` comes with `cleavages` that enumerate possible bonds to cut and the corresponding retrosynthetic interpretations.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Tuple
import logging

from buildamol.core.autoreact import DEFAULT_PAIRS
from buildamol.core import modifiers as _modifiers
from buildamol.structural.reactivity import (
    Perception,
    ReactionError,
    _default_ordered,
    order_reactivities,
)

logger = logging.getLogger(__name__)

__all__ = [
    "AutoSplit",
    "RetroRule",
    "Cleavage",
    "DEFAULT_RETRO",
    "RESTORE_OPS",
    "autosplit",
    "add_retro_rule",
    "restore_op",
]


# ------------------------------------------------------------------
# Restore operations
# ------------------------------------------------------------------

RESTORE_OPS: Dict[str, callable] = {}
"""
The registry of restore operations: name -> function(fragment, atom) -> None.

Each operation re-attaches the leaving group that a forward reaction deleted at a site. It is applied to
a freshly cut fragment whose bonder carries the hydrogen that `split_at_bond` added, and replaces that
hydrogen with the group in question. `"H"` is therefore a no-op.
"""

RESTORE_COSTS: Dict[str, int] = {}
"""
The number of heavy atoms each restore operation invents, i.e. atoms that the fragment did not inherit
from the parent molecule. Used to penalize elaborate disconnections (see `AutoSplit`).
"""


def restore_op(name: str, invents: int = 0):
    """
    Register a restore operation under a name (decorator).

    The decorated function takes a fragment `Molecule` and the `Atom` the bond was cut at, and modifies
    the fragment in place.

    Parameters
    ----------
    name : str
        The name to register the operation under (used in `RetroRule`).
    invents : int
        The number of heavy atoms the operation adds to the fragment.
    """

    def decorator(func):
        RESTORE_OPS[name] = func
        RESTORE_COSTS[name] = invents
        return func

    return decorator


def _first_hydrogen(mol, atom):
    """The lowest-serial hydrogen on an atom (the one `split_at_bond` added, by construction)"""
    H = sorted(mol.get_hydrogens(atom), key=lambda a: a.serial_number)
    if not H:
        raise ReactionError(
            f"No hydrogen on {atom.id} to replace while restoring a leaving group"
        )
    return H[0]


@restore_op("H")
def _restore_H(mol, atom):
    """Nothing to do: `split_at_bond` already capped the bonder with a hydrogen."""
    return mol


@restore_op("OH", invents=1)
def _restore_OH(mol, atom):
    """A hydroxyl: turns an acyl carbon into a carboxylic acid and an sp3 carbon into an alcohol."""
    _modifiers.hydroxylate(
        mol, atom, delete=_first_hydrogen(mol, atom), as_new_residue=False
    )
    return mol


@restore_op("OMe", invents=2)
def _restore_OMe(mol, atom):
    """A methoxy group: turns an acyl carbon into a methyl ester and an sp3 carbon into a methyl ether."""
    _restore_OH(mol, atom)
    O = _new_oxygen(mol, atom)
    _modifiers.methylate(mol, O, delete=_first_hydrogen(mol, O), as_new_residue=False)
    return mol


@restore_op("OAc", invents=4)
def _restore_OAc(mol, atom):
    """An acetoxy group: turns an acyl carbon into a (mixed) anhydride."""
    _restore_OH(mol, atom)
    O = _new_oxygen(mol, atom)
    _modifiers.acetylate(mol, O, delete=_first_hydrogen(mol, O), as_new_residue=False)
    return mol


@restore_op("Br", invents=1)
def _restore_Br(mol, atom):
    """A bromide: turns a carbon into an alkyl bromide."""
    _modifiers.halogenate(
        mol,
        atom,
        halogen="Br",
        delete=_first_hydrogen(mol, atom),
        as_new_residue=False,
    )
    return mol


def _new_oxygen(mol, atom):
    """The singly bonded oxygen that was just attached to an atom"""
    O = [
        n
        for n in mol.get_neighbors(atom)
        if n.element.upper() == "O" and mol.get_bond(atom, n).order == 1
    ]
    if not O:
        raise ReactionError(f"No singly bonded oxygen found on {atom.id}")
    return max(O, key=lambda a: a.serial_number)


# ------------------------------------------------------------------
# Rules
# ------------------------------------------------------------------


@dataclass(frozen=True)
class RetroRule:
    """
    How to invert one forward reaction into a cleavable bond.

    A rule says: a bond of the group `group` may have been formed by the pairing rule `pair`; to undo it,
    cut the bond and restore `restore_nucleophile` at the atom that acted as the nucleophile and
    `restore_electrophile` at the atom that acted as the electrophile.

    Attributes
    ----------
    group : str
        The name of the reactivity that recognizes the bond in the *product* (e.g. "Ester").
    bond : str
        The tag of the bond within the group that this rule applies to, as `Reactivity.match_autosplit`
        reports it. `"leaving"` (the default) is the bond between an electrophilic bonder and its leaving
        group, which is the only one most groups have.
    pair : tuple of str
        The `(nucleophile, electrophile)` key of the forward rule in `autoreact.DEFAULT_PAIRS`.
    restore_nucleophile, restore_electrophile : str
        Names of restore operations in `RESTORE_OPS`.
    electrophile_first : bool
        Whether the first atom of the detected bond is the electrophile. Reactivities report their
        cleavable bonds as `(bonder, leaving_atom)` of an electrophilic site, so this is True for rules
        that invert an acylation / alkylation at that bonder, and False for rules that invert an attack
        *by* that atom.
    label : str
        A human readable name of the forward reaction (defaults to the forward rule's label).
    score : float
        The plausibility of this reading (defaults to the forward rule's score).
    """

    group: str
    pair: Tuple[str, str]
    bond: str = "leaving"
    restore_nucleophile: str = "H"
    restore_electrophile: str = "H"
    electrophile_first: bool = True
    label: str = None
    score: float = None

    @property
    def invents(self) -> int:
        """The number of heavy atoms this rule invents across both fragments"""
        return RESTORE_COSTS.get(self.restore_nucleophile, 0) + RESTORE_COSTS.get(
            self.restore_electrophile, 0
        )

    @property
    def forward(self):
        """The forward `PairRule` this rule inverts (None if the pair is not in the default table)"""
        return DEFAULT_PAIRS.get(self.pair)

    def resolved(self) -> "RetroRule":
        """A copy with `label` and `score` filled in from the forward rule where they are not set"""
        if self.label is not None and self.score is not None:
            return self
        fwd = self.forward
        if fwd is None:
            raise ReactionError(
                f"Retro rule for {self.group} refers to the unknown forward pair {self.pair}"
            )
        return RetroRule(
            self.group,
            self.pair,
            self.bond,
            self.restore_nucleophile,
            self.restore_electrophile,
            self.electrophile_first,
            self.label if self.label is not None else fwd.label,
            self.score if self.score is not None else fwd.score,
        )


def _retro(*rules) -> Dict[str, List[RetroRule]]:
    out = {}
    for rule in rules:
        out.setdefault(rule.group, []).append(rule.resolved())
    return out


DEFAULT_RETRO: Dict[str, List[RetroRule]] = _retro(
    # --- esters -----------------------------------------------------
    # the acyl-oxygen bond: an acylation of an alcohol
    RetroRule("Ester", ("Hydroxyl", "Carboxyl"), restore_electrophile="OH"),
    # NOTE: ("Hydroxyl", "Anhydride") is deliberately absent. Restoring an *acetic* mixed anhydride
    # makes the disconnection ambiguous: the rebuilt anhydride has two different acyl carbons of equal
    # rule score, so AutoReact may acylate with the wrong one. It needs a restore op that builds the
    # symmetric anhydride of the fragment's own acyl group. The "OAc" op itself is registered and works.
    RetroRule("Ester", ("Hydroxyl", "Ester"), restore_electrophile="OMe"),
    # the alkyl-oxygen bond: an alkylation of a carboxylate (the acid is the nucleophile here)
    RetroRule(
        "Ester",
        ("Carboxyl", "AlkylHalide"),
        bond="alkyl",
        restore_nucleophile="H",
        restore_electrophile="Br",
        electrophile_first=False,
    ),
    # --- ethers -----------------------------------------------------
    RetroRule("Ether", ("Hydroxyl", "AlkylHalide"), restore_electrophile="Br"),
    RetroRule("Ether", ("Hydroxyl", "Hydroxyl"), restore_electrophile="OH"),
    RetroRule("Ether", ("Hydroxyl", "Ether"), restore_electrophile="OMe"),
    # --- anhydrides -------------------------------------------------
    RetroRule("Anhydride", ("Carboxyl", "Carboxyl"), restore_electrophile="OH"),
    # --- amides -----------------------------------------------------
    # the acyl-nitrogen bond: an acylation of an amine
    RetroRule("Amide", ("Amine", "Carboxyl"), restore_electrophile="OH"),
    RetroRule("Amide", ("Amine", "Ester"), restore_electrophile="OMe"),
    # NOTE: ("Amine", "Anhydride") is left out for the same reason as ("Hydroxyl", "Anhydride") above.
    # the nitrogen-alkyl bond: an N-alkylation of the amide
    RetroRule(
        "Amide",
        ("Amide", "AlkylHalide"),
        bond="alkyl",
        restore_electrophile="Br",
        electrophile_first=False,
    ),
    # --- thioesters -------------------------------------------------
    # the acyl-sulfur bond: an acylation of a thiol
    RetroRule("Thioester", ("Thiol", "Carboxyl"), restore_electrophile="OH"),
    RetroRule("Thioester", ("Thiol", "Ester"), restore_electrophile="OMe"),
    # NOTE: the sulfur-alkyl bond is detected (`Thioester` inherits `Ester.match_autosplit`) but has no
    # rule: cutting it leaves a thioacid, and `Thiol.match` rejects those, so no forward reaction of the
    # table can put the bond back. ("Thiol", "Anhydride") is left out as the other anhydrides are.
    # --- sulfides ---------------------------------------------------
    RetroRule("Sulfide", ("Thiol", "AlkylHalide"), restore_electrophile="Br"),
    RetroRule("Sulfide", ("Thiol", "Hydroxyl"), restore_electrophile="OH"),
    RetroRule("Sulfide", ("Thiol", "Ether"), restore_electrophile="OMe"),
    # --- amines -----------------------------------------------------
    RetroRule(
        "Amine",
        ("Amine", "AlkylHalide"),
        bond="alkyl",
        restore_electrophile="Br",
        electrophile_first=False,
    ),
    RetroRule(
        "Amine",
        ("Amine", "Hydroxyl"),
        bond="alkyl",
        restore_electrophile="OH",
        electrophile_first=False,
    ),
)
"""
The default retrosynthesis table: reactivity name -> list of `RetroRule`.

Scores and labels are taken from the corresponding forward rules in `autoreact.DEFAULT_PAIRS`, so the two
tables cannot drift apart. Currently covers the oxygen linkages (ester, ether, anhydride), the nitrogen
ones (amide, amine) and the sulfur ones (thioester, sulfide).
"""


def add_retro_rule(rule: RetroRule):
    """
    Add a rule to the default retrosynthesis table.

    Parameters
    ----------
    rule : RetroRule
        The rule to add.
    """
    DEFAULT_RETRO.setdefault(rule.group, []).append(rule.resolved())
    AutoSplit.default = AutoSplit()


# ------------------------------------------------------------------
# Cleavages
# ------------------------------------------------------------------


@dataclass(frozen=True)
class Cleavage:
    """
    One retrosynthetic reading of one bond.

    Attributes
    ----------
    score : float
        The total score (rule score plus a bonus for an even split, minus penalties).
    rule : RetroRule
        The rule that is being inverted.
    nucleophile, electrophile : Atom
        The atoms of the cut bond that acted as nucleophile and electrophile in the forward reaction.
    heavy : tuple of int
        The number of heavy atoms on the nucleophile's and the electrophile's side.
    """

    score: float
    rule: RetroRule
    nucleophile: "base_classes.Atom"
    electrophile: "base_classes.Atom"
    heavy: Tuple[int, int] = (0, 0)
    _mol: object = field(default=None, repr=False, compare=False)

    @property
    def balance(self) -> float:
        """How evenly the bond splits the molecule (1 = both fragments are the same size)"""
        a, b = self.heavy
        return min(a, b) / max(a, b) if max(a, b) else 0.0

    def apply(self, mol: "core.Molecule" = None) -> tuple:
        """
        Perform the cleavage.

        Parameters
        ----------
        mol : Molecule, optional
            The molecule to cut. Defaults to the one the cleavage was detected on.

        Returns
        -------
        tuple
            The two fragments, nucleophile side first.
        """
        mol = mol if mol is not None else self._mol
        if mol is None:
            raise ReactionError("No molecule to cleave")
        n_id = (self.nucleophile.id, self.nucleophile.serial_number)
        e_id = (self.electrophile.id, self.electrophile.serial_number)
        A, B = mol.split_at_bond(
            self.nucleophile, self.electrophile, add_hydrogens=True
        )
        # split_at_bond returns the ancestor side first, which is the nucleophile's side by construction
        # of the atom order passed above
        n_atom = _find_atom(A, n_id)
        e_atom = _find_atom(B, e_id)
        RESTORE_OPS[self.rule.restore_nucleophile](A, n_atom)
        RESTORE_OPS[self.rule.restore_electrophile](B, e_atom)
        return A, B

    def __repr__(self):
        return (
            f"Cleavage({self.rule.label or self.rule.group}, score={self.score:.3f}, "
            f"{self.nucleophile.id}-{self.electrophile.id}, heavy={self.heavy})"
        )


def _find_atom(frag, ident):
    """Re-find an atom in a fragment by id and serial number (fragments are copies)"""
    name, serial = ident
    atom = next(
        (a for a in frag.get_atoms() if a.serial_number == serial and a.id == name),
        None,
    )
    if atom is None:
        atom = next((a for a in frag.get_atoms() if a.id == name), None)
    if atom is None:
        raise ReactionError(f"Could not re-find atom {name} in the fragment")
    return atom


# ------------------------------------------------------------------
# AutoSplit
# ------------------------------------------------------------------


class AutoSplit:
    """
    Fragment a molecule at bonds that `AutoReact` could have formed, restoring the functional groups.

    Reactive groups are detected in the molecule, every cleavable bond of each group is read back through
    the retrosynthesis table, and the resulting options are scored and ranked. The ranking is
    deterministic; sample from it if you want variety (the scores are meant to be used as weights).

    Parameters
    ----------
    rules : dict, optional
        By default the built-in table is used (see `DEFAULT_RETRO`). This can be used to overwrite the
        rules of a group or add new ones. A group mapped to None is ignored.
    reactivities : list of Reactivity, optional
        The reactivities to consider. By default `buildamol.structural.reactivity.default_reactivities()`.
    replace_rules : bool
        If True, `rules` replaces the default table instead of updating it.
    min_heavy_atoms : int
        The minimum number of heavy atoms each fragment must have (default 3). This is what keeps a
        carboxyl's own C-OH bond or a terminal methyl ether from counting as a fragmentation.
    invention_penalty : float
        How much to subtract per heavy atom that a rule has to invent (default 0.05). Forward
        reactivity is not the same as retrosynthetic preference: an anhydride acylates an alcohol more
        readily than an acid does, but disconnecting an ester to an acid plus an alcohol is the simpler
        and more useful reading than disconnecting it to an anhydride. This term expresses that
        preference for the simplest precursors. Set it to 0 to rank purely by forward reactivity.
    """

    default: "AutoSplit" = None

    def __init__(
        self,
        rules: dict = None,
        reactivities: list = None,
        replace_rules: bool = False,
        min_heavy_atoms: int = 3,
        invention_penalty: float = 0.05,
    ):
        self.rules = (
            {} if replace_rules else {k: list(v) for k, v in DEFAULT_RETRO.items()}
        )
        if rules:
            for group, group_rules in rules.items():
                if group_rules is None:
                    self.rules.pop(group, None)
                    continue
                self.rules[group] = [
                    (
                        r.resolved()
                        if isinstance(r, RetroRule)
                        else RetroRule(*r).resolved()
                    )
                    for r in group_rules
                ]
        self.reactivities = (
            order_reactivities(reactivities) if reactivities is not None else None
        )
        self.min_heavy_atoms = min_heavy_atoms
        self.invention_penalty = invention_penalty

    def _reactivities(self):
        return (
            self.reactivities if self.reactivities is not None else _default_ordered()
        )

    def bonds(self, mol: "core.Molecule") -> list:
        """
        The cleavable bonds of a molecule.

        Parameters
        ----------
        mol : Molecule

        Returns
        -------
        list
            A list of `(group_name, atom1, atom2, tag)` tuples. For the usual `"leaving"` tag atom1 is
            the electrophilic bonder of the detected group and atom2 its leaving atom.
        """
        ctx = Perception(mol)
        out = []
        seen = set()
        claimed = set()
        for reactivity in self._reactivities():
            if reactivity.centers is None:
                continue
            # claims are applied only after a reactivity is done, exactly as in a forward scan,
            # so that precedence (`supersedes`) decides which group a shared atom belongs to
            new_claims = set()
            for element in reactivity.centers:
                for atom in ctx.by_element.get(element, ()):
                    if atom in claimed:
                        continue
                    try:
                        result = reactivity.match(ctx, atom)
                    except (ReactionError, NotImplementedError):
                        result = None
                    if result is not None:
                        footprint = result[0]
                        if not claimed.isdisjoint(footprint):
                            continue
                        # claims are a forward notion, so only a forward match makes them
                        new_claims.update(footprint)
                    if reactivity.name not in self.rules:
                        continue
                    try:
                        found = reactivity.match_autosplit(ctx, atom)
                    except (ReactionError, NotImplementedError):
                        continue
                    for a, b, tag in found or ():
                        key = (frozenset((a, b)), tag)
                        if key in seen or ctx.in_ring(a, b):
                            continue
                        seen.add(key)
                        out.append((reactivity.name, a, b, tag))
            claimed |= new_claims
        return out

    def rank(self, mol: "core.Molecule", n: int = None) -> list:
        """
        All retrosynthetic readings of all cleavable bonds, best first.

        Parameters
        ----------
        mol : Molecule
        n : int, optional
            Only return the best `n` cleavages.

        Returns
        -------
        list of Cleavage
        """
        graph = mol._AtomGraph
        out = []
        for group, a, b, tag in self.bonds(mol):
            sizes = _fragment_sizes(mol, graph, a, b)
            if sizes is None:
                continue
            heavy_a, heavy_b = sizes
            if min(heavy_a, heavy_b) < self.min_heavy_atoms:
                continue
            for rule in self.rules.get(group, ()):
                if rule.bond != tag:
                    continue
                if rule.restore_nucleophile not in RESTORE_OPS:
                    continue
                if rule.restore_electrophile not in RESTORE_OPS:
                    continue
                if rule.electrophile_first:
                    e, nuc = a, b
                    heavy = (heavy_b, heavy_a)
                else:
                    e, nuc = b, a
                    heavy = (heavy_a, heavy_b)
                balance = min(heavy) / max(heavy) if max(heavy) else 0.0
                out.append(
                    Cleavage(
                        score=rule.score
                        + 0.1 * balance
                        - self.invention_penalty * rule.invents,
                        rule=rule,
                        nucleophile=nuc,
                        electrophile=e,
                        heavy=heavy,
                        _mol=mol,
                    )
                )
        out.sort(
            key=lambda c: (
                -c.score,
                -c.balance,
                c.nucleophile.serial_number,
                c.electrophile.serial_number,
                c.rule.pair,
            )
        )
        return out[:n] if n is not None else out

    def cleavages(self, mol: "core.Molecule", n: int = None) -> list:
        """
        All retrosynthetic readings of all cleavable bonds of a molecule, best first.

        Parameters
        ----------
        mol : Molecule
        n : int, optional
            Only return the best `n` cleavages.

        Returns
        -------
        list of Cleavage
        """
        return self.rank(mol, n=n)

    def best(self, mol: "core.Molecule") -> Cleavage:
        """
        The best retrosynthetic cleavage of a molecule.

        Parameters
        ----------
        mol : Molecule

        Returns
        -------
        Cleavage

        Raises
        ------
        ReactionError
            If the molecule has no cleavable bond.
        """
        found = self.rank(mol, n=1)
        if not found:
            raise ReactionError(
                f"No retrosynthetic cleavage found for {mol.id}. The molecule may have no suitable "
                "functional group, or every candidate bond is in a ring or splits off too small a fragment."
            )
        return found[0]

    def apply(self, mol: "core.Molecule", cleavage: int = 0) -> tuple:
        """
        Cleave a molecule into two fragments.

        Parameters
        ----------
        mol : Molecule
            The molecule to fragment (it is not modified; the fragments are copies).
        cleavage : int
            The rank of the cleavage to use (0 is the best).

        Returns
        -------
        tuple
            The two fragments, nucleophile side first.
        """
        if not isinstance(cleavage, int):
            raise TypeError(
                "cleavage must be the integer rank of a cleavage, not a Cleavage object. "
                "Use the Cleavage's own apply() for that."
            )
        found = self.rank(mol)
        if not found:
            raise ReactionError(f"No retrosynthetic cleavage found for {mol.id}")
        if cleavage >= len(found):
            raise IndexError(
                f"Only {len(found)} cleavages found for {mol.id}, cannot use rank {cleavage}"
            )
        chosen = found[cleavage]
        logger.info(
            "AutoSplit: %s (%s-%s, score %.3f)",
            chosen.rule.label,
            chosen.nucleophile.id,
            chosen.electrophile.id,
            chosen.score,
        )
        return chosen.apply(mol)

    def explain(self, mol: "core.Molecule", n: int = 10) -> str:
        """
        A readable table of the ranked cleavages of a molecule.

        Parameters
        ----------
        mol : Molecule
        n : int
            The number of cleavages to show.

        Returns
        -------
        str
        """
        found = self.rank(mol)
        lines = [
            f"{'#':>3}  {'reaction':30s}  {'score':>6}  {'group':10s}  "
            f"{'bond':14s}  {'restore N':10s}  {'restore E':10s}  heavy"
        ]
        for i, c in enumerate(found[:n]):
            lines.append(
                f"{i:>3}  {c.rule.label or '':30s}  {c.score:6.3f}  {c.rule.group:10s}  "
                f"{c.nucleophile.id + '-' + c.electrophile.id:14s}  "
                f"{c.rule.restore_nucleophile:10s}  {c.rule.restore_electrophile:10s}  "
                f"{c.heavy[0]}/{c.heavy[1]}"
            )
        if len(found) > n:
            lines.append(f"... and {len(found) - n} more")
        if not found:
            lines.append("  (no cleavable bond found)")
        return "\n".join(lines)

    def __call__(self, mol, **kwargs):
        return self.apply(mol, **kwargs)

    def __repr__(self):
        n = sum(len(v) for v in self.rules.values())
        return f"AutoSplit(groups={len(self.rules)}, rules={n})"


def _fragment_sizes(mol, graph, a, b):
    """
    The number of heavy atoms on either side of a bond (a's side first), or None if the bond is in a ring.
    """
    seen = {a}
    stack = [a]
    heavy_a = 0
    while stack:
        current = stack.pop()
        if current.element.upper() != "H":
            heavy_a += 1
        for n in graph.adj[current]:
            if n is b and current is a:
                continue
            if n is b:
                return None  # a ring: b is reachable without using the bond
            if n not in seen:
                seen.add(n)
                stack.append(n)
    heavy_total = sum(1 for atom in mol.get_atoms() if atom.element.upper() != "H")
    return heavy_a, heavy_total - heavy_a


AutoSplit.default = AutoSplit()


def autosplit(mol: "core.Molecule", cleavage: int = 0) -> tuple:
    """
    Fragment a molecule retrosynthetically using the default settings.

    Parameters
    ----------
    mol : Molecule
        The molecule to fragment.
    cleavage : int
        The rank of the cleavage to use (0 is the best).

    Returns
    -------
    tuple
        The two fragments, nucleophile side first.
    """
    return AutoSplit.default.apply(mol, cleavage=cleavage)
