import logging
import math
import random as _random
from dataclasses import dataclass, replace

import numpy as np

from .base import ChainableBlock, Context
from .trace import atom_label, _callable_name
import inspect

logger = logging.getLogger(__name__)


def _softmax_choice(items, scores, temperature):
    """
    Pick one of *items* with probability proportional to ``exp(score / temperature)``.
    A temperature of 0 (or less) always picks the first item with the highest score.
    """
    if len(items) == 1 or temperature is None or temperature <= 0:
        best = max(scores)
        return next(i for i, s in zip(items, scores) if s == best)
    top = max(scores)
    if math.isinf(temperature):
        return _random.choice(items)
    weights = [math.exp((s - top) / temperature) for s in scores]
    return _random.choices(items, weights=weights, k=1)[0]


def _pick_by_param(items, param, scores=None, temperature=None):
    """
    Map an optimiser parameter in ``[0, 1]`` onto an item of a list.

    Without scores (or at an infinite temperature) every item gets an equal share of ``[0, 1]``.
    With scores, item ``i`` gets a share proportional to ``exp(score_i / temperature)``, so a
    uniformly drawn parameter picks the items as often as softmax sampling at that temperature would,
    and an optimiser spends its search on the chemically likely options. The items should be ordered
    best first, so that the best option starts at ``0``. A temperature of 0 (or less) always picks the
    first item with the highest score, whatever the parameter.

    Clamped at the top rather than wrapped, matching ``Choice``. The two
    differ only at ``param == 1.0``, and there the difference matters: ``%``
    sends the top of the range back to item 0, so the highest parameter value
    an optimiser can propose selects the *first* item. That makes the last item
    unreachable for any caller that cannot propose a value strictly below 1,
    and it is silent -- a plausible item comes back either way.
    """
    if not items:
        raise ValueError("cannot pick from an empty list of items")
    if scores is None or temperature is None or math.isinf(temperature):
        return items[min(int(param * len(items)), len(items) - 1)]
    top = max(scores)
    if temperature <= 0:
        return next(i for i, s in zip(items, scores) if s == top)
    weights = [math.exp((s - top) / temperature) for s in scores]
    target = param * sum(weights)
    acc = 0.0
    for item, weight in zip(items, weights):
        acc += weight
        if target < acc:
            return item
    return items[-1]  # param == 1 (clamped, like Choice)


def _is_unmodified_copy(original, copy) -> bool:
    """Whether *copy* has the same graph as *original* (atoms in the same order, same bonds)"""
    from buildamol.structural.reactivity import _graph_signature

    if _graph_signature(original)[1:] != _graph_signature(copy)[1:]:
        return False
    return all(
        a.element == b.element for a, b in zip(original.get_atoms(), copy.get_atoms())
    )


def _heavy_atoms(mol) -> list:
    return [a for a in mol.get_atoms() if a.element.upper() != "H"]


def _bam_matches_rdkit(bam_mol, rdmol) -> bool:
    """Whether the heavy atoms of a BuildAMol molecule correspond to the atoms of an (H-stripped) rdkit molecule"""
    heavy = _heavy_atoms(bam_mol)
    if len(heavy) != rdmol.GetNumAtoms():
        return False
    if any(
        a.element.upper() != b.GetSymbol().upper()
        for a, b in zip(heavy, rdmol.GetAtoms())
    ):
        return False
    n_bonds = sum(
        1
        for b in bam_mol.get_bonds()
        if b.atom1.element.upper() != "H" and b.atom2.element.upper() != "H"
    )
    return n_bonds == rdmol.GetNumBonds()


def _rdkit_downstream(rwmol, bonder: int, start: int) -> set:
    """
    The atoms that leave together with *start* when the bond between *bonder* and *start* is broken
    (everything reachable from *start* without passing *bonder*). If *start* is part of a ring with
    *bonder* only *start* itself is returned.
    """
    seen = {start}
    stack = [start]
    while stack:
        i = stack.pop()
        for nb in rwmol.GetAtomWithIdx(i).GetNeighbors():
            j = nb.GetIdx()
            if j == bonder:
                if i != start:
                    return {start}
                continue
            if j not in seen:
                seen.add(j)
                stack.append(j)
    return seen


@dataclass
class _ReactiveState:
    """What a reactive FindLinkerAtoms leaves on a context (used by Connect)."""

    finder: "FindLinkerAtoms"
    reactor: object
    molecule: object
    signature: tuple
    linker: object
    deleter: object
    param: float
    temperature: float
    param_temperature: float = 0.1
    # rdkit-accelerated backend only: the BuildAMol molecule the sites were detected in
    # and the map from its heavy atoms to the atom indices of the rdkit molecule
    view: object = None
    index: dict = None

    def is_current(self, context) -> bool:
        """Whether the context still describes the reactive choice (the linker was not overwritten)"""
        return (
            context.sites is not None
            and self.molecule is context.molecule
            and self.linker == context.linker_atom
            and self.deleter == context.deleter_atom
        )

    def sites(self, context) -> list:
        """The context's sites, re-detected if the molecule was modified in the meantime"""
        from buildamol.structural.reactivity import _graph_signature

        if self.view is not None:
            # rdkit molecules are replaced rather than modified (checked by is_current)
            return context.sites
        if _graph_signature(context.molecule) != self.signature:
            return self.finder._reactive_sites(context.molecule, self.reactor, None)
        return context.sites


class Modify(ChainableBlock):
    """
    A modifier is a block that modifies a molecule. It has a `__call__` method that takes a molecule and returns a modified molecule.
    """

    def __init__(self, func, mol=None):
        self.func = func
        self.mol_type = mol

        # check if func needs an additional "atom" or "at_atom" argument aside from the mol
        sig = inspect.signature(func)
        self._needs_atom = any(
            p.name in ("atom", "at_atom") and p.default is inspect.Parameter.empty
            for p in sig.parameters.values()
        )

    def _trace_label(self):
        return f"Modify({_callable_name(self.func)})"

    def _call_default(self, context: Context, *args, **kwargs) -> Context:
        from rdkit.Chem import rdchem
        from buildamol.core import Molecule
        from .base import _bam_to_rdkit_2d, _rdkit_to_bam_with_embed

        mol = context.molecule
        is_bam = isinstance(mol, Molecule)
        is_rdkit = isinstance(mol, rdchem.Mol)

        if self.mol_type == "rdkit" and is_bam:
            converted = mol.to_rdkit()
            result = self._apply_func(converted, context, *args, **kwargs)
            context.molecule = (
                Molecule.from_rdkit(result)
                if isinstance(result, rdchem.Mol)
                else result
            )
        elif self.mol_type == "buildamol" and is_rdkit:
            converted = _rdkit_to_bam_with_embed(mol)
            result = self._apply_func(converted, context, *args, **kwargs)
            context.molecule = (
                _bam_to_rdkit_2d(result) if isinstance(result, Molecule) else result
            )
        else:
            context.molecule = self._apply_func(mol, context, *args, **kwargs)

        return context

    def _apply_func(self, mol, context, *args, **kwargs):
        if self._needs_atom:
            return self.func(mol, context.linker_atom, *args, **kwargs)
        return self.func(mol, *args, **kwargs)


class Random(ChainableBlock):
    """
    Randomly applies an inner block with probability *p*.

    Optimisation interface
    ----------------------
    ``n_params = 1`` — the single parameter is a float in ``[0, 1]``.
    The inner block is applied when ``param > 0.5``.

    If the inner block itself has optimisable parameters, ``Random`` includes
    them in its total so the vector length stays consistent.  When the block is
    *not* applied those parameters are still consumed from the iterator so that
    subsequent blocks remain correctly aligned.
    """

    n_params = 1  # the apply/skip trigger

    def __init__(self, block: ChainableBlock, p: float = 0.5):
        self.block = block
        self.p = p

    def total_params(self) -> int:
        return 1 + self.block.total_params()

    @property
    def param_bounds(self) -> list:
        return [(0.0, 1.0)] + self.block.param_bounds

    def _trace_label(self):
        return f"Random(p={self.p:g})"

    def _call_default(self, context: Context, *args, **kwargs) -> Context:
        param = self._next_param()
        apply = (param > 0.5) if param is not None else (_random.random() < self.p)
        self._outcome("applied" if apply else "skipped")

        if apply:
            return self.block(context, *args, **kwargs)

        # Consume the inner block's params so downstream blocks stay aligned.
        self._skip_params(self.block.total_params(), "block not applied")
        return context


class Branch(ChainableBlock):
    """
    Conditionally route the context through one of two blocks.

    Parameters
    ----------
    condition : callable
        ``condition(context) -> bool``. For convenience a callable that only
        accepts a single molecule argument is also supported — it then receives
        ``context.molecule`` instead.
    if_true : ChainableBlock
        The block to apply when the condition evaluates truthy.
    if_false : ChainableBlock, optional
        The block to apply otherwise. If None, the context is passed through
        unchanged.

    Examples
    --------
    >>> pipeline = Choice(fragments) | Branch(
    ...     lambda ctx: ctx.molecule.count_atoms() > 20,
    ...     if_true=Modify(trim),
    ...     if_false=Connect(extender),
    ... )

    Optimisation interface
    ----------------------
    Both branches contribute their parameters, laid out as
    ``[*if_true.params, *if_false.params]``. The branch that is not taken has
    its parameters consumed (but unused) so downstream blocks stay aligned.
    """

    def __init__(
        self,
        condition,
        if_true: ChainableBlock,
        if_false: ChainableBlock = None,
    ):
        if not callable(condition):
            raise TypeError("condition must be a callable taking a context")
        if not isinstance(if_true, ChainableBlock):
            raise TypeError("if_true must be a ChainableBlock")
        if if_false is not None and not isinstance(if_false, ChainableBlock):
            raise TypeError("if_false must be a ChainableBlock or None")
        self.condition = condition
        self.if_true = if_true
        self.if_false = if_false

        sig = inspect.signature(condition)
        self._condition_takes_molecule = any(
            p.name in ("mol", "molecule") for p in sig.parameters.values()
        )

    def total_params(self) -> int:
        return self.if_true.total_params() + self._false_params()

    @property
    def param_bounds(self) -> list:
        false_bounds = self.if_false.param_bounds if self.if_false is not None else []
        return self.if_true.param_bounds + false_bounds

    def _false_params(self) -> int:
        return self.if_false.total_params() if self.if_false is not None else 0

    def _evaluate_condition(self, context: Context) -> bool:
        if self._condition_takes_molecule:
            return bool(self.condition(context.molecule))
        return bool(self.condition(context))

    def _trace_label(self):
        return f"Branch({_callable_name(self.condition)})"

    def _call_default(self, context: Context, *args, **kwargs) -> Context:
        take_true = self._evaluate_condition(context)
        self._outcome(take_true)

        # Params are always consumed in the fixed order [if_true, if_false]
        # so that the vector layout does not depend on the branch taken.
        if take_true:
            context = self.if_true(context, *args, **kwargs)
            self._skip_params(self._false_params(), "if_false not taken")
        else:
            self._skip_params(self.if_true.total_params(), "if_true not taken")
            if self.if_false is not None:
                context = self.if_false(context, *args, **kwargs)
        return context


class SetAttachResidue(ChainableBlock):
    """
    Sets the attach residue of a molecule. The attach residue is the residue that will be used to attach other molecules.
    """

    def __init__(self, residue):
        self.residue = residue

    def _trace_label(self):
        return f"SetAttachResidue({_callable_name(self.residue)})"

    def _call_buildamol_native(self, context: Context, *args, **kwargs) -> Context:
        if callable(self.residue):
            attach_residue = self.residue(context.molecule, *args, **kwargs)
        else:
            attach_residue = context.molecule.get_residue(self.residue)
        context.molecule.set_attach_residue(attach_residue)
        context.attach_residue = context.molecule.get_attach_residue()
        return context

    def _call_rdkit_accelerated(self, context: Context, *args, **kwargs) -> Context:
        # Store the raw spec so SetLinkerAtoms can apply it to any bam mol it creates.
        context.attach_residue = self.residue
        bam_mol = context.bam_molecule
        if bam_mol is not None:
            if callable(self.residue):
                attach_residue = self.residue(bam_mol, *args, **kwargs)
            else:
                attach_residue = bam_mol.get_residue(self.residue)
            bam_mol.set_attach_residue(attach_residue)
        return context


class SetLinkerAtoms(ChainableBlock):
    """
    Sets the linker and deleter atoms on the context.

    ``mol`` controls what molecule type the ``link`` / ``delete`` callables
    receive:

    ``"auto"`` (default)
        Native type of the active backend — a BuildAMol ``Molecule`` in
        *buildamol-native*, an RDKit ``Mol`` in *rdkit-accelerated*.
    ``"buildamol"``
        Always pass a BuildAMol ``Molecule``.  In *rdkit-accelerated* mode a
        lightweight 2-D molecule is created on-the-fly (cheap, no 3-D embed)
        unless ``needs_conformer=True``, in which case a full ETKDGv3 embed
        is performed instead.
    ``"rdkit"``
        Always pass an RDKit ``Mol``.  In *buildamol-native* mode the bam
        molecule is stripped of Hs and conformers before being handed to the
        callable.

    ``needs_conformer`` only takes effect when ``mol="buildamol"`` in the
    *rdkit-accelerated* backend.  Set it to ``True`` when the callable needs
    physically meaningful 3-D coordinates (distance lookups, angular
    constraints …).

    In *rdkit-accelerated* mode the ``delete`` argument is always ignored
    — Hs are implicit and ``Connect`` handles valence automatically.
    """

    def __init__(self, link=None, delete=None, mol="auto", needs_conformer=False):
        self.link = link
        self.delete = delete
        self.mol_type = mol
        self.needs_conformer = needs_conformer

    def _trace_label(self):
        parts = [
            f"{key}={_callable_name(value)}"
            for key, value in (("link", self.link), ("delete", self.delete))
            if value is not None
        ]
        return f"SetLinkerAtoms({', '.join(parts)})"

    # ── mol-type resolution helpers ───────────────────────────────────────────

    def _effective_mol_type(self, context):
        """Resolve ``"auto"`` to ``"buildamol"`` or ``"rdkit"`` from context."""
        if self.mol_type != "auto":
            return self.mol_type
        from rdkit.Chem import rdchem

        return "rdkit" if isinstance(context.molecule, rdchem.Mol) else "buildamol"

    def _get_working_mol(self, context):
        """Return *(working_mol, mol_kind, bam_ref)*.

        *working_mol* — what callables receive.
        *mol_kind*    — ``"buildamol"`` or ``"rdkit"``.
        *bam_ref*     — the bam mol used to back-map atom indices when
                        ``context.molecule`` is an RDKit Mol.
        """
        from rdkit.Chem import rdchem
        from buildamol.core import Molecule

        mol_type = self._effective_mol_type(context)
        ctx_mol = context.molecule

        if mol_type == "buildamol":
            if isinstance(ctx_mol, Molecule):
                return ctx_mol, "buildamol", ctx_mol
            # rdkit context → produce a bam mol
            bam_mol = context.bam_molecule  # use cached original if available
            if bam_mol is None:
                from .base import _rdkit_to_bam_lightweight

                bam_mol = _rdkit_to_bam_lightweight(ctx_mol, self.needs_conformer)
                # Fresh mol — propagate attach_residue spec from context so
                # callables that use mol.get_attach_residue() see the right residue.
                spec = context.attach_residue
                if spec is not None:
                    if callable(spec):
                        bam_mol.set_attach_residue(spec(bam_mol))
                    else:
                        bam_mol.set_attach_residue(spec)
            return bam_mol, "buildamol", bam_mol
        else:  # "rdkit"
            if isinstance(ctx_mol, rdchem.Mol):
                return ctx_mol, "rdkit", None
            # bam context → produce a lightweight rdkit mol for the callable
            from .base import _bam_to_rdkit_2d

            return _bam_to_rdkit_2d(ctx_mol), "rdkit", ctx_mol

    def _resolve_atom(self, val, working_mol, mol_kind, *extra):
        """Resolve *val* (callable / int / str) to a raw atom in *working_mol*.

        *extra* is forwarded to callables as positional arguments after the mol
        (used for the delete callable which receives the linker atom).
        """
        if callable(val):
            return val(working_mol, *extra)
        if isinstance(val, int):
            if mol_kind == "buildamol":
                residue = getattr(working_mol, "get_attach_residue", lambda: None)()
                atom = working_mol.get_atom(val, residue=residue)
                if atom is None:
                    raise ValueError(
                        f"Atom {val} not found in molecule's attach_residue ({residue}). Double check the atom query or the specified attach residue."
                    )
                return atom
            elif mol_kind == "rdkit":
                atom = working_mol.GetAtomWithIdx(val)
                if atom is None:
                    raise ValueError(f"Atom index {val} not found in RDKit molecule")
                return atom
        # string atom name / id
        if mol_kind == "buildamol":
            residue = getattr(working_mol, "get_attach_residue", lambda: None)()
            atom = working_mol.get_atom(val, residue=residue)
            if atom is None:
                raise ValueError(
                    f"Atom {val} not found in molecule's attach_residue ({residue}). Double check the atom query or the specified attach residue."
                )
            return atom
        elif mol_kind == "rdkit":
            raise ValueError(
                f"SetLinkerAtoms: cannot resolve atom {val!r} by name in rdkit mode. "
                "Use mol='buildamol' or pass a callable."
            )

    def _to_context_linker(self, raw, mol_kind, bam_ref, context):
        """Map a raw callable result to the linker representation for *context.molecule*.

        * bam Atom  → rdkit int index  (when context.molecule is an RDKit Mol)
        * RDKit Atom → rdkit int index (when context.molecule is an RDKit Mol)
        * bam Atom  → bam Atom         (when context.molecule is a bam Molecule)
        * int        → int              (no conversion needed)
        """
        from rdkit.Chem import rdchem
        from buildamol.core import Molecule

        if isinstance(raw, int):
            if isinstance(context.molecule, Molecule):
                # int index → look up heavy atom in bam mol
                ref = bam_ref or context.molecule
                heavy = [a for a in ref.get_atoms() if a.element.upper() != "H"]
                return heavy[raw]
            return raw  # rdkit context: int is already a valid index

        if isinstance(raw, rdchem.Atom):
            idx = raw.GetIdx()
            if isinstance(context.molecule, Molecule):
                ref = bam_ref or context.molecule
                heavy = [a for a in ref.get_atoms() if a.element.upper() != "H"]
                return heavy[idx]
            return idx  # rdkit context: just the index

        # bam Atom
        if isinstance(context.molecule, rdchem.Mol):
            # map bam atom → rdkit index via heavy-atom list of bam_ref
            heavy = [a for a in bam_ref.get_atoms() if a.element.upper() != "H"]
            return heavy.index(raw)
        return raw  # bam context: return bam Atom directly

    # ── unified dispatch ──────────────────────────────────────────────────────

    def _call_default(self, context: Context, *args, **kwargs) -> Context:
        """Handles both backends — delete is suppressed in *rdkit-accelerated*."""
        from .backend import get_backend

        is_rdkit_mode = get_backend() == "rdkit-accelerated"

        working_mol, mol_kind, bam_ref = self._get_working_mol(context)
        linker_raw = None  # raw result in working_mol's space (used by delete)

        if self.link is not None:
            linker_raw = self._resolve_atom(self.link, working_mol, mol_kind)
            context.linker_atom = self._to_context_linker(
                linker_raw, mol_kind, bam_ref, context
            )

        if is_rdkit_mode:
            context.deleter_atom = None  # implicit Hs — Connect handles valence
        elif self.delete is not None:
            # Delete callables receive (mol, linker_in_working_mol) so they can
            # navigate from the linker, e.g.:
            #   _CH = lambda mol, atom: atom.get_left_hydrogen()
            del_raw = self._resolve_atom(
                self.delete,
                working_mol,
                mol_kind,
                linker_raw if linker_raw is not None else context.linker_atom,
            )
            context.deleter_atom = self._to_context_linker(
                del_raw, mol_kind, bam_ref, context
            )

        return context


class FindLinkerAtoms(ChainableBlock):
    """
    Finds a linker atom and an atom to delete.

    ``how`` parameter
    -----------------
    ``None`` / ``"reactive"`` (default)
        Chemistry-based: the reactive sites of the attach residue are detected (see
        `buildamol.structural.reactivity`) and stored on the context as ``context.sites``.
        If both contexts that are joined by a ``Connect`` carry sites, ``Connect`` chooses the
        connection using the pairing table of an `AutoReact` (e.g. an amine of one molecule is
        joined to a carboxylic acid of the other to form an amide, deleting the acid's OH).
        The linker and deleter atoms of the most reactive site (or an optimised/sampled one) are set
        on the context as well, so the block can also be used before blocks other than ``Connect``.
        **Optimisable**, ``n_params = 1``: the parameter picks the site (see Notes).
    ``"any"``
        Any H-bearing atom of the attach residue, deleting one of its hydrogens
        (the default before reactivity-based linking). **Optimisable**, ``n_params = 1``:
        the parameter is mapped to an index into the list of candidate atoms.
    ``"random"``
        Always random; ``n_params = 0`` (fixed stochastic, not optimisable).
    Any named strategy (``"highest_cip"``, …)
        Always uses that strategy; ``n_params = 0``.
    callable
        Called as ``how(molecule) -> (linker_atom, deleter_atom)``; ``n_params = 0``.

    Parameters
    ----------
    how : str or callable, optional
        The strategy (see above).
    reactor : AutoReact, optional
        Only used in reactive mode. The `AutoReact` instance whose reactivities are used to
        detect the sites. If this block prepares the *target* of a ``Connect``, its reactor also
        provides the pairing table to rank the connections. Use this to supply custom pairs::

            R = bam.AutoReact(pairs={("Amine", "Ester"): (0.95, 1, "amide")})
            core | FindLinkerAtoms(reactor=R) | Connect(fragments | FindLinkerAtoms(reactor=R))

        By default ``AutoReact.default`` is used (looked up at call time, so replacing it
        affects all pipelines as well as the ``+`` operator).
    temperature : float
        Only used in reactive mode, when no optimiser parameter is given. The default ``0`` always
        picks the best option, so a pipeline without an optimiser connects molecules exactly like
        `AutoReact` (``bam.autoreact`` / the ``+`` operator) does. A positive temperature samples sites
        and connections with probability proportional to ``exp(score / temperature)`` instead
        (``0.1`` makes an option that scores 0.1 lower about 2.7x less likely, ``float("inf")``
        samples uniformly). Note that every C-H of a molecule is an option of its own, so at
        positive temperatures many C-H fallbacks together can outweigh a single, weakly favoured
        reaction. If this block prepares the target of a ``Connect`` its temperature is used for the
        connection.
    param_temperature : float
        Only used in reactive mode, when an optimiser parameter is given. The parameter range
        ``[0, 1]`` is divided among the options in proportion to ``exp(score / param_temperature)``
        (best option first), so optimisers mostly explore chemically reasonable connections:
        a uniformly drawn parameter picks the options as often as sampling at this temperature would.
        ``float("inf")`` (or ``None``) gives every option an equal share, ``0`` always picks the best
        option. If this block prepares the target of a ``Connect`` its value is used for the connection.

    Notes
    -----
    In reactive mode the optimiser parameters of the two ``FindLinkerAtoms`` that prepare a
    ``Connect`` are used jointly: the target's parameter picks one of the target sites that can react
    with the source (ordered and weighted by their best connection), the source's parameter picks one
    of the connections of that site (best first, weighted by score). If the block is not followed by a
    ``Connect``, the parameter picks one of the residue's sites (most reactive first, weighted by
    reactivity). See ``param_temperature`` for the weighting.

    In the *rdkit-accelerated* backend the sites are detected on a BuildAMol view of the
    (H-stripped) rdkit molecule: the building block itself if the rdkit molecule is an unmodified
    conversion of it (so its sites stay cached), otherwise a cheap 2D conversion. The linker atom is
    set as an rdkit atom index and ``Connect`` removes the leaving groups and sets the bond order
    on the rdkit molecule directly, giving the same products as the *buildamol-native* backend.
    """

    _allowed_how = [
        "reactive",
        "any",
        "random",
        "highest_cip",
        "lowest_cip",
        "highest_degree",
        "lowest_degree",
        "furthest_from_center",
        "closest_to_center",
        "highest_cip_and_degree",
        "lowest_cip_and_degree",
        "amine_N",
        "hydroxyl_O",
        "carbonyl_C",
        "carboxyl_O",
        "carboxyl_C",
    ]
    _optimisable_how = (None, "reactive", "any")

    def __init__(
        self,
        how=None,
        reactor=None,
        temperature: float = 0,
        param_temperature: float = 0.1,
    ):
        self._raw_how = how  # preserve the user's original intent
        self.reactor = reactor
        self.temperature = temperature
        self.param_temperature = param_temperature

        if how in (None, "reactive", "any"):
            self.how = None  # handled inline in __call__
        elif callable(how):
            self.how = how
        elif how in self._allowed_how:
            self.how = getattr(self, f"_how_{how}")
        else:
            raise ValueError(
                f"Invalid how: {how!r}. Must be one of {self._allowed_how} or a callable."
            )

    def _trace_label(self):
        how = self._raw_how
        if how is None:
            return "FindLinkerAtoms(reactive)"
        if callable(how):
            return f"FindLinkerAtoms({_callable_name(how)})"
        return f"FindLinkerAtoms({how!r})"

    def _trace_sites(self, sites, chosen, label=lambda a: atom_label(a)):
        """Report the sites the block chose between (most reactive first)"""
        if not self._tracing:
            return
        # sites that differ only in the hydrogen they delete are shown once
        groups = {}
        for s in sorted(sites, key=lambda s: -s.score):
            key = (s.reactivity, s.bonder, round(s.score, 2))
            group = groups.setdefault(key, [0, False])
            group[0] += 1
            group[1] = group[1] or s is chosen
        shown = []
        for (reactivity, bonder, score), (count, picked) in list(groups.items())[:8]:
            text = f"{reactivity} {label(bonder)} {score:.2f}" + (
                f" x{count}" if count > 1 else ""
            )
            shown.append(f"[{text}]" if picked else text)
        more = f", … (+{len(groups) - 8})" if len(groups) > 8 else ""
        self._note(f"{len(sites)} sites: {', '.join(shown)}{more}", detail=True)

    def _trace_candidates(self, atoms, chosen, label):
        if not self._tracing:
            return
        shown = [f"[{label(a)}]" if a is chosen else label(a) for a in atoms[:12]]
        more = f", … (+{len(atoms) - 12})" if len(atoms) > 12 else ""
        self._note(f"{len(atoms)} candidates: {', '.join(shown)}{more}", detail=True)

    @property
    def is_reactive(self) -> bool:
        """Whether the block finds linkers by reactive site detection"""
        return self._raw_how in (None, "reactive")

    @property
    def n_params(self) -> int:
        return 1 if self._raw_how in self._optimisable_how else 0

    @property
    def param_bounds(self) -> list:
        # [0, 1] float maps onto the candidate (site or atom) list at call time.
        return [(0.0, 1.0)] if self._raw_how in self._optimisable_how else []

    # ── shared helpers ────────────────────────────────────────────────────────

    def _get_residue(self, molecule):
        return molecule.get_attach_residue() or molecule.residues[0]

    def _get_candidates(self, molecule):
        """H-bearing atoms in the attach residue; raises if none found."""
        residue = self._get_residue(molecule)
        atoms = [a for a in residue.get_atoms() if a.get_hydrogens()]
        if not atoms:
            raise ValueError(
                f"No atoms with hydrogen neighbours found in residue {residue}."
            )
        return atoms

    @staticmethod
    def _pick_h(linker):
        return min(linker.get_hydrogens(), key=lambda h: h.id)

    # ── named strategies (buildamol-native) ───────────────────────────────────

    def _how_random(self, molecule, *args, **kwargs):
        atoms = self._get_candidates(molecule)
        linker = _random.choice(atoms)
        deleter = _random.choice(list(linker.get_hydrogens()))
        return linker, deleter

    def _how_highest_cip(self, molecule, *args, **kwargs):
        from buildamol.structural.chirality import _cip_priority_key

        atoms = self._get_candidates(molecule)
        atoms.sort(key=_cip_priority_key, reverse=True)
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_lowest_cip(self, molecule, *args, **kwargs):
        from buildamol.structural.chirality import _cip_priority_key

        atoms = self._get_candidates(molecule)
        atoms.sort(key=_cip_priority_key)
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_highest_degree(self, molecule, *args, **kwargs):
        atoms = self._get_candidates(molecule)
        atoms.sort(
            key=lambda a: sum(1 for n in a.get_neighbors() if n.element != "H"),
            reverse=True,
        )
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_lowest_degree(self, molecule, *args, **kwargs):
        atoms = self._get_candidates(molecule)
        atoms.sort(key=lambda a: sum(1 for n in a.get_neighbors() if n.element != "H"))
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_furthest_from_center(self, molecule, *args, **kwargs):
        atoms = self._get_candidates(molecule)
        center = molecule.center_of_mass
        atoms.sort(key=lambda a: np.linalg.norm(a.coord - center), reverse=True)
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_closest_to_center(self, molecule, *args, **kwargs):
        atoms = self._get_candidates(molecule)
        center = molecule.center_of_mass
        atoms.sort(key=lambda a: np.linalg.norm(a.coord - center))
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_highest_cip_and_degree(self, molecule, *args, **kwargs):
        from buildamol.structural.chirality import _cip_priority_key

        atoms = self._get_candidates(molecule)
        atoms.sort(
            key=lambda a: (
                _cip_priority_key(a),
                sum(1 for n in a.get_neighbors() if n.element != "H"),
            ),
            reverse=True,
        )
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_lowest_cip_and_degree(self, molecule, *args, **kwargs):
        from buildamol.structural.chirality import _cip_priority_key

        atoms = self._get_candidates(molecule)
        atoms.sort(
            key=lambda a: (
                _cip_priority_key(a),
                sum(1 for n in a.get_neighbors() if n.element != "H"),
            )
        )
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_amine_N(self, molecule, *args, **kwargs):
        residue = self._get_residue(molecule)
        atoms = [
            a for a in residue.get_atoms() if a.element == "N" and a.get_hydrogens()
        ]
        if not atoms:
            raise ValueError(
                f"No amine nitrogen atoms with hydrogen neighbours found in residue {residue}."
            )
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_hydroxyl_O(self, molecule, *args, **kwargs):
        from buildamol.structural import constraints_v2 as c

        residue = self._get_residue(molecule)
        cc = c.and_(c.has_element("O"), c.has_bond_of_order_with(1, "H"))
        atoms = [a for a in residue.get_atoms() if cc(a)]
        if not atoms:
            raise ValueError(
                f"No hydroxyl oxygen atoms with hydrogen neighbours found in residue {residue}."
            )
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_carbonyl_C(self, molecule, *args, **kwargs):
        from buildamol.structural import constraints_v2 as c

        residue = self._get_residue(molecule)
        cc = c.and_(
            c.has_element("C"),
            c.has_bond_of_order_with(2, "O"),
            c.has_bond_of_order_with(1, "H"),
        )
        atoms = [a for a in residue.get_atoms() if cc(a)]
        if not atoms:
            raise ValueError(
                f"No carbonyl carbon atoms with hydrogen neighbours found in residue {residue}."
            )
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_carboxyl_O(self, molecule, *args, **kwargs):
        from buildamol.structural import constraints_v2 as c

        residue = self._get_residue(molecule)
        c_cc = c.and_(
            c.has_element("C"),
            c.has_bond_of_order_with(1, "O"),
            c.has_bond_of_order_with(2, "O"),
        )
        c_atoms = [a for a in residue.get_atoms() if c_cc(a)]
        if not c_atoms:
            raise ValueError(f"No carboxyl group found in residue {residue}.")
        oc = c.and_(
            c.has_element("O"),
            c.has_bond_of_order_with(1, "C"),
            c.has_bond_of_order_with(1, "H"),
        )
        atoms = [a for a in c_atoms[0].get_neighbors() if oc(a)]
        if not atoms:
            raise ValueError(f"No carboxyl OH oxygen found in residue {residue}.")
        linker = atoms[0]
        return linker, self._pick_h(linker)

    def _how_carboxyl_C(self, molecule, *args, **kwargs):
        from buildamol.structural import constraints_v2 as c

        residue = self._get_residue(molecule)
        cc = c.and_(
            c.has_element("C"),
            c.has_bond_of_order_with(1, "O"),
            c.has_bond_of_order_with(2, "O"),
        )
        atoms = [a for a in residue.get_atoms() if cc(a)]
        if not atoms:
            raise ValueError(f"No carboxyl carbon found in residue {residue}.")
        linker = atoms[0]
        oc = c.and_(
            c.has_element("O"),
            c.has_bond_of_order_with(1, "C"),
            c.has_bond_of_order_with(1, "H"),
        )
        deleter = next((a for a in linker.get_neighbors() if oc(a)), None)
        return linker, deleter

    # ── buildamol-native call ─────────────────────────────────────────────────

    def _get_reactor(self):
        if self.reactor is not None:
            return self.reactor
        from buildamol.core.autoreact import AutoReact

        return AutoReact.default

    def _reactive_sites(self, molecule, reactor, origin=None) -> list:
        """The reactive sites of the molecule's attach residue (detected on the full molecule and cached)."""
        from buildamol.structural.reactivity import SiteMap

        if (
            reactor.cache
            and origin is not None
            and origin is not molecule
            and SiteMap.lookup(molecule, reactor.reactivities) is None
            and _is_unmodified_copy(origin, molecule)
        ):
            # detect the sites once on the building block itself and only transfer them onto its copies
            reactor.site_map(origin).copy_to(origin, molecule).store(molecule)

        residue = self._get_residue(molecule)
        return [s for s in reactor.sites(molecule) if s.bonder.parent is residue]

    def _find_reactive(self, context: Context) -> Context:
        from buildamol.structural.reactivity import _graph_signature

        molecule = context.molecule
        reactor = self._get_reactor()
        sites = self._reactive_sites(molecule, reactor, context.origin)
        if not sites:
            raise ValueError(
                f"No reactive sites found in residue {self._get_residue(molecule)}."
            )

        site, param = self._pick_site(sites)
        self._trace_sites(sites, site)
        context.linker_atom = site.bonder
        context.deleter_atom = site.deletes[0] if site.deletes else None
        context.sites = sites
        context._reactive = _ReactiveState(
            finder=self,
            reactor=reactor,
            molecule=molecule,
            signature=_graph_signature(molecule),
            linker=context.linker_atom,
            deleter=context.deleter_atom,
            param=param,
            temperature=self.temperature,
            param_temperature=self.param_temperature,
        )
        return context

    def _pick_site(self, sites):
        """Pick one of the sites (optimised or sampled); returns the site and the consumed parameter"""
        param = self._next_param()
        ranked = sorted(
            sites, key=lambda s: -s.score
        )  # stable: detection order breaks ties
        scores = [s.score for s in ranked]
        if param is not None:
            return _pick_by_param(ranked, param, scores, self.param_temperature), param
        return _softmax_choice(ranked, scores, self.temperature), param

    def _rdkit_view(self, context):
        """A BuildAMol molecule whose heavy atoms correspond to the atoms of the context's rdkit molecule"""
        bam_mol = context.bam_molecule
        if bam_mol is not None and _bam_matches_rdkit(bam_mol, context.molecule):
            # an unmodified building block: its sites stay cached on it across calls
            return bam_mol
        from .base import _rdkit_to_bam_lightweight

        # site detection only needs the bond graph, so a 2D layout is enough
        view = _rdkit_to_bam_lightweight(context.molecule)
        if not _bam_matches_rdkit(view, context.molecule):
            raise RuntimeError(
                "Could not map the rdkit molecule onto a BuildAMol molecule for site detection"
            )
        return view

    def _find_reactive_rdkit(self, context: Context) -> Context:
        reactor = self._get_reactor()
        view = self._rdkit_view(context)
        index = {a: i for i, a in enumerate(_heavy_atoms(view))}
        allowed = self._rdkit_allowed_indices(context)
        sites = [
            s
            for s in reactor.sites(view)
            if allowed is None or index[s.bonder] in allowed
        ]
        if not sites:
            raise ValueError("No reactive sites found in the molecule.")

        site, param = self._pick_site(sites)
        self._trace_sites(sites, site, lambda a: atom_label(index[a], context.molecule))
        context.linker_atom = index[site.bonder]
        context.deleter_atom = None  # implicit Hs — handled by Connect
        context.sites = sites
        context._reactive = _ReactiveState(
            finder=self,
            reactor=reactor,
            molecule=context.molecule,
            signature=None,
            linker=context.linker_atom,
            deleter=None,
            param=param,
            temperature=self.temperature,
            param_temperature=self.param_temperature,
            view=view,
            index=index,
        )
        return context

    def _call_buildamol_native(self, context: Context, *args, **kwargs) -> Context:
        # any other strategy overrides an earlier reactive annotation
        context.sites = None
        context._reactive = None
        if self.is_reactive:
            return self._find_reactive(context)
        if self._raw_how == "any":
            # Optimisable: map a [0,1] float onto the candidate list.
            atoms = self._get_candidates(context.molecule)
            param = self._next_param()
            if param is not None:
                linker = _pick_by_param(atoms, param)
                deleter = self._pick_h(linker)
            else:
                linker = _random.choice(atoms)
                deleter = _random.choice(list(linker.get_hydrogens()))
            self._trace_candidates(atoms, linker, atom_label)
        else:
            linker, deleter = self.how(context.molecule, *args, **kwargs)

        context.linker_atom = linker
        context.deleter_atom = deleter
        return context

    # ── RDKit candidate helpers ───────────────────────────────────────────────

    def _rdkit_allowed_indices(self, context):
        """Return the set of rdkit atom indices in the attach_residue, or None.

        Uses the bam_molecule heavy-atom list as the index bridge: heavy atom *i*
        in the bam mol equals rdkit atom *i* in the H-stripped mol produced by
        ``_bam_to_rdkit_2d``.  After ``Connect``, source atoms still occupy
        their original indices 0..n1-1, so the mapping stays valid.
        """
        bam_mol = context.bam_molecule
        if bam_mol is None:
            return None
        attach_res = bam_mol.get_attach_residue()
        if attach_res is None:
            spec = context.attach_residue
            if spec is None:
                return None
            attach_res = spec(bam_mol) if callable(spec) else bam_mol.get_residue(spec)
        heavy = [a for a in bam_mol.get_atoms() if a.element.upper() != "H"]
        res_atoms = set(attach_res.get_atoms())
        return {i for i, a in enumerate(heavy) if a in res_atoms}

    def _rdkit_get_candidates(self, mol, allowed_indices=None):
        """H-bearing non-hydrogen atoms in an RDKit Mol, scoped to *allowed_indices*."""
        candidates = [
            a for a in mol.GetAtoms() if a.GetAtomicNum() != 1 and a.GetTotalNumHs() > 0
        ]
        if allowed_indices is not None:
            candidates = [a for a in candidates if a.GetIdx() in allowed_indices]
        return candidates

    def _rdkit_how_random(self, mol, allowed_indices=None):
        atoms = self._rdkit_get_candidates(mol, allowed_indices)
        if not atoms:
            raise ValueError("No H-bearing atoms found.")
        return _random.choice(atoms).GetIdx()

    def _rdkit_how_highest_degree(self, mol, allowed_indices=None):
        atoms = self._rdkit_get_candidates(mol, allowed_indices)
        return max(atoms, key=lambda a: a.GetDegree()).GetIdx()

    def _rdkit_how_lowest_degree(self, mol, allowed_indices=None):
        atoms = self._rdkit_get_candidates(mol, allowed_indices)
        return min(atoms, key=lambda a: a.GetDegree()).GetIdx()

    def _rdkit_how_highest_cip(self, mol, allowed_indices=None):
        from rdkit.Chem import AssignStereochemistry

        AssignStereochemistry(mol, cleanIt=True, force=True)
        atoms = self._rdkit_get_candidates(mol, allowed_indices)
        return max(
            atoms, key=lambda a: int(a.GetPropsAsDict().get("_CIPRank", 0))
        ).GetIdx()

    def _rdkit_how_lowest_cip(self, mol, allowed_indices=None):
        from rdkit.Chem import AssignStereochemistry

        AssignStereochemistry(mol, cleanIt=True, force=True)
        atoms = self._rdkit_get_candidates(mol, allowed_indices)
        return min(
            atoms, key=lambda a: int(a.GetPropsAsDict().get("_CIPRank", 0))
        ).GetIdx()

    def _rdkit_how_highest_cip_and_degree(self, mol, allowed_indices=None):
        from rdkit.Chem import AssignStereochemistry

        AssignStereochemistry(mol, cleanIt=True, force=True)
        atoms = self._rdkit_get_candidates(mol, allowed_indices)
        return max(
            atoms,
            key=lambda a: (int(a.GetPropsAsDict().get("_CIPRank", 0)), a.GetDegree()),
        ).GetIdx()

    def _rdkit_how_lowest_cip_and_degree(self, mol, allowed_indices=None):
        from rdkit.Chem import AssignStereochemistry

        AssignStereochemistry(mol, cleanIt=True, force=True)
        atoms = self._rdkit_get_candidates(mol, allowed_indices)
        return min(
            atoms,
            key=lambda a: (int(a.GetPropsAsDict().get("_CIPRank", 0)), a.GetDegree()),
        ).GetIdx()

    def _rdkit_how_furthest_from_center(self, mol, allowed_indices=None):
        raise NotImplementedError(
            "'furthest_from_center' and 'closest_to_center' require 3D coordinates "
            "and are not available in the 'rdkit-accelerated' backend."
        )

    def _rdkit_how_closest_to_center(self, mol, allowed_indices=None):
        raise NotImplementedError(
            "'furthest_from_center' and 'closest_to_center' require 3D coordinates "
            "and are not available in the 'rdkit-accelerated' backend."
        )

    def _rdkit_how_amine_N(self, mol, allowed_indices=None):
        atoms = [
            a for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and a.GetTotalNumHs() > 0
        ]
        if allowed_indices is not None:
            atoms = [a for a in atoms if a.GetIdx() in allowed_indices]
        if not atoms:
            raise ValueError("No amine nitrogen with H found.")
        return atoms[0].GetIdx()

    def _rdkit_how_hydroxyl_O(self, mol, allowed_indices=None):
        atoms = [
            a for a in mol.GetAtoms() if a.GetAtomicNum() == 8 and a.GetTotalNumHs() > 0
        ]
        if allowed_indices is not None:
            atoms = [a for a in atoms if a.GetIdx() in allowed_indices]
        if not atoms:
            raise ValueError("No hydroxyl oxygen with H found.")
        return atoms[0].GetIdx()

    def _rdkit_how_carbonyl_C(self, mol, allowed_indices=None):
        from rdkit.Chem import MolFromSmarts

        patt = MolFromSmarts("[CH](=O)")
        matches = mol.GetSubstructMatches(patt)
        if allowed_indices is not None:
            matches = [m for m in matches if m[0] in allowed_indices]
        if not matches:
            raise ValueError("No carbonyl C-H found.")
        return matches[0][0]

    def _rdkit_how_carboxyl_O(self, mol, allowed_indices=None):
        from rdkit.Chem import MolFromSmarts

        patt = MolFromSmarts("[OH][C](=O)")
        matches = mol.GetSubstructMatches(patt)
        if allowed_indices is not None:
            matches = [m for m in matches if m[0] in allowed_indices]
        if not matches:
            raise ValueError("No carboxyl OH oxygen found.")
        return matches[0][0]

    def _rdkit_how_carboxyl_C(self, mol, allowed_indices=None):
        from rdkit.Chem import MolFromSmarts

        patt = MolFromSmarts("[C](=O)[OH]")
        matches = mol.GetSubstructMatches(patt)
        if allowed_indices is not None:
            matches = [m for m in matches if m[0] in allowed_indices]
        if not matches:
            raise ValueError("No carboxyl C found.")
        return matches[0][0]

    # ── rdkit-accelerated call ────────────────────────────────────────────────

    def _call_rdkit_accelerated(self, context: Context, *args, **kwargs) -> Context:
        context.sites = None
        context._reactive = None
        if self.is_reactive:
            return self._find_reactive_rdkit(context)

        mol = context.molecule
        allowed_indices = self._rdkit_allowed_indices(context)

        if self._raw_how in self._optimisable_how:
            atoms = self._rdkit_get_candidates(mol, allowed_indices)
            if not atoms:
                raise ValueError("No H-bearing atoms found in molecule.")
            param = self._next_param()
            if param is not None:
                linker_idx = _pick_by_param(atoms, param).GetIdx()
            else:
                linker_idx = _random.choice(atoms).GetIdx()
            self._trace_candidates(
                atoms, next(a for a in atoms if a.GetIdx() == linker_idx), atom_label
            )
        elif callable(self._raw_how):
            result = self.how(mol, *args, **kwargs)
            linker_idx = result[0] if isinstance(result, tuple) else result
            if hasattr(linker_idx, "GetIdx"):
                linker_idx = linker_idx.GetIdx()
        else:
            rdkit_method_name = f"_rdkit_how_{self._raw_how}"
            rdkit_method = getattr(self, rdkit_method_name, None)
            if rdkit_method is None:
                raise NotImplementedError(
                    f"Strategy '{self._raw_how}' has no rdkit-accelerated implementation."
                )
            linker_idx = rdkit_method(mol, allowed_indices)

        context.linker_atom = linker_idx
        context.deleter_atom = None  # implicit Hs — handled by Connect
        return context


def _is_reactive(context) -> bool:
    """Whether a context was prepared by a reactive FindLinkerAtoms (and not overwritten since)"""
    state = getattr(context, "_reactive", None)
    return state is not None and state.is_current(context)


class Connect(ChainableBlock):
    """
    Connects the molecule of the current context to the molecule produced by another pipeline.

    The other pipeline is run on every call and must set a linker atom (e.g. using ``FindLinkerAtoms``
    or ``SetLinkerAtoms``).

    If both contexts were prepared by ``FindLinkerAtoms`` in reactive mode (the default), the
    connection is chosen chemically: all pairs of their reactive sites are ranked using the
    pairing table of the target's `AutoReact` (see ``FindLinkerAtoms(reactor=...)``) and one is
    picked: the best one by default, otherwise optimised (see the target's ``param_temperature``)
    or sampled (see the target's ``temperature``). The bond is then
    formed with the correct leaving groups and bond order (e.g. an imine double bond).

    Otherwise (e.g. after ``SetLinkerAtoms``, a named or a callable ``FindLinkerAtoms`` strategy
    on either side) the linker and deleter atoms of the two contexts are connected as they are.

    Parameters
    ----------
    other_block : ChainableBlock
        The pipeline that produces the molecule to attach (the source).
    """

    n_params = 0
    _trace_join = True

    def __init__(self, other_block):
        self.other_block = other_block

    def _trace_bond(
        self,
        target_atom,
        source_atom,
        target_mol=None,
        source_mol=None,
        chosen=None,
        n=None,
    ):
        """Report the bond that is formed"""
        if not self._tracing:
            return
        text = f"bond {atom_label(target_atom, target_mol)}-{atom_label(source_atom, source_mol)}"
        if chosen is not None:
            order = {2: "=", 3: "#"}.get(chosen.rule.bond_order, "")
            if order:
                text = text.replace("-", order, 1)
            text += (
                f" ({chosen.rule.label or 'link'}: {chosen.target_site.reactivity} + "
                f"{chosen.source_site.reactivity}, score {chosen.score:.2f}"
                + (f", 1 of {n} options" if n else "")
                + ")"
            )
        self._note(text)

    def total_params(self) -> int:
        return self.other_block.total_params()

    @property
    def param_bounds(self) -> list:
        return self.other_block.param_bounds

    def _call_buildamol_native(self, context: Context, *args, **kwargs) -> Context:
        if context.linker_atom is None:
            raise ValueError(
                "Linker atom is not set on the current context. "
                "Use FindLinkerAtoms or SetLinkerAtoms before Connect."
            )

        # Run the other (source) pipeline independently to obtain the fragment
        # to attach. Source pipelines typically start with Choice or Compound
        # and do not need the accumulating context as input.
        other_context = self.other_block()

        if other_context.linker_atom is None:
            raise ValueError(
                "The connected pipeline did not set a linker atom. "
                "Ensure FindLinkerAtoms or SetLinkerAtoms is included in that pipeline."
            )

        if _is_reactive(context) and _is_reactive(other_context):
            return self._connect_reactive(context, other_context)

        from buildamol import core

        # Pass string IDs, not Atom objects, into the delete lists.
        # The linkage validation and the Stitcher work with copies of the source
        # molecule (copy_b=True), so original Atom objects would not match
        # the copy's atoms — causing StopIteration in the Stitcher and
        # "Linkage cannot be applied" in can_be_source.
        # When deleter_atom is None we pass None to let the linkage auto-detect
        # a hydrogen on the anchor atom (valid behaviour).
        delete_in_target = (
            [getattr(context.deleter_atom, "id", context.deleter_atom)]
            if context.deleter_atom is not None
            else None
        )
        delete_in_source = (
            [getattr(other_context.deleter_atom, "id", other_context.deleter_atom)]
            if other_context.deleter_atom is not None
            else None
        )

        link = core.linkage(
            atom1=context.linker_atom,
            atom2=other_context.linker_atom,
            delete_in_target=delete_in_target,
            delete_in_source=delete_in_source,
        )

        # Derive residue identifiers from the linker atoms so that
        # can_be_target / can_be_source search the correct residue.
        # Without this, both fall back to `attach_residue or -1` (last residue),
        # which fails when the linker is in the first residue of a multi-residue
        # source molecule (e.g. aryl+R2 where aryl is residue 0).
        # at_residue_a: Residue object is safe because copy_a=False (same model).
        # at_residue_b: seqid integer, copy-safe (copies preserve seqids).
        target_residue = context.linker_atom.parent
        source_seqid = other_context.linker_atom.parent.id[1]
        self._trace_bond(context.linker_atom, other_context.linker_atom)

        out = Context()
        # copy_a=False: keep the accumulating molecule in-place so that any
        # Atom object references held by the caller remain valid after this step.
        # copy_b=True (default): always work on a fresh copy of the source.
        out.molecule = core.connect(
            context.molecule,
            other_context.molecule,
            link,
            at_residue_a=target_residue,
            at_residue_b=source_seqid,
            copy_a=False,
            copy_b=True,
        )
        return out

    @staticmethod
    def _choose(candidates, target_state, source_state):
        """Choose one of the ranked candidates using the optimiser params or sampling"""
        temperature = target_state.temperature
        param_temperature = target_state.param_temperature
        pt, ps = target_state.param, source_state.param

        def sample(cands):
            return _softmax_choice(cands, [c.score for c in cands], temperature)

        if pt is None and ps is None:
            return sample(candidates)

        if pt is None:
            t_site = sample(candidates).target_site
        else:
            # the target sites that can react, ordered by (and weighted with) their best connection
            best = {}
            for c in candidates:
                best.setdefault(id(c.target_site), c)
            t_site = _pick_by_param(
                [c.target_site for c in best.values()],
                pt,
                [c.score for c in best.values()],
                param_temperature,
            )
        options = [c for c in candidates if c.target_site is t_site]
        if ps is None:
            return sample(options)
        return _pick_by_param(
            options, ps, [c.score for c in options], param_temperature
        )

    def _connect_reactive(self, context: Context, other_context: Context) -> Context:
        from buildamol.structural.reactivity import remap_site

        reactor = context._reactive.reactor
        target = context.molecule
        source = other_context.molecule
        chosen, n = self._rank(context, other_context, target, source)
        self._trace_bond(
            chosen.target_site.bonder, chosen.source_site.bonder, chosen=chosen, n=n
        )

        # always work on a fresh copy of the source (it may be a shared building block)
        source_copy = source.copy()
        get = dict(zip(source.get_atoms(), source_copy.get_atoms())).__getitem__
        s_site = remap_site(chosen.source_site, get)
        if chosen.target_is_electrophile:
            chosen = replace(chosen, nucleophile=s_site)
        else:
            chosen = replace(chosen, electrophile=s_site)

        # the target is modified in place (so atom references held by the caller stay valid)
        out = Context()
        out.molecule = reactor.connect(target, source_copy, chosen)
        return out

    @staticmethod
    def _rank(context: Context, other_context: Context, target, source):
        from buildamol.structural.reactivity import ReactionError

        t_state, s_state = context._reactive, other_context._reactive
        t_sites = t_state.sites(context)
        s_sites = s_state.sites(other_context)
        def varies(param):
            # whether the choice that this parameter (or its absence) controls can vary
            if param is None:  # sampled
                return t_state.temperature is not None and t_state.temperature > 0
            # mapped (uniformly if there is no parameter temperature)
            return t_state.param_temperature is None or t_state.param_temperature > 0

        deterministic = not varies(t_state.param) and not varies(s_state.param)
        candidates = t_state.reactor.rank(
            target, source, t_sites, s_sites, n=1 if deterministic else None
        )
        if not candidates:
            raise ReactionError(
                "No compatible reactive sites were found between the attach residues of the "
                f"target ({[f'{s.reactivity} {s.role}' for s in t_sites]}) and the source "
                f"({[f'{s.reactivity} {s.role}' for s in s_sites]}). Add a pair to the "
                "AutoReact used by FindLinkerAtoms(reactor=...) or set the linker atoms explicitly."
            )
        # the number of options is only meaningful if all candidates were ranked
        n = None if deterministic else len(candidates)
        return Connect._choose(candidates, t_state, s_state), n

    def _connect_reactive_rdkit(
        self, context: Context, other_context: Context
    ) -> Context:
        from rdkit import Chem

        t_state, s_state = context._reactive, other_context._reactive
        chosen, n = self._rank(context, other_context, t_state.view, s_state.view)
        self._trace_bond(
            t_state.index[chosen.target_site.bonder],
            s_state.index[chosen.source_site.bonder],
            context.molecule,
            other_context.molecule,
            chosen=chosen,
            n=n,
        )
        logger.info(
            "Connect (rdkit): %s (target %s %s -> source %s %s, score %.3f)",
            chosen.rule.label or "link",
            chosen.target_site.reactivity,
            chosen.target_site.role,
            chosen.source_site.reactivity,
            chosen.source_site.role,
            chosen.score,
        )

        mol1, mol2 = context.molecule, other_context.molecule
        n1 = mol1.GetNumAtoms()
        rw = Chem.RWMol(Chem.CombineMols(mol1, mol2))

        bonders = []
        remove = set()
        for site, state, offset in (
            (chosen.target_site, t_state, 0),
            (chosen.source_site, s_state, n1),
        ):
            bonder = state.index[site.bonder] + offset
            bonders.append(bonder)
            n_h = 0
            for d in chosen.deletes(site):
                if d.element.upper() == "H":
                    n_h += 1
                else:
                    remove |= _rdkit_downstream(rw, bonder, state.index[d] + offset)
            # hydrogens are implicit; explicitly stored ones (e.g. on aromatic N) must be consumed
            atom = rw.GetAtomWithIdx(bonder)
            explicit = atom.GetNumExplicitHs()
            if explicit and n_h:
                atom.SetNumExplicitHs(max(explicit - n_h, 0))

        bond_types = {
            1: Chem.BondType.SINGLE,
            2: Chem.BondType.DOUBLE,
            3: Chem.BondType.TRIPLE,
        }
        rw.AddBond(bonders[0], bonders[1], bond_types[chosen.rule.bond_order])
        for i in sorted(remove, reverse=True):
            rw.RemoveAtom(i)
        Chem.SanitizeMol(rw)

        out = Context()
        out.molecule = rw.GetMol()
        out.bam_molecule = self._prune_bam_molecule(
            context.bam_molecule, sorted(i for i in remove if i < n1)
        )
        return out

    @staticmethod
    def _prune_bam_molecule(bam_mol, removed: list):
        """
        Keep the bam reference of the target in sync with the rdkit atom indices
        after target atoms were removed (the building block itself is not modified).
        """
        if bam_mol is None or not removed:
            return bam_mol
        heavy = _heavy_atoms(bam_mol)
        removed = [i for i in removed if i < len(heavy)]
        if not removed:
            return bam_mol
        new = bam_mol.copy()
        new_heavy = _heavy_atoms(new)
        atoms = []
        for i in removed:
            a = new_heavy[i]
            atoms.append(a)
            atoms.extend(h for h in new.get_neighbors(a) if h.element.upper() == "H")
        new.remove_atoms(*atoms)
        return new

    def _call_rdkit_accelerated(self, context: Context, *args, **kwargs) -> Context:
        if context.linker_atom is None:
            raise ValueError(
                "Linker atom is not set on the current context. "
                "Use FindLinkerAtoms or SetLinkerAtoms before Connect."
            )

        other_context = self.other_block()

        if other_context.linker_atom is None:
            raise ValueError("The connected pipeline did not set a linker atom.")

        if _is_reactive(context) and _is_reactive(other_context):
            return self._connect_reactive_rdkit(context, other_context)

        from rdkit.Chem import RWMol, BondType, SanitizeMol
        from rdkit import Chem

        mol1 = context.molecule
        mol2 = other_context.molecule
        n1 = mol1.GetNumAtoms()

        combined = Chem.CombineMols(mol1, mol2)
        rw = RWMol(combined)

        # Consume one explicit H from each linker atom before forming the bond.
        # If RemoveHs stored removed Hs as numExplicitHs (which counts toward
        # explicit valence), not decrementing causes overvalence after AddBond.
        for _idx in (context.linker_atom, other_context.linker_atom + n1):
            _at = rw.GetAtomWithIdx(_idx)
            _nh = _at.GetNumExplicitHs()
            if _nh > 0:
                _at.SetNumExplicitHs(_nh - 1)

        self._trace_bond(context.linker_atom, other_context.linker_atom, mol1, mol2)
        rw.AddBond(
            context.linker_atom, other_context.linker_atom + n1, Chem.BondType.SINGLE
        )
        Chem.SanitizeMol(rw)

        out = Context()
        out.molecule = rw.GetMol()
        # Preserve the bam reference for the accumulating molecule so that
        # downstream SetLinkerAtoms calls can still resolve bam-style atom
        # references. Core atoms occupy indices 0..n1-1 in the combined mol —
        # the same indices as in the original bam_molecule rdkit conversion —
        # so the mapping remains valid even after the connection.
        out.bam_molecule = context.bam_molecule
        return out


class Forge(ChainableBlock):
    """
    Terminal pipeline block that materialises the molecule into a BuildAMol Molecule.

    In the ``buildamol-native`` backend the molecule is already assembled; Forge
    is a no-op unless ``optimize=True``, in which case ``mol.optimize()`` is called.

    In the ``rdkit-accelerated`` backend Forge embeds a 3-D conformer via RDKit's
    ETKDGv3, optionally minimises with MMFF, and converts to a BuildAMol Molecule.

    Parameters
    ----------
    optimize : bool
        Run a force-field minimisation after materialisation (default ``False``).
    """

    n_params = 0

    def __init__(self, optimize: bool = False):
        self.optimize = optimize

    def _trace_label(self):
        return "Forge(optimize=True)" if self.optimize else "Forge"

    def _call_buildamol_native(self, context: Context, *args, **kwargs) -> Context:
        if self.optimize:
            context.molecule.optimize(inplace=True)
        return context

    def _call_rdkit_accelerated(self, context: Context, *args, **kwargs) -> Context:
        from .base import _rdkit_to_bam_with_embed

        context.molecule = _rdkit_to_bam_with_embed(
            context.molecule, optimize=self.optimize
        )
        return context
