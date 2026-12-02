import threading

from . import trace as _tr


def _bam_to_rdkit_2d(bam_mol):
    """Convert a BuildAMol Molecule to a lightweight RDKit Mol (no conformer, implicit Hs)."""
    from rdkit import Chem
    rdmol = bam_mol.to_rdkit()
    # molecule_to_rdkit sets noImplicit=True on every atom (all Hs are explicit
    # bonds in the bam structure). RemoveHs on such a mol stores removed H atoms
    # as numExplicitHs on the parent atom instead of as implicit Hs. That means
    # atoms carry explicit-H counts that make Connect overestimate the valence
    # (e.g. C ends up with bond-valence 4 + numExplicitHs 1 = 5). Clearing the
    # flag first lets RemoveHs recalculate a proper implicit-H count instead.
    rw = Chem.RWMol(rdmol)
    for atom in rw.GetAtoms():
        atom.SetNoImplicit(False)
    rdmol = Chem.RemoveHs(rw.GetMol())
    rdmol.RemoveAllConformers()
    return rdmol


def _rdkit_to_bam_with_embed(rdmol, optimize: bool = True):
    """Embed a conformer-less RDKit Mol and convert to a BuildAMol Molecule."""
    from rdkit.Chem import AllChem
    from buildamol.core import Molecule
    rdmol_h = AllChem.AddHs(rdmol)
    AllChem.EmbedMolecule(rdmol_h, AllChem.ETKDGv3())
    if optimize:
        AllChem.MMFFOptimizeMolecule(rdmol_h)
    return Molecule.from_rdkit(rdmol_h)


def _rdkit_to_bam_lightweight(rdmol, needs_conformer: bool = False):
    """Convert an RDKit Mol to a BuildAMol Molecule without a full 3-D embed.

    Adds explicit Hs and computes a cheap 2-D layout (all z = 0), then
    delegates to ``Molecule.from_rdkit``.  The resulting Molecule supports
    all graph-based operations (``get_atom``, element/neighbour searches,
    constraint matching) but coordinates are 2-D projections, so
    distance/angle queries are not physically meaningful.

    When *needs_conformer* is ``True`` a proper ETKDGv3 conformer is generated
    instead, enabling geometry-dependent callables (distance lookups, angular
    constraints …) at the cost of a full embed.
    """
    if needs_conformer:
        return _rdkit_to_bam_with_embed(rdmol)
    from rdkit.Chem import AllChem
    from buildamol.core import Molecule
    rdmol_h = AllChem.AddHs(rdmol)
    AllChem.Compute2DCoords(rdmol_h)
    return Molecule.from_rdkit(rdmol_h)


class ChainableBlock:
    """
    A chainable block is a block that can be chained to other blocks.

    Optimisation interface
    ----------------------
    Stochastic blocks declare ``n_params`` (int) and ``param_bounds``
    (list of ``(lo, hi)`` pairs, one per param).  The ``Optimizer`` discovers
    the full parameter space by walking the pipeline tree via ``total_params()``
    and ``param_bounds``, then injects a numeric vector for each candidate via
    ``_inject_params()``.  Blocks pull values from the thread-local iterator
    with ``_next_param()``; when no vector is injected they fall back to their
    default (usually random) behaviour.

    Named-input interface
    ---------------------
    Pipelines can be called with keyword arguments to bind named molecule
    inputs at call time::

        p = Input("core") | Connect(side_chain) | Forge()
        ctx = p(core=my_molecule)

    Keywords are stored in a thread-local dict before the chain runs and
    cleared afterwards, so any block anywhere in the tree can read them via
    ``_get_input(name)``.  This is the mechanism used by ``Input`` and
    ``Compound(param=...)``.
    """

    # ── thread-local param iterator ───────────────────────────────────────────
    _param_local = threading.local()

    # ── thread-local named inputs ─────────────────────────────────────────────
    _input_local = threading.local()

    @classmethod
    def _inject_inputs(cls, inputs: dict):
        """Store a dict of named molecule inputs for the current thread."""
        existing = getattr(cls._input_local, "inputs", None) or {}
        cls._input_local.inputs = {**existing, **inputs}

    @classmethod
    def _clear_inputs(cls):
        """Remove the named inputs so the next call starts clean."""
        cls._input_local.inputs = None

    @classmethod
    def _get_input(cls, name: str):
        """Return the molecule bound to *name*, or ``None`` if not set."""
        inputs = getattr(cls._input_local, "inputs", None)
        return inputs.get(name) if inputs else None

    @classmethod
    def _inject_params(cls, values):
        """Inject a numeric parameter vector for the current thread."""
        cls._param_local.values = list(values) if values is not None else None
        cls._param_local.pos = 0

    @classmethod
    def _clear_params(cls):
        """Remove the injected vector so blocks revert to stochastic mode."""
        cls._param_local.values = None
        cls._param_local.pos = 0

    @classmethod
    def _current_params(cls):
        """The injected parameter vector of the current thread, or None."""
        return getattr(cls._param_local, "values", None)

    @classmethod
    def _take_param(cls, discarded=False, reason=None):
        values = getattr(cls._param_local, "values", None)
        if values is None:
            return None
        pos = cls._param_local.pos
        if pos >= len(values):
            return None
        cls._param_local.pos = pos + 1
        trace = _tr.active()
        if trace is not None:
            trace.consume(pos, values[pos], discarded=discarded, reason=reason)
        return values[pos]

    @classmethod
    def _next_param(cls):
        """Return the next value from the injected vector, or None."""
        return cls._take_param()

    @classmethod
    def _skip_params(cls, n: int, reason: str = None):
        """
        Consume *n* parameters without using them, so that downstream blocks stay aligned
        (e.g. the parameters of a branch that was not taken). They are shown as discarded in traces.
        """
        for _ in range(n):
            cls._take_param(discarded=True, reason=reason)

    # ── parameter-space discovery ─────────────────────────────────────────────
    n_params: int = 0

    def total_params(self) -> int:
        """Total number of optimisable scalar parameters in this block (and its sub-pipelines)."""
        return self.n_params

    @property
    def param_bounds(self) -> list:
        """List of ``(lo, hi)`` bounds, one per optimisable parameter."""
        return []

    # ── backend dispatch ──────────────────────────────────────────────────────
    def _call_backend(self, *args):
        """Dispatch to the active backend's implementation method."""
        from .backend import get_backend
        key = get_backend().replace("-", "_")
        method = getattr(self, f"_call_{key}", None) or getattr(self, "_call_default", None)
        if method is None:
            raise NotImplementedError(
                f"{type(self).__name__} does not implement backend "
                f"{get_backend()!r} and has no _call_default."
            )
        return method(*args)

    def _execute(self, *args):
        """Run the block, recording the call in the active trace."""
        trace = _tr.active()
        if trace is None:
            return self._call_backend(*args)
        node = trace.enter(self, args[0] if args else None)
        try:
            result = self._call_backend(*args)
        except BaseException as error:
            trace.fail(node, error)
            raise
        trace.exit(node, result)
        return result

    def __call__(self, *args, **kwargs):
        if kwargs:
            # Top-level call with named inputs — inject into thread-local so
            # any Input / Compound(param=...) block anywhere in the chain can
            # read them, then clear after the chain completes.
            ChainableBlock._inject_inputs(kwargs)
            try:
                return _tr.run(self, self._execute, args)
            finally:
                ChainableBlock._clear_inputs()
        return _tr.run(self, self._execute, args)

    # ── tracing ───────────────────────────────────────────────────────────────
    _trace = None
    # whether the sub-pipelines of this block produce an input of it (drawn as flowing into it)
    _trace_join = False

    def _trace_label(self) -> str:
        """A short description of the block for traces (override to show its configuration)."""
        return type(self).__name__

    def _note(self, text: str, detail: bool = False):
        """
        Report what the block did in the trace of the current run (no-op when not tracing).
        Notes are shown next to the block, details on separate lines below it.
        """
        trace = _tr.active()
        node = trace.current if trace is not None else None
        if node is not None and node.block is self:
            (node.details if detail else node.notes).append(text)

    def _outcome(self, text):
        """Report the outcome of the block (shown next to its label, e.g. the branch taken)."""
        trace = _tr.active()
        node = trace.current if trace is not None else None
        if node is not None and node.block is self:
            node.outcome = text

    @property
    def _tracing(self) -> bool:
        """Whether the current call is recorded (to skip computing notes otherwise)."""
        return _tr.active() is not None

    def trace(self):
        """
        The record of the last pipeline run this block took part in (a `Trace`), or None.

        Called on the outermost block it shows the whole run. Called on a block inside the
        pipeline it shows the run up to (and including) the last call of that block. Print it,
        or use ``.to_mermaid()`` for a flowchart; ``.failed`` is the step that raised an error.
        """
        trace = self._trace
        if trace is None or trace.pipeline is self:
            return trace
        return trace.upto(self)

    def explain(self, params=None, *, file=None, show: bool = True, **inputs):
        """
        Run the pipeline once and print what each block did.

        Errors are not raised but shown in the trace (an infeasible parameter vector is a normal
        outcome of a search).

        Parameters
        ----------
        params : sequence of float, optional
            The parameter vector to run with (e.g. one found by an optimiser). Without it the
            pipeline runs stochastically and the trace shows what was chosen.
        file : file-like, optional
            Where to print to (default: stdout).
        show : bool
            Whether to print the trace.
        **inputs
            Named molecule inputs of the pipeline (see ``Input``).

        Returns
        -------
        Trace
            The trace of the run (``.result`` is the context, ``.error`` the exception, if any).
        """
        if params is not None:
            ChainableBlock._inject_params(params)
        try:
            self(**inputs)
        except Exception:
            pass
        finally:
            if params is not None:
                ChainableBlock._clear_params()
        trace = self._trace
        if trace is None:  # tracing is switched off
            return None
        if show:
            trace.show(file=file)
        return trace

    # ── chaining ──────────────────────────────────────────────────────────────
    def __or__(self, other):
        if isinstance(other, ChainableBlock):
            return ChainedBlock(self, other)
        raise TypeError(f"Cannot chain {type(self)} with {type(other)}")


class ChainedBlock(ChainableBlock):
    """
    The result of chaining two blocks together with ``|``.
    Calls the first block, then passes its output to the second.
    """

    def __init__(self, first, second):
        self.first = first
        self.second = second

    def _execute(self, *args):
        # a chain is transparent in traces: its blocks are recorded individually
        return self.second(self.first(*args))

    def total_params(self) -> int:
        return self.first.total_params() + self.second.total_params()

    @property
    def param_bounds(self) -> list:
        return self.first.param_bounds + self.second.param_bounds


class Context:
    """
    The context passed from one block to another.
    """

    def __init__(self):
        self.molecule = None
        self.attach_residue = None
        self.linker_atom = None
        self.deleter_atom = None
        self.backend = None
        self.bam_molecule = None  # original bam mol; set by sources in rdkit-accelerated mode
        # the molecule this context's molecule was copied from (set by sources); used to
        # cache reactive sites once per building block instead of once per copy
        self.origin = None
        # reactive sites of the attach residue, set by FindLinkerAtoms (default mode). If both
        # contexts carry sites, Connect chooses the connection chemically using AutoReact
        self.sites = None
        self._reactive = None


class MultiContext:
    def __init__(self):
        self.contexts = []

    def add_context(self, context):
        self.contexts.append(context)

    def __getattr__(self, name):
        return [getattr(context, name) for context in self.contexts]
