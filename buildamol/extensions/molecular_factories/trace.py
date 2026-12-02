"""
Traceability for molecular_factories pipelines.

Every call of a pipeline is recorded as a `Trace`: a tree of `TraceNode` objects, one per block
that ran, holding the optimiser parameters the block consumed, what it changed on the context,
what it decided (e.g. the candidate atoms it chose between) and the error, if one was raised.

The recording is built into `ChainableBlock.__call__`, so it needs no setup::

    pipeline = Compound(core) | FindLinkerAtoms() | Connect(Choice(frags) | FindLinkerAtoms()) | Forge()
    pipeline()
    print(pipeline.trace())          # the last run of the pipeline

    pipeline.explain([3, 0.5, 0.2])  # run once with a parameter vector and print what happened

Traces are kept per thread while a pipeline runs, so concurrent runs (e.g. an optimiser with
``n_workers > 1``) do not mix. Afterwards the finished trace is stored on every block that took
part in the run (``block._trace``); with concurrent runs this is the trace of the run that
finished last. Recording can be switched off with `set_tracing(False)`.
"""

from __future__ import annotations

import sys
import threading

__all__ = ["Trace", "TraceNode", "set_tracing", "is_tracing"]

_local = threading.local()
_enabled = True

_MAX_NAME = 28


def set_tracing(enabled: bool = True):
    """Switch the recording of pipeline traces on or off (globally)."""
    global _enabled
    _enabled = bool(enabled)


def is_tracing() -> bool:
    """Whether pipeline traces are recorded."""
    return _enabled


def active() -> "Trace | None":
    """The trace being recorded in this thread, if any."""
    return getattr(_local, "trace", None)


def run(block, fn, args):
    """
    Run *fn* (the body of ``block.__call__``). If no trace is being recorded in this thread,
    *block* is the outermost block of the run, so a new trace is started for it.
    """
    if not _enabled or active() is not None:
        return fn(*args)

    from .base import ChainableBlock

    trace = Trace(block, ChainableBlock._current_params())
    _local.trace = trace
    try:
        result = fn(*args)
    except BaseException as error:
        if trace.error is None:
            trace.error = error
        if trace.failed is not None and hasattr(error, "add_note"):
            error.add_note(
                f"(raised in pipeline step {trace.failed.path}; "
                "see .trace() of the pipeline for the full run)"
            )
        raise
    else:
        trace.result = result
        return result
    finally:
        _local.trace = None
        _local.last = trace
        trace._publish()


def last() -> "Trace | None":
    """The trace of the last pipeline run that finished (or failed) in this thread."""
    return getattr(_local, "last", None)


def forget_last():
    """Forget the last trace of this thread (so it is not mistaken for that of the next run)."""
    _local.last = None


# --------------------------------------------------------------------------- #
#  snapshots
# --------------------------------------------------------------------------- #


def _short(text, n=_MAX_NAME):
    text = str(text)
    return text if len(text) <= n else text[: n - 1] + "…"


def _callable_name(obj):
    if obj is None:
        return None
    if callable(obj) and not isinstance(obj, type):
        return getattr(obj, "__name__", type(obj).__name__)
    return repr(obj)


def _is_rdkit(mol):
    return type(mol).__module__.startswith("rdkit")


def atom_label(atom, molecule=None):
    """A short label for an atom: its id for BuildAMol atoms, ``<symbol>#<index>`` for rdkit indices."""
    if atom is None:
        return None
    if isinstance(atom, (int,)) and not isinstance(atom, bool):
        try:
            return f"{molecule.GetAtomWithIdx(atom).GetSymbol()}#{atom}"
        except Exception:
            return f"#{atom}"
    if hasattr(atom, "GetIdx"):
        return f"{atom.GetSymbol()}#{atom.GetIdx()}"
    return getattr(atom, "id", None) or str(atom)


def residue_label(residue):
    if residue is None:
        return None
    if hasattr(residue, "resname"):
        return f"{residue.resname}{getattr(residue, 'serial_number', '')}"
    return _callable_name(residue)


def _heavy_count(mol):
    if _is_rdkit(mol):
        return mol.GetNumHeavyAtoms()
    return sum(1 for a in mol.get_atoms() if a.element.upper() != "H")


def snapshot(context) -> dict:
    """The parts of a context that are worth showing, frozen at this point of the run."""
    if context is None or not hasattr(context, "molecule"):
        return {}
    mol = context.molecule
    bam = getattr(context, "bam_molecule", None)
    name = getattr(mol, "id", None) if mol is not None and not _is_rdkit(mol) else None
    if name is None and bam is not None:
        name = getattr(bam, "id", None)
    snap = {
        "mol": _short(name) if name is not None else None,
        "atoms": None,
        "residues": None,
        "attach": None,
        "link": atom_label(getattr(context, "linker_atom", None), mol),
        "delete": atom_label(getattr(context, "deleter_atom", None), mol),
        "sites": len(context.sites) if getattr(context, "sites", None) else None,
    }
    if mol is None:
        return snap
    try:
        snap["atoms"] = _heavy_count(mol)
        if not _is_rdkit(mol):
            snap["residues"] = len(mol.residues)
            snap["attach"] = residue_label(mol.get_attach_residue())
        else:
            snap["attach"] = residue_label(getattr(context, "attach_residue", None))
    except Exception:
        pass
    return snap


def _changes(before: dict, after: dict) -> list:
    """What a block did to the context, as short notes."""
    notes = []
    if not before:  # a source block: nothing to compare with
        mol = after.get("mol") or "molecule"
        size = [f"{after['atoms']} heavy atoms"] if after.get("atoms") is not None else []
        if after.get("residues") and after["residues"] > 1:
            size.append(f"{after['residues']} residues")
        return [f"mol {mol}" + (f" ({', '.join(size)})" if size else "")]
    if before.get("mol") != after.get("mol") and after.get("mol") is not None:
        notes.append(f"mol {after['mol']}")
    cleared = []
    for key in ("attach", "link", "delete"):
        old, new = before.get(key), after.get(key)
        if old == new:
            continue
        if new is None:
            cleared.append(key)
        else:
            notes.append(f"{key} {old} -> {new}" if old is not None else f"{key} {new}")
    if cleared:
        notes.append(f"{', '.join(cleared)} cleared")
    if (
        after.get("atoms") is not None
        and before.get("atoms") is not None
        and before["atoms"] != after["atoms"]
    ):
        notes.append(f"{before['atoms']} -> {after['atoms']} heavy atoms")
    if after.get("sites") and before.get("sites") != after.get("sites"):
        notes.append(f"{after['sites']} reactive sites")
    return notes


def _slot(params):
    """Format consumed parameters, e.g. ``p0=5`` or ``p2-3=[0, 0.5]``."""
    if not params:
        return ""
    first = params[0][0]
    values = [v for _, v in params]
    fmt = [_fmt(v) for v in values]
    if len(params) == 1:
        return f"p{first}={fmt[0]}"
    return f"p{first}-{params[-1][0]}=[{', '.join(fmt)}]"


def _fmt(value):
    try:
        return f"{float(value):g}"
    except (TypeError, ValueError):
        return repr(value)


# --------------------------------------------------------------------------- #
#  the trace
# --------------------------------------------------------------------------- #


class TraceNode:
    """
    The record of one block call.

    Attributes
    ----------
    block : ChainableBlock
        The block that ran.
    label : str
        A readable description of the block.
    params : list of (int, value)
        The optimiser parameters the block itself consumed (index in the vector, value).
    discarded : list of (int, value)
        Parameters that were consumed only to keep the vector aligned (e.g. the parameters of
        the branch that was not taken).
    before, after : dict
        Snapshots of the context before and after the call (molecule, atom count, linker...).
    notes : list of str
        What the block reported it did (e.g. the bond it formed).
    details : list of str
        Longer reports (e.g. the candidates a parameter was selecting between).
    outcome : str or None
        A short result shown next to the label (e.g. the branch that was taken).
    error : BaseException or None
        The exception the call raised (also set on the enclosing nodes it propagated through).
    """

    def __init__(self, block, parent, before):
        self.block = block
        self.parent = parent
        self.children = []
        self.label = block._trace_label()
        self.params = []
        self.discarded = []
        self.discard_reason = None
        self.before = before
        self.after = None
        self.notes = []
        self.details = []
        self.outcome = None
        self.error = None
        self.raised_here = False

    @property
    def depth(self) -> int:
        return 0 if self.parent is None else self.parent.depth + 1

    @property
    def path(self) -> str:
        """The labels of the enclosing blocks and this one, e.g. ``Connect > FindLinkerAtoms('any')``."""
        parts, node = [], self
        while node is not None:
            parts.append(node.label)
            node = node.parent
        return " > ".join(reversed(parts))

    @property
    def finished(self) -> bool:
        return self.after is not None or self.error is not None

    @property
    def changes(self) -> list:
        """What the block changed on the context (empty while it is running or if it failed)."""
        if self.after is None:
            return []
        return _changes(self.before, self.after)

    def walk(self):
        yield self
        for child in self.children:
            yield from child.walk()

    def all_params(self) -> list:
        """The parameters consumed by this block and its sub-pipelines, in vector order."""
        out = []
        for node in self.walk():
            out.extend(node.params)
            out.extend(node.discarded)
        return sorted(out)

    def __repr__(self):
        state = "failed" if self.error is not None else ("ok" if self.finished else "running")
        return f"TraceNode({self.label}, {state})"


class Trace:
    """
    The record of one pipeline run (see the module documentation).

    Printing a trace renders the run as an indented table; `to_mermaid` renders it as a flowchart.

    Attributes
    ----------
    pipeline : ChainableBlock
        The outermost block of the run.
    params : list or None
        The parameter vector the run was given (None in stochastic mode).
    roots : list of TraceNode
        The top-level block calls, in order.
    result : Context or None
        The context the run returned.
    error : BaseException or None
        The exception that ended the run.
    failed : TraceNode or None
        The node of the block that raised the error.
    """

    def __init__(self, pipeline, params=None):
        self.pipeline = pipeline
        self.params = list(params) if params is not None else None
        self.roots = []
        self.result = None
        self.error = None
        self.failed = None
        self._stack = []
        self._upto = None

    # -- recording (called by ChainableBlock) ------------------------------- #

    @property
    def current(self) -> "TraceNode | None":
        return self._stack[-1] if self._stack else None

    def enter(self, block, context) -> TraceNode:
        parent = self.current
        node = TraceNode(block, parent, snapshot(context))
        (parent.children if parent is not None else self.roots).append(node)
        self._stack.append(node)
        return node

    def exit(self, node, result):
        node.after = snapshot(result)
        self._pop(node)

    def fail(self, node, error):
        node.error = error
        if self.error is None:
            self.error = error
            self.failed = node
            node.raised_here = True
        self._pop(node)

    def _pop(self, node):
        if self._stack and self._stack[-1] is node:
            self._stack.pop()

    def consume(self, index, value, discarded=False, reason=None):
        node = self.current
        if node is None:
            return
        if discarded:
            node.discarded.append((index, value))
            if reason:
                node.discard_reason = reason
        else:
            node.params.append((index, value))

    def _publish(self):
        self._stack.clear()
        self.pipeline._trace = self
        for node in self.nodes():
            node.block._trace = self

    # -- reading ------------------------------------------------------------ #

    def nodes(self):
        """All nodes, in the order the blocks were called."""
        for root in self.roots:
            yield from root.walk()

    @property
    def ok(self) -> bool:
        return self.error is None

    @property
    def molecule(self):
        return getattr(self.result, "molecule", None)

    @property
    def product(self):
        """The SMILES of the product, if the run succeeded and it can be computed."""
        mol = self.molecule
        if mol is None:
            return None
        try:
            if _is_rdkit(mol):
                from rdkit import Chem

                return Chem.MolToSmiles(mol)
            return mol.to_smiles()
        except Exception:
            return None

    def find(self, block) -> list:
        """The nodes of all calls of *block* in this run."""
        return [n for n in self.nodes() if n.block is block]

    def upto(self, block) -> "Trace":
        """The same trace, rendered only up to (and including) the last call of *block*."""
        view = Trace.__new__(Trace)
        view.__dict__.update(self.__dict__)
        view._upto = block
        return view

    # -- rendering ---------------------------------------------------------- #

    def render(self, candidates: bool = True, product: bool = True) -> str:
        """
        Render the run as text.

        Parameters
        ----------
        candidates : bool
            Include the detail lines of the blocks (e.g. the candidates a parameter selected from).
        product : bool
            Show the SMILES of the product at the end.
        """
        nodes = list(self.nodes())
        visible, marked = None, None
        if self._upto is not None:
            calls = [n for n in nodes if n.block is self._upto]
            if calls:
                marked = calls[-1]
                last = list(marked.walk())[-1]
                visible = set(nodes[: nodes.index(last) + 1])

        # column width: the longest indented label (with the outcome of containers)
        width = 0
        for node in nodes:
            width = max(width, 2 * node.depth + len(self._head(node)))
        width = min(max(width, 24), 56) + 2

        name = getattr(self.pipeline, "name", None) or "pipeline"
        try:
            n_params = self.pipeline.total_params()
        except Exception:
            n_params = "?"
        lines = [f"{name}: {n_params} parameters"]
        if self.params is not None:
            lines.append(f"  vector [{', '.join(_fmt(v) for v in self.params)}]")
        else:
            lines.append("  stochastic run (no parameter vector)")
        lines.append("")

        def discarded(node):
            if not node.discarded:
                return []
            reason = f" ({node.discard_reason})" if node.discard_reason else ""
            return [f"{_slot(node.discarded)} discarded{reason}"]

        def emit(node):
            if visible is not None and node not in visible:
                return
            pad = "  " * node.depth
            head = self._head(node)
            slot = _slot(node.params)
            mark = "   <<" if node is marked else ""
            if node.children:
                lines.append(f"{pad}{head:<{width - len(pad)}}{slot}".rstrip() + mark)
                for child in node.children:
                    emit(child)
                if visible is None or list(node.walk())[-1] in visible:
                    # pass-through containers (Branch, Random) change nothing themselves, their
                    # children already show it; a join (Connect) shows the combined result
                    changes = node.changes if getattr(node.block, "_trace_join", False) else []
                    for note in list(node.notes) + changes + discarded(node):
                        lines.append(f"{pad}  == {note}")
            else:
                notes = node.changes + list(node.notes) + discarded(node)
                line = f"{pad}{head:<{width - len(pad)}}{slot:<14}{'; '.join(notes)}"
                lines.append(line.rstrip() + mark)
                if candidates:
                    for detail in node.details:
                        lines.append(f"{pad}  -> {detail}")
            if node.raised_here:
                lines.append(
                    f"{pad}  !! {type(node.error).__name__}: {_first_line(node.error)}"
                )

        for root in self.roots:
            emit(root)

        if visible is None:
            if self.error is not None:
                lines.append("")
                where = f" in {self.failed.path}" if self.failed is not None else ""
                lines.append(
                    f"FAILED{where}: {type(self.error).__name__}: {_first_line(self.error)}"
                )
            elif product:
                smiles = self.product
                if smiles:
                    lines.append("")
                    lines.append(f"product: {smiles}")
        return "\n".join(lines)

    @staticmethod
    def _head(node):
        return node.label + (f" -> {node.outcome}" if node.outcome is not None else "")

    def show(self, file=None, **kwargs):
        """Print the rendered trace."""
        print(self.render(**kwargs), file=file or sys.stdout)

    def __str__(self):
        return self.render()

    def __repr__(self):
        return self.render()

    def to_mermaid(self) -> str:
        """
        The run as a Mermaid flowchart (paste it into any Mermaid renderer, e.g. a Markdown cell).

        Blocks with sub-pipelines become subgraphs; the source pipeline of a ``Connect`` flows into
        the ``Connect`` node. The block that raised an error is highlighted.
        """
        out = ["flowchart TD"]
        counter = [0]
        failed = []

        def box(node, indent="  "):
            counter[0] += 1
            nid = f"n{counter[0]}"
            text = [self._head(node)]
            slot = _slot(node.params)
            if slot:
                text.append(slot)
            notes = (node.changes if not node.children else []) + list(node.notes)
            text.extend(notes[:3])
            if node.raised_here:
                text.append(f"{type(node.error).__name__}: {_first_line(node.error)}")
                failed.append(nid)
            label = "<br/>".join(_mermaid_escape(t) for t in text)
            out.append(f'{indent}{nid}["{label}"]')
            return nid

        def chain(children, indent):
            first = last = None
            for child in children:
                f, l = emit(child, indent)
                if last is not None:
                    out.append(f"{indent}{last} --> {f}")
                first = first or f
                last = l
            return first, last

        def emit(node, indent="  "):
            if not node.children:
                nid = box(node, indent)
                return nid, nid
            counter[0] += 1
            sid = f"s{counter[0]}"
            if getattr(node.block, "_trace_join", False):
                # the sub-pipeline produces an input of this block (e.g. the source of a Connect)
                out.append(f'{indent}subgraph {sid}["source"]')
                _, last = chain(node.children, indent + "  ")
                out.append(f"{indent}end")
                join = box(node, indent)
                out.append(f"{indent}{last} --> {join}")
                return join, join
            out.append(f'{indent}subgraph {sid}["{_mermaid_escape(self._head(node))}"]')
            first, last = chain(node.children, indent + "  ")
            out.append(f"{indent}end")
            return first, last

        chain(self.roots, "  ")
        for nid in failed:
            out.append(f"  style {nid} fill:#f8d7da,stroke:#c0392b")
        return "\n".join(out)


def _first_line(error):
    text = str(error).strip().splitlines()
    return text[0] if text else ""


def _mermaid_escape(text):
    return str(text).replace('"', "#quot;").replace("<", "#lt;").replace(">", "#gt;")
