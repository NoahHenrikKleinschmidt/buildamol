"""
Functions to modify molecules
"""

from functools import partial
from typing import List, Union
from deprecated import deprecated

from buildamol.base_classes import Atom
from buildamol.core.Linkage import linkage
from buildamol.core.Molecule import Molecule
import buildamol.resources as resources
import buildamol.structural as structural

__all__ = [
    "phosphorylate",
    "methylate",
    "acetylate",
    "amidate",
    "aminate",
    "hydroxylate",
    "carboxylate",
    "phenolate",
    "benzylate",
    "thiolate",
    "halogenate",
    "fluorinate",
    "chlorinate",
    "brominate",
    "iodinate",
]

# ================================================================ #
#                      Add Functional Groups                       #
# ================================================================ #


def _attach_group(
    mol: "Molecule",
    modifier: "Molecule",
    at_atom,
    delete,
    modifier_at_atom: "str",
    modifier_deletes: "List[str]",
    as_new_residue: bool = True,
    inplace: bool = True,
):
    """
    The core function of all modification functions. This function is used to modify a molecule by attaching a modifier (e.g. a functional group) molecule to it.

    Parameters
    ----------
    mol : Molecule
        The molecule to modify
    modifier : Molecule
        The modifier molecule
    at_atom
        The atom of the molecule to modify. This can be any identifier that will allow to get an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete
        The atom to delete in the molecule. This can be any identifier that will allow to get an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well. If a list is provided as at_atom, use either None to specify no deleters
        or a list of equal length to specify the deleters for each atom in at_atom. None is allowed for individual entries in the list but the list
        needs the same length as at_atom.
    modifier_at_atom : str
        The atom of the modifier molecule to attach to the molecule
    modifier_deletes : List[str]
        The atoms to delete in the modifier molecule. The first entry needs to be a direct neighbor of the modifier_at_atom.
    as_new_residue : bool
        Whether to attach the modifier as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to modify the molecule in place or return a new molecule
    """
    if isinstance(at_atom, (list, tuple)):
        if delete is None:
            delete = (None for i in at_atom)
        elif isinstance(delete, (list, tuple)) and len(delete) != len(at_atom):
            raise ValueError(
                f"delete must be a list of same length if at_atom is a list. at_atom has length {len(at_atom)} but delete has length {len(delete)}"
            )
        elif not isinstance(delete, (list, tuple)):
            raise ValueError(
                f"delete must be a list if at_atom is a list, got {type(delete)} instead"
            )

        if not inplace:
            mol = mol.copy()
        for a, d in zip(at_atom, delete):
            _attach_group(
                mol,
                modifier,
                a,
                d,
                modifier_at_atom,
                modifier_deletes,
                as_new_residue=as_new_residue,
                inplace=True,
            )
        return mol

    at_atom = mol.get_atom(at_atom)
    if at_atom is None:
        raise ValueError(f"Could not find at_atom in molecule: {at_atom}")
    at_residue = at_atom.get_parent()
    if delete is not None:
        delete = mol.get_atom(delete)
    else:
        delete = mol.get_hydrogen(at_atom)
        if delete is None:
            mol.add_hydrogens(at_atom)
            delete = mol.get_hydrogen(at_atom)
            if delete is None:
                raise ValueError(
                    f"No hydrogen found/inferred on atom {at_atom.id} ({at_atom.serial_number}) to delete during modification and no delete atom was provided."
                )

    modifier_at_atom = modifier.get_atom(modifier_at_atom)

    dist = structural.single_bond_lengths[modifier_at_atom.element.title()].get(
        at_atom.element, None
    )
    if dist:
        mol.adjust_bond_length(at_atom, delete, dist)
        modifier.adjust_bond_length(modifier_at_atom, modifier_deletes[0], dist)

    l = linkage(at_atom.id, modifier_at_atom, [delete], modifier_deletes, id="MODIFY")
    mol = mol.attach(modifier, l, at_residue=at_residue, inplace=inplace)

    if not as_new_residue:
        modifier_residue = mol.get_residue(-1)  # the last residue is the modifier
        names_already_taken = set(atom.id for atom in at_residue.get_atoms())
        for atom in list(modifier_residue.get_atoms()):
            # just some simple renaming scheme
            if atom.id in names_already_taken:
                element_count = sum(
                    1 for a in at_residue.get_atoms() if a.element == atom.element
                )
                new_name = f"{atom.element}{element_count + 1}"
                atom.id = new_name
            mol.set_parent(atom, at_residue)
        mol.remove_residues(modifier_residue)

    # Linkage deletions may leave empty residue containers behind.
    # Clean those up so residue-level counts stay consistent.
    mol.drop_empty_residues()
    mol.drop_empty_chains()
    return mol


@deprecated(reason="Use _attach_group instead")
def _modify(*args, **kwargs):
    return _attach_group(*args, **kwargs)


def phosphorylate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Phosphorylate a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to phosphorylate
    at_atom : int or str or Atom
        The atom to phosphorylate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to phosphorylate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the phosphate as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to phosphorylate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The phosphorylated molecule
    """
    resources.load_small_molecules()
    phos = Molecule.from_compound("PO4").add_hydrogens()
    return _attach_group(
        mol,
        phos,
        at_atom,
        delete,
        "O2",
        ["HO2"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def methylate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Methylate a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to methylate
    at_atom : int or str or Atom
        The atom to methylate.This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
       The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to methylate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the methyl group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to methylate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The methylated molecule
    """
    resources.load_small_molecules()
    methyl = Molecule.from_compound("CH3")
    return _attach_group(
        mol,
        methyl,
        at_atom,
        delete,
        "C",
        ["HC1"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def acetylate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Acetylate a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to acetylate
    at_atom : int or str or Atom
        The atom to acetylate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to acetylate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the acetyl group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to acetylate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The acetylated molecule
    """
    resources.load_small_molecules()
    acetyl = Molecule.from_compound("ACE")
    return _attach_group(
        mol,
        acetyl,
        at_atom,
        delete,
        "C",
        ["H"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def hydroxylate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Hydroxylate a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to hydroxylate
    at_atom : int or str or Atom
        The atom to hydroxylate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to hydroxylate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the hydroxyl group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to hydroxylate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The hydroxylated molecule
    """
    resources.load_small_molecules()
    hydroxyl = Molecule.from_compound("HOH")
    hydroxyl.rename_residue("HOH", "OH").rename_atom("H2", "HO")
    return _attach_group(
        mol,
        hydroxyl,
        at_atom,
        delete,
        "O",
        ["H1"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def aminate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Aminate a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to amidate
    at_atom : int or str or Atom
        The atom to amidate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to amidate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the amine group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to amidate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The aminated molecule
    """
    resources.load_small_molecules()
    amide = Molecule.from_compound("NH3")
    return _attach_group(
        mol,
        amide,
        at_atom,
        delete,
        "N",
        ["HN1"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def amidate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Amidate a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to amidate
    at_atom : int or str or Atom
        The atom to amidate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to amidate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the amide group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to amidate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The amidated molecule
    """
    resources.load_small_molecules()
    amide = Molecule.from_compound("ARF")
    return _attach_group(
        mol,
        amide,
        at_atom,
        delete,
        "C",
        ["H"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def carboxylate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Carboxylate a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to carboxylate
    at_atom : int or str or Atom
        The atom to carboxylate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to carboxylate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the carboxyl group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to carboxylate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The carboxylated molecule
    """
    resources.load_small_molecules()
    carboxyl = Molecule.from_compound("CBX")
    carboxyl.rename_atom("O1", "O").rename_atom("O2", "OXT").rename_atom("HO2", "HXT")
    return _attach_group(
        mol,
        carboxyl,
        at_atom,
        delete,
        "C",
        ["H"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def benzylate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Add a benzyl group to a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to benzylate
    at_atom : int or str or Atom
        The atom to benzylate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to benzylate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the benzyl group as a new residue or merge it into the same residue
        as at_atom.
    inplace : bool
        Whether to benzylate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The benzylated molecule
    """
    resources.load_small_molecules()
    benzyl = Molecule.from_compound("BNZ")
    return _attach_group(
        mol,
        benzyl,
        at_atom,
        delete,
        "C1",
        ["H1"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def phenolate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    how: str = "para",
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Add a phenol group to a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to phenolate
    at_atom : int or str or Atom
        The atom to phenolate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to phenolate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    how: str
        The position of the hydroxyl group on the phenol. Can be one of "ortho", "meta", or "para".
    as_new_residue : bool
        Whether to attach the phenol group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to phenolate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The phenolated molecule
    """
    resources.load_small_molecules()
    phenol = Molecule.from_compound("MBN")
    if how == "ortho":
        a, d = "C2", "H2"
    elif how == "meta":
        a, d = "C3", "H3"
    elif how == "para":
        a, d = "C4", "H4"
    else:
        raise ValueError(
            "Invalid value for 'how'. Must be one of 'ortho', 'meta', or 'para'"
        )
    return _attach_group(
        mol,
        phenol,
        at_atom,
        delete,
        a,
        [d],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def thiolate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Add a thiol group to a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to thiolate
    at_atom : int or str or Atom
        The atom to thiolate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to thiolate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the thiol group as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to thiolate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The thiolated molecule
    """
    resources.load_small_molecules()
    thiol = Molecule.from_compound("HOH")
    o = thiol.get_atom("O")
    o.set_element("S")
    o.id = "S"
    return _attach_group(
        mol,
        thiol,
        at_atom,
        delete,
        "S",
        ["H1"],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


def halogenate(
    mol: "Molecule",
    at_atom: Union[int, str, Atom],
    halogen: str,
    delete: Union[int, str, Atom] = None,
    as_new_residue: bool = True,
    inplace: bool = True,
) -> "Molecule":
    """
    Add a halogen atom to a molecule at one or more specific atoms

    Parameters
    ----------
    mol : Molecule
        The molecule to halogenate
    at_atom : int or str or Atom
        The atom to halogenate. This can be any input that will allow to obtain an Atom object from the molecule.
        Alternatively, a list of such inputs can be provided as well.
    halogen : str
        The element of the halogen to add (e.g., "Cl", "Br", "F")
    delete : int or str or Atom
        The atom to delete. This can be any input that will allow to obtain an Atom object from the molecule.
        This atom needs to be in the same residue as the atom to halogenate. If not provided, any Hydrogen atom attached to the at_atom will be deleted.
        If at_atom is a list, delete can be a list of the same length or None.
    as_new_residue : bool
        Whether to attach the halogen atom as a new residue or merge it into the same residue as at_atom.
    inplace : bool
        Whether to halogenate the molecule in place or return a new molecule

    Returns
    -------
    Molecule
        The halogenated molecule
    """
    halogen_mol = Molecule.from_smiles("C")
    halogen_mol.change_element("C1", halogen)
    H = halogen_mol.get_hydrogen(1)
    X = H.get_neighbors().pop()
    return _attach_group(
        mol,
        halogen_mol,
        at_atom,
        delete,
        X.id,
        [H.id],
        as_new_residue=as_new_residue,
        inplace=inplace,
    )


fluorinate = partial(halogenate, halogen="F")
chlorinate = partial(halogenate, halogen="Cl")
brominate = partial(halogenate, halogen="Br")
iodinate = partial(halogenate, halogen="I")
