"""
Functions to convert different data formats
"""

# raise DeprecationWarning("This module is currently dropped...")

import tempfile
import os
import numpy as np

from periodictable import elements

import Bio.PDB as bio
import buildamol.utils.auxiliary as aux
import buildamol.utils.defaults as defaults

has_pybel = aux.HAS_PYBEL
has_openmm = aux.HAS_OPENMM


def mol_to_numpy_array(mol, include_bonds: bool = False):
    """
    Convert a molecule to a numpy array

    Parameters
    ----------
    mol : object
        The molecule to convert
    include_bonds : bool, optional
        Whether to include the bonds in the array
        If False, the bond array will be empty

    Returns
    -------
    tuple,
        An array of atomic serials, element numbers, and atom coordinates
        and an array of bonds between atoms as serial numbers of a,b and bond order (or None if not exported)
    """
    data = np.empty((mol.count_atoms(), 4))

    _data = [(atom.atomic_number, atom.coord) for atom in mol.get_atoms()]
    _atom_map = {atom: idx for idx, atom in enumerate(mol.get_atoms())}
    for idx, (atomic, coord) in enumerate(_data):
        data[idx, 0] = atomic
        data[idx, 1:] = coord

    if include_bonds:
        bonds = [
            [_atom_map[b.atom1], _atom_map[b.atom2], b.order] for b in mol.get_bonds()
        ]
        bonds = np.array(bonds)
    else:
        bonds = None
    return data, bonds


class PDBIO:
    """
    The base class for intermediary PDB file-based conversions
    """

    def __init__(self):
        self.__fileio__ = tempfile.mktemp(suffix=".pdb")

    def biopython_to_pdbio(self, obj):
        """
        Store a biopython object in a PDB file
        """
        if not is_biopython(obj):
            raise ValueError(f"Cannot convert object of type {type(obj)}")
        io = bio.PDBIO()
        io.set_structure(obj)
        io.save(self.__fileio__)

    def molecule_to_pdbio(self, obj):
        """
        Store a BuildAMol Molecule in a PDB file
        """
        obj.to_pdb(self.__fileio__, symmetric=False)

    def pdbio_to_biopython(self, id: str = "temp") -> "bio.Structure.Structure":
        """
        Convert the internal FileIO to a biopython structure object
        """
        return bio.PDBParser().get_structure(id, self.__fileio__)

    def cleanup(self):
        """
        Remove the temporary PDB file
        """
        os.remove(self.__fileio__)


class STKBuildAMolConverter(PDBIO):
    """
    Convert STK to buildamol and vice versa
    """

    def __init__(self):
        self.__fileio__ = tempfile.mktemp(suffix=".mol")

    def buildamol_to_stk(self, obj):
        """
        Convert a BuildAMol object to an STK object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        if not aux.HAS_STK:
            raise ImportError("Could not import stk")
        obj.to_molfile(self.__fileio__)
        return aux.stk.BuildingBlock.init_from_file(self.__fileio__)

    def stk_to_pdbio(self, obj):
        """
        Convert an STK object to a BuildAMol object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        if not aux.HAS_STK:
            raise ImportError("Could not import stk")
        aux.stk.PdbWriter().write(obj, self.__fileio__)


class OpenMMBioPythonConverter(PDBIO):
    """
    Convert OpenMM data structures to Biopython
    """

    def biopython_to_openmm(self, obj):
        """
        Convert a biopython object to an OpenMM object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        if not is_biopython(obj):
            raise ValueError(f"Cannot convert object of type {type(obj)}")
        self.biopython_to_pdbio(obj)
        new = self._pdbio_to_openmm()
        self.cleanup()
        return new

    def buildamol_to_openmm(self, obj):
        """
        Convert a BuildAMol Molecule to an OpenMM object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        self.molecule_to_pdbio(obj)
        new = self._pdbio_to_openmm()
        self.cleanup()
        return new

    def openmm_to_biopython(self, topology, positions):
        """
        Convert an OpenMM object to a biopython object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        if not has_openmm:
            raise ImportError("Could not import OpenMM")
        self._openmm_to_pdbio(topology, positions)
        new = self.pdbio_to_biopython()
        self.cleanup()
        return new

    def _pdbio_to_openmm(self):
        """
        Convert the internal FileIO to an OpenMM object

        Returns
        -------
        object
            The converted object
        """
        if not has_openmm:
            raise ImportError("Could not import OpenMM")
        pdb = aux.openmm.PDBFile(self.__fileio__)
        return pdb

    def _openmm_to_pdbio(self, topology, positions):
        """
        Convert an OpenMM object to a PDB file

        Parameters
        ----------
        topology : object
            The topology to convert
        positions : object
            The positions to convert

        Returns
        -------
        str
            The PDB file
        """
        if not has_openmm:
            raise ImportError("Could not import OpenMM")
        aux.openmm.PDBFile.writeFile(topology, positions, open(self.__fileio__, "w"))


class PybelBioPythonConverter(PDBIO):
    """
    Convert Pybel (openbabel) data structures to Biopython
    """

    __element_counts__ = {}
    _current_residue = None

    def convert(self, obj, full_structure: bool = False):
        """
        Convert between Biopython and Pybel (openbabel) data structures

        Parameters
        ----------
        obj : object
            The object to convert. The following conversions are supported:
            - A pybel `Molecule` -> biopython `Structure`
            - A pybel `Residue` -> biopython `Residue`
            - A pybel `Atom` -> biopython `Atom`
            - A pybel `Residue` -> biopython `Structure` (if `full_structure=True`)
            - A pybel `Atom` -> biopython `Structure` (if `full_structure=True`)

        full_structure : bool, optional
            If `True` a new full structure object is made instead of simply
            the hierarchical class equivalent.

        Returns
        -------
        object
            The converted object
        """
        if isinstance(obj, aux.pybel.Molecule):
            return self.pybel_molecule_to_biopython(obj)

        elif isinstance(obj, aux.pybel.Residue):
            residue = self.pybel_residue_to_biopython(obj)
            if full_structure:
                struct = self._new_biopython_structure()
                struct[0]["A"].add(residue)
                for a in residue.get_atoms():
                    residue.detach_child(a.id)
                    residue.add(a)
                return struct
            return residue

        elif isinstance(obj, aux.pybel.Atom):
            atom = self.pybel_atom_to_biopython(obj)
            if full_structure:
                struct = self._new_biopython_structure()
                residue = bio.Residue.Residue(("H_UNL", 1, " "), "UNL", " ")
                residue.add(atom)
                struct[0]["A"].add(atom.get_parent())
                return struct
            return atom

        else:
            raise ValueError(f"Cannot convert object of type {type(obj)}")

    @staticmethod
    def _new_biopython_structure():
        """
        Create a new biopython structure object with a Model and Chain
        """
        struct = bio.Structure.Structure("New Molecule")
        struct.add(bio.Model.Model(0))
        struct[0].add(bio.Chain.Chain("A"))
        return struct

    def pybel_atom_to_biopython(self, obj):
        """
        Convert a pybel `Atom` to a biopython `Atom`

        Parameters
        ----------
        obj : pybel.Atom
            The pybel `Atom` to convert

        Returns
        -------
        bio.Atom.Atom
            The converted biopython `Atom`
        """

        # just for testing purposes...
        if obj.atomicnum == 67:
            element = "H"
        else:
            element = str(elements[obj.atomicnum])

        # # due to the issue of Pybel reading the CHARMM force-field
        # # designation of hydrogens by ids relating to their connectivity
        # # e.g. HO2 = Hydrogen at Oxygen2, the element is falsely inferred
        # # as Holmium (Ho) instead of H, so we need to manually correct for
        # # this - thereby, of course, destroying BuildAMol capacity to work
        # # with Holmium, should anybody actually wish to use it...
        # if element == "Ho":
        #     element = "H"

        if not element in self.__element_counts__:
            self.__element_counts__[element] = {None: 0}

        self.__element_counts__[element].setdefault(self._current_residue, 0)
        self.__element_counts__[element][self._current_residue] += 1
        name = f"{element}{self.__element_counts__[element][self._current_residue]}"

        new = bio.Atom.Atom(
            name=name,
            coord=np.asarray(obj.coords),
            serial_number=obj.idx,
            bfactor=0.0,
            occupancy=0.0,
            altloc=" ",
            fullname=name,
            element=element,
        )
        return new

    def pybel_residue_to_biopython(self, obj):
        """
        Convert a pybel `Residue` to a biopython `Residue`

        Parameters
        ----------
        obj : pybel.Residue
            The pybel `Residue` to convert

        Returns
        -------
        bio.Residue.Residue
            The converted biopython `Residue`
        """
        self._current_residue = (obj.idx, obj.name)
        new = bio.Residue.Residue(
            id=(f"H_{obj.name}", obj.idx + 1, " "), resname=obj.name, segid=" "
        )
        for atom in obj.atoms:
            atom = self.pybel_atom_to_biopython(atom)
            new.add(atom)

        self._current_residue = None
        return new

    def pybel_molecule_to_biopython(self, obj):
        """
        Convert a pybel `Molecule` to a biopython `Structure`

        Parameters
        ----------
        obj : pybel.Molecule
            The pybel `Molecule` to convert

        Returns
        -------
        bio.Structure.Structure
            The converted biopython `Structure`
        """
        if os.path.exists(obj.title):
            id = aux.filename_to_id(obj.title)
        else:
            id = obj.title

        new = bio.Structure.Structure(id)
        new.add(bio.Model.Model(0))
        new[0].add(bio.Chain.Chain("A"))

        if len(obj.residues) == 0:
            residue = bio.Residue.Residue(("H_UNL", 1, " "), "UNL", " ")
            new[0]["A"].add(residue)
            for atom in obj.atoms:
                residue.add(self.pybel_atom_to_biopython(atom))
        else:
            for residue in obj.residues:
                residue = self.pybel_residue_to_biopython(residue)
                new[0]["A"].add(residue)

        return new

    def buildamol_to_pybel(self, obj):
        """
        Convert a BuildAMol object to a pybel object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        if not has_pybel:
            raise ImportError("Could not import pybel")

        if type(obj).__name__ == "Molecule":
            obj.to_pdb(self.__fileio__)
        elif type(obj).__name__ == "Structure":
            io = bio.PDBIO()
            io.set_structure(obj.to_biopython())
            io.save(self.__fileio__)
        else:
            while not type(obj).__name__ in ["Molecule", "Structure"]:
                obj = obj.get_parent()
            return self.buildamol_to_pybel(obj)

        # read the file back in with pybel
        pybel_obj = next(aux.pybel.readfile("pdb", self.__fileio__), None)
        if not pybel_obj:
            raise ValueError("Could not convert to pybel object")
        return pybel_obj


_BAM_TO_RDKIT_BOND = None
_RDKIT_TO_BAM_BOND = None


def _bond_type_maps():
    global _BAM_TO_RDKIT_BOND, _RDKIT_TO_BAM_BOND
    if _BAM_TO_RDKIT_BOND is None:
        _BAM_TO_RDKIT_BOND = {
            1: aux.Chem.BondType.SINGLE,
            2: aux.Chem.BondType.DOUBLE,
            3: aux.Chem.BondType.TRIPLE,
        }
        _RDKIT_TO_BAM_BOND = {v: k for k, v in _BAM_TO_RDKIT_BOND.items()}
        _RDKIT_TO_BAM_BOND[aux.Chem.BondType.AROMATIC] = 1
    return _BAM_TO_RDKIT_BOND, _RDKIT_TO_BAM_BOND


def molecule_to_rdkit(
    mol, sanitize: bool = True, hydrogens: str = "auto", **kwargs
) -> "Chem.rdchem.Mol":
    """
    Directly convert a BuildAMol Molecule to an RDKit Mol by building an
    RWMol atom-by-atom and bond-by-bond, with no intermediate PDB file.

    Parameters
    ----------
    mol : Molecule
        The BuildAMol molecule to convert
    sanitize : bool
        Whether to sanitize the RDKit molecule after construction.
        Full sanitization includes RDKit's SSSR ring-finding algorithm,
        which scales poorly with the number of atoms and bonds and can
        hang indefinitely on large structures (ribosomes, large proteins).
        Set to False for large molecules when only 3-D coordinates and
        connectivity are needed.
    hydrogens : str
        How RDKit should treat hydrogens:

        - "auto" (default): use "explicit" if the molecule contains any hydrogen
          atom, otherwise "implicit".
        - "explicit": the molecule's hydrogen atoms are the only hydrogens;
          RDKit adds no implicit hydrogens.
        - "implicit": let RDKit fill open valences with implicit hydrogens.

    Whole-number atom charges are copied as formal charges. Fractional
    (partial) charges are ignored.

    Returns
    -------
    rdkit.Chem.rdchem.Mol
        The RDKit molecule with a 3D conformer
    """
    if hydrogens not in ("auto", "explicit", "implicit"):
        raise ValueError(
            f"hydrogens must be one of 'auto', 'explicit', or 'implicit', got {hydrogens!r}"
        )

    bam_to_rd, _ = _bond_type_maps()
    rw = aux.Chem.RWMol()

    # Pre-collect all atom data before entering the RDKit loop so we do one
    # pass over the biopython structure instead of interleaving Python and C++.
    atoms = list(mol.get_atoms())
    n = len(atoms)
    elements = [(a.element or "C").capitalize() for a in atoms]
    coords = np.empty((n, 3), dtype=np.float64)
    serial_to_idx = {}
    for i, a in enumerate(atoms):
        coords[i] = a.coord
        serial_to_idx[a.serial_number] = i

    if hydrogens == "auto":
        hydrogens = "explicit" if "H" in elements else "implicit"
    no_implicit = hydrogens == "explicit"

    for bam_atom, elem in zip(atoms, elements):
        at = aux.Chem.Atom(elem)
        at.SetNoImplicit(no_implicit)
        charge = bam_atom.pqr_charge
        if charge is not None and float(charge).is_integer():
            at.SetFormalCharge(int(charge))
        try:
            parent = bam_atom.get_parent()
            resname = getattr(parent, "resname", "")
            res_id = getattr(parent, "id", ("", 0, ""))
            resnum = res_id[1] if isinstance(res_id, tuple) else int(res_id)
            info = aux.Chem.AtomPDBResidueInfo(
                bam_atom.id,
                bam_atom.serial_number,
                "",
                resname,
                resnum,
            )
            at.SetMonomerInfo(info)
        except Exception:
            pass
        rw.AddAtom(at)

    # Set all 3-D positions in a single C++ call via the numpy array path
    # rather than calling SetAtomPosition once per atom.
    conf = aux.Chem.Conformer(n)
    conf.SetPositions(coords)
    rw.AddConformer(conf, assignId=True)

    _seen_bonds = set()
    for bond in mol.get_bonds():
        idx1 = serial_to_idx.get(bond.atom1.serial_number)
        idx2 = serial_to_idx.get(bond.atom2.serial_number)
        if idx1 is not None and idx2 is not None:
            key = (min(idx1, idx2), max(idx1, idx2))
            if key not in _seen_bonds:
                _seen_bonds.add(key)
                rw.AddBond(
                    idx1, idx2, bam_to_rd.get(bond.order, aux.Chem.BondType.SINGLE)
                )

    # Infer formal charges for atoms whose explicit valence exceeds the neutral
    # maximum. PDB / bam structures don't store formal charges, so quaternary N+
    # (4 single bonds) and similar atoms would otherwise fail sanitization.
    _bond_order_map = {
        aux.Chem.BondType.SINGLE: 1,
        aux.Chem.BondType.DOUBLE: 2,
        aux.Chem.BondType.TRIPLE: 3,
        aux.Chem.BondType.AROMATIC: 1,
    }
    # Elements with a single neutral valence get charged by the excess only.
    # S and P have several allowed valences; an intermediate valence (e.g. a ring
    # sulfur carrying a double bond) is charged up to the next allowed one so it
    # becomes a thiopyrylium S+ instead of an un-kekulizable neutral valence-3 S.
    _neutral_valences = {7: (3,), 8: (2,), 15: (3, 5), 16: (2, 4, 6)}
    for _at in rw.GetAtoms():
        _anum = _at.GetAtomicNum()
        if _anum in _neutral_valences and _at.GetFormalCharge() == 0:
            _allowed = _neutral_valences[_anum]
            _val = sum(_bond_order_map.get(b.GetBondType(), 1) for b in _at.GetBonds())
            if _val in _allowed or _val < _allowed[0]:
                continue
            if _val > _allowed[-1]:
                _at.SetFormalCharge(_val - _allowed[-1])
            else:
                _at.SetFormalCharge(min(v for v in _allowed if v > _val) - _val)

    if sanitize:
        try:
            aux.Chem.SanitizeMol(rw)
        except Exception:
            # Full sanitization failed (e.g. valence error). Fall back to the
            # cheap flags only — deliberately omitting SANITIZE_SYMMRINGS and
            # SANITIZE_SETAROMATICITY, both of which invoke SSSR ring detection
            # and can hang on large, densely connected structures.
            try:
                aux.Chem.SanitizeMol(
                    rw,
                    aux.Chem.SanitizeFlags.SANITIZE_FINDRADICALS
                    | aux.Chem.SanitizeFlags.SANITIZE_SETCONJUGATION
                    | aux.Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION,
                )
            except Exception:
                pass

    return rw.GetMol()


class RDKITBiopythonConverter(PDBIO):
    """
    A class to convert between RDKit and biopython objects
    This is done simply by using a temporary PDB pseudo-file
    """

    def rdkit_to_biopython(self, obj):
        """
        Convert an RDKit object to a biopython object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        if not is_rdkit(obj):
            raise ValueError(f"Cannot convert object of type {type(obj)}")
        mol = self._rdkit_to_pdbio(obj)
        new = self.pdbio_to_biopython(mol)
        self.cleanup()
        return new

    def biopython_to_rdkit(self, obj):
        """
        Convert a biopython object to an RDKit object

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        object
            The converted object
        """
        if not is_biopython(obj):
            raise ValueError(f"Cannot convert object of type {type(obj)}")
        self.biopython_to_pdbio(obj)
        new = self._pdbio_to_rdkit()
        self.cleanup()
        return new

    def _rdkit_to_pdbio(self, obj):
        """
        Convert an RDKit object to a PDB file

        Parameters
        ----------
        obj : object
            The object to convert

        Returns
        -------
        str
            The PDB file
        """
        if not is_rdkit(obj):
            raise ValueError(f"Cannot convert object of type {type(obj)}")
        aux.Chem.MolToPDBFile(obj, self.__fileio__)

    def _pdbio_to_rdkit(self) -> "Chem.rdchem.Mol":
        """
        Convert the internal FileIO to an RDKit Mol object

        Returns
        -------
        Mol
            The converted object
        """
        try:
            mol = aux.Chem.MolFromPDBFile(
                self.__fileio__, proximityBonding=False, removeHs=False
            )
        except:
            mol = aux.Chem.MolFromPDBFile(
                self.__fileio__, proximityBonding=False, removeHs=True
            )

        if mol is None:
            raise ValueError("Could not convert PDB file to RDKit Mol")
        return mol


def is_biopython(obj):
    """
    Check if an object is a biopython object

    Parameters
    ----------
    obj : object
        The object to check

    Returns
    -------
    bool
        `True` if the object is a biopython object, `False` otherwise
    """
    _valids = {
        bio.Structure.Structure,
        bio.Model.Model,
        bio.Chain.Chain,
        bio.Residue.Residue,
        bio.Atom.Atom,
    }
    return any([isinstance(obj, _valid) for _valid in _valids])


def is_pybel(obj):
    """
    Check if an object is a pybel object

    Parameters
    ----------
    obj : object
        The object to check

    Returns
    -------
    bool
        `True` if the object is a pybel object, `False` otherwise
    """
    _valids = {
        aux.pybel.Molecule,
        aux.pybel.Residue,
        aux.pybel.Atom,
    }
    return any([isinstance(obj, _valid) for _valid in _valids])


def is_rdkit(obj):
    """
    Check if an object is an rdkit object

    Parameters
    ----------
    obj : object
        The object to check

    Returns
    -------
    bool
        `True` if the object is an rdkit object, `False` otherwise
    """
    _valids = {
        aux.Chem.rdchem.Mol,
        aux.Chem.rdchem.Atom,
    }
    return any([isinstance(obj, _valid) for _valid in _valids])


if __name__ == "__main__":
    # MANNOSE = "support/examples/MAN.pdb"
    # _pybel = pybel.readfile("pdb", MANNOSE)
    # _pybel = next(_pybel)

    # converter = PybelBioPythonConverter()

    # _biopython = converter.pybel_molecule_to_biopython(_pybel)
    # print(_biopython)

    # mol = pybel.readstring("smi", "OCC1OC(O)C(C(C1O)O)O")
    # mol.addh()
    # mol.make3D()

    # converter = PybelBioPythonConverter()
    # _biopython = converter.pybel_molecule_to_biopython(mol)
    # print(_biopython)

    rdkitconv = RDKITBiopythonConverter()
    mol = aux.Chem.MolFromPDBFile("/Users/noahhk/GIT/biobuild/support/examples/GAL.pdb")
    bp = rdkitconv.rdkit_to_biopython(mol)
    mo2 = rdkitconv.biopython_to_rdkit(bp)

    pass
