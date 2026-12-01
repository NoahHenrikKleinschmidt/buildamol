from typing import Union
import buildamol.base_classes as base_classes


class Cycles:
    """
    A wrapper class to handle cycles in a molecule
    """

    def __init__(self, molecule):
        self.molecule = molecule

    def get_cycles(self):
        """
        Get all cycles in the molecule.

        Returns
        -------
        list
            A list of cycles, where each cycle is represented as a list of atoms.
        """
        return self.molecule._AtomGraph.find_cycles()

    def in_cycle(self, atom: Union[int, str, tuple, base_classes.Atom]) -> bool:
        """
        Check if a given atom is part of any cycle in the molecule.

        Parameters
        ----------
        atom
            The atom to check

        Returns
        -------
        bool
            True if the atom is part of a cycle, False otherwise
        """
        atom = self.molecule.get_atom(atom)
        return self.molecule._AtomGraph.in_cycle(atom)

    def in_same_cycle(
        self,
        atom1: Union[int, str, tuple, base_classes.Atom],
        atom2: Union[int, str, tuple, base_classes.Atom],
    ) -> bool:
        """
        Check if two atoms are part of the same cycle in the molecule.

        Parameters
        ----------
        atom1
            The first atom to check
        atom2
            The second atom to check

        Returns
        -------
        bool
            True if both atoms are part of the same cycle, False otherwise
        """
        atom1 = self.molecule.get_atom(atom1)
        atom2 = self.molecule.get_atom(atom2)
        return self.molecule._AtomGraph.in_same_cycle(atom1, atom2)

    def get_cycle_atoms(self, atom: Union[int, str, tuple, base_classes.Atom]) -> list:
        """
        Get all atoms that are part of the same cycle as the given atom.

        Parameters
        ----------
        atom
            The atom to check

        Returns
        -------
        list
            A list of atoms that are part of the same cycle as the given atom
        """
        atom = self.molecule.get_atom(atom)
        cycle = self.molecule._AtomGraph.get_cycle(atom)
        return cycle if cycle is not None else []

    def _atoms_at_ring_offset(self, atom, offset: int) -> list:
        """
        Get all atoms that are `offset` positions away from `atom` when walking
        along any cycle that contains `atom`. Distances are measured along the ring
        itself (not as shortest paths through the whole molecule), so fused ring
        systems do not create shortcuts.
        """
        atom = self.molecule.get_atom(atom)
        out = []
        for cycle in self.get_cycles():
            # cycles from nx.cycle_basis are ordered along the ring
            if atom not in cycle:
                continue
            L = len(cycle)
            i = cycle.index(atom)
            for j, other in enumerate(cycle):
                d = abs(i - j)
                if min(d, L - d) == offset and other not in out:
                    out.append(other)
        return out

    def get_ortho_atoms(self, atom: Union[int, str, tuple, base_classes.Atom]) -> list:
        """
        Get all ortho atoms relative to the given atom in the same cycle.

        Parameters
        ----------
        atom
            The atom to check

        Returns
        -------
        list
            A list of ortho atoms relative to the given atom in the same cycle
        """
        return self._atoms_at_ring_offset(atom, 1)

    def get_meta_atoms(self, atom: Union[int, str, tuple, base_classes.Atom]) -> list:
        """
        Get all meta atoms relative to the given atom in the same cycle.

        Parameters
        ----------
        atom
            The atom to check

        Returns
        -------
        list
            A list of meta atoms relative to the given atom in the same cycle
        """
        return self._atoms_at_ring_offset(atom, 2)

    def get_para_atoms(self, atom: Union[int, str, tuple, base_classes.Atom]) -> list:
        """
        Get all para atoms relative to the given atom in the same cycle.

        Parameters
        ----------
        atom
            The atom to check

        Returns
        -------
        list
            A list of para atoms relative to the given atom in the same cycle
        """
        return self._atoms_at_ring_offset(atom, 3)
