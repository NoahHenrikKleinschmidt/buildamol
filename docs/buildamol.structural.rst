The structural package
======================

The `structural` package contains modules for dealing with molecular structures - it is the functional core that performs the real action behind most of the methods that are available in the `Molecule` class's methods. 
This includes operations such as computing angles, rotating around bonds, and assembling molecules together.

The `structural` package is divided into several submodules, each of which is described below.

Basic structural operations
---------------------------

The `base` module contains the basic structural operations that are used by the other modules.

.. dropdown:: Basic structural operations
      
   .. automodule:: buildamol.structural.base
      :members:
      :undoc-members:
      :show-inheritance:

Inferring Structural Properties
-------------------------------

The `infer` module contains methods for inferring structural properties from a molecule's atoms and connectivity.
Among these are connections, or atom labels.

.. dropdown:: Inferential structural operations
      
   .. automodule:: buildamol.structural.infer
      :members:
      :imported-members:
      :undoc-members:
      :show-inheritance:

.. dropdown:: SMILES
      
      .. automodule:: buildamol.structural.smiles
         :members:
         :undoc-members:
         :show-inheritance:

Reactivities
------------

The `reactivity` module contains methods for defining reactivities of atom groups (i.e. functional groups) in a molecule in order to guide connectivity between fragments.
These reactivities can be used in conjunction with the `Reaction` class to define how molecules should react with each other. They are the successors of the older `FunctionalGroup` classes.

The built-in ``Sulfide`` (``C-S-C``) and ``Thioester`` (``C(=O)-S-C``)
patterns detect electrophilic sites like ``Ether`` and ``Ester``, respectively.
They identify sulfur as the first atom of the leaving group and do not offer
sites that require opening a ring. Use them with ``Reaction.from_reactivities``
or supply custom ``AutoReact`` pair rules to select these electrophiles.

.. dropdown:: Reactivities
      
   .. automodule:: buildamol.structural.reactivity
      :members:
      :undoc-members:
      :show-inheritance:


Molecular Geometries
--------------------

The `geometry` module contains methods to place atoms in a molecule in a specific geometry.
Defined are the basic geometries: linear, trigonal planar, tetrahedral, trigonal bipyramidal, and octahedral.

.. dropdown:: Molecular Geometries
      
   .. automodule:: buildamol.structural.geometry
      :members:
      :undoc-members:
      :show-inheritance:

Functional Groups
-----------------

.. important::

   Functional groups have now been superseded by the more general `Reactivity` classes! Please refer to the `Reactivity` tutorial for more information.

The `groups` module contains methods for describing functional groups in a molecule in order to guide connectivity between fragments.

.. dropdown:: Functional Groups
      
   .. automodule:: buildamol.structural.groups
      :members:
      :undoc-members:
      :show-inheritance:

Graph Neighborhood in Molecular Structures
------------------------------------------

In order to infer the neighborhoods from connectivity information in molecules, the `neighbors` module defines a `Neighborhood` class that can be used to infer the neighborhoods of atoms in a molecule.

.. dropdown:: Graph Neighborhood in Molecular Structures
      
   .. automodule:: buildamol.structural.neighbors
      :members:
      :undoc-members:
      :show-inheritance:



Assembling Molecules
--------------------

In order to assemble two molecules together there are two modules that are used: `stitch` and `patch`.
The `patch` module defines a `patch` function and corresponding `Patcher` class that can be used to assemble two molecules together using
a `patch` (i.e. a `Linkage` with internal coordinates). The `stitch` module defines a `stitch` function and corresponding `Stitcher` class that can be used to assemble two molecules together using a `recipe` (i.e. a `Linkage` without internal coordinates).


.. tab-set::
   
   .. tab-item:: connector module

      .. automodule:: buildamol.structural.connector
         :members:
         :undoc-members:
         :show-inheritance:

   .. tab-item:: patch module

      .. automodule:: buildamol.structural.patch
         :members:
         :undoc-members:
         :show-inheritance:
   
   .. tab-item:: stitch module

      .. automodule:: buildamol.structural.stitch
         :members:
         :undoc-members:
         :show-inheritance:

   
   .. tab-item:: connector module

      .. automodule:: buildamol.structural.connector
         :members:
         :undoc-members:
         :show-inheritance:

   .. tab-item:: stitching mode
      
      .. automodule:: buildamol.structural.stitch_algorithm
         :members:
         :undoc-members:
         :show-inheritance:
