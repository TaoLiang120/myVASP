#!/bin/bash
import os, sys
import numpy as np
import pandas as pd
import shutil, copy
import itertools
from pymatgen.core.structure import Structure, Molecule
from pymatgen.core.lattice import Lattice
from pymatgen.core.composition import Composition
from pymatgen.core.periodic_table import Element, DummySpecie
from pymatgen.core.sites import Site
from pymatgen.core.bonds import CovalentBond, bond_lengths, obtain_all_bond_lengths, get_bond_length
from pymatgen.io.vasp.inputs import Poscar, Incar, Kpoints, Potcar, VaspInput
import pymatgen.io.vasp.sets as InputSets
from pymatgen.symmetry.analyzer import (
    PointGroupAnalyzer,
    SpacegroupAnalyzer,
)

thisstr = Structure.from_file("test.POSCAR")
print(thisstr.composition.formula)
print(thisstr.composition.reduced_composition)

syms = [site.specie.symbol for site in thisstr]
site_syms = [a[0] for a in itertools.groupby(syms)]
natoms_str = [len(tuple(a[1])) for a in itertools.groupby(syms)]
print(syms)
print(site_syms)
print(natoms_str)
thisstr = thisstr.get_sorted_structure()
print(thisstr.composition.reduced_formula)
print(thisstr.composition.reduced_composition)
p = Poscar(thisstr)
p.write_file("out.POSCAR")
