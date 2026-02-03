#!/bin/bash
import os, sys
import numpy as np
import pandas as pd
import shutil, copy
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

def find_anion_frenkel(fheader, fapp=".POSCAR", anionsym="O"):
    thisstr =Structure.from_file(fheader+fapp)
    a = SpacegroupAnalyzer(thisstr)
    adata = a.get_symmetry_dataset()
    wycks = adata["wyckoffs"]

    #eightA = np.zeros(3, dtype=float)
    eightA = np.array([2.5, 2.5, 2.5])
    #eightA = np.array([0.0, 0.0, 0.0])
    inds = []
    ds = []
    wys = []
    for i, isite in enumerate(thisstr.sites):
        isym = isite.specie.symbol
        wy = wycks[i]
        if isym == anionsym:
            distance = np.linalg.norm(isite.coords-eightA)
            if distance < 4.0:
                ds.append(distance)
                inds.append(i)
                wys.append(wy)                
                print(f"i:{i} isym:{isym} coords:{isite.coords} distance:{distance}")
                print("---")
    print("===")
    ds = np.array(ds)
    print(ds)
    print(wys)
    print(np.min(ds))
    

    slabel = a.get_space_group_symbol()
    snum = a.get_space_group_number()
    plabel = a.get_point_group_symbol()
    pops = a.get_point_group_operations()
    print(f" ss:{slabel} sn:{snum} ps:{plabel}")
    print("---")

def find_space_group(fheader, fapp=".POSCAR", direct=True):
    thisstr =Structure.from_file(fheader+fapp)
    print(f"abc: {thisstr.lattice.abc}")
    print(f"alpha, beta, gamma: {thisstr.lattice.angles}")
    print("===")
    thisprim = thisstr.get_primitive_structure()
    thisprim = thisprim.get_sorted_structure()
    a = SpacegroupAnalyzer(thisprim)
    slabel = a.get_space_group_symbol()
    snum = a.get_space_group_number()
    plabel = a.get_point_group_symbol()
    pops = a.get_point_group_operations()
    print(f" ss:{slabel} sn:{snum} ps:{plabel}")
    print("---")
    poscar = Poscar(thisprim)
    poscar.write_file(fheader+".primitive"+fapp, direct=direct, significant_figures=6)

def make_supercell(fheader, supercell, fapp=".POSCAR", direct=True):
    thisstr = Structure.from_file(fheader+fapp)
    thisstr.make_supercell(supercell)
    thisstr = thisstr.get_sorted_structure()
    poscar = Poscar(thisstr)
    poscar.write_file(fheader+".supercell"+fapp, direct=direct, significant_figures=6)

def compute_distance(icoords, jcoords):
    return(np.linalg.norm(icoords-jcoords))

def check_structure(fheader, fapp=".POSCAR", rcut = 3.8):
    thisstr = Structure.from_file(fheader+fapp)
    nlist = thisstr.get_all_neighbors(rcut)
    for i, isite in enumerate(thisstr.sites):
        isym = isite.specie.symbol
        iCN = len(nlist[i])
        for j, jsite in enumerate(nlist[i]):
            jsym = jsite.specie.symbol
            d = compute_distance(isite.coords, jsite.coords)
            print(f"i:{i} isym: {isym} iCN:{iCN} jsym:{jsym} distance:{d}")
        print("---")


#for fheader in fheaders:
#    print(fheader)
#    #find_anion_frenkel(fheader)
#    find_space_group(fheader)
#    print("0000000")

fheader = "bcc"
#find_space_group(fheader)
#print("0000")


#fheader = fheader + ".primitive"
#find_space_group(fheader)
supercell = np.array([10,10,10])
make_supercell(fheader, supercell)
print("1111")
#fheader = fheader + ".supercell"
#find_space_group(fheader)

#
#fheader = "A40B40O140"
#find_space_group(fheader)
