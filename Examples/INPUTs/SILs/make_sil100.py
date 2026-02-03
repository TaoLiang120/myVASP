import os, sys
import shutil, copy
import numpy as np
import pandas as pd

from pymatgen.core.lattice import Lattice
from myVASP.inputs.inputs import myPOSCAR
from myVASP.inputs.inputs import find_symmop_lattices

a = 2.83037145
bondlength = np.sqrt(3)/2*a

rads = [3.5, 4.78]
for irad in range(len(rads)):
    radius = rads[irad]
    iradius = int(radius)
    fsub = "Fe360_sub_010.POSCAR"
    subPOS = myPOSCAR.from_file(fsub)

    fsil = "SILorg_010.POSCAR"
    silPOS  = myPOSCAR.from_file(fsil)
    silPOS.select_by_radius(radius, depress=1,
            center=[0.5, 0.5, 0.5], is_cartesian=False, delete=True)
    silPOS.to_file("SIL010_r"+str(radius)+".POSCAR")
    outPOS = subPOS.merge_mypos_with_splits(silPOS, bondlength,
                                to_center=[0.5, 0.5, 0.5], is_cartesian=False,
                                splits=[0, -0.25, -0.25], rcut=1.0, tolerance=0.3,
                                modify_lattice=False, newmatrix=None, style=0,
                                add_vacuum=False, lvac=20.0, direction=2)

    outheader = "Fe100_" + "SIL010_r" + str(radius)
    outPOS.to_file(outheader+".POSCAR")
    print(f"==== finish radius{radius} ====")
print(f"==== finish 010 ====")

