import os, sys
import shutil, copy
import numpy as np
import pandas as pd

from pymatgen.core.lattice import Lattice
from myVASP.inputs.inputs import myPOSCAR
from myVASP.inputs.inputs import find_symmop_lattices

a = 2.83037145
bondlength = np.sqrt(3)/2*a
rads = [3.5]
for irad in range(len(rads)):
    burgerm = np.sqrt(3)/2*a
    radius = rads[irad]
    fsub = "Fe288_sub_111.POSCAR"
    subPOS = myPOSCAR.from_file(fsub)

    fsil = "SILorg_111.POSCAR"
    silPOS = myPOSCAR.from_file(fsil)
    fcen, cen = silPOS.find_center(zero_coords=False)
    cen[1] = bondlength/3
    inds, xyzs, ds = silPOS.select_by_radius(bondlength+0.1, depress=None,
            center=cen, is_cartesian=True, delete=False)
    isorts = np.argsort(ds)
    xyzs = xyzs[isorts]
    for i in range(len(isorts)):
        if abs(xyzs[i][1] - bondlength/3) < 0.1:
            laycen = copy.deepcopy(xyzs[i])
            break

    silPOS.select_by_radius(radius, depress=1,
            center=laycen, is_cartesian=True, delete=True)

    silPOS.to_file("SIL111_r"+str(radius)+".POSCAR")
    outPOS = subPOS.mergy_data_with_splits(silPOS, bondlength,
                                to_center=[0.5, 0.5, 0.5], is_cartesian=False,
                                splits=[0.0, 0.25, -0.25], rcut=1.0, tolerance=0.3,
                                modify_lattice=False, newmatrix=None, style=0,
                                add_vacuum=False, lvac=20.0, direction=2)

    outheader = "Fe111_" + "SIL111_r" + str(radius)
    outPOS.to_file(outheader+".POSCAR")
    print(f"==== finish radius{radius} ====")
print(f"==== finish 111 ====")


