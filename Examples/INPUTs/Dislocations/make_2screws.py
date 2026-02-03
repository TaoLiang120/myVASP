import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
from mylammps.inputs.data import lmpData
a = 2.83037145
burgerm = a*np.sqrt(3)/2

def find_inds4screws_dynamics(thisPOS, style=0):
    centers = [np.array([1/3, 2/3, 0.5]), np.array([2/3, 1/3, 0.5])]
    shifts_0 = [np.array([a*np.sqrt(2)/6, -a*np.sqrt(6)/6, 0]),
              np.array([-a*np.sqrt(2)/6, a*np.sqrt(6)/6, 0])]
    shifts_1 = [np.zeros(3,dtype=float), np.zeros(3, dtype=float)]
    rcuts = [a/2, burgerm]

    selects = np.array([], dtype=int)
    for icen in range(len(centers)):
        fcenter = centers[icen]
        center = np.dot(fcenter, thisPOS.struct.lattice.matrix)
        if style == 0:
            thisshift = shifts_0[icen]
        else:
            thisshift = shifts_1[icen]
        center += thisshift 
        inds, xyzs, ds, ts = thisPOS.select_by_radius(rcuts[style], center=center, is_cartesian=True, depress=2, sort=True)
        print(center, ds)
        selects = np.append(selects, inds)
    print(len(np.unique(selects)))
    print(len(selects))
    return selects

###
fname = "bcc101_011_111_hex4screw.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [7, 7, 1]
thisPOS.make_supercell(supercell)
nscrews = 2
add_vacuum = False
thisPOS.create_screw_dislocation(burgerm, nscrews, style="bcc",
                                add_vacuum=add_vacuum, direction=0, lvac=15)

selects = find_inds4screws_dynamics(thisPOS, style=1)
thisPOS.assert_selective_dynamic(selects, style4False=[True, True, False])
thisPOS.modify_atoms(inds=selects, symbol="Cr")

thisPOS.zero_coords(thres=[0, 0, 0], style=1)
thisPOS.to_file(thisPOS.full_formula + "_screw.POSCAR", significant_figures=12)
thisPOS = myPOSCAR.from_file(thisPOS.full_formula + "_screw.POSCAR")
thisPOS.zero_coords(thres=[0, 0, 0])
thisPOS.to_file(thisPOS.full_formula + "_screw.POSCAR", significant_figures=12)

###

