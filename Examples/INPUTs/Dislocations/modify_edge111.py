import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
from mylammps.inputs.data import lmpData
a = 2.83037145
burgerm = a*np.sqrt(3)/2

ylength = 23.2861489895388694
fname = "edge111.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
inds = []
for i in range(len(thisPOS.struct.sites)):
    y = thisPOS.struct.sites[i].coords[1]
    if y < 2.4 or y > 20.5:
        inds.append(i)
thisPOS.delete_sites_by_inds(inds)

newmatrix = copy.deepcopy(thisPOS.struct.lattice.matrix)
newmatrix[1][1] -= 2*burgerm
thisPOS.modify_lattice(newmatrix, style=1)
thisPOS.zero_coords(style=1)
thisPOS.to_file(thisPOS.full_formula + "_modified_edge111.POSCAR", significant_figures=12)
###

