import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
from mylammps.inputs.data import lmpData
add_vacuum = True
a = 2.83037145
fname = "bcc110_112_111_orth4screw.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [7, 3, 5]
thisPOS.make_supercell(supercell)
burgerm = a*np.sqrt(3)/2
nscrews = 1
thisPOS.create_screw_dislocation(burgerm, nscrews, style="bcc",
                                add_vacuum=add_vacuum, direction=0, lvac=15)
#thisPOS.to_file(thisPOS.full_formula + "_screw.POSCAR")
thisPOS.to_lmpdata(thisPOS.full_formula + "_screw.data")

atom_style = "atomic"
thisdata = lmpData.from_file(thisPOS.full_formula + "_screw.data", atom_style)
thisdata.atoms = thisdata.atoms.sort_values('z')
thisdata.reset_atom_ids()
thisdata.to_file(thisdata.full_formula + "_screw.data")

## relax above xx_screw.dat
## assume the relaxed data is relaxed_screw.dat
thisdata = lmpData.from_file("relaxed_screw.dat", atom_style)
direction = 0
lvac = 15
thisdata.add_vacuum(direction=direction, lvac=lvac, zero_coords=True, thres=[0.5, 0.5, 0.1])
#newaxis = [2, 1, 0]
#thisdata.swap_axes(newaxis)
thisdata.to_file("relaxed_screw_step2.dat")
