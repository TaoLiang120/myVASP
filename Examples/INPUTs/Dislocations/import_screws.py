import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
from mylammps.inputs.data import lmpData
add_vacuum = False
a = 2.83037145
scale = a / 3.0

fname = "bcc_screw.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
thisPOS.scale_struct(scale)
supercell = [1, 1, 6]
thisPOS.make_supercell(supercell)
#thisPOS.to_file(thisPOS.full_formula + "_screw.POSCAR")
thisPOS.to_lmpdata(thisPOS.full_formula + "_screw.data")

atom_style = "atomic"
thisdata = lmpData.from_file(thisPOS.full_formula + "_screw.data", atom_style)

'''
selects = thisdata.select_by_radius(burgerm, center=[1/3, 2/3, 0.5], is_cartesian=False, depress=2)
thisdata.modify_atoms(inds=selects[0], types=2,
                      ff_elements=["Fe", "Fe"], atomic_masses=[55.85, 55.85])
selects = thisdata.select_by_radius(burgerm, center=[2/3, 1/3, 0.5], is_cartesian=False, depress=2)
thisdata.modify_atoms(inds=selects[0], types=2,
                      ff_elements=["Fe", "Fe"], atomic_masses=[55.85, 55.85])
'''

thisdata.atoms = thisdata.atoms.sort_values('z')
thisdata.reset_atom_ids()
thisdata.to_file(thisdata.full_formula + "_screw.data")


