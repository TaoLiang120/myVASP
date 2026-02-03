import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
from mylammps.inputs.data import lmpData
add_vacuum = True
a = 2.83037145

'''
fname = "bcc110_112_111_orth4screw.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [11, 7, 9]
thisPOS.make_supercell(supercell)
burgerm = a*np.sqrt(3)/2
nscrews = 4
thisPOS.create_screw_dislocation(burgerm, nscrews, style="bcc", add_vacuum=False)
#thisPOS.to_file(thisPOS.full_formula + "_screw.POSCAR")
thisPOS.to_lmpdata(thisPOS.full_formula + "_screw.data")

atom_style = "atomic"
thisdata = lmpData.from_file(thisPOS.full_formula + "_screw.data", atom_style)
thisdata.atoms = thisdata.atoms.sort_values('z')
thisdata.reset_atom_ids()
thisdata.to_file(thisdata.full_formula + "_screw.data")
'''


fname = "bcc112_111_110_orth4edge.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [1, 8, 5]
thisPOS.make_supercell(supercell)
burgerm = a*np.sqrt(3)/2
thisPOS.create_edge_dislocation(burgerm, nedges=1,  add_vacuum=add_vacuum, lvac=15.0)
#thisPOS.modify_atoms(translation=[0, 0, 0.25], is_cartesian=False)
print(thisPOS.natoms)
thisPOS.to_file(thisPOS.full_formula + "_edge111.POSCAR")
thisPOS.to_lmpdata(thisPOS.full_formula + "_edge111.data")


'''
fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [1, 10, 10]
thisPOS.make_supercell(supercell)
burgerm = a
thisPOS.create_edge_dislocation(burgerm, nedges=1,  add_vacuum=add_vacuum, lvac=15.0)
#thisPOS.modify_atoms(translation=[0, 0, 0.25], is_cartesian=False)
thisPOS.to_file(thisPOS.full_formula + "_edge010.POSCAR")
thisPOS.to_lmpdata(thisPOS.full_formula + "_edge010.data")
'''

'''
fname = "bcc_10x10x10.data"
atom_style = "atomic"
basedata = lmpData.from_file(fname, atom_style)
burgerm = a
supercell = [1, 2, 2]
thisdata = basedata.make_supercell(supercell)
thisdata.create_edge_dislocation(burgerm, nedges=1, add_vacuum=add_vacuum, lvac=15.0)
thisdata.to_file(thisPOS.full_formula + "_edge010.data")
print(thisPOS.struct.lattice.matrix)
'''

