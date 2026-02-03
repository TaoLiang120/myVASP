import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
from mylammps.inputs.data import lmpData
'''
fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [[1, -1, 0], [1, 1, -2], [1, 1, 1]]

thisPOS.make_supercell(supercell)
newmatrix = copy.deepcopy(thisPOS.struct.lattice.matrix)
newmatrix[2][2] /= 2.0
thisPOS.modify_lattice(newmatrix, style=2)
thisPOS.to_file("bcc110_112_111_orth4screw.POSCAR")


fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [[1, 1, -2], [1, 1, 1], [1, -1, 0]]

thisPOS.make_supercell(supercell)
newmatrix = copy.deepcopy(thisPOS.struct.lattice.matrix)
newmatrix[1][1] /= 2.0
thisPOS.modify_lattice(newmatrix, style=2)
thisPOS.to_file("bcc112_111_110_orth4edge.POSCAR")

fname = "bcc.POSCAR"
atom_style = "atomic"
basedata = lmpData.from_POSCAR(fname, atom_style)
supercell = [10, 10, 10]
thisdata = basedata.make_supercell_simple(supercell)
thisdata.to_file("bcc_10x10x10.data")
'''

fname = "bcc110_112_111_orth4screw.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
newmatrix = copy.deepcopy(thisPOS.struct.lattice.matrix)
a,b,c = thisPOS.struct.lattice.abc
newmatrix[1][0] = -a/2.0
newmatrix[1][1] = a*np.sqrt(3)/2.0
thisPOS.modify_lattice(newmatrix, style=2)
thisPOS.to_file("bcc101_011_111_hex4screw.POSCAR")
