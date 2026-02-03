import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
from mylammps.inputs.data import lmpData
add_vacuum = False
a = 2.83037145
atom_style = "atomic"

fname = "bcc101_011_111_hex4screw.POSCAR"
thisdata = lmpData.from_POSCAR(fname, atom_style)

cart_coords = np.vstack((thisdata.atoms['x'], thisdata.atoms['y'], thisdata.atoms['z']))
frac_coords = np.vstack((thisdata.atoms['xsn'], thisdata.atoms['ysn'], thisdata.atoms['zsn']))

inv_matrix = copy.deepcopy(thisdata.box.inv_matrix)
matrix = copy.deepcopy(thisdata.box.matrix)

print(f"cart:{cart_coords}")

newcT = np.dot(matrix.T, frac_coords)
print(f"newcT:{newcT}")

newfT = np.dot(inv_matrix.T, cart_coords)
print(f"newfT:{newfT}")

cart = np.array([2.00137485, 1.15549431, 1.63411572])
fcart = np.array([2/3, 1/3, 2/3])

newcT = np.dot(fcart, matrix)
print(f"newcT:{newcT}")

newfT = np.dot(cart, inv_matrix)
print(f"newfT:{newfT}")
