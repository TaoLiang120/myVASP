import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR



fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [[1, 1, -2], [1, 1, 1], [1, -1, 0]]

thisPOS.make_supercell(supercell)
newmatrix = copy.deepcopy(thisPOS.struct.lattice.matrix)
newmatrix[1][1] /= 2.0
thisPOS.modify_lattice(newmatrix, style=2)
thisPOS.to_file("bcc112_111_110.POSCAR")
