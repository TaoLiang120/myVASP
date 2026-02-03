import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR

add_vacuum = True

fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
supercell = [1, 1, 1]
thisPOS.make_supercell(supercell)
thisPOS.to_file(thisPOS.full_formula + ".POSCAR")


