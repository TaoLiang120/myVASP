import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR

fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
radius = 2.0
supercell = [4, 4, 4]
b = 2.82814267976
thisPOS.make_supercell(supercell)
inds = thisPOS.select_by_radius(radius, depress=None, center=[0.5, 0.5, 0.5], is_cartesian=False, delete=False)
cs = thisPOS.struct.sites[inds[0]].coords
thisPOS.delete_sites_by_inds(inds[0])
thisPOS.append("Fe", [cs[0], cs[1]+b/3, cs[2]+b/3], is_cartesian=True)
thisPOS.append("Fe", [cs[0], cs[1]-b/3, cs[2]-b/3], is_cartesian=True)
thisPOS.to_file(thisPOS.full_formula + "_dumbbell011.POSCAR")
