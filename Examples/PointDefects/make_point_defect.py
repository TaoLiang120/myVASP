import os, sys
import numpy as np
import copy
import itertools
from numpy import pi

from myVASP.inputs.inputs import myPOSCAR
'''
fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
radius = 2.0
supercell = [4, 4, 4]
b = 2.83037145
thisPOS.make_supercell(supercell)
inds, xyzs, ds = thisPOS.select_by_radius(radius, depress=None, center=[0.5, 0.5, 0.5], is_cartesian=False, delete=False)
cs = thisPOS.struct.sites[inds[0]].coords
thisPOS.delete_sites_by_inds(inds[0])
thisPOS.append("Fe", [cs[0], cs[1]+b/3, cs[2]+b/3], is_cartesian=True)
thisPOS.append("Fe", [cs[0], cs[1]-b/3, cs[2]-b/3], is_cartesian=True)
thisPOS.to_file(thisPOS.full_formula + "_dumbbell011.POSCAR")
'''
'''
fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
radius = 1.0
supercell = [4, 4, 4]
b = 2.83037145
thisPOS.make_supercell(supercell)
inis, xyzs, ds, ts = thisPOS.select_by_radius(radius, depress=None, center=[0.375, 0.375, 0.375], is_cartesian=False, delete=False)
fins, xyzs, ds, ts = thisPOS.select_by_radius(radius, depress=None, center=[0.5, 0.5, 0.5], is_cartesian=False, delete=False)
inics = thisPOS.struct.sites[inis[0]].coords
fincs = thisPOS.struct.sites[fins[0]].coords
thisPOS.delete_sites_by_inds(inis)
thisPOS.delete_sites_by_inds(fins)

iniPOS = thisPOS.deepcopy()
iniPOS.append("Fe", fincs, is_cartesian=True, validate_proximity=False, properties=None)
iniPOS.to_file(iniPOS.full_formula + "_ini.POSCAR")
finPOS = thisPOS.deepcopy()
finPOS.append("Fe", inics, is_cartesian=True, validate_proximity=False, properties=None)
finPOS.to_file(finPOS.full_formula + "_fin.POSCAR")

for i in range(len(iniPOS.struct.sites)):
    d = np.linalg.norm(iniPOS.struct.sites[i].coords-finPOS.struct.sites[i].coords)
    print(i, d)
'''

fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
radius = 2.0
supercell = [4, 4, 4]
b = 2.83037145
thisPOS.make_supercell(supercell)
inds, xyzs, ds, ts = thisPOS.select_by_radius(radius, depress=None, center=[0.5, 0.5, 0.5], is_cartesian=False, delete=False)
cs = thisPOS.struct.sites[inds[0]].coords
thisPOS.delete_sites_by_inds(inds[0])
thisPOS.append("Fe", [cs[0]+b/4, cs[1]+b/4, cs[2]+b/4], is_cartesian=True)
thisPOS.append("Fe", [cs[0]-b/4, cs[1]-b/4, cs[2]-b/4], is_cartesian=True)
thisPOS.to_file(thisPOS.full_formula + "_dumbbell111.POSCAR")

fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
radius = 2.0
supercell = [4, 4, 4]
b = 2.83037145
thisPOS.make_supercell(supercell)
inds, xyzs, ds, ts = thisPOS.select_by_radius(radius, depress=None, center=[0.5, 0.5, 0.5], is_cartesian=False, delete=False)
cs = thisPOS.struct.sites[inds[0]].coords
thisPOS.delete_sites_by_inds(inds[0])
thisPOS.append("Fe", [cs[0]+b/2.5, cs[1], cs[2]], is_cartesian=True)
thisPOS.append("Fe", [cs[0]-b/2.5, cs[1], cs[2]], is_cartesian=True)
thisPOS.to_file(thisPOS.full_formula + "_dumbbell100.POSCAR")



fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
radius = 2.5
n = 4
supercell = [4, 4, 4]
b = 2.83037145
flength = 0.5/4
thisPOS.make_supercell(supercell)
inds, xyzs, ds, ts = thisPOS.select_by_radius(radius, depress=None, center=[0.5, 0.5-flength, 0.5], is_cartesian=False, delete=False)
for i in inds:
    fcs = thisPOS.struct.sites[i].frac_coords
    print(fcs)
thisPOS.append("Fe", [0.5, 0.5-flength, 0.5], is_cartesian=False)
thisPOS.to_file(thisPOS.full_formula + "_Oct.POSCAR")

fname = "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
radius = 2.5
n = 4
supercell = [4, 4, 4]
b = 2.83037145
flength = 0.5/4
thisPOS.make_supercell(supercell)
inds, xyzs, ds, ts = thisPOS.select_by_radius(radius, depress=None, center=[0.5, 0.5-flength, 0.5], is_cartesian=False, delete=False)
fcs = [0, 0, 0]
center = [0.5, 0.5-flength, 0.5]
nn = 0
for i in inds:
    f = thisPOS.struct.sites[i].frac_coords
    x = f[0] - center[0]
    y = f[1] - center[1]
    if x > flength/5.0 or abs(y) > flength/2.0:
        fcs[0] += f[0]
        fcs[1] += f[1]
        fcs[2] += f[2]
        nn += 1
fcs = np.array(fcs)
fcs /= nn
print(fcs, nn)
thisPOS.append("Fe", fcs, is_cartesian=False)
thisPOS.to_file(thisPOS.full_formula + "_Tet.POSCAR")
