import copy
import numpy as np
from mylammps.inputs.data import lmpData
fnames = ["relaxed_010.dat", "relaxed_111.dat", "relaxed_screw.dat"]
outfnames = ["Fe190_edge010.POSCAR", "Fe285_edge111.POSCAR", "Fe462_screw.POSCAR"]
a = 2.83037145
ds = [0, 0, 2]
burgerms = [a, a*np.sqrt(3)/2, a*np.sqrt(3)/2]
xmins =  [-20, -20, -20]
xmaxs = [1000, 1000, 1000]
ymins =  [-20, -20, -20]
ymaxs = [1000, 1000, 1000]
zmins =  [-20, -20, -0.5]
zmaxs = [1000, 1000, burgerms[2]-0.5]
for i in range(2, len(fnames)):
    fname = fnames[i]
    thisdata = lmpData.from_file(fname, "atomic")
    thres = [0.1, 0.1, 0.1]
    thres[ds[i]] = 0.5
    thisdata.zero_coords(thres=thres)
    thisdata.select_by_coords(xlim=[xmins[i], xmaxs[i]],
                              ylim=[ymins[i], ymaxs[i]],
                              zlim=[zmins[i], zmaxs[i]],
                              Fractional=False, style="INCLUDE", delete=True)
    
    #thisdata.modify_atoms(translation=None, rotation=None, inds=None, is_cartesian=True,
    #                 center_coords=False, normalization4symmop=False, normalization=False)
    
    newmatrix = copy.deepcopy(thisdata.box.matrix)
    newmatrix[ds[i]][ds[i]] = burgerms[i]
    thisdata.modify_lmpbox(newmatrix, style=1)
    thisdata.to_POSCAR(outfnames[i])
    print(thisdata.natoms)
    print("finished " + fname)
