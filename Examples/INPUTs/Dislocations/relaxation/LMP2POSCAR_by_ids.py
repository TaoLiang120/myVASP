import copy
import numpy as np
from mylammps.inputs.data import lmpData
fnames = ["relaxed_010.dat", "relaxed_111.dat", "relaxed_screw.dat"]
outfnames = ["Fe190_edge010.POSCAR", "Fe285_edge111.POSCAR", "Fe462_screw.POSCAR"]
a = 2.83037145
ds = [0, 0, 2]
burgerms = [a, a*np.sqrt(3)/2, a*np.sqrt(3)/2]
naunits =  [190, 285, 462]
nstarts  = [7, 7, 7]
for i in range(2, len(fnames)):
    fname = fnames[i]
    thisdata = lmpData.from_file(fname, "atomic")
    nstart = nstarts[i]
    naunit = naunits[i]
    istart = nstart*naunit + 1
    iend = (nstart+1)*naunit + 1
    goods = np.arange(istart, iend).astype(int)
    thisdata.atoms = thisdata.atoms.loc[goods]
    thisdata.initialization(normalization=False)
    xyzs = np.vstack((thisdata.atoms['x'], thisdata.atoms['y'], thisdata.atoms['z']))
    xyzmins = np.min(xyzs, axis=1)
    print(xyzmins)    
    thisdata.modify_atoms(translation=-xyzmins, rotation=None, inds=None, is_cartesian=True,
                     center_coords=False, normalization4symmop=False, normalization=False)
    
    newmatrix = copy.deepcopy(thisdata.box.matrix)
    newmatrix[ds[i]][ds[i]] = burgerms[i]
    thisdata.modify_lmpbox(newmatrix, style=1)
    thisdata.initialization(normalization=True, style=1)    
    thisdata.fracts2coords()    

    thisdata.to_POSCAR(outfnames[i])
    print(thisdata.natoms)
    print("finished " + fname)
