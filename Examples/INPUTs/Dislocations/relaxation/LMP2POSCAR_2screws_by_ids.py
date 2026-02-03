import copy
import numpy as np
from mylammps.inputs.data import lmpData
from myVASP.inputs.inputs import myPOSCAR

fname = "relaxed_screw_min2.dat"
outfname = "Fe588_screw.POSCAR"
a = 2.83037145
burgerm = a*np.sqrt(3)/2
naunit = 7*7*3
nstart = 2
ncell = 4

thisdata = lmpData.from_file(fname, "atomic")
istart = nstart*naunit + 1
iend = (nstart+ncell)*naunit + 1
goods = np.arange(istart, iend).astype(int)
thisdata.atoms = thisdata.atoms.loc[goods]
thisdata.initialization(normalization=False)
xyzs = np.vstack((thisdata.atoms['x'], thisdata.atoms['y'], thisdata.atoms['z']))
xyzmins = np.min(xyzs, axis=1)
print(xyzmins)    
thisdata.modify_atoms(translation=[0, 0, -xyzmins[2]], rotation=None, inds=None, is_cartesian=True,
                     center_coords=False, normalization4symmop=False, normalization=False)
    
newmatrix = copy.deepcopy(thisdata.box.matrix)
newmatrix[2][2] = burgerm * ncell
thisdata.modify_lmpbox(newmatrix, style=1)
thisdata.initialization(normalization=True, style=1)    
thisdata.fracts2coords()    

thisdata.reset_atom_ids()
selects = thisdata.select_by(by="type", vlim=[2, 3], style="INCLUDE", delete=False)

thisdata.to_POSCAR(outfname)
thisPOS =  myPOSCAR.from_file(outfname)
thisPOS.assert_selective_dynamic(selects, style4False=[True, True, False])
#thisPOS.modify_atoms(inds=selects, symbol="Cr")
thisPOS.to_file(outfname)

print("finished " + fname)
