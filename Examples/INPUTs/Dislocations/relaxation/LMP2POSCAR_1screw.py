import copy
import numpy as np
from mylammps.inputs.data import lmpData
fnames = ["relaxed_screw1_step1.dat"]
a = 2.83037145
lengths = [np.sqrt(2)*a, np.sqrt(6)*a, np.sqrt(3)/2*a]
nlayers_del = 2
len_layer = np.sqrt(6)*a/6
direct_del = 1
burgerms = [a*np.sqrt(3)/2]
nunits = [6, 3, 6]
mins =  [19, 20, -20]
boxlengths = [lengths[0]*nunits[0], lengths[1]*nunits[1]-len_layer*nlayers_del, lengths[2]*nunits[2]]
maxs = [mins[0]+boxlengths[0] -0.2, mins[1]+boxlengths[1] - 0.2, 1000]
for i in range(len(fnames)):
    fname = fnames[i]
    thisdata = lmpData.from_file(fname, "atomic")
    thisdata.select_by_coords(xlim=[mins[0], maxs[0]],
                              ylim=[mins[1], maxs[1]],
                              zlim=[mins[2], maxs[2]],
                              Fractional=False, style="INCLUDE", delete=True)
    xyzs = np.vstack((thisdata.atoms['x'], thisdata.atoms['y'], thisdata.atoms['z']))
    minxyzs = np.min(xyzs, axis=1)
    thisdata.modify_atoms(translation=-minxyzs, rotation=None, inds=None, is_cartesian=True,
                     center_coords=False, normalization4symmop=False, normalization=False)    
    newmatrix = copy.deepcopy(thisdata.box.matrix)
    newmatrix[0][0] = boxlengths[0]
    newmatrix[1][1] = boxlengths[1]
    newmatrix[2][2] = boxlengths[2]
    thisdata.modify_lmpbox(newmatrix, style=1)
    thisdata.add_vacuum(lvac=15, direction=0)
    thisdata.reset_atom_ids()
    thisdata.to_file(thisdata.full_formula+"_screw.dat", "atomic")
    thisdata.to_POSCAR(thisdata.full_formula+".POSCAR")
    print(thisdata.natoms)
    print("finished " + fname)
