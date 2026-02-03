import os,sys
import numpy as np
import shutil
from pymatgen.io.vasp.outputs import Outcar

import ase.io

class myOUTCAR():
    def __init__(self, outfold):
        self.outfold = outfold

    def get_energy(self, from_OUTCAR = True, ISW=-1):
        if from_OUTCAR:
            u = 0
            pv = 0
            try:
                with open(os.path.join(self.outfold,"OUTCAR"), 'r') as f:
                    for line in f:
                        if 'energy(sigma->0)' in line:
                            u = float(line.split()[-1])
                        elif 'enthalpy' in line:
                            pv = float(line.split()[-1])
            except:
                print("no OUTCAR in " + self.outfold)
            energy = u+pv
        else:
            ind = 0
            energy = 0.0
            try:
                ase.io.write("out" + str(ind)+".traj", ase.io.read(self.outfold+"/vasprun.xml", index=ISW))
                config = ase.io.read("out"+str(ind)+".traj")
                energy = config.get_potential_energy()
            except:
                print("no vasprun.xml in "+self.outfold)
        return energy

    def get_forces(self, ISW=-1, Return_All=False):
        if ISW == -1: last_one_only = True
        else: last_one_only = False
        if Return_All: last_one_only = False
        if os.path.isfile(os.path.join(self.outfold,"OUTCAR")):
            outcar = Outcar(os.path.join(self.outfold,"OUTCAR"))
            try:
                forces = outcar.read_table_pattern(
                header_pattern=r"\sPOSITION\s+TOTAL-FORCE \(eV/Angst\)\n\s-+",
                row_pattern=r"\s+[+-]?\d+\.\d+\s+[+-]?\d+\.\d+\s+[+-]?\d+\.\d+\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)",
                footer_pattern=r"\s--+",
                postprocess=lambda x: float(x),
                last_one_only=last_one_only)
                forces = np.array(forces)
            except:
                forces = np.array([[0,0,0]])
            if len(forces.shape) == 3:
                if Return_All: pass
                else:
                    NSW = forces.shape[0]
                    if ISW == -1: ISW = NSW-1
                    ISW = min(ISW, NSW-1)
                    ISW = max(ISW, 0)
                    forces = forces[ISW,:,:]
            return forces
        else:
            return np.array([[0,0,0]])

class myCHGCAR():
    pass

class myWAVECAR():
    pass
