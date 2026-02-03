import os

import ase
import ase.io
import numpy as np
from pymatgen.io.vasp.outputs import Outcar


class myOUTCAR:
    def __init__(self, outfold):
        self.outfold = outfold
        if os.path.isfile(os.path.join(self.outfold, "OUTCAR")):
            with open(os.path.join(self.outfold, "OUTCAR"), 'r') as f:
                self.lines = f.readlines()
        else:
            self.lines = []
            print("no OUTCAR in " + self.outfold)

    def get_energy(self):
        energy = 0.0
        u = 0
        pv = 0
        for line in self.lines:
            if 'energy(sigma->0)' in line:
                u = float(line.split()[-1])
            elif 'enthalpy' in line:
                pv = float(line.split()[-1])
            energy = u + pv
        return energy

    def get_forces(self):
        last_one_only = True
        if os.path.isfile(os.path.join(self.outfold, "OUTCAR")):
            outcar = Outcar(os.path.join(self.outfold, "OUTCAR"))
            forces = outcar.read_table_pattern(
                header_pattern=r"\sPOSITION\s+TOTAL-FORCE \(eV/Angst\)\n\s-+",
                row_pattern=r"\s+[+-]?\d+\.\d+\s+[+-]?\d+\.\d+\s+[+-]?\d+\.\d+\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)",
                footer_pattern=r"\s--+",
                postprocess=lambda x: float(x),
                last_one_only=last_one_only)
            forces = np.array(forces)
        else:
            forces = np.array([[0, 0, 0]])
        return forces

    def get_Fermi(self):
        e = 0.0
        for line in self.lines:
            if 'E-fermi :' in line:
                line = line.strip()
                lines = line.split('E-fermi :')
                line = lines[1].strip()
                lines = line.split()
                e = float(lines[0])
        return e

    def get_magnetisation(self):
        f = os.path.join(self.outfold, "OUTCAR")
        thisout = Outcar(f)
        return thisout.magnetization

class ASE_config:
    def __init__(self, configs):
        if isinstance(configs, list):
            pass
        elif isinstance(configs, np.ndarray):
            configs = list(configs)
        elif isinstance(configs, ase.atoms.Atoms):
            configs = [configs]
        else:
            print("configs must be ase.atoms.Atoms or a list of ase.atoms.Atoms.")
            quit()
        self.configs = configs
        self.nconfigs = len(self.configs)

    @classmethod
    def from_vasprunxml(cls, filepath, index=":"):
        """
        :param filepath: filepath for vasprun.xml
        :param index:
            index = 0 : first configuration
            index=-2: second to last
            index=':' or index=slice(None): all
            index='-3:' or index=slice(-3, None): three last
            index='::2' or index=slice(0, None, 2): even
            index='1::2' or index=slice(1, None, 2): odd
        :return: list of ASE.atoms.Atoms
        """
        ase.io.write("out" + ".traj", ase.io.read(filepath + "/vasprun.xml", index=index))
        configs = ase.io.read("out.traj", index=index)
        thisins = cls(configs)
        return thisins


    @classmethod
    def from_OUTCAR(cls, filepath, index=":"):
        """
        :param filepath: filepath for vasprun.xml
        :param index:
            index = 0 : first configuration
            index=-2: second to last
            index=':' or index=slice(None): all
            index='-3:' or index=slice(-3, None): three last
            index='::2' or index=slice(0, None, 2): even
            index='1::2' or index=slice(1, None, 2): odd
        :return: list of ASE.atoms.Atoms
        """
        ase.io.write("out" + ".traj", ase.io.read(filepath + "/OUTCAR", index=index))
        configs = ase.io.read("out.traj", index=index)
        thisins = cls(configs)
        return thisins

class myCHGCAR:
    pass


class myWAVECAR:
    pass
