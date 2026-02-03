import datetime
import os
import numpy as np
import pandas as pd

from myVASP.myglobal import config_vars, Constants
from myVASP.outputs.outputs import myOUTCAR, ASE_config

#Work_Path = config_vars["Work_Path"]
fsummary = "mySummary.csv"
summary_cols = ["directory", "natoms", "volume", "potential_energy", "fermi_energy", "epa", "last_update"]


class mySummary:
    def __init__(self, Work_Path, filename="mySummary.csv"):
        self.Work_Path= Work_Path
        self.filename = filename
        self.full_fname = os.path.join(self.Work_Path, filename)
        if not os.path.isfile(self.full_fname):
            self.df = pd.DataFrame(columns=summary_cols)
            self.df.to_csv(self.full_fname, index=False, float_format=Constants["float_format"], sep="|")
        self.df = pd.read_csv(self.full_fname, sep="|")
        self.df = self.df.sort_values(summary_cols[0])
        self.nentries = len(self.df)
        self.last_access = datetime.datetime.now()

    def to_file(self):
        self.df.to_csv(self.full_fname, index=False, float_format=Constants["float_format"], sep="|")

    @staticmethod
    def generate_default_entry(foldheader):
        thisdict = {}
        for key in summary_cols:
            if key == summary_cols[0]:
                thisdict[key] = foldheader
            elif key == summary_cols[-1]:
                thisdict[key] = str(datetime.datetime.now())
            else:
                thisdict[key] = 0.0
        return thisdict

    def delete_entries_by_inds(self, inds):
        if isinstance(inds, int) or isinstance(inds, np.int_):
            inds = [inds]
        for i in sorted(inds, reverse=True):
            self.df = self.df.drop(index=i)
        self.nentries = len(self.df)

    def select_by_directory(self, instring, style="INC"):
        inds = self.df.index.to_numpy()
        ys = self.df[summary_cols[0]].to_numpy()
        goods = []
        for i in range(len(ys)):
            f = ys[i]
            if style[0:3].upper() == "INC":
                if instring in f:
                    goods.append(inds[i])
            elif style[0:3].upper() == "EXA":
                if instring == f:
                    goods.append(inds[i])
            else:
                if instring not in f:
                    goods.append(inds[i])
        return np.array(goods)

    def select_by(self, by, condition):
        inds = self.df.index.to_numpy()
        ys = self.df[by].to_numpy()
        goods = np.compress(eval(condition), inds)
        return goods

    def get_an_entry(self, foldheader):
        thisdict = mySummary.generate_default_entry(foldheader)
        full_fold = os.path.join(self.Work_Path, foldheader)
        thisoutcar = myOUTCAR(full_fold)
        thisdict["fermi_energy"] = thisoutcar.get_Fermi()
        try:
            thisConfigs = ASE_config.from_vasprunxml(full_fold, index=-1)
        except:
            thisConfigs = ASE_config.from_OUTCAR(full_fold, index=-1)
        config = thisConfigs.configs[-1]
        thisdict["natoms"] = config.get_global_number_of_atoms()
        thisdict["potential_energy"] = config.get_potential_energy()
        volume = config.get_volume()
        thisdict["epa"] = thisdict["potential_energy"] / thisdict["natoms"]
        thisdict["volume"] = volume
        return thisdict

    def update_an_entry(self, foldheader, thisdict):
        flist = self.df[summary_cols[0]].tolist()
        inds = self.df.index.tolist()
        if foldheader in flist:
            ind = flist.index(foldheader)
            self.df.loc[inds[ind]] = thisdict
        else:
            self.df.loc[len(self.df)] = thisdict
        self.df = self.df.sort_values(summary_cols[0])
        self.nentries = len(self.df)

    def add_edit_an_entry(self, foldheader):
        thisdict = self.get_an_entry(foldheader)
        flist = self.df[summary_cols[0]].tolist()
        inds = self.df.index.tolist()
        if foldheader in flist:
            ind = flist.index(foldheader)
            self.df.loc[inds[ind]] = thisdict
        else:
            self.df.loc[len(self.df)] = thisdict
        self.df = self.df.sort_values(summary_cols[0])
        self.nentries = len(self.df)
