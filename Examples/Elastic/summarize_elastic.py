import os, sys
import shutil
import copy
import pandas as pd
import numpy as np

from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.inputs.inputs import Input_Path, POTCAR_Path
from myVASP.submission.submission import mySubmission
from myVASP.summary.summary import mySummary
from myVASP.elastic.elastic_constant import Elastic_properties

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

thisSummary = mySummary(work_directory=Work_Path, filename="mySummary.csv")

fheaders = ["Fe16"]
distypes = ["EOS", "OD", "MD"]
distorts = [[-0.005, -0.001, 0, 0.001, 0.005],
            [0, 0.001, 0.003, 0.006, 0.01],
            [0, 0.001, 0.003, 0.006, 0.01]]

Elastic_cols = ["data", "Bulk", "volume", "C11", "C12", "C44", "Youngs", "Shear", "Poisson"]
fElastic = "Elastic_summary.csv"
df_elastic = pd.DataFrame(columns=Elastic_cols)


def generate_default_dict(data, cols):
    thisdict = {}
    for key in cols:
        if key == "data":
            thisdict[key] = data
        else:
            thisdict[key] = 0.0
    return thisdict


def assign2dict(thisdict, indict):
    thisdict["Bulk"] = indict["B"]
    thisdict["volume"] = indict["v0"]
    thisdict["C11"] = indict["c11"]
    thisdict["C12"] = indict["c12"]
    thisdict["C44"] = indict["c44"]
    thisdict["Youngs"] = indict["Y"]
    thisdict["Shear"] = indict["G"]
    thisdict["Poisson"] = indict["v"]
    return thisdict


for i in range(len(fheaders)):
    fhead = fheaders[i]
    thisdict = generate_default_dict(fhead, Elastic_cols)

    outfoldheader = os.path.join("Elastic", fhead)
    for j in range(len(distypes)):
        dtype = distypes[j]
        thisds = distorts[j]

        volumes = []
        energies = []
        for k in range(len(thisds)):
            thisd = thisds[k]
            outfold = os.path.join(outfoldheader, dtype + str(k))

            outdict = thisSummary.get_an_entry(outfold)
            volumes.append(outdict["volume"])
            energies.append(outdict["potential_energy"])

            thisSummary.update_an_entry(outfold, outdict)

        if dtype == "EOS":
            EOS_dict = Elastic_properties.EOS_fit(volumes, energies)
        elif dtype == "OD":
            OD_dict = Elastic_properties.distort_fit(np.array(thisds), np.array(energies))
        else:
            MD_dict = Elastic_properties.distort_fit(np.array(thisds), np.array(energies))

    outdict = Elastic_properties.get_cubic_elastic_constants(EOS_dict["B"], EOS_dict["v0"], OD_dict["c_fit"],
                                                             MD_dict["c_fit"])
    thisdict = assign2dict(thisdict, outdict)
    df_elastic.loc[len(df_elastic)] = thisdict

thisSummary.to_file()
df_elastic.to_csv(fElastic, index=False, float_format="%.8f")
