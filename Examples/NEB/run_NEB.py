import os,sys
import shutil
import copy
import numpy as np

from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.inputs.inputs import Input_Path, POTCAR_Path
from myVASP.submission.submission import mySubmission
from myVASP.summary.summary import mySummary
from myVASP.util.templates import SCALE4OLD, standard_run

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

Execute = True
Load_CONTCAR  = False

fheaders = ["Fe127"]
jobtype = "NEB" #nvt, npt, NEB, scan, relax

fincar = None #"INCAR.relax"
ISPIN = 1
NELM = 30
NSW = 100
ISIF = 2
EDIFFG = -0.01 #-0.01 #None

style4KPOINTS = "dense" # "normal"
jobname = None
cluster = "CAMM"
ncpu = 112
runtime = "24:00:00"
nimages = 7

fincar = "INCAR.NEB"

def insert_selective(mypos):
    fixpairs =[[[0.0, 0.0, 0.0],[0.875, 0.875, 0.875]],
               [[0.0, 0.0, 0.875],[0.875, 0.875, 0.0]],
               [[0.0, 0.875, 0.0],[0.875, 0.0, 0.875]],
               [[0.875, 0.0, 0.0],[0.0, 0.875, 0.875]]]

    inds = np.array([]).astype(int)
    for ipair in range(len(fixpairs)):
        fs = fixpairs[ipair]
        for iatom in range(len(fs)):
            xyz = fs[iatom]
            thisinds, xyzs, ds, specs = mypos.select_by_radius(2.9, depress=None, center=xyz,
                        is_cartesian=False, delete=False, sort=False)
            isorts = np.argsort(ds)
            ds = ds[isorts]
            thisinds = thisinds[isorts]
            xyzs = xyzs[isorts]
            for i in range(len(isorts)):
                if ds[i] > 0.5 and ds[i] < 1.6:
                    inds = np.append(inds, [thisinds[i]])
    print(inds)
    print("===")
    mypos.assert_selective_dynamic(inds)

for i in range(len(fheaders)):
    fhead  = fheaders[i]
    outfoldheader = os.path.join(Work_Path, "NEB", fhead)
    if not os.path.isdir(outfoldheader): os.makedirs(outfoldheader)
    ini_fname =  os.path.join(Work_Path, "NEB", fhead + "_ini", "relax", "CONTCAR")
    iniPOS = myPOSCAR.from_file(ini_fname)
    fin_fname =  os.path.join(Work_Path, "NEB", fhead + "_fin", "relax", "CONTCAR")
    finPOS = myPOSCAR.from_file(fin_fname)
    insert_selective(iniPOS)
    insert_selective(finPOS)

    list_POS = iniPOS.linear_interpolate_mypos(finPOS, nimages)
    for k in range(len(list_POS)):
        thisPOS = list_POS[k]
        if k < 10:
            outfold = os.path.join(outfoldheader, "0"+str(k))
        else:
            outfold = os.path.join(outfoldheader, str(k))
        if not os.path.isdir(outfold): os.makedirs(outfold)
        insert_selective(thisPOS)
        if Load_CONTCAR:
            thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
        thisPOS.to_file(os.path.join(outfold, "POSCAR"))

    standard_run(jobtype, iniPOS, outfoldheader, cluster, ncpu,
                 fincar=None, ISPIN=ISPIN, EDIFFG=EDIFFG, NELM=NELM, NSW=NSW, ISIF=ISIF,
                 LCLIMB=True, IMAGES=nimages, TEBEG=1000.0, TEEND=1000.0,
                 style4KPOINTS=style4KPOINTS,
                 jobname=jobname, fsubmission=None, runtime=runtime)

    if Execute:
        mySubmission.run(outfoldheader)

