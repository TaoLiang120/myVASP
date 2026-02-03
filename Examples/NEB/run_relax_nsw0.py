import os,sys
import shutil
import copy

from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.inputs.inputs import Input_Path, POTCAR_Path
from myVASP.submission.submission import mySubmission
from myVASP.summary.summary import mySummary
from myVASP.util.templates import standard_run

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

Load_CONTCAR  = False
Execute = True
ISPIN = 1
fheaders = ["Fe127"]
fincar = "INCAR.relax"
cluster = "CONDO"
ncpu = 48
nimages = 7

for i in range(len(fheaders)):
    fhead  = fheaders[i]
    outfoldheader = os.path.join(Work_Path, "NEB", fhead)
    if not os.path.isdir(outfoldheader): os.makedirs(outfoldheader)
    for k in range(0, nimages+2):
        if k<10:
            outfold = os.path.join(outfoldheader, "0"+str(k))
        else:
            outfold = os.path.join(outfoldheader, str(k))
        if k == 0 or k == nimages+1:
            thisPOS = myPOSCAR.from_file(os.path.join(outfold, "POSCAR"))
        else:
            thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
        thisPOS.to_file(os.path.join(outfold, "POSCAR"))

        standard_run("relax", thisPOS, outfold, cluster, ncpu,
                 fincar=None, ISPIN=ISPIN, EDIFFG=None, NELM=100, NSW=0, ISIF=2,
                 Magmom_from_OUTCAR=True, fold4OUTCAR=None,
                 LCLIMB=False, IMAGES=7, TEBEG=1000.0, TEEND=1000.0,
                 style4KPOINTS="dense",
                 jobname="0"+str(k), fsubmission=None, runtime="720:00:00")

        if Execute:
            mySubmission.run(outfold)

