import os, sys
import shutil
import copy
from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.inputs.inputs import Input_Path, POTCAR_Path
from myVASP.submission.submission import mySubmission
from myVASP.util.templates import standard_run
from myVASP.summary.summary import mySummary

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

Load_CONTCAR = False
cluster = "CAMM"
ncpu = 224
runtime = "720:00:00"
Execute = False

fheaders = ["Fe2"]
fincar = "INCAR.relax"

myelements = ["Fe", "H", "He"]
init_magmoms = [2.5, 0.0, 0.0]
app_scale = 2.85 / 3.0
for i in range(len(fheaders)):
    fhead = fheaders[i]
    fname = os.path.join(Input_Path, "Grounds", fhead + ".POSCAR")
    outfold = os.path.join(Work_Path, "Grounds", fhead, "relax")
    if not os.path.isdir(outfold): os.makedirs(outfold)
    thisPOS = myPOSCAR.from_file(fname)
    thisPOS.scale_struct(app_scale)
    if Load_CONTCAR:
        thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))

    thisPOS.to_file(os.path.join(outfold, "POSCAR"))

    jobtype = "relax"
    jobname = fhead
    standard_run(jobtype, thisPOS, outfold, cluster, ncpu,
                 fincar=None, ISPIN=2, EDIFFG=-0.01, NELM=50, NSW=100, ISIF=8, GGA=None,
                 style4KPOINTS="dense",
                 jobname=None, fsubmission=None, vasp_version="5.4.4", vasp_style="vasp_std", runtime="720:00:00")

    if Execute:
        mySubmission.run(outfold)
