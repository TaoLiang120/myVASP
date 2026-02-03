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

fheaders = ["Fe16"]
fincar = "INCAR.relax"

distypes = ["EOS", "OD", "MD"]
distorts = [[-0.005, -0.001, 0, 0.001, 0.005],
            [0, 0.001, 0.003, 0.006, 0.01],
            [0, 0.001, 0.003, 0.006, 0.01]]

myelements = ["Fe", "H", "He"]
init_magmoms = [2.5, 0.0, 0.0]
for i in range(len(fheaders)):
    fhead = fheaders[i]
    fname = os.path.join(Input_Path, "Elastic", fhead + ".POSCAR")
    basePOS = myPOSCAR.from_file(fname)
    outfoldheader = os.path.join(Work_Path, "Elastic", fhead)
    for j in range(len(distypes)):
        dtype = distypes[j]
        thisds = distorts[j]
        for k in range(len(thisds)):
            thisd = thisds[k]
            outfold = os.path.join(outfoldheader, dtype + str(k))
            if not os.path.isdir(outfold): os.makedirs(outfold)
            thisPOS = basePOS.deepcopy()
            thisPOS.distort_struct(thisd, dtype, dca=0, ca0=1.6, crystal="bcc")

            if Load_CONTCAR:
                thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
            thisPOS.to_file(os.path.join(outfold, "POSCAR"))

            jobtype = "relax"
            jobname = dtype+str(k)
            standard_run(jobtype, thisPOS, outfold, cluster, ncpu,
                 fincar=fincar, ISPIN=2, EDIFFG=-0.01, NELM=50, NSW=100, ISIF=2, GGA=None,
                 style4KPOINTS="dense",
                 jobname=jobname, fsubmission=None,
                 vasp_version="5.4.4", vasp_style="vasp_std", runtime="720:00:00")

            if Execute:
                mySubmission.run(outfold)
