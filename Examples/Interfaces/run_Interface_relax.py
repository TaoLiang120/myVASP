import os,sys
import shutil
import copy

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
app_scale = 1.0 #SCALE4OLD # 1.0

fheaders = ["Fe84S110", "Fe72S111"]
jobtype = "relax" #nvt, npt, NEB, scan, relax

fincar = None #"INCAR.relax"
ISPIN = 2
NELM = 30
NSW = 100
ISIF = 2
EDIFFG = None #-0.01 #None

style4KPOINTS = "dense"  # "normal"
jobname = None
cluster = "CONDO"
ncpu = 96
runtime = "720:00:00"

nx = 4
ny = 7
xrange = 0.5
yrange = 1.0

for i in range(len(fheaders)):
    fhead = fheaders[i]
    fname = os.path.join(Input_Path, "Interfaces", fhead + ".POSCAR")
    outfold = os.path.join(Work_Path, "Interfaces", fhead, "relax")
    if not os.path.isdir(outfold): os.makedirs(outfold)
    thisPOS = myPOSCAR.from_file(fname)
    if Load_CONTCAR:
        thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
    thisPOS.to_file(os.path.join(outfold, "POSCAR"))

    jobname = None
    standard_run(jobtype, thisPOS, outfold, cluster, ncpu,
                 fincar=None, ISPIN=ISPIN, EDIFFG=-0.01, NELM=NELM, NSW=NSW, ISIF=ISIF,
                 LCLIMB=False, TEBEG=1000.0, TEEND=1000.0,
                 style4KPOINTS=style4KPOINTS,
                 jobname=jobname, fsubmission=None, runtime=runtime)

    if Execute:
        mySubmission.run(outfold)
