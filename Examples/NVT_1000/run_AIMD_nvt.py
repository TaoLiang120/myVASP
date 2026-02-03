import os,sys
import shutil
import copy

from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.inputs.inputs import Input_Path, POTCAR_Path
from myVASP.submission.submission import mySubmission
from myVASP.util.templates import SCALE4OLD, standard_run
from myVASP.util.sequential_reader import get_myPOS_with_header, copy_CHGCAR, get_folders_with_header

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

Load_CONTCAR  = False
Execute = True
fheaders = ["Fe46H6He4_A"]

jobtype = "nvt" #nvt, npt, NEB, scan, relax

fincar = None #"INCAR.relax"
ISPIN = 2
NELM = 20
NSW = 1000
ISIF = 2
EDIFFG = -0.01 #-0.01 #None
TEBEG = 1000.0
TEEND = 1000.0
start_SPIN2 = False

style4KPOINTS = "normal" # "normal"
jobname = None
cluster = "CONDO"
ncpu = 96
runtime = "720:00:00"
temp = 1000.0
for i in range(len(fheaders)):
    fhead  = fheaders[i]
    fname = os.path.join(Input_Path,  "AIMD", fhead+".POSCAR")
    basePOS = myPOSCAR.from_file(fname)
    basePOS.get_AIMD(temp)
    infold = os.path.join(Work_Path, "NVT_1000", fhead)
    if not os.path.isdir(infold): os.makedirs(infold)
    thishead = "nose"
    thisPOS, nfiles, lastfold = get_myPOS_with_header(basePOS, infold, thishead, start_SPIN2=start_SPIN2)

    outfold = os.path.join(infold, thishead+"_"+str(nfiles))
    jobname = "nose"+str(nfiles)
    if not os.path.isdir(outfold): os.makedirs(outfold)
    copy_CHGCAR(lastfold, outfold, ICHARG=0)

    if Load_CONTCAR:
        thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
    thisPOS.to_file(os.path.join(outfold, "POSCAR"))
    standard_run(jobtype, thisPOS, outfold, cluster, ncpu,
                 fincar=None, ISPIN=ISPIN, EDIFFG=EDIFFG, NELM=NELM, NSW=NSW, ISIF=ISIF,
                 LCHARG=False, ICHARG=0,
                 style4KPOINTS=style4KPOINTS,
                 jobname=jobname, fsubmission=None, runtime=runtime)

    if Execute:
        mySubmission.run(outfold)



