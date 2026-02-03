import os,sys
import shutil
import copy

from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.inputs.inputs import Input_Path, POTCAR_Path
from myVASP.submission.submission import mySubmission
from myVASP.summary.summary import mySummary
from myVASP.util.templates import SCALE4OLD, standard_run
from myVASP.util.sequential_reader import get_myPOS_with_header, copy_CHGCAR

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

Execute = True
Load_CONTCAR  = True
app_scale = 1.0 #SCALE4OLD # 1.0

fheaders = ["Fe127_ini", "Fe127_fin", "Fe129_dumbbell011"]
fheaders = ["Fe129_dumbbell111", "Fe129_dumbbell100", "Fe129_Oct", "Fe129_Tet"]
fheaders = ["Fe126_divac_2nn", "Fe126_divac"] # "Fe241_9vac"]
fheaders = ["Fe241_9vac"]
fheaders = ["Fe129_dumbbell111", "Fe129_Tet"]
jobtype = "relax" #nvt, npt, NEB, scan, relax

fincar = None #"INCAR.relax"
ISPIN = 1
start_SPIN2 = False
NELM = 30
NSW = 100
ISIF = 2
EDIFFG = -0.01 #None
ICHARG = None

style4KPOINTS = "dense" # "normal"
jobname = None
cluster = "CAMM"
ncpu = 112
runtime = "72:00:00"
nimages = 7
for i in range(len(fheaders)):
    fhead  = fheaders[i]
    fname = os.path.join(Input_Path,  "NEB", fhead+".POSCAR")
    basePOS = myPOSCAR.from_file(fname)
    infold = os.path.join(Work_Path, "NEB", fhead)
    if not os.path.isdir(infold): os.makedirs(infold)

    thisheader = "relax_SPIN"+str(ISPIN)
    thisPOS, nfiles, lastfold = get_myPOS_with_header(basePOS, infold, thisheader, start_SPIN2=start_SPIN2)
    outfold = os.path.join(infold, thisheader + "_"+ str(nfiles))
    if not os.path.isdir(outfold): os.makedirs(outfold)
    copy_CHGCAR(lastfold, outfold, ICHARG=ICHARG)

    if Load_CONTCAR:
        thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
    thisPOS.to_file(os.path.join(outfold, "POSCAR"))

    standard_run(jobtype, thisPOS, outfold, cluster, ncpu,
                 fincar=None, ISPIN=ISPIN, EDIFFG=EDIFFG, NELM=NELM, NSW=NSW, ISIF=ISIF,
                 LCLIMB=False, TEBEG=1000.0, TEEND=1000.0,
                 style4KPOINTS=style4KPOINTS,
                 jobname=jobname, fsubmission=None, runtime=runtime)

    if Execute:
        mySubmission.run(outfold)