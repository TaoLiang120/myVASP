import os,sys
import shutil
import copy

from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.inputs.inputs import Input_Path, POTCAR_Path
from myVASP.submission.submission import mySubmission
from myVASP.util.templates import SCALE4OLD, standard_run
from myVASP.util.sequential_reader import get_myPOS_with_header, copy_CHGCAR

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

Load_CONTCAR  = False
Execute = True
start_SPIN2 = False
runtime = "720:00:00"

fheaders = ["Fe462_screw", "Fe285_edge111"]
fheaders = ["Fe462_screw"] #, "Fe285_edge111"]
fincar = "INCAR.relax"
cluster = "CAMM"
ncpu = 224
ISPIN = 1
LCHARG = True
ICHARG = None
LMAXMIX = 4
EDIFFG = -0.01
NSW = 100
NELM = 20
fold4OUTCAR = None
for i in range(len(fheaders)):
    fhead  = fheaders[i]
    fname = os.path.join(Input_Path,  "Dislocations", fhead+".POSCAR")
    basePOS = myPOSCAR.from_file(fname)
    infold = os.path.join(Work_Path, "Dislocations", fhead)
    if not os.path.isdir(infold):
        os.makedirs(infold)

    thisheader = "relax_SPIN"+str(ISPIN)
    thisPOS, nfiles, lastfold = get_myPOS_with_header(basePOS, infold, thisheader, start_SPIN2=start_SPIN2)
    outfold = os.path.join(infold, thisheader + "_"+ str(nfiles))
    if not os.path.isdir(outfold):
        os.makedirs(outfold)

    copy_CHGCAR(lastfold, outfold, ICHARG=ICHARG)
    if Load_CONTCAR:
        thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))

    thisPOS.to_file(os.path.join(outfold, "POSCAR"))

    standard_run("relax", thisPOS, outfold, cluster, ncpu,
                 fincar=None, ISPIN=ISPIN, EDIFFG=EDIFFG, NELM=NELM, NSW=NSW,
                 ISIF=2, LCHARG=LCHARG, ICHARG = ICHARG, LMAXMIX=LMAXMIX,
                 Magmom_from_OUTCAR=False, fold4OUTCAR=fold4OUTCAR,
                 style4KPOINTS="dense",
                 jobname=None, fsubmission=None, runtime=runtime)

    if Execute:
        mySubmission.run(outfold)