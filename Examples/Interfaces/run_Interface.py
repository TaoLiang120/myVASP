import os, sys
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

Execute = False
Load_CONTCAR  = False

fheaders = ["Fe84S110", "Fe72S111"]
jobtype = "scan" #nvt, npt, NEB, scan, relax

fincar = None #"INCAR.relax"
ISPIN = 1
NELM = 20
NSW = 100
ISIF = 2
EDIFFG = None #-0.01 #None

style4KPOINTS = "dense" # "normal"
jobname = None
cluster = "CAMM"
ncpu = 96
runtime = "48:00:00"

nxs = [4, 4]
nys = [7, 1]
xrange=0.5
yrange=1.0
vmins = [0.19, 0.195]
vmaxs = [0.75, 0.785]
for i in range(0, len(fheaders)):
    fhead  = fheaders[i]
    nx = nxs[i]
    ny = nys[i]
    fname = os.path.join(Input_Path, "Interfaces", fhead+".POSCAR")
    outfoldheader = os.path.join(Work_Path, "Interfaces", fhead, "scan")
    if not os.path.isdir(outfoldheader): os.makedirs(outfoldheader)
    basefile = os.path.join(Work_Path, "Interfaces", fhead, "relax", "CONTCAR")
    basePOS = myPOSCAR.from_file(basefile)
    vmin = vmins[i]
    vmax = vmaxs[i]
    inds = basePOS.select_by([-2, -2, vmin], [2, 2, vmax],
            by="frac_coords", style="EXCLUDE", delete=False)
    basePOS.assert_selective_dynamic(inds, style4False=[False, False, False])
    list_pos, list_inddict = basePOS.get_interface_scan(nx, ny, xrange, yrange)
    for ipos in range(len(list_pos)):
        thisPOS = list_pos[ipos]
        namedict = list_inddict[ipos]
        thisname = "x"+str(namedict["ix"])+"y"+str(namedict["iy"])
        outfold = os.path.join(outfoldheader, thisname)
        if not os.path.isdir(outfold): os.makedirs(outfold)
        if Load_CONTCAR:
            thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
        thisPOS.to_file(os.path.join(outfold, "POSCAR"))

        jobname=thisname
        standard_run(jobtype, thisPOS, outfold, cluster, ncpu,
                 fincar=None, ISPIN=ISPIN, EDIFFG=EDIFFG, NELM=NELM, NSW=NSW, ISIF=ISIF,
                 LCLIMB=False, TEBEG=1000.0, TEEND=1000.0,
                 style4KPOINTS=style4KPOINTS,
                 jobname=jobname, fsubmission=None, runtime=runtime)

        if Execute:
            mySubmission.run(outfold)
