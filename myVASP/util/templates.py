import os
from myVASP.myglobal import myElements, myInitGammas, myInitMagmoms
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.submission.submission import mySubmission

def standard_run(jobtype, thisPOS, outfold, cluster, ncpu,
                 Input_Path, POTCAR_Path,
                 fincar=None, ISPIN=2, EDIFFG="None", NELM=50, NSW=100, ISIF=2, ISYM=None, GGA=None,
                 LCHARG=True, ICHARG=0, LMAXMIX=4, NCORE=1, NPAR=None, NELECT=None,
                 Magmom_from_OUTCAR=False, fold4OUTCAR=None,
                 InitMagmoms=myInitMagmoms,
                 LCLIMB=False, IMAGES=7, TEBEG=1000.0, TEEND=1000.0,
                 INIT_GAMMAS=myInitGammas, LANGEVIN_GAMMA_L=1.0, PMASS=10,
                 style4KPOINTS="dense",
                 jobname=None, fsubmission=None, vasp_version="5.4.4", vasp_style="vasp_std", runtime="720:00:00"):
    jobtype = jobtype.lower()
    if not os.path.isdir(outfold): os.makedirs(outfold)

    if ICHARG is None:
        ICHARG = 0
    if jobtype == "nvt":
        fincar_default = "INCAR.nose"
        ISIF = 2
        NELM = 20
        EDIFFG = -0.01
        style4KPOINTS = "normal"
        LCHARG = False
        ICHARG = 0
        ISYM = 0
    elif jobtype == "nvt_langevin":
        fincar_default = "INCAR.Langevin"
        ISIF = 2
        NELM = 20
        EDIFFG = -0.01
        style4KPOINTS = "normal"
        LCHARG = False
        ICHARG = 0
        ISYM = 0
    elif jobtype == "npt":
        fincar_default = "INCAR.Langevin.npt"
        ISIF = 3
        NELM = 20
        EDIFFG = -0.01
        style4KPOINTS = "normal"
        LCHARG = False
        ICHARG = 0
        ISYM = 0
    elif jobtype == "neb":
        fincar_default = "INCAR.NEB"
        ISIF = 2
    elif jobtype == "scan":
        fincar_default = "INCAR.relax"
        ISIF = 2
        EDIFFG = "None"
    else:
        fincar_default = "INCAR.relax"

    if isinstance(fincar, str):
        pass
    else:
        fincar = fincar_default

    thisINCAR = myINCAR(fincar, Input_Path=Input_Path)
    if ISPIN == 2:
        magmoms = thisPOS.get_magmom_list(myElements, InitMagmoms)
        incardict = thisINCAR.get_MAGMOM(thisPOS.nsite_symbols, magmoms)
        if Magmom_from_OUTCAR:
            if fold4OUTCAR is None:
                fold4OUTCAR = outfold
            if thisPOS.natoms >= 200:
                decimals = 0
            else:
                decimals = 1
            if os.path.isfile(os.path.join(fold4OUTCAR, "OUTCAR")):
                try:
                    magstr, magtots = myINCAR.get_MAGMOM_from_OUTCAR(fold4OUTCAR, decimals=decimals)
                    if len(magtots) > 0:
                        incardict["MAGMOM"] = magstr
                    else:
                        pass
                except:
                    pass
    else:
        incardict = thisINCAR.get_MAGMOM(thisPOS.nsite_symbols, [0.0] * len(myElements))

    if ICHARG != 0:
        NELECT = thisINCAR.get_NELECT(thisPOS, ICHARG)
        incardict["NELECT"] = NELECT
    else:
        incardict["NELECT"] = None

    incardict["ISPIN"] = ISPIN
    incardict["EDIFFG"] = EDIFFG
    incardict["NELM"] = NELM
    incardict["NSW"] = NSW
    incardict["ISIF"] = ISIF
    incardict["GGA"] = GGA
    incardict["ISYM"] = ISYM
    incardict["NCORE"] = NCORE
    incardict["NPAR"] = NPAR
    incardict["NELECT"] = NELECT
    incardict["LCHARG"] = LCHARG
    incardict["ICHARG"] = ICHARG
    incardict["LMAXMIX"] = LMAXMIX
    if jobtype == "nvt" or jobtype == "nvt_langevin" or jobtype == "npt":
        incardict["TEBEG"] = TEBEG
        incardict["TEEND"] = TEEND
    if jobtype == "nvt_langevin" or jobtype == "npt":
        gammas = thisPOS.get_gamma_list(myElements, INIT_GAMMAS)
        langevindict = thisINCAR.get_LANGEVIN_GAMMA(gammas)
        incardict["LANGEVIN_GAMMA"] = langevindict["LANGEVIN_GAMMA"]
        incardict["LANGEVIN_GAMMA_L"] = LANGEVIN_GAMMA_L
        incardict["PMASS"] = PMASS
    if jobtype == "neb":
        incardict["LCLIMB"] = LCLIMB
        incardict["IMAGES"] = IMAGES
    thisINCAR.reset_parameters(**incardict)
    thisINCAR.to_file(outfold)

    thisPOTCAR = myPOTCAR(thisPOS.symbols, POTCAR_Path=POTCAR_Path)
    thisPOTCAR.to_file(outfold)

    thisKPOINTS = myKPOINTS("KPOINTS", Input_Path=Input_Path)
    thisKPOINTS.set_standard_density(thisPOS.struct.lattice, style=style4KPOINTS)
    thisKPOINTS.to_file(outfold)

    if isinstance(jobname, str):
        pass
    else:
        jobname = thisPOS.full_formula
    thissub = mySubmission(jobname=jobname, fname=fsubmission, cluster=cluster, ncpu=ncpu, runtime=runtime)
    thissub.to_file(outfold, vasp_version=vasp_version, vasp_style=vasp_style)
