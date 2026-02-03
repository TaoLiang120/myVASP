import os
import shutil
from myVASP.inputs.inputs import myPOSCAR

def get_folders_with_header(infold, thisheader):
    foldnames = []
    for foldname in os.listdir(infold):
        if thisheader in foldname:
            foldnames.append(foldname)
    foldnames.sort()
    return foldnames
def get_myPOS_with_header(basePOS, infold, thisheader, start_SPIN2=False):
    header4search = thisheader
    if start_SPIN2:
        header4search = thisheader.replace("SPIN2", "SPIN1")
    foldnames = get_folders_with_header(infold, header4search)
    nfiles = len(foldnames)

    if nfiles == 0:
        thisPOS = basePOS.deepcopy()
        lastfold = None
    else:
        lastfold = os.path.join(infold, foldnames[-1])
        if os.path.isfile(os.path.join(lastfold, "CONTCAR")):
            thisPOS = myPOSCAR.from_file(os.path.join(lastfold, "CONTCAR"))
            if thisPOS.natoms != basePOS.natoms:
                raise ValueError(lastfold + "CONTCAR is not correct!")
        else:
            thisPOS = myPOSCAR.from_file(os.path.join(lastfold, "POSCAR"))
            if thisPOS.natoms != basePOS.natoms:
                raise ValueError(lastfold + "POSCAR is not correct!")
            nfiles -= 1

    if start_SPIN2:
        nfiles = 0

    return thisPOS, nfiles, lastfold

def copy_CHGCAR(lastfold, outfold, ICHARG=None):
    if lastfold is None:
        ICHARG = 0
    else:
        if os.path.isfile(os.path.join(lastfold, "CHGCAR")):
            if os.path.getsize(os.path.join(lastfold, "CHGCAR")) > 1000:
                shutil.copy(os.path.join(lastfold, "CHGCAR"), os.path.join(outfold, "CHGCAR"))
                if isinstance(ICHARG, int):
                    pass
                else:
                    ICHARG = 1
            else:
                ICHARG = 0
        else:
            ICHARG = 0

