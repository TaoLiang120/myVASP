import os
import numpy as np
import copy
from itertools import combinations
from myVASP.myglobal import myElements

from myVASP.myglobal import config_vars
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.submission.submission import mySubmission

#Input_Path = config_vars["Input_Path"]
#Work_Path = config_vars["Work_Path"]

Load_CONTCAR  = False
cluster = "OPEN"
ncpu = 4
runtime = "24:00:00"
Execute = True

fincar = "INCAR.relax"

natoms_all = [2, 3, 4]
natoms_max = 4

elements = ["Fe", "H", "He"]
elements4pos = ["Fe", "H", "He"]
rmins = [0.5, 0.25, 0.35]
rmaxs = [1.0, 0.5, 0.7]
nrs = 7
INIT_MAGMOMs = [2.5, 0.1, 0.1]
neles = len(elements)

isCr = None
isFe = None
isCr4INCAR = False
thisfolder = "Molecule_scan_w_H2"

def get_composition_space(ncomp, npmax, ncomstart=None, isCr=None, isFe=None):
    composition_spaces = []
    nmax = min(ncomp, npmax)
    if ncomstart is None:
        ncomstart = 1
    for ncom in range(ncomstart, nmax+1):
        inds = np.arange(ncomp, dtype=int)
        combs = combinations(inds, ncom)
        for comb in list(combs):
            if isCr:
                try:
                    idCr = elements.index("Cr")
                except:
                    idCr = -1
                if comb[0] == idCr:
                    composition_spaces.append(comb)
            else:
                if isFe:
                    try:
                        idFe = elements.index("Fe")
                    except:
                        idFe = -1
                    if comb[0] == idFe:
                        composition_spaces.append(comb)
                else:
                    composition_spaces.append(comb)
    return composition_spaces

def get_iatoms(list_cs):
    def generate_ncomp(cs, n, list_iatoms):
        ncs = len(cs)
        base_iatoms = np.zeros(len(myElements), dtype=int)
        for i in range(ncs):
            iele = cs[i]
            base_iatoms[iele] = 1
        nleft = n - ncs
        if nleft == 0:
            list_iatoms.append(base_iatoms)
        else:
            thiscombs = get_composition_space(ncs, nleft, ncomstart=1, isCr=None, isFe=None)
            for comb in list(thiscombs):
                thisncs = len(comb)
                if thisncs == 1:
                    thisiatoms = copy.deepcopy(base_iatoms)
                    for i in range(thisncs):
                        itype = comb[i]
                        iele = cs[itype]
                        thisiatoms[iele] += nleft
                    list_iatoms.append(thisiatoms)
                elif thisncs == 2 and nleft == 2:
                    thisiatoms = copy.deepcopy(base_iatoms)
                    for i in range(thisncs):
                        itype = comb[i]
                        iele = cs[itype]
                        thisiatoms[iele] += 1
                    list_iatoms.append(thisiatoms)
                elif thisncs == 2 and nleft == 3:
                    thisiatoms = copy.deepcopy(base_iatoms)
                    for i in range(thisncs):
                        itype = comb[i]
                        iele = cs[itype]
                        if i == 0:
                            thisiatoms[iele] += 2
                        else:
                            thisiatoms[iele] += 1
                    list_iatoms.append(thisiatoms)
                    thisiatoms = copy.deepcopy(base_iatoms)
                    for i in range(thisncs):
                        itype = comb[i]
                        iele = cs[itype]
                        if i == 0:
                            thisiatoms[iele] += 1
                        else:
                            thisiatoms[iele] += 2
                    list_iatoms.append(thisiatoms)
                elif thisncs == 3 and nleft == 3:
                    thisiatoms = copy.deepcopy(base_iatoms)
                    for i in range(thisncs):
                        itype = comb[i]
                        iele = cs[itype]
                        thisiatoms[iele] += 1
                    list_iatoms.append(thisiatoms)
                return list_iatoms

    list_iatoms = []
    for n in natoms_all:
        for compspace in list_cs:
            if len(compspace) > n:
                pass
            else:
                list_iatoms = generate_ncomp(compspace, n, list_iatoms)
    return list_iatoms

def get_mypos_inputs(iatoms):
    compstr = ""
    natoms = 0
    symbols = []
    iatoms_sym = []
    for i in range(len(iatoms)):
        n = iatoms[i]
        if n != 0:
            compstr += elements4pos[i]+str(n)
            natoms += n
            symbols.append(elements4pos[i])
            iatoms_sym.append(n)
    return compstr, natoms, symbols, iatoms_sym

def get_scales(iatoms):
    thismins = []
    thismaxs = []
    for i in range(len(iatoms)):
        n = iatoms[i]
        if n > 1:
            thismin = rmins[i] + rmins[i]
            thismax = rmaxs[i] + rmaxs[i]
            thismins.append(thismin)
            thismaxs.append(thismax)
        for j in range(i+1, len(iatoms)):
            m = iatoms[j]
            if m > 1:
                thismin = rmins[j] + rmins[j]
                thismax = rmaxs[j] + rmaxs[j]
                thismins.append(thismin)
                thismaxs.append(thismax)
            if n > 0 and m > 0:
                thismin = rmins[i] + rmins[j]
                thismax = rmaxs[i] + rmaxs[j]
                thismins.append(thismin)
                thismaxs.append(thismax)
    dmin = np.max(np.array(thismins))
    dmax = np.max(np.array(thismaxs))
    scales = np.linspace(dmin, dmax, nrs)
    return scales

def get_magmom_list(thisPOS, init_magmom=INIT_MAGMOMs):
    magmom_list = []
    for sym in thisPOS.symbols:
        isym = elements4pos.index(sym)
        magmom_list.append(init_magmom[isym])
    return magmom_list

def iatoms_transform(iatoms):
    iatoms_trans = np.append(np.zeros(1, dtype=int), iatoms)
    nCr = iatoms[0]
    if nCr >=2:
        nFe = iatoms[1]
        if nFe == 0:
            iatoms_trans[0] = 1
            iatoms_trans[1] -= 1
        else:
            iatoms_trans[0] = nCr
            iatoms_trans[1] -= nCr
    return iatoms_trans

def generate_this(iatoms, thisfolder, Input_Path, Work_Path, isCr=False):
    if isCr:
        iatoms_trans = iatoms_transform(iatoms)
    else:
        iatoms_trans = copy.deepcopy(iatoms)
    compstr, natoms, syms, iatoms_syms = get_mypos_inputs(iatoms_trans)
    scales = get_scales(iatoms_trans)
    fname = os.path.join(Input_Path, "Molecule_scan", "H"+str(natoms)+"scan.POSCAR")
    basePOS = myPOSCAR.from_file(fname)
    outfoldheader = os.path.join(Work_Path, thisfolder, compstr)
    for k in range(len(scales)):
        scale = scales[k]
        outfold = os.path.join(outfoldheader, "scan_"+str(k))
        if not os.path.isdir(outfold): os.makedirs(outfold)
        thisPOS = basePOS.deepcopy()
        thisPOS.scale_struct(scale, style=1)
        thisPOS.change_site_species(syms, iatoms_syms, inds=None)
        thisPOS.zero_coords(thres=[0.1, 0.1, 0.1], style=1)
        if Load_CONTCAR:
            thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
        thisPOS.to_file(os.path.join(outfold, "POSCAR"))

        thisINCAR = myINCAR(fincar)
        thismag = get_magmom_list(thisPOS)
        incardict = thisINCAR.get_MAGMOM(thisPOS.nsite_symbols, thismag)
        incardict["ISPIN"] = 2
        incardict["NELM"] = 200
        incardict["NSW"] = 0
        incardict["ISIF"] = 2
        incardict["ISYM"] = 2
        incardict["EDIFFG"] = None
        thisINCAR.reset_parameters(**incardict)
        thisINCAR.to_file(outfold)

        thisPOTCAR = myPOTCAR(thisPOS.symbols)
        thisPOTCAR.to_file(outfold)

        thisKPOINTS = myKPOINTS("KPOINTS")
        thisKPOINTS.set_standard_density(thisPOS.struct.lattice, minprod=26.0, minmin=22.0, style="dense")
        thisKPOINTS.to_file(outfold)


        thissub = mySubmission(jobname=thisPOS.full_formula+"_"+str(k), cluster=cluster, ncpu=ncpu, runtime=runtime)
        thissub.to_file(outfold, vasp_style="vasp_std")

        if Execute:
            mySubmission.run(outfold)

        print("finished " + compstr + "_" + str(k))

def run_molecule_scan():
    list_cs = get_composition_space(neles, natoms_max, ncomstart=None, isCr=isCr, isFe=isFe)
    list_iatoms = get_iatoms(list_cs)
    for i in range(len(list_iatoms)):
         #len(list_iatoms)):
        iatoms = list_iatoms[i]
        print(f"i:{i} iatoms:{iatoms}")
        generate_this(iatoms, thisfolder, isCr=True)

