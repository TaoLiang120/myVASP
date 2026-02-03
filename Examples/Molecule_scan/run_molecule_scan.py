import copy
import os
from itertools import combinations

import numpy as np

from myVASP.inputs.inputs import Input_Path
from myVASP.inputs.inputs import myPOSCAR, myINCAR, myKPOINTS, myPOTCAR
from myVASP.myglobal import config_vars, myElements, myInitMagmoms
from myVASP.outputs.outputs import ASE_config
from myVASP.submission.submission import mySubmission

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

Load_CONTCAR = False
cluster = "OPEN"
ncpu = 4
runtime = "24:00:00"
Execute = False

fincar = "INCAR.relax"

scales_0 = np.linspace(0.5, 0.75, 11)
scales_1 = np.linspace(1.0, 2.0, 11)
scales_2 = np.linspace(1.5, 2.5, 11)

natoms_all = [2, 3, 4]
natoms_max = 4
neles = len(myElements)


def get_composition_space(ncomp, npmax, ncomstart=None):
    composition_spaces = []
    nmax = min(ncomp, npmax)
    if ncomstart is None:
        ncomstart = 1
    for ncom in range(ncomstart, nmax + 1):
        inds = np.arange(ncomp, dtype=int)
        combs = combinations(inds, ncom)
        for comb in list(combs):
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
            thiscombs = get_composition_space(ncs, nleft, ncomstart=1)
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
            compstr += myElements[i] + str(n)
            natoms += n
            symbols.append(myElements[i])
            iatoms_sym.append(n)
    return compstr, natoms, symbols, iatoms_sym


def get_scales(iatoms):
    if iatoms[0] == 0 and iatoms[1] == 0:
        if iatoms[3] == 0:
            scales = scales_0
        else:
            scales = scales_1
    else:
        if iatoms[2] == 0 and iatoms[3] == 0:
            scales = scales_2
        else:
            scales = scales_1
    return scales


def generate_this(iatoms):
    compstr, natoms, syms, iatoms_syms = get_mypos_inputs(iatoms)
    scales = get_scales(iatoms)
    fname = os.path.join(Input_Path, "Molecules", "H" + str(natoms) + "scan.POSCAR")
    basePOS = myPOSCAR.from_file(fname)
    outfoldheader = os.path.join(Work_Path, "Molecule_scan", compstr)
    for k in range(len(scales)):
        scale = scales[k]
        outfold = os.path.join(outfoldheader, "scan_" + str(k))
        if not os.path.isdir(outfold): os.makedirs(outfold)
        thisPOS = basePOS.deepcopy()
        thisPOS.scale_struct(scale, style=1)
        thisPOS.change_site_species(syms, iatoms_syms, inds=None)
        if Load_CONTCAR:
            thisPOS = myPOSCAR.from_file(os.path.join(outfold, "CONTCAR"))
        thisPOS.to_file(os.path.join(outfold, "POSCAR"))

        thisINCAR = myINCAR(fincar)
        magmoms = thisPOS.get_magmom_list(myElements, myInitMagmoms)
        incardict = thisINCAR.get_MAGMOM(thisPOS.nsite_symbols, magmoms)
        incardict["ISPIN"] = 2
        incardict["EDIFFG"] = -0.01
        incardict["NELM"] = 50
        incardict["NSW"] = 0
        incardict["ISIF"] = 2
        thisINCAR.reset_parameters(**incardict)
        thisINCAR.to_file(outfold)

        thisPOTCAR = myPOTCAR(thisPOS.symbols)
        thisPOTCAR.to_file(outfold)

        thisKPOINTS = myKPOINTS("KPOINTS")
        thisKPOINTS.set_standard_density(thisPOS.struct.lattice, minprod=26.0, minmin=22.0, style="dense")
        thisKPOINTS.to_file(outfold)

        thissub = mySubmission(jobname=thisPOS.full_formula + "_" + str(k), cluster=cluster, ncpu=ncpu)
        thissub.to_file(outfold, vasp_style="vasp_std")

        if Execute:
            mySubmission.run(outfold)

        print("finished " + compstr + "_" + str(k))


list_cs = get_composition_space(neles, natoms_max, ncomstart=None)
list_iatoms = get_iatoms(list_cs)
for iatoms in list_iatoms:
    generate_this(iatoms)
