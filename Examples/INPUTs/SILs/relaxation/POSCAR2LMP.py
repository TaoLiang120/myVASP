from mylammps.inputs.data import lmpData

POSCARs = ["Fe100_SIL010_r3.5.POSCAR", "Fe100_SIL010_r4.78.POSCAR"] # "Fe379_SIL.POSCAR", "Fe391_SIL.POSCAR"]
for p in POSCARs:
    thisdata = lmpData.from_POSCAR(p, "atomic")
    thisdata.to_file(thisdata.full_formula + "_100.dat")
'''
POSCARs = ["Fe111_SIL111_r3.5.POSCAR"] # "Fe379_SIL.POSCAR", "Fe391_SIL.POSCAR"]
for p in POSCARs:
    thisdata = lmpData.from_POSCAR(p, "atomic")
    thisdata.to_file(thisdata.full_formula + "_111.dat")
'''
