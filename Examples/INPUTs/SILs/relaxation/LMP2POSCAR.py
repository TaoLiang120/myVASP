from mylammps.inputs.data import lmpData
fnames = ["relaxed_Fe369_100.dat", "relaxed_Fe381_100.dat"]
for fname in fnames:
    thisdata = lmpData.from_file(fname, "atomic")
    thisdata.to_POSCAR(thisdata.full_formula + "_SIL100.POSCAR")

