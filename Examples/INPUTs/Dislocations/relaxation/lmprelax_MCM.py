from lammps import lammps
infile = "in.relax.MCM"
lmp = lammps()
lmp.file(infile)
lmp.close()
