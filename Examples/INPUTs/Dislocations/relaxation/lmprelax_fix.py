from lammps import lammps
infile = "in.relax.fix"
lmp = lammps()
lmp.file(infile)
lmp.close()
