bcc.POSCAR: unit cell of bcc
find_sg_primitive.py: generate supercells
myVASP.py: make_distort_POSCAR



from pymatgen.core.lattice import Lattice
from pymatgen.core.structure import Molecule, Structure
from pymatgen.io.lammps.data import LammpsBox, LammpsData

def make_supercell(fheader, supercell, fapp=".POSCAR", direct=True):
    thisstr = Structure.from_file(fheader+fapp)
    thisstr.make_supercell(supercell)
    thisstr = thisstr.get_sorted_structure()
    poscar = Poscar(thisstr)
    poscar.write_file(fheader+".supercell"+fapp, direct=direct, significant_figures=6)

def make_distort_POSCAR(compstr, basestr, outfold, distorttype, distort, \
            Load_CONTCAR=False):

    if Load_CONTCAR:
        if os.path.isfile(os.path.join(outfold,"CONTCAR")):
            thisstr = Structure.from_file(os.path.join(outfold, "CONTCAR"))
        else:
            print("No CONTCAR in " + outfold + ".")
            quit()
    else:
        thisstr = basestr.get_sorted_structure()
        orgbox = copy.deepcopy(thisstr.lattice.matrix)
        thisbox = copy.deepcopy(orgbox)
        if distorttype == "EOS":
            thisbox =  (1.0+distort)*orgbox
        elif distorttype == "OD":
            thisbox[0][0] *= 1.0+distort
            thisbox[1][1] *= 1.0-distort
            thisbox[2][2] *= 1.0/(1.0-distort*distort)
        elif distorttype == "MD":
            thisbox[0][1] = distort
            thisbox[1][0] = distort
            thisbox[2][2] *= 1.0/(1.0-distort*distort)
        thisstr.lattice = Lattice(thisbox)
    thisstr = thisstr.get_sorted_structure()
    poscar = Poscar(thisstr)
    poscar.write_file(os.path.join(outfold, "POSCAR"))
    return thisstr

def poscar2lmp(myposcar, lmpdatafname):
    thisstr = Structure.from_file(myposcar)
    thislmpdata = LammpsData.from_structure(thisstr)
    thislmpdata.write_file(lmpdatafname)
