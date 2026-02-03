import os, sys
import shutil, copy
import numpy as np
import pandas as pd

from myVASP.inputs.inputs import myPOSCAR
a = 2.83037145
fname= "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
sup = [6, 5, 6]
thisPOS.make_supercell(sup)
thisPOS.to_file(thisPOS.full_formula + "_sub_010.POSCAR")

fname= "bcc.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
sup = [6, 1, 6]
thisPOS.make_supercell(sup)
thisPOS.to_file("SILorg_010.POSCAR")

a = 2.83037145
fname= "bcc112_111_110.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
sup = [2, 6, 4]
thisPOS.make_supercell(sup)
thisPOS.to_file(thisPOS.full_formula + "_sub_111.POSCAR")

fname= "bcc112_111_110.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
sup = [2, 1, 4]
thisPOS.make_supercell(sup)
thisPOS.to_file("SILorg_111.POSCAR")
