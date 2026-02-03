import os
import numpy as np
from myVASP.inputs.inputs import myPOSCAR
from pymatgen.core.periodic_table import Element
myElements = ["Fe", "H", "He"]
myAtomicVolumes = [11.3370564446, 0.7, 1.0]
myradii  = [1.24, 0.5, 1.0]
for i in range(1,3):
    el =  Element(myElements[i])
    r = myradii[i]
    v = 4.0/3.0*np.pi*np.power(r,3)
    myAtomicVolumes[i] = v
    print(v)
    print(el.van_der_waals_radius)
    print("---")

fname = "Fe49H3He2.POSCAR"
thisPOS = myPOSCAR.from_file(fname)
a = thisPOS.find_cubic_lattice_parameter(
                                  global_atomicvolumes=myAtomicVolumes)
thermal_exp = thisPOS.find_thermal_expansion(1000.0)
thisscale = a * (1.0 + thermal_exp) / np.power(thisPOS.struct.lattice.volume, 1.0 / 3.0)
print(thisPOS.struct.lattice.volume)
print(np.power(thisPOS.struct.lattice.volume, 1.0 / 3.0))
print(a * (1.0 + thermal_exp))
print(thisscale)

a = np.array([0.2, 0.3, 0.4])
print(a.T.shape)
