import os, sys
from monty.serialization import loadfn


try:
    config_vars = loadfn(os.path.join(os.path.expanduser('~'), 'myPolaron.yaml'))
except:
    sys.exit('No myPolaron.yaml file was found. Please configure the '\
    ' myPolaron.yaml and put it in your home directory.')

Constants = {"kb": 8.6173324E-5, "bohr2angstrom": 0.529177249, "density2gcm": 1.6605402, \
          "eVA2GPa": 160.2177, "GPa2eVA": 0.00624150648, "KJ2eVA": 1.0/96.4915666370759, "float_format": "%.8f"}
