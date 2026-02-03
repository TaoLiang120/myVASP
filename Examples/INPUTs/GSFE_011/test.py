#!/bin/bash
import os, sys
import numpy as np
import pandas as pd
import shutil, copy
from myVASP.inputs.inputs import myPOSCAR


thispos = myPOSCAR.from_file("112.POSCAR")
print(thispos.full_formula)
newaxes = [2, 1, 0]
thispos.swap_axes(newaxes)
thispos.to_file(fname="110.POSCAR", direct=True, significant_figures=16)
