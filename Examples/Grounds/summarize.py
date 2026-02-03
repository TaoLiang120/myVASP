import os

from myVASP.myglobal import config_vars
from myVASP.summary.summary import mySummary

Input_Path = config_vars["Input_Path"]
Work_Path = config_vars["Work_Path"]

thissummary = mySummary(work_directory=Work_Path, filename="mySummary.csv")
fheaders = ["Fe2"]
fincar = "INCAR.relax"

for i in range(len(fheaders)):
    fhead  = fheaders[i]
    outfold = os.path.join("Grounds", fhead, "relax")
    thisdict = thissummary.get_an_entry(outfold)
    thissummary.update_an_entry(outfold, thisdict)

thissummary.to_file()                                    
