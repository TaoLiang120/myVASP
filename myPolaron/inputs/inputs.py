import os,sys
import numpy as np
import subprocess
import shutil

from pymatgen.core.composition import Composition
from pymatgen.core.structure import Structure, Molecule
from pymatgen.core.lattice import Lattice
from pymatgen.core.periodic_table import Element, DummySpecie
from pymatgen.io.vasp.inputs import Poscar, Incar, Kpoints

from myPolaron.myglobal import config_vars, Constants
from myPolaron.data.data import DF_data, DATA_KEYS

Input_Path = os.path.dirname(__file__)
POTCAR_Path = config_vars["POTCAR_PATH"]
Work_Path = config_vars["WORK_PATH"]

def get_jobs_status(jobids=None):
    ### jobids: ["1", "2"] or {"1": 1, "2": 2}
    formats = 'jobid,jobname%10,workdir%120,elapsed%15,state%12,exitcode%10'
    if jobids is None:
        sacct_return = subprocess.Popen(
            "sacct -p --format " + formats, shell=True, stdout=subprocess.PIPE).stdout.readlines()
    else:
        if isinstance(jobids, dict):
            qjobs = jobids.keys()
        else:
            qjobs = jobids
        sacct_return = subprocess.Popen(
            'sacct -j %s -p --format %s' % (
                ','.join(qjobs), formats), shell=True, stdout=subprocess.PIPE).stdout.readlines()

    jobs_status = {}
    for el in sacct_return[1:]:
        keys = str(sacct_return[0])
        vals = str(el)
        d = dict(
            zip(keys.strip().split('|'), vals.strip().split('|')))
        if "b'JobID" in d:
            JobID = d["b'JobID"]
            JobID = JobID.replace("b'", "")
            d["JobID"] = JobID
            del d["b'JobID"]
        if not '.' in d['JobID']:
            jobs_status[d['JobID']] = d
    return jobs_status

def normalize_fract_coords(fcs):
    fcs = np.array(fcs)
    return np.around(fcs, decimals=0)

def coords2fracts(cs, latt):
    return np.dot(cs, latt.inv_matrix)

def fracts2coords(fcs, latt):
    return np.dot(fcs, latt.matrix)

def distance_pbc(cs, latt):
    fcs = coords2fracts(cs, latt)
    fcs = normalize_fract_coords(fcs)
    cs = fracts2coords(fcs, latt)
    return np.linalg.norm(cs)

class myStruct():
    def __init__(self, infold, compstr, Alist=None, Blist=None):
        self.infold = infold
        self.compstr = compstr
        self.struct = Structure.from_file(os.path.join(self.infold, compstr))
        self.Alist = Alist
        self.Blist = Blist
        self.get_struct_basic_info()

    def get_struct_info(self):
        self.rcompstr = self.struct.composition.reduced_formula
        self.comp = Composition(self.rcompstr)
        self.elements = []
        for i, ele in enumerate(self.comp):
            self.elements.append(ele.symbol)
        self.nele = len(self.elements)
        if self.Alist is None: self.Alist=self.elements[0]
        if self.Blist is None:
            if self.elements[1] != "O":
                self.Blist=self.elements[1]

    def to_file(self, outfold, fname="POSCAR"):
        poscar = Poscar(self.struct)
        poscar.write_file(os.path.join(outfold, fname))

class StructOffset(myStruct):  ##this is an example to build a child class
    def __init__(self, infold, compstr, style, Alist=None, Blist=None):
        super().__init__(infold, compstr, Alist=Alist, Blist=Blist)
        self.style = style

    def modify(self):
        def get_chglist(orglist, offset):
            chglist = []
            for i in range(len(orglist)):
                sym = orglist[i]
                thisz = Element(sym).Z
                ele = Element.from_Z(thisz+offset)
                chglist.append(ele.symbol)
            return chglist

        if self.style == "A+1":
            orglist = self.Alist[0:len(self.Alist)]
            chglist = get_chglist(orglist, 1)
        elif self.style == "A-1":
            orglist = self.Alist[0:len(self.Alist)]
            chglist = get_chglist(orglist, -1)
        elif self.style == "O+1":
            orglist = ["O"]
            chglist = get_chglist(orglist, 1)
        elif self.style == "O-1":
            orglist = ["O"]
            chglist = get_chglist(orglist, -1)

        for i, site in enumerate(self.struct.sites):
            isym = isite.specie.symbol
            if isym in orglist:
                ind = orglist.index(isym)
                self.struct._sites[i].species = Element(chglist[ind])
                break

class myStructs():
    def __init__(self, infolds, compstrs, Alists=None, Blists=None, refID=-1):
        if Alists is None: Alists = [None]*len(infolds)
        if Blists is None: Blists = [None]*len(infolds)
        myStructs=[]
        for i in range(len(infolds)):
            myStructs.append(myStruct(infolds[i], compstrs[i], Alist=Alists[i], Blist=Blists[i]))

        self.myStructs = myStructs
        self.refID = refID
        self.refStruct = self.myStructs[refID]

    def to_file(self, outfoldhead, foldapp = None, istrs=0, fname="POSCAR"):
        if isinstance(istrs, int): istrs = [istrs]
        for i in len(istrs):
            istr = istrs[i]
            if foldapp is None:
                outfold = outfoldhead
            elif foldapp.upper()[0:4] == "ISTR":
                outfold = outfoldhead + str(istr)
            else:
                outfold = outfoldhead + str(i)
            poscar = Poscar(self.myStructs[istr].struct)
            poscar.write_file(os.path.join(outfold, fname))

def get_INCAR_U_strs(Alist, Blist):
    A_U = {"Gd": 4.6, "Tb": 5.0, "Dy": 5.0, "Ho": 4.9, "Er": 4.2, "Yb": 3.0}
    B_U = {"Ti": 4.03, "Zr": 3.64}

    sLDAUL = "LDAUL ="
    sLDAUU = "LDAUU ="
    sLDAUJ = "LDAUJ ="
    for A in Alist:
        sLDAUL += " 3"
        if A in A_U: sLDAUU += " "+str(A_U[A])
        else: sLDAUU += " 0.0"
        sLDAUJ += " 0"

    for B in Blist:
        sLDAUL += " 2"
        if B in B_U: sLDAUU += " "+str(B_U[B])
        else: sLDAUU += " 0.0"
        sLDAUJ += " 0"

    sLDAUL += " -1"
    sLDAUU += " 0.0"
    sLDAUJ += " 0"
    return sLDAUL, sLDAUU, sLDAUJ

class myINCAR():
    def __init__(self, fname, Usetts= ["##","##","##"]):
        with open(Input_Path + "/" + fname + ".INCAR", 'r') as f:
            self.lines = f.readlines()
        self.Usetts = Usetts

    def to_file(self, outfold, NSW=300, ISPIN=1, ISIF=8):
        with open(outfold +"/INCAR", 'w') as f:
            for line in self.lines:
                if line[0:6] == "NSW = ":
                    f.write("NSW = " + str(NSW) + "\n")
                elif line[0:7] == "ISIF = ":
                    f.write("ISIF = " + str(ISIF) + "\n")
                elif line[0:8] == "ISPIN = ":
                    f.write("ISPIN = " + str(ISPIN) + "\n")
                elif line[0:8] == "LDAUL = ":
                    f.write(self.Usetts[0]+"\n")
                elif line[0:8] == "LDAUU = ":
                    f.write(self.Usetts[1]+"\n")
                elif line[0:8] == "LDAUJ = ":
                    f.write(self.Usetts[2]+"\n")
                else:
                    f.write(line)

class myPOTCAR():
    def __init__(self, compstr)
        composition = Composition(compstr)
        self.symbols=[]
        for ii, thissym in enumerate(composition):
            self.symbols.append(thissym.symbol)

    def to_file(self, outfold):
        totalpotcar = os.path.join(outfold,'POTCAR')
        with open(totalpotcar,'w') as f:
            for symbol in self.symbols:
                if os.path.isdir(os.path.join(POTCAR_Path, symbol)):
                    thisfold = os.path.join(POTCAR_Path, symbol)
                elif os.path.isdir(os.path.join(POTCAR_Path, symbol+"_pv")):
                    thisfold = os.path.join(POTCAR_Path, symbol+"_pv")
                elif os.path.isdir(os.path.join(POTCAR_Path, symbol+"_sv")):
                    thisfold = os.path.join(POTCAR_Path, symbol+"_sv")
                else:
                    errormsg = "no POTCAR for "+symbol+"!"
                    raise ValueError(errormsg)
                thispotcar = os.path.join(thisfold, "POTCAR")
                with open(thispotcar,'r') as fr:
                    for line in fr:
                        f.write(line)

class myKPOINTS():
    def __init__(self, fname):
        with open(Input_Path + "/" + fname + ".KPOINTS", 'r') as f:
            self.lines = f.readlines()

    def to_file(self, outfold):
        with open(outfold +"/KPOINTS", 'w') as f:
            for line in self.lines:
                f.write(line)

class mySubmission():
    def __init__(self, jobname="Noname", cluster="CONDO"):
        self.jobname = jobname
        with open(Input_Path + "/" + cluster + ".sh", 'r') as f:
            self.lines = f.readlines()

    def to_file(self, outfold, ncpu="48"):
        ##recommend to have a submission template for each cluster in global
        self.lines[1] = "#SBATCH -J " + self.jobname[0:6] +"\n"
        with open(outfold +"/submission.sh", 'w') as f:
            for line in self.lines:
                if line[0:16]=="#SBATCH --ntasks":
                    f.write("#SBATCH --ntasks="+str(ncpu)+"\n")
                elif line[0:7]=="srun -n":
                    f.write("srun -n "+str(ncpu)+" vasp_std"+"\n")
                else:
                    f.write(line)

class Execute_job():
    def __init__(self, outfold, Load_CONTCAR=False):
        if Load_CONTCAR and os.path.isfile(os.path.join(outfold,"CONTCAR")):
            shutil.copy(os.path.join(outfold,"CONTCAR"), os.path.join(outfold,"POSCAR"))
        self.outfold = outfold

    def run(self):
        thispath = os.getcwd()
        os.chdir(self.outfold)
        os.system("sbatch submission.sh")
        os.chdir(thispath)

    def rerun(self, **Submission):
        if Submission:
            jobname = "Noname"
            cluster = "CONDO"
            ncpu = 48
            if "jobname" in Submission: jobname = Submission["jobname"]
            if "cluster" in Submission: jobname = Submission["cluster"]
            if "ncpu" in Submission: jobname = Submission["ncpu"]
            thissub = mySubmission(jobname=jobname, cluster=cluster)
            thissub.to_file(self.outfold, ncpu=ncpu)
        self.run()
