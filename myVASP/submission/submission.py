import os
import shutil


#Input_Path =  config_vars["Input_Path"]
#POTCAR_Path = config_vars["POTCAR_Path"]
#Work_Path = config_vars["Work_Path"]

class mySubmission:
    def __init__(self, fname=None, jobname="Noname", cluster="CONDO", ncpu=48, runtime="720:00:00"):
        self.jobname = jobname
        cluster = cluster.upper()
        if not isinstance(fname, str):
            fname = os.path.join(os.path.dirname(__file__), cluster + ".JOB")
        with open(fname, 'r') as f:
            self.lines = f.readlines()
        if cluster == "CAMM":
            self.ncores = 224
            self.nthreads = 1
        elif cluster == "NERSC" or cluster == "NERSC_CPU":
            self.ncores = 128
            self.nthreads = 2
        elif cluster == "NERSC_GPU":
            self.ncores = 64
            self.nthreads = 2
        else:
            self.ncores = 48
            self.nthreads = 1

        if cluster == "OPEN":
            runtime = "24:00:00"

        self.ncpu = ncpu
        self.cluster = cluster
        self.runtime = runtime

        self.nnodes = self.get_nnodes(self.ncores)
        self.ntasks_per_node = int(self.ncpu / self.nnodes)

        if "NERSC" in self.cluster:
            if self.ntasks_per_node >= self.ncores:
                adj_ncores = int(self.ncores / 2)
                self.nnodes = self.get_nnodes(adj_ncores)
                self.ntasks_per_node = int(self.ncpu / self.nnodes)
        self.cpus_per_task = int(self.nthreads * self.ncores / self.ntasks_per_node)

        if self.ntasks_per_node > self.ncores:
            self.cpu_bind = "cores"
        else:
            self.cpu_bind = "thread"

    def get_nnodes(self, ncores):
        nnodes = int(self.ncpu / ncores)
        remainder = self.ncpu - nnodes * self.ncores
        if remainder > 0:
            nnodes += 1
        return nnodes

    def to_file(self, outfold, vasp_version="5.4.4", vasp_style="vasp_std"):
        ##recommend to have a submission template for each cluster in global
        self.lines[1] = "#SBATCH -J " + self.jobname[0:6] + "\n"
        with open(outfold + "/submission.sh", 'w') as f:
            for line in self.lines:
                if line[0:15] == "#SBATCH --nodes":
                    f.write("#SBATCH --nodes=" + str(self.nnodes) + "\n")
                elif line[0:16] == "#SBATCH --ntasks":
                    f.write("#SBATCH --ntasks=" + str(self.ncpu) + "\n")
                elif line[0:14] == "#SBATCH --time":
                    f.write("#SBATCH --time=" + str(self.runtime) + "\n")
                elif line[0:25] == "#SBATCH --ntasks-per-node":
                    f.write("#SBATCH --ntasks-per-node=" + str(self.ntasks_per_node) + "\n")
                elif line[0:23] == "#SBATCH --cpus-per-task":
                    f.write("#SBATCH --cpus-per-task=" + str(self.cpus_per_task) + "\n")
                elif line[0:11] == "#SBATCH -e ":
                    f.write("#SBATCH -e " + self.jobname[0:6] + ".e%j" + "\n")
                elif line[0:11] == "#SBATCH -o ":
                    f.write("#SBATCH -o " + self.jobname[0:6] + ".o%j" + "\n")
                elif line[0:16] == "module load vasp":
                    f.write("module load vasp/" + str(vasp_version) + "\n")
                elif "srun -n" in line and " --cpu-bind " in line:
                    f.write("srun -n " + str(self.ncpu) + " --cpu-bind " + str(self.cpu_bind) + " " + vasp_style + "\n")
                elif line[0:7] == "srun -n":
                    f.write("srun -n " + str(self.ncpu) + " " + vasp_style + "\n")
                else:
                    f.write(line)

    @staticmethod
    def run(outfold):
        thispath = os.getcwd()
        os.chdir(outfold)
        os.system("sbatch submission.sh")
        os.chdir(thispath)

    @staticmethod
    def rerun(outfold, Load_CONTCAR=True, **Submission):
        if Load_CONTCAR and os.path.isfile(os.path.join(outfold, "CONTCAR")):
            shutil.copy(os.path.join(outfold, "CONTCAR"), os.path.join(outfold, "POSCAR"))
        if Submission:
            jobname = "Noname"
            cluster = "CONDO"
            ncpu = 48
            if "jobname" in Submission: jobname = Submission["jobname"]
            if "cluster" in Submission: cluster = Submission["cluster"]
            if "ncpu" in Submission: ncpu = Submission["ncpu"]
            thissub = mySubmission(jobname=jobname, cluster=cluster, ncpu=ncpu)
            thissub.to_file(outfold)
        mySubmission.run(outfold)
