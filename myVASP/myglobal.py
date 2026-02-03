import math
import os
import subprocess
import sys

import numpy as np
from monty.serialization import loadfn
from numpy import pi

try:
    config_vars = loadfn(os.path.join(os.path.expanduser('~'), 'myVASP.yaml'))
except:
    sys.exit('No myVASP.yaml file was found. Please configure the '
             ' myVASP.yaml and put it in your home directory.')

Constants = {"kb": 8.6173324E-5, "bohr2angstrom": 0.529177249, "density2gcm": 1.6605402,
             "eVA2GPa": 160.2177, "GPa2eVA": 0.00624150648, "KJ2eVA": 1.0 / 96.4915666370759, "float_format": "%.12f"}

myElements = ["Mn", "Cr", "Fe", "H", "He"]
myAtomicNumbers = [24, 24, 26, 1, 2]
myAtomicVolumes = [11.4063765293, 11.4063765293, 11.3370564446, 0.5235987755982988, 11.0928837781]
myInitMagmoms = [-1.5, 1.5, 2.8, 0.0, 0.0]
myInitGammas = [1.0, 1.0, 1.0, 1.0, 1.0]
myZVALs = [6, 6, 8, 1, 2]

myAmorphous = [0.03580985773917672, 0.03580985773917672, 0.023136851722166302, 0, 0]
# linear expansion from solid to liquid: da = np.power(1 + (1/density@Tm - 1/density@25)*density@25), 1/3)
# linear expansion at Tm: da_t = CET * (Tm - T_room)
# Amorphous expansion = da - da_t

def normalize_fract_coords(fcs, style=1):
    fcs = np.array(fcs)
    fcs = fcs - np.around(fcs, decimals=0)
    if style > 0:
        for i in range(3):
            if fcs[i] < 0.0: fcs[i] += 1.0
    return fcs


def coords2fracts(cs, latt):
    fcs = np.dot(cs, latt.inv_matrix)
    return fcs


def fracts2coords(fcs, latt):
    return np.dot(fcs, latt.matrix)


def coords_pbc(cs, latt, style=1):
    fcs = np.dot(cs, latt.inv_matrix)
    fcs = normalize_fract_coords(fcs, style=style)
    return fracts2coords(fcs, latt)


def distance_pbc(cs, latt):
    fcs = coords2fracts(cs, latt)
    fcs = normalize_fract_coords(fcs, style=0)
    c = fracts2coords(fcs, latt)
    return np.linalg.norm(c)


def generate_rotation_matrix(angles, Ang_Format="Radian", Ang_Style="Euler"):
    ##Ang_Style is Euler or Tait-Bryan (yaw, pitch and roll)
    if Ang_Format[0:3].upper() == "DEG":
        alpha = angles[0] * pi / 180.0
        beta = angles[1] * pi / 180.0
        gamma = angles[2] * pi / 180.0
    else:
        alpha = angles[0]
        beta = angles[1]
        gamma = angles[2]

    if Ang_Style[0:2].upper() == "EU":
        rotmat = np.array([[math.cos(beta) * math.cos(gamma),
                            math.sin(alpha) * math.sin(beta) * math.cos(gamma) - math.cos(alpha) * math.sin(gamma),
                            math.cos(alpha) * math.sin(beta) * math.cos(gamma) + math.sin(alpha) * math.sin(gamma)],
                           [math.cos(beta) * math.sin(gamma),
                            math.sin(alpha) * math.sin(beta) * math.sin(gamma) + math.cos(alpha) * math.cos(gamma),
                            math.cos(alpha) * math.sin(beta) * math.sin(gamma) - math.sin(alpha) * math.cos(gamma)],
                           [-math.sin(beta),
                            math.sin(alpha) * math.cos(beta),
                            math.cos(alpha) * math.cos(beta)]])
    else:
        rotmat = np.array([[math.cos(alpha) * math.cos(beta),
                            math.cos(alpha) * math.sin(beta) * math.sin(gamma) - math.sin(alpha) * math.cos(gamma),
                            math.cos(alpha) * math.sin(beta) * math.cos(gamma) + math.sin(alpha) * math.sin(gamma)],
                           [math.sin(alpha) * math.cos(beta),
                            math.sin(alpha) * math.sin(beta) * math.sin(gamma) + math.cos(alpha) * math.cos(gamma),
                            math.sin(alpha) * math.sin(beta) * math.cos(gamma) - math.cos(alpha) * math.sin(gamma)],
                           [-math.sin(beta),
                            math.cos(beta) * math.sin(gamma),
                            math.cos(beta) * math.cos(gamma)]])
    return rotmat


def to_half_matrix(a):
    a1 = a[0][0]
    a2 = a[0][1]
    a3 = a[0][2]
    b1 = a[1][0]
    b2 = a[1][1]
    b3 = a[1][2]
    c1 = a[2][0]
    c2 = a[2][1]
    c3 = a[2][2]
    aaa = np.sqrt(a1 ** 2 + a2 ** 2 + a3 ** 2)
    bbb = np.sqrt(b1 ** 2 + b2 ** 2 + b3 ** 2)
    ccc = np.sqrt(c1 ** 2 + c2 ** 2 + c3 ** 2)
    alpha = (b1 * c1 + b2 * c2 + b3 * c3) / bbb / ccc
    beta = (a1 * c1 + a2 * c2 + a3 * c3) / ccc / aaa
    gamma = (b1 * a1 + b2 * a2 + b3 * a3) / bbb / aaa
    lxx = aaa
    lxy = bbb * gamma
    lxz = ccc * beta
    lyy = np.sqrt(bbb * bbb - lxy * lxy)
    lyz = (bbb * ccc * alpha - lxy * lxz) / lyy
    lzz = np.sqrt(ccc * ccc - lxz * lxz - lyz * lyz)
    b = np.zeros([3, 3], dtype=float)
    b[0][0] = lxx
    b[1][0] = lxy
    b[1][1] = lyy
    b[2][0] = lxz
    b[2][1] = lyz
    b[2][2] = lzz
    return b


def get_jobs_status(jobids=None):
    # jobids: ["1", "2"] or {"1": 1, "2": 2}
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
        if '.' not in d['JobID']:
            jobs_status[d['JobID']] = d
    return jobs_status
