#!/usr/bin/env python

from set_chi import classChi, classChi_bins
import numpy as np
import os
import sys
import zlib

def read_mass_ratio_dict(compFile):
    with open(compFile) as f:
        lines = []
        for line in f:
            lines.append(line)
    mass_ratio_dict = {}
    for line in lines:
        if line.strip()[0] == "#":
            continue
        infoList = line.strip().split() 
        if len(infoList) == 2:
            mass_ratio_dict[infoList[0]] = float(infoList[1])
    return mass_ratio_dict

#compFile = "../aero_init_comp.dat"
#mass_ratio_dict = read_mass_ratio_dict(compFile)
#print(mass_ratio_dict)
#exit()

chi = float(sys.argv[1])
init_fileName = sys.argv[2]
isbin = sys.argv[3]
isSRJD = sys.argv[4]
modes_pattern = sys.argv[5]
assert isbin in ["T", "F"]
if isbin == "T":
    isbin = True
else:
    isbin = False
assert isSRJD in ["T", "F"]
if isSRJD == "T":
    isSRJD = True
else:
    isSRJD = False
if isSRJD:
    SRJD_distName = sys.argv[6]
    SRJD_fileName = sys.argv[7]
    assert SRJD_distName in ["norm", "uniform"]

# Override set_chi's import-time time-based seed with a deterministic one
# derived from the case directory name (includes the _repeat<N> suffix), so
# every case gets a distinct but reproducible chi draw.
case_name = os.path.basename(os.path.dirname(os.path.abspath(init_fileName)))
seed = zlib.crc32(case_name.encode("utf-8")) % (2**31)
np.random.seed(seed)
print("Deterministic chi seed for case %s: %d" % (case_name, seed))

#compFile = sys.argv[3]
print("===============")
print(chi, init_fileName, ("Bin mode" if isbin else "Global mode"))#, compFile)
print("===============")
#mass_ratio_dict = read_mass_ratio_dict(compFile)
if isbin:
    objChi = classChi_bins(init_fileName = init_fileName, Nbins = 100, modes_pattern = modes_pattern)
else:
    objChi = classChi(init_fileName = init_fileName)
if isbin:
    objChi.set_chi(chi = chi)
    objChi.show_chi_bins()
else:
    if isSRJD:
        if SRJD_distName == "norm":
            objChi.set_chi_clipped_normal_from_file(chi = chi, fileName = SRJD_fileName)
        else:
            objChi.set_chi_uniform_from_file(chi = chi, fileName = SRJD_fileName)
        print("Chi expected = ", chi, "; chi received = ", objChi.chi)
    else:
        while True:
            objChi.set_chi(chi = chi)#, mass_ratio_dict = mass_ratio_dict)
            if np.abs(objChi.chi - chi) < 0.01:
                print("Set chi = ", objChi.chi, ".")
                break
            else:
                print("Chi expected = ", chi, "; chi received = ", objChi.chi, ", redo ...")
objChi.output(outFile = "restart.nc")
    
