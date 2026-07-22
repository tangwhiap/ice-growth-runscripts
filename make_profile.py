#!/usr/bin/env python

import numpy as np
import matplotlib.pyplot as plt
import sys

R = 287
g = 9.8
Cp = 1004
gamma = 0.006

def isothermal(w, P_surface, T_surface, dt, total_time):

    timeList = [0]
    PList = [P_surface]
    TList = [T_surface]
    TeList = [T_surface]
    P = P_surface
    T = T_surface
    T_env = T_surface
    time = 0

    while time <= total_time:

        dz = w * dt
        dT_env = -gamma * dz
        T_env += dT_env
        dP = - P * g / (R * T_env) * dz
        P += dP
        T = T_surface * (P / P_surface) ** (R / Cp)

        PList.append(P)
        TList.append(T)
        TeList.append(T_env)
        timeList.append(time)
            
        time += dt

    timeList = np.array(timeList)
    PList = np.array(PList)
    TList = np.array(TList)
    TeList = np.array(TeList)
    return timeList, PList, TList, TeList

def create_file(timeList, PList, TList, P_fileName, T_fileName):
    timeList = ["%d" % (time) for time in timeList]
    PList = ["%.4f" % (P) for P in PList]
    TList = ["%.4f" % (T) for T in TList]
    with open(P_fileName, "w") as fw:
        fw.write("#   time    (s)\n")
        fw.write("# pressure (Pa)\n")
        fw.write("time " + "    ".join(timeList) + "\n")
        fw.write("pressure " + "    ".join(PList) + "\n")

    with open(T_fileName, "w") as fw:
        fw.write("#   time    (s)\n")
        fw.write("#   temp    (k)\n")
        fw.write("time " + "    ".join(timeList) + "\n")
        fw.write("temp " + "    ".join(TList) + "\n")


if __name__ == "__main__":
    w = float(sys.argv[1])
    P_surface = float(sys.argv[2])
    T_surface = float(sys.argv[3])
    dt = float(sys.argv[4])
    total_time = float(sys.argv[5])
    runDir = sys.argv[6]
    timeList, PList, TList, TeList = isothermal(
        w = w,
        P_surface = P_surface,
        T_surface = T_surface,
        dt = dt,
        total_time = total_time
    )
    create_file(timeList, PList, TList, runDir + "/pressure.dat", runDir + "/temp.dat")



if __name__ == "__main__1":
    timeList, PList, TList, TeList = isothermal(
        w = 5,
        P_surface = 100000,
        T_surface = 293.15,
        dt = 10,
        total_time = 1200
    )
    for t, T in zip(timeList, TList):
        print(t, T-273.15)
    fig = plt.figure()
    ax = fig.add_subplot(1, 1, 1)
    ax.plot(TList - 273.15, np.log10(PList / 100), color = "red")
    ax.plot(TeList - 273.15, np.log10(PList / 100), color = "blue")
    ax.invert_yaxis()
    plt.show()

    
