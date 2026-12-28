import math
import numpy as np 
import time
import matplotlib.pyplot as plt 
from scipy.interpolate import griddata
from scipy.spatial import distance

def Ricker1(nT, Dt, F):
    pi = math.pi
    T0 = 1.0 / F
    T = Dt*nT
    Ft = (1.0 - 2.0*(math.pi*pi*F*F*(T-T0)*(T-T0)))*math.exp(-pi*pi*F*F*(T-T0)*(T-T0))

    return Ft


def Ricker2(nT, Dt, F):
    pi = math.pi
    T0 = 1.0 / F
    T = Dt*nT
    tao = 1.0 / F
    tao0 = 2.0 / F
    # tao0 = 1.91
    alpha = (2.0*tao0) / tao

    a = -2.0*(alpha ** 3) / pi
    b = T - T0
    c = -(alpha ** 2)*(b ** 2)

    Ft = a*b*math.exp(c) / 4.0

    return Ft

if __name__ == '__main__':

    flnm1 = f'./ricker.png'

    x1 = 0.0;  x2 = 10.0
    dt = 0.01; F = 1.0

    numTime = int((x2 - x1)/dt)

    arrTime1 = np.zeros((numTime, 2))
    arrTime2 = np.zeros((numTime, 2))
    # print(arrTime.shape), time.sleep(1000)

    for i in range(numTime):
        arrTime1[i][0] = float(i*dt)
        arrTime2[i][0] = float(i*dt)

        arrTime1[i][1] = Ricker1(i, dt, F)
        arrTime2[i][1] = Ricker2(i, dt, F)

    max = np.max(arrTime2[:, 1])

    arrTime2[:, 1] = arrTime2[:, 1] / max
    # print(max)

    plt.figure(1)
    plt.plot(arrTime1[:, 0], arrTime1[:, 1], color = 'red', label='ricker1', linewidth = 1, linestyle='-')
    plt.plot(arrTime2[:, 0], arrTime2[:, 1], color = 'blue', label='ricker2', linewidth = 1, linestyle='--')
    plt.legend()
    plt.savefig(flnm1, dpi=200)
    plt.close(1)


    # print(arrTime)








    
