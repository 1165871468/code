import numpy as np
import math
import time

def topo_sin(m, n, a, nx, filenm):
    n = n + 1

    x = np.linspace(0, nx, n)
    
    x_tmp = np.linspace(0, m * math.pi, n)

    y = a * np.sin(x_tmp) + a

    data = np.column_stack((x, y))

    np.savetxt(filenm, data, fmt = '%.1f %10.1f')


if __name__ == '__main__':

    deltx = 100; deltz = 20; dpml = 5

    x0 = 0;   x1 = 200000
    y0 = 0;   y1 = 40000

    am = 0.0; hz = 6

    filenm = 'topo3.txt'

    topo_sin(hz, 1000, am, x1, filenm)

    data = np.loadtxt('topo3.txt')

    depth1 = y1 - am
    depth2 = depth1 + am

    x = data[:, 0]
    y = data[:, 1] + depth1

    count1 = len(x)

    count2 = deltz + dpml + 1

    count3 = deltx + 1

    dx = x[1]- x[0]
    Dx = (x[count1 - 1] - x[0]) / deltx
    
    Dz = (y1 - y0) / deltz
    H_pml = dpml*Dz

    x_new = np.zeros(count3)
    y_new = np.zeros(count3)

    for i in range(count3):
        i1 = i

        i2 = int(Dx * i1 / dx)

        x_new[i] = x[i2]
        y_new[i] = y[i2]

    count4 = count2 * count3

    arry_top = np.zeros((count4, 2))

    for i in range(count3):
        for j in range(count2):
            Dz = y_new[i] / deltz

            flg = i * count2 + j

            arry_top[flg][0] = x_new[i]

            # arry_top[flg][1] = y_new[i] - (count2 - j - 1) * Dz
            arry_top[flg][1] = (count2 - j - 1) * Dz - H_pml

    y1 = np.zeros((dpml * count2, 2))
    y2 = np.zeros((dpml * count2, 2))



    for i in range(dpml):
        for j in range(count2):
            flg = i * count2 + j

            y1[flg][0] = -(dpml - i) * Dx
            y1[flg][1] = arry_top[j][1]

    for i in range(dpml):
        for j in range(count2):
            id = count4 - count2 + j
            flg = i * count2 + j

            y2[flg][0] = (count3 + i) * Dx
            y2[flg][1] = arry_top[id][1]


    arry_top = np.concatenate((y1, arry_top, y2))

    filenm = 'topo_resple.txt'
    np.savetxt(filenm, arry_top, fmt = '%.2f %10.4f')

    arry_top[:, 1] = depth2 - arry_top[:, 1]

    filenm = 'topo_resple1.txt'
    np.savetxt(filenm, arry_top, fmt = '%.2f %10.4f')
