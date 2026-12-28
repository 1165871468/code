import numpy as np
import time
import os

if __name__ == '__main__':
    numSta = 1
    numEnd = 2

    for j in range(numSta, numEnd+1):
        num = j

        flnm1 = f'../../Output/Result/vel3d_{num}.dat'
        flnm2 = f'../../Output/Model/Inver/vel_initial.dat'
        flnm3 = f'../../Output/Result/vel_per.dat'
        flnm4 = f'../../Output/Model/Inver/vel.dat'
        flnm5 = f'../../Output/Result/vel_per_in{num}.dat'
        picnm1 = f'./vel{num}.png'

        data1 = np.loadtxt(flnm1)
        data2 = np.loadtxt(flnm2)
        data4 = np.loadtxt(flnm4)
        data5 = np.loadtxt(flnm5)

        xx1 = data2[:, 0]
        yy1 = data2[:, 1]

        zz1 = data1
        zz2 = data2[:, 2]
        zz3 = data4[:, 2]
        zz4 = data5

        count1 = len(data1)
        count2 = len(data2)

        if count1 != count2:
            print("The data is mot marching!"); exit(1)
        else:
            print(j)

        data3 = np.zeros((count1, 3))

        for i in range(0, count1):
            data3[i][0] = xx1[i]
            data3[i][1] = yy1[i]
            data3[i][2] = (zz1[i] - zz2[i])/zz2[i]
            # data3[i][2] = -zz4[i]

        np.savetxt(flnm3, data3, fmt = '%.1f %.1f %.8f')

        os.system("bash vel.sh")

        ff = f'mv vel_per.png {picnm1}'
        os.system(ff)
